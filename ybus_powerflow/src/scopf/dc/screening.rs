//! The DC SCOPF by contingency screening ([`dc_scopf`]): the DC OPF with the base case's soft
//! limits, then check every contingency, cut the worst overloads, and solve again.

use std::time::{Duration, Instant};

use ybus_ipm::solution::Status;

use super::{ContingencyCheck, DcCheck, PostOutage};
use crate::dc::{DcOptions, PtdfSlack};
use crate::opf::ac::{Penalty, SoftLimits};
use crate::opf::dc::{DcOpfModel, DcOpfOptions, DcOpfSolution, DcVariable, LinearConstraint};
use crate::opf::OpfStart;
use crate::powerflow_error::PowerflowError;
use crate::scopf::evaluation::{base_case_soft_limits, contingency_flow_penalty, Evaluator};

/// The screening loop's settings ([`dc_scopf`]).
///
/// The defaults are set from trials on GO Networks 01 and 10 (scenario 1, S5 of
/// `docs/ScopfChecklist.md`): every setting tried ended secure at the same dispatch, and these
/// were the fastest on Network 10, 153 s to 184–322 s for the others.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DcScopfOptions {
    /// Each round's DC OPF settings: its solvers and their fall-back. The loop sets its
    /// [`soft_limits`](DcOpfOptions::soft_limits), the base case's
    /// ([`dc_scopf_soft_limits`]), and its [`constraints`](DcOpfOptions::constraints), the
    /// cuts, whatever they hold here. By default [`DcOpfOptions::with_soft_limits`]'s,
    /// scaled for Table 50's prices.
    pub opf: DcOpfOptions,
    /// `N`, the most cuts made in a round, new or re-made: the candidates with the largest
    /// overloads (by default 50)
    pub cuts_per_round: usize,
    /// The overload (MW) a pair must exceed to be a candidate, and how close a cut's flow must
    /// be to the check's for its pair to be settled (by default 1e-3 MW)
    pub tolerance_mw: f64,
    /// The most rounds, DC OPF solves, round 0's included (by default 20)
    pub max_rounds: usize,
    /// Whether each round starts from the last round's solution, mapped onto its model
    /// ([`DcOpfModel::map_start`]), rather than cold (by default `true`: 40% faster on Network
    /// 10, the same on Network 01)
    pub warm_start: bool,
}

impl Default for DcScopfOptions {
    fn default() -> Self {
        DcScopfOptions {
            opf: DcOpfOptions::with_soft_limits(SoftLimits::default()),
            cuts_per_round: 50,
            tolerance_mw: 1e-3,
            max_rounds: 20,
            warm_start: true,
        }
    }
}

/// The base case's soft limits for the loop's DC OPF: [`base_case_soft_limits`] less its
/// reactive balance, which a DC OPF has none of. Each bus's real balance and each branch's
/// flow limit (RATE_A), priced by Table 50's blocks weighted by δ, as the evaluator prices
/// them.
pub fn dc_scopf_soft_limits() -> SoftLimits {
    let mut soft = base_case_soft_limits();
    soft.q_balance = None;
    soft
}

/// A cut the loop keeps: contingency `contingency`'s flow on branch row `branch`
/// ([`DcCheck::cut`]), soft at [`contingency_flow_penalty`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DcCut {
    /// The contingency's index in the instance's outages
    pub contingency: usize,
    /// The case branch row
    pub branch: usize,
    /// The row, as the DC OPF takes it
    pub constraint: LinearConstraint,
}

/// Why the loop stopped.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum DcScopfStop {
    /// No candidate was left: every overload over the tolerance is on a settled pair, one
    /// whose cut the OPF chose to pay for
    Secure,
    /// Candidates were left after [`DcScopfOptions::max_rounds`] rounds
    RoundLimit,
    /// A round's DC OPF didn't converge, its fall-back's included: the solution is the last
    /// converged round's, or round 0's own if it was round 0
    NotConverged {
        /// The round
        round: usize,
        /// How its solver ended
        status: Status,
        /// Its iterations
        iterations: usize,
    },
}

/// One round's record: its DC OPF, and its check of every contingency at the OPF's dispatch.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DcScopfRound {
    /// The cuts the OPF solved with
    pub cuts: usize,
    /// The generators' cost ($/hr): the objective less the penalty
    pub generation_cost: f64,
    /// The base case's soft limits' penalty ($/hr)
    pub base_penalty: f64,
    /// The cuts' penalty ($/hr), each one's violation priced at its blocks
    pub cut_penalty: f64,
    /// The largest overload (MW) of any branch in any checked contingency, 0 if none is over
    pub largest_overload_mw: f64,
    /// How many (contingency, branch) pairs are over the tolerance
    pub overloaded: usize,
    /// How many of them are settled
    pub settled: usize,
    /// How many contingencies had a candidate
    pub candidates: usize,
    /// How many contingencies weren't checked (they island the network, or nobody can make up
    /// the lost output)
    pub unchecked: usize,
    /// The cuts made from this round's check for the next round: new ones
    pub cuts_added: usize,
    /// and re-made ones, which replace a cut of the same pair in its place
    pub cuts_remade: usize,
    /// The solver's iterations
    pub iterations: usize,
    /// The time to build and solve the round's DC OPF
    pub solve_time: Duration,
    /// The time to check the contingencies and make the cuts
    pub check_time: Duration,
}

/// The loop's result ([`dc_scopf`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DcScopfSolution {
    /// The last converged round's DC OPF (round 0's, converged or not, if round 0 failed)
    pub opf: DcOpfSolution,
    /// The cuts it solved with, in their rows' order
    pub cuts: Vec<DcCut>,
    /// Every contingency's check at its dispatch
    pub check: Vec<ContingencyCheck>,
    /// Each round's record, the converged rounds'
    pub rounds: Vec<DcScopfRound>,
    /// Why the loop stopped
    pub stop: DcScopfStop,
}

impl DcScopfSolution {
    /// Whether the loop ended with a converged dispatch and no candidate left
    pub fn secure(&self) -> bool {
        self.stop == DcScopfStop::Secure
    }
}

/// The DC SCOPF of `evaluator`'s instance by contingency screening (S5 of
/// `docs/ScopfChecklist.md`).
///
/// - **Round 0** is the DC OPF of the instance's case with the base case's soft limits
///   ([`dc_scopf_soft_limits`]).
/// - **Each round** checks every contingency at the round's dispatch ([`DcCheck`]) and
///   chooses its candidates: for each contingency, its worst branch over the tolerance whose
///   pair isn't settled. A pair is settled if it has a cut whose flow at the dispatch is the
///   check's within the tolerance, so the OPF chose to pay for it, knowing it. The
///   [`cuts_per_round`](DcScopfOptions::cuts_per_round) largest by overload are cut
///   ([`DcCheck::cuts`]), soft at [`contingency_flow_penalty`]: a new pair's appended; a pair
///   already cut, whose cut no longer matches, re-made in its place. Then it solves again.
/// - **It stops** when no candidate is left ([`DcScopfStop::Secure`]), after
///   [`max_rounds`](DcScopfOptions::max_rounds) ([`DcScopfStop::RoundLimit`]), or when a
///   round's OPF doesn't converge ([`DcScopfStop::NotConverged`]), keeping the last converged
///   round's dispatch.
///
/// # Errors
///
/// [`PowerflowError::InvalidOption`] for no cuts per round or rounds, or a tolerance that
/// isn't a nonnegative number; [`DcCheck::new`]'s and [`DcOpfModel::with_options`]'s for the
/// instance's case; and the DC OPF's and [`DcCheck::check`]'s.
pub fn dc_scopf(
    evaluator: &Evaluator,
    options: &DcScopfOptions,
) -> Result<DcScopfSolution, PowerflowError> {
    scopf_with(evaluator, options, false)
}

/// [`dc_scopf`] with each round's check in parallel (feature `rayon`), on rayon's current
/// pool: its result, bit for bit, but for the times. The OPF is solved serially.
///
/// # Errors
///
/// As [`dc_scopf`].
#[cfg(feature = "rayon")]
pub fn par_dc_scopf(
    evaluator: &Evaluator,
    options: &DcScopfOptions,
) -> Result<DcScopfSolution, PowerflowError> {
    scopf_with(evaluator, options, true)
}

/// A round's check: every contingency's, with its candidate and the overloads' counts
struct Screened {
    checks: Vec<ContingencyCheck>,
    /// Each candidate: its contingency, branch row and overload (MW)
    candidates: Vec<(usize, usize, f64)>,
    overloaded: usize,
    settled: usize,
    largest_overload_mw: f64,
}

/// One contingency's part of [`Screened`]
struct Screen {
    check: ContingencyCheck,
    candidate: Option<(usize, f64)>,
    overloaded: usize,
    settled: usize,
    largest_overload_mw: f64,
}

fn scopf_with(
    evaluator: &Evaluator,
    options: &DcScopfOptions,
    parallel: bool,
) -> Result<DcScopfSolution, PowerflowError> {
    let invalid = |option, reason| PowerflowError::InvalidOption { option, reason };
    if options.cuts_per_round == 0 {
        return Err(invalid("cuts_per_round", "it must be at least 1"));
    }
    if options.max_rounds == 0 {
        return Err(invalid("max_rounds", "it must be at least 1"));
    }
    if !(options.tolerance_mw >= 0.0 && options.tolerance_mw.is_finite()) {
        return Err(invalid("tolerance_mw", "it must be a nonnegative number"));
    }
    let instance = evaluator.instance();
    let case = &instance.case;
    let check = DcCheck::new(evaluator)?;
    let penalty = contingency_flow_penalty(instance.outages.len());
    let mut opf_options = options.opf.clone();
    opf_options.soft_limits = dc_scopf_soft_limits();
    let mut cuts: Vec<DcCut> = Vec::new();
    let mut rounds = Vec::new();
    // The last converged round: its model, solution, cuts and check
    let mut last: Option<(DcOpfModel, DcOpfSolution, Vec<DcCut>, Vec<ContingencyCheck>)> = None;
    let mut stop = DcScopfStop::RoundLimit;
    for round in 0..options.max_rounds {
        let started = Instant::now();
        opf_options.constraints = cuts.iter().map(|cut| cut.constraint.clone()).collect();
        let model = DcOpfModel::with_options(case, &opf_options)?;
        let warm = match &last {
            Some((from, previous, _, _)) if options.warm_start => {
                Some(model.map_start(case, from, case, &previous.solver)?)
            }
            _ => None,
        };
        let start = warm.as_ref().map_or(OpfStart::Cold, OpfStart::Mapped);
        let solution = model.solve_from(case, &opf_options, start)?;
        let solve_time = started.elapsed();
        if !solution.converged() {
            stop = DcScopfStop::NotConverged {
                round,
                status: solution.status,
                iterations: solution.iterations,
            };
            if last.is_none() {
                let checks = check.check(&solution.va_deg, &solution.pg_mw)?;
                last = Some((model, solution, cuts, checks));
            }
            break;
        }
        let started = Instant::now();
        let study = check.model.study(&DcOptions::default())?;
        let sensitivity = study.sensitivity(PtdfSlack::Reference)?;
        let screened = check.screen(
            &sensitivity,
            &solution.va_deg,
            &solution.pg_mw,
            &cuts,
            options.tolerance_mw,
            parallel,
        )?;
        let cut_penalty: f64 = (cuts.iter().zip(&solution.constraint_violation))
            .map(|(_, &violation)| priced(&penalty, violation))
            .fold(0.0, |total, price| total + price);
        let mut record = DcScopfRound {
            cuts: cuts.len(),
            generation_cost: solution.objective - solution.penalty,
            base_penalty: solution.penalty - cut_penalty,
            cut_penalty,
            largest_overload_mw: screened.largest_overload_mw,
            overloaded: screened.overloaded,
            settled: screened.settled,
            candidates: screened.candidates.len(),
            unchecked: (screened.checks.iter())
                .filter(|c| matches!(c, ContingencyCheck::Unchecked(_)))
                .count(),
            cuts_added: 0,
            cuts_remade: 0,
            iterations: solution.iterations,
            solve_time,
            check_time: Duration::ZERO,
        };
        let solved_with = cuts.clone();
        let last_round = round + 1 == options.max_rounds;
        if screened.candidates.is_empty() {
            stop = DcScopfStop::Secure;
        } else if !last_round {
            // The largest overloads first, the earlier contingency among equals
            let mut chosen = screened.candidates;
            chosen.sort_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(&b.0)));
            chosen.truncate(options.cuts_per_round);
            for (c, branch, _) in chosen {
                let constraint = check
                    .cut_with(&sensitivity, c, branch, &solution.pg_mw)?
                    .soft(penalty.clone());
                let cut = DcCut {
                    contingency: c,
                    branch,
                    constraint,
                };
                match (cuts.iter_mut()).find(|kept| (kept.contingency, kept.branch) == (c, branch))
                {
                    Some(kept) => {
                        *kept = cut;
                        record.cuts_remade += 1;
                    }
                    None => {
                        cuts.push(cut);
                        record.cuts_added += 1;
                    }
                }
            }
        }
        record.check_time = started.elapsed();
        rounds.push(record);
        last = Some((model, solution, solved_with, screened.checks));
        if stop == DcScopfStop::Secure || last_round {
            break;
        }
    }
    let (_, opf, cuts, check) = last.expect("round 0 ran");
    Ok(DcScopfSolution {
        opf,
        cuts,
        check,
        rounds,
        stop,
    })
}

/// The price of a violation `v` at `penalty`'s blocks, in turn
fn priced(penalty: &Penalty, v: f64) -> f64 {
    let mut left = v.max(0.0);
    let mut total = 0.0;
    for block in penalty.blocks() {
        let taken = left.min(block.size);
        total += taken * block.price;
        left -= taken;
        if left <= 0.0 {
            break;
        }
    }
    total
}

/// A cut's flow (MW) at the angles `va_deg` and outputs `pg_mw`: its terms' value plus the
/// constant its bounds carry, `rating − upper`
fn cut_flow(cut: &LinearConstraint, rating_mw: f64, va_deg: &[f64], pg_mw: &[f64]) -> f64 {
    let value: f64 = (cut.terms.iter())
        .map(|&(variable, a)| match variable {
            DcVariable::Va(i) => a * va_deg[i],
            DcVariable::Pg(k) => a * pg_mw[k],
        })
        .sum();
    value + rating_mw - cut.upper
}

impl DcCheck {
    /// Every contingency's check at `va_deg` and `pg_mw` with its candidate: its worst branch
    /// over `tolerance` (MW) whose pair isn't settled by one of `cuts`
    fn screen(
        &self,
        sensitivity: &crate::dc::DcSensitivity<'_>,
        va_deg: &[f64],
        pg_mw: &[f64],
        cuts: &[DcCut],
        tolerance: f64,
        parallel: bool,
    ) -> Result<Screened, PowerflowError> {
        let base = self.base_flows(va_deg, pg_mw)?;
        let mut by_contingency: Vec<Vec<&DcCut>> = vec![Vec::new(); self.contingencies.len()];
        for cut in cuts {
            by_contingency[cut.contingency].push(cut);
        }
        let contingencies: Vec<usize> = (0..self.contingencies.len()).collect();
        let one = |&c: &usize| -> Result<Screen, PowerflowError> {
            let flows = match self.flows(sensitivity, c, &base, pg_mw)? {
                PostOutage::Flows(flows) => flows,
                PostOutage::Unchecked(why) => {
                    return Ok(Screen {
                        check: ContingencyCheck::Unchecked(why),
                        candidate: None,
                        overloaded: 0,
                        settled: 0,
                        largest_overload_mw: 0.0,
                    });
                }
            };
            let outaged = &self.contingencies[c].branches;
            // The branches whose cut's flow is the check's
            let settled: Vec<usize> = (by_contingency[c].iter())
                .filter(|cut| {
                    let rating = self.ratings_mw[cut.branch];
                    let flow = cut_flow(&cut.constraint, rating, va_deg, pg_mw);
                    (flow - flows.pf_mw[cut.branch]).abs() <= tolerance
                })
                .map(|cut| cut.branch)
                .collect();
            let mut screen = Screen {
                check: ContingencyCheck::Checked(self.overloads(&flows, outaged)),
                candidate: None,
                overloaded: 0,
                settled: 0,
                largest_overload_mw: 0.0,
            };
            for &row in self.model.branch_rows() {
                if outaged.contains(&row) {
                    continue;
                }
                let excess = flows.pf_mw[row].abs() - self.ratings_mw[row];
                screen.largest_overload_mw = screen.largest_overload_mw.max(excess);
                if excess <= tolerance {
                    continue;
                }
                screen.overloaded += 1;
                if settled.contains(&row) {
                    screen.settled += 1;
                } else if screen.candidate.is_none_or(|(_, worst)| excess > worst) {
                    screen.candidate = Some((row, excess));
                }
            }
            Ok(screen)
        };
        let results: Vec<Result<Screen, PowerflowError>> = if parallel {
            crate::opf::batch::par_map(&contingencies, one)
        } else {
            contingencies.iter().map(one).collect()
        };
        let mut screened = Screened {
            checks: Vec::with_capacity(results.len()),
            candidates: Vec::new(),
            overloaded: 0,
            settled: 0,
            largest_overload_mw: 0.0,
        };
        for (c, result) in results.into_iter().enumerate() {
            let screen = result?;
            screened.checks.push(screen.check);
            if let Some((branch, excess)) = screen.candidate {
                screened.candidates.push((c, branch, excess));
            }
            screened.overloaded += screen.overloaded;
            screened.settled += screen.settled;
            screened.largest_overload_mw =
                screened.largest_overload_mw.max(screen.largest_overload_mw);
        }
        Ok(screened)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_violation_is_priced_block_by_block() {
        let penalty = Penalty::new([(2.0, 10.0), (3.0, 20.0), (f64::INFINITY, 100.0)]).unwrap();
        assert_eq!(priced(&penalty, 0.0), 0.0);
        assert_eq!(priced(&penalty, -1.0), 0.0);
        assert_eq!(priced(&penalty, 1.0), 10.0);
        assert_eq!(priced(&penalty, 4.0), 20.0 + 40.0);
        assert_eq!(priced(&penalty, 7.0), 20.0 + 60.0 + 200.0);
    }
}
