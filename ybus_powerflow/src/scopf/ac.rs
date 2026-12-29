//! The AC SCOPF of Challenge 1 (goal 3, phase S6 of `docs/ScopfChecklist.md`), [`ac_scopf`]: a
//! loop around one AC base case, tightened each round by what its contingencies' responses show.
//!
//! - **Round 0** is the AC OPF of the instance's case, as it is, and each contingency's
//!   response to it ([`respond_all`]). If that OPF fails, it's tried again with the voltage
//!   margin, whose points are all within the case's limits.
//! - **Each later round** solves the AC OPF again, tightened, answers every contingency from
//!   the new base case, and scores the solution by the competition's evaluator.
//! - **The answer is the best round's,** so it never scores worse than round 0's.
//!
//! It's a heuristic: a round can score worse than the last, and nothing says how far the best
//! is from optimal. Contingencies reach the OPF only as bounds and rows, so it stays about the
//! base case's size.
//!
//! **What's tightened:**
//!
//! - **Voltages,** by [`VoltageTargets`]: every bus's bounds by a margin from round 1 on, and
//!   soft targets at the buses that a response's power flow still takes past their emergency
//!   bounds, whether it was then held at them or discarded.
//! - **Branch flows,** by cuts. Each contingency's worst line and worst transformer, if over the
//!   rating by more than [`overload_mva`](AcScopfOptions::overload_mva), are candidates, those of
//!   a discarded response included, and each round cuts the
//!   [`cuts_per_round`](AcScopfOptions::cuts_per_round) largest that aren't cut yet.
//!
//! **A cut** is the pair's DC post-outage flow, on the generators' outputs
//! ([`DcCheck::output_cuts`]), kept under a limit by a soft row priced as the evaluator prices
//! the overload ([`contingency_flow_penalty`]). The AC loading isn't the DC flow, so the limit is
//! the rating less a **shift,** the loading of the contingency's response less the DC flow's
//! terms at the same base case, found again each round. A response that was discarded has no
//! loading to go by: its cuts keep the shift they had, or start from the DC flow itself. Every
//! cut is kept, but the OPF gets only those within [`near_limit`](AcScopfOptions::near_limit) of
//! their limits at the last base case, since the rest cost time and can stop it converging.
//!
//! **When a later OPF fails,** its fall-back included, it's tried once more without the round's new
//! cuts, which are dropped. If that fails too, or there were none, the loop stops with the best
//! round so far.

use std::time::{Duration, Instant};

use ybus_ipm::kkt::{KktFactorization, KktOrdering};
use ybus_ipm::solution::Status;

use super::dc::{CutForm, DcCheck};
use super::evaluation::{contingency_flow_penalty, CaseEvaluation, Evaluation, Evaluator};
use super::response::{respond_all, Fallback, ResponseSource, Responses};
use super::voltage::VoltageTargets;
use super::{OperatingPoint, ScopfSolution};
use crate::dc::{DcOptions, DcSensitivity, PtdfSlack};
use crate::opf::ac::{ac_opf_with_options, AcOpfOptions, AcOpfSolution, Penalty};
use crate::opf::{LinearConstraint, OpfSolver, OpfVariable};
use crate::powerflow_error::PowerflowError;

/// The loop's settings ([`ac_scopf`]). The defaults were settled by trials on Challenge 1's five
/// networks (item 6 of S6 in `docs/ScopfChecklist.md`): the stopping rule matters most, and no
/// other setting tried gained more than chance does on scenarios it wasn't picked on.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct AcScopfOptions {
    /// Each round's AC OPF settings. The loop sets its
    /// [`constraints`](AcOpfOptions::constraints), the cuts and voltage targets, whatever they
    /// hold here. By default [`AcOpfOptions::default`]'s, with MIPS factoring its KKT matrix by
    /// the pivoted LDLᵀ ordered by AMD in place of LU (7 to 9 times faster on GO Network 10),
    /// and the inertia correction on in its fall-back: without it, 8 OPFs with cuts failed over
    /// Network 03's 10 scenarios, and with it none.
    pub opf: AcOpfOptions,
    /// The margin (p.u.) inside every bus's voltage bounds, from round 1 on
    /// ([`VoltageTargets::new`]; by default 0.005)
    pub voltage_margin_pu: f64,
    /// The price of missing a voltage target ($/hr per p.u.; by default 1e5). It's only a
    /// setting: the solution's score has no part of it
    pub voltage_price: f64,
    /// The most pairs cut in a round, those with the largest overloads (by default 50)
    pub cuts_per_round: usize,
    /// The overload (MVA) past which a contingency's branch is a candidate for a cut (by
    /// default 0.1)
    pub overload_mva: f64,
    /// How near its limit a cut must be at the last base case for the OPF to be given it, as a
    /// fraction of the branch's rating (by default 0.1)
    pub near_limit: f64,
    /// The most rounds, round 0 included (by default 14)
    pub max_rounds: usize,
    /// The least fall in the best objective that counts as an improvement, as a fraction of it
    /// (by default 1e-3)
    pub min_improvement: f64,
    /// How many rounds in a row without an improvement end the loop (by default 5). Larger
    /// networks can go several rounds without one and then drop by a fifth or more, as a last
    /// discarded response is mended.
    pub stall_rounds: usize,
}

impl Default for AcScopfOptions {
    fn default() -> Self {
        let mut opf = AcOpfOptions::default();
        if let OpfSolver::Mips(mips) = &mut opf.solver {
            mips.kkt_factorization = KktFactorization::Ldlt;
            mips.kkt_ordering = KktOrdering::Amd;
        }
        if let Some(OpfSolver::Mehrotra(fallback)) = &mut opf.fallback {
            fallback.kkt_ordering = KktOrdering::Amd;
            fallback.inertia_correction = true;
        }
        AcScopfOptions {
            opf,
            voltage_margin_pu: 0.005,
            voltage_price: 1e5,
            cuts_per_round: 50,
            overload_mva: 0.1,
            near_limit: 0.1,
            max_rounds: 14,
            min_improvement: 1e-3,
            stall_rounds: 5,
        }
    }
}

/// Why the loop stopped.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum AcScopfStop {
    /// The last round's responses left nothing to tighten: no new cut, no voltage target
    /// moved, and no cut's limit lowered by more than
    /// [`overload_mva`](AcScopfOptions::overload_mva) while its branch is still overloaded
    NothingToTighten,
    /// The best objective hadn't improved enough for
    /// [`stall_rounds`](AcScopfOptions::stall_rounds) rounds
    NotImproving,
    /// [`max_rounds`](AcScopfOptions::max_rounds) rounds were solved
    RoundLimit,
    /// A round's AC OPF didn't converge, its fall-back and its retry without the round's new
    /// cuts included. If it was round 0, its retry with the voltage margin failed too, and the
    /// solution is the first try's all the same.
    NotConverged {
        /// The round
        round: usize,
        /// How its last solver ended
        status: Status,
        /// Its iterations
        iterations: usize,
    },
}

/// How many contingencies' responses came from where ([`ResponseSource`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct SourceCounts {
    /// The power flow's response
    pub power_flow: usize,
    /// Those of `power_flow` with a voltage held at its bound
    pub voltage_held: usize,
    /// Carried over, with no generator to respond
    pub no_participants: usize,
    /// Carried over, the power flow having failed
    pub failed: usize,
    /// Carried over, the power flow's response breaking a hard constraint
    pub infeasible: usize,
    /// Carried over, the power flow's response costing more
    pub costlier: usize,
}

impl SourceCounts {
    fn of(sources: &[ResponseSource]) -> SourceCounts {
        let mut counts = SourceCounts::default();
        for source in sources {
            if let ResponseSource::PowerFlow { voltage_held, .. } = source {
                counts.voltage_held += usize::from(*voltage_held > 0);
            }
            *match source {
                ResponseSource::PowerFlow { .. } => &mut counts.power_flow,
                ResponseSource::CarriedOver(why) => match why {
                    Fallback::NoParticipatingGenerators => &mut counts.no_participants,
                    Fallback::Failed(_) => &mut counts.failed,
                    Fallback::Infeasible { .. } => &mut counts.infeasible,
                    Fallback::Costlier { .. } => &mut counts.costlier,
                },
            } += 1;
        }
        counts
    }
}

/// One round's record: its AC OPF, its responses and score, and what they tighten.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct AcScopfRound {
    /// The solution's objective by the evaluator ($/hr)
    pub objective: f64,
    /// Its generators' cost ($/hr)
    pub cost: f64,
    /// Whether the evaluator finds it infeasible
    pub infeasible: bool,
    /// Where its responses came from
    pub sources: SourceCounts,
    /// The cuts the OPF was given, those near their limits
    pub cuts: usize,
    /// The buses with a voltage target in the OPF
    pub targets: usize,
    /// The OPF's iterations, its fall-back's if it fell back
    pub iterations: usize,
    /// Whether the OPF fell back to its second solver
    pub fell_back: bool,
    /// Whether the OPF had the voltage margin: in every round but round 0, and in round 0 if it
    /// failed without it
    pub margin: bool,
    /// How many new cuts were dropped, the OPF having failed with them: 0 if it didn't
    pub cuts_dropped: usize,
    /// The new cuts made from its responses, for the next round
    pub cuts_added: usize,
    /// The cuts already made whose limits its responses lowered, by more than the least
    /// overload, their branches still overloaded
    pub cuts_tightened: usize,
    /// The buses whose voltage targets its responses moved, for the next round
    pub targets_moved: usize,
    /// The time to build and solve the OPF, any retry included
    pub solve_time: Duration,
    /// The time to answer every contingency, score the solution and make the next cuts
    pub response_time: Duration,
}

/// The loop's result ([`ac_scopf`]).
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub struct AcScopfSolution {
    /// The best round's base case and every contingency's response
    pub solution: ScopfSolution,
    /// The evaluator's score of it
    pub evaluation: Evaluation,
    /// Where each response came from, by contingency
    pub sources: Vec<ResponseSource>,
    /// Which round it was
    pub best_round: usize,
    /// Every round's record, those that were scored
    pub rounds: Vec<AcScopfRound>,
    /// Why the loop stopped
    pub stop: AcScopfStop,
}

/// The AC SCOPF of `evaluator`'s instance by a loop around its base case (see the [module
/// documentation](self)).
///
/// Round 0's answer is the AC OPF's with each contingency's response, with nothing tightened, and
/// the solution is the best round's: a feasible one before an infeasible one, then the lower
/// objective, and the earlier of equals. It stops as [`AcScopfStop`] lists.
///
/// # Errors
///
/// [`PowerflowError::InvalidOption`] for no cuts per round, rounds or stalled rounds, or an
/// overload, nearness or improvement that isn't a nonnegative number; [`VoltageTargets::new`]'s
/// for the margin and price; and [`DcCheck::new`]'s, [`ac_opf_with_options`]'s and
/// [`respond_all`]'s.
pub fn ac_scopf(
    evaluator: &Evaluator,
    options: &AcScopfOptions,
) -> Result<AcScopfSolution, PowerflowError> {
    scopf_with(evaluator, options, respond_all)
}

/// [`ac_scopf`] with each round's responses in parallel (feature `rayon`), on rayon's current
/// pool: its result, bit for bit, but for the times. The OPF is solved serially.
///
/// # Errors
///
/// As [`ac_scopf`].
#[cfg(feature = "rayon")]
pub fn par_ac_scopf(
    evaluator: &Evaluator,
    options: &AcScopfOptions,
) -> Result<AcScopfSolution, PowerflowError> {
    scopf_with(evaluator, options, super::response::par_respond_all)
}

/// A cut the loop keeps (see the [module documentation](self))
#[derive(Clone, Debug, PartialEq)]
struct Cut {
    contingency: usize,
    /// The case branch row
    branch: usize,
    /// The DC flow's terms on the outputs
    terms: Vec<(OpfVariable, f64)>,
    /// 1.0 or −1.0: the DC flow's direction when the cut was made, the one it limits
    sign: f64,
    /// The branch's contingency rating (MVA)
    rating: f64,
    /// The loading (MVA) less the terms' value in the cut's direction
    shift: f64,
    /// Whether it was near its limit at the last base case, so the OPF gets it
    near: bool,
}

impl Cut {
    /// The cut of `constraint`, [`DcCheck::output_cuts`]'s for the pair, whose flow is its
    /// terms' value plus a constant its bounds carry, in the flow's direction at the outputs
    /// `pg_mw`, with the DC flow as its loading
    fn new(pair: (usize, usize), rating: f64, constraint: LinearConstraint, pg_mw: &[f64]) -> Cut {
        let constant = rating - constraint.upper;
        let sign = if value(&constraint.terms, pg_mw) + constant < 0.0 {
            -1.0
        } else {
            1.0
        };
        Cut {
            contingency: pair.0,
            branch: pair.1,
            terms: constraint.terms,
            sign,
            rating,
            shift: sign * constant,
            near: true,
        }
    }

    /// The most the terms may come to in the cut's direction (MW)
    fn limit(&self) -> f64 {
        self.rating - self.shift
    }

    /// Sets the shift for a response's `loading` (MVA) to the base outputs `pg_mw`
    fn calibrate(&mut self, loading: f64, pg_mw: &[f64]) {
        self.shift = loading - self.sign * value(&self.terms, pg_mw);
    }

    /// How far the terms at `pg_mw` are under the limit (MW), negative past it
    fn room(&self, pg_mw: &[f64]) -> f64 {
        self.limit() - self.sign * value(&self.terms, pg_mw)
    }

    /// The row the OPF takes, one-sided, at `penalty`
    fn constraint(&self, penalty: &Penalty) -> LinearConstraint {
        let (lower, upper) = if self.sign > 0.0 {
            (f64::NEG_INFINITY, self.limit())
        } else {
            (-self.limit(), f64::INFINITY)
        };
        LinearConstraint::new(self.terms.clone(), lower, upper).soft(penalty.clone())
    }
}

/// The value of terms on the outputs at `pg_mw`
fn value(terms: &[(OpfVariable, f64)], pg_mw: &[f64]) -> f64 {
    (terms.iter())
        .map(|&(variable, a)| match variable {
            OpfVariable::Pg(k) => a * pg_mw[k],
            _ => unreachable!("an output cut's terms are outputs"),
        })
        .sum()
}

/// Each contingency's worst line and worst transformer over its rating by more than
/// `overload_mva`, as `((contingency, branch row), overload in MVA)`, the largest first and the
/// earlier pair among equals. A discarded response's are its power flow's, which is what the cut
/// would have to change for it to stand.
fn candidates(
    responses: &Responses,
    base_mva: f64,
    overload_mva: f64,
) -> Vec<((usize, usize), f64)> {
    let mut found = Vec::new();
    for (c, source) in responses.sources.iter().enumerate() {
        let evaluation: &CaseEvaluation = match source {
            ResponseSource::PowerFlow { .. } => &responses.evaluations[c],
            ResponseSource::CarriedOver(
                Fallback::Infeasible { evaluation, .. } | Fallback::Costlier { evaluation },
            ) => evaluation,
            ResponseSource::CarriedOver(_) => continue,
        };
        let v = &evaluation.violations;
        for ends in [
            [v.line_from, v.line_to],
            [v.transformer_from, v.transformer_to],
        ] {
            // Both ends of one branch are one overload; two branches' are two
            let first = found.len();
            for end in ends {
                let overload = end.value * base_mva;
                let Some(branch) = end.row.filter(|_| overload > overload_mva) else {
                    continue;
                };
                let pair = (c, branch);
                match found[first..].iter_mut().find(|(kept, _)| *kept == pair) {
                    Some((_, kept)) => *kept = f64::max(*kept, overload),
                    None => found.push((pair, overload)),
                }
            }
        }
    }
    found.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    found
}

/// What the loop keeps from round to round for the cuts
struct Cuts<'a> {
    evaluator: &'a Evaluator<'a>,
    check: &'a DcCheck,
    sensitivity: &'a DcSensitivity<'a>,
    options: &'a AcScopfOptions,
    kept: Vec<Cut>,
    /// How many of `kept`, the last ones, were made from the last round's responses
    new: usize,
}

impl Cuts<'_> {
    /// Makes the next round's new cuts from `responses`, sets every cut's shift and nearness by
    /// them, and returns how many cuts are new and how many old ones it tightened
    fn update(&mut self, responses: &Responses) -> Result<(usize, usize), PowerflowError> {
        let case = &self.evaluator.instance().case;
        let base = &responses.solution.base;
        let candidates = candidates(responses, case.base_mva, self.options.overload_mva);
        let old = self.kept.len();
        let flows = self.check.base_flows(&base.va_deg, &base.pg_mw)?;
        for &((c, branch), _) in &candidates {
            if self.kept.len() - old == self.options.cuts_per_round {
                break;
            }
            let cut = |kept: &Cut| (kept.contingency, kept.branch) == (c, branch);
            if self.kept[..old].iter().any(cut) {
                continue;
            }
            let form = CutForm::Outputs(&flows);
            match (self.check).cut_with(self.sensitivity, c, branch, &base.pg_mw, form) {
                // A flow no output changes can't be cut
                Ok(constraint) if constraint.terms.is_empty() => {}
                Ok(constraint) => {
                    let rating = case.branch[branch].rate_c_mva;
                    let cut = Cut::new((c, branch), rating, constraint, &base.pg_mw);
                    self.kept.push(cut);
                }
                // The DC check can't say what the outage does, as where nobody can make up the
                //   lost output
                Err(PowerflowError::InvalidCut { .. }) => {}
                Err(error) => return Err(error),
            }
        }
        self.new = self.kept.len() - old;
        let mut tightened = 0;
        for (i, cut) in self.kept.iter_mut().enumerate() {
            let before = cut.limit();
            if let ResponseSource::PowerFlow { .. } = responses.sources[cut.contingency] {
                let point = &responses.solution.contingencies[cut.contingency].point;
                let loading = self.evaluator.contingency_loading(cut.branch, point);
                cut.calibrate(loading, &base.pg_mw);
            }
            cut.near = cut.room(&base.pg_mw) <= self.options.near_limit * cut.rating;
            let pair = (cut.contingency, cut.branch);
            if i < old
                && before - cut.limit() > self.options.overload_mva
                && candidates.iter().any(|(candidate, _)| *candidate == pair)
            {
                tightened += 1;
            }
        }
        Ok((self.new, tightened))
    }

    /// Drops the cuts made from the last round's responses, and returns how many
    fn drop_new(&mut self) -> usize {
        self.kept.truncate(self.kept.len() - self.new);
        self.new
    }

    /// The rows the OPF gets
    fn constraints<'c>(
        &'c self,
        penalty: &'c Penalty,
    ) -> impl Iterator<Item = LinearConstraint> + 'c {
        (self.kept.iter())
            .filter(|cut| cut.near)
            .map(|cut| cut.constraint(penalty))
    }
}

/// Counts the rounds since the best solution last improved enough
#[derive(Debug, Default)]
struct Stall {
    /// Whether the best was infeasible, and its objective, at the last improvement
    reference: Option<(bool, f64)>,
    rounds: usize,
}

impl Stall {
    /// Counts a round after which the best is infeasible or not, at an objective, and returns
    /// how many rounds there have been without an improvement: a fall of more than
    /// `min_improvement` of the objective, or the first feasible solution
    fn count(&mut self, best: (bool, f64), min_improvement: f64) -> usize {
        let improved = self.reference.is_none_or(|(infeasible, objective)| {
            (infeasible && !best.0) || objective - best.1 > min_improvement * objective.abs()
        });
        if improved {
            self.reference = Some(best);
            self.rounds = 0;
        } else {
            self.rounds += 1;
        }
        self.rounds
    }
}

/// Whether a solution scoring `a` is better than one scoring `b`
fn better(a: &Evaluation, b: &Evaluation) -> bool {
    match (a.infeasible, b.infeasible) {
        (false, true) => true,
        (true, false) => false,
        _ => a.objective < b.objective,
    }
}

fn check_options(options: &AcScopfOptions) -> Result<(), PowerflowError> {
    for (option, count) in [
        ("cuts_per_round", options.cuts_per_round),
        ("max_rounds", options.max_rounds),
        ("stall_rounds", options.stall_rounds),
    ] {
        if count == 0 {
            let reason = "it must be at least 1";
            return Err(PowerflowError::InvalidOption { option, reason });
        }
    }
    for (option, value) in [
        ("overload_mva", options.overload_mva),
        ("near_limit", options.near_limit),
        ("min_improvement", options.min_improvement),
    ] {
        if !(value >= 0.0 && value.is_finite()) {
            let reason = "it must be a nonnegative number";
            return Err(PowerflowError::InvalidOption { option, reason });
        }
    }
    Ok(())
}

fn scopf_with(
    evaluator: &Evaluator,
    options: &AcScopfOptions,
    respond_all: impl Fn(&Evaluator, OperatingPoint) -> Result<Responses, PowerflowError>,
) -> Result<AcScopfSolution, PowerflowError> {
    check_options(options)?;
    let instance = evaluator.instance();
    let penalty = contingency_flow_penalty(instance.outages.len());
    let mut targets = VoltageTargets::new(
        &instance.case,
        options.voltage_margin_pu,
        options.voltage_price,
    )?;
    let mut tightened_case = instance.case.clone();
    targets.set_bounds(&mut tightened_case)?;
    let check = DcCheck::new(evaluator)?;
    let study = check.model().study(&DcOptions::default())?;
    let sensitivity = study.sensitivity(PtdfSlack::Reference)?;
    let mut cuts = Cuts {
        evaluator,
        check: &check,
        sensitivity: &sensitivity,
        options,
        kept: Vec::new(),
        new: 0,
    };
    let mut opf = options.opf.clone();
    let mut solve = |cuts: &Cuts, targets: &VoltageTargets, margin: bool| {
        opf.constraints = targets.constraints();
        opf.constraints.extend(cuts.constraints(&penalty));
        let case = if margin {
            &tightened_case
        } else {
            &instance.case
        };
        ac_opf_with_options(case, &opf)
    };
    let mut rounds: Vec<AcScopfRound> = Vec::new();
    // The best round so far: its number, responses and score
    let mut best: Option<(usize, Responses, Evaluation)> = None;
    let mut stall = Stall::default();
    let mut stop = AcScopfStop::RoundLimit;
    for round in 0..options.max_rounds {
        let started = Instant::now();
        let mut margin = round > 0;
        let mut solution: AcOpfSolution = solve(&cuts, &targets, margin)?;
        let mut cuts_dropped = 0;
        if !solution.converged() && cuts.new > 0 {
            cuts_dropped = cuts.drop_new();
            solution = solve(&cuts, &targets, margin)?;
        }
        if !solution.converged() && round == 0 && options.voltage_margin_pu > 0.0 {
            // The margin's points are the case's too, and can be easier to find
            let tightened = solve(&cuts, &targets, true)?;
            if tightened.converged() {
                (solution, margin) = (tightened, true);
            }
        }
        let solve_time = started.elapsed();
        let failed = !solution.converged();
        if failed {
            stop = AcScopfStop::NotConverged {
                round,
                status: solution.status,
                iterations: solution.iterations,
            };
            if round > 0 {
                break;
            }
        }
        let started = Instant::now();
        let near = cuts.kept.iter().filter(|cut| cut.near).count();
        let responses = respond_all(evaluator, OperatingPoint::from_ac_opf(instance, &solution)?)?;
        let evaluation = evaluator.evaluate(&responses.solution)?;
        let mut record = AcScopfRound {
            objective: evaluation.objective,
            cost: evaluation.cost,
            infeasible: evaluation.infeasible,
            sources: SourceCounts::of(&responses.sources),
            cuts: near,
            targets: targets.len(),
            iterations: solution.iterations,
            fell_back: solution.first_attempt.is_some(),
            margin,
            cuts_dropped,
            cuts_added: 0,
            cuts_tightened: 0,
            targets_moved: 0,
            solve_time,
            response_time: Duration::ZERO,
        };
        let is_better = (best.as_ref()).is_none_or(|(_, _, score)| better(&evaluation, score));
        let score = match &best {
            Some((_, _, score)) if !is_better => score,
            _ => &evaluation,
        };
        let score = (score.infeasible, score.objective);
        let stalled = stall.count(score, options.min_improvement) >= options.stall_rounds;
        let mut done = failed;
        if !done {
            (record.cuts_added, record.cuts_tightened) = cuts.update(&responses)?;
            // Without the margin yet, which may be all the voltages need
            let untried_margin = !margin
                && options.voltage_margin_pu > 0.0
                && record.sources.infeasible + record.sources.voltage_held > 0;
            if !untried_margin {
                record.targets_moved = targets.tighten(&responses)?;
            }
            let nothing = !untried_margin
                && record.cuts_added + record.cuts_tightened + record.targets_moved == 0;
            if nothing {
                stop = AcScopfStop::NothingToTighten;
            } else if stalled {
                stop = AcScopfStop::NotImproving;
            }
            done = nothing || stalled;
        }
        record.response_time = started.elapsed();
        rounds.push(record);
        if is_better {
            best = Some((round, responses, evaluation));
        }
        if done {
            break;
        }
    }
    let (best_round, responses, evaluation) = best.expect("round 0 was scored");
    Ok(AcScopfSolution {
        solution: responses.solution,
        evaluation,
        sources: responses.sources,
        best_round,
        rounds,
        stop,
    })
}

#[cfg(test)]
mod tests {
    use super::super::evaluation::{Violation, Violations};
    use super::super::ContingencySolution;
    use super::*;

    /// A pair's DC flow `2·p0 − p1 + constant` within ±`rating`, as `output_cuts` bounds it
    fn row(rating: f64, constant: f64) -> LinearConstraint {
        let terms = [(OpfVariable::Pg(0), 2.0), (OpfVariable::Pg(1), -1.0)];
        LinearConstraint::new(terms, -rating - constant, rating - constant)
    }

    #[test]
    fn a_cut_s_limit_is_the_rating_less_the_shift_in_the_flow_s_direction() {
        let penalty = contingency_flow_penalty(1);
        // 2·30 − 10 + 5 = 55 of 60 MW: the terms may reach 55, 5 more than they are
        let mut cut = Cut::new((3, 7), 60.0, row(60.0, 5.0), &[30.0, 10.0]);
        assert_eq!((cut.contingency, cut.branch, cut.sign), (3, 7, 1.0));
        assert_eq!((cut.limit(), cut.room(&[30.0, 10.0])), (55.0, 5.0));
        // An AC loading of 58 MVA leaves 2, a limit of 52
        cut.calibrate(58.0, &[30.0, 10.0]);
        assert_eq!((cut.limit(), cut.room(&[30.0, 10.0])), (52.0, 2.0));
        let soft = cut.constraint(&penalty);
        assert_eq!((soft.lower, soft.upper), (f64::NEG_INFINITY, 52.0));
        assert_eq!(soft.penalty, Some(penalty.clone()));
        // The other way, −(2·10 − 80) − 5 = 55 of 60 MW: they may fall to −65
        let mut cut = Cut::new((3, 7), 60.0, row(60.0, 5.0), &[10.0, 80.0]);
        assert_eq!((cut.sign, cut.limit()), (-1.0, 65.0));
        assert_eq!(cut.room(&[10.0, 80.0]), 5.0);
        cut.calibrate(63.0, &[10.0, 80.0]);
        assert_eq!((cut.limit(), cut.room(&[10.0, 80.0])), (57.0, -3.0));
        let soft = cut.constraint(&penalty);
        assert_eq!((soft.lower, soft.upper), (-57.0, f64::INFINITY));
    }

    fn evaluation(violations: Violations) -> CaseEvaluation {
        CaseEvaluation {
            penalty: 0.0,
            infeasible: false,
            violations,
        }
    }

    fn violations() -> Violations {
        let none = Violation::NONE;
        Violations {
            vm_max: none,
            vm_min: none,
            bs_max: none,
            bs_min: none,
            pg_max: none,
            pg_min: none,
            qg_max: none,
            qg_min: none,
            pvpq_under: none,
            pvpq_over: none,
            p_balance: none,
            q_balance: none,
            line_from: none,
            line_to: none,
            transformer_from: none,
            transformer_to: none,
        }
    }

    #[test]
    fn candidates_are_each_contingency_s_worst_line_and_transformer_largest_first() {
        let over = |row, value| Violation {
            value,
            row: Some(row),
        };
        // Both ends of line 1, the to end worse, and transformer 5
        let mut stands = violations();
        (stands.line_from, stands.line_to) = (over(1, 0.02), over(1, 0.03));
        stands.transformer_to = over(5, 0.04);
        // Discarded, its ends' worst lines not the same
        let mut discarded = violations();
        (discarded.line_from, discarded.line_to) = (over(2, 0.03), over(1, 0.05));
        // Costlier, over by exactly the least that counts, and one failed
        let mut costlier = violations();
        costlier.line_from = over(2, 0.0009765625);
        let carried = |why| ResponseSource::CarriedOver(why);
        let none = || evaluation(violations());
        let responses = Responses {
            solution: ScopfSolution::new(
                OperatingPoint::new(0, 0),
                Vec::<ContingencySolution>::new(),
            ),
            sources: vec![
                ResponseSource::PowerFlow {
                    iterations: 1,
                    imbalance_mw: 0.0,
                    voltage_held: 0,
                    voltage_excess: vec![],
                },
                carried(Fallback::Infeasible {
                    evaluation: Box::new(evaluation(discarded)),
                    voltage_excess: vec![],
                }),
                carried(Fallback::Costlier {
                    evaluation: Box::new(evaluation(costlier)),
                }),
                carried(Fallback::NoParticipatingGenerators),
            ],
            evaluations: vec![evaluation(stands), none(), none(), none()],
        };
        let found = candidates(&responses, 128.0, 0.125);
        let expected = [
            ((1, 1), 6.4),
            ((0, 5), 5.12),
            ((0, 1), 3.84),
            ((1, 2), 3.84),
        ];
        assert_eq!(found, expected);
        let counts = SourceCounts::of(&responses.sources);
        assert_eq!(
            (counts.power_flow, counts.infeasible, counts.costlier),
            (1, 1, 1)
        );
        assert_eq!((counts.no_participants, counts.failed), (1, 0));
        // With a lower threshold, the costlier one's too
        assert_eq!(candidates(&responses, 128.0, 0.1).len(), 5);
    }

    #[test]
    fn a_stall_is_counted_from_the_last_improvement_worth_the_name() {
        let mut stall = Stall::default();
        // An infeasible first, then a feasible one, dearer: an improvement
        assert_eq!(stall.count((true, 90.0), 0.01), 0);
        assert_eq!(stall.count((false, 100.0), 0.01), 0);
        // Small falls count together: 99.5, then 98.9
        assert_eq!(stall.count((false, 99.5), 0.01), 1);
        assert_eq!(stall.count((false, 98.9), 0.01), 0);
        assert_eq!(stall.count((false, 98.9), 0.01), 1);
        assert_eq!(stall.count((false, 98.9), 0.01), 2);
        // Below zero, 1% of the size
        let mut stall = Stall::default();
        assert_eq!(stall.count((false, -100.0), 0.01), 0);
        assert_eq!(stall.count((false, -100.5), 0.01), 1);
        assert_eq!(stall.count((false, -102.0), 0.01), 0);
    }

    #[test]
    fn a_feasible_answer_is_better_than_any_infeasible_one() {
        let score = |infeasible, objective| Evaluation {
            objective,
            cost: 0.0,
            penalty: 0.0,
            infeasible,
            max_soft_violation: 0.0,
            max_hard_violation: 0.0,
            base: evaluation(violations()),
            contingencies: vec![],
        };
        assert!(better(&score(false, 9.0), &score(true, 1.0)));
        assert!(!better(&score(true, 1.0), &score(false, 9.0)));
        assert!(better(&score(false, 1.0), &score(false, 9.0)));
        assert!(better(&score(true, 1.0), &score(true, 9.0)));
        assert!(!better(&score(false, 1.0), &score(false, 1.0)));
    }
}
