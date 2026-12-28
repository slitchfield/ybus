//! The competition's scoring of a solution (the formulation's F.1), ported from its evaluator,
//! `evaluation.py` (`GOCompetition/Evaluation` at `6449d3c`), whose behaviour it follows where
//! the formulation document differs.
//!
//! The evaluator doesn't solve anything. Given a solution, it recomputes each branch's flows
//! from the voltages, then prices each soft constraint's residual and checks the hard
//! constraints, in the base case and in each contingency:
//!
//! - **Soft constraints** are each bus's real and reactive power balance, each line's current
//!   rating (as `|S| ≤ R·v` at each end) and each transformer's power rating. Their residuals
//!   are priced in Table 50's three blocks, [`PENALTY_BLOCKS_MVA`] at [`PENALTY_PRICES`], the
//!   same for real, reactive and apparent power. A branch is priced on the larger of its two
//!   ends.
//! - **Hard constraints** are the bus voltages, the switched shunt susceptances, the generator
//!   outputs, and in a contingency, the PV/PQ conditions. One violated by more than
//!   [`HARD_TOLERANCE`] makes the solution infeasible.
//! - **In a contingency**, the generators' real outputs aren't the solution's: they're
//!   recomputed from `Δ_k` ([`Evaluator::contingency_real_power`]). Their bounds aren't
//!   checked there, since the recomputation keeps to them.
//! - **The objective** is the generators' cost, plus [`BASE_CASE_WEIGHT`] times the base
//!   case's penalty, plus `1 - BASE_CASE_WEIGHT` times the contingencies' mean penalty.
//!
//! **Units.** Violations are in per unit, as the evaluator reports them: voltages in p.u. and
//! powers in p.u. on the case's MVA base. Costs and penalties are in $/h.
//!
//! **Where `evaluation.py` differs from the formulation document:**
//! - **Participating generators:** a contingency's participating generators are the
//!   in-service generators in the areas it touches (its generator's bus's area, or both of its
//!   branch's buses' areas). A contingency with no event has none.
//! - **Costs** come from `case.rop`'s tables, extending the first and last segments past the
//!   table's ends. Repeated `p` points are dropped, the first kept, though `case.rop`'s reader
//!   refuses them, so only a `case.gencost` set otherwise has them.
//! - **Out-of-service elements** are kept with zero admittance, limits and outputs, so a value
//!   given for one, such as a generator's output, is scored against limits of 0.

use std::collections::HashMap;
use std::f64::consts::PI;

use super::{ContingencySolution, OperatingPoint, ScopfSolution};
use crate::case::go::GoInstance;
use crate::case::GenCost;
use crate::opf::ac::{Penalty, SoftLimits};
use crate::powerflow_error::PowerflowError;

/// The sizes of Table 50's first two penalty blocks (MW, MVAr or MVA); the third is unbounded.
/// They're sizes, not breakpoints: the first 2 MW of a residual are priced at the first price,
/// the next 50 at the second, and the rest, past 52 MW, at the third.
/// `evaluation.py`'s `penalty_block_pow_*_max`, the same for real, reactive and apparent power.
pub const PENALTY_BLOCKS_MVA: [f64; 2] = [2.0, 50.0];
/// Table 50's prices of the three penalty blocks ($/MW-h, $/MVAr-h or $/MVA-h),
/// `evaluation.py`'s `penalty_block_pow_*_coeff`.
pub const PENALTY_PRICES: [f64; 3] = [1000.0, 5000.0, 1_000_000.0];
/// δ, the base case's weight in the objective, `evaluation.py`'s `base_case_penalty_weight`
pub const BASE_CASE_WEIGHT: f64 = 0.5;
/// The tolerance on the hard constraints (p.u.), `evaluation.py`'s `hard_constr_tol`
pub const HARD_TOLERANCE: f64 = 1e-4;

/// Challenge 1's soft limits for the base case, for
/// [`AcOpfOptions::soft_limits`](crate::opf::ac::AcOpfOptions::soft_limits): every bus's real
/// and reactive balance and every branch's flow limit, each priced by Table 50's blocks
/// ([`PENALTY_BLOCKS_MVA`], then unbounded, at [`PENALTY_PRICES`]) weighted by δ
/// ([`BASE_CASE_WEIGHT`]), as the base case's penalty enters the objective. An AC OPF of a
/// [`GoInstance::case`] with them minimises the generation cost plus the base case's penalty,
/// as [`evaluate`] scores them. They are the same for every instance.
pub fn base_case_soft_limits() -> SoftLimits {
    let [first, second] = PENALTY_BLOCKS_MVA;
    let sizes = [first, second, f64::INFINITY];
    let blocks = sizes
        .into_iter()
        .zip(PENALTY_PRICES.map(|price| BASE_CASE_WEIGHT * price));
    let table = Penalty::new(blocks).expect("Table 50 is convex");
    SoftLimits {
        p_balance: Some(table.clone()),
        q_balance: Some(table.clone()),
        flow: Some(table),
    }
}

/// The price of one contingency's flow over a branch's rating, for a cut
/// ([`DcCheck::cut`](super::dc::DcCheck::cut)) made soft with
/// [`LinearConstraint::soft`](crate::opf::LinearConstraint::soft): Table 50's blocks
/// ([`PENALTY_BLOCKS_MVA`], then unbounded, at [`PENALTY_PRICES`]) weighted by
/// `(1 − δ)/max(1, K)` ([`BASE_CASE_WEIGHT`]), as one of `contingencies` (`K`) contingencies'
/// penalty enters the objective. The evaluator prices a branch once, on the larger of its
/// ends' excesses, so one cut per branch and contingency.
pub fn contingency_flow_penalty(contingencies: usize) -> Penalty {
    let [first, second] = PENALTY_BLOCKS_MVA;
    let weight = (1.0 - BASE_CASE_WEIGHT) / f64::max(1.0, contingencies as f64);
    let blocks = [first, second, f64::INFINITY]
        .into_iter()
        .zip(PENALTY_PRICES.map(|price| weight * price));
    Penalty::new(blocks).expect("Table 50 is convex")
}

/// The largest violation of one kind of constraint, and where it is.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Violation {
    /// The violation (p.u.), 0.0 if there is none
    pub value: f64,
    /// The row of the element with the largest violation, the first of equal ones, so the
    /// first row when there's no violation (as `evaluation.py`'s `extra_max` gives it). Bus rows
    /// for buses, generator rows for generators, and case branch rows for lines and
    /// transformers (lines first, so transformer `t` is row `raw.lines.len() + t`). `None`
    /// when there are no such elements, or the kind isn't evaluated, as the generators' real
    /// power bounds in a contingency and the PV/PQ conditions in the base case aren't.
    pub row: Option<usize>,
}

impl Violation {
    /// No violation, nowhere: a kind of constraint that isn't evaluated
    pub(super) const NONE: Violation = Violation {
        value: 0.0,
        row: None,
    };

    /// The largest of `values`, at the first row with it
    fn largest(values: &[f64], offset: usize) -> Violation {
        let mut largest = Violation::NONE;
        for (row, &value) in values.iter().enumerate() {
            if largest.row.is_none() || value > largest.value {
                largest = Violation {
                    value,
                    row: Some(offset + row),
                };
            }
        }
        largest
    }
}

/// The largest violation of each kind of constraint in the base case or a contingency, as
/// `evaluation.py`'s detail file lists them.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Violations {
    /// Bus voltage magnitude above its maximum (hard)
    pub vm_max: Violation,
    /// Bus voltage magnitude below its minimum (hard)
    pub vm_min: Violation,
    /// Switched shunt susceptance above its maximum, by bus (hard)
    pub bs_max: Violation,
    /// Switched shunt susceptance below its minimum, by bus (hard)
    pub bs_min: Violation,
    /// Real power imbalance at a bus (soft)
    pub p_balance: Violation,
    /// Reactive power imbalance at a bus (soft)
    pub q_balance: Violation,
    /// Generator real power above its maximum (hard; the base case only)
    pub pg_max: Violation,
    /// Generator real power below its minimum (hard; the base case only)
    pub pg_min: Violation,
    /// Generator reactive power above its maximum (hard)
    pub qg_max: Violation,
    /// Generator reactive power below its minimum (hard)
    pub qg_min: Violation,
    /// The first PV/PQ condition: the generator's bus voltage fell, but its reactive power
    /// isn't at its maximum (hard; contingencies only)
    pub pvpq_under: Violation,
    /// The second PV/PQ condition: the generator's bus voltage rose, but its reactive power
    /// isn't at its minimum (hard; contingencies only)
    pub pvpq_over: Violation,
    /// A line's flow at its from end over its rating (soft)
    pub line_from: Violation,
    /// A line's flow at its to end over its rating (soft)
    pub line_to: Violation,
    /// A transformer's flow at its from end over its rating (soft)
    pub transformer_from: Violation,
    /// A transformer's flow at its to end over its rating (soft)
    pub transformer_to: Violation,
}

impl Violations {
    /// The largest violation of a soft constraint, which the penalty prices
    /// (`evaluation.py`'s `max_obj_viol`)
    pub fn max_soft(&self) -> f64 {
        [
            self.p_balance,
            self.q_balance,
            self.line_from,
            self.line_to,
            self.transformer_from,
            self.transformer_to,
        ]
        .iter()
        .fold(0.0, |max, v| f64::max(max, v.value))
    }

    /// The largest violation of a hard constraint (`evaluation.py`'s `max_nonobj_viol`)
    pub fn max_hard(&self) -> f64 {
        [
            self.vm_max,
            self.vm_min,
            self.bs_max,
            self.bs_min,
            self.pg_max,
            self.pg_min,
            self.qg_max,
            self.qg_min,
            self.pvpq_under,
            self.pvpq_over,
        ]
        .iter()
        .fold(0.0, |max, v| f64::max(max, v.value))
    }
}

/// The base case's or one contingency's evaluation: a row of `evaluation.py`'s detail file.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct CaseEvaluation {
    /// The penalty ($/h), weighted as it enters the objective: by [`BASE_CASE_WEIGHT`] in the
    /// base case, and by `(1 - BASE_CASE_WEIGHT) / K` in each of `K` contingencies
    pub penalty: f64,
    /// Whether a hard constraint is violated by more than [`HARD_TOLERANCE`]
    pub infeasible: bool,
    /// The largest violation of each kind
    pub violations: Violations,
}

/// A solution's evaluation: `evaluation.py`'s result, and its detail file's rows.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Evaluation {
    /// The objective ($/h): the cost plus the penalty
    pub objective: f64,
    /// The base case's generator cost ($/h)
    pub cost: f64,
    /// The weighted penalties of the base case and the contingencies ($/h), as
    /// `objective - cost`, which is how `evaluation.py` reports it
    pub penalty: f64,
    /// Whether the base case or any contingency is infeasible
    pub infeasible: bool,
    /// The largest violation of a soft constraint anywhere (p.u.)
    pub max_soft_violation: f64,
    /// The largest violation of a hard constraint anywhere (p.u.)
    pub max_hard_violation: f64,
    /// The base case
    pub base: CaseEvaluation,
    /// Each contingency, in the instance's order
    pub contingencies: Vec<CaseEvaluation>,
}

impl Evaluation {
    /// The competition's score of a scenario (F.2), given its `c_slack`
    /// ([`Evaluator::c_slack`]): `c_slack` if the solution is infeasible, and otherwise the
    /// smaller of its objective and `c_slack`. Lower is better.
    pub fn score(&self, c_slack: f64) -> f64 {
        if self.infeasible {
            c_slack
        } else {
            self.objective.min(c_slack)
        }
    }
}

/// Scores `solution` of `instance`, as [`Evaluator::evaluate`] does.
///
/// # Errors
///
/// As [`Evaluator::new`] and [`Evaluator::evaluate`].
pub fn evaluate(
    instance: &GoInstance,
    solution: &ScopfSolution,
) -> Result<Evaluation, PowerflowError> {
    Evaluator::new(instance)?.evaluate(solution)
}

/// A generator's data, in p.u., zero where it's out of service
#[derive(Debug)]
struct Generator {
    bus: usize,
    in_service: bool,
    pmax: f64,
    pmin: f64,
    qmax: f64,
    qmin: f64,
    /// Its participation factor
    alpha: f64,
    /// Its cost table's points, `p` in p.u. and strictly increasing
    cost: Vec<(f64, f64)>,
}

/// A generator taking part in a contingency's real power response (`Evaluator::real_power_response`),
/// its output `max(pmin, min(pmax, p + α·Δ))`
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Participant {
    /// Its generator row
    pub(crate) row: usize,
    /// Its bus row
    pub(crate) bus: usize,
    /// Its participation factor
    pub(crate) alpha: f64,
    /// Its limits (MW)
    pub(crate) pmin_mw: f64,
    pub(crate) pmax_mw: f64,
}

/// A branch's data, in p.u.: a line's or a transformer's
#[derive(Debug)]
struct Branch {
    from: usize,
    to: usize,
    /// The series conductance and susceptance, 0 out of service
    g: f64,
    b: f64,
    /// A line's: its series susceptance plus half its charging. A transformer's: its
    /// magnetizing conductance and susceptance, `gm` and `bm`
    b_total: f64,
    gm: f64,
    bm: f64,
    /// A transformer's ratio and shift (rad); 1 and 0 for a line
    tap: f64,
    shift: f64,
    rate: f64,
    rate_c: f64,
}

/// A point in p.u., angles in radians
struct Point {
    vm: Vec<f64>,
    va: Vec<f64>,
    bs: Vec<f64>,
    pg: Vec<f64>,
    qg: Vec<f64>,
}

/// A network state's soft residuals, before they're priced
struct Residuals {
    p_balance: Vec<f64>,
    q_balance: Vec<f64>,
    line_from: Vec<f64>,
    line_to: Vec<f64>,
    transformer_from: Vec<f64>,
    transformer_to: Vec<f64>,
}

/// The competition's evaluator for one instance, its data set up once for any number of
/// solutions.
#[derive(Debug)]
pub struct Evaluator<'a> {
    instance: &'a GoInstance,
    base_mva: f64,
    vmax: Vec<f64>,
    vmin: Vec<f64>,
    emax: Vec<f64>,
    emin: Vec<f64>,
    /// Each bus's constant load and fixed shunt admittance, summed, in service only
    load_p: Vec<f64>,
    load_q: Vec<f64>,
    shunt_g: Vec<f64>,
    shunt_b: Vec<f64>,
    /// Each bus's switched shunt susceptance range, 0 where it has none
    bs_max: Vec<f64>,
    bs_min: Vec<f64>,
    generators: Vec<Generator>,
    lines: Vec<Branch>,
    transformers: Vec<Branch>,
    /// The generators in each area
    area_generators: HashMap<usize, Vec<usize>>,
    /// The penalty blocks in p.u., and their prices per p.u.
    blocks: [f64; 2],
    prices: [f64; 3],
}

impl<'a> Evaluator<'a> {
    /// Sets up the evaluation of `instance`'s solutions, as `evaluation.py`'s `set_data` does.
    ///
    /// # Errors
    ///
    /// - [`PowerflowError::MissingField`] (`gencost`) if the instance's case has no costs.
    /// - [`PowerflowError::UnsupportedCost`] for a generator whose cost isn't piecewise
    ///   linear, or whose table has fewer than two distinct points, or points out of order:
    ///   `evaluation.py` assumes neither happens.
    pub fn new(instance: &'a GoInstance) -> Result<Evaluator<'a>, PowerflowError> {
        let raw = &instance.raw;
        let base_mva = raw.sbase_mva;
        let buses = raw.buses.len();
        let rows = |bus: usize| {
            instance
                .keys
                .bus_row(bus)
                .expect("to_case checks each element's bus")
        };

        let mut load_p = vec![0.0; buses];
        let mut load_q = vec![0.0; buses];
        for load in &raw.loads {
            let status = f64::from(u8::from(load.status));
            load_p[rows(load.bus_label)] += load.pl_mw / base_mva * status;
            load_q[rows(load.bus_label)] += load.ql_mvar / base_mva * status;
        }
        let mut shunt_g = vec![0.0; buses];
        let mut shunt_b = vec![0.0; buses];
        for shunt in &raw.fixed_shunts {
            let status = f64::from(u8::from(shunt.status));
            shunt_g[rows(shunt.bus_label)] += shunt.gl_mw / base_mva * status;
            shunt_b[rows(shunt.bus_label)] += shunt.bl_mvar / base_mva * status;
        }
        let mut bs_max = vec![0.0; buses];
        let mut bs_min = vec![0.0; buses];
        for shunt in &raw.switched_shunts {
            let (mut max, mut min) = (0.0, 0.0);
            if shunt.status {
                // set_data_swsh_params: the blocks up to the first with no steps or no
                // susceptance
                for &(steps, b) in &shunt.blocks {
                    if steps == 0 || b == 0.0 {
                        break;
                    }
                    if b < 0.0 {
                        min += f64::from(steps) * b / base_mva;
                    } else {
                        max += f64::from(steps) * b / base_mva;
                    }
                }
            }
            bs_max[rows(shunt.bus_label)] += max;
            bs_min[rows(shunt.bus_label)] += min;
        }

        let costs = instance
            .case
            .gencost
            .as_ref()
            .ok_or(PowerflowError::MissingField { field: "gencost" })?;
        let mut generators = Vec::with_capacity(raw.generators.len());
        let mut area_generators: HashMap<usize, Vec<usize>> = HashMap::new();
        for (k, g) in raw.generators.iter().enumerate() {
            let status = f64::from(u8::from(g.status));
            let bus = rows(g.bus_label);
            area_generators
                .entry(raw.buses[bus].area)
                .or_default()
                .push(k);
            generators.push(Generator {
                bus,
                in_service: g.status,
                pmax: g.pt_mw / base_mva * status,
                pmin: g.pb_mw / base_mva * status,
                qmax: g.qt_mvar / base_mva * status,
                qmin: g.qb_mvar / base_mva * status,
                alpha: instance.participation_factors[k] * status,
                cost: cost_points(costs.get(k), k, base_mva)?,
            });
        }

        let lines = raw
            .lines
            .iter()
            .map(|line| {
                let status = f64::from(u8::from(line.status));
                let z2 = line.r_pu.powi(2) + line.x_pu.powi(2);
                let (g, b) = (line.r_pu / z2 * status, -line.x_pu / z2 * status);
                Branch {
                    from: rows(line.from_label),
                    to: rows(line.to_label),
                    g,
                    b,
                    b_total: b + 0.5 * (line.b_pu * status),
                    gm: 0.0,
                    bm: 0.0,
                    tap: 1.0,
                    shift: 0.0,
                    rate: line.rate_a_mva / base_mva,
                    rate_c: line.rate_c_mva / base_mva,
                }
            })
            .collect();
        let transformers = raw
            .transformers
            .iter()
            .map(|t| {
                let status = f64::from(u8::from(t.status));
                let z2 = t.r12_pu.powi(2) + t.x12_pu.powi(2);
                Branch {
                    from: rows(t.from_label),
                    to: rows(t.to_label),
                    g: t.r12_pu / z2 * status,
                    b: -t.x12_pu / z2 * status,
                    b_total: 0.0,
                    gm: t.mag1_pu * status,
                    bm: t.mag2_pu * status,
                    tap: if t.status { t.windv1 / t.windv2 } else { 1.0 },
                    shift: t.ang1_deg * PI / 180.0 * status,
                    rate: t.rata1_mva / base_mva,
                    rate_c: t.ratc1_mva / base_mva,
                }
            })
            .collect();

        Ok(Evaluator {
            instance,
            base_mva,
            vmax: raw.buses.iter().map(|b| b.nvhi_pu).collect(),
            vmin: raw.buses.iter().map(|b| b.nvlo_pu).collect(),
            emax: raw.buses.iter().map(|b| b.evhi_pu).collect(),
            emin: raw.buses.iter().map(|b| b.evlo_pu).collect(),
            load_p,
            load_q,
            shunt_g,
            shunt_b,
            bs_max,
            bs_min,
            generators,
            lines,
            transformers,
            area_generators,
            blocks: PENALTY_BLOCKS_MVA.map(|b| b / base_mva),
            prices: PENALTY_PRICES.map(|c| c * base_mva),
        })
    }

    /// Scores `solution`: the base case, then each contingency in the instance's order, as
    /// `evaluation.py`'s `run` does.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] if `solution` doesn't fit the instance
    /// ([`ScopfSolution::check`]).
    pub fn evaluate(&self, solution: &ScopfSolution) -> Result<Evaluation, PowerflowError> {
        solution.check(self.instance)?;
        let base_point = self.point(&solution.base);
        let cost = self.cost(&base_point.pg);
        let base = self.base_case(&base_point);
        let mut objective = cost + base.penalty;
        let mut infeasible = base.infeasible;
        let mut max_soft = base.violations.max_soft();
        let mut max_hard = base.violations.max_hard();
        let mut contingencies = Vec::with_capacity(solution.contingencies.len());
        for (c, response) in solution.contingencies.iter().enumerate() {
            let evaluation = self.contingency(c, &base_point, response);
            objective += evaluation.penalty;
            infeasible |= evaluation.infeasible;
            max_soft = max_soft.max(evaluation.violations.max_soft());
            max_hard = max_hard.max(evaluation.violations.max_hard());
            contingencies.push(evaluation);
        }
        Ok(Evaluation {
            objective,
            cost,
            penalty: objective - cost,
            infeasible,
            max_soft_violation: max_soft,
            max_hard_violation: max_hard,
            base,
            contingencies,
        })
    }

    /// The evaluation of the instance's `c_slack` solution ([`ScopfSolution::c_slack`]), whose
    /// objective is the scenario's `c_slack`, for [`Evaluation::score`].
    pub fn c_slack(&self) -> Evaluation {
        self.evaluate(&ScopfSolution::c_slack(self.instance))
            .expect("the c_slack solution fits its instance")
    }

    /// The generators' cost ($/h) at `base`'s real outputs (`evaluation.py`'s `eval_cost`).
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] if `base` doesn't fit the instance.
    pub fn base_cost(&self, base: &OperatingPoint) -> Result<f64, PowerflowError> {
        self.check_point(base, 0)?;
        Ok(self.cost(&self.point(base).pg))
    }

    /// The base case's evaluation (`evaluation.py`'s `eval_base`).
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] if `base` doesn't fit the instance.
    pub fn evaluate_base(&self, base: &OperatingPoint) -> Result<CaseEvaluation, PowerflowError> {
        self.check_point(base, 0)?;
        Ok(self.base_case(&self.point(base)))
    }

    /// The buses whose voltage in `vm_pu` is outside its emergency bounds by more than
    /// [`HARD_TOLERANCE`], with the excess (p.u.), negative below the lower bound
    pub(crate) fn voltage_excess<'v>(
        &'v self,
        vm_pu: &'v [f64],
    ) -> impl Iterator<Item = (usize, f64)> + 'v {
        (vm_pu.iter().enumerate()).filter_map(|(i, &vm)| {
            let (above, below) = (vm - self.emax[i], vm - self.emin[i]);
            if above > HARD_TOLERANCE {
                Some((i, above))
            } else if below < -HARD_TOLERANCE {
                Some((i, below))
            } else {
                None
            }
        })
    }

    /// Case branch row `branch`'s loading at `point` as its contingency rating limits it
    /// (MVA): the rating plus the larger of its ends' excesses over it, negative for an end
    /// under it. The branch is taken as in service, if the case has it so.
    pub(crate) fn contingency_loading(&self, branch: usize, point: &OperatingPoint) -> f64 {
        let point = self.point(point);
        let lines = self.lines.len();
        let (flows, branch, volts) = if branch < lines {
            let line = &self.lines[branch];
            // a line's rating is on its current, R·v
            let volts = (point.vm[line.from], point.vm[line.to]);
            (line_flows(line, &point), line, volts)
        } else {
            let transformer = &self.transformers[branch - lines];
            (
                transformer_flows(transformer, &point),
                transformer,
                (1.0, 1.0),
            )
        };
        let [pf, qf, pt, qt] = flows;
        let rate = branch.rate_c;
        let from = (pf * pf + qf * qf).sqrt() - rate * volts.0;
        let to = (pt * pt + qt * qt).sqrt() - rate * volts.1;
        (rate + from.max(to)) * self.base_mva
    }

    /// Contingency `c`'s evaluation (`evaluation.py`'s `eval_ctg`), counting from 0 in the
    /// instance's order, given the base case it responds to.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::RowOutOfRange`] if the instance has no contingency `c`, and
    /// [`PowerflowError::SolutionMismatch`] if `base` or `response` doesn't fit the instance.
    pub fn evaluate_contingency(
        &self,
        c: usize,
        base: &OperatingPoint,
        response: &ContingencySolution,
    ) -> Result<CaseEvaluation, PowerflowError> {
        self.check_contingency(c)?;
        self.check_point(base, 0)?;
        self.check_point(&response.point, c + 1)?;
        Ok(self.contingency(c, &self.point(base), response))
    }

    /// The generators' real outputs (MW) in contingency `c`, counting from 0, as the
    /// evaluator recomputes them from the base case's outputs `base_pg_mw` and the change
    /// `delta_mw` (`evaluation.py`'s `eval_ctg_gen_pow_real`, the formulation's equations 84 to
    /// 86):
    /// - 0 for a generator out of service, in the base case or by the contingency;
    /// - `max(pmin, min(pmax, p_g + α_g·Δ_k))` for one participating, in service in an area
    ///   the contingency touches;
    /// - `p_g`, the base output, for the others.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::RowOutOfRange`] if the instance has no contingency `c`, and
    /// [`PowerflowError::SolutionMismatch`] if `base_pg_mw` doesn't have one entry per
    /// generator.
    pub fn contingency_real_power(
        &self,
        c: usize,
        base_pg_mw: &[f64],
        delta_mw: f64,
    ) -> Result<Vec<f64>, PowerflowError> {
        self.check_contingency(c)?;
        super::mismatch(
            || "base case pg_mw".to_string(),
            self.generators.len(),
            base_pg_mw.len(),
        )?;
        let pg: Vec<f64> = base_pg_mw.iter().map(|p| p / self.base_mva).collect();
        Ok(self
            .real_power(c, &pg, delta_mw / self.base_mva)
            .into_iter()
            .map(|p| p * self.base_mva)
            .collect())
    }

    /// The instance this evaluator scores solutions of.
    pub fn instance(&self) -> &'a GoInstance {
        self.instance
    }

    /// Which generators participate in contingency `c`'s real power response, counting from 0
    /// (`evaluation.py`'s `set_ctg_data`, the formulation's `G_Pk`, equations 198 and 199):
    /// those in service in the base case and not taken out by the contingency, in an area
    /// whose generator or branch the contingency takes out (a branch touches both its ends'
    /// areas). One entry per generator row.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::RowOutOfRange`] if the instance has no contingency `c`.
    pub fn participating_generators(&self, c: usize) -> Result<Vec<bool>, PowerflowError> {
        self.check_contingency(c)?;
        Ok(self.contingency_generators(c).1)
    }

    /// Contingency `c`'s real power response, as [`Evaluator::contingency_real_power`] computes
    /// it, for the DC check (`scopf::dc`): the generators it takes out that were in service,
    /// and the participants. `c` must be in range.
    pub(crate) fn real_power_response(&self, c: usize) -> (Vec<usize>, Vec<Participant>) {
        let (_, participating) = self.contingency_generators(c);
        let lost = (self.instance.outages[c].generators.iter())
            .copied()
            .filter(|&k| self.generators[k].in_service)
            .collect();
        let participants = (participating.iter().enumerate())
            .filter(|&(_, &takes_part)| takes_part)
            .map(|(k, _)| {
                let g = &self.generators[k];
                Participant {
                    row: k,
                    bus: g.bus,
                    alpha: g.alpha,
                    pmin_mw: g.pmin * self.base_mva,
                    pmax_mw: g.pmax * self.base_mva,
                }
            })
            .collect();
        (lost, participants)
    }

    fn check_contingency(&self, c: usize) -> Result<(), PowerflowError> {
        let count = self.instance.outages.len();
        if c < count {
            Ok(())
        } else {
            Err(PowerflowError::RowOutOfRange {
                table: "contingency",
                row: c,
                len: count,
            })
        }
    }

    fn check_point(
        &self,
        point: &OperatingPoint,
        contingency: usize,
    ) -> Result<(), PowerflowError> {
        point.check(contingency, self.vmax.len(), self.generators.len())
    }

    /// `point` in p.u., its angles in radians (`set_solution1` and `set_solution2`)
    fn point(&self, point: &OperatingPoint) -> Point {
        let pu = |values: &[f64]| values.iter().map(|v| v / self.base_mva).collect();
        Point {
            vm: point.vm_pu.clone(),
            va: point.va_deg.iter().map(|a| a * (PI / 180.0)).collect(),
            bs: pu(&point.bs_mvar),
            pg: pu(&point.pg_mw),
            qg: pu(&point.qg_mvar),
        }
    }

    /// `eval_cost`: each in-service generator's cost table, interpolated or extended
    fn cost(&self, pg: &[f64]) -> f64 {
        let mut cost = 0.0;
        for (g, &p) in self.generators.iter().zip(pg) {
            if !g.in_service {
                continue;
            }
            let n = g.cost.len();
            // the first segment whose end is at or past p, or the last
            let i = (0..n - 1).find(|&i| p <= g.cost[i + 1].0).unwrap_or(n - 2);
            let ((x0, y0), (x1, y1)) = (g.cost[i], g.cost[i + 1]);
            cost += y0 + (y1 - y0) / (x1 - x0) * (p - x0);
        }
        cost
    }

    /// Table 50's price of a residual (`eval_piecewise_linear_penalty`)
    fn price(&self, residual: f64) -> f64 {
        let mut remaining = residual.abs();
        let mut penalty = 0.0;
        for (block, price) in self.blocks.iter().zip(&self.prices) {
            let priced = block.min(remaining);
            penalty += price * priced;
            remaining -= priced;
        }
        penalty + self.prices[2] * remaining
    }

    /// The sum of the four kinds of soft residual's prices (`eval_penalty`, before its weight)
    fn penalty(&self, residuals: &Residuals) -> f64 {
        let priced = |values: &[f64]| values.iter().map(|&r| self.price(r)).sum::<f64>();
        // a branch is priced on the larger of its ends
        let ends = |from: &[f64], to: &[f64]| -> Vec<f64> {
            from.iter().zip(to).map(|(f, t)| f.max(*t)).collect()
        };
        priced(&ends(&residuals.line_from, &residuals.line_to))
            + priced(&ends(
                &residuals.transformer_from,
                &residuals.transformer_to,
            ))
            + priced(&residuals.p_balance)
            + priced(&residuals.q_balance)
    }

    /// The flows from `point`'s voltages, with `pg` the generators' real outputs, the
    /// branches in `out` taken out of service, and contingency ratings if `contingency`
    /// (`eval_line_pow` to `eval_bus_pow_balance`, and their `eval_ctg_` counterparts)
    fn residuals(&self, point: &Point, pg: &[f64], out: &[usize], contingency: bool) -> Residuals {
        let buses = point.vm.len();
        let vm = &point.vm;
        let mut gen_p = vec![0.0; buses];
        let mut gen_q = vec![0.0; buses];
        for (k, g) in self.generators.iter().enumerate() {
            gen_p[g.bus] += pg[k];
            gen_q[g.bus] += point.qg[k];
        }
        let lines = self.lines.len();
        // the branches' flows, summed at their buses, and each end's excess over its rating;
        // transformer rows follow the lines'
        let flows = |branches: &[Branch], transformers: bool| {
            let offset = if transformers { lines } else { 0 };
            let mut sums = [
                vec![0.0; buses],
                vec![0.0; buses],
                vec![0.0; buses],
                vec![0.0; buses],
            ];
            let mut from_excess = Vec::with_capacity(branches.len());
            let mut to_excess = Vec::with_capacity(branches.len());
            for (l, branch) in branches.iter().enumerate() {
                let [pf, qf, pt, qt] = if out.contains(&(offset + l)) {
                    [0.0; 4]
                } else if transformers {
                    transformer_flows(branch, point)
                } else {
                    line_flows(branch, point)
                };
                sums[0][branch.from] += pf;
                sums[1][branch.from] += qf;
                sums[2][branch.to] += pt;
                sums[3][branch.to] += qt;
                let rate = if contingency {
                    branch.rate_c
                } else {
                    branch.rate
                };
                // a line's rating is on its current, R·v; a transformer's on its power
                let (rate_from, rate_to) = if transformers {
                    (rate, rate)
                } else {
                    (rate * vm[branch.from], rate * vm[branch.to])
                };
                from_excess.push(f64::max(0.0, (pf * pf + qf * qf).sqrt() - rate_from));
                to_excess.push(f64::max(0.0, (pt * pt + qt * qt).sqrt() - rate_to));
            }
            (sums, from_excess, to_excess)
        };
        let (line_sums, line_from, line_to) = flows(&self.lines, false);
        let (transformer_sums, transformer_from, transformer_to) = flows(&self.transformers, true);
        let p_balance = (0..buses)
            .map(|i| {
                let fixed = self.shunt_g[i] * (vm[i] * vm[i]);
                (gen_p[i]
                    - self.load_p[i]
                    - fixed
                    - line_sums[0][i]
                    - line_sums[2][i]
                    - transformer_sums[0][i]
                    - transformer_sums[2][i])
                    .abs()
            })
            .collect();
        let q_balance = (0..buses)
            .map(|i| {
                let fixed = -self.shunt_b[i] * (vm[i] * vm[i]);
                let switched = -point.bs[i] * (vm[i] * vm[i]);
                (gen_q[i]
                    - self.load_q[i]
                    - fixed
                    - switched
                    - line_sums[1][i]
                    - line_sums[3][i]
                    - transformer_sums[1][i]
                    - transformer_sums[3][i])
                    .abs()
            })
            .collect();
        Residuals {
            p_balance,
            q_balance,
            line_from,
            line_to,
            transformer_from,
            transformer_to,
        }
    }

    /// The soft constraints' largest violations
    fn soft(&self, residuals: &Residuals, violations: &mut Violations) {
        let lines = self.lines.len();
        violations.p_balance = Violation::largest(&residuals.p_balance, 0);
        violations.q_balance = Violation::largest(&residuals.q_balance, 0);
        violations.line_from = Violation::largest(&residuals.line_from, 0);
        violations.line_to = Violation::largest(&residuals.line_to, 0);
        violations.transformer_from = Violation::largest(&residuals.transformer_from, lines);
        violations.transformer_to = Violation::largest(&residuals.transformer_to, lines);
    }

    /// `eval_base`, without the cost
    fn base_case(&self, point: &Point) -> CaseEvaluation {
        let over = |values: &[f64], limits: &[f64]| -> Vec<f64> {
            values
                .iter()
                .zip(limits)
                .map(|(v, l)| f64::max(0.0, v - l))
                .collect()
        };
        let under = |values: &[f64], limits: &[f64]| -> Vec<f64> {
            values
                .iter()
                .zip(limits)
                .map(|(v, l)| f64::max(0.0, l - v))
                .collect()
        };
        let field =
            |f: fn(&Generator) -> f64| -> Vec<f64> { self.generators.iter().map(f).collect() };
        let residuals = self.residuals(point, &point.pg, &[], false);
        let mut violations = Violations {
            vm_max: Violation::largest(&over(&point.vm, &self.vmax), 0),
            vm_min: Violation::largest(&under(&point.vm, &self.vmin), 0),
            bs_max: Violation::largest(&over(&point.bs, &self.bs_max), 0),
            bs_min: Violation::largest(&under(&point.bs, &self.bs_min), 0),
            pg_max: Violation::largest(&over(&point.pg, &field(|g| g.pmax)), 0),
            pg_min: Violation::largest(&under(&point.pg, &field(|g| g.pmin)), 0),
            qg_max: Violation::largest(&over(&point.qg, &field(|g| g.qmax)), 0),
            qg_min: Violation::largest(&under(&point.qg, &field(|g| g.qmin)), 0),
            pvpq_under: Violation::NONE,
            pvpq_over: Violation::NONE,
            line_from: Violation::NONE,
            line_to: Violation::NONE,
            transformer_from: Violation::NONE,
            transformer_to: Violation::NONE,
            p_balance: Violation::NONE,
            q_balance: Violation::NONE,
        };
        self.soft(&residuals, &mut violations);
        CaseEvaluation {
            penalty: BASE_CASE_WEIGHT * self.penalty(&residuals),
            infeasible: violations.max_hard() > HARD_TOLERANCE,
            violations,
        }
    }

    /// The generators out of service in contingency `c`, and those participating
    /// (`set_ctg_data`)
    fn contingency_generators(&self, c: usize) -> (Vec<bool>, Vec<bool>) {
        let outage = &self.instance.outages[c];
        let mut out: Vec<bool> = self.generators.iter().map(|g| !g.in_service).collect();
        let mut areas = Vec::new();
        let area = |bus: usize| self.instance.raw.buses[bus].area;
        for &k in &outage.generators {
            out[k] = true;
            areas.push(area(self.generators[k].bus));
        }
        let lines = self.lines.len();
        for &row in &outage.branches {
            let branch = if row < lines {
                &self.lines[row]
            } else {
                &self.transformers[row - lines]
            };
            areas.extend([area(branch.from), area(branch.to)]);
        }
        let mut participating = vec![false; self.generators.len()];
        for a in areas {
            for &k in self.area_generators.get(&a).into_iter().flatten() {
                participating[k] = !out[k];
            }
        }
        (out, participating)
    }

    /// `eval_ctg_gen_pow_real`, in p.u.
    fn real_power(&self, c: usize, pg: &[f64], delta: f64) -> Vec<f64> {
        let (out, participating) = self.contingency_generators(c);
        self.generators
            .iter()
            .enumerate()
            .map(|(k, g)| {
                if out[k] {
                    0.0
                } else if participating[k] {
                    f64::max(g.pmin, f64::min(g.pmax, pg[k] + g.alpha * delta))
                } else {
                    pg[k]
                }
            })
            .collect()
    }

    /// `eval_ctg`, without updating the objective
    fn contingency(
        &self,
        c: usize,
        base: &Point,
        response: &ContingencySolution,
    ) -> CaseEvaluation {
        let point = self.point(&response.point);
        let (out, _) = self.contingency_generators(c);
        let pg = self.real_power(c, &base.pg, response.delta_mw / self.base_mva);
        let qmax: Vec<f64> = self
            .generators
            .iter()
            .zip(&out)
            .map(|(g, &out)| if out { 0.0 } else { g.qmax })
            .collect();
        let qmin: Vec<f64> = self
            .generators
            .iter()
            .zip(&out)
            .map(|(g, &out)| if out { 0.0 } else { g.qmin })
            .collect();
        let over = |values: &[f64], limits: &[f64]| -> Vec<f64> {
            values
                .iter()
                .zip(limits)
                .map(|(v, l)| f64::max(0.0, v - l))
                .collect()
        };
        let under = |values: &[f64], limits: &[f64]| -> Vec<f64> {
            values
                .iter()
                .zip(limits)
                .map(|(v, l)| f64::max(0.0, l - v))
                .collect()
        };
        // the PV/PQ conditions (eval_ctg_gen_pvpq_viol)
        let (pvpq_under, pvpq_over): (Vec<f64>, Vec<f64>) = self
            .generators
            .iter()
            .enumerate()
            .map(|(k, g)| {
                let (v, vk, qk) = (base.vm[g.bus], point.vm[g.bus], point.qg[k]);
                (
                    f64::min(f64::max(0.0, qmax[k] - qk), f64::max(0.0, v - vk)),
                    f64::min(f64::max(0.0, qk - qmin[k]), f64::max(0.0, vk - v)),
                )
            })
            .unzip();
        let residuals = self.residuals(&point, &pg, &self.instance.outages[c].branches, true);
        let mut violations = Violations {
            vm_max: Violation::largest(&over(&point.vm, &self.emax), 0),
            vm_min: Violation::largest(&under(&point.vm, &self.emin), 0),
            bs_max: Violation::largest(&over(&point.bs, &self.bs_max), 0),
            bs_min: Violation::largest(&under(&point.bs, &self.bs_min), 0),
            pg_max: Violation::NONE,
            pg_min: Violation::NONE,
            qg_max: Violation::largest(&over(&point.qg, &qmax), 0),
            qg_min: Violation::largest(&under(&point.qg, &qmin), 0),
            pvpq_under: Violation::largest(&pvpq_under, 0),
            pvpq_over: Violation::largest(&pvpq_over, 0),
            line_from: Violation::NONE,
            line_to: Violation::NONE,
            transformer_from: Violation::NONE,
            transformer_to: Violation::NONE,
            p_balance: Violation::NONE,
            q_balance: Violation::NONE,
        };
        self.soft(&residuals, &mut violations);
        let count = self.instance.outages.len() as f64;
        CaseEvaluation {
            penalty: (1.0 - BASE_CASE_WEIGHT) / f64::max(1.0, count) * self.penalty(&residuals),
            infeasible: violations.max_hard() > HARD_TOLERANCE,
            violations,
        }
    }
}

/// A line's flows `[p_from, q_from, p_to, q_to]` (`eval_line_pow`, in its operations' order)
fn line_flows(line: &Branch, point: &Point) -> [f64; 4] {
    let (vf, vt) = (point.vm[line.from], point.vm[line.to]);
    let angle = point.va[line.from] - point.va[line.to];
    let (cos, sin) = (angle.cos(), angle.sin());
    let product = vf * vt;
    let (g, b, bt) = (line.g, line.b, line.b_total);
    [
        g * (vf * vf) + (-g * cos - b * sin) * product,
        -bt * (vf * vf) + (b * cos - g * sin) * product,
        g * (vt * vt) + (-g * cos + b * sin) * product,
        -bt * (vt * vt) + (b * cos + g * sin) * product,
    ]
}

/// A transformer's flows `[p_from, q_from, p_to, q_to]` (`eval_xfmr_pow`, in its operations'
/// order)
fn transformer_flows(t: &Branch, point: &Point) -> [f64; 4] {
    let (vf, vt) = (point.vm[t.from], point.vm[t.to]);
    let angle = point.va[t.from] - point.va[t.to] - t.shift;
    let (cos, sin) = (angle.cos(), angle.sin());
    let (g, b, tap) = (t.g, t.b, t.tap);
    let tap2 = tap * tap;
    [
        (g / tap2 + t.gm) * (vf * vf) + (-g / tap * cos - b / tap * sin) * vf * vt,
        -(b / tap2 + t.bm) * (vf * vf) + (b / tap * cos - g / tap * sin) * vf * vt,
        g * (vt * vt) + (-g / tap * cos + b / tap * sin) * vf * vt,
        -b * (vt * vt) + (b / tap * cos + g / tap * sin) * vf * vt,
    ]
}

/// Generator `k`'s cost table in p.u., its repeated `p` points dropped, as
/// `set_data_gen_cost_params` does
fn cost_points(
    cost: Option<&GenCost>,
    k: usize,
    base_mva: f64,
) -> Result<Vec<(f64, f64)>, PowerflowError> {
    let unsupported = |reason| PowerflowError::UnsupportedCost { row: k, reason };
    let points = match cost {
        Some(GenCost::PiecewiseLinear { points, .. }) => points,
        _ => return Err(unsupported("the evaluator needs a piecewise linear cost")),
    };
    let mut kept: Vec<(f64, f64)> = Vec::with_capacity(points.len());
    let mut previous = None;
    for &(p, c) in points {
        let p = p / base_mva;
        match previous {
            Some(last) if p < last => return Err(unsupported("its cost points' p decreases")),
            // a repeated p: the first point at it is kept
            Some(last) if p == last => {}
            _ => kept.push((p, c)),
        }
        previous = Some(p);
    }
    if kept.len() < 2 {
        return Err(unsupported("its cost has fewer than two distinct points"));
    }
    Ok(kept)
}
