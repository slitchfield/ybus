//! Each contingency's response to a given base case, by an AC power flow, as
//! PowerModelsSecurityConstrained.jl answers Challenge 1's contingencies (S4 of
//! `docs/ScopfChecklist.md`).
//!
//! The base case is fixed. Each contingency's response solves its network, with the outage
//! applied, for the voltages and `Δ_k` by [`AcModel::solve_distributed`]:
//!
//! - **Real power** (the formulation's equations 84 to 86): the generators participating in
//!   the contingency ([`Evaluator::participating_generators`]) share `Δ_k` by their
//!   participation factors, each held at a limit it would pass
//!   ([`DistributedSlack::real_power_limits`]), so their outputs are the ones the evaluator
//!   recomputes from `Δ_k`. The other generators keep their base case outputs. Where every
//!   participant is held, the imbalance left is spread evenly over the buses
//!   ([`DistributedSlack::imbalance_weights`]), which the evaluator prices: a little at each
//!   bus stays in its cheapest block.
//! - **Voltages** (93 to 95): each bus with a generator in service holds its base case voltage
//!   until its generators reach a reactive limit, and holds it again once its voltage passes
//!   it the wrong way for the limit ([`ReactiveLimits::TwoWay`]).
//! - **A voltage past its emergency bound:** the contingency is solved again with each bus that
//!   would pass one held at it ([`DistributedSlack::voltage_bounds`]), the reactive power that
//!   takes left as an imbalance there. The evaluator prices an imbalance, where a voltage out of
//!   bounds makes the whole solution infeasible.
//! - **Switched shunts** stay at their base case values.
//! - **A bus the outage leaves with nothing** (no branch, load, shunt or generator in service)
//!   is left out, keeping its base case voltage. Any other outage that splits the network
//!   fails.
//!
//! **The fall-back.** The response is the power flow's unless it fails, or breaks a hard
//! constraint by more than the evaluator's tolerance, or pays more penalty than the base case
//! carried over ([`ScopfSolution::carry_over`]'s response) would. Then it's the carried-over
//! one, and [`ResponseSource`] says why.
//!
//! **What the responses share.** Each power flow solves against the base case's Jacobian, laid
//! out, ordered and factored once, with an outaged branch's entries zero, and starts from a copy
//! of the base case's factors, so a response doesn't depend on which others were solved, or on
//! how many threads. An outage that changes the reference bus or isolates a bus has a Jacobian
//! of its own.
//!
//! [`respond`] answers one contingency, and [`respond_all`] (or `par_respond_all` with the
//! `rayon` feature) every contingency of an instance:
//!
//! ```no_run
//! # use ybus_powerflow::case::go::GoInstance;
//! # use ybus_powerflow::opf::ac::ac_opf;
//! # use ybus_powerflow::scopf::evaluation::Evaluator;
//! # use ybus_powerflow::scopf::response::respond_all;
//! # use ybus_powerflow::scopf::OperatingPoint;
//! # fn main() -> Result<(), ybus_powerflow::PowerflowError> {
//! let instance = GoInstance::from_scenario_dir("Network_01O-10/scenario_1")?;
//! let base = OperatingPoint::from_ac_opf(&instance, &ac_opf(&instance.case)?)?;
//! let evaluator = Evaluator::new(&instance)?;
//! let responses = respond_all(&evaluator, base)?;
//! println!("{}", evaluator.evaluate(&responses.solution)?.objective);
//! # Ok(())
//! # }
//! ```

use super::evaluation::{CaseEvaluation, Evaluator};
use super::{ContingencySolution, OperatingPoint, ScopfSolution};
use crate::ac::{AcModel, AcOptions, BaseJacobian, DistributedSlack, ReactiveLimits};
use crate::case::go::GoInstance;
use crate::case::{BusType, Case};
use crate::powerflow_error::PowerflowError;

/// Where a contingency's response came from.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub enum ResponseSource {
    /// The power flow's response
    PowerFlow {
        /// Its Newton iterations, summed over its switching rounds
        iterations: usize,
        /// The real power it leaves unbalanced with every participant at a limit, summed
        /// over the buses (MW, [`AcSolution::imbalance_mw`](crate::ac::AcSolution::imbalance_mw)),
        /// or 0.0
        imbalance_mw: f64,
        /// The buses held at an emergency voltage bound, at the price of the reactive power that
        /// takes ([`AcSolution::voltage_held`](crate::ac::AcSolution::voltage_held)), or 0
        voltage_held: usize,
        /// If any are held, how far each bus was outside its bounds without that, in row order:
        /// what [`VoltageTargets`](super::voltage::VoltageTargets) tightens the next base case
        /// by. Empty otherwise.
        voltage_excess: Vec<VoltageExcess>,
    },
    /// The base case carried over, since the power flow's response wasn't usable
    CarriedOver(Fallback),
}

/// Why a contingency's response fell back to the base case carried over.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub enum Fallback {
    /// No generator participates in the contingency with a positive factor, so its real
    /// power can't change: a contingency with no event, or whose areas' generators are out of
    /// service or have factors of 0
    NoParticipatingGenerators,
    /// The power flow failed: it didn't converge, or its switching didn't settle, or it
    /// couldn't be set up (such as an outage splitting the network into islands)
    Failed(PowerflowError),
    /// The power flow's response breaks a hard constraint, such as a voltage bound, by more
    /// than [`HARD_TOLERANCE`](super::evaluation::HARD_TOLERANCE), and holding the voltages at
    /// their bounds gives no response either: it fails, is infeasible, or costs more than the
    /// base case carried over
    Infeasible {
        /// The power flow response's evaluation: its largest hard violation is
        /// `evaluation.violations.max_hard()`
        evaluation: Box<CaseEvaluation>,
        /// Every bus it leaves outside its emergency voltage bounds by more than the
        /// tolerance, in row order: what [`VoltageTargets`](super::voltage::VoltageTargets)
        /// tightens the next base case by. Empty if it breaks another hard constraint alone.
        voltage_excess: Vec<VoltageExcess>,
    },
    /// The power flow's response pays more penalty than the carried-over one
    Costlier {
        /// The power flow response's evaluation: its penalty is `evaluation.penalty`, against
        /// the carried-over response's in [`Response::evaluation`]
        evaluation: Box<CaseEvaluation>,
    },
}

/// How far a contingency's power flow leaves a bus's voltage outside its emergency bounds.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct VoltageExcess {
    /// The bus's row
    pub bus: usize,
    /// The excess (p.u.): positive above the upper bound, negative below the lower
    pub excess_pu: f64,
}

/// One contingency's response: the solution, where it came from, and its evaluation.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub struct Response {
    /// The response, as `solution2.txt` gives it
    pub solution: ContingencySolution,
    /// Whether it's the power flow's, and if not, why
    pub source: ResponseSource,
    /// The evaluator's score of it ([`Evaluator::evaluate_contingency`])
    pub evaluation: CaseEvaluation,
}

/// Every contingency's response to a base case.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub struct Responses {
    /// The base case with each contingency's response, in the instance's order
    pub solution: ScopfSolution,
    /// Where each response came from, by contingency
    pub sources: Vec<ResponseSource>,
    /// Each response's evaluation, by contingency
    pub evaluations: Vec<CaseEvaluation>,
}

/// Contingency `c`'s response to `base` (see the [module documentation](self)), counting from 0
/// in `evaluator`'s instance's order.
///
/// # Errors
///
/// [`PowerflowError::RowOutOfRange`] if the instance has no contingency `c`, and
/// [`PowerflowError::SolutionMismatch`] if `base` doesn't fit the instance. The power flow's
/// own errors are a [`Fallback::Failed`], not an error.
pub fn respond(
    evaluator: &Evaluator,
    c: usize,
    base: &OperatingPoint,
) -> Result<Response, PowerflowError> {
    let instance = evaluator.instance();
    check(instance, base)?;
    if c >= instance.outages.len() {
        return Err(PowerflowError::RowOutOfRange {
            table: "contingency",
            row: c,
            len: instance.outages.len(),
        });
    }
    respond_with(evaluator, &Network::new(instance, base), c, base)
}

/// Every contingency's response to `base`, one after another.
///
/// # Errors
///
/// [`PowerflowError::SolutionMismatch`] if `base` doesn't fit the instance.
pub fn respond_all(
    evaluator: &Evaluator,
    base: OperatingPoint,
) -> Result<Responses, PowerflowError> {
    respond_all_with(evaluator, base, false)
}

/// [`respond_all`] with the contingencies solved in parallel (feature `rayon`), on rayon's
/// current pool: its results, in the same order, at any thread count.
///
/// # Errors
///
/// As [`respond_all`].
#[cfg(feature = "rayon")]
pub fn par_respond_all(
    evaluator: &Evaluator,
    base: OperatingPoint,
) -> Result<Responses, PowerflowError> {
    respond_all_with(evaluator, base, true)
}

fn respond_all_with(
    evaluator: &Evaluator,
    base: OperatingPoint,
    parallel: bool,
) -> Result<Responses, PowerflowError> {
    let instance = evaluator.instance();
    check(instance, &base)?;
    let network = Network::new(instance, &base);
    let contingencies: Vec<usize> = (0..instance.outages.len()).collect();
    let one = |&c: &usize| respond_with(evaluator, &network, c, &base);
    let results: Vec<Result<Response, PowerflowError>> = if parallel {
        crate::opf::batch::par_map(&contingencies, one)
    } else {
        contingencies.iter().map(one).collect()
    };
    let mut responses = Vec::with_capacity(results.len());
    let mut sources = Vec::with_capacity(results.len());
    let mut evaluations = Vec::with_capacity(results.len());
    for result in results {
        let response = result?;
        responses.push(response.solution);
        sources.push(response.source);
        evaluations.push(response.evaluation);
    }
    Ok(Responses {
        solution: ScopfSolution::new(base, responses),
        sources,
        evaluations,
    })
}

/// `base`'s tables against the instance
fn check(instance: &GoInstance, base: &OperatingPoint) -> Result<(), PowerflowError> {
    base.check(0, instance.case.bus.len(), instance.case.generator.len())
}

/// What every response to a base case shares.
struct Network {
    /// The instance's `contingency_case()` at the base case, as [`at_base`] sets it
    case: Case,
    /// Its Jacobian, or `None` if it has none to share (no reference bus, or islands), when
    /// each response lays out its own
    jacobian: Option<BaseJacobian>,
}

impl Network {
    fn new(instance: &GoInstance, base: &OperatingPoint) -> Network {
        let mut case = instance.contingency_case();
        at_base(&mut case, base);
        let jacobian = BaseJacobian::new(&case).ok();
        Network { case, jacobian }
    }
}

/// Contingency `c`'s response, given what the responses to `base` share
fn respond_with(
    evaluator: &Evaluator,
    network: &Network,
    c: usize,
    base: &OperatingPoint,
) -> Result<Response, PowerflowError> {
    let carried = ScopfSolution::carried_over(evaluator.instance(), c, base);
    let carried_evaluation = evaluator.evaluate_contingency(c, base, &carried)?;
    let why = match power_flow(evaluator, network, c, base, false)? {
        Err(why) => why,
        Ok(Flow {
            solution,
            iterations,
            imbalance_mw,
            ..
        }) => {
            let evaluation = evaluator.evaluate_contingency(c, base, &solution)?;
            let excess = || {
                (evaluator.voltage_excess(&solution.point.vm_pu))
                    .map(|(bus, excess_pu)| VoltageExcess { bus, excess_pu })
                    .collect()
            };
            match fallback(&evaluation, &carried_evaluation, excess) {
                None => {
                    return Ok(Response {
                        solution,
                        source: ResponseSource::PowerFlow {
                            iterations,
                            imbalance_mw,
                            voltage_held: 0,
                            voltage_excess: vec![],
                        },
                        evaluation,
                    })
                }
                Some(Fallback::Infeasible {
                    evaluation,
                    voltage_excess,
                }) if !voltage_excess.is_empty() => {
                    // Again, with the voltages held at their bounds
                    if let Ok(flow) = power_flow(evaluator, network, c, base, true)? {
                        let held = evaluator.evaluate_contingency(c, base, &flow.solution)?;
                        if fallback(&held, &carried_evaluation, Vec::new).is_none() {
                            return Ok(Response {
                                solution: flow.solution,
                                source: ResponseSource::PowerFlow {
                                    iterations: iterations + flow.iterations,
                                    imbalance_mw: flow.imbalance_mw,
                                    voltage_held: flow.voltage_held,
                                    voltage_excess,
                                },
                                evaluation: held,
                            });
                        }
                    }
                    Fallback::Infeasible {
                        evaluation,
                        voltage_excess,
                    }
                }
                Some(why) => why,
            }
        }
    };
    Ok(Response {
        solution: carried,
        source: ResponseSource::CarriedOver(why),
        evaluation: carried_evaluation,
    })
}

/// Why the power flow's response, evaluated as `power_flow`, gives way to the carried-over
/// one, evaluated as `carried_over`, if it does: it breaks a hard constraint, or it pays more
/// penalty than a carried-over response that doesn't. `voltage_excess` lists the power flow's
/// voltages past their bounds.
fn fallback(
    power_flow: &CaseEvaluation,
    carried_over: &CaseEvaluation,
    voltage_excess: impl FnOnce() -> Vec<VoltageExcess>,
) -> Option<Fallback> {
    if power_flow.infeasible {
        Some(Fallback::Infeasible {
            evaluation: Box::new(power_flow.clone()),
            voltage_excess: voltage_excess(),
        })
    } else if !carried_over.infeasible && power_flow.penalty > carried_over.penalty {
        Some(Fallback::Costlier {
            evaluation: Box::new(power_flow.clone()),
        })
    } else {
        None
    }
}

/// A contingency's power flow response, and what [`ResponseSource::PowerFlow`] says of it
struct Flow {
    solution: ContingencySolution,
    iterations: usize,
    imbalance_mw: f64,
    voltage_held: usize,
}

/// Contingency `c`'s power flow response, with the voltages held within their emergency bounds
/// if `hold_voltages`, or why there's none. The outer error is for a contingency the instance
/// doesn't have.
fn power_flow(
    evaluator: &Evaluator,
    network: &Network,
    c: usize,
    base: &OperatingPoint,
    hold_voltages: bool,
) -> Result<Result<Flow, Fallback>, PowerflowError> {
    let instance = evaluator.instance();
    let participating = evaluator.participating_generators(c)?;
    let weights: Vec<f64> = participating
        .iter()
        .zip(&instance.participation_factors)
        .map(|(&takes_part, &alpha)| if takes_part { alpha } else { 0.0 })
        .collect();
    if !weights.iter().any(|&w| w > 0.0) {
        return Ok(Err(Fallback::NoParticipatingGenerators));
    }
    let case = response_case(instance, &network.case, c)?;
    let mut slack = DistributedSlack::new(weights);
    slack.real_power_limits = true;
    slack.imbalance_weights = Some(vec![1.0; case.bus.len()]);
    if hold_voltages {
        let bounds = case.bus.iter().map(|bus| (bus.vmin_pu, bus.vmax_pu));
        slack.voltage_bounds = Some(bounds.collect());
    }
    let options = AcOptions {
        reactive_limits: ReactiveLimits::TwoWay,
        ..AcOptions::default()
    };
    let solved = AcModel::new(&case).and_then(|model| {
        model.solve_distributed_from(&case, &options, &slack, network.jacobian.as_ref())
    });
    Ok(match solved {
        Err(error) => Err(Fallback::Failed(error)),
        Ok(solution) => {
            let delta_mw = solution
                .delta_mw
                .expect("a distributed slack reports its change");
            let point = OperatingPoint {
                vm_pu: solution.vm_pu,
                va_deg: solution.va_deg,
                bs_mvar: base.bs_mvar.clone(),
                pg_mw: solution.pg_mw,
                qg_mvar: solution.qg_mvar,
            };
            Ok(Flow {
                solution: ContingencySolution::new(point, delta_mw),
                iterations: solution.iterations,
                imbalance_mw: solution.imbalance_mw,
                voltage_held: solution.voltage_held.len(),
            })
        }
    })
}

/// Contingency `c`'s network for its power flow: `base_case`, the network at the base case
/// ([`at_base`]), with the outage applied. A bus the outage leaves without a generator in service
/// is PQ, and one it leaves with nothing is isolated.
fn response_case(
    instance: &GoInstance,
    base_case: &Case,
    c: usize,
) -> Result<Case, PowerflowError> {
    let mut case = instance.outages[c].apply(base_case)?;
    set_bus_types(&mut case);
    let rows = case.bus_indices();
    for &branch in &instance.outages[c].branches {
        for label in [case.branch[branch].from_label, case.branch[branch].to_label] {
            if left_with_nothing(&case, rows[&label]) {
                case.bus[rows[&label]].bus_type = BusType::Isolated;
            }
        }
    }
    Ok(case)
}

/// Sets `case` to `base`'s voltages, outputs and switched shunts, with each generator's set point
/// its bus's voltage at `base` (the set point of 93 to 95).
fn at_base(case: &mut Case, base: &OperatingPoint) {
    let rows = case.bus_indices();
    for (k, generator) in case.generator.iter_mut().enumerate() {
        generator.pg_mw = base.pg_mw[k];
        generator.qg_mvar = base.qg_mvar[k];
        generator.vg_pu = base.vm_pu[rows[&generator.bus_label]];
    }
    for (i, bus) in case.bus.iter_mut().enumerate() {
        bus.vm_pu = base.vm_pu[i];
        bus.va_deg = base.va_deg[i];
    }
    for shunt in &mut case.switched_shunt {
        if shunt.status {
            // A GO case has at most one switched shunt per bus
            shunt.bs_mvar = base.bs_mvar[rows[&shunt.bus_label]];
        }
    }
    set_bus_types(case);
}

/// Makes each bus with a generator in service a PV bus, which holds its voltage, the reference
/// staying one if it has one, and the other buses PQ, whatever `case`'s bus types: the evaluator
/// holds every generator to (93 to 95). Isolated buses stay so.
fn set_bus_types(case: &mut Case) {
    let rows = case.bus_indices();
    let mut has_generator = vec![false; case.bus.len()];
    for generator in &case.generator {
        has_generator[rows[&generator.bus_label]] |= generator.status;
    }
    for (bus, has_generator) in case.bus.iter_mut().zip(has_generator) {
        bus.bus_type = match bus.bus_type {
            BusType::Isolated => BusType::Isolated,
            BusType::Ref if has_generator => BusType::Ref,
            _ if has_generator => BusType::PV,
            _ => BusType::PQ,
        };
    }
}

/// Whether nothing in service is at `case`'s bus row `row`: no branch, load, shunt or
/// generator. Its voltage then matters to nothing else.
fn left_with_nothing(case: &Case, row: usize) -> bool {
    let bus = &case.bus[row];
    let label = bus.bus_label;
    [bus.pd_mw, bus.qd_mvar, bus.gs_mw, bus.bs_mvar] == [0.0; 4]
        && !(case.branch.iter()).any(|b| b.status && (b.from_label == label || b.to_label == label))
        && !(case.generator.iter()).any(|g| g.status && g.bus_label == label)
        && !(case.switched_shunt.iter()).any(|s| s.status && s.bus_label == label)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scopf::evaluation::{Violation, Violations};

    fn evaluation(penalty: f64, vm_max: f64) -> CaseEvaluation {
        let none = Violation {
            value: 0.0,
            row: None,
        };
        let mut violations = Violations {
            vm_max: none,
            vm_min: none,
            bs_max: none,
            bs_min: none,
            p_balance: none,
            q_balance: none,
            pg_max: none,
            pg_min: none,
            qg_max: none,
            qg_min: none,
            pvpq_under: none,
            pvpq_over: none,
            line_from: none,
            line_to: none,
            transformer_from: none,
            transformer_to: none,
        };
        violations.vm_max.value = vm_max;
        CaseEvaluation {
            penalty,
            infeasible: vm_max > crate::scopf::evaluation::HARD_TOLERANCE,
            violations,
        }
    }

    #[test]
    fn the_power_flow_s_response_stands_unless_infeasible_or_costlier() {
        let excess = || {
            vec![VoltageExcess {
                bus: 7,
                excess_pu: 2e-4,
            }]
        };
        let fallback = |ours: &CaseEvaluation, carried: &CaseEvaluation| {
            super::fallback(ours, carried, excess)
        };
        let carried = evaluation(100.0, 0.0);
        assert_eq!(fallback(&evaluation(50.0, 0.0), &carried), None);
        assert_eq!(fallback(&evaluation(100.0, 0.0), &carried), None);
        assert_eq!(fallback(&evaluation(50.0, 5e-5), &carried), None);
        assert_eq!(
            fallback(&evaluation(150.0, 0.0), &carried),
            Some(Fallback::Costlier {
                evaluation: Box::new(evaluation(150.0, 0.0))
            })
        );
        assert_eq!(
            fallback(&evaluation(50.0, 2e-4), &carried),
            Some(Fallback::Infeasible {
                evaluation: Box::new(evaluation(50.0, 2e-4)),
                voltage_excess: excess(),
            })
        );
        // Against an infeasible carried-over response, a feasible one stands at any price
        let infeasible = evaluation(1.0, 2e-4);
        assert_eq!(fallback(&evaluation(150.0, 0.0), &infeasible), None);
        assert_eq!(
            fallback(&evaluation(0.5, 3e-4), &infeasible),
            Some(Fallback::Infeasible {
                evaluation: Box::new(evaluation(0.5, 3e-4)),
                voltage_excess: excess(),
            })
        );
    }
}
