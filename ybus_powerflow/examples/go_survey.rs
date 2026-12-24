//! Reads one GO Challenge 1 scenario and solves its optimal power flows, for the survey of every
//! scenario that `scripts/benchmark-go.sh` runs (`docs/GoParserChecklist.md`, phase G5, judged
//! by the bar written there before it ran). The script runs this once per scenario, each in its
//! own process, so that it can limit time and memory and record peak memory.
//!
//! Usage: `go_survey <scenario-dir> <data-dir>`, or `go_survey --header`. `<data-dir>` is the
//! folder the bundles are in, such as `testdata/go-c1`; the scenario's path below it names it.
//!
//! Prints one CSV line, with the columns in `HEADER`:
//! 1. **Reading:** `GoInstance::from_scenario_dir`, timed, and the scenario's sizes.
//! 2. **The DC OPF** of the base case, `GoInstance::case`, with `DcOpfOptions::default()`.
//! 3. **The AC OPF** of the base case with `AcOpfOptions::default()`, from MATPOWER's starting
//!    point. If it fails, it's solved again with each relaxation alone, then all four (see
//!    `Relaxation`), and with `AcOpfOptions::mehrotra()` on the unrelaxed case. It's a solver
//!    failure only if none of those converges: the relaxations interact, so all four can fail
//!    where one alone converges.
//! 4. **One contingency,** the first in `case.con` with an event, on
//!    `GoInstance::contingency_case`: its base solved cold, then the outage on its own model,
//!    warm from the base mapped onto it if the base converged, and cold otherwise. These are
//!    `ac_opf_outages`'s steps with `BatchStart::Warm`, taken one at a time through
//!    `AcOpfModel` so that each solve is timed on its own. If either fails, the pair is solved
//!    again with each relaxation of the contingency case, as in 3. An outage that started warm
//!    and failed is also solved cold, which tells a failed warm start from a failed problem.
//!
//! The OPFs tie identical generators' outputs, the library's default; the scenario's groups of
//! them are recorded, and each failed solve's point gets the tie analysis
//! (`ybus_powerflow::opf::ties`).
//!
//! Each solve runs once, timed from building its model to its solution.

use std::env;
use std::fmt;
use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use ybus_powerflow::case::go::{ContingencyEvent, GoInstance};
use ybus_powerflow::case::{Case, Gen, GenCost};
use ybus_powerflow::opf::ac::{AcOpfModel, AcOpfOptions, AcOpfSolution};
use ybus_powerflow::opf::batch::OpfOutage;
use ybus_powerflow::opf::dc::{dc_opf_with_options, DcOpfOptions};
use ybus_powerflow::opf::ties::{identical_generators, marginal_ties, OpfModel};
use ybus_powerflow::opf::{IdenticalGenerators, OpfStart, Status};

/// The columns.
///
/// - **The scenario:** `bundle` (1 or 2), `part` (`offline` or `real-time`), `network` (such
///   as `01`) and `scenario` (its number), from its path; then its sizes, record counts as G2's
///   table gives them, in service or not, and `read_ms`; then its identical generators, as
///   groups (`tie_groups`) and the units in them (`tie_units`), which the OPFs tie.
/// - **Each solve:** `_outcome` (`converged`, `max iterations`, `numerical failure`, or
///   `error: ` and the error), `_objective` ($/h; empty for an error), `_iterations` and `_ms`;
///   and for the DC OPF, the AC OPF, and the contingency's two solves, `_marginal_tie_units`,
///   the tie analysis of a failed solve's point (`marginal_ties`, by network for DC and by
///   bus for AC), empty where it converged or returned an error.
/// - `ac_dc_ratio`: the AC objective over the DC one, where both converged.
/// - **The AC diagnosis,** empty where the AC OPF converged: the outcome with reactive limits
///   removed (`ac_reactive`), switched shunts continuous (`ac_shunts`), ratings removed
///   (`ac_ratings`), voltage limits widened (`ac_voltage`) and all four (`ac_all`), the
///   outcome with the predictor-corrector (`ac_mehrotra`), and `ac_solver_failure`, `true` if
///   none of those converged.
/// - **The contingency:** its `ctg_label` and `ctg_element` (`branch <from>-<to>-<circuit>` or
///   `generator <bus>-<id>`), its base's solve (`ctg_base_`), whether the outage started warm
///   (`ctg_warm`), and the outage's solve (`ctg_`); then, where the outage started warm and
///   failed, the outage solved cold (`ctg_cold_`), and otherwise empty columns.
/// - **The contingency's diagnosis,** empty where both converged: each relaxation's outcomes,
///   as `<base outcome> / <outage outcome>`, then `ctg_mehrotra` and `ctg_solver_failure` as
///   for the base case, a run converging when both its solves do.
const HEADER: &str = "bundle,part,network,scenario,buses,loads,fixed_shunts,generators,lines,\
                      transformers,switched_shunts,contingencies,read_ms,tie_groups,tie_units,\
                      dc_outcome,dc_objective,dc_iterations,dc_ms,dc_marginal_tie_units,\
                      ac_outcome,ac_objective,ac_iterations,ac_ms,ac_marginal_tie_units,\
                      ac_dc_ratio,\
                      ac_reactive,ac_shunts,ac_ratings,ac_voltage,ac_all,ac_mehrotra,\
                      ac_solver_failure,\
                      ctg_label,ctg_element,\
                      ctg_base_outcome,ctg_base_objective,ctg_base_iterations,ctg_base_ms,\
                      ctg_base_marginal_tie_units,\
                      ctg_warm,ctg_outcome,ctg_objective,ctg_iterations,ctg_ms,\
                      ctg_marginal_tie_units,\
                      ctg_cold_outcome,ctg_cold_objective,ctg_cold_iterations,ctg_cold_ms,\
                      ctg_reactive,ctg_shunts,ctg_ratings,ctg_voltage,ctg_all,ctg_mehrotra,\
                      ctg_solver_failure";

/// A model difference relaxed to diagnose a failed AC OPF (the bar's item 5).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Relaxation {
    /// Every generator's reactive limits widened to ±9,999 MVAr. Not removed: reactive power
    /// costs nothing, so at a bus with two or more generators, unbounded limits leave the split
    /// between them undetermined and the KKT system singular, where a finite bound's barrier
    /// term fixes it
    Reactive,
    /// Each in-service switched shunt a zero-cost generator at its bus, with PG fixed at 0 and
    /// QG in its C.9 range (MVAr at 1 p.u.), its BINIT taken out of the bus's BS
    Shunts,
    /// Every branch's `rate_a_mva` 0, which MATPOWER reads as no limit
    Ratings,
    /// Every bus's voltage limits [0.5, 1.5] p.u.
    Voltage,
}

const RELAXATIONS: [Relaxation; 4] = [
    Relaxation::Reactive,
    Relaxation::Shunts,
    Relaxation::Ratings,
    Relaxation::Voltage,
];

/// `case`, one of `instance`'s cases (its rows are `instance.raw`'s), with `relaxations` applied
fn relaxed(case: &Case, instance: &GoInstance, relaxations: &[Relaxation]) -> Case {
    let mut case = case.clone();
    for relaxation in relaxations {
        match relaxation {
            Relaxation::Reactive => {
                for generator in &mut case.generator {
                    generator.qmin_mvar = -9999.0;
                    generator.qmax_mvar = 9999.0;
                }
            }
            Relaxation::Shunts => {
                for index in 0..case.switched_shunt.len() {
                    let shunt = case.switched_shunt[index].clone();
                    if !shunt.status {
                        continue;
                    }
                    // the generator below stands in for it
                    case.switched_shunt[index].status = false;
                    let row = instance
                        .keys
                        .bus_row(shunt.bus_label)
                        .expect("to_case checked every switched shunt's bus");
                    let (qmin_mvar, qmax_mvar) = (shunt.bmin_mvar, shunt.bmax_mvar);
                    case.generator.push(Gen {
                        bus_label: shunt.bus_label,
                        pg_mw: 0.0,
                        qg_mvar: shunt.bs_mvar.clamp(qmin_mvar, qmax_mvar),
                        qmax_mvar,
                        qmin_mvar,
                        vg_pu: case.bus[row].vm_pu,
                        mbase_mva: case.base_mva,
                        status: true,
                        pmax_mw: 0.0,
                        pmin_mw: 0.0,
                        pc1_mw: 0.0,
                        pc2_mw: 0.0,
                        qc1min_mvar: 0.0,
                        qc1max_mvar: 0.0,
                        qc2min_mvar: 0.0,
                        qc2max_mvar: 0.0,
                        ramp_agc_mw_per_min: 0.0,
                        ramp_10_mw: 0.0,
                        ramp_30_mw: 0.0,
                        ramp_q_mvar_per_min: 0.0,
                        apf: 0.0,
                    });
                    if let Some(gencost) = &mut case.gencost {
                        gencost.push(GenCost::Polynomial {
                            startup: 0.0,
                            shutdown: 0.0,
                            coeffs: vec![0.0, 0.0],
                        });
                    }
                }
            }
            Relaxation::Ratings => {
                for branch in &mut case.branch {
                    branch.rate_a_mva = 0.0;
                }
            }
            Relaxation::Voltage => {
                for bus in &mut case.bus {
                    bus.vmin_pu = 0.5;
                    bus.vmax_pu = 1.5;
                }
            }
        }
    }
    case
}

/// One solve's columns: outcome, objective, iterations, milliseconds
struct Solve {
    outcome: String,
    objective: Option<f64>,
    iterations: Option<usize>,
    ms: f64,
    /// The tie analysis's units at a failed solve's point
    marginal_tie_units: Option<usize>,
}

impl Solve {
    fn new<E: fmt::Display>(result: &Result<(Status, f64, usize), E>, start: Instant) -> Solve {
        let ms = start.elapsed().as_secs_f64() * 1e3;
        match result {
            Ok((status, objective, iterations)) => Solve {
                outcome: status_name(*status).to_string(),
                objective: Some(*objective),
                iterations: Some(*iterations),
                ms,
                marginal_tie_units: None,
            },
            Err(err) => Solve {
                outcome: format!("error: {}", csv_text(&err.to_string())),
                objective: None,
                iterations: None,
                ms,
                marginal_tie_units: None,
            },
        }
    }

    fn converged(&self) -> bool {
        self.outcome == "converged"
    }

    /// With the tie analysis of `pg_mw`, the solve's outputs on `case`, if it failed
    fn with_ties(mut self, case: &Case, pg_mw: Option<&[f64]>, model: OpfModel) -> Solve {
        if let (false, Some(pg_mw)) = (self.converged(), pg_mw) {
            self.marginal_tie_units = marginal_ties(case, pg_mw, model, IdenticalGenerators::Tied)
                .ok()
                .map(|ties| ties.units);
        }
        self
    }

    /// The tie analysis's column
    fn ties_column(&self) -> String {
        self.marginal_tie_units
            .map_or(String::new(), |units| units.to_string())
    }

    fn columns(&self) -> String {
        format!(
            "{},{},{},{:.1}",
            self.outcome,
            self.objective.map_or(String::new(), |f| format!("{f:.6}")),
            self.iterations.map_or(String::new(), |k| k.to_string()),
            self.ms
        )
    }
}

fn status_name(status: Status) -> &'static str {
    match status {
        Status::Converged => "converged",
        Status::MaxIterations => "max iterations",
        Status::NumericalFailure => "numerical failure",
    }
}

/// `text` safe in one CSV field: no commas or line breaks
fn csv_text(text: &str) -> String {
    text.replace(',', ";").replace(['\n', '\r'], " ")
}

fn summary(solution: &AcOpfSolution) -> (Status, f64, usize) {
    (solution.status, solution.objective, solution.iterations)
}

/// The AC OPF of `case`, cold, timed from building its model
fn ac(case: &Case, options: &AcOpfOptions) -> Solve {
    let start = Instant::now();
    let result = AcOpfModel::new(case).and_then(|model| model.solve(case, options));
    Solve::new(&result.as_ref().map(summary), start).with_ties(
        case,
        result.as_ref().ok().map(|s| s.pg_mw.as_slice()),
        OpfModel::Ac,
    )
}

/// A contingency on `case`: its base, cold, then `outage` on its own model, warm from the base
/// if the base converged, as `ac_opf_outages` with `BatchStart::Warm` solves it. Returns the
/// base's solve, whether the outage started warm, and the outage's solve, with each failed
/// solve's tie analysis.
fn contingency(case: &Case, outage: &OpfOutage, options: &AcOpfOptions) -> (Solve, bool, Solve) {
    let start = Instant::now();
    let base = AcOpfModel::new(case).and_then(|model| {
        let solution = model.solve(case, options)?;
        Ok((model, solution))
    });
    let base_solve = Solve::new(&base.as_ref().map(|(_, s)| summary(s)), start).with_ties(
        case,
        base.as_ref().ok().map(|(_, s)| s.pg_mw.as_slice()),
        OpfModel::Ac,
    );
    let previous = base
        .as_ref()
        .ok()
        .filter(|(_, solution)| solution.converged());
    let warm = previous.is_some();
    let start = Instant::now();
    let changed = outage.apply(case);
    let result = changed
        .as_ref()
        .map_err(ToString::to_string)
        .and_then(|changed| {
            let solve = || {
                let own = AcOpfModel::new(changed)?;
                match previous {
                    Some((model, solution)) => {
                        let mapped = own.map_start(changed, model, case, &solution.solver)?;
                        own.solve_from(changed, options, OpfStart::Mapped(&mapped))
                    }
                    None => own.solve(changed, options),
                }
            };
            solve().map_err(|err| err.to_string())
        });
    let outage_solve = Solve::new(&result.as_ref().map(summary), start);
    let outage_solve = match &changed {
        Ok(changed) => outage_solve.with_ties(
            changed,
            result.as_ref().ok().map(|s| s.pg_mw.as_slice()),
            OpfModel::Ac,
        ),
        Err(_) => outage_solve,
    };
    (base_solve, warm, outage_solve)
}

/// `outage` on `case` solved cold, timed from applying it
fn cold_outage(case: &Case, outage: &OpfOutage, options: &AcOpfOptions) -> Solve {
    let start = Instant::now();
    let changed = outage.apply(case);
    let result = changed
        .as_ref()
        .map_err(ToString::to_string)
        .and_then(|changed| {
            AcOpfModel::new(changed)
                .and_then(|model| model.solve(changed, options))
                .map_err(|err| err.to_string())
        });
    Solve::new(&result.as_ref().map(summary), start)
}

/// The diagnosis columns: `solve` run on `case` with each relaxation alone, then all four, then
/// with the predictor-corrector, and whether none converged; or empty columns if `failed` is
/// false
fn diagnosis(
    failed: bool,
    case: &Case,
    instance: &GoInstance,
    solve: impl Fn(&Case, &AcOpfOptions) -> (String, bool),
) -> String {
    if !failed {
        return ",,,,,,".to_string();
    }
    let options = AcOpfOptions::default();
    let mut runs: Vec<(String, bool)> = RELAXATIONS
        .iter()
        .map(|&relaxation| solve(&relaxed(case, instance, &[relaxation]), &options))
        .collect();
    runs.push(solve(&relaxed(case, instance, &RELAXATIONS), &options));
    runs.push(solve(case, &AcOpfOptions::mehrotra()));
    let solver_failure = !runs.iter().any(|(_, converged)| *converged);
    let mut columns: Vec<String> = runs.into_iter().map(|(outcome, _)| outcome).collect();
    columns.push(solver_failure.to_string());
    columns.join(",")
}

/// The scenario's bundle, part, network and scenario number, from its path below `data`, such
/// as `Challenge_1_Original_Dataset_1_Scenarios/Original_Dataset_Real-Time_Edition_1/
/// Network_03R-10/scenario_2`
fn names(scenario: &Path, data: &Path) -> Option<[String; 4]> {
    let parts: Vec<&str> = scenario
        .strip_prefix(data)
        .ok()?
        .iter()
        .map(|part| part.to_str())
        .collect::<Option<_>>()?;
    let [bundle, part, network, number] = parts.as_slice() else {
        return None;
    };
    let bundle = bundle
        .strip_prefix("Challenge_1_Original_Dataset_")?
        .strip_suffix("_Scenarios")?;
    let part = if part.contains("Offline") {
        "offline"
    } else if part.contains("Real-Time") {
        "real-time"
    } else {
        return None;
    };
    let network = network.strip_prefix("Network_")?.get(..2)?;
    let number = number.strip_prefix("scenario_")?;
    Some([bundle, part, network, number].map(str::to_string))
}

fn run(scenario: &Path, data: &Path) -> Result<String, String> {
    let [bundle, part, network, number] = names(scenario, data).ok_or_else(|| {
        format!(
            "{} isn't a scenario folder below {}",
            scenario.display(),
            data.display()
        )
    })?;
    let start = Instant::now();
    let instance = GoInstance::from_scenario_dir(scenario).map_err(|err| err.to_string())?;
    let read_ms = start.elapsed().as_secs_f64() * 1e3;
    let raw = &instance.raw;
    let mut row = vec![
        bundle,
        part,
        network,
        number,
        raw.buses.len().to_string(),
        raw.loads.len().to_string(),
        raw.fixed_shunts.len().to_string(),
        raw.generators.len().to_string(),
        raw.lines.len().to_string(),
        raw.transformers.len().to_string(),
        raw.switched_shunts.len().to_string(),
        instance.contingencies.contingencies.len().to_string(),
        format!("{read_ms:.1}"),
    ];
    let groups = identical_generators(&instance.case);
    row.push(groups.len().to_string());
    row.push(groups.iter().map(Vec::len).sum::<usize>().to_string());

    // The base case: DC, then AC, diagnosed if it fails
    let case = &instance.case;
    let start = Instant::now();
    let dc_result = dc_opf_with_options(case, &DcOpfOptions::default());
    let dc = Solve::new(
        &dc_result
            .as_ref()
            .map(|s| (s.status, s.objective, s.iterations)),
        start,
    )
    .with_ties(
        case,
        dc_result.as_ref().ok().map(|s| s.pg_mw.as_slice()),
        OpfModel::Dc,
    );
    row.push(dc.columns());
    row.push(dc.ties_column());
    let options = AcOpfOptions::default();
    let ac_solve = ac(case, &options);
    row.push(ac_solve.columns());
    row.push(ac_solve.ties_column());
    row.push(
        match (
            ac_solve.converged() && dc.converged(),
            ac_solve.objective,
            dc.objective,
        ) {
            (true, Some(ac), Some(dc)) => format!("{:.9}", ac / dc),
            _ => String::new(),
        },
    );
    row.push(diagnosis(
        !ac_solve.converged(),
        case,
        &instance,
        |case, options| {
            let solve = ac(case, options);
            let converged = solve.converged();
            (solve.outcome, converged)
        },
    ));

    // The first contingency with an event, on the contingency case
    let first = instance
        .contingencies
        .contingencies
        .iter()
        .position(|c| c.event.is_some())
        .ok_or("no contingency has an event")?;
    let label = &instance.contingencies.contingencies[first].label;
    let element = match &instance.contingencies.contingencies[first].event {
        Some(ContingencyEvent::Branch { from, to, circuit }) => {
            format!("branch {from}-{to}-{circuit}")
        }
        Some(ContingencyEvent::Generator { bus, id }) => format!("generator {bus}-{id}"),
        other => return Err(format!("an event Challenge 1 doesn't have: {other:?}")),
    };
    let outage = &instance.outages[first];
    let contingency_case = instance.contingency_case();
    let (base, warm, solve) = contingency(&contingency_case, outage, &options);
    let failed = !(base.converged() && solve.converged());
    row.push(csv_text(label));
    row.push(element);
    row.push(base.columns());
    row.push(base.ties_column());
    row.push(warm.to_string());
    row.push(solve.columns());
    row.push(solve.ties_column());
    row.push(if warm && !solve.converged() {
        cold_outage(&contingency_case, outage, &options).columns()
    } else {
        ",,,".to_string()
    });
    row.push(diagnosis(
        failed,
        &contingency_case,
        &instance,
        |case, options| {
            let (base, _, solve) = contingency(case, outage, options);
            let converged = base.converged() && solve.converged();
            (format!("{} / {}", base.outcome, solve.outcome), converged)
        },
    ));
    Ok(row.join(","))
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().skip(1).collect();
    match args.as_slice() {
        [flag] if flag == "--header" => {
            println!("{HEADER}");
            ExitCode::SUCCESS
        }
        [scenario, data] => match run(Path::new(scenario), Path::new(data)) {
            Ok(line) => {
                println!("{line}");
                ExitCode::SUCCESS
            }
            Err(err) => {
                eprintln!("{scenario}: {err}");
                ExitCode::FAILURE
            }
        },
        _ => {
            eprintln!("usage: go_survey <scenario-dir> <data-dir> | go_survey --header");
            ExitCode::from(2)
        }
    }
}
