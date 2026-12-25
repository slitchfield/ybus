//! Reads one GO Challenge 1 scenario and solves its optimal power flows, for the survey of every
//! scenario that `scripts/benchmark-go.sh` runs (`docs/GoParserChecklist.md`, phase G5, and
//! `docs/ScopfChecklist.md`, phase S1, each judged by the bar written there before it ran). The
//! script runs this once per scenario, each in its own process, so that it can limit time and
//! memory and record peak memory.
//!
//! Usage: `go_survey <scenario-dir> <data-dir>`, or `go_survey --header`. `<data-dir>` is the
//! folder the bundles are in, such as `testdata/go-c1`; the scenario's path below it names it.
//!
//! Prints one CSV line, with the columns in `HEADER`:
//! 1. **Reading:** `GoInstance::from_scenario_dir`, timed, and the scenario's sizes.
//! 2. **The DC OPF** of the base case, `GoInstance::case`, with `DcOpfOptions::default()`.
//! 3. **The AC OPF** of the base case with `AcOpfOptions::default()`, from MATPOWER's starting
//!    point, its switched shunts variables. If it fails, it's solved again with each
//!    relaxation alone, then all three (see `Relaxation`), and on the unrelaxed case with the
//!    switched shunts held at their settings (`SwitchedShunts::Fixed`), and with
//!    `AcOpfOptions::mehrotra()`. It's a solver failure only if none of those converges: the
//!    relaxations interact, so all three can fail where one alone converges. (Until S1, a
//!    fourth relaxation made each switched shunt a zero-cost generator.)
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
use ybus_powerflow::case::{BusType, Case};
use ybus_powerflow::opf::ac::{AcOpfModel, AcOpfOptions, AcOpfSolution};
use ybus_powerflow::opf::batch::OpfOutage;
use ybus_powerflow::opf::dc::{dc_opf_with_options, DcOpfOptions};
use ybus_powerflow::opf::ties::{identical_generators, marginal_ties, OpfModel};
use ybus_powerflow::opf::{IdenticalGenerators, OpfStart, Solution, Status, SwitchedShunts};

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
///   bus for AC), empty where it converged or returned an error; and `_fallback`, empty unless
///   MIPS ended without converging and the OPF fell back to the predictor-corrector method
///   (`AcOpfOptions::fallback`, on by default, `docs/ScopfChecklist.md` S1), when it's MIPS's
///   outcome and iterations, such as `max iterations/150`: the solve's other columns are then
///   the fall-back's, with `_ms` the two together.
/// - `ac_dc_ratio`: the AC objective over the DC one, where both converged.
/// - **The switched shunts** (`docs/ScopfChecklist.md`, S1's bar, item 7): the base case's
///   switched shunt variables (`shunt_variables`: in service at a bus that isn't isolated),
///   how many of them have a BINIT outside their range (`shunts_binit_outside`), and how many
///   ended at a limit of their range (`ac_shunts_at_limit`, within `AT_LIMIT_MVAR`, ranges
///   narrower than that left out; empty for an error).
/// - **The AC diagnosis,** empty where the AC OPF converged: the outcome with reactive limits
///   widened (`ac_reactive`), ratings removed (`ac_ratings`), voltage limits widened
///   (`ac_voltage`) and all three (`ac_all`), with the switched shunts held at their settings
///   (`ac_fixed`, `SwitchedShunts::Fixed`), each with the default fall-back, and with the
///   predictor-corrector alone (`ac_mehrotra`, which repeats the fall-back's solve), and
///   `ac_solver_failure`, `true` if none of those converged.
/// - **The contingency:** its `ctg_label` and `ctg_element` (`branch <from>-<to>-<circuit>` or
///   `generator <bus>-<id>`), its base's solve (`ctg_base_`), whether the outage started warm
///   (`ctg_warm`), and the outage's solve (`ctg_`); then, where the outage started warm and
///   failed, the outage solved cold (`ctg_cold_`), and otherwise empty columns.
/// - **The contingency's diagnosis,** empty where both converged: each relaxation's outcomes,
///   as `<base outcome> / <outage outcome>`, then `ctg_mehrotra` and `ctg_solver_failure` as
///   for the base case, a run converging when both its solves do.
const HEADER: &str = "bundle,part,network,scenario,buses,loads,fixed_shunts,generators,lines,\
                      transformers,switched_shunts,contingencies,read_ms,tie_groups,tie_units,\
                      dc_outcome,dc_objective,dc_iterations,dc_ms,dc_marginal_tie_units,dc_fallback,\
                      ac_outcome,ac_objective,ac_iterations,ac_ms,ac_marginal_tie_units,\
                      ac_fallback,\
                      ac_dc_ratio,shunt_variables,shunts_binit_outside,ac_shunts_at_limit,\
                      ac_reactive,ac_ratings,ac_voltage,ac_all,ac_fixed,ac_mehrotra,\
                      ac_solver_failure,\
                      ctg_label,ctg_element,\
                      ctg_base_outcome,ctg_base_objective,ctg_base_iterations,ctg_base_ms,\
                      ctg_base_marginal_tie_units,ctg_base_fallback,\
                      ctg_warm,ctg_outcome,ctg_objective,ctg_iterations,ctg_ms,\
                      ctg_marginal_tie_units,ctg_fallback,\
                      ctg_cold_outcome,ctg_cold_objective,ctg_cold_iterations,ctg_cold_ms,\
                      ctg_cold_fallback,\
                      ctg_reactive,ctg_ratings,ctg_voltage,ctg_all,ctg_fixed,ctg_mehrotra,\
                      ctg_solver_failure";

/// A model difference relaxed to diagnose a failed AC OPF (the bar's item 5).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Relaxation {
    /// Every generator's reactive limits widened to ±9,999 MVAr. Not removed: reactive power
    /// costs nothing, so at a bus with two or more generators, unbounded limits leave the split
    /// between them undetermined and the KKT system singular, where a finite bound's barrier
    /// term fixes it
    Reactive,
    /// Every branch's `rate_a_mva` 0, which MATPOWER reads as no limit
    Ratings,
    /// Every bus's voltage limits [0.5, 1.5] p.u.
    Voltage,
}

const RELAXATIONS: [Relaxation; 3] = [
    Relaxation::Reactive,
    Relaxation::Ratings,
    Relaxation::Voltage,
];

/// `case` with `relaxations` applied
fn relaxed(case: &Case, relaxations: &[Relaxation]) -> Case {
    let mut case = case.clone();
    for relaxation in relaxations {
        match relaxation {
            Relaxation::Reactive => {
                for generator in &mut case.generator {
                    generator.qmin_mvar = -9999.0;
                    generator.qmax_mvar = 9999.0;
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
    /// MIPS's outcome and iterations, where it failed and the OPF fell back
    fallback: Option<(Status, usize)>,
}

/// A solve's status, objective and iterations, and the first attempt's status and iterations
/// where the OPF fell back
type Summary = (Status, f64, usize, Option<(Status, usize)>);

impl Solve {
    fn new<E: fmt::Display>(result: &Result<Summary, E>, start: Instant) -> Solve {
        let ms = start.elapsed().as_secs_f64() * 1e3;
        match result {
            Ok((status, objective, iterations, fallback)) => Solve {
                outcome: status_name(*status).to_string(),
                objective: Some(*objective),
                iterations: Some(*iterations),
                ms,
                marginal_tie_units: None,
                fallback: *fallback,
            },
            Err(err) => Solve {
                outcome: format!("error: {}", csv_text(&err.to_string())),
                objective: None,
                iterations: None,
                ms,
                marginal_tie_units: None,
                fallback: None,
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

    /// The tie analysis's and the fall-back's columns
    fn ties_column(&self) -> String {
        format!(
            "{},{}",
            self.marginal_tie_units
                .map_or(String::new(), |units| units.to_string()),
            self.fallback_column()
        )
    }

    /// The fall-back's column: MIPS's outcome and iterations, where the OPF fell back
    fn fallback_column(&self) -> String {
        self.fallback.map_or(String::new(), |(status, iterations)| {
            format!("{}/{iterations}", status_name(status))
        })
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

fn summary(solution: &AcOpfSolution) -> Summary {
    (
        solution.status,
        solution.objective,
        solution.iterations,
        first_attempt(solution.first_attempt.as_ref()),
    )
}

fn first_attempt(attempt: Option<&Solution>) -> Option<(Status, usize)> {
    attempt.map(|attempt| (attempt.status, attempt.iterations))
}

/// How far from a limit a switched shunt counts as at it (MVAr): 1e-4 p.u. on a 100 MVA base,
/// past an interior point's distance from a binding bound
const AT_LIMIT_MVAR: f64 = 1e-2;

/// The AC OPF of `case`, cold, timed from building its model, with the number of switched
/// shunt variables that ended at a limit of a range wider than `AT_LIMIT_MVAR`, where it
/// returned a solution
fn ac(case: &Case, options: &AcOpfOptions) -> (Solve, Option<usize>) {
    let start = Instant::now();
    let result =
        AcOpfModel::with_options(case, options).and_then(|model| model.solve(case, options));
    let at_limit = result.as_ref().ok().map(|solution| {
        variables(case)
            .filter(|&row| {
                let shunt = &case.switched_shunt[row];
                let b = solution.switched_bs_mvar[row];
                shunt.bmax_mvar - shunt.bmin_mvar > AT_LIMIT_MVAR
                    && ((b - shunt.bmin_mvar).abs() <= AT_LIMIT_MVAR
                        || (b - shunt.bmax_mvar).abs() <= AT_LIMIT_MVAR)
            })
            .count()
    });
    let solve = Solve::new(&result.as_ref().map(summary), start).with_ties(
        case,
        result.as_ref().ok().map(|s| s.pg_mw.as_slice()),
        OpfModel::Ac,
    );
    (solve, at_limit)
}

/// The switched shunts the AC OPF makes variables, by row: in service, at a bus that isn't
/// isolated
fn variables(case: &Case) -> impl Iterator<Item = usize> + '_ {
    let rows = case.bus_indices();
    (0..case.switched_shunt.len()).filter(move |&row| {
        let shunt = &case.switched_shunt[row];
        shunt.status
            && rows
                .get(&shunt.bus_label)
                .is_some_and(|&bus| case.bus[bus].bus_type != BusType::Isolated)
    })
}

/// A contingency on `case`: its base, cold, then `outage` on its own model, warm from the base
/// if the base converged, as `ac_opf_outages` with `BatchStart::Warm` solves it. Returns the
/// base's solve, whether the outage started warm, and the outage's solve, with each failed
/// solve's tie analysis.
fn contingency(case: &Case, outage: &OpfOutage, options: &AcOpfOptions) -> (Solve, bool, Solve) {
    let start = Instant::now();
    let base = AcOpfModel::with_options(case, options).and_then(|model| {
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
                let own = AcOpfModel::with_options(changed, options)?;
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
            AcOpfModel::with_options(changed, options)
                .and_then(|model| model.solve(changed, options))
                .map_err(|err| err.to_string())
        });
    Solve::new(&result.as_ref().map(summary), start)
}

/// The diagnosis columns: `solve` run on `case` with each relaxation alone, then all three,
/// then with the switched shunts held at their settings (`SwitchedShunts::Fixed`), then with
/// the predictor-corrector, and whether none converged; or empty columns if `failed` is false
fn diagnosis(
    failed: bool,
    case: &Case,
    solve: impl Fn(&Case, &AcOpfOptions) -> (String, bool),
) -> String {
    if !failed {
        return ",,,,,,".to_string();
    }
    let options = AcOpfOptions::default();
    let mut runs: Vec<(String, bool)> = RELAXATIONS
        .iter()
        .map(|&relaxation| solve(&relaxed(case, &[relaxation]), &options))
        .collect();
    runs.push(solve(&relaxed(case, &RELAXATIONS), &options));
    let mut fixed = AcOpfOptions::default();
    fixed.switched_shunts = SwitchedShunts::Fixed;
    runs.push(solve(case, &fixed));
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
        &dc_result.as_ref().map(|s| {
            (
                s.status,
                s.objective,
                s.iterations,
                first_attempt(s.first_attempt.as_ref()),
            )
        }),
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
    let (ac_solve, at_limit) = ac(case, &options);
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
    row.push(variables(case).count().to_string());
    row.push(
        variables(case)
            .filter(|&row| {
                let shunt = &case.switched_shunt[row];
                shunt.bs_mvar < shunt.bmin_mvar || shunt.bs_mvar > shunt.bmax_mvar
            })
            .count()
            .to_string(),
    );
    row.push(at_limit.map_or(String::new(), |count| count.to_string()));
    row.push(diagnosis(!ac_solve.converged(), case, |case, options| {
        let (solve, _) = ac(case, options);
        let converged = solve.converged();
        (solve.outcome, converged)
    }));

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
        let cold = cold_outage(&contingency_case, outage, &options);
        format!("{},{}", cold.columns(), cold.fallback_column())
    } else {
        ",,,,".to_string()
    });
    row.push(diagnosis(failed, &contingency_case, |case, options| {
        let (base, _, solve) = contingency(case, outage, options);
        let converged = base.converged() && solve.converged();
        (format!("{} / {}", base.outcome, solve.outcome), converged)
    }));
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
