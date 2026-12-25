//! Times the DC or AC optimal power flow on one case and compares it with MATPOWER's, for the
//! survey of every MATPOWER case with costs that `scripts/benchmark-opf.sh` runs. The script runs
//! this once per case and model, each in its own process, so that it can limit time and memory
//! and record peak memory.
//!
//! Usage: `opf_survey --model dc|ac [--solver mips|mehrotra] [--kkt lu|ldlt|ldlt-uncorrected]
//! [--kkt-ordering amd|matched] [--line-search off|monotone|adaptive]
//! [--identical-generators tied|independent] <case.m> [<reference-dir>]`,
//! or `opf_survey --header`. The solver is MIPS by default, as in
//! MATPOWER, or the predictor-corrector method, each at MATPOWER's OPF settings
//! (`DcOpfOptions::mehrotra`, `AcOpfOptions::mehrotra`). The KKT matrix is factored by LU by default, or by the pivoted
//! LDLᵀ (`OpfSolver::with_kkt_factorization`), with the predictor-corrector method's inertia
//! correction on or, for `ldlt-uncorrected`, off. `--kkt` overrides the solver's own default (the
//! AC OPF's predictor-corrector settings factor by LDLᵀ), so `lu` is LU for every solver.
//! `--line-search` sets the predictor-corrector method's `LineSearch` (`Off` by default; MIPS
//! ignores it): `monotone` or `adaptive`, each of which needs LDLᵀ and turns the inertia
//! correction on. `--identical-generators` sets the options' `IdenticalGenerators`: `tied`, the
//! library's default, or `independent`, MATPOWER's own formulation, for its exact path.
//!
//! Prints one CSV line, with the columns in `HEADER`. Parsing and the OPF (model and solve
//! together, as MATPOWER's elapsed time covers its setup and solve) are each timed by their median
//! over repeated runs, for up to `BUDGET` or `MAX_RUNS` runs. Given a directory of MATPOWER's
//! results from `scripts/generate-reference.sh`, it also compares the results with MATPOWER's
//! (MP-Core) and, where they were generated, the legacy implementation's.

#[allow(dead_code)]
#[path = "../tests/common/reference.rs"]
mod reference;

use std::env;
use std::path::Path;
use std::process::ExitCode;
use std::time::{Duration, Instant};

use reference::{AcOpfReference, DcOpfReference};
use ybus_powerflow::case::Case;
use ybus_powerflow::opf::ac::{ac_opf_with_options, AcOpfOptions, AcOpfSolution};
use ybus_powerflow::opf::dc::{dc_opf_with_options, DcOpfOptions, DcOpfSolution};
use ybus_powerflow::opf::ties::{identical_generators, marginal_ties, OpfModel};
use ybus_powerflow::opf::{History, IterationMode, KktResiduals, LineSearch, Status};
use ybus_powerflow::opf::{
    IdenticalGenerators, KktFactorization, KktOrdering, KktStatistics, OpfSolver,
};

/// The columns.
///
/// - `outcome`: `converged`, `max iterations`, `numerical failure`, or the error.
/// - **Against MATPOWER (MP-Core):** its outcome (`matpower_success`), iterations, whether
///   Octave's least-squares fallback was taken (`singular`) and elapsed time; then the
///   objective's relative difference, the bus prices' relative differences (`LAM_P`, and `LAM_Q`
///   for AC; relative to each price's magnitude, at least 1), and the largest absolute
///   differences in the primal solution (angles, magnitudes, dispatch and flows) and in the bound
///   and flow-limit multipliers. The local tests judge the outcome, iterations, objective and bus
///   prices; the primal and multiplier differences are recorded, since degenerate problems leave
///   them non-unique.
/// - **Against the legacy implementation,** where its results were generated: its outcome,
///   iterations and time, and the same differences of ours from it and of it from MP-Core.
/// - **The solver and its KKT residuals** (last): `mips` or `mehrotra`, and the residuals at its
///   point and multipliers on the OPF's own problem, unscaled (`DcOpfSolution::residuals`),
///   empty for an error; then `analyses`, how many times the solver analyzed the KKT matrix
///   (1 when its pattern held for the whole solve).
/// - **The KKT factorization** (last): `lu`, `ldlt` or `ldlt-uncorrected`, the refinement steps over every solve,
///   and the inertia corrections (the predictor-corrector method with LDLᵀ only); then the
///   factorizations' statistics (`KktStatistics`), totals over the solve: the factorizations,
///   delayed pivots, 2×2 pivots and factor entries; and LDLᵀ's ordering, `amd` or `matched`
///   (`--kkt-ordering`, AMD by default; LU ignores it).
/// - **The line search** (last): `off`, `monotone` or `adaptive` (`--line-search`), then, from
///   the predictor-corrector method's record (empty for MIPS or an error): the line search's
///   halvings over the solve (`backtracks`), the steps taken with a second-order correction,
///   the restoration phases and their iterations, and the adaptive barrier's switches to fixed
///   mode, its returns to free mode, and its fixed-mode iterations.
/// - **Identical generators** (last): `tied` or `independent` (`--identical-generators`), the
///   case's groups of identical generators and the units in them (`opf::ties::
///   identical_generators`), and, for a solve that didn't converge, the tie analysis of its
///   point: the units in its marginal ties (`opf::ties::marginal_ties`), empty otherwise.
const HEADER: &str = "case,buses,branches,generators,model,parse_ms,opf_ms,opf_runs,outcome,\
                      iterations,matpower_success,matpower_iterations,singular,matpower_ms,\
                      objective_rel,lam_p_rel,lam_q_rel,primal_abs,multiplier_abs,\
                      legacy_success,legacy_iterations,legacy_ms,\
                      legacy_objective_rel,legacy_lam_p_rel,legacy_lam_q_rel,legacy_primal_abs,\
                      legacy_multiplier_abs,cores_objective_rel,cores_lam_p_rel,cores_lam_q_rel,\
                      cores_primal_abs,cores_multiplier_abs,solver,kkt_stationarity,\
                      kkt_feasibility,kkt_complementarity,kkt_dual_feasibility,\
                      analyses,kkt_factorization,refinement_steps,inertia_corrections,\
                      kkt_factorizations,kkt_delays,kkt_two_by_two,kkt_factor_entries,kkt_ordering,\
                      line_search,backtracks,second_order,restorations,restoration_iterations,\
                      switches,returns,fixed_iterations,identical_generators,tie_groups,\
                      tie_units,marginal_tie_units";

/// What the predictor-corrector method's line search did over a solve, from its record
#[derive(Clone, Copy, Default)]
struct LineSearchCounts {
    backtracks: usize,
    second_order: usize,
    restorations: usize,
    restoration_iterations: usize,
    switches: usize,
    returns: usize,
    fixed_iterations: usize,
}

impl LineSearchCounts {
    /// From a solve's record; none for MIPS's
    fn of(history: &History) -> Option<LineSearchCounts> {
        let History::Mehrotra(records) = history else {
            return None;
        };
        let mut counts = LineSearchCounts::default();
        // The first record is the starting point's
        for (k, r) in records.iter().enumerate().skip(1) {
            counts.backtracks += r.backtracks;
            counts.second_order += usize::from(r.second_order);
            match r.mode {
                IterationMode::Restoration => {
                    counts.restorations += 1;
                    counts.restoration_iterations += r.restoration_iterations;
                }
                IterationMode::Fixed => counts.fixed_iterations += 1,
                _ => {}
            }
            if let Some(previous) = records.get(k - 1).filter(|_| k > 1) {
                let (was_free, is_free) = (
                    previous.mode == IterationMode::Free,
                    r.mode == IterationMode::Free,
                );
                counts.switches += usize::from(was_free && !is_free);
                counts.returns += usize::from(!was_free && is_free);
            }
        }
        Some(counts)
    }

    fn columns(counts: Option<LineSearchCounts>) -> String {
        counts.map_or(",,,,,,".to_string(), |c| {
            format!(
                "{},{},{},{},{},{},{}",
                c.backtracks,
                c.second_order,
                c.restorations,
                c.restoration_iterations,
                c.switches,
                c.returns,
                c.fixed_iterations
            )
        })
    }
}

/// `--line-search`'s values
fn line_search_name(line_search: LineSearch) -> &'static str {
    match line_search {
        LineSearch::MonotoneFilter => "monotone",
        LineSearch::AdaptiveFilter => "adaptive",
        _ => "off",
    }
}

/// Sets the predictor-corrector method's line search; MIPS has none
fn with_line_search(mut solver: OpfSolver, line_search: LineSearch) -> OpfSolver {
    if let OpfSolver::Mehrotra(options) = &mut solver {
        options.line_search = line_search;
    }
    solver
}

/// How long to keep repeating a step for its median time
const BUDGET: Duration = Duration::from_secs(1);
/// The most runs of a step
const MAX_RUNS: usize = 101;

#[derive(Clone, Copy, PartialEq)]
enum Model {
    Dc,
    Ac,
}

#[derive(Clone, Copy, PartialEq)]
enum Solver {
    Mips,
    Mehrotra,
}

/// The KKT factorization, and for LDLᵀ whether the predictor-corrector method corrects the
/// inertia (MIPS never does)
#[derive(Clone, Copy, PartialEq)]
enum Kkt {
    Lu,
    Ldlt,
    LdltUncorrected,
}

impl Kkt {
    fn configure(self, solver: OpfSolver) -> OpfSolver {
        let factorization = match self {
            Kkt::Lu => KktFactorization::Lu,
            Kkt::Ldlt | Kkt::LdltUncorrected => KktFactorization::Ldlt,
        };
        let mut solver = solver.with_kkt_factorization(factorization);
        if let OpfSolver::Mehrotra(options) = &mut solver {
            options.inertia_correction = self != Kkt::LdltUncorrected;
        }
        solver
    }

    fn name(self) -> &'static str {
        match self {
            Kkt::Lu => "lu",
            Kkt::Ldlt => "ldlt",
            Kkt::LdltUncorrected => "ldlt-uncorrected",
        }
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.as_slice() == ["--header"] {
        println!("{HEADER}");
        return ExitCode::SUCCESS;
    }
    let (model, rest) = match args.as_slice() {
        [flag, model, rest @ ..] if flag == "--model" && model == "dc" => (Model::Dc, rest),
        [flag, model, rest @ ..] if flag == "--model" && model == "ac" => (Model::Ac, rest),
        _ => return usage(),
    };
    let (solver, rest) = match rest {
        [flag, solver, rest @ ..] if flag == "--solver" && solver == "mips" => (Solver::Mips, rest),
        [flag, solver, rest @ ..] if flag == "--solver" && solver == "mehrotra" => {
            (Solver::Mehrotra, rest)
        }
        [flag, ..] if flag == "--solver" => return usage(),
        rest => (Solver::Mips, rest),
    };
    let (kkt, rest) = match rest {
        [flag, kkt, rest @ ..] if flag == "--kkt" => match kkt.as_str() {
            "lu" => (Kkt::Lu, rest),
            "ldlt" => (Kkt::Ldlt, rest),
            "ldlt-uncorrected" => (Kkt::LdltUncorrected, rest),
            _ => return usage(),
        },
        rest => (Kkt::Lu, rest),
    };
    let (ordering, rest) = match rest {
        [flag, ordering, rest @ ..] if flag == "--kkt-ordering" => match ordering.as_str() {
            "amd" => (KktOrdering::Amd, rest),
            "matched" => (KktOrdering::Matched, rest),
            _ => return usage(),
        },
        rest => (KktOrdering::Amd, rest),
    };
    let (line_search, rest) = match rest {
        [flag, line_search, rest @ ..] if flag == "--line-search" => match line_search.as_str() {
            "off" => (LineSearch::Off, rest),
            "monotone" => (LineSearch::MonotoneFilter, rest),
            "adaptive" => (LineSearch::AdaptiveFilter, rest),
            _ => return usage(),
        },
        rest => (LineSearch::Off, rest),
    };
    let (identical, rest) = match rest {
        [flag, mode, rest @ ..] if flag == "--identical-generators" => match mode.as_str() {
            "tied" => (IdenticalGenerators::Tied, rest),
            "independent" => (IdenticalGenerators::Independent, rest),
            _ => return usage(),
        },
        rest => (IdenticalGenerators::Tied, rest),
    };
    let (case, references) = match rest {
        [case] => (case, None),
        [case, references] => (case, Some(Path::new(references))),
        _ => return usage(),
    };
    let settings = Settings {
        model,
        solver,
        kkt,
        ordering,
        line_search,
        identical,
    };
    match survey(Path::new(case), references, settings) {
        Ok(line) => {
            println!("{line}");
            ExitCode::SUCCESS
        }
        Err(err) => {
            eprintln!("{case}: {err}");
            ExitCode::FAILURE
        }
    }
}

/// How a case is solved, from the arguments
struct Settings {
    model: Model,
    solver: Solver,
    kkt: Kkt,
    ordering: KktOrdering,
    line_search: LineSearch,
    identical: IdenticalGenerators,
}

fn usage() -> ExitCode {
    eprintln!(
        "usage: opf_survey --model dc|ac [--solver mips|mehrotra] [--kkt lu|ldlt|ldlt-uncorrected] \
         [--kkt-ordering amd|matched] [--line-search off|monotone|adaptive] \
         [--identical-generators tied|independent] <case.m> [<reference-dir>] | --header"
    );
    ExitCode::from(2)
}

/// The quantities two OPF results are compared by.
struct Fields {
    objective: f64,
    success: bool,
    /// How our solve ended, and its KKT residuals (none for a reference)
    status: Option<Status>,
    residuals: Option<KktResiduals>,
    analyses: Option<usize>,
    /// The refinement steps and inertia corrections (none for a reference)
    refinement_steps: Option<usize>,
    inertia_corrections: Option<usize>,
    /// The KKT factorizations' statistics (none for a reference)
    kkt: Option<KktStatistics>,
    /// The predictor-corrector method's line search counts (none for MIPS or a reference)
    line_search: Option<LineSearchCounts>,
    iterations: usize,
    lam_p: Vec<f64>,
    /// `LAM_Q`, for AC only
    lam_q: Option<Vec<f64>>,
    primal: Vec<Vec<f64>>,
    multipliers: Vec<Vec<f64>>,
}

impl Fields {
    fn dc(s: &DcOpfSolution) -> Fields {
        Fields {
            objective: s.objective,
            success: s.converged(),
            status: Some(s.status),
            residuals: Some(s.residuals),
            analyses: Some(s.solver.analyses),
            refinement_steps: Some(s.solver.refinement_steps),
            inertia_corrections: Some(s.solver.inertia_corrections),
            kkt: Some(s.solver.kkt),
            line_search: LineSearchCounts::of(&s.solver.history),
            iterations: s.iterations,
            lam_p: s.lam_p.clone(),
            lam_q: None,
            primal: vec![s.va_deg.clone(), s.pg_mw.clone(), s.pf_mw.clone()],
            multipliers: vec![
                s.mu_pmin.clone(),
                s.mu_pmax.clone(),
                s.mu_sf.clone(),
                s.mu_st.clone(),
                s.mu_angmin.clone(),
                s.mu_angmax.clone(),
            ],
        }
    }

    fn dc_reference(r: &DcOpfReference) -> Fields {
        Fields {
            objective: r.objective,
            success: r.success,
            status: None,
            residuals: None,
            analyses: None,
            refinement_steps: None,
            inertia_corrections: None,
            kkt: None,
            line_search: None,
            iterations: r.iterations,
            lam_p: r.lam_p.clone(),
            lam_q: None,
            primal: vec![r.va_deg.clone(), r.pg_mw.clone(), r.pf_mw.clone()],
            multipliers: vec![
                r.mu_pmin.clone(),
                r.mu_pmax.clone(),
                r.mu_sf.clone(),
                r.mu_st.clone(),
                r.mu_angmin.clone(),
                r.mu_angmax.clone(),
            ],
        }
    }

    fn ac(s: &AcOpfSolution) -> Fields {
        Fields {
            objective: s.objective,
            success: s.converged(),
            status: Some(s.status),
            residuals: Some(s.residuals),
            analyses: Some(s.solver.analyses),
            refinement_steps: Some(s.solver.refinement_steps),
            inertia_corrections: Some(s.solver.inertia_corrections),
            kkt: Some(s.solver.kkt),
            line_search: LineSearchCounts::of(&s.solver.history),
            iterations: s.iterations,
            lam_p: s.lam_p.clone(),
            lam_q: Some(s.lam_q.clone()),
            primal: vec![
                s.vm_pu.clone(),
                s.va_deg.clone(),
                s.pg_mw.clone(),
                s.qg_mvar.clone(),
                s.pf_mw.clone(),
                s.qf_mvar.clone(),
                s.pt_mw.clone(),
                s.qt_mvar.clone(),
            ],
            multipliers: vec![
                s.mu_vmin.clone(),
                s.mu_vmax.clone(),
                s.mu_pmin.clone(),
                s.mu_pmax.clone(),
                s.mu_qmin.clone(),
                s.mu_qmax.clone(),
                s.mu_sf.clone(),
                s.mu_st.clone(),
                s.mu_angmin.clone(),
                s.mu_angmax.clone(),
            ],
        }
    }

    fn ac_reference(r: &AcOpfReference) -> Fields {
        Fields {
            objective: r.objective,
            success: r.success,
            status: None,
            residuals: None,
            analyses: None,
            refinement_steps: None,
            inertia_corrections: None,
            kkt: None,
            line_search: None,
            iterations: r.iterations,
            lam_p: r.lam_p.clone(),
            lam_q: Some(r.lam_q.clone()),
            primal: vec![
                r.vm_pu.clone(),
                r.va_deg.clone(),
                r.pg_mw.clone(),
                r.qg_mvar.clone(),
                r.pf_mw.clone(),
                r.qf_mvar.clone(),
                r.pt_mw.clone(),
                r.qt_mvar.clone(),
            ],
            multipliers: vec![
                r.mu_vmin.clone(),
                r.mu_vmax.clone(),
                r.mu_pmin.clone(),
                r.mu_pmax.clone(),
                r.mu_qmin.clone(),
                r.mu_qmax.clone(),
                r.mu_sf.clone(),
                r.mu_st.clone(),
                r.mu_angmin.clone(),
                r.mu_angmax.clone(),
            ],
        }
    }
}

/// The largest `|a − e|` over corresponding vectors, or NaN if any is NaN or a length differs.
fn largest_absolute(actual: &[Vec<f64>], expected: &[Vec<f64>]) -> f64 {
    actual
        .iter()
        .zip(expected)
        .flat_map(|(a, e)| {
            let lengths_differ = (a.len() != e.len()).then_some(f64::NAN);
            a.iter()
                .zip(e)
                .map(|(a, e)| (a - e).abs())
                .chain(lengths_differ)
                .collect::<Vec<_>>()
        })
        .fold(0.0, |largest, d| {
            if d.is_nan() || d > largest {
                d
            } else {
                largest
            }
        })
}

/// The five differences of `a` from `b`, as CSV fields: the objective's relative difference, the
/// bus prices' relative differences, and the largest primal and multiplier differences.
fn differences(a: &Fields, b: &Fields) -> String {
    let objective = (a.objective - b.objective).abs() / b.objective.abs().max(1.0);
    let lam_q = match (&a.lam_q, &b.lam_q) {
        (Some(a), Some(b)) => format!("{:e}", reference::relative_difference(a, b)),
        _ => String::new(),
    };
    format!(
        "{objective:e},{:e},{lam_q},{:e},{:e}",
        reference::relative_difference(&a.lam_p, &b.lam_p),
        largest_absolute(&a.primal, &b.primal),
        largest_absolute(&a.multipliers, &b.multipliers),
    )
}

/// The CSV line for the case at `path`. Errors only if the case can't be read; an OPF that fails
/// is reported in the line.
fn survey(path: &Path, references: Option<&Path>, settings: Settings) -> Result<String, String> {
    let Settings {
        model,
        solver,
        kkt: factorization,
        ordering,
        line_search,
        identical,
    } = settings;
    let name = path
        .file_stem()
        .and_then(|stem| stem.to_str())
        .ok_or("the case path has no file name")?;
    let (parse, _, case) = time(|| Case::from_path(path));
    let case = case.map_err(|err| err.to_string())?;
    let (opf, runs, ours) = match model {
        Model::Dc => {
            let mut options = match solver {
                Solver::Mips => DcOpfOptions::default(),
                Solver::Mehrotra => DcOpfOptions::mehrotra(),
            };
            options.solver = with_line_search(
                factorization
                    .configure(options.solver)
                    .with_kkt_ordering(ordering),
                line_search,
            );
            options.identical_generators = identical;
            // The named solver alone, without the fall-back, as the earlier records ran
            options.fallback = None;
            let (t, n, s) = time(|| dc_opf_with_options(&case, &options));
            (t, n, s.map(|s| Fields::dc(&s)))
        }
        Model::Ac => {
            let mut options = match solver {
                Solver::Mips => AcOpfOptions::default(),
                Solver::Mehrotra => AcOpfOptions::mehrotra(),
            };
            options.solver = with_line_search(
                factorization
                    .configure(options.solver)
                    .with_kkt_ordering(ordering),
                line_search,
            );
            options.identical_generators = identical;
            // The named solver alone, without the fall-back, as the earlier records ran
            options.fallback = None;
            let (t, n, s) = time(|| ac_opf_with_options(&case, &options));
            (t, n, s.map(|s| Fields::ac(&s)))
        }
    };
    let (outcome, iterations) = match &ours {
        Ok(fields) => (
            match fields.status.expect("our own solve has a status") {
                Status::Converged => "converged",
                Status::MaxIterations => "max iterations",
                Status::NumericalFailure => "numerical failure",
            }
            .to_string(),
            fields.iterations.to_string(),
        ),
        Err(err) => (
            format!("error: {}", err.to_string().replace(',', ";")),
            String::new(),
        ),
    };
    let (run, legacy_run) = match model {
        Model::Dc => ("dcopf", "dcopf_legacy"),
        Model::Ac => ("opf", "opf_legacy"),
    };
    let read = |dir: &Path, run: &str| -> Option<Result<(Fields, bool), String>> {
        dir.join(format!("{name}_{run}_summary.csv"))
            .is_file()
            .then(|| match model {
                Model::Dc => reference::read_dcopf(dir, name, run)
                    .map(|r| (Fields::dc_reference(&r), r.singular)),
                Model::Ac => reference::read_acopf(dir, name, run)
                    .map(|r| (Fields::ac_reference(&r), r.singular)),
            })
    };
    let milliseconds_of = |dir: &Path, run: &str| {
        reference::read_time(dir, name, run).map_or(String::new(), |s| format!("{:.3}", s * 1e3))
    };
    let empty_differences = ",,,,";
    let (core, legacy) = match references {
        Some(dir) => {
            let core = read(dir, run).transpose()?;
            let legacy = read(dir, legacy_run).transpose()?;
            let core_columns = match (&core, &ours) {
                (Some((theirs, singular)), Ok(ours)) => format!(
                    "{},{},{},{},{}",
                    theirs.success,
                    theirs.iterations,
                    singular,
                    milliseconds_of(dir, run),
                    differences(ours, theirs)
                ),
                (Some((theirs, singular)), Err(_)) => format!(
                    "{},{},{},{},{empty_differences}",
                    theirs.success,
                    theirs.iterations,
                    singular,
                    milliseconds_of(dir, run)
                ),
                (None, _) => format!(",,,,{empty_differences}"),
            };
            let legacy_columns = match (&legacy, &ours, &core) {
                (Some((legacy, _)), ours, core) => {
                    let against_ours = match ours {
                        Ok(ours) => differences(ours, legacy),
                        Err(_) => empty_differences.to_string(),
                    };
                    let cores = match core {
                        Some((core, _)) => differences(legacy, core),
                        None => empty_differences.to_string(),
                    };
                    format!(
                        "{},{},{},{against_ours},{cores}",
                        legacy.success,
                        legacy.iterations,
                        milliseconds_of(dir, legacy_run)
                    )
                }
                (None, _, _) => format!(",,,{empty_differences},{empty_differences}"),
            };
            (core_columns, legacy_columns)
        }
        None => (
            format!(",,,,{empty_differences}"),
            format!(",,,{empty_differences},{empty_differences}"),
        ),
    };
    let model_name = match model {
        Model::Dc => "dc",
        Model::Ac => "ac",
    };
    let solver_name = match solver {
        Solver::Mips => "mips",
        Solver::Mehrotra => "mehrotra",
    };
    let kkt = match ours.as_ref().ok().and_then(|fields| fields.residuals) {
        Some(r) => format!(
            "{:e},{:e},{:e},{:e}",
            r.stationarity, r.feasibility, r.complementarity, r.dual_feasibility
        ),
        None => ",,,".to_string(),
    };
    let analyses = ours
        .as_ref()
        .ok()
        .and_then(|fields| fields.analyses)
        .map_or(String::new(), |n| n.to_string());
    let kkt_name = factorization.name();
    let ordering_name = match ordering {
        KktOrdering::Matched => "matched",
        _ => "amd",
    };
    let count = |n: Option<usize>| n.map_or(String::new(), |n| n.to_string());
    let (refinement_steps, inertia_corrections) = match ours.as_ref() {
        Ok(fields) => (
            count(fields.refinement_steps),
            count(fields.inertia_corrections),
        ),
        Err(_) => (String::new(), String::new()),
    };
    let statistics = match ours.as_ref().ok().and_then(|fields| fields.kkt) {
        Some(k) => format!(
            "{},{},{},{}",
            k.factorizations, k.delays, k.two_by_two, k.factor_entries
        ),
        None => ",,,".to_string(),
    };
    // The identical generators, and a failed solve's marginal ties at its point
    let groups = identical_generators(&case);
    let marginal = match ours.as_ref() {
        Ok(fields) if !fields.success => {
            let pg_mw = &fields.primal[if model == Model::Dc { 1 } else { 2 }];
            let kind = match model {
                Model::Dc => OpfModel::Dc,
                Model::Ac => OpfModel::Ac,
            };
            marginal_ties(&case, pg_mw, kind, identical)
                .map_err(|err| err.to_string())?
                .units
                .to_string()
        }
        _ => String::new(),
    };
    let identical_name = match identical {
        IdenticalGenerators::Independent => "independent",
        _ => "tied",
    };
    let ties = format!(
        "{identical_name},{},{},{marginal}",
        groups.len(),
        groups.iter().map(Vec::len).sum::<usize>()
    );
    Ok(format!(
        "{name},{},{},{},{model_name},{:.3},{:.3},{runs},{outcome},{iterations},{core},{legacy},\
         {solver_name},{kkt},{analyses},{kkt_name},{refinement_steps},{inertia_corrections},\
         {statistics},{ordering_name},{},{},{ties}",
        case.bus.len(),
        case.branch.len(),
        case.generator.len(),
        milliseconds(parse),
        milliseconds(opf),
        line_search_name(line_search),
        LineSearchCounts::columns(ours.as_ref().ok().and_then(|fields| fields.line_search)),
    ))
}

/// Runs `step` until `BUDGET` has passed or it has run `MAX_RUNS` times, and returns its median
/// time (the upper one, for an even number of runs) and number of runs, with the last run's
/// result.
fn time<T>(mut step: impl FnMut() -> T) -> (Duration, usize, T) {
    let start = Instant::now();
    let mut times = vec![];
    loop {
        let run = Instant::now();
        let result = step();
        times.push(run.elapsed());
        if start.elapsed() >= BUDGET || times.len() >= MAX_RUNS {
            times.sort();
            return (times[times.len() / 2], times.len(), result);
        }
    }
}

fn milliseconds(duration: Duration) -> f64 {
    duration.as_secs_f64() * 1e3
}
