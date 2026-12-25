//! The OPFs' solver fall-back (`AcOpfOptions::fallback`, `DcOpfOptions::fallback`, goal 3's
//! phase S1 in `docs/ScopfChecklist.md`): a solve that ends without converging is solved again,
//! cold, by the fall-back, which is the predictor-corrector method by default, and the solution
//! keeps the first attempt. A converged solve is untouched, and a refusal isn't retried.

use ybus_powerflow::case::Case;
use ybus_powerflow::opf::ac::{AcOpfModel, AcOpfOptions};
use ybus_powerflow::opf::dc::{DcOpfModel, DcOpfOptions};
use ybus_powerflow::opf::{
    History, InteriorPointError, KktFactorization, LineSearch, OpfSolver, OpfStart, Status,
};
use ybus_powerflow::powerflow_error::PowerflowError;

/// Three buses in a ring, two generators with different costs, and a branch limit that binds
const CASE: &str = "function mpc = ring3
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.0 0 135 1 1.05 0.95;
2 2 30 10 0 0 1 1.0 0 135 1 1.05 0.95;
3 1 90 30 0 0 1 1.0 0 135 1 1.05 0.95;
];
mpc.gen = [
1 0 0 200 -200 1 100 1 300 0 0 0 0 0 0 0 0 0 0 0 0;
2 0 0 200 -200 1 100 1 300 0 0 0 0 0 0 0 0 0 0 0 0;
];
mpc.branch = [
1 2 0.02 0.1 0.02 0 0 0 0 0 1 -360 360;
2 3 0.02 0.1 0.02 0 0 0 0 0 1 -360 360;
1 3 0.03 0.15 0.02 60 60 60 0 0 1 -360 360;
];
mpc.gencost = [
2 0 0 3 0.01 20 0;
2 0 0 3 0.02 30 0;
];
";

fn case() -> Case {
    Case::parse(CASE).unwrap()
}

/// MIPS stopped after two iterations, so that it ends without converging
fn failing_mips(solver: OpfSolver) -> OpfSolver {
    match solver {
        OpfSolver::Mips(mut mips) => {
            mips.max_it = 2;
            OpfSolver::Mips(mips)
        }
        _ => panic!("the default solver is MIPS"),
    }
}

/// The predictor-corrector method with its line search on LU, which it refuses
fn refusing_mehrotra(solver: OpfSolver) -> OpfSolver {
    match solver {
        OpfSolver::Mehrotra(mut mehrotra) => {
            mehrotra.kkt_factorization = KktFactorization::Lu;
            mehrotra.line_search = LineSearch::MonotoneFilter;
            OpfSolver::Mehrotra(mehrotra)
        }
        _ => panic!("the preset's solver is the predictor-corrector method"),
    }
}

#[test]
fn the_fallback_is_on_by_default_and_off_in_the_presets() {
    assert_eq!(
        AcOpfOptions::default().fallback,
        Some(AcOpfOptions::mehrotra().solver)
    );
    assert_eq!(
        DcOpfOptions::default().fallback,
        Some(DcOpfOptions::mehrotra().solver)
    );
    assert_eq!(AcOpfOptions::mehrotra().fallback, None);
    assert_eq!(DcOpfOptions::mehrotra().fallback, None);
}

#[test]
fn a_converged_ac_solve_is_untouched() {
    let case = case();
    let model = AcOpfModel::new(&case).unwrap();
    let with = model.solve(&case, &AcOpfOptions::default()).unwrap();
    let mut options = AcOpfOptions::default();
    options.fallback = None;
    let without = model.solve(&case, &options).unwrap();
    assert!(with.converged());
    assert_eq!(with.first_attempt, None);
    assert_eq!(with, without);
    assert!(matches!(with.solver.history, History::Mips(_)));
}

#[test]
fn a_failed_ac_solve_falls_back_cold_and_keeps_the_first_attempt() {
    let case = case();
    let model = AcOpfModel::new(&case).unwrap();
    let mut options = AcOpfOptions::default();
    options.solver = failing_mips(options.solver);
    let solution = model.solve(&case, &options).unwrap();

    // The fall-back's result is the preset's own cold solve, bit for bit
    let preset = model.solve(&case, &AcOpfOptions::mehrotra()).unwrap();
    assert!(solution.converged());
    assert!(matches!(solution.solver.history, History::Mehrotra(_)));
    assert_eq!(solution.solver, preset.solver);
    assert_eq!(solution.objective, preset.objective);
    assert_eq!(solution.pg_mw, preset.pg_mw);
    assert_eq!(solution.iterations, preset.iterations);

    let first = solution.first_attempt.as_ref().expect("the first attempt");
    assert_eq!(first.status, Status::MaxIterations);
    assert_eq!(first.iterations, 2);
    assert!(matches!(first.history, History::Mips(_)));

    // Without a fall-back, the failure is returned as it was
    options.fallback = None;
    let failed = model.solve(&case, &options).unwrap();
    assert_eq!(failed.status, Status::MaxIterations);
    assert_eq!(failed.first_attempt, None);
    assert_eq!(&failed.solver, first);
}

#[test]
fn a_failed_warm_ac_solve_falls_back_cold() {
    let case = case();
    let model = AcOpfModel::new(&case).unwrap();
    // Warm from a solve stopped after two iterations, so that two more don't finish it either
    let mut options = AcOpfOptions::default();
    options.solver = failing_mips(options.solver);
    options.fallback = None;
    let previous = model.solve(&case, &options).unwrap();
    assert_eq!(previous.status, Status::MaxIterations);
    options.fallback = AcOpfOptions::default().fallback;
    let warm = model
        .solve_from(&case, &options, OpfStart::Warm(&previous.solver))
        .unwrap();
    let preset = model.solve(&case, &AcOpfOptions::mehrotra()).unwrap();
    assert!(warm.first_attempt.is_some());
    assert_eq!(warm.solver, preset.solver);
}

#[test]
fn a_refusal_is_not_retried_and_a_refusing_fallback_is_reported() {
    let case = case();
    let model = AcOpfModel::new(&case).unwrap();

    // The first solver refuses: the fall-back doesn't run
    let mut options = AcOpfOptions::default();
    if let OpfSolver::Mips(mips) = &mut options.solver {
        mips.xi = 2.0;
    }
    assert!(matches!(
        model.solve(&case, &options),
        Err(PowerflowError::Solver {
            error: InteriorPointError::InvalidOption { .. }
        })
    ));

    // The first fails and the fall-back refuses its options: the refusal is returned
    let mut options = AcOpfOptions::default();
    options.solver = failing_mips(options.solver);
    options.fallback = Some(refusing_mehrotra(AcOpfOptions::mehrotra().solver));
    assert!(matches!(
        model.solve(&case, &options),
        Err(PowerflowError::Solver {
            error: InteriorPointError::LineSearchNeedsLdlt
        })
    ));

    // A refusing fall-back that isn't needed is never run
    let mut options = AcOpfOptions::default();
    options.fallback = Some(refusing_mehrotra(AcOpfOptions::mehrotra().solver));
    assert!(model.solve(&case, &options).unwrap().converged());
}

#[test]
fn either_order_can_be_set() {
    // The predictor-corrector method first, MIPS second
    let case = case();
    let model = AcOpfModel::new(&case).unwrap();
    let mut options = AcOpfOptions::mehrotra();
    if let OpfSolver::Mehrotra(mehrotra) = &mut options.solver {
        mehrotra.max_it = 2;
    }
    options.fallback = Some(AcOpfOptions::default().solver);
    let solution = model.solve(&case, &options).unwrap();
    let mips = model.solve(&case, &AcOpfOptions::default()).unwrap();
    assert!(solution.converged());
    assert!(matches!(
        solution.first_attempt.as_ref().unwrap().history,
        History::Mehrotra(_)
    ));
    assert_eq!(solution.solver, mips.solver);
}

#[test]
fn the_dc_opf_falls_back_too() {
    let case = case();
    let model = DcOpfModel::new(&case).unwrap();

    let converged = model.solve(&case, &DcOpfOptions::default()).unwrap();
    let mut options = DcOpfOptions::default();
    options.fallback = None;
    assert!(converged.converged());
    assert_eq!(converged.first_attempt, None);
    assert_eq!(converged, model.solve(&case, &options).unwrap());

    let mut options = DcOpfOptions::default();
    options.solver = failing_mips(options.solver);
    let solution = model.solve(&case, &options).unwrap();
    let preset = model.solve(&case, &DcOpfOptions::mehrotra()).unwrap();
    assert!(solution.converged());
    assert_eq!(solution.solver, preset.solver);
    let first = solution.first_attempt.as_ref().expect("the first attempt");
    assert_eq!(first.status, Status::MaxIterations);

    options.fallback = None;
    let failed = model.solve(&case, &options).unwrap();
    assert!(!failed.converged());
    assert_eq!(&failed.solver, first);
}
