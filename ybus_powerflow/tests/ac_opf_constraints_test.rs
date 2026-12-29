//! The AC OPF's constraints of the caller's (goal 3, phase S6): linear rows on the voltages and
//! outputs, in the case's units, hard or soft, on MATPOWER's case30.

mod common;

use ybus_powerflow::case::{BusType, Case};
use ybus_powerflow::opf::ac::{
    ac_opf, ac_opf_with_options, AcOpfModel, AcOpfOptions, AcOpfSolution,
};
use ybus_powerflow::opf::{
    IdenticalGenerators, KktFactorization, LinearConstraint, OpfSolver, OpfStart, OpfVariable,
    Penalty, SoftLimits, WarmStart,
};
use ybus_powerflow::powerflow_error::PowerflowError;

fn case30() -> Option<Case> {
    common::matpower_case("case30").map(|path| Case::from_path(&path).unwrap())
}

fn with(constraints: Vec<LinearConstraint>) -> AcOpfOptions {
    let mut options = AcOpfOptions::default();
    options.constraints = constraints;
    options
}

/// [`with`], solved to far tighter tolerances than the defaults, so that two problems with one
/// optimum can be compared closely: case30's reactive outputs barely change its cost, so at the
/// defaults they differ by 0.01 MVAr or so
fn tightly(constraints: Vec<LinearConstraint>) -> AcOpfOptions {
    let mut options = with(constraints);
    let OpfSolver::Mips(mips) = &mut options.solver else {
        panic!("the default is MIPS");
    };
    (mips.feastol, mips.gradtol) = (1e-10, 1e-10);
    (mips.comptol, mips.costtol) = (1e-10, 1e-10);
    options
}

fn unbounded(price: f64) -> Penalty {
    Penalty::new([(f64::INFINITY, price)]).unwrap()
}

fn largest(values: &[f64]) -> usize {
    (0..values.len())
        .max_by(|&a, &b| values[a].total_cmp(&values[b]))
        .unwrap()
}

/// The largest difference between two solutions' outputs (MW and MVAr) and magnitudes (p.u.)
fn difference(a: &AcOpfSolution, b: &AcOpfSolution) -> f64 {
    let pairs = [
        (&a.pg_mw, &b.pg_mw),
        (&a.qg_mvar, &b.qg_mvar),
        (&a.vm_pu, &b.vm_pu),
    ];
    (pairs.iter())
        .flat_map(|(a, b)| a.iter().zip(b.iter()))
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

/// Solves case30 with `row`, and with `limit` applied to the case instead, and checks that they
/// agree, the limit's multiplier (`worth` of the solution) at least `least` and the row's
/// upper bound's the same per unit
fn matches_the_limit(
    row: LinearConstraint,
    limit: impl Fn(&mut Case),
    worth: impl Fn(&AcOpfSolution) -> f64,
    least: f64,
) {
    let Some(case) = case30() else {
        return;
    };
    let mut limited = case.clone();
    limit(&mut limited);
    let by_hand = ac_opf_with_options(&limited, &tightly(vec![])).unwrap();
    let bound = row.upper;
    let solution = ac_opf_with_options(&case, &tightly(vec![row])).unwrap();
    assert!(by_hand.converged() && solution.converged());
    let worth = worth(&by_hand);
    assert!(worth > least, "the limit binds, at {worth}");
    let apart = difference(&solution, &by_hand);
    // Measured, over the four tests: outputs within 1.1e-5 MW or MVAr, objectives within
    //   3.6e-11, and multipliers within 3.5e-8 of the limit's
    assert!(apart < 1e-4, "{apart}");
    assert!((solution.objective - by_hand.objective).abs() < 1e-9 * by_hand.objective);
    assert!((solution.constraint_value[0] - bound).abs() < 1e-4 * bound.abs().max(1.0));
    let mu = solution.mu_constraint_upper[0];
    assert!((mu - worth).abs() < 1e-6 * worth, "{mu} against {worth}");
    assert!(solution.mu_constraint_lower[0].abs() < 1e-3 * worth);
    assert_eq!(solution.constraint_violation, [0.0]);
    assert_eq!(solution.penalty, 0.0);
}

fn cap(variable: OpfVariable, upper: f64) -> LinearConstraint {
    LinearConstraint::new([(variable, 1.0)], f64::NEG_INFINITY, upper)
}

#[test]
fn a_row_capping_a_real_output_is_its_pmax() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let g = largest(&free.pg_mw);
    let upper = 0.5 * free.pg_mw[g];
    matches_the_limit(
        cap(OpfVariable::Pg(g), upper),
        |case| case.generator[g].pmax_mw = upper,
        |solution| solution.mu_pmax[g],
        0.1,
    );
}

#[test]
fn a_row_capping_a_reactive_output_is_its_qmax() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let g = largest(&free.qg_mvar);
    let upper = 0.5 * free.qg_mvar[g];
    matches_the_limit(
        cap(OpfVariable::Qg(g), upper),
        |case| case.generator[g].qmax_mvar = upper,
        |solution| solution.mu_qmax[g],
        1e-3,
    );
}

#[test]
fn a_row_capping_a_magnitude_is_its_vmax() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let i = largest(&free.vm_pu);
    let upper = free.vm_pu[i] - 0.02;
    matches_the_limit(
        cap(OpfVariable::Vm(i), upper),
        |case| case.bus[i].vmax_pu = upper,
        |solution| solution.mu_vmax[i],
        1.0,
    );
}

#[test]
fn a_row_on_an_angle_difference_is_its_angle_limit() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let row = |label: usize| case.bus.iter().position(|b| b.bus_label == label).unwrap();
    let ends = |k: usize| (row(case.branch[k].from_label), row(case.branch[k].to_label));
    let across: Vec<f64> = (0..case.branch.len())
        .map(|k| free.va_deg[ends(k).0] - free.va_deg[ends(k).1])
        .collect();
    let k = largest(&across);
    let (from, to) = ends(k);
    let upper = 0.8 * across[k];
    matches_the_limit(
        LinearConstraint::new(
            [(OpfVariable::Va(from), 1.0), (OpfVariable::Va(to), -1.0)],
            f64::NEG_INFINITY,
            upper,
        ),
        |case| case.branch[k].angmax_deg = upper,
        |solution| solution.mu_angmax[k],
        1e-2,
    );
}

#[test]
fn a_row_over_every_kind_of_variable_holds_its_value() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let terms = [
        (OpfVariable::Pg(0), 1.0),
        (OpfVariable::Qg(1), -0.5),
        (OpfVariable::Vm(4), 40.0),
        (OpfVariable::Va(7), 2.0),
        // Terms on the same variable add
        (OpfVariable::Pg(0), 0.5),
    ];
    let value = |s: &AcOpfSolution| {
        1.5 * s.pg_mw[0] - 0.5 * s.qg_mvar[1] + 40.0 * s.vm_pu[4] + 2.0 * s.va_deg[7]
    };
    let held = value(&free) - 5.0;
    let row = LinearConstraint::new(terms, held, held);
    let solution = ac_opf_with_options(&case, &with(vec![row])).unwrap();
    assert!(solution.converged());
    assert!((value(&solution) - held).abs() < 1e-4);
    assert!((solution.constraint_value[0] - value(&solution)).abs() < 1e-9);
    assert!(solution.objective > free.objective);
    // Loosened by 1, the objective falls by the multiplier's worth, to first order
    let mu = solution.mu_constraint_upper[0] - solution.mu_constraint_lower[0];
    let step = 0.01;
    let row = LinearConstraint::new(terms, held + step, held + step);
    let moved = ac_opf_with_options(&case, &with(vec![row])).unwrap();
    let slope = (moved.objective - solution.objective) / step;
    assert!((slope + mu).abs() < 0.02 * mu.abs(), "{slope} against {mu}");
}

#[test]
fn a_soft_row_is_violated_until_it_is_worth_its_price() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let g = largest(&free.pg_mw);
    // The largest output held 20 MW under its free value, worth `w` there, then either way
    //   round: a cap on it, and a floor on its negative
    let upper = free.pg_mw[g] - 20.0;
    let hard = cap(OpfVariable::Pg(g), upper);
    let floor = LinearConstraint::new([(OpfVariable::Pg(g), -1.0)], -upper, f64::INFINITY);
    let held = ac_opf_with_options(&case, &with(vec![hard.clone()])).unwrap();
    assert!(held.converged());
    let price = held.mu_constraint_upper[0] / 2.0;
    assert!(price > 0.05, "{price}");
    let mut violations = vec![];
    // The slack that takes the violation: a row's first is above its upper bound, its second
    //   below its lower
    for (row, below) in [(hard.clone(), false), (floor, true)] {
        let options = tightly(vec![row.soft(unbounded(price))]);
        let solution = ac_opf_with_options(&case, &options).unwrap();
        assert!(solution.converged() && solution.first_attempt.is_none());
        assert!(solution.objective < held.objective);
        let past = solution.pg_mw[g] - upper;
        assert!(past > 1.0, "{past}");
        assert!((past - solution.constraint_violation[0]).abs() < 1e-3);
        let slacks = &solution.solver.x[solution.solver.x.len() - 2..];
        assert!((slacks[usize::from(below)] * case.base_mva - past).abs() < 1e-3);
        assert!(slacks[usize::from(!below)] * case.base_mva < 1e-3);
        let mu = solution.mu_constraint_upper[0] + solution.mu_constraint_lower[0];
        assert!((mu - price).abs() < 1e-3 * price, "{mu} {price}");
        let penalty = price * solution.constraint_violation[0];
        assert!((solution.penalty - penalty).abs() < 1e-9 * penalty);
        // Its KKT conditions hold on the problem with the slacks. Measured: stationarity
        //   within 3.0e-5 $/hr per p.u., the others within 2.4e-9
        let r = &solution.residuals;
        for residual in [
            r.stationarity,
            r.feasibility,
            r.dual_feasibility,
            r.complementarity,
        ] {
            assert!(residual < 1e-3, "{r:?}");
        }
        violations.push(past);
    }
    assert!((violations[0] - violations[1]).abs() < 1e-3);
    // Two blocks: the first, cheap, filled whole, and the next too dear
    let blocks = [(3.0, price), (f64::INFINITY, 20.0 * price)];
    let penalty = Penalty::new(blocks).unwrap();
    let row = hard.soft(penalty.clone());
    let solution = ac_opf_with_options(&case, &with(vec![row])).unwrap();
    assert!((solution.constraint_violation[0] - 3.0).abs() < 1e-3);
    assert!((solution.penalty - penalty.cost(solution.constraint_violation[0])).abs() < 1e-3);
}

#[test]
fn soft_rows_sit_beside_soft_limits() {
    // Every limit soft at prices too high to pay, and two soft rows, the second cheap: only its
    //   slacks are used, and it's read back at its own place
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let g = largest(&free.pg_mw);
    let dear = unbounded(1e4);
    let idle = cap(OpfVariable::Pg(0), 1000.0).soft(dear.clone());
    let row = cap(OpfVariable::Pg(g), free.pg_mw[g] - 20.0);
    let rows = vec![idle, row.soft(unbounded(0.1))];
    let hard = ac_opf_with_options(&case, &with(rows.clone())).unwrap();
    let mut options = with(rows);
    let mut limits = SoftLimits::default();
    limits.flow = Some(dear.clone());
    limits.q_balance = Some(dear);
    options.soft_limits = limits;
    for identical in [IdenticalGenerators::Tied, IdenticalGenerators::Independent] {
        options.identical_generators = identical;
        let solution = ac_opf_with_options(&case, &options).unwrap();
        assert!(hard.converged() && solution.converged());
        assert!(solution.constraint_violation[0] < 1e-3);
        assert!(solution.constraint_violation[1] > 1.0);
        assert!(solution.mu_constraint_upper[0] < 1e-3);
        assert!((solution.mu_constraint_upper[1] - 0.1).abs() < 1e-3);
        let apart = solution.constraint_violation[1] - hard.constraint_violation[1];
        assert!(apart.abs() < 0.05, "{apart}");
        assert!((solution.objective - hard.objective).abs() < 1e-4 * hard.objective);
    }
}

#[test]
fn each_solver_and_factorization_agrees() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let g = largest(&free.pg_mw);
    let i = largest(&free.vm_pu);
    let rows = vec![
        cap(OpfVariable::Pg(g), free.pg_mw[g] - 20.0).soft(unbounded(0.1)),
        cap(OpfVariable::Vm(i), free.vm_pu[i] - 0.01),
    ];
    let options = with(rows);
    let reference = ac_opf_with_options(&case, &options).unwrap();
    assert!(reference.converged());
    let mut ldlt = options.clone();
    ldlt.solver = ldlt.solver.with_kkt_factorization(KktFactorization::Ldlt);
    let mut mehrotra = AcOpfOptions::mehrotra();
    mehrotra.constraints = options.constraints.clone();
    for (other, tolerance) in [(ldlt, 1e-9), (mehrotra, 1e-5)] {
        let solution = ac_opf_with_options(&case, &other).unwrap();
        assert!(solution.converged() && solution.first_attempt.is_none());
        let apart = (solution.objective - reference.objective).abs() / reference.objective;
        assert!(apart < tolerance, "{apart}");
        for n in 0..2 {
            let apart = solution.constraint_value[n] - reference.constraint_value[n];
            assert!(apart.abs() < 0.05, "{apart}");
        }
    }
}

#[test]
fn bad_rows_are_refused() {
    let Some(mut case) = case30() else {
        return;
    };
    case.generator[5].status = false;
    let mut isolated = case.bus[0].clone();
    isolated.bus_label = 1000;
    isolated.bus_type = BusType::Isolated;
    case.bus.push(isolated);
    let lone = case.bus.len() - 1;
    let good = cap(OpfVariable::Pg(0), 100.0);
    let refusal = |row: LinearConstraint| {
        // Second, so the error names it
        let options = with(vec![good.clone(), row]);
        let error = ac_opf_with_options(&case, &options).unwrap_err();
        let model = AcOpfModel::with_options(&case, &options);
        assert_eq!(model.err().as_ref(), Some(&error));
        error
    };
    let invalid = |row: LinearConstraint, expected: &str| match refusal(row) {
        PowerflowError::InvalidConstraint { constraint, reason } => {
            assert_eq!(constraint, 1);
            assert!(reason.contains(expected), "{reason}");
        }
        other => panic!("{other:?}"),
    };
    invalid(cap(OpfVariable::Vm(1), f64::NAN), "NaN");
    invalid(cap(OpfVariable::Vm(1), f64::NEG_INFINITY), "no value");
    invalid(LinearConstraint::new([], 0.0, 1.0), "no terms");
    invalid(cap(OpfVariable::Vm(lone), 1.0), "isolated bus");
    invalid(cap(OpfVariable::Va(lone), 1.0), "isolated bus");
    invalid(cap(OpfVariable::Pg(5), 1.0), "leaves out");
    invalid(cap(OpfVariable::Qg(5), 1.0), "leaves out");
    for (variable, name) in [
        (OpfVariable::Vm(case.bus.len()), "bus"),
        (OpfVariable::Qg(case.generator.len()), "generator"),
    ] {
        assert!(matches!(
            refusal(cap(variable, 1.0)),
            PowerflowError::RowOutOfRange { table, .. } if table == name
        ));
    }
}

#[test]
fn a_model_is_built_for_its_constraints_blocks() {
    let Some(case) = case30() else {
        return;
    };
    let row = |upper: f64| cap(OpfVariable::Pg(0), upper);
    let two = Penalty::new([(1.0, 10.0), (f64::INFINITY, 20.0)]).unwrap();
    let soft = |upper: f64| row(upper).soft(two.clone());
    let model = AcOpfModel::with_options(&case, &with(vec![row(100.0), soft(100.0)])).unwrap();
    for refused in [
        vec![],
        vec![row(100.0)],
        vec![row(100.0), row(100.0).soft(unbounded(10.0))],
        vec![soft(100.0), row(100.0)],
    ] {
        assert!(matches!(
            model.solve(&case, &with(refused)),
            Err(PowerflowError::OptionsMismatch {
                option: "constraints"
            })
        ));
    }
    assert!(AcOpfModel::new(&case)
        .unwrap()
        .solve(&case, &with(vec![row(100.0)]))
        .is_err());
    // Other bounds, terms and prices are values the solve reads
    let cheap = Penalty::new([(1.0, 0.1), (f64::INFINITY, 0.2)]).unwrap();
    let other = with(vec![cap(OpfVariable::Vm(1), 1.0), row(10.0).soft(cheap)]);
    assert!(model.solve(&case, &other).unwrap().constraint_violation[1] > 1.0);
    assert_eq!(
        model.solve(&case, &other).unwrap(),
        ac_opf_with_options(&case, &other).unwrap()
    );
}

#[test]
fn a_warm_start_maps_the_constraints_by_their_position() {
    let Some(case) = case30() else {
        return;
    };
    let free = ac_opf(&case).unwrap();
    let g = largest(&free.pg_mw);
    let i = largest(&free.vm_pu);
    let first = cap(OpfVariable::Pg(g), free.pg_mw[g] - 10.0).soft(unbounded(1000.0));
    let second = cap(OpfVariable::Vm(i), free.vm_pu[i] - 0.01).soft(unbounded(1e5));
    let one = with(vec![first.clone()]);
    let two = with(vec![first, second]);
    let one_model = AcOpfModel::with_options(&case, &one).unwrap();
    let two_model = AcOpfModel::with_options(&case, &two).unwrap();
    let previous = one_model.solve(&case, &one).unwrap();
    assert!(previous.converged());
    let mapped = one_model
        .map_start(&case, &one_model, &case, &previous.solver)
        .unwrap();
    assert_eq!(mapped, WarmStart::from_solution(&previous.solver));
    // Into a model with one more: the first's row and slacks carried, the second's new, at 0
    let mapped = two_model
        .map_start(&case, &one_model, &case, &previous.solver)
        .unwrap();
    let n = previous.solver.x.len();
    assert_eq!(mapped.x[..n], previous.solver.x[..]);
    assert_eq!(mapped.x[n..], [0.0, 0.0]);
    let theirs = &previous.solver.iterate_multipliers.mu_u;
    assert_eq!(mapped.multipliers.mu_u[..theirs.len()], theirs[..]);
    assert_eq!(mapped.multipliers.mu_u[theirs.len()..], [0.0]);
    let warm = two_model
        .solve_from(&case, &two, OpfStart::Mapped(&mapped))
        .unwrap();
    let cold = two_model.solve(&case, &two).unwrap();
    assert!(warm.converged() && cold.converged());
    assert!((warm.objective - cold.objective).abs() < 1e-6 * cold.objective);
}
