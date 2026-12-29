//! The DC OPF's constraints of the caller's (goal 3, phase S5): linear rows on the angles and
//! outputs, in the case's units, hard or soft, on MATPOWER's case30.

mod common;

use ybus_powerflow::case::{BusType, Case};
use ybus_powerflow::opf::dc::{
    dc_opf, dc_opf_with_options, DcOpfModel, DcOpfOptions, DcOpfSolution,
};
use ybus_powerflow::opf::{LinearConstraint, OpfStart, OpfVariable, Penalty, WarmStart};
use ybus_powerflow::powerflow_error::PowerflowError;

fn case30() -> Option<Case> {
    common::matpower_case("case30").map(|path| Case::from_path(&path).unwrap())
}

fn with(constraints: Vec<LinearConstraint>) -> DcOpfOptions {
    let mut options = DcOpfOptions::default();
    options.constraints = constraints;
    options
}

/// The largest difference between two solutions' outputs (MW)
fn output_difference(a: &DcOpfSolution, b: &DcOpfSolution) -> f64 {
    (a.pg_mw.iter().zip(&b.pg_mw))
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

/// The DC flow on branch row `k` from its end angles, `c·(Va_f − Va_t − shift)` (MW): its
/// terms, `c` on the from bus's angle and `−c` on the to bus's, and the constant `−c·shift`
fn flow_terms(case: &Case, k: usize) -> (Vec<(OpfVariable, f64)>, f64) {
    let branch = &case.branch[k];
    let row = |label: usize| case.bus.iter().position(|b| b.bus_label == label).unwrap();
    let c = case.base_mva * std::f64::consts::PI / 180.0 / branch.x / branch.effective_tap();
    (
        vec![
            (OpfVariable::Va(row(branch.from_label)), c),
            (OpfVariable::Va(row(branch.to_label)), -c),
        ],
        -c * branch.shift_deg,
    )
}

/// The DC OPF's most loaded branch of case30, and its flow there (MW)
fn most_loaded(case: &Case, solution: &DcOpfSolution) -> (usize, f64) {
    let k = (0..case.branch.len())
        .filter(|&k| case.branch[k].rate_a_mva != 0.0)
        .max_by(|&a, &b| {
            let loading = |k: usize| solution.pf_mw[k].abs() / case.branch[k].rate_a_mva;
            loading(a).total_cmp(&loading(b))
        })
        .unwrap();
    (k, solution.pf_mw[k])
}

#[test]
fn a_row_capping_an_output_moves_the_dispatch_as_its_pmax_does() {
    let Some(case) = case30() else {
        return;
    };
    let free = dc_opf(&case).unwrap();
    let g = (0..case.generator.len())
        .max_by(|&a, &b| free.pg_mw[a].total_cmp(&free.pg_mw[b]))
        .unwrap();
    let cap = 0.5 * free.pg_mw[g];
    let mut capped = case.clone();
    capped.generator[g].pmax_mw = cap;
    let by_hand = dc_opf(&capped).unwrap();
    let row = LinearConstraint::new([(OpfVariable::Pg(g), 1.0)], f64::NEG_INFINITY, cap);
    let solution = dc_opf_with_options(&case, &with(vec![row])).unwrap();
    assert!(by_hand.converged() && solution.converged());
    // Measured: the outputs within 8.4e-9 MW, the objectives within 7.5e-13, and the cap
    //   worth 1.24 $/MWh either way
    assert!(by_hand.mu_pmax[g] > 1.0, "the cap binds");
    assert!(output_difference(&solution, &by_hand) < 1e-6);
    assert!((solution.objective - by_hand.objective).abs() < 1e-6 * by_hand.objective);
    assert!((solution.constraint_value[0] - cap).abs() < 1e-4);
    assert!((solution.mu_constraint_upper[0] - by_hand.mu_pmax[g]).abs() < 1e-3);
    assert!(solution.mu_constraint_lower[0].abs() < 1e-6);
    assert_eq!(solution.constraint_violation, [0.0]);
}

#[test]
fn a_row_raising_an_output_moves_the_dispatch_as_its_pmin_does() {
    let Some(case) = case30() else {
        return;
    };
    let free = dc_opf(&case).unwrap();
    let g = (0..case.generator.len())
        .min_by(|&a, &b| free.pg_mw[a].total_cmp(&free.pg_mw[b]))
        .unwrap();
    let floor = free.pg_mw[g] + 10.0;
    let mut raised = case.clone();
    raised.generator[g].pmin_mw = floor;
    let by_hand = dc_opf(&raised).unwrap();
    let row = LinearConstraint::new([(OpfVariable::Pg(g), 1.0)], floor, f64::INFINITY);
    let solution = dc_opf_with_options(&case, &with(vec![row])).unwrap();
    assert!(by_hand.converged() && solution.converged());
    // Measured: the outputs within 1.6e-8 MW, and the floor worth 0.571 $/MWh either way
    assert!(by_hand.mu_pmin[g] > 0.1, "the floor binds");
    assert!(output_difference(&solution, &by_hand) < 1e-6);
    assert!((solution.mu_constraint_lower[0] - by_hand.mu_pmin[g]).abs() < 1e-3);
    assert!(solution.mu_constraint_upper[0].abs() < 1e-6);
}

#[test]
fn an_equality_row_holds_its_value() {
    let Some(case) = case30() else {
        return;
    };
    let free = dc_opf(&case).unwrap();
    // The first two generators' outputs together, held 10 MW under their free sum
    let total = free.pg_mw[0] + free.pg_mw[1] - 10.0;
    let row = LinearConstraint::new(
        [(OpfVariable::Pg(0), 1.0), (OpfVariable::Pg(1), 1.0)],
        total,
        total,
    );
    let solution = dc_opf_with_options(&case, &with(vec![row])).unwrap();
    assert!(solution.converged());
    assert!((solution.pg_mw[0] + solution.pg_mw[1] - total).abs() < 1e-6);
    assert!((solution.constraint_value[0] - total).abs() < 1e-6);
    assert!(solution.objective > free.objective);
}

#[test]
fn a_row_on_an_angle_difference_moves_the_dispatch_as_its_rating_does() {
    let Some(case) = case30() else {
        return;
    };
    let free = dc_opf(&case).unwrap();
    let (k, flow) = most_loaded(&case, &free);
    let rating = 0.9 * flow.abs();
    let mut rated = case.clone();
    rated.branch[k].rate_a_mva = rating;
    let by_hand = dc_opf(&rated).unwrap();
    let (terms, constant) = flow_terms(&case, k);
    let row = LinearConstraint::new(terms, -rating - constant, rating - constant);
    let solution = dc_opf_with_options(&case, &with(vec![row])).unwrap();
    assert!(by_hand.converged() && solution.converged());
    // Measured: the outputs within 1.4e-10 MW, and the limit worth 16.8 $/MWh either way
    let worth = by_hand.mu_sf[k] + by_hand.mu_st[k];
    assert!(worth > 1.0, "the rating binds, at {worth} $/MWh");
    assert!(output_difference(&solution, &by_hand) < 1e-6);
    assert!((solution.objective - by_hand.objective).abs() < 1e-6 * by_hand.objective);
    assert!((solution.pf_mw[k].abs() - rating).abs() < 1e-4);
    // Its value is the flow less the phase shift's constant
    assert!((solution.constraint_value[0] - (solution.pf_mw[k] - constant)).abs() < 1e-6);
    let mu = solution.mu_constraint_upper[0] + solution.mu_constraint_lower[0];
    assert!((mu - worth).abs() < 1e-3 * worth, "{mu} {worth}");
}

#[test]
fn a_soft_row_priced_below_its_worth_is_violated_until_it_is_worth_its_price() {
    let Some(case) = case30() else {
        return;
    };
    let free = dc_opf(&case).unwrap();
    let (k, flow) = most_loaded(&case, &free);
    let rating = 0.9 * flow.abs();
    let (terms, constant) = flow_terms(&case, k);
    let hard = LinearConstraint::new(terms, -rating - constant, rating - constant);
    let held = dc_opf_with_options(&case, &with(vec![hard.clone()])).unwrap();
    let worth = held.mu_constraint_upper[0] + held.mu_constraint_lower[0];
    let price = worth / 4.0;
    let soft = hard.soft(Penalty::new([(f64::INFINITY, price)]).unwrap());
    let solution = dc_opf_with_options(&case, &with(vec![soft])).unwrap();
    assert!(solution.converged());
    assert!(solution.objective < held.objective - 1.0);
    // Its value is past its bound by its violation, and its multiplier is its price. Measured:
    //   0.946 MW past, the violation within 7e-9 MW of it, the multiplier within 1.6e-8 $/MWh
    //   of the price
    let past = solution.constraint_value[0] - (rating - constant);
    let past = past.max(-rating - constant - solution.constraint_value[0]);
    assert!(past > 0.5, "{past}");
    assert!((past - solution.constraint_violation[0]).abs() < 1e-5);
    let mu = solution.mu_constraint_upper[0] + solution.mu_constraint_lower[0];
    assert!((mu - price).abs() < 1e-4 * price, "{mu} {price}");
    let penalty = price * solution.constraint_violation[0];
    assert!((solution.penalty - penalty).abs() < 1e-9 * penalty);
}

#[test]
fn a_soft_row_s_blocks_are_priced_in_turn() {
    let Some(case) = case30() else {
        return;
    };
    // The largest output held to 20 MW under its free value, worth `w` there. With its first
    //   5 MW over at w/2 and the rest at 10w, it takes the first block whole and no more: the
    //   cap's worth falls with its output, still above w/2 at 5 MW over
    let free = dc_opf(&case).unwrap();
    let g = (0..case.generator.len())
        .max_by(|&a, &b| free.pg_mw[a].total_cmp(&free.pg_mw[b]))
        .unwrap();
    let cap = free.pg_mw[g] - 20.0;
    let hard = LinearConstraint::new([(OpfVariable::Pg(g), 1.0)], f64::NEG_INFINITY, cap);
    let held = dc_opf_with_options(&case, &with(vec![hard.clone()])).unwrap();
    let w = held.mu_constraint_upper[0];
    let penalty = Penalty::new([(5.0, w / 2.0), (f64::INFINITY, 10.0 * w)]).unwrap();
    let solution = dc_opf_with_options(&case, &with(vec![hard.soft(penalty.clone())])).unwrap();
    assert!(held.converged() && solution.converged());
    assert!(w > 0.1, "{w}");
    let violation = solution.constraint_violation[0];
    assert!((violation - 5.0).abs() < 1e-4, "{violation}");
    assert!((solution.pg_mw[g] - (cap + 5.0)).abs() < 1e-4);
    // Between the blocks' prices, its multiplier. Measured: w = 0.850 $/MWh, the violation
    //   within 1.3e-8 MW of 5, and the multiplier 0.638
    let mu = solution.mu_constraint_upper[0];
    assert!(w / 2.0 < mu && mu < 10.0 * w, "{mu} {w}");
    let cost = penalty.cost(violation);
    assert!(
        (solution.penalty - cost).abs() < 1e-6 * cost,
        "{} {cost}",
        solution.penalty
    );
}

#[test]
fn bad_rows_are_refused() {
    let Some(mut case) = case30() else {
        return;
    };
    // A generator out of service, and an isolated bus with nothing attached
    case.generator[5].status = false;
    let mut isolated = case.bus[0].clone();
    isolated.bus_label = 1000;
    isolated.bus_type = BusType::Isolated;
    case.bus.push(isolated);
    let lone = case.bus.len() - 1;
    let invalid = |row: LinearConstraint, expected: &str| {
        for result in [
            dc_opf_with_options(&case, &with(vec![row.clone()])).err(),
            DcOpfModel::with_options(&case, &with(vec![row])).err(),
        ] {
            match result {
                Some(PowerflowError::InvalidConstraint { constraint, reason }) => {
                    assert_eq!(constraint, 0);
                    assert!(reason.contains(expected), "{reason}");
                }
                other => panic!("{other:?}"),
            }
        }
    };
    let va = |row: usize| [(OpfVariable::Va(row), 1.0)];
    invalid(LinearConstraint::new(va(1), f64::NAN, 1.0), "NaN");
    invalid(LinearConstraint::new(va(1), 2.0, 1.0), "no value");
    invalid(
        LinearConstraint::new(va(1), f64::INFINITY, f64::INFINITY),
        "no value",
    );
    invalid(LinearConstraint::new([], 0.0, 1.0), "no terms");
    invalid(
        LinearConstraint::new([(OpfVariable::Va(1), f64::INFINITY)], 0.0, 1.0),
        "finite",
    );
    invalid(LinearConstraint::new(va(lone), 0.0, 1.0), "isolated bus");
    invalid(
        LinearConstraint::new([(OpfVariable::Pg(5), 1.0)], 0.0, 1.0),
        "leaves out",
    );
    // The AC OPF's variables
    for variable in [OpfVariable::Vm(1), OpfVariable::Qg(0)] {
        invalid(
            LinearConstraint::new([(variable, 1.0)], 0.0, 1.0),
            "in a DC OPF",
        );
    }
    let out_of_range = |variable: OpfVariable, table: &str| {
        let row = LinearConstraint::new([(variable, 1.0)], 0.0, 1.0);
        assert!(matches!(
            dc_opf_with_options(&case, &with(vec![row])),
            Err(PowerflowError::RowOutOfRange { table: t, .. }) if t == table
        ));
    };
    out_of_range(OpfVariable::Va(case.bus.len()), "bus");
    out_of_range(OpfVariable::Pg(case.generator.len()), "generator");
}

#[test]
fn a_model_is_built_for_its_constraints_blocks() {
    let Some(case) = case30() else {
        return;
    };
    let row = |upper: f64| LinearConstraint::new([(OpfVariable::Pg(0), 1.0)], 0.0, upper);
    let soft = |upper: f64, blocks: usize| {
        let penalty = match blocks {
            1 => Penalty::new([(f64::INFINITY, 10.0)]),
            _ => Penalty::new([(1.0, 10.0), (f64::INFINITY, 20.0)]),
        };
        row(upper).soft(penalty.unwrap())
    };
    let options = with(vec![row(100.0), soft(100.0, 2)]);
    let model = DcOpfModel::with_options(&case, &options).unwrap();
    let refused = |constraints: Vec<LinearConstraint>| {
        assert!(matches!(
            model.solve(&case, &with(constraints)),
            Err(PowerflowError::OptionsMismatch {
                option: "constraints"
            })
        ));
    };
    refused(vec![]);
    refused(vec![row(100.0)]);
    refused(vec![row(100.0), soft(100.0, 1)]);
    refused(vec![soft(100.0, 2), row(100.0)]);
    // Other bounds, terms and prices are values the solve reads
    let other = with(vec![
        LinearConstraint::new([(OpfVariable::Pg(1), 1.0)], 0.0, 50.0),
        soft(30.0, 2),
    ]);
    assert_eq!(
        model.solve(&case, &other).unwrap().solver,
        dc_opf_with_options(&case, &other).unwrap().solver
    );
}

#[test]
fn a_warm_start_maps_the_constraints_by_their_position() {
    let Some(case) = case30() else {
        return;
    };
    let free = dc_opf(&case).unwrap();
    let (k, flow) = most_loaded(&case, &free);
    let (terms, constant) = flow_terms(&case, k);
    let rating = 0.9 * flow.abs();
    let first = LinearConstraint::new(terms, -rating - constant, rating - constant)
        .soft(Penalty::new([(f64::INFINITY, 1000.0)]).unwrap());
    let g = (0..case.generator.len())
        .max_by(|&a, &b| free.pg_mw[a].total_cmp(&free.pg_mw[b]))
        .unwrap();
    let second = LinearConstraint::new([(OpfVariable::Pg(g), 1.0)], 0.0, free.pg_mw[g] - 5.0)
        .soft(Penalty::new([(f64::INFINITY, 1000.0)]).unwrap());
    let one = with(vec![first.clone()]);
    let two = with(vec![first, second]);
    let one_model = DcOpfModel::with_options(&case, &one).unwrap();
    let two_model = DcOpfModel::with_options(&case, &two).unwrap();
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
    assert!(mapped.x[n..].iter().all(|&x| x == 0.0));
    let rows = previous.solver.iterate_multipliers.mu_u.len();
    assert_eq!(
        mapped.multipliers.mu_u[..rows],
        previous.solver.iterate_multipliers.mu_u[..]
    );
    assert_eq!(mapped.multipliers.mu_u[rows..], [0.0]);
    let warm = two_model
        .solve_from(&case, &two, OpfStart::Mapped(&mapped))
        .unwrap();
    let cold = two_model.solve(&case, &two).unwrap();
    // Measured: the same objective within 1e-10, but in 18 iterations to the cold start's 13
    assert!(warm.converged() && cold.converged());
    assert!((warm.objective - cold.objective).abs() < 1e-6 * cold.objective);
}
