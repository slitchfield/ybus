//! The AC OPF's switched shunts (`SwitchedShunts`, goal 3's phase S1 in
//! `docs/ScopfChecklist.md`): continuous variables by default, and held at their settings with
//! `Fixed`, as part of their buses' shunts. The derivatives are checked against finite
//! differences in `opf::ac`'s own tests.

use ybus_powerflow::case::{Case, SwitchedShunt};
use ybus_powerflow::opf::ac::{ac_opf_with_options, AcOpfModel, AcOpfOptions};
use ybus_powerflow::opf::batch::{ac_opf_outages, BatchStart, OpfOutage};
use ybus_powerflow::opf::{OpfStart, SwitchedShunts};
use ybus_powerflow::powerflow_error::PowerflowError;

/// Three buses in a ring, the generator at the reference bus 1 and a large reactive load at bus
/// 3, with costs on real power only: a switched shunt at bus 3 reduces the losses by supplying
/// the load's reactive power there.
const CASE: &str = "function mpc = shunt3
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.0 0 135 1 1.05 0.95;
2 1 30 10 0 0 1 1.0 0 135 1 1.05 0.95;
3 1 60 40 0 0 1 1.0 0 135 1 1.05 0.95;
];
mpc.gen = [
1 0 0 200 -200 1 100 1 300 0 0 0 0 0 0 0 0 0 0 0 0;
];
mpc.branch = [
1 2 0.02 0.1 0.02 0 0 0 0 0 1 -360 360;
2 3 0.02 0.1 0.02 0 0 0 0 0 1 -360 360;
1 3 0.03 0.15 0.02 0 0 0 0 0 1 -360 360;
];
mpc.gencost = [
2 0 0 3 0.01 20 0;
];
";

const SHUNT: SwitchedShunt = SwitchedShunt {
    bus_label: 3,
    status: true,
    bs_mvar: 0.0,
    bmin_mvar: -50.0,
    bmax_mvar: 100.0,
};

fn with_shunt(shunt: SwitchedShunt) -> Case {
    let mut case = Case::parse(CASE).unwrap();
    case.switched_shunt.push(shunt);
    case
}

fn options(switched_shunts: SwitchedShunts) -> AcOpfOptions {
    let mut options = AcOpfOptions::default();
    options.switched_shunts = switched_shunts;
    options
}

#[test]
fn a_continuous_shunt_settles_inside_its_range_and_lowers_the_cost() {
    let case = with_shunt(SHUNT);
    let continuous = ac_opf_with_options(&case, &options(SwitchedShunts::Continuous)).unwrap();
    let fixed = ac_opf_with_options(&case, &options(SwitchedShunts::Fixed)).unwrap();
    assert!(continuous.converged() && fixed.converged());

    // Inside its range, with neither limit's multiplier active
    let b = continuous.switched_bs_mvar[0];
    assert!(
        b > SHUNT.bmin_mvar + 1.0 && b < SHUNT.bmax_mvar - 1.0,
        "b = {b} MVAr"
    );
    assert!(continuous.mu_bmin[0].abs() < 1e-6 && continuous.mu_bmax[0].abs() < 1e-6);
    assert!(
        continuous.objective < fixed.objective - 1e-3,
        "continuous {} against fixed {}",
        continuous.objective,
        fixed.objective
    );

    // Bus 3's reactive balance holds with the shunt's b·Vm²: nothing generated there, so the
    //   flows into its two branches' ends are the shunt's injection less the load
    let vm = continuous.vm_pu[2];
    let into_branches = continuous.qt_mvar[1] + continuous.qt_mvar[2];
    let injected = b * vm * vm - case.bus[2].qd_mvar;
    assert!(
        (into_branches - injected).abs() < 1e-3,
        "{into_branches} MVAr into the branches against {injected} injected"
    );
}

#[test]
fn a_range_limit_binds_and_prices_the_shunt() {
    // A range below the unconstrained optimum: the shunt sits at its maximum, whose multiplier
    //   is the cost's sensitivity to it
    let free = ac_opf_with_options(&with_shunt(SHUNT), &AcOpfOptions::default()).unwrap();
    let bmax_mvar = free.switched_bs_mvar[0] / 2.0;
    let case = with_shunt(SwitchedShunt { bmax_mvar, ..SHUNT });
    let limited = ac_opf_with_options(&case, &AcOpfOptions::default()).unwrap();
    assert!(limited.converged());
    // At its maximum to within the interior point's distance from a binding bound
    assert!((limited.switched_bs_mvar[0] - bmax_mvar).abs() < 1e-2);
    assert!(
        limited.mu_bmax[0] > 1e-3,
        "mu_bmax = {}",
        limited.mu_bmax[0]
    );
    assert!(limited.objective > free.objective);
}

#[test]
fn fixed_solves_exactly_as_the_setting_in_the_bus_shunt() {
    let case = with_shunt(SwitchedShunt {
        bs_mvar: 25.0,
        ..SHUNT
    });
    let mut folded = case.clone();
    folded.bus[2].bs_mvar += 25.0;
    folded.switched_shunt.clear();
    let mut mehrotra = AcOpfOptions::mehrotra();
    mehrotra.switched_shunts = SwitchedShunts::Fixed;
    for options in [options(SwitchedShunts::Fixed), mehrotra] {
        let ours = ac_opf_with_options(&case, &options).unwrap();
        let theirs = ac_opf_with_options(&folded, &options).unwrap();
        assert_eq!(ours.solver, theirs.solver);
        assert_eq!(ours.vm_pu, theirs.vm_pu);
        assert_eq!(ours.qt_mvar, theirs.qt_mvar);
        assert_eq!(ours.switched_bs_mvar, [25.0]);
        assert_eq!((ours.mu_bmin[0], ours.mu_bmax[0]), (0.0, 0.0));
    }
}

#[test]
fn without_switched_shunts_both_modes_solve_alike() {
    let case = Case::parse(CASE).unwrap();
    let continuous = ac_opf_with_options(&case, &options(SwitchedShunts::Continuous)).unwrap();
    let fixed = ac_opf_with_options(&case, &options(SwitchedShunts::Fixed)).unwrap();
    assert_eq!(continuous, fixed);
    assert!(continuous.switched_bs_mvar.is_empty());
}

#[test]
fn out_of_service_or_isolated_shunts_are_left_out() {
    let mut case = with_shunt(SwitchedShunt {
        status: false,
        bs_mvar: 25.0,
        ..SHUNT
    });
    let without =
        ac_opf_with_options(&Case::parse(CASE).unwrap(), &AcOpfOptions::default()).unwrap();
    let off = ac_opf_with_options(&case, &AcOpfOptions::default()).unwrap();
    assert_eq!(off.solver, without.solver);
    assert_eq!(off.switched_bs_mvar, [0.0]);

    // In service, but at an isolated bus 4
    let mut isolated = case.bus[1].clone();
    (isolated.bus_label, isolated.bus_type) = (4, ybus_powerflow::case::BusType::Isolated);
    case.bus.push(isolated);
    case.switched_shunt[0].status = true;
    case.switched_shunt[0].bus_label = 4;
    let solution = ac_opf_with_options(&case, &AcOpfOptions::default()).unwrap();
    assert_eq!(solution.solver.x, without.solver.x);
    assert_eq!(solution.switched_bs_mvar, [0.0]);
}

#[test]
fn a_model_is_built_for_its_switched_shunts_option() {
    let case = with_shunt(SHUNT);
    let fixed = options(SwitchedShunts::Fixed);

    // new builds for the default, Continuous, and refuses Fixed
    let model = AcOpfModel::new(&case).unwrap();
    assert_eq!(
        model.solve(&case, &fixed),
        Err(PowerflowError::OptionsMismatch {
            option: "switched_shunts"
        })
    );
    let model = AcOpfModel::with_options(&case, &fixed).unwrap();
    assert_eq!(
        model.solve(&case, &fixed).unwrap(),
        ac_opf_with_options(&case, &fixed).unwrap()
    );
    assert!(model.solve(&case, &AcOpfOptions::default()).is_err());
}

#[test]
fn a_kept_model_reads_the_range_and_refuses_a_changed_shunt() {
    let case = with_shunt(SHUNT);
    let model = AcOpfModel::new(&case).unwrap();
    let options = AcOpfOptions::default();

    // The range and setting are values, read on each solve
    let narrowed = with_shunt(SwitchedShunt {
        bmax_mvar: 5.0,
        bs_mvar: 3.0,
        ..SHUNT
    });
    assert_eq!(
        model.solve(&narrowed, &options).unwrap(),
        ac_opf_with_options(&narrowed, &options).unwrap()
    );

    // Its bus and status fix the structure, and so does the number of shunts
    let mismatch = |row, field| {
        Err(PowerflowError::TopologyMismatch {
            table: "switched_shunt",
            row,
            field,
        })
    };
    let mut off = case.clone();
    off.switched_shunt[0].status = false;
    assert_eq!(model.solve(&off, &options), mismatch(1, "status"));
    let mut moved = case.clone();
    moved.switched_shunt[0].bus_label = 2;
    assert_eq!(model.solve(&moved, &options), mismatch(1, "bus_label"));
    let mut more = case.clone();
    more.switched_shunt.push(SHUNT);
    assert_eq!(model.solve(&more, &options), mismatch(2, "bus_label"));
}

#[test]
fn a_warm_start_carries_the_shunt_across_an_outage() {
    let case = with_shunt(SHUNT);
    let options = AcOpfOptions::default();
    let base = ac_opf_with_options(&case, &options).unwrap();

    // Mapped onto its own model, the shunt's value is the base solution's
    let model = AcOpfModel::new(&case).unwrap();
    let mapped = model.map_start(&case, &model, &case, &base.solver).unwrap();
    assert_eq!(mapped.x.last(), base.solver.x.last());
    let warm = model
        .solve_from(&case, &options, OpfStart::Mapped(&mapped))
        .unwrap();
    assert!(warm.converged() && warm.iterations < base.iterations);

    // Across the outage of branch 1-3, bus 3 still reached through bus 2
    let outages = [OpfOutage::branch(2)];
    let cold = ac_opf_outages(&case, &outages, &options, BatchStart::Cold).unwrap();
    let warm = ac_opf_outages(&case, &outages, &options, BatchStart::Warm).unwrap();
    assert!(warm.warm);
    let (cold, warm) = (
        cold.outages[0].as_ref().unwrap(),
        warm.outages[0].as_ref().unwrap(),
    );
    assert!(cold.converged() && warm.converged());
    assert!((cold.objective - warm.objective).abs() < 1e-4 * cold.objective);
    assert!((cold.switched_bs_mvar[0] - warm.switched_bs_mvar[0]).abs() < 1e-2);
}
