// Tests for the AC power flow's Newton solve and its results: convergence control, the
//   starting point, dropped elements, reactive power sharing between generators, and the
//   physics of the solution (power balance at every bus).

mod common;
use common::ac_fixture::{ac_fixture, AcBranch as L, AcBus as B, AcGen as G};
use common::reference::{ac_deviation, committed_dir, read_ac};
use ybus_powerflow::ac::{
    ac_power_flow, ac_power_flow_distributed, ac_power_flow_with_options, AcModel, AcOptions,
    AcSolution, DistributedSlack,
};
use ybus_powerflow::case::{BusType, Case};
use ybus_powerflow::powerflow_error::PowerflowError;
use ybus_sparse::Complex;

use std::collections::HashMap;
use std::f64::consts::PI;

/// A four-bus network: a reference bus, a PV bus, two PQ buses (one with a shunt), lines with
/// resistance and charging, and a tapped transformer.
fn network() -> Case {
    ac_fixture(
        &[
            B(1, 3, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0),
            B(2, 2, 20.0, 5.0, 0.0, 0.0, 1.0, 0.0),
            B(3, 1, 45.0, 15.0, 0.0, 10.0, 1.0, 0.0),
            B(4, 1, 40.0, 12.0, 0.0, 0.0, 1.0, 0.0),
        ],
        &[
            G(1, 0.0, 0.0, 100.0, -100.0, 1.04, true),
            G(2, 40.0, 0.0, 60.0, -40.0, 1.02, true),
        ],
        &[
            L(1, 2, 0.02, 0.06, 0.03, 0.0, 0.0, true),
            L(2, 3, 0.03, 0.09, 0.02, 0.0, 0.0, true),
            L(1, 3, 0.01, 0.05, 0.02, 0.0, 0.0, true),
            L(3, 4, 0.005, 0.08, 0.0, 0.97, 0.0, true),
        ],
    )
}

/// Checks the physics of `solution`, independently of how it was computed: each in-service
/// branch's flows are its π-model's at the solved voltages, every connected bus balances
/// generation, load, shunt and flows, and dropped elements report zero.
fn assert_physical(case: &Case, solution: &AcSolution) {
    let index: HashMap<usize, usize> = case.bus_indices();
    let voltage = |label: usize| {
        let row = index[&label];
        Complex::from_polar(solution.vm_pu[row], solution.va_deg[row] * PI / 180.0)
    };
    let connected = |label: usize| case.bus[index[&label]].bus_type != BusType::Isolated;
    let base = case.base_mva;
    let mut balance = vec![Complex::new(0.0, 0.0); case.bus.len()];
    for (row, branch) in case.branch.iter().enumerate() {
        let live = branch.status && connected(branch.from_label) && connected(branch.to_label);
        let flows = [
            solution.pf_mw[row],
            solution.qf_mvar[row],
            solution.pt_mw[row],
            solution.qt_mvar[row],
        ];
        if !live {
            assert_eq!(flows, [0.0; 4], "branch row {row}");
            continue;
        }
        let ys = Complex::new(1.0, 0.0) / Complex::new(branch.r, branch.x);
        let tap = Complex::from_polar(branch.effective_tap(), branch.shift_deg * PI / 180.0);
        let (vf, vt) = (voltage(branch.from_label), voltage(branch.to_label));
        let half_charging = Complex::new(0.0, branch.b / 2.0);
        let i_f = (ys + half_charging) * vf / (tap * tap.conj()) - ys * vt / tap.conj();
        let i_t = -ys * vf / tap + (ys + half_charging) * vt;
        let (sf, st) = (vf * i_f.conj() * base, vt * i_t.conj() * base);
        for (got, want) in flows.iter().zip([sf.re, sf.im, st.re, st.im]) {
            assert!(
                (got - want).abs() <= 1e-9 * want.abs().max(1.0),
                "row {row}: {got} vs {want}"
            );
        }
        balance[index[&branch.from_label]] -= sf;
        balance[index[&branch.to_label]] -= st;
    }
    for (row, generator) in case.generator.iter().enumerate() {
        if !(generator.status && connected(generator.bus_label)) {
            assert_eq!((solution.pg_mw[row], solution.qg_mvar[row]), (0.0, 0.0));
            continue;
        }
        balance[index[&generator.bus_label]] +=
            Complex::new(solution.pg_mw[row], solution.qg_mvar[row]);
    }
    for (row, bus) in case.bus.iter().enumerate() {
        if bus.bus_type == BusType::Isolated {
            assert_eq!(
                (solution.vm_pu[row], solution.va_deg[row]),
                (bus.vm_pu, bus.va_deg)
            );
            continue;
        }
        let vm2 = solution.vm_pu[row] * solution.vm_pu[row];
        let net = balance[row]
            - Complex::new(bus.pd_mw, bus.qd_mvar)
            - Complex::new(bus.gs_mw, -bus.bs_mvar) * vm2;
        assert!(
            net.norm() < 1e-5,
            "bus {}: imbalance {net} MVA",
            bus.bus_label
        );
    }
}

#[test]
fn solutions_balance_at_every_bus() {
    let case = network();
    let solution = ac_power_flow(&case).unwrap();
    assert_physical(&case, &solution);
    // Voltage-controlled buses hold their setpoints, and the reference angle stays put
    assert!((solution.vm_pu[0] - 1.04).abs() < 1e-12);
    assert!((solution.vm_pu[1] - 1.02).abs() < 1e-12);
    assert_eq!(solution.va_deg[0], 0.0);
    // The PV generator keeps its scheduled real output
    assert_eq!(solution.pg_mw[1], 40.0);
    assert!(solution.iterations > 0 && solution.mismatch_pu < 1e-8);
}

#[test]
fn dropped_elements_report_zero_and_isolated_buses_keep_their_voltage() {
    let mut case = network();
    case.bus.push(case.bus[3].clone());
    let extra = case.bus.len() - 1;
    case.bus[extra].bus_label = 5;
    case.bus[extra].bus_type = BusType::Isolated;
    case.bus[extra].vm_pu = 0.95;
    case.bus[extra].va_deg = -7.0;
    let mut tie = case.branch[3].clone();
    tie.to_label = 5;
    case.branch.push(tie);
    case.branch[1].status = false;
    let mut idle = case.generator[1].clone();
    idle.status = false;
    case.generator.push(idle);
    let solution = ac_power_flow(&case).unwrap();
    assert_physical(&case, &solution);
}

#[test]
fn convergence_control() {
    let case = network();
    let model = AcModel::new(&case).unwrap();
    // One iteration isn't enough from this start; the error reports the mismatch left
    // AcOptions is non-exhaustive, so a caller changes a default rather than writing a literal
    let mut one = AcOptions::default();
    one.max_iterations = 1;
    match model.solve(&case, &one) {
        Err(PowerflowError::NoConvergence {
            iterations,
            mismatch_pu,
        }) => {
            assert_eq!(iterations, 1);
            assert!(mismatch_pu > 1e-8 && mismatch_pu.is_finite());
        }
        other => panic!("expected NoConvergence, got {other:?}"),
    }
    // A looser tolerance stops sooner
    let mut loose = AcOptions::default();
    loose.tolerance = 1e-3;
    let full = model.solve(&case, &AcOptions::default()).unwrap();
    let rough = model.solve(&case, &loose).unwrap();
    assert!(rough.iterations < full.iterations);
    assert!(rough.mismatch_pu < 1e-3);
    assert_eq!(AcOptions::default().tolerance, 1e-8);
    assert_eq!(AcOptions::default().max_iterations, 10);

    // Starting from the solution needs no iteration, and no factorization
    let mut solved = case.clone();
    for (bus, (vm, va)) in solved
        .bus
        .iter_mut()
        .zip(full.vm_pu.iter().zip(&full.va_deg))
    {
        bus.vm_pu = *vm;
        bus.va_deg = *va;
    }
    let again = model.solve(&solved, &AcOptions::default()).unwrap();
    assert_eq!((again.iterations, again.full_factorizations), (0, 0));

    // Another case's tables are refused
    let mut shorter = case.clone();
    shorter.branch.pop();
    assert!(matches!(
        model.solve(&shorter, &AcOptions::default()),
        Err(PowerflowError::CaseMismatch { .. })
    ));
    // So is another topology
    let mut switched = case.clone();
    switched.branch[0].status = !switched.branch[0].status;
    assert_eq!(
        model.solve(&switched, &AcOptions::default()).unwrap_err(),
        PowerflowError::TopologyMismatch {
            table: "branch",
            row: 1,
            field: "status"
        }
    );
}

#[test]
fn a_flat_start_reaches_the_same_solution() {
    let Some(path) = common::matpower_case("case118") else {
        return; // not fetched; the skip was reported on stderr
    };
    // Flat everywhere but the reference bus, whose angle (30° in case118) fixes all the others
    let mut case = Case::from_path(&path).unwrap();
    for bus in case
        .bus
        .iter_mut()
        .filter(|bus| bus.bus_type != BusType::Ref)
    {
        bus.vm_pu = 1.0;
        bus.va_deg = 0.0;
    }
    let solution = ac_power_flow(&case).unwrap();
    let reference = read_ac(&committed_dir(), "case118").unwrap();
    let deviation = ac_deviation(&case, &solution, &reference).unwrap();
    // Converged from elsewhere, so it agrees with MATPOWER only to the tolerance: mismatches
    //   under 1e-8 p.u. are under 1e-6 MW or MVAr on case118's 100 MVA base (measured: 1.3e-8)
    assert!(deviation.largest() < 1e-6, "{deviation:?}");
    assert!(solution.mismatch_pu < 1e-8);
}

#[test]
fn generators_at_one_bus_share_reactive_power_by_their_ranges() {
    // Two generators at the PV bus 2, with ranges [-10, 30] and [-30, 90] MVAr: pfsoln gives
    //   each its minimum plus the same fraction of its range, so their outputs stay in the
    //   ratio of their ranges' positions
    let mut case = network();
    case.generator[1].pg_mw = 20.0;
    case.generator[1].qmax_mvar = 30.0;
    case.generator[1].qmin_mvar = -10.0;
    let mut second = case.generator[1].clone();
    second.qmax_mvar = 90.0;
    second.qmin_mvar = -30.0;
    case.generator.push(second);
    let solution = ac_power_flow(&case).unwrap();
    assert_physical(&case, &solution);
    let (q1, q2) = (solution.qg_mvar[1], solution.qg_mvar[2]);
    let total = q1 + q2;
    let fraction = (total - (-40.0)) / (120.0 - (-40.0) + f64::EPSILON);
    assert!((q1 - (-10.0 + fraction * 40.0)).abs() < 1e-9, "{q1}");
    assert!((q2 - (-30.0 + fraction * 120.0)).abs() < 1e-9, "{q2}");

    // With an infinite limit, the bound is each generator's share plus its finite limits'
    //   magnitudes, summed over the bus
    case.generator[2].qmax_mvar = f64::INFINITY;
    let solution = ac_power_flow(&case).unwrap();
    assert_physical(&case, &solution);
    let total = solution.qg_mvar[1] + solution.qg_mvar[2];
    let bound = (total / 2.0).abs() + 30.0 + 10.0 + (total / 2.0).abs() + 30.0;
    let (min, max) = (-10.0 - 30.0, 30.0 + bound);
    let fraction = (total - min) / (max - min + f64::EPSILON);
    assert!((solution.qg_mvar[2] - (-30.0 + fraction * (bound + 30.0))).abs() < 1e-9);
}

// Fast-decoupled

use ybus_powerflow::ac::AcMethod;

/// `network()` with a phase-shifting transformer, which makes B′ unsymmetric.
fn shifted_network() -> Case {
    let mut case = network();
    case.branch[3].shift_deg = -4.0;
    case
}

#[test]
fn fast_decoupled_reaches_newtons_solution() {
    for case in [network(), shifted_network()] {
        let model = AcModel::new(&case).unwrap();
        let newton = model.solve(&case, &AcOptions::default()).unwrap();
        for method in [AcMethod::FastDecoupledXb, AcMethod::FastDecoupledBx] {
            let solution = model.solve(&case, &AcOptions::for_method(method)).unwrap();
            assert_physical(&case, &solution);
            assert_eq!(solution.full_factorizations, 2);
            // Each converged to within the tolerance (1e-8 p.u. on a 100 MVA base), from the
            //   same start but by a different path
            for (fd, nr) in solution.vm_pu.iter().zip(&newton.vm_pu) {
                assert!((fd - nr).abs() < 1e-6, "{method:?}: {fd} vs {nr}");
            }
            for (fd, nr) in solution.pf_mw.iter().zip(&newton.pf_mw) {
                assert!((fd - nr).abs() < 1e-4, "{method:?}: {fd} vs {nr}");
            }
        }
    }
}

#[test]
fn fast_decoupled_options_and_errors() {
    assert_eq!(AcOptions::default().method, AcMethod::Newton);
    let xb = AcOptions::for_method(AcMethod::FastDecoupledXb);
    assert_eq!((xb.tolerance, xb.max_iterations), (1e-8, 30));
    assert_eq!(
        AcOptions::for_method(AcMethod::Newton),
        AcOptions::default()
    );

    let case = network();
    let model = AcModel::new(&case).unwrap();
    let mut one = AcOptions::for_method(AcMethod::FastDecoupledBx);
    one.max_iterations = 1;
    match model.solve(&case, &one) {
        Err(PowerflowError::NoConvergence {
            iterations,
            mismatch_pu,
        }) => assert!(iterations == 1 && mismatch_pu > 1e-8),
        other => panic!("expected NoConvergence, got {other:?}"),
    }

    // A branch with resistance but no reactance is fine for Newton's method, but its B′ or B″
    //   stamp would be infinite once resistance is ignored
    let mut resistive = case.clone();
    resistive.branch[0].x = 0.0;
    let model = AcModel::new(&resistive).unwrap();
    assert!(model.solve(&resistive, &AcOptions::default()).is_ok());
    for method in [AcMethod::FastDecoupledXb, AcMethod::FastDecoupledBx] {
        assert_eq!(
            model
                .solve(&resistive, &AcOptions::for_method(method))
                .err(),
            Some(PowerflowError::ZeroReactance { row: 1 })
        );
    }
}

// Reactive power limits

use ybus_powerflow::ac::ReactiveLimits;

fn with_limits(mode: ReactiveLimits) -> AcOptions {
    let mut options = AcOptions::default();
    options.reactive_limits = mode;
    options
}

/// `network()` with a second PV bus (bus 4, which had only load), so two generators can reach
/// their limits.
fn two_pv_network() -> Case {
    let mut case = network();
    case.bus[3].bus_type = BusType::PV;
    let mut second = case.generator[1].clone();
    second.bus_label = 4;
    second.pg_mw = 25.0;
    second.vg_pu = 1.03;
    case.generator.push(second);
    case
}

/// `network()` with the reference generator's limits wide (±300 MVAr), so only the PV
/// generator at bus 2 reaches its limits, and that generator's setpoint `vg`.
fn limits_network(vg: f64) -> Case {
    let mut case = network();
    case.generator[0].qmax_mvar = 300.0;
    case.generator[0].qmin_mvar = -300.0;
    case.generator[1].vg_pu = vg;
    case
}

/// The distance between two finite values of the same sign in units in the last place.
fn ulps(a: f64, b: f64) -> u64 {
    assert_eq!(a.is_sign_negative(), b.is_sign_negative(), "{a} and {b}");
    a.to_bits().abs_diff(b.to_bits())
}

#[test]
fn reactive_limits_are_ignored_by_default() {
    let mut case = limits_network(1.06);
    let unlimited = ac_power_flow(&case).unwrap();
    case.generator[1].qmax_mvar = unlimited.qg_mvar[1] - 5.0;
    let solution = ac_power_flow(&case).unwrap();
    // The solve doesn't read the limits, so its voltages are the same, bit for bit
    assert_eq!(solution.vm_pu, unlimited.vm_pu, "not enforced by default");
    assert_eq!(solution.va_deg, unlimited.va_deg, "not enforced by default");
    // Each bus's Q is then shared among its generators in proportion to their limits, as
    //   MATPOWER's pfsoln does, which reads qmax even for a bus's only generator:
    //   qmin + (Q - qmin) / (qmax - qmin + eps) · (qmax - qmin). So Q comes back to within
    //   rounding, and whether that rounding cancels exactly depends on Q's last bits, which
    //   depend on the C library's sin and cos (it cancels on Ubuntu 24.04's glibc, and not
    //   on 26.04's)
    let (q, q_unlimited) = (solution.qg_mvar[1], unlimited.qg_mvar[1]);
    assert!(ulps(q, q_unlimited) <= 4, "{q} vs {q_unlimited}");
    assert!(solution.limited_generators.is_empty());
    assert_eq!(AcOptions::default().reactive_limits, ReactiveLimits::Ignore);
}

#[test]
fn a_generator_past_its_upper_limit_is_held_there() {
    let mut case = limits_network(1.06);
    let unlimited = ac_power_flow(&case).unwrap();
    // The fixture's PV generator must produce enough that 5 MVAr less is still above Qmin
    assert!(
        unlimited.qg_mvar[1] - 5.0 > case.generator[1].qmin_mvar,
        "{}",
        unlimited.qg_mvar[1]
    );
    case.generator[1].qmax_mvar = unlimited.qg_mvar[1] - 5.0;
    let model = AcModel::new(&case).unwrap();
    for mode in [ReactiveLimits::AllAtOnce, ReactiveLimits::OneAtATime] {
        let solution = model.solve(&case, &with_limits(mode)).unwrap();
        assert_physical(&case, &solution);
        assert_eq!(solution.limited_generators, [1]);
        assert_eq!(solution.qg_mvar[1], case.generator[1].qmax_mvar);
        // The bus no longer holds its setpoint: less reactive power, lower voltage
        assert!(solution.vm_pu[1] < 1.06 - 1e-6, "{}", solution.vm_pu[1]);
        assert!(solution.iterations > unlimited.iterations, "two solves");
    }
}

#[test]
fn a_generator_past_its_lower_limit_is_held_there() {
    let mut case = limits_network(0.97);
    let unlimited = ac_power_flow(&case).unwrap();
    assert!(
        unlimited.qg_mvar[1] + 3.0 < case.generator[1].qmax_mvar,
        "{}",
        unlimited.qg_mvar[1]
    );
    case.generator[1].qmin_mvar = unlimited.qg_mvar[1] + 3.0;
    let solution = AcModel::new(&case)
        .unwrap()
        .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
        .unwrap();
    assert_physical(&case, &solution);
    assert_eq!(solution.limited_generators, [1]);
    assert_eq!(solution.qg_mvar[1], case.generator[1].qmin_mvar);
    assert!(solution.vm_pu[1] > 0.97 + 1e-6, "{}", solution.vm_pu[1]);
}

#[test]
fn generators_sharing_a_bus_are_held_at_their_limits_together() {
    // Two generators at bus 2. pfsoln shares the bus's output in proportion to their ranges,
    //   so lowering one generator's limit lowers its share too; to force violations, the bus's
    //   output must exceed both upper limits together
    let mut case = limits_network(1.06);
    let mut second = case.generator[1].clone();
    second.pg_mw = 0.0;
    case.generator.push(second);
    let unlimited = ac_power_flow(&case).unwrap();
    let total = unlimited.qg_mvar[1] + unlimited.qg_mvar[2];
    for row in [1, 2] {
        case.generator[row].qmax_mvar = total / 2.0 - 3.0;
        assert!(case.generator[row].qmax_mvar > case.generator[row].qmin_mvar);
    }
    let solution = AcModel::new(&case)
        .unwrap()
        .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
        .unwrap();
    assert_physical(&case, &solution);
    assert_eq!(solution.limited_generators, [1, 2]);
    for row in [1, 2] {
        assert_eq!(solution.qg_mvar[row], case.generator[row].qmax_mvar);
    }
}

#[test]
fn inverted_limits_are_refused_rather_than_looping() {
    // With Qmin above Qmax, MATPOWER's loop alternates between the two limits forever
    let mut case = limits_network(1.06);
    case.generator[1].qmin_mvar = 10.0;
    case.generator[1].qmax_mvar = 5.0;
    let model = AcModel::new(&case).unwrap();
    assert_eq!(
        model
            .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
            .err(),
        Some(PowerflowError::InvertedReactiveLimits { row: 2 })
    );
    // Ignoring limits, they don't matter
    assert!(model.solve(&case, &AcOptions::default()).is_ok());
}

#[test]
fn a_reference_generator_at_its_limit_hands_the_reference_to_a_pv_bus() {
    let mut case = network();
    case.bus[0].va_deg = 10.0;
    let unlimited = ac_power_flow(&case).unwrap();
    case.generator[0].qmax_mvar = unlimited.qg_mvar[0] - 5.0;
    let solution = AcModel::new(&case)
        .unwrap()
        .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
        .unwrap();
    assert_physical(&case, &solution);
    assert_eq!(solution.limited_generators, [0]);
    // Bus 2 became the reference and took up the slack, while the angles were shifted back so
    //   the original reference keeps its case angle
    assert!(
        (solution.va_deg[0] - 10.0).abs() < 1e-9,
        "{}",
        solution.va_deg[0]
    );
    assert!(
        (solution.vm_pu[1] - 1.02).abs() < 1e-12,
        "bus 2 holds its voltage"
    );
    assert_ne!(
        solution.pg_mw[1], 40.0,
        "bus 2's generator is the slack now"
    );
}

#[test]
fn several_references_cannot_lose_one_to_a_limit() {
    let mut case = two_pv_network();
    case.bus[3].bus_type = BusType::Ref;
    let unlimited = ac_power_flow(&case).unwrap();
    case.generator[2].qmax_mvar = unlimited.qg_mvar[2] - 5.0;
    assert_eq!(
        AcModel::new(&case)
            .unwrap()
            .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
            .err(),
        Some(PowerflowError::ReferenceAtReactiveLimit { bus_label: 4 })
    );
}

#[test]
fn every_generator_past_the_same_limit_is_infeasible() {
    let mut case = limits_network(1.06);
    let unlimited = ac_power_flow(&case).unwrap();
    assert!(unlimited.qg_mvar[1] - 5.0 > case.generator[1].qmin_mvar);
    case.generator[0].qmax_mvar = unlimited.qg_mvar[0] - 5.0;
    case.generator[1].qmax_mvar = unlimited.qg_mvar[1] - 5.0;
    assert_eq!(
        AcModel::new(&case)
            .unwrap()
            .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
            .err(),
        Some(PowerflowError::ReactiveLimitsInfeasible { generators: 2 })
    );
}

#[test]
fn one_at_a_time_converts_the_largest_violation_first() {
    let mut case = two_pv_network();
    let unlimited = ac_power_flow(&case).unwrap();
    // Both PV generators exceed their limits, generator 2 (at bus 4) by more
    case.generator[1].qmax_mvar = unlimited.qg_mvar[1] - 1.0;
    case.generator[2].qmax_mvar = unlimited.qg_mvar[2] - 6.0;
    let model = AcModel::new(&case).unwrap();
    let all = model
        .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
        .unwrap();
    let one = model
        .solve(&case, &with_limits(ReactiveLimits::OneAtATime))
        .unwrap();
    assert_physical(&case, &all);
    assert_physical(&case, &one);
    assert_eq!(one.limited_generators[0], 2, "the largest violation first");
    assert!(one.iterations >= all.iterations);
    for solution in [&all, &one] {
        for &row in &solution.limited_generators {
            assert_eq!(solution.qg_mvar[row], case.generator[row].qmax_mvar);
        }
    }
}

/// The distributed slack's solution against the reference bus's: the same voltages and
/// reactive outputs, and the same real outputs, the reference's generator taking up the slack
/// either way, within the solves' tolerance.
fn assert_same_solution(single: &AcSolution, distributed: &AcSolution, label: &str) {
    let close = |a: &[f64], b: &[f64], tolerance: f64, what: &str| {
        for (row, (x, y)) in a.iter().zip(b).enumerate() {
            assert!(
                (x - y).abs() <= tolerance,
                "{label}: {what} row {row}: {x} against {y}"
            );
        }
    };
    close(&single.vm_pu, &distributed.vm_pu, 1e-9, "vm");
    close(&single.va_deg, &distributed.va_deg, 1e-7, "va");
    close(&single.pg_mw, &distributed.pg_mw, 1e-5, "pg");
    close(&single.qg_mvar, &distributed.qg_mvar, 1e-5, "qg");
    close(&single.pf_mw, &distributed.pf_mw, 1e-5, "pf");
}

#[test]
fn a_distributed_slack_on_the_reference_generator_alone_is_the_single_slack() {
    let mut cases = vec![("network", network())];
    if let Some(path) = common::matpower_case("case30") {
        cases.push(("case30", Case::from_path(&path).unwrap()));
    }
    for (label, case) in cases {
        let single = ac_power_flow(&case).unwrap();
        assert_eq!(single.delta_mw, None);
        // The first generator at the reference bus, weighted alone
        let model = AcModel::new(&case).unwrap();
        let reference = model.bus_rows()[model.ref_buses()[0]];
        let first = case
            .generator
            .iter()
            .position(|g| g.status && g.bus_label == case.bus[reference].bus_label)
            .unwrap();
        let mut weights = vec![0.0; case.generator.len()];
        weights[first] = 1.0;
        let distributed = model
            .solve_distributed(
                &case,
                &AcOptions::default(),
                &DistributedSlack::new(weights),
            )
            .unwrap();
        assert_same_solution(&single, &distributed, label);
        let delta = distributed.delta_mw.unwrap();
        assert!(
            (case.generator[first].pg_mw + delta - single.pg_mw[first]).abs() < 1e-5,
            "{label}: Δ {delta}"
        );
        assert_physical(&case, &distributed);
    }
}

#[test]
fn a_distributed_slack_spreads_the_losses_by_weight_and_balances() {
    let case = network();
    let weights = vec![1.0, 3.0];
    let solution = ac_power_flow_distributed(
        &case,
        &AcOptions::default(),
        &DistributedSlack::new(weights),
    )
    .unwrap();
    assert_physical(&case, &solution);
    let delta = solution.delta_mw.unwrap();
    // Each generator's output is its schedule plus its weight times Δ, exactly
    assert_eq!(solution.pg_mw[0], case.generator[0].pg_mw + delta);
    assert_eq!(solution.pg_mw[1], case.generator[1].pg_mw + 3.0 * delta);
    // The load is 105 MW and the schedule 40, so Δ covers the rest and the losses
    let losses: f64 = solution
        .pf_mw
        .iter()
        .zip(&solution.pt_mw)
        .map(|(f, t)| f + t)
        .sum();
    assert!(losses > 0.0);
    assert!(
        (4.0 * delta - (105.0 - 40.0 + losses)).abs() < 1e-6,
        "Δ {delta}"
    );
}

#[test]
fn a_distributed_slack_can_leave_the_reference_generator_at_its_schedule() {
    let case = network();
    let solution = ac_power_flow_distributed(
        &case,
        &AcOptions::default(),
        &DistributedSlack::new(vec![0.0, 1.0]),
    )
    .unwrap();
    assert_physical(&case, &solution);
    // The reference holds the angle, but its generator keeps its scheduled 0 MW
    assert_eq!(solution.pg_mw[0], 0.0);
    assert!(solution.pg_mw[1] > 105.0);
    assert_eq!(solution.va_deg[0], case.bus[0].va_deg);
}

#[test]
fn a_distributed_slack_makes_a_second_reference_a_pv_bus() {
    let mut case = network();
    case.bus[1].bus_type = BusType::Ref;
    let solution = ac_power_flow_distributed(
        &case,
        &AcOptions::default(),
        &DistributedSlack::new(vec![1.0, 1.0]),
    )
    .unwrap();
    assert_physical(&case, &solution);
    // The first reference fixes the angles; the second holds its voltage, but not its angle
    assert_eq!(solution.va_deg[0], case.bus[0].va_deg);
    assert_ne!(solution.va_deg[1], case.bus[1].va_deg);
    assert!((solution.vm_pu[1] - case.generator[1].vg_pu).abs() < 1e-12);
    let delta = solution.delta_mw.unwrap();
    assert_eq!(solution.pg_mw[1], case.generator[1].pg_mw + delta);
}

#[test]
fn a_distributed_slack_refuses_what_it_cannot_use() {
    let case = network();
    let refused =
        |case: &Case, options: AcOptions, weights: Vec<f64>| match ac_power_flow_distributed(
            case,
            &options,
            &DistributedSlack::new(weights),
        ) {
            Err(PowerflowError::InvalidSlack { reason }) => reason,
            other => panic!("expected InvalidSlack, got {other:?}"),
        };
    let newton = AcOptions::default();
    assert_eq!(
        refused(&case, newton, vec![1.0]),
        "the weights need one per generator"
    );
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            refused(&case, newton, vec![1.0, bad]),
            "a weight is negative or not finite"
        );
    }
    assert_eq!(
        refused(&case, newton, vec![0.0, 0.0]),
        "no generator in service has a positive weight"
    );
    let mut out = network();
    out.generator[1].status = false;
    assert_eq!(
        refused(&out, newton, vec![0.0, 1.0]),
        "no generator in service has a positive weight"
    );
    assert_eq!(
        refused(
            &case,
            AcOptions::for_method(AcMethod::FastDecoupledXb),
            vec![1.0, 1.0]
        ),
        "a distributed slack, and two-way reactive limits, need Newton's method"
    );
    let mut limits = newton;
    limits.reactive_limits = ReactiveLimits::AllAtOnce;
    assert_eq!(
        refused(&case, limits, vec![1.0, 1.0]),
        "a distributed slack enforces reactive limits only two ways"
    );
    // Two islands, each with its own reference, would each need their own Δ
    let islands = ac_fixture(
        &[
            B(1, 3, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0),
            B(2, 1, 20.0, 5.0, 0.0, 0.0, 1.0, 0.0),
            B(3, 3, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0),
            B(4, 1, 30.0, 8.0, 0.0, 0.0, 1.0, 0.0),
        ],
        &[
            G(1, 0.0, 0.0, 100.0, -100.0, 1.0, true),
            G(3, 0.0, 0.0, 100.0, -100.0, 1.0, true),
        ],
        &[
            L(1, 2, 0.02, 0.06, 0.03, 0.0, 0.0, true),
            L(3, 4, 0.02, 0.06, 0.03, 0.0, 0.0, true),
        ],
    );
    assert!(ac_power_flow(&islands).is_ok());
    assert_eq!(
        refused(&islands, newton, vec![1.0, 1.0]),
        "the network has more than one island"
    );
}

/// A slack with `weights` that holds the generators within their real power limits.
fn limited(weights: Vec<f64>) -> DistributedSlack {
    let mut slack = DistributedSlack::new(weights);
    slack.real_power_limits = true;
    slack
}

/// Each weighted generator's output is GO Challenge 1's projection of its share,
/// `max(pmin, min(pmax, pg + w·Δ))`, and every bus balances.
fn assert_projected(case: &Case, slack: &DistributedSlack, solution: &AcSolution) {
    assert_physical(case, solution);
    let delta = solution.delta_mw.unwrap();
    for (row, generator) in case.generator.iter().enumerate() {
        let weight = slack.weights[row];
        let projected = (generator.pg_mw + weight * delta)
            .min(generator.pmax_mw)
            .max(generator.pmin_mw);
        let want = if weight > 0.0 {
            projected
        } else {
            generator.pg_mw
        };
        assert!(
            (solution.pg_mw[row] - want).abs() <= 1e-12 * want.abs().max(1.0),
            "generator row {row}: {} against {want}",
            solution.pg_mw[row]
        );
    }
}

#[test]
fn a_distributed_slack_holds_a_generator_at_its_upper_limit() {
    let mut case = network();
    case.generator[1].pmax_mw = 60.0;
    // Without limits, the second generator's share takes it past 60 MW
    let free = ac_power_flow_distributed(
        &case,
        &AcOptions::default(),
        &DistributedSlack::new(vec![1.0, 3.0]),
    )
    .unwrap();
    assert!(free.pg_mw[1] > 60.0);
    assert!(free.real_limited_generators.is_empty());
    let slack = limited(vec![1.0, 3.0]);
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_projected(&case, &slack, &solution);
    assert_eq!(solution.pg_mw[1], 60.0);
    assert_eq!(solution.real_limited_generators, vec![1]);
    // The reference's generator takes the rest
    assert!(solution.delta_mw.unwrap() > free.delta_mw.unwrap());
    assert!(solution.iterations > free.iterations);
}

#[test]
fn a_distributed_slack_holds_a_generator_at_its_lower_limit() {
    let mut case = network();
    // A surplus: 150 MW scheduled against 105 of load, so Δ is negative
    case.generator[1].pg_mw = 150.0;
    case.generator[1].pmax_mw = 200.0;
    let slack = limited(vec![1.0, 1.0]);
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_projected(&case, &slack, &solution);
    assert_eq!(solution.pg_mw[0], 0.0);
    assert_eq!(solution.real_limited_generators, vec![0]);
    assert!(solution.delta_mw.unwrap() < -40.0);
}

#[test]
fn a_distributed_slack_lets_a_held_generator_go_when_the_slack_falls_back() {
    // A third generator, scheduled below its lower limit: the first solve holds the second at
    //   its upper limit, but once the third is raised to its lower one, Δ falls and the second
    //   is let go
    let mut case = ac_fixture(
        &[
            B(1, 3, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0),
            B(2, 2, 20.0, 5.0, 0.0, 0.0, 1.0, 0.0),
            B(3, 1, 45.0, 15.0, 0.0, 10.0, 1.0, 0.0),
            B(4, 1, 40.0, 12.0, 0.0, 0.0, 1.0, 0.0),
        ],
        &[
            G(1, 0.0, 0.0, 100.0, -100.0, 1.04, true),
            G(2, 40.0, 0.0, 60.0, -40.0, 1.02, true),
            G(3, 0.0, 0.0, 0.0, 0.0, 1.0, true),
        ],
        &[
            L(1, 2, 0.02, 0.06, 0.03, 0.0, 0.0, true),
            L(2, 3, 0.03, 0.09, 0.02, 0.0, 0.0, true),
            L(1, 3, 0.01, 0.05, 0.02, 0.0, 0.0, true),
            L(3, 4, 0.005, 0.08, 0.0, 0.97, 0.0, true),
        ],
    );
    case.generator[1].pmax_mw = 60.0;
    case.generator[2].pmin_mw = 40.0;
    let weights = vec![1.0, 1.0, 1.0];
    let free = ac_power_flow_distributed(
        &case,
        &AcOptions::default(),
        &DistributedSlack::new(weights.clone()),
    )
    .unwrap();
    assert!(case.generator[1].pg_mw + free.delta_mw.unwrap() > 60.0);
    assert!(free.delta_mw.unwrap() < 40.0);
    let slack = limited(weights);
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_projected(&case, &slack, &solution);
    assert_eq!(solution.real_limited_generators, vec![2]);
    assert_eq!(solution.pg_mw[2], 40.0);
    assert!(solution.pg_mw[1] < 60.0);
}

#[test]
fn a_distributed_slack_with_every_weighted_generator_held_is_infeasible() {
    let mut case = network();
    case.generator[1].pmax_mw = 50.0;
    match ac_power_flow_distributed(&case, &AcOptions::default(), &limited(vec![0.0, 1.0])) {
        Err(PowerflowError::RealPowerLimitsInfeasible { generators: 1 }) => {}
        other => panic!("expected RealPowerLimitsInfeasible, got {other:?}"),
    }
    // Inverted limits are refused before any solve
    case.generator[1].pmin_mw = 70.0;
    match ac_power_flow_distributed(&case, &AcOptions::default(), &limited(vec![0.0, 1.0])) {
        Err(PowerflowError::InvalidSlack { reason }) => {
            assert_eq!(
                reason,
                "a weighted generator's pmin_mw is above its pmax_mw"
            )
        }
        other => panic!("expected InvalidSlack, got {other:?}"),
    }
}

/// `limited(weights)` with what's left when every weighted generator is held taken by the buses
fn sharing(weights: Vec<f64>, buses: Vec<f64>) -> DistributedSlack {
    let mut slack = limited(weights);
    slack.imbalance_weights = Some(buses);
    slack
}

/// `case` with each bus's share of the solution's imbalance taken off its load, which the
/// solution then balances
fn relieved(case: &Case, buses: &[f64], solution: &AcSolution) -> Case {
    let total: f64 = buses.iter().sum();
    let mut case = case.clone();
    for (bus, weight) in case.bus.iter_mut().zip(buses) {
        bus.pd_mw -= solution.imbalance_mw * weight / total;
    }
    case
}

#[test]
fn buses_take_what_every_held_generator_leaves() {
    // Both at their upper limits, 85 of the 105 MW and the losses
    let mut case = network();
    case.generator[0].pmax_mw = 25.0;
    case.generator[1].pmax_mw = 60.0;
    let buses = vec![1.0, 0.0, 2.0, 1.0];
    let slack = sharing(vec![1.0, 3.0], buses.clone());
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_eq!(solution.pg_mw, vec![25.0, 60.0]);
    assert_eq!(solution.real_limited_generators, vec![0, 1]);
    let losses: f64 = (solution.pf_mw.iter().zip(&solution.pt_mw))
        .map(|(f, t)| f + t)
        .sum();
    assert!(losses > 0.1);
    assert!((solution.imbalance_mw - (20.0 + losses)).abs() < 1e-5);
    // Each output is still the projection at the reported Δ, and every bus is out by its share
    assert_projected(&relieved(&case, &buses, &solution), &slack, &solution);

    // The other way: a surplus, both at their lower limits
    let mut case = network();
    case.generator[0].pmin_mw = 50.0;
    case.generator[0].pg_mw = 50.0;
    case.generator[1].pmin_mw = 70.0;
    case.generator[1].pg_mw = 80.0;
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_eq!(solution.pg_mw, vec![50.0, 70.0]);
    assert!(solution.imbalance_mw < -10.0 && solution.imbalance_mw > -15.0);
    assert_projected(&relieved(&case, &buses, &solution), &slack, &solution);
}

#[test]
fn imbalance_weights_change_nothing_while_a_generator_can_move() {
    let mut case = network();
    case.generator[1].pmax_mw = 60.0;
    let options = AcOptions::default();
    let without = ac_power_flow_distributed(&case, &options, &limited(vec![1.0, 3.0])).unwrap();
    let with = ac_power_flow_distributed(&case, &options, &sharing(vec![1.0, 3.0], vec![1.0; 4]));
    assert_eq!(with.unwrap(), without);
    assert_eq!(without.imbalance_mw, 0.0);
}

#[test]
fn a_held_generator_that_could_take_what_is_left_is_let_go() {
    // The first solve sends the reference's generator past its 30 MW, and leaves the other,
    //   with a small weight, below its lower limit: both are held, 115 MW against 105 and the
    //   losses, so the reference's is let go
    let mut case = network();
    case.generator[0].pmax_mw = 30.0;
    case.generator[1].pmin_mw = 85.0;
    let slack = sharing(vec![1.0, 0.01], vec![1.0; 4]);
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_projected(&case, &slack, &solution);
    assert_eq!(solution.imbalance_mw, 0.0);
    assert_eq!(solution.real_limited_generators, vec![1]);
    assert!(solution.pg_mw[0] > 20.0 && solution.pg_mw[0] < 25.0);

    // The mirror image: a surplus sends the reference's below its lower limit and leaves the
    //   other above its upper one, which together fall short
    let mut case = network();
    case.generator[0].pg_mw = 100.0;
    case.generator[0].pmin_mw = 30.0;
    case.generator[1].pg_mw = 90.0;
    case.generator[1].pmax_mw = 60.0;
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_projected(&case, &slack, &solution);
    assert_eq!(solution.imbalance_mw, 0.0);
    assert_eq!(solution.real_limited_generators, vec![1]);
    assert!(solution.pg_mw[0] > 45.0 && solution.pg_mw[0] < 50.0);
}

#[test]
fn a_generator_with_equal_limits_is_never_let_go() {
    // 130 MW between two generators that can't move, against 105 and the losses: a surplus
    //   neither can take up
    let mut case = network();
    for (generator, pg) in case.generator.iter_mut().zip([50.0, 80.0]) {
        generator.pmin_mw = pg;
        generator.pmax_mw = pg;
    }
    let buses = vec![1.0; 4];
    let slack = sharing(vec![1.0, 1.0], buses.clone());
    let solution = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    assert_eq!(solution.pg_mw, vec![50.0, 80.0]);
    assert!(solution.imbalance_mw < -20.0 && solution.imbalance_mw > -25.0);
    assert_projected(&relieved(&case, &buses, &solution), &slack, &solution);
}

#[test]
fn imbalance_weights_that_do_not_fit_are_refused() {
    let mut case = network();
    let refused = |case: &Case, buses: Vec<f64>| {
        let slack = sharing(vec![1.0, 1.0], buses);
        match ac_power_flow_distributed(case, &AcOptions::default(), &slack) {
            Err(PowerflowError::InvalidSlack { reason }) => reason,
            other => panic!("expected InvalidSlack, got {other:?}"),
        }
    };
    assert_eq!(
        refused(&case, vec![1.0; 3]),
        "the imbalance weights need one per bus"
    );
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            refused(&case, vec![1.0, 1.0, bad, 1.0]),
            "an imbalance weight is negative or not finite"
        );
    }
    let nowhere = "no connected bus has a positive imbalance weight";
    assert_eq!(refused(&case, vec![0.0; 4]), nowhere);
    case.bus[3].bus_type = BusType::Isolated;
    assert_eq!(refused(&case, vec![0.0, 0.0, 0.0, 1.0]), nowhere);
}

/// A slack over both generators with every bus's voltage held in `bounds`
fn within(bounds: Vec<(f64, f64)>) -> DistributedSlack {
    let mut slack = DistributedSlack::new(vec![1.0, 1.0]);
    slack.voltage_bounds = Some(bounds);
    slack
}

/// `case` with the reactive power each held bus is left short of taken off its load, which the
/// solution then balances
fn supplied(case: &Case, solution: &AcSolution) -> Case {
    let mut case = case.clone();
    for &(row, mvar) in &solution.voltage_held {
        case.bus[row].qd_mvar -= mvar;
    }
    case
}

const ANY: (f64, f64) = (0.0, f64::INFINITY);

#[test]
fn a_voltage_bound_holds_a_load_bus_at_the_price_of_its_reactive_balance() {
    let case = network();
    let options = AcOptions::default();
    let free = ac_power_flow_distributed(&case, &options, &within(vec![ANY; 4])).unwrap();
    assert!(free.voltage_held.is_empty());
    let vm = free.vm_pu[2];
    // Bus 3 held 0.01 p.u. under where it settles, in surplus, and as far over, short
    for (bounds, bound, sign) in [
        ((0.0, vm - 0.01), vm - 0.01, -1.0),
        ((vm + 0.01, 2.0), vm + 0.01, 1.0),
    ] {
        let slack = within(vec![ANY, ANY, bounds, ANY]);
        let solution = ac_power_flow_distributed(&case, &options, &slack).unwrap();
        assert!((solution.vm_pu[2] - bound).abs() < 1e-12);
        let [(2, mvar)] = solution.voltage_held[..] else {
            panic!("{:?}", solution.voltage_held);
        };
        assert!(mvar * sign > 1.0, "{mvar}");
        // With that much more load or less, the bus settles at the bound by itself
        let eased = supplied(&case, &solution);
        assert_physical(&eased, &solution);
        let same = ac_power_flow_distributed(&eased, &options, &within(vec![ANY; 4])).unwrap();
        assert!((same.vm_pu[2] - bound).abs() < 1e-8);
        assert!((same.pg_mw[0] - solution.pg_mw[0]).abs() < 1e-5);
    }
}

#[test]
fn voltage_bounds_nothing_passes_change_nothing() {
    let case = network();
    let options = AcOptions::default();
    let plain = DistributedSlack::new(vec![1.0, 1.0]);
    let free = ac_power_flow_distributed(&case, &options, &plain).unwrap();
    // Buses 1 and 2 hold their set points, whatever their bounds
    let bounds = vec![(0.5, 0.9), (1.1, 1.2), (0.9, 1.1), (0.9, 1.1)];
    let solution = ac_power_flow_distributed(&case, &options, &within(bounds)).unwrap();
    assert_eq!(solution, free);
}

#[test]
fn a_bus_held_at_a_voltage_bound_is_let_go_when_another_mends_it() {
    // Buses 3 and 4 both pass their upper bounds, but bus 3's hold brings bus 4 well under its
    //   own, where holding it would take power the wrong way
    let case = network();
    let options = AcOptions::default();
    let free = ac_power_flow_distributed(&case, &options, &within(vec![ANY; 4])).unwrap();
    let bounds = vec![
        ANY,
        ANY,
        (0.0, free.vm_pu[2] - 0.05),
        (0.0, free.vm_pu[3] - 0.001),
    ];
    let solution = ac_power_flow_distributed(&case, &options, &within(bounds)).unwrap();
    let held: Vec<usize> = solution.voltage_held.iter().map(|&(row, _)| row).collect();
    assert_eq!(held, [2]);
    assert!(solution.vm_pu[3] < free.vm_pu[3] - 0.01);
    assert_physical(&supplied(&case, &solution), &solution);
}

#[test]
fn a_bus_at_its_reactive_limit_is_held_at_a_voltage_bound() {
    let mut case = network();
    let free = ac_power_flow(&case).unwrap();
    case.generator[1].qmax_mvar = free.qg_mvar[1] - 20.0;
    case.generator[1].qmin_mvar = -300.0;
    let options = with_limits(ReactiveLimits::TwoWay);
    let limited = ac_power_flow_distributed(&case, &options, &within(vec![ANY; 4])).unwrap();
    assert_eq!(limited.limited_generators, [1]);
    let bound = limited.vm_pu[1] + 1e-3;
    assert!(bound < case.generator[1].vg_pu);
    let bounds = vec![ANY, (bound, 2.0), ANY, ANY];
    let solution = ac_power_flow_distributed(&case, &options, &within(bounds)).unwrap();
    assert!((solution.vm_pu[1] - bound).abs() < 1e-12);
    // Its generator stays at the limit, and the rest is the imbalance
    assert_eq!(solution.limited_generators, [1]);
    assert_eq!(solution.qg_mvar[1], case.generator[1].qmax_mvar);
    assert_eq!(solution.voltage_held.len(), 1);
    assert!(solution.voltage_held[0].1 > 0.0);
    assert_physical(&supplied(&case, &solution), &solution);
    assert_complementary(&case, &solution);
}

#[test]
fn voltage_bounds_that_do_not_fit_are_refused() {
    let case = network();
    let refused = |bounds: Vec<(f64, f64)>| match ac_power_flow_distributed(
        &case,
        &AcOptions::default(),
        &within(bounds),
    ) {
        Err(PowerflowError::InvalidSlack { reason }) => reason,
        other => panic!("expected InvalidSlack, got {other:?}"),
    };
    assert_eq!(
        refused(vec![ANY; 3]),
        "the voltage bounds need one pair per bus"
    );
    for bad in [(1.1, 0.9), (f64::NAN, 1.1), (0.9, f64::NAN)] {
        assert_eq!(
            refused(vec![ANY, ANY, bad, ANY]),
            "a voltage bound isn't a number, or a lower one is above its upper"
        );
    }
}

/// GO Challenge 1's PV/PQ conditions (equations 94 and 95, as the evaluator measures them) at
/// every generator in service at a bus holding its voltage in `case`: below its set point, the
/// generator is at its upper reactive limit; above it, at its lower one.
fn assert_complementary(case: &Case, solution: &AcSolution) {
    let index = case.bus_indices();
    for (row, generator) in case.generator.iter().enumerate() {
        let bus = index[&generator.bus_label];
        if !generator.status || case.bus[bus].bus_type == BusType::PQ {
            continue;
        }
        let (v, q) = (solution.vm_pu[bus], solution.qg_mvar[row]);
        let under = f64::min(
            f64::max(0.0, generator.qmax_mvar - q),
            f64::max(0.0, generator.vg_pu - v),
        );
        let over = f64::min(
            f64::max(0.0, q - generator.qmin_mvar),
            f64::max(0.0, v - generator.vg_pu),
        );
        assert!(
            under <= 1e-6 && over <= 1e-6,
            "generator row {row}: v {v} against {}, q {q} in [{}, {}]",
            generator.vg_pu,
            generator.qmin_mvar,
            generator.qmax_mvar
        );
    }
}

/// `network()` with bus 3 a PV bus absorbing reactive power at a low set point (0.98), just
/// past its lower limit, beside bus 2's generator, just past its upper one. Holding bus 3 at
/// its limit leaves bus 2 needing less, so bus 2's limit no longer binds.
fn switch_back_network() -> Case {
    let mut case = network();
    case.generator[0].qmax_mvar = 300.0;
    case.generator[0].qmin_mvar = -300.0;
    case.bus[2].bus_type = BusType::PV;
    let mut absorber = case.generator[1].clone();
    absorber.bus_label = 3;
    absorber.pg_mw = 20.0;
    absorber.vg_pu = 0.98;
    absorber.qmax_mvar = 300.0;
    absorber.qmin_mvar = -300.0;
    case.generator.push(absorber);
    case.generator[1].vg_pu = 1.03;
    case.generator[1].qmax_mvar = 300.0;
    case.generator[1].qmin_mvar = -300.0;
    let free = ac_power_flow(&case).unwrap();
    case.generator[1].qmax_mvar = free.qg_mvar[1] - 1.0;
    case.generator[2].qmin_mvar = free.qg_mvar[2] + 20.0;
    case
}

#[test]
fn two_way_limits_let_a_bus_hold_its_voltage_again() {
    let case = switch_back_network();
    let model = AcModel::new(&case).unwrap();
    // MATPOWER's way holds both, and bus 2 ends above its set point at its upper limit
    let matpower = model
        .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
        .unwrap();
    assert_eq!(matpower.limited_generators, [1, 2]);
    assert!(matpower.vm_pu[1] > 1.03 + 1e-4, "{}", matpower.vm_pu[1]);
    // Both ways, bus 2 is let go and holds its set point within its limits
    let solution = model
        .solve(&case, &with_limits(ReactiveLimits::TwoWay))
        .unwrap();
    assert_physical(&case, &solution);
    assert_complementary(&case, &solution);
    assert_eq!(solution.limited_generators, [2]);
    assert_eq!(solution.qg_mvar[2], case.generator[2].qmin_mvar);
    assert!((solution.vm_pu[1] - 1.03).abs() < 1e-12);
    assert!(solution.qg_mvar[1] < case.generator[1].qmax_mvar - 1.0);
    assert_eq!(solution.delta_mw, None);
}

#[test]
fn two_way_limits_hold_a_generator_as_matpower_does_when_none_goes_back() {
    let mut case = limits_network(1.06);
    let unlimited = ac_power_flow(&case).unwrap();
    case.generator[1].qmax_mvar = unlimited.qg_mvar[1] - 5.0;
    let model = AcModel::new(&case).unwrap();
    let matpower = model
        .solve(&case, &with_limits(ReactiveLimits::AllAtOnce))
        .unwrap();
    let solution = model
        .solve(&case, &with_limits(ReactiveLimits::TwoWay))
        .unwrap();
    assert_physical(&case, &solution);
    assert_complementary(&case, &solution);
    assert_eq!(solution.limited_generators, matpower.limited_generators);
    assert_same_solution(&matpower, &solution, "limits_network");
}

#[test]
fn two_way_limits_can_hold_the_reference_bus_which_keeps_the_angles() {
    let mut case = network();
    let unlimited = ac_power_flow(&case).unwrap();
    case.generator[0].qmax_mvar = unlimited.qg_mvar[0] - 5.0;
    let solution = AcModel::new(&case)
        .unwrap()
        .solve(&case, &with_limits(ReactiveLimits::TwoWay))
        .unwrap();
    assert_physical(&case, &solution);
    assert_complementary(&case, &solution);
    assert_eq!(solution.limited_generators, [0]);
    assert_eq!(solution.qg_mvar[0], case.generator[0].qmax_mvar);
    // Its voltage falls, but it still fixes the angle, and its generator takes up the slack
    assert!(solution.vm_pu[0] < case.generator[0].vg_pu - 1e-6);
    assert_eq!(solution.va_deg[0], case.bus[0].va_deg);
    assert_eq!(solution.pg_mw[1], case.generator[1].pg_mw);
}

#[test]
fn two_way_limits_settle_with_a_distributed_slack_s_real_power_limits() {
    // The second generator held at its real limit, and then the reference's generator past
    //   its reactive one: the reference bus is let go while Δ still balances
    let mut case = network();
    case.generator[1].pmax_mw = 60.0;
    case.generator[1].qmax_mvar = 300.0;
    case.generator[1].qmin_mvar = -300.0;
    let slack = limited(vec![1.0, 3.0]);
    let free = ac_power_flow_distributed(&case, &AcOptions::default(), &slack).unwrap();
    case.generator[0].qmax_mvar = free.qg_mvar[0] - 5.0;
    let solution =
        ac_power_flow_distributed(&case, &with_limits(ReactiveLimits::TwoWay), &slack).unwrap();
    assert_projected(&case, &slack, &solution);
    assert_complementary(&case, &solution);
    assert_eq!(solution.real_limited_generators, [1]);
    assert_eq!(solution.limited_generators, [0]);
    assert!(solution.delta_mw.is_some());
}

#[test]
fn two_way_limits_refuse_what_they_cannot_use() {
    let case = switch_back_network();
    let mut options = AcOptions::for_method(AcMethod::FastDecoupledXb);
    options.reactive_limits = ReactiveLimits::TwoWay;
    assert!(matches!(
        ac_power_flow_with_options(&case, &options),
        Err(PowerflowError::InvalidSlack { .. })
    ));
    let mut inverted = case.clone();
    inverted.generator[2].qmin_mvar = inverted.generator[2].qmax_mvar + 1.0;
    assert_eq!(
        ac_power_flow_with_options(&inverted, &with_limits(ReactiveLimits::TwoWay)).err(),
        Some(PowerflowError::InvertedReactiveLimits { row: 3 })
    );
}
