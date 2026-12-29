//! The base case's voltages tightened by what the contingencies' responses show
//! (`scopf::voltage`, goal 3's phase S6 in `docs/ScopfChecklist.md`), on the evaluator's
//! hand-built network and on GO Network 01's first scenario when the data is fetched.

mod common;

use std::path::Path;

use common::go_network::{network_from, GEN_3_1_OUT, RAW};
use ybus_powerflow::ac::ac_power_flow;
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::ac::{ac_opf_with_options, AcOpfOptions};
use ybus_powerflow::scopf::evaluation::Evaluator;
use ybus_powerflow::scopf::response::{
    respond, respond_all, Fallback, Response, ResponseSource, Responses, VoltageExcess,
};
use ybus_powerflow::scopf::voltage::VoltageTargets;
use ybus_powerflow::scopf::OperatingPoint;

/// The hand-built network with generator (3, '2') in service and held to `qmin` to 30 MVAr, so
/// the outage of (3, '1') moves bus 3's voltage, with emergency bounds `emergency` at bus 3
fn instance(test: &str, qmin: &str, qmax: &str, emergency: (f64, f64)) -> GoInstance {
    let unit = "3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,0,";
    let bus = "3,'',230.0,2,2,1,1,1.0,0.0,1.1,0.9,1.2,0.8";
    assert_eq!(
        (RAW.matches(unit).count(), RAW.matches(bus).count()),
        (1, 1)
    );
    let (elo, ehi) = emergency;
    let raw = RAW
        .replace(
            unit,
            &format!("3,'2',0.0,0.0,{qmax},{qmin},1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,"),
        )
        .replace(
            bus,
            &format!("3,'',230.0,2,2,1,1,1.0,0.0,1.1,0.9,{ehi},{elo}"),
        );
    let mut instance = network_from(test, &raw);
    // Bus 1 holds 1.0 p.u., past its bound here by less than the tolerance: never listed
    instance.raw.buses[0].evhi_pu = 1.0 - 5e-5;
    instance
}

/// Its base case by a power flow, as `scopf_response_test.rs` has it
fn solved_base(instance: &GoInstance) -> OperatingPoint {
    let mut case = instance.case.clone();
    for (k, pg) in [(1, 60.0), (2, 30.0), (3, 10.0)] {
        case.generator[k].pg_mw = pg;
    }
    let solution = ac_power_flow(&case).unwrap();
    let mut base = OperatingPoint::new(4, 4);
    base.vm_pu = solution.vm_pu;
    base.va_deg = solution.va_deg;
    base.pg_mw = solution.pg_mw;
    base.qg_mvar = solution.qg_mvar;
    base
}

fn excesses(source: &ResponseSource) -> &[VoltageExcess] {
    match source {
        ResponseSource::PowerFlow { voltage_excess, .. }
        | ResponseSource::CarriedOver(Fallback::Infeasible { voltage_excess, .. }) => {
            voltage_excess
        }
        _ => &[],
    }
}

/// Bus 3's voltage in the response to the outage of (3, '1') with the reactive range
/// [`qmin`, `qmax`], then the response with an emergency bound `past` p.u. short of that
/// voltage (above it for a voltage that falls), and its base case
fn short_of(test: &str, qmin: &str, qmax: &str, past: f64) -> (f64, Response, OperatingPoint) {
    let wide = instance(&format!("{test}_wide"), qmin, qmax, (0.5, 1.5));
    let base = solved_base(&wide);
    let free = respond(&Evaluator::new(&wide).unwrap(), GEN_3_1_OUT, &base).unwrap();
    assert!(matches!(free.source, ResponseSource::PowerFlow { .. }));
    let vm = free.solution.point.vm_pu[2];
    let bounds = if vm > base.vm_pu[2] {
        (0.1, vm - past)
    } else {
        (vm + past, 2.5)
    };
    let narrow = instance(&format!("{test}_narrow"), qmin, qmax, bounds);
    let response = respond(&Evaluator::new(&narrow).unwrap(), GEN_3_1_OUT, &base).unwrap();
    (vm, response, base)
}

#[test]
fn a_voltage_past_its_bound_is_held_there_and_the_excess_listed() {
    // Held at −3 MVAr, bus 3's voltage rises; held at 0.5, it falls
    for (test, qmin, qmax, sign) in [
        ("rises", "-3.0", "30.0", 1.0),
        ("falls", "-30.0", "-9.0", -1.0),
    ] {
        let (vm, response, base) = short_of(test, qmin, qmax, 5e-4);
        assert!((vm - base.vm_pu[2]) * sign > 1e-3, "{vm}");
        let listed = excesses(&response.source);
        assert_eq!(listed.len(), 1, "{:?}", response.source);
        assert_eq!(listed[0].bus, 2);
        assert!((listed[0].excess_pu - sign * 5e-4).abs() < 1e-9);
        // The response stands, held at the bound for a small price
        let ResponseSource::PowerFlow {
            iterations: held_iterations,
            voltage_held: 1,
            ..
        } = response.source
        else {
            panic!("{:?}", response.source);
        };
        let held = response.solution.point.vm_pu[2];
        assert!((held - (vm - sign * 5e-4)).abs() < 1e-9, "{held}");
        assert!(!response.evaluation.infeasible);
        let short = response.evaluation.violations.q_balance;
        assert_eq!(short.row, Some(2));
        assert!((1e-4..0.05).contains(&short.value), "{short:?}");
        // With the bound past the generator's set point too, the rise settles, held 0.3 p.u. down,
        //   the only feasible answer at any price. The fall doesn't, its generator's voltage
        //   control and the bound switching each other off, so the base case is carried over
        let (vm, response, base) = short_of(&format!("{test}_far"), qmin, qmax, 0.3);
        assert!((excesses(&response.source)[0].excess_pu - sign * 0.3).abs() < 1e-9);
        let point = &response.solution.point;
        if sign > 0.0 {
            assert!((point.vm_pu[2] - (vm - 0.3)).abs() < 1e-9);
            assert!(!response.evaluation.infeasible);
        } else {
            assert!(matches!(
                response.source,
                ResponseSource::CarriedOver(Fallback::Infeasible { .. })
            ));
            assert_eq!(point.vm_pu, base.vm_pu);
        }
        // Within the tolerance, the response stands
        let (_, response, _) = short_of(&format!("{test}_little"), qmin, qmax, 5e-5);
        assert!(matches!(
            response.source,
            ResponseSource::PowerFlow {
                voltage_held: 0,
                ..
            }
        ));
        assert!(excesses(&response.source).is_empty());
        // The one held is solved both ways, the second starting from the base case again, so it
        //   takes over twice the iterations of the one that stands
        let ResponseSource::PowerFlow { iterations, .. } = response.source else {
            unreachable!("matched above");
        };
        assert!(
            held_iterations > 2 * iterations,
            "{held_iterations} {iterations}"
        );
    }
}

/// The AC OPF within `targets`, every contingency's response to it, and how many had voltages
/// past their bounds
fn round(instance: &GoInstance, targets: &VoltageTargets) -> (f64, Responses, usize) {
    let mut case = instance.case.clone();
    targets.set_bounds(&mut case).unwrap();
    let mut options = AcOpfOptions::default();
    options.constraints = targets.constraints();
    let solution = ac_opf_with_options(&case, &options).unwrap();
    assert!(solution.converged());
    for (bus, (&vm, case_bus)) in solution.vm_pu.iter().zip(&case.bus).enumerate() {
        assert!(
            vm < case_bus.vmax_pu + 1e-6 && vm > case_bus.vmin_pu - 1e-6,
            "{bus}"
        );
    }
    let evaluator = Evaluator::new(instance).unwrap();
    let base = OperatingPoint::from_ac_opf(instance, &solution).unwrap();
    let responses = respond_all(&evaluator, base).unwrap();
    let evaluation = evaluator.evaluate(&responses.solution).unwrap();
    assert!(!evaluation.infeasible);
    let fallbacks = (responses.sources.iter())
        .filter(|source| !excesses(source).is_empty())
        .count();
    (evaluation.objective, responses, fallbacks)
}

#[test]
fn tightening_network_01_leaves_fewer_voltages_to_hold_and_a_lower_objective() {
    let Some(dir) = common::go_c1_dir() else {
        return;
    };
    let path = Path::new("Challenge_1_Original_Dataset_1_Scenarios")
        .join("Original_Dataset_Offline_Edition_1/Network_01O-10/scenario_1");
    let instance = GoInstance::from_scenario_dir(dir.join(path)).unwrap();
    let mut targets = VoltageTargets::new(&instance.case, 0.005, 1e5).unwrap();
    let mut objectives = vec![];
    let mut fallbacks = vec![];
    for _ in 0..3 {
        let (objective, responses, count) = round(&instance, &targets);
        objectives.push(objective);
        fallbacks.push(count);
        let had = targets.constraints();
        let worst: Vec<VoltageExcess> = (responses.sources.iter())
            .flat_map(|source| excesses(source).to_vec())
            .collect();
        let moved = targets.tighten(&responses).unwrap();
        // Every bus past a bound has a target at least that far inside the base voltage, unless
        //   its other target or its hard bounds are in the way, and rows keep their places
        assert!(worst.is_empty() == (moved == 0), "{moved}");
        let rows = targets.constraints();
        assert!(rows.len() >= had.len());
        for (row, had) in rows.iter().zip(&had) {
            assert_eq!(row.terms, had.terms);
            assert!(row.lower >= had.lower && row.upper <= had.upper);
        }
        for excess in worst {
            assert_ne!(
                targets.target(excess.bus),
                Some((f64::NEG_INFINITY, f64::INFINITY))
            );
        }
    }
    // Measured: 7.23e6, 1.90e5 and 9.28e4 $/h, with 4, 1 and 0 voltage fall-backs
    assert!(objectives[2] < 0.1 * objectives[0], "{objectives:?}");
    assert!(fallbacks[2] < fallbacks[0], "{fallbacks:?}");
}
