//! Each contingency's response by a power flow (`scopf::response`, goal 3's phase S4 in
//! `docs/ScopfChecklist.md`), on the evaluator's hand-built network (`common::go_network`), and
//! on GO Network 01's first scenario when the data is fetched.

mod common;

use std::path::Path;

use common::go_network::{
    network, network_from, GEN_3_1_OUT, LINE_1_2, NO_EVENT, RAW, TRANSFORMER_OUT,
};
use ybus_powerflow::ac::ac_power_flow;
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::ac::ac_opf;
use ybus_powerflow::opf::batch::OpfOutage;
use ybus_powerflow::scopf::evaluation::{Evaluator, HARD_TOLERANCE};
use ybus_powerflow::scopf::response::{respond, respond_all, Fallback, Response, ResponseSource};
use ybus_powerflow::scopf::{ContingencySolution, OperatingPoint, ScopfSolution};
use ybus_powerflow::PowerflowError;

/// The network with generator (3, '2') in service, so it alone takes part in the outage of
/// (3, '1'), with α = 5, [10, 100] MW, and its reactive range narrowed to [−3, 30] MVAr
fn with_a_second_generator_at_bus_3(test: &str) -> GoInstance {
    network_from(test, &with_a_second_generator_raw())
}

/// Its `case.raw`
fn with_a_second_generator_raw() -> String {
    let line = "3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,0,";
    assert_eq!(RAW.matches(line).count(), 1);
    RAW.replace(
        line,
        "3,'2',0.0,0.0,30.0,-3.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,",
    )
}

/// A base case of `instance` solved by a power flow, generators (2, '1'), (3, '1') and
/// (3, '2') scheduled at 60, 30 and 10 MW and (1, '1') taking up the rest, which is 0: the
/// network is lossless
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

/// The carried-over response to contingency `c`
fn carried_over(instance: &GoInstance, c: usize, base: &OperatingPoint) -> ContingencySolution {
    ScopfSolution::carry_over(instance, base.clone()).contingencies[c].clone()
}

#[test]
fn a_generator_outage_is_taken_up_by_its_area_s_participants() {
    let instance = with_a_second_generator_at_bus_3("taken_up");
    let base = solved_base(&instance);
    let evaluator = Evaluator::new(&instance).unwrap();
    let Response {
        solution,
        source,
        evaluation,
        ..
    } = respond(&evaluator, GEN_3_1_OUT, &base).unwrap();
    assert!(
        matches!(source, ResponseSource::PowerFlow { .. }),
        "{source:?}"
    );
    // The 30 MW lost, over (3, '2')'s factor, 5; lossless, so exactly
    assert!(
        (solution.delta_mw - 6.0).abs() < 1e-6,
        "{}",
        solution.delta_mw
    );
    let recomputed = evaluator
        .contingency_real_power(GEN_3_1_OUT, &base.pg_mw, solution.delta_mw)
        .unwrap();
    for (k, (&ours, &theirs)) in solution.point.pg_mw.iter().zip(&recomputed).enumerate() {
        assert!(
            (ours - theirs).abs() < 1e-9,
            "generator {k}: {ours} against {theirs}"
        );
    }
    assert_eq!(solution.point.pg_mw[1], base.pg_mw[1]);
    // (3, '2') absorbs (3, '1')'s share, past its lower limit: held there, bus 3's voltage
    // rises above the base case's, as (95) allows
    assert_eq!(solution.point.qg_mvar[3], -3.0);
    assert!(solution.point.vm_pu[2] > base.vm_pu[2] + 1e-6);
    assert_eq!(solution.point.vm_pu[1], base.vm_pu[1]);
    assert_eq!(solution.point.bs_mvar, base.bs_mvar);
    assert!(!evaluation.infeasible);
    let violations = &evaluation.violations;
    assert!(violations.pvpq_under.value <= 1e-9 && violations.pvpq_over.value <= 1e-9);
    assert!(violations.p_balance.value < 1e-8 && violations.q_balance.value < 1e-8);
    assert_eq!(
        evaluator
            .evaluate_contingency(GEN_3_1_OUT, &base, &solution)
            .unwrap(),
        evaluation
    );
    let carried = evaluator
        .evaluate_contingency(
            GEN_3_1_OUT,
            &base,
            &carried_over(&instance, GEN_3_1_OUT, &base),
        )
        .unwrap();
    assert!(
        evaluation.penalty < 1e-6 && carried.penalty > 1e4,
        "{carried:?}"
    );
}

#[test]
fn a_contingency_the_power_flow_cannot_answer_carries_the_base_case_over() {
    let instance = with_a_second_generator_at_bus_3("carried");
    let base = solved_base(&instance);
    let evaluator = Evaluator::new(&instance).unwrap();
    let source = |c| {
        let response = respond(&evaluator, c, &base).unwrap();
        assert_eq!(response.solution, carried_over(&instance, c, &base));
        assert_eq!(
            response.evaluation,
            evaluator
                .evaluate_contingency(c, &base, &response.solution)
                .unwrap()
        );
        response.source
    };
    // Each branch outage leaves a part of the network with no reference
    for c in [LINE_1_2, TRANSFORMER_OUT] {
        assert!(matches!(
            source(c),
            ResponseSource::CarriedOver(Fallback::Failed(
                PowerflowError::IslandWithoutReference { .. }
            ))
        ));
    }
    assert_eq!(
        source(NO_EVENT),
        ResponseSource::CarriedOver(Fallback::NoParticipatingGenerators)
    );
    // Without (3, '2'), the outage of (3, '1') leaves area 2 no generator to take it up
    let instance = network("carried");
    let evaluator = Evaluator::new(&instance).unwrap();
    let response = respond(&evaluator, GEN_3_1_OUT, &base).unwrap();
    assert_eq!(
        response.source,
        ResponseSource::CarriedOver(Fallback::NoParticipatingGenerators)
    );
}

#[test]
fn participants_all_at_their_limits_leave_the_rest_spread_over_the_buses() {
    // (3, '2') alone takes part in the outage of (3, '1'), and can add 15 of the 30 MW lost
    let raw = with_a_second_generator_raw();
    let unit = "1.0,1,100.0,100.0,10.0,1,";
    assert_eq!(raw.matches(unit).count(), 1);
    let instance = network_from("at_limits", &raw.replace(unit, "1.0,1,100.0,25.0,10.0,1,"));
    let base = solved_base(&instance);
    let evaluator = Evaluator::new(&instance).unwrap();
    let response = respond(&evaluator, GEN_3_1_OUT, &base).unwrap();
    let ResponseSource::PowerFlow { imbalance_mw, .. } = response.source else {
        panic!("{:?}", response.source);
    };
    // Lossless, so exactly
    assert!((imbalance_mw - 15.0).abs() < 1e-5, "{imbalance_mw}");
    assert_eq!(response.solution.point.pg_mw[3], 25.0);
    // The evaluator recomputes the same outputs from Δ
    let recomputed = evaluator
        .contingency_real_power(GEN_3_1_OUT, &base.pg_mw, response.solution.delta_mw)
        .unwrap();
    assert_eq!(recomputed[3], 25.0);
    // 3.75 MW at each of the 4 buses: 2 at 1000 $/MWh and 1.75 at 5000, weighted by 1/2 over 4
    //   contingencies
    let violations = &response.evaluation.violations;
    assert!((violations.p_balance.value - 0.0375).abs() < 1e-7);
    assert!(violations.q_balance.value < 1e-8);
    let penalty = 4.0 * (2.0 * 1000.0 + 1.75 * 5000.0) * 0.5 / 4.0;
    assert!(
        (response.evaluation.penalty - penalty).abs() < 0.1,
        "{} against {penalty}",
        response.evaluation.penalty
    );
    let carried = carried_over(&instance, GEN_3_1_OUT, &base);
    let carried = evaluator
        .evaluate_contingency(GEN_3_1_OUT, &base, &carried)
        .unwrap();
    assert!(carried.penalty > 2.0 * penalty);
}

#[test]
fn an_outage_that_cuts_off_an_empty_bus_is_answered_without_it() {
    // Line 3–4 out with generator (3, '1'), whose 30 MW (3, '2') takes up: bus 4 is left alone
    let outage = OpfOutage::new(vec![1], vec![2]);
    let respond_to_it = |test: &str, raw: &str| {
        let mut instance = network_from(test, raw);
        instance.outages[GEN_3_1_OUT] = outage.clone();
        let base = solved_base(&instance);
        let evaluator = Evaluator::new(&instance).unwrap();
        let response = respond(&evaluator, GEN_3_1_OUT, &base).unwrap();
        (base, response)
    };
    let fixed = "4,'1',1,0.0,5.0\n";
    let switched = "4,1,0,1,1.05,";
    let raw = with_a_second_generator_raw();
    assert!(raw.contains(fixed) && raw.contains(switched));
    // Its fixed shunt gone and its switched one out of service, nothing is at it
    let no_fixed = raw.replace(fixed, "");
    let no_switched = raw.replace(switched, "4,1,0,0,1.05,");
    let empty = no_fixed.replace(switched, "4,1,0,0,1.05,");
    let (base, response) = respond_to_it("empty", &empty);
    assert!(
        matches!(response.source, ResponseSource::PowerFlow { .. }),
        "{:?}",
        response.source
    );
    assert_eq!(response.solution.point.vm_pu[3], base.vm_pu[3]);
    assert!((response.solution.point.pg_mw[3] - 40.0).abs() < 1e-6);
    assert!(!response.evaluation.infeasible);
    assert!(response.evaluation.penalty < 1e-4);
    // With either shunt still there, or a load, it isn't empty
    let load = "2,'1',1,1,1,100.0,20.0,";
    assert!(empty.contains(load));
    let loaded = empty.replace(
        load,
        &format!("4,'1',1,1,1,0.0,1.0,0.0,0.0,0.0,0.0,1,1,0\n{load}"),
    );
    for (test, raw) in [
        ("fixed", &no_switched),
        ("switched", &no_fixed),
        ("loaded", &loaded),
    ] {
        let (_, response) = respond_to_it(test, raw);
        assert!(
            matches!(
                response.source,
                ResponseSource::CarriedOver(Fallback::Failed(
                    PowerflowError::IslandWithoutReference { bus_label: 4 }
                ))
            ),
            "{test}: {:?}",
            response.source
        );
    }
}

#[test]
fn an_outage_that_moves_the_reference_bus_is_answered() {
    // Generator (1, '1'), the reference bus's only one, with 20 MW that (2, '1') takes up
    let mut instance = with_a_second_generator_at_bus_3("reference");
    instance.outages[GEN_3_1_OUT] = OpfOutage::new(vec![], vec![0]);
    let mut base = solved_base(&instance);
    let mut case = instance.case.clone();
    for (k, pg) in [(1, 40.0), (2, 30.0), (3, 10.0)] {
        case.generator[k].pg_mw = pg;
    }
    let solution = ac_power_flow(&case).unwrap();
    (base.vm_pu, base.va_deg) = (solution.vm_pu, solution.va_deg);
    (base.pg_mw, base.qg_mvar) = (solution.pg_mw, solution.qg_mvar);
    assert!((base.pg_mw[0] - 20.0).abs() < 1e-6);
    let evaluator = Evaluator::new(&instance).unwrap();
    let response = respond(&evaluator, GEN_3_1_OUT, &base).unwrap();
    assert!(
        matches!(response.source, ResponseSource::PowerFlow { .. }),
        "{:?}",
        response.source
    );
    assert!((response.solution.point.pg_mw[1] - 60.0).abs() < 1e-6);
    let violations = &response.evaluation.violations;
    assert!(violations.p_balance.value < 1e-8 && violations.q_balance.value < 1e-8);
}

#[test]
fn responding_to_every_contingency_responds_to_each() {
    let instance = with_a_second_generator_at_bus_3("every");
    let base = solved_base(&instance);
    let evaluator = Evaluator::new(&instance).unwrap();
    let all = respond_all(&evaluator, base.clone()).unwrap();
    assert_eq!(all.solution.base, base);
    assert_eq!(all.solution.contingencies.len(), 4);
    for c in 0..4 {
        let one = respond(&evaluator, c, &base).unwrap();
        assert_eq!(all.solution.contingencies[c], one.solution);
        assert_eq!(all.sources[c], one.source);
        assert_eq!(all.evaluations[c], one.evaluation);
    }
    #[cfg(feature = "rayon")]
    assert_eq!(
        ybus_powerflow::scopf::response::par_respond_all(&evaluator, base.clone()).unwrap(),
        all
    );
    let evaluation = evaluator.evaluate(&all.solution).unwrap();
    assert!(!evaluation.infeasible);
    let carried = evaluator
        .evaluate(&ScopfSolution::carry_over(&instance, base.clone()))
        .unwrap();
    assert!(evaluation.objective < carried.objective);
}

#[test]
fn responding_refuses_what_does_not_fit() {
    let instance = network("refuses");
    let evaluator = Evaluator::new(&instance).unwrap();
    let base = OperatingPoint::new(4, 4);
    assert_eq!(
        respond(&evaluator, 4, &base).err(),
        Some(PowerflowError::RowOutOfRange {
            table: "contingency",
            row: 4,
            len: 4
        })
    );
    let short = OperatingPoint::new(4, 3);
    assert!(matches!(
        respond(&evaluator, 0, &short),
        Err(PowerflowError::SolutionMismatch { .. })
    ));
    assert!(matches!(
        respond_all(&evaluator, short),
        Err(PowerflowError::SolutionMismatch { .. })
    ));
}

/// An offline scenario of GO bundle `bundle`, by its network's folder, if fetched
fn scenario(bundle: usize, network: &str, scenario: &str) -> Option<GoInstance> {
    let dir = common::go_c1_dir()?;
    let path = Path::new(&format!("Challenge_1_Original_Dataset_{bundle}_Scenarios"))
        .join(format!("Original_Dataset_Offline_Edition_{bundle}"))
        .join(network)
        .join(scenario);
    Some(GoInstance::from_scenario_dir(dir.join(path)).unwrap())
}

/// The AC OPF's base case, and its response to the contingency labelled `label`
fn response_to(instance: &GoInstance, label: &str) -> (OperatingPoint, usize, Response) {
    let c = (instance.contingencies.contingencies.iter())
        .position(|contingency| contingency.label == label)
        .unwrap();
    let base = OperatingPoint::from_ac_opf(instance, &ac_opf(&instance.case).unwrap()).unwrap();
    let response = respond(&Evaluator::new(instance).unwrap(), c, &base).unwrap();
    (base, c, response)
}

#[test]
fn network_07_s_participants_at_their_limits_leave_an_imbalance() {
    let Some(instance) = scenario(1, "Network_07O-10", "scenario_1") else {
        return;
    };
    let (base, c, response) = response_to(&instance, "LINE-570-571-1");
    let ResponseSource::PowerFlow { imbalance_mw, .. } = response.source else {
        panic!("{:?}", response.source);
    };
    // The change in losses alone, against the outaged line's whole flow carried over
    assert!(imbalance_mw > 0.0 && imbalance_mw < 1.0, "{imbalance_mw}");
    assert!(!response.evaluation.infeasible);
    let carried = Evaluator::new(&instance)
        .unwrap()
        .evaluate_contingency(c, &base, &carried_over(&instance, c, &base))
        .unwrap();
    assert!(
        response.evaluation.penalty < 0.01 * carried.penalty,
        "{} against {}",
        response.evaluation.penalty,
        carried.penalty
    );
}

#[test]
fn network_01_s_transformer_to_an_empty_bus_is_answered() {
    let Some(instance) = scenario(2, "Network_01O-020", "scenario_9") else {
        return;
    };
    let (_, _, response) = response_to(&instance, "T_000236WARD1-000235WARD0C1");
    assert!(
        matches!(response.source, ResponseSource::PowerFlow { .. }),
        "{:?}",
        response.source
    );
}

#[test]
fn network_01_s_responses_are_feasible_and_beat_carrying_the_base_case_over() {
    let Some(instance) = scenario(1, "Network_01O-10", "scenario_1") else {
        return;
    };
    let base = OperatingPoint::from_ac_opf(&instance, &ac_opf(&instance.case).unwrap()).unwrap();
    let evaluator = Evaluator::new(&instance).unwrap();
    let all = respond_all(&evaluator, base.clone()).unwrap();
    let mut power_flows = 0;
    for (c, (source, response)) in all
        .sources
        .iter()
        .zip(&all.solution.contingencies)
        .enumerate()
    {
        if !matches!(source, ResponseSource::PowerFlow { .. }) {
            continue;
        }
        power_flows += 1;
        // The outputs the evaluator recomputes from Δ_k (86), and (93 to 95)
        let recomputed = evaluator
            .contingency_real_power(c, &base.pg_mw, response.delta_mw)
            .unwrap();
        for (k, (&ours, &theirs)) in response.point.pg_mw.iter().zip(&recomputed).enumerate() {
            assert!(
                (ours - theirs).abs() <= 1e-9 * theirs.abs().max(1.0),
                "contingency {c}, generator {k}: {ours} against {theirs}"
            );
        }
        let violations = &all.evaluations[c].violations;
        assert!(
            violations.pvpq_under.value <= 1e-6 && violations.pvpq_over.value <= 1e-6,
            "contingency {c}: {violations:?}"
        );
        assert!(violations.max_hard() <= HARD_TOLERANCE);
    }
    // Measured: 305 of the 377 by the power flow, the others breaking a voltage bound (69)
    //   or not converging (3)
    assert!(power_flows > 250, "{power_flows}");
    let evaluation = evaluator.evaluate(&all.solution).unwrap();
    let carried = evaluator
        .evaluate(&ScopfSolution::carry_over(&instance, base))
        .unwrap();
    assert!(!evaluation.infeasible);
    // Measured: 10.2 million against 34.1 million
    assert!(
        evaluation.objective < 0.5 * carried.objective,
        "{} against {}",
        evaluation.objective,
        carried.objective
    );
}
