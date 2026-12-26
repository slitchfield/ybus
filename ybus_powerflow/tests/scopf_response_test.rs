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
use ybus_powerflow::scopf::evaluation::{Evaluator, HARD_TOLERANCE};
use ybus_powerflow::scopf::response::{respond, respond_all, Fallback, Response, ResponseSource};
use ybus_powerflow::scopf::{ContingencySolution, OperatingPoint, ScopfSolution};
use ybus_powerflow::PowerflowError;

/// The network with generator (3, '2') in service, so it alone takes part in the outage of
/// (3, '1'), with α = 5, [10, 100] MW, and its reactive range narrowed to [−3, 30] MVAr
fn with_a_second_generator_at_bus_3(test: &str) -> GoInstance {
    let line = "3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,0,";
    assert_eq!(RAW.matches(line).count(), 1);
    let raw = RAW.replace(
        line,
        "3,'2',0.0,0.0,30.0,-3.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,",
    );
    network_from(test, &raw)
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

/// GO Network 01's first offline scenario, if fetched
fn network_01() -> Option<GoInstance> {
    let dir = common::go_c1_dir()?;
    let scenario = Path::new("Challenge_1_Original_Dataset_1_Scenarios")
        .join("Original_Dataset_Offline_Edition_1")
        .join("Network_01O-10")
        .join("scenario_1");
    Some(GoInstance::from_scenario_dir(dir.join(scenario)).unwrap())
}

#[test]
fn network_01_s_responses_are_feasible_and_beat_carrying_the_base_case_over() {
    let Some(instance) = network_01() else {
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
