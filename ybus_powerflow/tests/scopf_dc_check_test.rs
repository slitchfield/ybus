//! The DC contingency check (goal 3, phase S5, `scopf::dc`): each contingency's post-outage
//! flows, against a DC power flow of its outage, on the evaluator's hand-built network and on
//! GO Network 01.

mod common;

use std::path::Path;

use common::go_network::{self, GEN_3_1_OUT, LINE_1_2, NO_EVENT, RAW, TRANSFORMER_OUT};
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::case::Case;
use ybus_powerflow::dc::{dc_power_flow, DcModel, DcOptions};
use ybus_powerflow::opf::dc::dc_opf;
use ybus_powerflow::scopf::dc::{ContingencyCheck, DcCheck, PostOutage, Unchecked};
use ybus_powerflow::scopf::evaluation::Evaluator;
use ybus_powerflow::PowerflowError;

/// The hand-built network closed into a ring by a line 1–4 (x = 0.2, rated 100 MVA, 120 in a
/// contingency; branch row 2, the transformer moving to row 3), so no outage islands it, and
/// with generator (3, '2') in service ([10, 100] MW, α = 5), so (3, '1')'s outage has a
/// participant
fn ring() -> String {
    let line_3_4 =
        "3,4,'1',0.0,0.2,0.0,100.0,0.0,120.0,0.0,0.0,0.0,0.0,1,1,0.0,1,1.0,0,1.0,0,1.0,0,1.0\n";
    let line_1_4 = line_3_4.replacen("3,4,", "1,4,", 1);
    let gen_3_2_out = "3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,0,";
    let gen_3_2_in = "3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,";
    assert!(RAW.contains(line_3_4) && RAW.contains(gen_3_2_out));
    RAW.replacen(line_3_4, &format!("{line_3_4}{line_1_4}"), 1)
        .replacen(gen_3_2_out, gen_3_2_in, 1)
}

/// The ring's transformer, branch row 3
const RING_TRANSFORMER: usize = 3;

/// The ring with its transformer shifting the phase by 10°
fn shifted_ring() -> String {
    let winding = "1.0,230.0,0.0,50.0,0.0,60.0,";
    let raw = ring();
    assert!(raw.contains(winding));
    raw.replacen(winding, "1.0,230.0,10.0,50.0,0.0,60.0,", 1)
}

/// A balanced DC point of `instance` with the generators at `pg_mw`, the reference bus's
/// first taking up the difference: the angles and outputs, and the case at those outputs
fn dc_point(instance: &GoInstance, pg_mw: &[f64]) -> (Vec<f64>, Vec<f64>, Case) {
    let mut case = instance.case.clone();
    for (generator, &pg) in case.generator.iter_mut().zip(pg_mw) {
        generator.pg_mw = pg;
    }
    let solution = dc_power_flow(&case).unwrap();
    for (generator, &pg) in case.generator.iter_mut().zip(&solution.pg_mw) {
        generator.pg_mw = pg;
    }
    (solution.va_deg, solution.pg_mw, case)
}

/// Contingency `c`'s flows by a DC power flow of its outage from `case`, the base point's
/// case, with the evaluator's response at `delta_mw`: the outaged branch out of service, or
/// the outputs as (86) sets them, the lost generators' 0
fn reference(evaluator: &Evaluator, case: &Case, c: usize, delta_mw: f64) -> Vec<f64> {
    let outage = &evaluator.instance().outages[c];
    if let Some(&k) = outage.branches.first() {
        let model = DcModel::new(case).unwrap();
        let study = model.study(&DcOptions::default()).unwrap();
        return study.solve_outage(case, &[k]).unwrap().pf_mw;
    }
    let base: Vec<f64> = case.generator.iter().map(|g| g.pg_mw).collect();
    let responded = evaluator
        .contingency_real_power(c, &base, delta_mw)
        .unwrap();
    let mut after = case.clone();
    for (generator, pg) in after.generator.iter_mut().zip(responded) {
        generator.pg_mw = pg;
    }
    dc_power_flow(&after).unwrap().pf_mw
}

/// The largest difference between each checked contingency's flows and its reference's (MW),
/// and how many were checked
fn worst_difference(
    instance: &GoInstance,
    check: &DcCheck,
    va_deg: &[f64],
    pg_mw: &[f64],
    case: &Case,
) -> (f64, usize) {
    let evaluator = Evaluator::new(instance).unwrap();
    let (mut worst, mut checked) = (0.0_f64, 0);
    for c in 0..instance.outages.len() {
        let PostOutage::Flows(flows) = check.post_outage(c, va_deg, pg_mw).unwrap() else {
            continue;
        };
        checked += 1;
        let expected = reference(&evaluator, case, c, flows.delta_mw);
        for (k, (found, expected)) in flows.pf_mw().iter().zip(&expected).enumerate() {
            let difference = (found - expected).abs();
            assert!(
                difference < 1e-6,
                "contingency {c}, branch {k}: {found} {expected}"
            );
            worst = worst.max(difference);
        }
    }
    (worst, checked)
}

#[test]
fn every_contingency_s_flows_are_a_dc_power_flow_of_its_outage() {
    let instance = go_network::network_from("ring_flows", &ring());
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    // Generator (1, '1') takes up the load less the others' 50 + 30 + 10 MW
    let (va_deg, pg_mw, case) = dc_point(&instance, &[0.0, 50.0, 30.0, 10.0]);
    assert!((pg_mw[0] - 10.0).abs() < 1e-9);
    let (worst, checked) = worst_difference(&instance, &check, &va_deg, &pg_mw, &case);
    assert_eq!(checked, 4);
    assert!(worst < 1e-9, "{worst}");
    // (3, '1')'s 30 MW is made up by (3, '2'), at α = 5: Δ = 6
    let PostOutage::Flows(flows) = check.post_outage(GEN_3_1_OUT, &va_deg, &pg_mw).unwrap() else {
        panic!("checked");
    };
    assert!((flows.delta_mw - 6.0).abs() < 1e-12);
    // An outaged branch carries nothing; with no event, the flows are the base's
    for c in [LINE_1_2, RING_TRANSFORMER] {
        let k = if c == LINE_1_2 { 0 } else { RING_TRANSFORMER };
        let contingency = if c == LINE_1_2 {
            LINE_1_2
        } else {
            TRANSFORMER_OUT
        };
        let PostOutage::Flows(flows) = check.post_outage(contingency, &va_deg, &pg_mw).unwrap()
        else {
            panic!("checked");
        };
        assert_eq!(flows.pf_mw()[k], 0.0);
        assert_eq!(flows.delta_mw, 0.0);
    }
    let base = dc_power_flow(&case).unwrap().pf_mw;
    let PostOutage::Flows(none) = check.post_outage(NO_EVENT, &va_deg, &pg_mw).unwrap() else {
        panic!("checked");
    };
    for (found, expected) in none.pf_mw().iter().zip(&base) {
        assert!((found - expected).abs() < 1e-12);
    }

    // With the transformer shifting the phase, whose flow the base flows include
    let instance = go_network::network_from("shifted_ring_flows", &shifted_ring());
    assert_eq!(instance.case.branch[RING_TRANSFORMER].shift_deg, 10.0);
    let check = DcCheck::new(&Evaluator::new(&instance).unwrap()).unwrap();
    let (va_deg, pg_mw, case) = dc_point(&instance, &[0.0, 50.0, 30.0, 10.0]);
    let (worst, checked) = worst_difference(&instance, &check, &va_deg, &pg_mw, &case);
    assert_eq!(checked, 4);
    assert!(worst < 1e-9, "{worst}");
}

#[test]
fn the_worst_branch_is_the_first_of_equals_and_never_the_outaged_one() {
    // Bus 2's generator serving its load: no branch carries anything, so each branch's excess
    //   is minus its contingency rating: 60, 120, 120 and 60 MW in row order
    let instance = go_network::network_from("ring_ties", &ring());
    let check = DcCheck::new(&Evaluator::new(&instance).unwrap()).unwrap();
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 100.0, 0.0, 0.0]);
    assert!(pg_mw[0].abs() < 1e-9);
    let checks = check.check(&va_deg, &pg_mw).unwrap();
    let worst = |c: usize| match &checks[c] {
        ContingencyCheck::Checked(overloads) => overloads.worst.unwrap(),
        other => panic!("{other:?}"),
    };
    // With no event, line 1–2 and the transformer tie, and the first in row order is worst;
    //   with line 1–2 out, the transformer is, the outaged line not counting
    assert_eq!(
        (worst(NO_EVENT).branch, worst(NO_EVENT).excess_mw),
        (0, -60.0)
    );
    assert_eq!(
        (worst(LINE_1_2).branch, worst(LINE_1_2).excess_mw),
        (RING_TRANSFORMER, -60.0)
    );
}

#[test]
fn the_overloads_are_the_flows_past_the_contingency_ratings() {
    let instance = go_network::network_from("ring_overloads", &ring());
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    // Bus 2's 100 MW served from buses 1 and 3, its own generator at 0 (below its minimum,
    //   which the check doesn't need): with line 1–2 out, all of it reaches bus 2 through the
    //   transformer, rated 60 MW in a contingency
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 0.0, 0.0, 10.0]);
    let checks = check.check(&va_deg, &pg_mw).unwrap();
    assert_eq!(checks.len(), 4);
    let ratings: Vec<f64> = instance.case.branch.iter().map(|b| b.rate_c_mva).collect();
    for (c, result) in checks.iter().enumerate() {
        let ContingencyCheck::Checked(overloads) = result else {
            panic!("contingency {c}: {result:?}");
        };
        let PostOutage::Flows(flows) = check.post_outage(c, &va_deg, &pg_mw).unwrap() else {
            panic!("checked");
        };
        // The worst is the largest |flow| − rating over the branches in service but the
        //   outaged one, and the overloads are the positive ones
        let outaged = instance.outages[c].branches.first().copied();
        let excesses: Vec<(usize, f64)> = (0..ratings.len())
            .filter(|&k| Some(k) != outaged)
            .map(|k| (k, flows.pf_mw()[k].abs() - ratings[k]))
            .collect();
        let worst = excesses
            .iter()
            .fold(None, |best: Option<(usize, f64)>, &(k, e)| match best {
                Some((_, b)) if b >= e => best,
                _ => Some((k, e)),
            })
            .unwrap();
        let reported = overloads.worst.unwrap();
        assert_eq!(
            (reported.branch, reported.excess_mw),
            worst,
            "contingency {c}"
        );
        assert_eq!(reported.flow_mw, flows.pf_mw()[worst.0]);
        assert_eq!(reported.rating_mw, ratings[worst.0]);
        let over: Vec<f64> = excesses
            .iter()
            .map(|&(_, e)| e)
            .filter(|&e| e > 0.0)
            .collect();
        assert_eq!(overloads.overloaded, over.len());
        assert!((overloads.total_overload_mw - over.iter().sum::<f64>()).abs() < 1e-12);
    }
    let ContingencyCheck::Checked(line_out) = &checks[LINE_1_2] else {
        unreachable!();
    };
    let worst = line_out.worst.unwrap();
    assert_eq!(worst.branch, RING_TRANSFORMER);
    assert!(
        (worst.flow_mw.abs() - 100.0).abs() < 1e-9,
        "{}",
        worst.flow_mw
    );
    assert!((worst.excess_mw - 40.0).abs() < 1e-9);
    assert!(line_out.overloaded >= 1);
}

#[test]
fn outages_that_island_the_network_or_that_nobody_can_make_up_are_not_checked() {
    // The hand-built network is a chain, 1–2–3–4: every branch outage islands it. Generator
    //   (3, '1')'s 30 MW has no participant: (3, '2') is out of service
    let instance = go_network::network("chain_unchecked");
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 50.0, 30.0, 0.0]);
    let checks = check.check(&va_deg, &pg_mw).unwrap();
    assert_eq!(
        checks[LINE_1_2],
        ContingencyCheck::Unchecked(Unchecked::Islands { branch: 0 })
    );
    assert_eq!(
        checks[TRANSFORMER_OUT],
        ContingencyCheck::Unchecked(Unchecked::Islands { branch: 2 })
    );
    let ContingencyCheck::Unchecked(Unchecked::Short { shortfall_mw }) = checks[GEN_3_1_OUT] else {
        panic!("{:?}", checks[GEN_3_1_OUT]);
    };
    assert!((shortfall_mw - 30.0).abs() < 1e-9);
    assert!(matches!(checks[NO_EVENT], ContingencyCheck::Checked(_)));

    // On the ring, (3, '2') makes up (3, '1')'s output to its 100 MW maximum: from 10 MW, 90
    //   of (3, '1')'s 95
    let instance = go_network::network_from("ring_short", &ring());
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 50.0, 95.0, 10.0]);
    let ContingencyCheck::Unchecked(Unchecked::Short { shortfall_mw }) =
        check.check(&va_deg, &pg_mw).unwrap()[GEN_3_1_OUT]
    else {
        panic!("short");
    };
    assert!((shortfall_mw - 5.0).abs() < 1e-9);
    // At 90 MW, it makes it up exactly, at its maximum
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 50.0, 90.0, 10.0]);
    let PostOutage::Flows(flows) = check.post_outage(GEN_3_1_OUT, &va_deg, &pg_mw).unwrap() else {
        panic!("checked");
    };
    assert!((flows.delta_mw - 18.0).abs() < 1e-9);
}

#[test]
fn an_outage_of_a_branch_already_out_leaves_the_base_flows() {
    let line_1_2 = "1,2,'1',0.0,0.1,0.0,50.0,0.0,60.0,0.0,0.0,0.0,0.0,1,";
    let raw = ring();
    assert!(raw.contains(line_1_2));
    let raw = raw.replacen(
        line_1_2,
        &line_1_2.replace(",0.0,0.0,0.0,0.0,1,", ",0.0,0.0,0.0,0.0,0,"),
        1,
    );
    let instance = go_network::network_from("ring_line_out", &raw);
    assert!(!instance.case.branch[0].status);
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    let (va_deg, pg_mw, case) = dc_point(&instance, &[0.0, 50.0, 30.0, 10.0]);
    let base = dc_power_flow(&case).unwrap().pf_mw;
    let PostOutage::Flows(flows) = check.post_outage(LINE_1_2, &va_deg, &pg_mw).unwrap() else {
        panic!("checked");
    };
    assert_eq!(flows.delta_mw, 0.0);
    for (found, expected) in flows.pf_mw().iter().zip(&base) {
        assert!((found - expected).abs() < 1e-12, "{found} {expected}");
    }
}

#[test]
fn a_contingency_taking_out_several_branches_is_not_checked() {
    // Challenge 1's contingencies take out one element; an instance changed by hand may not
    let mut instance = go_network::network_from("ring_several", &ring());
    instance.outages[LINE_1_2].branches.push(1);
    let check = DcCheck::new(&Evaluator::new(&instance).unwrap()).unwrap();
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 50.0, 30.0, 10.0]);
    assert_eq!(
        check.check(&va_deg, &pg_mw).unwrap()[LINE_1_2],
        ContingencyCheck::Unchecked(Unchecked::SeveralBranches)
    );
}

#[test]
fn bad_points_and_contingencies_are_refused() {
    let instance = go_network::network("refusals");
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 50.0, 0.0, 0.0]);
    assert!(matches!(
        check.check(&va_deg[..3], &pg_mw),
        Err(PowerflowError::SolutionMismatch { .. })
    ));
    assert!(matches!(
        check.check(&va_deg, &pg_mw[..3]),
        Err(PowerflowError::SolutionMismatch { .. })
    ));
    assert!(matches!(
        check.post_outage(4, &va_deg, &pg_mw),
        Err(PowerflowError::RowOutOfRange {
            table: "contingency",
            row: 4,
            len: 4
        })
    ));
}

#[cfg(feature = "rayon")]
#[test]
fn the_parallel_check_is_the_serial_one() {
    let instance = go_network::network_from("ring_parallel", &ring());
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    let (va_deg, pg_mw, _) = dc_point(&instance, &[0.0, 50.0, 30.0, 10.0]);
    assert_eq!(
        check.par_check(&va_deg, &pg_mw).unwrap(),
        check.check(&va_deg, &pg_mw).unwrap()
    );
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
fn network_01_s_flows_are_dc_power_flows_of_its_outages() {
    let Some(instance) = network_01() else {
        return;
    };
    let evaluator = Evaluator::new(&instance).unwrap();
    let check = DcCheck::new(&evaluator).unwrap();
    // The DC OPF's dispatch, balanced by a DC power flow
    let opf = dc_opf(&instance.case).unwrap();
    assert!(opf.converged());
    let (va_deg, pg_mw, case) = dc_point(&instance, &opf.pg_mw);
    let (worst, checked) = worst_difference(&instance, &check, &va_deg, &pg_mw, &case);
    let checks = check.check(&va_deg, &pg_mw).unwrap();
    let count = |f: fn(&ContingencyCheck) -> bool| checks.iter().filter(|c| f(c)).count();
    let islands = count(|c| matches!(c, ContingencyCheck::Unchecked(Unchecked::Islands { .. })));
    let short = count(|c| matches!(c, ContingencyCheck::Unchecked(Unchecked::Short { .. })));
    let overloaded = count(|c| matches!(c, ContingencyCheck::Checked(o) if o.overloaded > 0));
    let generators = (instance.outages.iter())
        .filter(|o| !o.generators.is_empty())
        .count();
    eprintln!(
        "{} contingencies ({generators} generator outages): {checked} checked, {islands} \
         islanding, {short} short, {overloaded} overloaded; flows within {worst:e} MW",
        checks.len()
    );
    assert_eq!(checked + islands + short, checks.len());
    assert!(checked > 300, "{checked}");
    assert!(worst < 1e-6, "{worst}");
}
