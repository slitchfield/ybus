//! The DC SCOPF by contingency screening (goal 3, phase S5, `scopf::dc::dc_scopf`), on the
//! evaluator's hand-built network closed into a ring, and on GO Network 01.

mod common;

use std::path::Path;
use std::time::Duration;

use common::go_network::{self, ring, LINE_1_2, RING_TRANSFORMER, TRANSFORMER_OUT};
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::dc::dc_opf_with_options;
use ybus_powerflow::opf::OpfSolver;
use ybus_powerflow::scopf::dc::{
    dc_scopf, dc_scopf_soft_limits, ContingencyCheck, DcCheck, DcCut, DcScopfOptions,
    DcScopfSolution, DcScopfStop, Unchecked,
};
use ybus_powerflow::scopf::evaluation::{contingency_flow_penalty, Evaluator};
use ybus_powerflow::PowerflowError;

/// The ring with bus 2's load at `load_mw`: past 110 MW, bus 2's own generator ((2, '1'),
/// [50, 150] MW, 20 $/MWh) is dearer than importing at 10 $/MWh, and with line 1–2 or the
/// transformer out, the import all comes through the other, rated 60 MW in a contingency
fn loaded_ring(test: &str, load_mw: f64) -> GoInstance {
    let load = "2,'1',1,1,1,100.0,";
    let raw = ring();
    assert!(raw.contains(load));
    go_network::network_from(
        test,
        &raw.replacen(load, &format!("2,'1',1,1,1,{load_mw:?},"), 1),
    )
}

/// `solution` with its rounds' times zeroed, to compare runs
fn untimed(mut solution: DcScopfSolution) -> DcScopfSolution {
    for round in &mut solution.rounds {
        round.solve_time = Duration::ZERO;
        round.check_time = Duration::ZERO;
    }
    solution
}

#[test]
fn an_overload_after_an_outage_makes_the_loop_redispatch() {
    let instance = loaded_ring("screening_redispatch", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = dc_scopf(&evaluator, &DcScopfOptions::default()).unwrap();
    assert_eq!(solution.stop, DcScopfStop::Secure);
    assert!(solution.secure());
    // Round 0 imports 100 MW, 40 over either branch's rating after the other's outage; both
    //   are cut, and round 1 makes (2, '1') make up 40 MW more, at 10 $/MWh more
    let [first, second] = &solution.rounds[..] else {
        panic!("{:?}", solution.rounds);
    };
    assert_eq!((first.cuts, first.cuts_added, first.cuts_remade), (0, 2, 0));
    assert_eq!(
        (first.overloaded, first.settled, first.candidates),
        (2, 0, 2)
    );
    assert!((first.largest_overload_mw - 40.0).abs() < 1e-3);
    assert_eq!(
        (second.cuts, second.cuts_added, second.candidates),
        (2, 0, 0)
    );
    assert_eq!(second.overloaded, 0);
    assert!(
        second.largest_overload_mw <= 1e-3,
        "{}",
        second.largest_overload_mw
    );
    let pairs: Vec<(usize, usize)> = (solution.cuts.iter())
        .map(|cut| (cut.contingency, cut.branch))
        .collect();
    assert_eq!(pairs, [(LINE_1_2, RING_TRANSFORMER), (TRANSFORMER_OUT, 0)]);
    let penalty = contingency_flow_penalty(instance.outages.len());
    assert!(solution
        .cuts
        .iter()
        .all(|cut| cut.constraint.penalty == Some(penalty.clone())));
    assert!(
        (solution.opf.pg_mw[1] - 90.0).abs() < 1e-3,
        "{}",
        solution.opf.pg_mw[1]
    );
    let added = second.generation_cost - first.generation_cost;
    assert!((added - 400.0).abs() < 1e-2, "{added}");
    assert!(second.cut_penalty.abs() < 1e-2 && second.base_penalty.abs() < 1e-2);
    // Round 0 is the DC OPF with the base case's soft limits
    let mut round_0 = DcScopfOptions::default().opf;
    round_0.soft_limits = dc_scopf_soft_limits();
    round_0.constraints.clear();
    let opf = dc_opf_with_options(&instance.case, &round_0).unwrap();
    assert!((opf.objective - first.generation_cost - first.base_penalty).abs() < 1e-9);
    // The check is the last dispatch's
    let check = DcCheck::new(&evaluator).unwrap();
    assert_eq!(
        solution.check,
        check
            .check(&solution.opf.va_deg, &solution.opf.pg_mw)
            .unwrap()
    );
}

#[test]
fn an_overload_within_the_tolerance_is_left() {
    // 110.0005 MW: 0.5 kW over after either outage, within the 1 kW tolerance
    let instance = loaded_ring("screening_within", 110.0005);
    let solution = dc_scopf(
        &Evaluator::new(&instance).unwrap(),
        &DcScopfOptions::default(),
    )
    .unwrap();
    assert_eq!(solution.stop, DcScopfStop::Secure);
    assert_eq!(solution.rounds.len(), 1);
    assert!(solution.cuts.is_empty());
    let round = &solution.rounds[0];
    assert!(
        (round.largest_overload_mw - 5e-4).abs() < 1e-5,
        "{}",
        round.largest_overload_mw
    );
    assert_eq!((round.overloaded, round.candidates), (0, 0));
}

#[test]
fn an_overload_no_dispatch_can_meet_is_paid_for_and_the_loop_still_ends() {
    // At 250 MW, bus 2 must import at least 100: 40 over after either outage, whatever the
    //   dispatch
    let instance = loaded_ring("screening_infeasible", 250.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = dc_scopf(&evaluator, &DcScopfOptions::default()).unwrap();
    assert_eq!(solution.stop, DcScopfStop::Secure);
    let last = solution.rounds.last().unwrap();
    assert_eq!(solution.rounds.len(), 2);
    assert_eq!(last.candidates, 0);
    assert_eq!(last.settled, 2);
    assert_eq!(last.overloaded, 2);
    // Each cut's violation is the check's overload, priced at the contingency's penalty
    let violations = &solution.opf.constraint_violation;
    assert!(violations.iter().all(|&v| v > 30.0), "{violations:?}");
    for (cut, &violation) in solution.cuts.iter().zip(violations) {
        let ContingencyCheck::Checked(overloads) = &solution.check[cut.contingency] else {
            panic!("checked");
        };
        let worst = overloads.worst.unwrap();
        assert_eq!(worst.branch, cut.branch);
        assert!(
            (worst.excess_mw - violation).abs() < 1e-3,
            "{worst:?} {violation}"
        );
    }
    assert!(last.cut_penalty > 0.0);
    let total = last.generation_cost + last.base_penalty + last.cut_penalty;
    assert!((total - solution.opf.objective).abs() < 1e-6 * solution.opf.objective);
}

#[test]
fn the_loop_cuts_at_most_n_a_round_largest_first_and_stops_at_its_round_limit() {
    let instance = loaded_ring("screening_limits", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    // One cut a round: the two overloads are equal, so the earlier contingency's; it's enough
    let mut options = DcScopfOptions::default();
    options.cuts_per_round = 1;
    let solution = dc_scopf(&evaluator, &options).unwrap();
    assert_eq!(solution.stop, DcScopfStop::Secure);
    assert_eq!(solution.rounds.len(), 2);
    assert_eq!(solution.cuts.len(), 1);
    assert_eq!(
        (solution.cuts[0].contingency, solution.cuts[0].branch),
        (LINE_1_2, RING_TRANSFORMER)
    );
    // Line 1–2 rated 70 MW in a contingency: the transformer's outage overloads it by 30, line
    //   1–2's the transformer by 40, which is cut first, and is enough
    let line_1_2 = "1,2,'1',0.0,0.1,0.0,50.0,0.0,60.0,";
    let raw = ring().replacen("2,'1',1,1,1,100.0,", "2,'1',1,1,1,150.0,", 1);
    assert!(raw.contains(line_1_2));
    let raw = raw.replacen(line_1_2, "1,2,'1',0.0,0.1,0.0,50.0,0.0,70.0,", 1);
    let unequal = go_network::network_from("screening_unequal", &raw);
    let unequal = dc_scopf(&Evaluator::new(&unequal).unwrap(), &options).unwrap();
    assert_eq!(unequal.rounds.len(), 2);
    assert!((unequal.rounds[0].largest_overload_mw - 40.0).abs() < 1e-3);
    let pairs: Vec<(usize, usize)> = (unequal.cuts.iter())
        .map(|cut| (cut.contingency, cut.branch))
        .collect();
    assert_eq!(pairs, [(LINE_1_2, RING_TRANSFORMER)]);

    // One round: round 0's dispatch, its overloads left, nothing cut
    options.max_rounds = 1;
    let solution = dc_scopf(&evaluator, &options).unwrap();
    assert_eq!(solution.stop, DcScopfStop::RoundLimit);
    assert!(!solution.secure());
    assert_eq!(solution.rounds.len(), 1);
    assert!(solution.cuts.is_empty() && solution.opf.constraint_value.is_empty());
    assert_eq!(solution.rounds[0].cuts_added, 0);
    assert_eq!(solution.rounds[0].candidates, 2);
}

#[test]
fn a_round_that_doesn_t_converge_stops_the_loop_at_the_last_converged_one() {
    // At 250 MW, round 1 takes one more iteration than round 0
    let instance = loaded_ring("screening_failed", 250.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let limited = |max_it: usize| {
        let mut options = DcScopfOptions::default();
        let OpfSolver::Mips(mips) = &mut options.opf.solver else {
            panic!("MIPS by default");
        };
        mips.max_it = max_it;
        options.opf.fallback = None;
        options.warm_start = false;
        options
    };
    // Round 0 failing: its own solution, unconverged, and no rounds
    let solution = dc_scopf(&evaluator, &limited(2)).unwrap();
    assert!(matches!(
        solution.stop,
        DcScopfStop::NotConverged {
            round: 0,
            iterations: 2,
            ..
        }
    ));
    assert!(!solution.opf.converged());
    assert!(solution.rounds.is_empty() && solution.cuts.is_empty());
    assert_eq!(solution.check.len(), instance.outages.len());
    // Round 1 failing, with as many iterations as round 0 took: round 0's dispatch
    let full = dc_scopf(&evaluator, &limited(1000)).unwrap();
    let (round_0, round_1) = (full.rounds[0].iterations, full.rounds[1].iterations);
    assert!(round_1 > round_0, "{round_0} {round_1}");
    let solution = dc_scopf(&evaluator, &limited(round_0)).unwrap();
    assert!(matches!(
        solution.stop,
        DcScopfStop::NotConverged { round: 1, .. }
    ));
    assert!(solution.opf.converged());
    assert_eq!(solution.rounds.len(), 1);
    assert!(solution.cuts.is_empty());
    let mut options = limited(round_0);
    options.max_rounds = 1;
    let first = dc_scopf(&evaluator, &options).unwrap();
    assert_eq!(solution.opf, first.opf);
    assert_eq!(solution.check, first.check);
}

#[test]
fn a_warm_started_loop_ends_where_the_cold_one_does() {
    let instance = loaded_ring("screening_warm", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let warm = dc_scopf(&evaluator, &DcScopfOptions::default()).unwrap();
    let mut options = DcScopfOptions::default();
    options.warm_start = false;
    let cold = dc_scopf(&evaluator, &options).unwrap();
    assert_eq!(warm.stop, DcScopfStop::Secure);
    assert_eq!(warm.rounds.len(), cold.rounds.len());
    // Round 0 has nothing to start from
    let (warm, cold) = (untimed(warm), untimed(cold));
    assert_eq!(warm.rounds[0], cold.rounds[0]);
    let difference = (warm.opf.objective - cold.opf.objective).abs();
    assert!(difference < 1e-6 * cold.opf.objective, "{difference}");
    // Measured: round 1 in 8 iterations, to the cold start's 14
    assert!(warm.rounds[1].iterations < cold.rounds[1].iterations);
}

#[test]
fn contingencies_that_aren_t_checked_are_reported_and_never_cut() {
    // The chain: line 1–2's and the transformer's outages island it
    let instance = go_network::network("screening_chain");
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = dc_scopf(&evaluator, &DcScopfOptions::default()).unwrap();
    assert_eq!(solution.rounds[0].unchecked, 2);
    assert!(matches!(
        solution.check[LINE_1_2],
        ContingencyCheck::Unchecked(Unchecked::Islands { branch: 0 })
    ));
    assert!(solution.cuts.iter().all(|cut| cut.contingency != LINE_1_2));
}

#[cfg(feature = "rayon")]
#[test]
fn the_parallel_loop_is_the_serial_one() {
    use ybus_powerflow::scopf::dc::par_dc_scopf;
    let instance = loaded_ring("screening_parallel", 250.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let options = DcScopfOptions::default();
    assert_eq!(
        untimed(par_dc_scopf(&evaluator, &options).unwrap()),
        untimed(dc_scopf(&evaluator, &options).unwrap())
    );
}

#[test]
fn bad_settings_are_refused() {
    let instance = go_network::network_from("screening_settings", &ring());
    let evaluator = Evaluator::new(&instance).unwrap();
    let refused = |change: fn(&mut DcScopfOptions)| {
        let mut options = DcScopfOptions::default();
        change(&mut options);
        match dc_scopf(&evaluator, &options) {
            Err(PowerflowError::InvalidOption { option, .. }) => option,
            other => panic!("{other:?}"),
        }
    };
    assert_eq!(refused(|o| o.cuts_per_round = 0), "cuts_per_round");
    assert_eq!(refused(|o| o.max_rounds = 0), "max_rounds");
    assert_eq!(refused(|o| o.tolerance_mw = -1e-3), "tolerance_mw");
    assert_eq!(refused(|o| o.tolerance_mw = f64::NAN), "tolerance_mw");
    assert_eq!(refused(|o| o.tolerance_mw = f64::INFINITY), "tolerance_mw");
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
fn network_01_s_loop_ends_within_its_limits_with_fewer_overloads() {
    let Some(instance) = network_01() else {
        return;
    };
    let evaluator = Evaluator::new(&instance).unwrap();
    let options = DcScopfOptions::default();
    let solution = dc_scopf(&evaluator, &options).unwrap();
    for (r, round) in solution.rounds.iter().enumerate() {
        eprintln!(
            "round {r}: {} cuts, cost {:.2}, penalties {:.3} + {:.3}, largest overload {:.4} \
             MW, {} over ({} settled), {} candidates, +{} ~{}, {} iterations, {:.2?} + {:.2?}",
            round.cuts,
            round.generation_cost,
            round.base_penalty,
            round.cut_penalty,
            round.largest_overload_mw,
            round.overloaded,
            round.settled,
            round.candidates,
            round.cuts_added,
            round.cuts_remade,
            round.iterations,
            round.solve_time,
            round.check_time
        );
    }
    assert_eq!(solution.stop, DcScopfStop::Secure);
    let rounds = &solution.rounds;
    assert!(rounds.len() <= options.max_rounds);
    let (first, last) = (&rounds[0], rounds.last().unwrap());
    assert!(
        last.overloaded - last.settled < first.overloaded,
        "{last:?}"
    );
    assert_eq!(last.candidates, 0);
    for pair in rounds.windows(2) {
        assert_eq!(
            pair[1].cuts,
            pair[0].cuts + pair[0].cuts_added + pair[0].cuts_remade
        );
        assert!(pair[0].cuts_added <= options.cuts_per_round);
    }
    assert_eq!(solution.cuts.len(), last.cuts);
    // Securing the dispatch costs: the final objective at least round 0's
    let round_0 = first.generation_cost + first.base_penalty + first.cut_penalty;
    assert!(solution.opf.objective >= round_0 - 1e-6 * round_0);
    let check = DcCheck::new(&evaluator).unwrap();
    assert_eq!(
        solution.check,
        check
            .check(&solution.opf.va_deg, &solution.opf.pg_mw)
            .unwrap()
    );

    // Round 0's cuts are its check's N largest worst overloads, a contingency's worst branch
    let mut two = options.clone();
    two.max_rounds = 2;
    let second = dc_scopf(&evaluator, &two).unwrap();
    assert_eq!(second.stop, DcScopfStop::RoundLimit);
    let mut round_0 = DcScopfOptions::default().opf;
    round_0.soft_limits = dc_scopf_soft_limits();
    round_0.constraints.clear();
    let opf = dc_opf_with_options(&instance.case, &round_0).unwrap();
    let mut worst: Vec<(usize, usize, f64)> = (check.check(&opf.va_deg, &opf.pg_mw).unwrap())
        .iter()
        .enumerate()
        .filter_map(|(c, result)| match result {
            ContingencyCheck::Checked(o) => o.worst.map(|w| (c, w.branch, w.excess_mw)),
            _ => None,
        })
        .filter(|&(_, _, excess)| excess > options.tolerance_mw)
        .collect();
    worst.sort_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(&b.0)));
    let expected: Vec<(usize, usize)> = (worst.iter())
        .take(options.cuts_per_round)
        .map(|&(c, k, _)| (c, k))
        .collect();
    let cut: Vec<(usize, usize)> = (second.cuts.iter())
        .map(|cut| (cut.contingency, cut.branch))
        .collect();
    assert_eq!(cut, expected);

    // From round 1's check, a pair already cut gets another version, appended, made at round
    //   1's dispatch, its earlier ones kept; new pairs too
    assert!(rounds[1].cuts_remade > 0, "{:?}", rounds[1]);
    let mut three = options.clone();
    three.max_rounds = 3;
    let third = dc_scopf(&evaluator, &three).unwrap();
    let (before, after) = (&second.cuts, &third.cuts);
    assert_eq!(after[..before.len()], before[..]);
    let made = &after[before.len()..];
    assert_eq!(made.len(), rounds[1].cuts_added + rounds[1].cuts_remade);
    let penalty = contingency_flow_penalty(instance.outages.len());
    let pair = |cut: &DcCut| (cut.contingency, cut.branch);
    let again = (made.iter())
        .filter(|cut| before.iter().any(|kept| pair(kept) == pair(cut)))
        .count();
    assert_eq!(again, rounds[1].cuts_remade);
    for cut in made {
        let expected = check
            .cut(
                cut.contingency,
                cut.branch,
                &second.opf.va_deg,
                &second.opf.pg_mw,
            )
            .unwrap()
            .soft(penalty.clone());
        assert_eq!(cut.constraint, expected);
        assert!((before.iter()).all(|kept| kept.constraint != cut.constraint));
    }
}

#[test]
fn network_03_s_pairs_that_moved_keep_every_version_and_the_loop_ends() {
    // Network 03's second offline scenario: with each re-made cut replacing its pair's, the
    //   loop traded two of them back and forth every round to its limit
    let Some(dir) = common::go_c1_dir() else {
        return;
    };
    let scenario = Path::new("Challenge_1_Original_Dataset_1_Scenarios")
        .join("Original_Dataset_Offline_Edition_1")
        .join("Network_03O-10")
        .join("scenario_2");
    let instance = GoInstance::from_scenario_dir(dir.join(scenario)).unwrap();
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = dc_scopf(&evaluator, &DcScopfOptions::default()).unwrap();
    assert_eq!(solution.stop, DcScopfStop::Secure);
    let remade: usize = solution.rounds.iter().map(|r| r.cuts_remade).sum();
    assert!(remade > 0);
    let mut pairs: Vec<(usize, usize)> = (solution.cuts.iter())
        .map(|cut| (cut.contingency, cut.branch))
        .collect();
    pairs.sort_unstable();
    pairs.dedup();
    assert_eq!(pairs.len() + remade, solution.cuts.len());

    // Another version doesn't count against N: with one new pair a round, a round re-makes
    //   two
    let mut one = DcScopfOptions::default();
    one.cuts_per_round = 1;
    let solution = dc_scopf(&evaluator, &one).unwrap();
    let rounds: Vec<(usize, usize)> = (solution.rounds.iter())
        .map(|r| (r.cuts_added, r.cuts_remade))
        .collect();
    assert!(rounds.iter().all(|&(added, _)| added <= 1));
    for pair in solution.rounds.windows(2) {
        assert_eq!(
            pair[1].cuts,
            pair[0].cuts + pair[0].cuts_added + pair[0].cuts_remade
        );
    }
    assert!(rounds.iter().any(|&(_, remade)| remade > 1), "{rounds:?}");
}
