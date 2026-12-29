//! The AC SCOPF's loop (goal 3, phase S6, `scopf::ac::ac_scopf`), on the evaluator's hand-built
//! network closed into a ring, and on GO Networks 01 and 03 when the data is fetched.

mod common;

use std::path::Path;
#[cfg(feature = "rayon")]
use std::time::Duration;

use common::go_network::{self, ring, LINE_1_2, TRANSFORMER_OUT};
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::ac::ac_opf_with_options;
use ybus_powerflow::opf::{KktFactorization, KktOrdering, OpfSolver, Status};
use ybus_powerflow::scopf::ac::{
    ac_scopf, AcScopfOptions, AcScopfRound, AcScopfSolution, AcScopfStop,
};
use ybus_powerflow::scopf::evaluation::Evaluator;
use ybus_powerflow::scopf::response::respond_all;
use ybus_powerflow::scopf::OperatingPoint;
use ybus_powerflow::PowerflowError;

/// The ring with bus 2's load at `load_mw`. Bus 2's own generator costs 20 $/MWh, past its
/// 50 MW minimum, and the others 9 or 10, so the rest is imported over line 1–2 and the
/// transformer, each rated 60 MVA with the other out
fn loaded_ring(test: &str, load_mw: f64) -> GoInstance {
    let load = "2,'1',1,1,1,100.0,";
    let raw = ring();
    assert!(raw.contains(load));
    go_network::network_from(
        test,
        &raw.replacen(load, &format!("2,'1',1,1,1,{load_mw:?},"), 1),
    )
}

/// The default options with MIPS alone, stopped at `max_it` iterations
fn at_most(max_it: usize) -> AcScopfOptions {
    let mut options = AcScopfOptions::default();
    options.opf.fallback = None;
    let OpfSolver::Mips(mips) = &mut options.opf.solver else {
        panic!("{:?}", options.opf.solver);
    };
    mips.max_it = max_it;
    options
}

/// `solution` with its rounds' times zeroed, to compare runs
#[cfg(feature = "rayon")]
fn untimed(mut solution: AcScopfSolution) -> AcScopfSolution {
    for round in &mut solution.rounds {
        round.solve_time = Duration::ZERO;
        round.response_time = Duration::ZERO;
    }
    solution
}

/// What holds of any answer: it's feasible, the evaluator's own score, the best of its rounds
/// and so no worse than round 0's
fn check_answer(evaluator: &Evaluator, solution: &AcScopfSolution) {
    let scored = evaluator.evaluate(&solution.solution).unwrap();
    assert_eq!(scored, solution.evaluation);
    assert!(!scored.infeasible);
    let best = &solution.rounds[solution.best_round];
    assert_eq!(best.objective, scored.objective);
    for (k, round) in solution.rounds.iter().enumerate() {
        assert!(round.objective > best.objective || k >= solution.best_round);
        assert!(round.objective >= best.objective);
        let s = round.sources;
        let all = s.power_flow + s.no_participants + s.failed + s.infeasible + s.costlier;
        assert_eq!(all, evaluator.instance().outages.len());
    }
}

/// A round's `(cuts, cuts_added, cuts_tightened, cuts_dropped)`
fn cuts(round: &AcScopfRound) -> (usize, usize, usize, usize) {
    (
        round.cuts,
        round.cuts_added,
        round.cuts_tightened,
        round.cuts_dropped,
    )
}

#[test]
fn an_overload_after_an_outage_makes_the_loop_redispatch() {
    let instance = loaded_ring("ac_scopf_redispatch", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = ac_scopf(&evaluator, &AcScopfOptions::default()).unwrap();
    check_answer(&evaluator, &solution);
    // Round 0 imports 100 MW, 40 too much for either branch with the other out. Both are cut,
    //   and the next round's voltages and reactive flows aren't those the cuts were set at, so
    //   one is reset, and then nothing's left
    assert_eq!(solution.stop, AcScopfStop::NothingToTighten);
    assert_eq!(solution.best_round, 2);
    let rounds: Vec<_> = solution.rounds.iter().map(cuts).collect();
    assert_eq!(rounds, [(0, 2, 0, 0), (2, 0, 1, 0), (2, 0, 0, 0)]);
    assert!((solution.rounds[0].cost - 1400.0).abs() < 0.01);
    // Measured: 47,815, 1,829.9 and 1,811.7 $/h
    assert!(solution.rounds[0].objective > 40_000.0);
    // The import within what either branch carries, bus 2's generator making up the rest, at
    //   10 $/MWh more for the 40 MW
    let own = solution.solution.base.pg_mw[1];
    assert!((90.0..91.0).contains(&own), "{own}");
    assert!((solution.evaluation.cost - 1800.0).abs() < 5.0);
    // The cuts' limits, set by the AC loadings, hold those to the ratings
    for c in [LINE_1_2, TRANSFORMER_OUT] {
        let over = solution.evaluation.contingencies[c].violations.max_soft();
        assert!(100.0 * over < 0.1, "{c}: {over}");
    }
}

#[test]
fn round_0_is_the_ac_opf_and_its_responses() {
    let instance = loaded_ring("ac_scopf_round_0", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let mut options = AcScopfOptions::default();
    options.max_rounds = 1;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    assert_eq!(
        (solution.stop, solution.rounds.len(), solution.best_round),
        (AcScopfStop::RoundLimit, 1, 0)
    );
    let opf = ac_opf_with_options(&instance.case, &options.opf).unwrap();
    let base = OperatingPoint::from_ac_opf(&instance, &opf).unwrap();
    let responses = respond_all(&evaluator, base).unwrap();
    assert_eq!(solution.solution, responses.solution);
    assert_eq!(solution.sources, responses.sources);
}

#[test]
fn with_nothing_overloaded_the_first_answer_stands() {
    let instance = loaded_ring("ac_scopf_nothing", 100.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = ac_scopf(&evaluator, &AcScopfOptions::default()).unwrap();
    check_answer(&evaluator, &solution);
    assert_eq!(solution.stop, AcScopfStop::NothingToTighten);
    assert_eq!(solution.rounds.len(), 1);
    // Nor with overloads up to the least that counts, 40 MVA here and a little more for the
    //   reactive flows
    let instance = loaded_ring("ac_scopf_tolerated", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let mut options = AcScopfOptions::default();
    options.overload_mva = 60.0;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    assert_eq!(solution.stop, AcScopfStop::NothingToTighten);
    assert_eq!(solution.rounds.len(), 1);
}

#[test]
fn the_largest_overloads_are_cut_first_and_the_loop_stops_at_its_round_limit() {
    let instance = loaded_ring("ac_scopf_limits", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let mut options = AcScopfOptions::default();
    options.cuts_per_round = 1;
    options.max_rounds = 2;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    check_answer(&evaluator, &solution);
    assert_eq!(solution.stop, AcScopfStop::RoundLimit);
    let rounds: Vec<_> = solution
        .rounds
        .iter()
        .map(|r| (r.cuts, r.cuts_added))
        .collect();
    assert_eq!(rounds[0], (0, 1));
    assert_eq!(rounds[1].0, 1);
}

#[test]
fn small_moves_of_a_limit_don_t_keep_the_loop_going_when_an_overload_can_t_be_avoided() {
    // At 220 MW bus 2's generator is at its 150 MW and the import still too much for either
    //   branch alone. The cuts' limits go on moving with the responses, by less than the 1 MVA
    let instance = loaded_ring("ac_scopf_unavoidable", 220.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let mut options = AcScopfOptions::default();
    options.overload_mva = 1.0;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    check_answer(&evaluator, &solution);
    assert_eq!(solution.stop, AcScopfStop::NothingToTighten);
    let rounds: Vec<_> = solution.rounds.iter().map(cuts).collect();
    assert_eq!(rounds, [(0, 2, 0, 0), (2, 0, 1, 0), (2, 0, 0, 0)]);
    let over = solution.evaluation.contingencies[LINE_1_2]
        .violations
        .max_soft();
    assert!(100.0 * over > 5.0, "{over}");
}

#[test]
fn the_opf_gets_only_the_cuts_near_their_limits() {
    let instance = loaded_ring("ac_scopf_near", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let given = |near_limit: f64| {
        let mut options = AcScopfOptions::default();
        options.near_limit = near_limit;
        let solution = ac_scopf(&evaluator, &options).unwrap();
        solution.rounds.iter().map(|r| r.cuts).collect::<Vec<_>>()
    };
    // Both are over in round 0, and after round 1 only one still is
    assert_eq!(given(0.1), [0, 2, 2]);
    assert_eq!(given(0.0)[..3], [0, 2, 1]);
}

#[test]
fn a_line_s_cut_is_set_by_its_current_against_its_contingency_rating() {
    // Line 1-2 rated 200 MVA, and 50 in a contingency, so it limits the import with the
    //   transformer out
    let line = "1,2,'1',0.0,0.1,0.0,50.0,0.0,60.0,";
    let load = "2,'1',1,1,1,100.0,";
    let raw = ring();
    assert!(raw.contains(line) && raw.contains(load));
    let raw = raw
        .replacen(line, "1,2,'1',0.0,0.1,0.0,200.0,0.0,50.0,", 1)
        .replacen(load, "2,'1',1,1,1,150.0,", 1);
    let instance = go_network::network_from("ac_scopf_line", &raw);
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = ac_scopf(&evaluator, &AcScopfOptions::default()).unwrap();
    check_answer(&evaluator, &solution);
    let over = solution.evaluation.contingencies[TRANSFORMER_OUT]
        .violations
        .max_soft();
    assert!(100.0 * over < 0.1, "{over}");
    // It carries what its current allows at bus 1's or 2's voltage
    let point = &solution.solution.contingencies[TRANSFORMER_OUT].point;
    let import = 150.0 - solution.solution.base.pg_mw[1];
    let allowed = 50.0 * f64::min(point.vm_pu[0], point.vm_pu[1]);
    assert!((import - allowed).abs() < 1.0, "{import} {allowed}");
}

#[test]
fn an_opf_that_fails_with_the_new_cuts_is_solved_without_them() {
    // At 130 MW the OPF takes 13 iterations, and 14 with the cuts
    let instance = loaded_ring("ac_scopf_retry", 130.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = ac_scopf(&evaluator, &at_most(13)).unwrap();
    check_answer(&evaluator, &solution);
    // Without them round 1 is only the margin's, a little worse, and so are the next four: after
    //   the five the loop gives up, and round 0 is the best
    assert_eq!(solution.stop, AcScopfStop::NotImproving);
    assert_eq!(solution.best_round, 0);
    let rounds: Vec<_> = solution.rounds.iter().map(cuts).collect();
    assert_eq!(rounds.len(), 6);
    assert_eq!(rounds[0], (0, 2, 0, 0));
    assert!(rounds[1..].iter().all(|r| *r == (0, 2, 0, 2)), "{rounds:?}");
    assert!(solution.rounds[1].objective > solution.rounds[0].objective);
    let mut options = at_most(13);
    options.stall_rounds = 1;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    assert_eq!(solution.stop, AcScopfStop::NotImproving);
    assert_eq!(solution.rounds.len(), 2);
    // One iteration more, and the cuts do their work
    let solution = ac_scopf(&evaluator, &at_most(14)).unwrap();
    assert_eq!(solution.best_round, 2);
    assert!(solution.evaluation.objective < 1500.0);
}

/// The loaded ring at 100 MW, which overloads nothing, with bus 4's lower emergency bound
/// 5e-4 p.u. over the voltage a contingency leaves it at
fn volts_ring(test: &str) -> GoInstance {
    let mut instance = loaded_ring(test, 100.0);
    let lowest = {
        let evaluator = Evaluator::new(&instance).unwrap();
        let mut options = AcScopfOptions::default();
        options.max_rounds = 1;
        let first = ac_scopf(&evaluator, &options).unwrap().solution;
        let responses = first.contingencies.iter().map(|c| c.point.vm_pu[3]);
        let lowest = responses.fold(f64::INFINITY, f64::min);
        // Measured: 1.0146 p.u., from the base case's 1.0162
        assert!(lowest < first.base.vm_pu[3] - 1e-3, "{lowest}");
        lowest
    };
    instance.raw.buses[3].evlo_pu = lowest + 5e-4;
    instance
}

#[test]
fn a_voltage_past_its_emergency_bound_gets_the_margin_and_then_a_target() {
    let instance = volts_ring("ac_scopf_volts");
    let evaluator = Evaluator::new(&instance).unwrap();
    // With no margin, round 0's excess sets a target at once, which round 1 keeps to
    let mut options = AcScopfOptions::default();
    options.voltage_margin_pu = 0.0;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    check_answer(&evaluator, &solution);
    let [first, second, ..] = &solution.rounds[..] else {
        panic!("{:?}", solution.rounds);
    };
    assert_eq!((first.sources.voltage_held, first.targets), (1, 0));
    assert_eq!((first.targets_moved, second.targets), (1, 1));
    assert_eq!(second.sources.voltage_held, 0);
    assert_eq!(solution.stop, AcScopfStop::NothingToTighten);
    // With one, round 1 tries the margin alone first
    let solution = ac_scopf(&evaluator, &AcScopfOptions::default()).unwrap();
    check_answer(&evaluator, &solution);
    let [first, second, ..] = &solution.rounds[..] else {
        panic!("{:?}", solution.rounds);
    };
    assert_eq!((first.sources.voltage_held, first.targets_moved), (1, 0));
    assert_eq!((first.margin, second.margin), (false, true));
    assert_eq!(second.targets, 0);
}

#[test]
fn a_first_opf_that_fails_is_solved_with_the_voltage_margin() {
    // At 155 MW the OPF takes 16 iterations, and 14 with bounds 0.02 p.u. tighter
    let instance = loaded_ring("ac_scopf_margin", 155.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let mut options = at_most(15);
    options.voltage_margin_pu = 0.02;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    check_answer(&evaluator, &solution);
    assert!(solution.rounds.len() > 1, "{:?}", solution.stop);
    assert!(solution.rounds[0].margin);
    // Where it solves as it is, it has none
    let solution = ac_scopf(&evaluator, &at_most(16)).unwrap();
    assert!(!solution.rounds[0].margin && solution.rounds[1].margin);
    // Without a margin to try, the loop stops there, on the first failure's answer
    options.voltage_margin_pu = 0.0;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    assert!(
        matches!(solution.stop, AcScopfStop::NotConverged { round: 0, .. }),
        "{:?}",
        solution.stop
    );
    assert!(!solution.rounds[0].margin);
    // A voltage past its bound with the margin in round 0 gets its target at once: at 100 MW the
    //   OPF takes 13 iterations, and 12 with the margin
    let instance = volts_ring("ac_scopf_margin_volts");
    let evaluator = Evaluator::new(&instance).unwrap();
    let mut options = at_most(12);
    options.voltage_margin_pu = 0.02;
    let solution = ac_scopf(&evaluator, &options).unwrap();
    let first = &solution.rounds[0];
    assert!(first.margin && first.sources.voltage_held > 0);
    assert!(first.targets_moved > 0);
}

#[test]
fn an_opf_that_never_converges_stops_the_loop_with_the_best_round_so_far() {
    // In round 0, that round's own answer, scored all the same
    let instance = loaded_ring("ac_scopf_never", 130.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = ac_scopf(&evaluator, &at_most(5)).unwrap();
    let stop = |round, iterations| AcScopfStop::NotConverged {
        round,
        status: Status::MaxIterations,
        iterations,
    };
    assert_eq!(solution.stop, stop(0, 5));
    assert_eq!((solution.best_round, solution.rounds.len()), (0, 1));
    assert_eq!(cuts(&solution.rounds[0]), (0, 0, 0, 0));
    assert!(!solution.rounds[0].margin);
    // In round 1, with no cuts to drop: only it has a voltage target, at a price no solver
    //   can work with
    let instance = volts_ring("ac_scopf_never_later");
    let evaluator = Evaluator::new(&instance).unwrap();
    let mut options = AcScopfOptions::default();
    (options.voltage_margin_pu, options.voltage_price) = (0.0, 1e200);
    let solution = ac_scopf(&evaluator, &options).unwrap();
    check_answer(&evaluator, &solution);
    assert!(
        matches!(solution.stop, AcScopfStop::NotConverged { round: 1, .. }),
        "{:?}",
        solution.stop
    );
    assert_eq!((solution.best_round, solution.rounds.len()), (0, 1));
    assert_eq!(solution.rounds[0].targets_moved, 1);
}

#[cfg(feature = "rayon")]
#[test]
fn the_parallel_loop_is_the_serial_one() {
    use ybus_powerflow::scopf::ac::par_ac_scopf;
    let instance = loaded_ring("ac_scopf_parallel", 150.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let options = AcScopfOptions::default();
    let serial = untimed(ac_scopf(&evaluator, &options).unwrap());
    let parallel = untimed(par_ac_scopf(&evaluator, &options).unwrap());
    assert_eq!(serial, parallel);
}

#[test]
fn the_default_opf_factors_by_the_ldlt_with_amd_and_corrects_its_fall_back_s_inertia() {
    let options = AcScopfOptions::default();
    let OpfSolver::Mips(mips) = options.opf.solver else {
        panic!("{:?}", options.opf.solver);
    };
    let Some(OpfSolver::Mehrotra(fallback)) = options.opf.fallback else {
        panic!("{:?}", options.opf.fallback);
    };
    let ldlt = (KktFactorization::Ldlt, KktOrdering::Amd);
    assert_eq!((mips.kkt_factorization, mips.kkt_ordering), ldlt);
    assert_eq!((fallback.kkt_factorization, fallback.kkt_ordering), ldlt);
    assert!(fallback.inertia_correction);
}

#[test]
fn the_defaults_are_those_the_trials_settled() {
    // Items 6 and 8 of S6 in docs/ScopfChecklist.md
    let o = AcScopfOptions::default();
    assert_eq!(
        (o.stall_rounds, o.max_rounds, o.min_improvement),
        (5, 14, 1e-3)
    );
    assert_eq!((o.voltage_margin_pu, o.voltage_price), (0.005, 1e5));
    assert_eq!(
        (o.cuts_per_round, o.overload_mva, o.near_limit),
        (50, 0.1, 0.1)
    );
}

#[test]
fn bad_settings_are_refused() {
    let instance = loaded_ring("ac_scopf_settings", 100.0);
    let evaluator = Evaluator::new(&instance).unwrap();
    let refused = |set: fn(&mut AcScopfOptions)| {
        let mut options = AcScopfOptions::default();
        set(&mut options);
        match ac_scopf(&evaluator, &options) {
            Err(PowerflowError::InvalidOption { option, .. }) => option,
            other => panic!("{other:?}"),
        }
    };
    assert_eq!(refused(|o| o.cuts_per_round = 0), "cuts_per_round");
    assert_eq!(refused(|o| o.max_rounds = 0), "max_rounds");
    assert_eq!(refused(|o| o.stall_rounds = 0), "stall_rounds");
    assert_eq!(refused(|o| o.overload_mva = -1.0), "overload_mva");
    assert_eq!(refused(|o| o.near_limit = f64::NAN), "near_limit");
    assert_eq!(
        refused(|o| o.min_improvement = f64::INFINITY),
        "min_improvement"
    );
    let mut options = AcScopfOptions::default();
    options.voltage_margin_pu = -0.1;
    assert!(matches!(
        ac_scopf(&evaluator, &options),
        Err(PowerflowError::InvalidMargin { .. })
    ));
}

/// Network `network`'s first Offline scenario of the first bundle, if fetched
fn scenario_1(network: &str) -> Option<GoInstance> {
    let dir = common::go_c1_dir()?;
    let scenario = Path::new("Challenge_1_Original_Dataset_1_Scenarios")
        .join("Original_Dataset_Offline_Edition_1")
        .join(network)
        .join("scenario_1");
    Some(GoInstance::from_scenario_dir(dir.join(scenario)).unwrap())
}

#[test]
fn network_01_s_answer_is_nearly_all_generation_cost() {
    let Some(instance) = scenario_1("Network_01O-10") else {
        return;
    };
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = ac_scopf(&evaluator, &AcScopfOptions::default()).unwrap();
    check_answer(&evaluator, &solution);
    // Measured: 5.39e6 $/h, 3 power flows failing, then 1.790e5, 3.287e4 and 3.279e4 (the
    //   best), its cost 3.17e4; 69 responses with a voltage held, 6 and none
    assert_eq!(solution.stop, AcScopfStop::NothingToTighten);
    assert!(solution.rounds[0].objective > 5.0e6);
    assert!(solution.evaluation.objective < 3.302e4);
    assert!(solution.evaluation.penalty < 0.05 * solution.evaluation.cost);
    assert!(solution.rounds[0].sources.voltage_held > 50);
    assert!(solution.rounds.iter().all(|r| r.sources.infeasible == 0));
    assert_eq!(solution.rounds[solution.best_round].sources.voltage_held, 0);
    assert!(solution.rounds[solution.best_round].targets > 0);
}

#[test]
fn network_03_s_answer_costs_no_more_to_run_than_the_first() {
    let Some(instance) = scenario_1("Network_03O-10") else {
        return;
    };
    let evaluator = Evaluator::new(&instance).unwrap();
    let solution = ac_scopf(&evaluator, &AcScopfOptions::default()).unwrap();
    check_answer(&evaluator, &solution);
    // Measured: from 1.146e6 $/h to 2.477e4 in 10 rounds, no OPF failing
    assert!(solution.rounds[0].objective > 1.0e6);
    assert!(solution.evaluation.objective < 2.575e4);
    assert!((solution.evaluation.cost - solution.rounds[0].cost).abs() < 10.0);
    assert!(solution.rounds.iter().all(|round| round.cuts_dropped == 0));
}
