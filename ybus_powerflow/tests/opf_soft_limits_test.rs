//! The AC OPF's soft limits (goal 3, phase S3): each bus's real and reactive balance and each
//! branch's flow limit, violated at a price, on MATPOWER's case30. Then the DC OPF's (phase
//! S5): each bus's balance and each branch's flow limit.

mod common;

use ybus_powerflow::case::Case;
use ybus_powerflow::opf::ac::{
    ac_opf, ac_opf_with_options, AcOpfModel, AcOpfOptions, AcOpfSolution,
};
use ybus_powerflow::opf::dc::{
    dc_opf, dc_opf_with_options, DcOpfModel, DcOpfOptions, DcOpfSolution,
};
use ybus_powerflow::opf::{OpfStart, Penalty, SoftLimits, WarmStart};
use ybus_powerflow::powerflow_error::PowerflowError;

fn case30() -> Option<Case> {
    common::matpower_case("case30").map(|path| Case::from_path(&path).unwrap())
}

fn with(soft: SoftLimits) -> AcOpfOptions {
    let mut options = AcOpfOptions::default();
    options.soft_limits = soft;
    options
}

fn flow(penalty: Penalty) -> AcOpfOptions {
    let mut soft = SoftLimits::default();
    soft.flow = Some(penalty);
    with(soft)
}

/// Each limited branch's larger end overload (MVA), `|S| − R`
fn overloads(case: &Case, solution: &AcOpfSolution) -> Vec<(usize, f64)> {
    (0..case.branch.len())
        .filter(|&k| case.branch[k].rate_a_mva != 0.0)
        .map(|k| {
            let end = |p: f64, q: f64| p.hypot(q);
            let largest = end(solution.pf_mw[k], solution.qf_mvar[k])
                .max(end(solution.pt_mw[k], solution.qt_mvar[k]));
            (k, largest - case.branch[k].rate_a_mva)
        })
        .collect()
}

/// The hard OPF's branch whose limit is worth most, and its worth ($/MVA-hr)
fn binding(solution: &AcOpfSolution) -> (usize, f64) {
    (0..solution.mu_sf.len())
        .map(|k| (k, solution.mu_sf[k] + solution.mu_st[k]))
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

#[test]
fn a_flow_limit_priced_above_its_worth_holds() {
    let Some(case) = case30() else {
        return;
    };
    let hard = ac_opf(&case).unwrap();
    let (k, worth) = binding(&hard);
    let soft = ac_opf_with_options(
        &case,
        &flow(Penalty::new([(f64::INFINITY, 10.0 * worth)]).unwrap()),
    )
    .unwrap();
    // Measured: 3.7e-8 of the objective, 1.6e-10 MVA, in 14 iterations to the hard OPF's 15
    assert!(soft.converged());
    assert!(k == 9 && worth > 2.0, "branch 10 binds, at {worth} $/MVA");
    assert!((soft.objective - hard.objective).abs() <= 1e-6 * hard.objective);
    assert!(soft.overload_mva.iter().all(|&s| (0.0..1e-6).contains(&s)));
    assert!(soft.penalty < 1e-4);
}

#[test]
fn a_flow_limit_priced_below_its_worth_is_overloaded_until_it_is_worth_its_price() {
    let Some(case) = case30() else {
        return;
    };
    let hard = ac_opf(&case).unwrap();
    let (k, worth) = binding(&hard);
    let price = worth / 4.0;
    let soft = ac_opf_with_options(
        &case,
        &flow(Penalty::new([(f64::INFINITY, price)]).unwrap()),
    )
    .unwrap();
    // At an optimum its slack is its overload, and its worth its price. Measured: 1.54 MVA,
    //   the slack within 5.1e-7 MVA of it, and the worth within 1e-6 of the price
    assert!(soft.converged());
    assert!(soft.objective < hard.objective - 1.0);
    for (k, overload) in overloads(&case, &soft) {
        assert!(overload <= soft.overload_mva[k] + 1e-5, "branch row {k}");
    }
    let (_, overload) = overloads(&case, &soft)[k];
    assert!(overload > 1.0 && (overload - soft.overload_mva[k]).abs() < 1e-5);
    assert!((soft.mu_sf[k] + soft.mu_st[k] - price).abs() < 1e-4 * price);
    let penalty = price * soft.overload_mva.iter().sum::<f64>();
    assert!((soft.penalty - penalty).abs() < 1e-9 * penalty);
}

/// Each bus's real and reactive injection less withdrawal, from the solution's flows (MW and
/// MVAr)
fn imbalances(case: &Case, solution: &AcOpfSolution) -> (Vec<f64>, Vec<f64>) {
    let row = |label: usize| case.bus.iter().position(|b| b.bus_label == label).unwrap();
    let vm2: Vec<f64> = solution.vm_pu.iter().map(|v| v * v).collect();
    let mut p: Vec<f64> = (0..case.bus.len())
        .map(|i| -case.bus[i].pd_mw - case.bus[i].gs_mw * vm2[i])
        .collect();
    let mut q: Vec<f64> = (0..case.bus.len())
        .map(|i| -case.bus[i].qd_mvar + case.bus[i].bs_mvar * vm2[i])
        .collect();
    for (g, generator) in case.generator.iter().enumerate() {
        if generator.status {
            let i = row(generator.bus_label);
            p[i] += solution.pg_mw[g];
            q[i] += solution.qg_mvar[g];
        }
    }
    for (k, branch) in case.branch.iter().enumerate() {
        if branch.status {
            let (f, t) = (row(branch.from_label), row(branch.to_label));
            p[f] -= solution.pf_mw[k];
            q[f] -= solution.qf_mvar[k];
            p[t] -= solution.pt_mw[k];
            q[t] -= solution.qt_mvar[k];
        }
    }
    (p, q)
}

#[test]
fn a_cheap_balance_is_violated_by_its_blocks() {
    let Some(case) = case30() else {
        return;
    };
    let mut soft = SoftLimits::default();
    let p = Penalty::new([(2.0, 1.0), (f64::INFINITY, 1e4)]).unwrap();
    soft.p_balance = Some(p.clone());
    soft.q_balance = Some(Penalty::new([(f64::INFINITY, 1e4)]).unwrap());
    let solution = ac_opf_with_options(&case, &with(soft)).unwrap();
    assert!(solution.converged());
    let (pi, qi) = imbalances(&case, &solution);
    let worst_p = pi
        .iter()
        .zip(&solution.p_imbalance_mw)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    let worst_q = qi
        .iter()
        .zip(&solution.q_imbalance_mvar)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    // Each bus's first block, at 1 $/MW, is cheaper than its generation, so each takes it,
    //   and its imbalance is all of it: 2 MW supplied from outside. The reactive balance's
    //   price is above anything it saves. Measured: every imbalance within 1.2e-6 MW of its
    //   block, the flows' balance within 8.9e-8 of the slacks', and the penalty within 2.3e-4
    //   $/hr of the blocks' cost (the interior point's slacks sit a little above 0 both ways)
    assert!(solution.lam_p.iter().all(|&lam| lam > 1.0));
    assert!(solution
        .p_imbalance_mw
        .iter()
        .all(|&s| (s + 2.0).abs() < 1e-5));
    assert!(solution.q_imbalance_mvar.iter().all(|&s| s.abs() < 1e-6));
    assert!(worst_p < 1e-6 && worst_q < 1e-6, "{worst_p} {worst_q}");
    let cost: f64 = solution.p_imbalance_mw.iter().map(|&s| p.cost(s)).sum();
    assert!(
        (solution.penalty - cost).abs() < 1e-3,
        "{} {cost}",
        solution.penalty
    );
}

#[test]
fn an_infeasible_load_is_shed_at_its_price() {
    let Some(mut case) = case30() else {
        return;
    };
    for bus in &mut case.bus {
        bus.pd_mw *= 2.0;
        bus.qd_mvar *= 2.0;
    }
    let hard = ac_opf(&case).unwrap();
    let mut soft = SoftLimits::default();
    let table = Penalty::new([(2.0, 1000.0), (50.0, 5000.0), (f64::INFINITY, 1e6)]).unwrap();
    soft.p_balance = Some(table.clone());
    soft.q_balance = Some(table.clone());
    soft.flow = Some(table.clone());
    let solution = ac_opf_with_options(&case, &with(soft)).unwrap();
    // Twice the load is 378 MW, past the generators' 335 MW. Hard, the OPF fails; soft, at
    //   Table 50's prices, it supplies 61.2 MW from outside the network, with 19.3 MVAr and
    //   45 MVA of overload. MIPS fails on it from the slacks' start at 0
    //   (NumericalFailure, 59 iterations), and the predictor-corrector converges, in 31.
    assert!(!hard.converged());
    assert!(solution.converged(), "{:?}", solution.status);
    let supplied: f64 = solution.p_imbalance_mw.iter().sum();
    assert!(supplied < -43.0, "{supplied}");
    let cost: f64 = (solution.p_imbalance_mw.iter())
        .chain(&solution.q_imbalance_mvar)
        .chain(&solution.overload_mva)
        .map(|&s| table.cost(s))
        .sum();
    assert!(
        (solution.penalty - cost).abs() < 1e-6 * cost,
        "{} {cost}",
        solution.penalty
    );
    assert!(solution.objective > solution.penalty);
}

#[test]
fn a_model_is_built_for_its_soft_limits_blocks() {
    let Some(case) = case30() else {
        return;
    };
    let three = flow(Penalty::new([(2.0, 1.0), (5.0, 2.0), (f64::INFINITY, 3.0)]).unwrap());
    let model = AcOpfModel::with_options(&case, &three).unwrap();
    let refused = |options: &AcOpfOptions| {
        assert!(matches!(
            model.solve(&case, options),
            Err(PowerflowError::OptionsMismatch {
                option: "soft_limits"
            })
        ));
    };
    refused(&AcOpfOptions::default());
    refused(&flow(Penalty::new([(f64::INFINITY, 3.0)]).unwrap()));
    // The same blocks at other sizes and prices are values the solve reads
    let other = flow(Penalty::new([(1.0, 4.0), (3.0, 5.0), (f64::INFINITY, 6.0)]).unwrap());
    assert_eq!(
        model.solve(&case, &other).unwrap().solver,
        ac_opf_with_options(&case, &other).unwrap().solver
    );
    let hard = AcOpfModel::new(&case).unwrap();
    assert!(matches!(
        hard.solve(&case, &three),
        Err(PowerflowError::OptionsMismatch {
            option: "soft_limits"
        })
    ));
}

#[test]
fn a_warm_start_maps_the_slacks_by_what_they_belong_to() {
    let Some(case) = case30() else {
        return;
    };
    let table = Penalty::new([(2.0, 1000.0), (50.0, 5000.0), (f64::INFINITY, 1e6)]).unwrap();
    let mut soft = SoftLimits::default();
    soft.p_balance = Some(table.clone());
    soft.q_balance = Some(table.clone());
    soft.flow = Some(table);
    let options = with(soft);
    let model = AcOpfModel::with_options(&case, &options).unwrap();
    let solution = model.solve(&case, &options).unwrap();
    assert!(solution.converged());
    let mapped = model
        .map_start(&case, &model, &case, &solution.solver)
        .unwrap();
    assert_eq!(mapped, WarmStart::from_solution(&solution.solver));
    // From a hard model's solution, the shared variables are its and the slacks start at 0
    let hard_model = AcOpfModel::new(&case).unwrap();
    let hard = hard_model.solve(&case, &AcOpfOptions::default()).unwrap();
    let mapped = model
        .map_start(&case, &hard_model, &case, &hard.solver)
        .unwrap();
    let n = hard.solver.x.len();
    assert_eq!(mapped.x[..n], hard.solver.x[..]);
    assert!(mapped.x[n..].iter().all(|&x| x == 0.0));
    let warm = model
        .solve_from(&case, &options, OpfStart::Mapped(&mapped))
        .unwrap();
    assert!(warm.converged());
    assert!((warm.objective - solution.objective).abs() < 1e-6 * solution.objective);
}

fn dc_with(soft: SoftLimits) -> DcOpfOptions {
    DcOpfOptions::with_soft_limits(soft)
}

/// case30 with its DC OPF's most loaded branch rated at 90% of its flow there, which binds:
/// no flow limit binds in the DC OPF of case30 itself. Returns the case and the branch's row.
fn tight_case30() -> Option<(Case, usize)> {
    let mut case = case30()?;
    let free = dc_opf(&case).unwrap();
    let k = (0..case.branch.len())
        .filter(|&k| case.branch[k].rate_a_mva != 0.0)
        .max_by(|&a, &b| {
            let loading = |k: usize| free.pf_mw[k].abs() / case.branch[k].rate_a_mva;
            loading(a).total_cmp(&loading(b))
        })
        .unwrap();
    case.branch[k].rate_a_mva = 0.9 * free.pf_mw[k].abs();
    Some((case, k))
}

fn dc_flow(penalty: Penalty) -> DcOpfOptions {
    let mut soft = SoftLimits::default();
    soft.flow = Some(penalty);
    dc_with(soft)
}

/// The hard DC OPF's branch whose limit is worth most, and its worth ($/MWh)
fn dc_binding(solution: &DcOpfSolution) -> (usize, f64) {
    (0..solution.mu_sf.len())
        .map(|k| (k, solution.mu_sf[k] + solution.mu_st[k]))
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

#[test]
fn a_dc_flow_limit_priced_above_its_worth_holds() {
    let Some((case, tightened)) = tight_case30() else {
        return;
    };
    let hard = dc_opf(&case).unwrap();
    let (k, worth) = dc_binding(&hard);
    assert_eq!(k, tightened);
    let soft = dc_opf_with_options(
        &case,
        &dc_flow(Penalty::new([(f64::INFINITY, 10.0 * worth)]).unwrap()),
    )
    .unwrap();
    // Measured: the limit worth 16.8 $/MWh, the objective within 5.9e-7 of the hard OPF's,
    //   the outputs within 3.1e-5 MW, the slacks at most 4.8e-8 MW, the penalty 3.3e-4 $/hr
    assert!(hard.converged() && soft.converged());
    assert!(worth > 1.0, "a limit binds, at {worth} $/MWh");
    assert!((soft.objective - hard.objective).abs() <= 1e-6 * hard.objective);
    assert!(soft.overload_mw.iter().all(|&s| (0.0..1e-5).contains(&s)));
    for (k, (a, b)) in soft.pg_mw.iter().zip(&hard.pg_mw).enumerate() {
        assert!((a - b).abs() < 1e-3, "generator row {k}: {a} against {b}");
    }
    assert!(soft.penalty < 1e-3);
}

#[test]
fn a_dc_flow_limit_priced_below_its_worth_is_overloaded_until_it_is_worth_its_price() {
    let Some((case, tightened)) = tight_case30() else {
        return;
    };
    let hard = dc_opf(&case).unwrap();
    let (k, worth) = dc_binding(&hard);
    assert_eq!(k, tightened);
    let price = worth / 4.0;
    let soft = dc_opf_with_options(
        &case,
        &dc_flow(Penalty::new([(f64::INFINITY, price)]).unwrap()),
    )
    .unwrap();
    // Measured: 0.946 MW over, the slack within 1.3e-6 MW of it, the limit's worth within 7e-7
    //   of its price, and the objective 0.9% below the hard OPF's
    assert!(soft.converged());
    assert!(soft.objective < hard.objective - 1.0);
    // Each limited branch's slack covers its overload, either way; at an optimum it is it
    for (j, branch) in case.branch.iter().enumerate() {
        if branch.rate_a_mva != 0.0 {
            let overload = soft.pf_mw[j].abs() - branch.rate_a_mva;
            assert!(overload <= soft.overload_mw[j] + 1e-6, "branch row {j}");
        }
    }
    let overload = soft.pf_mw[k].abs() - case.branch[k].rate_a_mva;
    assert!(
        overload > 0.5 && (overload - soft.overload_mw[k]).abs() < 1e-5,
        "{overload}"
    );
    assert!((soft.mu_sf[k] + soft.mu_st[k] - price).abs() < 1e-4 * price);
    let penalty = price * soft.overload_mw.iter().sum::<f64>();
    assert!((soft.penalty - penalty).abs() < 1e-9 * penalty);
}

/// Each bus's injection less withdrawal, from the DC solution's flows (MW)
fn dc_imbalances(case: &Case, solution: &DcOpfSolution) -> Vec<f64> {
    let row = |label: usize| case.bus.iter().position(|b| b.bus_label == label).unwrap();
    let mut p: Vec<f64> = case.bus.iter().map(|b| -b.pd_mw - b.gs_mw).collect();
    for (g, generator) in case.generator.iter().enumerate() {
        if generator.status {
            p[row(generator.bus_label)] += solution.pg_mw[g];
        }
    }
    for (k, branch) in case.branch.iter().enumerate() {
        if branch.status {
            p[row(branch.from_label)] -= solution.pf_mw[k];
            p[row(branch.to_label)] += solution.pf_mw[k];
        }
    }
    p
}

#[test]
fn a_cheap_dc_balance_is_violated_by_its_blocks() {
    let Some(case) = case30() else {
        return;
    };
    let mut soft = SoftLimits::default();
    let p = Penalty::new([(2.0, 1.0), (f64::INFINITY, 1e4)]).unwrap();
    soft.p_balance = Some(p.clone());
    let solution = dc_opf_with_options(&case, &dc_with(soft)).unwrap();
    assert!(solution.converged());
    // Each bus's first block, at 1 $/MW, is cheaper than its generation, so each takes it:
    //   2 MW supplied from outside. Measured: every imbalance within 3.7e-6 MW of its block,
    //   and the penalty within 4.2e-4 $/hr of the blocks' cost
    assert!(solution.lam_p.iter().all(|&lam| lam > 1.0));
    assert!(solution
        .p_imbalance_mw
        .iter()
        .all(|&s| (s + 2.0).abs() < 1e-5));
    let worst = dc_imbalances(&case, &solution)
        .iter()
        .zip(&solution.p_imbalance_mw)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    assert!(worst < 1e-6, "{worst}");
    let cost: f64 = solution.p_imbalance_mw.iter().map(|&s| p.cost(s)).sum();
    assert!(
        (solution.penalty - cost).abs() < 1e-3,
        "{} {cost}",
        solution.penalty
    );
}

#[test]
fn an_infeasible_dc_load_is_shed_at_its_price() {
    let Some(mut case) = case30() else {
        return;
    };
    for bus in &mut case.bus {
        bus.pd_mw *= 2.0;
    }
    let capacity: f64 = case
        .generator
        .iter()
        .filter(|g| g.status)
        .map(|g| g.pmax_mw)
        .sum();
    let load: f64 = case.bus.iter().map(|b| b.pd_mw + b.gs_mw).sum();
    let hard = dc_opf(&case).unwrap();
    let mut soft = SoftLimits::default();
    let table = Penalty::new([(2.0, 1000.0), (50.0, 5000.0), (f64::INFINITY, 1e6)]).unwrap();
    soft.p_balance = Some(table.clone());
    soft.flow = Some(table.clone());
    let solution = dc_opf_with_options(&case, &dc_with(soft)).unwrap();
    // Twice the load is 378 MW, past the generators' 335 MW. Hard, the OPF fails; soft, it
    //   supplies at least the difference from outside the network, and, lossless, exactly
    //   the load less the generation. Measured: 59.2 MW supplied and 4.8 MW of overload, the
    //   generators at 319 MW of their 335 (the flow limits keep the rest out)
    assert!(!hard.converged());
    assert!(solution.converged(), "{:?}", solution.status);
    // MIPS converges on Table 50's prices itself, scaled (unscaled, it fails on its first step)
    assert!(solution.first_attempt.is_none());
    assert!(load > capacity + 10.0, "{load} {capacity}");
    let supplied: f64 = solution.p_imbalance_mw.iter().sum();
    let generated: f64 = solution.pg_mw.iter().sum();
    assert!(supplied < capacity - load, "{supplied}");
    assert!(
        (generated - load - supplied).abs() < 1e-6,
        "{generated} {supplied}"
    );
    let cost: f64 = (solution.p_imbalance_mw.iter())
        .chain(&solution.overload_mw)
        .map(|&s| table.cost(s))
        .sum();
    assert!(
        (solution.penalty - cost).abs() < 1e-6 * cost,
        "{} {cost}",
        solution.penalty
    );
    assert!(solution.objective > solution.penalty);
}

#[test]
fn a_dc_model_is_built_for_its_soft_limits_blocks() {
    let Some(case) = case30() else {
        return;
    };
    let three = dc_flow(Penalty::new([(2.0, 1.0), (5.0, 2.0), (f64::INFINITY, 3.0)]).unwrap());
    let model = DcOpfModel::with_options(&case, &three).unwrap();
    let refused = |options: &DcOpfOptions| {
        assert!(matches!(
            model.solve(&case, options),
            Err(PowerflowError::OptionsMismatch {
                option: "soft_limits"
            })
        ));
    };
    refused(&DcOpfOptions::default());
    refused(&dc_flow(Penalty::new([(f64::INFINITY, 3.0)]).unwrap()));
    let other = dc_flow(Penalty::new([(1.0, 4.0), (3.0, 5.0), (f64::INFINITY, 6.0)]).unwrap());
    assert_eq!(
        model.solve(&case, &other).unwrap().solver,
        dc_opf_with_options(&case, &other).unwrap().solver
    );
    // A DC OPF has no reactive balance
    let mut reactive = SoftLimits::default();
    reactive.q_balance = Some(Penalty::new([(f64::INFINITY, 1.0)]).unwrap());
    for result in [
        DcOpfModel::with_options(&case, &dc_with(reactive.clone())).err(),
        dc_opf_with_options(&case, &dc_with(reactive)).err(),
    ] {
        assert!(matches!(
            result,
            Some(PowerflowError::InvalidPenalty { .. })
        ));
    }
}

#[test]
fn a_dc_warm_start_maps_the_slacks_by_what_they_belong_to() {
    let Some(case) = case30() else {
        return;
    };
    let table = Penalty::new([(2.0, 1000.0), (50.0, 5000.0), (f64::INFINITY, 1e6)]).unwrap();
    let mut soft = SoftLimits::default();
    soft.p_balance = Some(table.clone());
    soft.flow = Some(table);
    let options = dc_with(soft);
    let model = DcOpfModel::with_options(&case, &options).unwrap();
    let solution = model.solve(&case, &options).unwrap();
    assert!(solution.converged() && solution.first_attempt.is_none());
    let mapped = model
        .map_start(&case, &model, &case, &solution.solver)
        .unwrap();
    assert_eq!(mapped, WarmStart::from_solution(&solution.solver));
    let hard_model = DcOpfModel::new(&case).unwrap();
    let hard = hard_model.solve(&case, &DcOpfOptions::default()).unwrap();
    let mapped = model
        .map_start(&case, &hard_model, &case, &hard.solver)
        .unwrap();
    let n = hard.solver.x.len();
    assert_eq!(mapped.x[..n], hard.solver.x[..]);
    assert!(mapped.x[n..].iter().all(|&x| x == 0.0));
    let warm = model
        .solve_from(&case, &options, OpfStart::Mapped(&mapped))
        .unwrap();
    // MIPS, scaled by 1e-4, stops within its tolerances of the scaled objective: measured,
    //   565.20711 cold and 565.20597 warm, the predictor-corrector's optimum
    assert!(warm.converged());
    assert!(
        (warm.objective - solution.objective).abs() < 1e-5 * solution.objective,
        "{} {} {:?}",
        warm.objective,
        solution.objective,
        warm.status
    );
}
