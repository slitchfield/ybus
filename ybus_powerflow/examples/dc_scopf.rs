//! Runs one GO Challenge 1 scenario's DC SCOPF by contingency screening (`scopf::dc`), for phase
//! S5's survey (`docs/ScopfChecklist.md`), and checks it against the survey's bar.
//!
//! Usage: `dc_scopf <scenario-dir> <out-dir>`, or `dc_scopf --header`.
//!
//! - **The loop:** `par_dc_scopf` at its defaults, its check in parallel, every OPF's
//!   factorizations serial. Also the hard DC OPF, for its cost.
//! - **The cross-check (the bar's item 3):** the final dispatch's ten contingencies with the
//!   largest worst-branch excess, each recomputed by a DC power flow of its outage: the case at
//!   the final outputs with each bus's imbalance taken off its load, so its angles are the
//!   OPF's; a branch outage takes the branch out, and a generator outage sets the outputs as
//!   the evaluator's (86) does at the check's `Δ`. `crosscheck_max_mw` is the largest
//!   difference from the check's flows over every branch of the ten.
//! - **The bookkeeping (item 4):** `unsettled` counts the pairs over the tolerance at the final
//!   dispatch without a cut whose flow is the check's within the tolerance, and
//!   `penalty_gap` is the cuts' penalty less their violations priced here, block by block.
//! - **Into `<out-dir>/rounds.csv`** goes each round's record.
//! - **On standard output,** one row, in the columns `--header` prints.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::case::Case;
use ybus_powerflow::dc::{dc_power_flow, DcModel, DcOptions};
use ybus_powerflow::opf::ac::Penalty;
use ybus_powerflow::opf::dc::dc_opf;
use ybus_powerflow::opf::{LinearConstraint, OpfVariable};
use ybus_powerflow::scopf::dc::{
    par_dc_scopf, ContingencyCheck, DcCheck, DcScopfOptions, DcScopfSolution, DcScopfStop,
    PostOutage, Unchecked,
};
use ybus_powerflow::scopf::evaluation::{contingency_flow_penalty, Evaluator};

const HEADER: &str = "scenario,contingencies,stop,rounds,cuts,cuts_generator,cuts_remade,\
    unchecked_islands,unchecked_short,unchecked_several,dc_opf_status,dc_opf_cost,round0_cost,\
    final_cost,base_penalty,cut_penalty,round0_overloaded,final_overloaded,final_settled,\
    round0_largest_mw,final_largest_mw,settled_at_edge,crosscheck_contingencies,\
    crosscheck_max_mw,unsettled,penalty_gap,iterations_max,solve_seconds,check_seconds,\
    loop_seconds,dc_opf_seconds,read_seconds";

/// How close to Table 50's block edge, 2 + 50 MW, a settled overload is counted at it (MW)
const EDGE_TOLERANCE_MW: f64 = 1e-2;
/// Table 50's first two blocks, whose sum is the edge (MW)
const EDGE_MW: f64 = 52.0;
/// How many contingencies the cross-check recomputes
const CROSSCHECKED: usize = 10;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(String::as_str) == Some("--header") {
        println!("{HEADER}");
        return;
    }
    let positional: Vec<PathBuf> = args.iter().map(PathBuf::from).collect();
    let [scenario, out] = positional.as_slice() else {
        fail("usage: dc_scopf <scenario-dir> <out-dir>");
    };
    if let Err(err) = run(scenario, out) {
        fail(&format!("{}: {err}", scenario.display()));
    }
}

fn fail(message: &str) -> ! {
    eprintln!("{message}");
    std::process::exit(1)
}

fn run(scenario: &Path, out: &Path) -> Result<(), String> {
    let e = |err: ybus_powerflow::PowerflowError| err.to_string();
    let started = Instant::now();
    let instance = GoInstance::from_scenario_dir(scenario).map_err(e)?;
    let read_seconds = started.elapsed().as_secs_f64();
    std::fs::create_dir_all(out).map_err(|err| err.to_string())?;
    let evaluator = Evaluator::new(&instance).map_err(e)?;
    let options = DcScopfOptions::default();

    // Serial factorizations within each OPF, so its times compare with earlier surveys'; the
    //   check runs its contingencies in parallel
    let started = Instant::now();
    let hard = ybus_sparse::compressed_matrix::serially(|| dc_opf(&instance.case)).map_err(e)?;
    let dc_opf_seconds = started.elapsed().as_secs_f64();
    let started = Instant::now();
    let solution = ybus_sparse::compressed_matrix::serially(|| par_dc_scopf(&evaluator, &options))
        .map_err(e)?;
    let loop_seconds = started.elapsed().as_secs_f64();
    std::fs::write(out.join("rounds.csv"), rounds_csv(&solution)).map_err(|err| err.to_string())?;

    let check = DcCheck::new(&evaluator).map_err(e)?;
    let (va, pg) = (&solution.opf.va_deg, &solution.opf.pg_mw);
    let ratings: Vec<f64> = instance.case.branch.iter().map(|b| b.rate_c_mva).collect();
    let tolerance = options.tolerance_mw;

    // The unchecked contingencies by kind
    let (mut islands, mut short, mut several) = (0, 0, 0);
    for result in &solution.check {
        match result {
            ContingencyCheck::Unchecked(Unchecked::Islands { .. }) => islands += 1,
            ContingencyCheck::Unchecked(Unchecked::Short { .. }) => short += 1,
            ContingencyCheck::Unchecked(_) => several += 1,
            _ => {}
        }
    }

    // Item 4: every pair over the tolerance settled, and the cuts' penalty
    let (mut unsettled, mut at_edge) = (0, 0);
    for (c, result) in solution.check.iter().enumerate() {
        let ContingencyCheck::Checked(overloads) = result else {
            continue;
        };
        if overloads.overloaded == 0 {
            continue;
        }
        let PostOutage::Flows(flows) = check.post_outage(c, va, pg).map_err(e)? else {
            return Err(format!("contingency {c} checked, but its flows aren't"));
        };
        let outaged = &instance.outages[c].branches;
        for (k, branch) in instance.case.branch.iter().enumerate() {
            if !branch.status || outaged.contains(&k) {
                continue;
            }
            let excess = flows.pf_mw()[k].abs() - ratings[k];
            if excess <= tolerance {
                continue;
            }
            let settled = (solution.cuts.iter())
                .filter(|cut| (cut.contingency, cut.branch) == (c, k))
                .any(|cut| {
                    let flow = cut_flow(&cut.constraint, ratings[k], va, pg);
                    (flow - flows.pf_mw()[k]).abs() <= tolerance
                });
            if settled {
                if (excess - EDGE_MW).abs() <= EDGE_TOLERANCE_MW {
                    at_edge += 1;
                }
            } else {
                unsettled += 1;
            }
        }
    }
    let penalty = contingency_flow_penalty(instance.outages.len());
    let priced_here: f64 = (solution.opf.constraint_violation.iter())
        .map(|&v| price(&penalty, v))
        .sum();
    let last = solution.rounds.last();
    let cut_penalty = last.map_or(0.0, |r| r.cut_penalty);
    let penalty_gap = cut_penalty - priced_here;

    // Item 3: the ten largest worst-branch excesses, by a DC power flow of each outage
    let mut worst: Vec<(usize, f64)> = (solution.check.iter().enumerate())
        .filter_map(|(c, result)| match result {
            ContingencyCheck::Checked(o) => o.worst.map(|w| (c, w.excess_mw)),
            _ => None,
        })
        .collect();
    worst.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    worst.truncate(CROSSCHECKED);
    let base = base_case(&instance.case, pg, &solution.opf.p_imbalance_mw);
    let mut crosscheck_max = 0.0_f64;
    for &(c, _) in &worst {
        let PostOutage::Flows(flows) = check.post_outage(c, va, pg).map_err(e)? else {
            return Err(format!("contingency {c} checked, but its flows aren't"));
        };
        let expected = reference(&evaluator, &base, c, flows.delta_mw).map_err(e)?;
        for (found, expected) in flows.pf_mw().iter().zip(&expected) {
            crosscheck_max = crosscheck_max.max((found - expected).abs());
        }
    }

    let first = solution.rounds.first();
    let stop = match solution.stop {
        DcScopfStop::Secure => "secure".to_string(),
        DcScopfStop::RoundLimit => "round limit".to_string(),
        DcScopfStop::NotConverged {
            round,
            status,
            iterations,
        } => format!("not converged: round {round}; {status:?}; {iterations} iterations"),
        other => format!("{other:?}"),
    };
    let cuts_generator = (solution.cuts.iter())
        .filter(|cut| !instance.outages[cut.contingency].generators.is_empty())
        .count();
    let cuts_remade: usize = solution.rounds.iter().map(|r| r.cuts_remade).sum();
    let iterations_max = solution
        .rounds
        .iter()
        .map(|r| r.iterations)
        .max()
        .unwrap_or(0);
    let solve: f64 = solution
        .rounds
        .iter()
        .map(|r| r.solve_time.as_secs_f64())
        .sum();
    let check_seconds: f64 = solution
        .rounds
        .iter()
        .map(|r| r.check_time.as_secs_f64())
        .sum();
    let field = |value: Option<f64>| value.map_or(String::new(), |v| format!("{v:?}"));
    println!(
        "{},{},{stop},{},{},{cuts_generator},{cuts_remade},{islands},{short},{several},{:?},{:?},\
         {},{},{},{cut_penalty:?},{},{},{},{},{},{at_edge},{},{crosscheck_max:?},{unsettled},\
         {penalty_gap:?},{iterations_max},{solve:.3},{check_seconds:.3},{loop_seconds:.3},\
         {dc_opf_seconds:.3},{read_seconds:.3}",
        scenario.display(),
        instance.outages.len(),
        solution.rounds.len(),
        solution.cuts.len(),
        hard.status,
        hard.objective,
        field(first.map(|r| r.generation_cost)),
        field(last.map(|r| r.generation_cost)),
        field(last.map(|r| r.base_penalty)),
        first.map_or(String::new(), |r| r.overloaded.to_string()),
        last.map_or(String::new(), |r| r.overloaded.to_string()),
        last.map_or(String::new(), |r| r.settled.to_string()),
        field(first.map(|r| r.largest_overload_mw)),
        field(last.map(|r| r.largest_overload_mw)),
        worst.len(),
    );
    Ok(())
}

/// Each round's record, as CSV
fn rounds_csv(solution: &DcScopfSolution) -> String {
    let mut text = String::from(
        "round,cuts,cuts_added,cuts_remade,generation_cost,base_penalty,cut_penalty,\
         largest_overload_mw,overloaded,settled,candidates,unchecked,iterations,solve_seconds,\
         check_seconds\n",
    );
    for (r, round) in solution.rounds.iter().enumerate() {
        writeln!(
            text,
            "{r},{},{},{},{:?},{:?},{:?},{:?},{},{},{},{},{},{:.3},{:.3}",
            round.cuts,
            round.cuts_added,
            round.cuts_remade,
            round.generation_cost,
            round.base_penalty,
            round.cut_penalty,
            round.largest_overload_mw,
            round.overloaded,
            round.settled,
            round.candidates,
            round.unchecked,
            round.iterations,
            round.solve_time.as_secs_f64(),
            round.check_time.as_secs_f64(),
        )
        .expect("a String takes any write");
    }
    text
}

/// A violation's price at `penalty`'s blocks, in turn: the loop's own pricing, written again
fn price(penalty: &Penalty, violation: f64) -> f64 {
    let mut start = 0.0;
    let mut total = 0.0;
    for block in penalty.blocks() {
        let end = start + block.size;
        total += (violation.min(end) - start).max(0.0) * block.price;
        start = end;
    }
    total
}

/// A cut's flow (MW): its terms' value plus the constant its bounds carry, `rating − upper`
fn cut_flow(cut: &LinearConstraint, rating: f64, va_deg: &[f64], pg_mw: &[f64]) -> f64 {
    let value: f64 = (cut.terms.iter())
        .map(|&(variable, a)| match variable {
            OpfVariable::Va(i) => a * va_deg[i],
            OpfVariable::Pg(k) => a * pg_mw[k],
            _ => unreachable!("a DC cut has only angles and real outputs"),
        })
        .sum();
    value + rating - cut.upper
}

/// The case at the outputs `pg_mw`, each bus's imbalance (its injection less its withdrawal)
/// added to its load, so a DC power flow's angles are the OPF's
fn base_case(case: &Case, pg_mw: &[f64], imbalance_mw: &[f64]) -> Case {
    let mut base = case.clone();
    for (generator, &pg) in base.generator.iter_mut().zip(pg_mw) {
        generator.pg_mw = pg;
    }
    for (bus, &imbalance) in base.bus.iter_mut().zip(imbalance_mw) {
        bus.pd_mw += imbalance;
    }
    base
}

/// Contingency `c`'s flows by a DC power flow of its outage from `base`, with the evaluator's
/// response at `delta_mw`
fn reference(
    evaluator: &Evaluator,
    base: &Case,
    c: usize,
    delta_mw: f64,
) -> Result<Vec<f64>, ybus_powerflow::PowerflowError> {
    let outage = &evaluator.instance().outages[c];
    if let Some(&k) = outage.branches.first() {
        if base.branch[k].status {
            let model = DcModel::new(base)?;
            let study = model.study(&DcOptions::default())?;
            return Ok(study.solve_outage(base, &[k])?.pf_mw);
        }
    }
    let outputs: Vec<f64> = base.generator.iter().map(|g| g.pg_mw).collect();
    let responded = if outage.generators.is_empty() {
        outputs
    } else {
        evaluator.contingency_real_power(c, &outputs, delta_mw)?
    };
    let mut after = base.clone();
    for (generator, pg) in after.generator.iter_mut().zip(responded) {
        generator.pg_mw = pg;
    }
    Ok(dc_power_flow(&after)?.pf_mw)
}
