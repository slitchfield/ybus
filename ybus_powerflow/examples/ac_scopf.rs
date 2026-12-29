//! Runs one GO Challenge 1 scenario's AC SCOPF (`scopf::ac`), for phase S6's trials and survey
//! (`docs/ScopfChecklist.md`).
//!
//! Usage: `ac_scopf <scenario-dir> <out-dir> [<setting>=<value>...]`, or `ac_scopf --header`.
//!
//! - **The loop:** `par_ac_scopf`, at its defaults but for the settings given, by
//!   `AcScopfOptions`' field names, such as `voltage_margin_pu=0.01`.
//! - **Into `<out-dir>/rounds.csv`** goes each round's record.
//! - **On standard output,** one row, in the columns `--header` prints. `score` is the
//!   competition's, against `c_slack`; `rescored_gap` is the answer's objective less the
//!   evaluator's own score of its solution, which should be 0.

use std::fmt::Write as _;
use std::path::Path;
use std::str::FromStr;
use std::time::Instant;

use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::scopf::ac::{par_ac_scopf, AcScopfOptions, AcScopfSolution, AcScopfStop};
use ybus_powerflow::scopf::evaluation::Evaluator;

const HEADER: &str = "scenario,contingencies,stop,rounds,best_round,round0_objective,objective,\
    cost,base_penalty,contingency_penalty,infeasible,max_hard_violation,c_slack,score,\
    rescored_gap,power_flow,no_participants,failed,voltage,costlier,held,fell_back,cuts_dropped,\
    iterations_max,solve_seconds,response_seconds,loop_seconds,read_seconds";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(String::as_str) == Some("--header") {
        println!("{HEADER}");
        return;
    }
    let [scenario, out, settings @ ..] = &args[..] else {
        fail("usage: ac_scopf <scenario-dir> <out-dir> [<setting>=<value>...]");
    };
    let mut options = AcScopfOptions::default();
    for setting in settings {
        if let Err(err) = set(&mut options, setting) {
            fail(&err);
        }
    }
    if let Err(err) = run(Path::new(scenario), Path::new(out), &options) {
        fail(&format!("{scenario}: {err}"));
    }
}

fn fail(message: &str) -> ! {
    eprintln!("{message}");
    std::process::exit(1)
}

/// Sets the field that `setting`, a `name=value`, names
fn set(options: &mut AcScopfOptions, setting: &str) -> Result<(), String> {
    fn parsed<T: FromStr>(setting: &str, value: &str) -> Result<T, String> {
        value
            .parse()
            .map_err(|_| format!("{setting}: the value can't be read"))
    }
    let (name, value) = (setting.split_once('='))
        .ok_or_else(|| format!("{setting}: a setting is <name>=<value>"))?;
    match name {
        "voltage_margin_pu" => options.voltage_margin_pu = parsed(setting, value)?,
        "voltage_price" => options.voltage_price = parsed(setting, value)?,
        "cuts_per_round" => options.cuts_per_round = parsed(setting, value)?,
        "overload_mva" => options.overload_mva = parsed(setting, value)?,
        "near_limit" => options.near_limit = parsed(setting, value)?,
        "max_rounds" => options.max_rounds = parsed(setting, value)?,
        "min_improvement" => options.min_improvement = parsed(setting, value)?,
        "stall_rounds" => options.stall_rounds = parsed(setting, value)?,
        _ => return Err(format!("{setting}: there's no such setting")),
    }
    Ok(())
}

fn run(scenario: &Path, out: &Path, options: &AcScopfOptions) -> Result<(), String> {
    let e = |err: ybus_powerflow::PowerflowError| err.to_string();
    let started = Instant::now();
    let instance = GoInstance::from_scenario_dir(scenario).map_err(e)?;
    let read_seconds = started.elapsed().as_secs_f64();
    std::fs::create_dir_all(out).map_err(|err| err.to_string())?;
    let evaluator = Evaluator::new(&instance).map_err(e)?;

    let started = Instant::now();
    let solution = par_ac_scopf(&evaluator, options).map_err(e)?;
    let loop_seconds = started.elapsed().as_secs_f64();
    std::fs::write(out.join("rounds.csv"), rounds_csv(&solution)).map_err(|err| err.to_string())?;

    let evaluation = &solution.evaluation;
    let rescored = evaluator.evaluate(&solution.solution).map_err(e)?;
    let c_slack = evaluator.c_slack().objective;
    let stop = match solution.stop {
        AcScopfStop::NothingToTighten => "nothing to tighten".to_string(),
        AcScopfStop::NotImproving => "not improving".to_string(),
        AcScopfStop::RoundLimit => "round limit".to_string(),
        AcScopfStop::NotConverged {
            round,
            status,
            iterations,
        } => format!("not converged: round {round}; {status:?}; {iterations} iterations"),
        other => format!("{other:?}"),
    };
    let rounds = &solution.rounds;
    let sources = rounds[solution.best_round].sources;
    let contingency_penalty: f64 = evaluation.contingencies.iter().map(|c| c.penalty).sum();
    let solve: f64 = rounds.iter().map(|r| r.solve_time.as_secs_f64()).sum();
    let respond: f64 = rounds.iter().map(|r| r.response_time.as_secs_f64()).sum();
    println!(
        "{},{},{stop},{},{},{:?},{:?},{:?},{:?},{contingency_penalty:?},{},{:?},{c_slack:?},\
         {:?},{:?},{},{},{},{},{},{},{},{},{},{solve:.3},{respond:.3},{loop_seconds:.3},\
         {read_seconds:.3}",
        scenario.display(),
        instance.outages.len(),
        rounds.len(),
        solution.best_round,
        rounds[0].objective,
        evaluation.objective,
        evaluation.cost,
        evaluation.base.penalty,
        evaluation.infeasible,
        evaluation.max_hard_violation,
        evaluation.score(c_slack),
        evaluation.objective - rescored.objective,
        sources.power_flow,
        sources.no_participants,
        sources.failed,
        sources.infeasible,
        sources.costlier,
        sources.voltage_held,
        rounds.iter().filter(|r| r.fell_back).count(),
        rounds.iter().map(|r| r.cuts_dropped).sum::<usize>(),
        rounds.iter().map(|r| r.iterations).max().unwrap_or(0),
    );
    Ok(())
}

/// Each round's record, as CSV
fn rounds_csv(solution: &AcScopfSolution) -> String {
    let mut text = String::from(
        "round,objective,cost,infeasible,power_flow,no_participants,failed,voltage,costlier,\
         held,margin,cuts,targets,cuts_dropped,cuts_added,cuts_tightened,targets_moved,fell_back,iterations,\
         solve_seconds,response_seconds\n",
    );
    for (r, round) in solution.rounds.iter().enumerate() {
        let sources = round.sources;
        writeln!(
            text,
            "{r},{:?},{:?},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{:.3},{:.3}",
            round.objective,
            round.cost,
            round.infeasible,
            sources.power_flow,
            sources.no_participants,
            sources.failed,
            sources.infeasible,
            sources.costlier,
            sources.voltage_held,
            round.margin,
            round.cuts,
            round.targets,
            round.cuts_dropped,
            round.cuts_added,
            round.cuts_tightened,
            round.targets_moved,
            round.fell_back,
            round.iterations,
            round.solve_time.as_secs_f64(),
            round.response_time.as_secs_f64(),
        )
        .expect("a String takes any write");
    }
    text
}
