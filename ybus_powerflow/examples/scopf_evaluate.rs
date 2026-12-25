//! Scores one GO Challenge 1 scenario's `c_slack` solution and its baselines with
//! `scopf::evaluation`, for phase S2's cross-check against the competition's `evaluation.py`
//! and the S2 and S3 surveys (`docs/ScopfChecklist.md`).
//!
//! Usage: `scopf_evaluate <scenario-dir> <out-dir> [--trim N] [--no-files] [--soft]`, or
//! `scopf_evaluate --header`.
//!
//! - **The solutions:** `c_slack`'s (`ScopfSolution::c_slack`), and the baseline: the AC OPF's
//!   base case, with the library's default options, carried over (`ScopfSolution::carry_over`).
//!   With `--soft`, a third, `soft`: the same with Challenge 1's soft limits
//!   (`scopf::evaluation::base_case_soft_limits`).
//! - **`--trim N`** keeps the first `N` contingencies in `case.con`'s order, plus the first
//!   generator outage if none is among them, and writes that list to `<out-dir>/case.con` for
//!   another evaluator to read.
//! - **Into `<out-dir>/<solution>/`** go `solution1.txt` and `solution2.txt` (unless
//!   `--no-files`) and `detail.csv`, the base case's and each contingency's row in the columns
//!   of `evaluation.py`'s detail file. Locations are bus numbers, `bus/id` for generators and
//!   `from/to/circuit` for branches.
//! - **On standard output,** a summary row per solution, in the columns `--header` prints.
//!   Besides the totals, each has the base case's penalty, its largest balance and flow
//!   violations (p.u.), and how many contingencies are infeasible. The baseline's adds the AC
//!   OPF's status, iterations and time, the status of the first solver where it fell back, and
//!   the OPF's own penalty (`AcOpfSolution::penalty`, 0 without soft limits).
//!   If the AC OPF returns an error, the baseline's row has its message as the status and
//!   `c_slack`'s objective as its score, the competition's rule, and nothing else.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use ybus_powerflow::case::go::{ContingencyEvent, GoInstance};
use ybus_powerflow::opf::ac::{ac_opf_with_options, AcOpfOptions};
use ybus_powerflow::scopf::evaluation::{
    base_case_soft_limits, CaseEvaluation, Evaluation, Evaluator, Violation,
};
use ybus_powerflow::scopf::{OperatingPoint, ScopfSolution};

const HEADER: &str = "scenario,solution,contingencies,objective,cost,penalty,infeasible,\
    max_soft_violation,max_hard_violation,c_slack,score,opf_status,opf_seconds,eval_seconds,\
    read_seconds,base_penalty,base_max_balance,base_max_flow,infeasible_contingencies,\
    opf_iterations,opf_first_attempt,opf_penalty";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(String::as_str) == Some("--header") {
        println!("{HEADER}");
        return;
    }
    let mut positional = Vec::new();
    let mut trim = None;
    let mut files = true;
    let mut soft = false;
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        match arg.as_str() {
            "--trim" => {
                let n = rest.next().and_then(|n| n.parse::<usize>().ok());
                trim = Some(n.unwrap_or_else(|| fail("--trim needs a count")));
            }
            "--no-files" => files = false,
            "--soft" => soft = true,
            _ => positional.push(PathBuf::from(arg)),
        }
    }
    let [scenario, out] = positional.as_slice() else {
        fail("usage: scopf_evaluate <scenario-dir> <out-dir> [--trim N] [--no-files] [--soft]");
    };
    if let Err(err) = run(scenario, out, trim, files, soft) {
        fail(&format!("{}: {err}", scenario.display()));
    }
}

fn fail(message: &str) -> ! {
    eprintln!("{message}");
    std::process::exit(1)
}

fn run(
    scenario: &Path,
    out: &Path,
    trim: Option<usize>,
    files: bool,
    soft: bool,
) -> Result<(), String> {
    let started = Instant::now();
    let mut instance = GoInstance::from_scenario_dir(scenario).map_err(|e| e.to_string())?;
    let read_seconds = started.elapsed().as_secs_f64();
    std::fs::create_dir_all(out).map_err(|e| e.to_string())?;
    if let Some(n) = trim {
        trim_contingencies(&mut instance, n);
        std::fs::write(out.join("case.con"), con_text(&instance)).map_err(|e| e.to_string())?;
    }
    let evaluator = Evaluator::new(&instance).map_err(|e| e.to_string())?;
    let started = Instant::now();
    let c_slack_solution = ScopfSolution::c_slack(&instance);
    let c_slack = evaluator
        .evaluate(&c_slack_solution)
        .map_err(|e| e.to_string())?;
    let c_slack_seconds = started.elapsed().as_secs_f64();

    let name = scenario.display();
    let count = instance.contingencies.contingencies.len();
    let cap = c_slack.objective;
    let row = |label: &str, evaluation: &Evaluation, opf: &str, seconds: f64, tail: &str| {
        let v = &evaluation.base.violations;
        let balance = v.p_balance.value.max(v.q_balance.value);
        let flow = [v.line_from, v.line_to, v.transformer_from, v.transformer_to]
            .iter()
            .fold(0.0_f64, |m, x| m.max(x.value));
        let infeasible = evaluation
            .contingencies
            .iter()
            .filter(|c| c.infeasible)
            .count();
        println!(
            "{name},{label},{count},{:?},{:?},{:?},{},{:?},{:?},{cap:?},{:?},{opf},{seconds:.3},\
             {read_seconds:.3},{:?},{balance:?},{flow:?},{infeasible},{tail}",
            evaluation.objective,
            evaluation.cost,
            evaluation.penalty,
            u8::from(evaluation.infeasible),
            evaluation.max_soft_violation,
            evaluation.max_hard_violation,
            evaluation.score(cap),
            evaluation.base.penalty,
        );
    };
    let write = |label: &str, solution: &ScopfSolution, evaluation: &Evaluation| {
        let folder = out.join(label);
        std::fs::create_dir_all(&folder).map_err(|e| e.to_string())?;
        if files {
            solution
                .write_files(
                    &instance,
                    folder.join("solution1.txt"),
                    folder.join("solution2.txt"),
                )
                .map_err(|e| e.to_string())?;
        }
        std::fs::write(folder.join("detail.csv"), detail(&instance, evaluation))
            .map_err(|e| e.to_string())
    };
    write("c_slack", &c_slack_solution, &c_slack)?;
    // c_slack has no OPF: its status, time, iterations, first attempt and penalty are empty
    row("c_slack", &c_slack, ",", c_slack_seconds, ",,");

    let mut baselines = vec![("baseline", AcOpfOptions::default())];
    if soft {
        let mut options = AcOpfOptions::default();
        options.soft_limits = base_case_soft_limits();
        baselines.push(("soft", options));
    }
    for (label, options) in baselines {
        let started = Instant::now();
        let opf = match ac_opf_with_options(&instance.case, &options) {
            Ok(opf) => opf,
            Err(err) => {
                // It scores c_slack's objective, as the competition scored a failure
                let message = err.to_string().replace([',', '\n'], ";");
                println!(
                    "{name},{label},{count},,,,,,,{cap:?},{cap:?},error: {message},{:.3},,\
                     {read_seconds:.3},,,,,,,",
                    started.elapsed().as_secs_f64()
                );
                continue;
            }
        };
        let opf_seconds = started.elapsed().as_secs_f64();
        let base = OperatingPoint::from_ac_opf(&instance, &opf).map_err(|e| e.to_string())?;
        let solution = ScopfSolution::carry_over(&instance, base);
        let started = Instant::now();
        let evaluation = evaluator.evaluate(&solution).map_err(|e| e.to_string())?;
        let seconds = started.elapsed().as_secs_f64();
        write(label, &solution, &evaluation)?;
        let first = opf
            .first_attempt
            .as_ref()
            .map(|s| format!("{:?}", s.status))
            .unwrap_or_default();
        row(
            label,
            &evaluation,
            &format!("{:?},{opf_seconds:.3}", opf.status),
            seconds,
            &format!("{},{first},{:?}", opf.iterations, opf.penalty),
        );
    }
    Ok(())
}

/// Keeps the first `n` contingencies, plus the first generator outage if none is among them,
/// in their order
fn trim_contingencies(instance: &mut GoInstance, n: usize) {
    let all = &instance.contingencies.contingencies;
    let is_generator = |c: usize| matches!(all[c].event, Some(ContingencyEvent::Generator { .. }));
    let mut keep: Vec<usize> = (0..all.len().min(n)).collect();
    if !keep.iter().any(|&c| is_generator(c)) {
        if let Some(c) = (0..all.len()).find(|&c| is_generator(c)) {
            keep.push(c);
        }
    }
    let contingencies = keep.iter().map(|&c| all[c].clone()).collect();
    let outages = keep.iter().map(|&c| instance.outages[c].clone()).collect();
    instance.contingencies.contingencies = contingencies;
    instance.outages = outages;
}

/// The instance's contingencies as `case.con` text
fn con_text(instance: &GoInstance) -> String {
    let mut text = String::new();
    for contingency in &instance.contingencies.contingencies {
        writeln!(text, "CONTINGENCY {}", contingency.label).unwrap();
        match &contingency.event {
            Some(ContingencyEvent::Branch { from, to, circuit }) => {
                writeln!(
                    text,
                    "OPEN BRANCH FROM BUS {from} TO BUS {to} CIRCUIT {circuit}"
                )
                .unwrap();
            }
            Some(ContingencyEvent::Generator { bus, id }) => {
                writeln!(text, "REMOVE UNIT {id} FROM BUS {bus}").unwrap();
            }
            Some(_) => panic!("an event this example doesn't write"),
            None => {}
        }
        text.push_str("END\n");
    }
    text.push_str("END\n");
    text
}

/// `evaluation.py`'s detail file: a header, the base case's row, and each contingency's
fn detail(instance: &GoInstance, evaluation: &Evaluation) -> String {
    let raw = &instance.raw;
    let bus = |row: usize| raw.buses[row].bus_label.to_string();
    let generator = |row: usize| {
        let g = &raw.generators[row];
        format!("{}/{}", g.bus_label, g.id)
    };
    let branch = |row: usize| {
        if row < raw.lines.len() {
            let l = &raw.lines[row];
            format!("{}/{}/{}", l.from_label, l.to_label, l.circuit)
        } else {
            let t = &raw.transformers[row - raw.lines.len()];
            format!("{}/{}/{}", t.from_label, t.to_label, t.circuit)
        }
    };
    let pair = |v: Violation, key: &dyn Fn(usize) -> String| {
        format!("{},{:?}", v.row.map(key).unwrap_or_default(), v.value)
    };
    let row = |label: &str, case: &CaseEvaluation, cost: f64, objective: f64| {
        let v = &case.violations;
        let pairs = [
            pair(v.vm_max, &bus),
            pair(v.vm_min, &bus),
            pair(v.bs_max, &bus),
            pair(v.bs_min, &bus),
            pair(v.p_balance, &bus),
            pair(v.q_balance, &bus),
            pair(v.pg_max, &generator),
            pair(v.pg_min, &generator),
            pair(v.qg_max, &generator),
            pair(v.qg_min, &generator),
            pair(v.pvpq_under, &generator),
            pair(v.pvpq_over, &generator),
            pair(v.line_from, &branch),
            pair(v.line_to, &branch),
            pair(v.transformer_from, &branch),
            pair(v.transformer_to, &branch),
        ];
        format!(
            "{label},{},{:?},{cost:?},{objective:?},{}\n",
            u8::from(case.infeasible),
            case.penalty,
            pairs.join(",")
        )
    };
    let mut text = String::from(
        "ctg,infeas,pen,cost,obj,vmax-idx,vmax-val,vmin-idx,vmin-val,bmax-idx,bmax-val,bmin-idx,\
         bmin-val,pbal-idx,pbal-val,qbal-idx,qbal-val,pgmax-idx,pgmax-val,pgmin-idx,pgmin-val,\
         qgmax-idx,qgmax-val,qgmin-idx,qgmin-val,qvg1-idx,qvg1-val,qvg2-idx,qvg2-val,\
         lineomax-idx,lineomax-val,linedmax-idx,linedmax-val,xfmromax-idx,xfmromax-val,\
         xfmrdmax-idx,xfmrdmax-val\n",
    );
    let mut objective = evaluation.cost + evaluation.base.penalty;
    text += &row("", &evaluation.base, evaluation.cost, objective);
    for (case, contingency) in evaluation
        .contingencies
        .iter()
        .zip(&instance.contingencies.contingencies)
    {
        objective += case.penalty;
        text += &row(&contingency.label, case, 0.0, objective);
    }
    text
}
