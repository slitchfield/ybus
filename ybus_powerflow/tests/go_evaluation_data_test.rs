//! The SCOPF's evaluator (`scopf::evaluation`) against the competition's own, `evaluation.py`,
//! on the fetched GO Challenge 1 data (`scripts/fetch-go-c1.sh`): every scenario's `c_slack`
//! solution, on its contingency list trimmed as phase S2's cross-check trimmed it, scores what
//! `evaluation.py` scored it (`tests/data/go-c1-evaluation/`, whose README says how those
//! numbers were made). It skips when the data isn't fetched, unless `YBUS_REQUIRE_CASES=1`, as
//! in CI.

mod common;

use std::collections::BTreeSet;
use std::path::PathBuf;

use common::go_c1_scenarios;
use ybus_powerflow::case::go::{ContingencyEvent, GoInstance};
use ybus_powerflow::scopf::evaluation::Evaluator;

/// How many contingencies the trimmed lists keep, before the generator outage they may add
const TRIMMED: usize = 20;

/// One row of the reference: a scenario, below the data's folder, and `evaluation.py`'s
/// numbers for its `c_slack` solution on the trimmed list
struct Reference {
    scenario: String,
    contingencies: usize,
    objective: f64,
    cost: f64,
    penalty: f64,
    max_soft: f64,
    max_hard: f64,
    infeasible: bool,
}

fn references() -> Vec<Reference> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/go-c1-evaluation/c_slack_trimmed.csv");
    let text = std::fs::read_to_string(&path).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some(
            "scenario,contingencies,objective,cost,penalty,max_soft_violation,\
             max_hard_violation,infeasible"
        )
    );
    lines
        .map(|line| {
            let f: Vec<&str> = line.split(',').collect();
            assert_eq!(f.len(), 8, "{line}");
            let number = |i: usize| f[i].parse::<f64>().unwrap();
            Reference {
                scenario: f[0].to_string(),
                contingencies: f[1].parse().unwrap(),
                objective: number(2),
                cost: number(3),
                penalty: number(4),
                max_soft: number(5),
                max_hard: number(6),
                infeasible: f[7] == "1",
            }
        })
        .collect()
}

/// Keeps the first `TRIMMED` contingencies, plus the first generator outage if none is among
/// them, as the cross-check did (`examples/scopf_evaluate.rs`'s `--trim`)
fn trim(instance: &mut GoInstance) {
    let all = &instance.contingencies.contingencies;
    let is_generator = |c: usize| matches!(all[c].event, Some(ContingencyEvent::Generator { .. }));
    let mut keep: Vec<usize> = (0..all.len().min(TRIMMED)).collect();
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

/// Whether `ours` is within `relative` of `theirs`, relative to the larger and to 1
fn close(ours: f64, theirs: f64, relative: f64) -> bool {
    (ours - theirs).abs() <= relative * ours.abs().max(theirs.abs()).max(1.0)
}

#[test]
fn c_slack_scores_what_evaluation_py_scored_on_every_scenario() {
    let Some(dir) = common::go_c1_dir() else {
        return;
    };
    let references = references();
    // the reference covers every scenario, once each
    let listed: BTreeSet<PathBuf> = references.iter().map(|r| dir.join(&r.scenario)).collect();
    assert_eq!(listed.len(), references.len(), "a scenario listed twice");
    assert_eq!(
        listed,
        go_c1_scenarios(&dir).into_iter().collect::<BTreeSet<_>>()
    );

    let mut failures = Vec::new();
    for reference in &references {
        let mut instance = GoInstance::from_scenario_dir(dir.join(&reference.scenario)).unwrap();
        trim(&mut instance);
        let evaluation = Evaluator::new(&instance).unwrap().c_slack();
        // Totals to 1e-12 relative and violations to 1e-12 p.u.: the cross-check's largest
        // differences were far below (docs/ScopfChecklist.md, phase S2)
        let checks = [
            (
                "contingencies",
                evaluation.contingencies.len() == reference.contingencies,
            ),
            (
                "objective",
                close(evaluation.objective, reference.objective, 1e-12),
            ),
            ("cost", close(evaluation.cost, reference.cost, 1e-12)),
            (
                "penalty",
                close(evaluation.penalty, reference.penalty, 1e-12),
            ),
            (
                "max_soft_violation",
                (evaluation.max_soft_violation - reference.max_soft).abs() <= 1e-12,
            ),
            (
                "max_hard_violation",
                (evaluation.max_hard_violation - reference.max_hard).abs() <= 1e-12,
            ),
            ("infeasible", evaluation.infeasible == reference.infeasible),
        ];
        for (what, ok) in checks {
            if !ok {
                failures.push(format!(
                    "{}: {what} differs: objective {} (evaluation.py {}), cost {} ({}), \
                     penalty {} ({})",
                    reference.scenario,
                    evaluation.objective,
                    reference.objective,
                    evaluation.cost,
                    reference.cost,
                    evaluation.penalty,
                    reference.penalty
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
