//! The AC optimal power flow against MATPOWER's `runopf` (MIPS): on the committed reference
//! cases, and on any case named in `YBUS_ACOPF_CASES` whose results
//! `scripts/generate-reference.sh` generated locally (never committed).

mod common;

use std::path::Path;

use common::reference::{
    acopf_deviation, committed_dir, read_acopf, relative_difference, AcOpfReference,
};
use ybus_powerflow::case::{Case, RatingKind};
use ybus_powerflow::opf::ac::{ac_opf, ac_opf_with_options, AcOpfOptions};
use ybus_powerflow::opf::ties::identical_generators;
use ybus_powerflow::opf::IdenticalGenerators;

/// How far each quantity may be from MATPOWER's (p.u., degrees, MW, MVAr and the prices' units)
/// on the committed cases. The largest difference measured is 5.4e-9, in case30's voltage-limit
/// multipliers (values in the hundreds of $/p.u.-hr), at MATPOWER's iteration counts; the power
/// flows' 1e-9 is a little tight for the AC OPF's multipliers.
const TOLERANCE: f64 = 1e-8;

/// The objective's relative difference: 1.1e-15 measured (case14).
const OBJECTIVE: f64 = 1e-12;

#[test]
fn committed_cases_match_runopf() {
    for name in ["case14", "case30", "case118"] {
        let Some(path) = common::matpower_case(name) else {
            continue;
        };
        let case = Case::from_path(&path).unwrap();
        let reference = read_acopf(&committed_dir(), name, "opf").unwrap();
        let solution = ac_opf(&case).unwrap();
        assert_eq!(
            (solution.iterations, solution.converged()),
            (reference.iterations, reference.success),
            "{name}: iterations and convergence"
        );
        for (quantity, deviation) in acopf_deviation(&solution, &reference) {
            let tolerance = if quantity.starts_with("objective") {
                OBJECTIVE
            } else {
                TOLERANCE
            };
            assert!(
                deviation <= tolerance,
                "{name}: {quantity} differs by {deviation:e}"
            );
        }
    }
}

#[test]
fn current_ratings_match_runopf_limiting_current() {
    // case30 with every branch rated by current, against runopf with opf.flow_lim = 'I'. The
    //   limit is the same, |I| ≤ R, but MATPOWER writes it |I|² ≤ R² and ybus_powerflow
    //   |S|² ≤ R²·Vm², so the iterates differ and the optima agree to the solvers' tolerance.
    //   Measured: the objective within 1.2e-8 (relative), voltages 9.5e-5 p.u., bus prices
    //   5.9e-4 $/MWh, outputs and flows 4.2e-2 MW or MVAr. Bounds here are about 5 to 10 times
    //   those
    let Some(path) = common::matpower_case("case30") else {
        return;
    };
    let mut case = Case::from_path(&path).unwrap();
    for branch in &mut case.branch {
        branch.rating_kind = RatingKind::Current;
    }
    let reference = read_acopf(&committed_dir(), "case30", "opf_current").unwrap();
    let solution = ac_opf(&case).unwrap();
    assert!(solution.converged() && reference.success);
    let bounds = [
        ("vm_pu", 5e-4),
        ("va_deg", 5e-3),
        ("lam_p", 5e-3),
        ("lam_q", 5e-3),
        ("pg_mw", 1e-2),
        ("qg_mvar", 0.2),
        ("pf_mw", 2e-2),
        ("qf_mvar", 0.2),
        ("pt_mw", 2e-2),
        ("qt_mvar", 0.2),
    ];
    let deviations = acopf_deviation(&solution, &reference);
    for (quantity, bound) in bounds {
        let (_, deviation) = deviations.iter().find(|(q, _)| *q == quantity).unwrap();
        assert!(*deviation <= bound, "{quantity} differs by {deviation:e}");
    }
    let (_, objective) = deviations
        .iter()
        .find(|(q, _)| q.starts_with("objective"))
        .unwrap();
    assert!(*objective <= 1e-7, "the objective differs by {objective:e}");

    // Each branch's limit holds at both ends: |S| ≤ R·Vm, within MIPS's feasibility
    //   tolerance. Branch 10 (row 9) binds in both
    let bus_row = |label: usize| case.bus.iter().position(|b| b.bus_label == label).unwrap();
    let mut binding = Vec::new();
    for (k, branch) in case.branch.iter().enumerate() {
        let rate = branch.rate_a_mva;
        if rate == 0.0 {
            continue;
        }
        for (p, q, label) in [
            (solution.pf_mw[k], solution.qf_mvar[k], branch.from_label),
            (solution.pt_mw[k], solution.qt_mvar[k], branch.to_label),
        ] {
            let excess = p.hypot(q) - rate * solution.vm_pu[bus_row(label)];
            assert!(
                excess <= 1e-3,
                "branch row {k} is over its current rating by {excess}"
            );
            if excess > -1e-3 {
                binding.push(k);
            }
        }
    }
    binding.dedup();
    assert_eq!(binding, [9]);
    assert!(reference.mu_sf[9] > 0.0);

    // Its price, per MVA of rating: the two ends' limits are nearly the same constraint, since
    //   the branch carries almost the same current at both, so MIPS splits the price between
    //   them as its iterates fall (2.21 at each end in MATPOWER's, 1.17 and 3.25 here). Their
    //   sums agree, within 8.8e-4 measured
    for k in 0..case.branch.len() {
        let ours = solution.mu_sf[k] + solution.mu_st[k];
        let theirs = reference.mu_sf[k] + reference.mu_st[k];
        assert!(
            (ours - theirs).abs() <= 1e-2,
            "branch row {k}'s price: {ours} against {theirs}"
        );
    }
}

/// The local comparisons' bars. Where both converge: the objective, and the bus prices relative
/// to their magnitude (at least 1). Not the primal solution, which degenerate problems leave
/// non-unique (as for the DC OPF), and not the individual bound multipliers: where branches of
/// near-zero impedance lock neighbouring buses together at a voltage limit, the split of the
/// limit's price between their multipliers is ill-determined. On case3012wp `mu_vmax` differs by
/// up to 0.43 at buses whose differences cancel (99% of their magnitude), and `LAM_Q` shifts by
/// 1.16e-4 over the region, while the objective agrees within 1.3e-12. Measured over all local
/// cases (except case8387pegase, below): objectives within 1.1e-11 (case141), `LAM_P` within
/// 2.4e-7 and `LAM_Q` within 9.4e-5 (case3012wp).
///
/// case8387pegase takes 82 iterations to MATPOWER's 80, with its reactive dispatch 246 MVAr and
/// its objective 1.5e-6 away: its optimum isn't unique, and MATPOWER's legacy code differs from
/// MP-Core there by as much (246 MVAr, 9.3e-7). It is reported as a difference.
const LOCAL_OBJECTIVE: f64 = 1e-10;
const LOCAL_LAM_P: f64 = 1e-6;
const LOCAL_LAM_Q: f64 = 2e-4;
/// The objective's bar where MATPOWER's run took Octave's least-squares fallback
const FALLBACK_OBJECTIVE: f64 = 1e-6;

/// The bars of the default solve, with identical generators tied, on a case that has them: a
/// different problem from MATPOWER's, so a different path, which must converge wherever
/// MATPOWER's does. Measured on the 19 local cases with groups of up to 10k buses
/// (`docs/OptimizationChecklist.md`, "Identical generators"), on the 10 MATPOWER converges on:
/// objectives within 2.8e-12, `LAM_P` within 5.0e-7 and `LAM_Q` within 2.0e-4, the last two on
/// case3012wp, whose `LAM_Q` is ill-determined (above).
const TIED_OBJECTIVE: f64 = 1e-10;
const TIED_LAM_P: f64 = 1e-6;
const TIED_LAM_Q: f64 = 4e-4;

/// Compares one local case, returning what differs: MATPOWER's formulation
/// (`IdenticalGenerators::Independent`) step for step, then, if the case has identical
/// generators, the default solve, which ties them, by its outcome, objective and prices.
fn check_local(name: &str, case_path: &Path, reference_dir: &Path) -> Vec<String> {
    let case = Case::from_path(case_path).unwrap();
    let reference = read_acopf(reference_dir, name, "opf").unwrap();
    let mut problems = check_matpower_path(name, &case, &reference);
    if identical_generators(&case).is_empty() {
        return problems;
    }
    let tied = match ac_opf(&case) {
        Ok(solution) => solution,
        Err(err) => {
            problems.push(format!("{name} (tied): {err}"));
            return problems;
        }
    };
    if reference.success && !tied.converged() {
        problems.push(format!(
            "{name} (tied): {:?} after {} iterations, MATPOWER converged",
            tied.status, tied.iterations
        ));
    } else if reference.success && !reference.singular {
        let objective =
            (tied.objective - reference.objective).abs() / reference.objective.abs().max(1.0);
        let lam_p = relative_difference(&tied.lam_p, &reference.lam_p);
        let lam_q = relative_difference(&tied.lam_q, &reference.lam_q);
        eprintln!("{name} (tied): objective {objective:e}, lam_p {lam_p:e}, lam_q {lam_q:e}");
        for (quantity, difference, bar) in [
            ("objective", objective, TIED_OBJECTIVE),
            ("lam_p", lam_p, TIED_LAM_P),
            ("lam_q", lam_q, TIED_LAM_Q),
        ] {
            if difference.is_nan() || difference > bar {
                problems.push(format!(
                    "{name} (tied): {quantity} differs by {difference:e} (relative)"
                ));
            }
        }
    }
    problems
}

/// Compares MATPOWER's formulation of one local case with MATPOWER's results, step for step
fn check_matpower_path(name: &str, case: &Case, reference: &AcOpfReference) -> Vec<String> {
    let mut options = AcOpfOptions::default();
    options.identical_generators = IdenticalGenerators::Independent;
    let solution = match ac_opf_with_options(case, &options) {
        Ok(solution) => solution,
        Err(err) => return vec![format!("{name}: {err}")],
    };
    let mut problems = vec![];
    if solution.converged() != reference.success {
        problems.push(format!(
            "{name}: {:?} after {} iterations, MATPOWER {} after {}",
            solution.status,
            solution.iterations,
            if reference.success {
                "converged"
            } else {
                "failed"
            },
            reference.iterations
        ));
        return problems;
    }
    if reference.success && !reference.singular && solution.iterations != reference.iterations {
        problems.push(format!(
            "{name}: {} iterations, MATPOWER {}",
            solution.iterations, reference.iterations
        ));
    }
    if !reference.success {
        return problems;
    }
    let objective =
        (solution.objective - reference.objective).abs() / reference.objective.abs().max(1.0);
    let objective_bar = if reference.singular {
        FALLBACK_OBJECTIVE
    } else {
        LOCAL_OBJECTIVE
    };
    let mut checks = vec![("objective", objective, objective_bar)];
    if !reference.singular {
        checks.push((
            "lam_p",
            relative_difference(&solution.lam_p, &reference.lam_p),
            LOCAL_LAM_P,
        ));
        checks.push((
            "lam_q",
            relative_difference(&solution.lam_q, &reference.lam_q),
            LOCAL_LAM_Q,
        ));
    }
    for (quantity, difference, bar) in checks {
        if difference.is_nan() || difference > bar {
            problems.push(format!(
                "{name}: {quantity} differs by {difference:e} (relative)"
            ));
        }
    }
    problems
}

/// Local comparisons: `YBUS_ACOPF_CASES` names cases, separated by spaces, whose MATPOWER
/// results are in the local reference directory next to the normalized cases (made by
/// `scripts/generate-reference.sh`). Every case is checked, and the differences reported
/// together; run with `--nocapture` to follow each case.
#[test]
fn local_cases_match_runopf() {
    let Ok(names) = std::env::var("YBUS_ACOPF_CASES") else {
        return;
    };
    let mut problems = vec![];
    for name in names.split_whitespace() {
        let path =
            common::normalized_case(name).unwrap_or_else(|| panic!("{name}: no normalized case"));
        let dir = path
            .parent()
            .and_then(|dir| dir.to_str())
            .map(|dir| dir.replace("-normalized", "-reference"))
            .unwrap();
        eprintln!("{name}: starting");
        let start = std::time::Instant::now();
        let found = check_local(name, &path, Path::new(&dir));
        eprintln!(
            "{name}: {} in {:.1} s",
            if found.is_empty() { "ok" } else { "differs" },
            start.elapsed().as_secs_f64()
        );
        for problem in &found {
            eprintln!("  {problem}");
        }
        problems.extend(found);
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}
