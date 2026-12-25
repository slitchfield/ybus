//! The SCOPF's solutions (`scopf::ScopfSolution`, goal 3's phase S2 in
//! `docs/ScopfChecklist.md`): a base case built from an AC OPF of a GO instance, with each
//! switched shunt's susceptance at its bus, and the check that a solution fits its instance.

use std::path::PathBuf;

use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::ac::ac_opf;
use ybus_powerflow::scopf::{ContingencySolution, OperatingPoint, ScopfSolution};
use ybus_powerflow::PowerflowError;

fn fixture() -> GoInstance {
    let path = |name: &str| {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/go/small")
            .join(name)
    };
    GoInstance::from_paths(
        path("case.raw"),
        path("case.rop"),
        path("case.inl"),
        path("case.con"),
    )
    .unwrap()
}

/// A solution of the right shape for `instance`, every value 0.0
fn zeros(instance: &GoInstance) -> ScopfSolution {
    let point = || OperatingPoint::new(instance.case.bus.len(), instance.case.generator.len());
    ScopfSolution::new(
        point(),
        (0..instance.contingencies.contingencies.len())
            .map(|_| ContingencySolution::new(point(), 0.0))
            .collect(),
    )
}

fn mismatch(result: Result<(), PowerflowError>) -> (String, usize, usize) {
    match result {
        Err(PowerflowError::SolutionMismatch {
            what,
            expected,
            found,
        }) => (what, expected, found),
        other => panic!("expected SolutionMismatch, got {other:?}"),
    }
}

#[test]
fn an_ac_opf_gives_the_base_case_with_each_shunt_at_its_bus() {
    let instance = fixture();
    let case = &instance.case;
    assert_eq!(
        case.switched_shunt.len(),
        1,
        "the fixture's one switched shunt"
    );
    let solution = ac_opf(case).unwrap();
    let point = OperatingPoint::from_ac_opf(&instance, &solution).unwrap();

    assert_eq!(point.vm_pu, solution.vm_pu);
    assert_eq!(point.va_deg, solution.va_deg);
    assert_eq!(point.pg_mw, solution.pg_mw);
    assert_eq!(point.qg_mvar, solution.qg_mvar);
    let shunt_bus = case.bus_indices()[&case.switched_shunt[0].bus_label];
    for (i, &b) in point.bs_mvar.iter().enumerate() {
        let expected = if i == shunt_bus {
            solution.switched_bs_mvar[0]
        } else {
            0.0
        };
        assert_eq!(b, expected, "bus row {i}");
    }
}

#[test]
fn an_ac_opf_of_another_case_is_refused() {
    let instance = fixture();
    let mut other = instance.case.clone();
    other.generator.pop();
    other.gencost.as_mut().expect("the fixture's costs").pop();
    let solution = ac_opf(&other).unwrap();
    match OperatingPoint::from_ac_opf(&instance, &solution) {
        Err(PowerflowError::SolutionMismatch {
            what,
            expected,
            found,
        }) => {
            assert_eq!(what, "AC OPF pg_mw");
            assert_eq!(
                (expected, found),
                (instance.case.generator.len(), expected - 1)
            );
        }
        other => panic!("expected SolutionMismatch, got {other:?}"),
    }
}

#[test]
fn a_solution_fits_its_instance_or_names_what_doesn_t() {
    let instance = fixture();
    let buses = instance.case.bus.len();
    let generators = instance.case.generator.len();
    let contingencies = instance.contingencies.contingencies.len();
    assert!(contingencies >= 2, "the fixture's contingencies");
    zeros(&instance).check(&instance).unwrap();

    let mut solution = zeros(&instance);
    solution.contingencies.pop();
    assert_eq!(
        mismatch(solution.check(&instance)),
        (
            "contingencies".to_string(),
            contingencies,
            contingencies - 1
        )
    );

    let mut solution = zeros(&instance);
    solution.base.pg_mw.push(0.0);
    assert_eq!(
        mismatch(solution.check(&instance)),
        ("base case pg_mw".to_string(), generators, generators + 1)
    );

    let mut solution = zeros(&instance);
    solution.contingencies[1].point.bs_mvar.pop();
    let (what, expected, found) = mismatch(solution.check(&instance));
    assert_eq!(what, "contingency 2's bs_mvar");
    assert_eq!((expected, found), (buses, buses - 1));
    assert_eq!(
        solution.check(&instance).unwrap_err().to_string(),
        format!("the solution's contingency 2's bs_mvar has {found} entries, but the instance has {buses}")
    );
}
