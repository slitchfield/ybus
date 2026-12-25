//! The optimal power flow on the GO Challenge 1 data (`scripts/fetch-go-c1.sh`). It skips when
//! the data isn't fetched, unless `YBUS_REQUIRE_CASES=1`, as in CI.

mod common;

use common::go_c1_scenarios;
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::ac::{ac_opf_with_options, AcOpfOptions};
use ybus_powerflow::opf::dc::dc_opf;
use ybus_powerflow::opf::ties::identical_generators;
use ybus_powerflow::opf::SwitchedShunts;

/// Bundle 1's Network 10 has 92 groups of identical generators, 334 units. With them tied, the
/// default, its DC OPF converges; without, MIPS failed 13 of its 20 scenarios, this one among
/// them, as MATPOWER's own MIPS failed it (`docs/OptimizationChecklist.md`, "Identical
/// generators"). Which scenarios fail without the ties depends on rounding, so that isn't
/// asserted.
#[test]
fn network_10_s_dc_opf_converges_with_its_identical_generators_tied() {
    let Some(dir) = common::go_c1_dir() else {
        return; // not fetched; the skip was reported on stderr
    };
    let scenario = go_c1_scenarios(&dir)
        .into_iter()
        .find(|path| path.ends_with("Original_Dataset_Offline_Edition_1/Network_10O-10/scenario_1"))
        .expect("bundle 1's offline Network 10 scenario 1");
    let instance = GoInstance::from_scenario_dir(&scenario).unwrap();
    let groups = identical_generators(&instance.case);
    assert_eq!(
        (groups.len(), groups.iter().map(Vec::len).sum::<usize>()),
        (92, 334)
    );
    let solution = dc_opf(&instance.case).unwrap();
    assert!(
        solution.converged(),
        "{:?} after {} iterations",
        solution.status,
        solution.iterations
    );
}

/// Bundle 1's offline Network 01, the smallest network, has 17 switched shunts. Held at their
/// settings (`SwitchedShunts::Fixed`), its AC OPF is exactly that of the case with them folded
/// into the buses' shunts, as `RawCase::to_case` folded them before phase S1 of
/// `docs/ScopfChecklist.md`. As variables, the default, it converges no costlier.
#[test]
fn network_01_s_switched_shunts_are_variables_or_held_as_before() {
    let Some(dir) = common::go_c1_dir() else {
        return; // not fetched; the skip was reported on stderr
    };
    let scenario = go_c1_scenarios(&dir)
        .into_iter()
        .find(|path| path.ends_with("Original_Dataset_Offline_Edition_1/Network_01O-10/scenario_1"))
        .expect("bundle 1's offline Network 01 scenario 1");
    let case = GoInstance::from_scenario_dir(&scenario).unwrap().case;
    assert_eq!(case.switched_shunt.len(), 17);
    let mut folded = case.clone();
    let rows = case.bus_indices();
    for shunt in case.switched_shunt.iter().filter(|shunt| shunt.status) {
        folded.bus[rows[&shunt.bus_label]].bs_mvar += shunt.bs_mvar;
    }
    folded.switched_shunt.clear();

    let mut fixed = AcOpfOptions::default();
    fixed.switched_shunts = SwitchedShunts::Fixed;
    let held = ac_opf_with_options(&case, &fixed).unwrap();
    assert_eq!(
        held.solver,
        ac_opf_with_options(&folded, &fixed).unwrap().solver
    );

    let continuous = ac_opf_with_options(&case, &AcOpfOptions::default()).unwrap();
    assert!(
        continuous.converged(),
        "{:?} after {} iterations",
        continuous.status,
        continuous.iterations
    );
    if held.converged() {
        assert!(continuous.objective <= held.objective * (1.0 + 1e-6));
    }
}
