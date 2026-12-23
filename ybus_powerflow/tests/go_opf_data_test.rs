//! The optimal power flow on the GO Challenge 1 data (`scripts/fetch-go-c1.sh`). It skips when
//! the data isn't fetched, unless `YBUS_REQUIRE_CASES=1`, as in CI.

mod common;

use common::go_c1_scenarios;
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::dc::dc_opf;
use ybus_powerflow::opf::ties::identical_generators;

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
