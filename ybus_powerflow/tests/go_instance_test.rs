// GoInstance on the hand-written fixtures: from_paths reads the four files together as the
//   readers do one at a time, contingency_case sets the contingency limits and nothing else,
//   and from_scenario_dir follows inputfiles.ini through both of the datasets' layouts, in
//   network folders built from the fixtures under cargo's temporary folder, refusing each
//   problem in inputfiles.ini at its line.

use std::fs;
use std::path::{Path, PathBuf};

use ybus_powerflow::case::go::{
    Contingencies, GoFile, GoInstance, RawCase, RawCosts, RawParticipation,
};
use ybus_powerflow::opf::batch::OpfOutage;
use ybus_powerflow::PowerflowError;

fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/go/small")
        .join(name)
}

fn fixture_instance() -> GoInstance {
    GoInstance::from_paths(
        fixture_path("case.raw"),
        fixture_path("case.rop"),
        fixture_path("case.inl"),
        fixture_path("case.con"),
    )
    .unwrap()
}

/// The datasets' usual `inputfiles.ini`, byte for byte: each scenario has its own `case.raw`
/// and `case.con`, and shares the network's `case.rop` and `case.inl`
const SHARED: &str = "[INPUTS]\nROP=.\nRAW=x\nCON=x\nINL=.\n";
/// Network 10's: each scenario has all four of its own
const OWN: &str = "[INPUTS]\nROP=x\nRAW=x\nCON=x\nINL=x\n";

/// A network folder `name`, fresh, under cargo's temporary folder for this test binary, with
/// `ini` as its `inputfiles.ini` (none if `None`) and an empty `scenario_1` folder. Returns the
/// scenario folder.
fn network(name: &str, ini: Option<&str>) -> PathBuf {
    let network = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("go_instance_test")
        .join(name);
    if network.exists() {
        fs::remove_dir_all(&network).unwrap();
    }
    let scenario = network.join("scenario_1");
    fs::create_dir_all(&scenario).unwrap();
    if let Some(ini) = ini {
        fs::write(network.join("inputfiles.ini"), ini).unwrap();
    }
    scenario
}

/// Copies the fixture `case.<kind>` into `folder`
fn copy(kind: &str, folder: &Path) {
    let name = format!("case.{kind}");
    fs::copy(fixture_path(&name), folder.join(&name)).unwrap();
}

/// Writes text into `folder/case.<kind>` that no reader reads, so the test fails if it's read
fn decoy(kind: &str, folder: &Path) {
    fs::write(
        folder.join(format!("case.{kind}")),
        "this file isn't the one inputfiles.ini names\n",
    )
    .unwrap();
}

#[test]
fn from_paths_reads_the_four_files_as_the_readers_do() {
    let instance = fixture_instance();

    let raw = RawCase::from_path(fixture_path("case.raw")).unwrap();
    let (mut case, keys) = raw.to_case().unwrap();
    case.gencost = Some(
        RawCosts::from_path(fixture_path("case.rop"))
            .unwrap()
            .to_gencost(&keys)
            .unwrap(),
    );
    let factors = RawParticipation::from_path(fixture_path("case.inl"))
        .unwrap()
        .to_factors(&keys)
        .unwrap();
    let contingencies = Contingencies::from_path(fixture_path("case.con")).unwrap();
    let outages = contingencies.to_outages(&keys).unwrap();

    assert_eq!(instance.raw, raw);
    assert_eq!(instance.case, case);
    assert_eq!(instance.keys, keys);
    assert_eq!(instance.participation_factors, factors);
    assert_eq!(instance.contingencies, contingencies);
    assert_eq!(instance.outages, outages);

    // As go_rop_test, go_inl_test and go_con_test work them out by hand
    assert_eq!(instance.case.gencost.as_ref().map(Vec::len), Some(3));
    assert_eq!(instance.participation_factors.len(), 3);
    assert_eq!(
        instance.outages,
        [
            OpfOutage::branch(0),
            OpfOutage::branch(3),
            OpfOutage::generator(1),
            OpfOutage::default(),
            OpfOutage::branch(1),
        ]
    );
}

#[test]
fn from_paths_names_a_file_it_can_t_read() {
    let missing = fixture_path("case.missing");
    for (index, file) in ["raw", "rop", "inl", "con"].into_iter().enumerate() {
        let mut paths: Vec<PathBuf> = ["raw", "rop", "inl", "con"]
            .iter()
            .map(|kind| fixture_path(&format!("case.{kind}")))
            .collect();
        paths[index] = missing.clone();
        match GoInstance::from_paths(&paths[0], &paths[1], &paths[2], &paths[3]) {
            Err(PowerflowError::NoCaseFile { bad_path, .. }) => {
                assert_eq!(bad_path, missing, "case.{file}")
            }
            other => panic!("case.{file}: expected NoCaseFile, got {other:?}"),
        }
    }
}

#[test]
fn from_paths_refuses_files_that_don_t_fit_together() {
    // case.con's contingencies checked against a network they don't name: the fixture with
    //   its last branch, transformer 1 to 4, written from 4 to 1
    let scenario = network("misfit", None);
    let raw = fs::read_to_string(fixture_path("case.raw")).unwrap();
    let raw = raw.replace("     1,     4,     0,'2 '", "     4,     1,     0,'2 '");
    fs::write(scenario.join("case.raw"), raw).unwrap();
    let con = "CONTINGENCY T\nOPEN BRANCH FROM BUS 1 TO BUS 4 CIRCUIT 2\nEND\nEND\n";
    fs::write(scenario.join("case.con"), con).unwrap();
    match GoInstance::from_paths(
        scenario.join("case.raw"),
        fixture_path("case.rop"),
        fixture_path("case.inl"),
        scenario.join("case.con"),
    ) {
        Err(PowerflowError::GoParse {
            file: GoFile::Con,
            line: 2,
            message,
        }) => assert!(message.contains("doesn't have"), "{message}"),
        other => panic!("expected a case.con error at line 2, got {other:?}"),
    }
}

#[test]
fn contingency_case_sets_the_contingency_limits_and_nothing_else() {
    let instance = fixture_instance();
    let contingency = instance.contingency_case();

    // RATEC and RATC1, then EVHI and EVLO, as the fixture's case.raw gives them
    let rate_a: Vec<f64> = contingency.branch.iter().map(|b| b.rate_a_mva).collect();
    assert_eq!(rate_a, [300.0, 180.0, 120.0, 240.0, 110.0]);
    let limits: Vec<(f64, f64)> = contingency
        .bus
        .iter()
        .map(|b| (b.vmax_pu, b.vmin_pu))
        .collect();
    assert_eq!(limits, [(1.1, 0.9), (1.1, 0.9), (1.15, 0.85), (1.15, 0.85)]);
    // The base case's, unchanged in the instance
    let base: Vec<f64> = instance.case.branch.iter().map(|b| b.rate_a_mva).collect();
    assert_eq!(base, [250.0, 150.0, 100.0, 200.0, 100.0]);
    assert_eq!(
        (instance.case.bus[1].vmax_pu, instance.case.bus[1].vmin_pu),
        (1.05, 0.95)
    );

    // Everything else is the base case's: put its limits back and compare
    let mut restored = contingency.clone();
    for (branch, base) in restored.branch.iter_mut().zip(&instance.case.branch) {
        branch.rate_a_mva = base.rate_a_mva;
    }
    for (bus, base) in restored.bus.iter_mut().zip(&instance.case.bus) {
        bus.vmax_pu = base.vmax_pu;
        bus.vmin_pu = base.vmin_pu;
    }
    assert_eq!(restored, instance.case);
    contingency.validate().unwrap();
}

#[test]
fn from_scenario_dir_follows_the_shared_layout() {
    let scenario = network("shared", Some(SHARED));
    let network = scenario.parent().unwrap();
    for kind in ["raw", "con"] {
        copy(kind, &scenario);
        decoy(kind, network);
    }
    for kind in ["rop", "inl"] {
        copy(kind, network);
        decoy(kind, &scenario);
    }
    // A file inputfiles.ini doesn't name isn't read, like the dataset's stray case.raw3
    decoy("raw3", &scenario);
    assert_eq!(
        GoInstance::from_scenario_dir(&scenario).unwrap(),
        fixture_instance()
    );
    // A trailing separator names the same folder
    let mut trailing = scenario.into_os_string();
    trailing.push("/");
    assert_eq!(
        GoInstance::from_scenario_dir(PathBuf::from(trailing)).unwrap(),
        fixture_instance()
    );
}

#[test]
fn from_scenario_dir_follows_network_10_s_layout() {
    let scenario = network("own", Some(OWN));
    for kind in ["raw", "rop", "inl", "con"] {
        copy(kind, &scenario);
        decoy(kind, scenario.parent().unwrap());
    }
    assert_eq!(
        GoInstance::from_scenario_dir(&scenario).unwrap(),
        fixture_instance()
    );
}

#[test]
fn inputfiles_ini_is_read_as_configparser_reads_it() {
    // The network's case.raw and the scenario's case.rop, the other way round from the data;
    //   CRLF, comments, blank lines, blanks around = and keys in any case; and another section
    //   and key, which aren't read
    let ini = "; written by hand\r\n\r\n[OUTPUTS]\r\nRAW=nonsense\r\n[INPUTS]\r\n  raw = . \r\n\
               # the costs\r\nRop=x\r\nCON = x\r\nINL\t=\t.\r\nSOL=whatever\r\n";
    let scenario = network("configparser", Some(ini));
    let network = scenario.parent().unwrap();
    copy("raw", network);
    copy("rop", &scenario);
    copy("inl", network);
    copy("con", &scenario);
    decoy("raw", &scenario);
    decoy("rop", network);
    assert_eq!(
        GoInstance::from_scenario_dir(&scenario).unwrap(),
        fixture_instance()
    );
}

#[test]
fn inputfiles_ini_must_say_where_each_file_is() {
    let refusals: [(&str, &str, usize, &str); 9] = [
        ("empty", "", 1, "no [INPUTS] section"),
        ("no section", "[OTHER]\nRAW=x\n", 2, "no [INPUTS] section"),
        (
            "before a section",
            "RAW=x\n[INPUTS]\n",
            1,
            "expected a section header",
        ),
        ("no =", "[INPUTS]\nROP=.\nRAW x\n", 3, "expected KEY=VALUE"),
        (
            "a second section",
            "[INPUTS]\nROP=.\n[INPUTS]\nRAW=x\n",
            3,
            "a second [INPUTS] section; the first is on line 1",
        ),
        (
            "a repeated key",
            "[INPUTS]\nROP=.\nRAW=x\nCON=x\nrop=x\nINL=.\n",
            5,
            "ROP is already on line 2",
        ),
        (
            "upper case X",
            "[INPUTS]\nROP=.\nRAW=X\n",
            3,
            "RAW is \"X\", and must be x",
        ),
        (
            "..",
            "[INPUTS]\nROP=..\n",
            2,
            "ROP is \"..\", and must be x",
        ),
        (
            "a missing key",
            "[INPUTS]\nROP=.\nRAW=x\nINL=.\n",
            4,
            "[INPUTS] has no CON, which says where case.con is",
        ),
    ];
    for (what, ini, line, fragment) in refusals {
        let scenario = network("refused", Some(ini));
        match GoInstance::from_scenario_dir(&scenario) {
            Err(PowerflowError::GoParse {
                file: GoFile::InputFiles,
                line: got,
                message,
            }) => {
                assert_eq!(got, line, "{what}: wrong line, message {message:?}");
                assert!(
                    message.contains(fragment),
                    "{what}: {message:?} doesn't contain {fragment:?}"
                );
                let shown = PowerflowError::GoParse {
                    file: GoFile::InputFiles,
                    line,
                    message: message.clone(),
                }
                .to_string();
                assert!(
                    shown.starts_with(&format!("inputfiles.ini line {line}: ")),
                    "{shown}"
                );
            }
            other => panic!("{what}: expected an inputfiles.ini error, got {other:?}"),
        }
    }

    // No inputfiles.ini at all
    let scenario = network("no ini", None);
    match GoInstance::from_scenario_dir(&scenario) {
        Err(PowerflowError::NoCaseFile { bad_path, .. }) => {
            assert_eq!(bad_path, scenario.parent().unwrap().join("inputfiles.ini"))
        }
        other => panic!("expected NoCaseFile, got {other:?}"),
    }
    // A file inputfiles.ini names, missing
    let scenario = network("no rop", Some(SHARED));
    for kind in ["raw", "con"] {
        copy(kind, &scenario);
    }
    copy("inl", scenario.parent().unwrap());
    match GoInstance::from_scenario_dir(&scenario) {
        Err(PowerflowError::NoCaseFile { bad_path, .. }) => {
            assert_eq!(bad_path, scenario.parent().unwrap().join("case.rop"))
        }
        other => panic!("expected NoCaseFile, got {other:?}"),
    }
}
