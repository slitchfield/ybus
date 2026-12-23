//! The GO Challenge 1 readers of an instance's other files on the fetched data
//! (`scripts/fetch-go-c1.sh`), `case.rop`, `case.inl` and `case.con`: every scenario's costs,
//! participation factors and contingencies resolve against its `case.raw`, and the counts match
//! what was counted with throwaway scripts (`docs/GoParserChecklist.md`, "What the data
//! holds"), so each checks the other. Then `GoInstance::from_scenario_dir` reads every scenario
//! whole, finding its files as `inputfiles.ini` says. It skips when the data isn't fetched,
//! unless `YBUS_REQUIRE_CASES=1`, as in CI.

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use common::go_c1_scenarios;
use ybus_powerflow::case::go::{
    Contingencies, ContingencyEvent, GoInstance, RawCase, RawCosts, RawParticipation,
};
use ybus_powerflow::case::GenCost;

/// The `case.<kind>` file `scenario` uses, for `kind` `rop` or `inl`: its own where its network
/// folder's `inputfiles.ini` says `ROP=x` or `INL=x` (Network 10's), and the network folder's
/// otherwise. It's simpler than `GoInstance::from_scenario_dir`'s reading of `inputfiles.ini`,
/// which the last test checks against it.
fn file_path(scenario: &Path, kind: &str) -> PathBuf {
    let network = scenario
        .parent()
        .expect("a scenario is in a network folder");
    let ini = fs::read_to_string(network.join("inputfiles.ini")).expect("every network has one");
    let own = format!("{}=x", kind.to_uppercase());
    let name = format!("case.{kind}");
    if ini.lines().any(|line| line.trim() == own) {
        scenario.join(name)
    } else {
        network.join(name)
    }
}

#[test]
fn every_scenario_s_costs_resolve_and_match_the_counts() {
    let Some(dir) = common::go_c1_dir() else {
        return; // not fetched; the skip was reported on stderr
    };
    let scenarios = go_c1_scenarios(&dir);
    assert_eq!(scenarios.len(), 240);

    // Each distinct case.rop, read once: networks other than 10 share one per part
    let mut files: BTreeMap<PathBuf, RawCosts> = BTreeMap::new();
    let mut generators = 0;
    for scenario in &scenarios {
        let raw = RawCase::from_path(scenario.join("case.raw")).unwrap();
        let (mut case, keys) = raw.to_case().unwrap();
        let path = file_path(scenario, "rop");
        let costs = files.entry(path.clone()).or_insert_with(|| {
            RawCosts::from_path(&path).unwrap_or_else(|err| panic!("{}: {err}", path.display()))
        });
        let gencost = costs
            .to_gencost(&keys)
            .unwrap_or_else(|err| panic!("{}: {err}", path.display()));
        generators += gencost.len();
        case.gencost = Some(gencost);
        case.validate().unwrap();
    }
    // Every generator of every scenario, in service or not, has a cost
    assert_eq!(generators, 88_160);

    // Over the distinct files: each has exactly one record of each kind per generator
    assert_eq!(files.len(), 36);
    let total = |count: fn(&RawCosts) -> usize| files.values().map(count).sum::<usize>();
    assert_eq!(total(|costs| costs.dispatch_units.len()), 17_224);
    assert_eq!(total(|costs| costs.dispatch_tables.len()), 17_224);
    assert_eq!(total(|costs| costs.cost_tables.len()), 17_224);

    // The curves: how many have each number of points, how many points have an X of 0 (the
    //   lines A.3.3 warns aren't terminators), and that each is convex with Y never
    //   decreasing, as the OPF's piecewise linear costs need
    let mut npairs: BTreeMap<usize, usize> = BTreeMap::new();
    let (mut zero_x, mut decreasing, mut concave) = (0, 0, 0);
    for curve in files.values().flat_map(|costs| &costs.cost_tables) {
        let points = &curve.points;
        *npairs.entry(points.len()).or_default() += 1;
        zero_x += points.iter().filter(|&&(x, _)| x == 0.0).count();
        decreasing += points.windows(2).any(|pair| pair[1].1 < pair[0].1) as usize;
        let slopes: Vec<f64> = points
            .windows(2)
            .map(|pair| (pair[1].1 - pair[0].1) / (pair[1].0 - pair[0].0))
            .collect();
        concave += slopes.windows(2).any(|pair| pair[1] < pair[0]) as usize;
    }
    assert_eq!(
        npairs.into_iter().collect::<Vec<_>>(),
        [(2, 2_076), (3, 144), (4, 908), (5, 11_828), (6, 2_268)]
    );
    assert_eq!(zero_x, 4_376);
    assert_eq!((decreasing, concave), (0, 0));
}

#[test]
fn every_scenario_s_participation_factors_resolve_and_match_the_counts() {
    let Some(dir) = common::go_c1_dir() else {
        return; // not fetched; the skip was reported on stderr
    };
    let scenarios = go_c1_scenarios(&dir);
    assert_eq!(scenarios.len(), 240);

    // Each distinct case.inl, read once, as case.rop is above
    let mut files: BTreeMap<PathBuf, RawParticipation> = BTreeMap::new();
    let (mut generators, mut zero_in_service) = (0, 0);
    for scenario in &scenarios {
        let raw = RawCase::from_path(scenario.join("case.raw")).unwrap();
        let (case, keys) = raw.to_case().unwrap();
        let path = file_path(scenario, "inl");
        let participation = files.entry(path.clone()).or_insert_with(|| {
            RawParticipation::from_path(&path)
                .unwrap_or_else(|err| panic!("{}: {err}", path.display()))
        });
        let factors = participation
            .to_factors(&keys)
            .unwrap_or_else(|err| panic!("{}: {err}", path.display()));
        // Every generator is listed, though A.4 needn't list a factor of 0: to_factors refuses
        //   a generator listed twice or one case.raw doesn't have, so as many records as
        //   generators means one each
        assert_eq!(participation.factors.len(), case.generator.len());
        generators += factors.len();
        zero_in_service += factors
            .iter()
            .zip(&case.generator)
            .filter(|(&factor, generator)| factor == 0.0 && generator.status)
            .count();
    }
    assert_eq!(generators, 88_160);
    // As G2 counted: a factor of 0 on 72 generators, all in service
    assert_eq!(zero_in_service, 72);

    // Over the distinct files: one record per generator, 72 of them 0, and none negative,
    //   which the reader refuses
    assert_eq!(files.len(), 36);
    let records: Vec<_> = files.values().flat_map(|file| &file.factors).collect();
    assert_eq!(records.len(), 17_224);
    assert_eq!(
        records.iter().filter(|record| record.factor == 0.0).count(),
        72
    );
}

#[test]
fn every_scenario_s_contingencies_map_onto_outages_and_match_the_counts() {
    let Some(dir) = common::go_c1_dir() else {
        return; // not fetched; the skip was reported on stderr
    };
    let scenarios = go_c1_scenarios(&dir);
    assert_eq!(scenarios.len(), 240);

    // Contingencies, then outages of lines, transformers and generators, contingencies with no
    //   event, and outages of branches and of generators already out of service
    let mut counts = [0usize; 7];
    for scenario in &scenarios {
        let raw = RawCase::from_path(scenario.join("case.raw")).unwrap();
        let (case, keys) = raw.to_case().unwrap();
        // Every scenario has its own case.con (CON=x)
        let path = scenario.join("case.con");
        let contingencies = Contingencies::from_path(&path)
            .unwrap_or_else(|err| panic!("{}: {err}", path.display()));
        let outages = contingencies
            .to_outages(&keys)
            .unwrap_or_else(|err| panic!("{}: {err}", path.display()));
        counts[0] += outages.len();
        for outage in &outages {
            match (outage.branches.as_slice(), outage.generators.as_slice()) {
                (&[row], &[]) => {
                    counts[if row < raw.lines.len() { 1 } else { 2 }] += 1;
                    counts[5] += !case.branch[row].status as usize;
                }
                (&[], &[row]) => {
                    counts[3] += 1;
                    counts[6] += !case.generator[row].status as usize;
                }
                (&[], &[]) => counts[4] += 1,
                other => panic!(
                    "{}: an outage of more than one element: {other:?}",
                    path.display()
                ),
            }
        }
    }
    // As G2 counted: 245,702 contingencies, of 184,506 lines, 23,396 transformers and 37,788
    //   generators; 12 with no event, all in Network 10's scenario 1; and 2 outages of a
    //   transformer already out of service
    assert_eq!(counts, [245_702, 184_506, 23_396, 37_788, 12, 2, 0]);
}

#[test]
fn every_scenario_reads_whole_through_its_inputfiles_ini() {
    let Some(dir) = common::go_c1_dir() else {
        return; // not fetched; the skip was reported on stderr
    };
    let scenarios = go_c1_scenarios(&dir);
    assert_eq!(scenarios.len(), 240);

    // Each distinct case.rop and case.inl, read once, by the path file_path picks
    let mut costs: BTreeMap<PathBuf, RawCosts> = BTreeMap::new();
    let mut factors: BTreeMap<PathBuf, RawParticipation> = BTreeMap::new();
    let (mut own, mut generators, mut contingencies) = (0, 0, 0);
    for scenario in &scenarios {
        let instance = GoInstance::from_scenario_dir(scenario)
            .unwrap_or_else(|err| panic!("{}: {err}", scenario.display()));
        let rop = file_path(scenario, "rop");
        let inl = file_path(scenario, "inl");
        own += rop.starts_with(scenario) as usize;
        assert_eq!(inl.starts_with(scenario), rop.starts_with(scenario));
        let gencost = costs
            .entry(rop.clone())
            .or_insert_with(|| RawCosts::from_path(&rop).unwrap())
            .to_gencost(&instance.keys)
            .unwrap();
        assert_eq!(instance.case.gencost.as_ref(), Some(&gencost));
        let expected = factors
            .entry(inl.clone())
            .or_insert_with(|| RawParticipation::from_path(&inl).unwrap())
            .to_factors(&instance.keys)
            .unwrap();
        assert_eq!(instance.participation_factors, expected);
        assert_eq!(
            instance.outages.len(),
            instance.contingencies.contingencies.len()
        );
        instance.contingency_case().validate().unwrap();
        generators += instance.case.generator.len();
        contingencies += instance.outages.len();
    }
    // Network 10's 20 scenarios have their own case.rop and case.inl, and the other 220 share
    //   their network's, as counted with a throwaway script; then the totals of the tests above
    assert_eq!(own, 20);
    assert_eq!((costs.len(), factors.len()), (36, 36));
    assert_eq!((generators, contingencies), (88_160, 245_702));
}

/// Writes `GoInstance`'s reading of every scenario to the file `YBUS_GO_DUMP` names, for the
/// cross-check against GO's own reader, `data.py` (`docs/GoParserChecklist.md`, G5). Ignored:
/// the comparison runs outside the repository, by the script the checklist records.
///
/// The file is tab-separated text, with numbers in Rust's shortest round-trip form:
/// - `S <scenario>`: a scenario, by its path below the data folder; the lines after it are its
/// - `G <bus> <id> <factor> <x>,<y> ...`: a generator, in case order, with its participation
///   factor and its cost points
/// - `C <label> B <from> <to> <circuit>`, `C <label> G <bus> <id>` or `C <label> N`: a
///   contingency, in file order, opening a branch, removing a generator, or with no event
#[test]
#[ignore = "writes the data.py cross-check's input; set YBUS_GO_DUMP to the output file"]
fn write_every_scenario_for_the_data_py_cross_check() {
    let out = std::env::var_os("YBUS_GO_DUMP").expect("YBUS_GO_DUMP names the output file");
    let Some(dir) = common::go_c1_dir() else {
        panic!("the GO data isn't fetched; see scripts/fetch-go-c1.sh");
    };
    let mut text = String::new();
    for scenario in go_c1_scenarios(&dir) {
        let instance = GoInstance::from_scenario_dir(&scenario)
            .unwrap_or_else(|err| panic!("{}: {err}", scenario.display()));
        let name = scenario.strip_prefix(&dir).unwrap();
        writeln!(text, "S\t{}", name.display()).unwrap();
        let gencost = instance.case.gencost.as_ref().unwrap();
        for (k, generator) in instance.raw.generators.iter().enumerate() {
            let GenCost::PiecewiseLinear { points, .. } = &gencost[k] else {
                panic!("GO costs are piecewise linear");
            };
            let points: Vec<String> = points.iter().map(|(x, y)| format!("{x:?},{y:?}")).collect();
            writeln!(
                text,
                "G\t{}\t{}\t{:?}\t{}",
                generator.bus_label,
                generator.id,
                instance.participation_factors[k],
                points.join("\t")
            )
            .unwrap();
        }
        for contingency in &instance.contingencies.contingencies {
            let event = match &contingency.event {
                Some(ContingencyEvent::Branch { from, to, circuit }) => {
                    format!("B\t{from}\t{to}\t{circuit}")
                }
                Some(ContingencyEvent::Generator { bus, id }) => format!("G\t{bus}\t{id}"),
                None => "N".to_string(),
                Some(other) => panic!("an event Challenge 1 doesn't have: {other:?}"),
            };
            writeln!(text, "C\t{}\t{event}", contingency.label).unwrap();
        }
    }
    fs::write(&out, text).unwrap();
}
