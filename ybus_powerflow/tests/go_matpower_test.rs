//! The cross-check of the GO Challenge 1 conversion against MATPOWER's own PSS/E converter,
//! `psse2mpc` (`docs/GoParserChecklist.md`, G4). `scripts/generate-go-reference.sh` converts
//! scenario 1 of each of the 18 networks with it, under Octave. Here each is converted with
//! `RawCase::to_case` and compared, bus by bus (matched by number, since `psse2mpc` sorts them),
//! generator by generator and branch by branch.
//!
//! Where `psse2mpc` reads the file differently from Challenge 1's formulation, the difference is
//! known and either modelled or left out, with its reason:
//! 1. **The magnetizing admittance:** `psse_convert_xfmr.m` doesn't read MAG1 or MAG2, so our
//!    `g_mag` and `b_mag` have no counterpart. `go_base_case_test.rs` checks them against the
//!    formulation's equations instead.
//! 2. **Out-of-service switched shunts:** `psse2mpc` adds every switched shunt's BINIT to BS,
//!    whatever its STAT. C.9 reads only those in service. So `psse2mpc`'s BS is expected to be
//!    ours plus the BINIT of any out-of-service switched shunts at the bus.
//! 3. **VG:** `psse2mpc` takes it from VS, which Challenge 1 doesn't use and `RawGenerator`
//!    doesn't hold. Ours is the bus's VM. It isn't compared.
//! 4. **Bus order:** `psse2mpc` sorts the buses by number, while ours follow the file. Buses are
//!    matched by number.
//!
//! Any other difference is a miss, to be investigated rather than excluded. Its warnings are
//! checked too: each must be one of the kinds seen when the cross-check was written, all about
//! sections Challenge 1 doesn't use.
//!
//! The test skips when the data or the conversions are missing, unless `YBUS_REQUIRE_CASES=1`,
//! as in CI.

mod common;

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::{locate_go_reference, Located, GO_REFERENCE_MARKER};
use ybus_powerflow::case::go::RawCase;
use ybus_powerflow::case::BusType;

/// How far apart two values may be: `psse2mpc` copies most values as they are, but sums loads
/// and shunts in its own order
fn close(ours: f64, theirs: f64) -> bool {
    (ours - theirs).abs() <= 1e-12 * ours.abs().max(1.0)
}

/// A CSV file of numbers without a header, as `scripts/generate_go_reference.m` writes them
fn read_matrix(path: &Path) -> Vec<Vec<f64>> {
    let text = fs::read_to_string(path).unwrap_or_else(|err| panic!("{}: {err}", path.display()));
    text.lines()
        .map(|line| {
            line.split(',')
                .map(|field| {
                    field.parse().unwrap_or_else(|err| {
                        panic!("{}: {field:?} isn't a number: {err}", path.display())
                    })
                })
                .collect()
        })
        .collect()
}

/// Whether a `psse2mpc` warning is of a kind it gives for these files: a section label spelled
/// differently from its own, in a section Challenge 1 doesn't use, or zone and owner names
/// it skips
fn known_warning(warning: &str) -> bool {
    const LABELS: [&str; 4] = [
        "Section label mismatch, found 'FACTS DEVICE', expected 'FACTS CONTROL DEVICE'",
        "Section label mismatch, found 'GNE', expected 'GNE DEVICE'",
        "Section label mismatch, found 'MUTLI-SECTION LINE', expected 'MULTI-SECTION LINE'",
        "Section label mismatch, found 'VSC DC LINE', expected 'VOLTAGE SOURCE CONVERTER'",
    ];
    LABELS.contains(&warning)
        || (warning.starts_with("Skipped ")
            && (warning.ends_with(" of zone data.") || warning.ends_with(" of owner data.")))
}

/// The misses found so far, each naming the scenario and the value
struct Misses(Vec<String>);

impl Misses {
    fn check(&mut self, what: impl FnOnce() -> String, ours: f64, theirs: f64) {
        if !close(ours, theirs) {
            self.0
                .push(format!("{}: ours {ours}, psse2mpc's {theirs}", what()));
        }
    }
}

#[test]
fn the_conversion_matches_psse2mpc_but_for_the_known_differences() {
    let Some(go_dir) = common::go_c1_dir() else {
        return; // not fetched; the skip was reported on stderr
    };
    let Some(reference) = common::go_c1_reference_dir() else {
        return;
    };
    let scenarios = walk(&reference);
    assert_eq!(
        scenarios.len(),
        18,
        "converted scenarios under {}",
        reference.display()
    );

    let mut misses = Misses(Vec::new());
    for converted in &scenarios {
        let relative = converted.strip_prefix(&reference).unwrap();
        let name = relative.display().to_string();
        let raw = RawCase::from_path(go_dir.join(relative).join("case.raw")).unwrap();
        let (case, _) = raw.to_case().unwrap();

        let base: f64 = fs::read_to_string(converted.join("baseMVA"))
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        misses.check(|| format!("{name}: baseMVA"), case.base_mva, base);
        let warnings = fs::read_to_string(converted.join("warnings.txt")).unwrap();
        for warning in warnings.lines().filter(|line| !line.is_empty()) {
            if !known_warning(warning) {
                misses
                    .0
                    .push(format!("{name}: a new kind of warning: {warning}"));
            }
        }

        // Buses, by number. Known difference 2: BS gains out-of-service switched shunts' BINIT.
        let bus = read_matrix(&converted.join("bus.csv"));
        let theirs: HashMap<usize, &Vec<f64>> =
            bus.iter().map(|row| (row[0] as usize, row)).collect();
        assert_eq!(theirs.len(), case.bus.len(), "{name}: buses");
        let mut binit_off: HashMap<usize, f64> = HashMap::new();
        for shunt in raw.switched_shunts.iter().filter(|w| !w.status) {
            *binit_off.entry(shunt.bus_label).or_default() += shunt.binit_mvar;
        }
        for ours in &case.bus {
            let label = ours.bus_label;
            let Some(row) = theirs.get(&label) else {
                misses
                    .0
                    .push(format!("{name}: bus {label} is missing from psse2mpc's"));
                continue;
            };
            if BusType::from_code(row[1]) != Some(ours.bus_type) {
                misses.0.push(format!(
                    "{name}: bus {label}'s type: ours {:?}, psse2mpc's {}",
                    ours.bus_type, row[1]
                ));
            }
            let bs = ours.bs_mvar + binit_off.get(&label).copied().unwrap_or(0.0);
            for (column, field, value) in [
                (2, "PD", ours.pd_mw),
                (3, "QD", ours.qd_mvar),
                (4, "GS", ours.gs_mw),
                (5, "BS", bs),
                (6, "area", ours.area as f64),
                (7, "VM", ours.vm_pu),
                (8, "VA", ours.va_deg),
                (9, "BASKV", ours.base_kv),
                (10, "zone", ours.zone as f64),
                (11, "VMAX", ours.vmax_pu),
                (12, "VMIN", ours.vmin_pu),
            ] {
                misses.check(
                    || format!("{name}: bus {label}'s {field}"),
                    value,
                    row[column],
                );
            }
        }

        // Generators, in file order. Known difference 3: VG isn't compared.
        let gen = read_matrix(&converted.join("gen.csv"));
        assert_eq!(gen.len(), case.generator.len(), "{name}: generators");
        for (k, (ours, row)) in case.generator.iter().zip(&gen).enumerate() {
            for (column, field, value) in [
                (0, "bus", ours.bus_label as f64),
                (1, "PG", ours.pg_mw),
                (2, "QG", ours.qg_mvar),
                (3, "QMAX", ours.qmax_mvar),
                (4, "QMIN", ours.qmin_mvar),
                (6, "MBASE", ours.mbase_mva),
                (7, "status", f64::from(u8::from(ours.status))),
                (8, "PMAX", ours.pmax_mw),
                (9, "PMIN", ours.pmin_mw),
            ] {
                misses.check(
                    || format!("{name}: generator {k}'s {field}"),
                    value,
                    row[column],
                );
            }
        }

        // Branches: lines in file order, then transformers, in both. Known difference 1: our
        //   magnetizing admittance has no counterpart.
        let branch = read_matrix(&converted.join("branch.csv"));
        assert_eq!(branch.len(), case.branch.len(), "{name}: branches");
        for (k, (ours, row)) in case.branch.iter().zip(&branch).enumerate() {
            for (column, field, value) in [
                (0, "from bus", ours.from_label as f64),
                (1, "to bus", ours.to_label as f64),
                (2, "R", ours.r),
                (3, "X", ours.x),
                (4, "B", ours.b),
                (5, "RATE_A", ours.rate_a_mva),
                (6, "RATE_B", ours.rate_b_mva),
                (7, "RATE_C", ours.rate_c_mva),
                (8, "TAP", ours.tap_ratio),
                (9, "SHIFT", ours.shift_deg),
                (10, "status", f64::from(u8::from(ours.status))),
                (11, "ANGMIN", ours.angmin_deg),
                (12, "ANGMAX", ours.angmax_deg),
            ] {
                misses.check(
                    || format!("{name}: branch {k}'s {field}"),
                    value,
                    row[column],
                );
            }
        }
    }
    assert!(
        misses.0.is_empty(),
        "{} differences from psse2mpc beyond the known ones:\n{}",
        misses.0.len(),
        misses.0.join("\n")
    );
}

/// Every converted scenario folder below `reference`: one holding a `bus.csv`, sorted
fn walk(reference: &Path) -> Vec<PathBuf> {
    let mut found = Vec::new();
    let mut pending = vec![reference.to_path_buf()];
    while let Some(next) = pending.pop() {
        for entry in fs::read_dir(&next).unwrap().flatten() {
            let path = entry.path();
            if path.is_dir() {
                if path.join("bus.csv").is_file() {
                    found.push(path);
                } else {
                    pending.push(path);
                }
            }
        }
    }
    found.sort();
    found
}

/// A fresh fake output directory under Cargo's scratch space, made from `matpower` and `go`,
/// optionally complete
fn fake_reference(name: &str, matpower: &Path, go: &Path, complete: bool) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("go_matpower_test")
        .join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    fs::write(
        dir.join("SOURCE"),
        format!(
            "source {}\ngo {}\nMATPOWER 8.1\nOctave 6.4.0\n",
            fs::canonicalize(matpower).unwrap().display(),
            fs::canonicalize(go).unwrap().display()
        ),
    )
    .unwrap();
    if complete {
        fs::write(dir.join(GO_REFERENCE_MARKER), "").unwrap();
    }
    dir
}

#[test]
fn locate_go_reference_finds_complete_output_from_the_same_sources() {
    let matpower = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let go = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = fake_reference("complete", matpower, go, true);
    assert_eq!(
        locate_go_reference(&dir, go, matpower),
        Located::Found {
            path: dir.clone(),
            warning: None
        }
    );
}

#[test]
fn locate_go_reference_needs_the_marker() {
    let matpower = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let go = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = fake_reference("incomplete", matpower, go, false);
    match locate_go_reference(&dir, go, matpower) {
        Located::Missing(reason) => {
            assert!(
                reason.contains("scripts/generate-go-reference.sh"),
                "{reason}"
            );
            assert!(reason.contains("Octave"), "{reason}");
        }
        other => panic!("expected Missing, got {other:?}"),
    }
}

#[test]
fn locate_go_reference_rejects_output_from_other_sources() {
    // Made from another MATPOWER installation, or from other GO data, the output is stale
    let (one, other) = (
        Path::new(env!("CARGO_TARGET_TMPDIR")),
        Path::new(env!("CARGO_MANIFEST_DIR")),
    );
    let dir = fake_reference("stale", one, one, true);
    for (go, matpower) in [(one, other), (other, one)] {
        match locate_go_reference(&dir, go, matpower) {
            Located::Missing(reason) => assert!(reason.contains("weren't made from"), "{reason}"),
            unexpected => panic!("expected Missing, got {unexpected:?}"),
        }
    }
}
