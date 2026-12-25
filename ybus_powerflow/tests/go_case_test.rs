// Converting the hand-written GO case.raw fixture into a Case: every row checked against values
//   worked out by hand from the fixture, the keys that find the rows, and the cross-record
//   problems RawCase::to_case refuses, each naming case.raw and the record's line.

use std::fs;
use std::path::PathBuf;

use ybus_powerflow::ac::{AcMethod, AcModel, AcOptions};
use ybus_powerflow::case::go::{GoFile, RawCase};
use ybus_powerflow::case::{Branch, Bus, BusType, Gen, RatingKind, SwitchedShunt};
use ybus_powerflow::powerflow_error::PowerflowError;

fn fixture_lines() -> Vec<String> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/go/small/case.raw");
    let text = fs::read_to_string(path).expect("the fixture is committed");
    text.lines().map(str::to_string).collect()
}

fn fixture() -> String {
    fixture_lines().join("\n") + "\n"
}

/// The fixture with `from` replaced by `to` on its 1-based line `line`, which must contain it
fn edited(text: &str, line: usize, from: &str, to: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    assert!(
        lines[line - 1].contains(from),
        "line {line} has no {from:?}"
    );
    lines[line - 1] = lines[line - 1].replacen(from, to, 1);
    lines.join("\n") + "\n"
}

fn bus(label: usize, bus_type: BusType, kv: f64, area: usize, zone: usize) -> Bus {
    Bus {
        bus_label: label,
        bus_type,
        pd_mw: 0.0,
        qd_mvar: 0.0,
        gs_mw: 0.0,
        bs_mvar: 0.0,
        area,
        vm_pu: 1.0,
        va_deg: 0.0,
        base_kv: kv,
        zone,
        vmax_pu: 1.1,
        vmin_pu: 0.9,
    }
}

fn generator(label: usize, pg: f64, qg: f64, qmax: f64, qmin: f64, vg: f64) -> Gen {
    Gen {
        bus_label: label,
        pg_mw: pg,
        qg_mvar: qg,
        qmax_mvar: qmax,
        qmin_mvar: qmin,
        vg_pu: vg,
        mbase_mva: 0.0,
        status: true,
        pmax_mw: 0.0,
        pmin_mw: 0.0,
        pc1_mw: 0.0,
        pc2_mw: 0.0,
        qc1min_mvar: 0.0,
        qc1max_mvar: 0.0,
        qc2min_mvar: 0.0,
        qc2max_mvar: 0.0,
        ramp_agc_mw_per_min: 0.0,
        ramp_10_mw: 0.0,
        ramp_30_mw: 0.0,
        ramp_q_mvar_per_min: 0.0,
        apf: 0.0,
    }
}

/// A line's branch: its ratings limit current (Challenge 1's equations 52 and 54)
fn branch(from: usize, to: usize, r: f64, x: f64, b: f64, ratings: [f64; 3]) -> Branch {
    Branch {
        from_label: from,
        to_label: to,
        r,
        x,
        b,
        rate_a_mva: ratings[0],
        rate_b_mva: ratings[1],
        rate_c_mva: ratings[2],
        rating_kind: RatingKind::Current,
        tap_ratio: 0.0,
        shift_deg: 0.0,
        status: true,
        angmin_deg: -360.0,
        angmax_deg: 360.0,
        g_mag: 0.0,
        b_mag: 0.0,
    }
}

#[test]
fn the_fixture_converts_row_by_row() {
    let (case, _) = RawCase::parse(&fixture()).unwrap().to_case().unwrap();
    assert_eq!(case.base_mva, 100.0);

    // Buses: bus 3 sums its two in-service loads and takes its in-service fixed shunt only;
    //   bus 4's load is out of service, and its switched shunt is kept apart, below
    let buses = [
        Bus {
            vm_pu: 1.04,
            ..bus(1, BusType::Ref, 230.0, 1, 1)
        },
        Bus {
            vm_pu: 1.02,
            va_deg: -2.5,
            vmax_pu: 1.05,
            vmin_pu: 0.95,
            ..bus(2, BusType::PV, 230.0, 1, 1)
        },
        Bus {
            pd_mw: 60.5,
            qd_mvar: 16.75,
            bs_mvar: 15.0,
            vm_pu: 0.99,
            va_deg: -5.1,
            ..bus(3, BusType::PQ, 115.0, 1, 2)
        },
        Bus {
            vm_pu: 0.985,
            va_deg: -6.0,
            ..bus(4, BusType::PQ, 115.0, 2, 2)
        },
    ];
    assert_eq!(case.bus, buses);
    let names = ["BUS ONE", "", "", ""].map(str::to_string);
    assert_eq!(case.busnames.as_deref(), Some(&names[..]));

    // Generators: QT and QB are the reactive limits, PT and PB the real ones, and the voltage
    //   setpoint is the bus's VM, not VS
    let generators = [
        Gen {
            mbase_mva: 100.0,
            pmax_mw: 200.0,
            pmin_mw: 10.0,
            ..generator(1, 80.0, 10.0, 100.0, -50.0, 1.04)
        },
        Gen {
            pmax_mw: 50.0,
            ..generator(2, 20.0, 5.0, 40.0, -20.0, 1.02)
        },
        Gen {
            mbase_mva: 50.0,
            status: false,
            pmax_mw: 25.0,
            ..generator(2, 0.0, 0.0, 10.0, -10.0, 1.02)
        },
    ];
    assert_eq!(case.generator, generators);
    assert_eq!(case.gencost, None);

    // Branches: the lines, then the transformers, with WINDV1/WINDV2 as the tap, ANG1 as the
    //   shift and MAG2 as the magnetizing susceptance, and their ratings limiting apparent
    //   power. The second transformer's CZ 2 means the same as 1, so its R1-2 and X1-2 are
    //   read as they are.
    let branches = [
        branch(1, 2, 0.01, 0.1, 0.02, [250.0, 0.0, 300.0]),
        Branch {
            status: false,
            ..branch(1, 2, 0.0, 0.12, 0.0, [150.0, 0.0, 180.0])
        },
        branch(3, 4, 0.02, 0.08, 0.01, [100.0, 0.0, 120.0]),
        Branch {
            tap_ratio: 1.025,
            shift_deg: -3.0,
            b_mag: -2.5e-3,
            rating_kind: RatingKind::ApparentPower,
            ..branch(2, 3, 2e-3, 0.08, 0.0, [200.0, 0.0, 240.0])
        },
        Branch {
            tap_ratio: 1.0,
            status: false,
            rating_kind: RatingKind::ApparentPower,
            ..branch(1, 4, 1e-3, 0.05, 0.0, [100.0, 0.0, 110.0])
        },
    ];
    assert_eq!(case.branch, branches);

    // Switched shunts: BINIT as the setting, and C.9's range: the block totals 2 × 10 and
    //   1 × −5, up to the first block whose total is 0
    let shunts = [SwitchedShunt {
        bus_label: 4,
        status: true,
        bs_mvar: 12.0,
        bmin_mvar: -5.0,
        bmax_mvar: 20.0,
    }];
    assert_eq!(case.switched_shunt, shunts);

    // The case is one the AC model accepts
    AcModel::new(&case).unwrap();
}

#[test]
fn a_switched_shunt_stamps_as_its_bus_shunt_would() {
    let (case, _) = RawCase::parse(&fixture()).unwrap().to_case().unwrap();
    let mut folded = case.clone();
    folded.bus[3].bs_mvar += folded.switched_shunt[0].bs_mvar;
    folded.switched_shunt.clear();
    let mut off = case.clone();
    off.switched_shunt[0].status = false;

    let (model, folded_model) = (AcModel::new(&case).unwrap(), AcModel::new(&folded).unwrap());
    assert_eq!(model.ybus(), folded_model.ybus());
    assert_ne!(model.ybus(), AcModel::new(&off).unwrap().ybus());

    // B″ too, which the fast-decoupled methods build apart from Ybus
    for method in [
        AcMethod::Newton,
        AcMethod::FastDecoupledXb,
        AcMethod::FastDecoupledBx,
    ] {
        let options = AcOptions::for_method(method);
        assert_eq!(
            model.solve(&case, &options).unwrap(),
            folded_model.solve(&folded, &options).unwrap(),
            "{method:?}"
        );
    }
}

#[test]
fn the_keys_find_the_rows() {
    let (_, keys) = RawCase::parse(&fixture()).unwrap().to_case().unwrap();
    assert_eq!(keys.bus_row(1), Some(0));
    assert_eq!(keys.bus_row(4), Some(3));
    assert_eq!(keys.bus_row(5), None);

    // IDs are looked up trimmed, and an out-of-service element has its row too
    assert_eq!(keys.generator_row(1, "1"), Some(0));
    assert_eq!(keys.generator_row(2, "1"), Some(1));
    assert_eq!(keys.generator_row(2, "99"), Some(2));
    assert_eq!(keys.generator_row(1, "99"), None);
    assert_eq!(keys.generator_row(2, "1 "), None);

    // Lines first, then transformers; the direction counts
    assert_eq!(keys.branch_row(1, 2, "1"), Some(0));
    assert_eq!(keys.branch_row(1, 2, "TL"), Some(1));
    assert_eq!(keys.branch_row(3, 4, "1"), Some(2));
    assert_eq!(keys.branch_row(2, 3, "1"), Some(3));
    assert_eq!(keys.branch_row(1, 4, "2"), Some(4));
    assert_eq!(keys.branch_row(3, 2, "1"), None);
    assert_eq!(keys.branch_row(2, 1, "1"), None);
}

#[test]
fn cz_2_converts_where_it_means_the_same_as_1() {
    // NOMV1 and NOMV2 given as their buses' BASKV (230 and 115 kV), not 0
    let text = edited(&fixture(), 30, "1.00000,   0.000,", "1.00000, 230.000,");
    let text = edited(&text, 31, "1.00000,   0.000", "1.00000, 115.000");
    let (case, _) = RawCase::parse(&text).unwrap().to_case().unwrap();
    assert_eq!((case.branch[4].r, case.branch[4].x), (1e-3, 0.05));
}

/// Checks that converting `text` is refused at `line` with a message containing `fragment`
fn refused(what: &str, text: &str, line: usize, fragment: &str) {
    let raw = RawCase::parse(text).unwrap_or_else(|err| panic!("{what}: doesn't read: {err}"));
    match raw.to_case() {
        Err(PowerflowError::GoParse {
            file: GoFile::Raw,
            line: got,
            message,
        }) => {
            assert_eq!(got, line, "{what}: wrong line, message {message:?}");
            assert!(
                message.contains(fragment),
                "{what}: {message:?} doesn't contain {fragment:?}"
            );
        }
        other => panic!("{what}: expected a case.raw error at line {line}, got {other:?}"),
    }
}

#[test]
fn records_must_refer_to_buses_that_exist_once() {
    let text = fixture();
    refused(
        "a bus number twice",
        &edited(&text, 5, "     2,'", "     1,'"),
        5,
        "bus 1 is already on line 4",
    );
    let unknown = [
        ("a load", 11, "     4,'L '", "     9,'L '", 9),
        ("a fixed shunt", 14, "     3,'2 '", "     8,'2 '", 8),
        ("a generator", 18, "     2,'99'", "     7,'99'", 7),
        ("a line", 22, "     3,     4,", "     3,     5,", 5),
        ("a transformer", 24, "     2,     3,", "     2,     6,", 6),
        ("a switched shunt", 48, "     4,1,0,", "     5,1,0,", 5),
    ];
    for (what, line, from, to, label) in unknown {
        refused(
            what,
            &edited(&text, line, from, to),
            line,
            &format!("{what} is at bus {label}, which doesn't exist"),
        );
    }
}

#[test]
fn keys_must_be_unique() {
    let text = fixture();
    refused(
        "two loads with one ID",
        &edited(&text, 10, "'2 '", "'1 '"),
        10,
        "bus 3 has a load with ID '1' already, on line 9",
    );
    refused(
        "two fixed shunts with one ID",
        &edited(&text, 14, "'2 '", "'1 '"),
        14,
        "bus 3 has a fixed shunt with ID '1' already, on line 13",
    );
    refused(
        "two generators with one ID",
        &edited(&text, 18, "'99'", "'1 '"),
        18,
        "bus 2 has a generator with ID '1' already, on line 17",
    );
    refused(
        "two lines with one circuit",
        &edited(&text, 21, "'TL'", "'1 '"),
        21,
        "a branch from bus 1 to bus 2 with circuit '1' is already on line 20",
    );
    // A transformer and a line share the key space, as case.con names either the same way
    refused(
        "a transformer with a line's key",
        &edited(&text, 22, "     3,     4,", "     2,     3,"),
        24,
        "a branch from bus 2 to bus 3 with circuit '1' is already on line 22",
    );
    // PSS/E names a branch by (I, J, CKT) in either order
    refused(
        "a line repeated in the other direction",
        &edited(&text, 21, "     1,     2,'TL'", "     2,     1,'1 '"),
        21,
        "a branch from bus 2 to bus 1 with circuit '1' is already on line 20, written from bus 1 \
         to bus 2",
    );
    refused(
        "a transformer with a line's key in the other direction",
        &edited(&text, 22, "     3,     4,", "     3,     2,"),
        24,
        "a branch from bus 2 to bus 3 with circuit '1' is already on line 22, written from bus 3 \
         to bus 2",
    );
    let lines = fixture_lines();
    let mut doubled = lines.clone();
    doubled.insert(48, lines[47].clone());
    refused(
        "a second switched shunt",
        &(doubled.join("\n") + "\n"),
        49,
        "bus 4 has a switched shunt already, on line 48",
    );
}

#[test]
fn transformer_windings_must_give_a_ratio() {
    let text = fixture();
    // A tap of 0 would be read as a line's ratio of 1, and WINDV2 = 0 would give none
    refused(
        "WINDV1 0",
        &edited(&text, 26, "1.02500, 230.000", "0.00000, 230.000"),
        24,
        "WINDV1 is 0 and WINDV2 is 1, and both must be positive",
    );
    refused(
        "WINDV1 negative",
        &edited(&text, 26, "1.02500, 230.000", "-1.02500, 230.000"),
        24,
        "WINDV1 is -1.025 and WINDV2 is 1, and both must be positive",
    );
    refused(
        "WINDV2 0",
        &edited(&text, 27, "1.00000, 115.000", "0.00000, 115.000"),
        24,
        "WINDV1 is 1.025 and WINDV2 is 0, and both must be positive",
    );
}

#[test]
fn transformer_units_must_mean_what_c8_reads() {
    let text = fixture();
    refused(
        "CW 2",
        &edited(&text, 24, ",1,1,1, ", ",2,1,1, "),
        24,
        "CW is 2",
    );
    refused(
        "CM 2",
        &edited(&text, 24, ",1,1,1, ", ",1,1,2, "),
        24,
        "CM is 2",
    );
    refused(
        "CZ 3",
        &edited(&text, 24, ",1,1,1, ", ",1,3,1, "),
        24,
        "CZ is 3",
    );
    refused(
        "CZ 2 on another MVA base",
        &edited(&text, 29, "   100.00", "    50.00"),
        28,
        "SBASE1-2 50 equal to SBASE 100",
    );
    refused(
        "CZ 2 with another nominal voltage",
        &edited(&text, 30, "1.00000,   0.000,", "1.00000, 220.000,"),
        28,
        "NOMV1 220 and NOMV2 0 each 0 or their bus's BASKV (230 and 115)",
    );
}
