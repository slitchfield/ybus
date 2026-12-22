// The GO case.rop reader on the hand-written fixture: every record read as written, the costs
//   resolved in generator order against the matching case.raw fixture, and each problem
//   RawCosts::parse and RawCosts::to_gencost refuse, naming case.rop and the line.

use std::fs;
use std::path::PathBuf;

use ybus_powerflow::case::go::{GoFile, GoKeys, RawCase, RawCosts};
use ybus_powerflow::case::GenCost;
use ybus_powerflow::PowerflowError;

fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/go/small")
        .join(name)
}

fn fixture() -> String {
    fs::read_to_string(fixture_path("case.rop")).expect("the fixture is committed")
}

/// The keys of the case.raw fixture, whose generators are (1, '1'), (2, '1') and (2, '99')
fn keys() -> GoKeys {
    let raw = RawCase::from_path(fixture_path("case.raw")).unwrap();
    raw.to_case().unwrap().1
}

/// `text` with `from` replaced by `to` on its 1-based line `line`, which must contain it
fn edited(text: &str, line: usize, from: &str, to: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    assert!(
        lines[line - 1].contains(from),
        "line {line} doesn't contain {from:?}: {:?}",
        lines[line - 1]
    );
    lines[line - 1] = lines[line - 1].replacen(from, to, 1);
    lines.join("\n") + "\n"
}

/// `text` without its 1-based line `line`
fn without(text: &str, line: usize) -> String {
    let mut lines: Vec<&str> = text.lines().collect();
    lines.remove(line - 1);
    lines.join("\n") + "\n"
}

/// `text`'s first `count` lines
fn first_lines(text: &str, count: usize) -> String {
    text.lines().take(count).collect::<Vec<_>>().join("\n") + "\n"
}

fn pwl(points: &[(f64, f64)]) -> GenCost {
    GenCost::PiecewiseLinear {
        startup: 0.0,
        shutdown: 0.0,
        points: points.to_vec(),
    }
}

/// Checks that `result` is a case.rop error at `line` with a message containing `fragment`
fn assert_rop_error<T: std::fmt::Debug>(
    what: &str,
    result: Result<T, PowerflowError>,
    line: usize,
    fragment: &str,
) {
    match result {
        Err(PowerflowError::GoParse {
            file: GoFile::Rop,
            line: got,
            message,
        }) => {
            assert_eq!(got, line, "{what}: wrong line, message {message:?}");
            assert!(
                message.contains(fragment),
                "{what}: {message:?} doesn't contain {fragment:?}"
            );
        }
        other => panic!("{what}: expected a case.rop error at line {line}, got {other:?}"),
    }
}

/// Checks that reading `text` is refused at `line` with a message containing `fragment`
fn unread(what: &str, text: &str, line: usize, fragment: &str) {
    assert_rop_error(what, RawCosts::parse(text), line, fragment);
}

/// Checks that `text` reads, and that resolving it is refused at `line`
fn unresolved(what: &str, text: &str, line: usize, fragment: &str) {
    let costs = RawCosts::parse(text).unwrap_or_else(|err| panic!("{what}: doesn't read: {err}"));
    assert_rop_error(what, costs.to_gencost(&keys()), line, fragment);
}

#[test]
fn the_fixture_reads_record_by_record() {
    let costs = RawCosts::from_path(fixture_path("case.rop")).unwrap();

    let units: Vec<_> = costs
        .dispatch_units
        .iter()
        .map(|unit| {
            (
                unit.source_line,
                unit.bus_label,
                unit.id.as_str(),
                unit.dispatch_table,
            )
        })
        .collect();
    // GENID read the same whether quoted or not, and trimmed
    assert_eq!(units, [(6, 2, "1", 20), (7, 1, "1", 10), (8, 2, "99", 30)]);

    let tables: Vec<_> = costs
        .dispatch_tables
        .iter()
        .map(|table| (table.source_line, table.table, table.cost_table))
        .collect();
    assert_eq!(tables, [(10, 10, 3), (11, 20, 1), (12, 30, 1)]);

    let curves: Vec<_> = costs
        .cost_tables
        .iter()
        .map(|curve| (curve.source_line, curve.table, curve.points.clone()))
        .collect();
    assert_eq!(
        curves,
        [
            (17, 1, vec![(0.0, 0.0), (25.0, 500.0), (50.0, 1100.0)]),
            (21, 3, vec![(10.0, 150.0), (200.0, 3500.0)]),
            (24, 2, vec![(0.0, 0.0), (1.0, 1.0)]),
        ]
    );
}

#[test]
fn the_costs_resolve_in_generator_order() {
    let raw = RawCase::from_path(fixture_path("case.raw")).unwrap();
    let (mut case, keys) = raw.to_case().unwrap();
    let costs = RawCosts::parse(&fixture())
        .unwrap()
        .to_gencost(&keys)
        .unwrap();
    // Generator (1, '1') by table 10 and cost table 3; (2, '1') and (2, '99') both by cost
    //   table 1, through tables 20 and 30. Cost table 2 is reached by none.
    let shared = pwl(&[(0.0, 0.0), (25.0, 500.0), (50.0, 1100.0)]);
    assert_eq!(
        costs,
        [
            pwl(&[(10.0, 150.0), (200.0, 3500.0)]),
            shared.clone(),
            shared
        ]
    );
    case.gencost = Some(costs);
    case.validate().unwrap();
}

#[test]
fn crlf_and_an_early_end_read_the_same() {
    let lf = RawCosts::parse(&fixture()).unwrap();
    assert_eq!(
        RawCosts::parse(&fixture().replace('\n', "\r\n")).unwrap(),
        lf
    );
    // After the cost tables' terminator, Q or the end of the file may stand in for the rest
    let text = fixture();
    assert_eq!(
        RawCosts::parse(&(first_lines(&text, 27) + "Q\n")).unwrap(),
        lf
    );
    assert_eq!(RawCosts::parse(&first_lines(&text, 27)).unwrap(), lf);
}

#[test]
fn the_file_must_be_shaped_as_a_3_says() {
    let text = fixture();
    unread("an empty file", "", 1, "the file is empty");
    unread(
        "another modification code",
        &edited(&text, 1, "0 /", "1 /"),
        1,
        "must start with its modification code, 0",
    );
    let shunt = "     1, 1, 0.0, 10.0, 1\n";
    let mut lines: Vec<&str> = text.lines().collect();
    lines.insert(2, shunt.trim_end());
    unread(
        "a record in an unused section",
        &(lines.join("\n") + "\n"),
        3,
        "a record in the adjustable bus shunt section, which Challenge 1 doesn't use",
    );
    unread(
        "a record in an unused cost section",
        &edited(
            &text,
            28,
            "0 / END OF PIECE-WISE QUADRATIC",
            "1, 'Q', 1\n0 / END OF PIECE-WISE QUADRATIC",
        ),
        28,
        "a record in the piecewise quadratic cost table section",
    );
    unread(
        "the file ending before the cost tables end",
        &first_lines(&text, 26),
        26,
        "the file ends before its piecewise linear cost tables have ended",
    );
    unread(
        "Q before the cost tables",
        &edited(
            &text,
            14,
            "0 / END OF GENERATOR RESERVE",
            "Q / END OF GENERATOR RESERVE",
        ),
        14,
        "the file ends before its piecewise linear cost tables have ended",
    );
}

#[test]
fn records_must_have_their_fields() {
    let text = fixture();
    unread(
        "a dispatch unit without DSPTBL",
        &edited(&text, 7, ",        0,     10", ",        0"),
        7,
        "a generator dispatch unit record has 4 fields, not 3",
    );
    unread(
        "a dispatch table without CTBL",
        &edited(&text, 10, ",    1,      3", ",    1"),
        10,
        "an active power dispatch table record has 7 fields, not 6",
    );
    unread(
        "a GENID of three characters",
        &edited(&text, 8, "'99'", "'999'"),
        8,
        "GENID (field 2) must be one or two upper case letters or digits",
    );
    unread(
        "a bare GENID that isn't an ID",
        &edited(&text, 6, "      1,", "    1.5,"),
        6,
        "GENID (field 2) must be one or two upper case letters or digits, not \"1.5\"",
    );
    unread(
        "a DSPTBL of 0",
        &edited(&text, 7, "     10", "      0"),
        7,
        "DSPTBL (field 4) must be a whole number from 1",
    );
}

#[test]
fn cost_tables_are_read_by_npairs() {
    let text = fixture();
    unread(
        "NPAIRS 0",
        &edited(&text, 21, "      2", "      0"),
        21,
        "NPAIRS (field 3) must be at least 1",
    );
    // With NPAIRS 3, the line where the third point should be is the terminator
    unread(
        "more points claimed than given",
        &edited(&text, 24, "      2", "      3"),
        27,
        "cost table 2 has 3 points (NPAIRS), but this line, where point 3 should be, ends a \
         section or the file",
    );
    // With NPAIRS 2, table 1's third point is read as the next header
    unread(
        "fewer points claimed than given",
        &edited(&text, 17, "      3", "      2"),
        20,
        "a piecewise linear cost table header has 3 fields, not 2",
    );
    unread(
        "the file ending within a table",
        &first_lines(&text, 18),
        18,
        "the file ends within cost table 1, at point 2 of its 3",
    );
    unread(
        "a point with one field",
        &edited(&text, 19, ",        500.0", ""),
        19,
        "a cost table point has 2 fields, not 1",
    );
    unread(
        "X repeated",
        &edited(&text, 20, "    50,", "    25,"),
        20,
        "X is 25 after 25: a cost table's X must increase strictly",
    );
    unread(
        "X decreasing",
        &edited(&text, 23, "   200,", "     5,"),
        23,
        "X is 5 after 10",
    );
}

#[test]
fn each_generator_needs_one_full_chain() {
    let text = fixture();
    unresolved(
        "a dispatch unit at a generator case.raw doesn't have",
        &edited(&text, 8, "'99'", "'98'"),
        8,
        "a dispatch unit is for generator '98' at bus 2, which case.raw doesn't have",
    );
    unresolved(
        "a second dispatch unit at a generator",
        &edited(&text, 8, "     2,   '99'", "     1,    '1'"),
        8,
        "generator '1' at bus 1 has a dispatch unit already, on line 7",
    );
    unresolved(
        "a generator without a dispatch unit",
        &without(&text, 8),
        8,
        "generator '99' at bus 2 has no dispatch unit",
    );
    unresolved(
        "a DSPTBL that names no dispatch table",
        &edited(&text, 6, "     20", "     21"),
        6,
        "DSPTBL is 21, which no active power dispatch table has as its TBL",
    );
    unresolved(
        "a CTBL that names no cost table",
        &edited(&text, 10, "      3", "      4"),
        10,
        "CTBL is 4, which no piecewise linear cost table has as its LTBL",
    );
    unresolved(
        "two dispatch tables with one TBL",
        &edited(&text, 12, "    30,", "    20,"),
        12,
        "dispatch table 20 is already on line 11",
    );
    unresolved(
        "two cost tables with one LTBL",
        &edited(&text, 24, "     2,", "     1,"),
        24,
        "cost table 1 is already on line 17",
    );
}
