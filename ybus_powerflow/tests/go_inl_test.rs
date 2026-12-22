// The GO case.inl reader on the hand-written fixture: every record read as written, the factors
//   resolved in generator order against the matching case.raw fixture, with an unlisted
//   generator's factor 0 (A.4), the file endings the data has, and each problem
//   RawParticipation::parse and RawParticipation::to_factors refuse, naming case.inl and the
//   line.

use std::fs;
use std::path::PathBuf;

use ybus_powerflow::case::go::{GoFile, GoKeys, RawCase, RawParticipation};
use ybus_powerflow::PowerflowError;

fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/go/small")
        .join(name)
}

fn fixture() -> String {
    fs::read_to_string(fixture_path("case.inl")).expect("the fixture is committed")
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

/// The fixture's two records, without its terminator
fn records() -> String {
    fixture().lines().take(2).collect::<Vec<_>>().join("\n") + "\n"
}

/// Checks that `result` is a case.inl error at `line` with a message containing `fragment`
fn assert_inl_error<T: std::fmt::Debug>(
    what: &str,
    result: Result<T, PowerflowError>,
    line: usize,
    fragment: &str,
) {
    match result {
        Err(PowerflowError::GoParse {
            file: GoFile::Inl,
            line: got,
            message,
        }) => {
            assert_eq!(got, line, "{what}: wrong line, message {message:?}");
            assert!(
                message.contains(fragment),
                "{what}: {message:?} doesn't contain {fragment:?}"
            );
        }
        other => panic!("{what}: expected a case.inl error at line {line}, got {other:?}"),
    }
}

/// Checks that reading `text` is refused at `line` with a message containing `fragment`
fn unread(what: &str, text: &str, line: usize, fragment: &str) {
    assert_inl_error(what, RawParticipation::parse(text), line, fragment);
}

/// Checks that `text` reads, and that resolving it is refused at `line`
fn unresolved(what: &str, text: &str, line: usize, fragment: &str) {
    let participation =
        RawParticipation::parse(text).unwrap_or_else(|err| panic!("{what}: doesn't read: {err}"));
    assert_inl_error(what, participation.to_factors(&keys()), line, fragment);
}

#[test]
fn the_fixture_reads_record_by_record() {
    let participation = RawParticipation::from_path(fixture_path("case.inl")).unwrap();
    let records: Vec<_> = participation
        .factors
        .iter()
        .map(|record| {
            (
                record.source_line,
                record.bus_label,
                record.id.as_str(),
                record.factor,
            )
        })
        .collect();
    // ID read the same whether quoted or not, and trimmed
    assert_eq!(records, [(1, 2, "1", 25.0), (2, 1, "1", 10.5)]);
}

#[test]
fn the_factors_resolve_in_generator_order() {
    let participation = RawParticipation::parse(&fixture()).unwrap();
    // Generators (1, '1'), (2, '1') and (2, '99'); the last is unlisted, so its factor is 0,
    //   as A.4 lists only the nonzero factors
    assert_eq!(
        participation.to_factors(&keys()).unwrap(),
        [10.5, 25.0, 0.0]
    );
}

#[test]
fn the_data_s_three_endings_read_the_same() {
    let expected = RawParticipation::parse(&fixture()).unwrap();
    let records = records();
    // A terminator without a final newline, one with a comment, and one followed by a Q line
    //   without a final newline, as the data's files end; and CRLF line endings
    for ending in ["0", "0 / END OF DATA\n", "0\nQ"] {
        let text = records.clone() + ending;
        assert_eq!(
            RawParticipation::parse(&text).unwrap(),
            expected,
            "{ending:?}"
        );
        let crlf = text.replace('\n', "\r\n");
        assert_eq!(
            RawParticipation::parse(&crlf).unwrap(),
            expected,
            "{ending:?}"
        );
    }
    // Lines after the terminator end the file
    let after = records + "0\nQ\nanything at all\n";
    assert_eq!(RawParticipation::parse(&after).unwrap(), expected);
    // An empty file of records, with only its terminator, lists no factors
    let empty = RawParticipation::parse("0\n").unwrap();
    assert!(empty.factors.is_empty());
    assert_eq!(empty.to_factors(&keys()).unwrap(), [0.0, 0.0, 0.0]);
}

#[test]
fn the_file_must_end_with_a_terminator() {
    let records = records();
    unread(
        "an empty file",
        "",
        1,
        "the file ends before its records' terminator",
    );
    unread(
        "the end of the file before the terminator",
        &records,
        2,
        "the file ends before its records' terminator",
    );
    unread(
        "Q before the terminator",
        &(records + "Q\n"),
        3,
        "the file ends before its records' terminator",
    );
}

#[test]
fn records_must_have_their_fields() {
    let text = fixture();
    unread(
        "a record without D",
        &edited(&text, 1, ",       0.0000 /", " /"),
        1,
        "a unit inertia and governor response record has 7 fields, not 6",
    );
    unread(
        "an ID of three characters",
        &edited(&text, 2, "'1 '", "'100'"),
        2,
        "ID (field 2) must be one or two upper case letters or digits",
    );
    unread(
        "a bare ID that isn't an ID",
        &edited(&text, 1, "    1,", "  1.5,"),
        1,
        "ID (field 2) must be one or two upper case letters or digits, not \"1.5\"",
    );
    unread(
        "an I of 0",
        &edited(&text, 1, "     2,", "     0,"),
        1,
        "I (field 1) must be a whole number from 1",
    );
    unread(
        "a negative R",
        &edited(&text, 2, "      10.5,", "     -10.5,"),
        2,
        "R (field 6), the participation factor, is -10.5; A.4 has it nonnegative",
    );
    unread(
        "an R that isn't finite",
        &edited(&text, 2, "      10.5,", "       inf,"),
        2,
        "R (field 6) must be a finite number",
    );
}

#[test]
fn each_record_names_one_generator_once() {
    let text = fixture();
    unresolved(
        "a record for a generator case.raw doesn't have",
        &edited(&text, 1, "     2,", "     3,"),
        1,
        "a record is for generator '1' at bus 3, which case.raw doesn't have",
    );
    unresolved(
        "a second record for a generator",
        &edited(&text, 2, "     1,  '1 '", "     2,  '1 '"),
        2,
        "generator '1' at bus 2 has a record already, on line 1",
    );
}
