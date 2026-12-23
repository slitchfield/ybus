// The GO case.con reader on the hand-written fixture: every contingency read as written, each
//   mapped onto its element's outage against the matching case.raw fixture, and each problem
//   Contingencies::parse and Contingency::to_outage refuse, naming case.con and the line.

use std::fs;
use std::path::PathBuf;

use ybus_powerflow::case::go::{Contingencies, ContingencyEvent, GoFile, GoKeys, RawCase};
use ybus_powerflow::opf::batch::OpfOutage;
use ybus_powerflow::PowerflowError;

fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/go/small")
        .join(name)
}

fn fixture() -> String {
    fs::read_to_string(fixture_path("case.con")).expect("the fixture is committed")
}

/// The keys of the case.raw fixture: branch rows 0 to 2 are the lines (1, 2, '1'),
///   (1, 2, 'TL'), out of service, and (3, 4, '1'), and rows 3 and 4 the transformers
///   (2, 3, '1') and (1, 4, '2'); generator rows 0 to 2 are (1, '1'), (2, '1') and (2, '99')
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

/// `text`'s first `count` lines
fn first_lines(text: &str, count: usize) -> String {
    text.lines().take(count).collect::<Vec<_>>().join("\n") + "\n"
}

fn branch(from: usize, to: usize, circuit: &str) -> Option<ContingencyEvent> {
    Some(ContingencyEvent::Branch {
        from,
        to,
        circuit: circuit.to_string(),
    })
}

/// Checks that `result` is a case.con error at `line` with a message containing `fragment`
fn assert_con_error<T: std::fmt::Debug>(
    what: &str,
    result: Result<T, PowerflowError>,
    line: usize,
    fragment: &str,
) {
    match result {
        Err(PowerflowError::GoParse {
            file: GoFile::Con,
            line: got,
            message,
        }) => {
            assert_eq!(got, line, "{what}: wrong line, message {message:?}");
            assert!(
                message.contains(fragment),
                "{what}: {message:?} doesn't contain {fragment:?}"
            );
        }
        other => panic!("{what}: expected a case.con error at line {line}, got {other:?}"),
    }
}

/// Checks that reading `text` is refused at `line` with a message containing `fragment`
fn unread(what: &str, text: &str, line: usize, fragment: &str) {
    assert_con_error(what, Contingencies::parse(text), line, fragment);
}

/// Checks that `text` reads, and that mapping it onto outages is refused at `line`
fn unmapped(what: &str, text: &str, line: usize, fragment: &str) {
    let contingencies =
        Contingencies::parse(text).unwrap_or_else(|err| panic!("{what}: doesn't read: {err}"));
    assert_con_error(what, contingencies.to_outages(&keys()), line, fragment);
}

#[test]
fn the_fixture_reads_contingency_by_contingency() {
    let contingencies = Contingencies::from_path(fixture_path("case.con")).unwrap();
    let read: Vec<_> = contingencies
        .contingencies
        .iter()
        .map(|c| (c.source_line, c.label.as_str(), c.event.clone()))
        .collect();
    assert_eq!(
        read,
        [
            (1, "LINE-1-2-1", branch(1, 2, "1")),
            // Runs of blanks separate tokens as single ones do
            (4, "XF_2~3.1", branch(2, 3, "1")),
            (
                7,
                "GEN-2-1",
                Some(ContingencyEvent::Generator {
                    bus: 2,
                    id: "1".to_string()
                })
            ),
            (10, "no_event", None),
            (12, "L_1-2-TL_already_out", branch(1, 2, "TL")),
        ]
    );
}

#[test]
fn each_contingency_maps_onto_its_element_s_outage() {
    let raw = RawCase::from_path(fixture_path("case.raw")).unwrap();
    let (case, keys) = raw.to_case().unwrap();
    let outages = Contingencies::parse(&fixture())
        .unwrap()
        .to_outages(&keys)
        .unwrap();
    assert_eq!(
        outages,
        [
            OpfOutage::branch(0),
            // A transformer, after the three lines
            OpfOutage::branch(3),
            OpfOutage::generator(1),
            // No event: an outage of nothing, the base case
            OpfOutage::default(),
            // A line already out of service maps to its row like any other
            OpfOutage::branch(1),
        ]
    );
    assert!(!case.branch[1].status);
}

#[test]
fn crlf_a_missing_final_newline_and_lines_after_the_end_read_the_same() {
    let expected = Contingencies::parse(&fixture()).unwrap();
    let text = fixture();
    for variant in [
        text.replace('\n', "\r\n"),
        text.trim_end().to_string(),
        text.clone() + "anything after the final END\n",
    ] {
        assert_eq!(
            Contingencies::parse(&variant).unwrap(),
            expected,
            "{variant:?}"
        );
    }
    // A file of no contingencies is its final END alone
    let none = Contingencies::parse("END\n").unwrap();
    assert!(none.contingencies.is_empty());
}

#[test]
fn the_file_must_be_shaped_as_a_5_says() {
    let text = fixture();
    unread(
        "an empty file",
        "",
        1,
        "the file ends where a CONTINGENCY line or the final END should be",
    );
    unread(
        "no final END",
        &first_lines(&text, 14),
        14,
        "the file ends where a CONTINGENCY line or the final END should be",
    );
    unread(
        "the end of the file after a start line",
        &first_lines(&text, 10),
        10,
        "the file ends where the contingency's event or END should be",
    );
    unread(
        "the end of the file after an event",
        &first_lines(&text, 2),
        2,
        "the file ends where the contingency's END should be",
    );
    unread(
        "a blank line",
        &edited(&text, 4, "CONTINGENCY XF_2~3.1", "\nCONTINGENCY XF_2~3.1"),
        4,
        "expected a contingency's start line, CONTINGENCY <label>, or the file's final END, not \"\"",
    );
    unread(
        "a keyword in lower case",
        &edited(&text, 1, "CONTINGENCY", "contingency"),
        1,
        "expected a contingency's start line",
    );
    unread(
        "a start line without a label",
        &edited(&text, 1, " LINE-1-2-1", ""),
        1,
        "expected a contingency's start line",
    );
    unread(
        "a label with a blank in it",
        &edited(&text, 1, "LINE-1-2-1", "LINE 1"),
        1,
        "expected a contingency's start line",
    );
    unread(
        "a label used twice",
        &edited(&text, 4, "XF_2~3.1", "LINE-1-2-1"),
        4,
        "contingency LINE-1-2-1 is already on line 1",
    );
}

#[test]
fn events_must_be_the_two_challenge_1_uses() {
    let text = fixture();
    unread(
        "another kind of event",
        &edited(&text, 2, "OPEN BRANCH", "CLOSE BRANCH"),
        2,
        "expected END or an event Challenge 1 uses",
    );
    unread(
        "a three-winding transformer",
        &edited(&text, 2, "CIRCUIT 1", "TO BUS 3 CIRCUIT 1"),
        2,
        "expected END or an event Challenge 1 uses",
    );
    unread(
        "a second event",
        &edited(&text, 3, "END", "OPEN BRANCH FROM BUS 3 TO BUS 4 CIRCUIT 1"),
        3,
        "expected the contingency's END, since Challenge 1's have one event at most",
    );
    unread(
        "a bus number of 0",
        &edited(&text, 2, "FROM BUS 1", "FROM BUS 0"),
        2,
        "I (field 5) must be a whole number from 1",
    );
    unread(
        "a bus number that isn't whole",
        &edited(&text, 8, "BUS 2", "BUS 2.5"),
        8,
        "I (field 6) must be a whole number from 1",
    );
    unread(
        "a circuit of three characters",
        &edited(&text, 2, "CIRCUIT 1", "CIRCUIT 100"),
        2,
        "CKT (field 10) must be one or two upper case letters or digits",
    );
    unread(
        "a unit ID in lower case",
        &edited(&text, 8, "UNIT 1", "UNIT a"),
        8,
        "ID (field 3) must be one or two upper case letters or digits",
    );
}

#[test]
fn each_event_names_an_element_of_case_raw() {
    let text = fixture();
    unmapped(
        "a branch named in the other direction",
        &edited(&text, 2, "FROM BUS 1 TO BUS 2", "FROM BUS 2 TO BUS 1"),
        2,
        "contingency LINE-1-2-1 opens the branch from bus 2 to bus 1 with circuit '1', which \
         case.raw doesn't have in that direction",
    );
    unmapped(
        "a branch case.raw doesn't have",
        &edited(&text, 13, "CIRCUIT TL", "CIRCUIT 7"),
        13,
        "opens the branch from bus 1 to bus 2 with circuit '7'",
    );
    unmapped(
        "a generator case.raw doesn't have",
        &edited(&text, 8, "UNIT 1", "UNIT 7"),
        8,
        "contingency GEN-2-1 removes generator '7' at bus 2, which case.raw doesn't have",
    );
}
