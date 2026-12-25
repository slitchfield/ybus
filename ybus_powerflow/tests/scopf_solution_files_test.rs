//! The SCOPF's solution files (`scopf::solution_files`, goal 3's phase S2 in
//! `docs/ScopfChecklist.md`): `solution1.txt` and `solution2.txt` round trip bit for bit, read
//! the layout the competition's own solvers wrote, and refuse a file that doesn't fit, naming
//! the file and line.

use std::io::Cursor;
use std::path::PathBuf;

use ybus_powerflow::case::go::{GoFile, GoInstance};
use ybus_powerflow::scopf::solution_files::{
    read_solution1, read_solution2, write_solution1, write_solution2,
};
use ybus_powerflow::scopf::{ContingencySolution, OperatingPoint, ScopfSolution};
use ybus_powerflow::PowerflowError;

/// The small GO fixture: buses 1 to 4; generators `1` at bus 1, and `1` and `99` at bus 2; and
/// the contingencies `LINE-1-2-1`, `XF_2~3.1`, `GEN-2-1`, `no_event` and
/// `L_1-2-TL_already_out`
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

/// Values a shortest round-trip format has to get right
const AWKWARD: [f64; 9] = [
    0.1,
    1.0 / 3.0,
    -0.0,
    1e-300,
    5e-324,
    1.234_567_890_123_456_7e300,
    -123_456.789e10,
    1.05,
    std::f64::consts::SQRT_2,
];

/// A point with every value different, cycling through [`AWKWARD`] scaled by `seed`
fn point(instance: &GoInstance, seed: usize) -> OperatingPoint {
    let mut n = seed;
    let mut next = || {
        n += 1;
        AWKWARD[n % AWKWARD.len()] * (1 + n / AWKWARD.len()) as f64
    };
    let mut point = OperatingPoint::new(instance.case.bus.len(), instance.case.generator.len());
    for table in [
        &mut point.vm_pu,
        &mut point.va_deg,
        &mut point.bs_mvar,
        &mut point.pg_mw,
        &mut point.qg_mvar,
    ] {
        table.iter_mut().for_each(|v| *v = next());
    }
    point
}

fn solution(instance: &GoInstance) -> ScopfSolution {
    ScopfSolution::new(
        point(instance, 0),
        (0..instance.contingencies.contingencies.len())
            .map(|c| ContingencySolution::new(point(instance, 7 * c + 3), AWKWARD[c] - 2.5))
            .collect(),
    )
}

/// Every value's bits, so -0.0 and 0.0 differ
fn bits(solution: &ScopfSolution) -> Vec<u64> {
    let mut bits = Vec::new();
    let mut point = |p: &OperatingPoint| {
        for table in [&p.vm_pu, &p.va_deg, &p.bs_mvar, &p.pg_mw, &p.qg_mvar] {
            bits.extend(table.iter().map(|v| v.to_bits()));
        }
    };
    point(&solution.base);
    for response in &solution.contingencies {
        point(&response.point);
    }
    bits.extend(solution.contingencies.iter().map(|r| r.delta_mw.to_bits()));
    bits
}

fn written(instance: &GoInstance, solution: &ScopfSolution) -> (String, String) {
    let mut one = Vec::new();
    write_solution1(instance, &solution.base, &mut one).unwrap();
    let mut two = Vec::new();
    write_solution2(instance, &solution.contingencies, &mut two).unwrap();
    (
        String::from_utf8(one).unwrap(),
        String::from_utf8(two).unwrap(),
    )
}

fn read(instance: &GoInstance, one: &str, two: &str) -> Result<ScopfSolution, PowerflowError> {
    let base = read_solution1(instance, Cursor::new(one))?;
    let contingencies = read_solution2(instance, Cursor::new(two))?;
    Ok(ScopfSolution::new(base, contingencies))
}

#[test]
fn a_solution_round_trips_bit_for_bit() {
    let instance = fixture();
    let solution = solution(&instance);
    let (one, two) = written(&instance, &solution);
    let back = read(&instance, &one, &two).unwrap();
    assert_eq!(bits(&back), bits(&solution));

    // and through the files
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("scopf_solution_files_test");
    std::fs::create_dir_all(&dir).unwrap();
    let (one, two) = (dir.join("solution1.txt"), dir.join("solution2.txt"));
    solution.write_files(&instance, &one, &two).unwrap();
    let back = ScopfSolution::read_files(&instance, &one, &two).unwrap();
    assert_eq!(bits(&back), bits(&solution));
}

#[test]
fn the_files_are_written_in_the_competition_s_layout() {
    let instance = fixture();
    let mut base = OperatingPoint::new(4, 3);
    base.vm_pu = vec![1.04, 1.02, 0.99, 1.0];
    base.va_deg = vec![0.0, -2.5, -5.1, -6.0];
    base.bs_mvar = vec![0.0, 0.0, 0.0, 12.0];
    base.pg_mw = vec![80.0, 20.0, 0.0];
    base.qg_mvar = vec![10.0, 5.0, 1e-7];
    let mut one = Vec::new();
    write_solution1(&instance, &base, &mut one).unwrap();
    assert_eq!(
        String::from_utf8(one).unwrap(),
        "--bus section\n\
         i, v, theta, b\n\
         1,1.04,0.0,0.0\n\
         2,1.02,-2.5,0.0\n\
         3,0.99,-5.1,0.0\n\
         4,1.0,-6.0,12.0\n\
         --generator section\n\
         i, uid, p, q\n\
         1,1,80.0,10.0\n\
         2,1,20.0,5.0\n\
         2,99,0.0,1e-7\n"
    );

    let responses: Vec<_> = (0..5)
        .map(|c| ContingencySolution::new(base.clone(), c as f64))
        .collect();
    let mut two = Vec::new();
    write_solution2(&instance, &responses, &mut two).unwrap();
    let two = String::from_utf8(two).unwrap();
    let lines: Vec<&str> = two.lines().collect();
    // evaluation.py's get_ctg_block_size: buses + generators + 10 lines a block
    assert_eq!(lines.len(), 5 * (4 + 3 + 10));
    assert_eq!(lines[..3], ["--contingency", "label", "LINE-1-2-1"]);
    assert_eq!(lines[14..17], ["--delta section", "delta", "0.0"]);
    assert_eq!(lines[17 * 4 + 2], "L_1-2-TL_already_out");
    assert_eq!(lines[17 * 5 - 1], "4.0");
}

/// `solution1.txt` as the competition's WorstCase solver wrote it (its `solver.py`): IDs in
/// quotes with their blanks, and the rows in any order. Here also with blanks after the commas,
/// CRLF line endings, other header text and a trailing empty line.
const QUOTED_SOLUTION1: &str = "--bus section\r\n\
    i, v, theta, b\r\n\
    3, 0.99, -5.1, 0.0\r\n\
    1,1.04,0,0.0\r\n\
    4,1.0,-6,12\r\n\
    2,1.02,-2.5,0.0\r\n\
    --generator section\r\n\
    bus, id, pg, qg\r\n\
    2,'99',0.0,0.0\r\n\
    1,'1 ',80.0,10.0\r\n\
    2, '1 ' ,20.0,5.0\r\n\
    \r\n";

#[test]
fn the_competition_s_quoted_shuffled_layout_is_read() {
    let instance = fixture();
    let point = read_solution1(&instance, Cursor::new(QUOTED_SOLUTION1)).unwrap();
    assert_eq!(point.vm_pu, [1.04, 1.02, 0.99, 1.0]);
    assert_eq!(point.va_deg, [0.0, -2.5, -5.1, -6.0]);
    assert_eq!(point.bs_mvar, [0.0, 0.0, 0.0, 12.0]);
    assert_eq!(point.pg_mw, [80.0, 20.0, 0.0]);
    assert_eq!(point.qg_mvar, [10.0, 5.0, 0.0]);

    // contingency blocks in any order, labels in quotes
    let solution = solution(&instance);
    let (_, two) = written(&instance, &solution);
    let blocks: Vec<&str> = two
        .split("--contingency\n")
        .filter(|b| !b.is_empty())
        .collect();
    let mut shuffled = String::new();
    for c in [3, 0, 4, 2, 1] {
        let label = &instance.contingencies.contingencies[c].label;
        shuffled += "--contingency\n";
        shuffled += &blocks[c].replacen(&format!("\n{label}\n"), &format!("\n'{label}'\n"), 1);
    }
    let back = read_solution2(&instance, Cursor::new(shuffled)).unwrap();
    assert_eq!(back, solution.contingencies);
}

/// Reads `one` and `two` (the fixture's written solution where `None`) and returns the
/// `GoParse` error's file, line and message
fn refused(one: Option<&str>, two: Option<&str>) -> (GoFile, usize, String) {
    let instance = fixture();
    let (good_one, good_two) = written(&instance, &solution(&instance));
    match read(
        &instance,
        one.unwrap_or(&good_one),
        two.unwrap_or(&good_two),
    ) {
        Err(PowerflowError::GoParse {
            file,
            line,
            message,
        }) => (file, line, message),
        other => panic!("expected GoParse, got {other:?}"),
    }
}

/// The fixture's written `file` with line `line` (from 1) replaced by `text`, or removed if
/// `None`
fn edited(file: GoFile, line: usize, text: Option<&str>) -> String {
    let instance = fixture();
    let (one, two) = written(&instance, &solution(&instance));
    let source = if file == GoFile::Solution1 { one } else { two };
    let mut lines: Vec<&str> = source.lines().collect();
    match text {
        Some(text) => lines[line - 1] = text,
        None => {
            lines.remove(line - 1);
        }
    }
    lines.join("\n") + "\n"
}

#[test]
fn solution1_errors_name_the_line() {
    use GoFile::Solution1 as S1;
    // line 1 is the bus section's marker, line 3 bus 1's row, and line 9 generator 1's row.
    // Each case: the line edited, its replacement (`None` removes it), the line the error
    // names, and the start of its message
    let cases = [
        (
            1,
            Some("--bus"),
            1,
            "expected `--bus section`, found `--bus`",
        ),
        (3, Some("1,1.0,0.0"), 3, "a bus row has 3 fields, not 4"),
        (
            3,
            Some("1,1.0,0.0,0.0,"),
            3,
            "a bus row has 5 fields, not 4",
        ),
        (3, Some("7,1.0,0.0,0.0"), 3, "bus 7 isn't in case.raw"),
        (
            4,
            Some("1,1.0,0.0,0.0"),
            4,
            "bus 1 has a row already, on line 3",
        ),
        (
            3,
            Some("1,NaN,0.0,0.0"),
            3,
            "the voltage magnitude `NaN` isn't a finite",
        ),
        (
            3,
            Some("1,1.0,inf,0.0"),
            3,
            "the voltage angle `inf` isn't a finite",
        ),
        (
            3,
            Some("1.0,1.0,0.0,0.0"),
            3,
            "the bus `1.0` isn't a bus number",
        ),
        (3, None, 1, "the section has no row for bus 1"),
        (
            9,
            Some("1,'7 ',0.0,0.0"),
            9,
            "bus 1 has no generator with ID '7'",
        ),
        (9, Some(""), 9, "an empty line inside the file"),
    ];
    for (at, text, line, message) in cases {
        let (file, found_line, found) = refused(Some(&edited(S1, at, text)), None);
        assert_eq!(
            (file, found_line),
            (S1, line),
            "line {at} as {text:?}: {found}"
        );
        assert!(found.starts_with(message), "line {at} as {text:?}: {found}");
    }

    // a generator's row missing, and content after the generator section
    let (_, line, message) = refused(Some(&edited(S1, 11, None)), None);
    assert_eq!(line, 7);
    assert_eq!(
        message,
        "the section has no row for generator '99' at bus 2"
    );
    let one = edited(S1, 11, Some("2,99,0.0,0.0\n--bus section"));
    let (_, line, message) = refused(Some(&one), None);
    assert_eq!(
        (line, message.as_str()),
        (12, "expected the end of the file")
    );
    let (_, line, message) = refused(Some(""), None);
    assert_eq!(
        (line, message.as_str()),
        (1, "the file ends before `--bus section`")
    );
}

#[test]
fn solution2_errors_name_the_line() {
    use GoFile::Solution2 as S2;
    // a block is 17 lines: marker, header, label (3), bus section (2 + 4), generator section
    // (2 + 3), delta section (3)
    let (file, line, message) = refused(None, Some(&edited(S2, 3, Some("NOT-A-LABEL"))));
    assert_eq!((file, line), (S2, 3));
    assert_eq!(message, "contingency 'NOT-A-LABEL' isn't in case.con");

    let (_, line, message) = refused(None, Some(&edited(S2, 20, Some("LINE-1-2-1"))));
    assert_eq!(line, 20);
    assert_eq!(
        message,
        "contingency 'LINE-1-2-1' has a block already, from line 1"
    );

    let (_, line, message) = refused(None, Some(&edited(S2, 17, Some("nan"))));
    assert_eq!(
        (line, message.as_str()),
        (17, "delta `nan` isn't a finite number")
    );

    let (_, line, message) = refused(None, Some(&edited(S2, 17, None)));
    assert_eq!(line, 15);
    assert_eq!(message, "the delta section has 0 rows, not 1");

    let (_, line, message) = refused(None, Some(&edited(S2, 3, Some("A\nB"))));
    assert_eq!(line, 1);
    assert_eq!(message, "the contingency has 2 label lines, not 1");

    // an empty line between blocks
    let (_, line, message) = refused(None, Some(&edited(S2, 18, Some("\n--contingency"))));
    assert_eq!(
        (line, message.as_str()),
        (18, "an empty line inside the file")
    );

    // the last block missing: the error names the line after the end
    let instance = fixture();
    let (_, two) = written(&instance, &solution(&instance));
    let four: String = two
        .lines()
        .take(4 * 17)
        .map(|l| l.to_string() + "\n")
        .collect();
    let (_, line, message) = refused(None, Some(&four));
    assert_eq!(line, 4 * 17 + 1);
    assert_eq!(
        message,
        "the file ends without contingency 'L_1-2-TL_already_out'"
    );
}

#[test]
fn writing_refuses_what_the_files_can_t_hold() {
    let instance = fixture();
    let mut solution = solution(&instance);
    solution.contingencies[2].point.qg_mvar[2] = f64::NAN;
    match write_solution2(&instance, &solution.contingencies, Vec::new()) {
        Err(PowerflowError::WriteFailed { reason }) => assert_eq!(
            reason,
            "contingency GEN-2-1's qg_mvar of generator '99' at bus 2 is NaN, which the files \
             can't hold"
        ),
        other => panic!("expected WriteFailed, got {other:?}"),
    }

    let mut solution = self::solution(&instance);
    solution.base.vm_pu.pop();
    assert!(matches!(
        write_solution1(&instance, &solution.base, Vec::new()),
        Err(PowerflowError::SolutionMismatch { .. })
    ));
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("no such folder");
    assert!(matches!(
        self::solution(&instance).write_files(&instance, dir.join("1"), dir.join("2")),
        Err(PowerflowError::WriteFailed { .. })
    ));
    assert!(matches!(
        ScopfSolution::read_files(&instance, dir.join("1"), dir.join("2")),
        Err(PowerflowError::NoCaseFile { .. })
    ));
}
