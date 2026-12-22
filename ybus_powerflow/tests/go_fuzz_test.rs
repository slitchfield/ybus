//! Fuzz-style tests for the GO Challenge 1 readers, of `case.raw`, `case.rop`, `case.inl` and
//! `case.con`: truncated, malformed and oversized input must give an `Err`, never a panic, and
//! so must converting what does read, into a `Case`, costs, participation factors or outages. As in `matpower_fuzz_test.rs`, inputs are generated
//! deterministically from a fixed seed, so a failure always reproduces, and the seeds are the
//! hand-written fixtures, since the datasets aren't committed.

use std::fs;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::PathBuf;

use ybus_powerflow::case::go::{Contingencies, GoKeys, RawCase, RawCosts, RawParticipation};

/// The fixture `name`, with LF and with CRLF line endings
fn fixture_seeds(name: &str) -> Vec<String> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/go/small")
        .join(name);
    let lf = fs::read_to_string(path).expect("the fixture is committed");
    let crlf = lf.replace('\n', "\r\n");
    vec![lf, crlf]
}

/// The `case.raw` fixture, with LF and with CRLF line endings
fn seeds() -> Vec<String> {
    fixture_seeds("case.raw")
}

/// The `case.rop` fixture, with LF and with CRLF line endings
fn rop_seeds() -> Vec<String> {
    fixture_seeds("case.rop")
}

/// The `case.inl` fixture, with LF and with CRLF line endings
fn inl_seeds() -> Vec<String> {
    fixture_seeds("case.inl")
}

/// The `case.con` fixture, with LF and with CRLF line endings
fn con_seeds() -> Vec<String> {
    fixture_seeds("case.con")
}

/// The keys of the `case.raw` fixture, which the `case.rop` fixture's costs resolve against
fn keys() -> GoKeys {
    let raw = RawCase::parse(&seeds()[0]).expect("the fixture reads");
    raw.to_case().expect("the fixture converts").1
}

/// Tokens that tend to break this reader: its structural characters, terminators and the file
/// end, numbers at and past the limits of the integer and float types, and awkward text.
const TOKENS: &[&str] = &[
    "0",
    "0 /",
    "Q",
    "/",
    ",",
    ",,",
    "'",
    "''",
    "\"",
    " ",
    "\t",
    "\n",
    "\r\n",
    "\r",
    "-1",
    "1.5",
    "4294967296",
    "9007199254740993",
    "18446744073709551616",
    "1e30",
    "1e400",
    "-1e400",
    "NaN",
    "inf",
    "1.5.5",
    "'AB'",
    "'ABC'",
    "'é'",
    "\u{0}",
    "\u{feff}",
];

/// The LCG used by the other test files.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }
}

/// Applies one to three random edits to `input`: replacing, inserting or deleting a byte,
/// inserting a token, duplicating or deleting a line, or truncating.
fn mutate(input: &[u8], rng: &mut Lcg) -> Vec<u8> {
    let mut bytes = input.to_vec();
    for _ in 0..1 + rng.below(3) {
        let at = rng.below(bytes.len() + 1);
        match rng.below(7) {
            0 if at < bytes.len() => bytes[at] = rng.next() as u8,
            1 => bytes.insert(at, rng.next() as u8),
            2 if at < bytes.len() => {
                bytes.remove(at);
            }
            3 | 4 => {
                let token = TOKENS[rng.below(TOKENS.len())].as_bytes();
                bytes.splice(at..at, token.iter().copied());
            }
            5 => {
                let text = String::from_utf8_lossy(&bytes).into_owned();
                let mut lines: Vec<&str> = text.lines().collect();
                if !lines.is_empty() {
                    let line = rng.below(lines.len());
                    if rng.below(2) == 0 {
                        lines.insert(line, lines[line]);
                    } else {
                        lines.remove(line);
                    }
                }
                bytes = lines.join("\n").into_bytes();
            }
            _ => bytes.truncate(at),
        }
    }
    bytes
}

/// Parses `bytes` through `RawCase::from_bytes`, the path `from_path` uses, converts the result
/// with `to_case` if it reads, and fails the test if either panics.
fn assert_no_panic(bytes: &[u8]) {
    let result = catch_unwind(AssertUnwindSafe(|| {
        if let Ok(raw) = RawCase::from_bytes(bytes) {
            let _ = raw.to_case();
        }
    }));
    if result.is_err() {
        panic!(
            "parsing panicked on input {:?}",
            String::from_utf8_lossy(bytes)
        );
    }
}

#[test]
fn go_raw_seeds_parse() {
    // The mutations only probe the reader if they start from valid input
    for seed in seeds() {
        match RawCase::parse(&seed) {
            Ok(raw) => {
                if let Err(err) = raw.to_case() {
                    panic!("seed doesn't convert: {err}");
                }
            }
            Err(err) => panic!("seed doesn't parse: {err}"),
        }
    }
}

#[test]
fn go_raw_fuzz_truncation_never_panics() {
    for seed in seeds() {
        for end in 0..=seed.len() {
            assert_no_panic(&seed.as_bytes()[..end]);
        }
    }
}

#[test]
fn go_raw_fuzz_mutation_never_panics() {
    let seeds = seeds();
    let mut rng = Lcg(0x60_ca5e);
    for round in 0..20_000 {
        let input = mutate(seeds[round % seeds.len()].as_bytes(), &mut rng);
        assert_no_panic(&input);
    }
}

#[test]
fn go_raw_fuzz_oversized_input_never_panics() {
    let head = "0, 100.00, 33, 0, 0, 60.00\nline 2\nline 3\n";
    let bus = "1,'',230.0,3,1,1,1,1.0,0.0,1.1,0.9,1.1,0.9\n";
    let cases = [
        // Bus numbers and step counts too large for usize, u32 or exactly in f64
        format!("{head}18446744073709551616,'',230.0,3,1,1,1,1.0,0.0,1.1,0.9,1.1,0.9\n"),
        format!("{head}1e300,'',230.0,3,1,1,1,1.0,0.0,1.1,0.9,1.1,0.9\n"),
        // Very long lines, fields and strings, and many records
        format!("{head}{}\n", "9".repeat(100_000)),
        format!("{head}{}\n", "1,".repeat(100_000)),
        format!("{head}'{}'\n", "A".repeat(100_000)),
        format!("{head}{}0\n", bus.repeat(10_000)),
        // A quote that never closes, and terminators only
        format!("{head}'{}", "x".repeat(10_000)),
        format!("{head}{}", "0\n".repeat(10_000)),
    ];
    for case in &cases {
        assert_no_panic(case.as_bytes());
    }
}

/// Parses `bytes` through `RawCosts::from_bytes`, resolves the result against `keys` if it
/// reads, and fails the test if either panics.
fn assert_rop_no_panic(bytes: &[u8], keys: &GoKeys) {
    let result = catch_unwind(AssertUnwindSafe(|| {
        if let Ok(costs) = RawCosts::from_bytes(bytes) {
            let _ = costs.to_gencost(keys);
        }
    }));
    if result.is_err() {
        panic!(
            "case.rop parsing panicked on input {:?}",
            String::from_utf8_lossy(bytes)
        );
    }
}

#[test]
fn go_rop_seeds_parse() {
    let keys = keys();
    for seed in rop_seeds() {
        match RawCosts::parse(&seed) {
            Ok(costs) => {
                if let Err(err) = costs.to_gencost(&keys) {
                    panic!("seed doesn't resolve: {err}");
                }
            }
            Err(err) => panic!("seed doesn't parse: {err}"),
        }
    }
}

#[test]
fn go_rop_fuzz_truncation_never_panics() {
    let keys = keys();
    for seed in rop_seeds() {
        for end in 0..=seed.len() {
            assert_rop_no_panic(&seed.as_bytes()[..end], &keys);
        }
    }
}

#[test]
fn go_rop_fuzz_mutation_never_panics() {
    let keys = keys();
    let seeds = rop_seeds();
    let mut rng = Lcg(0x60_c057);
    for round in 0..20_000 {
        let input = mutate(seeds[round % seeds.len()].as_bytes(), &mut rng);
        assert_rop_no_panic(&input, &keys);
    }
}

#[test]
fn go_rop_fuzz_oversized_input_never_panics() {
    let keys = keys();
    // The modification code and the four empty sections before the dispatch units
    let head = "0\n0\n0\n0\n0\n";
    let to_costs = "0\n0\n0\n0\n0\n";
    let cases = [
        // An NPAIRS far beyond the points given, which mustn't be reserved up front
        format!("{head}{to_costs}1,'L',4294967295\n0,0\n1,1\n0\nQ\n"),
        format!("{head}{to_costs}1,'L',18446744073709551616\n0,0\n"),
        // Table numbers too large for usize or exactly in f64
        format!("{head}1,1,0,18446744073709551616\n0\n"),
        format!("{head}1,1,0,1e300\n0\n"),
        // Very long lines and many records and points
        format!("{head}{}\n", "9".repeat(100_000)),
        format!("{head}{}0\n", "1,1,0,1\n".repeat(10_000)),
        format!(
            "{head}{to_costs}1,'L',100000\n{}0\n",
            (0..100_000)
                .map(|k| format!("{k},{k}\n"))
                .collect::<String>()
        ),
        // Terminators only, and a quote that never closes
        "0\n".repeat(10_000),
        format!("{head}{to_costs}1,'{}", "x".repeat(10_000)),
    ];
    for case in &cases {
        assert_rop_no_panic(case.as_bytes(), &keys);
    }
}

/// Parses `bytes` through `RawParticipation::from_bytes`, resolves the result against `keys`
/// if it reads, and fails the test if either panics.
fn assert_inl_no_panic(bytes: &[u8], keys: &GoKeys) {
    let result = catch_unwind(AssertUnwindSafe(|| {
        if let Ok(participation) = RawParticipation::from_bytes(bytes) {
            let _ = participation.to_factors(keys);
        }
    }));
    if result.is_err() {
        panic!(
            "case.inl parsing panicked on input {:?}",
            String::from_utf8_lossy(bytes)
        );
    }
}

#[test]
fn go_inl_seeds_parse() {
    let keys = keys();
    for seed in inl_seeds() {
        match RawParticipation::parse(&seed) {
            Ok(participation) => {
                if let Err(err) = participation.to_factors(&keys) {
                    panic!("seed doesn't resolve: {err}");
                }
            }
            Err(err) => panic!("seed doesn't parse: {err}"),
        }
    }
}

#[test]
fn go_inl_fuzz_truncation_never_panics() {
    let keys = keys();
    for seed in inl_seeds() {
        for end in 0..=seed.len() {
            assert_inl_no_panic(&seed.as_bytes()[..end], &keys);
        }
    }
}

#[test]
fn go_inl_fuzz_mutation_never_panics() {
    let keys = keys();
    let seeds = inl_seeds();
    let mut rng = Lcg(0x60_1a1);
    for round in 0..20_000 {
        let input = mutate(seeds[round % seeds.len()].as_bytes(), &mut rng);
        assert_inl_no_panic(&input, &keys);
    }
}

#[test]
fn go_inl_fuzz_oversized_input_never_panics() {
    let keys = keys();
    let cases = [
        // Bus numbers too large for usize or exactly in f64, and an R past f64
        "18446744073709551616,1,0,0,0,1,0\n0\n".to_string(),
        "1e300,1,0,0,0,1,0\n0\n".to_string(),
        "1,1,0,0,0,1e400,0\n0\n".to_string(),
        // Very long lines, many records and many repeats of one generator
        format!("{}\n0\n", "9".repeat(100_000)),
        format!("{}0\n", "1,1,0,0,0,1,0\n".repeat(10_000)),
        format!("{}0\n", "3,7,0,0,0,1,0\n".repeat(10_000)),
        // Terminators only, and a quote that never closes
        "0\n".repeat(10_000),
        format!("1,'{}", "x".repeat(10_000)),
    ];
    for case in &cases {
        assert_inl_no_panic(case.as_bytes(), &keys);
    }
}

/// Parses `bytes` through `Contingencies::from_bytes`, maps the result onto outages through
/// `keys` if it reads, and fails the test if either panics.
fn assert_con_no_panic(bytes: &[u8], keys: &GoKeys) {
    let result = catch_unwind(AssertUnwindSafe(|| {
        if let Ok(contingencies) = Contingencies::from_bytes(bytes) {
            let _ = contingencies.to_outages(keys);
        }
    }));
    if result.is_err() {
        panic!(
            "case.con parsing panicked on input {:?}",
            String::from_utf8_lossy(bytes)
        );
    }
}

#[test]
fn go_con_seeds_parse() {
    let keys = keys();
    for seed in con_seeds() {
        match Contingencies::parse(&seed) {
            Ok(contingencies) => {
                if let Err(err) = contingencies.to_outages(&keys) {
                    panic!("seed doesn't map: {err}");
                }
            }
            Err(err) => panic!("seed doesn't parse: {err}"),
        }
    }
}

#[test]
fn go_con_fuzz_truncation_never_panics() {
    let keys = keys();
    for seed in con_seeds() {
        for end in 0..=seed.len() {
            assert_con_no_panic(&seed.as_bytes()[..end], &keys);
        }
    }
}

#[test]
fn go_con_fuzz_mutation_never_panics() {
    let keys = keys();
    let seeds = con_seeds();
    let mut rng = Lcg(0x60_c0a);
    for round in 0..20_000 {
        let input = mutate(seeds[round % seeds.len()].as_bytes(), &mut rng);
        assert_con_no_panic(&input, &keys);
    }
}

#[test]
fn go_con_fuzz_oversized_input_never_panics() {
    let keys = keys();
    let event = |from: &str| format!("OPEN BRANCH FROM BUS {from} TO BUS 2 CIRCUIT 1");
    let cases = [
        // Bus numbers too large for usize or exactly in f64
        format!(
            "CONTINGENCY A\n{}\nEND\nEND\n",
            event("18446744073709551616")
        ),
        format!("CONTINGENCY A\n{}\nEND\nEND\n", event("1e300")),
        // A very long label and line, and many contingencies
        format!("CONTINGENCY {}\nEND\nEND\n", "L".repeat(100_000)),
        format!("{}\n", "OPEN ".repeat(100_000)),
        (0..10_000)
            .map(|k| format!("CONTINGENCY C{k}\n{}\nEND\n", event("1")))
            .collect::<String>()
            + "END\n",
        // Start lines and ENDs only
        "CONTINGENCY A\n".repeat(10_000),
        "END\n".repeat(10_000),
    ];
    for case in &cases {
        assert_con_no_panic(case.as_bytes(), &keys);
    }
}
