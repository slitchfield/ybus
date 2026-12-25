//! The competition's solution files (the formulation's Appendix E): `solution1.txt`, the base
//! case, and `solution2.txt`, each contingency's response, read into and written from a
//! [`ScopfSolution`].
//!
//! `solution1.txt` has two sections, each a marker line, a header line and its rows:
//!
//! ```text
//! --bus section
//! i, v, theta, b
//! 1,1.05,0.0,-5.0
//! --generator section
//! i, uid, p, q
//! 1,'1 ',175.29,1.80
//! ```
//!
//! Each bus row gives its number, voltage magnitude (p.u.), angle (degrees) and switched shunt
//! susceptance (MVAr at 1.0 p.u.). Each generator row gives its bus, ID, and real and reactive
//! outputs (MW, MVAr). `solution2.txt` repeats a block per contingency: a `--contingency`
//! marker, a header and the label, then the same two sections, then a `--delta section` marker,
//! a header and `Δ_k` (MW).
//!
//! **Reading** follows the competition's evaluator (`evaluation.py`), and is strict where it is:
//! - Fields are separated by commas, with blanks around them ignored.
//! - Every bus and generator has one row in each section, in any order.
//! - IDs and labels are compared with quotes and blanks removed, so `'1 '` is ID `1`.
//! - Contingency blocks may come in any order, each label once.
//! - A header line's text isn't checked, as the evaluator skips it.
//!
//! Beyond what the evaluator checks, a number must be finite, and an empty line may only come
//! at the end. Errors are [`PowerflowError::GoParse`], naming the file
//! ([`GoFile::Solution1`] or [`GoFile::Solution2`]) and the line.
//!
//! **Writing** gives every bus and generator in the instance's order, with IDs and labels as
//! the instance's files give them, trimmed, and numbers in Rust's shortest form that reads
//! back as the same `f64`.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use super::{ContingencySolution, OperatingPoint, ScopfSolution};
use crate::case::go::{GoFile, GoInstance};
use crate::powerflow_error::PowerflowError;

/// An ID or label as the evaluator compares them: without quotes or blanks (its
/// `clean_string`)
fn clean(text: &str) -> String {
    text.chars()
        .filter(|&c| c != '\'' && c != '"' && c != ' ')
        .collect()
}

/// The instance's rows by the solution files' keys
struct Keys {
    buses: HashMap<usize, usize>,
    generators: HashMap<(usize, String), usize>,
    contingencies: HashMap<String, usize>,
}

impl Keys {
    fn new(instance: &GoInstance) -> Keys {
        Keys {
            buses: instance
                .raw
                .buses
                .iter()
                .enumerate()
                .map(|(row, bus)| (bus.bus_label, row))
                .collect(),
            generators: instance
                .raw
                .generators
                .iter()
                .enumerate()
                .map(|(row, g)| ((g.bus_label, clean(&g.id)), row))
                .collect(),
            contingencies: instance
                .contingencies
                .contingencies
                .iter()
                .enumerate()
                .map(|(c, contingency)| (clean(&contingency.label), c))
                .collect(),
        }
    }
}

/// A solution file's lines, numbered from 1, with one line of lookahead
struct Lines<R> {
    lines: std::io::Lines<R>,
    file: GoFile,
    /// The number of the last line taken
    line: usize,
    peeked: Option<String>,
}

impl<R: BufRead> Lines<R> {
    fn new(reader: R, file: GoFile) -> Lines<R> {
        Lines {
            lines: reader.lines(),
            file,
            line: 0,
            peeked: None,
        }
    }

    fn error(&self, line: usize, message: impl Into<String>) -> PowerflowError {
        PowerflowError::GoParse {
            file: self.file,
            line,
            message: message.into(),
        }
    }

    /// The next line, without taking it, `None` at the end
    fn peek(&mut self) -> Result<Option<&str>, PowerflowError> {
        if self.peeked.is_none() {
            match self.lines.next() {
                None => return Ok(None),
                Some(Ok(mut text)) => {
                    if text.ends_with('\r') {
                        text.pop();
                    }
                    self.peeked = Some(text);
                }
                Some(Err(err)) => {
                    return Err(self.error(self.line + 1, format!("couldn't be read: {err}")))
                }
            }
        }
        Ok(self.peeked.as_deref())
    }

    /// The next line and its number, `None` at the end
    fn next(&mut self) -> Result<Option<(usize, String)>, PowerflowError> {
        self.peek()?;
        Ok(self.peeked.take().map(|text| {
            self.line += 1;
            (self.line, text)
        }))
    }

    /// Whether only empty lines are left, which it takes. An empty line with more after it is
    /// an error.
    fn at_end(&mut self) -> Result<bool, PowerflowError> {
        let mut empty = None;
        loop {
            match self.peek()? {
                None => return Ok(true),
                Some(text) if text.trim().is_empty() => {
                    empty = empty.or(Some(self.line + 1));
                    self.next()?;
                }
                Some(_) => {
                    return match empty {
                        None => Ok(false),
                        Some(line) => Err(self.error(line, "an empty line inside the file")),
                    }
                }
            }
        }
    }

    /// Takes the marker line `--<name>`, compared without case or surrounding blanks, and the
    /// header line after it, which isn't checked
    fn section(&mut self, name: &str) -> Result<usize, PowerflowError> {
        let marker = format!("--{name}");
        let (line, text) = match self.next()? {
            Some(next) => next,
            None => {
                return Err(self.error(self.line + 1, format!("the file ends before `{marker}`")))
            }
        };
        if !text.trim().eq_ignore_ascii_case(&marker) {
            return Err(self.error(line, format!("expected `{marker}`, found `{text}`")));
        }
        match self.next()? {
            Some((_, header)) if !header.trim_start().starts_with("--") => Ok(line),
            _ => Err(self.error(line + 1, format!("expected the header line of `{marker}`"))),
        }
    }

    /// The rows up to the next marker line or the end, with their numbers. An empty line is an
    /// error unless only empty lines follow it ([`Lines::at_end`]).
    fn rows(&mut self) -> Result<Vec<(usize, String)>, PowerflowError> {
        let mut rows = Vec::new();
        loop {
            match self.peek()? {
                None => return Ok(rows),
                Some(text) if text.trim_start().starts_with("--") => return Ok(rows),
                Some(text) if text.trim().is_empty() => {
                    self.at_end()?;
                    return Ok(rows);
                }
                Some(_) => rows.push(self.next()?.expect("peeked")),
            }
        }
    }

    /// `text`'s comma-separated fields, trimmed, which must number `count`
    fn fields<'t>(
        &self,
        line: usize,
        text: &'t str,
        count: usize,
        what: &str,
    ) -> Result<Vec<&'t str>, PowerflowError> {
        let fields: Vec<&str> = text.split(',').map(str::trim).collect();
        if fields.len() == count {
            Ok(fields)
        } else {
            Err(self.error(
                line,
                format!("{what} has {} fields, not {count}", fields.len()),
            ))
        }
    }

    fn number(&self, line: usize, field: &str, what: &str) -> Result<f64, PowerflowError> {
        match field.parse::<f64>() {
            Ok(value) if value.is_finite() => Ok(value),
            _ => Err(self.error(line, format!("{what} `{field}` isn't a finite number"))),
        }
    }

    fn label(&self, line: usize, field: &str, what: &str) -> Result<usize, PowerflowError> {
        field
            .parse::<usize>()
            .map_err(|_| self.error(line, format!("{what} `{field}` isn't a bus number")))
    }

    /// The bus and generator sections into `point`
    fn point(&mut self, keys: &Keys, point: &mut OperatingPoint) -> Result<(), PowerflowError> {
        let section = self.section("bus section")?;
        let mut seen = vec![None; point.vm_pu.len()];
        for (line, text) in self.rows()? {
            let fields = self.fields(line, &text, 4, "a bus row")?;
            let bus = self.label(line, fields[0], "the bus")?;
            let row = *keys
                .buses
                .get(&bus)
                .ok_or_else(|| self.error(line, format!("bus {bus} isn't in case.raw")))?;
            if let Some(first) = seen[row] {
                return Err(self.error(
                    line,
                    format!("bus {bus} has a row already, on line {first}"),
                ));
            }
            seen[row] = Some(line);
            point.vm_pu[row] = self.number(line, fields[1], "the voltage magnitude")?;
            point.va_deg[row] = self.number(line, fields[2], "the voltage angle")?;
            point.bs_mvar[row] = self.number(line, fields[3], "the switched shunt susceptance")?;
        }
        if let Some(row) = seen.iter().position(Option::is_none) {
            return Err(self.error(
                section,
                format!(
                    "the section has no row for bus {}",
                    label_of(&keys.buses, row)
                ),
            ));
        }

        let section = self.section("generator section")?;
        let mut seen = vec![None; point.pg_mw.len()];
        for (line, text) in self.rows()? {
            let fields = self.fields(line, &text, 4, "a generator row")?;
            let bus = self.label(line, fields[0], "the generator's bus")?;
            let id = clean(fields[1]);
            let row = *keys.generators.get(&(bus, id.clone())).ok_or_else(|| {
                self.error(
                    line,
                    format!("bus {bus} has no generator with ID '{id}' in case.raw"),
                )
            })?;
            if let Some(first) = seen[row] {
                return Err(self.error(
                    line,
                    format!("generator '{id}' at bus {bus} has a row already, on line {first}"),
                ));
            }
            seen[row] = Some(line);
            point.pg_mw[row] = self.number(line, fields[2], "the real power output")?;
            point.qg_mvar[row] = self.number(line, fields[3], "the reactive power output")?;
        }
        if let Some(row) = seen.iter().position(Option::is_none) {
            let ((bus, id), _) = keys
                .generators
                .iter()
                .find(|(_, &r)| r == row)
                .expect("every row has a key");
            return Err(self.error(
                section,
                format!("the section has no row for generator '{id}' at bus {bus}"),
            ));
        }
        Ok(())
    }
}

/// The bus label of `row`
fn label_of(buses: &HashMap<usize, usize>, row: usize) -> usize {
    *buses
        .iter()
        .find(|(_, &r)| r == row)
        .expect("every row has a label")
        .0
}

fn sizes(instance: &GoInstance) -> (usize, usize) {
    (instance.case.bus.len(), instance.case.generator.len())
}

/// Reads `solution1.txt`, the base case, for `instance`.
///
/// # Errors
///
/// [`PowerflowError::GoParse`] naming [`GoFile::Solution1`] and the line, for a file that
/// doesn't follow the format or doesn't fit the instance: a missing or repeated row, a bus or
/// generator the instance doesn't have, or a number that isn't finite.
pub fn read_solution1(
    instance: &GoInstance,
    reader: impl BufRead,
) -> Result<OperatingPoint, PowerflowError> {
    let keys = Keys::new(instance);
    let (buses, generators) = sizes(instance);
    let mut lines = Lines::new(reader, GoFile::Solution1);
    let mut point = OperatingPoint::new(buses, generators);
    lines.point(&keys, &mut point)?;
    if !lines.at_end()? {
        let line = lines.line + 1;
        return Err(lines.error(line, "expected the end of the file"));
    }
    Ok(point)
}

/// Reads `solution2.txt`, each contingency's response, for `instance`, in the instance's
/// order.
///
/// # Errors
///
/// [`PowerflowError::GoParse`] naming [`GoFile::Solution2`] and the line, as
/// [`read_solution1`] gives them, and for a contingency that's missing, repeated or not the
/// instance's.
pub fn read_solution2(
    instance: &GoInstance,
    reader: impl BufRead,
) -> Result<Vec<ContingencySolution>, PowerflowError> {
    let keys = Keys::new(instance);
    let (buses, generators) = sizes(instance);
    let count = instance.contingencies.contingencies.len();
    let mut lines = Lines::new(reader, GoFile::Solution2);
    let mut responses: Vec<Option<(usize, ContingencySolution)>> = vec![None; count];
    while !lines.at_end()? {
        let start = lines.section("contingency")?;
        let rows = lines.rows()?;
        let (line, text) = match rows.as_slice() {
            [row] => row.clone(),
            _ => {
                return Err(lines.error(
                    start,
                    format!("the contingency has {} label lines, not 1", rows.len()),
                ))
            }
        };
        let label = clean(&text);
        let c = *keys
            .contingencies
            .get(&label)
            .ok_or_else(|| lines.error(line, format!("contingency '{label}' isn't in case.con")))?;
        if let Some((first, _)) = &responses[c] {
            return Err(lines.error(
                line,
                format!("contingency '{label}' has a block already, from line {first}"),
            ));
        }
        let mut point = OperatingPoint::new(buses, generators);
        lines.point(&keys, &mut point)?;
        let section = lines.section("delta section")?;
        let rows = lines.rows()?;
        let delta_mw = match rows.as_slice() {
            [(line, text)] => {
                let fields = lines.fields(*line, text, 1, "the delta row")?;
                lines.number(*line, fields[0], "delta")?
            }
            _ => {
                return Err(lines.error(
                    section,
                    format!("the delta section has {} rows, not 1", rows.len()),
                ))
            }
        };
        responses[c] = Some((start, ContingencySolution::new(point, delta_mw)));
    }
    let end = lines.line + 1;
    responses
        .into_iter()
        .enumerate()
        .map(|(c, response)| {
            response.map(|(_, response)| response).ok_or_else(|| {
                lines.error(
                    end,
                    format!(
                        "the file ends without contingency '{}'",
                        instance.contingencies.contingencies[c].label
                    ),
                )
            })
        })
        .collect()
}

/// Every value of `point` finite, or [`PowerflowError::WriteFailed`] naming the first that
/// isn't, in `name`
fn finite(instance: &GoInstance, point: &OperatingPoint, name: &str) -> Result<(), PowerflowError> {
    let raw = &instance.raw;
    let refuse = |table: &str, whose: String, value: f64| PowerflowError::WriteFailed {
        reason: format!("{name} {table} {whose} is {value}, which the files can't hold"),
    };
    let buses = [
        ("vm_pu", &point.vm_pu),
        ("va_deg", &point.va_deg),
        ("bs_mvar", &point.bs_mvar),
    ];
    for (table, values) in buses {
        if let Some(i) = values.iter().position(|v| !v.is_finite()) {
            let whose = format!("at bus {}", raw.buses[i].bus_label);
            return Err(refuse(table, whose, values[i]));
        }
    }
    for (table, values) in [("pg_mw", &point.pg_mw), ("qg_mvar", &point.qg_mvar)] {
        if let Some(k) = values.iter().position(|v| !v.is_finite()) {
            let g = &raw.generators[k];
            let whose = format!("of generator '{}' at bus {}", g.id, g.bus_label);
            return Err(refuse(table, whose, values[k]));
        }
    }
    Ok(())
}

fn write_failed(err: std::io::Error) -> PowerflowError {
    PowerflowError::WriteFailed {
        reason: err.to_string(),
    }
}

/// The bus and generator sections of `point`
fn write_point(
    instance: &GoInstance,
    point: &OperatingPoint,
    out: &mut impl Write,
) -> std::io::Result<()> {
    writeln!(out, "--bus section")?;
    writeln!(out, "i, v, theta, b")?;
    for (i, bus) in instance.raw.buses.iter().enumerate() {
        writeln!(
            out,
            "{},{:?},{:?},{:?}",
            bus.bus_label, point.vm_pu[i], point.va_deg[i], point.bs_mvar[i]
        )?;
    }
    writeln!(out, "--generator section")?;
    writeln!(out, "i, uid, p, q")?;
    for (k, g) in instance.raw.generators.iter().enumerate() {
        writeln!(
            out,
            "{},{},{:?},{:?}",
            g.bus_label, g.id, point.pg_mw[k], point.qg_mvar[k]
        )?;
    }
    Ok(())
}

/// Writes `point` as `solution1.txt` for `instance` to `out`.
///
/// # Errors
///
/// [`PowerflowError::SolutionMismatch`] if `point` doesn't fit the instance, and
/// [`PowerflowError::WriteFailed`] for a value that isn't finite or an error from `out`.
pub fn write_solution1(
    instance: &GoInstance,
    point: &OperatingPoint,
    mut out: impl Write,
) -> Result<(), PowerflowError> {
    let (buses, generators) = sizes(instance);
    point.check(0, buses, generators)?;
    finite(instance, point, "the base case's")?;
    write_point(instance, point, &mut out).map_err(write_failed)?;
    out.flush().map_err(write_failed)
}

/// Writes `responses` as `solution2.txt` for `instance` to `out`, in the instance's order.
///
/// # Errors
///
/// As [`write_solution1`], and [`PowerflowError::SolutionMismatch`] if there isn't one response
/// per contingency.
pub fn write_solution2(
    instance: &GoInstance,
    responses: &[ContingencySolution],
    mut out: impl Write,
) -> Result<(), PowerflowError> {
    let (buses, generators) = sizes(instance);
    let contingencies = &instance.contingencies.contingencies;
    super::mismatch(
        || "contingencies".to_string(),
        contingencies.len(),
        responses.len(),
    )?;
    for (c, response) in responses.iter().enumerate() {
        response.point.check(c + 1, buses, generators)?;
        let name = format!("contingency {}'s", contingencies[c].label);
        finite(instance, &response.point, &name)?;
        if !response.delta_mw.is_finite() {
            return Err(PowerflowError::WriteFailed {
                reason: format!(
                    "{name} delta_mw is {}, which the files can't hold",
                    response.delta_mw
                ),
            });
        }
    }
    let mut write = || -> std::io::Result<()> {
        for (contingency, response) in contingencies.iter().zip(responses) {
            writeln!(out, "--contingency")?;
            writeln!(out, "label")?;
            writeln!(out, "{}", contingency.label)?;
            write_point(instance, &response.point, &mut out)?;
            writeln!(out, "--delta section")?;
            writeln!(out, "delta")?;
            writeln!(out, "{:?}", response.delta_mw)?;
        }
        out.flush()
    };
    write().map_err(write_failed)
}

/// Opens `path` for reading, or [`PowerflowError::NoCaseFile`]
fn open(path: &Path) -> Result<BufReader<File>, PowerflowError> {
    File::open(path)
        .map(BufReader::new)
        .map_err(|err| PowerflowError::NoCaseFile {
            bad_path: path.to_path_buf(),
            reason: err.to_string(),
        })
}

/// Creates `path` for writing, or [`PowerflowError::WriteFailed`]
fn create(path: &Path) -> Result<BufWriter<File>, PowerflowError> {
    File::create(path)
        .map(BufWriter::new)
        .map_err(|err| PowerflowError::WriteFailed {
            reason: format!("{}: {err}", path.display()),
        })
}

impl ScopfSolution {
    /// Reads the solution of `instance` from its two files, `solution1.txt` and
    /// `solution2.txt` ([`read_solution1`], [`read_solution2`]).
    ///
    /// # Errors
    ///
    /// [`PowerflowError::NoCaseFile`] for a file that can't be opened, and the readers' errors.
    pub fn read_files(
        instance: &GoInstance,
        solution1: impl AsRef<Path>,
        solution2: impl AsRef<Path>,
    ) -> Result<ScopfSolution, PowerflowError> {
        let base = read_solution1(instance, open(solution1.as_ref())?)?;
        let contingencies = read_solution2(instance, open(solution2.as_ref())?)?;
        Ok(ScopfSolution::new(base, contingencies))
    }

    /// Writes the solution of `instance` to its two files, `solution1.txt` and
    /// `solution2.txt` ([`write_solution1`], [`write_solution2`]), replacing them if they
    /// exist.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::WriteFailed`] for a file that can't be created or written, and the
    /// writers' errors.
    pub fn write_files(
        &self,
        instance: &GoInstance,
        solution1: impl AsRef<Path>,
        solution2: impl AsRef<Path>,
    ) -> Result<(), PowerflowError> {
        self.check(instance)?;
        write_solution1(instance, &self.base, create(solution1.as_ref())?)?;
        write_solution2(instance, &self.contingencies, create(solution2.as_ref())?)
    }
}
