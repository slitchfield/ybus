//! Reading `case.rop`: the generators' cost curves, from the three sections Challenge 1 uses
//! (formulation, A.3), faithfully, and resolving each generator's chain into a cost (C.10).

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use super::convert::first_seen;
use super::text::{self, classify, Kind, Record};
use super::{GoFile, GoKeys};
use crate::case::{decode, GenCost};
use crate::powerflow_error::PowerflowError;

/// A `case.rop` file's cost data: the records of the three sections Challenge 1 uses, in file
/// order and in the file's units (MW and $/h).
///
/// Nothing is cross-checked here: a dispatch unit at a generator that doesn't exist, a table
/// that's missing or two tables with one number read without error. [`RawCosts::to_gencost`]
/// resolves and checks them.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RawCosts {
    /// The generator dispatch units: each generator's dispatch table.
    pub dispatch_units: Vec<RawDispatchUnit>,
    /// The active power dispatch tables: each one's cost table.
    pub dispatch_tables: Vec<RawDispatchTable>,
    /// The piecewise linear cost tables: the cost curves.
    pub cost_tables: Vec<RawCostTable>,
    /// The line of the dispatch unit section's terminator, where a generator without a
    /// dispatch unit is reported
    dispatch_units_end: usize,
}

/// A generator dispatch unit record (A.3.1).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RawDispatchUnit {
    /// The line of `case.rop` the record is on.
    pub source_line: usize,
    /// BUS: the generator's bus number.
    pub bus_label: usize,
    /// GENID: the generator's ID at its bus, trimmed, as `case.raw`'s generator ID is. The
    /// formulation quotes it, and the data writes it without quotes; both are read.
    pub id: String,
    /// DSPTBL: the number (TBL) of its active power dispatch table.
    pub dispatch_table: usize,
}

/// An active power dispatch table record (A.3.2).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RawDispatchTable {
    /// The line of `case.rop` the record is on.
    pub source_line: usize,
    /// TBL: the table's number, which dispatch units refer to.
    pub table: usize,
    /// CTBL: the number (LTBL) of its piecewise linear cost table.
    pub cost_table: usize,
}

/// A piecewise linear cost table record (A.3.3): a header line, then one line per point.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RawCostTable {
    /// The line of `case.rop` the header is on.
    pub source_line: usize,
    /// LTBL: the table's number, which dispatch tables refer to.
    pub table: usize,
    /// The NPAIRS points (X, Y): output in MW, with X strictly increasing, and cost in $/h.
    pub points: Vec<(f64, f64)>,
}

/// The sections of a `case.rop` file after its modification code, in order.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Section {
    DispatchUnit,
    DispatchTable,
    CostTable,
    /// A section Challenge 1 doesn't use, named for errors
    Unused(&'static str),
}

const SECTIONS: [Section; 16] = [
    Section::Unused("bus voltage attribute"),
    Section::Unused("adjustable bus shunt"),
    Section::Unused("bus load"),
    Section::Unused("adjustable bus load table"),
    Section::DispatchUnit,
    Section::DispatchTable,
    Section::Unused("generator reserve"),
    Section::Unused("generation reactive capability"),
    Section::Unused("adjustable branch reactance"),
    Section::CostTable,
    Section::Unused("piecewise quadratic cost table"),
    Section::Unused("polynomial and exponential cost table"),
    Section::Unused("period reserve"),
    Section::Unused("branch flow"),
    Section::Unused("interface flow"),
    Section::Unused("linear constraint dependency"),
];

/// The position of the piecewise linear cost table section, the last one read: once it's
/// ended, `Q` or the end of the file may stand in for the rest.
const LAST_USED: usize = 9;

fn error(line: usize, message: impl Into<String>) -> PowerflowError {
    text::error(GoFile::Rop, line, message)
}

impl RawCosts {
    /// Reads and parses a `case.rop` file; see [`RawCosts::parse`].
    ///
    /// Returns `PowerflowError::NoCaseFile` if the file can't be read.
    pub fn from_path(path: impl AsRef<Path>) -> Result<RawCosts, PowerflowError> {
        let path = path.as_ref();
        let bytes = fs::read(path).map_err(|err| PowerflowError::NoCaseFile {
            bad_path: path.to_path_buf(),
            reason: err.to_string(),
        })?;
        RawCosts::from_bytes(&bytes)
    }

    /// Parses the raw bytes of a `case.rop` file, decoded as
    /// [`Case::from_bytes`](crate::case::Case::from_bytes) decodes a MATPOWER file; see
    /// [`RawCosts::parse`]. Challenge 1's files are ASCII.
    pub fn from_bytes(bytes: &[u8]) -> Result<RawCosts, PowerflowError> {
        RawCosts::parse(&decode(bytes))
    }

    /// Parses the text of a Challenge 1 `case.rop` file: PSS/E's ROP format, in the subset the
    /// formulation's A.1.3 and A.3 allow.
    ///
    /// - **Syntax:** as `case.raw`'s; see [`RawCase::parse`](super::RawCase::parse).
    /// - **The modification code:** the first line must read `0`. It's the modification code
    ///   record, and it ends its own section.
    /// - **Sections:** the 16 that follow, in order, each ended by a line that reads `0` once
    ///   its comment is removed. The generator dispatch unit, active power dispatch table and
    ///   piecewise linear cost table sections are read, with exactly their records' field
    ///   counts. The others must be empty: a record in one, such as a cost in a section
    ///   Challenge 1 doesn't read, is an error rather than data dropped without a word. After
    ///   the cost table section's terminator, a `Q` line or the end of the file may end the
    ///   file early.
    /// - **Cost tables:** a header (LTBL, LABEL, NPAIRS), then NPAIRS lines of X and Y. They're
    ///   read by count, so a point line beginning with `0`, such as `0, 0`, is data, as A.3.3
    ///   warns. NPAIRS must be at least 1, and X must increase strictly.
    /// - **Each field:** numbers finite, BUS and the table numbers whole numbers from 1, and
    ///   GENID one or two upper case letters or digits once trimmed, with or without quotes.
    ///   Fields Challenge 1 doesn't use are counted but not read.
    ///
    /// Returns `PowerflowError::GoParse`, naming `case.rop` and the line, for anything else.
    pub fn parse(text: &str) -> Result<RawCosts, PowerflowError> {
        let mut lines = text::lines(text);

        let (number, first) = lines.next().ok_or_else(|| error(1, "the file is empty"))?;
        if classify(GoFile::Rop, number, first)? != Kind::Terminator {
            return Err(error(
                number,
                "the file must start with its modification code, 0, which also ends its \
                 section; other codes change data Challenge 1 gives in full",
            ));
        }

        let mut costs = RawCosts {
            dispatch_units: Vec::new(),
            dispatch_tables: Vec::new(),
            cost_tables: Vec::new(),
            dispatch_units_end: 0,
        };
        let mut last = number;
        for (position, &section) in SECTIONS.iter().enumerate() {
            loop {
                let Some((number, line)) = lines.next() else {
                    // The end of the file ends the rest, once the sections read have ended
                    return finish(costs, position, last);
                };
                last = number;
                match classify(GoFile::Rop, number, line)? {
                    Kind::Terminator => {
                        if section == Section::DispatchUnit {
                            costs.dispatch_units_end = number;
                        }
                        break;
                    }
                    Kind::End => return finish(costs, position, number),
                    Kind::Record(content) => {
                        last = read_record(&mut costs, section, number, content, &mut lines)?
                    }
                }
            }
        }
        // Lines after the last terminator, such as the Q line, end the file
        Ok(costs)
    }

    /// Each generator's cost, by the formulation's C.10: its dispatch unit's table (DSPTBL to
    /// TBL), then that table's cost table (CTBL to LTBL), whose points become a
    /// `GenCost::PiecewiseLinear` with startup and shutdown costs of 0. They're in case
    /// generator order, the rows `keys` gives, ready for [`Case::gencost`](crate::case::Case).
    ///
    /// Only the tables a dispatch unit reaches are resolved; others are ignored, as C.10 never
    /// reads them.
    ///
    /// Returns `PowerflowError::GoParse`, naming `case.rop`, for:
    /// - two dispatch tables with one TBL, or two cost tables with one LTBL, at the second
    /// - a dispatch unit at a generator `keys` doesn't have, or a second one at a generator
    /// - a DSPTBL that names no dispatch table, at the dispatch unit
    /// - a CTBL that names no cost table, at the dispatch table
    /// - a generator without a dispatch unit, naming the generator, at the dispatch unit
    ///   section's terminator
    pub fn to_gencost(&self, keys: &GoKeys) -> Result<Vec<GenCost>, PowerflowError> {
        let mut tables = HashMap::with_capacity(self.dispatch_tables.len());
        let mut seen = HashMap::with_capacity(self.dispatch_tables.len());
        for table in &self.dispatch_tables {
            first_seen(&mut seen, table.table, table.source_line).map_err(|first| {
                error(
                    table.source_line,
                    format!("dispatch table {} is already on line {first}", table.table),
                )
            })?;
            tables.insert(table.table, table);
        }
        let mut curves = HashMap::with_capacity(self.cost_tables.len());
        let mut seen = HashMap::with_capacity(self.cost_tables.len());
        for curve in &self.cost_tables {
            first_seen(&mut seen, curve.table, curve.source_line).map_err(|first| {
                error(
                    curve.source_line,
                    format!("cost table {} is already on line {first}", curve.table),
                )
            })?;
            curves.insert(curve.table, curve);
        }

        let generators = keys.generator_keys();
        let mut costs: Vec<Option<(usize, GenCost)>> = vec![None; generators.len()];
        for unit in &self.dispatch_units {
            let line = unit.source_line;
            let (bus, id) = (unit.bus_label, &unit.id);
            let row = keys.generator_row(bus, id).ok_or_else(|| {
                error(
                    line,
                    format!(
                        "a dispatch unit is for generator '{id}' at bus {bus}, which case.raw \
                         doesn't have"
                    ),
                )
            })?;
            if let Some((first, _)) = &costs[row] {
                return Err(error(
                    line,
                    format!(
                        "generator '{id}' at bus {bus} has a dispatch unit already, on line \
                         {first}"
                    ),
                ));
            }
            let table = tables.get(&unit.dispatch_table).ok_or_else(|| {
                error(
                    line,
                    format!(
                        "DSPTBL is {}, which no active power dispatch table has as its TBL",
                        unit.dispatch_table
                    ),
                )
            })?;
            let curve = curves.get(&table.cost_table).ok_or_else(|| {
                error(
                    table.source_line,
                    format!(
                        "CTBL is {}, which no piecewise linear cost table has as its LTBL",
                        table.cost_table
                    ),
                )
            })?;
            let cost = GenCost::PiecewiseLinear {
                startup: 0.0,
                shutdown: 0.0,
                points: curve.points.clone(),
            };
            costs[row] = Some((line, cost));
        }
        costs
            .into_iter()
            .zip(generators)
            .map(|(cost, (bus, id))| match cost {
                Some((_, cost)) => Ok(cost),
                None => Err(error(
                    self.dispatch_units_end,
                    format!("generator '{id}' at bus {bus} has no dispatch unit"),
                )),
            })
            .collect()
    }
}

/// `costs` once the file has ended in section `position` at `line`: an error if the cost table
/// section hasn't ended.
fn finish(costs: RawCosts, position: usize, line: usize) -> Result<RawCosts, PowerflowError> {
    if position > LAST_USED {
        Ok(costs)
    } else {
        Err(error(
            line,
            "the file ends before its piecewise linear cost tables have ended",
        ))
    }
}

/// Reads one record of `section`, starting at line `number` with `content`, into `costs`, and
/// returns the record's last line. A cost table takes its NPAIRS point lines from `lines`.
fn read_record<'a>(
    costs: &mut RawCosts,
    section: Section,
    number: usize,
    content: &'a str,
    lines: &mut impl Iterator<Item = (usize, &'a str)>,
) -> Result<usize, PowerflowError> {
    let record = Record::split(GoFile::Rop, number, content)?;
    match section {
        Section::DispatchUnit => costs.dispatch_units.push(dispatch_unit(&record)?),
        Section::DispatchTable => costs.dispatch_tables.push(dispatch_table(&record)?),
        Section::CostTable => {
            let (table, last) = cost_table(&record, lines)?;
            costs.cost_tables.push(table);
            return Ok(last);
        }
        Section::Unused(name) => {
            return Err(record.error(format!(
                "a record in the {name} section, which Challenge 1 doesn't use: only the \
                 generator dispatch units, active power dispatch tables and piecewise linear \
                 cost tables are read"
            )))
        }
    }
    Ok(number)
}

fn dispatch_unit(r: &Record) -> Result<RawDispatchUnit, PowerflowError> {
    r.expect_len("a generator dispatch unit record", 4)?;
    Ok(RawDispatchUnit {
        source_line: r.line(),
        bus_label: r.label(0, "BUS")?,
        id: r.short_id_maybe_quoted(1, "GENID")?,
        dispatch_table: r.label(3, "DSPTBL")?,
    })
}

fn dispatch_table(r: &Record) -> Result<RawDispatchTable, PowerflowError> {
    r.expect_len("an active power dispatch table record", 7)?;
    Ok(RawDispatchTable {
        source_line: r.line(),
        table: r.label(0, "TBL")?,
        cost_table: r.label(6, "CTBL")?,
    })
}

/// A cost table whose header is `r`, with its points from `lines`, and the line of its last
/// point.
fn cost_table<'a>(
    r: &Record,
    lines: &mut impl Iterator<Item = (usize, &'a str)>,
) -> Result<(RawCostTable, usize), PowerflowError> {
    r.expect_len("a piecewise linear cost table header", 3)?;
    let table = r.label(0, "LTBL")?;
    let npairs = r.count(2, "NPAIRS")?;
    if npairs == 0 {
        return Err(r.error("NPAIRS (field 3) must be at least 1"));
    }
    // Not reserved by NPAIRS: a file can claim more points than it has
    let mut points: Vec<(f64, f64)> = Vec::new();
    let mut last = r.line();
    for k in 1..=npairs {
        let (number, line) = lines.next().ok_or_else(|| {
            error(
                last,
                format!("the file ends within cost table {table}, at point {k} of its {npairs}"),
            )
        })?;
        last = number;
        let content = match classify(GoFile::Rop, number, line)? {
            Kind::Record(content) => content,
            Kind::Terminator | Kind::End => {
                return Err(error(
                    number,
                    format!(
                        "cost table {table} has {npairs} points (NPAIRS), but this line, where \
                         point {k} should be, ends a section or the file"
                    ),
                ))
            }
        };
        let point = Record::split(GoFile::Rop, number, content)?;
        point.expect_len("a cost table point", 2)?;
        let x = point.float(0, "X")?;
        let y = point.float(1, "Y")?;
        if let Some(&(previous, _)) = points.last() {
            if x <= previous {
                return Err(point.error(format!(
                    "X is {x} after {previous}: a cost table's X must increase strictly"
                )));
            }
        }
        points.push((x, y));
    }
    Ok((
        RawCostTable {
            source_line: r.line(),
            table,
            points,
        },
        last,
    ))
}
