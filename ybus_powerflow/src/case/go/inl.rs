//! Reading `case.inl`: the generators' participation factors (formulation, A.4), faithfully,
//! and resolving them into generator order (C.11).

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use super::convert::first_seen;
use super::text::{self, classify, Kind, Record};
use super::{GoFile, GoKeys};
use crate::case::decode;
use crate::powerflow_error::PowerflowError;

/// A `case.inl` file's participation factors: its one section's records, in file order.
///
/// Nothing is cross-checked here: a record for a generator that doesn't exist, or two for one
/// generator, read without error. [`RawParticipation::to_factors`] resolves and checks them.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RawParticipation {
    /// The records, one per listed generator.
    pub factors: Vec<RawParticipationFactor>,
}

/// A unit inertia and governor response record (A.4).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RawParticipationFactor {
    /// The line of `case.inl` the record is on.
    pub source_line: usize,
    /// I: the generator's bus number.
    pub bus_label: usize,
    /// ID: the generator's ID at its bus, trimmed, as `case.raw`'s generator ID is. The
    /// formulation quotes it, and the data writes it without quotes; both are read.
    pub id: String,
    /// R: the generator's participation factor αg in post-contingency redispatch (C.11), a
    /// dimensionless number from 0. PSS/E calls this field the governor permanent droop.
    pub factor: f64,
}

fn error(line: usize, message: impl Into<String>) -> PowerflowError {
    text::error(GoFile::Inl, line, message)
}

impl RawParticipation {
    /// Reads and parses a `case.inl` file; see [`RawParticipation::parse`].
    ///
    /// Returns `PowerflowError::NoCaseFile` if the file can't be read.
    pub fn from_path(path: impl AsRef<Path>) -> Result<RawParticipation, PowerflowError> {
        let path = path.as_ref();
        let bytes = fs::read(path).map_err(|err| PowerflowError::NoCaseFile {
            bad_path: path.to_path_buf(),
            reason: err.to_string(),
        })?;
        RawParticipation::from_bytes(&bytes)
    }

    /// Parses the raw bytes of a `case.inl` file, decoded as
    /// [`Case::from_bytes`](crate::case::Case::from_bytes) decodes a MATPOWER file; see
    /// [`RawParticipation::parse`]. Challenge 1's files are ASCII.
    pub fn from_bytes(bytes: &[u8]) -> Result<RawParticipation, PowerflowError> {
        RawParticipation::parse(&decode(bytes))
    }

    /// Parses the text of a Challenge 1 `case.inl` file: PSS/E's INLF format, in the subset
    /// the formulation's A.1.3 and A.4 allow.
    ///
    /// - **Syntax:** as `case.raw`'s; see [`RawCase::parse`](super::RawCase::parse).
    /// - **One section** of records (I, ID, H, PMAX, PMIN, R, D), with exactly 7 fields, ended
    ///   by a line that reads `0` once its comment is removed, such as `0 / END OF DATA`. Lines
    ///   after it, such as a `Q` line, end the file. The terminator is required: a file that
    ///   ends, or reaches a `Q` line, before it is an error.
    /// - **Each field:** numbers finite, I a whole number from 1, ID one or two upper case
    ///   letters or digits once trimmed, with or without quotes, and R from 0, as A.4 says.
    ///   H, PMAX, PMIN and D are counted but not read.
    ///
    /// Returns `PowerflowError::GoParse`, naming `case.inl` and the line, for anything else.
    pub fn parse(text: &str) -> Result<RawParticipation, PowerflowError> {
        let mut factors = Vec::new();
        let mut last = 0;
        for (number, line) in text::lines(text) {
            last = number;
            match classify(GoFile::Inl, number, line)? {
                Kind::Terminator => return Ok(RawParticipation { factors }),
                Kind::End => {
                    return Err(error(
                        number,
                        "the file ends before its records' terminator, a line that reads 0",
                    ))
                }
                Kind::Record(content) => {
                    let record = Record::split(GoFile::Inl, number, content)?;
                    factors.push(participation_factor(&record)?);
                }
            }
        }
        Err(error(
            last.max(1),
            "the file ends before its records' terminator, a line that reads 0",
        ))
    }

    /// Each generator's participation factor, by the formulation's C.11, in case generator
    /// order, the rows `keys` gives. A generator without a record has a factor of 0, as A.4
    /// lists only the nonzero ones.
    ///
    /// Returns `PowerflowError::GoParse`, naming `case.inl` and the record's line, for a record
    /// for a generator `keys` doesn't have, or a second one for a generator.
    pub fn to_factors(&self, keys: &GoKeys) -> Result<Vec<f64>, PowerflowError> {
        let mut factors = vec![0.0; keys.generator_keys().len()];
        let mut seen = HashMap::with_capacity(self.factors.len());
        for record in &self.factors {
            let line = record.source_line;
            let (bus, id) = (record.bus_label, &record.id);
            let row = keys.generator_row(bus, id).ok_or_else(|| {
                error(
                    line,
                    format!(
                        "a record is for generator '{id}' at bus {bus}, which case.raw doesn't \
                         have"
                    ),
                )
            })?;
            first_seen(&mut seen, row, line).map_err(|first| {
                error(
                    line,
                    format!("generator '{id}' at bus {bus} has a record already, on line {first}"),
                )
            })?;
            factors[row] = record.factor;
        }
        Ok(factors)
    }
}

fn participation_factor(r: &Record) -> Result<RawParticipationFactor, PowerflowError> {
    r.expect_len("a unit inertia and governor response record", 7)?;
    let bus_label = r.label(0, "I")?;
    let id = r.short_id_maybe_quoted(1, "ID")?;
    let factor = r.float(5, "R")?;
    if factor < 0.0 {
        return Err(r.error(format!(
            "R (field 6), the participation factor, is {factor}; A.4 has it nonnegative"
        )));
    }
    Ok(RawParticipationFactor {
        source_line: r.line(),
        bus_label,
        id,
        factor,
    })
}
