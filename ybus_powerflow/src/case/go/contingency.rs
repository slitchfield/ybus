//! Reading `case.con`: the contingencies (formulation, A.5), faithfully, and mapping each onto
//! the outage of its element's case row (C.12).

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use super::convert::first_seen;
use super::text::{self, Record};
use super::{GoFile, GoKeys};
use crate::case::decode;
use crate::opf::batch::OpfOutage;
use crate::powerflow_error::PowerflowError;

/// A `case.con` file's contingencies, in file order.
///
/// Each contingency's element is checked against the network only by
/// [`Contingency::to_outage`], which finds its case row.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Contingencies {
    /// The contingencies, each with a label of its own.
    pub contingencies: Vec<Contingency>,
}

/// A contingency (A.5): its label, and the element it takes out of service, if any.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Contingency {
    /// The line of `case.con` its start line, `CONTINGENCY <label>`, is on. Its event line,
    /// if it has one, is the next.
    pub source_line: usize,
    /// LABEL: the contingency's identifier, an unquoted token without blanks.
    pub label: String,
    /// The one event Challenge 1 allows, or `None` for a contingency with no event, which
    /// takes nothing out of service: the base case.
    pub event: Option<ContingencyEvent>,
}

/// A contingency's event: one element out of service (A.5.1 and A.5.2).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ContingencyEvent {
    /// `OPEN BRANCH FROM BUS <from> TO BUS <to> CIRCUIT <circuit>`: a line or a two-winding
    /// transformer out of service, named as `case.raw` writes it, from I to J.
    Branch {
        /// I: the bus the branch is from.
        from: usize,
        /// J: the bus the branch is to.
        to: usize,
        /// CKT: its circuit identifier.
        circuit: String,
    },
    /// `REMOVE UNIT <id> FROM BUS <bus>`: a generator out of service.
    Generator {
        /// I: the generator's bus.
        bus: usize,
        /// ID: its identifier at the bus.
        id: String,
    },
}

fn error(line: usize, message: impl Into<String>) -> PowerflowError {
    text::error(GoFile::Con, line, message)
}

impl Contingencies {
    /// Reads and parses a `case.con` file; see [`Contingencies::parse`].
    ///
    /// Returns `PowerflowError::NoCaseFile` if the file can't be read.
    pub fn from_path(path: impl AsRef<Path>) -> Result<Contingencies, PowerflowError> {
        let path = path.as_ref();
        let bytes = fs::read(path).map_err(|err| PowerflowError::NoCaseFile {
            bad_path: path.to_path_buf(),
            reason: err.to_string(),
        })?;
        Contingencies::from_bytes(&bytes)
    }

    /// Parses the raw bytes of a `case.con` file, decoded as
    /// [`Case::from_bytes`](crate::case::Case::from_bytes) decodes a MATPOWER file; see
    /// [`Contingencies::parse`]. Challenge 1's files are ASCII.
    pub fn from_bytes(bytes: &[u8]) -> Result<Contingencies, PowerflowError> {
        Contingencies::parse(&decode(bytes))
    }

    /// Parses the text of a Challenge 1 `case.con` file: PSS/E's contingency description
    /// format, in the subset the formulation's A.5 allows.
    ///
    /// - **Syntax:** each line is tokens separated by blanks, with no quotes. Lines may end
    ///   with LF or CRLF. Keywords are upper case, as A.5 lists them.
    /// - **Records:** a start line, `CONTINGENCY <label>`, then at most one event line, then
    ///   `END`. Challenge 1's contingencies are one element out of service, or none. After
    ///   the last record, a further `END` ends the file, and lines after it are ignored.
    /// - **Events:** `OPEN BRANCH FROM BUS <I> TO BUS <J> CIRCUIT <CKT>` and
    ///   `REMOVE UNIT <ID> FROM BUS <I>`, with exactly those tokens.
    /// - **Each field:** bus numbers whole numbers from 1, and CKT and ID one or two upper case
    ///   letters or digits. A label is any token, and no two contingencies share one.
    ///
    /// Returns `PowerflowError::GoParse`, naming `case.con` and the line, for anything else,
    /// such as a blank line, another kind of event, a second event in a contingency, or a
    /// file that ends before its final `END`.
    pub fn parse(text: &str) -> Result<Contingencies, PowerflowError> {
        let mut lines = text::lines(text);
        let mut contingencies = Vec::new();
        let mut labels = HashMap::new();
        let mut last = 0;
        let mut next = |what: &str, last: usize| {
            lines.next().ok_or_else(|| {
                error(
                    last.max(1),
                    format!("the file ends where {what} should be, before its final END"),
                )
            })
        };
        loop {
            let (number, line) = next("a CONTINGENCY line or the final END", last)?;
            last = number;
            let tokens: Vec<&str> = line.split_whitespace().collect();
            let label = match tokens.as_slice() {
                ["END"] => return Ok(Contingencies { contingencies }),
                ["CONTINGENCY", label] => *label,
                _ => {
                    return Err(error(
                        number,
                        format!(
                            "expected a contingency's start line, CONTINGENCY <label>, or the \
                             file's final END, not {line:?}"
                        ),
                    ))
                }
            };
            let start = number;
            first_seen(&mut labels, label, number).map_err(|first| {
                error(
                    number,
                    format!("contingency {label} is already on line {first}"),
                )
            })?;

            let (number, line) = next("the contingency's event or END", last)?;
            last = number;
            let tokens: Vec<&str> = line.split_whitespace().collect();
            let event = if tokens == ["END"] {
                None
            } else {
                let event = event(number, &tokens)?;
                let (number, line) = next("the contingency's END", last)?;
                last = number;
                if line.split_whitespace().ne(["END"]) {
                    return Err(error(
                        number,
                        format!(
                            "expected the contingency's END, since Challenge 1's have one event \
                             at most, not {line:?}"
                        ),
                    ));
                }
                Some(event)
            };
            contingencies.push(Contingency {
                source_line: start,
                label: label.to_string(),
                event,
            });
        }
    }

    /// Each contingency's outage, as [`Contingency::to_outage`] gives it, in file order.
    pub fn to_outages(&self, keys: &GoKeys) -> Result<Vec<OpfOutage>, PowerflowError> {
        self.contingencies
            .iter()
            .map(|contingency| contingency.to_outage(keys))
            .collect()
    }
}

/// The event on line `number`, whose tokens are `tokens`.
fn event(number: usize, tokens: &[&str]) -> Result<ContingencyEvent, PowerflowError> {
    let record = Record::from_tokens(GoFile::Con, number, tokens);
    match tokens {
        ["OPEN", "BRANCH", "FROM", "BUS", _, "TO", "BUS", _, "CIRCUIT", _] => {
            Ok(ContingencyEvent::Branch {
                from: record.label(4, "I")?,
                to: record.label(7, "J")?,
                circuit: record.short_id_maybe_quoted(9, "CKT")?,
            })
        }
        ["REMOVE", "UNIT", _, "FROM", "BUS", _] => Ok(ContingencyEvent::Generator {
            bus: record.label(5, "I")?,
            id: record.short_id_maybe_quoted(2, "ID")?,
        }),
        _ => Err(error(
            number,
            format!(
                "expected END or an event Challenge 1 uses, OPEN BRANCH FROM BUS <I> TO BUS <J> \
                 CIRCUIT <CKT> or REMOVE UNIT <ID> FROM BUS <I>, not {:?}",
                tokens.join(" ")
            ),
        )),
    }
}

impl Contingency {
    /// The outage this contingency's event gives, by the formulation's C.12: its branch's or
    /// generator's case row, through `keys`. A contingency with no event gives
    /// `OpfOutage::default()`, an outage of nothing. An element already out of service maps
    /// to its row like any other, and [`OpfOutage`] leaves it out.
    ///
    /// A branch is looked up in the direction the event names it, as `case.raw` writes it.
    ///
    /// Returns `PowerflowError::GoParse`, naming `case.con` and the event's line, for an
    /// element `keys` doesn't have.
    pub fn to_outage(&self, keys: &GoKeys) -> Result<OpfOutage, PowerflowError> {
        // The event is on the line after the start line, as parse reads it
        let line = self.source_line + 1;
        match &self.event {
            None => Ok(OpfOutage::default()),
            Some(ContingencyEvent::Branch { from, to, circuit }) => keys
                .branch_row(*from, *to, circuit)
                .map(OpfOutage::branch)
                .ok_or_else(|| {
                    error(
                        line,
                        format!(
                            "contingency {} opens the branch from bus {from} to bus {to} with \
                             circuit '{circuit}', which case.raw doesn't have in that direction",
                            self.label
                        ),
                    )
                }),
            Some(ContingencyEvent::Generator { bus, id }) => keys
                .generator_row(*bus, id)
                .map(OpfOutage::generator)
                .ok_or_else(|| {
                    error(
                        line,
                        format!(
                            "contingency {} removes generator '{id}' at bus {bus}, which case.raw \
                             doesn't have",
                            self.label
                        ),
                    )
                }),
        }
    }
}
