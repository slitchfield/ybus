//! Reading the input files of ARPA-E's Grid Optimization (GO) Competition Challenge 1, the
//! security-constrained AC optimal power flow challenge (`docs/GoParserChecklist.md`, goal 4).
//!
//! An instance is four ASCII files: `case.raw` (the network, in a PSS/E revision 33 subset),
//! `case.rop` (generator costs), `case.inl` (participation factors) and `case.con`
//! (contingencies). The Challenge 1 problem formulation's Appendix A defines them, and its
//! Appendix C how they're read. Errors name the file and the line, as
//! [`PowerflowError::GoParse`](crate::PowerflowError::GoParse).
//!
//! [`RawCase`] reads `case.raw` faithfully, and [`RawCase::to_case`] converts it into a
//! [`Case`](crate::case::Case), with the [`GoKeys`] that find its rows by the files'
//! identifiers. [`RawCosts`] reads `case.rop`, and [`RawCosts::to_gencost`] resolves it through
//! the keys into each generator's cost. [`RawParticipation`] reads `case.inl`, and
//! [`RawParticipation::to_factors`] resolves it into each generator's participation factor.
//! [`Contingencies`] reads `case.con`, and [`Contingency::to_outage`] maps each contingency onto
//! the [`OpfOutage`](crate::opf::batch::OpfOutage) of its element's case row.

use std::fmt;

mod contingency;
mod convert;
mod inl;
mod raw;
mod rop;
mod text;

pub use contingency::{Contingencies, Contingency, ContingencyEvent};
pub use convert::GoKeys;
pub use inl::{RawParticipation, RawParticipationFactor};
pub use raw::{
    RawBus, RawCase, RawFixedShunt, RawGenerator, RawLine, RawLoad, RawSwitchedShunt,
    RawTransformer,
};
pub use rop::{RawCostTable, RawCosts, RawDispatchTable, RawDispatchUnit};

/// One of the four files of a GO Challenge 1 instance, as errors name it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum GoFile {
    /// `case.raw`: the network, in PSS/E's raw format (revision 33).
    Raw,
    /// `case.rop`: the generator cost curves, in PSS/E's ROP format.
    Rop,
    /// `case.inl`: the participation factors, in PSS/E's INLF format.
    Inl,
    /// `case.con`: the contingencies, in PSS/E's contingency description format.
    Con,
}

impl GoFile {
    /// The file's name in an instance's folders, such as `case.raw`.
    pub fn name(self) -> &'static str {
        match self {
            GoFile::Raw => "case.raw",
            GoFile::Rop => "case.rop",
            GoFile::Inl => "case.inl",
            GoFile::Con => "case.con",
        }
    }
}

impl fmt::Display for GoFile {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}
