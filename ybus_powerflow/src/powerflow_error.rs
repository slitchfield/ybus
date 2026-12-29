//! The error type for reading cases and running power flows.

use std::{fmt, path::PathBuf};

use ybus_ipm::interior_point_error::InteriorPointError;

use crate::case::go::GoFile;

/// Errors returned by `ybus_powerflow` operations.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub enum PowerflowError {
    /// A case file, or a solution file ([`crate::scopf::solution_files`]), couldn't be read.
    NoCaseFile {
        /// The path that was tried.
        bad_path: PathBuf,
        /// The underlying I/O error's message.
        reason: String,
    },
    /// Case file text is malformed, or uses syntax the reader doesn't support.
    Parse {
        /// The 1-based line the problem was found on.
        line: usize,
        /// What is wrong.
        message: String,
    },
    /// The case file lacks a field every case needs (`version`, `baseMVA`, `bus`, `gen` or
    /// `branch`).
    MissingField {
        /// The field's name in the file, without `mpc.`.
        field: &'static str,
    },
    /// The case file isn't in MATPOWER's version 2 format, the only one supported.
    UnsupportedVersion {
        /// The version the file states.
        found: String,
    },
    /// A bus row has a type code other than 1 (PQ), 2 (PV), 3 (reference) or 4 (isolated).
    UnknownBusType {
        /// The 1-based line of the bus row.
        line: usize,
        /// The code found.
        code: f64,
    },
    /// The system MVA base isn't a positive, finite number.
    InvalidBaseMva {
        /// The value found.
        base_mva: f64,
    },
    /// Two buses have the same label.
    DuplicateBus {
        /// The repeated label.
        label: usize,
        /// The 1-based row in the bus table of its first use.
        first_row: usize,
        /// The 1-based row in the bus table of its second use.
        second_row: usize,
    },
    /// A generator or branch refers to a bus label that no bus has.
    UnknownBus {
        /// The table the reference is in (`gen` or `branch`).
        table: &'static str,
        /// The 1-based row in that table.
        row: usize,
        /// The label referred to.
        label: usize,
    },
    /// The case has no buses.
    NoBuses,
    /// An optional table's length doesn't match the table it describes.
    CountMismatch {
        /// The field's name in the file (`bus_name` or `gencost`).
        field: &'static str,
        /// The length or lengths allowed.
        expected: String,
        /// The length found.
        found: usize,
    },
    /// An in-service branch has zero reactance, so its DC susceptance `1 / x` is infinite.
    ZeroReactance {
        /// The 1-based row in the branch table.
        row: usize,
    },
    /// An in-service branch has zero impedance (`r = x = 0`), so its AC series admittance
    /// `1 / (r + jx)` is infinite.
    ZeroImpedance {
        /// The 1-based row in the branch table.
        row: usize,
    },
    /// No bus can be the DC reference: there's no REF bus, and no PV bus with an in-service
    /// generator to take its place.
    NoReferenceBus,
    /// A connected bus can't reach any reference bus through in-service branches, so its
    /// island has no fixed angle and the DC solve is singular.
    IslandWithoutReference {
        /// The label of the first such bus, in case order.
        bus_label: usize,
    },
    /// The power flow's linear system is singular although every bus reaches a reference bus.
    /// In a DC power flow that takes branch reactances that cancel out (for example a series
    /// capacitor in parallel with an equal and opposite line); in an AC one, a singular Newton
    /// Jacobian.
    SingularNetwork {
        /// The label of the bus whose voltage couldn't be determined: whose angle or (AC)
        /// magnitude has no pivot, or (DC) whose angle came out non-finite or over 10⁵
        /// radians.
        bus_label: usize,
    },
    /// A model was asked to solve (or, for AC, re-stamp) a case whose tables' lengths differ
    /// from those of the case it was built from.
    CaseMismatch {
        /// The model's case's table lengths: buses, generators, branches.
        expected: (usize, usize, usize),
        /// The given case's table lengths.
        found: (usize, usize, usize),
    },
    /// A model was asked to solve (or, for AC, re-stamp) a case whose topology differs from the
    /// case it was built from: a bus's label or type, a generator's bus or status, or a
    /// branch's ends or status. A changed network needs a new model.
    TopologyMismatch {
        /// The table the first difference is in (`bus`, `gen` or `branch`).
        table: &'static str,
        /// The 1-based row in that table.
        row: usize,
        /// The field that differs (`bus_label`, `bus_type`, `status`, `from_label` or
        /// `to_label`).
        field: &'static str,
    },
    /// A model was asked to solve with options that change its structure from the options it
    /// was built for, such as the AC OPF's
    /// [`SwitchedShunts`](crate::opf::SwitchedShunts) or the number of blocks of its
    /// [`SoftLimits`](crate::opf::SoftLimits). Build a model with the options instead.
    OptionsMismatch {
        /// The option that differs (`switched_shunts` or `soft_limits`).
        option: &'static str,
    },
    /// A solution file couldn't be written ([`crate::scopf::solution_files`]): the file
    /// couldn't be created or written, or a value isn't finite, which the files can't hold.
    WriteFailed {
        /// What failed.
        reason: String,
    },
    /// A SCOPF solution doesn't fit the GO instance it's for: one of its tables has a
    /// different length from the instance's ([`ScopfSolution::check`]).
    ///
    /// [`ScopfSolution::check`]: crate::scopf::ScopfSolution::check
    SolutionMismatch {
        /// The table, such as `base case vm_pu`, `contingency 3's pg_mw` or `contingencies`
        what: String,
        /// The instance's length: its buses, generators or contingencies
        expected: usize,
        /// The solution's
        found: usize,
    },
    /// Enforcing reactive power limits found every remaining generator at a REF or PV bus past
    /// its limit, all the same way, so no bus is left to hold a voltage (MATPOWER's "INFEASIBLE
    /// PROBLEM").
    ReactiveLimitsInfeasible {
        /// How many generators were violating.
        generators: usize,
    },
    /// Reactive power limits can't be enforced because an in-service generator's lower limit is
    /// above its upper one: holding it at either would violate the other, and MATPOWER's loop
    /// would never end.
    InvertedReactiveLimits {
        /// The 1-based row in the generator table.
        row: usize,
    },
    /// A distributed slack holding generators at their real power limits found every weighted
    /// generator held, so nothing is left to take up the slack.
    RealPowerLimitsInfeasible {
        /// How many weighted generators are held.
        generators: usize,
    },
    /// A power flow switching generators at their limits (held, and let go again) didn't settle:
    /// it was still switching after this many rounds.
    SwitchingDidNotSettle {
        /// The rounds solved.
        rounds: usize,
    },
    /// Enforcing reactive power limits would make a reference bus PQ in a system with several
    /// reference buses, which MATPOWER doesn't support either.
    ReferenceAtReactiveLimit {
        /// The reference bus whose generator reached its limit.
        bus_label: usize,
    },
    /// A row index given to a study is past the end of its table.
    RowOutOfRange {
        /// The table: `"bus"`, `"branch"` or `"generator"`.
        table: &'static str,
        /// The 0-based row given.
        row: usize,
        /// The table's number of rows.
        len: usize,
    },
    /// A study asked for the outage of a branch that's already out of service.
    BranchOutOfService {
        /// The 0-based case branch row.
        row: usize,
    },
    /// A slack can't be used. A PTDF slack: a slack bus that isn't connected, or weights of
    /// the wrong length, summing to zero, or on a bus that isn't connected. An AC power flow's
    /// [`DistributedSlack`](crate::ac::DistributedSlack): weights of the wrong length,
    /// negative or not finite, none positive on a generator in service, a network of more
    /// than one island, or options it doesn't support.
    InvalidSlack {
        /// What is wrong with it.
        reason: &'static str,
    },
    /// A soft limit's [`Penalty`](crate::opf::ac::Penalty) can't be used: no blocks, a size
    /// that isn't positive, an unbounded block before the last, a price that's negative or
    /// not finite, or prices that fall from one block to the next.
    InvalidPenalty {
        /// What is wrong with it.
        reason: &'static str,
    },
    /// A [`LinearConstraint`](crate::opf::LinearConstraint) of an OPF's can't be used: no
    /// terms, a coefficient that isn't finite, bounds no value meets, or a term on a variable
    /// the OPF doesn't choose (an isolated bus's voltage, the output of a generator that's out
    /// of service or at an isolated bus, or in the DC OPF, a voltage magnitude or a reactive
    /// output).
    InvalidConstraint {
        /// The constraint's index in the options' `constraints`
        /// ([`AcOpfOptions`](crate::opf::ac::AcOpfOptions::constraints),
        /// [`DcOpfOptions`](crate::opf::dc::DcOpfOptions::constraints)).
        constraint: usize,
        /// What is wrong with it.
        reason: &'static str,
    },
    /// A voltage margin ([`VoltageTargets::new`](crate::scopf::voltage::VoltageTargets::new))
    /// that's negative or not finite.
    InvalidMargin {
        /// The margin (p.u.).
        margin_pu: f64,
    },
    /// A DC contingency cut ([`DcCheck::cut`](crate::scopf::dc::DcCheck::cut)) that can't be
    /// written: for a contingency whose flows aren't checked, for its own outaged branch, or for
    /// a branch out of service.
    InvalidCut {
        /// The contingency's index in the instance's outages.
        contingency: usize,
        /// The case branch row.
        branch: usize,
        /// Why it can't be written.
        reason: &'static str,
    },
    /// A setting that can't be used, such as no rounds for
    /// [`dc_scopf`](crate::scopf::dc::dc_scopf).
    InvalidOption {
        /// The setting's field.
        option: &'static str,
        /// What is wrong with it.
        reason: &'static str,
    },
    /// The AC power flow didn't meet its tolerance within its iteration limit.
    NoConvergence {
        /// How many Newton iterations were taken.
        iterations: usize,
        /// The largest real or reactive power mismatch after the last one (p.u.).
        mismatch_pu: f64,
    },
    /// A generator cost the optimal power flow can't use: a polynomial above quadratic, or a
    /// piecewise linear cost with fewer than two points or two points at the same output.
    UnsupportedCost {
        /// The 0-based `gencost` row (rows past the generators' count are reactive costs).
        row: usize,
        /// What is wrong with it.
        reason: &'static str,
    },
    /// A generator the AC optimal power flow can't use: one with a PQ capability curve, or a
    /// dispatchable load whose reactive limits or output MATPOWER's `makeAvl` rejects.
    UnsupportedGenerator {
        /// The 0-based case generator row.
        row: usize,
        /// What is wrong with it.
        reason: &'static str,
    },
    /// The optimal power flow's solver refused to start, as for an option out of its range
    /// (MIPS's `xi` outside `[0.5, 1)`, for example).
    Solver {
        /// The solver's error.
        error: InteriorPointError,
    },
    /// A GO Competition Challenge 1 input file is malformed, or uses syntax the reader doesn't
    /// support ([`case::go`](crate::case::go)). Unlike [`PowerflowError::Parse`], it names the
    /// file, since an instance is read from four.
    GoParse {
        /// Which of the instance's files.
        file: GoFile,
        /// The 1-based line the problem was found on.
        line: usize,
        /// What is wrong.
        message: String,
    },
    /// The GPU path (feature `cuda`) failed: the CUDA driver or cuSPARSE reported an error,
    /// or the kernels didn't compile.
    #[cfg(feature = "cuda")]
    Gpu {
        /// The GPU's error, as `ybus_cuda` describes it.
        reason: String,
    },
}

impl fmt::Display for PowerflowError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            PowerflowError::NoCaseFile { bad_path, reason } => {
                write!(f, "can't read case file {}: {reason}", bad_path.display())
            }
            PowerflowError::Parse { line, message } => write!(f, "line {line}: {message}"),
            PowerflowError::MissingField { field } => {
                write!(f, "case file has no mpc.{field}")
            }
            PowerflowError::UnsupportedVersion { found } => write!(
                f,
                "case file is version {found:?}; only MATPOWER case format version 2 is supported"
            ),
            PowerflowError::UnknownBusType { line, code } => write!(
                f,
                "line {line}: bus type {code} is not 1 (PQ), 2 (PV), 3 (reference) or 4 (isolated)"
            ),
            PowerflowError::InvalidBaseMva { base_mva } => {
                write!(f, "baseMVA must be positive and finite, not {base_mva}")
            }
            PowerflowError::DuplicateBus {
                label,
                first_row,
                second_row,
            } => write!(
                f,
                "bus {label} appears twice in the bus table, at rows {first_row} and {second_row}"
            ),
            PowerflowError::UnknownBus { table, row, label } => {
                write!(
                    f,
                    "{table} row {row} refers to bus {label}, which doesn't exist"
                )
            }
            PowerflowError::NoBuses => write!(f, "case has no buses"),
            PowerflowError::CountMismatch {
                field,
                expected,
                found,
            } => write!(f, "{field} has {found} entries, but should have {expected}"),
            PowerflowError::ZeroReactance { row } => {
                write!(f, "branch row {row} is in service with zero reactance")
            }
            PowerflowError::ZeroImpedance { row } => {
                write!(f, "branch row {row} is in service with zero impedance")
            }
            PowerflowError::NoReferenceBus => write!(
                f,
                "no reference bus: no REF bus, and no PV bus with an in-service generator"
            ),
            PowerflowError::IslandWithoutReference { bus_label } => write!(
                f,
                "bus {bus_label} is in an island with no reference bus, so its angle is undefined"
            ),
            PowerflowError::SingularNetwork { bus_label } => write!(
                f,
                "the power flow system is singular: the voltage at bus {bus_label} can't be \
                 determined"
            ),
            PowerflowError::CaseMismatch { expected, found } => write!(
                f,
                "the model was built for a case with (buses, generators, branches) = \
                 {expected:?}, not {found:?}"
            ),
            PowerflowError::TopologyMismatch { table, row, field } => write!(
                f,
                "the model was built for a case whose {table} row {row} has a different \
                 {field}; a changed network needs a new model"
            ),
            PowerflowError::OptionsMismatch { option } => write!(
                f,
                "the model was built for a different {option} option; build a model with these \
                 options"
            ),
            PowerflowError::WriteFailed { reason } => {
                write!(f, "the solution couldn't be written: {reason}")
            }
            PowerflowError::SolutionMismatch {
                what,
                expected,
                found,
            } => write!(
                f,
                "the solution's {what} has {found} entries, but the instance has {expected}"
            ),
            PowerflowError::ReactiveLimitsInfeasible { generators } => write!(
                f,
                "all {generators} remaining generators at REF and PV buses exceed their reactive \
                 power limits"
            ),
            PowerflowError::InvertedReactiveLimits { row } => write!(
                f,
                "generator row {row} has its lower reactive power limit above its upper one"
            ),
            PowerflowError::RealPowerLimitsInfeasible { generators } => write!(
                f,
                "all {generators} weighted generators are held at their real power limits, so \
                 nothing is left to take up the slack"
            ),
            PowerflowError::SwitchingDidNotSettle { rounds } => write!(
                f,
                "the generators at their limits were still switching after {rounds} rounds"
            ),
            PowerflowError::ReferenceAtReactiveLimit { bus_label } => write!(
                f,
                "reference bus {bus_label} reached a reactive power limit in a system with several \
                 reference buses"
            ),
            PowerflowError::RowOutOfRange { table, row, len } => {
                write!(
                    f,
                    "{table} row {row} is past the end of the {len}-row table"
                )
            }
            PowerflowError::BranchOutOfService { row } => {
                write!(
                    f,
                    "branch row {row} is out of service, so it can't be taken out"
                )
            }
            PowerflowError::InvalidSlack { reason } => write!(f, "invalid PTDF slack: {reason}"),
            PowerflowError::InvalidPenalty { reason } => {
                write!(f, "invalid soft limit penalty: {reason}")
            }
            PowerflowError::InvalidConstraint { constraint, reason } => {
                write!(f, "invalid OPF constraint {constraint}: {reason}")
            }
            PowerflowError::InvalidMargin { margin_pu } => {
                write!(
                    f,
                    "invalid voltage margin {margin_pu}: it must be finite and not negative"
                )
            }
            PowerflowError::InvalidCut {
                contingency,
                branch,
                reason,
            } => write!(
                f,
                "no cut for contingency {contingency} on branch row {branch}: {reason}"
            ),
            PowerflowError::InvalidOption { option, reason } => {
                write!(f, "invalid setting {option}: {reason}")
            }
            PowerflowError::NoConvergence {
                iterations,
                mismatch_pu,
            } => write!(
                f,
                "the AC power flow didn't converge in {iterations} iterations (largest mismatch \
                 {mismatch_pu:e} p.u.)"
            ),
            PowerflowError::UnsupportedCost { row, reason } => {
                write!(f, "gencost row {row} can't be used: {reason}")
            }
            PowerflowError::UnsupportedGenerator { row, reason } => {
                write!(f, "generator row {row} can't be used: {reason}")
            }
            PowerflowError::Solver { error } => write!(f, "the OPF solver refused: {error}"),
            PowerflowError::GoParse {
                file,
                line,
                message,
            } => write!(f, "{file} line {line}: {message}"),
            #[cfg(feature = "cuda")]
            PowerflowError::Gpu { reason } => write!(f, "the GPU path failed: {reason}"),
        }
    }
}

impl std::error::Error for PowerflowError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            PowerflowError::Solver { error } => Some(error),
            _ => None,
        }
    }
}
