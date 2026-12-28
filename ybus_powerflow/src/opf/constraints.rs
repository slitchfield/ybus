//! Linear constraints of the caller's ([`LinearConstraint`]), as MATPOWER's `mpc.A`, `mpc.l` and
//! `mpc.u`, for either OPF: checked against the case's network and scaled for the problem.

use std::f64::consts::PI;

use crate::case::Case;
use crate::opf::ac::Penalty;
use crate::opf::LinearRows;
use crate::powerflow_error::PowerflowError;
use crate::topology::Network;

/// A variable of an OPF that a [`LinearConstraint`]'s term names, by its row of the case's
/// table, in the case's units. The DC OPF has only the angles and the real power outputs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum OpfVariable {
    /// A bus's voltage angle (degrees), by its row of `Case::bus`
    Va(usize),
    /// A bus's voltage magnitude (p.u.), by its row of `Case::bus`: the AC OPF's
    Vm(usize),
    /// A generator's real power output (MW), by its row of `Case::generator`
    Pg(usize),
    /// A generator's reactive power output (MVAr), by its row of `Case::generator`: the AC
    /// OPF's
    Qg(usize),
}

/// A linear constraint of the caller's on an OPF's voltages and outputs,
/// `lower ≤ Σ coefficient·variable ≤ upper`, in the case's units (degrees, p.u., MW and MVAr),
/// as a row of MATPOWER's `mpc.A` with its `mpc.l` and `mpc.u`. Equal bounds make an equality,
/// and an infinite one leaves its side open. Terms on the same variable add.
///
/// A soft one ([`LinearConstraint::soft`]) may be violated at a price: its [`Penalty`]'s
/// blocks, in the row's units and $/hr per unit, priced above its upper bound and below its
/// lower. The model scales a row by `1/baseMVA`, as it scales a power, so a row in MW is solved
/// as one in p.u.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct LinearConstraint {
    /// Each term's variable and coefficient
    pub terms: Vec<(OpfVariable, f64)>,
    /// The lower bound, or `f64::NEG_INFINITY`
    pub lower: f64,
    /// The upper bound, or `f64::INFINITY`
    pub upper: f64,
    /// Its price per unit of violation either way, or `None` for a hard constraint
    pub penalty: Option<Penalty>,
}

impl LinearConstraint {
    /// The hard constraint `lower ≤ Σ coefficient·variable ≤ upper` over `terms`
    pub fn new(
        terms: impl IntoIterator<Item = (OpfVariable, f64)>,
        lower: f64,
        upper: f64,
    ) -> Self {
        LinearConstraint {
            terms: terms.into_iter().collect(),
            lower,
            upper,
            penalty: None,
        }
    }

    /// This constraint made soft, violated at `penalty`'s prices
    pub fn soft(mut self, penalty: Penalty) -> Self {
        self.penalty = Some(penalty);
        self
    }

    /// Its value, `Σ coefficient·variable`, with each variable's value from `value`, in the
    /// case's units
    pub(crate) fn value(&self, value: impl Fn(OpfVariable) -> f64) -> f64 {
        (self.terms.iter())
            .map(|&(variable, coefficient)| coefficient * value(variable))
            .sum()
    }
}

/// The first column of each kind of variable in an OPF's problem, `None` for the ones the DC
/// OPF doesn't have
#[derive(Clone, Copy)]
pub(crate) struct Columns {
    pub(crate) va: usize,
    pub(crate) vm: Option<usize>,
    pub(crate) pg: usize,
    pub(crate) qg: Option<usize>,
}

/// One of the caller's constraints as the problem takes it: its entries (column, coefficient
/// per rad or p.u.), its bounds and its blocks as `(price, size)`, all scaled by `1/baseMVA`
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct UserRow {
    entries: Vec<(usize, f64)>,
    lower: f64,
    upper: f64,
    blocks: Vec<(f64, f64)>,
}

impl UserRow {
    /// Its slacks' `(price, size)`, in column order: the blocks above its upper bound, then
    /// those below its lower
    pub(crate) fn slacks(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.blocks.iter().chain(&self.blocks).copied()
    }

    /// Appends the row to `rows`, its first slack at column `first`: `−1` for a slack above the
    /// upper bound, `+1` below the lower
    pub(crate) fn push(&self, rows: &mut LinearRows, first: usize) {
        let k = self.blocks.len();
        let slacks = (0..2 * k).map(|j| (first + j, if j < k { -1.0 } else { 1.0 }));
        rows.push(
            self.entries.iter().copied().chain(slacks),
            self.lower,
            self.upper,
        );
    }
}

/// Each constraint's number of blocks, 0 for a hard one, which fix a model's structure
pub(crate) fn constraint_shape(constraints: &[LinearConstraint]) -> Vec<usize> {
    (constraints.iter())
        .map(|constraint| (constraint.penalty.as_ref()).map_or(0, |penalty| penalty.blocks().len()))
        .collect()
}

/// `constraints` checked against `case`'s network and scaled for the problem, whose variables
/// start at `columns`.
///
/// Returns `PowerflowError::RowOutOfRange` for a term past its table's end, and
/// `InvalidConstraint` as that error describes.
pub(crate) fn user_rows(
    case: &Case,
    network: &Network,
    constraints: &[LinearConstraint],
    columns: Columns,
) -> Result<Vec<UserRow>, PowerflowError> {
    let base = case.base_mva;
    // Each case row's position among the internal ones, `None` for one the OPF leaves out
    let index = |internal: &[usize], len: usize| {
        let mut index = vec![None; len];
        for (i, &row) in internal.iter().enumerate() {
            index[row] = Some(i);
        }
        index
    };
    let bus_index = index(&network.bus_rows, case.bus.len());
    let gen_index = index(&network.gen_rows, case.generator.len());
    let position = |table: &'static str, index: &[Option<usize>], row: usize| {
        (index.get(row).copied()).ok_or(PowerflowError::RowOutOfRange {
            table,
            row,
            len: index.len(),
        })
    };
    (constraints.iter().enumerate())
        .map(|(n, constraint)| {
            let invalid = |reason| PowerflowError::InvalidConstraint {
                constraint: n,
                reason,
            };
            let (lower, upper) = (constraint.lower, constraint.upper);
            if lower.is_nan() || upper.is_nan() {
                return Err(invalid("a bound is NaN"));
            }
            if lower > upper || lower == f64::INFINITY || upper == f64::NEG_INFINITY {
                return Err(invalid("no value meets its bounds"));
            }
            if constraint.terms.is_empty() {
                return Err(invalid("it has no terms"));
            }
            let bus = |row| {
                position("bus", &bus_index, row)?
                    .ok_or_else(|| invalid("a term on an isolated bus's voltage"))
            };
            let generator = |row| {
                position("generator", &gen_index, row)?.ok_or_else(|| {
                    invalid(
                        "a term on a generator the OPF leaves out, out of service or at an \
                         isolated bus",
                    )
                })
            };
            let ac_only =
                || invalid("a term on a voltage magnitude or a reactive output, in a DC OPF");
            let mut entries = Vec::with_capacity(constraint.terms.len());
            for &(variable, coefficient) in &constraint.terms {
                if !coefficient.is_finite() {
                    return Err(invalid("a coefficient isn't finite"));
                }
                entries.push(match variable {
                    OpfVariable::Va(row) => {
                        (columns.va + bus(row)?, coefficient * 180.0 / PI / base)
                    }
                    OpfVariable::Vm(row) => (
                        columns.vm.ok_or_else(ac_only)? + bus(row)?,
                        coefficient / base,
                    ),
                    OpfVariable::Pg(row) => (columns.pg + generator(row)?, coefficient),
                    OpfVariable::Qg(row) => (
                        columns.qg.ok_or_else(ac_only)? + generator(row)?,
                        coefficient,
                    ),
                });
            }
            let blocks = constraint
                .penalty
                .as_ref()
                .map_or_else(Vec::new, |penalty| {
                    (penalty.blocks().iter())
                        .map(|b| (b.price * base, b.size / base))
                        .collect()
                });
            Ok(UserRow {
                entries,
                lower: lower / base,
                upper: upper / base,
                blocks,
            })
        })
        .collect()
}
