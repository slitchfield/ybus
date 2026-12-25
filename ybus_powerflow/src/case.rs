//! The power system case model, read from MATPOWER case files.
//!
//! A [`Case`] holds the data exactly as the case file gives it: powers in MW and MVAr, angles in
//! degrees, impedances in per unit on the system base, and buses identified by their *labels*
//! (the bus numbers in the file), not by position. Solver-ready views (consecutive indices,
//! per-unit powers, radians) are derived from it when needed, as MATPOWER's `ext2int` does,
//! so the case itself stays a faithful copy of the file.
//!
//! Two things go beyond MATPOWER's format, for PSS/E-based data such as the GO Competition's,
//! which MATPOWER can only fold into the bus shunts:
//! - **A branch's magnetizing admittance** ([`Branch::g_mag`] and [`Branch::b_mag`]), 0 for a
//!   case read from a MATPOWER file.
//! - **Switched shunts** ([`Case::switched_shunt`]), whose susceptance an optimal power flow can
//!   choose within a range. None for a case read from a MATPOWER file.
//!
//! See `caseformat.m` in MATPOWER for the format's definition, and [`Case::parse`] for what
//! the reader supports.

use std::borrow::Cow;
use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::str::FromStr;

use crate::powerflow_error::PowerflowError;

pub mod go;
mod matpower;

/// A power system case: buses, generators, branches and optional cost data.
///
/// It's `#[non_exhaustive]`, so fields can be added without breaking code that uses it: read
/// one from a file, or start from [`Case::new`] and push its rows.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Case {
    /// The system MVA base that per-unit values are relative to.
    pub base_mva: f64,
    /// One entry per bus, in file order.
    pub bus: Vec<Bus>,
    /// One entry per generator, in file order.
    pub generator: Vec<Gen>,
    /// One entry per branch (line or transformer), in file order.
    pub branch: Vec<Branch>,
    /// Generator costs, if the file has them: one per generator for real power, optionally
    /// followed by one per generator for reactive power.
    pub gencost: Option<Vec<GenCost>>,
    /// Bus names, if the file has them, parallel to `bus`.
    pub busnames: Option<Vec<String>>,
    /// One entry per switched shunt, in file order: none for a case read from a MATPOWER file.
    pub switched_shunt: Vec<SwitchedShunt>,
}

/// A switched shunt: a shunt susceptance at a bus that can be set within a range, as PSS/E's
/// switched shunts are. Not part of MATPOWER's format.
///
/// The power flows hold it at [`bs_mvar`](SwitchedShunt::bs_mvar), adding it to its bus's
/// [`Bus::bs_mvar`], which holds the bus's fixed shunts only.
#[derive(Clone, Debug, PartialEq)]
pub struct SwitchedShunt {
    /// The label of the bus it's at.
    pub bus_label: usize,
    /// Whether it's in service.
    pub status: bool,
    /// The susceptance it's set to, as the MVAr it injects at 1.0 p.u. voltage: PSS/E's BINIT.
    /// It can lie outside the range.
    pub bs_mvar: f64,
    /// The lowest susceptance it can be set to (MVAr at 1.0 p.u. voltage).
    pub bmin_mvar: f64,
    /// The highest susceptance it can be set to (MVAr at 1.0 p.u. voltage).
    pub bmax_mvar: f64,
}

/// A bus (node) of the network.
#[derive(Clone, Debug, PartialEq)]
pub struct Bus {
    /// The bus number from the file: a label other rows refer to, not a position.
    pub bus_label: usize,
    pub bus_type: BusType,
    /// Real power demand (MW).
    pub pd_mw: f64,
    /// Reactive power demand (MVAr).
    pub qd_mvar: f64,
    /// Shunt conductance, as the MW it draws at 1.0 p.u. voltage.
    pub gs_mw: f64,
    /// Shunt susceptance, as the MVAr it injects at 1.0 p.u. voltage. Switched shunts are
    /// apart, in [`Case::switched_shunt`].
    pub bs_mvar: f64,
    pub area: usize,
    /// Voltage magnitude (p.u.).
    pub vm_pu: f64,
    /// Voltage angle (degrees).
    pub va_deg: f64,
    /// Base voltage (kV).
    pub base_kv: f64,
    /// Loss zone.
    pub zone: usize,
    /// Maximum voltage magnitude (p.u.).
    pub vmax_pu: f64,
    /// Minimum voltage magnitude (p.u.).
    pub vmin_pu: f64,
}

/// A bus's role in the power flow, from MATPOWER's codes 1 to 4.
#[derive(Clone, Debug, PartialEq, Eq, Copy)]
pub enum BusType {
    /// Code 1: real and reactive power are specified.
    PQ,
    /// Code 2: real power and voltage magnitude are specified.
    PV,
    /// Code 3: the reference (slack) bus, whose angle is the reference.
    Ref,
    /// Code 4: not connected to the network.
    Isolated,
}

impl BusType {
    /// The bus type for a MATPOWER code, or `None` if the code isn't 1 to 4.
    pub fn from_code(code: f64) -> Option<BusType> {
        match code {
            1.0 => Some(BusType::PQ),
            2.0 => Some(BusType::PV),
            3.0 => Some(BusType::Ref),
            4.0 => Some(BusType::Isolated),
            _ => None,
        }
    }
}

/// A generator, with the 21 columns of the version 2 format.
#[derive(Clone, Debug, PartialEq)]
pub struct Gen {
    /// The label of the bus it's connected to.
    pub bus_label: usize,
    /// Real power output (MW).
    pub pg_mw: f64,
    /// Reactive power output (MVAr).
    pub qg_mvar: f64,
    /// Maximum reactive power output (MVAr).
    pub qmax_mvar: f64,
    /// Minimum reactive power output (MVAr).
    pub qmin_mvar: f64,
    /// Voltage magnitude setpoint (p.u.).
    pub vg_pu: f64,
    /// The machine's MVA base.
    pub mbase_mva: f64,
    /// Whether it's in service. The file's status counts as in service when it's above 0.
    pub status: bool,
    /// Maximum real power output (MW).
    pub pmax_mw: f64,
    /// Minimum real power output (MW).
    pub pmin_mw: f64,
    /// Lower real power output of the PQ capability curve (MW).
    pub pc1_mw: f64,
    /// Upper real power output of the PQ capability curve (MW).
    pub pc2_mw: f64,
    /// Minimum reactive power output at `pc1_mw` (MVAr).
    pub qc1min_mvar: f64,
    /// Maximum reactive power output at `pc1_mw` (MVAr).
    pub qc1max_mvar: f64,
    /// Minimum reactive power output at `pc2_mw` (MVAr).
    pub qc2min_mvar: f64,
    /// Maximum reactive power output at `pc2_mw` (MVAr).
    pub qc2max_mvar: f64,
    /// Ramp rate for load following/AGC (MW/min).
    pub ramp_agc_mw_per_min: f64,
    /// Ramp rate for 10 minute reserves (MW).
    pub ramp_10_mw: f64,
    /// Ramp rate for 30 minute reserves (MW).
    pub ramp_30_mw: f64,
    /// Ramp rate for reactive power, 2 second timescale (MVAr/min).
    pub ramp_q_mvar_per_min: f64,
    /// Area participation factor.
    pub apf: f64,
}

/// A branch: a transmission line, or a transformer when `tap_ratio` or `shift_deg` is set.
#[derive(Clone, Debug, PartialEq)]
pub struct Branch {
    /// The label of the "from" bus, where a transformer's tap is.
    pub from_label: usize,
    /// The label of the "to" bus.
    pub to_label: usize,
    /// Resistance (p.u.).
    pub r: f64,
    /// Reactance (p.u.).
    pub x: f64,
    /// Total line charging susceptance (p.u.).
    pub b: f64,
    /// Long-term rating (MVA); 0 means unlimited. How it limits the flow is `rating_kind`'s.
    pub rate_a_mva: f64,
    /// Short-term rating (MVA); 0 means unlimited.
    pub rate_b_mva: f64,
    /// Emergency rating (MVA); 0 means unlimited.
    pub rate_c_mva: f64,
    /// What the ratings limit: the apparent power at each end ([`RatingKind::ApparentPower`],
    /// the default, as MATPOWER reads them), or the current ([`RatingKind::Current`], as the GO
    /// Competition's Challenge 1 rates lines). The AC OPF reads it; the power flows and the DC
    /// OPF, which has no voltage magnitudes, don't. A MATPOWER file can't hold it, so a case
    /// read from one rates every branch by apparent power.
    pub rating_kind: RatingKind,
    /// Transformer off-nominal turns ratio as in the file, where 0 means a line (equivalent to
    /// 1). See [`Branch::effective_tap`].
    pub tap_ratio: f64,
    /// Transformer phase shift angle (degrees); positive is a delay.
    pub shift_deg: f64,
    /// Whether it's in service. The file's status counts as in service when it isn't 0.
    pub status: bool,
    /// Minimum angle difference, angle(Vf) − angle(Vt) (degrees).
    pub angmin_deg: f64,
    /// Maximum angle difference, angle(Vf) − angle(Vt) (degrees).
    pub angmax_deg: f64,
    /// Transformer magnetizing conductance (p.u.), to ground at the from bus and not divided by
    /// the tap ratio. Not part of MATPOWER's format, so 0 for a case read from a MATPOWER file;
    /// PSS/E's MAG1, as read from GO Competition Challenge 1 instances. It's part of the branch,
    /// so it leaves the network with it when the branch is out of service. The DC models
    /// ignore it, as they ignore line charging.
    pub g_mag: f64,
    /// Transformer magnetizing susceptance (p.u.), to ground at the from bus and not divided by
    /// the tap ratio: PSS/E's MAG2. See [`Branch::g_mag`].
    pub b_mag: f64,
}

/// What a branch's ratings limit ([`Branch::rating_kind`]). A rating `R` is in MVA either way.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum RatingKind {
    /// The apparent power at each end, `|S| ≤ R`: MATPOWER's flow limit (its default
    /// `opf.flow_lim = 'S'`), and the GO Competition's for transformers. The default.
    #[default]
    ApparentPower,
    /// The current at each end, `|I| ≤ R` in per unit, which is `|S| ≤ R·Vm` at that end's
    /// voltage magnitude `Vm` (p.u.): a rating in MVA at 1 p.u. voltage. MATPOWER's
    /// `opf.flow_lim = 'I'` limits every branch so, and the GO Competition's Challenge 1 limits
    /// lines so (its equations 52 and 54, `√(p² + q²) ≤ R·v`).
    Current,
}

impl Branch {
    /// The turns ratio to compute with: `tap_ratio`, except that the file's 0 (a line) is 1.
    pub fn effective_tap(&self) -> f64 {
        if self.tap_ratio == 0.0 {
            1.0
        } else {
            self.tap_ratio
        }
    }
}

/// A generator cost function, in $/hr of output in MW (or MVAr for reactive power costs).
#[derive(Clone, Debug, PartialEq)]
pub enum GenCost {
    /// Model 2: `cost(p) = coeffs[0]·p^n + … + coeffs[n]`, highest order first.
    Polynomial {
        /// Startup cost (US dollars).
        startup: f64,
        /// Shutdown cost (US dollars).
        shutdown: f64,
        coeffs: Vec<f64>,
    },
    /// Model 1: a piecewise linear function through `(p, cost)` points, in increasing `p`.
    PiecewiseLinear {
        /// Startup cost (US dollars).
        startup: f64,
        /// Shutdown cost (US dollars).
        shutdown: f64,
        points: Vec<(f64, f64)>,
    },
}

impl Case {
    /// An empty case on a system MVA base: no buses, generators or branches, and no costs or
    /// bus names. Push the rows, then call [`Case::validate`], which refuses a case with no
    /// buses.
    ///
    /// ```
    /// use ybus_powerflow::case::{Bus, BusType, Case};
    ///
    /// let mut case = Case::new(100.0);
    /// case.bus.push(Bus {
    ///     bus_label: 1,
    ///     bus_type: BusType::Ref,
    ///     pd_mw: 0.0,
    ///     qd_mvar: 0.0,
    ///     gs_mw: 0.0,
    ///     bs_mvar: 0.0,
    ///     area: 1,
    ///     vm_pu: 1.0,
    ///     va_deg: 0.0,
    ///     base_kv: 230.0,
    ///     zone: 1,
    ///     vmax_pu: 1.1,
    ///     vmin_pu: 0.9,
    /// });
    /// assert!(case.validate().is_ok());
    /// ```
    pub fn new(base_mva: f64) -> Case {
        Case {
            base_mva,
            bus: Vec::new(),
            generator: Vec::new(),
            branch: Vec::new(),
            gencost: None,
            busnames: None,
            switched_shunt: Vec::new(),
        }
    }

    /// Reads and parses a MATPOWER case file; see [`Case::from_bytes`] for how its encoding is
    /// handled and [`Case::parse`] for what's supported.
    ///
    /// Returns `PowerflowError::NoCaseFile` if the file can't be read.
    pub fn from_path(path: impl AsRef<Path>) -> Result<Case, PowerflowError> {
        let path = path.as_ref();
        let bytes = fs::read(path).map_err(|err| PowerflowError::NoCaseFile {
            bad_path: path.to_path_buf(),
            reason: err.to_string(),
        })?;
        Case::from_bytes(&bytes)
    }

    /// Parses the raw bytes of a MATPOWER case file; see [`Case::parse`].
    ///
    /// The bytes are decoded as UTF-8, ignoring a leading byte order mark. Bytes that aren't
    /// valid UTF-8 are decoded as Latin-1 (ISO 8859-1) instead, where every byte is a character:
    /// MATLAB has long saved files in the system's native encoding, often Windows-1252 or
    /// Latin-1, and the syntax itself is ASCII either way. Only text in comments and bus names
    /// can be affected, and a Windows-1252 byte outside Latin-1 becomes the corresponding
    /// control character rather than an error.
    pub fn from_bytes(bytes: &[u8]) -> Result<Case, PowerflowError> {
        Case::parse(&decode(bytes))
    }

    /// Parses the text of a MATPOWER case file (version 2 format) and validates it.
    ///
    /// The fields the model reads must be assigned literals: matrices of plain numbers, cell
    /// arrays of strings, strings and numbers. Assignments to any other field are skipped,
    /// whatever they hold, and MATLAB and Octave comments, double-quoted strings, several
    /// statements on a line and a struct named by the `function` line are all accepted. Some
    /// MATPOWER cases compute or rescale their data with code after the literals; those are
    /// rejected rather than read with the wrong values.
    ///
    /// Returns `PowerflowError::Parse` (with a line number) for malformed or unsupported
    /// text, `MissingField` or `UnsupportedVersion` for a file that isn't a version 2 case,
    /// and the errors of [`Case::validate`].
    pub fn parse(text: &str) -> Result<Case, PowerflowError> {
        let case = matpower::parse(text)?;
        case.validate()?;
        Ok(case)
    }

    /// Checks that the case is internally consistent: at least one bus, a positive, finite
    /// `base_mva`, unique bus labels, generators, branches and switched shunts that refer to
    /// existing buses, and bus names and generator costs that match the bus and generator
    /// counts.
    ///
    /// [`Case::parse`] runs this; call it again after editing a case.
    pub fn validate(&self) -> Result<(), PowerflowError> {
        if self.bus.is_empty() {
            return Err(PowerflowError::NoBuses);
        }
        if !(self.base_mva.is_finite() && self.base_mva > 0.0) {
            return Err(PowerflowError::InvalidBaseMva {
                base_mva: self.base_mva,
            });
        }

        let mut seen = HashMap::with_capacity(self.bus.len());
        for (row, bus) in self.bus.iter().enumerate() {
            if let Some(first_row) = seen.insert(bus.bus_label, row + 1) {
                return Err(PowerflowError::DuplicateBus {
                    label: bus.bus_label,
                    first_row,
                    second_row: row + 1,
                });
            }
        }

        let check = |table: &'static str, row: usize, label: usize| {
            if seen.contains_key(&label) {
                Ok(())
            } else {
                Err(PowerflowError::UnknownBus { table, row, label })
            }
        };
        for (row, generator) in self.generator.iter().enumerate() {
            check("gen", row + 1, generator.bus_label)?;
        }
        for (row, branch) in self.branch.iter().enumerate() {
            check("branch", row + 1, branch.from_label)?;
            check("branch", row + 1, branch.to_label)?;
        }
        for (row, shunt) in self.switched_shunt.iter().enumerate() {
            check("switched_shunt", row + 1, shunt.bus_label)?;
        }

        if let Some(names) = &self.busnames {
            if names.len() != self.bus.len() {
                return Err(PowerflowError::CountMismatch {
                    field: "bus_name",
                    expected: self.bus.len().to_string(),
                    found: names.len(),
                });
            }
        }
        if let Some(costs) = &self.gencost {
            let ng = self.generator.len();
            if costs.len() != ng && costs.len() != 2 * ng {
                return Err(PowerflowError::CountMismatch {
                    field: "gencost",
                    expected: format!("{ng} or {}", 2 * ng),
                    found: costs.len(),
                });
            }
        }
        Ok(())
    }

    /// Each bus row's in-service switched shunts' total [`SwitchedShunt::bs_mvar`], or `None`
    /// if the case has no switched shunts. A shunt at an unknown bus, which
    /// [`Case::validate`] refuses, is skipped.
    pub(crate) fn switched_bs_mvar(&self) -> Option<Vec<f64>> {
        if self.switched_shunt.is_empty() {
            return None;
        }
        let rows = self.bus_indices();
        let mut total = vec![0.0; self.bus.len()];
        for shunt in &self.switched_shunt {
            if let (true, Some(&row)) = (shunt.status, rows.get(&shunt.bus_label)) {
                total[row] += shunt.bs_mvar;
            }
        }
        Some(total)
    }

    /// Maps each bus label to its position in `bus`, the index solvers use.
    pub fn bus_indices(&self) -> HashMap<usize, usize> {
        self.bus
            .iter()
            .enumerate()
            .map(|(index, bus)| (bus.bus_label, index))
            .collect()
    }
}

/// Decodes a case file's bytes as [`Case::from_bytes`] documents: UTF-8 without a leading byte
/// order mark, or Latin-1 where the bytes aren't valid UTF-8. The MATPOWER and GO readers share
/// it.
pub(crate) fn decode(bytes: &[u8]) -> Cow<'_, str> {
    let bytes = bytes.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(bytes);
    match std::str::from_utf8(bytes) {
        Ok(text) => Cow::Borrowed(text),
        Err(_) => Cow::Owned(bytes.iter().map(|&byte| char::from(byte)).collect()),
    }
}

/// Parses a MATPOWER case file's text; the same as [`Case::parse`].
impl FromStr for Case {
    type Err = PowerflowError;

    fn from_str(text: &str) -> Result<Case, PowerflowError> {
        Case::parse(text)
    }
}
