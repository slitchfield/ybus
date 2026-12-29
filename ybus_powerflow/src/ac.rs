//! AC power flow, computed as MATPOWER's `runpf` does with its default options.
//!
//! [`AcModel::new`] builds the bus admittance matrix Ybus and the branch matrices Yf and Yt once,
//! following MATPOWER's `ext2int`, `bustypes` and `makeYbus`, through assembly maps so branch
//! parameters can be re-stamped without rebuilding them ([`AcModel::restamp`]). Elements are
//! dropped as in the DC power flow: isolated buses, and out-of-service generators and branches
//! or those attached to an isolated bus.
//!
//! [`AcModel::solve`] follows `runpf`, `newtonpf` or `fdpf` with `makeB`, and `pfsoln`, written
//! with reference to their (BSD-licensed) source. [`AcModel::solve_distributed`] spreads the
//! slack over generators, as pandapower's distributed slack does. The bus injections follow the User's Manual's
//! definition (what MATPOWER's `makeSbus` computes), and the Newton Jacobian's derivatives
//! follow MATPOWER Technical Note 2's formulas (what its `dSbus_dV` computes); the source of
//! those two wasn't consulted.

use std::borrow::Cow;
use std::f64::consts::PI;
use std::sync::Arc;

use ybus_sparse::compressed_matrix::{
    AssemblyMap, Csc, CscMatrix, CsrMatrix, Lu, LuOptions, Ordering, RefactorOutcome, SymbolicLu,
};
use ybus_sparse::sparse_error::SparseError;
use ybus_sparse::Complex;
use ybus_sparse::Factorization;

use crate::case::{Branch, BusType, Case};
use crate::powerflow_error::PowerflowError;
use crate::topology::{Roles, Topology};

/// The AC model of a case: the admittance matrices in per unit over the connected buses and
/// in-service branches, with each bus's role in the solve.
///
/// Internal bus `i` is case bus row `bus_rows()[i]`, and internal branch `k` is case branch row
/// `branch_rows()[k]`; both keep the case's order.
#[derive(Debug, Clone)]
pub struct AcModel {
    base_mva: f64,
    ybus: CsrMatrix<Complex<f64>>,
    yf: CsrMatrix<Complex<f64>>,
    yt: CsrMatrix<Complex<f64>>,
    ybus_map: AssemblyMap,
    yf_map: AssemblyMap,
    yt_map: AssemblyMap,
    topology: Topology,
}

/// The values a case stamps into Ybus, Yf and Yt, in the order `Admittances::new` lists their
/// positions.
struct Stamps {
    ybus: Vec<Complex<f64>>,
    yf: Vec<Complex<f64>>,
    yt: Vec<Complex<f64>>,
}

/// The stamp values of `case`'s in-service branches at case rows `branch_rows` and its bus
/// shunts at case rows `bus_rows`, in the order [`Admittances::new`] lists their positions:
/// four Ybus stamps per branch then one shunt per bus, and two Yf and two Yt stamps per branch.
/// A bus's shunt includes its in-service switched shunts' settings if `switched`.
fn stamps(case: &Case, bus_rows: &[usize], branch_rows: &[usize], switched: bool) -> Stamps {
    let nl = branch_rows.len();
    let mut stamps = Stamps {
        ybus: Vec::with_capacity(4 * nl + bus_rows.len()),
        yf: Vec::with_capacity(2 * nl),
        yt: Vec::with_capacity(2 * nl),
    };
    for &row in branch_rows {
        let [yff, yft, ytf, ytt] = branch_stamps(&case.branch[row]);
        stamps.ybus.extend([yff, yft, ytf, ytt]);
        stamps.yf.extend([yff, yft]);
        stamps.yt.extend([ytf, ytt]);
    }
    let switched = if switched {
        case.switched_bs_mvar()
    } else {
        None
    };
    stamps.ybus.extend(bus_rows.iter().map(|&row| {
        let bus = &case.bus[row];
        let bs_mvar = match &switched {
            Some(switched) => bus.bs_mvar + switched[row],
            None => bus.bs_mvar,
        };
        Complex::new(bus.gs_mw, bs_mvar) / case.base_mva
    }));
    stamps
}

/// MATPOWER's `makeYbus` over a network in internal numbering: Ybus, Yf and Yt (p.u.) with the
/// assembly maps that re-stamp them, shared by the AC power flow and the AC optimal power flow.
/// See [`AcModel::new`] for the stamps.
pub(crate) struct Admittances {
    pub(crate) ybus: CsrMatrix<Complex<f64>>,
    pub(crate) yf: CsrMatrix<Complex<f64>>,
    pub(crate) yt: CsrMatrix<Complex<f64>>,
    pub(crate) ybus_map: AssemblyMap,
    pub(crate) yf_map: AssemblyMap,
    pub(crate) yt_map: AssemblyMap,
}

impl Admittances {
    /// The matrices over the connected buses at case rows `bus_rows` and the in-service
    /// branches at case rows `branch_rows`, whose internal (from, to) buses are `ends`. Each
    /// branch's impedance must be nonzero. The bus shunts include the in-service switched
    /// shunts' settings if `switched`: the AC OPF leaves them out where they're variables.
    pub(crate) fn new(
        case: &Case,
        bus_rows: &[usize],
        branch_rows: &[usize],
        ends: &[(usize, usize)],
        switched: bool,
    ) -> Admittances {
        let nb = bus_rows.len();
        let nl = branch_rows.len();
        let stamps = stamps(case, bus_rows, branch_rows, switched);

        let mut ybus_positions = Vec::with_capacity(4 * nl + nb);
        let mut yf_positions = Vec::with_capacity(2 * nl);
        let mut yt_positions = Vec::with_capacity(2 * nl);
        for (k, &(f, t)) in ends.iter().enumerate() {
            ybus_positions.extend([(f, f), (f, t), (t, f), (t, t)]);
            yf_positions.extend([(k, f), (k, t)]);
            yt_positions.extend([(k, f), (k, t)]);
        }
        ybus_positions.extend((0..nb).map(|i| (i, i)));

        let build = |rows, positions: &[(usize, usize)], values: &[Complex<f64>]| {
            CsrMatrix::from_triplets_mapped(
                rows,
                nb,
                positions
                    .iter()
                    .zip(values)
                    .map(|(&(i, j), &value)| (i, j, value)),
            )
            .expect("internal indices are in range")
        };
        let (ybus, ybus_map) = build(nb, &ybus_positions, &stamps.ybus);
        let (yf, yf_map) = build(nl, &yf_positions, &stamps.yf);
        let (yt, yt_map) = build(nl, &yt_positions, &stamps.yt);
        Admittances {
            ybus,
            yf,
            yt,
            ybus_map,
            yf_map,
            yt_map,
        }
    }
}

/// A branch's π-model stamps, as in `makeYbus`: series admittance `Ys = 1 / (r + jx)`, line
/// charging `Bc`, and the complex tap `τ = tap · e^{jφ}` (a tap of 0 meaning 1), plus the
/// magnetizing admittance `Gm + jBm` added to `Yff` after the division by `|τ|²`, as the GO
/// Competition's transformer model has it. Returns `(Yff, Yft, Ytf, Ytt)`.
fn branch_stamps(branch: &Branch) -> [Complex<f64>; 4] {
    let [yff, yft, ytf, ytt] = pi_stamps(
        branch.r,
        branch.x,
        branch.b,
        branch.effective_tap(),
        branch.shift_deg,
    );
    [
        yff + Complex::new(branch.g_mag, branch.b_mag),
        yft,
        ytf,
        ytt,
    ]
}

/// The π-model stamps `(Yff, Yft, Ytf, Ytt)` of resistance `r`, reactance `x`, charging `b`, tap
/// ratio `tap` and phase shift `shift_deg`.
fn pi_stamps(r: f64, x: f64, b: f64, tap: f64, shift_deg: f64) -> [Complex<f64>; 4] {
    let ys = Complex::new(1.0, 0.0) / Complex::new(r, x);
    let tap = Complex::from_polar(tap, shift_deg * PI / 180.0);
    let ytt = ys + Complex::new(0.0, b / 2.0);
    let yff = ytt / (tap * tap.conj());
    let yft = -ys / tap.conj();
    let ytf = -ys / tap;
    [yff, yft, ytf, ytt]
}

/// `PowerflowError::ZeroImpedance` for an in-service branch with `r = x = 0`, whose series
/// admittance is infinite.
pub(crate) fn check_impedance(row: usize, branch: &Branch) -> Result<(), PowerflowError> {
    if branch.r == 0.0 && branch.x == 0.0 {
        Err(PowerflowError::ZeroImpedance { row })
    } else {
        Ok(())
    }
}

impl AcModel {
    /// Builds the AC model of `case`, as MATPOWER's `makeYbus` does after `ext2int`.
    ///
    /// Each in-service branch `k` from bus `f` to bus `t` stamps its π-model: `Yff` at (f, f),
    /// `Yft` at (f, t), `Ytf` at (t, f) and `Ytt` at (t, t) of Ybus, with
    /// `Ytt = Ys + jBc/2`, `Yff = Ytt / |τ|² + Gm + jBm`, `Yft = −Ys / conj(τ)` and
    /// `Ytf = −Ys / τ`, where `Ys = 1 / (r + jx)`, `τ = tap · e^{jφ}` (a tap of 0 meaning 1),
    /// and `Gm + jBm` is the magnetizing admittance ([`Branch::g_mag`], 0 for MATPOWER cases).
    /// Row `k` of Yf holds
    /// `Yff` and `Yft`, and row `k` of Yt holds `Ytf` and `Ytt`, so `Yf V` and `Yt V` are the
    /// branch currents at each end. Each connected bus adds its shunt `(Gs + jBs) / baseMVA` on
    /// the diagonal, where `Bs` includes its in-service switched shunts' susceptance
    /// ([`Case::switched_shunt`]), held at their settings. Parallel branches sum, and every stamped position stays stored, so the
    /// patterns depend only on the topology.
    ///
    /// Bus roles and the checks follow [`DcModel::new`](crate::dc::DcModel::new), except that
    /// the branch check is `PowerflowError::ZeroImpedance` for an in-service branch with
    /// `r = x = 0`. Returns the errors of `Case::validate`, then `ZeroImpedance`,
    /// `NoReferenceBus` or `IslandWithoutReference`.
    pub fn new(case: &Case) -> Result<AcModel, PowerflowError> {
        let topology = Topology::new(case, check_impedance)?;
        let Admittances {
            ybus,
            yf,
            yt,
            ybus_map,
            yf_map,
            yt_map,
        } = Admittances::new(
            case,
            &topology.bus_rows,
            &topology.branch_rows,
            &topology.ends,
            true,
        );
        Ok(AcModel {
            base_mva: case.base_mva,
            ybus,
            yf,
            yt,
            ybus_map,
            yf_map,
            yt_map,
            topology,
        })
    }

    /// Re-stamps Ybus, Yf and Yt from `case`'s branch impedances, charging, taps and phase
    /// shifts and its bus shunts, switched shunts included, through the assembly maps, without
    /// rebuilding the matrices.
    ///
    /// `case` must have the topology the model was built from: the same tables, bus labels and
    /// types, generator buses and statuses, and branch ends and statuses, since those decide
    /// which branches and buses the matrices cover. Returns `PowerflowError::CaseMismatch` if
    /// its tables' lengths differ, `TopologyMismatch` if its topology does, or `ZeroImpedance`
    /// for an in-service branch with `r = x = 0`; on an error the model is unchanged.
    pub fn restamp(&mut self, case: &Case) -> Result<(), PowerflowError> {
        self.topology.check_case(case)?;
        for &row in &self.topology.branch_rows {
            check_impedance(row + 1, &case.branch[row])?;
        }
        let stamps = stamps(
            case,
            &self.topology.bus_rows,
            &self.topology.branch_rows,
            true,
        );
        let same_stamps_message = "the maps were built for these matrices from the same stamp list";
        self.ybus
            .refill(&self.ybus_map, &stamps.ybus)
            .expect(same_stamps_message);
        self.yf
            .refill(&self.yf_map, &stamps.yf)
            .expect(same_stamps_message);
        self.yt
            .refill(&self.yt_map, &stamps.yt)
            .expect(same_stamps_message);
        self.base_mva = case.base_mva;
        Ok(())
    }

    /// The complex power each connected bus injects (p.u.), as MATPOWER's `makeSbus` computes
    /// it for constant-power loads: `(Pg + jQg)` of its in-service generators less its load
    /// `(Pd + jQd)`, over `baseMVA`. Read from `case`, which must have the model's tables.
    pub fn sbus_pu(&self, case: &Case) -> Vec<Complex<f64>> {
        let mut sbus: Vec<Complex<f64>> = self
            .topology
            .bus_rows
            .iter()
            .map(|&row| {
                let bus = &case.bus[row];
                -Complex::new(bus.pd_mw, bus.qd_mvar) / self.base_mva
            })
            .collect();
        for (&row, &bus) in self.topology.gen_rows.iter().zip(&self.topology.gen_buses) {
            let generator = &case.generator[row];
            sbus[bus] += Complex::new(generator.pg_mw, generator.qg_mvar) / self.base_mva;
        }
        sbus
    }

    /// The system MVA base the per-unit values are relative to.
    pub fn base_mva(&self) -> f64 {
        self.base_mva
    }

    /// The bus admittance matrix, connected buses × connected buses (p.u.), in CSR form with
    /// one stored entry for every position a branch or shunt stamps.
    pub fn ybus(&self) -> &CsrMatrix<Complex<f64>> {
        &self.ybus
    }

    /// The from-end branch admittance matrix, in-service branches × connected buses (p.u.):
    /// `Yf V` is each branch's current at its from end.
    pub fn yf(&self) -> &CsrMatrix<Complex<f64>> {
        &self.yf
    }

    /// The to-end branch admittance matrix, in-service branches × connected buses (p.u.):
    /// `Yt V` is each branch's current at its to end.
    pub fn yt(&self) -> &CsrMatrix<Complex<f64>> {
        &self.yt
    }

    /// The case bus row of each internal bus.
    pub fn bus_rows(&self) -> &[usize] {
        &self.topology.bus_rows
    }

    /// The case branch row of each internal branch.
    pub fn branch_rows(&self) -> &[usize] {
        &self.topology.branch_rows
    }

    /// The case generator rows of the in-service generators at connected buses.
    pub fn gen_rows(&self) -> &[usize] {
        &self.topology.gen_rows
    }

    /// The reference buses (internal indices), in case order.
    pub fn ref_buses(&self) -> &[usize] {
        &self.topology.ref_buses
    }

    /// The PV buses (internal indices), in case order.
    pub fn pv_buses(&self) -> &[usize] {
        &self.topology.pv_buses
    }

    /// The PQ buses (internal indices), in case order. Includes REF and PV buses that have no
    /// in-service generator.
    pub fn pq_buses(&self) -> &[usize] {
        &self.topology.pq_buses
    }
}

/// How to solve the AC power flow.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum AcMethod {
    /// Newton's method in polar form, as MATPOWER's `newtonpf` (`pf.alg = 'NR'`, the default).
    Newton,
    /// Fast-decoupled, XB version, as MATPOWER's `fdpf` with `makeB` (`pf.alg = 'FDXB'`): B′
    /// ignores resistance.
    FastDecoupledXb,
    /// Fast-decoupled, BX version (`pf.alg = 'FDBX'`): B″ ignores resistance.
    FastDecoupledBx,
}

/// Whether and how to enforce generators' reactive power limits, as MATPOWER's
/// `pf.enforce_q_lims` does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReactiveLimits {
    /// Ignore them (`enforce_q_lims = 0`, MATPOWER's default).
    Ignore,
    /// After each solve, hold every generator outside its limits at the limit, make its bus PQ,
    /// and solve again, until none is (`enforce_q_lims = 1`).
    AllAtOnce,
    /// The same, but only the largest violation each round (`enforce_q_lims = 2`).
    OneAtATime,
    /// Both ways, as GO Challenge 1's PV/PQ condition requires (equations 93 to 95), which
    /// MATPOWER doesn't do. After each solve, a bus holding its voltage whose generators'
    /// reactive output passes the sum of their limits (by more than 5e-6 MVAr) is made PQ,
    /// with each generator at its limit. A bus held at its upper limit holds its voltage again
    /// once the voltage rises above its set point (by more than 1e-6 p.u.), and one held at its
    /// lower limit once it falls below. The flow is solved again, from the last voltages,
    /// until no bus switches. The reference bus may switch too: it still fixes the angles.
    ///
    /// Newton's method only. [`AcModel::solve`] solves it with the first generator at the
    /// first reference bus taking up the slack, as [`AcModel::solve_distributed`] with that
    /// generator weighted alone, so other reference buses hold their voltages as PV buses.
    /// With [`AcModel::solve_distributed`], the switching settles together with the
    /// slack's real power limits.
    TwoWay,
}

/// Options for the AC power flow. `Default` gives MATPOWER's defaults, for Newton's method.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct AcOptions {
    /// Convergence when the largest real or reactive power mismatch is below this (p.u.).
    /// MATPOWER's `pf.tol`, 1e-8 by default.
    pub tolerance: f64,
    /// The most iterations before giving up: Newton iterations, or for fast-decoupled, P
    /// half-iterations. MATPOWER's `pf.nr.max_it` (10) or `pf.fd.max_it` (30).
    pub max_iterations: usize,
    /// The solution method.
    pub method: AcMethod,
    /// Whether to enforce generators' reactive power limits. Ignored by default, as in MATPOWER.
    pub reactive_limits: ReactiveLimits,
}

impl AcOptions {
    /// MATPOWER's defaults for `method`: tolerance 1e-8, at most 10 Newton iterations or 30
    /// fast-decoupled ones, and reactive limits ignored.
    pub fn for_method(method: AcMethod) -> AcOptions {
        AcOptions {
            tolerance: 1e-8,
            max_iterations: match method {
                AcMethod::Newton => 10,
                AcMethod::FastDecoupledXb | AcMethod::FastDecoupledBx => 30,
            },
            method,
            reactive_limits: ReactiveLimits::Ignore,
        }
    }
}

impl Default for AcOptions {
    fn default() -> AcOptions {
        AcOptions::for_method(AcMethod::Newton)
    }
}

/// A slack distributed over generators, for [`AcModel::solve_distributed`]: instead of one
/// reference bus's generator taking up the losses and any imbalance, each weighted generator
/// takes a share in proportion to its weight.
///
/// Each generator's output is its scheduled `pg_mw` plus its weight times one unknown, `Δ`
/// (MW per unit of weight), which the power flow solves for beside the voltages. The weights
/// aren't normalized, as pandapower's `slack_weight`s aren't, so with GO Challenge 1's
/// participation factors `Δ` is the formulation's `Δ_k`, and with `real_power_limits` each
/// output is its equation 86: `max(pmin, min(pmax, pg + α·Δ))`.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct DistributedSlack {
    /// One weight per case generator row, finite and at least 0. A generator out of service,
    /// or at a bus that isn't connected, takes no part, whatever its weight; at least one that
    /// is in service must have a positive weight.
    pub weights: Vec<f64>,
    /// Whether each weighted generator's output is held within its real power limits,
    /// `pmin_mw` and `pmax_mw`. One whose share would take it past a limit is held at it, and
    /// takes no more of the slack. `false` by default, as pandapower's `enforce_p_lims`.
    /// Unweighted generators keep their schedules either way.
    pub real_power_limits: bool,
    /// Where the imbalance goes that's left when `real_power_limits` holds every weighted
    /// generator: one weight per case bus row, finite and at least 0, a connected bus's
    /// positive. Each bus is then left out of balance by a share of it, in proportion to its
    /// weight, which the solution reports in total as [`AcSolution::imbalance_mw`]. `None` by
    /// default, when such a solve is `RealPowerLimitsInfeasible`. Never used while a weighted
    /// generator can still move.
    pub imbalance_weights: Option<Vec<f64>>,
    /// Voltage magnitude bounds to hold, `(lower, upper)` per case bus row (p.u.), lower no more
    /// than upper. A connected bus that doesn't hold its voltage, a PQ bus or one held at its
    /// reactive limits, and that would pass a bound is held at it, and its reactive power is then
    /// left out of balance by what that takes ([`AcSolution::voltage_held`]). It's let go once
    /// the bound no longer needs it. A bus that holds its voltage keeps its set point, whatever
    /// its bounds. `None` by default: no bounds.
    pub voltage_bounds: Option<Vec<(f64, f64)>>,
}

impl DistributedSlack {
    /// A slack spread over the generators by `weights`, one per case generator row, without
    /// real power limits.
    pub fn new(weights: Vec<f64>) -> DistributedSlack {
        DistributedSlack {
            weights,
            real_power_limits: false,
            imbalance_weights: None,
            voltage_bounds: None,
        }
    }
}

/// The result of an AC power flow, indexed like the case's tables.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct AcSolution {
    /// Each bus's voltage magnitude (p.u.), one per case bus row. An isolated bus keeps its
    /// value from the case.
    pub vm_pu: Vec<f64>,
    /// Each bus's voltage angle (degrees), one per case bus row. An isolated bus keeps its
    /// angle from the case.
    pub va_deg: Vec<f64>,
    /// Each generator's real power output (MW), one per case generator row: its scheduled
    /// output, except that the first generator at each reference bus takes up the slack, or
    /// with a [`DistributedSlack`], each weighted generator its share. 0.0 for a generator
    /// that's out of service or at an isolated bus.
    pub pg_mw: Vec<f64>,
    /// Each generator's reactive power output (MVAr): at a REF or PV bus, what holds its
    /// voltage, shared among the bus's generators as MATPOWER's `pfsoln` shares it; at a PQ
    /// bus, its scheduled output. 0.0 for a generator that's out of service or at an isolated
    /// bus.
    pub qg_mvar: Vec<f64>,
    /// Each branch's real power flowing into it at the from end (MW), one per case branch
    /// row. 0.0 for a branch that's out of service or touches an isolated bus.
    pub pf_mw: Vec<f64>,
    /// Each branch's reactive power flowing into it at the from end (MVAr).
    pub qf_mvar: Vec<f64>,
    /// Each branch's real power flowing into it at the to end (MW). `pf_mw + pt_mw` is the
    /// branch's loss.
    pub pt_mw: Vec<f64>,
    /// Each branch's reactive power flowing into it at the to end (MVAr).
    pub qt_mvar: Vec<f64>,
    /// How many iterations were taken: Newton iterations, or for fast-decoupled, P
    /// half-iterations, as MATPOWER counts them, summed over every solve when reactive limits
    /// are enforced. 0 if the starting point already met the tolerance.
    pub iterations: usize,
    /// The largest real or reactive power mismatch at the solution (p.u.), below the tolerance.
    /// Fast-decoupled measures it divided by each bus's voltage magnitude, as `fdpf` does.
    pub mismatch_pu: f64,
    /// The case generator rows held at a reactive power limit when limits are enforced, in the
    /// order they were found (each round's in MATPOWER's internal order: by bus, then by row),
    /// or with [`ReactiveLimits::TwoWay`], those held at the solution, in row order. Empty when
    /// limits are ignored or none was reached.
    pub limited_generators: Vec<usize>,
    /// How many matrices were factored afresh. Newton's method: 1 when every later iteration
    /// refactored the Jacobian with the first factorization's pivots. Fast-decoupled: 2, B′ and
    /// B″. 0 when no iteration was needed.
    pub full_factorizations: usize,
    /// With a [`DistributedSlack`], `Δ`: each generator's output is its scheduled output plus
    /// its weight times `Δ` (MW per unit of weight), unless it's held at a real power limit.
    /// `None` with the reference bus's slack. With every weighted generator held
    /// ([`DistributedSlack::imbalance_weights`]), it's one `Δ` that holds each at its limit,
    /// of the many that do.
    pub delta_mw: Option<f64>,
    /// With [`DistributedSlack::imbalance_weights`] and every weighted generator held, the
    /// real power the solution leaves unbalanced, summed over the buses that share it (MW):
    /// positive where generation falls short, negative where it's in surplus. 0.0 otherwise.
    pub imbalance_mw: f64,
    /// With a [`DistributedSlack`]'s `real_power_limits`, the case generator rows held at a
    /// real power limit at the solution, in row order. Empty otherwise.
    pub real_limited_generators: Vec<usize>,
    /// With [`DistributedSlack::voltage_bounds`], the case bus rows held at a voltage bound, in
    /// row order, each with the reactive power it's left out of balance by (MVAr): positive at a
    /// lower bound, where the bus falls short, and negative at an upper one, in surplus. Empty
    /// otherwise.
    pub voltage_held: Vec<(usize, f64)>,
}

/// The unknowns of a power flow, in MATPOWER's order, and a distributed slack's `Δ` if there
/// is one. The angles are unknown at the buses in `pv_pq`, and the magnitudes (with their
/// reactive power rows) at those in `pq`. Usually `pv_pq` is the PV buses then `pq`, but a
/// reference bus switched to PQ by [`ReactiveLimits::TwoWay`] is in `pq` alone: its magnitude
/// is free, its angle still fixed.
struct Unknowns {
    pq: Vec<usize>,
    pv_pq: Vec<usize>,
    slack: Option<SlackUnknown>,
}

/// A distributed slack's place in Newton's method, as pandapower's `newtonpf` adds it: one
/// more unknown, `Δ` (p.u.), and one more equation, the reference bus's real power balance, the
/// mismatch's last. Each bus's real injection is its scheduled one plus its weight times `Δ`.
/// [`SupersetJacobian`] says where its Jacobian has them.
struct SlackUnknown {
    /// The reference bus (internal), whose angle stays fixed
    reference: usize,
    /// Each internal bus's weight: the sum of its in-service generators'
    weights: Vec<f64>,
}

/// A converged iteration: the voltages, and what the solution reports about getting there.
struct Solved {
    v: Vec<Complex<f64>>,
    /// A distributed slack's `Δ` (p.u.), 0 without one
    delta: f64,
    iterations: usize,
    mismatch_pu: f64,
    full_factorizations: usize,
}

impl AcModel {
    /// Solves the AC power flow for `case`'s injections and voltage setpoints, as MATPOWER's
    /// `runpf` does: by Newton's method (`newtonpf`) or fast-decoupled (`fdpf`), as
    /// `options.method` chooses, then `pfsoln`.
    ///
    /// `case` must be the case the model was built from, or a copy with different injections,
    /// setpoints or starting voltages: `pd_mw`, `qd_mvar`, `pg_mw`, `qg_mvar`, `vg_pu`,
    /// `qmax_mvar`, `qmin_mvar`, `vm_pu` and `va_deg` are read from `case`, and everything else
    /// from the model (fast-decoupled also reads the branch data, to build B′ and B″). A changed
    /// topology (a bus's label or type, a generator's bus or status, or a branch's ends or
    /// status) is refused, and needs a new model.
    ///
    /// - **Start:** each bus's case voltage, with each in-service generator's `vg_pu` setting
    ///   the magnitude at REF and PV buses (the last generator listed at a bus wins, as in
    ///   `runpf`).
    /// - **Newton:** the mismatch is `V ∘ conj(Ybus V) − Sbus` (`sbus_pu`); its real part at PV
    ///   and PQ buses and imaginary part at PQ buses must all fall below `options.tolerance`.
    ///   The Jacobian `[[Re dS/dVa, Re dS/dVm], [Im dS/dVa, Im dS/dVm]]` over those unknowns is
    ///   built from Ybus each iteration, keeps one pattern, and is factored by AMD-ordered LU
    ///   once, then refactored with the same pivots.
    /// - **Fast-decoupled:** `makeB`'s B′ (over PV and PQ buses) and B″ (over PQ buses) are each
    ///   factored once by AMD-ordered LU; each iteration corrects the angles with B′, then the
    ///   PQ magnitudes with B″, measuring mismatches divided by the voltage magnitudes.
    /// - **Results:** `pfsoln`'s: the slack at each reference bus, reactive output at REF and PV
    ///   buses, and every in-service branch's flows at both ends.
    ///
    /// Reactive power limits aren't enforced, as in `runpf`'s default; `options.reactive_limits`
    /// enforces them, MATPOWER's way or [`ReactiveLimits::TwoWay`]. Returns
    /// `PowerflowError::CaseMismatch` if `case`'s tables differ in length from the model's,
    /// `TopologyMismatch` if its topology differs, `NoConvergence` if the tolerance isn't met
    /// within `options.max_iterations`, and `SingularNetwork` if the Jacobian, B′ or B″ is
    /// singular. Fast-decoupled also returns `ZeroReactance` for an in-service branch with
    /// `x = 0`, whose B′ or B″ stamps would be infinite once resistance is ignored.
    pub fn solve(&self, case: &Case, options: &AcOptions) -> Result<AcSolution, PowerflowError> {
        self.topology.check_case(case)?;
        match options.reactive_limits {
            ReactiveLimits::Ignore => {
                let roles = self.topology.roles();
                let v = self.start(case, &roles);
                let solved = self.solve_round(case, &roles, v, *options, None)?;
                Ok(self.results(case, &roles, &solved))
            }
            ReactiveLimits::AllAtOnce => self.solve_with_limits(case, *options, false),
            ReactiveLimits::OneAtATime => self.solve_with_limits(case, *options, true),
            ReactiveLimits::TwoWay => {
                // The reference bus's slack, as a distributed one weighted on the generator
                //   pfsoln gives it to: the first in service at the first reference bus
                let topology = &self.topology;
                let reference = topology.roles().ref_buses[0];
                let row = topology
                    .gen_rows
                    .iter()
                    .zip(&topology.gen_buses)
                    .find(|&(_, &bus)| bus == reference)
                    .map(|(&row, _)| row)
                    .expect("a reference bus has an in-service generator");
                let mut weights = vec![0.0; case.generator.len()];
                weights[row] = 1.0;
                let mut result =
                    self.solve_distributed(case, options, &DistributedSlack::new(weights))?;
                result.delta_mw = None;
                Ok(result)
            }
        }
    }

    /// Solves the AC power flow as [`AcModel::solve`] does, but with the slack distributed over
    /// generators by `slack`'s weights, as pandapower's `runpp(distributed_slack=True)` does.
    ///
    /// Newton's method gains one unknown, `Δ`, and one equation, the reference bus's real power
    /// balance; each bus's real injection is its scheduled one plus its generators' weights
    /// times `Δ`. The reference bus still fixes the angles. With several reference buses, the
    /// first fixes them and the rest become PV buses, as in pandapower. Each generator's
    /// `pg_mw` in the solution is its scheduled output plus its weight times `Δ`, which the
    /// solution reports as `delta_mw`.
    ///
    /// With `slack.real_power_limits`, after each solve every weighted generator is held at
    /// the limit its output `pg + w·Δ` passes, if any, with its weight left out, and let go
    /// again once its output is back within its limits; the flow is solved again, from the last
    /// voltages and `Δ`, until no generator changes. Each output is then
    /// `max(pmin, min(pmax, pg + w·Δ))`, GO Challenge 1's projection (equation 86). The
    /// iterations are summed over every solve.
    ///
    /// With `slack.imbalance_weights` too, once every weighted generator is held, the buses
    /// take what's left by those weights, in `Δ`'s place, and the solution isn't balanced. If
    /// what's left could be met by a held generator after all, moving back from its limit, the
    /// first to come off as `Δ` returns is let go, and the solves go on as before.
    ///
    /// Returns the errors [`AcModel::solve`] does, and `PowerflowError::InvalidSlack` if
    /// `slack` doesn't have one weight per generator, if a weight is negative or not finite,
    /// if no generator in service has a positive weight, if a weighted generator's `pmin_mw`
    /// is above its `pmax_mw` with limits held, if the network has more than one island (each
    /// would need its own `Δ`), or if `options` asks for a method other than Newton's or for
    /// reactive limits to be enforced, which this solve doesn't do; or if the imbalance weights
    /// don't fit (see [`DistributedSlack::imbalance_weights`]). With limits held, returns
    /// `RealPowerLimitsInfeasible` if every weighted generator ends up held without imbalance
    /// weights, and
    /// `SwitchingDidNotSettle` if generators are still being held or let go after twice as
    /// many solves as there are weighted generators, and two more.
    pub fn solve_distributed(
        &self,
        case: &Case,
        options: &AcOptions,
        slack: &DistributedSlack,
    ) -> Result<AcSolution, PowerflowError> {
        self.solve_distributed_from(case, options, slack, None)
    }

    /// [`AcModel::solve_distributed`], starting from `base`'s Jacobian where it covers this
    /// model ([`BaseJacobian::start`]) rather than laying out its own. The solution is the same
    /// but for rounding.
    pub(crate) fn solve_distributed_from(
        &self,
        case: &Case,
        options: &AcOptions,
        slack: &DistributedSlack,
        base: Option<&BaseJacobian>,
    ) -> Result<AcSolution, PowerflowError> {
        let invalid = |reason| Err(PowerflowError::InvalidSlack { reason });
        self.topology.check_case(case)?;
        if options.method != AcMethod::Newton {
            return invalid(
                "a distributed slack, and two-way reactive limits, need Newton's method",
            );
        }
        if !matches!(
            options.reactive_limits,
            ReactiveLimits::Ignore | ReactiveLimits::TwoWay
        ) {
            return invalid("a distributed slack enforces reactive limits only two ways");
        }
        if slack.weights.len() != case.generator.len() {
            return invalid("the weights need one per generator");
        }
        if slack.weights.iter().any(|w| !w.is_finite() || *w < 0.0) {
            return invalid("a weight is negative or not finite");
        }
        let topology = &self.topology;
        let mut weights = vec![0.0; topology.bus_rows.len()];
        for (&row, &bus) in topology.gen_rows.iter().zip(&topology.gen_buses) {
            weights[bus] += slack.weights[row];
        }
        if weights.iter().all(|&weight| weight == 0.0) {
            return invalid("no generator in service has a positive weight");
        }
        let weighted: Vec<usize> = topology
            .gen_rows
            .iter()
            .copied()
            .filter(|&row| slack.weights[row] > 0.0)
            .collect();
        if slack.real_power_limits
            && weighted
                .iter()
                .any(|&row| case.generator[row].pmin_mw > case.generator[row].pmax_mw)
        {
            return invalid("a weighted generator's pmin_mw is above its pmax_mw");
        }
        // The imbalance's weights by internal bus
        let imbalance_weights = match &slack.imbalance_weights {
            None => None,
            Some(weights) => {
                if weights.len() != case.bus.len() {
                    return invalid("the imbalance weights need one per bus");
                }
                if weights.iter().any(|w| !w.is_finite() || *w < 0.0) {
                    return invalid("an imbalance weight is negative or not finite");
                }
                let weights: Vec<f64> = topology.bus_rows.iter().map(|&row| weights[row]).collect();
                if weights.iter().all(|&weight| weight == 0.0) {
                    return invalid("no connected bus has a positive imbalance weight");
                }
                Some(weights)
            }
        };
        // The voltage bounds by internal bus
        let voltage_bounds: Option<Vec<(f64, f64)>> = match &slack.voltage_bounds {
            None => None,
            Some(bounds) => {
                if bounds.len() != case.bus.len() {
                    return invalid("the voltage bounds need one pair per bus");
                }
                // A NaN fails the comparison too
                if !bounds.iter().all(|(lower, upper)| lower <= upper) {
                    return invalid(
                        "a voltage bound isn't a number, or a lower one is above its upper",
                    );
                }
                Some(topology.bus_rows.iter().map(|&row| bounds[row]).collect())
            }
        };
        let two_way = options.reactive_limits == ReactiveLimits::TwoWay;
        if two_way {
            if let Some(&row) = topology.gen_rows.iter().find(|&&row| {
                let generator = &case.generator[row];
                generator.qmin_mvar > generator.qmax_mvar
            }) {
                return Err(PowerflowError::InvertedReactiveLimits { row: row + 1 });
            }
        }
        if self.island_count() > 1 {
            return invalid("the network has more than one island");
        }
        let roles = self.one_reference();
        let reference = roles.ref_buses[0];

        // The buses holding their voltages, each one's in-service generators, and its set
        //   point (the last generator listed at it wins, as in `start`)
        let nb = topology.bus_rows.len();
        let controlled: Vec<usize> = roles
            .ref_buses
            .iter()
            .chain(&roles.pv_buses)
            .copied()
            .collect();
        let mut at_bus: Vec<Vec<usize>> = vec![vec![]; nb];
        let mut set_point = vec![0.0; nb];
        for (&row, &bus) in topology.gen_rows.iter().zip(&topology.gen_buses) {
            at_bus[bus].push(row);
            set_point[bus] = case.generator[row].vg_pu;
        }

        // Each round solves with the held generators at their limits and out of the weights,
        //   and the buses held at their reactive limits PQ; without limits, or with none
        //   reached, there's one round. A state seen before is a cycle
        let mut held: Vec<Option<f64>> = vec![None; case.generator.len()];
        // Each bus held at its reactive limits: `Some(true)` at the upper ones
        let mut reactive: Vec<Option<bool>> = vec![None; nb];
        // Each bus held at a voltage bound: `Some(true)` at the upper one
        let mut bounded: Vec<Option<bool>> = vec![None; nb];
        let mut seen = vec![(held.clone(), reactive.clone(), bounded.clone())];
        let mut working = Cow::Borrowed(case);
        let mut v = self.start(case, &roles);
        // One Jacobian for every round, the base case's if it covers this network
        let (ybus, mut superset) = match base.and_then(|base| base.start(self, case, reference)) {
            Some((ybus, superset)) => (Cow::Owned(ybus), superset),
            None => (
                Cow::Borrowed(&self.ybus),
                SupersetJacobian::new(&self.ybus, Some(reference)),
            ),
        };
        let (mut delta, mut iterations, mut factorizations) = (0.0, 0, 0);
        // What the buses take per unit of imbalance weight (p.u.), once every weighted
        //   generator is held; `delta` then stays the one that held them
        let mut left = 0.0;
        let max_rounds = 2
            * (weighted.len()
                + if two_way { controlled.len() } else { 0 }
                + if voltage_bounds.is_some() { nb } else { 0 })
            + 2;
        for round in 1.. {
            let mut weights = vec![0.0; topology.bus_rows.len()];
            for (&row, &bus) in topology.gen_rows.iter().zip(&topology.gen_buses) {
                if held[row].is_none() {
                    weights[bus] += slack.weights[row];
                }
            }
            let all_held = weights.iter().all(|&weight| weight == 0.0);
            if all_held {
                weights = match &imbalance_weights {
                    Some(weights) => weights.clone(),
                    None => {
                        return Err(PowerflowError::RealPowerLimitsInfeasible {
                            generators: weighted.len(),
                        })
                    }
                };
            }
            let total_weight: f64 = weights.iter().sum();
            // A held bus's magnitude is unknown, and a held PV bus's angle stays so
            let mut pq = roles.pq_buses.clone();
            pq.extend(controlled.iter().filter(|&&bus| reactive[bus].is_some()));
            let pv_pq = roles
                .pv_buses
                .iter()
                .filter(|&&bus| reactive[bus].is_none())
                .chain(pq.iter().filter(|&&bus| bus != reference))
                .copied()
                .collect();
            // One held at a voltage bound has its angle unknown alone, and no reactive balance
            pq.retain(|&bus| bounded[bus].is_none());
            let unknowns = Unknowns {
                pq,
                pv_pq,
                slack: Some(SlackUnknown { reference, weights }),
            };
            let sbus = self.sbus_pu(&working);
            let start = if all_held { left } else { delta };
            let solved = match self.newton_superset(
                &working,
                v,
                start,
                &sbus,
                &unknowns,
                *options,
                &ybus,
                &mut superset,
            ) {
                Ok(solved) => solved,
                Err(PowerflowError::NoConvergence {
                    iterations: last,
                    mismatch_pu,
                }) => {
                    return Err(PowerflowError::NoConvergence {
                        iterations: iterations + last,
                        mismatch_pu,
                    })
                }
                Err(err) => return Err(err),
            };
            iterations += solved.iterations;
            factorizations += solved.full_factorizations;
            if all_held {
                left = solved.delta;
            } else {
                delta = solved.delta;
            }
            let imbalance_mw = if all_held {
                left * total_weight * self.base_mva
            } else {
                0.0
            };
            let delta_mw = delta * self.base_mva;

            let mut result = self.results(&working, &roles, &solved);

            // Each weighted generator's projection: held at the limit its output passes, if any
            let mut changed = false;
            if all_held {
                // Whether the generators could take what's left after all: moving `Δ` up for a
                //   shortfall brings those at their lower limits off them, and down for a
                //   surplus those at their upper ones. The nearest comes off first. One with
                //   equal limits can't move
                const VIOLATION: f64 = 1e-6;
                let up = imbalance_mw > 0.0;
                let mut first: Option<(f64, Vec<usize>)> = None;
                for &row in &weighted {
                    let generator = &case.generator[row];
                    let limit = if up {
                        generator.pmin_mw
                    } else {
                        generator.pmax_mw
                    };
                    if generator.pmin_mw == generator.pmax_mw || held[row] != Some(limit) {
                        continue;
                    }
                    let at = (limit - generator.pg_mw) / slack.weights[row];
                    match &mut first {
                        Some((nearest, rows)) if *nearest == at => rows.push(row),
                        Some((nearest, _)) if (*nearest < at) == up => {}
                        _ => first = Some((at, vec![row])),
                    }
                }
                if let Some((at, rows)) = first.filter(|_| imbalance_mw.abs() > VIOLATION) {
                    for row in rows {
                        held[row] = None;
                    }
                    delta = at / self.base_mva;
                    left = 0.0;
                    changed = true;
                }
            } else if slack.real_power_limits {
                for &row in &weighted {
                    let generator = &case.generator[row];
                    let output = generator.pg_mw + slack.weights[row] * delta_mw;
                    let limit = if output > generator.pmax_mw {
                        Some(generator.pmax_mw)
                    } else if output < generator.pmin_mw {
                        Some(generator.pmin_mw)
                    } else {
                        None
                    };
                    if limit != held[row] {
                        held[row] = limit;
                        changed = true;
                    }
                }
            }
            // Each bus's voltage control (93 to 95): let go past its reactive limits, and taken
            //   back once its voltage passes the set point the wrong way for the limit
            let mut switched = vec![];
            if two_way {
                const VIOLATION: f64 = 5e-6;
                const DEADBAND: f64 = 1e-6;
                for &bus in &controlled {
                    let next = match reactive[bus] {
                        None => {
                            let rows = &at_bus[bus];
                            let total: f64 = rows.iter().map(|&row| result.qg_mvar[row]).sum();
                            let upper: f64 =
                                rows.iter().map(|&row| case.generator[row].qmax_mvar).sum();
                            let lower: f64 =
                                rows.iter().map(|&row| case.generator[row].qmin_mvar).sum();
                            if total > upper + VIOLATION {
                                Some(true)
                            } else if total < lower - VIOLATION {
                                Some(false)
                            } else {
                                None
                            }
                        }
                        Some(upper) => {
                            let vm = solved.v[bus].norm();
                            let released = if upper {
                                vm > set_point[bus] + DEADBAND
                            } else {
                                vm < set_point[bus] - DEADBAND
                            };
                            if released {
                                None
                            } else {
                                Some(upper)
                            }
                        }
                    };
                    if next != reactive[bus] {
                        reactive[bus] = next;
                        switched.push(bus);
                    }
                }
            }
            // Each bus's voltage bounds: held at one it passes, and let go once the imbalance that
            //   takes has the wrong sign for the bound, or the bus holds its voltage again
            let mut at_bound = vec![];
            let mut voltage_held = vec![];
            if let Some(bounds) = &voltage_bounds {
                const VIOLATION: f64 = 1e-6;
                let mut holds_voltage = vec![false; nb];
                for &bus in &controlled {
                    holds_voltage[bus] = reactive[bus].is_none();
                }
                for bus in 0..nb {
                    let (lower, upper) = bounds[bus];
                    let vm = solved.v[bus].norm();
                    let next = if holds_voltage[bus] {
                        None
                    } else if let Some(at_upper) = bounded[bus] {
                        let current = (self.ybus.outer(bus))
                            .map(|(cols, values)| {
                                (cols.iter().zip(values))
                                    .fold(Complex::new(0.0, 0.0), |sum, (&j, &y)| {
                                        sum + y * solved.v[j]
                                    })
                            })
                            .expect("bus indices are in range");
                        let short = (solved.v[bus] * current.conj() - sbus[bus]).im;
                        let row = topology.bus_rows[bus];
                        voltage_held.push((row, short * self.base_mva));
                        let needed = if at_upper { -short } else { short };
                        (needed > -VIOLATION).then_some(at_upper)
                    } else if vm > upper + VIOLATION {
                        Some(true)
                    } else if vm < lower - VIOLATION {
                        Some(false)
                    } else {
                        None
                    };
                    if next != bounded[bus] {
                        bounded[bus] = next;
                        at_bound.push(bus);
                    }
                }
            }
            if !changed && switched.is_empty() && at_bound.is_empty() {
                voltage_held.sort_unstable_by_key(|&(row, _)| row);
                result.voltage_held = voltage_held;
                for &row in &topology.gen_rows {
                    result.pg_mw[row] = match held[row] {
                        Some(limit) => limit,
                        None => case.generator[row].pg_mw + slack.weights[row] * delta_mw,
                    };
                }
                result.iterations = iterations;
                result.full_factorizations = factorizations;
                result.delta_mw = Some(delta_mw);
                result.imbalance_mw = imbalance_mw;
                result.real_limited_generators =
                    (0..held.len()).filter(|&row| held[row].is_some()).collect();
                if two_way {
                    let mut rows: Vec<usize> = controlled
                        .iter()
                        .filter(|&&bus| reactive[bus].is_some())
                        .flat_map(|&bus| at_bus[bus].iter().copied())
                        .collect();
                    rows.sort_unstable();
                    result.limited_generators = rows;
                }
                return Ok(result);
            }
            let state = (held.clone(), reactive.clone(), bounded.clone());
            if round == max_rounds || seen.contains(&state) {
                return Err(PowerflowError::SwitchingDidNotSettle { rounds: round });
            }
            seen.push(state);
            let schedule = working.to_mut();
            for &row in &weighted {
                schedule.generator[row].pg_mw = held[row].unwrap_or(case.generator[row].pg_mw);
            }
            v = solved.v;
            // A held bus is PQ with its generators at their limits; one let go holds its
            //   voltage again, from its set point
            for &bus in &switched {
                let row = topology.bus_rows[bus];
                match reactive[bus] {
                    Some(upper) => {
                        schedule.bus[row].bus_type = BusType::PQ;
                        for &generator in &at_bus[bus] {
                            let limits = &case.generator[generator];
                            schedule.generator[generator].qg_mvar = if upper {
                                limits.qmax_mvar
                            } else {
                                limits.qmin_mvar
                            };
                        }
                    }
                    None => {
                        schedule.bus[row].bus_type = case.bus[row].bus_type;
                        for &generator in &at_bus[bus] {
                            schedule.generator[generator].qg_mvar =
                                case.generator[generator].qg_mvar;
                        }
                        let magnitude = v[bus].norm();
                        v[bus] *= set_point[bus] / magnitude;
                    }
                }
            }
            for &bus in &at_bound {
                if let (Some(at_upper), Some(bounds)) = (bounded[bus], &voltage_bounds) {
                    let bound = if at_upper {
                        bounds[bus].1
                    } else {
                        bounds[bus].0
                    };
                    let magnitude = v[bus].norm();
                    v[bus] *= bound / magnitude;
                }
            }
        }
        unreachable!("the rounds end by returning")
    }

    /// The bus roles with the slack distributed: the first reference fixes the angles, and the
    /// others become PV buses, first among them, as pandapower's `newtonpf` moves them.
    fn one_reference(&self) -> Roles {
        let mut roles = self.topology.roles();
        let others: Vec<usize> = roles.ref_buses.drain(1..).collect();
        roles.pv_buses.splice(0..0, others);
        roles
    }

    /// How many islands the connected buses form through the in-service branches.
    fn island_count(&self) -> usize {
        let topology = &self.topology;
        let mut parent: Vec<usize> = (0..topology.bus_rows.len()).collect();
        fn root(parent: &mut [usize], mut bus: usize) -> usize {
            while parent[bus] != bus {
                parent[bus] = parent[parent[bus]];
                bus = parent[bus];
            }
            bus
        }
        let mut count = parent.len();
        for &(from, to) in &topology.ends {
            let (a, b) = (root(&mut parent, from), root(&mut parent, to));
            if a != b {
                parent[a] = b;
                count -= 1;
            }
        }
        count
    }

    /// `runpf`'s enforcement of reactive power limits (`pf.enforce_q_lims` 1, or 2 if
    /// `one_at_a_time`), around `solve_round`.
    ///
    /// Each round solves, then computes `pfsoln`'s results, whose outputs (the slack's `Pg`,
    /// and `Qg` at REF and PV buses) carry into the next round's injections, as `runpf`'s
    /// generator table does. A generator in service at a connected bus violates its limits if
    /// `Qg > Qmax + 5e-6` or `Qg < Qmin − 5e-6` (MATPOWER's `opf.violation`), whatever its bus
    /// type (generators with `Qmin > Qmax` are refused first, as `InvertedReactiveLimits`, since
    /// MATPOWER's loop never ends on them). If none does, the last round's results stand. If the violators are exactly the
    /// remaining generators at REF and PV buses, all past the same limit, the problem is
    /// infeasible. Otherwise each violator (or only the largest, one at a time) is held at its
    /// limit and its bus made PQ, `bustypes` reruns (possibly promoting a PV bus to reference),
    /// and the next round starts from this round's voltages. At the end, if the reference moved,
    /// every connected bus's angle is shifted so the original reference keeps its case angle.
    fn solve_with_limits(
        &self,
        case: &Case,
        options: AcOptions,
        one_at_a_time: bool,
    ) -> Result<AcSolution, PowerflowError> {
        const VIOLATION: f64 = 5e-6;
        let topology = &self.topology;
        // With Qmin > Qmax, holding a generator at one limit violates the other, and runpf's loop
        //   would alternate forever; with proper limits it ends, since a bus made PQ stays PQ
        if let Some(&row) = topology.gen_rows.iter().find(|&&row| {
            let generator = &case.generator[row];
            generator.qmin_mvar > generator.qmax_mvar
        }) {
            return Err(PowerflowError::InvertedReactiveLimits { row: row + 1 });
        }
        let mut working = case.clone();
        let mut roles = topology.roles();
        let original_ref = roles.ref_buses.clone();
        let original_ref_angle: Vec<f64> = original_ref
            .iter()
            .map(|&bus| case.bus[topology.bus_rows[bus]].va_deg)
            .collect();
        // MATPOWER's internal generator order: by internal bus, then by case row
        let mut order: Vec<usize> = (0..topology.gen_rows.len()).collect();
        order.sort_by_key(|&k| topology.gen_buses[k]);
        let bus_type = |working: &Case, k: usize| {
            working.bus[topology.bus_rows[topology.gen_buses[k]]].bus_type
        };

        let mut limited = vec![];
        let mut iterations = 0;
        let mut factorizations = 0;
        let mut v = self.start(case, &roles);
        // From the second round, Newton's method solves against one superset Jacobian, laid out,
        //   ordered and analyzed once; the first round solves as a plain solve does, so a run that
        //   holds nothing gives the plain solve's results exactly
        let mut superset: Option<SupersetJacobian> = None;
        let mut round = 0;
        loop {
            round += 1;
            let reuse = if round > 1 && options.method == AcMethod::Newton {
                Some(superset.get_or_insert_with(|| SupersetJacobian::new(&self.ybus, None)))
            } else {
                None
            };
            let solved = match self.solve_round(&working, &roles, v.clone(), options, reuse) {
                Ok(solved) => solved,
                Err(PowerflowError::NoConvergence {
                    iterations: round,
                    mismatch_pu,
                }) => {
                    return Err(PowerflowError::NoConvergence {
                        iterations: iterations + round,
                        mismatch_pu,
                    })
                }
                Err(err) => return Err(err),
            };
            iterations += solved.iterations;
            factorizations += solved.full_factorizations;
            let mut result = self.results(&working, &roles, &solved);
            // pfsoln's outputs carry into the next round's generator table
            for &row in &topology.gen_rows {
                working.generator[row].pg_mw = result.pg_mw[row];
                working.generator[row].qg_mvar = result.qg_mvar[row];
            }

            // Violations, in MATPOWER's internal generator order
            let (mut above, mut below): (Vec<usize>, Vec<usize>) = (vec![], vec![]);
            for &k in &order {
                let row = topology.gen_rows[k];
                let generator = &working.generator[row];
                if result.qg_mvar[row] > generator.qmax_mvar + VIOLATION {
                    above.push(k);
                } else if result.qg_mvar[row] < generator.qmin_mvar - VIOLATION {
                    below.push(k);
                }
            }
            if above.is_empty() && below.is_empty() {
                if roles.ref_buses != original_ref {
                    let shift = va_at(&result, topology, original_ref[0]) - original_ref_angle[0];
                    for &row in &topology.bus_rows {
                        result.va_deg[row] -= shift;
                    }
                }
                result.iterations = iterations;
                result.full_factorizations = factorizations;
                result.limited_generators = limited;
                return Ok(result);
            }

            // Infeasible: every remaining generator at a REF or PV bus violates, all the same way
            let mut violating: Vec<usize> = above.iter().chain(&below).copied().collect();
            violating.sort_by_key(|&k| order.iter().position(|&o| o == k));
            let remaining: Vec<usize> = order
                .iter()
                .copied()
                .filter(|&k| matches!(bus_type(&working, k), BusType::PV | BusType::Ref))
                .collect();
            if violating == remaining && (above.is_empty() || below.is_empty()) {
                return Err(PowerflowError::ReactiveLimitsInfeasible {
                    generators: violating.len(),
                });
            }

            // One at a time: only the largest violation (the first, on a tie)
            if one_at_a_time {
                let excess = |k: usize, upper: bool| {
                    let row = topology.gen_rows[k];
                    let generator = &working.generator[row];
                    if upper {
                        result.qg_mvar[row] - generator.qmax_mvar
                    } else {
                        generator.qmin_mvar - result.qg_mvar[row]
                    }
                };
                let candidates: Vec<(usize, bool)> = above
                    .iter()
                    .map(|&k| (k, true))
                    .chain(below.iter().map(|&k| (k, false)))
                    .collect();
                let mut best = candidates[0];
                for &candidate in &candidates[1..] {
                    if excess(candidate.0, candidate.1) > excess(best.0, best.1) {
                        best = candidate;
                    }
                }
                (above, below) = if best.1 {
                    (vec![best.0], vec![])
                } else {
                    (vec![], vec![best.0])
                };
            }

            // Hold each at its limit and make its bus PQ
            let converted: Vec<(usize, f64)> = above
                .iter()
                .map(|&k| (k, working.generator[topology.gen_rows[k]].qmax_mvar))
                .chain(
                    below
                        .iter()
                        .map(|&k| (k, working.generator[topology.gen_rows[k]].qmin_mvar)),
                )
                .collect();
            if roles.ref_buses.len() > 1 {
                if let Some(&(k, _)) = converted
                    .iter()
                    .find(|&&(k, _)| bus_type(&working, k) == BusType::Ref)
                {
                    return Err(PowerflowError::ReferenceAtReactiveLimit {
                        bus_label: working.bus[topology.bus_rows[topology.gen_buses[k]]].bus_label,
                    });
                }
            }
            for &(k, limit) in &converted {
                let row = topology.gen_rows[k];
                working.generator[row].qg_mvar = limit;
                working.bus[topology.bus_rows[topology.gen_buses[k]]].bus_type = BusType::PQ;
                limited.push(row);
            }
            let previous_ref = roles.ref_buses.clone();
            roles = topology.bustypes(&working)?;
            // bustypes may have promoted a new reference; record it in the bus types, as runpf does
            if roles.ref_buses != previous_ref {
                for &bus in &roles.ref_buses {
                    working.bus[topology.bus_rows[bus]].bus_type = BusType::Ref;
                }
                for &bus in &roles.pv_buses {
                    working.bus[topology.bus_rows[bus]].bus_type = BusType::PV;
                }
            }
            v = solved.v;
        }
    }

    /// `runpf`'s starting voltages: each connected bus's case voltage, with each in-service
    /// generator's setpoint scaling the magnitude at buses `roles` makes REF or PV (the last
    /// generator listed at a bus wins), keeping the angle.
    fn start(&self, case: &Case, roles: &Roles) -> Vec<Complex<f64>> {
        let topology = &self.topology;
        let start: Vec<Complex<f64>> = topology
            .bus_rows
            .iter()
            .map(|&row| {
                let bus = &case.bus[row];
                Complex::from_polar(bus.vm_pu, bus.va_deg * PI / 180.0)
            })
            .collect();
        let mut v = start.clone();
        let mut voltage_controlled = vec![true; v.len()];
        for &bus in &roles.pq_buses {
            voltage_controlled[bus] = false;
        }
        for (&row, &bus) in topology.gen_rows.iter().zip(&topology.gen_buses) {
            if voltage_controlled[bus] {
                v[bus] = start[bus] * (case.generator[row].vg_pu / start[bus].norm());
            }
        }
        v
    }

    /// One power flow solve from the voltages `v`, with the bus `roles` given and `case`'s
    /// injections (`sbus_pu`), by `options.method`. Newton's method solves against `superset`
    /// if one is given (a limit loop's later rounds), and otherwise lays out its own Jacobian.
    fn solve_round(
        &self,
        case: &Case,
        roles: &Roles,
        v: Vec<Complex<f64>>,
        options: AcOptions,
        superset: Option<&mut SupersetJacobian>,
    ) -> Result<Solved, PowerflowError> {
        let unknowns = Unknowns::from(roles);
        let sbus = self.sbus_pu(case);
        match options.method {
            AcMethod::Newton => match superset {
                Some(superset) => {
                    let ybus = &self.ybus;
                    self.newton_superset(case, v, 0.0, &sbus, &unknowns, options, ybus, superset)
                }
                None => self.newton(case, v, &sbus, &unknowns, options),
            },
            AcMethod::FastDecoupledXb => {
                self.fast_decoupled(case, v, &sbus, &unknowns, options, true)
            }
            AcMethod::FastDecoupledBx => {
                self.fast_decoupled(case, v, &sbus, &unknowns, options, false)
            }
        }
    }

    /// `newtonpf`, from the starting voltages `v`.
    fn newton(
        &self,
        case: &Case,
        mut v: Vec<Complex<f64>>,
        sbus: &[Complex<f64>],
        unknowns: &Unknowns,
        options: AcOptions,
    ) -> Result<Solved, PowerflowError> {
        let topology = &self.topology;
        let npvpq = unknowns.pv_pq.len();
        let mut vm: Vec<f64> = v.iter().map(|value| value.norm()).collect();
        let mut va: Vec<f64> = v.iter().map(|value| value.arg()).collect();
        let (mut f, mut norm_f) = self.mismatch(&v, 0.0, sbus, unknowns);
        let mut iterations = 0;
        let mut full_factorizations = 0;
        let mut lu: Option<Lu<f64>> = None;
        let mut converged = norm_f < options.tolerance;
        // The Jacobian's pattern is fixed by the bus roles, so it's laid out once and its
        //   values refilled each iteration
        let mut assembly = JacobianAssembly::new(&self.ybus, unknowns);
        while !converged && iterations < options.max_iterations {
            iterations += 1;
            assembly.refill(&self.ybus, &v);
            let jacobian = &assembly.jacobian;
            let singular = |column: usize| PowerflowError::SingularNetwork {
                bus_label: case.bus[topology.bus_rows[unknowns.column_bus(column)]].bus_label,
            };
            // Factor once, then reuse the pivots while they stay acceptable
            let factor = match lu.as_mut() {
                Some(lu) => match lu.refactor(jacobian) {
                    Ok(RefactorOutcome::Reused) => Ok(()),
                    Ok(RefactorOutcome::Repivoted) => {
                        full_factorizations += 1;
                        Ok(())
                    }
                    Err(err) => Err(err),
                },
                None => jacobian
                    .analyze_lu(Ordering::Amd)
                    .and_then(|symbolic| symbolic.factor(jacobian, LuOptions::default()))
                    .map(|factored| {
                        full_factorizations += 1;
                        lu = Some(factored);
                    }),
            };
            match factor {
                Ok(()) => {}
                Err(SparseError::SingularMatrix { pivot }) => return Err(singular(pivot)),
                Err(err) => unreachable!("LU of a square Jacobian with a fixed pattern: {err}"),
            }
            let rhs: Vec<f64> = f.iter().map(|value| -value).collect();
            let dx = lu
                .as_ref()
                .expect("factored above")
                .solve(&rhs)
                .expect("one mismatch per unknown");

            // newtonpf's update, then the magnitudes and angles again from V, in case a
            //   magnitude went negative
            for (k, &bus) in unknowns.pv_pq.iter().enumerate() {
                va[bus] += dx[k];
            }
            for (k, &bus) in unknowns.pq.iter().enumerate() {
                vm[bus] += dx[npvpq + k];
            }
            for ((value, &magnitude), &angle) in v.iter_mut().zip(&vm).zip(&va) {
                *value = Complex::from_polar(magnitude, angle);
            }
            for ((value, magnitude), angle) in v.iter().zip(&mut vm).zip(&mut va) {
                *magnitude = value.norm();
                *angle = value.arg();
            }
            (f, norm_f) = self.mismatch(&v, 0.0, sbus, unknowns);
            converged = norm_f < options.tolerance;
        }
        if !converged {
            return Err(PowerflowError::NoConvergence {
                iterations,
                mismatch_pu: norm_f,
            });
        }
        Ok(Solved {
            v,
            delta: 0.0,
            iterations,
            mismatch_pu: norm_f,
            full_factorizations,
        })
    }

    /// `newtonpf` against a superset Jacobian, from the starting voltages `v` and, with a
    /// distributed slack, from `delta`: the same iteration as [`AcModel::newton`], with the
    /// unknowns `unknowns` doesn't hold pinned, and the factorization refactored from the
    /// previous iteration or round. `ybus` is the matrix `superset` was laid out for, with this
    /// model's values.
    #[allow(clippy::too_many_arguments)]
    fn newton_superset(
        &self,
        case: &Case,
        mut v: Vec<Complex<f64>>,
        mut delta: f64,
        sbus: &[Complex<f64>],
        unknowns: &Unknowns,
        options: AcOptions,
        ybus: &CsrMatrix<Complex<f64>>,
        superset: &mut SupersetJacobian,
    ) -> Result<Solved, PowerflowError> {
        let topology = &self.topology;
        let npvpq = unknowns.pv_pq.len();
        let nodes = 2 * v.len();
        let active = unknowns.active_nodes(v.len());
        let mut vm: Vec<f64> = v.iter().map(|value| value.norm()).collect();
        let mut va: Vec<f64> = v.iter().map(|value| value.arg()).collect();
        let (mut f, mut norm_f) = self.mismatch(&v, delta, sbus, unknowns);
        let mut iterations = 0;
        let mut full_factorizations = 0;
        let mut converged = norm_f < options.tolerance;
        while !converged && iterations < options.max_iterations {
            iterations += 1;
            superset.refill(ybus, &v, &active, unknowns.slack.as_ref());
            let singular = |node: usize| PowerflowError::SingularNetwork {
                bus_label: case.bus[topology.bus_rows[node / 2]].bus_label,
            };
            match superset.factor() {
                Ok(RefactorOutcome::Reused) => {}
                Ok(RefactorOutcome::Repivoted) => full_factorizations += 1,
                Err(SparseError::SingularMatrix { pivot }) => return Err(singular(pivot)),
                Err(err) => unreachable!("LU of a square Jacobian with a fixed pattern: {err}"),
            }
            // The mismatches at their nodes; pinned nodes keep a zero right-hand side
            let mut rhs = vec![0.0; nodes];
            for (k, &bus) in unknowns.pv_pq.iter().enumerate() {
                rhs[2 * bus] = -f[k];
            }
            for (k, &bus) in unknowns.pq.iter().enumerate() {
                rhs[2 * bus + 1] = -f[npvpq + k];
            }
            if let Some(slack) = &unknowns.slack {
                rhs[2 * slack.reference] = -f[npvpq + unknowns.pq.len()];
            }
            let dx = superset
                .lu
                .as_ref()
                .expect("factored above")
                .solve(&rhs)
                .expect("one entry per node");

            for &bus in &unknowns.pv_pq {
                va[bus] += dx[2 * bus];
            }
            for &bus in &unknowns.pq {
                vm[bus] += dx[2 * bus + 1];
            }
            if let Some(slack) = &unknowns.slack {
                delta += dx[2 * slack.reference];
            }
            for ((value, &magnitude), &angle) in v.iter_mut().zip(&vm).zip(&va) {
                *value = Complex::from_polar(magnitude, angle);
            }
            for ((value, magnitude), angle) in v.iter().zip(&mut vm).zip(&mut va) {
                *magnitude = value.norm();
                *angle = value.arg();
            }
            (f, norm_f) = self.mismatch(&v, delta, sbus, unknowns);
            converged = norm_f < options.tolerance;
        }
        if !converged {
            return Err(PowerflowError::NoConvergence {
                iterations,
                mismatch_pu: norm_f,
            });
        }
        Ok(Solved {
            v,
            delta,
            iterations,
            mismatch_pu: norm_f,
            full_factorizations,
        })
    }

    /// `fdpf` with `makeB`'s matrices, XB if `xb` and BX otherwise, from the starting voltages
    /// `v`.
    fn fast_decoupled(
        &self,
        case: &Case,
        mut v: Vec<Complex<f64>>,
        sbus: &[Complex<f64>],
        unknowns: &Unknowns,
        options: AcOptions,
        xb: bool,
    ) -> Result<Solved, PowerflowError> {
        let topology = &self.topology;
        let mut vm: Vec<f64> = v.iter().map(|value| value.norm()).collect();
        let mut va: Vec<f64> = v.iter().map(|value| value.arg()).collect();
        // A P half-iteration reads only the real mismatches, and a Q half-iteration only the
        //   reactive ones computed just before it
        let (mut p, _, mut norm) = self.decoupled_mismatch(&v, &vm, sbus, unknowns);
        if norm < options.tolerance {
            return Ok(Solved {
                v,
                delta: 0.0,
                iterations: 0,
                mismatch_pu: norm,
                full_factorizations: 0,
            });
        }

        // B′ over the PV and PQ buses, B″ over the PQ buses, each factored once
        let (b_p, b_pp) = self.make_b(case, xb)?;
        let factor = |matrix: &CsrMatrix<f64>, buses: &[usize]| {
            let reduced = matrix
                .select(buses, buses)
                .expect("bus indices are in range")
                .to_csc();
            reduced.lu().map_err(|err| match err {
                SparseError::SingularMatrix { pivot } => PowerflowError::SingularNetwork {
                    bus_label: case.bus[topology.bus_rows[buses[pivot]]].bus_label,
                },
                err => unreachable!("LU of a square matrix: {err}"),
            })
        };
        let lu_p = factor(&b_p, &unknowns.pv_pq)?;
        let lu_pp = factor(&b_pp, &unknowns.pq)?;

        let mut iterations = 0;
        while iterations < options.max_iterations {
            iterations += 1;
            // The P half-iteration: angles at PV and PQ buses
            let dva = lu_p.solve(&p).expect("one mismatch per unknown");
            for (&bus, d) in unknowns.pv_pq.iter().zip(dva) {
                va[bus] -= d;
            }
            for ((value, &magnitude), &angle) in v.iter_mut().zip(&vm).zip(&va) {
                *value = Complex::from_polar(magnitude, angle);
            }
            let (_, q, after_p) = self.decoupled_mismatch(&v, &vm, sbus, unknowns);
            norm = after_p;
            if norm < options.tolerance {
                break;
            }
            // The Q half-iteration: magnitudes at PQ buses
            let dvm = lu_pp.solve(&q).expect("one mismatch per unknown");
            for (&bus, d) in unknowns.pq.iter().zip(dvm) {
                vm[bus] -= d;
            }
            for ((value, &magnitude), &angle) in v.iter_mut().zip(&vm).zip(&va) {
                *value = Complex::from_polar(magnitude, angle);
            }
            let (next_p, _, after_q) = self.decoupled_mismatch(&v, &vm, sbus, unknowns);
            norm = after_q;
            if norm < options.tolerance {
                break;
            }
            p = next_p;
        }
        if norm >= options.tolerance {
            return Err(PowerflowError::NoConvergence {
                iterations,
                mismatch_pu: norm,
            });
        }
        Ok(Solved {
            v,
            delta: 0.0,
            iterations,
            mismatch_pu: norm,
            full_factorizations: 2,
        })
    }

    /// `fdpf`'s mismatches, `mis = (V ∘ conj(Ybus V) − Sbus) / Vm`: the real parts at PV and
    /// PQ buses, the imaginary parts at PQ buses, and the largest magnitude among them (both
    /// must fall below the tolerance, so their maximum must).
    fn decoupled_mismatch(
        &self,
        v: &[Complex<f64>],
        vm: &[f64],
        sbus: &[Complex<f64>],
        unknowns: &Unknowns,
    ) -> (Vec<f64>, Vec<f64>, f64) {
        let current = self.ybus.mul_vec(v).expect("one voltage per bus");
        let mis: Vec<Complex<f64>> = v
            .iter()
            .zip(&current)
            .zip(sbus)
            .zip(vm)
            .map(|(((&v, &i), &s), &vm)| (v * i.conj() - s) / vm)
            .collect();
        let p: Vec<f64> = unknowns.pv_pq.iter().map(|&bus| mis[bus].re).collect();
        let q: Vec<f64> = unknowns.pq.iter().map(|&bus| mis[bus].im).collect();
        let norm = p
            .iter()
            .chain(&q)
            .fold(0.0, |largest: f64, value| largest.max(value.abs()));
        (p, q, norm)
    }

    /// `makeB`'s B′ and B″ over all connected buses, as `−Im` of admittance matrices built with
    /// changed branch data. B′: line charging, bus shunts, magnetizing susceptance and taps
    /// removed (phase shifts kept), and for XB resistance too. B″: phase shifts removed, and for
    /// BX resistance too, with charging, magnetizing susceptance, taps and bus shunts kept. Returns `PowerflowError::ZeroReactance` for an
    /// in-service branch with `x = 0`.
    fn make_b(
        &self,
        case: &Case,
        xb: bool,
    ) -> Result<(CsrMatrix<f64>, CsrMatrix<f64>), PowerflowError> {
        let topology = &self.topology;
        let nb = topology.bus_rows.len();
        let nl = topology.branch_rows.len();
        let mut prime = Vec::with_capacity(4 * nl);
        let mut double_prime = Vec::with_capacity(4 * nl + nb);
        for (&row, &(f, t)) in topology.branch_rows.iter().zip(&topology.ends) {
            let branch = &case.branch[row];
            if branch.x == 0.0 {
                return Err(PowerflowError::ZeroReactance { row: row + 1 });
            }
            let r_prime = if xb { 0.0 } else { branch.r };
            let r_double_prime = if xb { branch.r } else { 0.0 };
            let stamps_prime = pi_stamps(r_prime, branch.x, 0.0, 1.0, branch.shift_deg);
            let mut stamps_double_prime = pi_stamps(
                r_double_prime,
                branch.x,
                branch.b,
                branch.effective_tap(),
                0.0,
            );
            // B″ keeps the shunts, so the magnetizing susceptance too, undivided by the tap
            stamps_double_prime[0] += Complex::new(0.0, branch.b_mag);
            for (matrix, stamps) in [
                (&mut prime, stamps_prime),
                (&mut double_prime, stamps_double_prime),
            ] {
                let [yff, yft, ytf, ytt] = stamps;
                matrix.extend([
                    (f, f, -yff.im),
                    (f, t, -yft.im),
                    (t, f, -ytf.im),
                    (t, t, -ytt.im),
                ]);
            }
        }
        let switched = case.switched_bs_mvar();
        double_prime.extend(topology.bus_rows.iter().enumerate().map(|(i, &row)| {
            let bs_mvar = match &switched {
                Some(switched) => case.bus[row].bs_mvar + switched[row],
                None => case.bus[row].bs_mvar,
            };
            (i, i, -bs_mvar / case.base_mva)
        }));
        let build =
            |triplets| CsrMatrix::from_triplets(nb, nb, triplets).expect("indices in range");
        Ok((build(prime), build(double_prime)))
    }

    /// `newtonpf`'s mismatch vector `[Re mis[pv]; Re mis[pq]; Im mis[pq]]`, with
    /// `mis = V ∘ conj(Ybus V) − Sbus`, and its infinity norm. With a distributed slack, each
    /// bus's weight times `delta` is taken from its real mismatch too, and the reference bus's
    /// real mismatch is appended.
    fn mismatch(
        &self,
        v: &[Complex<f64>],
        delta: f64,
        sbus: &[Complex<f64>],
        unknowns: &Unknowns,
    ) -> (Vec<f64>, f64) {
        let current = self.ybus.mul_vec(v).expect("one voltage per bus");
        let mut mis: Vec<Complex<f64>> = v
            .iter()
            .zip(&current)
            .zip(sbus)
            .map(|((&v, &i), &s)| v * i.conj() - s)
            .collect();
        if let Some(slack) = &unknowns.slack {
            for (value, &weight) in mis.iter_mut().zip(&slack.weights) {
                value.re -= weight * delta;
            }
        }
        let f: Vec<f64> = unknowns
            .pv_pq
            .iter()
            .map(|&bus| mis[bus].re)
            .chain(unknowns.pq.iter().map(|&bus| mis[bus].im))
            .chain(unknowns.slack.iter().map(|slack| mis[slack.reference].re))
            .collect();
        let norm = f
            .iter()
            .fold(0.0, |largest: f64, value| largest.max(value.abs()));
        (f, norm)
    }

    /// The Newton–Raphson Jacobian at the voltages `v` (complex, per unit, one per connected bus
    /// in internal order, as `bus_rows` lists them), in CSC form: the derivatives of the real
    /// power mismatch at PV and PQ buses and the reactive mismatch at PQ buses, with respect to
    /// the angles at PV and PQ buses and the magnitudes at PQ buses, in that order. Its pattern
    /// depends only on the topology. This is the matrix `solve` factors at each Newton iteration.
    ///
    /// Panics if `v` doesn't have one entry per connected bus, or if any has zero magnitude.
    pub fn jacobian(&self, v: &[Complex<f64>]) -> CscMatrix<f64> {
        assert_eq!(
            v.len(),
            self.topology.bus_rows.len(),
            "one voltage per connected bus"
        );
        let unknowns = Unknowns::from(&self.topology.roles());
        let mut assembly = JacobianAssembly::new(&self.ybus, &unknowns);
        assembly.refill(&self.ybus, v);
        assembly.jacobian
    }

    /// `pfsoln`'s results, indexed like the case's tables, for the bus `roles` the solve used.
    /// Its "on" generators are those at buses whose type in `case` isn't PQ.
    fn results(&self, case: &Case, roles: &Roles, solved: &Solved) -> AcSolution {
        let Solved {
            v,
            delta: _,
            iterations,
            mismatch_pu,
            full_factorizations,
        } = solved;
        let (iterations, mismatch_pu, full_factorizations) =
            (*iterations, *mismatch_pu, *full_factorizations);
        let topology = &self.topology;
        let base_mva = self.base_mva;
        let mut vm_pu: Vec<f64> = case.bus.iter().map(|bus| bus.vm_pu).collect();
        let mut va_deg: Vec<f64> = case.bus.iter().map(|bus| bus.va_deg).collect();
        for (&row, value) in topology.bus_rows.iter().zip(v) {
            vm_pu[row] = value.norm();
            va_deg[row] = value.arg() * 180.0 / PI;
        }

        // Generators: scheduled outputs for those in service at connected buses, zero for the
        //   rest, as runpf reports them
        let mut pg_mw = vec![0.0; case.generator.len()];
        let mut qg_mvar = vec![0.0; case.generator.len()];
        for &row in &topology.gen_rows {
            pg_mw[row] = case.generator[row].pg_mw;
            qg_mvar[row] = case.generator[row].qg_mvar;
        }
        // pfsoln's "on": in service at a bus whose case type isn't PQ
        let on: Vec<(usize, usize)> = topology
            .gen_rows
            .iter()
            .zip(&topology.gen_buses)
            .filter(|&(_, &bus)| case.bus[topology.bus_rows[bus]].bus_type != BusType::PQ)
            .map(|(&row, &bus)| (row, bus))
            .collect();
        let injection = |bus: usize| -> Complex<f64> {
            let row: Complex<f64> = self
                .ybus
                .outer(bus)
                .map(|(cols, values)| {
                    cols.iter()
                        .zip(values)
                        .fold(Complex::new(0.0, 0.0), |sum, (&j, &y)| sum + y * v[j])
                })
                .expect("bus indices are in range");
            v[bus] * row.conj()
        };
        let s_on: Vec<Complex<f64>> = on.iter().map(|&(_, bus)| injection(bus)).collect();
        for (&(row, bus), s) in on.iter().zip(&s_on) {
            let qd = case.bus[topology.bus_rows[bus]].qd_mvar;
            qg_mvar[row] = s.im * base_mva + qd;
        }
        if on.len() > 1 {
            share_reactive_power(case, &on, &mut qg_mvar);
        }
        // The slack: the first "on" generator at each reference bus takes up the difference
        for &reference in &roles.ref_buses {
            let at_bus: Vec<usize> = (0..on.len()).filter(|&k| on[k].1 == reference).collect();
            // None at a reference bus held at its reactive limits, which is PQ in `case`; the
            //   distributed slack that does that sets the real outputs itself
            let Some(&first) = at_bus.first() else {
                continue;
            };
            let pd = case.bus[topology.bus_rows[reference]].pd_mw;
            let others: f64 = at_bus[1..].iter().map(|&k| pg_mw[on[k].0]).sum();
            pg_mw[on[first].0] = s_on[first].re * base_mva + pd - others;
        }

        // Branch flows at both ends, zero for branches out of service or touching an isolated
        //   bus
        let nl = case.branch.len();
        let (mut pf_mw, mut qf_mvar, mut pt_mw, mut qt_mvar) =
            (vec![0.0; nl], vec![0.0; nl], vec![0.0; nl], vec![0.0; nl]);
        let i_from = self.yf.mul_vec(v).expect("one voltage per bus");
        let i_to = self.yt.mul_vec(v).expect("one voltage per bus");
        for (k, (&row, &(f, t))) in topology.branch_rows.iter().zip(&topology.ends).enumerate() {
            let sf = v[f] * i_from[k].conj() * base_mva;
            let st = v[t] * i_to[k].conj() * base_mva;
            (pf_mw[row], qf_mvar[row]) = (sf.re, sf.im);
            (pt_mw[row], qt_mvar[row]) = (st.re, st.im);
        }
        AcSolution {
            vm_pu,
            va_deg,
            pg_mw,
            qg_mvar,
            pf_mw,
            qf_mvar,
            pt_mw,
            qt_mvar,
            iterations,
            mismatch_pu,
            limited_generators: vec![],
            full_factorizations,
            delta_mw: None,
            imbalance_mw: 0.0,
            real_limited_generators: vec![],
            voltage_held: vec![],
        }
    }
}

impl From<&Roles> for Unknowns {
    fn from(roles: &Roles) -> Unknowns {
        Unknowns {
            pq: roles.pq_buses.clone(),
            pv_pq: roles.pv_pq(),
            slack: None,
        }
    }
}

impl Unknowns {
    /// The bus (internal index) whose angle (the first `pv_pq.len()` columns) or magnitude (the
    /// rest) Jacobian column `column` stands for, without a distributed slack.
    fn column_bus(&self, column: usize) -> usize {
        match self.pv_pq.get(column) {
            Some(&bus) => bus,
            None => self.pq[column - self.pv_pq.len()],
        }
    }

    /// Which nodes of a [`SupersetJacobian`] over `buses` buses these are.
    fn active_nodes(&self, buses: usize) -> Vec<bool> {
        let mut active = vec![false; 2 * buses];
        for &bus in &self.pv_pq {
            active[2 * bus] = true;
        }
        for &bus in &self.pq {
            active[2 * bus + 1] = true;
        }
        if let Some(slack) = &self.slack {
            active[2 * slack.reference] = true;
        }
        active
    }
}

/// Which derivative and part of it a Jacobian entry takes from its Ybus entry.
#[derive(Clone, Copy)]
enum Part {
    /// `Re dS/dVa`: the J11 block
    ReVa,
    /// `Re dS/dVm`: J12
    ReVm,
    /// `Im dS/dVa`: J21
    ImVa,
    /// `Im dS/dVm`: J22
    ImVm,
}

/// Where one Jacobian entry's value comes from: Ybus's entry at slot `slot`, in row `i` and
/// column `j`, and which part of which derivative of it.
#[derive(Clone, Copy)]
struct Source {
    slot: usize,
    i: usize,
    j: usize,
    part: Part,
}

/// `newtonpf`'s Jacobian, laid out once for a set of bus roles and refilled in place for each
/// voltage state, through an assembly map (`from_triplets_mapped`).
///
/// The Jacobian `[[Re dS/dVa[pvpq, pvpq], Re dS/dVm[pvpq, pq]], [Im dS/dVa[pq, pvpq],
/// Im dS/dVm[pq, pq]]]` takes each entry from one Ybus entry, since `dS/dVa` and `dS/dVm` have
/// Ybus's pattern (which includes its whole diagonal). Each Ybus entry `(i, j)` feeds up to one
/// position in each block, depending on whether `i` and `j` are PV or PQ buses, so the pattern
/// is the one `select` and stacking would give, stored zeros included.
///
/// It doesn't cover a distributed slack, which solves against a [`SupersetJacobian`].
struct JacobianAssembly {
    jacobian: CscMatrix<f64>,
    map: AssemblyMap<Csc>,
    sources: Vec<Source>,
    values: Vec<f64>,
}

impl JacobianAssembly {
    /// The layout of the Jacobian over `unknowns` for `ybus`'s pattern, with zero values.
    fn new(ybus: &CsrMatrix<Complex<f64>>, unknowns: &Unknowns) -> JacobianAssembly {
        let nb = ybus.shape().0;
        let npvpq = unknowns.pv_pq.len();
        // Each bus's position among the PV and PQ buses, and among the PQ buses
        let mut in_pvpq = vec![None; nb];
        for (k, &bus) in unknowns.pv_pq.iter().enumerate() {
            in_pvpq[bus] = Some(k);
        }
        let mut in_pq = vec![None; nb];
        for (k, &bus) in unknowns.pq.iter().enumerate() {
            in_pq[bus] = Some(k);
        }
        let n = npvpq + unknowns.pq.len();
        let mut positions = vec![];
        let mut sources = vec![];
        for i in 0..nb {
            let (cols, _) = ybus.outer(i).expect("rows are in range");
            let start = ybus.pointers()[i];
            for (offset, &j) in cols.iter().enumerate() {
                let slot = start + offset;
                let blocks = [
                    (in_pvpq[i], in_pvpq[j], Part::ReVa),
                    (in_pvpq[i], in_pq[j].map(|c| npvpq + c), Part::ReVm),
                    (in_pq[i].map(|r| npvpq + r), in_pvpq[j], Part::ImVa),
                    (
                        in_pq[i].map(|r| npvpq + r),
                        in_pq[j].map(|c| npvpq + c),
                        Part::ImVm,
                    ),
                ];
                for (row, col, part) in blocks {
                    if let (Some(row), Some(col)) = (row, col) {
                        positions.push((row, col, 0.0));
                        sources.push(Source { slot, i, j, part });
                    }
                }
            }
        }
        let values = vec![0.0; sources.len()];
        let (jacobian, map) = CscMatrix::from_triplets_mapped(n, n, positions)
            .expect("Jacobian positions are in range");
        JacobianAssembly {
            jacobian,
            map,
            sources,
            values,
        }
    }

    /// Refills the Jacobian's values at the voltages `v`, from the derivatives MATPOWER's
    /// `dSbus_dV` computes, as R. D. Zimmerman's MATPOWER Technical Note 2 (2010) derives them:
    /// `dS/dVa = j·diag(V)·conj(diag(I) − Ybus·diag(V))` and
    /// `dS/dVm = diag(V)·conj(Ybus·diag(V/|V|)) + conj(diag(I))·diag(V/|V|)`, with `I = Ybus V`,
    /// stacked as `[[Re dS/dVa[pvpq, pvpq], Re dS/dVm[pvpq, pq]], [Im dS/dVa[pq, pvpq],
    /// Im dS/dVm[pq, pq]]]`. Ybus stores its whole diagonal, so every iteration's Jacobian has
    /// the same pattern.
    ///
    /// `v` is the current Newton iterate: the complex voltage phasor `Vm·e^{jVa}` of every
    /// connected bus, in per unit and in the model's internal bus order (entry `i` is case bus
    /// row `bus_rows()[i]`), so it has one entry per row of Ybus. Every bus is included, the
    /// reference buses too, since their voltages enter `I = Ybus V`; `unknowns` picks the rows
    /// and columns that form the Jacobian. No magnitude may be zero, since `V/|V|` divides by
    /// it; a power flow iterate never reaches zero in practice.
    ///
    /// Each entry is computed with the operations the matrix-operation build (`try_sub`,
    /// `try_add`, `scale_rows`, `scale_cols`, `conj`) performs on it, so the values are bit for
    /// bit what it gives: for Ybus entry `y` at `(i, j)`, with `u = V/|V|`,
    /// `dVa = (V_i·j)·conj(0 − y·V_j)` off the diagonal and `(V_i·j)·conj(I_i − y·V_i)` on it, and
    /// `dVm = V_i·conj(y·u_j)` off the diagonal and `V_i·conj(y·u_i) + conj(I_i)·u_i` on it.
    fn refill(&mut self, ybus: &CsrMatrix<Complex<f64>>, v: &[Complex<f64>]) {
        let shapes_match_message = "v has one entry per bus, matching Ybus";
        let current = ybus.mul_vec(v).expect(shapes_match_message);
        let unit = unit_voltages(v);
        let y = ybus.values();
        for (value, source) in self.values.iter_mut().zip(&self.sources) {
            *value = source_value(source, y, v, &unit, &current);
        }
        self.jacobian
            .refill(&self.map, &self.values)
            .expect("the map was built for this Jacobian from these sources");
    }
}

/// `V/|V|` for each bus's voltage.
fn unit_voltages(v: &[Complex<f64>]) -> Vec<Complex<f64>> {
    v.iter().map(|value| value / value.norm()).collect()
}

/// One Jacobian entry's value, from its source: Ybus's values `y`, the voltages `v`, `unit`
/// their [`unit_voltages`], and the currents `I = Ybus V`, by the formulas of
/// [`JacobianAssembly::refill`].
fn source_value(
    source: &Source,
    y: &[Complex<f64>],
    v: &[Complex<f64>],
    unit: &[Complex<f64>],
    current: &[Complex<f64>],
) -> f64 {
    let zero = Complex::new(0.0, 0.0);
    let Source { slot, i, j, part } = *source;
    let entry = y[slot];
    let derivative = match part {
        Part::ReVa | Part::ImVa => {
            let inner = if i == j {
                current[i] - entry * v[i]
            } else {
                zero - entry * v[j]
            };
            (v[i] * Complex::i()) * inner.conj()
        }
        Part::ReVm | Part::ImVm => {
            let scaled = v[i] * (entry * unit[j]).conj();
            if i == j {
                scaled + current[i].conj() * unit[j]
            } else {
                scaled
            }
        }
    };
    match part {
        Part::ReVa | Part::ReVm => derivative.re,
        Part::ImVa | Part::ImVm => derivative.im,
    }
}

/// One Jacobian for every round of a limit loop, whose bus roles change from round to round:
/// `solve_with_limits`'s rounds after the first, and all of `solve_distributed`'s. It has an
/// angle unknown (node `2i`) and a magnitude unknown (node `2i + 1`) for every connected bus
/// `i`, joined wherever Ybus has an entry, so every round's Jacobian is a principal submatrix of
/// it. An unknown a round doesn't solve for (a PV bus's magnitude, a reference bus's angle and
/// magnitude) is pinned: its row and column are zero but for a 1 on the diagonal, and its
/// right-hand side is zero, so its update is exactly zero and the other unknowns solve the
/// round's own system. The pattern never changes, so the assembly, the ordering and the LU
/// analysis are made once, and each round refactors.
///
/// **A distributed slack** takes node `2r` of the reference bus `r`, whose angle is never
/// unknown: its row is that bus's real power balance, and its column `Δ`'s, minus each bus's
/// weight in its real power row. The column stores every bus's row, so any weights fit.
///
/// The column ordering is AMD on Ybus's pattern, each bus expanded to its angle and then its
/// magnitude: the ordering AMD would find on the superset, where each bus's two nodes form a
/// supervariable, for the cost of ordering Ybus. With a slack, the reference bus comes last,
/// `Δ` last of all, so its full column causes no fill in the others.
///
/// A clone shares the layout and has its own values and factors.
#[derive(Clone)]
struct SupersetJacobian {
    layout: Arc<SupersetLayout>,
    jacobian: CscMatrix<f64>,
    /// The values from the layout's sources, then the slack's column, one per bus
    values: Vec<f64>,
    /// The factorization, kept across iterations and rounds
    lu: Option<Lu<f64>>,
}

/// What a [`SupersetJacobian`] keeps whatever its values are.
struct SupersetLayout {
    map: AssemblyMap<Csc>,
    sources: Vec<Source>,
    /// Each source's row and column node, for pinning
    nodes: Vec<(usize, usize)>,
    symbolic: SymbolicLu,
}

impl SupersetJacobian {
    /// The layout for `ybus`'s pattern, with a distributed slack if `reference` gives the bus
    /// that fixes the angles.
    fn new(ybus: &CsrMatrix<Complex<f64>>, reference: Option<usize>) -> SupersetJacobian {
        let nb = ybus.shape().0;
        let slack_node = reference.map(|bus| 2 * bus);
        let mut positions = vec![];
        let mut sources = vec![];
        let mut nodes = vec![];
        for i in 0..nb {
            let (cols, _) = ybus.outer(i).expect("rows are in range");
            let start = ybus.pointers()[i];
            for (offset, &j) in cols.iter().enumerate() {
                let slot = start + offset;
                for (row, col, part) in [
                    (2 * i, 2 * j, Part::ReVa),
                    (2 * i, 2 * j + 1, Part::ReVm),
                    (2 * i + 1, 2 * j, Part::ImVa),
                    (2 * i + 1, 2 * j + 1, Part::ImVm),
                ] {
                    if Some(col) == slack_node {
                        continue;
                    }
                    positions.push((row, col, 0.0));
                    sources.push(Source { slot, i, j, part });
                    nodes.push((row, col));
                }
            }
        }
        if let Some(col) = slack_node {
            positions.extend((0..nb).map(|bus| (2 * bus, col, 0.0)));
        }
        let values = vec![0.0; positions.len()];
        let (jacobian, map) = CscMatrix::from_triplets_mapped(2 * nb, 2 * nb, positions)
            .expect("superset positions are in range");
        let mut order: Vec<usize> = ybus
            .ordering(Ordering::Amd)
            .expect("Ybus is square")
            .iter()
            .filter(|&&bus| Some(bus) != reference)
            .flat_map(|&bus| [2 * bus, 2 * bus + 1])
            .collect();
        order.extend(reference.iter().flat_map(|&bus| [2 * bus + 1, 2 * bus]));
        let symbolic = jacobian
            .analyze_lu_with_permutation(order)
            .expect("each bus's two nodes, once each");
        SupersetJacobian {
            layout: Arc::new(SupersetLayout {
                map,
                sources,
                nodes,
                symbolic,
            }),
            jacobian,
            values,
            lu: None,
        }
    }

    /// Refills the values at the voltages `v`, with the nodes not `active` pinned. `slack` is
    /// given if the layout has one, with the same reference bus.
    fn refill(
        &mut self,
        ybus: &CsrMatrix<Complex<f64>>,
        v: &[Complex<f64>],
        active: &[bool],
        slack: Option<&SlackUnknown>,
    ) {
        let current = ybus
            .mul_vec(v)
            .expect("v has one entry per bus, matching Ybus");
        let unit = unit_voltages(v);
        let y = ybus.values();
        let layout = &*self.layout;
        let (from_sources, column) = self.values.split_at_mut(layout.sources.len());
        for ((value, source), &(row, col)) in from_sources
            .iter_mut()
            .zip(&layout.sources)
            .zip(&layout.nodes)
        {
            *value = if active[row] && active[col] {
                source_value(source, y, v, &unit, &current)
            } else if row == col {
                1.0
            } else {
                0.0
            };
        }
        let weights = slack.map_or(&[][..], |slack| &slack.weights);
        assert_eq!(column.len(), weights.len(), "a slack if the layout has one");
        // A pinned real power row would need its weight zeroed, but only the angles of PV and PQ
        //   buses and the slack's node have one, and with a slack all of them are active
        for (value, weight) in column.iter_mut().zip(weights) {
            *value = -weight;
        }
        self.jacobian
            .refill(&layout.map, &self.values)
            .expect("the map was built for this Jacobian from these sources");
    }

    /// Factors the values last refilled, with the last factorization's pivots while they stay
    /// acceptable; `Repivoted` if it pivoted afresh, as the first time.
    fn factor(&mut self) -> Result<RefactorOutcome, SparseError> {
        match self.lu.as_mut() {
            Some(lu) => lu.refactor(&self.jacobian),
            None => {
                let symbolic = &self.layout.symbolic;
                self.lu = Some(symbolic.factor(&self.jacobian, LuOptions::default())?);
                Ok(RefactorOutcome::Repivoted)
            }
        }
    }
}

/// A base case's Jacobian, for the distributed-slack solves of the same network with elements
/// out of service (`scopf::response`): the layout over the base network, and its factors at the
/// base case's voltages, whose pivots each solve starts with. Every solve copies the base's
/// factors, never another solve's, so its result doesn't depend on which came before it.
pub(crate) struct BaseJacobian {
    model: AcModel,
    reference: usize,
    superset: SupersetJacobian,
}

impl BaseJacobian {
    /// Lays out and factors the Jacobian of `case`, with every generator in service weighted. If
    /// it can't be factored, solves start with the layout alone.
    ///
    /// Returns [`AcModel::new`]'s errors.
    pub(crate) fn new(case: &Case) -> Result<BaseJacobian, PowerflowError> {
        let model = AcModel::new(case)?;
        let roles = model.one_reference();
        let reference = roles.ref_buses[0];
        let mut superset = SupersetJacobian::new(&model.ybus, Some(reference));
        let mut weights = vec![0.0; model.topology.bus_rows.len()];
        for &bus in &model.topology.gen_buses {
            weights[bus] = 1.0;
        }
        let mut unknowns = Unknowns::from(&roles);
        unknowns.slack = Some(SlackUnknown { reference, weights });
        let v = model.start(case, &roles);
        let active = unknowns.active_nodes(v.len());
        superset.refill(&model.ybus, &v, &active, unknowns.slack.as_ref());
        if superset.factor().is_err() {
            superset.lu = None;
        }
        Ok(BaseJacobian {
            model,
            reference,
            superset,
        })
    }

    /// A copy of the Jacobian to solve `model`, built from `case`, whose angles `reference`
    /// fixes, and the base's Ybus with `case`'s values: a branch `case` has out of service keeps
    /// its positions, as exact zeros.
    ///
    /// `None` if the base doesn't cover `model`: other connected buses, another reference, or a
    /// branch in service that the base doesn't have.
    fn start(
        &self,
        model: &AcModel,
        case: &Case,
        reference: usize,
    ) -> Option<(CsrMatrix<Complex<f64>>, SupersetJacobian)> {
        let (base, ours) = (&self.model.topology, &model.topology);
        if self.reference != reference || base.bus_rows != ours.bus_rows {
            return None;
        }
        // Each of the model's branches among the base's, both in case order
        let mut kept = vec![false; base.branch_rows.len()];
        let mut k = 0;
        for (row, ends) in ours.branch_rows.iter().zip(&ours.ends) {
            k += base.branch_rows[k..]
                .iter()
                .position(|other| other == row)?;
            if base.ends[k] != *ends {
                return None;
            }
            kept[k] = true;
        }
        let mut stamps = stamps(case, &base.bus_rows, &base.branch_rows, true);
        for k in (0..kept.len()).filter(|&k| !kept[k]) {
            stamps.ybus[4 * k..4 * k + 4].fill(Complex::new(0.0, 0.0));
        }
        let mut ybus = self.model.ybus.clone();
        ybus.refill(&self.model.ybus_map, &stamps.ybus)
            .expect("the map was built for this matrix from the same stamp list");
        Some((ybus, self.superset.clone()))
    }
}

/// `pfsoln`'s sharing of each bus's reactive output among its "on" generators (in service at a
/// REF or PV bus), when there is more than one such generator in the system. `qg_mvar` holds
/// each one's bus total on entry.
///
/// Each generator first gets an equal share. Infinite limits are replaced by a bound `M`: the
/// generator's share plus its finite limits' magnitudes, summed over the generators at its bus.
/// Then each generator gets its minimum plus the same fraction of its range, the fraction that
/// puts the bus's total where it should be. At a bus whose total range is zero (within
/// `10 ε`), the excess over the minimum is split equally.
fn share_reactive_power(case: &Case, on: &[(usize, usize)], qg_mvar: &mut [f64]) {
    let mut count_at: std::collections::HashMap<usize, f64> = std::collections::HashMap::new();
    for &(_, bus) in on {
        *count_at.entry(bus).or_default() += 1.0;
    }
    let share: Vec<f64> = on
        .iter()
        .map(|&(row, bus)| qg_mvar[row] / count_at[&bus])
        .collect();
    let finite_magnitude = |limit: f64| {
        if limit.is_infinite() {
            0.0
        } else {
            limit.abs()
        }
    };
    let mut bound_at: std::collections::HashMap<usize, f64> = std::collections::HashMap::new();
    for (k, &(row, bus)) in on.iter().enumerate() {
        let generator = &case.generator[row];
        *bound_at.entry(bus).or_default() += share[k].abs()
            + finite_magnitude(generator.qmax_mvar)
            + finite_magnitude(generator.qmin_mvar);
    }
    let limit = |value: f64, bus: usize| {
        if value == f64::INFINITY {
            bound_at[&bus]
        } else if value == f64::NEG_INFINITY {
            -bound_at[&bus]
        } else {
            value
        }
    };
    let (qmin, qmax): (Vec<f64>, Vec<f64>) = on
        .iter()
        .map(|&(row, bus)| {
            let generator = &case.generator[row];
            (
                limit(generator.qmin_mvar, bus),
                limit(generator.qmax_mvar, bus),
            )
        })
        .unzip();
    let mut total: std::collections::HashMap<usize, (f64, f64, f64)> =
        std::collections::HashMap::new();
    for (k, &(_, bus)) in on.iter().enumerate() {
        let entry = total.entry(bus).or_default();
        entry.0 += share[k];
        entry.1 += qmin[k];
        entry.2 += qmax[k];
    }
    for (k, &(row, bus)) in on.iter().enumerate() {
        let (q_total, q_min, q_max) = total[&bus];
        qg_mvar[row] = if (q_min - q_max).abs() < 10.0 * f64::EPSILON {
            qmin[k] + (q_total - q_min) / count_at[&bus]
        } else {
            qmin[k] + (q_total - q_min) / (q_max - q_min + f64::EPSILON) * (qmax[k] - qmin[k])
        };
    }
}

/// The solved angle (degrees) of internal bus `bus`.
fn va_at(solution: &AcSolution, topology: &Topology, bus: usize) -> f64 {
    solution.va_deg[topology.bus_rows[bus]]
}

/// Runs an AC power flow on `case` with MATPOWER's default options (Newton's method); see
/// [`ac_power_flow_with_options`].
pub fn ac_power_flow(case: &Case) -> Result<AcSolution, PowerflowError> {
    ac_power_flow_with_options(case, &AcOptions::default())
}

/// Runs an AC power flow on `case` with `options`: [`AcModel::new`] followed by
/// [`AcModel::solve`], with their errors.
pub fn ac_power_flow_with_options(
    case: &Case,
    options: &AcOptions,
) -> Result<AcSolution, PowerflowError> {
    AcModel::new(case)?.solve(case, options)
}

/// Solves the AC power flow of `case` with the slack distributed over its generators by
/// `slack`'s weights. Builds an [`AcModel`] and calls [`AcModel::solve_distributed`].
pub fn ac_power_flow_distributed(
    case: &Case,
    options: &AcOptions,
    slack: &DistributedSlack,
) -> Result<AcSolution, PowerflowError> {
    AcModel::new(case)?.solve_distributed(case, options, slack)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A three-bus triangle: reference, PV and PQ, so every block of the Jacobian is used
    fn triangle() -> Case {
        let text = "function mpc = t\nmpc.version = '2';\nmpc.baseMVA = 100;\nmpc.bus = [\n\
            1 3 0 0 0 0 1 1 0 135 1 1.1 0.9;\n2 2 20 5 0 0 1 1 0 135 1 1.1 0.9;\n\
            3 1 40 15 0 8 1 1 0 135 1 1.1 0.9;\n];\nmpc.gen = [\n\
            1 0 0 100 -100 1.03 100 1 1000 0 0 0 0 0 0 0 0 0 0 0 0;\n\
            2 30 0 50 -50 1.01 100 1 1000 0 0 0 0 0 0 0 0 0 0 0 0;\n];\nmpc.branch = [\n\
            1 2 0.02 0.06 0.03 0 0 0 0 0 1 -360 360;\n2 3 0.03 0.09 0.02 0 0 0 0 0 1 -360 360;\n\
            1 3 0.01 0.05 0.02 0 0 0 0.98 2 1 -360 360;\n];\n";
        Case::parse(text).unwrap()
    }

    #[test]
    fn a_refill_equals_a_fresh_assembly() {
        let case = triangle();
        let model = AcModel::new(&case).unwrap();
        let unknowns = Unknowns::from(&model.topology.roles());
        let first: Vec<Complex<f64>> = (0..3)
            .map(|k| Complex::from_polar(1.0 + 0.01 * k as f64, -0.05 * k as f64))
            .collect();
        let second: Vec<Complex<f64>> = (0..3)
            .map(|k| Complex::from_polar(0.97 - 0.02 * k as f64, 0.03 * k as f64))
            .collect();
        let mut reused = JacobianAssembly::new(&model.ybus, &unknowns);
        reused.refill(&model.ybus, &first);
        reused.refill(&model.ybus, &second);
        let mut fresh = JacobianAssembly::new(&model.ybus, &unknowns);
        fresh.refill(&model.ybus, &second);
        assert_eq!(reused.jacobian.pointers(), fresh.jacobian.pointers());
        assert_eq!(reused.jacobian.indices(), fresh.jacobian.indices());
        let bits = |m: &CscMatrix<f64>| m.values().iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&reused.jacobian), bits(&fresh.jacobian));
        assert_eq!(
            reused.jacobian.shape(),
            (3, 3),
            "PV and PQ angles, PQ magnitude"
        );
    }

    #[test]
    fn the_distributed_slack_s_row_and_column_match_finite_differences() {
        let case = triangle();
        let model = AcModel::new(&case).unwrap();
        let roles = model.topology.roles();
        let mut unknowns = Unknowns::from(&roles);
        // Weighted at the reference and the PV bus, so Δ's column has both kinds of entry
        unknowns.slack = Some(SlackUnknown {
            reference: roles.ref_buses[0],
            weights: vec![0.6, 0.4, 0.0],
        });
        let (npvpq, n) = (
            unknowns.pv_pq.len(),
            unknowns.pv_pq.len() + unknowns.pq.len() + 1,
        );
        let sbus = model.sbus_pu(&case);
        let base: Vec<Complex<f64>> = (0..3)
            .map(|k| Complex::from_polar(1.0 + 0.01 * k as f64, -0.05 * k as f64))
            .collect();
        let voltages = |x: &[f64]| {
            let mut vm: Vec<f64> = base.iter().map(|value| value.norm()).collect();
            let mut va: Vec<f64> = base.iter().map(|value| value.arg()).collect();
            for (k, &bus) in unknowns.pv_pq.iter().enumerate() {
                va[bus] = x[k];
            }
            for (k, &bus) in unknowns.pq.iter().enumerate() {
                vm[bus] = x[npvpq + k];
            }
            vm.iter()
                .zip(&va)
                .map(|(&m, &a)| Complex::from_polar(m, a))
                .collect::<Vec<_>>()
        };
        let mismatch = |x: &[f64]| model.mismatch(&voltages(x), x[n - 1], &sbus, &unknowns).0;
        let x: Vec<f64> = vec![-0.05, -0.1, 1.02, 0.07];
        assert_eq!(x.len(), n);
        let mut superset = SupersetJacobian::new(&model.ybus, Some(roles.ref_buses[0]));
        superset.refill(
            &model.ybus,
            &voltages(&x),
            &unknowns.active_nodes(3),
            unknowns.slack.as_ref(),
        );
        // The unknowns' nodes, in the mismatch's order: the angles, the magnitude, and Δ in the
        //   reference's angle's place
        let mut nodes: Vec<usize> = unknowns.pv_pq.iter().map(|&bus| 2 * bus).collect();
        nodes.extend(unknowns.pq.iter().map(|&bus| 2 * bus + 1));
        nodes.push(2 * roles.ref_buses[0]);
        let mut dense = vec![vec![0.0; n]; n];
        for (row, col, value) in superset.jacobian.select(&nodes, &nodes).unwrap().iter() {
            dense[row][col] = value;
        }
        let h = 1e-6;
        for col in 0..n {
            let (mut up, mut down) = (x.clone(), x.clone());
            up[col] += h;
            down[col] -= h;
            let (fu, fd) = (mismatch(&up), mismatch(&down));
            for row in 0..n {
                let numeric = (fu[row] - fd[row]) / (2.0 * h);
                assert!(
                    (dense[row][col] - numeric).abs() <= 1e-6 * numeric.abs().max(1.0),
                    "({row}, {col}): {} against {numeric}",
                    dense[row][col]
                );
            }
        }
        // Δ's column is minus the weights, in the reference's and the PV bus's real rows
        assert_eq!(dense[n - 1][n - 1], -0.6);
        assert_eq!(dense[0][n - 1], -0.4);
        assert_eq!(dense[1][n - 1], 0.0);
    }

    /// Every generator's weight 1, and the options a contingency's response solves with
    fn shared_slack(case: &Case) -> (DistributedSlack, AcOptions) {
        let options = AcOptions {
            reactive_limits: ReactiveLimits::TwoWay,
            ..AcOptions::default()
        };
        (
            DistributedSlack::new(vec![1.0; case.generator.len()]),
            options,
        )
    }

    fn assert_close(ours: &AcSolution, theirs: &AcSolution) {
        for (a, b) in [
            (&ours.vm_pu, &theirs.vm_pu),
            (&ours.va_deg, &theirs.va_deg),
            (&ours.pg_mw, &theirs.pg_mw),
            (&ours.qg_mvar, &theirs.qg_mvar),
            (&ours.pf_mw, &theirs.pf_mw),
        ] {
            for (a, b) in a.iter().zip(b) {
                assert!((a - b).abs() < 1e-9, "{a} against {b}");
            }
        }
        assert_eq!(ours.iterations, theirs.iterations);
    }

    #[test]
    fn a_branch_out_of_service_is_zero_in_the_base_s_jacobian() {
        let case = triangle();
        let base = BaseJacobian::new(&case).unwrap();
        let v: Vec<Complex<f64>> = (0..3)
            .map(|k| Complex::from_polar(1.0 + 0.01 * k as f64, -0.05 * k as f64))
            .collect();
        for branch in 0..3 {
            let mut outage = case.clone();
            outage.branch[branch].status = false;
            let model = AcModel::new(&outage).unwrap();
            let (ybus, mut shared) = base.start(&model, &outage, 0).unwrap();
            // The base's positions, with the outaged network's values bit for bit
            assert_eq!(ybus.values().len(), 9);
            assert_eq!(model.ybus.values().len(), 7);
            let mut dense = [[Complex::new(0.0, 0.0); 3]; 3];
            for (i, j, value) in model.ybus.iter() {
                dense[i][j] = value;
            }
            for (i, j, value) in ybus.iter() {
                assert_eq!(value, dense[i][j], "branch {branch}, ({i}, {j})");
            }
            // And so the Jacobian its own layout gives
            let mut unknowns = Unknowns::from(&model.topology.roles());
            unknowns.slack = Some(SlackUnknown {
                reference: 0,
                weights: vec![0.6, 0.4, 0.0],
            });
            let mut own = SupersetJacobian::new(&model.ybus, Some(0));
            let active = unknowns.active_nodes(3);
            own.refill(&model.ybus, &v, &active, unknowns.slack.as_ref());
            shared.refill(&ybus, &v, &active, unknowns.slack.as_ref());
            let dense = |jacobian: &CscMatrix<f64>| {
                let mut dense = [[0.0; 6]; 6];
                for (i, j, value) in jacobian.iter() {
                    dense[i][j] = value;
                }
                dense
            };
            assert_eq!(dense(&shared.jacobian), dense(&own.jacobian));

            let (slack, options) = shared_slack(&outage);
            let from_base = model
                .solve_distributed_from(&outage, &options, &slack, Some(&base))
                .unwrap();
            let alone = model.solve_distributed(&outage, &options, &slack).unwrap();
            assert_close(&from_base, &alone);
            // The base's pivots serve, where its own layout has to factor first
            assert_eq!(from_base.full_factorizations, 0);
            assert_eq!(alone.full_factorizations, 1);
        }
    }

    #[test]
    fn a_base_that_does_not_cover_the_network_is_not_used() {
        let case = triangle();
        let base = BaseJacobian::new(&case).unwrap();
        let covers = |base: &BaseJacobian, case: &Case| {
            let model = AcModel::new(case).unwrap();
            let reference = model.one_reference().ref_buses[0];
            let covers = base.start(&model, case, reference).is_some();
            // Either way it's solved
            let (slack, options) = shared_slack(case);
            assert_close(
                &model
                    .solve_distributed_from(case, &options, &slack, Some(base))
                    .unwrap(),
                &model.solve_distributed(case, &options, &slack).unwrap(),
            );
            covers
        };
        assert!(covers(&base, &case));
        // The reference moves to bus 2 with bus 1's generator out
        let mut moved = case.clone();
        moved.generator[0].status = false;
        assert!(!covers(&base, &moved));
        // Bus 3 isolated
        let mut isolated = case.clone();
        isolated.bus[2].bus_type = BusType::Isolated;
        assert!(!covers(&base, &isolated));
        // A branch in service that the base has out
        let mut fewer = case.clone();
        fewer.branch[1].status = false;
        assert!(!covers(&BaseJacobian::new(&fewer).unwrap(), &case));
        // A branch between other buses
        let mut rewired = case.clone();
        rewired.branch[1].to_label = 1;
        assert!(!covers(&base, &rewired));
    }

    #[test]
    fn pivots_the_base_chose_are_chosen_again_where_they_no_longer_serve() {
        // The base's series impedances are nearly all resistance, and the case's nearly all
        //   reactance, so the angles' and magnitudes' entries swap in size
        let case = triangle();
        let mut resistive = case.clone();
        for branch in &mut resistive.branch {
            (branch.r, branch.x) = (branch.x, 1e-6);
        }
        let mut reactive = case.clone();
        for branch in &mut reactive.branch {
            branch.r = 0.0;
        }
        let base = BaseJacobian::new(&resistive).unwrap();
        let model = AcModel::new(&reactive).unwrap();
        let (slack, options) = shared_slack(&reactive);
        let from_base = model
            .solve_distributed_from(&reactive, &options, &slack, Some(&base))
            .unwrap();
        assert!(from_base.full_factorizations > 0);
        assert_close(
            &from_base,
            &model
                .solve_distributed(&reactive, &options, &slack)
                .unwrap(),
        );
    }

    #[test]
    fn the_superset_restricted_to_a_rounds_unknowns_is_its_jacobian() {
        // Four buses: reference, two PV and a PQ, with each set of roles a limit loop can
        //   reach from them: the superset, with the other unknowns pinned and restricted to the
        //   round's own, must be that round's Jacobian bit for bit
        let text = "function mpc = t\nmpc.version = '2';\nmpc.baseMVA = 100;\nmpc.bus = [\n\
            1 3 0 0 0 0 1 1 0 135 1 1.1 0.9;\n2 2 20 5 0 0 1 1 0 135 1 1.1 0.9;\n\
            3 2 40 15 0 8 1 1 0 135 1 1.1 0.9;\n4 1 30 10 0 0 1 1 0 135 1 1.1 0.9;\n];\n\
            mpc.gen = [\n1 0 0 100 -100 1.03 100 1 1000 0 0 0 0 0 0 0 0 0 0 0 0;\n\
            2 30 0 50 -50 1.01 100 1 1000 0 0 0 0 0 0 0 0 0 0 0 0;\n\
            3 20 0 50 -50 1.02 100 1 1000 0 0 0 0 0 0 0 0 0 0 0 0;\n];\nmpc.branch = [\n\
            1 2 0.02 0.06 0.03 0 0 0 0 0 1 -360 360;\n2 3 0.03 0.09 0.02 0 0 0 0 0 1 -360 360;\n\
            3 4 0.01 0.05 0.02 0 0 0 0.98 2 1 -360 360;\n4 1 0.02 0.07 0.01 0 0 0 0 0 1 -360 360;\n];\n";
        let case = Case::parse(text).unwrap();
        let model = AcModel::new(&case).unwrap();
        let v: Vec<Complex<f64>> = (0..4)
            .map(|k| Complex::from_polar(1.0 - 0.01 * k as f64, -0.04 * k as f64))
            .collect();
        let mut superset = SupersetJacobian::new(&model.ybus, None);
        for (pv, pq) in [
            (vec![1, 2], vec![3]),
            (vec![2], vec![1, 3]),
            (vec![1], vec![2, 3]),
            (vec![], vec![1, 2, 3]),
        ] {
            let unknowns = Unknowns {
                pv_pq: pv.iter().chain(&pq).copied().collect(),
                pq,
                slack: None,
            };
            let mut own = JacobianAssembly::new(&model.ybus, &unknowns);
            own.refill(&model.ybus, &v);
            let active = unknowns.active_nodes(4);
            let mut order: Vec<usize> = unknowns.pv_pq.iter().map(|&bus| 2 * bus).collect();
            order.extend(unknowns.pq.iter().map(|&bus| 2 * bus + 1));
            superset.refill(&model.ybus, &v, &active, None);
            let restricted = superset.jacobian.select(&order, &order).unwrap();
            assert_eq!(restricted.pointers(), own.jacobian.pointers());
            assert_eq!(restricted.indices(), own.jacobian.indices());
            let bits =
                |m: &CscMatrix<f64>| m.values().iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&restricted), bits(&own.jacobian));
            // The pinned nodes: zero rows and columns but a unit diagonal
            for node in (0..8).filter(|&node| !active[node]) {
                for (row, col, value) in superset.jacobian.iter() {
                    if row == node || col == node {
                        assert_eq!(value, if row == col { 1.0 } else { 0.0 });
                    }
                }
            }
        }
    }
}
