//! The DC optimal power flow, computed as MATPOWER's `rundcopf` computes it with MIPS.
//!
//! The model follows MATPOWER 8.1's `opf_setup` for the DC case, after `ext2int` (isolated
//! buses, and generators and branches that are out of service or touch one, are left out):
//!
//! - **Variables** `x = [Va, Pg, y, s]`: the connected buses' angles (rad), the in-service
//!   generators' outputs (p.u.), and one helper variable per piecewise linear cost. Every bus of
//!   type REF has its angle fixed at the case's by equal bounds (with no `bustypes`: a REF bus
//!   needs no generator here), and each output is bounded by `Pmin` and `Pmax`. Then, not
//!   MATPOWER's, `s`, the soft limits' slacks, none by default: one per block of each soft
//!   limit's [`Penalty`] and direction, each between 0 and its block's size
//!   ([`DcOpfOptions::soft_limits`]), then the soft constraints' of the caller's, likewise.
//! - **Linear constraints,** in `opf_setup`'s order:
//!   - `Pmis`: the power balance `B Va − Cg Pg = −(Pd + Gs)/baseMVA − Pbusinj`, one row per
//!     bus. Under a soft balance, plus the bus's surplus slacks less its shortfall slacks.
//!   - `Pf`: the flow limits `−(rate_a/baseMVA + Pfinj) ≤ Bf Va ≤ rate_a/baseMVA − Pfinj`, on the
//!     branches with `0 < |rate_a| < 1e10` (MATPOWER tests `rate_a ≠ 0`). Under soft flow
//!     limits, less the branch's slacks above its rating, plus those below its negative.
//!   - `ang`: `makeAang`'s angle difference limits
//!   - `ycon`: `makeAy`'s segment constraints, `mⱼ Pg − y ≤ bⱼ`
//!   - then, not MATPOWER's: the caller's constraints ([`DcOpfOptions::constraints`]), each
//!     `l ≤ a·x ≤ u` in the case's units, scaled by `1/baseMVA` as a power is, less its slacks
//!     above `u` plus those below `l` when it's soft. They're MATPOWER's `mpc.A`, `mpc.l`,
//!     `mpc.u` (its `'usr'` rows), but in MW and degrees and on the case's rows.
//!   - then, not MATPOWER's: the ties of identical generators' outputs, `Pg_i − Pg_lead = 0`,
//!     unless the options' `identical_generators` is
//!     [`IdenticalGenerators::Independent`] (see [`crate::opf::ties`])
//! - **Objective:** `½ Pgᵀ diag(Q) Pg + cᵀ Pg + Σ y`, from [`OpfCosts`], plus each soft limit
//!   slack at its block's price; the constant terms are
//!   added to the objective afterwards, as MATPOWER's `opt_model.solve` does, so MIPS never sees
//!   them.
//!
//! It is solved by [`qps_mips`] from `dcopf_solver`'s starting point, with MATPOWER's MIPS
//! options for the OPF (`feastol` = `opf.violation` = 5e-6, the rest MIPS's defaults), or, if
//! the options choose it, by [`qps_mehrotra`] from the same point with the same `feastol`. The
//! results and multipliers are mapped back to the case as `dcopf_solver` and `opf` map them.
//!
//! [`qps_mips`]: ybus_ipm::mips::qps_mips
//! [`qps_mehrotra`]: ybus_ipm::mehrotra::qps_mehrotra

use std::f64::consts::PI;

use ybus_ipm::kkt::{KktFactorization, KktOrdering};
use ybus_ipm::mehrotra::{qps_mehrotra_from, MehrotraOptions};
use ybus_ipm::mips::{qps_mips_from, MipsOptions};
use ybus_ipm::problem::{Constraints, QuadraticProblem};
use ybus_ipm::solution::{kkt_residuals, KktResiduals, Solution, Status};
use ybus_sparse::compressed_matrix::CsrMatrix;

use crate::case::Case;
use crate::dc::Bdc;
use crate::opf::ac::{Penalty, SoftLimits};
use crate::opf::cost::OpfCosts;
use crate::opf::ties::ties;
use crate::opf::{
    helper_start, per_degree, reference_buses, solve_with_fallback, starting_point, tie_rows,
    IdenticalGenerators, Key, Layout, LinearRows, OpfSolver, OpfStart, WarmStart,
};
use crate::powerflow_error::PowerflowError;
use crate::topology::{Network, Signature};

/// The DC optimal power flow's options.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DcOpfOptions {
    /// The solver and its options. The default is MATPOWER's for the OPF: MIPS, with its
    /// defaults but `feastol` set to `opf.violation`, 5e-6.
    pub solver: OpfSolver,
    /// Whether identical generators' outputs are tied equal ([`IdenticalGenerators::Tied`],
    /// the default) or left as MATPOWER leaves them (see [`crate::opf::ties`])
    pub identical_generators: IdenticalGenerators,
    /// The solver a solve falls back to when `solver` ends without converging, started cold
    /// whatever the first solve's start, or `None` to report the failure as it is. The default
    /// is the predictor-corrector method, as [`DcOpfOptions::mehrotra`] sets it, which
    /// converged on every case MIPS did and more, so a solve MIPS converges on stays
    /// MATPOWER's, bit for bit (`docs/ScopfChecklist.md`, phase S1). The solution keeps the
    /// first attempt ([`DcOpfSolution::first_attempt`]). `mehrotra()` sets `None`.
    pub fallback: Option<OpfSolver>,
    /// Which limits may be violated at a price, and their prices: the AC OPF's [`SoftLimits`],
    /// of which the DC OPF takes the real power balance and the flow limits (in MW) and
    /// refuses a reactive balance. None by default. They decide the model's structure, so a
    /// kept model is built for them ([`DcOpfModel::with_options`]).
    ///
    /// Large prices need the objective scaled: [`DcOpfOptions::with_soft_limits`] scales it.
    pub soft_limits: SoftLimits,
    /// Linear constraints of the caller's on the angles and outputs, as MATPOWER's `mpc.A`,
    /// `mpc.l` and `mpc.u`, each hard or soft. None by default. Their number and each one's
    /// number of blocks decide the model's structure, so a kept model is built for them
    /// ([`DcOpfModel::with_options`]); their terms, bounds and prices are read on each solve.
    /// The solution reports each one's value, multipliers and violation, in order.
    pub constraints: Vec<LinearConstraint>,
}

impl Default for DcOpfOptions {
    fn default() -> Self {
        let mut mips = MipsOptions::default();
        mips.feastol = 5e-6;
        DcOpfOptions {
            solver: OpfSolver::Mips(mips),
            identical_generators: IdenticalGenerators::Tied,
            fallback: Some(DcOpfOptions::mehrotra().solver),
            soft_limits: SoftLimits::default(),
            constraints: Vec::new(),
        }
    }
}

impl DcOpfOptions {
    /// The predictor-corrector method with MATPOWER's OPF settings: its defaults, but `feastol`
    /// 5e-6, as MIPS runs by default, and the KKT matrix factored by the pivoted LDLᵀ
    /// (`KktFactorization::Ldlt`, without the inertia correction). With the LDLᵀ's bookkeeping
    /// kept with its analysis and its fronts amalgamated, it met phase O3's bar wherever LU did on
    /// every MATPOWER case with costs, with the same outcomes and iterations, 1.15× faster in the
    /// median and 3.14× in total (`docs/benchmarks/ldlt-amalgamation-2026-11-08.md`).
    ///
    /// The LDLᵀ orders the KKT matrix by the matched ordering (`KktOrdering::Matched`), which
    /// met the rule set before its survey: O3's bar wherever AMD met it, the same outcomes on
    /// every case, and 1.14× faster in the median, 1.27× in total
    /// (`docs/benchmarks/kkt-ordering-2026-11-17.md`).
    pub fn mehrotra() -> Self {
        let mut mehrotra = MehrotraOptions::default();
        mehrotra.feastol = 5e-6;
        mehrotra.kkt_factorization = KktFactorization::Ldlt;
        mehrotra.kkt_ordering = KktOrdering::Matched;
        DcOpfOptions {
            solver: OpfSolver::Mehrotra(mehrotra),
            identical_generators: IdenticalGenerators::Tied,
            fallback: None,
            soft_limits: SoftLimits::default(),
            constraints: Vec::new(),
        }
    }

    /// The default options with soft limits `soft_limits`, and the objective scaled by
    /// `cost_mult` = 1e-4 in both solvers, as the AC OPF scales it by default
    /// ([`AcOpfOptions::default`](crate::opf::ac::AcOpfOptions)).
    ///
    /// Unscaled, a price as large as the GO Competition's Table 50's last, 1e6 $/MW-hr, defeats
    /// both solvers: on MATPOWER's case30 with Table 50's blocks on each bus's balance, MIPS
    /// and the predictor-corrector both fail numerically on their first step, and both converge
    /// scaled, to the hard OPF's objective. The default options keep MATPOWER's unscaled QP.
    pub fn with_soft_limits(soft_limits: SoftLimits) -> Self {
        let mut options = DcOpfOptions::default();
        for solver in [Some(&mut options.solver), options.fallback.as_mut()]
            .into_iter()
            .flatten()
        {
            match solver {
                OpfSolver::Mips(mips) => mips.cost_mult = SOFT_COST_MULT,
                OpfSolver::Mehrotra(mehrotra) => mehrotra.cost_mult = SOFT_COST_MULT,
            }
        }
        options.soft_limits = soft_limits;
        options
    }
}

/// The objective's scale under soft limits ([`DcOpfOptions::with_soft_limits`])
const SOFT_COST_MULT: f64 = 1e-4;

/// A variable of the DC OPF that a [`LinearConstraint`]'s term names, by its row of the case's
/// table, in the case's units
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DcVariable {
    /// A bus's voltage angle (degrees), by its row of `Case::bus`
    Va(usize),
    /// A generator's real power output (MW), by its row of `Case::generator`
    Pg(usize),
}

/// A linear constraint of the caller's on the DC OPF's angles and outputs,
/// `lower ≤ Σ coefficient·variable ≤ upper`, in the case's units (degrees and MW), as a row of
/// MATPOWER's `mpc.A` with its `mpc.l` and `mpc.u`. Equal bounds make an equality, and an
/// infinite one leaves its side open. Terms on the same variable add.
///
/// A soft one ([`LinearConstraint::soft`]) may be violated at a price: its [`Penalty`]'s
/// blocks, in the row's units and $/hr per unit, priced above its upper bound and below its
/// lower. The model scales a row by `1/baseMVA`, as it scales a power, so a row in MW is solved
/// as one in p.u.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct LinearConstraint {
    /// Each term's variable and coefficient
    pub terms: Vec<(DcVariable, f64)>,
    /// The lower bound, or `f64::NEG_INFINITY`
    pub lower: f64,
    /// The upper bound, or `f64::INFINITY`
    pub upper: f64,
    /// Its price per unit of violation either way, or `None` for a hard constraint
    pub penalty: Option<Penalty>,
}

impl LinearConstraint {
    /// The hard constraint `lower ≤ Σ coefficient·variable ≤ upper` over `terms`
    pub fn new(terms: impl IntoIterator<Item = (DcVariable, f64)>, lower: f64, upper: f64) -> Self {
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
}

/// The caller's constraints as the problem takes them: each one's terms on the model's
/// variables (internal angle `Va(i)` or output `Pg(k)`, coefficient per rad or p.u.), its
/// bounds and its blocks as `(price, size)`, all scaled by `1/baseMVA`
#[derive(Clone, Debug, PartialEq)]
struct UserRow {
    angles: Vec<(usize, f64)>,
    outputs: Vec<(usize, f64)>,
    lower: f64,
    upper: f64,
    blocks: Vec<(f64, f64)>,
}

impl UserRow {
    /// Its number of slacks: a block each way
    fn slacks(&self) -> usize {
        2 * self.blocks.len()
    }
}

/// Each constraint's number of blocks, 0 for a hard one, which fix a model's structure
fn constraint_shape(constraints: &[LinearConstraint]) -> Vec<usize> {
    constraints
        .iter()
        .map(|c| {
            c.penalty
                .as_ref()
                .map_or(0, |penalty| penalty.blocks().len())
        })
        .collect()
}

/// `constraints` checked against `case`'s network and scaled for the problem at base `base`.
///
/// Returns `PowerflowError::RowOutOfRange` for a term past its table's end, and
/// `InvalidConstraint` as that error describes.
fn user_rows(
    case: &Case,
    network: &Network,
    constraints: &[LinearConstraint],
    base: f64,
) -> Result<Vec<UserRow>, PowerflowError> {
    let mut bus_index = vec![None; case.bus.len()];
    for (i, &row) in network.bus_rows.iter().enumerate() {
        bus_index[row] = Some(i);
    }
    let mut gen_index = vec![None; case.generator.len()];
    for (k, &row) in network.gen_rows.iter().enumerate() {
        gen_index[row] = Some(k);
    }
    constraints
        .iter()
        .enumerate()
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
            let (mut angles, mut outputs) = (Vec::new(), Vec::new());
            for &(variable, coefficient) in &constraint.terms {
                if !coefficient.is_finite() {
                    return Err(invalid("a coefficient isn't finite"));
                }
                match variable {
                    DcVariable::Va(row) => {
                        let index = *bus_index.get(row).ok_or(PowerflowError::RowOutOfRange {
                            table: "bus",
                            row,
                            len: case.bus.len(),
                        })?;
                        let i =
                            index.ok_or_else(|| invalid("a term on an isolated bus's angle"))?;
                        angles.push((i, coefficient * 180.0 / PI / base));
                    }
                    DcVariable::Pg(row) => {
                        let index = *gen_index.get(row).ok_or(PowerflowError::RowOutOfRange {
                            table: "generator",
                            row,
                            len: case.generator.len(),
                        })?;
                        let k = index.ok_or_else(|| {
                            invalid(
                                "a term on a generator the OPF leaves out, out of service or at \
                                 an isolated bus",
                            )
                        })?;
                        outputs.push((k, coefficient));
                    }
                }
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
                angles,
                outputs,
                lower: lower / base,
                upper: upper / base,
                blocks,
            })
        })
        .collect()
}

/// A DC optimal power flow's results, indexed like the case's own tables, as `rundcopf`
/// reports them.
///
/// Out-of-service generators and branches, and those at an isolated bus, report 0.0 for every
/// quantity, as MATPOWER's `opf` sets them. An isolated bus keeps its angle from the case and
/// has no prices. Results are reported whether or not the solver converged: see
/// [`DcOpfSolution::status`].
///
/// It's `#[non_exhaustive]`, so results can be added without breaking code that reads it.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DcOpfSolution {
    /// Each bus's voltage angle (degrees)
    pub va_deg: Vec<f64>,
    /// Each bus's real power price, `LAM_P` ($/MWh): the power balance's multiplier
    pub lam_p: Vec<f64>,
    /// Each generator's real power output (MW)
    pub pg_mw: Vec<f64>,
    /// The multiplier of each generator's lower real power limit, `MU_PMIN` ($/MWh)
    pub mu_pmin: Vec<f64>,
    /// The multiplier of each generator's upper real power limit, `MU_PMAX` ($/MWh)
    pub mu_pmax: Vec<f64>,
    /// Each branch's real power flow at the from end (MW); the to end's is its negation
    pub pf_mw: Vec<f64>,
    /// The multiplier of each branch's flow limit in the from-to direction, `MU_SF` ($/MWh)
    pub mu_sf: Vec<f64>,
    /// The multiplier of each branch's flow limit in the to-from direction, `MU_ST` ($/MWh)
    pub mu_st: Vec<f64>,
    /// The multiplier of each branch's lower angle difference limit, `MU_ANGMIN` ($/degree)
    pub mu_angmin: Vec<f64>,
    /// The multiplier of each branch's upper angle difference limit, `MU_ANGMAX` ($/degree)
    pub mu_angmax: Vec<f64>,
    /// Each bus's real power imbalance under a soft balance ([`SoftLimits::p_balance`]), its
    /// injection less its withdrawal (MW): the slacks' surplus less their shortfall. 0.0 while
    /// the balance is hard, and at an isolated bus.
    pub p_imbalance_mw: Vec<f64>,
    /// Each branch's overload under soft flow limits ([`SoftLimits::flow`]), its slacks (MW):
    /// at least its flow's excess over its rating, either way, and equal to it at an optimum.
    /// 0.0 for a branch without a flow limit, and while the limits are hard.
    pub overload_mw: Vec<f64>,
    /// The soft limits' and soft constraints' penalty, each slack at its block's price
    /// ($/hr), which `objective` includes. 0.0 while every limit and constraint is hard.
    pub penalty: f64,
    /// Each of [`DcOpfOptions::constraints`]' value at the solution, `Σ coefficient·variable`
    /// over the reported angles and outputs, in its units
    pub constraint_value: Vec<f64>,
    /// The multiplier of each constraint's lower bound ($/hr per unit of the constraint)
    pub mu_constraint_lower: Vec<f64>,
    /// The multiplier of each constraint's upper bound ($/hr per unit of the constraint)
    pub mu_constraint_upper: Vec<f64>,
    /// Each soft constraint's violation, its slacks (in its units): at least its value's
    /// distance outside its bounds, and equal to it at an optimum. 0.0 for a hard one.
    pub constraint_violation: Vec<f64>,
    /// The total cost ($/hr), including the costs' constant terms and the soft limits'
    /// `penalty`
    pub objective: f64,
    /// How the solver ended
    pub status: Status,
    /// The solver's iterations
    pub iterations: usize,
    /// The KKT residuals at the solver's point and multipliers, on the model's own problem
    /// (per unit, and $/hr for the objective), by
    /// [`kkt_residuals`]: one measure for either
    /// solver
    pub residuals: KktResiduals,
    /// The solver's own result, on the model's variables `[Va, Pg, y, s]` and constraints, with
    /// each iteration's record. `status`, `iterations` and the results above are this solver's:
    /// the fall-back's, when one ran.
    pub solver: Solution,
    /// The first solver's result when it ended without converging and the solve fell back
    /// ([`DcOpfOptions::fallback`]), `None` when no fall-back ran
    pub first_attempt: Option<Solution>,
}

impl DcOpfSolution {
    /// Whether the solver converged, MATPOWER's `success`.
    pub fn converged(&self) -> bool {
        self.status == Status::Converged
    }
}

/// Solves `case`'s DC optimal power flow with MATPOWER's defaults; see [`dc_opf_with_options`].
pub fn dc_opf(case: &Case) -> Result<DcOpfSolution, PowerflowError> {
    dc_opf_with_options(case, &DcOpfOptions::default())
}

/// Solves `case`'s DC optimal power flow as MATPOWER's `rundcopf` does with MIPS, or with the
/// solver `options` choose (see the [module documentation](self)). A solve that the solver
/// doesn't finish is still returned, with its [`DcOpfSolution::status`].
///
/// # Errors
///
/// - the errors of [`Case::validate`]
/// - [`PowerflowError::ZeroReactance`] for an in-service branch with `x == 0`
/// - [`PowerflowError::NoReferenceBus`] if no connected bus has type REF, where MATPOWER fails
///   too (`dcopf_solver` starts every angle at the first reference bus's)
/// - [`PowerflowError::MissingField`] if the case has no costs, and
///   [`PowerflowError::UnsupportedCost`] for costs [`OpfCosts`] refuses
/// - [`PowerflowError::Solver`] if the solver refuses `options`, such as MIPS's `xi` outside
///   `[0.5, 1)`
pub fn dc_opf_with_options(
    case: &Case,
    options: &DcOpfOptions,
) -> Result<DcOpfSolution, PowerflowError> {
    DcOpfModel::with_options(case, options)?.solve(case, options)
}

/// A DC OPF branch's check: a zero reactance can't be represented
fn check_reactance(row: usize, branch: &crate::case::Branch) -> Result<(), PowerflowError> {
    if branch.x == 0.0 {
        Err(PowerflowError::ZeroReactance { row })
    } else {
        Ok(())
    }
}

/// The DC optimal power flow of one network, built once and solved for many cases on it, as
/// [`DcModel`](crate::dc::DcModel) is for the power flow: each solve keeps the network and its
/// B matrices, and reads the values that change.
///
/// [`DcOpfModel::solve`] takes the case the model was built from, or a copy with different
/// values:
///
/// - **Read from the case:** the loads and shunts (`pd_mw`, `gs_mw`), the generators' limits
///   (`pmin_mw`, `pmax_mw`), the costs, the reference angles, and the branches' flow and angle
///   limits. Which branches are limited may change, as may which generators are identical
///   ([`crate::opf::ties`]), as nothing kept depends on them.
/// - **Kept from the model:** the topology and the branches' reactances, taps and shifts, which
///   make `Bbus`, `Bf` and the shifts' injections.
/// - **Refused** with [`PowerflowError::TopologyMismatch`]: a changed topology, as
///   [`DcModel::solve`](crate::dc::DcModel::solve) refuses.
///
/// [`dc_opf_with_options`] is `DcOpfModel::with_options(case, options)?.solve(case, options)`,
/// so a model's solve of its own case gives the same results, bit for bit.
pub struct DcOpfModel {
    signature: Signature,
    network: Network,
    bdc: Bdc,
    /// The soft limits the model was built for, whose number of blocks fixes its structure
    soft_limits: SoftLimits,
    /// The number of blocks of each constraint the model was built for, 0 for a hard one
    /// ([`constraint_shape`]), which fix its structure
    constraint_blocks: Vec<usize>,
}

/// The soft limits' blocks' prices ($/h per p.u.) and sizes (p.u.), by kind, each empty where
/// the kind is hard. Their slacks are the columns after the piecewise costs' helpers, each
/// bounded by its block's size:
/// - each bus's balance's, its surplus's blocks then its shortfall's (`2·nb·p.len()`);
/// - then each limited branch's flow limit's, its blocks above its rating then below its
///   negative (`2·nl·flow.len()`).
///
/// A bus's surplus is injection over withdrawal, as the AC OPF's (`SoftPrices` there).
#[derive(Clone, Debug, Default, PartialEq)]
struct SoftBlocks {
    p: Vec<(f64, f64)>,
    flow: Vec<(f64, f64)>,
}

impl SoftBlocks {
    /// `soft`'s blocks at base `base`, as `(price, size)` per p.u.
    ///
    /// Returns [`PowerflowError::InvalidPenalty`] for a reactive balance, which a DC OPF hasn't
    /// got.
    fn new(soft: &SoftLimits, base: f64) -> Result<Self, PowerflowError> {
        if soft.q_balance.is_some() {
            return Err(PowerflowError::InvalidPenalty {
                reason: "a DC OPF has no reactive power balance to make soft",
            });
        }
        let blocks = |penalty: &Option<Penalty>| {
            penalty.as_ref().map_or_else(Vec::new, |penalty| {
                penalty
                    .blocks()
                    .iter()
                    .map(|b| (b.price * base, b.size / base))
                    .collect()
            })
        };
        Ok(SoftBlocks {
            p: blocks(&soft.p_balance),
            flow: blocks(&soft.flow),
        })
    }

    /// Each kind's number of blocks, which fix a model's structure
    fn shape(&self) -> [usize; 2] {
        [self.p.len(), self.flow.len()]
    }

    /// How many slacks there are, for `nb` buses and `nl` limited branches
    fn count(&self, nb: usize, nl: usize) -> usize {
        2 * nb * self.p.len() + 2 * nl * self.flow.len()
    }

    /// Each slack's `(price, size)`, in column order, for `nb` buses and `nl` limited branches
    fn columns(&self, nb: usize, nl: usize) -> impl Iterator<Item = (f64, f64)> + '_ {
        let p = (0..2 * nb).flat_map(move |_| self.p.iter().copied());
        let flow = (0..2 * nl).flat_map(move |_| self.flow.iter().copied());
        p.chain(flow)
    }
}

impl DcOpfModel {
    /// The variables' bounds for `case`, with `nx` variables and the reference buses `refs`
    fn bounds(&self, case: &Case, refs: &[usize], nx: usize) -> (Vec<f64>, Vec<f64>) {
        let network = &self.network;
        let (va, pg) = (0, network.bus_rows.len());
        let base = case.base_mva;
        let mut xmin = vec![f64::NEG_INFINITY; nx];
        let mut xmax = vec![f64::INFINITY; nx];
        for &i in refs {
            let angle = case.bus[network.bus_rows[i]].va_deg * (PI / 180.0);
            (xmin[va + i], xmax[va + i]) = (angle, angle);
        }
        for (k, &row) in network.gen_rows.iter().enumerate() {
            let generator = &case.generator[row];
            xmin[pg + k] = generator.pmin_mw / base;
            xmax[pg + k] = generator.pmax_mw / base;
        }
        (xmin, xmax)
    }

    /// The branches (internal indices) whose flow `case` limits
    fn limited(&self, case: &Case) -> Vec<usize> {
        let network = &self.network;
        (0..network.branch_rows.len())
            .filter(|&k| {
                let rate = case.branch[network.branch_rows[k]].rate_a_mva;
                rate != 0.0 && rate < 1e10
            })
            .collect()
    }

    /// dcopf_solver's starting point, with every angle at the first reference bus's
    fn cold_point(&self, xmin: &[f64], xmax: &[f64], refs: &[usize], costs: &OpfCosts) -> Vec<f64> {
        let (va, pg) = (0, self.network.bus_rows.len());
        let y = pg + self.network.gen_rows.len();
        let s = y + costs.piecewise.len();
        let mut x0 = starting_point(xmin, xmax);
        x0[va..pg].fill(xmin[va + refs[0]]);
        if let Some(start) = helper_start(costs) {
            x0[y..s].fill(start);
        }
        // Not MATPOWER's: each soft limit's slacks at 0, the limit met, as a solve with it hard
        //   starts, and as the AC OPF starts them
        x0[s..].fill(0.0);
        x0
    }

    /// The problem's layout for `case` (see `opf::Layout`), and its cold start:
    ///   `[Va, Pg, y, s]`, and the rows of `A` as `solve_from` pushes them, the power balances
    ///   `P`, the flow limits, the angle limits, the piecewise costs' segments, the caller's
    ///   constraints, then the ties
    fn layout(&self, case: &Case) -> Result<(Layout, Vec<f64>), PowerflowError> {
        Network::new(case, check_reactance)?;
        self.signature.check(case)?;
        let network = &self.network;
        let refs = reference_buses(case, network)?;
        let costs = OpfCosts::new(case, &network.gen_rows, false)?;
        let soft = SoftBlocks::new(&self.soft_limits, case.base_mva)?;
        let limited = self.limited(case);
        let nb = network.bus_rows.len();
        // The first soft limit slack's column
        let s = nb + network.gen_rows.len() + costs.piecewise.len();
        // The first constraint slack's column
        let sc = s + soft.count(nb, limited.len());
        let nx = sc + 2 * self.constraint_blocks.iter().sum::<usize>();
        let branch = |k: usize| network.branch_rows[k];
        let mut layout = Layout::default();
        layout
            .columns
            .extend(network.bus_rows.iter().map(|&row| Key::Va(row)));
        layout
            .columns
            .extend(network.gen_rows.iter().map(|&row| Key::Pg(row)));
        layout
            .rows
            .extend(network.bus_rows.iter().map(|&row| Key::P(row)));
        layout
            .rows
            .extend(limited.iter().map(|&k| Key::Flow(branch(k))));
        layout.rows.extend(
            angle_limits(case, &network.branch_rows)
                .into_iter()
                .map(|(k, _, _)| Key::Angle(branch(k))),
        );
        layout.piecewise(&costs, &network.gen_rows);
        layout
            .rows
            .extend((0..self.constraint_blocks.len()).map(Key::Constraint));
        let [kp, kf] = soft.shape();
        for &row in &network.bus_rows {
            for surplus in [true, false] {
                layout
                    .columns
                    .extend((0..kp).map(|j| Key::BalanceSlack(row, true, surplus, j)));
            }
        }
        for &k in &limited {
            for above in [true, false] {
                layout
                    .columns
                    .extend((0..kf).map(|j| Key::DirectedFlowSlack(branch(k), above, j)));
            }
        }
        for (n, &blocks) in self.constraint_blocks.iter().enumerate() {
            for above in [true, false] {
                layout
                    .columns
                    .extend((0..blocks).map(|j| Key::ConstraintSlack(n, above, j)));
            }
        }
        let ties = ties(case, network, IdenticalGenerators::Tied);
        layout.rows.extend(
            tie_rows(case, network, &ties, nb, None)
                .iter()
                .map(|row| row.key),
        );
        // The cold start's slacks are 0 whatever their bounds, so the constraints' needn't be read
        let (mut xmin, mut xmax) = self.bounds(case, &refs, nx);
        slack_bounds(&soft, nb, limited.len(), s, &mut xmin, &mut xmax);
        let cold = self.cold_point(&xmin, &xmax, &refs, &costs);
        Ok((layout, cold))
    }

    /// A warm start for this model's solve of `case` ([`OpfStart::Mapped`]) from `previous`,
    /// `from`'s solution of `from_case`: another model of the same case's tables, for example
    /// with a branch or a generator out of service.
    ///
    /// As [`AcOpfModel::map_start`](crate::opf::ac::AcOpfModel::map_start) maps it: each
    /// variable and multiplier is matched by what it belongs to, by case row (a bus's angle
    /// and power balance, a generator's output, a branch's flow and angle limits, a piecewise
    /// cost's helper and segments), and takes `previous`'s value, from its final iterate's
    /// multipliers. A variable without a match takes its cold start's value, and a multiplier
    /// 0, which the solver's shift raises.
    ///
    /// Returns `PowerflowError::CaseMismatch` if the cases' tables differ in length, `case`'s
    /// or `from_case`'s errors as [`DcOpfModel::solve`] would return them, and
    /// `PowerflowError::Solver` (`Dimension`) if `previous` doesn't fit `from`'s problem.
    pub fn map_start(
        &self,
        case: &Case,
        from: &DcOpfModel,
        from_case: &Case,
        previous: &Solution,
    ) -> Result<WarmStart, PowerflowError> {
        let shape = |case: &Case| (case.bus.len(), case.generator.len(), case.branch.len());
        if shape(case) != shape(from_case) {
            return Err(PowerflowError::CaseMismatch {
                expected: shape(from_case),
                found: shape(case),
            });
        }
        let (ours, cold) = self.layout(case)?;
        let (theirs, _) = from.layout(from_case)?;
        ours.map(&theirs, previous, &cold)
    }

    /// Builds the model of `case`'s network for the default options' structure, checking the
    /// case as [`dc_opf`] does before its costs: [`DcOpfModel::with_options`] with
    /// [`DcOpfOptions::default`].
    ///
    /// Returns [`PowerflowError::ZeroReactance`], [`PowerflowError::NoReferenceBus`], or the
    /// errors of [`Case::validate`].
    pub fn new(case: &Case) -> Result<DcOpfModel, PowerflowError> {
        DcOpfModel::with_options(case, &DcOpfOptions::default())
    }

    /// Builds the model of `case`'s network for the structure `options` choose, checking the
    /// case as [`dc_opf_with_options`] does before its costs. The structure is `options`'
    /// [`soft_limits`](DcOpfOptions::soft_limits)' number of blocks of each kind, which fix
    /// the slacks. Its solves take options that choose the same, and any solver.
    ///
    /// Returns [`DcOpfModel::new`]'s errors, and [`PowerflowError::InvalidPenalty`] for a soft
    /// reactive balance.
    pub fn with_options(case: &Case, options: &DcOpfOptions) -> Result<DcOpfModel, PowerflowError> {
        SoftBlocks::new(&options.soft_limits, case.base_mva)?;
        let network = Network::new(case, check_reactance)?;
        reference_buses(case, &network)?;
        user_rows(case, &network, &options.constraints, case.base_mva)?;
        let nb = network.bus_rows.len();
        let bdc = Bdc::new(case, nb, &network.branch_rows, &network.ends);
        Ok(DcOpfModel {
            signature: Signature::new(case),
            network,
            bdc,
            soft_limits: options.soft_limits.clone(),
            constraint_blocks: constraint_shape(&options.constraints),
        })
    }

    /// Solves the DC optimal power flow for `case`, which must be the model's case or a copy
    /// with different values (see the type's documentation), as [`dc_opf_with_options`] does.
    ///
    /// Returns [`dc_opf_with_options`]'s errors, `PowerflowError::CaseMismatch` or
    /// `TopologyMismatch` for a case on another network, and `OptionsMismatch` for options
    /// whose soft limits have other numbers of blocks than the model's.
    pub fn solve(
        &self,
        case: &Case,
        options: &DcOpfOptions,
    ) -> Result<DcOpfSolution, PowerflowError> {
        self.solve_from(case, options, OpfStart::Cold)
    }

    /// [`DcOpfModel::solve_from`] for each of `cases`, all from `start`, serially, in order: cases
    /// on this model's network with new values, such as a day's hours (see
    /// [`crate::opf::batch`]).
    pub fn solve_many(
        &self,
        cases: &[Case],
        options: &DcOpfOptions,
        start: OpfStart<'_>,
    ) -> Vec<Result<DcOpfSolution, PowerflowError>> {
        cases
            .iter()
            .map(|case| self.solve_from(case, options, start))
            .collect()
    }

    /// [`DcOpfModel::solve_many`] in parallel (feature `rayon`), on rayon's current pool, the model
    /// shared: bit for bit its results, in the same order, at any thread count.
    #[cfg(feature = "rayon")]
    pub fn par_solve_many(
        &self,
        cases: &[Case],
        options: &DcOpfOptions,
        start: OpfStart<'_>,
    ) -> Vec<Result<DcOpfSolution, PowerflowError>> {
        crate::opf::batch::par_map(cases, |case| self.solve_from(case, options, start))
    }

    /// [`DcOpfModel::solve`] from `start`: MATPOWER's starting point, exactly
    /// [`DcOpfModel::solve`]'s, or a previous solution of this model's (see [`OpfStart`]).
    ///
    /// Returns [`DcOpfModel::solve`]'s errors, and `PowerflowError::Solver` for a previous
    /// solution that doesn't fit the model's problem.
    pub fn solve_from(
        &self,
        case: &Case,
        options: &DcOpfOptions,
        start: OpfStart<'_>,
    ) -> Result<DcOpfSolution, PowerflowError> {
        let base = case.base_mva;
        let soft = SoftBlocks::new(&options.soft_limits, base)?;
        if soft.shape() != SoftBlocks::new(&self.soft_limits, base)?.shape() {
            return Err(PowerflowError::OptionsMismatch {
                option: "soft_limits",
            });
        }
        if constraint_shape(&options.constraints) != self.constraint_blocks {
            return Err(PowerflowError::OptionsMismatch {
                option: "constraints",
            });
        }
        Network::new(case, check_reactance)?;
        self.signature.check(case)?;
        let network = &self.network;
        let user = user_rows(case, network, &options.constraints, base)?;
        let nb = network.bus_rows.len();
        let ng = network.gen_rows.len();
        let refs = reference_buses(case, network)?;
        let costs = OpfCosts::new(case, &network.gen_rows, false)?;
        let ny = costs.piecewise.len();
        let Bdc {
            bbus,
            bf,
            pbusinj_pu,
            pfinj_pu,
        } = &self.bdc;
        let limited = self.limited(case);
        let (kp, kf) = (soft.p.len(), soft.flow.len());
        let (va, pg, y, s) = (0, nb, nb + ng, nb + ng + ny);
        // The first flow limit slack's column
        let sf = s + 2 * nb * kp;
        // Each constraint's first slack's column, after the soft limits'
        let mut user_slack = Vec::with_capacity(user.len());
        let mut next = s + soft.count(nb, limited.len());
        for row in &user {
            user_slack.push(next);
            next += row.slacks();
        }
        let nx = next;

        let (mut xmin, mut xmax) = self.bounds(case, &refs, nx);
        slack_bounds(&soft, nb, limited.len(), s, &mut xmin, &mut xmax);
        for (row, &first) in user.iter().zip(&user_slack) {
            let sizes = row.blocks.iter().chain(&row.blocks).map(|&(_, size)| size);
            for (j, size) in sizes.enumerate() {
                (xmin[first + j], xmax[first + j]) = (0.0, size);
            }
        }

        // The linear constraints, block by block: Pmis, Pf, ang, ycon
        let mut rows = LinearRows::default();
        let mut generators_at: Vec<Vec<usize>> = vec![vec![]; nb];
        for (k, &bus) in network.gen_buses.iter().enumerate() {
            generators_at[bus].push(k);
        }
        for (i, &row) in network.bus_rows.iter().enumerate() {
            let bus = &case.bus[row];
            let mismatch = -(bus.pd_mw + bus.gs_mw) / base - pbusinj_pu[i];
            let (cols, values) = bbus.outer(i).expect("an internal bus");
            let angles = cols.iter().zip(values).map(|(&j, &b)| (va + j, b));
            let outputs = generators_at[i].iter().map(|&k| (pg + k, -1.0));
            // Surplus `+1`, shortfall `−1`
            let first = s + 2 * kp * i;
            let slacks = (0..2 * kp).map(|j| (first + j, if j < kp { 1.0 } else { -1.0 }));
            rows.push(angles.chain(outputs).chain(slacks), mismatch, mismatch);
        }
        for (n, &k) in limited.iter().enumerate() {
            let (cols, values) = bf.outer(k).expect("an internal branch");
            let rate = case.branch[network.branch_rows[k]].rate_a_mva / base;
            // Above the rating `−1`, below its negative `+1`
            let first = sf + 2 * kf * n;
            let slacks = (0..2 * kf).map(|j| (first + j, if j < kf { -1.0 } else { 1.0 }));
            rows.push(
                cols.iter()
                    .zip(values)
                    .map(|(&j, &b)| (va + j, b))
                    .chain(slacks),
                -(rate + pfinj_pu[k]),
                rate - pfinj_pu[k],
            );
        }
        let first_angle_row = rows.len();
        let angle_limited = rows.angle_limits(case, network, va);
        rows.piecewise(&costs, pg, None, y);
        // The caller's constraints, before the ties, which a solve without them drops from the
        //   end: above the upper bound `−1`, below the lower `+1`
        let first_user_row = rows.len();
        for (row, &first) in user.iter().zip(&user_slack) {
            let k = row.blocks.len();
            let entries = (row.angles.iter().map(|&(i, a)| (va + i, a)))
                .chain(row.outputs.iter().map(|&(g, a)| (pg + g, a)))
                .chain((0..2 * k).map(|j| (first + j, if j < k { -1.0 } else { 1.0 })));
            rows.push(entries, row.lower, row.upper);
        }
        // The ties, or for a solve without them, how many a mapped start carries
        let untied = rows.len();
        let tied = tie_rows(
            case,
            network,
            &ties(case, network, IdenticalGenerators::Tied),
            pg,
            None,
        );
        let dropped = match options.identical_generators {
            IdenticalGenerators::Tied => {
                rows.ties(&tied);
                0
            }
            IdenticalGenerators::Independent => tied.len(),
        };
        let (a, l, u) = rows.finish(nx);

        // The objective, without the constant terms
        let quadratic: Vec<(usize, usize, f64)> = costs
            .active
            .quadratic
            .iter()
            .enumerate()
            .filter(|&(_, &q)| q != 0.0)
            .map(|(k, &q)| (pg + k, pg + k, q))
            .collect();
        let h = (!quadratic.is_empty())
            .then(|| CsrMatrix::from_triplets(nx, nx, quadratic).expect("indices in range"));
        let mut c = vec![0.0; nx];
        c[pg..pg + ng].copy_from_slice(&costs.active.linear);
        c[y..s].fill(1.0);
        for (j, (price, _)) in soft.columns(nb, limited.len()).enumerate() {
            c[s + j] = price;
        }
        for (row, &first) in user.iter().zip(&user_slack) {
            let prices = row
                .blocks
                .iter()
                .chain(&row.blocks)
                .map(|&(price, _)| price);
            for (j, price) in prices.enumerate() {
                c[first + j] = price;
            }
        }

        let x0 = self.cold_point(&xmin, &xmax, &refs, &costs);

        let constraints = Constraints {
            a: Some(a),
            l: Some(l),
            u: Some(u),
            xmin: Some(xmin),
            xmax: Some(xmax),
        };
        let qp = QuadraticProblem { h, c };
        let refused = |error| PowerflowError::Solver { error };
        let trimmed = start.without_ties(untied, dropped);
        let start = trimmed.as_ref().map_or(start, OpfStart::Mapped);
        let warm = start.warm_start();
        let start = start.solver_start(&x0, &warm);
        let (solution, first_attempt) = solve_with_fallback(
            &options.solver,
            options.fallback.as_ref(),
            start,
            &x0,
            |solver, start| match solver {
                OpfSolver::Mips(mips) => qps_mips_from(&qp, &constraints, start, mips),
                OpfSolver::Mehrotra(mehrotra) => {
                    qps_mehrotra_from(&qp, &constraints, start, mehrotra)
                }
            },
        )
        .map_err(refused)?;
        let residuals = kkt_residuals(&qp, &constraints, &solution.x, &solution.multipliers)
            .expect("the solver's multipliers fit its problem");

        // The results, back on the case's tables
        let x = &solution.x;
        let multipliers = &solution.multipliers;
        let mut va_deg: Vec<f64> = case.bus.iter().map(|bus| bus.va_deg).collect();
        let mut lam_p = vec![0.0; case.bus.len()];
        for (i, &row) in network.bus_rows.iter().enumerate() {
            va_deg[row] = x[va + i] * 180.0 / PI;
            lam_p[row] = (multipliers.mu_u[i] - multipliers.mu_l[i]) / base;
        }
        let ngen = case.generator.len();
        let (mut pg_mw, mut mu_pmin, mut mu_pmax) =
            (vec![0.0; ngen], vec![0.0; ngen], vec![0.0; ngen]);
        for (k, &row) in network.gen_rows.iter().enumerate() {
            pg_mw[row] = x[pg + k] * base;
            mu_pmin[row] = multipliers.lower[pg + k] / base;
            mu_pmax[row] = multipliers.upper[pg + k] / base;
        }
        let nl = case.branch.len();
        let mut pf_mw = vec![0.0; nl];
        let (mut mu_sf, mut mu_st) = (vec![0.0; nl], vec![0.0; nl]);
        let (mut mu_angmin, mut mu_angmax) = (vec![0.0; nl], vec![0.0; nl]);
        let flows = bf.mul_vec(&x[va..pg]).expect("Bf has a column per bus");
        for (k, &row) in network.branch_rows.iter().enumerate() {
            pf_mw[row] = (flows[k] + pfinj_pu[k]) * base;
        }
        for (n, &k) in limited.iter().enumerate() {
            let row = network.branch_rows[k];
            mu_sf[row] = multipliers.mu_u[nb + n] / base;
            mu_st[row] = multipliers.mu_l[nb + n] / base;
        }
        for (n, &k) in angle_limited.iter().enumerate() {
            let row = network.branch_rows[k];
            mu_angmin[row] = per_degree(multipliers.mu_l[first_angle_row + n]);
            mu_angmax[row] = per_degree(multipliers.mu_u[first_angle_row + n]);
        }
        let constant: f64 = costs.active.constant.iter().sum();
        let mut p_imbalance_mw = vec![0.0; case.bus.len()];
        for (i, &row) in network.bus_rows.iter().enumerate() {
            let first = s + 2 * kp * i;
            let surplus: f64 = x[first..first + kp].iter().sum();
            let shortfall: f64 = x[first + kp..first + 2 * kp].iter().sum();
            p_imbalance_mw[row] = (surplus - shortfall) * base;
        }
        let mut overload_mw = vec![0.0; nl];
        for (n, &k) in limited.iter().enumerate() {
            let first = sf + 2 * kf * n;
            overload_mw[network.branch_rows[k]] =
                x[first..first + 2 * kf].iter().sum::<f64>() * base;
        }
        let mut penalty: f64 = soft
            .columns(nb, limited.len())
            .enumerate()
            .map(|(j, (price, _))| price * x[s + j])
            .sum();
        let nc = user.len();
        let mut constraint_value = vec![0.0; nc];
        let (mut mu_constraint_lower, mut mu_constraint_upper) = (vec![0.0; nc], vec![0.0; nc]);
        let mut constraint_violation = vec![0.0; nc];
        for (n, (row, &first)) in user.iter().zip(&user_slack).enumerate() {
            constraint_value[n] = (options.constraints[n].terms.iter())
                .map(|&(variable, coefficient)| match variable {
                    DcVariable::Va(bus) => coefficient * va_deg[bus],
                    DcVariable::Pg(generator) => coefficient * pg_mw[generator],
                })
                .sum();
            mu_constraint_lower[n] = multipliers.mu_l[first_user_row + n] / base;
            mu_constraint_upper[n] = multipliers.mu_u[first_user_row + n] / base;
            let slacks = &x[first..first + row.slacks()];
            constraint_violation[n] = slacks.iter().sum::<f64>() * base;
            let prices = row
                .blocks
                .iter()
                .chain(&row.blocks)
                .map(|&(price, _)| price);
            penalty += prices.zip(slacks).map(|(price, s)| price * s).sum::<f64>();
        }

        Ok(DcOpfSolution {
            va_deg,
            lam_p,
            pg_mw,
            mu_pmin,
            mu_pmax,
            pf_mw,
            mu_sf,
            mu_st,
            mu_angmin,
            mu_angmax,
            p_imbalance_mw,
            overload_mw,
            penalty,
            constraint_value,
            mu_constraint_lower,
            mu_constraint_upper,
            constraint_violation,
            objective: solution.f + constant,
            status: solution.status,
            iterations: solution.iterations,
            residuals,
            solver: solution,
            first_attempt,
        })
    }
}

/// Bounds the soft limits' slacks, from column `first`, between 0 and their blocks' sizes, for
/// `nb` buses and `nl` limited branches
fn slack_bounds(
    soft: &SoftBlocks,
    nb: usize,
    nl: usize,
    first: usize,
    xmin: &mut [f64],
    xmax: &mut [f64],
) {
    for (j, (_, size)) in soft.columns(nb, nl).enumerate() {
        (xmin[first + j], xmax[first + j]) = (0.0, size);
    }
}

/// `makeAang`'s angle difference limits over the in-service branches at case rows
/// `branch_rows`: each limited branch's internal index with its lower and upper limits (rad).
///
/// A branch is limited when either limit is nonzero and inside ±360°, or exactly one of them
/// is zero; a limit at or past ±360° is then unbounded on that side, and a zero limit is
/// literally 0°, as in MATPOWER.
pub(crate) fn angle_limits(case: &Case, branch_rows: &[usize]) -> Vec<(usize, f64, f64)> {
    branch_rows
        .iter()
        .enumerate()
        .filter_map(|(k, &row)| {
            let (min, max) = (case.branch[row].angmin_deg, case.branch[row].angmax_deg);
            let limited = (min != 0.0 && min > -360.0)
                || (max != 0.0 && max < 360.0)
                || (min != 0.0 && max == 0.0)
                || (min == 0.0 && max != 0.0);
            limited.then(|| {
                let lower = if min < -360.0 { f64::NEG_INFINITY } else { min };
                let upper = if max > 360.0 { f64::INFINITY } else { max };
                (k, lower * PI / 180.0, upper * PI / 180.0)
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two identical units at bus 1, tied by default, and a dearer one with the load at bus 2
    const TIED: &str = "function mpc = tied
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1 0 135 1 1.1 0.9;
2 1 80 0 0 0 1 1 0 135 1 1.1 0.9;
];
mpc.gen = [
1 0 0 100 -100 1 100 1 100 0 0 0 0 0 0 0 0 0 0 0 0;
1 0 0 100 -100 1 100 1 100 0 0 0 0 0 0 0 0 0 0 0 0;
2 0 0 100 -100 1 100 1 100 0 0 0 0 0 0 0 0 0 0 0 0;
];
mpc.branch = [
1 2 0.01 0.1 0.02 0 0 0 0 0 1 -360 360;
];
mpc.gencost = [
2 0 0 2 10 0;
2 0 0 2 10 0;
2 0 0 2 20 0;
];
";

    #[test]
    fn the_constraints_rows_come_before_the_ties() {
        // A solve without the ties drops their rows from the end of a mapped start
        //   (`OpfStart::without_ties`), and a layout maps a solution without them by dropping
        //   its last keys (`Layout::map`), so they must be last
        let case = Case::parse(TIED).unwrap();
        let options = DcOpfOptions {
            constraints: vec![
                LinearConstraint::new([(DcVariable::Pg(0), 1.0)], 0.0, 30.0),
                LinearConstraint::new([(DcVariable::Va(1), 1.0)], -10.0, 10.0)
                    .soft(Penalty::new([(f64::INFINITY, 1.0)]).unwrap()),
            ],
            ..DcOpfOptions::default()
        };
        let model = DcOpfModel::with_options(&case, &options).unwrap();
        let (layout, _) = model.layout(&case).unwrap();
        assert_eq!(layout.tie_rows(), 1);
        let n = layout.rows.len();
        assert_eq!(layout.rows[n - 1], Key::TieP(1));
        assert_eq!(
            layout.rows[n - 3..n - 1],
            [Key::Constraint(0), Key::Constraint(1)]
        );
        // And the solve's rows are the layout's, the constraints' where the layout has them
        let solution = model.solve(&case, &options).unwrap();
        assert!(solution.converged());
        assert_eq!(solution.solver.multipliers.mu_u.len(), n);
        let cap = solution.solver.multipliers.mu_u[n - 3];
        assert!((cap / case.base_mva - solution.mu_constraint_upper[0]).abs() < 1e-12);
        assert!(solution.mu_constraint_upper[0] > 0.0, "the cap binds");
    }
}
