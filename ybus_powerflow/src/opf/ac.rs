//! The AC optimal power flow, computed as MATPOWER's `runopf` computes it with MIPS, its
//! default solver.
//!
//! The model follows MATPOWER 8.1's `opf_setup` for the AC case with MIPS, after `ext2int`
//! (isolated buses, and generators and branches that are out of service or touch one, are left
//! out):
//!
//! - **Variables** `x = [Va, Vm, Pg, Qg, y, b, s]`: the connected buses' angles (rad) and voltage
//!   magnitudes (p.u.), the in-service generators' real and reactive outputs (p.u.), and one
//!   helper variable per piecewise linear cost. Every bus of type REF has its angle fixed at the
//!   case's by equal bounds (no `bustypes`), each magnitude is bounded by `Vmin` and `Vmax`, and
//!   each output by its limits. Then, not MATPOWER's: `b`, the susceptance (p.u.) of each
//!   switched shunt in service at a connected bus, bounded by its range, unless the options'
//!   `switched_shunts` is [`SwitchedShunts::Fixed`], which holds each at its setting in Ybus,
//!   as part of its bus's shunt. A case read from a MATPOWER file has none. Then `s`, the soft
//!   limits' slacks, none by default: one per block of each soft limit's [`Penalty`] and, for a
//!   balance, per direction, each between 0 and its block's size ([`SoftLimits`]); then the
//!   soft constraints' of the caller's, likewise, per block and direction.
//! - **Nonlinear equalities** `Pmis` and `Qmis`: the real and imaginary parts of the power
//!   balance `V ∘ conj(Ybus V) − Cg (Pg + jQg) + (Pd + jQd)/baseMVA = 0`, constant-power loads
//!   (MATPOWER's default, with no voltage-dependent loads), less `j·b·Vm²` at each switched
//!   shunt variable's bus. Under a soft balance, plus each bus's surplus slacks less its
//!   shortfall slacks.
//! - **Nonlinear inequalities** `Sf` and `St`: the squared apparent power at each end of the
//!   branches with `0 < |rate_a| < 1e10` (MATPOWER tests `rate_a ≠ 0`), at most
//!   `(rate_a/baseMVA)²` (`opf.flow_lim = 'S'`). Not MATPOWER's: a branch rated by current
//!   ([`RatingKind::Current`]) has `|S|² ≤ (rate_a/baseMVA)²·Vm²` at each end instead, at that
//!   end's voltage magnitude, the same limit as MATPOWER's `opf.flow_lim = 'I'`, `|I| ≤ rate_a`,
//!   which MATPOWER applies to every branch or none. Under soft flow limits, each branch's
//!   slacks' sum `σ` is added to its rating at both ends, `|S|² ≤ (R + σ)²` or `(R·Vm + σ)²`.
//! - **Linear constraints,** in `opf_setup`'s order: `vl`, `makeAvl`'s constant power factor of
//!   each dispatchable load (a generator with `Pmin < 0 = Pmax` and a nonzero reactive limit),
//!   `ang`, `makeAang`'s angle difference limits, and `ycon`, `makeAy`'s segment constraints.
//!   (`opf_setup`'s first linear constraints, for PQ capability curves, are refused instead.)
//!   Then, not MATPOWER's: the caller's constraints ([`AcOpfOptions::constraints`]), each
//!   `l ≤ a·x ≤ u` in the case's units, scaled by `1/baseMVA` as a power is, less its slacks
//!   above `u` plus those below `l` when it's soft; and the ties of identical generators'
//!   outputs, `Pg_i − Pg_lead = 0` and `Qg_i − Qg_lead = 0`, unless the options'
//!   `identical_generators` is
//!   [`IdenticalGenerators::Independent`] (see [`crate::opf::ties`]).
//! - **Objective:** the polynomial costs of `Pg` and `Qg` from [`OpfCosts`], constant terms
//!   included as `opt_model`'s `nlp_costfcn` includes them, plus `Σ y`, plus each soft limit
//!   and soft constraint slack at its block's price.
//!
//! It is solved by [`mips`] from `nlpopf_solver`'s starting point, with MATPOWER's MIPS options
//! for the AC OPF (`feastol` = `opf.violation` = 5e-6, `cost_mult` = 1e-4, the rest MIPS's
//! defaults), or, if the options choose it, by [`mehrotra`] from the same point with the same
//! `feastol` and `cost_mult`, and with the constraints' derivatives from Technical Note 2's
//! formulas (in `opf::derivatives`, public only for its tests). The results and multipliers are mapped back to the case
//! as `nlpopf_solver` and `opf` map them.
//!
//! [`mips`]: ybus_ipm::mips::mips
//! [`mehrotra`]: ybus_ipm::mehrotra::mehrotra

use std::collections::HashMap;

use ybus_ipm::kkt::KktFactorization;
use ybus_ipm::mehrotra::{mehrotra_from, MehrotraOptions};
use ybus_ipm::mips::{mips_from, MipsOptions};
use ybus_ipm::problem::{
    same_pattern, Constraints, NonlinearConstraints, NonlinearMultipliers, Problem,
};
use ybus_ipm::solution::{kkt_residuals, KktResiduals, Solution, Status};
use ybus_sparse::compressed_matrix::{concurrently, AssemblyMap, CsrMatrix, SumPlan};
use ybus_sparse::Complex;

use crate::ac::{check_impedance, Admittances};
use crate::case::{Case, RatingKind};
use crate::opf::constraints::{
    constraint_shape, user_rows, Columns, LinearConstraint, OpfVariable, UserRow,
};
use crate::opf::cost::{CostVariable, OpfCosts, QuadraticCosts};
use crate::opf::derivatives::{
    squared_magnitude_hessian, weighted_hessian, Flows, FlowsPlan, SquaredMagnitudeHessianPlan,
    SquaredMagnitudesPlan, WeightedHessianPlan,
};
use crate::opf::ties::ties;
use crate::opf::{
    helper_start, per_degree, reference_buses, solve_with_fallback, starting_point, tie_rows,
    IdenticalGenerators, Key, Layout, LinearRows, OpfSolver, OpfStart, TieRow, WarmStart,
};
use crate::powerflow_error::PowerflowError;
use crate::topology::{Network, Signature};

type C64 = Complex<f64>;

/// The AC optimal power flow's options.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct AcOpfOptions {
    /// The solver and its options. The default is MATPOWER's for the AC OPF: MIPS, with its
    /// defaults but `feastol` set to `opf.violation`, 5e-6, and `cost_mult` 1e-4.
    pub solver: OpfSolver,
    /// Whether identical generators' outputs are tied equal ([`IdenticalGenerators::Tied`],
    /// the default) or left as MATPOWER leaves them (see [`crate::opf::ties`])
    pub identical_generators: IdenticalGenerators,
    /// Whether the case's switched shunts are variables ([`SwitchedShunts::Continuous`], the
    /// default) or held at their settings. It decides the model's structure, so a kept model is
    /// built for it ([`AcOpfModel::with_options`]).
    pub switched_shunts: SwitchedShunts,
    /// The solver a solve falls back to when `solver` ends without converging, started cold
    /// whatever the first solve's start, or `None` to report the failure as it is. The default
    /// is the predictor-corrector method, as [`AcOpfOptions::mehrotra`] sets it, which
    /// converged on every case MIPS did and more, but whose prices differ more from
    /// MATPOWER's, so a solve MIPS converges on stays MATPOWER's, bit for bit
    /// (`docs/ScopfChecklist.md`, phase S1). The solution keeps the first attempt
    /// ([`AcOpfSolution::first_attempt`]). `mehrotra()` sets `None`.
    pub fallback: Option<OpfSolver>,
    /// Which limits may be violated at a price, and their prices ([`SoftLimits`]). None by
    /// default. They decide the model's structure, so a kept model is built for them
    /// ([`AcOpfModel::with_options`]), though each solve reads their sizes and prices.
    pub soft_limits: SoftLimits,
    /// Linear constraints of the caller's on the voltages and outputs, as MATPOWER's `mpc.A`,
    /// `mpc.l` and `mpc.u`, each hard or soft. None by default. Their number and each one's
    /// number of blocks decide the model's structure, so a kept model is built for them
    /// ([`AcOpfModel::with_options`]); their terms, bounds and prices are read on each solve.
    /// The solution reports each one's value, multipliers and violation, in order.
    pub constraints: Vec<LinearConstraint>,
}

/// Which of the AC OPF's limits are soft: each may be violated, at its [`Penalty`]'s price,
/// which the objective adds to the generation cost. A limit without one is hard, the default
/// for all of them, as MATPOWER's are.
///
/// They follow the GO Competition's Challenge 1 formulation, which prices each bus's real and
/// reactive imbalance and each branch's overload by the same blocks (its Table 50), and
/// MATPOWER's `toggle_softlims`, which softens each kind of limit separately with a slack of its
/// own. Each soft constraint has one bounded slack per block and direction, with that block's
/// price, so the objective's penalty is the formulation's, exactly.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct SoftLimits {
    /// Each connected bus's real power balance, priced by its imbalance either way (MW).
    pub p_balance: Option<Penalty>,
    /// Each connected bus's reactive power balance, priced by its imbalance (MVAr).
    pub q_balance: Option<Penalty>,
    /// Each limited branch's flow limit, priced by its overload (MVA): the larger of its two
    /// ends', `|S| − R` under an apparent power rating and `|S| − R·Vm` under a current rating
    /// ([`RatingKind`]). Its two ends share the slack, `|S|² ≤ (R + s)²` or `(R·Vm + s)²`, as
    /// in MATPOWER's soft flow limits and the GO Competition's Challenge 2 formulation.
    pub flow: Option<Penalty>,
}

/// A soft limit's price: blocks of violation, each with its size and price, filled in order.
/// The penalty is convex: prices never fall from one block to the next, so filling the cheapest
/// first is what the OPF does. A violation past the last block's end is infeasible, unless the
/// last block is unbounded.
#[derive(Clone, Debug, PartialEq)]
pub struct Penalty {
    blocks: Vec<PenaltyBlock>,
}

/// One block of a [`Penalty`]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PenaltyBlock {
    /// How much violation it holds: MW, MVAr or MVA, as the limit is measured. Infinite for an
    /// unbounded last block.
    pub size: f64,
    /// Its price per unit of violation, in the costs' units: $/h per MW, MVAr or MVA.
    pub price: f64,
}

impl Penalty {
    /// The penalty of `blocks`, each a `(size, price)`, in order (see [`PenaltyBlock`]).
    ///
    /// Returns [`PowerflowError::InvalidPenalty`] for no blocks, a size that isn't positive,
    /// an infinite size before the last block, a price that's negative or not finite, or a
    /// price below the one before it.
    pub fn new(blocks: impl IntoIterator<Item = (f64, f64)>) -> Result<Penalty, PowerflowError> {
        let blocks: Vec<PenaltyBlock> = blocks
            .into_iter()
            .map(|(size, price)| PenaltyBlock { size, price })
            .collect();
        let invalid = |reason| Err(PowerflowError::InvalidPenalty { reason });
        if blocks.is_empty() {
            return invalid("it has no blocks");
        }
        for (j, block) in blocks.iter().enumerate() {
            if block.size.is_nan() || block.size <= 0.0 {
                return invalid("a block's size isn't positive");
            }
            if block.size == f64::INFINITY && j + 1 < blocks.len() {
                return invalid("a block before the last is unbounded");
            }
            if !block.price.is_finite() || block.price < 0.0 {
                return invalid("a block's price is negative or not finite");
            }
            if j > 0 && block.price < blocks[j - 1].price {
                return invalid("a block's price is below the one before it");
            }
        }
        Ok(Penalty { blocks })
    }

    /// Its blocks, in order
    pub fn blocks(&self) -> &[PenaltyBlock] {
        &self.blocks
    }

    /// The penalty of a violation of `amount` (MW, MVAr or MVA; its magnitude if negative):
    /// each block's price times as much of it as the block holds, in order. Infinite past a
    /// bounded last block's end.
    pub fn cost(&self, amount: f64) -> f64 {
        let mut left = amount.abs();
        let mut cost = 0.0;
        for block in &self.blocks {
            let taken = left.min(block.size);
            cost += block.price * taken;
            left -= taken;
            if left <= 0.0 {
                return cost;
            }
        }
        f64::INFINITY
    }
}

/// How the AC OPF treats a case's switched shunts ([`Case::switched_shunt`]), which only cases
/// read from PSS/E data, such as the GO Competition's, have.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum SwitchedShunts {
    /// Each in-service switched shunt at a connected bus is a variable, its susceptance `b`,
    /// bounded by its range ([`SwitchedShunt::bmin_mvar`] and
    /// [`bmax_mvar`](crate::case::SwitchedShunt::bmax_mvar)) and adding `b·Vm²` to its bus's reactive
    /// injection, as the GO Competition's Challenge 1 formulation has it (its equations 37 and
    /// 49). The default. A case without switched shunts solves exactly as with `Fixed`.
    ///
    /// [`SwitchedShunt::bmin_mvar`]: crate::case::SwitchedShunt::bmin_mvar
    /// [`SwitchedShunt`]: crate::case::SwitchedShunt
    #[default]
    Continuous,
    /// Each is held at its setting ([`SwitchedShunt::bs_mvar`]), as part of its bus's shunt,
    /// as the power flows hold it and as MATPOWER's `psse2mpc` folds it into the bus's BS.
    ///
    /// [`SwitchedShunt::bs_mvar`]: crate::case::SwitchedShunt::bs_mvar
    Fixed,
}

impl Default for AcOpfOptions {
    fn default() -> Self {
        let mut mips = MipsOptions::default();
        mips.feastol = 5e-6;
        mips.cost_mult = 1e-4;
        AcOpfOptions {
            solver: OpfSolver::Mips(mips),
            identical_generators: IdenticalGenerators::Tied,
            switched_shunts: SwitchedShunts::Continuous,
            fallback: Some(AcOpfOptions::mehrotra().solver),
            soft_limits: SoftLimits::default(),
            constraints: Vec::new(),
        }
    }
}

impl AcOpfOptions {
    /// The predictor-corrector method with MATPOWER's AC OPF settings: its defaults, but
    /// `feastol` 5e-6 and `cost_mult` 1e-4, as MIPS runs by default, and the KKT matrix factored
    /// by the pivoted LDLᵀ (`KktFactorization::Ldlt`, without the inertia correction). On the
    /// survey of every MATPOWER case with costs it met phase O3's bar wherever LU did, with the
    /// same outcomes and iterations, 1.12× faster in the median and 2.70× in total
    /// (`docs/benchmarks/ldlt-opf-2026-11-08.md`), and more since the LDLᵀ's bookkeeping and
    /// amalgamation (`docs/benchmarks/ldlt-amalgamation-2026-11-08.md`).
    pub fn mehrotra() -> Self {
        let mut mehrotra = MehrotraOptions::default();
        mehrotra.feastol = 5e-6;
        mehrotra.cost_mult = 1e-4;
        mehrotra.kkt_factorization = KktFactorization::Ldlt;
        AcOpfOptions {
            solver: OpfSolver::Mehrotra(mehrotra),
            identical_generators: IdenticalGenerators::Tied,
            switched_shunts: SwitchedShunts::Continuous,
            fallback: None,
            soft_limits: SoftLimits::default(),
            constraints: Vec::new(),
        }
    }
}

/// An AC optimal power flow's results, indexed like the case's own tables, as `runopf` reports
/// them.
///
/// Out-of-service generators and branches, and those at an isolated bus, report 0.0 for every
/// quantity except `vg_pu`, which keeps the case's, as MATPOWER's `opf` sets them. An isolated
/// bus keeps its voltage from the case and has no prices. Results are reported whether or not
/// the solver converged: see [`AcOpfSolution::status`].
///
/// It's `#[non_exhaustive]`, so results can be added without breaking code that reads it.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct AcOpfSolution {
    /// Each bus's voltage magnitude (p.u.)
    pub vm_pu: Vec<f64>,
    /// Each bus's voltage angle (degrees)
    pub va_deg: Vec<f64>,
    /// Each bus's real power price, `LAM_P` ($/MWh)
    pub lam_p: Vec<f64>,
    /// Each bus's reactive power price, `LAM_Q` ($/MVAr-hr)
    pub lam_q: Vec<f64>,
    /// The multiplier of each bus's lower voltage magnitude limit, `MU_VMIN` ($/p.u.-hr)
    pub mu_vmin: Vec<f64>,
    /// The multiplier of each bus's upper voltage magnitude limit, `MU_VMAX` ($/p.u.-hr)
    pub mu_vmax: Vec<f64>,
    /// Each generator's real power output (MW)
    pub pg_mw: Vec<f64>,
    /// Each generator's reactive power output (MVAr)
    pub qg_mvar: Vec<f64>,
    /// Each generator's voltage setpoint: its bus's voltage magnitude (p.u.)
    pub vg_pu: Vec<f64>,
    /// The multipliers of each generator's lower and upper real power limits ($/MWh)
    pub mu_pmin: Vec<f64>,
    pub mu_pmax: Vec<f64>,
    /// The multipliers of each generator's lower and upper reactive power limits ($/MVAr-hr)
    pub mu_qmin: Vec<f64>,
    pub mu_qmax: Vec<f64>,
    /// Each branch's real and reactive power flowing in at the from end (MW, MVAr)
    pub pf_mw: Vec<f64>,
    pub qf_mvar: Vec<f64>,
    /// Each branch's real and reactive power flowing in at the to end (MW, MVAr)
    pub pt_mw: Vec<f64>,
    pub qt_mvar: Vec<f64>,
    /// The multipliers of each branch's flow limit at the from and to ends, `MU_SF` and `MU_ST`
    /// ($/MVA-hr): the objective's sensitivity to the rating, per MVA, whether it limits
    /// apparent power or current ([`RatingKind`]), as MATPOWER reports both
    pub mu_sf: Vec<f64>,
    pub mu_st: Vec<f64>,
    /// The multipliers of each branch's angle difference limits ($/degree)
    pub mu_angmin: Vec<f64>,
    pub mu_angmax: Vec<f64>,
    /// Each switched shunt's susceptance, as the MVAr it injects at 1.0 p.u. voltage: the
    /// solution's under [`SwitchedShunts::Continuous`], and under `Fixed` the setting the
    /// model holds. 0.0 for one out of service or at an isolated bus.
    pub switched_bs_mvar: Vec<f64>,
    /// The multipliers of each switched shunt's lower and upper susceptance limits
    /// ($/MVAr-hr), 0.0 under [`SwitchedShunts::Fixed`]
    pub mu_bmin: Vec<f64>,
    pub mu_bmax: Vec<f64>,
    /// Each bus's real power imbalance under a soft real balance ([`SoftLimits::p_balance`]),
    /// its injection less its withdrawal (MW): the slacks' surplus less their shortfall. 0.0
    /// while the balance is hard, and at an isolated bus.
    pub p_imbalance_mw: Vec<f64>,
    /// Each bus's reactive power imbalance under a soft reactive balance (MVAr), as
    /// `p_imbalance_mw`
    pub q_imbalance_mvar: Vec<f64>,
    /// Each branch's overload under soft flow limits ([`SoftLimits::flow`]), its slack (MVA): at
    /// least the larger of its two ends' overloads, and equal to it at an optimum. 0.0 for a
    /// branch without a flow limit, and while the limits are hard.
    pub overload_mva: Vec<f64>,
    /// The soft limits' and soft constraints' penalty, each slack at its block's price
    /// ($/hr), which `objective` includes. 0.0 while every limit and constraint is hard.
    pub penalty: f64,
    /// Each of [`AcOpfOptions::constraints`]' value at the solution, `Σ coefficient·variable`
    /// over the reported voltages and outputs, in its units
    pub constraint_value: Vec<f64>,
    /// The multiplier of each constraint's lower bound ($/hr per unit of the constraint)
    pub mu_constraint_lower: Vec<f64>,
    /// The multiplier of each constraint's upper bound ($/hr per unit of the constraint)
    pub mu_constraint_upper: Vec<f64>,
    /// Each soft constraint's violation, its slacks (in its units): at least its value's
    /// distance outside its bounds, and equal to it at an optimum. 0.0 for a hard one.
    pub constraint_violation: Vec<f64>,
    /// The total cost ($/hr): the generation's and the `penalty`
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
    /// The solver's own result, on the model's variables `[Va, Vm, Pg, Qg, y, b, s]` (`b` the
    /// switched shunts' susceptances, under [`SwitchedShunts::Continuous`], and `s` the soft
    /// limits' slacks, then the soft constraints') and constraints,
    /// with each iteration's record. `status`, `iterations` and the results above are this
    /// solver's: the fall-back's, when one ran.
    pub solver: Solution,
    /// The first solver's result when it ended without converging and the solve fell back
    /// ([`AcOpfOptions::fallback`]), `None` when no fall-back ran
    pub first_attempt: Option<Solution>,
}

impl AcOpfSolution {
    /// Whether the solver converged, MATPOWER's `success`.
    pub fn converged(&self) -> bool {
        self.status == Status::Converged
    }
}

/// The AC OPF's objective and nonlinear constraints over `x = [Va, Vm, Pg, Qg, y, b, s]`, for
/// MIPS, where `s` are the slacks of the soft limits and constraints (see `SoftPrices`).
#[derive(Clone)]
struct AcOpfProblem {
    nb: usize,
    ng: usize,
    ny: usize,
    /// Each switched shunt variable's bus (internal), parallel to `b`: none under
    /// `SwitchedShunts::Fixed`
    shunt_buses: Vec<usize>,
    ybus: CsrMatrix<C64>,
    identity: CsrMatrix<C64>,
    /// The limited branches' from-end and to-end incidence (`Cf`, `Ct`) and admittance rows
    cf: CsrMatrix<C64>,
    yf: CsrMatrix<C64>,
    ct: CsrMatrix<C64>,
    yt: CsrMatrix<C64>,
    /// Each limited branch's `(rate_a/baseMVA)²`
    flow_max: Vec<f64>,
    /// The limited branches whose ratings limit current ([`RatingKind::Current`]): for each,
    /// its index among the limited branches and its from and to buses (internal). Their
    /// limits are `|S|² − R²·Vm² ≤ 0` at each end, the others' `|S|² − R² ≤ 0`
    current: Vec<CurrentLimit>,
    /// The soft limits' and constraints' prices, which fix their slacks' columns
    soft: SoftPrices,
    /// Each connected bus's constant-power load (p.u.)
    load: Vec<C64>,
    /// Each in-service generator's bus
    gen_buses: Vec<usize>,
    active: QuadraticCosts,
    reactive: Option<QuadraticCosts>,
    /// The constraints' plans and the Lagrangian Hessian's, made once the rest of the problem
    /// is (`ConstraintPlans::new`, `HessianPlans::new`)
    constraint_plans: Option<ConstraintPlans>,
    hessian: Option<HessianPlans>,
}

/// The soft limits' blocks' prices ($/h per p.u.), by kind, each empty where the kind is hard.
/// Their slacks are the columns after the switched shunts', each bounded by its block's size:
/// - each bus's real balance's, its surplus's blocks then its shortfall's (`2·nb·p.len()`);
/// - then each bus's reactive balance's (`2·nb·q.len()`);
/// - then each limited branch's flow limit's (`nl·flow.len()`);
/// - then each of the caller's soft constraints', in order, its blocks above its upper bound
///   then those below its lower (`rows`, one price per slack).
///
/// A bus's surplus, `σ⁺`, is injection over withdrawal, as the GO Competition's Challenge 1
/// formulation writes its balance, `Σ gen − load − flows = σ⁺ − σ⁻`.
#[derive(Clone, Debug, Default, PartialEq)]
struct SoftPrices {
    p: Vec<f64>,
    q: Vec<f64>,
    flow: Vec<f64>,
    rows: Vec<f64>,
}

impl SoftPrices {
    /// `soft`'s prices per p.u. at base `base`, and the caller's constraints `user`'s
    fn new(soft: &SoftLimits, user: &[UserRow], base: f64) -> Self {
        let prices = |penalty: &Option<Penalty>| {
            penalty.as_ref().map_or_else(Vec::new, |penalty| {
                penalty.blocks.iter().map(|b| b.price * base).collect()
            })
        };
        SoftPrices {
            p: prices(&soft.p_balance),
            q: prices(&soft.q_balance),
            flow: prices(&soft.flow),
            rows: (user.iter().flat_map(UserRow::slacks))
                .map(|(price, _)| price)
                .collect(),
        }
    }

    /// How many slacks there are, for `nb` buses and `nl` limited branches
    fn count(&self, nb: usize, nl: usize) -> usize {
        2 * nb * (self.p.len() + self.q.len()) + nl * self.flow.len() + self.rows.len()
    }
}

/// Each soft limit's blocks' bounds (p.u.), in `SoftPrices`' column order, for `nb` buses and
/// `nl` limited branches at base `base`
fn slack_bounds(soft: &SoftLimits, nb: usize, nl: usize, base: f64) -> Vec<f64> {
    let sizes = |penalty: &Option<Penalty>, times: usize| {
        let sizes: Vec<f64> = penalty.as_ref().map_or_else(Vec::new, |penalty| {
            penalty.blocks.iter().map(|b| b.size / base).collect()
        });
        (0..times).flat_map(move |_| sizes.clone())
    };
    sizes(&soft.p_balance, 2 * nb)
        .chain(sizes(&soft.q_balance, 2 * nb))
        .chain(sizes(&soft.flow, nl))
        .collect()
}

/// The structure soft limits give a model: each kind's number of blocks
fn soft_shape(soft: &SoftLimits) -> [usize; 3] {
    [&soft.p_balance, &soft.q_balance, &soft.flow]
        .map(|penalty| penalty.as_ref().map_or(0, |penalty| penalty.blocks.len()))
}

/// A limited branch rated by current (see `AcOpfProblem::current`)
#[derive(Clone, Copy, Debug, PartialEq)]
struct CurrentLimit {
    /// Its index among the limited branches: its rows of the flow limits are this one, for
    /// its from end, and this plus the number of limited branches, for its to end
    n: usize,
    from: usize,
    to: usize,
}

/// The soft flow limits' terms at a point (see `AcOpfProblem::soft_flows`), by limited branch
struct SoftFlows {
    sigma: Vec<f64>,
    /// `R`, the rating in p.u.
    rating: Vec<f64>,
    wf: Vec<f64>,
    wt: Vec<f64>,
    rf: Vec<f64>,
    rt: Vec<f64>,
}

/// The plans of `AcOpfProblem::constraints`, which compute the constraints and their Jacobians
/// bit for bit as the functions do
#[derive(Clone)]
struct ConstraintPlans {
    bus: FlowsPlan,
    /// The limited branches' from and to ends: their flows, and their squared magnitudes
    branches: Option<[(FlowsPlan, SquaredMagnitudesPlan); 2]>,
    /// `widen`'s assembly of the power balance's Jacobian: the outputs' entries, then the
    /// voltages' four blocks
    dg: CsrMatrix<f64>,
    dg_map: AssemblyMap,
    /// `widen`'s assembly of the flow limits' Jacobian: the from ends' rows, then the to ends'
    dh: CsrMatrix<f64>,
    dh_map: AssemblyMap,
    /// Whether the independent evaluations run concurrently (feature `rayon`): see
    /// `EVALUATION_BUSES`
    parallel: bool,
}

/// The bus count from which an AC OPF's evaluation runs its independent parts concurrently
/// (feature `rayon`): the bus and branch-end flows, Hessians and their parts. Fixed, not a thread
/// count, and the results are the same either way. From a calibration at 14 threads
/// (`docs/benchmarks/o5-parallel-evaluation-2026-11-21.md`): case300 was slower with it,
/// ×0.75–0.87, and case1354pegase and every larger case faster.
const EVALUATION_BUSES: usize = 1000;

impl ConstraintPlans {
    fn new(problem: &AcOpfProblem) -> Self {
        let nb = problem.nb;
        let bus = FlowsPlan::new(&problem.identity, &problem.ybus);
        // widen's triplets, in its order: the outputs', then each block's
        let block = bus.evaluate(&vec![C64::new(1.0, 0.0); nb]).ds_dva.real();
        let mut triplets: Vec<(usize, usize, f64)> = problem.outputs().collect();
        for (row, col) in [(0, 0), (0, nb), (nb, 0), (nb, nb)] {
            triplets.extend(block.iter().map(|(i, j, v)| (row + i, col + j, v)));
        }
        // Then the switched shunts' entries, which sum into the ∂Q/∂Vm block's diagonal
        triplets.extend(problem.shunt_jacobian().map(|(i, j)| (i, j, 1.0)));
        // Then the balance slacks', which are constant
        triplets.extend(problem.balance_jacobian());
        let (dg, dg_map) = CsrMatrix::from_triplets_mapped(2 * nb, problem.nx(), triplets)
            .expect("indices in range");
        let nl2 = problem.flow_max.len();
        let branches = (nl2 > 0).then(|| {
            [(&problem.cf, &problem.yf), (&problem.ct, &problem.yt)]
                .map(|(c, y)| (FlowsPlan::new(c, y), SquaredMagnitudesPlan::new(c, y)))
        });
        let mut triplets = Vec::new();
        if let Some(ends) = &branches {
            for (row, (_, magnitudes)) in [0, nl2].into_iter().zip(ends) {
                triplets.extend(magnitudes.pattern().iter().map(|(i, j, v)| (row + i, j, v)));
            }
        }
        // Then the current limits' entries, `−2·R²·Vm` by each end's own magnitude, which sum
        //   into the magnitudes' pattern
        triplets.extend(problem.current_jacobian().map(|(i, j)| (i, j, 1.0)));
        // Then the soft flow limits' entries
        triplets.extend(problem.soft_flow_jacobian().map(|(i, j)| (i, j, 1.0)));
        let (dh, dh_map) = CsrMatrix::from_triplets_mapped(2 * nl2, problem.nx(), triplets)
            .expect("indices in range");
        ConstraintPlans {
            bus,
            branches,
            dg,
            dg_map,
            dh,
            dh_map,
            parallel: problem.nb >= EVALUATION_BUSES,
        }
    }
}

/// The plans of `AcOpfProblem::lagrangian_hessian`, which compute it bit for bit as the
/// functions do, from patterns that depend only on the network and the costs
#[derive(Clone)]
struct HessianPlans {
    bus: WeightedHessianPlan,
    /// The limited branches' from and to ends, and the sums `bus + from` and `+ to`
    branches: Option<BranchHessianPlans>,
    /// `widen`'s assembly of the costs' entries and the voltage block, as a kept map
    widened: CsrMatrix<f64>,
    widen: AssemblyMap,
    /// Whether the bus Hessian's pattern stores every position a branch end's Hessian can lack
    /// (each bus's `(i, i)`, `(i, nb + i)` and `(nb + i, i)`), so that summing it in restores
    /// the position as `try_add`'s union does. It does whenever Ybus stores its diagonal.
    bus_covers_diagonals: bool,
    /// Whether the independent evaluations run concurrently (feature `rayon`): see
    /// `EVALUATION_BUSES`
    parallel: bool,
}

#[derive(Clone)]
struct BranchHessianPlans {
    from: SquaredMagnitudeHessianPlan,
    to: SquaredMagnitudeHessianPlan,
    bus_from: SumPlan,
    bus_from_to: SumPlan,
}

impl HessianPlans {
    fn new(problem: &AcOpfProblem) -> Self {
        let parallel = problem.nb >= EVALUATION_BUSES;
        let bus = WeightedHessianPlan::new(&problem.identity, &problem.ybus).parallel(parallel);
        let nb = problem.nb;
        let stores = |row, col| {
            let pattern = bus.pattern();
            let start = pattern.pointers()[row];
            pattern.indices()[start..pattern.pointers()[row + 1]]
                .binary_search(&col)
                .is_ok()
        };
        let bus_covers_diagonals =
            (0..nb).all(|i| stores(i, i) && stores(i, nb + i) && stores(nb + i, i));
        let mut voltage = bus.pattern().clone();
        let branches = (!problem.flow_max.is_empty()).then(|| {
            let from =
                SquaredMagnitudeHessianPlan::new(&problem.cf, &problem.yf).parallel(parallel);
            let to = SquaredMagnitudeHessianPlan::new(&problem.ct, &problem.yt).parallel(parallel);
            let bus_from = voltage.plan_sum(from.pattern()).expect("both 2nb × 2nb");
            voltage = bus_from.add(&voltage, from.pattern()).expect("planned");
            let bus_from_to = voltage.plan_sum(to.pattern()).expect("both 2nb × 2nb");
            voltage = bus_from_to.add(&voltage, to.pattern()).expect("planned");
            BranchHessianPlans {
                from,
                to,
                bus_from,
                bus_from_to,
            }
        });
        // widen's triplets, in its order: the costs' entries, then the voltage block's, then
        //   the switched shunts', then the current limits', which sum into the magnitudes'
        //   diagonal
        let mut triplets = problem.cost_hessian();
        triplets.extend(voltage.iter());
        let ones = vec![1.0; problem.nb];
        triplets.extend(
            problem
                .shunt_hessian(&vec![1.0; problem.nx()], &ones)
                .into_iter()
                .map(|(i, j, _)| (i, j, 1.0)),
        );
        let ones = vec![1.0; 2 * problem.flow_max.len()];
        triplets.extend(problem.current_hessian(&ones).map(|(i, j, _)| (i, j, 1.0)));
        triplets.extend(
            problem
                .soft_flow_hessian(&ones)
                .map(|(i, j, _)| (i, j, 1.0)),
        );
        let (widened, widen) =
            CsrMatrix::from_triplets_mapped(problem.nx(), problem.nx(), triplets)
                .expect("indices in range");
        HessianPlans {
            bus,
            branches,
            widened,
            widen,
            bus_covers_diagonals,
            parallel,
        }
    }
}

impl AcOpfProblem {
    fn nx(&self) -> usize {
        self.slack() + self.soft.count(self.nb, self.flow_max.len())
    }

    /// The first soft limit slack's column, after the switched shunts' (see `SoftPrices`)
    fn slack(&self) -> usize {
        self.b() + self.shunt_buses.len()
    }

    /// The first flow limit slack's column
    fn flow_slack(&self) -> usize {
        self.slack() + 2 * self.nb * (self.soft.p.len() + self.soft.q.len())
    }

    /// Each slack's column and price, in column order
    fn slack_prices(&self) -> impl Iterator<Item = (usize, f64)> + '_ {
        fn repeat(prices: &[f64], times: usize) -> impl Iterator<Item = f64> + '_ {
            (0..times).flat_map(move |_| prices.iter().copied())
        }
        let nb = self.nb;
        repeat(&self.soft.p, 2 * nb)
            .chain(repeat(&self.soft.q, 2 * nb))
            .chain(repeat(&self.soft.flow, self.flow_max.len()))
            .chain(self.soft.rows.iter().copied())
            .enumerate()
            .map(|(j, price)| (self.slack() + j, price))
    }

    /// Each bus's net balance slack at `x`, surplus less shortfall, for one kind of balance:
    /// its first slack column `first` and number of blocks `blocks`
    fn net_slack(&self, x: &[f64], first: usize, blocks: usize) -> Vec<f64> {
        (0..self.nb)
            .map(|i| {
                let start = first + 2 * blocks * i;
                let surplus: f64 = x[start..start + blocks].iter().sum();
                let shortfall: f64 = x[start + blocks..start + 2 * blocks].iter().sum();
                surplus - shortfall
            })
            .collect()
    }

    /// The balance slacks' entries in the power balance's Jacobian, which are constant: `+1`
    /// for a surplus's block and `−1` for a shortfall's, in each bus's real balance, then its
    /// reactive balance
    fn balance_jacobian(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        let nb = self.nb;
        let kinds = [(0, self.slack(), self.soft.p.len())];
        let q = (
            nb,
            self.slack() + 2 * nb * self.soft.p.len(),
            self.soft.q.len(),
        );
        kinds
            .into_iter()
            .chain([q])
            .flat_map(move |(row, first, blocks)| {
                (0..nb).flat_map(move |i| {
                    let start = first + 2 * blocks * i;
                    (0..2 * blocks).map(move |j| {
                        let sign = if j < blocks { 1.0 } else { -1.0 };
                        (row + i, start + j, sign)
                    })
                })
            })
    }

    /// The soft flow limits' terms at `x`, `None` while they're hard: each limited branch's
    /// total slack `σ`, and its from and to ends' ratings `r` in p.u., `R` or under a current
    /// rating `R·Vm`, with the magnitudes `w` that multiply `R` (1 or `Vm`)
    fn soft_flows(&self, x: &[f64]) -> Option<SoftFlows> {
        let blocks = self.soft.flow.len();
        if blocks == 0 {
            return None;
        }
        let first = self.flow_slack();
        let nl = self.flow_max.len();
        let sigma = (0..nl)
            .map(|n| x[first + blocks * n..first + blocks * (n + 1)].iter().sum())
            .collect();
        let rating: Vec<f64> = self.flow_max.iter().map(|max| max.sqrt()).collect();
        let (mut wf, mut wt) = (vec![1.0; nl], vec![1.0; nl]);
        for c in &self.current {
            (wf[c.n], wt[c.n]) = (x[self.nb + c.from], x[self.nb + c.to]);
        }
        let rf = rating.iter().zip(&wf).map(|(r, w)| r * w).collect();
        let rt = rating.iter().zip(&wt).map(|(r, w)| r * w).collect();
        Some(SoftFlows {
            sigma,
            rating,
            wf,
            wt,
            rf,
            rt,
        })
    }

    /// The soft flow limits' entries in the flow limits' Jacobian, from `−(r + σ)²` at each
    /// end: for each limited branch, each block's from-end and to-end rows; then for each
    /// current-rated branch, the `−2·R·σ` its slack adds by each end's own magnitude
    fn soft_flow_jacobian(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let (nb, nl, blocks) = (self.nb, self.flow_max.len(), self.soft.flow.len());
        let first = self.flow_slack();
        let slacks = (0..nl).flat_map(move |n| {
            (0..blocks).flat_map(move |j| {
                [
                    (n, first + blocks * n + j),
                    (nl + n, first + blocks * n + j),
                ]
            })
        });
        let magnitudes = self
            .current
            .iter()
            .filter(move |_| blocks > 0)
            .flat_map(move |c| [(c.n, nb + c.from), (nl + c.n, nb + c.to)]);
        slacks.chain(magnitudes)
    }

    /// The values at `x` of `soft_flow_jacobian`'s entries: `−2·(r + σ)` by each slack, and
    /// `−2·R·σ` by a current-rated end's magnitude
    fn soft_flow_jacobian_values(&self, x: &[f64]) -> Vec<f64> {
        let Some(soft) = self.soft_flows(x) else {
            return Vec::new();
        };
        let blocks = self.soft.flow.len();
        let mut values = Vec::with_capacity(2 * blocks * soft.sigma.len() + 2 * self.current.len());
        for n in 0..soft.sigma.len() {
            let (from, to) = (
                -2.0 * (soft.rf[n] + soft.sigma[n]),
                -2.0 * (soft.rt[n] + soft.sigma[n]),
            );
            for _ in 0..blocks {
                values.extend([from, to]);
            }
        }
        for c in &self.current {
            let across = -2.0 * soft.rating[c.n] * soft.sigma[c.n];
            values.extend([across, across]);
        }
        values
    }

    /// The soft flow limits' entries in the Lagrangian Hessian, with the flow limits'
    /// multipliers `mu` (the from ends', then the to ends'): `−2·(μf + μt)` across each
    /// branch's slacks, every pair of its blocks; then for a current-rated end, `−2·R·μ`
    /// across its magnitude and each of its slacks, both ways
    fn soft_flow_hessian<'a>(
        &'a self,
        mu: &'a [f64],
    ) -> impl Iterator<Item = (usize, usize, f64)> + 'a {
        let (nb, nl, blocks) = (self.nb, self.flow_max.len(), self.soft.flow.len());
        let first = self.flow_slack();
        let slacks = (0..nl).flat_map(move |n| {
            let value = -2.0 * (mu[n] + mu[nl + n]);
            let start = first + blocks * n;
            (0..blocks).flat_map(move |j| (0..blocks).map(move |k| (start + j, start + k, value)))
        });
        let magnitudes = self
            .current
            .iter()
            .filter(move |_| blocks > 0)
            .flat_map(move |c| {
                let rating = self.flow_max[c.n].sqrt();
                let start = first + blocks * c.n;
                let ends = [
                    (nb + c.from, -2.0 * rating * mu[c.n]),
                    (nb + c.to, -2.0 * rating * mu[nl + c.n]),
                ];
                ends.into_iter().flat_map(move |(vm, value)| {
                    (0..blocks).flat_map(move |j| [(vm, start + j, value), (start + j, vm, value)])
                })
            });
        slacks.chain(magnitudes)
    }

    /// The first switched shunt variable's column, after `y`
    fn b(&self) -> usize {
        2 * self.nb + 2 * self.ng + self.ny
    }

    /// The switched shunts' entries in the reactive power balance, `−b·Vm²` at each one's bus:
    /// for each, its row and columns, by its bus's magnitude and by its susceptance, in
    /// `ConstraintPlans::new`'s order
    fn shunt_jacobian(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let (nb, b) = (self.nb, self.b());
        self.shunt_buses
            .iter()
            .enumerate()
            .flat_map(move |(k, &i)| [(nb + i, nb + i), (nb + i, b + k)])
    }

    /// The values at `x` of `shunt_jacobian`'s entries: `−2·b·Vm` and `−Vm²`
    fn shunt_jacobian_values<'a>(&'a self, x: &'a [f64]) -> impl Iterator<Item = f64> + 'a {
        let (nb, b) = (self.nb, self.b());
        self.shunt_buses
            .iter()
            .enumerate()
            .flat_map(move |(k, &i)| {
                let vm = x[nb + i];
                [-2.0 * x[b + k] * vm, -(vm * vm)]
            })
    }

    /// The switched shunts' entries in the Lagrangian Hessian, from `λq·(−b·Vm²)`, at `x` with
    /// the reactive balances' multipliers `lam_q`: `−2·b·λq` on the magnitude's diagonal, and
    /// `−2·Vm·λq` across the magnitude and the susceptance, both ways
    fn shunt_hessian(&self, x: &[f64], lam_q: &[f64]) -> Vec<(usize, usize, f64)> {
        let (nb, b) = (self.nb, self.b());
        let mut entries = Vec::with_capacity(3 * self.shunt_buses.len());
        for (k, &i) in self.shunt_buses.iter().enumerate() {
            let (vm, cross) = (nb + i, b + k);
            let across = -2.0 * x[vm] * lam_q[i];
            entries.extend([
                (vm, vm, -2.0 * x[cross] * lam_q[i]),
                (vm, cross, across),
                (cross, vm, across),
            ]);
        }
        entries
    }

    /// The current limits' entries in the flow limits' Jacobian, from `−R²·Vm²` at each end:
    /// for each current-rated branch, its from end's row and magnitude column, then its to
    /// end's, in `ConstraintPlans::new`'s order
    fn current_jacobian(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let (nb, nl2) = (self.nb, self.flow_max.len());
        self.current
            .iter()
            .flat_map(move |c| [(c.n, nb + c.from), (nl2 + c.n, nb + c.to)])
    }

    /// The values at `x` of `current_jacobian`'s entries: `−2·R²·Vm`
    fn current_jacobian_values<'a>(&'a self, x: &'a [f64]) -> impl Iterator<Item = f64> + 'a {
        let nb = self.nb;
        self.current.iter().flat_map(move |c| {
            let max = self.flow_max[c.n];
            [-2.0 * max * x[nb + c.from], -2.0 * max * x[nb + c.to]]
        })
    }

    /// The current limits' entries in the Lagrangian Hessian, from `μ·(−R²·Vm²)` at each end,
    /// with the flow limits' multipliers `mu` (the from ends', then the to ends'): `−2·R²·μ`
    /// on that end's magnitude's diagonal
    fn current_hessian<'a>(
        &'a self,
        mu: &'a [f64],
    ) -> impl Iterator<Item = (usize, usize, f64)> + 'a {
        let (nb, nl2) = (self.nb, self.flow_max.len());
        self.current.iter().flat_map(move |c| {
            let max = self.flow_max[c.n];
            let (f, t) = (nb + c.from, nb + c.to);
            [
                (f, f, -2.0 * max * mu[c.n]),
                (t, t, -2.0 * max * mu[nl2 + c.n]),
            ]
        })
    }

    fn voltages(&self, x: &[f64]) -> Vec<C64> {
        let nb = self.nb;
        (0..nb).map(|i| C64::from_polar(x[nb + i], x[i])).collect()
    }

    /// The limited branches' flows at the from and to ends, if any branch is limited.
    fn branch_flows(&self, v: &[C64]) -> Option<(Flows, Flows)> {
        let plans = self
            .constraint_plans
            .as_ref()
            .expect("made with the problem");
        plans.branches.as_ref().map(|[(from, _), (to, _)]| {
            concurrently(plans.parallel, || from.evaluate(v), || to.evaluate(v))
        })
    }

    /// The power balance's entries for the generators' outputs, `-1` at each generator's bus
    /// row and output column, in `widen`'s order
    fn outputs(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        let (nb, ng) = (self.nb, self.ng);
        let (pg, qg) = (2 * nb, 2 * nb + ng);
        self.gen_buses
            .iter()
            .enumerate()
            .flat_map(move |(k, &b)| [(b, pg + k, -1.0), (nb + b, qg + k, -1.0)])
    }

    /// `Σ ½ Q p² + c p + k` over `costs` at `p`, its gradient into `gradient` from `offset`, as
    /// `opt_model` evaluates a quadratic cost.
    fn cost(costs: &QuadraticCosts, p: &[f64], gradient: &mut [f64], offset: usize) -> f64 {
        let mut f = 0.0;
        for (k, &p) in p.iter().enumerate() {
            let (q, c, constant) = (costs.quadratic[k], costs.linear[k], costs.constant[k]);
            f += 0.5 * q * p * p + c * p + constant;
            gradient[offset + k] = q * p + c;
        }
        f
    }

    /// The costs' Hessian: `Q` on the outputs' diagonal.
    fn cost_hessian(&self) -> Vec<(usize, usize, f64)> {
        let (pg, qg) = (2 * self.nb, 2 * self.nb + self.ng);
        let mut entries: Vec<(usize, usize, f64)> = self
            .active
            .quadratic
            .iter()
            .enumerate()
            .filter(|&(_, &q)| q != 0.0)
            .map(|(k, &q)| (pg + k, pg + k, q))
            .collect();
        if let Some(reactive) = &self.reactive {
            entries.extend(
                reactive
                    .quadratic
                    .iter()
                    .enumerate()
                    .filter(|&(_, &q)| q != 0.0)
                    .map(|(k, &q)| (qg + k, qg + k, q)),
            );
        }
        entries
    }
}

impl Problem for AcOpfProblem {
    fn dimension(&self) -> usize {
        self.nx()
    }

    fn objective(&self, x: &[f64]) -> (f64, Vec<f64>) {
        let (nb, ng) = (self.nb, self.ng);
        let (pg, qg, y) = (2 * nb, 2 * nb + ng, 2 * nb + 2 * ng);
        let mut gradient = vec![0.0; self.nx()];
        let mut f = Self::cost(&self.active, &x[pg..qg], &mut gradient, pg);
        if let Some(reactive) = &self.reactive {
            f += Self::cost(reactive, &x[qg..y], &mut gradient, qg);
        }
        let b = self.b();
        f += x[y..b].iter().sum::<f64>();
        gradient[y..b].fill(1.0);
        // The soft limits' penalties, each slack at its block's price
        for (column, price) in self.slack_prices() {
            f += price * x[column];
            gradient[column] = price;
        }
        (f, gradient)
    }

    fn objective_hessian(&self, _: &[f64]) -> CsrMatrix<f64> {
        CsrMatrix::from_triplets(self.nx(), self.nx(), self.cost_hessian())
            .expect("indices in range")
    }

    fn has_nonlinear_constraints(&self) -> bool {
        true
    }

    fn constraints(&self, x: &[f64]) -> NonlinearConstraints {
        let mut out = NonlinearConstraints::empty(self.nx());
        self.constraints_into(x, &mut out);
        out
    }

    /// The constraints written into `out`: the Jacobians' values refilled in place when `out`
    /// already holds the planned patterns, as it does from the second call of a solve on
    fn constraints_into(&self, x: &[f64], out: &mut NonlinearConstraints) {
        let (nb, ng) = (self.nb, self.ng);
        let (pg, qg) = (2 * nb, 2 * nb + ng);
        let v = self.voltages(x);

        let plans = self
            .constraint_plans
            .as_ref()
            .expect("made with the problem");

        // The bus flows and each branch end's flows and squared magnitudes are independent:
        //   concurrently if the plans are parallel, each the same computation either way
        let ends =
            |plan: &(FlowsPlan, SquaredMagnitudesPlan)| plan.1.evaluate(&plan.0.evaluate(&v));
        let (bus, ends) = concurrently(
            plans.parallel,
            || plans.bus.evaluate(&v),
            || {
                plans
                    .branches
                    .as_ref()
                    .map(|[from, to]| concurrently(plans.parallel, || ends(from), || ends(to)))
            },
        );

        // The power balance and its Jacobian
        let mut mismatch: Vec<C64> = bus.s.iter().zip(&self.load).map(|(s, d)| s + d).collect();
        for (k, &b) in self.gen_buses.iter().enumerate() {
            mismatch[b] -= C64::new(x[pg + k], x[qg + k]);
        }
        let b = self.b();
        for (k, &i) in self.shunt_buses.iter().enumerate() {
            let vm = x[nb + i];
            mismatch[i].im -= x[b + k] * vm * vm;
        }
        // The balance slacks: the mismatch, withdrawal less injection, plus the surplus less
        //   the shortfall
        let (kp, kq) = (self.soft.p.len(), self.soft.q.len());
        if kp > 0 {
            for (m, s) in mismatch.iter_mut().zip(self.net_slack(x, self.slack(), kp)) {
                m.re += s;
            }
        }
        if kq > 0 {
            let first = self.slack() + 2 * nb * kp;
            for (m, s) in mismatch.iter_mut().zip(self.net_slack(x, first, kq)) {
                m.im += s;
            }
        }
        out.g.clear();
        out.g.extend(
            mismatch
                .iter()
                .map(|m| m.re)
                .chain(mismatch.iter().map(|m| m.im)),
        );
        // widen's assembly of the outputs' entries and the blocks ∂P/∂Va, ∂P/∂Vm, ∂Q/∂Va and
        //   ∂Q/∂Vm, each the real or imaginary part of a derivative
        let (dva, dvm) = (bus.ds_dva.values(), bus.ds_dvm.values());
        let values: Vec<f64> = (self.outputs().map(|(_, _, v)| v))
            .chain(dva.iter().map(|s| s.re))
            .chain(dvm.iter().map(|s| s.re))
            .chain(dva.iter().map(|s| s.im))
            .chain(dvm.iter().map(|s| s.im))
            .chain(self.shunt_jacobian_values(x))
            .chain(self.balance_jacobian().map(|(_, _, v)| v))
            .collect();
        refill(&mut out.dg, &plans.dg, &plans.dg_map, &values);

        // The squared apparent power limits and their Jacobian
        out.h.clear();
        match ends {
            Some(((af, daf), (at, dat))) => {
                out.h.extend(
                    af.iter()
                        .chain(&at)
                        .zip(self.flow_max.iter().chain(&self.flow_max))
                        .map(|(a, max)| a - max),
                );
                // A current-rated end's limit is R²·Vm², at that end's magnitude
                let nl2 = self.flow_max.len();
                for c in &self.current {
                    let max = self.flow_max[c.n];
                    let (vf, vt) = (x[nb + c.from], x[nb + c.to]);
                    out.h[c.n] = af[c.n] - max * (vf * vf);
                    out.h[nl2 + c.n] = at[c.n] - max * (vt * vt);
                }
                // A soft limit's is (r + σ)², its ends sharing its slack
                if let Some(soft) = self.soft_flows(x) {
                    for n in 0..nl2 {
                        let sigma = soft.sigma[n];
                        out.h[n] = af[n] - (soft.rf[n] + sigma).powi(2);
                        out.h[nl2 + n] = at[n] - (soft.rt[n] + sigma).powi(2);
                    }
                }
                // widen's assembly: the from ends' rows, then the to ends', then the current
                //   limits' entries, then the soft limits'
                let values: Vec<f64> = (daf.values().iter().chain(dat.values()).copied())
                    .chain(self.current_jacobian_values(x))
                    .chain(self.soft_flow_jacobian_values(x))
                    .collect();
                refill(&mut out.dh, &plans.dh, &plans.dh_map, &values);
            }
            None => refill(&mut out.dh, &plans.dh, &plans.dh_map, &[]),
        }
    }

    fn lagrangian_hessian(
        &self,
        x: &[f64],
        multipliers: NonlinearMultipliers<'_>,
        cost_mult: f64,
    ) -> CsrMatrix<f64> {
        let mut out = CsrMatrix::from_triplets(0, 0, vec![]).expect("an empty matrix");
        self.lagrangian_hessian_into(x, multipliers, cost_mult, &mut out);
        out
    }

    /// The Hessian written into `out`, its values refilled in place when `out` already holds
    /// the planned pattern
    fn lagrangian_hessian_into(
        &self,
        x: &[f64],
        multipliers: NonlinearMultipliers<'_>,
        cost_mult: f64,
        out: &mut CsrMatrix<f64>,
    ) {
        let v = self.voltages(x);
        if !self.planned_lagrangian_hessian(x, &v, &multipliers, cost_mult, out) {
            *out = self.direct_lagrangian_hessian(x, &v, &multipliers, cost_mult);
        }
    }
}

/// `matrix`'s values reassembled by `map` from `values`, after it takes `template`'s pattern
/// if it doesn't have it yet: a kept `widen`'s assembly into a caller's buffer
fn refill(
    matrix: &mut CsrMatrix<f64>,
    template: &CsrMatrix<f64>,
    map: &AssemblyMap,
    values: &[f64],
) {
    if !same_pattern(matrix, template) {
        *matrix = template.clone();
    }
    matrix.refill(map, values).expect("planned");
}

impl AcOpfProblem {
    /// The Lagrangian Hessian from the kept plans, bit for bit `direct_lagrangian_hessian`'s,
    /// written into `out`; false, with `out` untouched, where the plans decline (see
    /// `HessianPlans`)
    fn planned_lagrangian_hessian(
        &self,
        x: &[f64],
        v: &[C64],
        multipliers: &NonlinearMultipliers<'_>,
        cost_mult: f64,
        out: &mut CsrMatrix<f64>,
    ) -> bool {
        self.planned_lagrangian_hessian_values(x, v, multipliers, cost_mult)
            .map(|values| {
                let plans = self.hessian.as_ref().expect("made with the problem");
                refill(out, &plans.widened, &plans.widen, &values);
            })
            .is_some()
    }

    /// The planned Hessian's values in `widen`'s triplet order, or `None` where the plans
    /// decline
    fn planned_lagrangian_hessian_values(
        &self,
        x: &[f64],
        v: &[C64],
        multipliers: &NonlinearMultipliers<'_>,
        cost_mult: f64,
    ) -> Option<Vec<f64>> {
        let plans = self.hessian.as_ref().expect("made with the problem");
        let (lam_p, lam_q) = multipliers.eq.split_at(self.nb);
        // The bus Hessian must match its plan's pattern. A branch end's may lack positions,
        //   which hold -0.0: the bus Hessian stores them, so the sums give try_add's union,
        //   with the bus Hessian's values copied there
        // The bus Hessian and each branch end's are independent: concurrently if the plans are
        //   parallel, each the same computation either way
        let (voltage, ends) = concurrently(
            plans.parallel,
            || plans.bus.evaluate(v, lam_p, lam_q),
            || match (&plans.branches, self.branch_flows(v)) {
                (Some(branches), Some((from, to))) => {
                    let (mu_f, mu_t) = multipliers.ineq.split_at(self.flow_max.len());
                    Some(concurrently(
                        plans.parallel,
                        || branches.from.evaluate_with_absent(v, &from, mu_f),
                        || branches.to.evaluate_with_absent(v, &to, mu_t),
                    ))
                }
                _ => None,
            },
        );
        let mut voltage = voltage?;
        if let (Some(branches), Some((hf, ht))) = (&plans.branches, ends) {
            let ((hf, absent_f), (ht, absent_t)) = (hf?, ht?);
            if !plans.bus_covers_diagonals && !(absent_f.is_empty() && absent_t.is_empty()) {
                return None;
            }
            voltage = branches.bus_from.add(&voltage, &hf).expect("planned");
            voltage = branches.bus_from_to.add(&voltage, &ht).expect("planned");
        }
        let values: Vec<f64> = self
            .cost_hessian()
            .into_iter()
            .map(|(_, _, q)| cost_mult * q)
            .chain(voltage.values().iter().copied())
            .chain(self.shunt_hessian(x, lam_q).into_iter().map(|(_, _, h)| h))
            .chain(self.current_hessian(multipliers.ineq).map(|(_, _, h)| h))
            .chain(self.soft_flow_hessian(multipliers.ineq).map(|(_, _, h)| h))
            .collect();
        Some(values)
    }

    /// The Lagrangian Hessian from the derivative functions, the reference the plans replay
    fn direct_lagrangian_hessian(
        &self,
        x: &[f64],
        v: &[C64],
        multipliers: &NonlinearMultipliers<'_>,
        cost_mult: f64,
    ) -> CsrMatrix<f64> {
        let nb = self.nb;
        let v = v.to_vec();
        let (lam_p, lam_q) = multipliers.eq.split_at(nb);
        let mut voltage = weighted_hessian(&self.identity, &self.ybus, &v, lam_p, lam_q);
        if let Some((from, to)) = self.branch_flows(&v) {
            let (mu_f, mu_t) = multipliers.ineq.split_at(self.flow_max.len());
            let hf = squared_magnitude_hessian(&self.cf, &self.yf, &v, &from, mu_f);
            let ht = squared_magnitude_hessian(&self.ct, &self.yt, &v, &to, mu_t);
            voltage = voltage
                .try_add(&hf)
                .and_then(|h| h.try_add(&ht))
                .expect("all 2nb × 2nb");
        }
        // widen's order, the costs' entries then the voltage block's, then the switched
        //   shunts', as the plans sum them
        let mut triplets: Vec<(usize, usize, f64)> = self
            .cost_hessian()
            .into_iter()
            .map(|(i, j, q)| (i, j, cost_mult * q))
            .collect();
        triplets.extend(voltage.iter());
        triplets.extend(self.shunt_hessian(x, lam_q));
        triplets.extend(self.current_hessian(multipliers.ineq));
        triplets.extend(self.soft_flow_hessian(multipliers.ineq));
        CsrMatrix::from_triplets(self.nx(), self.nx(), triplets).expect("indices in range")
    }
}

/// Solves `case`'s AC optimal power flow with MATPOWER's defaults; see [`ac_opf_with_options`].
pub fn ac_opf(case: &Case) -> Result<AcOpfSolution, PowerflowError> {
    ac_opf_with_options(case, &AcOpfOptions::default())
}

/// Solves `case`'s AC optimal power flow as MATPOWER's `runopf` does with MIPS, or with the
/// solver `options` choose (see the [module documentation](self)). A solve that the solver
/// doesn't finish is still returned, with its [`AcOpfSolution::status`].
///
/// # Errors
///
/// - the errors of [`Case::validate`]
/// - [`PowerflowError::ZeroImpedance`] for an in-service branch with `r = x = 0`
/// - [`PowerflowError::NoReferenceBus`] if no connected bus has type REF, where MATPOWER fails
///   too
/// - [`PowerflowError::MissingField`] if the case has no costs, and
///   [`PowerflowError::UnsupportedCost`] for costs [`OpfCosts`] refuses
/// - [`PowerflowError::UnsupportedGenerator`] for an in-service generator with a PQ capability
///   curve, or a dispatchable load with both reactive limits nonzero or a reactive output off
///   its power factor by more than 1e-6 p.u., which `makeAvl` rejects
/// - [`PowerflowError::Solver`] if the solver refuses `options`, such as MIPS's `xi` outside
///   `[0.5, 1)`
pub fn ac_opf_with_options(
    case: &Case,
    options: &AcOpfOptions,
) -> Result<AcOpfSolution, PowerflowError> {
    AcOpfModel::with_options(case, options)?.solve(case, options)
}

/// What an AC OPF reads from its case's values, in the order the checks run: the costs, the
/// variables' bounds, the linear rows, and the limited branches' limits, with the loads.
struct Inputs {
    costs: OpfCosts,
    xmin: Vec<f64>,
    xmax: Vec<f64>,
    a: CsrMatrix<f64>,
    l: Vec<f64>,
    u: Vec<f64>,
    /// The generators (internal) with a power factor row, the dispatchable loads
    power_factor: Vec<usize>,
    first_angle_row: usize,
    angle_limited: Vec<usize>,
    /// The caller's constraints, and the first of their rows and of their slacks' columns
    user: Vec<UserRow>,
    first_user_row: usize,
    first_user_slack: usize,
    /// The rows of `A` before the ties, and the ties' rows: in `A` when tied, and in the layout
    ///   always, as `map_start` maps onto it
    untied: usize,
    ties: Vec<TieRow>,
    /// The branches (internal) with a flow limit
    limited: Vec<usize>,
    flow_max: Vec<f64>,
    /// The indices among `limited` of the branches rated by current
    current: Vec<usize>,
    load: Vec<C64>,
}

impl Inputs {
    /// `shunts` are the switched shunts that are variables, by case row, and `soft` the soft
    /// limits, whose slacks follow them. `constraints` are the caller's, whose slacks come last.
    #[allow(clippy::too_many_arguments)]
    fn new(
        case: &Case,
        network: &Network,
        refs: &[usize],
        mode: IdenticalGenerators,
        shunts: &[usize],
        soft: &SoftLimits,
        constraints: &[LinearConstraint],
    ) -> Result<Inputs, PowerflowError> {
        let nb = network.bus_rows.len();
        let ng = network.gen_rows.len();
        let base = case.base_mva;
        let costs = OpfCosts::new(case, &network.gen_rows, true)?;
        let ny = costs.piecewise.len();
        for &row in &network.gen_rows {
            check_capability_curve(case, row)?;
        }
        let (va, vm, pg, qg, y) = (0, nb, 2 * nb, 2 * nb + ng, 2 * nb + 2 * ng);
        let b = y + ny;
        let limited: Vec<usize> = (0..network.branch_rows.len())
            .filter(|&k| {
                let rate = case.branch[network.branch_rows[k]].rate_a_mva;
                rate != 0.0 && rate < 1e10
            })
            .collect();
        let columns = Columns {
            va,
            vm: Some(vm),
            pg,
            qg: Some(qg),
        };
        let user = user_rows(case, network, constraints, columns)?;
        let mut slacks = slack_bounds(soft, nb, limited.len(), base);
        let s = b + shunts.len();
        let first_user_slack = s + slacks.len();
        slacks.extend(user.iter().flat_map(UserRow::slacks).map(|(_, size)| size));
        let nx = s + slacks.len();

        // The variables' bounds
        let mut xmin = vec![f64::NEG_INFINITY; nx];
        let mut xmax = vec![f64::INFINITY; nx];
        for &i in refs {
            let angle = case.bus[network.bus_rows[i]].va_deg.to_radians();
            (xmin[va + i], xmax[va + i]) = (angle, angle);
        }
        for (i, &row) in network.bus_rows.iter().enumerate() {
            xmin[vm + i] = case.bus[row].vmin_pu;
            xmax[vm + i] = case.bus[row].vmax_pu;
        }
        for (k, &row) in network.gen_rows.iter().enumerate() {
            let generator = &case.generator[row];
            (xmin[pg + k], xmax[pg + k]) = (generator.pmin_mw / base, generator.pmax_mw / base);
            (xmin[qg + k], xmax[qg + k]) = (generator.qmin_mvar / base, generator.qmax_mvar / base);
        }
        for (k, &row) in shunts.iter().enumerate() {
            let shunt = &case.switched_shunt[row];
            (xmin[b + k], xmax[b + k]) = (shunt.bmin_mvar / base, shunt.bmax_mvar / base);
        }
        xmin[s..].fill(0.0);
        xmax[s..].copy_from_slice(&slacks);

        // The linear constraints, block by block: vl, ang, ycon, then the caller's
        let mut rows = LinearRows::default();
        let mut power_factor_rows = Vec::new();
        for (k, &row) in network.gen_rows.iter().enumerate() {
            if let Some((p, q)) = power_factor(case, row)? {
                rows.push([(pg + k, p), (qg + k, q)], 0.0, 0.0);
                power_factor_rows.push(k);
            }
        }
        let first_angle_row = rows.len();
        let angle_limited = rows.angle_limits(case, network, va);
        rows.piecewise(&costs, pg, Some(qg), y);
        // The caller's constraints, before the ties, which a solve without them drops from the
        //   end
        let first_user_row = rows.len();
        let mut slack = first_user_slack;
        for row in &user {
            row.push(&mut rows, slack);
            slack += row.slacks().count();
        }
        let untied = rows.len();
        let free_q = |k: usize| power_factor_rows.binary_search(&k).is_err();
        let tied = ties(case, network, IdenticalGenerators::Tied);
        let ties = tie_rows(case, network, &tied, pg, Some((qg, &free_q)));
        if mode == IdenticalGenerators::Tied {
            rows.ties(&ties);
        }
        let (a, l, u) = rows.finish(nx);

        let flow_max = limited
            .iter()
            .map(|&k| (case.branch[network.branch_rows[k]].rate_a_mva / base).powi(2))
            .collect();
        let current = (0..limited.len())
            .filter(|&n| {
                case.branch[network.branch_rows[limited[n]]].rating_kind == RatingKind::Current
            })
            .collect();
        let load = network
            .bus_rows
            .iter()
            .map(|&row| C64::new(case.bus[row].pd_mw, case.bus[row].qd_mvar) / base)
            .collect();
        Ok(Inputs {
            costs,
            xmin,
            xmax,
            a,
            l,
            u,
            power_factor: power_factor_rows,
            first_angle_row,
            angle_limited,
            user,
            first_user_row,
            first_user_slack,
            untied,
            ties,
            limited,
            flow_max,
            current,
            load,
        })
    }
}

/// The AC optimal power flow of one network, built once and solved for many cases on it, as
/// [`AcModel`](crate::ac::AcModel) is for the power flow: each solve keeps the network, its
/// admittances and the problem's kept plans of its derivatives and Newton system, and reads only
/// the values that change.
///
/// [`AcOpfModel::solve`] takes the case the model was built from, or a copy with different
/// values, for example a load sweep or another hour of a day:
///
/// - **Read from the case:** the loads (`pd_mw`, `qd_mvar`); the generators' limits and data
///   (`pmin_mw`, `pmax_mw`, `qmin_mvar`, `qmax_mvar`, `pg_mw`, `qg_mvar`, `vg_pu`); the costs'
///   coefficients and breakpoints; the buses' voltage limits (`vmin_pu`, `vmax_pu`) and the
///   reference angles; and the branches' flow limits (`rate_a_mva`) and angle limits. Which
///   generators are identical ([`crate::opf::ties`]) follows from those values on each solve.
/// - **Read from the case,** under [`SwitchedShunts::Continuous`]: each switched shunt's range
///   (`bmin_mvar`, `bmax_mvar`), and its setting (`bs_mvar`) for the cold start.
/// - **Kept from the model:** the topology and the branches' electrical data (`r`, `x`, `b`,
///   taps and shifts), which make the admittances, with the bus shunts and, under
///   [`SwitchedShunts::Fixed`], the switched shunts' settings.
/// - **Refused** with [`PowerflowError::TopologyMismatch`]: a changed topology (as
///   [`AcModel::solve`](crate::ac::AcModel::solve) refuses), or a change to which branches are
///   limited (`rate_a_mva` becoming 0 or not) or rated by current (`rating_kind`), which
///   branches have angle limits, which
///   generators are dispatchable loads, a piecewise cost's number of points, or which
///   generators' quadratic cost coefficients are 0. Each of those fixes a matrix's pattern; a
///   case that changes one needs a new model. So does a switched shunt's bus or status, or the
///   number of switched shunts.
/// - **Built for** the options' [`switched_shunts`](AcOpfOptions::switched_shunts), and which
///   [`soft_limits`](AcOpfOptions::soft_limits) are soft with how many blocks each, and the
///   number of [`constraints`](AcOpfOptions::constraints) with each one's number of blocks
///   ([`AcOpfModel::with_options`]): a solve with options that choose otherwise is refused
///   with [`PowerflowError::OptionsMismatch`]. The blocks' sizes and prices, and the
///   constraints' terms and bounds, are read from each solve's options.
///
/// [`ac_opf_with_options`] is `AcOpfModel::with_options(case, options)?.solve(case, options)`, so a model's
/// solve of its own case gives the same results, bit for bit.
pub struct AcOpfModel {
    signature: Signature,
    network: Network,
    refs: Vec<usize>,
    admittances: Admittances,
    /// The problem with its plans, from the model's case; each solve copies it with its case's
    /// values
    problem: AcOpfProblem,
    /// What fixes the patterns beyond the topology, from the model's case
    power_factor: Vec<usize>,
    angle_limited: Vec<usize>,
    limited: Vec<usize>,
    /// Each piecewise cost's variable and number of segments
    piecewise: Vec<(CostVariable, usize)>,
    cost_hessian: Vec<(usize, usize)>,
    /// The structure the model was built for
    switched_shunts: SwitchedShunts,
    /// The soft limits the model was built for, whose number of blocks fixes its structure
    soft_limits: SoftLimits,
    /// Each of the caller's constraints' number of blocks, 0 for a hard one
    constraint_blocks: Vec<usize>,
    /// Each switched shunt's bus and status, from the model's case: they fix which are
    /// variables, or under `Fixed`, which the admittances hold
    shunt_signature: Vec<(usize, bool)>,
    /// The switched shunts that are variables, by case row, parallel to `b`
    shunts: Vec<usize>,
    /// Each switched shunt's setting that the admittances hold (MVAr), by case row: under
    /// `Fixed`, an in-service one's at a connected bus, and 0.0 otherwise
    fixed_mvar: Vec<f64>,
}

/// The switched shunts in service at a connected bus, by case row, with each one's bus
/// (internal)
fn connected_shunts(case: &Case, network: &Network) -> Vec<(usize, usize)> {
    if case.switched_shunt.is_empty() {
        return Vec::new();
    }
    let internal: HashMap<usize, usize> = network
        .bus_rows
        .iter()
        .enumerate()
        .map(|(i, &row)| (case.bus[row].bus_label, i))
        .collect();
    case.switched_shunt
        .iter()
        .enumerate()
        .filter(|(_, shunt)| shunt.status)
        .filter_map(|(row, shunt)| internal.get(&shunt.bus_label).map(|&i| (row, i)))
        .collect()
}

impl AcOpfModel {
    /// `nlpopf_solver`'s starting point for `case`, with the variables' bounds and the costs
    ///   from its `Inputs`: every angle at the first reference bus's, and each magnitude midway
    ///   between its limits, clipped to [0.5, 1.5]. Not MATPOWER's: each switched shunt at its
    ///   setting, moved into its range
    fn cold_point(&self, case: &Case, xmin: &[f64], xmax: &[f64], costs: &OpfCosts) -> Vec<f64> {
        let nb = self.network.bus_rows.len();
        let ng = self.network.gen_rows.len();
        let (va, vm, y) = (0, nb, 2 * nb + 2 * ng);
        let mut x0 = starting_point(xmin, xmax);
        x0[va..vm].fill(xmin[va + self.refs[0]]);
        for (i, &row) in self.network.bus_rows.iter().enumerate() {
            let bus = &case.bus[row];
            x0[vm + i] = (bus.vmax_pu.min(1.5) + bus.vmin_pu.max(0.5)) / 2.0;
        }
        let b = self.problem.b();
        if let Some(start) = helper_start(costs) {
            x0[y..b].fill(start);
        }
        // Each switched shunt at its setting, the formulation's starting point (D.4), within
        //   its range
        for (k, &row) in self.shunts.iter().enumerate() {
            let setting = case.switched_shunt[row].bs_mvar / case.base_mva;
            x0[b + k] = setting.max(xmin[b + k]).min(xmax[b + k]);
        }
        // Not MATPOWER's either: each soft limit's slacks at 0, the limit met, as a solve with
        //   it hard starts
        let s = self.problem.slack();
        x0[s..].fill(0.0);
        x0
    }

    /// The problem's layout for `case` (see `opf::Layout`), and the `Inputs` it was read from:
    ///   `[Va, Vm, Pg, Qg, y, b]`; the power balances `P`, then `Q`; the flow limits `Sf`, then
    ///   `St`; and the rows of `A` as `Inputs::new` pushes them, power factors, angle limits,
    ///   then the piecewise costs' segments, the caller's constraints and the ties
    fn layout(&self, case: &Case) -> Result<(Layout, Inputs), PowerflowError> {
        Network::new(case, check_impedance)?;
        self.signature.check(case)?;
        self.check_shunts(case)?;
        let mut inputs = Inputs::new(
            case,
            &self.network,
            &self.refs,
            IdenticalGenerators::Tied,
            &self.shunts,
            &self.soft_limits,
            &[],
        )?;
        // The cold start's slacks are 0 whatever their bounds, so the constraints needn't be read
        let slacks = 2 * self.constraint_blocks.iter().sum::<usize>();
        inputs.xmin.extend((0..slacks).map(|_| 0.0));
        inputs.xmax.extend((0..slacks).map(|_| f64::INFINITY));
        let network = &self.network;
        let buses = &network.bus_rows;
        let gens = &network.gen_rows;
        let branch = |k: &usize| network.branch_rows[*k];
        let mut layout = Layout::default();
        layout.columns.extend(buses.iter().map(|&row| Key::Va(row)));
        layout.columns.extend(buses.iter().map(|&row| Key::Vm(row)));
        layout.columns.extend(gens.iter().map(|&row| Key::Pg(row)));
        layout.columns.extend(gens.iter().map(|&row| Key::Qg(row)));
        layout.eq.extend(buses.iter().map(|&row| Key::P(row)));
        layout.eq.extend(buses.iter().map(|&row| Key::Q(row)));
        layout
            .ineq
            .extend(inputs.limited.iter().map(|k| Key::Sf(branch(k))));
        layout
            .ineq
            .extend(inputs.limited.iter().map(|k| Key::St(branch(k))));
        layout.rows.extend(
            inputs
                .power_factor
                .iter()
                .map(|&k| Key::PowerFactor(gens[k])),
        );
        layout
            .rows
            .extend(inputs.angle_limited.iter().map(|k| Key::Angle(branch(k))));
        layout.piecewise(&inputs.costs, gens);
        layout
            .columns
            .extend(self.shunts.iter().map(|&row| Key::Shunt(row)));
        let [kp, kq, kf] = soft_shape(&self.soft_limits);
        for (active, blocks) in [(true, kp), (false, kq)] {
            for &row in buses {
                for surplus in [true, false] {
                    layout
                        .columns
                        .extend((0..blocks).map(|j| Key::BalanceSlack(row, active, surplus, j)));
                }
            }
        }
        for k in &inputs.limited {
            layout
                .columns
                .extend((0..kf).map(|j| Key::FlowSlack(branch(k), j)));
        }
        for (n, &blocks) in self.constraint_blocks.iter().enumerate() {
            layout.rows.push(Key::Constraint(n));
            for above in [true, false] {
                layout
                    .columns
                    .extend((0..blocks).map(|j| Key::ConstraintSlack(n, above, j)));
            }
        }
        layout.rows.extend(inputs.ties.iter().map(|row| row.key));
        Ok((layout, inputs))
    }

    /// A warm start for this model's solve of `case` ([`OpfStart::Mapped`]) from `previous`,
    /// `from`'s solution of `from_case`: another model of the same case's tables, for example
    /// with a branch or a generator out of service.
    ///
    /// Each variable and multiplier is matched by what it belongs to, by case row: a bus's
    /// voltage and power balances, a generator's outputs, a branch's flow and angle limits, a
    /// piecewise cost's helper and segments, a dispatchable load's power factor. A match takes
    /// `previous`'s value, from its final iterate's multipliers
    /// ([`Solution::iterate_multipliers`]). A variable without one, such as a generator back in
    /// service, takes its cold start's value, and a multiplier 0, which the solver's shift
    /// raises. Both models' `cost_mult` must be the same, as for [`OpfStart::Warm`].
    ///
    /// Returns `PowerflowError::CaseMismatch` if the cases' tables differ in length, `case`'s
    /// or `from_case`'s errors as [`AcOpfModel::solve`] would return them, and
    /// `PowerflowError::Solver` (`Dimension`) if `previous` doesn't fit `from`'s problem.
    pub fn map_start(
        &self,
        case: &Case,
        from: &AcOpfModel,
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
        let (ours, inputs) = self.layout(case)?;
        let (theirs, _) = from.layout(from_case)?;
        let cold = self.cold_point(case, &inputs.xmin, &inputs.xmax, &inputs.costs);
        ours.map(&theirs, previous, &cold)
    }

    /// Builds the model of `case`'s network for the default options' structure, checking the
    /// case as [`ac_opf`] does: [`AcOpfModel::with_options`] with [`AcOpfOptions::default`].
    ///
    /// Returns the errors [`ac_opf`] returns before solving.
    pub fn new(case: &Case) -> Result<AcOpfModel, PowerflowError> {
        AcOpfModel::with_options(case, &AcOpfOptions::default())
    }

    /// Builds the model of `case`'s network for the structure `options` choose, checking the
    /// case as [`ac_opf_with_options`] does. The structure is `options`'
    /// [`switched_shunts`](AcOpfOptions::switched_shunts), whether the switched shunts are
    /// variables, its [`soft_limits`](AcOpfOptions::soft_limits)' number of blocks of each
    /// kind, which fix the slacks, and the number of its
    /// [`constraints`](AcOpfOptions::constraints) with each one's number of blocks. Its solves
    /// take options that choose the same, and any
    /// solver.
    ///
    /// Returns the errors [`ac_opf_with_options`] returns before solving.
    pub fn with_options(case: &Case, options: &AcOpfOptions) -> Result<AcOpfModel, PowerflowError> {
        let network = Network::new(case, check_impedance)?;
        let nb = network.bus_rows.len();
        let ng = network.gen_rows.len();
        let refs = reference_buses(case, &network)?;
        let mode = options.switched_shunts;
        let connected = connected_shunts(case, &network);
        let mut fixed_mvar = vec![0.0; case.switched_shunt.len()];
        let (shunts, shunt_buses): (Vec<usize>, Vec<usize>) = match mode {
            SwitchedShunts::Continuous => connected.iter().copied().unzip(),
            SwitchedShunts::Fixed => {
                for &(row, _) in &connected {
                    fixed_mvar[row] = case.switched_shunt[row].bs_mvar;
                }
                (Vec::new(), Vec::new())
            }
        };
        let inputs = Inputs::new(
            case,
            &network,
            &refs,
            IdenticalGenerators::Tied,
            &shunts,
            &options.soft_limits,
            &options.constraints,
        )?;
        let admittances = Admittances::new(
            case,
            &network.bus_rows,
            &network.branch_rows,
            &network.ends,
            mode == SwitchedShunts::Fixed,
        );

        // The limited branches' rows of the admittances, with their incidence
        let limited = &inputs.limited;
        let incidence = |end: fn(&(usize, usize)) -> usize| {
            CsrMatrix::from_triplets(
                limited.len(),
                nb,
                limited
                    .iter()
                    .enumerate()
                    .map(|(n, &k)| (n, end(&network.ends[k]), C64::new(1.0, 0.0))),
            )
            .expect("internal indices in range")
        };
        let all_buses: Vec<usize> = (0..nb).collect();
        let select = |m: &CsrMatrix<C64>| m.select(limited, &all_buses).expect("rows in range");
        let mut problem = AcOpfProblem {
            nb,
            ng,
            ny: inputs.costs.piecewise.len(),
            shunt_buses,
            identity: CsrMatrix::identity(nb),
            cf: incidence(|&(f, _)| f),
            yf: select(&admittances.yf),
            ct: incidence(|&(_, t)| t),
            yt: select(&admittances.yt),
            flow_max: inputs.flow_max.clone(),
            current: inputs
                .current
                .iter()
                .map(|&n| {
                    let (from, to) = network.ends[limited[n]];
                    CurrentLimit { n, from, to }
                })
                .collect(),
            soft: SoftPrices::new(&options.soft_limits, &inputs.user, case.base_mva),
            load: inputs.load.clone(),
            gen_buses: network.gen_buses.clone(),
            active: inputs.costs.active.clone(),
            reactive: inputs.costs.reactive.clone(),
            ybus: admittances.ybus.clone(),
            constraint_plans: None,
            hessian: None,
        };
        problem.constraint_plans = Some(ConstraintPlans::new(&problem));
        problem.hessian = Some(HessianPlans::new(&problem));
        let cost_hessian = cost_hessian_positions(&problem);
        Ok(AcOpfModel {
            signature: Signature::new(case),
            refs,
            admittances,
            problem,
            power_factor: inputs.power_factor,
            angle_limited: inputs.angle_limited,
            limited: inputs.limited,
            piecewise: piecewise_shape(&inputs.costs),
            cost_hessian,
            network,
            switched_shunts: mode,
            soft_limits: options.soft_limits.clone(),
            constraint_blocks: constraint_shape(&options.constraints),
            shunt_signature: shunt_signature(case),
            shunts,
            fixed_mvar,
        })
    }

    /// Refuses `case` if a switched shunt's bus or status differs from the model's case's, or
    /// the number of switched shunts does, naming the first such row (where one case has
    /// fewer rows, its first missing one, as a `bus_label`)
    fn check_shunts(&self, case: &Case) -> Result<(), PowerflowError> {
        let found = shunt_signature(case);
        let model = &self.shunt_signature;
        let mismatch = |row: usize, field| {
            Err(PowerflowError::TopologyMismatch {
                table: "switched_shunt",
                row: row + 1,
                field,
            })
        };
        for row in 0..model.len().max(found.len()) {
            match (model.get(row), found.get(row)) {
                (Some(a), Some(b)) if a == b => {}
                (Some(a), Some(b)) if a.0 == b.0 => return mismatch(row, "status"),
                _ => return mismatch(row, "bus_label"),
            }
        }
        Ok(())
    }

    /// Solves the AC optimal power flow for `case`, which must be the model's case or a copy
    /// with different values (see the type's documentation), as [`ac_opf_with_options`] does.
    ///
    /// Returns [`ac_opf_with_options`]'s errors, `PowerflowError::CaseMismatch` or
    /// `TopologyMismatch` for a case the model can't solve, and `OptionsMismatch` for options
    /// whose `switched_shunts` differs from the model's, whose `soft_limits` have a different
    /// number of blocks of any kind, or whose `constraints` differ in number or in any one's
    /// number of blocks.
    pub fn solve(
        &self,
        case: &Case,
        options: &AcOpfOptions,
    ) -> Result<AcOpfSolution, PowerflowError> {
        self.solve_from(case, options, OpfStart::Cold)
    }

    /// [`AcOpfModel::solve_from`] for each of `cases`, all from `start`, serially, in order: cases
    /// on this model's network with new values, such as a day's hours (see
    /// [`crate::opf::batch`]).
    pub fn solve_many(
        &self,
        cases: &[Case],
        options: &AcOpfOptions,
        start: OpfStart<'_>,
    ) -> Vec<Result<AcOpfSolution, PowerflowError>> {
        cases
            .iter()
            .map(|case| self.solve_from(case, options, start))
            .collect()
    }

    /// [`AcOpfModel::solve_many`] in parallel (feature `rayon`), on rayon's current pool, the model
    /// shared: bit for bit its results, in the same order, at any thread count.
    #[cfg(feature = "rayon")]
    pub fn par_solve_many(
        &self,
        cases: &[Case],
        options: &AcOpfOptions,
        start: OpfStart<'_>,
    ) -> Vec<Result<AcOpfSolution, PowerflowError>> {
        crate::opf::batch::par_map(cases, |case| self.solve_from(case, options, start))
    }

    /// [`AcOpfModel::solve`] from `start`: MATPOWER's starting point, exactly
    /// [`AcOpfModel::solve`]'s, or a previous solution of this model's (see [`OpfStart`]).
    ///
    /// Returns [`AcOpfModel::solve`]'s errors, and `PowerflowError::Solver` for a previous
    /// solution that doesn't fit the model's problem.
    pub fn solve_from(
        &self,
        case: &Case,
        options: &AcOpfOptions,
        start: OpfStart<'_>,
    ) -> Result<AcOpfSolution, PowerflowError> {
        if options.switched_shunts != self.switched_shunts {
            return Err(PowerflowError::OptionsMismatch {
                option: "switched_shunts",
            });
        }
        if soft_shape(&options.soft_limits) != soft_shape(&self.soft_limits) {
            return Err(PowerflowError::OptionsMismatch {
                option: "soft_limits",
            });
        }
        if constraint_shape(&options.constraints) != self.constraint_blocks {
            return Err(PowerflowError::OptionsMismatch {
                option: "constraints",
            });
        }
        Network::new(case, check_impedance)?;
        self.signature.check(case)?;
        self.check_shunts(case)?;
        let network = &self.network;
        let refs = &self.refs;
        let admittances = &self.admittances;
        let nb = network.bus_rows.len();
        let ng = network.gen_rows.len();
        let base = case.base_mva;
        let inputs = Inputs::new(
            case,
            network,
            refs,
            options.identical_generators,
            &self.shunts,
            &options.soft_limits,
            &options.constraints,
        )?;
        self.check_patterns(case, &inputs)?;
        let Inputs {
            costs,
            xmin,
            xmax,
            a,
            l,
            u,
            first_angle_row,
            angle_limited,
            user,
            first_user_row,
            first_user_slack,
            untied,
            ties,
            limited,
            flow_max,
            load,
            ..
        } = inputs;
        let mut problem = self.problem.clone();
        problem.flow_max = flow_max;
        problem.load = load;
        problem.active = costs.active.clone();
        problem.reactive = costs.reactive.clone();
        problem.soft = SoftPrices::new(&options.soft_limits, &user, base);
        if cost_hessian_positions(&problem) != self.cost_hessian {
            return Err(self.cost_mismatch(&problem));
        }
        let (va, vm, pg, qg) = (0, nb, 2 * nb, 2 * nb + ng);

        let x0 = self.cold_point(case, &xmin, &xmax, &costs);

        let constraints = Constraints {
            a: Some(a),
            l: Some(l),
            u: Some(u),
            xmin: Some(xmin),
            xmax: Some(xmax),
        };
        let refused = |error| PowerflowError::Solver { error };
        // A mapped start carries the ties' multipliers, which a solve without them drops
        let dropped = match options.identical_generators {
            IdenticalGenerators::Tied => 0,
            IdenticalGenerators::Independent => ties.len(),
        };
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
                OpfSolver::Mips(options) => mips_from(&problem, &constraints, start, options),
                OpfSolver::Mehrotra(options) => {
                    mehrotra_from(&problem, &constraints, start, options)
                }
            },
        )
        .map_err(refused)?;
        let residuals = kkt_residuals(&problem, &constraints, &solution.x, &solution.multipliers)
            .expect("the solver's multipliers fit its problem");

        // The results, back on the case's tables
        let x = &solution.x;
        let multipliers = &solution.multipliers;
        let v = problem.voltages(x);
        let nbus = case.bus.len();
        let mut vm_pu: Vec<f64> = case.bus.iter().map(|bus| bus.vm_pu).collect();
        let mut va_deg: Vec<f64> = case.bus.iter().map(|bus| bus.va_deg).collect();
        let (mut lam_p, mut lam_q) = (vec![0.0; nbus], vec![0.0; nbus]);
        let (mut mu_vmin, mut mu_vmax) = (vec![0.0; nbus], vec![0.0; nbus]);
        for (i, &row) in network.bus_rows.iter().enumerate() {
            vm_pu[row] = x[vm + i];
            va_deg[row] = x[va + i].to_degrees();
            lam_p[row] = multipliers.eq_nonlin[i] / base;
            lam_q[row] = multipliers.eq_nonlin[nb + i] / base;
            mu_vmin[row] = multipliers.lower[vm + i];
            mu_vmax[row] = multipliers.upper[vm + i];
        }
        let ngen = case.generator.len();
        let zeros = || vec![0.0; ngen];
        let (mut pg_mw, mut qg_mvar) = (zeros(), zeros());
        let (mut mu_pmin, mut mu_pmax, mut mu_qmin, mut mu_qmax) =
            (zeros(), zeros(), zeros(), zeros());
        let mut vg_pu: Vec<f64> = case.generator.iter().map(|g| g.vg_pu).collect();
        for (k, (&row, &bus)) in network.gen_rows.iter().zip(&network.gen_buses).enumerate() {
            pg_mw[row] = x[pg + k] * base;
            qg_mvar[row] = x[qg + k] * base;
            vg_pu[row] = x[vm + bus];
            mu_pmin[row] = multipliers.lower[pg + k] / base;
            mu_pmax[row] = multipliers.upper[pg + k] / base;
            mu_qmin[row] = multipliers.lower[qg + k] / base;
            mu_qmax[row] = multipliers.upper[qg + k] / base;
        }
        let nl = case.branch.len();
        let zeros = || vec![0.0; nl];
        let (mut pf_mw, mut qf_mvar, mut pt_mw, mut qt_mvar) = (zeros(), zeros(), zeros(), zeros());
        let (mut mu_sf, mut mu_st, mut mu_angmin, mut mu_angmax) =
            (zeros(), zeros(), zeros(), zeros());
        let i_from = admittances.yf.mul_vec(&v).expect("Yf has a column per bus");
        let i_to = admittances.yt.mul_vec(&v).expect("Yt has a column per bus");
        for (k, (&row, &(f, t))) in network.branch_rows.iter().zip(&network.ends).enumerate() {
            let sf = v[f] * i_from[k].conj() * base;
            let st = v[t] * i_to[k].conj() * base;
            (pf_mw[row], qf_mvar[row]) = (sf.re, sf.im);
            (pt_mw[row], qt_mvar[row]) = (st.re, st.im);
        }
        // MATPOWER's MU_SF for squared apparent power limits: 2 μ rate_a/baseMVA, per MVA.
        //   A current limit's, |S|² ≤ R²·Vm², is the objective's sensitivity to its rating
        //   too: 2 μ R Vm² per MVA, at that end's magnitude
        let nl2 = limited.len();
        for (n, &k) in limited.iter().enumerate() {
            let row = network.branch_rows[k];
            let rate = case.branch[row].rate_a_mva / base;
            mu_sf[row] = 2.0 * multipliers.ineq_nonlin[n] * rate / base;
            mu_st[row] = 2.0 * multipliers.ineq_nonlin[nl2 + n] * rate / base;
        }
        for c in &problem.current {
            let row = network.branch_rows[limited[c.n]];
            let (vf, vt) = (x[vm + c.from], x[vm + c.to]);
            mu_sf[row] *= vf * vf;
            mu_st[row] *= vt * vt;
        }
        // A soft limit's, |S|² ≤ (R·w + σ)², is 2 μ w (R·w + σ) per MVA
        if let Some(soft) = problem.soft_flows(x) {
            for (n, &k) in limited.iter().enumerate() {
                let row = network.branch_rows[k];
                let sigma = soft.sigma[n];
                let (mf, mt) = (multipliers.ineq_nonlin[n], multipliers.ineq_nonlin[nl2 + n]);
                mu_sf[row] = 2.0 * mf * soft.wf[n] * (soft.rf[n] + sigma) / base;
                mu_st[row] = 2.0 * mt * soft.wt[n] * (soft.rt[n] + sigma) / base;
            }
        }
        for (n, &k) in angle_limited.iter().enumerate() {
            let row = network.branch_rows[k];
            mu_angmin[row] = per_degree(multipliers.mu_l[first_angle_row + n]);
            mu_angmax[row] = per_degree(multipliers.mu_u[first_angle_row + n]);
        }
        let mut switched_bs_mvar = self.fixed_mvar.clone();
        let zeros = || vec![0.0; case.switched_shunt.len()];
        let (mut mu_bmin, mut mu_bmax) = (zeros(), zeros());
        let b = problem.b();
        for (k, &row) in self.shunts.iter().enumerate() {
            switched_bs_mvar[row] = x[b + k] * base;
            mu_bmin[row] = multipliers.lower[b + k] / base;
            mu_bmax[row] = multipliers.upper[b + k] / base;
        }
        // The soft limits' slacks, and their penalty
        let (kp, kq) = (problem.soft.p.len(), problem.soft.q.len());
        let mut p_imbalance_mw = vec![0.0; nbus];
        let mut q_imbalance_mvar = vec![0.0; nbus];
        let s = problem.slack();
        let balances = [
            (kp, s, &mut p_imbalance_mw),
            (kq, s + 2 * nb * kp, &mut q_imbalance_mvar),
        ];
        for (blocks, first, imbalance) in balances {
            if blocks > 0 {
                for (i, net) in problem.net_slack(x, first, blocks).into_iter().enumerate() {
                    imbalance[network.bus_rows[i]] = net * base;
                }
            }
        }
        let mut overload_mva = vec![0.0; nl];
        if let Some(soft) = problem.soft_flows(x) {
            for (n, &k) in limited.iter().enumerate() {
                overload_mva[network.branch_rows[k]] = soft.sigma[n] * base;
            }
        }
        let penalty = problem
            .slack_prices()
            .map(|(column, price)| price * x[column])
            .sum();
        let nc = user.len();
        let mut constraint_value = vec![0.0; nc];
        let (mut mu_constraint_lower, mut mu_constraint_upper) = (vec![0.0; nc], vec![0.0; nc]);
        let mut constraint_violation = vec![0.0; nc];
        let mut slacks = x[first_user_slack..].iter();
        for (n, row) in user.iter().enumerate() {
            constraint_value[n] = options.constraints[n].value(|variable| match variable {
                OpfVariable::Va(bus) => va_deg[bus],
                OpfVariable::Vm(bus) => vm_pu[bus],
                OpfVariable::Pg(generator) => pg_mw[generator],
                OpfVariable::Qg(generator) => qg_mvar[generator],
            });
            mu_constraint_lower[n] = multipliers.mu_l[first_user_row + n] / base;
            mu_constraint_upper[n] = multipliers.mu_u[first_user_row + n] / base;
            let violation: f64 = slacks.by_ref().take(row.slacks().count()).sum();
            constraint_violation[n] = violation * base;
        }

        Ok(AcOpfSolution {
            vm_pu,
            va_deg,
            lam_p,
            lam_q,
            mu_vmin,
            mu_vmax,
            pg_mw,
            qg_mvar,
            vg_pu,
            mu_pmin,
            mu_pmax,
            mu_qmin,
            mu_qmax,
            pf_mw,
            qf_mvar,
            pt_mw,
            qt_mvar,
            mu_sf,
            mu_st,
            mu_angmin,
            mu_angmax,
            switched_bs_mvar,
            mu_bmin,
            mu_bmax,
            p_imbalance_mw,
            q_imbalance_mvar,
            overload_mva,
            penalty,
            constraint_value,
            mu_constraint_lower,
            mu_constraint_upper,
            constraint_violation,
            objective: solution.f,
            status: solution.status,
            iterations: solution.iterations,
            residuals,
            solver: solution,
            first_attempt,
        })
    }

    /// Refuses `case` if its values change which rows or entries a matrix has, naming the
    /// first such element
    fn check_patterns(&self, case: &Case, inputs: &Inputs) -> Result<(), PowerflowError> {
        let network = &self.network;
        let first_difference = |model: &[usize], found: &[usize]| -> Option<usize> {
            let (mut i, mut j) = (0, 0);
            loop {
                match (model.get(i), found.get(j)) {
                    (Some(a), Some(b)) if a == b => (i, j) = (i + 1, j + 1),
                    (Some(&a), Some(&b)) => return Some(a.min(b)),
                    (Some(&a), None) | (None, Some(&a)) => return Some(a),
                    (None, None) => return None,
                }
            }
        };
        let mismatch = |table, row: usize, field| PowerflowError::TopologyMismatch {
            table,
            row: row + 1,
            field,
        };
        if let Some(k) = first_difference(&self.limited, &inputs.limited) {
            return Err(mismatch("branch", network.branch_rows[k], "rate_a_mva"));
        }
        // With the same branches limited, their indices among them name the same branches
        let current: Vec<usize> = self.problem.current.iter().map(|c| c.n).collect();
        if let Some(n) = first_difference(&current, &inputs.current) {
            let k = self.limited[n];
            return Err(mismatch("branch", network.branch_rows[k], "rating_kind"));
        }
        if let Some(k) = first_difference(&self.angle_limited, &inputs.angle_limited) {
            return Err(mismatch("branch", network.branch_rows[k], "angmin_deg"));
        }
        if let Some(k) = first_difference(&self.power_factor, &inputs.power_factor) {
            return Err(mismatch("gen", network.gen_rows[k], "pmin_mw"));
        }
        let piecewise = piecewise_shape(&inputs.costs);
        if piecewise != self.piecewise {
            let differing = (0..self.piecewise.len().max(piecewise.len()))
                .find(|&n| self.piecewise.get(n) != piecewise.get(n))
                .expect("the shapes differ");
            let variable = self
                .piecewise
                .get(differing)
                .or_else(|| piecewise.get(differing))
                .expect("one of them has it")
                .0;
            return Err(mismatch(
                "gencost",
                self.gencost_row(case, variable),
                "ncost",
            ));
        }
        Ok(())
    }

    /// The refusal for costs whose quadratic coefficients are 0 at other generators
    fn cost_mismatch(&self, problem: &AcOpfProblem) -> PowerflowError {
        let found = cost_hessian_positions(problem);
        let (nb, ng) = (self.network.bus_rows.len(), self.network.gen_rows.len());
        let column = self
            .cost_hessian
            .iter()
            .zip(&found)
            .find(|(a, b)| a != b)
            .map(|(a, b)| a.0.min(b.0))
            .or_else(|| self.cost_hessian.get(found.len()).map(|p| p.0))
            .or_else(|| found.get(self.cost_hessian.len()).map(|p| p.0))
            .expect("the positions differ");
        let k = column - 2 * nb;
        let (row, reactive) = if k < ng { (k, false) } else { (k - ng, true) };
        let ngen = self.signature.shape().1;
        let gen_row = self.network.gen_rows[row];
        PowerflowError::TopologyMismatch {
            table: "gencost",
            row: gen_row + if reactive { ngen } else { 0 } + 1,
            field: "quadratic",
        }
    }

    /// The `gencost` row of a cost: the generator's row, then the reactive costs after all the
    /// active ones
    fn gencost_row(&self, case: &Case, variable: CostVariable) -> usize {
        match variable {
            CostVariable::Active(k) => self.network.gen_rows[k],
            CostVariable::Reactive(k) => case.generator.len() + self.network.gen_rows[k],
        }
    }
}

/// Each switched shunt's bus and status, which fix a model's structure
fn shunt_signature(case: &Case) -> Vec<(usize, bool)> {
    case.switched_shunt
        .iter()
        .map(|shunt| (shunt.bus_label, shunt.status))
        .collect()
}

/// The positions of the costs' Hessian, which `cost_hessian` filters by nonzero coefficients
fn cost_hessian_positions(problem: &AcOpfProblem) -> Vec<(usize, usize)> {
    problem
        .cost_hessian()
        .into_iter()
        .map(|(i, j, _)| (i, j))
        .collect()
}

/// Each piecewise cost's variable and its number of segments, which fix its rows
fn piecewise_shape(costs: &OpfCosts) -> Vec<(CostVariable, usize)> {
    costs
        .piecewise
        .iter()
        .map(|cost| (cost.variable, cost.slopes.len()))
        .collect()
}

/// `PowerflowError::UnsupportedGenerator` if the generator at case row `row` has a PQ
/// capability curve, as MATPOWER's `hasPQcap` finds one: `Pc1` or `Pc2` nonzero, unless its
/// reactive limits and the curve's are all equal (a fixed reactive output).
fn check_capability_curve(case: &Case, row: usize) -> Result<(), PowerflowError> {
    let g = &case.generator[row];
    let fixed = [
        g.qmax_mvar,
        g.qc1max_mvar,
        g.qc1min_mvar,
        g.qc2max_mvar,
        g.qc2min_mvar,
    ]
    .iter()
    .all(|&q| q == g.qmin_mvar);
    if (g.pc1_mw != 0.0 || g.pc2_mw != 0.0) && !fixed {
        return Err(PowerflowError::UnsupportedGenerator {
            row,
            reason: "PQ capability curves aren't supported",
        });
    }
    Ok(())
}

/// `makeAvl`'s constant power factor for the generator at case row `row`, if it's a dispatchable
/// load (`Pmin < 0 = Pmax`) with a nonzero reactive limit: the coefficients `(sin θ, −cos θ)` of
/// `Pg` and `Qg` in the row `sin θ · Pg − cos θ · Qg = 0`, with `θ = atan2(Qlim, Pmin)` and
/// `Qlim` its nonzero reactive limit.
fn power_factor(case: &Case, row: usize) -> Result<Option<(f64, f64)>, PowerflowError> {
    let g = &case.generator[row];
    let base = case.base_mva;
    let is_load = g.pmin_mw < 0.0 && g.pmax_mw == 0.0;
    if !is_load || (g.qmin_mvar == 0.0 && g.qmax_mvar == 0.0) {
        return Ok(None);
    }
    let unsupported = |reason| PowerflowError::UnsupportedGenerator { row, reason };
    if g.qmin_mvar != 0.0 && g.qmax_mvar != 0.0 {
        return Err(unsupported(
            "a dispatchable load needs Qmin or Qmax equal to zero",
        ));
    }
    let (pmin, qg, pg) = (g.pmin_mw / base, g.qg_mvar / base, g.pg_mw / base);
    let qlim = if g.qmin_mvar == 0.0 {
        g.qmax_mvar
    } else {
        g.qmin_mvar
    } / base;
    if (qg - pg * qlim / pmin).abs() > 1e-6 {
        return Err(unsupported(
            "a dispatchable load's reactive output must match its power factor",
        ));
    }
    let theta = qlim.atan2(pmin);
    Ok(Some((theta.sin(), -theta.cos())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::case::SwitchedShunt;

    /// Four buses with a transformer, line charging, a bus shunt and two limited branches,
    /// and costs
    const CASE: &str = "function mpc = shunts
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.02 0 135 1 1.1 0.9;
2 1 50 20 2 5 1 0.98 -3 135 1 1.1 0.9;
3 2 30 10 0 0 1 1.01 4 135 1 1.1 0.9;
4 1 40 15 0 0 1 0.97 -6 135 1 1.1 0.9;
];
mpc.gen = [
1 0 0 100 -100 1 100 1 200 0 0 0 0 0 0 0 0 0 0 0 0;
3 40 0 100 -100 1 100 1 200 0 0 0 0 0 0 0 0 0 0 0 0;
];
mpc.branch = [
1 2 0.01 0.1 0.02 80 0 0 0 0 1 -360 360;
2 3 0.02 0.15 0.01 0 0 0 0.98 5 1 -360 360;
3 4 0.015 0.12 0.03 60 0 0 0 0 1 -360 360;
1 4 0.03 0.2 0 0 0 0 0 0 1 -360 360;
];
mpc.gencost = [
2 0 0 3 0.02 20 0;
2 0 0 3 0.03 25 0;
];
";

    /// The case with switched shunts at buses 2 and 4, two at bus 4, and the model's problem
    fn problem() -> AcOpfProblem {
        problem_rating(&[])
    }

    /// `problem()`'s, with the branches at `current` (case rows) rated by current
    fn problem_rating(current: &[usize]) -> AcOpfProblem {
        let mut case = Case::parse(CASE).unwrap();
        for &row in current {
            case.branch[row].rating_kind = RatingKind::Current;
        }
        for (bus, bs_mvar) in [(2, 10.0), (4, -5.0), (4, 15.0)] {
            case.switched_shunt.push(SwitchedShunt {
                bus_label: bus,
                status: true,
                bs_mvar,
                bmin_mvar: -20.0,
                bmax_mvar: 30.0,
            });
        }
        let model = AcOpfModel::new(&case).unwrap();
        assert_eq!(model.problem.shunt_buses, [1, 3, 3]);
        model.problem
    }

    /// A point with every voltage, output and susceptance away from 0 and 1
    fn point(problem: &AcOpfProblem) -> Vec<f64> {
        let (nb, b) = (problem.nb, problem.b());
        (0..problem.nx())
            .map(|j| match j {
                j if j < nb => -0.05 * j as f64,
                j if j < 2 * nb => 0.95 + 0.03 * (j - nb) as f64,
                j if j < b => 0.3 + 0.1 * j as f64,
                j => 0.12 - 0.07 * (j - b) as f64,
            })
            .collect()
    }

    fn lagrangian_gradient(problem: &AcOpfProblem, x: &[f64], lam: &[f64], mu: &[f64]) -> Vec<f64> {
        let (_, mut gradient) = problem.objective(x);
        let constraints = problem.constraints(x);
        for (i, j, v) in constraints.dg.iter() {
            gradient[j] += lam[i] * v;
        }
        for (i, j, v) in constraints.dh.iter() {
            gradient[j] += mu[i] * v;
        }
        gradient
    }

    fn dense(m: &CsrMatrix<f64>) -> Vec<Vec<f64>> {
        let (rows, cols) = m.shape();
        let mut out = vec![vec![0.0; cols]; rows];
        for (i, j, v) in m.iter() {
            out[i][j] += v;
        }
        out
    }

    fn assert_close(actual: f64, expected: f64, what: &str) {
        let scale = expected.abs().max(1.0);
        assert!(
            (actual - expected).abs() <= 1e-6 * scale,
            "{what}: {actual} against the finite difference {expected}"
        );
    }

    #[test]
    // Each column is a finite difference of its own, indexing every row
    #[allow(clippy::needless_range_loop)]
    fn the_switched_shunts_derivatives_match_finite_differences() {
        let problem = problem();
        let x = point(&problem);
        let (nx, h) = (problem.nx(), 1e-6);
        let constraints = problem.constraints(&x);
        let dg = dense(&constraints.dg);
        let moved = |j: usize, step: f64| {
            let mut x = x.clone();
            x[j] += step;
            x
        };
        // The balance's Jacobian, the susceptances' columns and every other
        for j in 0..nx {
            let (up, down) = (
                problem.constraints(&moved(j, h)),
                problem.constraints(&moved(j, -h)),
            );
            for i in 0..constraints.g.len() {
                let fd = (up.g[i] - down.g[i]) / (2.0 * h);
                assert_close(dg[i][j], fd, &format!("dg[{i}][{j}]"));
            }
        }
        // The Lagrangian's Hessian, by the gradient's finite differences
        let lam: Vec<f64> = (0..constraints.g.len())
            .map(|i| 1.0 + 0.1 * i as f64)
            .collect();
        let mu: Vec<f64> = (0..constraints.h.len())
            .map(|i| 0.5 + 0.2 * i as f64)
            .collect();
        let multipliers = NonlinearMultipliers {
            eq: &lam,
            ineq: &mu,
        };
        let hessian = dense(&problem.lagrangian_hessian(&x, multipliers, 1.0));
        for j in 0..nx {
            let up = lagrangian_gradient(&problem, &moved(j, h), &lam, &mu);
            let down = lagrangian_gradient(&problem, &moved(j, -h), &lam, &mu);
            for i in 0..nx {
                let fd = (up[i] - down[i]) / (2.0 * h);
                assert_close(hessian[i][j], fd, &format!("H[{i}][{j}]"));
            }
        }
        // The susceptances have no cost
        let (_, gradient) = problem.objective(&x);
        assert!(gradient[problem.b()..].iter().all(|&g| g == 0.0));
    }

    #[test]
    fn the_planned_hessian_matches_the_direct_one_bit_for_bit_with_switched_shunts() {
        let problem = problem();
        let x = point(&problem);
        let v = problem.voltages(&x);
        let constraints = problem.constraints(&x);
        let lam: Vec<f64> = (0..constraints.g.len())
            .map(|i| 0.3 - 0.07 * i as f64)
            .collect();
        let mu: Vec<f64> = (0..constraints.h.len())
            .map(|i| 0.4 + 0.1 * i as f64)
            .collect();
        let multipliers = NonlinearMultipliers {
            eq: &lam,
            ineq: &mu,
        };
        let mut planned = CsrMatrix::from_triplets(0, 0, vec![]).unwrap();
        assert!(problem.planned_lagrangian_hessian(&x, &v, &multipliers, 1e-4, &mut planned));
        let direct = problem.direct_lagrangian_hessian(&x, &v, &multipliers, 1e-4);
        assert_eq!(planned, direct);
    }

    /// Branch 1–2 (case row 0) rated by current and branch 3–4 (row 2) by apparent power, the
    /// two limited branches
    fn current_problem() -> AcOpfProblem {
        let problem = problem_rating(&[0]);
        assert_eq!(
            problem.current,
            [CurrentLimit {
                n: 0,
                from: 0,
                to: 1
            }]
        );
        problem
    }

    #[test]
    // Each column is a finite difference of its own, indexing every row
    #[allow(clippy::needless_range_loop)]
    fn the_current_limits_and_their_derivatives_match_finite_differences() {
        let problem = current_problem();
        let x = point(&problem);
        let (nb, nx, h) = (problem.nb, problem.nx(), 1e-6);
        let constraints = problem.constraints(&x);

        // The limits: |S|² − R²·Vm² at the current-rated branch's ends, |S|² − R² at the other's
        let v = problem.voltages(&x);
        let apparent = problem_rating(&[]).constraints(&x);
        let (nl2, rate) = (2, (80.0_f64 / 100.0).powi(2));
        for (row, bus) in [(0, 0), (nl2, 1)] {
            let s2 = apparent.h[row] + rate;
            assert_close(
                constraints.h[row],
                s2 - rate * v[bus].norm_sqr(),
                "a current limit",
            );
        }
        for row in [1, nl2 + 1] {
            assert_eq!(
                constraints.h[row], apparent.h[row],
                "an apparent power limit"
            );
        }

        // Their Jacobian, every column
        let dh = dense(&constraints.dh);
        let moved = |j: usize, step: f64| {
            let mut x = x.clone();
            x[j] += step;
            x
        };
        for j in 0..nx {
            let (up, down) = (
                problem.constraints(&moved(j, h)),
                problem.constraints(&moved(j, -h)),
            );
            for i in 0..constraints.h.len() {
                let fd = (up.h[i] - down.h[i]) / (2.0 * h);
                assert_close(dh[i][j], fd, &format!("dh[{i}][{j}]"));
            }
        }
        // The current limits add to their ends' magnitudes' columns only
        let apparent_dh = dense(&apparent.dh);
        for (i, row) in dh.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                let own = (i == 0 && j == nb) || (i == nl2 && j == nb + 1);
                if !own {
                    assert_eq!(value, apparent_dh[i][j], "dh[{i}][{j}]");
                }
            }
        }

        // The Lagrangian's Hessian, by the gradient's finite differences
        let lam: Vec<f64> = (0..constraints.g.len())
            .map(|i| 1.0 + 0.1 * i as f64)
            .collect();
        let mu: Vec<f64> = (0..constraints.h.len())
            .map(|i| 0.5 + 0.2 * i as f64)
            .collect();
        let multipliers = NonlinearMultipliers {
            eq: &lam,
            ineq: &mu,
        };
        let hessian = dense(&problem.lagrangian_hessian(&x, multipliers, 1.0));
        for j in 0..nx {
            let up = lagrangian_gradient(&problem, &moved(j, h), &lam, &mu);
            let down = lagrangian_gradient(&problem, &moved(j, -h), &lam, &mu);
            for i in 0..nx {
                let fd = (up[i] - down[i]) / (2.0 * h);
                assert_close(hessian[i][j], fd, &format!("H[{i}][{j}]"));
            }
        }
    }

    #[test]
    fn the_planned_hessian_matches_the_direct_one_bit_for_bit_with_current_limits() {
        let problem = current_problem();
        let x = point(&problem);
        let v = problem.voltages(&x);
        let constraints = problem.constraints(&x);
        let lam: Vec<f64> = (0..constraints.g.len())
            .map(|i| 0.3 - 0.07 * i as f64)
            .collect();
        let mu: Vec<f64> = (0..constraints.h.len())
            .map(|i| 0.4 + 0.1 * i as f64)
            .collect();
        let multipliers = NonlinearMultipliers {
            eq: &lam,
            ineq: &mu,
        };
        let mut planned = CsrMatrix::from_triplets(0, 0, vec![]).unwrap();
        assert!(problem.planned_lagrangian_hessian(&x, &v, &multipliers, 1e-4, &mut planned));
        let direct = problem.direct_lagrangian_hessian(&x, &v, &multipliers, 1e-4);
        assert_eq!(planned, direct);
    }

    /// `current_problem()`'s case with every kind of limit soft: three blocks of real balance,
    /// two of reactive and three of flow, the last unbounded. The prices are small, so that
    /// the gradient's finite differences don't lose the Hessian to cancellation.
    fn soft_problem() -> AcOpfProblem {
        let mut case = Case::parse(CASE).unwrap();
        case.branch[0].rating_kind = RatingKind::Current;
        for (bus, bs_mvar) in [(2, 10.0), (4, -5.0), (4, 15.0)] {
            case.switched_shunt.push(SwitchedShunt {
                bus_label: bus,
                status: true,
                bs_mvar,
                bmin_mvar: -20.0,
                bmax_mvar: 30.0,
            });
        }
        let options = AcOpfOptions {
            soft_limits: soft_limits(),
            ..AcOpfOptions::default()
        };
        AcOpfModel::with_options(&case, &options).unwrap().problem
    }

    fn soft_limits() -> SoftLimits {
        let blocks = [(2.0, 1.0), (50.0, 5.0), (f64::INFINITY, 20.0)];
        SoftLimits {
            p_balance: Some(Penalty::new(blocks).unwrap()),
            q_balance: Some(Penalty::new([(3.0, 2.0), (f64::INFINITY, 4.0)]).unwrap()),
            flow: Some(Penalty::new(blocks).unwrap()),
        }
    }

    /// `point()`, with each slack small and positive
    fn soft_point(problem: &AcOpfProblem) -> Vec<f64> {
        let mut x = point(problem);
        let s = problem.slack();
        for (j, x) in x[s..].iter_mut().enumerate() {
            *x = 0.01 + 0.003 * j as f64;
        }
        x
    }

    #[test]
    fn the_soft_limits_have_a_slack_per_block_and_direction() {
        let problem = soft_problem();
        let hard = current_problem();
        let (nb, nl) = (problem.nb, problem.flow_max.len());
        assert_eq!(problem.slack(), hard.nx());
        assert_eq!(problem.nx(), hard.nx() + 2 * nb * (3 + 2) + nl * 3);
        // In per unit at base 100: prices times it, sizes divided by it
        assert_eq!(problem.soft.p, [100.0, 500.0, 2000.0]);
        assert_eq!(problem.soft.q, [200.0, 400.0]);
        let bounds = slack_bounds(&soft_limits(), nb, nl, 100.0);
        assert_eq!(bounds.len(), problem.nx() - problem.slack());
        assert_eq!(
            bounds[..8],
            [
                0.02,
                0.5,
                f64::INFINITY,
                0.02,
                0.5,
                f64::INFINITY,
                0.02,
                0.5
            ]
        );
    }

    #[test]
    fn the_soft_limits_add_their_slacks_and_penalties() {
        let problem = soft_problem();
        let hard = current_problem();
        let x = soft_point(&problem);
        let s = problem.slack();
        let (nb, nl) = (problem.nb, problem.flow_max.len());
        let (f, gradient) = problem.objective(&x);
        let (f_hard, _) = hard.objective(&x[..s]);
        let penalty: f64 = problem.slack_prices().map(|(j, price)| price * x[j]).sum();
        assert_close(f, f_hard + penalty, "the objective");
        for (j, price) in problem.slack_prices() {
            assert_eq!(gradient[j], price);
        }

        // Each balance: the hard one's mismatch plus the surplus less the shortfall
        let (soft, hard) = (problem.constraints(&x), hard.constraints(&x[..s]));
        let sum = |from: usize, n: usize| x[from..from + n].iter().sum::<f64>();
        for i in 0..nb {
            let p = s + 6 * i;
            let q = s + 6 * nb + 4 * i;
            assert_close(soft.g[i], hard.g[i] + sum(p, 3) - sum(p + 3, 3), "P");
            assert_close(
                soft.g[nb + i],
                hard.g[nb + i] + sum(q, 2) - sum(q + 2, 2),
                "Q",
            );
        }
        // Each flow limit: |S|² − (r + σ)², its ends sharing σ. Branch 1–2 (limited row 0)
        //   is current-rated, r = R·Vm, and branch 3–4 (row 1) apparent power, r = R
        let v = problem.voltages(&x);
        let flows = problem.flow_slack();
        for (n, rating, ends) in [(0, 0.8, Some((0, 1))), (1, 0.6, None)] {
            let sigma = sum(flows + 3 * n, 3);
            let (wf, wt) = ends.map_or((1.0, 1.0), |(f, t)| (v[f].norm(), v[t].norm()));
            for (row, w) in [(n, wf), (nl + n, wt)] {
                let s2 = hard.h[row] + (rating * w).powi(2);
                assert_close(
                    soft.h[row],
                    s2 - (rating * w + sigma).powi(2),
                    "a flow limit",
                );
            }
        }
    }

    #[test]
    // Each column is a finite difference of its own, indexing every row
    #[allow(clippy::needless_range_loop)]
    fn the_soft_limits_derivatives_match_finite_differences() {
        let problem = soft_problem();
        let x = soft_point(&problem);
        let (nx, h) = (problem.nx(), 1e-6);
        let constraints = problem.constraints(&x);
        let (dg, dh) = (dense(&constraints.dg), dense(&constraints.dh));
        let moved = |j: usize, step: f64| {
            let mut x = x.clone();
            x[j] += step;
            x
        };
        for j in 0..nx {
            let (up, down) = (
                problem.constraints(&moved(j, h)),
                problem.constraints(&moved(j, -h)),
            );
            for i in 0..constraints.g.len() {
                let fd = (up.g[i] - down.g[i]) / (2.0 * h);
                assert_close(dg[i][j], fd, &format!("dg[{i}][{j}]"));
            }
            for i in 0..constraints.h.len() {
                let fd = (up.h[i] - down.h[i]) / (2.0 * h);
                assert_close(dh[i][j], fd, &format!("dh[{i}][{j}]"));
            }
        }
        let lam: Vec<f64> = (0..constraints.g.len())
            .map(|i| 1.0 + 0.1 * i as f64)
            .collect();
        let mu: Vec<f64> = (0..constraints.h.len())
            .map(|i| 0.5 + 0.2 * i as f64)
            .collect();
        let multipliers = NonlinearMultipliers {
            eq: &lam,
            ineq: &mu,
        };
        let hessian = dense(&problem.lagrangian_hessian(&x, multipliers, 1.0));
        for j in 0..nx {
            let up = lagrangian_gradient(&problem, &moved(j, h), &lam, &mu);
            let down = lagrangian_gradient(&problem, &moved(j, -h), &lam, &mu);
            for i in 0..nx {
                let fd = (up[i] - down[i]) / (2.0 * h);
                assert_close(hessian[i][j], fd, &format!("H[{i}][{j}]"));
            }
        }
    }

    #[test]
    fn the_planned_hessian_matches_the_direct_one_bit_for_bit_with_soft_limits() {
        let problem = soft_problem();
        let x = soft_point(&problem);
        let v = problem.voltages(&x);
        let constraints = problem.constraints(&x);
        let lam: Vec<f64> = (0..constraints.g.len())
            .map(|i| 0.3 - 0.07 * i as f64)
            .collect();
        let mu: Vec<f64> = (0..constraints.h.len())
            .map(|i| 0.4 + 0.1 * i as f64)
            .collect();
        let multipliers = NonlinearMultipliers {
            eq: &lam,
            ineq: &mu,
        };
        let mut planned = CsrMatrix::from_triplets(0, 0, vec![]).unwrap();
        assert!(problem.planned_lagrangian_hessian(&x, &v, &multipliers, 1e-4, &mut planned));
        let direct = problem.direct_lagrangian_hessian(&x, &v, &multipliers, 1e-4);
        assert_eq!(planned, direct);
    }

    #[test]
    fn the_constraints_come_after_the_soft_limits_and_before_the_ties() {
        // As the DC OPF's (`the_constraints_rows_come_before_the_ties`): a solve without the
        //   ties drops their rows from the end, so they must be last
        let mut case = Case::parse(CASE).unwrap();
        let twin = case.generator[0].clone();
        let costs = case.gencost.as_mut().unwrap();
        costs.insert(1, costs[0].clone());
        case.generator.insert(1, twin);
        let blocks = [(1.0, 2.0), (f64::INFINITY, 3.0)];
        let options = AcOpfOptions {
            soft_limits: soft_limits(),
            constraints: vec![
                LinearConstraint::new([(OpfVariable::Pg(0), 1.0)], 0.0, 30.0),
                LinearConstraint::new([(OpfVariable::Vm(1), 100.0)], 90.0, 101.0)
                    .soft(Penalty::new(blocks).unwrap()),
            ],
            ..AcOpfOptions::default()
        };
        let model = AcOpfModel::with_options(&case, &options).unwrap();
        let (layout, inputs) = model.layout(&case).unwrap();
        assert!(layout.tie_rows() > 0);
        let n = layout.rows.len() - layout.tie_rows();
        assert_eq!(
            layout.rows[n - 2..n],
            [Key::Constraint(0), Key::Constraint(1)]
        );
        let nx = model.problem.nx();
        assert_eq!((layout.columns.len(), inputs.xmin.len()), (nx, nx));
        assert_eq!(
            layout.columns[nx - 4..],
            [(true, 0), (true, 1), (false, 0), (false, 1)]
                .map(|(above, j)| Key::ConstraintSlack(1, above, j))
        );
        assert_eq!(model.problem.soft.rows, [200.0, 300.0, 200.0, 300.0]);
    }

    #[test]
    fn a_penalty_is_checked_and_costs_its_blocks_in_order() {
        let penalty = Penalty::new([(2.0, 1000.0), (50.0, 5000.0), (f64::INFINITY, 1e6)]).unwrap();
        assert_eq!(penalty.cost(0.0), 0.0);
        assert_eq!(penalty.cost(-1.5), 1500.0);
        assert_eq!(penalty.cost(10.0), 2000.0 + 8.0 * 5000.0);
        assert_eq!(penalty.cost(60.0), 2000.0 + 250_000.0 + 8e6);
        let bounded = Penalty::new([(2.0, 1.0)]).unwrap();
        assert_eq!(bounded.cost(2.0), 2.0);
        assert_eq!(bounded.cost(2.5), f64::INFINITY);
        for blocks in [
            vec![],
            vec![(0.0, 1.0)],
            vec![(f64::NAN, 1.0)],
            vec![(f64::INFINITY, 1.0), (1.0, 2.0)],
            vec![(1.0, -1.0)],
            vec![(1.0, f64::INFINITY)],
            vec![(1.0, 2.0), (1.0, 1.0)],
        ] {
            assert!(
                matches!(
                    Penalty::new(blocks.clone()),
                    Err(PowerflowError::InvalidPenalty { .. })
                ),
                "{blocks:?}"
            );
        }
    }
}
