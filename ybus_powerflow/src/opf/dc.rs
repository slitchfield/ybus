//! The DC optimal power flow, computed as MATPOWER's `rundcopf` computes it with MIPS.
//!
//! The model follows MATPOWER 8.1's `opf_setup` for the DC case, after `ext2int` (isolated
//! buses, and generators and branches that are out of service or touch one, are left out):
//!
//! - **Variables** `x = [Va, Pg, y]`: the connected buses' angles (rad), the in-service
//!   generators' outputs (p.u.), and one helper variable per piecewise linear cost. Every bus of
//!   type REF has its angle fixed at the case's by equal bounds (with no `bustypes`: a REF bus
//!   needs no generator here), and each output is bounded by `Pmin` and `Pmax`.
//! - **Linear constraints,** in `opf_setup`'s order:
//!   - `Pmis`: the power balance `B Va − Cg Pg = −(Pd + Gs)/baseMVA − Pbusinj`, one row per bus
//!   - `Pf`: the flow limits `−(rate_a/baseMVA + Pfinj) ≤ Bf Va ≤ rate_a/baseMVA − Pfinj`, on the
//!     branches with `0 < |rate_a| < 1e10` (MATPOWER tests `rate_a ≠ 0`)
//!   - `ang`: `makeAang`'s angle difference limits
//!   - `ycon`: `makeAy`'s segment constraints, `mⱼ Pg − y ≤ bⱼ`
//!   - then, not MATPOWER's: the ties of identical generators' outputs, `Pg_i − Pg_lead = 0`,
//!     unless the options' `identical_generators` is
//!     [`IdenticalGenerators::Independent`] (see [`crate::opf::ties`])
//! - **Objective:** `½ Pgᵀ diag(Q) Pg + cᵀ Pg + Σ y`, from [`OpfCosts`]; the constant terms are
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
use crate::opf::cost::OpfCosts;
use crate::opf::ties::ties;
use crate::opf::{
    helper_start, per_degree, reference_buses, solve_with_fallback, starting_point, tie_rows,
    IdenticalGenerators, Key, Layout, LinearRows, OpfSolver, OpfStart, WarmStart,
};
use crate::powerflow_error::PowerflowError;
use crate::topology::{Network, Signature};

/// The DC optimal power flow's options.
#[derive(Clone, Copy, Debug, PartialEq)]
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
}

impl Default for DcOpfOptions {
    fn default() -> Self {
        let mut mips = MipsOptions::default();
        mips.feastol = 5e-6;
        DcOpfOptions {
            solver: OpfSolver::Mips(mips),
            identical_generators: IdenticalGenerators::Tied,
            fallback: Some(DcOpfOptions::mehrotra().solver),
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
        }
    }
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
    /// The total cost ($/hr), including the costs' constant terms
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
    /// The solver's own result, on the model's variables `[Va, Pg, y]` and constraints, with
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
    DcOpfModel::new(case)?.solve(case, options)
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
/// [`dc_opf_with_options`] is `DcOpfModel::new(case)?.solve(case, options)`, so a model's solve
/// of its own case gives the same results, bit for bit.
pub struct DcOpfModel {
    signature: Signature,
    network: Network,
    bdc: Bdc,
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
        let mut x0 = starting_point(xmin, xmax);
        x0[va..pg].fill(xmin[va + refs[0]]);
        if let Some(start) = helper_start(costs) {
            x0[y..].fill(start);
        }
        x0
    }

    /// The problem's layout for `case` (see `opf::Layout`), and its cold start: `[Va, Pg, y]`,
    ///   and the rows of `A` as `solve_from` pushes them, the power balances `P`, the flow
    ///   limits, the angle limits, then the piecewise costs' segments
    fn layout(&self, case: &Case) -> Result<(Layout, Vec<f64>), PowerflowError> {
        Network::new(case, check_reactance)?;
        self.signature.check(case)?;
        let network = &self.network;
        let refs = reference_buses(case, network)?;
        let costs = OpfCosts::new(case, &network.gen_rows, false)?;
        let nx = network.bus_rows.len() + network.gen_rows.len() + costs.piecewise.len();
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
            .extend(self.limited(case).into_iter().map(|k| Key::Flow(branch(k))));
        layout.rows.extend(
            angle_limits(case, &network.branch_rows)
                .into_iter()
                .map(|(k, _, _)| Key::Angle(branch(k))),
        );
        layout.piecewise(&costs, &network.gen_rows);
        let ties = ties(case, network, IdenticalGenerators::Tied);
        let pg = network.bus_rows.len();
        layout.rows.extend(
            tie_rows(case, network, &ties, pg, None)
                .iter()
                .map(|row| row.key),
        );
        let (xmin, xmax) = self.bounds(case, &refs, nx);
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

    /// Builds the model of `case`'s network, checking the case as [`dc_opf`] does before its
    /// costs.
    ///
    /// Returns [`PowerflowError::ZeroReactance`], [`PowerflowError::NoReferenceBus`], or the
    /// errors of [`Case::validate`].
    pub fn new(case: &Case) -> Result<DcOpfModel, PowerflowError> {
        let network = Network::new(case, check_reactance)?;
        reference_buses(case, &network)?;
        let nb = network.bus_rows.len();
        let bdc = Bdc::new(case, nb, &network.branch_rows, &network.ends);
        Ok(DcOpfModel {
            signature: Signature::new(case),
            network,
            bdc,
        })
    }

    /// Solves the DC optimal power flow for `case`, which must be the model's case or a copy
    /// with different values (see the type's documentation), as [`dc_opf_with_options`] does.
    ///
    /// Returns [`dc_opf_with_options`]'s errors, and `PowerflowError::CaseMismatch` or
    /// `TopologyMismatch` for a case on another network.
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
        Network::new(case, check_reactance)?;
        self.signature.check(case)?;
        let network = &self.network;
        let nb = network.bus_rows.len();
        let ng = network.gen_rows.len();
        let base = case.base_mva;
        let refs = reference_buses(case, network)?;
        let costs = OpfCosts::new(case, &network.gen_rows, false)?;
        let ny = costs.piecewise.len();
        let Bdc {
            bbus,
            bf,
            pbusinj_pu,
            pfinj_pu,
        } = &self.bdc;
        let (va, pg, y) = (0, nb, nb + ng);
        let nx = nb + ng + ny;

        let (xmin, xmax) = self.bounds(case, &refs, nx);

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
            rows.push(angles.chain(outputs), mismatch, mismatch);
        }
        let limited = self.limited(case);
        for &k in &limited {
            let (cols, values) = bf.outer(k).expect("an internal branch");
            let rate = case.branch[network.branch_rows[k]].rate_a_mva / base;
            rows.push(
                cols.iter().zip(values).map(|(&j, &b)| (va + j, b)),
                -(rate + pfinj_pu[k]),
                rate - pfinj_pu[k],
            );
        }
        let first_angle_row = rows.len();
        let angle_limited = rows.angle_limits(case, network, va);
        rows.piecewise(&costs, pg, None, y);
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
        c[y..].fill(1.0);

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
            objective: solution.f + constant,
            status: solution.status,
            iterations: solution.iterations,
            residuals,
            solver: solution,
            first_attempt,
        })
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
