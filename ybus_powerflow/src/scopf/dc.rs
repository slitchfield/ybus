//! The DC security-constrained OPF of Challenge 1 (S5 of `docs/ScopfChecklist.md`): the DC
//! contingency check, the cuts it chooses, and the screening loop that adds them,
//! [`dc_scopf`].
//!
//! [`DcCheck`] takes a base case DC point, the OPF's angles and outputs, and finds each
//! contingency's post-outage DC flows and their overloads against the contingency ratings
//! (RATE_C, as [`GoInstance::contingency_case`] sets them):
//!
//! - **A branch outage** `k` moves its flow onto the rest of the network:
//!   `f′ = f + LODF[:,k]·f_k`, from one LODF column ([`DcSensitivity::lodf_columns`]).
//!   An outage that islands the network (a bridge) isn't checked ([`Unchecked::Islands`]).
//! - **A generator outage** is made up by its participants, as the evaluator's response (the
//!   formulation's equation 86) sets their outputs: each `max(pmin, min(pmax, p + α·Δ))`, the
//!   others at their base outputs. DC has no losses, so `Δ` is the one at which the
//!   participants make up the lost output exactly, found exactly, their total being piecewise
//!   linear in it. The flows change by one solve of the changed injections. If they can't
//!   make it up, the outage isn't checked ([`Unchecked::Short`]).
//! - **A contingency with no event,** or one on equipment already out of service, leaves the
//!   base flows, which are still checked against the contingency ratings.
//!
//! The base flows are the given angles' (`Bf·Va` with the phase shifts), so they're what a
//! constraint written in those angles evaluates to, even where the OPF's balance is soft. A
//! rating is taken as the evaluator takes it, literally: a RATE_C of 0 allows no flow.
//!
//! [`DcCheck::cut`] writes one branch's post-outage flow as a [`LinearConstraint`] on the
//! base case's angles and outputs, bounded by its contingency rating, for a DC OPF to keep
//! (made soft by [`contingency_flow_penalty`], as the evaluator prices it):
//!
//! - **A branch outage** `k`: `f_l + LODF_lk·f_k`, each base flow `Bf·Va` plus its phase
//!   shift's constant, which goes in the bounds. Exact at any point.
//! - **A generator outage** is linearised at the response the check finds at the given point:
//!   the participants it finds at a limit held there, the rest sharing the lost output less
//!   what the held ones make up by `α`. With `w_l` the `α`-weighted mean of branch `l`'s PTDF
//!   over those free to move, the flow is `f_l + Σ (w_l − PTDF_l,g)·p_g` over the lost
//!   generators and the held participants, plus `Σ (PTDF_l,j − w_l)·lim_j` over the held ones:
//!   every injection it moves balanced, so it doesn't depend on the slack. Exact at that
//!   point, and wherever the same participants are at their limits; elsewhere, a later check
//!   finds it out. If none is free to move, the reference bus takes up the rest.
//!
//! [`DcCheck::output_cuts`] writes the same flows on the outputs alone, for an AC OPF
//! ([`ac_scopf`](super::ac::ac_scopf)): each base flow by PTDF, `Σ PTDF_l,g·p_g` over every
//! generator in service, plus the constant that makes it the given angles' at the given point.
//!
//! [`contingency_flow_penalty`]: super::evaluation::contingency_flow_penalty
//! [`GoInstance::contingency_case`]: crate::case::go::GoInstance::contingency_case
//! [`DcSensitivity::lodf_columns`]: crate::dc::DcSensitivity::lodf_columns
use std::collections::BTreeMap;
use std::f64::consts::PI;

mod screening;
#[cfg(feature = "rayon")]
pub use screening::par_dc_scopf;
pub use screening::{
    dc_scopf, dc_scopf_soft_limits, DcCut, DcScopfOptions, DcScopfRound, DcScopfSolution,
    DcScopfStop,
};

use super::evaluation::{Evaluator, Participant};
use crate::dc::{DcModel, DcOptions};
use crate::dc::{DcSensitivity, PtdfSlack};
use crate::opf::{LinearConstraint, OpfVariable};
use crate::powerflow_error::PowerflowError;

/// How far a generator outage's participants may fall short of making up its lost output
/// before it's [`Unchecked::Short`] (MW)
const SHORT_TOLERANCE_MW: f64 = 1e-6;

/// The largest coefficient [`DcCheck::output_cuts`] leaves out: rounding, from generators whose
/// output doesn't reach the branch
const OUTPUT_TERM_FLOOR: f64 = 1e-9;

/// The DC contingency check of an instance, set up once ([`DcCheck::new`]) for any number of
/// base points.
#[derive(Clone, Debug)]
pub struct DcCheck {
    model: DcModel,
    /// Each branch row's contingency rating (MW)
    ratings_mw: Vec<f64>,
    /// Each contingency's outage and response
    contingencies: Vec<Outage>,
    /// The number of buses, which a point must match
    buses: usize,
    /// Each generator's bus row, `None` for one out of service
    generators: Vec<Option<usize>>,
}

/// What a cut writes its base flows on
#[derive(Clone, Copy)]
pub(super) enum CutForm<'a> {
    /// The angles
    Angles,
    /// The outputs, by PTDF, with the base flows (MW, by case branch row) they give at the
    /// point the cut is made at
    Outputs(&'a [f64]),
}

/// A contingency's outage, as the check applies it
#[derive(Clone, Debug, PartialEq)]
struct Outage {
    /// The branch rows it takes out
    branches: Vec<usize>,
    /// The generator rows it takes out that were in service, with their buses
    lost: Vec<(usize, usize)>,
    /// The generators that make up their output
    participants: Vec<Participant>,
}

/// A contingency's post-outage flows ([`DcCheck::post_outage`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct PostOutageFlows {
    /// The response's `Δ` (MW): 0 unless the contingency takes out a generator
    pub delta_mw: f64,
    /// Each branch's flow at its from end (MW), one per case branch row: 0 for a branch out
    /// of service, the outaged one included
    pf_mw: Vec<f64>,
}

impl PostOutageFlows {
    /// Each branch's flow at its from end (MW), one per case branch row: 0 for a branch out of
    /// service, the outaged one included
    pub fn pf_mw(&self) -> &[f64] {
        &self.pf_mw
    }
}

/// Why a contingency's flows weren't checked.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Unchecked {
    /// The outage of this branch row islands the network
    Islands {
        /// The branch row
        branch: usize,
    },
    /// Its participants can't make up the generators' lost output: by how much (MW), positive
    /// for output they can't add, negative for output they can't shed
    Short {
        /// The shortfall (MW)
        shortfall_mw: f64,
    },
    /// It takes out more than one branch, which Challenge 1's contingencies don't
    SeveralBranches,
}

/// A contingency's post-outage flows, or why there are none.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum PostOutage {
    /// The flows
    Flows(PostOutageFlows),
    /// Why they weren't found
    Unchecked(Unchecked),
}

/// A branch's post-outage flow against its contingency rating.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct BranchExcess {
    /// Its case branch row
    pub branch: usize,
    /// Its flow at its from end (MW)
    pub flow_mw: f64,
    /// Its contingency rating (MW)
    pub rating_mw: f64,
    /// `|flow| − rating` (MW): its overload where positive, its margin where negative
    pub excess_mw: f64,
}

/// A contingency's overloads.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Overloads {
    /// The response's `Δ` (MW): 0 unless the contingency takes out a generator
    pub delta_mw: f64,
    /// The in-service branch with the largest excess, the first in row order among equals,
    /// overloaded or not; `None` if no branch is in service
    pub worst: Option<BranchExcess>,
    /// How many branches are overloaded
    pub overloaded: usize,
    /// Their overloads' sum (MW)
    pub total_overload_mw: f64,
}

/// A contingency's check ([`DcCheck::check`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ContingencyCheck {
    /// Its overloads
    Checked(Overloads),
    /// Why its flows weren't checked
    Unchecked(Unchecked),
}

impl DcCheck {
    /// The check of `evaluator`'s instance: its DC model, contingency ratings and each
    /// contingency's outage and participants.
    ///
    /// # Errors
    ///
    /// [`DcModel::new`]'s, for an instance whose base case DC model can't be built.
    pub fn new(evaluator: &Evaluator) -> Result<DcCheck, PowerflowError> {
        let instance = evaluator.instance();
        let case = &instance.case;
        let model = DcModel::new(case)?;
        let rows = case.bus_indices();
        let contingencies = (0..instance.outages.len())
            .map(|c| {
                let (lost, participants) = evaluator.real_power_response(c);
                let bus_row = |label: usize| {
                    (case.bus.iter())
                        .position(|bus| bus.bus_label == label)
                        .expect("a validated case's generators are at its buses")
                };
                Outage {
                    branches: instance.outages[c].branches.clone(),
                    lost: (lost.into_iter())
                        .map(|k| (k, bus_row(case.generator[k].bus_label)))
                        .collect(),
                    participants,
                }
            })
            .collect();
        Ok(DcCheck {
            model,
            ratings_mw: case.branch.iter().map(|b| b.rate_c_mva).collect(),
            contingencies,
            buses: case.bus.len(),
            generators: (case.generator.iter())
                .map(|g| g.status.then(|| rows[&g.bus_label]))
                .collect(),
        })
    }

    /// Every contingency's check at the base point `va_deg` and `pg_mw` (each bus's angle and
    /// each generator's output, by case row), one after another.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] if the point doesn't have one angle per bus and one
    /// output per generator, and the errors of [`DcStudy::sensitivity`] for a network whose
    /// buses can't all reach its reference bus.
    ///
    /// [`DcStudy::sensitivity`]: crate::dc::DcStudy::sensitivity
    pub fn check(
        &self,
        va_deg: &[f64],
        pg_mw: &[f64],
    ) -> Result<Vec<ContingencyCheck>, PowerflowError> {
        self.check_with(va_deg, pg_mw, false)
    }

    /// [`DcCheck::check`] with the contingencies checked in parallel (feature `rayon`), on
    /// rayon's current pool: its results, bit for bit, in the same order.
    ///
    /// # Errors
    ///
    /// As [`DcCheck::check`].
    #[cfg(feature = "rayon")]
    pub fn par_check(
        &self,
        va_deg: &[f64],
        pg_mw: &[f64],
    ) -> Result<Vec<ContingencyCheck>, PowerflowError> {
        self.check_with(va_deg, pg_mw, true)
    }

    /// Contingency `c`'s post-outage flows at the base point `va_deg` and `pg_mw`, as
    /// [`DcCheck::check`] finds them.
    ///
    /// # Errors
    ///
    /// [`DcCheck::check`]'s, and [`PowerflowError::RowOutOfRange`] if the instance has no
    /// contingency `c`.
    pub fn post_outage(
        &self,
        c: usize,
        va_deg: &[f64],
        pg_mw: &[f64],
    ) -> Result<PostOutage, PowerflowError> {
        self.contingency(c)?;
        let base = self.base_flows(va_deg, pg_mw)?;
        let study = self.model.study(&DcOptions::default())?;
        let sensitivity = study.sensitivity(PtdfSlack::Reference)?;
        self.flows(&sensitivity, c, &base, pg_mw)
    }

    /// Contingency `c`'s post-outage flow on the case branch row `branch`, as a hard
    /// constraint on the base case's angles (degrees) and outputs (MW) bounded by the branch's
    /// contingency rating (MW), linearised at the base point `va_deg` and `pg_mw`; see the
    /// [module](self) for its form. Its terms at a point are the flow less a constant, which
    /// its bounds carry: the flow is the terms' value plus `rating − upper`. Make it soft with
    /// [`LinearConstraint::soft`] and [`contingency_flow_penalty`] for the penalty the
    /// evaluator would charge.
    ///
    /// At the base point, the flow it describes is [`DcCheck::post_outage`]'s. Each call
    /// factors the network; [`DcCheck::cuts`] makes several from one factorization.
    ///
    /// # Errors
    ///
    /// [`DcCheck::check`]'s; [`PowerflowError::RowOutOfRange`] if the instance has no
    /// contingency `c` or the case no branch row `branch`; and [`PowerflowError::InvalidCut`]
    /// for a contingency whose flows aren't checked (one that islands the network, takes out
    /// several branches, or whose participants can't make up the lost output), for its own
    /// outaged branch and for a branch out of service.
    ///
    /// [`contingency_flow_penalty`]: super::evaluation::contingency_flow_penalty
    pub fn cut(
        &self,
        c: usize,
        branch: usize,
        va_deg: &[f64],
        pg_mw: &[f64],
    ) -> Result<LinearConstraint, PowerflowError> {
        let mut cuts = self.cuts(&[(c, branch)], va_deg, pg_mw)?;
        Ok(cuts.pop().expect("a cut per pair"))
    }

    /// [`DcCheck::cut`] for each `(contingency, branch row)` pair in `pairs`, in order, at the
    /// base point `va_deg` and `pg_mw`, from one factorization of the network.
    ///
    /// # Errors
    ///
    /// [`DcCheck::cut`]'s, the first in `pairs`'s order.
    pub fn cuts(
        &self,
        pairs: &[(usize, usize)],
        va_deg: &[f64],
        pg_mw: &[f64],
    ) -> Result<Vec<LinearConstraint>, PowerflowError> {
        self.base_flows(va_deg, pg_mw)?;
        let study = self.model.study(&DcOptions::default())?;
        let sensitivity = study.sensitivity(PtdfSlack::Reference)?;
        (pairs.iter())
            .map(|&(c, branch)| self.cut_with(&sensitivity, c, branch, pg_mw, CutForm::Angles))
            .collect()
    }

    /// [`DcCheck::cuts`] on the generators' outputs alone, with no angles: each base flow by
    /// PTDF from every generator in service, the loads as they are. At the base point each
    /// describes the same flow as its angle cut, and at any other balanced point of the same
    /// loads too, but for coefficients under 1e-9, which are left out.
    ///
    /// They're for an AC OPF, whose angles can move without its real flows: a cut on the
    /// outputs moves the dispatch ([`ac_scopf`](super::ac::ac_scopf)). They're denser than the
    /// angles' for a branch outage, with a term per generator.
    ///
    /// # Errors
    ///
    /// [`DcCheck::cut`]'s, the first in `pairs`'s order.
    pub fn output_cuts(
        &self,
        pairs: &[(usize, usize)],
        va_deg: &[f64],
        pg_mw: &[f64],
    ) -> Result<Vec<LinearConstraint>, PowerflowError> {
        let flows = self.base_flows(va_deg, pg_mw)?;
        let study = self.model.study(&DcOptions::default())?;
        let sensitivity = study.sensitivity(PtdfSlack::Reference)?;
        let form = CutForm::Outputs(&flows);
        (pairs.iter())
            .map(|&(c, branch)| self.cut_with(&sensitivity, c, branch, pg_mw, form))
            .collect()
    }

    /// Contingency `c`'s cut on `branch` at the outputs `pg_mw`, whose shape is checked, from
    /// `sensitivity`, this check's model's, its base flows written as `form`
    pub(super) fn cut_with(
        &self,
        sensitivity: &DcSensitivity<'_>,
        c: usize,
        branch: usize,
        pg_mw: &[f64],
        form: CutForm<'_>,
    ) -> Result<LinearConstraint, PowerflowError> {
        let outage = self.contingency(c)?;
        let branches = self.ratings_mw.len();
        if branch >= branches {
            return Err(PowerflowError::RowOutOfRange {
                table: "branch",
                row: branch,
                len: branches,
            });
        }
        let invalid = |reason| PowerflowError::InvalidCut {
            contingency: c,
            branch,
            reason,
        };
        if outage.branches.len() > 1 {
            return Err(invalid("the contingency takes out more than one branch"));
        }
        if outage.branches.contains(&branch) {
            return Err(invalid("the contingency takes the branch out"));
        }
        let internal = |row: usize| self.model.branch_rows().iter().position(|&r| r == row);
        let Some(l) = internal(branch) else {
            return Err(invalid("the branch is out of service"));
        };
        // The outaged branch, if it's in service, with its LODF entry on this branch
        let mut outaged = None;
        if let Some(&k) = outage.branches.first() {
            match sensitivity.lodf_columns(&[k]) {
                Ok(columns) => {
                    let column = &columns[0];
                    if column[k].is_nan() {
                        return Err(invalid("the contingency islands the network"));
                    }
                    let k_internal = internal(k).expect("an in-service branch has a column");
                    outaged = Some((k, k_internal, column[branch]));
                }
                Err(PowerflowError::BranchOutOfService { .. }) => {}
                Err(error) => return Err(error),
            }
        }
        // The PTDF rows of the branch and the outaged one, where something needs them
        let ptdf = if matches!(form, CutForm::Outputs(_)) || !outage.lost.is_empty() {
            let mut rows = vec![branch];
            rows.extend(outaged.map(|(k, _, _)| k));
            sensitivity.ptdf_rows(&rows)?
        } else {
            Vec::new()
        };
        // Each branch's base flow, then what a generator outage adds to it, before any branch
        //   outage
        let (mut flow, mut outaged_flow) = match form {
            CutForm::Angles => (
                self.base_terms(l),
                outaged.map(|(_, k_internal, _)| self.base_terms(k_internal)),
            ),
            CutForm::Outputs(flows) => (
                self.output_terms(&ptdf[0], flows[branch], pg_mw),
                outaged.map(|(k, _, _)| self.output_terms(&ptdf[1], flows[k], pg_mw)),
            ),
        };
        if !outage.lost.is_empty() {
            let lost: f64 = outage.lost.iter().map(|&(k, _)| pg_mw[k]).sum();
            let points: Vec<(f64, &Participant)> = (outage.participants.iter())
                .map(|g| (pg_mw[g.row], g))
                .collect();
            let delta_mw = balance(&points, lost).map_err(|_| {
                invalid("the participants can't make up the contingency's lost output")
            })?;
            response_terms(&mut flow, &ptdf[0], outage, &points, delta_mw);
            if let Some(outaged_flow) = &mut outaged_flow {
                response_terms(outaged_flow, &ptdf[1], outage, &points, delta_mw);
            }
        }
        if let (Some((_, _, lodf)), Some(outaged_flow)) = (outaged, outaged_flow) {
            flow.add(&outaged_flow, lodf);
        }
        let rating = self.ratings_mw[branch];
        let least = match form {
            CutForm::Angles => 0.0,
            CutForm::Outputs(_) => OUTPUT_TERM_FLOOR,
        };
        let terms = (flow.angles.into_iter())
            .map(|(bus, a)| (OpfVariable::Va(bus), a))
            .chain((flow.outputs.into_iter()).map(|(generator, a)| (OpfVariable::Pg(generator), a)))
            .filter(|&(_, a)| a.abs() > least);
        Ok(LinearConstraint::new(
            terms,
            -rating - flow.constant,
            rating - flow.constant,
        ))
    }

    /// The base case's DC model
    pub(super) fn model(&self) -> &DcModel {
        &self.model
    }

    /// Contingency `c`'s outage, or [`PowerflowError::RowOutOfRange`]
    fn contingency(&self, c: usize) -> Result<&Outage, PowerflowError> {
        let count = self.contingencies.len();
        self.contingencies
            .get(c)
            .ok_or(PowerflowError::RowOutOfRange {
                table: "contingency",
                row: c,
                len: count,
            })
    }

    /// Internal branch `l`'s base flow (MW) as terms on the angles (degrees) and a constant:
    /// `baseMVA · (Bf_l·θ + pfinj_l)`
    fn base_terms(&self, l: usize) -> FlowTerms {
        let model = &self.model;
        let base = model.base_mva();
        let row = model.bf().row(l).expect("Bf has a row per branch");
        let angles = (row.indices().iter().zip(row.values()))
            .map(|(&i, &b)| (model.bus_rows()[i], base * b * PI / 180.0))
            .fold(BTreeMap::new(), |mut angles, (bus, a)| {
                *angles.entry(bus).or_insert(0.0) += a;
                angles
            });
        FlowTerms {
            angles,
            outputs: BTreeMap::new(),
            constant: base * model.pfinj_pu()[l],
        }
    }

    /// A branch's base flow (MW) as terms on the outputs of the generators in service, by its
    /// PTDF row `ptdf`, and the constant that makes it `flow_mw` at the outputs `pg_mw`
    fn output_terms(&self, ptdf: &[f64], flow_mw: f64, pg_mw: &[f64]) -> FlowTerms {
        let outputs: BTreeMap<usize, f64> = (self.generators.iter().enumerate())
            .filter_map(|(k, &bus)| Some((k, ptdf[bus?])))
            .collect();
        let value: f64 = outputs.iter().map(|(&k, a)| a * pg_mw[k]).sum();
        FlowTerms {
            angles: BTreeMap::new(),
            outputs,
            constant: flow_mw - value,
        }
    }

    fn check_with(
        &self,
        va_deg: &[f64],
        pg_mw: &[f64],
        parallel: bool,
    ) -> Result<Vec<ContingencyCheck>, PowerflowError> {
        let base = self.base_flows(va_deg, pg_mw)?;
        let study = self.model.study(&DcOptions::default())?;
        let sensitivity = study.sensitivity(PtdfSlack::Reference)?;
        let contingencies: Vec<usize> = (0..self.contingencies.len()).collect();
        let one = |&c: &usize| {
            Ok(match self.flows(&sensitivity, c, &base, pg_mw)? {
                PostOutage::Flows(flows) => {
                    let outaged = &self.contingencies[c].branches;
                    ContingencyCheck::Checked(self.overloads(&flows, outaged))
                }
                PostOutage::Unchecked(why) => ContingencyCheck::Unchecked(why),
            })
        };
        let results: Vec<Result<ContingencyCheck, PowerflowError>> = if parallel {
            crate::opf::batch::par_map(&contingencies, one)
        } else {
            contingencies.iter().map(one).collect()
        };
        results.into_iter().collect()
    }

    /// The base flows (MW, one per case branch row) of the angles `va_deg`, checking the
    /// point's shape
    pub(super) fn base_flows(
        &self,
        va_deg: &[f64],
        pg_mw: &[f64],
    ) -> Result<Vec<f64>, PowerflowError> {
        super::mismatch(|| "base case va_deg".to_string(), self.buses, va_deg.len())?;
        super::mismatch(
            || "base case pg_mw".to_string(),
            self.generators.len(),
            pg_mw.len(),
        )?;
        let model = &self.model;
        let base = model.base_mva();
        let theta: Vec<f64> = (model.bus_rows().iter())
            .map(|&row| va_deg[row] * PI / 180.0)
            .collect();
        let flows = model.bf().mul_vec(&theta).expect("Bf has a column per bus");
        let mut pf_mw = vec![0.0; self.ratings_mw.len()];
        for (k, &row) in model.branch_rows().iter().enumerate() {
            pf_mw[row] = (flows[k] + model.pfinj_pu()[k]) * base;
        }
        Ok(pf_mw)
    }

    /// Contingency `c`'s post-outage flows from the base flows `base` and outputs `pg_mw`
    fn flows(
        &self,
        sensitivity: &DcSensitivity<'_>,
        c: usize,
        base: &[f64],
        pg_mw: &[f64],
    ) -> Result<PostOutage, PowerflowError> {
        let outage = &self.contingencies[c];
        if outage.branches.len() > 1 {
            return Ok(PostOutage::Unchecked(Unchecked::SeveralBranches));
        }
        let mut pf_mw = base.to_vec();
        let mut delta_mw = 0.0;
        if !outage.lost.is_empty() {
            let lost: f64 = outage.lost.iter().map(|&(k, _)| pg_mw[k]).sum();
            let points: Vec<(f64, &Participant)> = (outage.participants.iter())
                .map(|g| (pg_mw[g.row], g))
                .collect();
            delta_mw = match balance(&points, lost) {
                Ok(delta) => delta,
                Err(shortfall_mw) => {
                    return Ok(PostOutage::Unchecked(Unchecked::Short { shortfall_mw }));
                }
            };
            let mut injections: Vec<(usize, f64)> = outage
                .lost
                .iter()
                .map(|&(k, bus)| (bus, -pg_mw[k]))
                .collect();
            injections.extend(
                points
                    .iter()
                    .map(|&(p, g)| (g.bus, response(p, g, delta_mw) - p)),
            );
            let change = sensitivity.injection_flows(&injections)?;
            for (flow, change) in pf_mw.iter_mut().zip(change) {
                *flow += change;
            }
        }
        if let Some(&k) = outage.branches.first() {
            match sensitivity.lodf_columns(&[k]) {
                Ok(columns) => {
                    let column = &columns[0];
                    if column[k].is_nan() {
                        return Ok(PostOutage::Unchecked(Unchecked::Islands { branch: k }));
                    }
                    // The outaged branch's own entry is −1, so its flow ends at exactly 0
                    let moved = pf_mw[k];
                    for (flow, lodf) in pf_mw.iter_mut().zip(column) {
                        *flow += lodf * moved;
                    }
                }
                // Already out of service: nothing moves
                Err(PowerflowError::BranchOutOfService { .. }) => {}
                Err(error) => return Err(error),
            }
        }
        Ok(PostOutage::Flows(PostOutageFlows { delta_mw, pf_mw }))
    }

    /// The overloads of post-outage flows against the contingency ratings, over the branches
    /// in service but the `outaged` rows
    fn overloads(&self, flows: &PostOutageFlows, outaged: &[usize]) -> Overloads {
        let mut worst: Option<BranchExcess> = None;
        let (mut overloaded, mut total_overload_mw) = (0, 0.0);
        for &row in self.model.branch_rows() {
            if outaged.contains(&row) {
                continue;
            }
            let (flow_mw, rating_mw) = (flows.pf_mw[row], self.ratings_mw[row]);
            let excess_mw = flow_mw.abs() - rating_mw;
            if excess_mw > 0.0 {
                overloaded += 1;
                total_overload_mw += excess_mw;
            }
            if worst.is_none_or(|w| excess_mw > w.excess_mw) {
                worst = Some(BranchExcess {
                    branch: row,
                    flow_mw,
                    rating_mw,
                    excess_mw,
                });
            }
        }
        Overloads {
            delta_mw: flows.delta_mw,
            worst,
            overloaded,
            total_overload_mw,
        }
    }
}

/// A flow (MW) as terms on the angles (degrees, by case bus row) and outputs (MW, by
/// generator row), and a constant
#[derive(Clone, Debug, Default, PartialEq)]
struct FlowTerms {
    angles: BTreeMap<usize, f64>,
    outputs: BTreeMap<usize, f64>,
    constant: f64,
}

impl FlowTerms {
    /// Adds `scale` times `other`
    fn add(&mut self, other: &FlowTerms, scale: f64) {
        for (&bus, &a) in &other.angles {
            *self.angles.entry(bus).or_insert(0.0) += scale * a;
        }
        for (&generator, &a) in &other.outputs {
            *self.outputs.entry(generator).or_insert(0.0) += scale * a;
        }
        self.constant += scale * other.constant;
    }
}

/// Adds to `flow` a generator outage's change in a branch's flow, with `ptdf` the branch's PTDF
/// row (one entry per case bus row), linearised at the response at `Δ` of the participants at
/// `points`: those beyond a limit at `Δ` held at it, those with `α > 0` within their limits
/// free, sharing what's left by `α` (see the module)
fn response_terms(
    flow: &mut FlowTerms,
    ptdf: &[f64],
    outage: &Outage,
    points: &[(f64, &Participant)],
    delta_mw: f64,
) {
    let mut held = Vec::new();
    let (mut weighted, mut alpha) = (0.0, 0.0);
    for &(p, g) in points {
        let linear = p + g.alpha * delta_mw;
        if linear < g.pmin_mw || linear > g.pmax_mw {
            held.push((g, response(p, g, delta_mw)));
        } else if g.alpha > 0.0 {
            weighted += g.alpha * ptdf[g.bus];
            alpha += g.alpha;
        }
    }
    // With nobody free, the reference bus, whose PTDF is 0
    let w = if alpha > 0.0 { weighted / alpha } else { 0.0 };
    for &(k, bus) in &outage.lost {
        *flow.outputs.entry(k).or_insert(0.0) += w - ptdf[bus];
    }
    for (g, limit) in held {
        *flow.outputs.entry(g.row).or_insert(0.0) += w - ptdf[g.bus];
        flow.constant += (ptdf[g.bus] - w) * limit;
    }
}

/// A participant's output at `Δ` (MW), from its base output `p`, as the evaluator's (86)
fn response(p: f64, g: &Participant, delta_mw: f64) -> f64 {
    f64::max(g.pmin_mw, f64::min(g.pmax_mw, p + g.alpha * delta_mw))
}

/// The `Δ` (MW) at which the participants, each at its base output and `response`, change
/// their output by `lost` in all, or the shortfall if no `Δ` does (by more than
/// `SHORT_TOLERANCE_MW`): `lost` less the most they can change it by, either way.
///
/// Their total change is nondecreasing and piecewise linear in `Δ`, with a corner where each
/// participant with `α > 0` meets a limit, so a sweep of the corners in order finds it exactly.
/// At `Δ = 0` it's 0 for participants within their limits, so a `lost` of 0 gives 0.
fn balance(participants: &[(f64, &Participant)], lost: f64) -> Result<f64, f64> {
    let change = |delta: f64| -> f64 {
        (participants.iter())
            .map(|&(p, g)| response(p, g, delta) - p)
            .sum()
    };
    if change(0.0) == lost {
        return Ok(0.0);
    }
    // Each corner, with the slope it adds: α where a participant leaves its lower limit,
    //   −α where it reaches its upper
    let mut corners: Vec<(f64, f64)> = Vec::with_capacity(2 * participants.len());
    let (mut low, mut high) = (0.0, 0.0);
    for &(p, g) in participants {
        if g.alpha > 0.0 {
            corners.push(((g.pmin_mw - p) / g.alpha, g.alpha));
            corners.push(((g.pmax_mw - p) / g.alpha, -g.alpha));
            low += g.pmin_mw - p;
            high += g.pmax_mw - p;
        } else {
            let fixed = response(p, g, 0.0) - p;
            low += fixed;
            high += fixed;
        }
    }
    if lost > high + SHORT_TOLERANCE_MW {
        return Err(lost - high);
    }
    if lost < low - SHORT_TOLERANCE_MW {
        return Err(lost - low);
    }
    corners.sort_by(|a, b| a.0.total_cmp(&b.0));
    let Some(&(first, _)) = corners.first() else {
        // Nobody can move, and the change is within the tolerance of `lost`
        return Ok(0.0);
    };
    let (mut at, mut value, mut slope) = (first, low, 0.0);
    for &(corner, added) in &corners {
        let next = value + slope * (corner - at);
        if next >= lost && slope > 0.0 {
            return Ok(at + (lost - value) / slope);
        }
        (at, value) = (corner, next);
        slope += added;
    }
    // Within the tolerance past the most they can add: all at their upper limits
    Ok(if lost <= low { first } else { at })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn participant(alpha: f64, pmin_mw: f64, pmax_mw: f64) -> Participant {
        Participant {
            row: 0,
            bus: 0,
            alpha,
            pmin_mw,
            pmax_mw,
        }
    }

    #[test]
    fn balance_finds_the_delta_that_makes_up_the_loss() {
        let (a, b, c) = (
            participant(1.0, 0.0, 30.0),
            participant(2.0, 0.0, 100.0),
            participant(0.0, 0.0, 100.0),
        );
        let points = [(20.0, &a), (50.0, &b), (40.0, &c)];
        let total =
            |delta: f64| -> f64 { points.iter().map(|&(p, g)| response(p, g, delta) - p).sum() };
        // Both move until the first reaches its limit at Δ = 10 (30 MW made up), then the
        //   second alone, to its own at Δ = 25 (60 MW); 50 MW is at Δ = 20
        for (lost, delta) in [
            (0.0, 0.0),
            (15.0, 5.0),
            (30.0, 10.0),
            (50.0, 20.0),
            (60.0, 25.0),
        ] {
            let found = balance(&points, lost).unwrap();
            assert!((found - delta).abs() < 1e-12, "{lost}: {found}");
            assert!((total(found) - lost).abs() < 1e-12);
        }
        // Down: the first reaches 0 at Δ = −20, the second at −25
        let found = balance(&points, -65.0).unwrap();
        assert!((found + 22.5).abs() < 1e-12, "{found}");
        assert!((total(found) + 65.0).abs() < 1e-12);
        // Past what they can do
        assert_eq!(balance(&points, 70.0), Err(10.0));
        assert_eq!(balance(&points, -80.0), Err(-10.0));
        // Exactly the least they can change it by: Δ at or below the first corner, −25
        let found = balance(&points, -70.0).unwrap();
        assert!(found <= -25.0, "{found}");
        assert!((total(found) + 70.0).abs() < 1e-12);
        // Nobody to move
        assert_eq!(balance(&[(40.0, &c)], 5.0), Err(5.0));
        assert_eq!(balance(&[], 0.0), Ok(0.0));
        // A participant with α = 0 above its maximum is held to it, whatever Δ: 20 MW less,
        //   of which the other, with 10 MW of headroom, can make up only half
        let held = [(120.0, &c), (20.0, &a)];
        let found = balance(&held, -15.0).unwrap();
        assert!((found - 5.0).abs() < 1e-12, "{found}");
        assert_eq!(balance(&held, 0.0), Err(10.0));
    }
}
