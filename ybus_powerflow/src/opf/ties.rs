//! Identical generators: in-service units at the same bus with the same limits and costs, which
//! the optimal power flow ties to equal outputs by default ([`IdenticalGenerators`]), and the
//! tie analysis of a solve's point ([`marginal_ties`]).
//!
//! Identical units are interchangeable: where their marginal cost is the price, inside a linear
//! piece of their cost and off their limits, any split of their output costs the same. The
//! optimum isn't unique, and the KKT matrix becomes singular near it. MATPOWER's MIPS fails
//! there: on 13 of the 20 base cases of bundle 1's Network 10 of the GO Competition's Challenge
//! 1, with 92 groups of identical units, our port of it stopped with a numerical failure, and
//! MATPOWER 8.1 failed both of the two it was run on, warning "matrix singular to machine
//! precision" (`docs/OptimizationChecklist.md`, "Identical generators"). Rows `p_i − p_lead = 0` (and `q_i − q_lead = 0` in the AC OPF) take
//! the tie away. They change nothing else: the equal split they impose is the one the interior
//! point converges to, by symmetry, where it converges, so outputs, prices and objective are
//! MATPOWER's within its tolerances.

use std::collections::HashMap;

use crate::case::{BusType, Case, Gen, GenCost};
use crate::powerflow_error::PowerflowError;
use crate::topology::Network;

/// How the optimal power flow treats identical generators ([`identical_generators`]), an
/// option of [`DcOpfOptions`](super::dc::DcOpfOptions) and
/// [`AcOpfOptions`](super::ac::AcOpfOptions).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum IdenticalGenerators {
    /// Each group's outputs are tied equal by linear rows, after MATPOWER's: one row per member
    /// after the first for its real output, and in the AC OPF one for its reactive output,
    /// except where the output is fixed (equal limits, which MIPS already makes an equality)
    /// or, for a dispatchable load, follows from its power factor
    #[default]
    Tied,
    /// MATPOWER's formulation, with no rows of its own: MATPOWER's path, iteration for
    /// iteration, and its failures where identical units tie
    Independent,
}

/// The groups of identical generators in `case`: case rows, each group in case order and led
/// by its first row, the groups in the order of their leads; groups of two or more only.
///
/// Identical units are in service, at the same bus (one that isn't isolated), with every input
/// of the optimal power flow equal: their real and reactive limits, their capability curves'
/// fields, and their costs (the real power cost row and, if the case has them, the reactive
/// one), but not the startup and shutdown costs, which the OPF ignores. Their starting values
/// (`pg_mw`, `qg_mvar`, `vg_pu`) and `mbase_mva` may differ. `0.0` and `-0.0` are equal; a NaN
/// matches nothing.
pub fn identical_generators(case: &Case) -> Vec<Vec<usize>> {
    let connected: std::collections::HashSet<usize> = case
        .bus
        .iter()
        .filter(|bus| bus.bus_type != BusType::Isolated)
        .map(|bus| bus.bus_label)
        .collect();
    let ng = case.generator.len();
    let costs = case.gencost.as_deref();
    let mut groups: Vec<Vec<usize>> = vec![];
    let mut index: HashMap<Vec<u64>, usize> = HashMap::new();
    for (row, generator) in case.generator.iter().enumerate() {
        if !generator.status || !connected.contains(&generator.bus_label) {
            continue;
        }
        let Some(key) = key(generator, costs.map(|c| (c, row, ng))) else {
            continue;
        };
        match index.get(&key) {
            Some(&g) => groups[g].push(row),
            None => {
                index.insert(key, groups.len());
                groups.push(vec![row]);
            }
        }
    }
    groups.retain(|group| group.len() > 1);
    groups
}

/// What makes a generator identical to another, or `None` if a value is NaN
fn key(generator: &Gen, costs: Option<(&[GenCost], usize, usize)>) -> Option<Vec<u64>> {
    let mut key = vec![generator.bus_label as u64];
    let values = [
        generator.pmin_mw,
        generator.pmax_mw,
        generator.qmin_mvar,
        generator.qmax_mvar,
        generator.pc1_mw,
        generator.pc2_mw,
        generator.qc1min_mvar,
        generator.qc1max_mvar,
        generator.qc2min_mvar,
        generator.qc2max_mvar,
    ];
    push_values(&mut key, &values)?;
    if let Some((costs, row, ng)) = costs {
        for cost in [
            costs.get(row),
            costs.get(ng + row).filter(|_| costs.len() == 2 * ng),
        ]
        .into_iter()
        .flatten()
        {
            match cost {
                GenCost::Polynomial { coeffs, .. } => {
                    key.extend([2, coeffs.len() as u64]);
                    push_values(&mut key, coeffs)?;
                }
                GenCost::PiecewiseLinear { points, .. } => {
                    key.extend([1, points.len() as u64]);
                    for &(x, y) in points {
                        push_values(&mut key, &[x, y])?;
                    }
                }
            }
        }
    }
    Some(key)
}

/// Appends `values`' bits, with `-0.0` as `0.0`, or `None` for a NaN
fn push_values(key: &mut Vec<u64>, values: &[f64]) -> Option<()> {
    for &value in values {
        if value.is_nan() {
            return None;
        }
        key.push(if value == 0.0 { 0 } else { value.to_bits() });
    }
    Some(())
}

/// One tie: an identical unit and its group's lead, as internal generator indices
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Tie {
    pub(crate) member: usize,
    pub(crate) lead: usize,
}

/// The ties of `case`'s identical generators on `network`, in group order and then case order,
/// or none for [`IdenticalGenerators::Independent`]
pub(crate) fn ties(case: &Case, network: &Network, mode: IdenticalGenerators) -> Vec<Tie> {
    if mode == IdenticalGenerators::Independent {
        return vec![];
    }
    let internal = |row: usize| {
        network
            .gen_rows
            .binary_search(&row)
            .expect("an identical unit is an in-service generator at a connected bus")
    };
    identical_generators(case)
        .iter()
        .flat_map(|group| {
            let lead = internal(group[0]);
            group[1..].iter().map(move |&row| Tie {
                member: internal(row),
                lead,
            })
        })
        .collect()
}

/// Whether limits `lower` and `upper` (MW or MVAr) fix the output, as MIPS finds equal bounds
/// on the per-unit values
pub(crate) fn fixed(lower: f64, upper: f64, base_mva: f64) -> bool {
    (upper / base_mva - lower / base_mva).abs() <= f64::EPSILON
}

/// Which optimal power flow a point is from, for [`marginal_ties`]: units tie across the
/// network in the lossless DC OPF, and only at one bus in the AC OPF, whose losses price a
/// transfer between buses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum OpfModel {
    /// The DC optimal power flow
    Dc,
    /// The AC optimal power flow
    Ac,
}

/// The tie analysis of a solve's point ([`marginal_ties`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct MarginalTies {
    /// The groups of two or more units with the same marginal cost
    pub groups: usize,
    /// The units in those groups
    pub units: usize,
}

/// The tie analysis of real outputs `pg_mw` (one per generator of `case`, such as a failed
/// solve's `pg_mw`) from the optimal power flow `model`: the in-service units that sit strictly
/// inside a linear piece of their cost and off their limits, grouped by equal marginal cost
/// (within a relative 1e-9), across the network for the DC OPF and by bus for the AC OPF. Two
/// or more such units at one price can trade output at no cost, which leaves the optimum
/// non-unique and the KKT matrix near singular; a failure with marginal ties may be a tie.
///
/// It's a quick screen, not a proof. In the DC OPF a binding flow limit between two buses can
/// keep their units from trading, though a transfer at one price changes nothing at first
/// order. And a failed solve's point is only where the solver stopped: far from the optimum,
/// units are inside pieces that the optimum wouldn't leave them in.
///
/// A linear piece is the inside of a piecewise linear cost's segment (or its extension past its
/// first or last point), or a polynomial cost with no quadratic term. "Strictly inside" and "off
/// the limits" are by more than 1e-6 of the unit's range, or 1e-6 MW if that's larger. With
/// [`IdenticalGenerators::Tied`], each group of [`identical_generators`] counts once, by its
/// lead, as its rows take its own tie away; with `Independent`, every unit counts.
///
/// Costs of reactive power play no part. A case without costs has no ties.
///
/// # Errors
///
/// [`PowerflowError::CountMismatch`] if `pg_mw` doesn't have one value per generator.
pub fn marginal_ties(
    case: &Case,
    pg_mw: &[f64],
    model: OpfModel,
    mode: IdenticalGenerators,
) -> Result<MarginalTies, PowerflowError> {
    let ng = case.generator.len();
    if pg_mw.len() != ng {
        return Err(PowerflowError::CountMismatch {
            field: "pg_mw",
            expected: ng.to_string(),
            found: pg_mw.len(),
        });
    }
    let Some(costs) = case.gencost.as_deref() else {
        return Ok(MarginalTies::default());
    };
    let connected: std::collections::HashSet<usize> = case
        .bus
        .iter()
        .filter(|bus| bus.bus_type != BusType::Isolated)
        .map(|bus| bus.bus_label)
        .collect();
    let mut skip = vec![false; ng];
    if mode == IdenticalGenerators::Tied {
        for group in identical_generators(case) {
            for &row in &group[1..] {
                skip[row] = true;
            }
        }
    }
    // (the bus, for the AC OPF; the slope)
    let mut slopes: Vec<(usize, f64)> = vec![];
    for (row, generator) in case.generator.iter().enumerate() {
        if skip[row] || !generator.status || !connected.contains(&generator.bus_label) {
            continue;
        }
        let Some(cost) = costs.get(row) else { continue };
        let p = pg_mw[row];
        let tolerance = 1e-6 * (generator.pmax_mw - generator.pmin_mw).abs().max(1.0);
        if !(p > generator.pmin_mw + tolerance && p < generator.pmax_mw - tolerance) {
            continue;
        }
        if let Some(slope) = linear_slope(cost, p, tolerance) {
            let bus = match model {
                OpfModel::Dc => 0,
                OpfModel::Ac => generator.bus_label,
            };
            slopes.push((bus, slope));
        }
    }
    slopes.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut ties = MarginalTies::default();
    let mut run = 1;
    for k in 1..=slopes.len() {
        let same = k < slopes.len() && {
            let ((bus_a, a), (bus_b, b)) = (slopes[k - 1], slopes[k]);
            bus_a == bus_b && (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
        };
        if same {
            run += 1;
        } else {
            if run > 1 {
                ties.groups += 1;
                ties.units += run;
            }
            run = 1;
        }
    }
    Ok(ties)
}

/// The slope ($/MWh) of the linear piece of `cost` that `p` is strictly inside, by more than
/// `tolerance`, or `None` if `p` is at a breakpoint or the cost has a quadratic term
fn linear_slope(cost: &GenCost, p: f64, tolerance: f64) -> Option<f64> {
    match cost {
        GenCost::Polynomial { coeffs, .. } => {
            // As OpfCosts: zero leading coefficients dropped while there are more than two
            let first = coeffs
                .iter()
                .position(|&c| c != 0.0)
                .unwrap_or(coeffs.len())
                .min(coeffs.len().saturating_sub(2));
            match &coeffs[first..] {
                [] | [_] => Some(0.0),
                [slope, _] => Some(*slope),
                _ => None,
            }
        }
        GenCost::PiecewiseLinear { points, .. } => {
            if points.len() < 2 {
                return Some(0.0);
            }
            // Only the inner points are kinks: the first and last segments extend past the ends
            let inner = &points[1..points.len() - 1];
            if inner.iter().any(|&(x, _)| (p - x).abs() <= tolerance) {
                return None;
            }
            let j = inner.iter().take_while(|&&(x, _)| x < p).count();
            let ((x0, c0), (x1, c1)) = (points[j], points[j + 1]);
            Some((c1 - c0) / (x1 - x0))
        }
    }
}
