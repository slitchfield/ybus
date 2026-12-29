//! Tightening the base case's voltages, so that the contingencies' keep to their emergency
//! bounds (goal 3, phase S6 of `docs/ScopfChecklist.md`).
//!
//! A response ([`respond_all`](super::response::respond_all)) moves the voltages from the base
//! case's, and one that leaves a bus outside its emergency bounds is held at them, or discarded
//! where it can't be, either at a price.
//! [`VoltageTargets`] holds two things that prevent it in the next base case:
//!
//! - **A margin,** hard and the same at every bus, inside the base case's bounds
//!   ([`VoltageTargets::set_bounds`]).
//! - **Targets,** soft, at the buses the responses show need more: the base case's voltage less
//!   the bus's largest excess over the contingencies ([`VoltageTargets::tighten`]), as soft
//!   rows of the AC OPF ([`VoltageTargets::constraints`]). A target the OPF can't meet, or
//!   not cheaply, is missed at a price instead of failing the OPF.
//!
//! Neither changes the instance, nor what the evaluator holds a solution to. The rows' price is
//! in the OPF's `penalty` and `objective`, not in the solution's score.

use super::response::{Fallback, ResponseSource, Responses, VoltageExcess};
use crate::case::{BusType, Case};
use crate::opf::{LinearConstraint, OpfVariable, Penalty};
use crate::powerflow_error::PowerflowError;

/// The least distance kept between a bus's upper and lower targets (p.u.)
const GAP_PU: f64 = 1e-3;

/// The base case's voltage margin and each bus's targets (see the [module documentation](self)).
#[derive(Clone, Debug, PartialEq)]
pub struct VoltageTargets {
    base_mva: f64,
    /// Each bus's hard bounds, the margin inside the case's
    vmin: Vec<f64>,
    vmax: Vec<f64>,
    /// Each bus's targets, infinite where it has none
    lower: Vec<f64>,
    upper: Vec<f64>,
    /// Whether the OPF chooses the bus's voltage: not an isolated bus's
    connected: Vec<bool>,
    /// The buses with a target, in the order they got one
    rows: Vec<usize>,
    price: f64,
}

impl VoltageTargets {
    /// No targets yet, and every bus's bounds in `case` moved inwards by `margin_pu`, or by a
    /// quarter of the bus's range where that's less. `price` is a target's ($/hr per p.u. the
    /// voltage misses it by).
    ///
    /// # Errors
    ///
    /// [`PowerflowError::InvalidMargin`] for a margin that's negative or not finite, and
    /// [`PowerflowError::InvalidPenalty`] for a price that is.
    pub fn new(case: &Case, margin_pu: f64, price: f64) -> Result<Self, PowerflowError> {
        if !(margin_pu.is_finite() && margin_pu >= 0.0) {
            return Err(PowerflowError::InvalidMargin { margin_pu });
        }
        Penalty::new([(f64::INFINITY, price)])?;
        let nb = case.bus.len();
        let margin = |vmin: f64, vmax: f64| margin_pu.min(0.25 * (vmax - vmin).max(0.0));
        Ok(VoltageTargets {
            base_mva: case.base_mva,
            vmin: (case.bus.iter())
                .map(|bus| bus.vmin_pu + margin(bus.vmin_pu, bus.vmax_pu))
                .collect(),
            vmax: (case.bus.iter())
                .map(|bus| bus.vmax_pu - margin(bus.vmin_pu, bus.vmax_pu))
                .collect(),
            lower: vec![f64::NEG_INFINITY; nb],
            upper: vec![f64::INFINITY; nb],
            connected: (case.bus.iter())
                .map(|bus| bus.bus_type != BusType::Isolated)
                .collect(),
            rows: vec![],
            price,
        })
    }

    /// Sets the voltage bounds of `case`, the one the targets were made for, to the margin's.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] if it has another number of buses.
    pub fn set_bounds(&self, case: &mut Case) -> Result<(), PowerflowError> {
        self.check(case.bus.len())?;
        for (i, bus) in case.bus.iter_mut().enumerate() {
            (bus.vmin_pu, bus.vmax_pu) = (self.vmin[i], self.vmax[i]);
        }
        Ok(())
    }

    /// Tightens the targets by `responses`, those to the last base case: a bus above its upper
    /// emergency bound in any contingency gets an upper target, its base case voltage less its
    /// largest excess, and one below its lower bound a lower target likewise. The excesses are
    /// those of the power flows whose voltages were then held at their bounds
    /// ([`ResponseSource::PowerFlow`]'s `voltage_excess`) or that were discarded
    /// ([`Fallback::Infeasible`]'s).
    ///
    /// A target is never loosened. It stays within the margin's bounds, and 0.001 p.u. from the
    /// bus's other target. Returns how many buses' targets moved.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] if the responses have another number of buses.
    pub fn tighten(&mut self, responses: &Responses) -> Result<usize, PowerflowError> {
        let base = &responses.solution.base.vm_pu;
        self.check(base.len())?;
        let excesses = (responses.sources.iter())
            .filter_map(|source| match source {
                ResponseSource::PowerFlow { voltage_excess, .. }
                | ResponseSource::CarriedOver(Fallback::Infeasible { voltage_excess, .. }) => {
                    Some(voltage_excess)
                }
                _ => None,
            })
            .flatten();
        Ok(self.tighten_by(base, excesses))
    }

    /// Tightens every connected bus's targets by its largest of `excesses` each way, at the base
    /// case voltages `base`, and returns how many buses' moved
    fn tighten_by<'e>(
        &mut self,
        base: &[f64],
        excesses: impl Iterator<Item = &'e VoltageExcess>,
    ) -> usize {
        // Each bus's largest excess above and below, both positive
        let mut worst = vec![(0.0f64, 0.0f64); base.len()];
        for excess in excesses {
            let (above, below) = &mut worst[excess.bus];
            *above = above.max(excess.excess_pu);
            *below = below.max(-excess.excess_pu);
        }
        let mut moved = 0;
        for (i, (above, below)) in worst.into_iter().enumerate() {
            if self.connected[i] && self.tighten_bus(i, base[i], above, below) {
                moved += 1;
            }
        }
        moved
    }

    /// Tightens bus `i`'s targets for its excesses `above` and `below` at base case voltage
    /// `vm`, 0.0 for none, and returns whether either moved
    fn tighten_bus(&mut self, i: usize, vm: f64, above: f64, below: f64) -> bool {
        let before = (self.lower[i], self.upper[i]);
        if above > 0.0 {
            self.upper[i] = (self.upper[i].min(vm - above))
                .max(self.lower[i] + GAP_PU)
                .max(self.vmin[i]);
        }
        if below > 0.0 {
            self.lower[i] = (self.lower[i].max(vm + below))
                .min(self.upper[i] - GAP_PU)
                .min(self.vmax[i]);
        }
        let had_none = before == (f64::NEG_INFINITY, f64::INFINITY);
        let moved = before != (self.lower[i], self.upper[i]);
        if had_none && moved {
            self.rows.push(i);
        }
        moved
    }

    /// Bus `bus`'s lower and upper targets (p.u.), each infinite if it has none, or `None` if
    /// there's no such bus
    pub fn target(&self, bus: usize) -> Option<(f64, f64)> {
        Some((*self.lower.get(bus)?, *self.upper.get(bus)?))
    }

    /// How many buses have a target
    pub(crate) fn len(&self) -> usize {
        self.rows.len()
    }

    /// The targets as rows of the AC OPF
    /// ([`AcOpfOptions::constraints`](crate::opf::ac::AcOpfOptions::constraints)): a soft one
    /// per bus with a target, in the order the buses got theirs, so a row keeps its place as
    /// others are added. Each is the voltage times `baseMVA`, as a power is scaled, so the
    /// solution's `constraint_violation` is the miss in p.u. times `baseMVA`.
    pub fn constraints(&self) -> Vec<LinearConstraint> {
        let base = self.base_mva;
        let penalty = Penalty::new([(f64::INFINITY, self.price / base)])
            .expect("the price was checked when the targets were made");
        (self.rows.iter())
            .map(|&i| {
                let (lower, upper) = (self.lower[i] * base, self.upper[i] * base);
                LinearConstraint::new([(OpfVariable::Vm(i), base)], lower, upper)
                    .soft(penalty.clone())
            })
            .collect()
    }

    fn check(&self, buses: usize) -> Result<(), PowerflowError> {
        super::mismatch(|| "vm_pu".to_string(), self.vmin.len(), buses)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::case::Bus;

    /// A bus each: [0.9, 1.1], a narrow [1.0, 1.01], and an isolated one
    fn case() -> Case {
        let mut case = Case::new(200.0);
        for (label, (vmin_pu, vmax_pu), bus_type) in [
            (1, (0.9, 1.1), BusType::PQ),
            (2, (1.0, 1.01), BusType::PQ),
            (3, (0.9, 1.1), BusType::Isolated),
        ] {
            case.bus.push(Bus {
                bus_label: label,
                bus_type,
                pd_mw: 0.0,
                qd_mvar: 0.0,
                gs_mw: 0.0,
                bs_mvar: 0.0,
                area: 1,
                vm_pu: 1.0,
                va_deg: 0.0,
                base_kv: 230.0,
                zone: 1,
                vmax_pu,
                vmin_pu,
            });
        }
        case
    }

    fn close(a: (f64, f64), b: (f64, f64)) -> bool {
        let same = |a: f64, b: f64| a == b || (a - b).abs() < 1e-12;
        same(a.0, b.0) && same(a.1, b.1)
    }

    const NONE: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

    #[test]
    fn the_margin_is_at_most_a_quarter_of_a_bus_s_range() {
        let mut case = case();
        let targets = VoltageTargets::new(&case, 0.005, 1e5).unwrap();
        targets.set_bounds(&mut case).unwrap();
        let bounds = |i: usize| (case.bus[i].vmin_pu, case.bus[i].vmax_pu);
        assert!(close(bounds(0), (0.905, 1.095)));
        assert!(close(bounds(1), (1.0025, 1.0075)));
        case.bus.pop();
        assert!(matches!(
            targets.set_bounds(&mut case),
            Err(PowerflowError::SolutionMismatch { .. })
        ));
        for margin in [-0.01, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                VoltageTargets::new(&case, margin, 1e5),
                Err(PowerflowError::InvalidMargin { .. })
            ));
        }
        for price in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                VoltageTargets::new(&case, 0.0, price),
                Err(PowerflowError::InvalidPenalty { .. })
            ));
        }
    }

    #[test]
    fn a_target_is_the_base_voltage_less_the_excess_and_never_loosens() {
        let mut targets = VoltageTargets::new(&case(), 0.005, 1e5).unwrap();
        assert_eq!(targets.target(0), Some(NONE));
        assert!(targets.constraints().is_empty());
        assert!(!targets.tighten_bus(0, 1.05, 0.0, 0.0));
        assert!(targets.tighten_bus(0, 1.05, 0.02, 0.0));
        assert!(close(targets.target(0).unwrap(), (NONE.0, 1.03)));
        // A smaller excess at a higher voltage asks for less, and changes nothing
        assert!(!targets.tighten_bus(0, 1.06, 0.01, 0.0));
        assert!(close(targets.target(0).unwrap(), (NONE.0, 1.03)));
        assert!(targets.tighten_bus(0, 0.94, 0.0, 0.03));
        assert!(close(targets.target(0).unwrap(), (0.97, 1.03)));
        assert!(!targets.tighten_bus(0, 0.93, 0.0, 0.03));
        assert_eq!(targets.target(3), None);
    }

    #[test]
    fn a_bus_s_worst_excess_counts_and_an_isolated_bus_has_no_target() {
        let mut targets = VoltageTargets::new(&case(), 0.0, 1e5).unwrap();
        let excesses = [
            (0, 0.01),
            (0, 0.03),
            (2, 0.05),
            (0, 0.02),
            (0, -0.04),
            (0, -0.01),
        ]
        .map(|(bus, excess_pu)| VoltageExcess { bus, excess_pu });
        assert_eq!(targets.tighten_by(&[1.0, 1.0, 1.0], excesses.iter()), 1);
        // Down 0.03 from 1.0, and up 0.04 but short of that
        assert!(close(targets.target(0).unwrap(), (0.969, 0.97)));
        // The OPF refuses a row on the isolated bus's voltage, which it doesn't choose
        assert_eq!(targets.target(2), Some(NONE));
        assert_eq!(targets.constraints().len(), 1);
    }

    #[test]
    fn a_target_stays_in_the_bounds_and_short_of_the_other() {
        let both = |first: (f64, f64, f64), second: (f64, f64, f64)| {
            let mut targets = VoltageTargets::new(&case(), 0.005, 1e5).unwrap();
            targets.tighten_bus(0, first.0, first.1, first.2);
            targets.tighten_bus(0, second.0, second.1, second.2);
            targets.target(0).unwrap()
        };
        let nothing = (1.0, 0.0, 0.0);
        assert!(close(both((1.0, 0.5, 0.0), nothing), (NONE.0, 0.905)));
        assert!(close(both((1.0, 0.0, 0.5), nothing), (1.095, NONE.1)));
        let (up, down) = ((1.05, 0.02, 0.0), (1.05, 0.0, 0.01));
        assert!(close(both(up, down), (1.029, 1.03)));
        assert!(close(both(down, up), (1.06, 1.061)));
        assert!(close(both((1.05, 0.02, 0.01), nothing), (1.029, 1.03)));
    }

    #[test]
    fn the_rows_are_in_the_order_the_buses_got_their_targets() {
        let mut targets = VoltageTargets::new(&case(), 0.0, 1e5).unwrap();
        targets.tighten_bus(1, 1.008, 0.004, 0.0);
        targets.tighten_bus(0, 0.92, 0.0, 0.01);
        targets.tighten_bus(1, 1.004, 0.002, 0.0);
        let rows = targets.constraints();
        assert_eq!(rows.len(), 2);
        // In p.u. times the base, 200, so $1e5 per p.u. is $500 per unit
        for (row, (bus, lower, upper)) in rows
            .iter()
            .zip([(1, NONE.0, 1.002 * 200.0), (0, 0.93 * 200.0, NONE.1)])
        {
            assert_eq!(row.terms, [(OpfVariable::Vm(bus), 200.0)]);
            assert!((row.lower == lower || (row.lower - lower).abs() < 1e-9));
            assert!((row.upper == upper || (row.upper - upper).abs() < 1e-9));
            let penalty = Penalty::new([(f64::INFINITY, 500.0)]).unwrap();
            assert_eq!(row.penalty, Some(penalty));
        }
    }
}
