//! The security-constrained optimal power flow of the GO Competition's Challenge 1
//! (goal 3, `docs/ScopfChecklist.md`): a base case dispatch, and each contingency's response
//! to it, scored as the competition scored them.
//!
//! A [`ScopfSolution`] is what the competition's evaluator scores, as its `solution1.txt` and
//! `solution2.txt` hold it (the formulation's Appendix E): each bus's
//! voltage and switched shunt susceptance, and each generator's output, in the base case and in
//! each contingency, with the contingency's real power change `Δ_k`. Read a
//! [`GoInstance`] for the problem, with [`crate::case::go`].
//!
//! [`solution_files`] reads and writes the two files ([`ScopfSolution::read_files`],
//! [`ScopfSolution::write_files`]), [`evaluation`] scores a solution as the competition's
//! evaluator did ([`evaluation::evaluate`]), [`response`] answers each contingency of a given
//! base case by a power flow ([`response::respond_all`]), [`voltage`] tightens the base case's
//! voltages by what the responses show ([`voltage::VoltageTargets`]), [`dc`] checks each
//! contingency of a DC base case ([`dc::DcCheck`]) and solves the DC SCOPF by screening them
//! ([`dc::dc_scopf`]), and [`ac`] puts them together: the AC SCOPF,
//! an AC base case solved again and again, tightened by its responses ([`ac::ac_scopf`]).
//!
//! Solutions are in the files' units (MW, MVAr, degrees and per unit), indexed by the
//! instance's rows: bus row `i` is `instance.raw.buses[i]`, generator row `k` is
//! `instance.case.generator[k]`, and contingency `c` is
//! `instance.contingencies.contingencies[c]`.

pub mod ac;
pub mod dc;
pub mod evaluation;
pub mod response;
pub mod solution_files;
pub mod voltage;

use crate::case::go::GoInstance;
use crate::opf::ac::AcOpfSolution;
use crate::powerflow_error::PowerflowError;

/// One state of the network in a solution: the base case's, or a contingency's.
///
/// Every bus and every generator has an entry, in or out of service, as the solution files
/// list them.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct OperatingPoint {
    /// Each bus's voltage magnitude (p.u.)
    pub vm_pu: Vec<f64>,
    /// Each bus's voltage angle (degrees)
    pub va_deg: Vec<f64>,
    /// Each bus's switched shunt susceptance, as the MVAr it injects at 1.0 p.u. voltage, 0.0
    /// where the bus has none. Held by bus, as the solution files and the competition's
    /// evaluator hold it: a GO case has at most one switched shunt per bus.
    pub bs_mvar: Vec<f64>,
    /// Each generator's real power output (MW). In a contingency the evaluator recomputes it
    /// from `Δ_k` (the formulation's equation 86), whatever is given here.
    pub pg_mw: Vec<f64>,
    /// Each generator's reactive power output (MVAr)
    pub qg_mvar: Vec<f64>,
}

impl OperatingPoint {
    /// A point with every value 0.0, for `buses` buses and `generators` generators, to fill
    /// in.
    pub fn new(buses: usize, generators: usize) -> OperatingPoint {
        OperatingPoint {
            vm_pu: vec![0.0; buses],
            va_deg: vec![0.0; buses],
            bs_mvar: vec![0.0; buses],
            pg_mw: vec![0.0; generators],
            qg_mvar: vec![0.0; generators],
        }
    }

    /// The point an AC OPF of `instance`'s case reached, such as
    /// [`ac_opf`](crate::opf::ac::ac_opf)`(&instance.case)`: its voltages, its outputs, and
    /// each switched shunt's susceptance at its bus. Out-of-service generators and shunts
    /// report 0.0, as the OPF reports them.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] if `solution`'s tables don't fit the instance's
    /// case.
    pub fn from_ac_opf(
        instance: &GoInstance,
        solution: &AcOpfSolution,
    ) -> Result<OperatingPoint, PowerflowError> {
        let case = &instance.case;
        let buses = case.bus.len();
        let generators = case.generator.len();
        for (what, expected, found) in [
            ("AC OPF vm_pu", buses, solution.vm_pu.len()),
            ("AC OPF va_deg", buses, solution.va_deg.len()),
            ("AC OPF pg_mw", generators, solution.pg_mw.len()),
            ("AC OPF qg_mvar", generators, solution.qg_mvar.len()),
            (
                "AC OPF switched_bs_mvar",
                case.switched_shunt.len(),
                solution.switched_bs_mvar.len(),
            ),
        ] {
            mismatch(|| what.to_string(), expected, found)?;
        }
        let rows = case.bus_indices();
        let mut bs_mvar = vec![0.0; buses];
        for (shunt, &b) in case.switched_shunt.iter().zip(&solution.switched_bs_mvar) {
            // Case::validate checks each shunt's bus, and to_case allows one per bus
            bs_mvar[rows[&shunt.bus_label]] += b;
        }
        Ok(OperatingPoint {
            vm_pu: solution.vm_pu.clone(),
            va_deg: solution.va_deg.clone(),
            bs_mvar,
            pg_mw: solution.pg_mw.clone(),
            qg_mvar: solution.qg_mvar.clone(),
        })
    }

    /// Checks each table's length against `buses` and `generators`, naming the tables the base
    /// case's (`contingency` 0) or contingency `contingency`'s, counting from 1.
    fn check(
        &self,
        contingency: usize,
        buses: usize,
        generators: usize,
    ) -> Result<(), PowerflowError> {
        let name = || match contingency {
            0 => "base case".to_string(),
            c => format!("contingency {c}'s"),
        };
        for (table, expected, found) in [
            ("vm_pu", buses, self.vm_pu.len()),
            ("va_deg", buses, self.va_deg.len()),
            ("bs_mvar", buses, self.bs_mvar.len()),
            ("pg_mw", generators, self.pg_mw.len()),
            ("qg_mvar", generators, self.qg_mvar.len()),
        ] {
            mismatch(|| format!("{} {table}", name()), expected, found)?;
        }
        Ok(())
    }
}

/// One contingency's response, as `solution2.txt` gives it for the contingency.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ContingencySolution {
    /// The network's state after the contingency
    pub point: OperatingPoint,
    /// The real power change `Δ_k` (MW) that the participating generators share in proportion
    /// to their participation factors (the formulation's equations 84 to 86)
    pub delta_mw: f64,
}

impl ContingencySolution {
    /// The response with state `point` and real power change `delta_mw`.
    pub fn new(point: OperatingPoint, delta_mw: f64) -> ContingencySolution {
        ContingencySolution { point, delta_mw }
    }
}

/// A solution of a GO Challenge 1 instance: the base case, and one response per contingency,
/// in the instance's order, as `solution1.txt` and `solution2.txt` hold them.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ScopfSolution {
    /// The base case
    pub base: OperatingPoint,
    /// Each contingency's response, by contingency
    pub contingencies: Vec<ContingencySolution>,
}

impl ScopfSolution {
    /// The solution with base case `base` and responses `contingencies`.
    pub fn new(base: OperatingPoint, contingencies: Vec<ContingencySolution>) -> ScopfSolution {
        ScopfSolution {
            base,
            contingencies,
        }
    }

    /// The competition's `c_slack` solution of `instance`, as its WorstCase solver
    /// (`GOCompetition/WorstCase`'s `solver.py`) builds it: a solution meeting every hard
    /// constraint, whose objective, `c_slack`, caps every scenario's score (F.2;
    /// [`evaluation::Evaluator::c_slack`]).
    ///
    /// - **Each bus,** in the base case and every contingency, at the midpoint of the tighter of
    ///   its normal and emergency voltage ranges, `(min(NVHI, EVHI) + max(NVLO, EVLO)) / 2`,
    ///   with angle 0 and switched shunt susceptance 0.
    /// - **Each in-service generator** at the midpoints of its real and reactive ranges, and
    ///   each out-of-service one at 0.
    /// - **In a contingency,** the same, but the generator the contingency takes out at 0, and
    ///   `Δ_k = 0`.
    ///
    /// The voltages don't move between the base case and a contingency, so the PV/PQ
    /// conditions hold. A switched shunt's range always holds 0, and nothing else depends on
    /// the network, so every hard constraint is met; the soft ones are what it pays for.
    pub fn c_slack(instance: &GoInstance) -> ScopfSolution {
        let raw = &instance.raw;
        let mut base = OperatingPoint::new(raw.buses.len(), raw.generators.len());
        for (i, bus) in raw.buses.iter().enumerate() {
            base.vm_pu[i] = 0.5 * (bus.nvhi_pu.min(bus.evhi_pu) + bus.nvlo_pu.max(bus.evlo_pu));
        }
        for (k, g) in raw.generators.iter().enumerate() {
            if g.status {
                base.pg_mw[k] = 0.5 * (g.pt_mw + g.pb_mw);
                base.qg_mvar[k] = 0.5 * (g.qt_mvar + g.qb_mvar);
            }
        }
        ScopfSolution::carry_over(instance, base)
    }

    /// `base` carried over to each of `instance`'s contingencies: each response holds the
    /// base case's voltages, angles, switched shunts and outputs, with `Δ_k = 0`, except that
    /// the generator a contingency takes out is at 0, as its limits there are. This is
    /// [`ScopfSolution::c_slack`]'s response, and S2's baseline from an AC OPF:
    ///
    /// ```no_run
    /// # use ybus_powerflow::case::go::GoInstance;
    /// # use ybus_powerflow::opf::ac::ac_opf;
    /// # use ybus_powerflow::scopf::{OperatingPoint, ScopfSolution};
    /// # fn main() -> Result<(), ybus_powerflow::PowerflowError> {
    /// let instance = GoInstance::from_scenario_dir("Network_01O-10/scenario_1")?;
    /// let base = OperatingPoint::from_ac_opf(&instance, &ac_opf(&instance.case)?)?;
    /// let baseline = ScopfSolution::carry_over(&instance, base);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// The voltages don't move, so the PV/PQ conditions hold, and with `Δ_k = 0` no generator
    /// moves. What's left to fail is the flows, which no longer balance where a contingency
    /// took something out.
    pub fn carry_over(instance: &GoInstance, base: OperatingPoint) -> ScopfSolution {
        let contingencies = (0..instance.outages.len())
            .map(|c| ScopfSolution::carried_over(instance, c, &base))
            .collect();
        ScopfSolution::new(base, contingencies)
    }

    /// [`ScopfSolution::carry_over`]'s response to contingency `c`
    fn carried_over(instance: &GoInstance, c: usize, base: &OperatingPoint) -> ContingencySolution {
        let mut point = base.clone();
        for &k in &instance.outages[c].generators {
            point.pg_mw[k] = 0.0;
            point.qg_mvar[k] = 0.0;
        }
        ContingencySolution::new(point, 0.0)
    }

    /// Checks that the solution fits `instance`: a response per contingency, and in the base
    /// case and each response, an entry per bus and per generator.
    ///
    /// # Errors
    ///
    /// [`PowerflowError::SolutionMismatch`] naming the first table that doesn't fit, such as
    /// `contingency 3's pg_mw` (counting from 1, as the instance's files do).
    pub fn check(&self, instance: &GoInstance) -> Result<(), PowerflowError> {
        let buses = instance.case.bus.len();
        let generators = instance.case.generator.len();
        mismatch(
            || "contingencies".to_string(),
            instance.contingencies.contingencies.len(),
            self.contingencies.len(),
        )?;
        self.base.check(0, buses, generators)?;
        for (c, response) in self.contingencies.iter().enumerate() {
            response.point.check(c + 1, buses, generators)?;
        }
        Ok(())
    }
}

/// [`PowerflowError::SolutionMismatch`], naming the table `what()`, if `found` isn't `expected`
fn mismatch(
    what: impl FnOnce() -> String,
    expected: usize,
    found: usize,
) -> Result<(), PowerflowError> {
    if found == expected {
        Ok(())
    } else {
        Err(PowerflowError::SolutionMismatch {
            what: what(),
            expected,
            found,
        })
    }
}
