//! The GO Challenge 1 base case checks (`docs/GoParserChecklist.md`, G4), judged by the revised
//! bar written there:
//!
//! 1. On every fetched scenario, our admittances against the formulation's own equations: at
//!    the file's voltages, our bus mismatch `V ∘ conj(Ybus V) − Sbus` is the negative of the
//!    bus imbalance of equations 46 and 49, computed here from `RawCase` alone with the flows of
//!    equations 38 to 45, to within 1e-9 p.u. at every bus.
//! 2. On every Real-Time scenario, the authors' claim that the starting point is feasible:
//!    within the hard bounds 32 to 37, to the evaluator's 1e-4 p.u. The exceptions found in
//!    the data are asserted as recorded.
//! 3. On every Real-Time scenario, the mismatch and an AC power flow from the file's point,
//!    recorded but not judged, since the authors make no claim that the point balances.
//!
//! Each skips when the data isn't fetched, unless `YBUS_REQUIRE_CASES=1`, as in CI.

mod common;

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};

use ybus_powerflow::ac::{ac_power_flow, AcModel};
use ybus_powerflow::case::go::RawCase;
use ybus_powerflow::Case;
use ybus_sparse::Complex;

/// The bar's limit on the difference between our mismatch and the formulation's imbalance
/// (p.u.), in P and in Q at each bus
const MODEL_PU: f64 = 1e-9;
/// The evaluator's tolerance on the hard bounds (p.u.), from the formulation's F.1
const BOUND_PU: f64 = 1e-4;

/// The fetched scenarios, with the network folder's name, such as `Network_01R-10`
fn scenarios() -> Option<Vec<(String, PathBuf)>> {
    let dir = common::go_c1_dir()?; // not fetched; the skip was reported on stderr
    let scenarios: Vec<(String, PathBuf)> = common::go_c1_scenarios(&dir)
        .into_iter()
        .map(|scenario| {
            let network = scenario
                .parent()
                .and_then(Path::file_name)
                .and_then(|name| name.to_str())
                .expect("a scenario is in a network folder")
                .to_string();
            (network, scenario)
        })
        .collect();
    assert_eq!(scenarios.len(), 240, "scenarios under {}", dir.display());
    Some(scenarios)
}

/// Whether `network` is in a Real-Time part: Network_01R-10 is, Network_01O-10 isn't
fn real_time(network: &str) -> bool {
    network.as_bytes().get(10) == Some(&b'R')
}

/// `scenario`'s `case.raw`, read and converted
fn read(scenario: &Path) -> (RawCase, Case) {
    let raw = RawCase::from_path(scenario.join("case.raw")).unwrap();
    let (case, _) = raw.to_case().unwrap();
    (raw, case)
}

/// Our mismatch `V ∘ conj(Ybus V) − Sbus` at the case's own voltages, by bus label
fn mismatch(case: &Case) -> HashMap<usize, Complex<f64>> {
    let model = AcModel::new(case).expect("the converted case builds an AC model");
    let v: Vec<Complex<f64>> = model
        .bus_rows()
        .iter()
        .map(|&row| Complex::from_polar(case.bus[row].vm_pu, case.bus[row].va_deg.to_radians()))
        .collect();
    let current = model
        .ybus()
        .mul_vec(&v)
        .expect("Ybus is square over the buses");
    let sbus = model.sbus_pu(case);
    model
        .bus_rows()
        .iter()
        .zip(v.iter().zip(current).zip(sbus))
        .map(|(&row, ((v, i), s))| (case.bus[row].bus_label, v * i.conj() - s))
        .collect()
}

/// The formulation's bus imbalance at the file's starting point, by bus label: the left sides
/// of equations 46 (real part) and 49 (imaginary part), in p.u. on SBASE. It reads `raw`
/// alone, as Appendix C does, with each flow written as equations 38 to 45 write it.
fn imbalance(raw: &RawCase) -> HashMap<usize, Complex<f64>> {
    let s = raw.sbase_mva;
    let voltage: HashMap<usize, (f64, f64)> = raw
        .buses
        .iter()
        .map(|bus| (bus.bus_label, (bus.vm_pu, bus.va_deg.to_radians())))
        .collect();
    let mut sigma: HashMap<usize, Complex<f64>> = raw
        .buses
        .iter()
        .map(|bus| (bus.bus_label, Complex::new(0.0, 0.0)))
        .collect();
    let mut add = |bus: usize, p: f64, q: f64| {
        *sigma.get_mut(&bus).expect("a record's bus exists") += Complex::new(p, q);
    };

    // Σ p_g and Σ q_g over the active generators (C.6), less the loads (C.4)
    for generator in raw.generators.iter().filter(|g| g.status) {
        add(
            generator.bus_label,
            generator.pg_mw / s,
            generator.qg_mvar / s,
        );
    }
    for load in raw.loads.iter().filter(|l| l.status) {
        add(load.bus_label, -load.pl_mw / s, -load.ql_mvar / s);
    }
    // − g^FS v² and − (−b^FS − b^CS) v², the fixed (C.5) and switched (C.9) shunts
    for shunt in raw.fixed_shunts.iter().filter(|f| f.status) {
        let v2 = voltage[&shunt.bus_label].0.powi(2);
        add(
            shunt.bus_label,
            -shunt.gl_mw / s * v2,
            shunt.bl_mvar / s * v2,
        );
    }
    for shunt in raw.switched_shunts.iter().filter(|w| w.status) {
        let v2 = voltage[&shunt.bus_label].0.powi(2);
        add(shunt.bus_label, 0.0, shunt.binit_mvar / s * v2);
    }

    // − Σ the line flows, equations 38 to 41, with g, b and b^CH from C.7
    for line in raw.lines.iter().filter(|l| l.status) {
        let (o, d) = (line.from_label, line.to_label);
        let ((vo, to), (vd, td)) = (voltage[&o], voltage[&d]);
        let z2 = line.r_pu.powi(2) + line.x_pu.powi(2);
        let (g, b, bch) = (line.r_pu / z2, -line.x_pu / z2, line.b_pu);
        let po = g * vo * vo + (-g * (to - td).cos() - b * (to - td).sin()) * vo * vd;
        let qo = -(b + bch / 2.0) * vo * vo + (b * (to - td).cos() - g * (to - td).sin()) * vo * vd;
        let pd = g * vd * vd + (-g * (td - to).cos() - b * (td - to).sin()) * vo * vd;
        let qd = -(b + bch / 2.0) * vd * vd + (b * (td - to).cos() - g * (td - to).sin()) * vo * vd;
        add(o, -po, -qo);
        add(d, -pd, -qd);
    }
    // − Σ the transformer flows, equations 42 to 45, with g, b, g^M, b^M, τ and θ from C.8
    for transformer in raw.transformers.iter().filter(|t| t.status) {
        let (o, d) = (transformer.from_label, transformer.to_label);
        let ((vo, to), (vd, td)) = (voltage[&o], voltage[&d]);
        let z2 = transformer.r12_pu.powi(2) + transformer.x12_pu.powi(2);
        let (g, b) = (transformer.r12_pu / z2, -transformer.x12_pu / z2);
        let (gm, bm) = (transformer.mag1_pu, transformer.mag2_pu);
        let tau = transformer.windv1 / transformer.windv2;
        let theta = transformer.ang1_deg.to_radians();
        let (ao, ad) = (to - td - theta, td - to + theta);
        let po =
            (g / tau.powi(2) + gm) * vo * vo + (-g / tau * ao.cos() - b / tau * ao.sin()) * vo * vd;
        let qo =
            -(b / tau.powi(2) + bm) * vo * vo + (b / tau * ao.cos() - g / tau * ao.sin()) * vo * vd;
        let pd = g * vd * vd + (-g / tau * ad.cos() - b / tau * ad.sin()) * vo * vd;
        let qd = -b * vd * vd + (b / tau * ad.cos() - g / tau * ad.sin()) * vo * vd;
        add(o, -po, -qo);
        add(d, -pd, -qd);
    }
    sigma
}

#[test]
fn admittances_match_the_formulation() {
    let Some(scenarios) = scenarios() else {
        return;
    };
    let mut worst: BTreeMap<String, f64> = BTreeMap::new();
    let mut misses = Vec::new();
    for (network, scenario) in &scenarios {
        let (raw, case) = read(scenario);
        let ours = mismatch(&case);
        let theirs = imbalance(&raw);
        assert_eq!(
            ours.len(),
            theirs.len(),
            "{}: every bus is in the model",
            scenario.display()
        );
        let record = worst.entry(network[..11].to_string()).or_default();
        for (bus, sigma) in &theirs {
            let difference = ours[bus] + sigma;
            let largest = difference.re.abs().max(difference.im.abs());
            *record = record.max(largest);
            if largest > MODEL_PU {
                misses.push(format!(
                    "{}: bus {bus} differs from the formulation by {difference:.3e} p.u.",
                    scenario.display()
                ));
            }
        }
    }
    println!("network      largest |our mismatch + the formulation's imbalance| (p.u.)");
    for (network, largest) in &worst {
        println!("{network}  {largest:.3e}");
    }
    assert!(
        misses.is_empty(),
        "{} misses of the bar:\n{}",
        misses.len(),
        misses.join("\n")
    );
}

/// The hard bounds the Real-Time starting points break, as recorded on 2026-12-22
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Bound {
    /// VM outside [NVLO, NVHI] (32)
    Vm,
    /// An in-service generator's PG outside [PB, PT] (33)
    Pg,
    /// An in-service generator's QG outside [QB, QT] (35)
    Qg,
    /// An out-of-service generator's PG or QG not 0 (34, 36)
    OutOfService,
    /// An in-service switched shunt's BINIT outside its C.9 range (37)
    Binit,
}

#[test]
fn real_time_starting_points_are_within_bounds_but_the_recorded() {
    let Some(scenarios) = scenarios() else {
        return;
    };
    // (network, bound) → (count, the largest violation in p.u.)
    let mut found: BTreeMap<(String, Bound), (usize, f64)> = BTreeMap::new();
    let mut checked = 0;
    for (network, scenario) in scenarios.iter().filter(|(n, _)| real_time(n)) {
        checked += 1;
        let raw = RawCase::from_path(scenario.join("case.raw")).unwrap();
        let s = raw.sbase_mva;
        let mut check = |bound: Bound, violation: f64| {
            if violation > BOUND_PU {
                let entry = found.entry((network[..11].to_string(), bound)).or_default();
                entry.0 += 1;
                entry.1 = entry.1.max(violation);
            }
        };
        for bus in &raw.buses {
            check(
                Bound::Vm,
                (bus.vm_pu - bus.nvhi_pu).max(bus.nvlo_pu - bus.vm_pu),
            );
        }
        for generator in &raw.generators {
            if generator.status {
                let pg = (generator.pg_mw - generator.pt_mw).max(generator.pb_mw - generator.pg_mw);
                let qg = (generator.qg_mvar - generator.qt_mvar)
                    .max(generator.qb_mvar - generator.qg_mvar);
                check(Bound::Pg, pg / s);
                check(Bound::Qg, qg / s);
            } else {
                let output = generator.pg_mw.abs().max(generator.qg_mvar.abs());
                check(Bound::OutOfService, output / s);
            }
        }
        for shunt in raw.switched_shunts.iter().filter(|w| w.status) {
            let (low, high) = shunt.susceptance_range_mvar();
            check(
                Bound::Binit,
                (shunt.binit_mvar - high).max(low - shunt.binit_mvar) / s,
            );
        }
    }
    assert_eq!(checked, 120, "Real-Time scenarios");

    println!("network      bound         count  largest (p.u.)");
    for ((network, bound), (count, largest)) in &found {
        println!(
            "{network}  {:<12}  {count:5}  {largest:.3e}",
            format!("{bound:?}")
        );
    }
    let counts: BTreeMap<(&str, Bound), usize> = found
        .iter()
        .map(|((network, bound), (count, _))| ((network.as_str(), *bound), *count))
        .collect();
    let recorded = BTreeMap::from([
        (("Network_01R", Bound::OutOfService), 417),
        (("Network_03R", Bound::OutOfService), 720),
        (("Network_05R", Bound::OutOfService), 2100),
        (("Network_07R", Bound::OutOfService), 1860),
        (("Network_07R", Bound::Binit), 360),
        (("Network_10R", Bound::Pg), 8),
    ]);
    assert_eq!(counts, recorded, "the bounds broken, against the record");
    let binit = found[&("Network_07R".to_string(), Bound::Binit)].1;
    assert!(
        binit <= 4e-4 + 1e-12,
        "Network 07's BINIT is {binit:.3e} p.u. outside its range, beyond the recorded 4e-4"
    );
}

/// A network's worst values over its Real-Time scenarios, for the record
#[derive(Default)]
struct Record {
    scenarios: usize,
    dp_pu: f64,
    dq_pu: f64,
    /// The largest |ΔQ| at a bus with no in-service generator or switched shunt
    dq_fixed_pu: f64,
    failures: usize,
    iterations: usize,
    vm_pu: f64,
    va_deg: f64,
}

#[test]
fn real_time_mismatch_and_power_flow_are_recorded() {
    let Some(scenarios) = scenarios() else {
        return;
    };
    let mut records: BTreeMap<String, Record> = BTreeMap::new();
    for (network, scenario) in scenarios.iter().filter(|(n, _)| real_time(n)) {
        let (raw, case) = read(scenario);
        let record = records.entry(network[..11].to_string()).or_default();
        record.scenarios += 1;

        let free: HashSet<usize> = raw
            .generators
            .iter()
            .filter(|g| g.status)
            .map(|g| g.bus_label)
            .chain(
                raw.switched_shunts
                    .iter()
                    .filter(|w| w.status)
                    .map(|w| w.bus_label),
            )
            .collect();
        for (bus, s) in mismatch(&case) {
            record.dp_pu = record.dp_pu.max(s.re.abs());
            record.dq_pu = record.dq_pu.max(s.im.abs());
            if !free.contains(&bus) {
                record.dq_fixed_pu = record.dq_fixed_pu.max(s.im.abs());
            }
        }

        match ac_power_flow(&case) {
            Ok(solution) => {
                record.iterations = record.iterations.max(solution.iterations);
                for (row, bus) in case.bus.iter().enumerate() {
                    record.vm_pu = record.vm_pu.max((solution.vm_pu[row] - bus.vm_pu).abs());
                    record.va_deg = record.va_deg.max((solution.va_deg[row] - bus.va_deg).abs());
                }
            }
            Err(_) => record.failures += 1,
        }
    }
    assert_eq!(
        records.values().map(|r| r.scenarios).sum::<usize>(),
        120,
        "Real-Time scenarios"
    );

    println!(
        "network      scenarios  max_dp_pu  max_dq_pu  max_dq_fixed_pu  pf_failures  \
         iterations  vm_pu      va_deg"
    );
    for (network, r) in &records {
        println!(
            "{network}  {:9}  {:9.3e}  {:9.3e}  {:15.3e}  {:11}  {:10}  {:9.3e}  {:9.3e}",
            r.scenarios,
            r.dp_pu,
            r.dq_pu,
            r.dq_fixed_pu,
            r.failures,
            r.iterations,
            r.vm_pu,
            r.va_deg
        );
    }
}
