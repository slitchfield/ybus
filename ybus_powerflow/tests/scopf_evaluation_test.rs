//! The SCOPF's evaluator (`scopf::evaluation`, goal 3's phase S2 in `docs/ScopfChecklist.md`),
//! the competition's `evaluation.py` ported, on a hand-built network whose numbers are worked
//! out by hand here.
//!
//! The network, on a 100 MVA base:
//!
//! - **Buses** 1 and 2 in area 1, 3 and 4 in area 2. Voltage limits are [0.9, 1.1] p.u., and
//!   [0.8, 1.2] in a contingency.
//! - **A load** of 100 MW and 20 MVAr at bus 2. **A fixed shunt** of 5 MVAr at bus 4, and a
//!   **switched shunt** there of 2 × 10 MVAr and 1 × −5 MVAr, so [−5, 20] MVAr.
//! - **Lines** 1–2 (x = 0.1, rated 50 MVA, 60 in a contingency) and 3–4 (x = 0.2), lossless
//!   and without charging. **A transformer** 2–3 (x = 0.1, ratio 1, rated 50 and 60 MVA).
//! - **Generators** with participation factors α:
//!   - (1, '1'): [0, 200] MW, ±100 MVAr, α = 1, costing 10 $/MWh to 100 MW, then 20 $/MWh;
//!   - (2, '1'): [50, 150] MW, ±50 MVAr, α = 3, costing $500 at 50 MW, then 20 $/MWh;
//!   - (3, '1'): [0, 100] MW, ±40 MVAr, α = 2, costing 30 $/MWh;
//!   - (3, '2'): out of service.
//! - **Contingencies**, in order: line 1–2 out (area 1), generator (3, '1') out (area 2), none,
//!   and the transformer out (areas 1 and 2).
//!
//! The balanced point: every voltage 1 p.u. at angle 0, the switched shunt at −5 MVAr to
//! cancel the fixed one, and generator (2, '1') at 100 MW and 20 MVAr to serve the load. No
//! branch carries anything, every residual is 0, and it costs $1500/h.

use std::path::PathBuf;

use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::case::GenCost;
use ybus_powerflow::opf::ac::{ac_opf, ac_opf_with_options, AcOpfOptions};
use ybus_powerflow::scopf::evaluation::{
    base_case_soft_limits, evaluate, Evaluator, Violation, BASE_CASE_WEIGHT, HARD_TOLERANCE,
};
use ybus_powerflow::scopf::{ContingencySolution, OperatingPoint, ScopfSolution};
use ybus_powerflow::PowerflowError;

const RAW: &str = "\
0, 100.00, 33, 0, 0, 60.00 / the evaluator's hand-built network
four buses, two areas
for scopf_evaluation_test.rs
1,'',230.0,3,1,1,1,1.0,0.0,1.1,0.9,1.2,0.8
2,'',230.0,2,1,1,1,1.0,0.0,1.1,0.9,1.2,0.8
3,'',230.0,2,2,1,1,1.0,0.0,1.1,0.9,1.2,0.8
4,'',230.0,1,2,1,1,1.0,0.0,1.1,0.9,1.2,0.8
0 / END OF BUS DATA, BEGIN LOAD DATA
2,'1',1,1,1,100.0,20.0,0.0,0.0,0.0,0.0,1,1,0
0 / END OF LOAD DATA, BEGIN FIXED SHUNT DATA
4,'1',1,0.0,5.0
0 / END OF FIXED SHUNT DATA, BEGIN GENERATOR DATA
1,'1',0.0,0.0,100.0,-100.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,100.0,200.0,0.0,1,1.0,0,1.0,0,1.0,0,1.0,0,1.0
2,'1',100.0,20.0,50.0,-50.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,100.0,150.0,50.0,1,1.0,0,1.0,0,1.0,0,1.0,0,1.0
3,'1',0.0,0.0,40.0,-40.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,100.0,100.0,0.0,1,1.0,0,1.0,0,1.0,0,1.0,0,1.0
3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,0,100.0,100.0,10.0,1,1.0,0,1.0,0,1.0,0,1.0,0,1.0
0 / END OF GENERATOR DATA, BEGIN BRANCH DATA
1,2,'1',0.0,0.1,0.0,50.0,0.0,60.0,0.0,0.0,0.0,0.0,1,1,0.0,1,1.0,0,1.0,0,1.0,0,1.0
3,4,'1',0.0,0.2,0.0,100.0,0.0,120.0,0.0,0.0,0.0,0.0,1,1,0.0,1,1.0,0,1.0,0,1.0,0,1.0
0 / END OF BRANCH DATA, BEGIN TRANSFORMER DATA
2,3,0,'1',1,1,1,0.0,0.0,2,'',1,1,1.0,0,1.0,0,1.0,0,1.0,''
0.0,0.1,100.0
1.0,230.0,0.0,50.0,0.0,60.0,0,0,1.1,0.9,1.1,0.9,33,0,0.0,0.0,0.0
1.0,230.0
0 / END OF TRANSFORMER DATA, BEGIN AREA DATA
1,1,0.0,10.0,'AREA ONE'
2,3,0.0,10.0,'AREA TWO'
0 / END OF AREA DATA, BEGIN TWO-TERMINAL DC DATA
0 / END OF TWO-TERMINAL DC DATA, BEGIN VSC DC LINE DATA
0 / END OF VSC DC LINE DATA, BEGIN IMPEDANCE CORRECTION DATA
0 / END OF IMPEDANCE CORRECTION DATA, BEGIN MULTI-TERMINAL DC DATA
0 / END OF MULTI-TERMINAL DC DATA, BEGIN MULTI-SECTION LINE DATA
0 / END OF MULTI-SECTION LINE DATA, BEGIN ZONE DATA
1,'ZONE ONE'
0 / END OF ZONE DATA, BEGIN INTER-AREA TRANSFER DATA
0 / END OF INTER-AREA TRANSFER DATA, BEGIN OWNER DATA
1,'OWNER ONE'
0 / END OF OWNER DATA, BEGIN FACTS DEVICE DATA
0 / END OF FACTS DEVICE DATA, BEGIN SWITCHED SHUNT DATA
4,1,0,1,1.05,0.95,0,100.0,'',0.0,2,10.0,1,-5.0,0,0.0,0,0.0,0,0.0,0,0.0,0,0.0,0,0.0
0 / END OF SWITCHED SHUNT DATA, BEGIN GNE DEVICE DATA
0 / END OF GNE DEVICE DATA, BEGIN INDUCTION MACHINE DATA
0 / END OF INDUCTION MACHINE DATA
Q
";

const ROP: &str = "\
0 / the evaluator's hand-built network
0 / END OF BUS VOLTAGE ATTRIBUTE DATA, BEGIN ADJUSTABLE BUS SHUNT DATA
0 / END OF ADJUSTABLE BUS SHUNT DATA, BEGIN BUS LOAD DATA
0 / END OF BUS LOAD DATA, BEGIN ADJUSTABLE BUS LOAD TABLE DATA
0
1,'1',1.0,1
2,'1',1.0,2
3,'1',1.0,3
3,'2',1.0,4
0 / END OF GENERATOR DISPATCH DATA, BEGIN ACTIVE POWER DISPATCH TABLE DATA
1,200.0,0.0,1.0,2,1,1
2,150.0,50.0,1.0,2,1,2
3,100.0,0.0,1.0,2,1,3
4,100.0,10.0,1.0,2,1,4
0 / END OF ACTIVE POWER DISPATCH TABLE DATA, BEGIN GENERATOR RESERVE DATA
0 / END OF GENERATOR RESERVE DATA, BEGIN GENERATION REACTIVE CAPABILITY DATA
0 / END OF GENERATION REACTIVE CAPABILITY DATA, BEGIN ADJUSTABLE BRANCH REACTANCE DATA
0 / END OF ADJUSTABLE BRANCH REACTANCE DATA, BEGIN PIECE-WISE LINEAR COST TABLES
1,'one',3
0,0
100,1000
200,3000
2,'two',2
50,500
150,2500
3,'three',2
0,0
100,3000
4,'four',2
10,0
100,900
0 / END OF PIECE-WISE LINEAR COST TABLES, BEGIN PIECE-WISE QUADRATIC COST TABLES
0 / END OF PIECE-WISE QUADRATIC COST TABLES, BEGIN POLYNOMIAL AND EXPONENTIAL COST TABLES
0 / END OF POLYNOMIAL AND EXPONENTIAL COST TABLES, BEGIN PERIOD RESERVE DATA
0 / END OF PERIOD RESERVE DATA, BEGIN BRANCH FLOW CONSTRAINT DATA
0 / END OF BRANCH FLOW CONSTRAINT DATA, BEGIN INTERFACE FLOW CONSTRAINT DATA
0 / END OF INTERFACE FLOW CONSTRAINT DATA, BEGIN LINEAR CONSTRAINT DEPENDENCY DATA
0 / END OF LINEAR CONSTRAINT DEPENDENCY DATA
Q
";

const INL: &str = "\
1,'1',0.0,1.0,0.0,1.0,0.0
2,'1',0.0,1.0,0.0,3.0,0.0
3,'1',0.0,1.0,0.0,2.0,0.0
3,'2',0.0,1.0,0.0,5.0,0.0
0
Q
";

const CON: &str = "\
CONTINGENCY LINE-1-2
OPEN BRANCH FROM BUS 1 TO BUS 2 CIRCUIT 1
END
CONTINGENCY GEN-3-1
REMOVE UNIT 1 FROM BUS 3
END
CONTINGENCY NONE
END
CONTINGENCY XF-2-3
OPEN BRANCH FROM BUS 2 TO BUS 3 CIRCUIT 1
END
END
";

/// Rows: buses 1 to 4 are 0 to 3; generators (1, '1'), (2, '1'), (3, '1'), (3, '2') are 0 to
/// 3; lines 1–2 and 3–4 are branch rows 0 and 1, the transformer row 2; and the contingencies
/// are 0 to 3 in the order above.
const LINE_1_2: usize = 0;
const GEN_3_1_OUT: usize = 1;
const NO_EVENT: usize = 2;
const TRANSFORMER_OUT: usize = 3;

/// The network, written to a folder of its own for `test`
fn network(test: &str) -> GoInstance {
    network_from(test, RAW)
}

/// The network with `raw` for its `case.raw`
fn network_from(test: &str, raw: &str) -> GoInstance {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join("scopf_evaluation_test")
        .join(test);
    std::fs::create_dir_all(&dir).unwrap();
    let mut paths = Vec::new();
    for (name, text) in [
        ("case.raw", raw),
        ("case.rop", ROP),
        ("case.inl", INL),
        ("case.con", CON),
    ] {
        std::fs::write(dir.join(name), text).unwrap();
        paths.push(dir.join(name));
    }
    GoInstance::from_paths(&paths[0], &paths[1], &paths[2], &paths[3]).unwrap()
}

/// The balanced point
fn balanced() -> OperatingPoint {
    let mut point = OperatingPoint::new(4, 4);
    point.vm_pu = vec![1.0; 4];
    point.bs_mvar[3] = -5.0;
    point.pg_mw[1] = 100.0;
    point.qg_mvar[1] = 20.0;
    point
}

/// The balanced point as a whole solution: each contingency's response the base case, with no
/// change
fn balanced_solution() -> ScopfSolution {
    ScopfSolution::new(
        balanced(),
        (0..4)
            .map(|_| ContingencySolution::new(balanced(), 0.0))
            .collect(),
    )
}

/// Table 50's price of a residual of `mw` MW, MVAr or MVA, worked out block by block. The
/// blocks' sizes are 2 and 50, as `evaluation.py` reads them: 2 at $1000, the next 50 at
/// $5000, and past 52 at $1,000,000.
fn price(mw: f64) -> f64 {
    let mw = mw.abs();
    1000.0 * mw.min(2.0) + 5000.0 * (mw - 2.0).clamp(0.0, 50.0) + 1e6 * (mw - 52.0).max(0.0)
}

fn close(found: f64, expected: f64) {
    let tolerance = 1e-9 * expected.abs().max(1.0);
    assert!(
        (found - expected).abs() <= tolerance,
        "found {found}, expected {expected}"
    );
}

/// A violation's value and row
fn at(v: Violation) -> (f64, Option<usize>) {
    (v.value, v.row)
}

#[test]
fn the_balanced_point_costs_only_its_generation() {
    let instance = network("balanced");
    let evaluation = evaluate(&instance, &balanced_solution()).unwrap();
    // (2, '1') at 100 MW: $500 at 50 MW, then 20 $/MWh
    close(evaluation.cost, 1500.0);
    close(evaluation.objective, 1500.0);
    assert_eq!(evaluation.penalty, 0.0);
    assert!(!evaluation.infeasible);
    assert_eq!(evaluation.max_soft_violation, 0.0);
    assert_eq!(evaluation.max_hard_violation, 0.0);
    let base = &evaluation.base.violations;
    // no violation: the first row, as evaluation.py's argmax gives it
    assert_eq!(at(base.vm_max), (0.0, Some(0)));
    assert_eq!(at(base.transformer_to), (0.0, Some(2)));
    // kinds not evaluated have no row
    assert_eq!(at(base.pvpq_under), (0.0, None));
    let contingency = &evaluation.contingencies[LINE_1_2].violations;
    assert_eq!(at(contingency.pg_max), (0.0, None));
    assert_eq!(contingency.pvpq_over.row, Some(0));
    for c in &evaluation.contingencies {
        assert_eq!(c.penalty, 0.0);
        assert!(!c.infeasible);
    }
}

#[test]
fn costs_interpolate_and_extend_the_tables() {
    let mut instance = network("costs");
    let cost = |instance: &GoInstance, pg: [f64; 4]| {
        let mut point = balanced();
        point.pg_mw = pg.to_vec();
        Evaluator::new(instance).unwrap().base_cost(&point).unwrap()
    };
    // (1, '1') at 150 MW: $1000 at 100 MW, then 20 $/MWh, so $2000. (2, '1') at 40 MW, below
    // its table: the first segment extended, $500 − 20·10 = $300. (3, '1') at 50 MW, $1500.
    // (3, '2') is out of service, so its output costs nothing.
    close(cost(&instance, [150.0, 40.0, 50.0, 20.0]), 3800.0);
    // (1, '1') at 250 MW, past its table: the last segment extended, $3000 + 20·50 = $4000
    close(cost(&instance, [250.0, 40.0, 50.0, 20.0]), 5800.0);

    // a repeated p, as evaluation.py drops it: the first point at it is kept, so (3, '1') at
    // 50 MW costs $1500, not $1525 through (0, 50)
    let costs = instance.case.gencost.as_mut().unwrap();
    costs[2] = GenCost::PiecewiseLinear {
        startup: 0.0,
        shutdown: 0.0,
        points: vec![(0.0, 0.0), (0.0, 50.0), (100.0, 3000.0)],
    };
    close(cost(&instance, [150.0, 40.0, 50.0, 0.0]), 3800.0);

    // tables evaluation.py assumes away
    let refused = |instance: &GoInstance| match Evaluator::new(instance) {
        Err(PowerflowError::UnsupportedCost { row, reason }) => (row, reason),
        other => panic!("expected UnsupportedCost, got {other:?}"),
    };
    for (points, reason) in [
        (
            vec![(0.0, 0.0), (100.0, 10.0), (50.0, 20.0)],
            "its cost points' p decreases",
        ),
        (
            vec![(5.0, 0.0), (5.0, 1.0)],
            "its cost has fewer than two distinct points",
        ),
    ] {
        instance.case.gencost.as_mut().unwrap()[2] = GenCost::PiecewiseLinear {
            startup: 0.0,
            shutdown: 0.0,
            points,
        };
        assert_eq!(refused(&instance), (2, reason));
    }
    instance.case.gencost.as_mut().unwrap()[2] = GenCost::Polynomial {
        startup: 0.0,
        shutdown: 0.0,
        coeffs: vec![1.0, 0.0],
    };
    assert_eq!(
        refused(&instance),
        (2, "the evaluator needs a piecewise linear cost")
    );
    instance.case.gencost = None;
    assert!(matches!(
        Evaluator::new(&instance),
        Err(PowerflowError::MissingField { field: "gencost" })
    ));
}

#[test]
fn imbalances_are_priced_in_table_50_s_blocks() {
    let instance = network("blocks");
    let evaluator = Evaluator::new(&instance).unwrap();
    // (2, '1') short of bus 2's 100 MW load by 1, 2, 30, 52, 53 and 60 MW, and over it by 1:
    // the blocks are 2 MW at $1000, the next 50 at $5000 and the rest at $1,000,000, weighted
    // by δ = 1/2
    for (pg, expected) in [
        (99.0, 500.0),
        (98.0, 1000.0),
        (70.0, 0.5 * (2000.0 + 28.0 * 5000.0)),
        (48.0, 0.5 * (2000.0 + 50.0 * 5000.0)),
        (47.0, 0.5 * (2000.0 + 50.0 * 5000.0 + 1e6)),
        (40.0, 0.5 * (2000.0 + 50.0 * 5000.0 + 8.0 * 1e6)),
        (101.0, 500.0),
    ] {
        let mut point = balanced();
        point.pg_mw[1] = pg;
        let base = evaluator.evaluate_base(&point).unwrap();
        close(base.penalty, expected);
        close(base.penalty, BASE_CASE_WEIGHT * price(100.0 - pg));
        let (value, row) = at(base.violations.p_balance);
        close(value, (100.0 - pg).abs() / 100.0);
        assert_eq!(row, Some(1));
        // 40 MW is below (2, '1')'s 50 MW minimum, a hard constraint
        assert_eq!(base.infeasible, pg < 50.0, "{pg} MW");
        if pg < 50.0 {
            let (value, row) = at(base.violations.pg_min);
            close(value, (50.0 - pg) / 100.0);
            assert_eq!(row, Some(1));
        }
    }
}

#[test]
fn the_reactive_balance_counts_both_shunts() {
    let mut instance = network("shunts");
    let base = |instance: &GoInstance, bs4: f64, bs1: f64| {
        let mut point = balanced();
        point.bs_mvar[3] = bs4;
        point.bs_mvar[0] = bs1;
        Evaluator::new(instance)
            .unwrap()
            .evaluate_base(&point)
            .unwrap()
    };
    // the switched shunt at 15 MVAr with the fixed shunt's 5: bus 4 injects 20 MVAr that
    // nothing takes
    let at_15 = base(&instance, 15.0, 0.0);
    close(at_15.penalty, 0.5 * (2000.0 + 18.0 * 5000.0));
    let (value, row) = at(at_15.violations.q_balance);
    close(value, 0.2);
    assert_eq!(row, Some(3));
    assert!(!at_15.infeasible);

    // past its range of [−5, 20] MVAr either way, at bus 4; and any susceptance at bus 1,
    // which has no switched shunt
    let over = base(&instance, 25.0, 0.0);
    assert_eq!(at(over.violations.bs_max).1, Some(3));
    close(over.violations.bs_max.value, 0.05);
    assert!(over.infeasible);
    let under = base(&instance, -10.0, 0.0);
    close(under.violations.bs_min.value, 0.05);
    close(under.penalty, 0.5 * price(5.0));
    let elsewhere = base(&instance, -5.0, 1.0);
    assert_eq!(at(elsewhere.violations.bs_max).1, Some(0));
    close(elsewhere.violations.bs_max.value, 0.01);

    // the fixed shunt out of service: the switched shunt's −5 MVAr is left
    instance.raw.fixed_shunts[0].status = false;
    close(base(&instance, -5.0, 0.0).penalty, 0.5 * price(5.0));
}

/// The balanced point with bus 1's angle at `degrees`
fn angled(degrees: f64) -> OperatingPoint {
    let mut point = balanced();
    point.va_deg[0] = degrees;
    point
}

#[test]
fn a_line_s_rating_is_on_its_current() {
    let mut instance = network("line");
    // line 1–2, lossless with x = 0.1, carries |S| = 20·sin(θ/2) p.u. at each end at 1 p.u.:
    // 10·sin θ real and 10·(1 − cos θ) reactive. Choose |S| = 0.65 p.u., over its 0.5.
    let theta = 2.0 * (0.65f64 / 20.0).asin();
    let degrees = theta.to_degrees();
    let (p, q) = (1000.0 * theta.sin(), 1000.0 * (1.0 - theta.cos()));
    let evaluator = Evaluator::new(&instance).unwrap();
    let base = evaluator.evaluate_base(&angled(degrees)).unwrap();
    let violations = &base.violations;
    close(violations.line_from.value, 0.15);
    close(violations.line_to.value, 0.15);
    assert_eq!(
        (violations.line_from.row, violations.line_to.row),
        (Some(0), Some(0))
    );
    // the branch once, on its larger end, and both its buses' imbalances
    close(
        base.penalty,
        0.5 * (price(15.0) + 2.0 * price(p) + 2.0 * price(q)),
    );
    assert!(
        !base.infeasible,
        "soft constraints don't make it infeasible"
    );

    // the rating is on the current, R·v at each end: at 1.1 p.u. throughout, |S| grows by
    // 1.21 to 0.7865, and the rating by 1.1 to 0.55
    let mut high = angled(degrees);
    high.vm_pu = vec![1.1; 4];
    let base = evaluator.evaluate_base(&high).unwrap();
    close(base.violations.line_from.value, 0.65 * 1.21 - 0.55);

    // in a contingency the rating is RATEC, 0.6 p.u.; with the line out, it carries nothing
    let response = |point| ContingencySolution::new(point, 0.0);
    let none = evaluator
        .evaluate_contingency(NO_EVENT, &balanced(), &response(angled(degrees)))
        .unwrap();
    close(none.violations.line_from.value, 0.05);
    close(
        none.penalty,
        0.5 / 4.0 * (price(5.0) + 2.0 * price(p) + 2.0 * price(q)),
    );
    let out = evaluator
        .evaluate_contingency(LINE_1_2, &balanced(), &response(angled(degrees)))
        .unwrap();
    assert_eq!(at(out.violations.line_from), (0.0, Some(0)));
    assert_eq!(out.penalty, 0.0);

    // a line out of service in the base case carries nothing either
    instance.raw.lines[0].status = false;
    let evaluator = Evaluator::new(&instance).unwrap();
    assert_eq!(
        evaluator.evaluate_base(&angled(degrees)).unwrap().penalty,
        0.0
    );
}

#[test]
fn a_transformer_s_rating_is_on_its_power() {
    let mut instance = network("transformer");
    // a ratio of 1.1 at 1 p.u. throughout: with b = −10, the from end takes
    // −b/t² + b/t = 10/1.21 − 10/1.1 and the to end −b + b/t = 10 − 10/1.1, both reactive
    instance.raw.transformers[0].windv1 = 1.1;
    let evaluator = Evaluator::new(&instance).unwrap();
    let (q_from, q_to): (f64, f64) = (10.0 / 1.21 - 10.0 / 1.1, 10.0 - 10.0 / 1.1);
    let base = evaluator.evaluate_base(&balanced()).unwrap();
    let violations = &base.violations;
    close(violations.transformer_from.value, q_from.abs() - 0.5);
    close(violations.transformer_to.value, q_to - 0.5);
    // transformer rows follow the lines'
    assert_eq!(violations.transformer_from.row, Some(2));
    assert_eq!(at(violations.line_from), (0.0, Some(0)));
    close(
        base.penalty,
        0.5 * (price(100.0 * (q_to - 0.5)) + price(100.0 * q_from) + price(100.0 * q_to)),
    );

    // the rating is on the power, not scaled by v: at 1.1 p.u. the flow grows by 1.21
    let mut high = balanced();
    high.vm_pu = vec![1.1; 4];
    close(
        evaluator
            .evaluate_base(&high)
            .unwrap()
            .violations
            .transformer_to
            .value,
        1.21 * q_to - 0.5,
    );

    // RATC1 in a contingency, and nothing with the transformer out
    let response = ContingencySolution::new(balanced(), 0.0);
    let none = evaluator
        .evaluate_contingency(NO_EVENT, &balanced(), &response)
        .unwrap();
    close(none.violations.transformer_to.value, q_to - 0.6);
    let out = evaluator
        .evaluate_contingency(TRANSFORMER_OUT, &balanced(), &response)
        .unwrap();
    assert_eq!(out.penalty, 0.0);

    // a 30° shift at ratio 1: −10·sin 30° = −5 p.u. real at the from end, 10·(1 − cos 30°)
    // reactive at each
    instance.raw.transformers[0].windv1 = 1.0;
    instance.raw.transformers[0].ang1_deg = 30.0;
    let shifted = Evaluator::new(&instance)
        .unwrap()
        .evaluate_base(&balanced())
        .unwrap();
    let s = (25.0 + (10.0 * (1.0 - 30f64.to_radians().cos())).powi(2)).sqrt();
    close(shifted.violations.transformer_from.value, s - 0.5);
    close(shifted.violations.transformer_to.value, s - 0.5);

    // magnetizing susceptance: the from end takes −B_m·v² more, so bus 2 is 1 MVAr out
    instance.raw.transformers[0].ang1_deg = 0.0;
    instance.raw.transformers[0].mag2_pu = 0.01;
    let magnetizing = Evaluator::new(&instance)
        .unwrap()
        .evaluate_base(&balanced())
        .unwrap();
    close(magnetizing.penalty, 0.5 * price(1.0));
    assert_eq!(magnetizing.violations.q_balance.row, Some(1));
}

#[test]
fn generator_and_voltage_bounds_are_hard() {
    let instance = network("bounds");
    let evaluator = Evaluator::new(&instance).unwrap();
    let base = |change: &dyn Fn(&mut OperatingPoint)| {
        let mut point = balanced();
        change(&mut point);
        evaluator.evaluate_base(&point).unwrap()
    };
    let over = base(&|p| p.pg_mw[0] = 210.0);
    assert_eq!(over.violations.pg_max.row, Some(0));
    close(over.violations.pg_max.value, 0.1);
    assert!(over.infeasible);
    let under = base(&|p| p.qg_mvar[2] = -50.0);
    assert_eq!(under.violations.qg_min.row, Some(2));
    close(under.violations.qg_min.value, 0.1);
    // an out-of-service generator's limits are 0
    let out = base(&|p| {
        p.pg_mw[3] = 5.0;
        p.qg_mvar[3] = -1.0;
    });
    assert_eq!(out.violations.pg_max.row, Some(3));
    close(out.violations.pg_max.value, 0.05);
    close(out.violations.qg_min.value, 0.01);

    // the tolerance: 0.9e-4 p.u. over is feasible, 1.1e-4 isn't
    let just = |excess: f64| base(&|p| p.vm_pu[2] = 1.1 + excess).infeasible;
    assert!(!just(0.9 * HARD_TOLERANCE));
    assert!(just(1.1 * HARD_TOLERANCE));

    // voltages: [0.9, 1.1] in the base case, [0.8, 1.2] in a contingency. A uniform voltage
    // moves no flow.
    for (vm, base_violation) in [(1.15, 0.05), (0.85, 0.05)] {
        let mut point = balanced();
        point.vm_pu = vec![vm; 4];
        let evaluation = evaluator.evaluate_base(&point).unwrap();
        let violation = if vm > 1.0 {
            evaluation.violations.vm_max
        } else {
            evaluation.violations.vm_min
        };
        close(violation.value, base_violation);
        assert_eq!(violation.row, Some(0));
        let response = ContingencySolution::new(point.clone(), 0.0);
        let contingency = evaluator
            .evaluate_contingency(NO_EVENT, &point, &response)
            .unwrap();
        assert_eq!(contingency.violations.max_hard(), 0.0);
        assert!(!contingency.infeasible);
    }
}

#[test]
fn contingency_real_power_is_projected_onto_the_participants() {
    let instance = network("projection");
    let evaluator = Evaluator::new(&instance).unwrap();
    let base = [100.0, 100.0, 50.0, 7.0];
    let pg = |c, delta| evaluator.contingency_real_power(c, &base, delta).unwrap();
    // line 1–2 is in area 1: (1, '1') with α = 1 and (2, '1') with α = 3 take Δ, within
    // their limits; (3, '1') keeps its output; (3, '2') is out of service
    assert_eq!(pg(LINE_1_2, 60.0), [160.0, 150.0, 50.0, 0.0]);
    assert_eq!(pg(LINE_1_2, -200.0), [0.0, 50.0, 50.0, 0.0]);
    // the transformer joins areas 1 and 2, so (3, '1') with α = 2 takes part too
    assert_eq!(pg(TRANSFORMER_OUT, 60.0), [160.0, 150.0, 100.0, 0.0]);
    // (3, '1') out, in area 2, where no other generator is in service
    assert_eq!(pg(GEN_3_1_OUT, 60.0), [100.0, 100.0, 0.0, 0.0]);
    // no event, no area, no participant
    assert_eq!(pg(NO_EVENT, 60.0), [100.0, 100.0, 50.0, 0.0]);

    assert!(matches!(
        evaluator.contingency_real_power(4, &base, 0.0),
        Err(PowerflowError::RowOutOfRange { row: 4, len: 4, .. })
    ));
    assert!(matches!(
        evaluator.contingency_real_power(0, &base[..3], 0.0),
        Err(PowerflowError::SolutionMismatch { .. })
    ));

    // the response's own real outputs are ignored
    let mut response = ContingencySolution::new(balanced(), 0.0);
    let expected = evaluator
        .evaluate_contingency(LINE_1_2, &balanced(), &response)
        .unwrap();
    response.point.pg_mw = vec![1e6; 4];
    assert_eq!(
        evaluator
            .evaluate_contingency(LINE_1_2, &balanced(), &response)
            .unwrap(),
        expected
    );
}

#[test]
fn the_pv_pq_conditions_hold_voltage_until_reactive_power_runs_out() {
    let instance = network("pvpq");
    let evaluator = Evaluator::new(&instance).unwrap();
    let contingency = |c: usize, change: &dyn Fn(&mut OperatingPoint)| {
        let mut point = balanced();
        change(&mut point);
        let response = ContingencySolution::new(point, 0.0);
        evaluator
            .evaluate_contingency(c, &balanced(), &response)
            .unwrap()
    };
    // bus 2's voltage falls by 0.02 while (2, '1') is at 20 of its 50 MVAr: min(0.3, 0.02)
    let fell = contingency(NO_EVENT, &|p| p.vm_pu[1] = 0.98);
    assert_eq!(fell.violations.pvpq_under.row, Some(1));
    close(fell.violations.pvpq_under.value, 0.02);
    assert!(fell.infeasible);
    // at its maximum, the fall is allowed
    let at_max = contingency(NO_EVENT, &|p| {
        p.vm_pu[1] = 0.98;
        p.qg_mvar[1] = 50.0;
    });
    assert_eq!(at_max.violations.pvpq_under.value, 0.0);
    assert!(!at_max.infeasible);
    // a rise of 0.03, and at its minimum
    let rose = contingency(NO_EVENT, &|p| p.vm_pu[1] = 1.03);
    close(rose.violations.pvpq_over.value, 0.03);
    let at_min = contingency(NO_EVENT, &|p| {
        p.vm_pu[1] = 1.03;
        p.qg_mvar[1] = -50.0;
    });
    assert_eq!(at_min.violations.pvpq_over.value, 0.0);

    // a generator the contingency takes out has reactive limits of 0
    let out = contingency(GEN_3_1_OUT, &|p| p.qg_mvar[2] = 10.0);
    assert_eq!(out.violations.qg_max.row, Some(2));
    close(out.violations.qg_max.value, 0.1);
    assert!(out.infeasible);
}

#[test]
fn the_objective_weights_the_contingencies_by_their_mean() {
    let instance = network("objective");
    // (2, '1') at 40 MW: 60 MW short in the base case, and below its 50 MW minimum
    let mut solution = balanced_solution();
    solution.base.pg_mw[1] = 40.0;
    let evaluation = evaluate(&instance, &solution).unwrap();
    close(evaluation.cost, 300.0);
    close(evaluation.base.penalty, 0.5 * price(60.0));
    // Each contingency is weighted by (1 − δ)/4. In areas 1's contingencies, (2, '1') takes
    // part, so with Δ = 0 it's projected up to its 50 MW minimum, 50 MW short; in the others
    // it keeps its 40 MW
    let weight = 0.5 / 4.0;
    for (c, short) in [
        (LINE_1_2, 50.0),
        (GEN_3_1_OUT, 60.0),
        (NO_EVENT, 60.0),
        (TRANSFORMER_OUT, 50.0),
    ] {
        let contingency = &evaluation.contingencies[c];
        close(contingency.penalty, weight * price(short));
        assert_eq!(contingency.violations.p_balance.row, Some(1));
        // real power bounds aren't checked in a contingency
        assert!(!contingency.infeasible, "contingency {c}");
    }
    let penalty = 0.5 * price(60.0) + weight * (2.0 * price(50.0) + 2.0 * price(60.0));
    close(evaluation.penalty, penalty);
    close(evaluation.objective, 300.0 + penalty);
    assert!(evaluation.infeasible);
    close(evaluation.max_soft_violation, 0.6);
    close(evaluation.max_hard_violation, 0.1);
}

#[test]
fn a_solution_that_doesn_t_fit_is_refused() {
    let instance = network("mismatch");
    let mut solution = balanced_solution();
    solution.contingencies.pop();
    assert!(matches!(
        evaluate(&instance, &solution),
        Err(PowerflowError::SolutionMismatch { .. })
    ));
    let evaluator = Evaluator::new(&instance).unwrap();
    let short = OperatingPoint::new(3, 4);
    assert!(matches!(
        evaluator.evaluate_base(&short),
        Err(PowerflowError::SolutionMismatch { .. })
    ));
    let response = ContingencySolution::new(balanced(), 0.0);
    assert!(matches!(
        evaluator.evaluate_contingency(4, &balanced(), &response),
        Err(PowerflowError::RowOutOfRange { .. })
    ));
}

#[test]
fn the_c_slack_solution_meets_every_hard_constraint() {
    let mut instance = network("c_slack");
    // asymmetric reactive ranges, so no midpoint is 0 by chance, and emergency limits tighter
    // than the normal ones
    instance.raw.generators[0].qb_mvar = -50.0;
    instance.raw.generators[2].qb_mvar = -20.0;
    instance.raw.buses[2].evhi_pu = 1.05;
    instance.raw.buses[3].evlo_pu = 0.95;
    let solution = ScopfSolution::c_slack(&instance);
    let base = &solution.base;
    // the midpoints of [max(NVLO, EVLO), min(NVHI, EVHI)]: [0.9, 1.1], [0.9, 1.05], [0.95, 1.1],
    // computed as solver.py computes them
    assert_eq!(
        base.vm_pu,
        [1.0, 1.0, 0.5 * (1.05 + 0.9), 0.5 * (1.1 + 0.95)]
    );
    assert_eq!(base.va_deg, [0.0; 4]);
    assert_eq!(base.bs_mvar, [0.0; 4]);
    // the midpoints of each in-service generator's ranges; (3, '2') is out of service
    assert_eq!(base.pg_mw, [100.0, 100.0, 50.0, 0.0]);
    assert_eq!(base.qg_mvar, [25.0, 0.0, 10.0, 0.0]);
    assert_eq!(solution.contingencies.len(), 4);
    for (c, response) in solution.contingencies.iter().enumerate() {
        assert_eq!(response.delta_mw, 0.0);
        let mut expected = base.clone();
        if c == GEN_3_1_OUT {
            // the generator the contingency takes out is at 0
            expected.pg_mw[2] = 0.0;
            expected.qg_mvar[2] = 0.0;
        }
        assert_eq!(response.point, expected, "contingency {c}");
    }

    let evaluation = Evaluator::new(&instance).unwrap().c_slack();
    assert!(!evaluation.infeasible);
    assert_eq!(evaluation.max_hard_violation, 0.0);
    for contingency in &evaluation.contingencies {
        assert_eq!(contingency.violations.max_hard(), 0.0);
    }
}

#[test]
fn c_slack_caps_the_score() {
    let instance = network("score");
    let evaluator = Evaluator::new(&instance).unwrap();
    let c_slack = evaluator.c_slack();
    // At c_slack's solution, 1 p.u. at angle 0 throughout, no branch carries anything. In the
    // base case, (1, '1') injects 100 MW at bus 1 and (3, '1') 50 MW at bus 3 that nothing
    // takes; bus 2's 20 MVAr load is unserved; and bus 4's fixed shunt injects 5 MVAr.
    let base = price(100.0) + price(50.0) + price(20.0) + price(5.0);
    // Each contingency the same, as Δ = 0 moves nothing, except that taking (3, '1') out
    // removes its 50 MW
    let contingencies = 4.0 * base - price(50.0);
    // the cost: $1000 for (1, '1') at 100 MW, $1500 each for (2, '1') at 100 MW and (3, '1')
    // at 50 MW
    let objective = 4000.0 + 0.5 * base + 0.5 / 4.0 * contingencies;
    close(c_slack.cost, 4000.0);
    close(c_slack.objective, objective);

    // a feasible solution scores its objective, capped at c_slack; an infeasible one c_slack
    let balanced = evaluate(&instance, &balanced_solution()).unwrap();
    close(balanced.score(objective), 1500.0);
    assert_eq!(balanced.score(1000.0), 1000.0);
    let mut short = balanced_solution();
    short.base.pg_mw[1] = 40.0;
    let infeasible = evaluate(&instance, &short).unwrap();
    assert!(infeasible.infeasible);
    assert_eq!(infeasible.score(objective), objective);
    assert_eq!(infeasible.score(1.0), 1.0);
}

#[test]
fn the_baseline_carries_an_ac_opf_s_base_case_over() {
    let instance = network("baseline");
    let opf = ac_opf(&instance.case).unwrap();
    assert!(opf.converged());
    let base = OperatingPoint::from_ac_opf(&instance, &opf).unwrap();
    let baseline = ScopfSolution::carry_over(&instance, base.clone());
    for (c, response) in baseline.contingencies.iter().enumerate() {
        assert_eq!(response.delta_mw, 0.0);
        let mut expected = base.clone();
        if c == GEN_3_1_OUT {
            expected.pg_mw[2] = 0.0;
            expected.qg_mvar[2] = 0.0;
        }
        assert_eq!(response.point, expected, "contingency {c}");
    }

    let evaluation = evaluate(&instance, &baseline).unwrap();
    // The OPF meets the base case's limits and balances its buses, to its tolerances: the
    // largest imbalance is the OPF's own feasibility residual (4.7e-6 p.u. here, within MIPS's
    // 5e-6). Its cost tables are the evaluator's, used within their range, though its
    // objective is its cost epigraph's variables, which meet the tables only to its tolerance.
    assert!(!evaluation.base.infeasible);
    let balance = evaluation.base.violations.p_balance.value;
    let residual = opf.residuals.feasibility;
    assert!(
        balance <= residual * (1.0 + 1e-9) && residual <= 5e-6,
        "{balance} {residual}"
    );
    // The helpers sit above their segments by the interior point's slack, so the objective is
    // above the cost by about its complementarity residual (2.3e-4 $/h on 1,000 here)
    let gap = opf.objective - evaluation.cost;
    assert!(
        (-1e-9..=1e-6 * evaluation.cost).contains(&gap),
        "{gap} {}",
        opf.residuals.complementarity
    );
    // Nothing hard moves in a contingency, so every one is feasible. (1, '1') is cheapest, at
    // 10 $/MWh, and (2, '1') has to make 50 MW, so the OPF sends (1, '1')'s 50 MW over line
    // 1–2, which, taken out, strands it at bus 1 and leaves bus 2 short by as much: the line
    // is lossless, so either may hold the largest imbalance.
    assert!(!evaluation.infeasible);
    let stranded = &evaluation.contingencies[LINE_1_2];
    assert!(matches!(stranded.violations.p_balance.row, Some(0 | 1)));
    assert!(stranded.violations.p_balance.value > 0.4);
    // With nothing out, the contingency is the base case with wider limits
    assert!(evaluation.contingencies[NO_EVENT].penalty < 1.0);
}

#[test]
fn the_opf_s_penalty_under_challenge_1_s_soft_limits_is_the_evaluator_s() {
    // 300 MW at bus 2, where (2, '1') makes at most 150 MW, line 1–2 brings at most
    //   50 MVA·v and the transformer 50 MVA: no hard OPF serves it
    let raw = RAW.replace("2,'1',1,1,1,100.0,20.0,", "2,'1',1,1,1,300.0,20.0,");
    let instance = network_from("soft_limits", &raw);
    assert_eq!(instance.case.bus[1].pd_mw, 300.0);
    assert!(!ac_opf(&instance.case).unwrap().converged());
    let mut options = AcOpfOptions::default();
    options.soft_limits = base_case_soft_limits();
    let opf = ac_opf_with_options(&instance.case, &options).unwrap();
    let base = OperatingPoint::from_ac_opf(&instance, &opf).unwrap();
    let evaluation = Evaluator::new(&instance)
        .unwrap()
        .evaluate_base(&base)
        .unwrap();
    // The OPF takes each branch's first block, 2 MVA at 500 $/MVA-h, and the rest as bus 2's
    //   imbalance: 2 MW at 500 $/MW-h, then 39.03 MW at 2500. MIPS fails on it from the
    //   slacks' start at 0 (NumericalFailure, 17 iterations), and the predictor-corrector
    //   converges, in 12. Measured: the penalties agree within 9.3e-6 $/h of $100,570, and
    //   the objective with the evaluator's cost and penalty within as much
    assert!(opf.converged());
    assert!(!evaluation.infeasible);
    assert!(
        (opf.p_imbalance_mw[1] + 41.03).abs() < 0.01,
        "{}",
        opf.p_imbalance_mw[1]
    );
    close(
        evaluation.violations.p_balance.value,
        -opf.p_imbalance_mw[1] / 100.0,
    );
    for (k, end) in [
        (0, evaluation.violations.line_from),
        (2, evaluation.violations.transformer_from),
    ] {
        assert!((opf.overload_mva[k] - 2.0).abs() < 1e-6, "{k}");
        close(end.value, opf.overload_mva[k] / 100.0);
    }
    assert!((opf.penalty - evaluation.penalty).abs() < 1e-9 * evaluation.penalty);
    let scored = evaluate(&instance, &ScopfSolution::carry_over(&instance, base)).unwrap();
    let objective = scored.cost + evaluation.penalty;
    assert!((opf.objective - objective).abs() < 1e-9 * objective);
}
