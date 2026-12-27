//! The SCOPF evaluator's hand-built GO network, worked out by hand in
//! `scopf_evaluation_test.rs` and answered by `scopf_response_test.rs`.
//!
//! On a 100 MVA base:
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
use ybus_powerflow::scopf::OperatingPoint;

pub const RAW: &str = "\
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

pub const ROP: &str = "\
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

pub const INL: &str = "\
1,'1',0.0,1.0,0.0,1.0,0.0
2,'1',0.0,1.0,0.0,3.0,0.0
3,'1',0.0,1.0,0.0,2.0,0.0
3,'2',0.0,1.0,0.0,5.0,0.0
0
Q
";

pub const CON: &str = "\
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
pub const LINE_1_2: usize = 0;
pub const GEN_3_1_OUT: usize = 1;
pub const NO_EVENT: usize = 2;
pub const TRANSFORMER_OUT: usize = 3;

/// The network, written to a folder of its own for `test` in this test binary
pub fn network(test: &str) -> GoInstance {
    network_from(test, RAW)
}

/// The network with `raw` for its `case.raw`
pub fn network_from(test: &str, raw: &str) -> GoInstance {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(env!("CARGO_CRATE_NAME"))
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

/// The hand-built network closed into a ring by a line 1–4 (x = 0.2, rated 100 MVA, 120 in a
/// contingency; branch row 2, the transformer moving to row 3), so no outage islands it, and
/// with generator (3, '2') in service ([10, 100] MW, α = 5), so (3, '1')'s outage has a
/// participant
pub fn ring() -> String {
    let line_3_4 =
        "3,4,'1',0.0,0.2,0.0,100.0,0.0,120.0,0.0,0.0,0.0,0.0,1,1,0.0,1,1.0,0,1.0,0,1.0,0,1.0\n";
    let line_1_4 = line_3_4.replacen("3,4,", "1,4,", 1);
    let gen_3_2_out = "3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,0,";
    let gen_3_2_in = "3,'2',0.0,0.0,30.0,-30.0,1.0,0,100.0,0.0,1.0,0.0,0.0,1.0,1,";
    assert!(RAW.contains(line_3_4) && RAW.contains(gen_3_2_out));
    RAW.replacen(line_3_4, &format!("{line_3_4}{line_1_4}"), 1)
        .replacen(gen_3_2_out, gen_3_2_in, 1)
}

/// The ring's transformer, branch row 3
pub const RING_TRANSFORMER: usize = 3;

/// The ring with its transformer shifting the phase by 10°
pub fn shifted_ring() -> String {
    let winding = "1.0,230.0,0.0,50.0,0.0,60.0,";
    let raw = ring();
    assert!(raw.contains(winding));
    raw.replacen(winding, "1.0,230.0,10.0,50.0,0.0,60.0,", 1)
}

/// The ring with bus 2 in area 2 and its load at 250 MW, so (2, '1') ([50, 150] MW, α = 3)
/// joins (3, '2') in making up (3, '1')'s outage
pub fn two_participants() -> String {
    let bus_2 = "2,'',230.0,2,1,1,1,";
    let load = "2,'1',1,1,1,100.0,";
    let raw = ring();
    assert!(raw.contains(bus_2) && raw.contains(load));
    raw.replacen(bus_2, "2,'',230.0,2,2,1,1,", 1)
        .replacen(load, "2,'1',1,1,1,250.0,", 1)
}

/// The balanced point
pub fn balanced() -> OperatingPoint {
    let mut point = OperatingPoint::new(4, 4);
    point.vm_pu = vec![1.0; 4];
    point.bs_mvar[3] = -5.0;
    point.pg_mw[1] = 100.0;
    point.qg_mvar[1] = 20.0;
    point
}
