# ybus_powerflow

Power flow for electrical grids, validated against
[MATPOWER](https://matpower.org)'s own results:

- **Cases:** a model of a power system (buses, generators, branches and generator costs), read
  from MATPOWER case files (`Case::from_path`, `Case::parse`).
- **DC power flow** (`dc::dc_power_flow`), as MATPOWER's `rundcpf` computes it, with studies
  that reuse one factorization: many injections at once, single-branch outages, and PTDF and
  LODF sensitivities (`dc::DcStudy`, `dc::DcSensitivity`).
- **AC power flow** (`ac::ac_power_flow`), as MATPOWER's `runpf` computes it: by Newton's
  method or the fast-decoupled XB and BX methods, optionally enforcing generators' reactive
  limits.
- **DC and AC optimal power flow** (`opf::dc::dc_opf`, `opf::ac::ac_opf`), as MATPOWER's
  `rundcopf` and `runopf` compute them with MIPS, or by a predictor-corrector method. A solve
  MIPS doesn't finish falls back to the predictor-corrector method by default (`fallback`). The
  solvers are [`ybus_ipm`](https://crates.io/crates/ybus_ipm)'s.
- **Many OPF solves on one network:** kept models warm-started from an earlier solution
  (`opf::ac::AcOpfModel`, `opf::dc::DcOpfModel`), and batches of a case's outages
  (`opf::batch`).
- **GO Challenge 1 instances,** ARPA-E's security-constrained AC OPF data, read into a case
  and its contingencies (`case::go::GoInstance`; see below).
- **Their security-constrained OPF,** AC (`scopf::ac::ac_scopf`) and DC
  (`scopf::dc::dc_scopf`), scored by a port of the competition's evaluator
  (`scopf::evaluation`). It's a first version, not yet compared with the competition's
  entrants.
- **Islands and bridges** of a network (`islands::find_islands`, `islands::find_bridges`).

The linear algebra is [`ybus_sparse`](https://crates.io/crates/ybus_sparse)'s.

## Status

At 0.x. Each solver is tested against results computed by MATPOWER, on its own case files,
but the API is young: expect breaking changes in the 0.x releases, each one a minor version
bump.

## Quick start

```sh
cargo add ybus_powerflow
```

A three-bus case, written as a MATPOWER case file would be, solved by the DC and the AC power
flow:

```rust
use ybus_powerflow::ac::ac_power_flow;
use ybus_powerflow::dc::dc_power_flow;
use ybus_powerflow::{Case, PowerflowError};

const CASE: &str = "
function mpc = three_bus
mpc.version = '2';
mpc.baseMVA = 100;
%% bus_i type Pd Qd Gs Bs area Vm Va baseKV zone Vmax Vmin
mpc.bus = [
    1 3   0  0 0 0 1 1 0 135 1 1.1 0.9;
    2 2  50 10 0 0 1 1 0 135 1 1.1 0.9;
    3 1 100 30 0 0 1 1 0 135 1 1.1 0.9;
];
%% bus Pg Qg Qmax Qmin Vg mBase status Pmax Pmin, and eleven unused columns
mpc.gen = [
    1  0 0 100 -100 1    100 1 300 0 0 0 0 0 0 0 0 0 0 0 0;
    2 80 0  50  -50 1.01 100 1 200 0 0 0 0 0 0 0 0 0 0 0 0;
];
%% fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax
mpc.branch = [
    1 2 0.02 0.06 0.03 0 0 0 0 0 1 -360 360;
    2 3 0.03 0.09 0.02 0 0 0 0 0 1 -360 360;
    1 3 0.01 0.05 0.02 0 0 0 0 0 1 -360 360;
];
";

fn main() -> Result<(), PowerflowError> {
    let case = Case::parse(CASE)?; // or Case::from_path("case9.m")

    // DC: lossless, so the reference generator makes up the 150 MW of load less bus 2's 80
    let dc = dc_power_flow(&case)?;
    assert!((dc.pg_mw[0] - 70.0).abs() < 1e-9);

    // AC: the reference generator also supplies the losses
    let ac = ac_power_flow(&case)?;
    assert!(ac.pg_mw[0] > dc.pg_mw[0]);
    println!(
        "{} Newton iterations, |V| at bus 3: {:.4} p.u.",
        ac.iterations, ac.vm_pu[2]
    );
    Ok(())
}
```

## Reading GO Challenge 1 instances

`case::go` reads the input files of ARPA-E's Grid Optimization (GO) Competition Challenge 1,
the security-constrained AC OPF challenge: `case.raw` (the network, PSS/E-style), `case.rop`
(generator costs), `case.inl` (participation factors) and `case.con` (contingencies), as its
formulation's Appendix A specifies. A `GoInstance` holds a whole instance: the network as
read, the `Case` with each generator's cost, the participation factors, and the
contingencies, each mapped onto an outage for the OPF batches.

```rust,no_run
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::opf::ac::AcOpfOptions;
use ybus_powerflow::opf::batch::{ac_opf_outages, BatchStart};
use ybus_powerflow::opf::dc::dc_opf;
use ybus_powerflow::PowerflowError;

fn main() -> Result<(), PowerflowError> {
    // A scenario folder of the GO datasets, its files found through its network folder's
    // inputfiles.ini; or GoInstance::from_paths with the four files' paths
    let instance = GoInstance::from_scenario_dir("Network_01O-10/scenario_1")?;

    // The base case, with its costs
    let dc = dc_opf(&instance.case)?;
    println!("DC OPF: {:?}, {:.2} $/h", dc.status, dc.objective);

    // The first ten contingencies, on the case with the contingency limits, each warm-started
    // from the base solution
    let contingencies = instance.contingency_case();
    let batch = ac_opf_outages(
        &contingencies,
        &instance.outages[..10],
        &AcOpfOptions::default(),
        BatchStart::Warm,
    )?;
    for (contingency, outage) in instance.contingencies.contingencies.iter().zip(&batch.outages) {
        match outage {
            Ok(solution) => println!("{}: {:?}", contingency.label, solution.status),
            Err(error) => println!("{}: {error}", contingency.label),
        }
    }
    Ok(())
}
```

- **Strict:** a field the format doesn't allow, a record that doesn't fit the others, and a
  file without its terminator are errors naming the file and the line.
- **Switched shunts** are kept apart (`Case::switched_shunt`), each with its range. The AC
  OPF chooses each one's susceptance within it, as Challenge 1 does (`SwitchedShunts`, which
  can hold each at its initial susceptance instead), while the power flows hold it there.
- **What the `Case` can't hold:** its limits are the base case's;
  `GoInstance::contingency_case` gives the emergency ratings and voltage limits. These OPFs
  alone don't model Challenge 1's penalties or its participation-factor response: `scopf`,
  below, does.
- **Validated** on all 240 scenarios of the two original datasets' bundles: each reads, its
  bus power balance agrees with the formulation's equations within 1e-11 p.u., and its DC OPF
  converges ([the survey](https://github.com/slitchfield/ybus/blob/main/docs/benchmarks/go-c1-reader-2026-12-24.md)).
  The data is on [OEDI](https://doi.org/10.25984/2437761), under CC BY 4.0.

## Solving a GO Challenge 1 instance

`scopf::ac::ac_scopf` solves an instance's security-constrained AC OPF: it solves the base
case, answers every contingency by a power flow, scores the whole as the competition's evaluator
did, tightens the base case by what the contingencies broke, and solves again, keeping the best.

```rust,no_run
use std::path::Path;
use ybus_powerflow::case::go::GoInstance;
use ybus_powerflow::scopf::ac::{ac_scopf, AcScopfOptions};
use ybus_powerflow::scopf::evaluation::Evaluator;
use ybus_powerflow::PowerflowError;

fn main() -> Result<(), PowerflowError> {
    let instance = GoInstance::from_scenario_dir("Network_01O-10/scenario_1")?;
    let evaluator = Evaluator::new(&instance)?;

    // Or par_ac_scopf, with the rayon feature: the contingencies in parallel
    let answer = ac_scopf(&evaluator, &AcScopfOptions::default())?;
    let score = &answer.evaluation;
    println!("{:.2} $/h, of it {:.2} generation cost", score.objective, score.cost);

    // The competition's solution1.txt and solution2.txt
    let (base, contingencies) = (Path::new("solution1.txt"), Path::new("solution2.txt"));
    answer.solution.write_files(&instance, base, contingencies)
}
```

- **Surveyed** on the same 240 scenarios: every solution is feasible by the evaluator, all but 3
  within 25% of their own generation cost, in at most 394 s on a 28-thread desktop
  ([the survey](https://github.com/slitchfield/ybus/blob/main/docs/benchmarks/scopf-s6-ac-2026-12-29.md)).
- **A first version:** its settings were chosen on those scenarios, and it hasn't been compared
  with the competition's entrants.

## Features

| Feature | Adds |
|---|---|
| `rayon` | Parallel batches of outages and of PTDF and LODF columns (`DcStudy::par_solve_outages`, `DcSensitivity::par_ptdf_columns` and `par_lodf_columns`); parallel batches of OPF solves (`opf::batch::par_ac_opf_outages` and `par_dc_opf_outages`, and `par_solve_many` on the OPF models); the AC OPF's evaluation in parallel on large networks; and `ybus_ipm`'s and `ybus_sparse`'s `rayon` features. Every parallel result is bit for bit the serial one |
| `cuda` | **Experimental.** The DC studies on a GPU, through [`ybus_cuda`](https://crates.io/crates/ybus_cuda): batched solves, single-branch outages and PTDF columns (`DcStudy::gpu`, `DcSensitivity::gpu`). It builds without the CUDA toolkit; running it needs a CUDA 13 driver and cuSPARSE. |

## Development

- **MSRV:** Rust 1.88, set for the whole workspace in the root `Cargo.toml`.
- **Tests:** in the repository's `ybus_powerflow/tests/`. They compare every power flow and
  optimal power flow with results computed by MATPOWER, on its own case files, which
  `scripts/fetch-matpower.sh` downloads. Neither the tests nor those results are in the
  published package.
- **API documentation:** `cargo doc -p ybus_powerflow --open --all-features`.

See the [workspace README](https://github.com/slitchfield/ybus#readme) for `./check.sh`, CI,
the benchmarks and the rest of the docs.

## License

Licensed under either of the Apache License, Version 2.0
([`LICENSE-APACHE`](https://github.com/slitchfield/ybus/blob/main/LICENSE-APACHE)) or the MIT
license ([`LICENSE-MIT`](https://github.com/slitchfield/ybus/blob/main/LICENSE-MIT)), at your
option. See
[`AI-DISCLAIMER.md`](https://github.com/slitchfield/ybus/blob/main/AI-DISCLAIMER.md) for how
this licensing relates to the use of AI in developing the crate.

The power flows reimplement MATPOWER's behaviour in Rust, written from its documentation and
with reference to its BSD-licensed source, rather than translating it. The workspace README's
[references](https://github.com/slitchfield/ybus#references) name the MATPOWER functions each
part follows, and the terms of MATPOWER's case files, which the repository doesn't include.
