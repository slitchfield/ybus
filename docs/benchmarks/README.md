# Benchmarks

Recorded performance of the `ybus_powerflow` crate, so that later phases can measure what they
change. Each record names the code, the machine and the method it used.

| Record | What |
|---|---|
| [`dc-power-flow-2026-10-31.md`](dc-power-flow-2026-10-31.md) | The DC power flow on every MATPOWER 8.1 case, before Phase 2's fixed-pattern matrices and Phase 3's ordered LU: the Phase 1.5 baseline. The survey's raw output is in the `.csv` beside it. |
| [`dc-power-flow-rcm-2026-10-31.md`](dc-power-flow-rcm-2026-10-31.md) | The same survey with B′'s Cholesky factorization ordered by reverse Cuthill–McKee (Phase 3), with the first test of the hypothesis that fill-in drives the backward error. |
| [`dc-power-flow-amd-2026-11-01.md`](dc-power-flow-amd-2026-11-01.md) | The Cholesky cases ordered by approximate minimum degree against RCM (Phase 3): fill, the cost of each stage, and the hypothesis's verdict for Cholesky. |
| [`dc-power-flow-lu-2026-11-01.md`](dc-power-flow-lu-2026-11-01.md) | The LU cases with the Gilbert–Peierls LU (Phase 3), unordered and AMD-ordered, against the old LU, and the hypothesis's verdict for LU. |
| [`ac-power-flow-2026-11-01.md`](ac-power-flow-2026-11-01.md) | The AC power flow on every case by Newton's method and fast-decoupled XB and BX (Phase 4.5), against MATPOWER's `runpf`, with criterion benchmarks on case2383wp. |
| [`dc-power-flow-condition-2026-11-02.md`](dc-power-flow-condition-2026-11-02.md) | The DC survey with B′'s estimated condition number and the backward error after iterative refinement (Phase 5): condition doesn't explain the backward error, and refinement has little left to do. |
| [`dc-contingency-parallel-2026-11-02.md`](dc-contingency-parallel-2026-11-02.md) | The N-1 survey with the outages solved in parallel (Phase 5): the same results, and 11× faster on cases of 1,000 buses or more. |
| [`dc-contingency-2026-11-02.md`](dc-contingency-2026-11-02.md) | Every single-branch outage of every case by rank-1 updates of B′'s kept factorization (Phase 5), against refactoring. |
| [`colamd-2026-11-03.md`](colamd-2026-11-03.md) | COLAMD against AMD on every case's Jacobian and B′: AMD fills less on every case, so it stays the default. |
| [`ac-reactive-limits-reuse-2026-11-03.md`](ac-reactive-limits-reuse-2026-11-03.md) | The reactive-limit survey with a limit loop's later rounds solving against one superset Jacobian: the same results as MATPOWER, one at a time 2.9× faster in all. |
| [`lu-refactor-2026-11-05.md`](lu-refactor-2026-11-05.md) | The LU refactorization kernel (phase O2): latency-bound; fused nested column pairs make it 1.19–1.27× faster on the largest Jacobians, bit for bit, and why level scheduling and other options were set aside. |
| [`parsing-2026-11-05.md`](parsing-2026-11-05.md) | Reading MATPOWER cases (phase O2): byte-level scans and a vectorizable precheck, with the same results for every input; 1.54× faster over all cases, and what's left. |
| [`kkt-analysis-2026-11-07.md`](kkt-analysis-2026-11-07.md) | The KKT matrix's analysis kept while its pattern holds (phase O4, target 1): bit for bit the same results on both solvers, one analysis on all 292 survey solves, and a median 2.15× (DC) and 1.38× (AC) faster on MIPS. The four survey CSVs are beside it. |
| [`ipm-profile-2026-11-07.md`](ipm-profile-2026-11-07.md) | Where the interior-point solvers spend their time (phase O4): samply profiles of MIPS and the predictor-corrector method on the DC and AC OPF, the KKT matrices' size and fill, and the targets chosen from them (the analysis once per solve, then LDLᵀ). |
| [`mehrotra-opf-2026-11-07.md`](mehrotra-opf-2026-11-07.md) | The predictor-corrector solver (phase O3) against MIPS and MATPOWER on every case with costs: it converges wherever MATPOWER does (58 DC, 46 AC) and on 8 cases where MIPS fails, in a median 0.43× (DC) and 0.80× (AC) of MIPS's iterations; the corrector safeguard, and every miss explained. The four survey CSVs are beside it. |
| [`cuda-spike-2026-11-07.md`](cuda-spike-2026-11-07.md) | The CUDA spike (phase O2): triangular solves with many right-hand sides and the DC workloads on the GPU against 28 CPU threads, transfers and host work counted. N-1 screening wins from about 25,000 buses (up to 2.1×); whole-result workloads are host-bound. The solve and workload CSVs are beside it. |
| [`dc-contingency-allocation-2026-11-04.md`](dc-contingency-allocation-2026-11-04.md) | The N-1 survey after phase O2's first CPU target: reachability from a bridge forest instead of a search per outage, sparse solves into reused buffers, and per-thread outage workspaces. The same results bit for bit, 4.5× faster serially and 4.6× in parallel over all cases. |
| [`profile-2026-11-04.md`](profile-2026-11-04.md) | Where the power flows spend their time (phase O2): samply profiles of DC, Newton, fast-decoupled, reactive limits and N-1 outages on four large cases, folded into stages, and the targets chosen from them. |
| [`ffi-boundary-2026-11-10.md`](ffi-boundary-2026-11-10.md) | The C interface's own cost (FFI phase F6): each solve through the exports against the same solve in Rust, on cases of 1,354 to 3,120 buses. Reading a solution's columns takes 0.8–8.7 µs, at most 0.03% of a solve; the whole solves' differences are this laptop's noise. |
| [`opf-2026-11-04.md`](opf-2026-11-04.md) | The DC and AC optimal power flows on every case with costs, solved by MIPS (phase O1), against MATPOWER's MP-Core and legacy implementations: outcomes, iterations, agreement and time against MATPOWER. |
| [`ac-reactive-limits-2026-11-01.md`](ac-reactive-limits-2026-11-01.md) | Newton's method on every case with generator reactive limits enforced, all at once and one at a time, against MATPOWER's legacy `runpf`, including the held generators. |
| [`opf-evaluation-2026-11-16.md`](opf-evaluation-2026-11-16.md) | The AC OPF's evaluation through plans kept for the solve (phase O4, target 2), bit for bit the same on both solvers: the predictor-corrector method 1.38–1.48× faster on the large profiled cases, the evaluation itself 2.6–2.8×, and the zero-flow ties that made a fallback run on every iteration. |
| [`kkt-assembly-2026-11-17.md`](kkt-assembly-2026-11-17.md) | The solvers' Newton system and KKT assembly kept planned, and buffer-taking `Problem` methods (phase O4, target 3), bit for bit on both solvers and models: the KKT assembly 10–20× smaller, the predictor-corrector method 1.20–1.34× faster on AC, MIPS 1.03–1.16×. |
| [`ldlt-kernel-2026-11-17.md`](ldlt-kernel-2026-11-17.md) | The LDLᵀ's dense kernel updating only its lower triangle (phase O4, target 4), bit for bit: the kernel stage 1.23–2.00× faster, the AC predictor-corrector solves 1.11–1.26×; and a blocked update, also bit for bit, tried and dropped as slower at these front sizes. |
| [`kkt-ordering-2026-11-17.md`](kkt-ordering-2026-11-17.md) | The matched KKT ordering for the pivoted LDLᵀ (phase O4, target 4), and the ordering study that closes O4: delays 7.4× (DC) and 22× (AC) fewer, fill 19–21% less; the DC predictor-corrector default switched by the rule written before the survey (1.14–1.30× faster), AC kept on AMD for one differing outcome. |
| [`opf-models-2026-11-18.md`](opf-models-2026-11-18.md) | Kept OPF models (`AcOpfModel`, `DcOpfModel`), the warm starts' first stage: bit for bit what the one-shot functions give, and on their own within 4% of them on a load sweep, since a solve's work dwarfs its setup. |
| [`opf-warm-start-2026-11-18.md`](opf-warm-start-2026-11-18.md) | Warm-started OPF sequences (`solve_from`, `OpfStart`): three warm-start defects found and fixed, then no `warm_shift` qualifying under the rule written before the survey, so the default stays provisional. MIPS at 1e-6 saves a median ×2.11 (DC) and ×3.40 (AC) with no regressions; the predictor-corrector method needs a relative shift. The survey's CSV is beside it, gzipped. |
| [`opf-outage-warm-start-2026-11-19.md`](opf-outage-warm-start-2026-11-19.md) | Warm starts across single branch and generator outages (`map_start`, `OpfStart::Mapped`), each from the base solution: MIPS at 1e-6 ×2.05–2.24 (DC) and ×2.99–3.38 (AC) with 49 rescues, the predictor-corrector method failing where it did on one network, and a model per outage about 2% of a cold solve. The survey's CSV is beside it, gzipped. |
| [`o5-profile-2026-11-19.md`](o5-profile-2026-11-19.md) | Phase O5's profile and targets: re-timed baselines, profiles (all 1.0 threads busy), each solve's KKT front tree and the machine's thread-scaling ceiling (about ×10 on 14 threads). Bounds: batched solves ×10 for both solvers; within one solve ×1.5–3.0 on the predictor-corrector method (×1.12 at most for MIPS); SIMD in the dense kernel ×1.14–1.23. The front trees' CSV is beside it. |
| [`o5-batched-solves-2026-11-20.md`](o5-batched-solves-2026-11-20.md) | Batched OPF solves in parallel (O5 target 1: outages and same-network cases, `par_` forms behind `rayon`): bit for bit at every thread count; MIPS ×7.7–9.4 median at 28 threads, the predictor-corrector method ×4–5.6 at 14, warm outage batches held to ×2–4 by their slowest outage. The survey's CSV is beside it. |
| [`o5-parallel-ldlt-2026-11-20.md`](o5-parallel-ldlt-2026-11-20.md) | The multifrontal LDLᵀ factored in parallel over independent subtrees (O5 target 2, PR 2a), bit for bit at every thread count: the predictor-corrector method's AC solves a median ×1.22 at 4–8 threads, DC about ×1.0; the cutoffs' calibration, and why the column split stays off. The survey's and the calibration's CSVs are beside it. |
| [`o5-parallel-evaluation-2026-11-21.md`](o5-parallel-evaluation-2026-11-21.md) | The AC OPF's evaluation run as concurrent independent parts (O5 target 2, PR 2b), bit for bit: with PR 2a, the predictor-corrector method's AC solves a median ×1.50 at 8 threads (up to ×1.67), from PR 2a's ×1.15 alone the same day; MIPS ×1.03; batches unchanged. Closes target 2. The survey's and the cutoff calibration's CSVs are beside it. |
| [`o5-allocation-2026-11-21.md`](o5-allocation-2026-11-21.md) | Fewer allocations in the LDLᵀ (O5 target 3, PR 3a: `SymbolicLdlt::refactor`, the KKT solver recycling its factors), bit for bit but no measurable speedup; and the `x86-64-v3` build, bit for bit but slower (AC ×0.80–0.91), its dense kernel 1.83× as long on short columns. The survey's CSV is beside it. |
| [`o5-parallel-solves-2026-11-21.md`](o5-parallel-solves-2026-11-21.md) | The multifrontal LDLᵀ's solves in parallel (O5 target 3, PR 3b), bit for bit: case_ACTIVSg25k's AC ×1.11–1.12 over `main` (×1.74 at 8 threads), the smaller cases unchanged, their sweeps below the cutoff. The survey's and the cutoff calibration's CSVs are beside it. |
| [`o5-fused-spike-2026-11-22.md`](o5-fused-spike-2026-11-22.md) | Fused multiply-add in the LDLᵀ, measured before building it (O5 target 3, PR 3c): every fused build slower (`+fma`: kernel ×1.24 as long, AC solves ×0.94–0.96), so no go and no option built. The CSV is beside it. |
| [`o5-cudss-spike-2026-11-22.md`](o5-cudss-spike-2026-11-22.md) | cuDSS for the KKT factorization (O5 target 4): the first gate passes (the factorization is the largest stage at one thread), but on 9 real KKT matrices cuDSS's inertia was wrong and its solves unusable (residuals 7e2–1e11), though ×2.1–5.7 faster nominally. Why: the zero constraint block's pivots, which cuDSS's supernode-local pivoting perturbs to ±1e-13, a fifth to a third of all pivots. Our orderings given to cuDSS cut the perturbations by up to 99% (AMD) but fix 1 matrix of 9, and make cuDSS slower than the CPU (×0.21–0.59). Its CSV and the orderings' are beside it. No go; the bindings stay as `ybus_cuda::GpuLdlt`, and O5 closes. The CSV is beside it. |
| [`opf-warm-shift-2026-12-23.md`](opf-warm-shift-2026-12-23.md) | MIPS's warm shift, 1e-4 against 1e-6, rerun on the outage survey's cases (case9241pegase's AC incomplete) and the GO contingencies: 1e-6 becomes the default, solving all 23 GO Network 03 and 07 warm starts that fail at 1e-4, at ×2.18 (DC) and ×3.63 (AC), against 5 regressions on case2383wp and case3120sp. A fall-back for failed warm starts is a required follow-up. The survey's CSV is beside it, gzipped. |
| [`go-c1-reader-2026-12-24.md`](go-c1-reader-2026-12-24.md) | Goal 4's survey of all 240 GO Challenge 1 scenarios, rerun after identical generators were tied (#127) and MIPS's warm shift changed (#128): the bar met, every DC OPF converging (13 failed in the first run). The AC OPF converges on 198 base cases and 200 outages, and every failure is diagnosed: Network 05's reactive and voltage limits, and Offline Network 10's switched shunts, all at 0 in its files. Network 01's warm starts take more iterations than cold ones. Both runs' CSVs are beside it. |
| [`scopf-s1-shunts-2026-12-24.md`](scopf-s1-shunts-2026-12-24.md) | Goal 3's phase S1 survey of the 240 GO Challenge 1 scenarios, with switched shunts as AC OPF variables: the bar met on the second run, with the solver fall-back. The first run's 5 regressions, MIPS failing on degenerate shunts, converge by the fall-back. AC base failures fall from 42 to 6, all Network 05's limits, and 195 of 198 objectives fall. Both runs' CSVs are beside it. |

## Measuring

- **Profiling:** `--profile profiling` builds the release profile with debug line tables
  (`Cargo.toml`), so a sampling profiler names functions and lines in the same optimized code
  the surveys time, for example `cargo build --profile profiling -p ybus_powerflow --example
  ac_survey`, then a profiler on `target/profiling/examples/ac_survey`.
  `scripts/profile-pf.sh [<output.md>]` profiles the power flows with samply through the
  `profile_pf` example, which repeats each workload's whole pipeline so every stage weighs as in
  one run, and `scripts/profile_summary.py` folds the samples into stages. Its `parse` workload
  reads a case alone, for timing the reader.

- **One case, repeatably:** `cargo bench -p ybus_powerflow --bench dc_power_flow` runs the criterion
  benchmarks in `ybus_powerflow/benches/dc_power_flow.rs`, which time parsing, the model and the
  solve on case2383wp. Criterion compares each run with the previous one on the same machine.
- **Reassembly:** `cargo bench -p ybus_powerflow --bench assembly` times refilling case2383wp's
  B stamps, and a Jacobian-shaped pattern of 2×2 blocks built from them, through an assembly
  map against building them afresh with `from_triplets` (`ybus_powerflow/benches/assembly.rs`).
- **The AC power flow:** `cargo bench -p ybus_powerflow --bench ac_power_flow` times the AC model,
  the three solution methods and one Newton Jacobian on case2383wp, and
  `scripts/benchmark-ac.sh [<output.csv>]` surveys every case with the `ac_survey` example, the
  method chosen by `YBUS_BENCH_METHOD` (`nr`, `fdxb` or `fdbx`) and reactive limits by
  `YBUS_BENCH_QLIM` (0, 1 or 2, as `pf.enforce_q_lims`).
- **Outages:** `scripts/benchmark-n1.sh [<output.csv>]` takes out each in-service branch of
  each case alone with the `n1_survey` example, by rank-k updates of B′'s kept factorization,
  and compares a sample with refactoring (every outage up to 3,000 buses, about 300 above).
  `YBUS_BENCH_PARALLEL=1` solves them in parallel (`rayon`).
- **The optimal power flow:** `scripts/benchmark-opf.sh [<output.csv>]` runs the `opf_survey`
  example on each case with costs, the model chosen by `YBUS_BENCH_MODEL` (`dc` or `ac`), and
  compares it with MATPOWER's MP-Core and legacy results, generating any that are missing.
- **Warm-started OPF sequences:** `scripts/benchmark-opf-sequence.sh [<output.csv>]` runs the
  `opf_sequence` example over cases, models, solvers, sequences (a load sweep, a seeded
  random walk, and seeded samples of single branch and generator outages) and warm shifts, from the `YBUS_SEQUENCE_*` variables. Each step is solved cold,
  primal-only and warm, and the last two get the warm-start rule's verdict against the cold step.
- **Batched OPF solves:** `scripts/benchmark-opf-batch.sh [<output.csv>]` runs the `opf_batch`
  example (feature `rayon`). It times outage and same-network batches cold and warm, serially
  and with their `par_` forms at several thread counts, from the `YBUS_BATCH_*` variables, and
  checks every parallel result against the serial one bit for bit.
- **GO Challenge 1 instances:** `scripts/benchmark-go.sh [<output.csv>]` first runs the GO
  base case and file data tests with `YBUS_REQUIRE_CASES=1`. Then it runs the `go_survey`
  example on every fetched scenario, each in its own process under a time and memory limit:
  reading it into a `GoInstance`, its DC and AC OPFs and one contingency, and diagnosing each
  AC failure. `YBUS_BENCH_SCENARIOS` picks scenarios for a trial run.
- **Orderings:** `scripts/benchmark-ordering.sh [<output.csv>]` factors each case's Jacobian and
  B′ under AMD and COLAMD with the `ordering_survey` example.
- **Every case, once:** `scripts/benchmark-dc.sh [<output.csv>]` runs the `dc_survey` example
  on each MATPOWER case in its own process, under a time and memory limit, and compares the
  results with MATPOWER's own. `YBUS_BENCH_ORDERING` chooses the Cholesky ordering. Its header comment lists what it needs and its settings.
- **The GPU (feature `cuda`):** `scripts/benchmark-cuda-dc.sh [<output.csv>]` runs the
  `cuda_dc_survey` example's DC workloads on each case, each in its own process under a time
  limit and a cgroup memory limit through `systemd-run` (`ulimit -v` can't limit CUDA).
  `cuda_survey <case.m>` times B′ and Jacobian solves for many right-hand sides by block width.
  Both need the `cuda` and `rayon` features and a CUDA device.

Timings depend on the machine, so compare runs made on the same one, and record the machine
with any new record.

## What a record may hold

Case names and sizes, the time and memory this crate's code takes on them, the backward error
of its results, and how far they are from MATPOWER's. Never case data or power flow results: MATPOWER's license doesn't
cover its case files, and only results from public-source cases are committed
(`docs/PowerFlowChecklist.md`, Phase 1.5).
