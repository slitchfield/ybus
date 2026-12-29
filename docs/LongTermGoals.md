# Long-term goals

Goals beyond the current roadmaps ([`PowerFlowChecklist.md`](PowerFlowChecklist.md), complete,
and [`OptimizationChecklist.md`](OptimizationChecklist.md), whose phases O1 to O5 are complete),
recorded 2026-11-04 with coarse plans, goal 5 on 2026-11-18, goal 6 on 2026-11-22, and goal 7 on 2026-12-24. Each becomes a checklist of its own, planned with the maintainer,
when its turn comes.

## 1. Stable foreign function interfaces: C, Python and Julia

Make `ybus_powerflow` (and the solvers beneath it) usable from other languages through stable
interfaces built with Rust's established FFI tooling. Planned with the maintainer on 2026-11-10
as a checklist of its own: [`FfiChecklist.md`](FfiChecklist.md).

- **C first,** since it's the common ground: a C ABI crate (for example `powerflow-ffi`) exposing
  opaque handles for a case, a model and a solution, functions that return status codes rather
  than panicking across the boundary, and caller-freed buffers. Headers generated with
  `cbindgen`; versioned symbols and an ABI policy written down before the first release.
- **Python** through PyO3, built and packaged with maturin: cases from files or arrays, the power
  flows and OPFs, results as NumPy arrays.
- **Julia** through the C ABI (`ccall`), wrapped in a small package, so it shares the C layer's
  stability rather than adding a second binding.
- **Open questions:** which API is stable enough to freeze (the case model and solution types
  first, the solver options later); error and panic handling at the boundary; thread safety of
  the handles; and how the bindings are tested in CI (each language's own test runner against
  the committed reference cases).

## 2. Benchmarks against published power flow libraries

Compare `ybus_powerflow` with established libraries in the languages goal 1 reaches, on the same
MATPOWER cases, by agreement and time, as the existing surveys compare it with MATPOWER.

- **Candidates to survey first** (to confirm when planned): pandapower and lightsim2grid
  (Python), PyPSA (Python), GridCal (Python), PowerModels.jl (Julia), and MATPOWER itself, already
  the reference.
- **Method:** the same cases and options where the libraries allow (Newton's method, tolerances,
  reactive limits, OPF formulation), one process per case under time and memory limits, as in
  `scripts/benchmark-*.sh`; agreement against MATPOWER's references; setup and solve timed
  separately, called both natively and through goal 1's bindings, so the FFI's own cost is
  visible.
- **Depends on** goal 1 for the in-language comparisons; native-to-native timings can start
  earlier. Licenses and citations of each library recorded, as for MATPOWER.

## 3. Security-constrained optimal power flow

Extend the OPF with contingency constraints: dispatch that stays within limits after each
credible outage.

- **Builds on** phase O1's OPF, the DC outage machinery (rank-k updates of B′'s factorization,
  PTDF and LODF, bridges), and the interior-point solvers of phases O3 and O4.
- **Coarse plan:**
  - **DC preventive SCOPF** first: post-contingency flow limits through LODF, as linear
    constraints on the base-case dispatch, with contingencies screened so that only binding
    ones enter.
  - **AC SCOPF** next, preventive then corrective (post-contingency recourse such as generator
    participation and voltage control), with contingency screening and decomposition so the
    problem doesn't grow with every outage at once.
  - Validated against published formulations and results; goal 4's data gives realistic
    instances.
- **Open questions:** the formulation to follow first (MATPOWER has no SCOPF; the GO
  Competition's Challenge 1 formulation is a natural reference), and how the KKT systems scale,
  which phase O4's work on the KKT solve feeds.

**Started (2026-12-24)** in [`ScopfChecklist.md`](ScopfChecklist.md), toward Challenge 1's
formulation, with its first phase planned: continuous switched shunts. The later phases are
coarse (an evaluator, soft limits and current ratings, the contingency response, a DC SCOPF and
screening, the AC SCOPF and a survey), with their decision points listed. Phase S0's are
decided: Challenge 1's formulation, a `scopf` module of `ybus_powerflow`, the DC phase kept, and
the Original Datasets as the reference, scored by a port of the competition's evaluator. Phase
S1's are too: continuous shunts by default with a `Fixed` opt-out, BINIT kept only in the
switched shunts, and `Case` and the OPF solutions marked `#[non_exhaustive]` in the 0.6.0 break.
S1's first survey (2026-12-24) found MIPS failing where the shunts left it degenerate, so the
OPFs gained a fall-back to the predictor-corrector method, on by default. With it, S1's survey
met its bar ([`scopf-s1-shunts-2026-12-24.md`](benchmarks/scopf-s1-shunts-2026-12-24.md)): the
AC base case fails on 6 of the 240 scenarios, all Network 05's, against 42 before, and phase S1
is complete.
Phase S2's decisions are made too. The evaluator follows the competition's `evaluation.py`,
which is cross-checked locally and never committed; only its reference numbers are committed.
S2 evaluates `c_slack`'s solution and a baseline that carries the base case over to each
contingency.
Phase S2 is complete (2026-12-25). The port agrees with `evaluation.py` on all 240 scenarios,
and its survey met its bar
([`scopf-s2-evaluation-2026-12-25.md`](benchmarks/scopf-s2-evaluation-2026-12-25.md)). Every
baseline is feasible, and scores at most 1.4e-2 of `c_slack`. Its base case penalties come
from Challenge 1's current ratings (S3), and from the AC OPF's balance residuals, which MIPS's
scaled feasibility test lets through (S4 and goal 7).
Phase S3 is complete (2026-12-25): the AC OPF limits lines by current, and prices soft balance
and flow limits in Challenge 1's blocks, exactly. Its survey met its bar
([`scopf-s3-soft-limits-2026-12-25.md`](benchmarks/scopf-s3-soft-limits-2026-12-25.md)): the
current-rating penalties are gone, but with soft limits MIPS converges on no scenario and the
fall-back fails on 35 of Network 05's 40, which goal 7 takes up.
Phase S4's decisions are made too (2026-12-25). Each contingency's response is an AC power
flow from the base case, as LANL's PowerModelsSecurityConstrained.jl solves Challenge 1's: a
slack distributed by the participation factors and projected onto the generators' limits, and
voltage control switched both ways at reactive limits. Where it fails or breaks a hard bound,
the response is the carried-over base case.
Phase S4 is complete (2026-12-25): `scopf::response` answers each contingency so. Its survey
met its bar ([`scopf-s4-responses-2026-12-25.md`](benchmarks/scopf-s4-responses-2026-12-25.md)):
the power flow answers 83% of the 245,702 contingencies, every solution stays feasible, and
the summed objective falls to 27% of the carried-over baseline's. Most of the rest fall back
for voltages past their emergency bounds, which only an OPF's response (S6, goal 7) could
avoid.
Phase S5's decisions are made too (2026-12-26). A DC SCOPF of the base case dispatch, its
contingencies entering by screening: each round, each violated contingency's worst branch,
the largest overloads first, enters as a cut priced in Table 50's blocks, generator outages
by a linear participation response. It's judged as a DC problem; scoring waits for S6.
Phase S5 is complete (2026-12-26): `scopf::dc` checks every contingency and solves the DC SCOPF
by screening. Its survey met its bar
([`scopf-s5-dc-2026-12-26.md`](benchmarks/scopf-s5-dc-2026-12-26.md)): all 240 scenarios end
secure, in 3 to 11 rounds, every overload left one the OPF chose to pay for.
Phase S6's decisions are made too (2026-12-28). The AC SCOPF is a loop around one AC base case:
solve it, answer every contingency by S4's responses, tighten the voltages and add the
flow cuts that the responses show are needed, and solve again, keeping the best-scoring round.
The cuts are soft, priced as the evaluator charges an overload, and in the generators' outputs.
Contingencies inside the OPF wait for goal 7, since they need soft limits. The loop is built
(`scopf::ac`): on each network's first and fifth Offline scenarios it takes S4's objective from
between 3.6e4 and 6.1e7 $/h to within 12% of the generation cost, but for Network 10's fifth, 2.7
times its cost. Trials set when it stops, after 5 rounds without an improvement and 14 at most,
and changed no other setting. S6's survey met its bar on its second run
([`scopf-s6-ac-2026-12-28.md`](benchmarks/scopf-s6-ac-2026-12-28.md)): all 240 scenarios are
feasible and better than S4's, in under 10 minutes each. Responses that hold a voltage bound, and a
second try at a failed round 0, followed. The survey again with both
([`scopf-s6-ac-2026-12-29.md`](benchmarks/scopf-s6-ac-2026-12-29.md)) leaves 3 scenarios over 25%
above their generation cost, all Network 03's, where 12 were, and takes at most 394 s. It covers
phase S7 too.

## 4. Parsing ARPA-E's SC-ACOPF case and contingency files

Read the input files of ARPA-E's Grid Optimization (GO) Competition Challenge 1, the SC-ACOPF
challenge, into the case model, so its public datasets can drive goal 3.

- **The format:** four ASCII files per problem instance
  ([GO Competition, Challenge 1 input files and format](https://gocompetition.energy.gov/challenges/challenge-1/input-data-format)):
  `case.raw` (the network, in a PSS/E-style raw format: buses, loads, fixed and switched shunts,
  generators, lines, transformers and areas), `case.rop` (generator cost curves), `case.inl`
  (generator participation factors) and `case.con` (contingencies). Only some fields of each are
  used; Appendix A of the Challenge 1 problem formulation specifies which.
- **Coarse plan:**
  - the `.raw` reader first, mapped onto the existing case model (with transformer and switched
    shunt fields the model may need to grow), checked by power flows on the datasets' base cases
  - then `.rop` into generator costs, `.con` into a contingency list (a new type), and `.inl`
    into participation factors
  - errors in the style of the MATPOWER reader, naming file and line
- **Out of scope at first:** the later challenges' formats (Challenge 3 uses a single JSON file,
  with multi-period and unit-commitment data), and the full PSS/E format beyond what Challenge 1
  uses.
- **Data licensing:** the datasets are on OEDI (<https://doi.org/10.25984/2437761>) under
  CC BY 4.0, so results derived from them may be committed with attribution. The data itself is
  fetched, as MATPOWER's cases are.
- **Planned (2026-11-24)** in [`GoParserChecklist.md`](GoParserChecklist.md). Its decisions:
  `Branch` gains the transformers' magnetizing admittance (a breaking change), and the reader
  is a module of `ybus_powerflow`, `case::go`.

**Done (2026-12-24),** in phases G1 to G5. `GoInstance` reads a whole instance from its four
files or a scenario folder, with each generator's cost, the participation factors, and the
contingencies mapped onto OPF outages. [The survey](benchmarks/go-c1-reader-2026-12-24.md)
of all 240 scenarios of the two original datasets met its bar: each reads, matches the data's
counts and the formulation's balance equations, and solves the DC OPF. Every AC OPF failure
was diagnosed as the data's limits, or as the `Case`'s fixed switched shunts.
- **Found on the way:**
  - **The OPF ties identical generators** by default (#127). MIPS failed on them, as
    MATPOWER's does.
  - **MIPS's default `warm_shift` became 1e-6** (#128).
- **What's left for later:**
  - **Continuous switched shunts,** which Challenge 1 has and the `Case` fixes at BINIT: goal
    3's SC-ACOPF needs them.
  - **A fall-back for failed or slow warm starts** (`OptimizationChecklist.md`, "Warm starts
    for OPF sequences").
  - **The out-of-scope formats** above: the later challenges' and the rest of PSS/E's.

## 5. A line search for the predictor-corrector method

Give `ybus_ipm::mehrotra` a globalization: a merit function or filter line search that accepts
or shortens each step by whether it makes progress, so that the method converges from poor
starting points and on nonconvex problems. Recorded 2026-11-18, from phase O4's records, where it
was the last open item of #59's "left for later".

**Done (2026-11-22),** in four PRs: #101, #104 (which relanded #103), #105 and this survey's.
The option, `MehrotraOptions::line_search`, has `MonotoneFilter` and `AdaptiveFilter`, with
feasibility restoration. It stays `Off` by default: under the rule written before
[the survey](benchmarks/line-search-2026-11-22.md), neither filter qualified for the OPF's
presets.
- **What's left for later:**
  - **A warm-start default.** With `Off`, warm-started outages fail where cold ones converge
    (case9241pegase AC: none of 28), and either filter converges on them. That needs a rule of
    its own, written before a survey of warm starts.
  - **The free mode's own line search** and Nocedal, Wächter and Waltz's conditional
    corrector, which their implementations used and PR 3 left out by choice (2026-11-22).
  - **MIPS:** left as it is.

**Planned (2026-11-22)** in [`LineSearchChecklist.md`](LineSearchChecklist.md): the
adaptive-barrier filter of Nocedal, Wächter and Waltz (2009), with Wächter and Biegler's filter
line search and full feasibility restoration, for the predictor-corrector method only. That
answers the open questions below: how a line search fits Mehrotra's predictor-corrector (its
free and fixed modes), and MIPS (left as it is).

- **Why it's needed:**
  - **Today the method takes every step** it computes, at the fraction-to-the-boundary length.
    It has no merit function or line search, as MIPS by default has none (MIPS's optional
    `step_control` is MATPOWER's own, and only for MIPS).
  - **The inertia correction (#58) can't pay off without one.** It makes a step a descent
    direction, but nothing then checks that the step makes progress. On hs71 it refuses the
    local maximum from 2, then fails, as MIPS does. It fails near the minima of a nonconvex
    problem with an equality. On the OPF it improved no outcome, so it's off by default.
  - **The remaining AC failures** include case13659pegase. It fails under both KKT orderings, at
    the iteration limit with AMD and by a numerical failure with matched (#82), which kept AC's
    default on AMD.
- **Builds on:**
  - the inertia from the pivoted LDLᵀ (#57, #58)
  - the predictor-corrector method's damped corrector (phase O3), whose own notes record that
    merit-function backtracking couldn't help where steps were already short
  - the KKT residuals the solvers report (`kkt_residuals`)
- **Coarse plan:**
  - **The method from the literature:** Wächter and Biegler's filter line search (IPOPT, 2006).
    It comes with its second-order correction and feasibility restoration, and it's the same
    paper whose inertia correction (Algorithm IC) #58 follows. A merit-function line search
    (ℓ1 or augmented Lagrangian) is the alternative to weigh when planned.
  - **An option first,** off by default, with the inertia correction turned on with it, since
    they're designed together.
  - **Measured** on MIPS's test problems (hs71 and the nonconvex QPs among them), then the
    full OPF survey.
  - **As a default** only by a rule written before its survey, as #59's and #82's were: O3's
    bar wherever today's default meets it, and the outcomes the same or better.
- **Open questions:**
  - **How a line search fits Mehrotra's predictor-corrector.** The literature's filter methods
    globalize a single Newton step per iteration; the corrector's combined step may need its own
    acceptance test.
  - **Whether MIPS should get it too,** beside its `step_control`. Its default must stay
    MATPOWER's, bit for bit.
  - **What it costs per iteration:** each trial step evaluates the problem again, which #79's
    plans made cheaper.

## 6. GPU-friendly KKT formulations for the interior-point solvers

Give `ybus_ipm` KKT formulations that a GPU's sparse direct solver can factor accurately, so
that the KKT factorization can run on the GPU. Recorded 2026-11-22, from phase O5's target 4
(#95), which found cuDSS fast but wrong on today's formulation.

- **Why it's needed:**
  - **Today's KKT matrix doesn't suit a GPU solver.** The solvers factor the indefinite,
    unregularized `[W Jᵀ; J 0]`. Its zero constraint block, near half the matrix, and its
    exact zeros on W's diagonal need pivots delayed across fronts.
    - **The CPU can:** `ybus_sparse`'s multifrontal LDLᵀ delays them.
    - **GPU solvers can't:** they fix the factorization's structure at analysis for speed, and
      replace small pivots instead. cuDSS replaced a fifth to a third of all pivots, and was
      wrong on every dumped KKT matrix
      ([`o5-cudss-spike-2026-11-22.md`](benchmarks/o5-cudss-spike-2026-11-22.md)).
  - **The speed is there.** On its own ordering, cuDSS's iteration was ×2.1–5.7 faster than the
    CPU LDLᵀ, nominally. None of our orderings kept that speed while fixing the accuracy.
  - **The formulation is what fixes it.** With the zero block regularized (`[W + δI, Jᵀ; J,
    −δI]`, δ ≥ 1e-4), cuDSS perturbed no pivot and got the inertia right. The published GPU
    OPF work (MadNLP with cuDSS) condenses the KKT system into a positive definite one, which
    needs no pivoting at all. It reports up to about 10× on large OPF cases, with robustness
    limits on harder problems.
- **Builds on:**
  - **The cuDSS bindings** (`ybus_cuda::GpuLdlt`, #95): `with_ordering`, `perturbed_pivots` and
    `factor_entries`. A positive definite (Cholesky) mode, cuDSS's `CUDSS_MTYPE_SPD`, would be
    added.
  - **The KKT benchmark** (`scripts/benchmark-cudss-kkt.sh`, the `cudss_kkt` example), and
    dumping KKT matrices from real solves.
  - **Phase O4's static-pivot tools,** kept in `ybus_sparse`: the static LDLᵀ with pivot
    replacement, Ruiz scaling, normwise refinement, and their record of how regularization
    fails when δ is too large or too small.
  - **The predictor-corrector method's inertia correction (#58),** whose regularization
    parameters a quasi-definite formulation would reuse.
- **Coarse plan:**
  - **Measure before building,** on dumped KKT matrices, on the CPU and on cuDSS:
    - **Regularization:** how large δ must be for a static factorization, and how much accuracy
      each δ costs the step.
    - **A condensed system:** its accuracy and speed.
  - **The formulations to weigh, from the literature:**
    - **A regularized, quasi-definite KKT matrix** (Vanderbei, 1995; Altman and Gondzio, 1999),
      factored by a static LDLᵀ: the smallest change to the solvers.
    - **LiftedKKT** (Shin, Anitescu and Pacaud, *Electr. Power Syst. Res.*, 2024): equality
      constraints relaxed into inequalities, so the KKT system condenses to a positive definite
      one.
    - **HyKKT** (Regev et al., *Optim. Methods Softw.*, 2023): an augmented-Lagrangian Schur
      complement solved by conjugate gradient, with an inner Cholesky.
    - **The two compared on GPUs** (Pacaud et al., *Math. Program. Comput.*, 2026). The README's
      References give all three in full.
  - **An option first,** off by default, on the CPU before the GPU, so that it's judged apart
    from the device.
  - **Surveyed under O3's bar:** speedups recorded against the CPU at 1 and 14 threads, the
    same day.
  - **As a default** only by a rule written before its survey. MIPS's default stays MATPOWER's,
    bit for bit.
- **Open questions:**
  - **The inertia correction in condensed space:** a Cholesky's failure takes the inertia's
    place, and what that means for the predictor-corrector method's correction isn't
    settled.
  - **What a relaxation costs:** whether LiftedKKT's relaxation, or a regularization's δ, keeps
    the agreement with MATPOWER that today's solvers reach.
  - **Conditioning near convergence:** condensed matrices grow ill-conditioned as the barrier
    parameter falls, the robustness limit the papers report.
  - **Where the GPU still loses:** batches of solves on one device, as `opf::batch` runs them,
    and small cases, whose transfers and launches may outweigh the factorization.
  - **WSL:** GPU runs can crash the machine, so surveys start small and commit first.

## 7. A robust interior-point solver in Ipopt's style

Give `ybus_ipm` a nonlinear interior-point solver built for robustness, as Ipopt is: one that
converges from poor and warm starts and on degenerate, nonconvex problems, where MIPS and the
predictor-corrector method each fail on some. Recorded 2026-12-24, from goal 3's phase S1, where
MIPS failed on GO networks with many costless switched shunts that the predictor-corrector
method solved, and S1's fall-back from MIPS to the predictor-corrector method
(`ScopfChecklist.md`) was chosen for now.

- **Why it's needed:**
  - **Neither solver is robust alone.** MIPS has no globalization by default, and stalls on
    flat, degenerate problems (GO Network 07's 201 shunts) or collapses from some starts
    (Real-Time Network 10 scenario 2). The predictor-corrector method converges on more, but its
    warm starts fail where cold ones converge (case9241pegase AC: none of 28), and it misses
    O3's bar on 13 of 46 AC cases.
  - **The SCOPF needs it most:** larger and more nonconvex problems, thousands of warm starts per
    scenario, and complementarity in the contingency response (S4) that makes them degenerate.
  - **Soft limits break both** (S3, 2026-12-25): with Challenge 1's soft balance and flow
    limits, MIPS fails on GO Networks 01 and 05, which converge without them, and the
    predictor-corrector method on Network 05. MIPS lets a variable cross its bound until the
    bound row's slack closes, and a soft limit slack below its bound lowers the objective; and
    the penalty's prices, up to $5e5/MW-h, dwarf the bound multipliers' start. Ipopt keeps
    variables inside their bounds and scales the objective by its gradients. Deferred here by
    the maintainer rather than worked around in the OPF (`ScopfChecklist.md`, S3's item 8).
- **Builds on:**
  - **Goal 5's pieces,** today options of the predictor-corrector method: Wächter and Biegler's
    filter line search with second-order corrections and feasibility restoration, Nocedal,
    Wächter and Waltz's adaptive barrier, and the inertia correction (Algorithm IC, #58).
  - **The pivoted multifrontal LDLᵀ** (#57), whose inertia Ipopt's method requires.
  - **The KKT residuals** (`kkt_residuals`), and the surveys' bars (O3's, the GO surveys').
- **What Ipopt has beyond those,** to weigh when planned (from Wächter and Biegler, *Math.
  Program.*, 2006, and Ipopt's options documentation):
  - one Newton step per iteration, globalized by the filter, rather than a predictor-corrector
    pair, with Mehrotra's probing only for LPs and QPs
  - scaling of the objective and constraints by their gradients at the start
  - bounds relaxed slightly (`bound_relax_factor`) and pushed into the interior (`bound_push`,
    `bound_frac`, and the warm start's own constants)
  - an "acceptable" termination after several iterations at a looser tolerance, the watchdog,
    and tiny-step detection
- **Coarse plan:**
  - **A method of its own** in `ybus_ipm`, beside `mips` and `mehrotra`, sharing their problem
    and constraint types and the KKT layer, so the OPFs take it as a third `OpfSolver`.
  - **Measured** on MIPS's test problems, then the 73-case OPF survey and the GO survey, cold and
    warm, beside MIPS and the predictor-corrector method.
  - **Compared with Ipopt itself** on the same problems, built locally (it's EPL-2.0, with MUMPS
    or HSL beneath), as goal 2 compares with other libraries, and not a dependency.
  - **As a default** only by a rule written before its survey. MIPS's default stays MATPOWER's,
    bit for bit; the `scopf` module may choose otherwise.
- **Open questions:**
  - **Build or bind:** an implementation of our own, or an optional binding to Ipopt as a
    solver. A binding brings a C++ and Fortran build and a license to weigh. Our own keeps the
    KKT layer, the LDLᵀ and goal 6's GPU path in reach.
  - **How it relates to the predictor-corrector method:** a new method, or the
    predictor-corrector method with its corrector turned off and goal 5's filter on.
  - **The warm start:** interior-point warm starts are weak in general, Ipopt's included, so
    how warm starts are judged here needs a rule of its own, as goal 5 left.
  - **MadNLP,** a Julia solver in Ipopt's style with GPU support, as a second reference
    alongside goal 6.

## Order

Goal 4's parser and goal 3's DC SCOPF can follow the optimization roadmap's phases O3 and O4,
which the AC SCOPF needs. Goal 1 is independent of them and can start with the C layer whenever
the API settles; goal 2 follows it. Goal 5 is independent of the others; the AC SCOPF would
benefit from it, since its problems are larger and more nonconvex than the OPF's. Goal 6 is
independent too, but it touches the same KKT systems as goal 5's line search and the inertia
correction, so the two are best planned with each other in view. The AC SCOPF's larger KKT
systems are where a GPU would gain the most. Goal 7 builds on goal 5 and feeds goal 3's AC
SCOPF; until it lands, the OPFs fall back from MIPS to the predictor-corrector method by default
(`ScopfChecklist.md`, S1).
