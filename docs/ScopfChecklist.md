# Security-constrained OPF checklist

The roadmap for long-term goal 3 in [`LongTermGoals.md`](LongTermGoals.md): an optimal power flow
whose dispatch stays within limits, or pays for violating them, after each credible outage.
Its reference is the GO Competition's Challenge 1 formulation, whose data goal 4 reads
([`GoParserChecklist.md`](GoParserChecklist.md)). Started 2026-12-24 with its first phase planned
in detail. The later phases are coarse, and each is planned with the maintainer when its turn
comes. Each unchecked item of a planned phase is sized to be one commit.

**Decision points** are marked **(Decision)**. The decisions of phases S0, S1 and S2 are made
(2026-12-24), S3's and S4's (2026-12-25), S5's (2026-12-26) and S6's (2026-12-28); the rest are
decided with the maintainer before the phase that needs each.

## Goals

1. **Challenge 1's SC-ACOPF, solved and scored as the competition scored it:** a base case
   dispatch and a response to each contingency, judged by our own port of the competition's
   evaluation, on the GO data's 240 scenarios.
2. **Built in steps that each stand alone:** the OPF gains what the formulation needs (continuous
   switched shunts, soft limits, current ratings) as options of the existing models, useful
   without the rest.
3. **Out of scope at first:** the later challenges (Challenge 2's discrete shunts and unit
   commitment, Challenge 3's multi-period markets), and matching the competition's time limits
   on this laptop. Times are recorded, not targeted.

**Conventions carried over from the earlier roadmaps:**
- one commit per checklist item, on `dev/` branches, with the PR's description as its report
- a survey's bar written down before the survey runs
- dataset files fetched by a script, never committed; small results derived from them committed
  with attribution
- MIPS's default behaviour stays MATPOWER's, bit for bit, on cases without the new features

## The formulation

From the Challenge 1 problem formulation, final version of 2019-04-09, 82 pages, on OEDI with the
datasets: <https://data.openei.org/files/6153/Challenge_1_Problem_Formulation.pdf> (read
2026-12-24). Equation numbers are the document's.

- **The objective (1):** the base case's generator costs, plus the base case's penalties
  weighted by δ, plus the contingencies' penalties averaged and weighted by 1 − δ:
  `c = Σ_g c_g + δ c_σ + (1 − δ)/|K| Σ_k c_σk`, with δ = 1/2 (181). Generator costs are counted
  in the base case only. Costs are convex piecewise linear (2 to 5), as `GenCost::PiecewiseLinear`
  and the OPF's helper variables already model.
- **Soft constraints (6 to 31, 46 to 57, 72 to 83):** bus real and reactive power balance, line
  current ratings and transformer power ratings, each with a nonnegative slack, in the base case
  and every contingency. Each slack is priced in three segments (Table 50): up to 2 MW (MVAr,
  MVA) at $1,000 per MW-h (MVAr-h, MVA-h), up to 50 more at $5,000, and the rest at
  $1,000,000.
- **Hard constraints:** bounds on voltage, generator outputs and switched-shunt susceptances,
  base case (32 to 37) and contingency (58 to 63), checked by the evaluator to 1e-4 (F.1).
  Contingencies use EVHI and EVLO (58), and RATEC and RATC1 (78 to 83).
- **Line ratings limit current** (52, 54, 78, 80): `√(p² + q²) ≤ R·v` at each end. Transformer
  ratings limit apparent power (55, 57, 81, 83): `√(p² + q²) ≤ s`.
- **Switched shunts are continuous** (37, 63), re-chosen in each contingency, and enter the
  reactive balance as `b·v²` (49, 75).
- **Each contingency's real power response (84 to 86):** a generator outside the contingent
  areas keeps its base output (84). One inside them, `G_Pk` (198, 199: generators in the areas
  of the outaged element's buses), moves by its participation factor times a system-wide `Δ_k`,
  projected onto its limits: `p_gk = Π[pmin, pmax](p_g + α_g Δ_k)` (86). The evaluator recomputes
  `p_gk` this way, overwriting what a solution gives.
- **Each contingency's reactive response (93 to 95):** each active generator holds its bus's base
  case voltage, unless its reactive output is at a limit: below the base voltage, `q_gk` is at its
  maximum; above it, at its minimum. This is PV/PQ switching, a complementarity condition, which
  the evaluator checks with the min/max form (94, 95) to 1e-4.
- **Scoring (D.3, F.2):** an infeasible or missing solution scores `c_slack`, the objective of a
  constructed worst case (every variable at the midpoint of its bounds, `Δ_k = 0`). A feasible
  one scores `min(c, c_slack)`. Solutions are written as `solution1.txt` (the base case) and
  `solution2.txt` (each contingency's voltages, shunts, generator outputs and `Δ_k`) (E).

## What there is to build on

- **The data:** `GoInstance` (`case::go`) gives the `Case` with costs, the participation factors,
  each contingency as an `OpfOutage`, and `contingency_case()` with RATEC and EVHI/EVLO. Each
  bus keeps its AREA, which `G_Pk` needs. `RawSwitchedShunt::susceptance_range_mvar` gives
  C.9's ranges. Validated on all 240 scenarios
  ([`go-c1-reader-2026-12-24.md`](benchmarks/go-c1-reader-2026-12-24.md)).
- **The OPFs:** the DC and AC OPFs (`opf::dc`, `opf::ac`), with kept models, warm starts across
  outages (`map_start`, `OpfStart::Mapped`), and batches of a case's outages, in parallel with
  `rayon` (`opf::batch`). MIPS and the predictor-corrector method, with LU or the multifrontal
  LDLᵀ.
- **The DC outage machinery:** rank-k updates of B′'s factorization, PTDF and LODF
  (`dc::DcStudy`, `dc::DcSensitivity`), bridges and islands.
- **The AC power flow's reactive limits** (`ac::ReactiveLimits`): PV/PQ switching by repeated
  solves, as MATPOWER's `enforce_q_lims` does, which is the power flow's form of (93).
- **What the GO survey found** (2026-12-24), which these phases inherit:
  - **Network 05's AC OPFs fail** without relaxed reactive or voltage limits. Soft balance
    constraints (phase S3) price exactly that.
  - **Offline Network 10's fail** because its switched shunts start at 0 and `Case` fixes them
    (phase S1).
  - **Warm-started outages** can fail or run slower than cold ones. The fall-back for them,
    `OptimizationChecklist.md`'s one open item, matters here: every contingency response starts
    warm from the base case.

## Phase S0: Decisions

Decided with the maintainer on 2026-12-24. Each decision's
alternative is kept with it.

- [x] **Decide the formulation to target.** Decided: Challenge 1's, with its soft constraints,
      averaged contingency penalties and recourse, since its data, evaluator and scoring exist
      to judge results by. A textbook preventive SCOPF was the alternative: hard limits, no
      recourse, the base case dispatch feasible for every contingency. It's simpler, but has no
      reference results, and with hard limits it can have no solution where Challenge 1's soft
      ones still score.
- [x] **Decide where it lives.** Decided: a module of `ybus_powerflow`, `scopf`, beside `opf`,
      sharing `Case`, the OPF models and `case::go`, as `case::go` was decided. A crate of its
      own was the alternative: a leaner `ybus_powerflow`, but another crate to version and
      publish.
- [x] **Decide whether to keep the DC SCOPF phase (S5).** Decided: keep it. It's cheap, reuses
      LODF and the DC outage machinery, tests the screening loop before the AC phase needs it,
      and a DC SCOPF is useful on its own. Dropping it was the alternative, since Challenge 1 is
      AC throughout, and building the screening in S6 instead.
- [x] **Decide the reference data.** Decided: the Original Datasets that goal 4 reads, the 240
      scenarios, scored by our port of the competition's evaluator (S2), against `c_slack` and
      our own runs. They have no entrant scores. Evaluating against the competition's own event
      scenarios and the entrants' scores is deferred until the SCOPF is more mature (see
      "Later", where what's known about them is recorded).
- [x] **Decide the timing.** Decided: times are recorded, not targeted, on this laptop. Aiming
      at the competition's limits was the alternative. What's known of them: OEDI's description
      says each contingency's solution had 2 s after Trial Event 1, and the base case a strict
      wall clock limit, whose value wasn't found.

## Phase S1: Continuous switched shunts

**Complete (2026-12-24):** the survey met its bar, with a solver fall-back added on the way
([`scopf-s1-shunts-2026-12-24.md`](benchmarks/scopf-s1-shunts-2026-12-24.md)).

Planned 2026-12-24. Each in-service switched shunt becomes an AC OPF variable: its susceptance,
bounded by its C.9 range, adding `b_k·Vm_i²` to its bus's reactive balance (49, 75). Today
`RawCase::to_case` adds BINIT into `bus.bs_mvar`, so each shunt is fixed at its starting value,
which is why Offline Network 10's scenarios 2 to 4 fail: their files set every BINIT to 0. With
the Real-Time files' BINITs, all three converge
([`go-c1-reader-2026-12-24.md`](benchmarks/go-c1-reader-2026-12-24.md)).

**The precedent.** LANL's PowerModelsSecurityConstrained.jl, written for Challenge 1, makes each
switched shunt a variable `bs`, bounded by `bmin` and `bmax` (C.9's sums of the negative and
positive block totals, over the base MVA). Its reactive balance gets `+ bs[s]*vm^2`, and each
contingency network gets its own `bs`, with nothing linking it to the base case's. It asserts a
switched shunt's conductance is 0. (Read from its source, `src/core/variable.jl`,
`src/form/acp.jl` and `src/io/goc_c1.jl`, 2026-12-24.) The GO survey's "switched shunts
continuous" relaxation used a zero-cost generator instead, whose reactive output doesn't scale
with V², and that's why it didn't rescue scenario 2.

**Decisions** (decided with the maintainer, 2026-12-24):
- [x] **Decide whether it's on by default.** Decided: an option,
      `#[non_exhaustive] pub enum SwitchedShunts { Continuous, Fixed }`, a field of
      `AcOpfOptions`, with `Continuous` the default, as `IdenticalGenerators` was (#127).
      Only GO cases have switched shunts, so no MATPOWER result changes. `Fixed` keeps today's
      behaviour, which is `psse2mpc`'s, for comparing with MATPOWER. Always on, with no option,
      and fixed by default, with `Continuous` asked for, were the alternatives.
- [x] **Decide where BINIT lives.** Decided: only in the switched shunts, one source of truth,
      as PowerModels and pandapower keep shunts apart from buses, and as PSS/E stores them.
      The two places that stamp bus shunts, the AC bus stamps (`ac.rs`, shared by the AC power
      flow and AC OPF) and fast-decoupled B″, add each in-service shunt's BINIT. A GO case's
      `bs_mvar` then holds its fixed shunts only, so the GO tests and the `psse2mpc` comparison
      change with it. The alternative was to keep BINIT in `bs_mvar` too, with the OPF
      subtracting it: no current result changes, but the value would live twice, and editing a
      shunt's BINIT wouldn't reach the power flow.
- [x] **Decide on `#[non_exhaustive]`.** Decided: mark `Case`, `AcOpfSolution` and
      `DcOpfSolution` `#[non_exhaustive]` in the same release (0.6.0), so later fields don't
      break again, and add `Case::new(base_mva)` so a case can still be built from scratch: new,
      then push the rows, the pattern the Rust API guidelines give for structs with public
      fields. Nothing outside `ybus_powerflow`'s own source builds them by struct literal: not
      its tests, examples or the C interface. Marking the solutions only, or neither, were the
      alternatives.
- [x] **Decide how a kept model gets the option** (found while building it, and decided
      2026-12-24). The option changes the model's structure: under `Fixed` the shunts are in
      Ybus and there are no variables, and under `Continuous` they're out of Ybus with a
      variable each, so the kept plans and KKT pattern differ. Decided: chosen at build, as
      PowerModels and JuMP fix a model's structure when it's built.
      `AcOpfModel::with_options(case, &options)` builds for the options' `switched_shunts`,
      `AcOpfModel::new` for the default, and a solve with options that choose otherwise is
      refused with a new `PowerflowError::OptionsMismatch`. The batches build with their
      options. Building each mode's problem lazily on its first solve (a model holding two,
      and `map_start` needing a mode), and `Fixed` as equal bounds in one model shape (no
      longer today's results bit for bit) were the alternatives.

**Settled by the scope above:** the power flows keep each shunt fixed at BINIT, since PSS/E's
discrete switching for voltage control is a power flow control loop. Discrete steps
(Challenge 2) are out of scope. The DC OPF and DC power flow don't read shunts.

**Items:**
- [x] **`#[non_exhaustive]` and `Case::new`:** `Case`, `AcOpfSolution` and `DcOpfSolution`
      marked, and `Case::new(base_mva)` added. Its own commit, first, so the API break is
      reviewed apart from the feature. The crate's own literals (the MATPOWER and GO readers,
      and the two OPFs' results) stay: the attribute doesn't apply inside the crate, and a
      literal makes the compiler ask for each new field.
- [x] **The case model:** a `switched_shunt` list on `Case` (`SwitchedShunt`: bus, status,
      BINIT, and the range in MVAr at 1 p.u.), empty from MATPOWER files, checked by
      `Case::validate`. `to_case` fills it from `RawCase` and stops adding BINIT to `bs_mvar`.
- [x] **The admittances:** the AC bus stamps and fast-decoupled B″ add each in-service switched
      shunt's BINIT, so every power flow's results on GO cases are unchanged. The GO tests and
      the `psse2mpc` comparison (`go_matpower_test.rs`, whose known difference 2 changes) move
      to the new home. Done with the case model, in one commit, so that no commit changes a
      result: a test checks that a switched shunt stamps Ybus and B″ exactly as the same
      susceptance in `bs_mvar` does. The GO survey's shunt relaxation now takes the shunt out
      of service rather than subtracting BINIT.
- [x] **The option:** `SwitchedShunts`, in `AcOpfOptions`, `Default` and `mehrotra()`,
      re-exported from `opf`, reaching the batch and warm-start entry points through their
      options. `Fixed` stamps BINIT as the power flows do.
- [x] **The AC OPF's variables:** with `Continuous`, one susceptance per in-service shunt at a
      connected bus, after the existing variables so a case without shunts keeps MATPOWER's
      layout bit for bit, bounded by its range, and not stamped into Ybus. A cold start at
      BINIT, moved into the range. A layout `Key` per shunt, so `map_start` carries it across
      outages.
- [x] **The balance and its derivatives:** the mismatch `Qmis` gains `−b_k·Vm_i²`; its
      Jacobian `−2·b_k·Vm_i` (by Vm) and `−Vm_i²` (by b); the Hessian `−2·b_k·λq_i` on the Vm
      diagonal and `−2·Vm_i·λq_i` across Vm and b. (The plan had the injection's signs; the
      mismatch's are its negatives.) In `opf/ac.rs`'s problem, not `opf/derivatives.rs`,
      since they're per shunt rather than per bus or branch: appended after the existing
      entries of the kept Jacobian and Hessian assemblies, which sum them into the diagonal,
      so the planned and direct Hessians stay identical, bit for bit. Tested against finite
      differences, and the test fails with a sign flipped.
- [x] **The pattern and the results:** a kept model refuses a case whose switched shunts'
      buses, statuses or number differ (`TopologyMismatch`, table `switched_shunt`), and
      options that choose another mode (`OptionsMismatch`). `AcOpfSolution` gains each
      shunt's MVAr (`switched_bs_mvar`, the held setting under `Fixed`) and its range's
      multipliers (`mu_bmin`, `mu_bmax`).
- [x] **Tests** (`tests/opf_switched_shunts_test.rs`): a hand-built case whose optimum puts a
      shunt inside its range, below the fixed shunt's cost, with its bus's balance checked;
      a range that binds, priced; `Fixed` reproducing the shunt folded into `bs_mvar` bit for
      bit, with both solvers; cases without shunts identical in both modes, and the MATPOWER
      reference tests unchanged; out-of-service and isolated shunts left out; the model's
      option and pattern checks; a warm start across an outage that keeps a shunt. On the GO
      data (`go_opf_data_test.rs`), bundle 1's offline Network 01, with 17 switched shunts:
      `Fixed` exactly as the shunts folded into `bs_mvar`, as `to_case` folded them before,
      and `Continuous` converging no costlier. These five items landed in one commit: apart,
      each either changes nothing or doesn't build.
- [x] **Write the survey's bar,** before the survey runs. Written 2026-12-24 with the
      maintainer, after a trial on bundle 1's Offline Network 10 scenarios 2 to 4, which all
      converged (AC base 568,190, 552,616 and 577,186, each just below its Real-Time twin's,
      whose shunts are held inside their ranges; contingency bases and warm outages too; DC
      unchanged).

      **The bar.** `scripts/benchmark-go.sh` on all 240 scenarios, as the reader's survey ran
      ([`go-c1-reader-2026-12-24.md`](benchmarks/go-c1-reader-2026-12-24.md)), with the AC
      OPF's new default, `SwitchedShunts::Continuous`, and compared with that survey's rerun
      (`go-c1-reader-2026-12-24.csv`). `Fixed` reproduces that run's results bit for bit, so
      it stands for `Fixed`. Items 1 to 4 are hard: a miss goes to the maintainer before
      anything else is done, and the bar changes only with them. Items 5 to 7 are recorded,
      and each failure in them is diagnosed.
      1. **The reader's survey's items 1 to 4 still hold** (`GoParserChecklist.md`, G5):
         every scenario reads, G2's counts, G4's base case bar, and every base case's DC OPF
         converges.
      2. **The DC OPF is unchanged:** every scenario's DC objective and iterations equal the
         earlier record's, since the DC OPF doesn't read shunts.
      3. **The fix:** bundle 1's Offline Network 10 scenarios 2 to 4 converge, the AC base
         and the contingency base.
      4. **No regressions:** no AC base or contingency base that converged in the earlier
         record fails.
      5. **The outcomes,** iterations and times of the AC base, the contingency base and the
         outage, against the earlier record. Network 05's failures are expected to stay; any
         that change are recorded.
      6. **The objectives,** where both runs converge, against the earlier record. A higher
         one is expected only where a shunt's BINIT lies outside its range, which `Fixed`
         holds and `Continuous` can't reach; each is listed and checked against that.
      7. **The shunts:** each scenario's number of switched shunt variables, and how many end
         at a limit of their range.

      **The survey's diagnosis changes with it:** the "switched shunts continuous"
      relaxation, a zero-cost generator per shunt, is redundant now. A failed solve is solved
      again with `SwitchedShunts::Fixed` instead, which tells a failure the variables caused
      from one they didn't. The other relaxations, all of them together, and the
      predictor-corrector stay as they were.
- [x] **The survey:** run, and recorded in `docs/benchmarks/` against the bar, with the
      CHANGELOG entry for 0.6.0.
      - **Done (2026-12-24), the bar met:**
        [`scopf-s1-shunts-2026-12-24.md`](benchmarks/scopf-s1-shunts-2026-12-24.md), the
        second run, with the fall-back below. Items 1 to 4 hold. AC base failures fell from 42
        to 6, contingency bases from 41 to 6, and outages from 40 to 3, all of them Network
        05's, each converging with its reactive or voltage limits relaxed. 195 of the 198 AC
        objectives that converge in both fell, and 3 rose by at most 7.3e-8, within
        tolerance. The fall-back ran on 12 AC bases and converged on 6, the five regressions
        among them. Where MIPS converged, every objective equals the first run's.
      - **First run (2026-12-24),**
        [`scopf-s1-shunts-2026-12-24-first-run.csv`](benchmarks/scopf-s1-shunts-2026-12-24-first-run.csv):
        items 1 to 3 met, item 4
        missed. AC base failures fell from 42 to 12, contingency bases from 41 to 9, and
        outages from 40 to 9, mostly Network 05's. But 4 AC bases and 1 contingency base that
        converged before now fail: bundle 2's Offline Network 07 scenarios 1 and 18, its
        Real-Time Network 07 scenario 1, and bundle 1's Real-Time Network 10 scenario 2 (AC
        base and contingency base). Each converges with `Fixed` and with the predictor-corrector
        method. None has marginal ties.
      - **The cause: MIPS, not the model** (diagnosed 2026-12-24, by a throwaway example).
        - **Network 07:** MIPS reaches a feasible, complementary point near the optimum, then
          its gradient condition sticks at 4e-6 to 9e-6, above its 1e-6 tolerance, with steps
          of about 1e-6. The 201 costless shunts leave flat directions: on the
          predictor-corrector method's solution, 94 sit inside their ranges where the reactive
          price is about 0, and 59 at a limit with a multiplier under 1e-3. Widening every range
          by 1e-4 to 1 MVAr converges or stalls with no pattern, so the cause is the
          conditioning, not a particular range. The predictor-corrector method converges in 36
          iterations (1.2 s, against MIPS's 24 s).
        - **Real-Time Network 10 scenario 2:** MIPS collapses at iteration 15, its feasibility
          condition stuck at 4e-4, as the old Offline failures did. Started with the shunts at 0
          it converges, and at BINIT or the midpoints it doesn't, so it's the path. The
          predictor-corrector method converges in 36 iterations, its contingency base and
          outage too.
      - **Decided (2026-12-24): a solver fall-back** (below), with the bar unchanged, then the
        survey run again.
- [x] **A solver fall-back:** when the OPF's solver ends without converging, the OPF solves
      again with a second solver, the predictor-corrector method by default, and says which
      produced the result. Planned 2026-12-24, from the first run above.

      **Why a fall-back, and why this order.** On the 73-case OPF survey
      ([`line-search-2026-11-22.md`](benchmarks/line-search-2026-11-22.md)) the
      predictor-corrector method converges on every case MIPS does, and on 3 more AC and 5 more
      DC, in a median 0.48× MIPS's time on AC and 0.59× on DC. On the GO survey it converges
      on 6 of the 12 AC failures left, all 4 regressions among them. But it misses O3's bar on
      13 of the 46 AC cases both converge on, mostly reactive prices (up to 9.4e-3 relative),
      and its warm starts fail where cold ones converge (case9241pegase's AC outages: none of
      28). So MIPS stays first, and a converged MIPS solve stays MATPOWER's, bit for bit. Making
      the predictor-corrector method first was weighed and left to the `scopf` module, which
      isn't bound to MATPOWER: the option takes any `OpfSolver`, so either order can be set.
      A more robust solver in Ipopt's style is long-term goal 7.

      **How others do it.** MATPOWER, pandapower and PowerModels run one solver and report its
      failure. Gurobi's and CPLEX's concurrent methods run barrier and simplex together, and
      take the first to finish. Knitro has a mode that runs several algorithms. A sequential
      retry is the simplest of these, and costs nothing where the first solver converges.

      **Decisions** (decided with the maintainer, 2026-12-24):
      - [x] **Whether it's on by default.** Decided: on, as `IdenticalGenerators::Tied` and
            `SwitchedShunts::Continuous` were, with `None` the opt-out. A solve MIPS fails
            returns the predictor-corrector method's result instead. Converged results don't
            change, but failures do, so the 72-case snapshot's failed cases change. Off, with
            the default MATPOWER's, failures included, and the surveys and the `scopf` module
            turning it on, was the alternative.
      - [x] **The option's shape.** Decided: `fallback: Option<OpfSolver>` on `AcOpfOptions`
            and `DcOpfOptions`, `Some` of the `mehrotra()` preset's solver by default. It takes
            any solver, so either order can be set, and the `scopf` module can put the
            predictor-corrector method first. An enum naming the fall-back, fixed to one order
            and one configuration, was the alternative.
      - [x] **How the fall-back starts.** Decided: always cold, whatever the first solve's
            start, since the predictor-corrector method's warm starts fail where cold ones
            converge. That also covers a warm start that fails, part of
            `OptimizationChecklist.md`'s warm-start fall-back. The same start as the first
            solve's was the alternative.
      - [x] **How the solution reports it.** Decided: a field on `AcOpfSolution` and
            `DcOpfSolution` holding the first attempt's `Solution` (its status, iterations and
            history), `None` when no fall-back ran, with `solver` the result's own. Possible
            without a break since the solutions are `#[non_exhaustive]` (0.6.0).
            `solver.history`'s variant alone, which says which solver ran but drops the failed
            attempt, was the alternative.

      **Settled by the scope:** a refused problem (an `Err`) isn't retried, only a solve that
      ends without converging (`MaxIterations` or `NumericalFailure`). The `mehrotra()` presets
      have no fall-back (`None`), so their results stay what the earlier surveys record, and
      the GO survey's diagnosis still reruns the predictor-corrector method alone. The batch, outage and
      warm-start entry points get it through their options. A warm start that converges
      slowly isn't caught: that's still `OptimizationChecklist.md`'s warm-start fall-back,
      which this covers only for a warm start that fails.

      **Items** (after the decisions):
      - [x] **The option** in both OPFs' options: `fallback: Option<OpfSolver>`, `Some` of the
            `mehrotra()` preset's solver in `Default` and `None` in `mehrotra()`, with the
            module and field docs.
      - [x] **The retry:** `opf::solve_with_fallback`, shared by `AcOpfModel::solve_from` and
            `DcOpfModel::solve_from`, after the first solve and before the results are read onto
            the case's tables. A refusal by either solver is returned, since only options out of
            range or inputs of the wrong shape are refused.
      - [x] **The report:** `first_attempt: Option<Solution>` on both solutions. `solver`,
            `status`, `iterations` and every result are the fall-back's when it ran.
      - [x] **Tests** (`tests/opf_fallback_test.rs`): the defaults; a converged solve equal with
            and without the fall-back, bit for bit; a solve forced to fail (MIPS with `max_it`
            2) returning the preset's own cold solve, bit for bit, with the first attempt kept,
            and the failure as before without the fall-back; a failed warm start falling back
            cold, which fails with the fall-back started warm instead; a refusal not retried, a
            refusing fall-back reported, and one never needed never run; either order; and DC.
            Two existing tests read MIPS's start by stopping it at once, which the fall-back
            would finish (`opf_outage_test`, `opf_warm_test`), so they turn it off.
      - [x] **The tools that measure a named solver** turn it off: `opf_survey`, `opf_batch`,
            `opf_sequence` and `profile_pf`, so their runs stay comparable with the earlier
            records, and the 72-case snapshot, which `opf_survey` makes, is unchanged.
      - [x] **The C interface:** `ybus_{ac,dc}_opf_options_set_fallback` and `_get_fallback`,
            by solver code or `YBUS_OPF_NO_FALLBACK`, each code at that OPF's settings for it;
            `ybus_{ac,dc}_opf_solution_solver`, the solver that produced the result; and
            `ybus_{ac,dc}_opf_solution_first_attempt`, whether it fell back, with the first
            attempt's status and iterations. New functions, as the ABI policy has it, in
            `symbols.txt`, with C tests. The DC test of a solve stopped after one iteration turns
            the fall-back off.
      - [x] **The survey's tool** (`go_survey`): a `_fallback` column per solve, empty unless the
            OPF fell back, and then MIPS's outcome and iterations (such as
            `numerical failure/111`). The diagnosis's predictor-corrector rerun stays, for solves
            that fail both. Tried on bundle 2's Offline Network 07 scenario 1 and bundle 1's
            Real-Time Network 10 scenario 2: each AC base now converges by the fall-back, and the
            latter's contingency base too.
      - [x] **The CHANGELOG** for 0.6.0: Added (the option and the report), and Changed (a
            solve MIPS fails now returns the predictor-corrector method's result by default).

      Then the survey runs again, under the bar above, with the number of fall-backs recorded
      per network. **Done (2026-12-24):** the bar met (the survey item above).

**Left out:** the C interface (FFI phase F7 can expose the list and the solution's values).

## Phase S2: The evaluator

**Complete (2026-12-25):** the port agrees with `evaluation.py` on all 240 scenarios, and the
survey met its bar
([`scopf-s2-evaluation-2026-12-25.md`](benchmarks/scopf-s2-evaluation-2026-12-25.md)).

Planned 2026-12-24. Our port of the competition's evaluation (F.1), so every later phase is
judged as the competition judged it, before there's anything to judge.

**What the competition's evaluator does** (`evaluation.py` in `GOCompetition/Evaluation`, at
`6449d3c`, master's last commit, 2020-03-09, read 2026-12-24):
- **No solve.** Given `solution1.txt` and `solution2.txt`, it works in per unit. In the base case
  and each contingency in turn, it:
  - recomputes the flows from the voltages, taps and shunts;
  - takes each soft constraint's slack as its residual: a bus's power imbalance, or a branch's
    excess over its rating;
  - prices each slack in Table 50's three blocks (`eval_piecewise_linear_penalty`). The
    blocks' bounds, `[2, 50]` MW, are their sizes, so the top price starts past 52 MW, not
    50. (Found while porting, 2026-12-25.)
- **The contingency's real power** is recomputed, overwriting the file's `p_gk`
  (`eval_ctg_gen_pow_real`): `max(pmin, min(pmax, p_g + α_g·Δ_k))` for a participating
  generator, the base output for the others, and 0 for one out of service. A **participating
  generator** is an in-service one in an area the contingency touches (`set_ctg_data`): its
  generator's bus's area, or both of its branch's buses' areas. A contingency with no event
  has none. (Found while porting, 2026-12-25.)
- **The PV/PQ conditions** are checked as `min(max(0, qmax − q_k), max(0, v − v_k))` and its
  mirror (`eval_ctg_gen_pvpq_viol`).
- **Infeasibility:** a solution is infeasible if a hard constraint is violated by more than
  `hard_constr_tol`, 1e-4 p.u. (`eval_infeas`, `eval_ctg_infeas`). The hard constraints are
  voltages, switched shunts, generator outputs and the PV/PQ conditions. Real power bounds
  aren't checked in a contingency, since the projection enforces them.
- **The objective** is the generator costs, plus δ times the base case's penalty, plus
  (1 − δ) times the contingencies' mean penalty, with δ = 1/2.
- **It needs numpy, scipy and pandas,** and reads the solution files with pandas's default
  float converter.

**`c_slack`'s solution** (`GOCompetition/WorstCase`'s `solver.py`, Python 2, read 2026-12-24):
- each bus at the midpoint of the tighter of its normal and emergency voltage bounds, with
  angle 0 and switched shunt susceptance 0, in the base case and every contingency;
- each in-service generator at the midpoints of its real and reactive ranges;
- in a contingency, the generator it takes out at 0 real and reactive power
  (`k_g_num_out_map`), since its limits there are 0;
- `Δ_k = 0`.

The voltages don't move between the base case and a contingency, so the PV/PQ conditions hold,
and every hard constraint is met. Our port builds this solution itself and writes it out, so
`evaluation.py` can score it directly, and WorstCase's Python 2 code needn't run.

**Decisions** (decided with the maintainer, 2026-12-24):
- [x] **How GO's code is used.** Decided: locally, in a virtual environment outside the
      repository, as `data.py`'s cross-check was, with none of its code committed. Its output
      numbers for the `c_slack` solutions (each scenario's objective, cost, penalties and
      infeasibility) are committed as a small reference CSV, with attribution. A data-gated
      test, which CI runs with `YBUS_REQUIRE_CASES=1`, then checks our port against them without
      running GO's code. The alternatives were local only, with results recorded but no test,
      and fetching and running it in CI, which would run code with no license there and need a
      Python stack.
- [x] **Which evaluator the port follows.** Decided: `evaluation.py`'s behaviour, since it scored
      the competition and scores are only comparable if we match it. Each difference from the
      formulation document found while porting is listed here. Following the document, with
      `evaluation.py`'s differences listed as discrepancies, was the alternative.
- [x] **Which solutions S2 evaluates.** Decided: two.
      - `c_slack`'s solution, which the scoring needs anyway.
      - A baseline: the AC OPF's base case, with each contingency holding the base case's
        voltages, angles, shunts and reactive outputs, and `Δ_k = 0`. That scores all 240
        scenarios now, and gives S4 a number to beat.

      The alternatives were `c_slack` alone, and both plus GO's `examples/case2` as a fetched
      fixture.
- [x] **How wide the cross-check is.** Decided: two parts.
      - All 240 scenarios on a trimmed contingency list: the first 20 in the file's order, plus
        the first generator outage if none is among them. The trimmed lists are written to a
        temporary copy of each scenario, which both evaluators read.
      - One full scenario per network, 5 in all.

      A full `solution2.txt` reaches about 21M lines (bundle 1's Offline Network 10, with
      2,402 contingencies), and about 775M over all 240, too much for `evaluation.py`.
      The alternatives were a sample of scenarios in full, and everything in full.

**Settled by the scope:**
- **Where it lives:** `scopf::evaluation`, with the files in `scopf::solution_files`, in the
  `scopf` module S0 decided.
- **What it's built on:** a `GoInstance`, reading what the `Case` doesn't keep from its
  `RawCase`, such as whether a branch is a line or a transformer, both ratings, and each bus's
  emergency voltage bounds.
- **Units:** solutions are held in the files' units (MW, MVAr, degrees and p.u.) and indexed
  by the instance's rows.
- **The contingencies** are evaluated one at a time, serially. Doing them in parallel is
  deferred to "Later", under performance.
- **Scoring (F.2):** an infeasible solution scores `c_slack`; a feasible one scores
  `min(c, c_slack)`.

**Items:**
- [x] **The solution types:** a base case solution (each bus's voltage, angle and switched
      shunt susceptance, and each generator's outputs) and a contingency solution (the same,
      with `Δ_k`). A `ScopfSolution` holds one base case and one solution per contingency in
      the instance's order. A base case solution can be built from an `AcOpfSolution`.
      - **Done:** `scopf::OperatingPoint`, `ContingencySolution` (`point`, `delta_mw`) and
        `ScopfSolution` (`base`, `contingencies`), each `#[non_exhaustive]` with a `new`.
        - **Switched shunts are held by bus** (`bs_mvar`, 0.0 where a bus has none), as the
          files and `evaluation.py` hold them. A GO case has at most one per bus, and a value
          at a bus without one has to be representable, since the evaluator scores it as a
          violation.
        - **`OperatingPoint::from_ac_opf`** moves each shunt's susceptance to its bus.
        - **`ScopfSolution::check`** names the first table that doesn't fit, with the new
          `PowerflowError::SolutionMismatch`.
        - **Tests:** `tests/scopf_solution_test.rs`, on the small GO fixture.
- [x] **The files (E):** `solution1.txt` and `solution2.txt` read and written, with errors
      naming the file and line, as the case readers' do. Floats are written in Rust's shortest
      round-trip form. Round-trip tests.
      - **Done:** `scopf::solution_files`, with `read_solution1`, `read_solution2`,
        `write_solution1` and `write_solution2` on readers and writers, and
        `ScopfSolution::read_files` and `write_files` on paths.
        - **Reading follows `evaluation.py`:**
          - rows are keyed by bus number and by (bus, ID), in any order;
          - IDs and labels are compared without quotes or blanks (its `clean_string`), so
            WorstCase's `'1 '` is ID `1`;
          - contingency blocks come in any order;
          - header text isn't checked.
        - **Stricter than `evaluation.py`:** a number must be finite, and an empty line may
          only come at the end. Errors are `GoParse`, with the new `GoFile::Solution1` and
          `Solution2`.
        - **Writing** gives the instance's order, IDs and labels trimmed and unquoted, and
          floats with `{:?}`. A value that isn't finite is refused with the new
          `PowerflowError::WriteFailed`, which also reports I/O errors.
        - **Tests:** `tests/scopf_solution_files_test.rs`:
          - a bit-for-bit round trip, including -0.0, subnormals and 1e300;
          - the exact written layout;
          - the quoted, shuffled layout, with CRLF line endings;
          - each error's file, line and message.
          - Mutation checks: comparing IDs with their quotes, and skipping empty lines
            between blocks, each fail two tests.
        - **At full size** (Offline Network 10 scenario 1: 7,977 buses, 570 generators,
          2,402 contingencies), `solution2.txt` is 20,553,914 lines and 1.2 GB. It round
          trips exactly, writing in 16.7 s and reading in 14.5 s on the development laptop.
          This is fast enough next to the solves, so it isn't optimised.
- [x] **The evaluator:** the base case and each contingency, ported from `evaluation.py`'s
      `eval_base` and `eval_ctg`. It returns a summary (the objective, the cost, the base case
      and contingency penalties, the largest violation of each kind and where it is, and
      feasibility) and each contingency's penalty and violations. Unit tests on hand-built
      instances with penalties computed by hand: each of Table 50's blocks, each kind of soft
      and hard constraint, the projection of `p_gk`, the PV/PQ conditions, and an
      out-of-service element.
      - **Done:** `scopf::evaluation`.
        - **The API:**
          - `evaluate(instance, solution)`, or `Evaluator::new(instance)`, set up once, then
            `evaluate`.
          - `Evaluation` has `run`'s six numbers (objective, cost, penalty, infeasibility,
            and the largest soft and hard violations), plus a `CaseEvaluation` for the base
            case and each contingency. A `CaseEvaluation` is a row of the detail file: its
            weighted penalty, its infeasibility, and the largest `Violation` of each of the
            16 kinds, with its value in p.u. and its row.
          - `evaluate_base`, `evaluate_contingency` and `contingency_real_power` work on one
            part, for S4.
        - **It mirrors `evaluation.py`:**
          - it works in per unit, from the `RawCase`;
          - its arithmetic follows the Python's operations in order, so the cross-check can be
            tight;
          - the largest violation's row is the first of equal ones, as `np.argmax` gives
            it.
        - **Found while porting** (recorded above):
          - participation is by area;
          - Table 50's bounds are block sizes;
          - `c_slack`'s solution zeroes the generator a contingency takes out.
        - **Cost tables:** `evaluation.py` drops a repeated `p`, keeping the first point,
          though our `case.rop` reader already refuses one. A table that isn't piecewise
          linear, has fewer than two distinct points, or has a decreasing `p` is refused with
          `UnsupportedCost`, where `evaluation.py` would assert.
        - **Tests:** `tests/scopf_evaluation_test.rs`, 11 tests on a hand-built four-bus,
          two-area network. They cover:
          - the cost's interpolation and extension;
          - each block, either side of 52 MW;
          - both shunts in the reactive balance;
          - a line's rating on current (R·v);
          - a transformer's rating on power, with its ratio, shift and magnetizing
            susceptance;
          - the contingency ratings;
          - the hard bounds and their tolerance;
          - the projection of `p_gk` onto the participants;
          - both PV/PQ conditions;
          - out-of-service elements;
          - the objective's weights.
          - Four mutation checks each failed one or two tests: every generator
            participating, no contingency ratings, a line rating not scaled by v, and an
            outaged generator keeping its reactive limits.
        - **On the data** (a throwaway probe): `c_slack`'s construction is feasible, with a
          largest hard violation of 0, on one scenario of each network. Its objective runs
          from 2.7e9 to 2.7e11. The full Network 10 scenario, with 2,402 contingencies,
          evaluates in 2.2 s.
- [x] **`c_slack`:** WorstCase's construction, as above, and the score. Tested on a hand-built
      instance: every hard constraint met.
      - **Done:**
        - `ScopfSolution::c_slack(instance)` builds WorstCase's solution, zeroing the generator
          a contingency takes out.
        - `Evaluator::c_slack()` evaluates it.
        - `Evaluation::score(c_slack)` gives F.2's score: `c_slack` if infeasible, otherwise
          `min(objective, c_slack)`.
        - **Tests:** two more in `tests/scopf_evaluation_test.rs`.
          - The construction, with asymmetric reactive ranges and emergency limits tighter
            than the normal ones; every hard constraint is met.
          - `c_slack`'s objective on the four-bus network, worked out by hand, and the
            score's three cases.
          - Mutation checks: not zeroing the outaged generator's reactive output, and a score
            that ignores infeasibility, each fail a test. The first survived until the
            outaged generator's reactive range was made asymmetric, since a symmetric range's
            midpoint is already 0. The same blind spot hid the probe's mistake on Network 07.
- [x] **The baseline** (the base case carried over), from an `AcOpfSolution`.
      - **Done:** `ScopfSolution::carry_over(instance, base)` copies a base case into every
        contingency with `Δ_k = 0`. Like `c_slack`'s construction, it zeroes the generator a
        contingency takes out, since that generator's limits there are 0 and any other value
        would make every generator contingency infeasible. `c_slack` is now `carry_over` of
        its midpoint base case. The baseline is
        `carry_over(instance, OperatingPoint::from_ac_opf(instance, &ac_opf(&instance.case)?)?)`.
        - **Test:** `tests/scopf_evaluation_test.rs` checks the responses, the base case's
          balance and cost, that every contingency is feasible, and that taking line 1–2 out
          strands the cheap generator's output.
        - **On the data** (a throwaway probe, one scenario per network): the baseline is
          feasible on all five, scoring 7.9e6 to 5.0e7 against `c_slack`'s 2.7e9 to 2.7e11.
          Two of the base cases pay penalties of their own:
          - **Network 07 ($37,970/h):** a line at its MVA rating in the OPF is 6.76 MVA over
            Challenge 1's current rating, R·v at 0.9755 p.u. This is S3's soft limits and
            current ratings.
          - **Network 03 ($2,946/h):** the AC OPF returns "Converged" with an absolute
            feasibility residual of 8.9e-3 p.u., 0.14 MW out at bus 487 by its own flows.
            MIPS, as MATPOWER's does, scales feasibility by
            `1 + max(‖x‖∞, ‖z‖∞)`. Here `‖x‖∞` is 2,471, from the piecewise-linear cost
            epigraph variables in $/h, so the residual passes as about 3.6e-6. At Table 50's
            prices, S4's SCOPF needs absolute balance, so this is for S4 and goal 7's solver
            (recorded 2026-12-25; no change made).
- [x] **The cross-check against `evaluation.py`,** local, in a virtual environment with numpy,
      scipy and pandas, with the commands and script recorded here (throwaway, as `data.py`'s
      was). It covers both solutions, on the trimmed lists of all 240 scenarios and the 5 full
      scenarios. It compares the objective, cost, penalties, largest violations and
      feasibility, to a tolerance that allows for pandas's float reading. A planted
      difference must be found.
      - **Done (2026-12-25): the two evaluators agree.**
        - **Our side:** `examples/scopf_evaluate.rs` (kept, for the survey). For one scenario,
          it scores `c_slack` and the baseline. It writes each solution's files and a
          `detail.csv` in the columns of `evaluation.py`'s detail file. With `--trim N`, it
          writes the trimmed `case.con` that both evaluators read.
        - **GO's side:** `evaluation.run` from GOCompetition/Evaluation at `6449d3c`, fetched
          into a work folder outside the repository, under Python 3.10.7 with numpy 1.26.4,
          scipy 1.13.1 and pandas 2.2.3 in a virtual environment. None of its code is committed.
        - **Compared:** the summary (objective, cost and penalty, relative to the larger and 1;
          the largest soft and hard violations, absolutely; feasibility). Also every row of
          the two detail files: each contingency's penalty, cost, running objective,
          feasibility, and the 16 largest violations, value and location.
        - **Trimmed, 240 scenarios × 2 solutions:**

          | | `c_slack` | Baseline |
          |---|---|---|
          | Objective, relative | 2.0e-14 | 2.9e-11 |
          | Cost, relative | 2.7e-15 | 2.6e-15 |
          | Largest soft violation, p.u. | 0 | 8.3e-13 |
          | Largest hard violation, p.u. | 0 | 4.9e-32 |
          | Largest detail difference: money, relative / violation, p.u. | 2.0e-14 / 2.5e-14 | 6.6e-7 / 2.7e-12 |
          | Feasibility or violation locations that differ | none | none |

          Every solution is feasible in both. The baseline's largest money difference,
          6.6e-7 $/h, is on a base-case penalty of $0.0116/h (Real-Time Network 05R-10,
          scenario 8): a residual near zero, where the order of the additions shows. Six of
          the baselines come from an AC OPF that stopped at its iteration limit (bundle 1's
          Network 05 Offline scenario 2 and Real-Time scenario 5; bundle 2's Network 05
          scenarios 6 and 7, Offline and Real-Time). They evaluate alike all the same.
        - **Full, scenario 1 of each of bundle 1's Offline networks** (91 to 3,150
          contingencies), both solutions: objectives within 1.3e-13 relative, violations within
          3.6e-12 p.u., detail rows within 1.4e-7 relative, and nothing else differs. Every
          baseline AC OPF converged. `evaluation.py` took 0.9 to 87 s per solution (Network
          10's baseline the longest), ours 0.007 to 2.8 s.
        - **The comparison finds differences:** our evaluator rebuilt with the penalty's second
          block at 48 MW instead of 50, run through the same scripts on three scenarios
          (Networks 01, 05 and 10, scenario 2): all six objectives differ, by 0.76% to 5.4%.
- [x] **The reference CSV and its test:** `evaluation.py`'s numbers for `c_slack` on the
      trimmed lists, committed with attribution, and a data-gated test that evaluates the same
      solutions and compares.
      - **Done (2026-12-25):** `tests/data/go-c1-evaluation/c_slack_trimmed.csv` (240 rows,
        48 KB) holds `evaluation.run`'s six numbers for each scenario. Its README says where
        they came from and how they were made.
        `tests/go_evaluation_data_test.rs` trims each scenario's list the same way, scores
        `c_slack` with `Evaluator::c_slack`, and compares within 1e-12, relative for money and
        in p.u. for violations. It also checks that the CSV lists every scenario once. It
        catches a 1 $/h change to one objective (4e-10 relative) and a flipped feasibility
        flag, and runs in about 7 s (release).

<details>
<summary>The cross-check's commands and scripts (throwaway)</summary>

```sh
# A work folder outside the repository
mkdir -p <work>/go-eval <work>/xcheck && cd <work>
for f in evaluation.py data.py; do
  gh api "repos/GOCompetition/Evaluation/contents/$f?ref=6449d3c" --jq .content \
      | base64 -d > go-eval/$f
done
python3 -m venv venv-go
./venv-go/bin/pip install numpy==1.26.4 scipy==1.13.1 pandas==2.2.3
# The scripts below saved into <work>/xcheck; then, from the repository:
cargo build --release -p ybus_powerflow --example scopf_evaluate
<work>/xcheck/run_all.sh target/scopf-crosscheck/trimmed trim
B=testdata/go-c1/Challenge_1_Original_Dataset_1_Scenarios/Original_Dataset_Offline_Edition_1
<work>/xcheck/run_all.sh target/scopf-crosscheck/full full \
    $B/Network_{03,01,07,10,05}O-10/scenario_1
<work>/xcheck/reference.sh target/scopf-crosscheck/trimmed \
    ybus_powerflow/tests/data/go-c1-evaluation/c_slack_trimmed.csv
```

`run_go.py`:

```python
"""Runs GO's evaluation.py (GOCompetition/Evaluation at 6449d3c) on one solution, for ybus's
phase S2 cross-check. Usage: run_go.py <go-eval-dir> <scenario-dir> <con> <solution-dir> <detail-out>
Prints: objective,cost,penalty,max_obj_viol,max_nonobj_viol,infeas,seconds"""
import configparser, contextlib, os, sys, time

go, scenario, con, solution, detail = sys.argv[1:6]
sys.path.insert(0, go)
import evaluation  # noqa: E402

network = os.path.dirname(os.path.abspath(scenario))
ini = configparser.ConfigParser()
ini.read(os.path.join(network, 'inputfiles.ini'))
where = {k.upper(): v.strip() for k, v in ini['INPUTS'].items()}
path = lambda key, name: os.path.join(scenario if where[key] == 'x' else network, name)
started = time.time()
with open(os.devnull, 'w') as quiet, contextlib.redirect_stdout(quiet):
    result = evaluation.run(
        path('RAW', 'case.raw'), path('ROP', 'case.rop'), con, path('INL', 'case.inl'),
        os.path.join(solution, 'solution1.txt'), os.path.join(solution, 'solution2.txt'),
        os.path.join(solution, 'go-summary.csv'), detail)
obj, cost, penalty, max_obj, max_nonobj, infeas = result
print(','.join(repr(float(x)) for x in (obj, cost, penalty, max_obj, max_nonobj)) + ',%d,%.3f' % (int(infeas), time.time() - started))
```

`compare.py`:

```python
"""Compares ybus's scopf_evaluate output with GO's evaluation.py on one solution.
Usage: compare.py <ours-summary-row> <go-summary-row> <ours-detail> <go-detail>
Prints one CSV row: summary diffs, then detail diffs and location mismatches."""
import ast, csv, sys

ours_row, go_row, ours_detail, go_detail = sys.argv[1:5]
o = ours_row.split(',')
g = go_row.split(',')
# ours: scenario,solution,contingencies,objective,cost,penalty,infeasible,max_soft,max_hard,...
# go: objective,cost,penalty,max_obj_viol,max_nonobj_viol,infeas,seconds
rel = lambda a, b: abs(a - b) / max(abs(a), abs(b), 1.0)
summary = [rel(float(o[3]), float(g[0])), rel(float(o[4]), float(g[1])), rel(float(o[5]), float(g[2])),
           abs(float(o[7]) - float(g[3])), abs(float(o[8]) - float(g[4]))]
infeas_match = int(o[6]) == int(g[5])

def key(text):
    text = text.strip()
    if not text:
        return ''
    if text.startswith('('):
        parts = ast.literal_eval(text)
    else:
        parts = text.split('/')
    return '/'.join(str(p).replace("'", '').replace(' ', '') for p in parts)

def rows(path):
    with open(path) as f:
        return {r['ctg']: r for r in csv.DictReader(f)}

ours, go = rows(ours_detail), rows(go_detail)
assert ours.keys() == go.keys(), (len(ours), len(go))
money = ['pen', 'cost', 'obj']
pu = [c for c in next(iter(ours.values())) if c.endswith('-val')]
max_money = max_pu = 0.0
infeas_rows = 0
idx_real = idx_tie = 0
worst = ''
for label, a in ours.items():
    b = go[label]
    infeas_rows += a['infeas'] != b['infeas']
    for c in money:
        d = rel(float(a[c]), float(b[c]))
        if d > max_money:
            max_money, worst = d, '%s %s' % (label or 'base', c)
    for c in pu:
        va, vb = float(a[c]), float(b[c])
        max_pu = max(max_pu, abs(va - vb))
        i = c.replace('-val', '-idx')
        if key(a[i]) != key(b[i]):
            # a tie within the values' agreement, or a real difference
            if abs(va - vb) <= 1e-12:
                idx_tie += 1
            else:
                idx_real += 1
print('%d,%.3e,%.3e,%.3e,%.3e,%.3e,%d,%d,%.3e,%.3e,%d,%d,%s' % (
    len(ours) - 1, *summary, int(infeas_match), infeas_rows, max_money, max_pu, idx_tie, idx_real, worst))
```

`run_all.sh`:

```sh
#!/bin/bash
# Phase S2's cross-check: every scenario on a trimmed contingency list (or the scenarios given),
# ybus's scopf_evaluate against GO's evaluation.py, for c_slack and the baseline.
# Usage: run_all.sh <out-root> <trim|full> [scenario...]
set -u
J=<work>
ROOT=$1; MODE=$2; shift 2
cd <repository>
mkdir -p "$ROOT"
RESULTS=$ROOT/results.csv
echo "scenario,solution,ctgs,obj_rel,cost_rel,pen_rel,max_soft_abs,max_hard_abs,infeas_match,infeas_rows,detail_money_rel,detail_pu_abs,idx_ties,idx_real,worst,ours_eval_s,go_s,opf_status" > "$RESULTS"
if [ $# -eq 0 ]; then set -- $(find testdata/go-c1 -type d -name 'scenario_*' | sort); fi
for S in "$@"; do
  ID=$(echo "$S" | sed 's|testdata/go-c1/||; s|/|_|g')
  O=$ROOT/$ID
  if [ "$MODE" = trim ]; then
    ./target/release/examples/scopf_evaluate "$S" "$O" --trim 20 > "$O.ours" 2> "$O.err" || { echo "$S,ours-failed" >> "$RESULTS"; continue; }
    CON=$O/case.con
  else
    ./target/release/examples/scopf_evaluate "$S" "$O" > "$O.ours" 2> "$O.err" || { echo "$S,ours-failed" >> "$RESULTS"; continue; }
    CON=$(python3 -I -c "
import configparser,os,sys
s=sys.argv[1]; n=os.path.dirname(os.path.abspath(s)); c=configparser.ConfigParser(); c.read(os.path.join(n,'inputfiles.ini'))
w={k.upper():v.strip() for k,v in c['INPUTS'].items()}; print(os.path.join(s if w['CON']=='x' else n,'case.con'))" "$S")
  fi
  for K in c_slack baseline; do
    G=$($J/venv-go/bin/python -I $J/xcheck/run_go.py $J/go-eval "$S" "$CON" "$O/$K" "$O/$K/go-detail.csv" 2>> "$O.err") || { echo "$S,$K,go-failed" >> "$RESULTS"; continue; }
    OURS=$(grep ",$K," "$O.ours")
    C=$(python3 -I $J/xcheck/compare.py "$OURS" "$G" "$O/$K/detail.csv" "$O/$K/go-detail.csv" 2>> "$O.err") || C="compare-failed"
    echo "$S,$K,$C,$(echo "$OURS" | cut -d, -f14),$(echo "$G" | cut -d, -f7),$(echo "$OURS" | cut -d, -f12)" >> "$RESULTS"
    if [ "$MODE" = full ]; then rm -f "$O/$K/solution2.txt"; fi
  done
done
echo done >> "$ROOT/finished"
```

`reference.sh`:

```sh
#!/bin/bash
# The reference CSV: evaluation.py's numbers for every scenario's c_slack solution on its trimmed
# list, from the cross-check's files. Usage: reference.sh <trimmed-root> <out.csv>
set -eu
J=<work>
ROOT=$1; OUT=$2
cd <repository>
echo "scenario,contingencies,objective,cost,penalty,max_soft_violation,max_hard_violation,infeasible" > "$OUT"
for S in $(find testdata/go-c1 -type d -name 'scenario_*' | sort); do
  ID=$(echo "$S" | sed 's|testdata/go-c1/||; s|/|_|g')
  O=$ROOT/$ID
  G=$($J/venv-go/bin/python -I $J/xcheck/run_go.py $J/go-eval "$S" "$O/case.con" "$O/c_slack" "$J/xcheck/ref-detail.csv")
  N=$(grep -c '^CONTINGENCY' "$O/case.con")
  echo "$G" | awk -F, -v s="${S#testdata/go-c1/}" -v n="$N" '{print s "," n "," $1 "," $2 "," $3 "," $4 "," $5 "," $6}' >> "$OUT"
done
```

</details>

- [x] **Write the survey's bar,** before the survey runs. Written 2026-12-25 with the
      maintainer, after the cross-check's runs: no solution infeasible in either evaluator on
      the 480 trimmed runs; at most 2.8 s an evaluation on the full scenarios (Network 10);
      six Network 05 baselines from an AC OPF at its iteration limit.

      **The bar.** `scripts/benchmark-scopf.sh` on all 240 scenarios. Each scenario runs in
      its own process, `scopf_evaluate --no-files`, limited to 3600 s and 10 GiB. It scores
      `c_slack` and the baseline on every contingency, with the AC OPF's defaults (fall-back
      on). Items 1 to 3 are hard: a miss goes to the maintainer before anything else is done,
      and the bar changes only with them. Items 4 to 6 are recorded, and each failure in them is
      diagnosed.
      1. **Every scenario is scored:** both solutions, every contingency, all 240 scenarios,
         within the limits. An AC OPF that returns an error leaves the baseline scored as
         `c_slack`, the competition's rule, and is diagnosed under item 4.
      2. **`c_slack` is feasible everywhere:** its largest hard violation is at most 1e-4 p.u.
         on all 240.
      3. **The port still scores as `evaluation.py` did:** the script first runs
         `go_evaluation_data_test` with `YBUS_REQUIRE_CASES=1`, and stops if it fails.
      4. **The baseline,** per scenario: its feasibility, its score against `c_slack`'s, how its
         objective splits (cost, base case penalty, contingency penalties), and the AC OPF's
         status, iterations and any fall-back. It's expected to be feasible wherever its base
         case is within its limits, since a contingency keeps the base case's voltages and
         reactive outputs; any infeasible one is diagnosed.
      5. **Base case penalties over $1/h,** each put down to its cause:
         - current ratings, S3's (Network 07's in the probe): a flow violation where the OPF
           holds the MVA rating;
         - the AC OPF's balance residual, for S4 and goal 7 (Network 03's): a balance
           violation;
         - anything else.
      6. **Times:** reading, the AC OPF and each evaluation, and peak memory. Recorded, not
         targeted, as S0 decided.
- [x] **The survey:** run, and recorded in `docs/benchmarks/` against the bar, with the
      CHANGELOG entry.
      - **Done (2026-12-25), the bar met**
        ([`scopf-s2-evaluation-2026-12-25.md`](benchmarks/scopf-s2-evaluation-2026-12-25.md)):
        - **Items 1 to 3:**
          - all 480 solutions are scored on every contingency, within the limits;
          - `c_slack`'s largest hard violation is 0 in all 240;
          - the data test passed first.
        - **The baseline:** feasible in all 240, with no infeasible contingency, and scoring
          7.8e-5 to 1.4e-2 of `c_slack`. Its AC OPF matches S1's survey: the same iterations
          and fall-backs, and the same 6 Network 05 failures.
        - **Base case penalties over $1/h:** 146, every one put down to a cause.
          - 121 are current ratings, for S3. A line the OPF holds at its MVA rating is over
            `R·v`; the largest is 26.8 MVA, on Network 10.
          - 25 are balance residuals. 6 are the Network 05 base cases at the iteration limit.
            19 are "converged" ones, Network 03's above all, whose residual passes MIPS's
            scaled feasibility test. These are for S4 and goal 7.
        - **Times:** an evaluation at most 2.3 s; the AC OPFs 26 min of the 28-min run.

## Phase S3: Soft limits and current ratings

**Complete (2026-12-25):** current ratings and soft limits are in the AC OPF, and the survey
met its bar ([`scopf-s3-soft-limits-2026-12-25.md`](benchmarks/scopf-s3-soft-limits-2026-12-25.md)).
The soft limits' robustness is goal 7's (item 8).

Planned 2026-12-25. The base case's pieces of the formulation that the AC OPF lacks, as options
of the existing model, so that Challenge 1's problem with no contingencies is solved as it is
scored. S2's survey measured what they cost
([`scopf-s2-evaluation-2026-12-25.md`](benchmarks/scopf-s2-evaluation-2026-12-25.md)):
- **Current ratings:** a line's flow is limited to `|S| ≤ R·v` at each end, a transformer's to
  `|S| ≤ R`, where our OPF limits both to `R`. They caused 121 of the 146
  base case penalties over $1/h, up to 26.8 MVA over.
- **Soft limits:** each bus's real and reactive balance and each branch's flow may be violated,
  at a price (Table 50): blocks of 2 MW at $1000/MW, 50 MW at $5000/MW, then $1e6/MW, by bus
  and by branch, weighted by δ = 1/2 in the base case. A branch's violation is the larger of
  its two ends'. Our OPF holds them hard, so Network 05's 6 failures fail instead of paying.

**How others do it** (read 2026-12-25):
- **MATPOWER's `toggle_softlims`** (8.1, `lib/toggle_softlims.m`) softens each kind of limit
  separately (`VMIN`, `VMAX`, `RATE_A`, `PMIN` and the rest), with a bounded slack per limit and a
  linear cost. A branch's slack is shared by both ends: `|S|² − (R + s)² ≤ 0`. It has no soft
  power balance. Costs with breakpoints are listed as future work. Its `opf.flow_lim = 'I'`
  limits current, `|I| ≤ R`, which is `|S| ≤ R·v`, but only for a whole case.
- **LANL's PowerModelsSecurityConstrained.jl,** written for Challenge 1 (`src/prob/opf.jl`,
  `src/core/constraint.jl`): its "cheap" OPF gives each branch one slack, `p² + q² ≤ (R +
  s)²`, at 5e5 $/p.u., "a conservative linear approximation" of Table 50. It holds the power
  balance hard, and uses MVA ratings for Challenge 1 (current ratings only in its Challenge 2
  code).
- **PowerModels** carries an optional current rating per branch, `c_rating_a`, beside the MVA
  one, `rate_a`, and limits whichever a branch has.

**Decisions** (decided with the maintainer, 2026-12-25):
- [x] **How slacks enter the model.** Decided: Challenge 1's own form. Each soft constraint has
      one bounded slack per block and direction, with that block's linear price, so the
      OPF's penalty is the evaluator's exactly. It is MATPOWER's soft-limit mechanism with
      several blocks. On Network 10 (7,977 buses, 11,593 branches) that's about 130k bounded
      variables, each in a single row, beside about 19k today. The alternatives were one slack
      per direction priced by an epigraph helper, reusing the piecewise-linear cost machinery
      (exact too, with half the variables but a row per block), and one linear price per
      limit, as MATPOWER and PowerModelsSecurityConstrained do (smallest, but a different
      objective from the score).
- [x] **The options' shape, and the default.** Decided: one setting per kind (real balance,
      reactive balance, flows), each with its blocks and prices, all off by default, so MIPS
      stays MATPOWER's bit for bit. It follows MATPOWER's per-limit `softlims`. A
      `GoInstance` helper turns on Challenge 1's, weighted by δ. The alternatives were one
      switch for all of them, and turning them on for cases read from GO data, which would
      change the model by the case's origin.
- [x] **How a current rating is held.** Decided: a rating kind on each `Branch`, apparent
      power (the default, MATPOWER's) or current, saying how `rate_a_mva` is read. The GO
      converter makes lines current and transformers apparent power, and MATPOWER files read
      as before. A new field of `Branch` is a breaking change, which 0.6.0 already is. The
      alternatives were current ratings in fields of their own beside the MVA ones, as
      PowerModels has them, and one setting for the case with overrides per branch, as
      MATPOWER's `opf.flow_lim` is, which would make the options hold per-branch data.
- [x] **Which OPFs.** Decided: the AC OPF only. S5's DC SCOPF adds the DC OPF's soft flow
      limits when it needs them; in DC, a current rating is the MVA one, since `v` is 1. The
      alternative was both now.

**Settled by the scope:**
- **The base case only:** its ratings are `RATE_A`. The contingencies' `RATE_C` is S4's.
- **The forms:** a current limit is `|S|² ≤ R²·v²` and its soft form `|S|² ≤ (R·v + s)²`, as
  PowerModelsSecurityConstrained writes Challenge 2's. An apparent power limit's soft form is
  `|S|² ≤ (R + s)²`, as MATPOWER's. Both use the `|S|²` the model already computes. A branch's
  slack is shared by its two ends, so it prices the larger, as the evaluator does. A bus's
  balance has a slack per block in each direction, for real and reactive power. In per unit,
  a block's size is divided by the base and its price multiplied by it.
- **S2's balance residual:** a "converged" AC OPF can leave its balance a few 1e-3 p.u. out,
  since MIPS scales its feasibility test by the cost helpers' size. Soft balance doesn't
  change that, since the residual is in the equality itself, not in its slacks. S3's survey
  measures it, and the fix stays S4's and goal 7's.

**The items:**
- [x] **The rating kind** on `Branch`: apparent power by default, current from the GO converter
      for lines. The readers and writers keep it where their formats can. A MATPOWER file
      can't hold it, so what its writer does with a current rating is settled in this item.
      - **Done:** `Branch::rating_kind`, a `RatingKind`: `ApparentPower` (the default) or
        `Current`, `#[non_exhaustive]`. The MATPOWER reader gives `ApparentPower`. The GO
        converter gives lines `Current` and transformers `ApparentPower`.
      - **No writer to settle:** the crate writes no MATPOWER files, and the C interface reads
        and sets branches by column without building them, so neither needed a change. A
        column for it can come when the C interface gains the soft limits.
      - **Tests:** the GO fixture's branches (`go_case_test`), and a MATPOWER file's
        (`data_model_test`). Setting lines to `ApparentPower` in the converter fails the
        first.
- [x] **Current ratings in the AC OPF,** hard: `|S|² ≤ R²·v²` at each end, with its Jacobian
      and Hessian terms. A case with no current rating solves bit for bit as before. Checked by
      hand-worked derivatives and finite differences. MATPOWER's `opf.flow_lim = 'I'` is the
      same limit for a whole case, so a reference run with it agrees at the optimum within the
      solvers' tolerance.
      - **Done:** a current-rated end's limit is `|S|² − R²·Vm²`. It adds `−2R²·Vm` to the
        Jacobian at the end's own magnitude, and `−2R²·μ` to the Hessian's diagonal there,
        both as extra triplets summed into the existing assemblies, as the switched shunts'
        are. A case with none adds none, so the committed MATPOWER comparisons still match
        iteration for iteration. A kept model refuses a case whose current-rated branches
        differ (`rating_kind`). `mu_sf` and `mu_st` stay the objective's sensitivity per MVA
        of rating, `2μR·Vm²/base`, which is MATPOWER's `MU_SF` under `'I'`: our limit is its
        `|I|² − R²` times `Vm²`, so our `μ` is its divided by `Vm²`.
      - **Tests:**
        - Finite differences of the limits, their Jacobian and the Hessian, with one branch
          rated each way. The planned Hessian equals the direct one, bit for bit. A sign
          flipped in the Jacobian, or the Hessian term dropped from either path, fails them.
        - **Against MATPOWER:** a new committed reference run, `case30_opf_current_*`
          (`runopf` with `opf.flow_lim = 'I'`, Octave 6.4.0), the committed case where it
          binds (branch 10). The objective agrees within 1.2e-8 relative, voltages within
          9.5e-5 p.u., and branch 10's price summed over its ends within 8.8e-4 $/MVA.
          Its ends carry almost the same current, so the two limits are nearly one
          constraint, and the solvers split its price differently (2.21 at each end in
          MATPOWER's, 1.17 and 3.25 here). An OPF that ignores current ratings fails it.
        - A kept model refuses a change of rating kind (`opf_model_test`).
      - **On GO cases,** lines are now current-rated, so their AC results change. The
        evaluator test's baseline no longer binds line 1–2 (1.06 p.u. lets it carry 53 MVA),
        and its bounds on the base case's balance and cost were tighter than MIPS guarantees.
        They are now the OPF's own feasibility residual (4.7e-6 p.u.) and 1e-6 of the cost
        (the gap, 2.3e-4 $/h, is its complementarity residual).
Items 3 to 6 were done together, in one commit: the options do nothing without the slacks,
and the slacks can't be tested end to end without the reports.

- [x] **The soft limit options:** per kind, with blocks and prices, off by default. Whether
      `AcOpfOptions` stays `Copy` (a fixed number of blocks) or holds the blocks in a `Vec`
      is settled here.
      - **Done:** `AcOpfOptions::soft_limits`, a `SoftLimits` with an `Option<Penalty>` for
        each kind (`p_balance`, `q_balance`, `flow`), all `None` by default. A `Penalty` is
        its blocks, `(size, price)` in MW, MVAr or MVA and $/h per unit, checked by
        `Penalty::new`: at least one, sizes positive, only the last unbounded, prices finite,
        non-negative and never falling. Never falling makes the penalty convex, so filling
        the cheapest block first, as the evaluator does, is the OPF's optimum too.
        `Penalty::cost` is the evaluator's sum over blocks.
      - **Settled: a `Vec`.** Table 50 has three blocks, but nothing else fixes the number,
        and `AcOpfOptions` was only ever passed by reference: two places copied it, the C
        interface and one example, and now clone it. It's a breaking change, as 0.6.0
        already is.
      - **A kept model** is built for each kind's number of blocks, which fixes its slacks.
        A solve with another number of any kind is refused (`OptionsMismatch`,
        `"soft_limits"`). The sizes and prices are values, read on each solve.
- [x] **Soft flow limits:** a slack per block for each limited branch, shared by its two ends,
      in both rating kinds.
      - **Done:** with `σ` a branch's slacks' sum, each end's limit is `|S|² − (r + σ)²`, `r`
        being `R`, or `R·Vm` at that end under a current rating. The Jacobian adds
        `−2(r + σ)` by each slack, and `−2Rσ` by a current-rated end's magnitude. The
        Hessian adds `−2(μf + μt)` across every pair of a branch's slacks, and `−2Rμ` across
        a current-rated end's magnitude and its slacks. `mu_sf` and `mu_st` become
        `2μ·w(R·w + σ)` per MVA (`w` 1 or `Vm`), the rating's worth with its slack, so that
        when a slack is inside a block, the branch's two prices sum to that block's.
      - **The slacks start at 0,** where the limit is met, as a hard OPF starts, not at
        `nlpopf_solver`'s interior point, which MATPOWER's `toggle_softlims` slacks would
        get: the middle of a bounded block, and 1 p.u. into an unbounded one. Measured on
        case30, the start at 0 took 14 and 12 iterations where the interior point took 23
        and 20 (priced above and below the limit's worth), and was closer to the hard
        optimum (3.7e-8 of the objective to 1.2e-7). On case30 with twice its load, though,
        MIPS fails from 0 (59 iterations) and the predictor-corrector fall-back converges,
        in 31, where MIPS converges from the interior point, in 45. On GO data neither start
        is enough: see "Soft limits on the GO data" under item 8.
- [x] **Soft balance:** a slack per block and direction for each bus's real and reactive
      balance.
      - **Done:** each bus's balance adds its surplus's slacks and subtracts its shortfall's,
        so that its injection less its withdrawal is `σ⁺ − σ⁻`, as Challenge 1 writes it.
        Constant Jacobian entries, and nothing in the Hessian.
- [x] **The solution reports them:** each bus's real and reactive imbalance and each branch's
      overload, as the slacks hold them, and the penalty beside the generation cost.
      - **Done:** `AcOpfSolution::p_imbalance_mw` and `q_imbalance_mvar` (injection less
        withdrawal, `σ⁺ − σ⁻`), `overload_mva` (a branch's `σ`) and `penalty` (each slack
        at its price, which `objective` includes).
- **Tests of items 3 to 6:**
  - **The derivatives:** on the 4-bus unit-test case with every kind soft (3, 2 and 3 blocks)
    and one branch current-rated: the objective, balances and limits against the hard
    problem's plus the slacks; finite differences of every Jacobian and Hessian column; the
    planned Hessian equal to the direct one, bit for bit. Mutations caught: a balance sign
    flipped, the to end's multiplier dropped from the slacks' Hessian, the current-rated
    slack term dropped from the Jacobian, the to end's magnitude used for the from end's,
    and the penalty's gradient dropped.
  - **`Penalty`:** its cost and every refusal.
  - **On case30** (`opf_soft_limits_test`):
    - Priced above its worth, at 10 times the binding branch's price, a flow limit holds:
      the objective within 3.7e-8 of the hard OPF's, every slack under 1.6e-10 MVA.
    - Priced at a quarter of it, branch 10 is overloaded by 1.54 MVA. Its slack equals its
      overload within 5.1e-7 MVA, its prices sum to the block's within 1e-6 relative, and
      no other branch exceeds its slack.
    - With a real balance block of 2 MW at 1 $/MW, cheaper than every bus's price, each bus
      takes it. The imbalances agree with the solution's flows, generation, loads and shunts
      within 8.9e-8, and the penalty with the blocks' cost within 2.3e-4 $/h, the slacks
      sitting a little above 0 both ways.
    - With twice its load (378 MW against 335 MW of generation), the hard OPF fails. At
      Table 50's prices, every kind soft, the OPF converges (by its fall-back, above),
      supplying 61.2 MW from outside the network, with 19.3 MVAr and 45 MVA of overload, and
      its penalty is `Penalty::cost`'s within 1e-6.
    - A model built for 3 flow blocks refuses hard options and one block, solves with other
      sizes and prices bit for bit as a new model does, and a hard model refuses soft
      options.
    - A warm start maps the slacks by their bus, direction, branch and block: a model's own
      solution onto itself exactly, and a hard model's onto a soft one with the slacks at 0.
  - **Off, nothing changes:** every committed MATPOWER comparison still matches, iteration
    for iteration.
- [x] **Challenge 1's options from a `GoInstance`:** Table 50's blocks and prices at δ = 1/2,
      every kind on.
      - **Done:** `scopf::evaluation::base_case_soft_limits()`, beside the evaluator's
        `PENALTY_BLOCKS_MVA`, `PENALTY_PRICES` and `BASE_CASE_WEIGHT`, which it's built from,
        so the two can't drift apart. A function rather than a `GoInstance` method: Table 50
        is the same for every instance.
- [x] **The OPF's penalty is the evaluator's:** on the hand-built test network, and on the data
      (data-gated), the OPF's reported penalty matches `Evaluator::evaluate_base`'s for its
      own base case, apart from the balance residual, which is reported.
      - **The hand-built network, done** (`scopf_evaluation_test`): with 300 MW at bus 2,
        past what can reach it, the hard OPF fails. With Challenge 1's soft limits it takes
        2 MVA (the first block) on line 1–2 and on the transformer, and 41.03 MW of
        imbalance at bus 2. Its penalty is the evaluator's within 9.3e-6 $/h of $100,570,
        each overload and the imbalance are the evaluator's violations within 1e-9, and its
        objective is the evaluator's cost plus penalty within as much. MIPS fails on it
        (NumericalFailure, 17 iterations), and the predictor-corrector converges, in 12.
      - **Soft limits on the GO data (2026-12-25), the item's open half.** With
        `base_case_soft_limits()`, on bundle 1's offline Network 01 scenario 1 and Network
        05 scenario 2. Their hard OPFs converge with MIPS, in 31 and 56 iterations. (Network
        05 scenario 2 had stopped at MaxIterations in S2's survey; its lines' current
        ratings, item 2, are the difference.)
        - With soft limits, MIPS fails on both (NumericalFailure, 85 and 28 iterations). The
          fall-back converges on Network 01, and stops at its 150 iterations on Network 05.
        - Each kind alone: soft flows fail MIPS on both, the fall-back converging. Soft
          balances alone pass on Network 01 and fail both solvers on Network 05. Two blocks
          capped at $2500/MW fail too, so the $5e5 third block isn't the whole cause.
        - **The flows: MIPS's bounds.** MIPS writes each variable bound as an inequality row
          with a slack `z` started at `max(z0, −h)`, `z0` = 1. A soft limit slack started at
          its bound of 0 has its row 1 p.u. off, so the iterates may take it below 0 until
          that closes. There, the objective falls by its price, and below `−r` the squared
          form `(r + σ)²` loosens the limit again. Nothing else holds a soft limit slack:
          the generators' outputs and the cost helpers are held by their costs and
          constraints, not by a bound alone. The penalty at Network 01's failure was −1.2e10.
          Started where every slack's bound rows are met exactly (MATPOWER's interior start,
          with `z0` = 0.01, as a diagnostic only, since `z0` is every row's), soft flows
          converge with MIPS alone on both networks, in 97 and 73 iterations.
        - **The balances: the prices' scale.** With exact bound rows, soft balances still
          fail on Network 05 (NumericalFailure, 13 iterations real, 22 reactive), with
          Newton steps of 1e5 to 5e6 p.u. cut to 1e-4 of that. MIPS starts each bound row's
          multiplier at about 1 in its scaled units (`cost_mult` 1e-4), where the
          generation's prices are near 1 too, but Table 50's are 5, 25 and 5000 per p.u.
          A bus's surplus and shortfall rising together change no constraint, so that
          direction has only the barrier's curvature, which is small away from the bounds:
          Newton asks for a step of thousands of p.u. along it, and the fraction-to-boundary
          rule cuts it to nothing.
        - [x] **Decided** with the maintainer (2026-12-25): **deferred to goal 7.** The soft
          limits stay as they are, exact; S3's survey runs them with the fall-back and records
          the failures; and robustness waits for goal 7's solver
          (`LongTermGoals.md`, where the finding is recorded). The alternatives were scaling
          each slack in the OPF so that MIPS's own start meets its bound rows exactly with
          multipliers near its price (untried), and a cold start in the solvers that sets
          chosen bound rows' slacks and multipliers, as Ipopt's `bound_push` does.
        - **So the data check is** Network 01 scenario 1 (`go_opf_data_test`), where the
          fall-back converges: the OPF's penalty is the evaluator's, apart from the balance
          residual. Network 05 is left to the survey.
      - **The data, done** (`go_opf_data_test`): on Network 01 scenario 1, which needs no
        violation, every slack is under 1e-10 and the OPF's penalty 2.6e-4 $/h. The
        evaluator's is 0.028 $/h, all of it the balance residual it measures (1.8e-7 p.u.),
        within that residual's price at the first block at every bus, 4.6 $/h.
- [x] **The survey's bar,** written before it runs. Written 2026-12-25 with the maintainer,
      after item 8's finding that soft limits make MIPS fail on GO data (deferred to goal 7),
      and a trial on Network 01 scenario 1.

      **The bar.** `scripts/benchmark-scopf.sh` on all 240 scenarios, as S2's: each scenario in
      its own process, `scopf_evaluate --no-files --soft`, limited to 3600 s and 10 GiB, the
      fall-back on. It scores three solutions on every contingency: `c_slack`; the baseline, the
      AC OPF's defaults (now with current ratings) carried over; and the soft baseline, the same
      with `base_case_soft_limits()`. Items 1 and 2 are hard: a miss goes to the maintainer
      before anything else is done, and the bar changes only with them. Items 3 to 6 are
      recorded, and each failure in them is diagnosed.
      1. **Every scenario is scored:** all three solutions, every contingency, all 240
         scenarios, within the limits. An AC OPF that returns an error leaves its solution
         scored as `c_slack`, the competition's rule, and is diagnosed under item 3 or 4.
      2. **The checks still hold:** the script first runs `go_evaluation_data_test` and
         `go_opf_data_test` (with item 8's soft check) with `YBUS_REQUIRE_CASES=1`, and stops
         if either fails.
      3. **The baseline against S2's:** the AC OPF's status, iterations and fall-backs, and its
         score. Each base case penalty over $1/h put down to its cause: no current-rating ones
         are expected (S2 had 121, up to 26.8 MVA), the balance residuals as before, and
         anything else is diagnosed. Network 05's 6 failures are followed up (scenario 2's
         hard OPF now converges).
      4. **The soft baseline,** per scenario: how it solved (MIPS converged, MIPS failed and
         the fall-back converged, or both failed), its iterations and time, the OPF's penalty
         against the evaluator's base case penalty (a gap put down to the balance residual,
         or diagnosed), and its score against the baseline's and `c_slack`'s. Failures are
         expected, since their fix is goal 7's: they're counted and categorised, not fixed.
      5. **The balance residual:** each converged OPF's largest base case imbalance, in both
         baselines, as S2 measured it.
      6. **Times and peak memory,** recorded, not targeted.

      No hard item judges the baseline's quality: a "converged" MIPS can exceed a flow limit
      by its scaled feasibility residual (Network 03's kind), so the current ratings' effect
      is recorded under item 3, not required.
- [x] **The survey:** run, and recorded in `docs/benchmarks/` against the bar, with the
      CHANGELOG entry.
      - **Done (2026-12-25), the bar met**
        ([`scopf-s3-soft-limits-2026-12-25.md`](benchmarks/scopf-s3-soft-limits-2026-12-25.md)):
        - **Items 1 and 2:** all 720 solutions scored on every contingency, within the
          limits, with no OPF error; both data tests passed first.
        - **The baseline:** every one feasible, scoring at most 1.3e-2 of `c_slack`. Base case
          penalties over $1/h fall from S2's 146 to 69, none a current rating's: Network
          03's 60 balance residuals (MIPS's scaled feasibility test, S4's and goal 7's),
          Network 05's 6 and Network 07's 3. 235 OPFs converge (S2: 234). Of S2's 6
          Network 05 failures, 4 now converge and 2 don't, and 3 others now fail.
        - **The soft baseline:** MIPS converges on none of the 240; the fall-back on 205,
          all but 35 of Network 05's 40. None of the 205 needs a violation (OPF penalty
          under $1/h). The evaluator's penalty is the higher by over $1/h in 99, all the
          balance residual (Network 03's, and the fall-back's on Network 07). Deferred to
          goal 7, as decided under item 8.
        - **Times:** the run 2 h 13 min; the soft OPFs 3.1 times the baseline's.

## Phase S4: The contingency response

**Complete (2026-12-25):** each contingency's response by a power flow, with a distributed
slack and two-way voltage control, and the survey met its bar
([`scopf-s4-responses-2026-12-25.md`](benchmarks/scopf-s4-responses-2026-12-25.md)).

Planned 2026-12-25. One contingency's response to a given base case, the problem behind
`solution2.txt`: its voltages, angles, reactive outputs, shunts and `Δ_k`, with the base case
fixed. Each contingency is independent given the base case, so they run in parallel. S2's
baseline carries the base case over with no response, so the real power a contingency takes
out goes unbalanced, and its contingencies' penalties are most of its score
([`scopf-s2-evaluation-2026-12-25.md`](benchmarks/scopf-s2-evaluation-2026-12-25.md)). The
evaluator scores a response as it is: S2's `evaluate_contingency` and `contingency_real_power`
(the projection of 86) are its parts.

**How others do it** (read 2026-12-25): LANL's PowerModelsSecurityConstrained.jl, written for
Challenge 1 (`src/prob/contingency-stage.jl`), solves each contingency by a power flow, not an
OPF:
- **The real power response:** `apply_c1_pg_response!` finds `Δ_k` by water-filling. Each
  pass adds the shortfall over the participating generators' total factor, and a generator
  whose `p_g + α_g·Δ_k` passes a limit is held at it and leaves the total. In the power flow,
  a free participating generator's output is `p_g + α_g·Δ_k`, with `Δ_k` a variable.
- **The reactive response:** `run_c1_fixpoint_pf_pvpq!` solves, then switches and solves again
  while anything switches. A bus whose generators reach a reactive limit lets its voltage go,
  with their outputs held at the limit. A bus whose voltage is free and whose generators come
  back inside their limits holds its voltage again, checked against the base case's voltage as
  (93 to 95) require. A cycle is stopped by comparing the last `Δ_k`s.
- **Its fall-back:** if a voltage or reactive bound is still broken by more than 1e-4, it
  solves an AC OPF (`run_c1_fixpoint_opf!`) that pays 5e5 per p.u. of reactive and 1e7 per
  p.u. of voltage overrun, not Table 50's prices.

What the AC power flow lacks for this: it has one slack bus, and its `ReactiveLimits`, as
MATPOWER's `enforce_q_lims`, only switches a bus from PV to PQ, never back.

**Decisions** (decided with the maintainer, 2026-12-25):
- [x] **How a contingency is solved.** Decided: by an AC power flow, as
      PowerModelsSecurityConstrained does. Newton's method solves for the voltages and `Δ_k`.
      `Δ_k` is spread over the participating generators by their factors and projected onto
      their limits (86) by holding each one that passes a limit at it. Voltage control
      switches both ways at reactive limits (93 to 95). Switched shunts stay at the base
      case's values. It is fast, and reuses the AC power flow, which gains a distributed
      slack and the two-way switching. The alternatives were an AC OPF for each contingency
      (`Δ_k` a variable, shunts free, the penalty minimised, the complementarity relaxed),
      closer to optimal but needing S3's soft limits, which MIPS can't solve yet, and a
      degenerate complementarity; and both, with PowerModelsSecurityConstrained's
      fall-back OPF built now.
- [x] **The fall-back.** Decided: where the power flow fails, or ends breaking a hard bound
      (a voltage outside EVLO and EVHI, by the evaluator's tolerance), the response is S2's
      carried-over base case, which S2's survey found feasible in every contingency. The
      survey counts each kind. An OPF fall-back waits for S6 or goal 7, once soft limits solve
      reliably. The alternative was PowerModelsSecurityConstrained's penalty OPF now.
- [x] **The warm-start prerequisite.** Decided: not needed. Newton's method starts from the
      base case, as PowerModelsSecurityConstrained's does, so the interior-point warm starts'
      failures don't arise. `OptimizationChecklist.md`'s follow-up stays open, for S6's OPFs.
      The alternative was landing it first.
- [x] **The base case's balance residual.** Decided: deferred to S6 and goal 7. A power flow
      response balances itself, so the residual is only in the base case's own penalty, which
      is S6's. S4's survey records it again. The alternative was an opt-in MIPS option testing
      feasibility without scaling.

**Settled by the scope:**
- **The base case is given:** the AC OPF's, S3's baseline. Choosing it with the contingencies
  in mind is S5's and S6's.
- **The contingency's data:** `contingency_case()`'s, with RATE_C and EVHI and EVLO. A power
  flow doesn't use ratings; the evaluator prices the flows.
- **The participating generators,** `G_Pk` (198, 199), and the projection, are the
  evaluator's, so the response's real outputs are the ones it recomputes from `Δ_k`.

**The items:**
- [x] **A distributed slack in the AC power flow:** the slack's real power spread over chosen
      generators by weights, with one unknown, `Δ`, beside the voltages. The reference bus's
      angle stays fixed, and its real power balance joins the equations. Its API is settled in
      this item, from how mature tools weight theirs. `AcOptions` is `Copy`, so the weights may
      go in an argument rather than in it. The power flow without it solves bit for bit as
      before. Tested by finite differences on the Jacobian's new column and row, and on case30
      against the single slack with one weight.
      - **How pandapower does it** (`pypower/newtonpf.py`, develop branch, read 2026-12-25):
        `runpp(distributed_slack=True)`, with a `slack_weight` per generator, not normalized.
        `newtonpf` adds one unknown, the slack, and the reference bus's real mismatch, with
        `mis = V·conj(Ybus·V) − Sbus + weights·slack`. With several reference buses, the
        first keeps the angle and the rest become PV buses.
      - **Done:** `AcModel::solve_distributed(case, options, &DistributedSlack)`, and
        `ac_power_flow_distributed`. `DistributedSlack` (`#[non_exhaustive]`, for items 2 and
        3) holds one weight per generator row, as pandapower's column, unnormalized, so
        Challenge 1's `α_g` give `Δ_k` itself. It is an argument, so `AcOptions` stays
        `Copy`. Each weighted generator's output is its schedule plus its weight times `Δ`,
        reported as `AcSolution::delta_mw` (`AcSolution` is now `#[non_exhaustive]`, a
        breaking change in 0.6.0). Several references are handled as pandapower does.
      - **Refused, as `InvalidSlack`:** a weight per generator missing, negative or not finite;
        no positive weight on a generator in service (one out of service takes no part,
        whatever its weight); a network of more than one island, which would need a `Δ`
        each; and methods other than Newton's, or reactive limits, until items 2 and 3.
      - **The single slack is untouched:** `Unknowns` gains an optional slack, and the
        Jacobian's layout adds its row and column only when it's there. The existing tests,
        MATPOWER's references included, pass unchanged.
      - **Tests:** the new row and column against central differences on the three-bus
        triangle; on the four-bus network and case30 (data-gated), one weight on the
        reference's generator gives the single slack's solution (measured: the voltages
        identical on case30 and within 1.8e-13 degrees on case118, the outputs within 6.1e-9
        MW, in the same 3 iterations); weights 1 and 3 spread the load and losses, every bus
        balancing; an unweighted reference keeping its schedule; a second reference made PV;
        and each refusal. Five mutations (the column's sign, the mismatch's sign, the
        reference row's magnitude entries, the outputs' report, the extra reference made PQ)
        are each caught.
- [x] **Real power limits in the distributed slack:** a generator whose output passes a limit
      is held at it and drops out of the weights, and the flow solved again, until none
      passes, so the outputs are (86)'s projection. If every weighted generator is held, the
      solve reports it as an error. Tested against `contingency_real_power` at the solution's
      `Δ`.
      - **Done:** `DistributedSlack::real_power_limits`, off by default, as pandapower's
        `enforce_p_lims`. After each solve, each weighted generator's state is set from its
        projection: held at `pmax` if `pg + w·Δ` is above it, at `pmin` if below, and free
        otherwise. So a held generator is let go when `Δ` falls back, as
        PowerModelsSecurityConstrained's loop releases one, and one with `pmin = pmax` can't
        flip between them. While held, its output is its limit and its weight is left out. The
        next solve starts from the last voltages and `Δ`. The first round is item 1's solve,
        so a case that reaches no limit gives item 1's result exactly.
      - **Errors:** `RealPowerLimitsInfeasible` when every weighted generator is held, and
        `SwitchingDidNotSettle` after twice as many rounds as weighted generators, and two
        more (item 3's switching can share it). A weighted generator with `pmin > pmax` is
        refused as `InvalidSlack`. Unweighted generators keep their schedules, limits or not.
      - **Tests** (each output checked as `max(pmin, min(pmax, pg + w·Δ))` within 1e-12
        relative, every bus balancing): held at an upper limit, the reference's generator
        taking the rest; held at a lower limit, under a surplus; held and then let go, where
        a third generator raised to its lower limit makes `Δ` fall back; every weighted
        generator held; inverted limits. Five mutations (never letting go, held generators
        keeping their weight, held ones not at their limit, the share reported for a held
        one, no lower limit) are each caught. `contingency_real_power`, which needs a GO
        instance, checks the same projection in item 4's tests.
- [x] **Two-way voltage control:** a new `ReactiveLimits` variant (the enum is
      `#[non_exhaustive]`). A PV bus whose generators reach a limit becomes PQ, as now. A PQ
      bus switched that way becomes PV again when its generators' output comes back inside
      their limits, or when its voltage passes the set point the wrong way for the limit it's
      held at (93 to 95). Switching that cycles is stopped and reported. MATPOWER's variants
      are unchanged. Tested on a case built to switch back, and by (94) and (95)'s residuals
      at the solution.
      - **Decided with the maintainer (2026-12-25): one engine, both entry points.** The
        switching goes into the distributed slack's round loop, beside item 2's real power
        holding, so both settle together, as PowerModelsSecurityConstrained's fixpoint does.
        `AcModel::solve` with the new variant runs that loop with the reference bus's
        generator weighted alone, which item 1 showed matches the single slack. The reference
        bus may then switch too, since it only fixes the angle. The alternatives were the
        distributed solve only, with `solve` refusing the variant, and a second
        implementation in MATPOWER's single-slack loop, with its reference promotion.
      - **Planned details:** switching is per bus. `pfsoln`'s sharing gives each generator at
        a bus the same fraction of its range, so the bus's total at the sum of its limits
        puts every generator at its own, as the evaluator checks them, generator by
        generator. A bus goes PQ when its total passes the sum by more than 5e-6 MVAr
        (MATPOWER's threshold). It goes PV again when its voltage passes the set point the
        wrong way for the limit it's held at, by more than a small deadband. Cycling ends
        in item 2's `SwitchingDidNotSettle`.
      - **Done:** `ReactiveLimits::TwoWay`. Each round of the distributed slack's loop
        switches buses as planned (the deadband is 1e-6 p.u.), beside item 2's holding, and
        solves again from the last voltages; a bus let go starts from its set point. A held
        bus is PQ, with its generators' outputs at their limits, so `pfsoln`'s results report
        them exactly. A held reference bus keeps its angle: its magnitude becomes an unknown
        with its reactive row, and Newton's update now takes the angles from `pv_pq` and the
        magnitudes from `pq`, the same arithmetic as before when they're MATPOWER's. A state
        of the holds seen before, or twice as many rounds as weighted generators and buses
        holding voltages, and two more, ends in `SwitchingDidNotSettle`. `AcModel::solve`
        routes the variant through `solve_distributed` with the first generator at the first
        reference bus weighted alone, reporting `delta_mw` as `None`. Inverted reactive
        limits are refused as MATPOWER's loop refuses them.
      - **Tests:** a case built to switch back, where MATPOWER's `AllAtOnce` holds both buses
        and leaves one above its set point at its upper limit, and `TwoWay` lets it go; one
        where none goes back, matching `AllAtOnce`; the reference bus held, keeping the
        angle; holding with the distributed slack's real power limits, both settling; and
        the refusals. Each checks every bus's balance and (94) and (95) at every generator
        holding a voltage. Six mutations (never letting go, letting go the wrong way, no set
        point on release, a held bus left PV, no upper hold, no lower hold) are each caught.
        The cycle detection has no test: no case built here cycled.
      - **Against MATPOWER's `AllAtOnce`** (a throwaway comparison): the same holds and
        voltages within 9e-16 on case118 (6 held) and none on case30. case300 holds the same
        21, with voltages within 5.8e-5, where MATPOWER moves the reference. On case2383wp,
        MATPOWER holds 266 and breaks (94) and (95) by up to 8.9e-2 p.u.; `TwoWay` holds 248
        and meets them (6.7e-16), in 25 iterations to 16. On case9241pegase, 197 against 196,
        with MATPOWER's residual 8.0e-5.
      - **Not in the C interface yet,** as the distributed slack isn't: `limits_code` maps
        only C's three codes.
- [x] **`scopf::response`:** one contingency's response from a base case. It builds the
      contingency's case from `contingency_case()`, with the base case's voltages as set
      points and its outputs and shunts, weights the participating generators by their
      factors, solves, and returns a `ContingencySolution`. The response is the power flow's
      unless it fails, or breaks a hard bound, or pays more than carrying the base case over
      would, by `evaluate_contingency`; then it is the carried-over one. It reports which,
      and why. `ScopfSolution`'s constructor for a whole instance runs the contingencies in
      parallel with `rayon`, as `opf::batch` does.
      - **Done:** `respond(&Evaluator, c, &base)` gives a `Response`: the
        `ContingencySolution`, its `ResponseSource`, and its `CaseEvaluation`.
        `respond_all(&Evaluator, base)`, and `par_respond_all` with `rayon` (`opf::batch`'s
        `par_map`), give `Responses`: the `ScopfSolution`, with each contingency's source and
        evaluation. They are free functions taking the `Evaluator`, not a `ScopfSolution`
        constructor as planned, since each response is chosen by the evaluator's score, and
        the sources and evaluations come back beside the solution.
      - **The contingency's case:** `contingency_case()` with the outage applied, each bus
        starting from the base case's voltage, and each generator's output and set point the
        base case's. Each bus with a generator in service is made PV (the reference staying
        the reference), and the others PQ, whatever the RAW file's types: the evaluator holds
        every generator to (93 to 95). A reference bus losing its generators becomes PQ, and
        `bustypes` makes the first PV bus the reference, its angle the base case's.
      - **The weights:** `participation_factors` on `Evaluator::participating_generators`
        (new, public, with `Evaluator::instance`), with `real_power_limits`, so the outputs
        are the evaluator's (86). `ReactiveLimits::TwoWay`, Newton's method, MATPOWER's
        tolerance.
      - **`ResponseSource`:** `PowerFlow { iterations }`, or `CarriedOver(Fallback)` with
        `Failed(PowerflowError)`, `NoParticipatingGenerators` (added: such a contingency's
        real power can't change, so the distributed slack has no unknown; a contingency with
        no event is one), `Infeasible` or `Costlier`, each with the power flow response's
        evaluation. A feasible power flow response stands against an infeasible carried-over
        one at any price.
        `ScopfSolution::carry_over`'s response is now built by one contingency at a time.
      - **On Network 01's scenario 1** (AC OPF base case, 1.6 s for the 377 contingencies,
        in parallel, unoptimized): 305 answered by the power flow, 69 falling back for a
        voltage bound (68 above EVHI, by up to 8.9e-3 p.u., one below EVLO by 4.4e-2), 3 not
        converging. The objective is 10.2 million, against 34.1 million carried over, and
        feasible. The voltage overruns are at buses the power flow can't hold: a response
        moving them is an OPF's, the fall-back deferred to S6 and goal 7.
- [x] **Tests:** on the evaluator's hand-built network, a generator outage whose response
      balances (`Δ_k` within the power flow's tolerance of the lost output over the factors),
      with (93 to 95) within the evaluator's tolerance, scoring below the carried-over one; a
      contingency the power flow can't meet, falling back. Data-gated, on GO Network 01's
      scenario 1: every contingency's response is feasible, and the score is below S3's
      baseline's.
      - **Done** (`scopf_response_test.rs`; the network moved to `common::go_network`,
        shared with the evaluator's tests): the network with generator (3, '2') in service
        and its reactive range narrowed, from a base case solved by a power flow. The outage
        of (3, '1') is answered with `Δ_k` = 6 MW within 1e-6 (30 MW over α = 5, lossless),
        every output within 1e-9 of `contingency_real_power`'s, (3, '2') held at its lower
        reactive limit with bus 3's voltage above the base case's, (93 to 95) within 1e-9,
        and a penalty below 1e-6 against the carried-over one's, over $10,000. Falling back: both
        branch outages, which island the network (`Failed`), and the contingency with no
        event, and the generator outage without (3, '2') (`NoParticipatingGenerators`).
        `respond_all` matches `respond` for each, and `par_respond_all` matches it. The
        refusals. A unit test of the choice: infeasible, costlier, equal, and against an
        infeasible carried-over response. Data-gated, Network 01's scenario 1: every power
        flow response's outputs within 1e-9 relative of `contingency_real_power`'s, (93 to
        95) within 1e-6, more than 250 by the power flow, feasible, and the objective below
        half the carried-over one's.
      - **Mutations:** seven of eight caught: every generator weighted, the RAW's set points
        kept, its bus types kept, the shunts at BINIT, infeasible responses kept, no real
        power limits, no reactive limits. Three (the set points, the shunts, the real power
        limits) only by the data-gated test, so not in CI. Starting from the RAW's voltages
        instead of the base case's isn't caught: it only moves Newton's start.
- [x] **The survey's bar,** written before it runs. Written 2026-12-25, the maintainer having
      asked for items 5 to 7 to go ahead together, after trials on Network 01's and Network
      10's first scenarios (Network 10's 2,402 responses took 880 s serially).

      **The bar.** `YBUS_BENCH_SOFT=0 YBUS_BENCH_RESPOND=1 scripts/benchmark-scopf.sh` on all
      240 scenarios, as S3's: each scenario in its own process, `scopf_evaluate --no-files
      --respond`, built with `rayon` (each OPF's factorizations kept serial, so its times
      compare with S3's), limited to 3600 s and 10 GiB. It scores three solutions on every
      contingency: `c_slack`; the baseline, the AC OPF's defaults carried over, as S3's; and
      the response, the baseline's base case with each contingency's response
      (`scopf::response`). The soft baseline is left out: S4 doesn't change it. Items 1 to 4
      are hard: a miss goes to the maintainer before anything else is done, and the bar
      changes only with them. Items 5 to 8 are recorded, and each failure in them is
      diagnosed.
      1. **Every scenario is scored:** all three solutions, every contingency, all 240
         scenarios, within the limits. An AC OPF that returns an error leaves the baseline
         and the response scored as `c_slack`, the competition's rule.
      2. **The checks still hold:** the script first runs `go_evaluation_data_test`,
         `go_opf_data_test` and `scopf_response_test` with `YBUS_REQUIRE_CASES=1`, and stops
         if any fails.
      3. **Every response is feasible where its baseline is.** A response that isn't the
         power flow's is the carried-over one, so a miss is a bug in the choice.
      4. **No response scores worse than its baseline** where the baseline is feasible: each
         contingency's response pays at most the carried-over one's penalty, and the cost is
         the same base case's.
      5. **The improvement,** per scenario and network: the response's objective against the
         baseline's and `c_slack`'s.
      6. **The responses' sources:** how many by the power flow and by each fall-back, per
         network; the failures by kind, and the infeasible power flow responses by their
         largest hard violation's kind. A kind other than a voltage bound or non-convergence
         is diagnosed, and so is any `Costlier` fall-back.
      7. **The base case's balance residual,** recorded again (decision 4), as S3 did.
      8. **Times and peak memory,** recorded, not targeted: the responses' time above all.
- [x] **The survey:** run, and recorded in `docs/benchmarks/` against the bar, with the
      CHANGELOG entry.
      - **Done (2026-12-25), the bar met**
        ([`scopf-s4-responses-2026-12-25.md`](benchmarks/scopf-s4-responses-2026-12-25.md)):
        - **Items 1 to 4:** all 720 solutions scored on every contingency, within the limits,
          with no OPF error; the three data tests passed first; every response feasible, and
          every one below its baseline. The baseline is S3's bit for bit.
        - **The improvement:** the summed objective falls to 27% of the baseline's; by
          network, at the median, to about a quarter (Network 01), 0.002 to 0.01 (03), a
          third to a half (05), a twentieth to a tenth (07) and 0.6 (10).
        - **The sources:** the power flow answers 83% of the 245,702 contingencies. The rest
          fall back for a voltage past its emergency bounds (38,591, Networks 01, 05 and 10),
          the real power limits (3,178, Network 07's 53 line outages whose two participants
          are at their maximum), overloads costing more than the carried-over imbalance (306,
          eight line outages), non-convergence (59), islands of one empty bus (14), and
          contingencies with no event (12). Each is diagnosed in the record.
        - **Times:** 3 h 21 min, the responses 2 h 46 min of it.
      - **Follow-ups,** none needed for the bar: an OPF response for the voltages and
        overloads (S6, goal 7); with every participant held, a response leaving only the
        change in losses unbalanced, which would beat carrying over on Network 07; leaving an
        empty island out of the power flow; reusing the base case's model and Jacobian layout
        across contingencies, the responses' main cost.

## Phase S5: A DC SCOPF, and contingency screening

Planned 2026-12-26. A DC preventive SCOPF of Challenge 1: the base case dispatch chosen so that
each contingency's post-outage DC flows stay within RATE_C, or pay for it as the evaluator
prices overloads. Too many (contingency, branch) pairs to write out (Network 10: 2,402
contingencies over about 10,000 branches), so contingencies enter by screening: solve, check
every contingency, add the worst as cuts, and solve again. The loop is what S6 needs too, tried
here on the cheap model first. S0 kept the phase.

**How others do it** (read 2026-12-26):
- **PowerModelsSecurityConstrained.jl** (`run_c1_scopf_ptdf_cuts!`, `src/util/scopf-iterative.jl`,
  and `check_c1_contingencies_branch_power`, `src/util/contingency-filters.jl`), written for
  Challenge 1:
  - **The check:** each round, every contingency by a DC power flow on a copy of the network,
    a generator outage's lost output spread over its area's participating generators by `α`.
    A contingency is violated if its worst branch is over RATE_C by more than 0.01 p.u.
  - **The cuts:** one per violated contingency, on its worst branch: a linear limit on that
    branch's post-outage flow, written with PTDF weights on the base injections. At most
    `k` new cuts in round `k`, and at most 10 of each kind (generator, branch); contingencies
    are taken in order of equipment size, not of violation.
  - **Hard limits:** an infeasible round stops the loop. A soft variant, with slacks at 5e5,
    exists but the loop doesn't use it. The loop stops when no cut is found, or on its time
    limit; its iteration limit is never read, and repeated cuts aren't blocked.
- **PyPSA** (`optimize_security_constrained`): every branch outage's post-outage limits on
  every branch at once, by BODF (its LODF), hard, with no screening. No generator outages.
- **GridCal** (now VeraGrid): contingency analysis by LODF, but no contingency-constrained OPF
  found.
- **MATPOWER** has no SCOPF, but lets a caller add linear constraints on the OPF's variables
  (`mpc.A`, `mpc.l`, `mpc.u`), the vehicle the cuts need here.

What the library has: the DC OPF (MIPS, or the predictor-corrector), the DC model's `Bf`, and
PTDF and LODF columns by sparse solves (`DcSensitivity`). It lacks soft limits in the DC OPF
(S3 left them to S5), and a way to add constraints of the caller's.

**Decisions** (decided with the maintainer, 2026-12-26):
- [x] **The screening's rule.** Decided: each round, each violated contingency's worst branch,
      ranked by its overload, the `N` largest entering as cuts (`N` a setting). It stops when no
      overload is over a tolerance, or after a number of rounds. A single overload's penalty is
      the same convex function of its size for every branch and contingency, so ranking by
      overload is ranking by penalty. The alternatives were every violated pair each round,
      PowerModelsSecurityConstrained's growing cap, and every pair at once, as PyPSA has it.
- [x] **Hard or soft.** Decided: soft. Each cut's overload is priced in Table 50's blocks at
      the contingency weight, `(1 − δ)/K`, and the base case's flow limits at `δ`, as the
      evaluator scores them, so every round is feasible. The DC OPF gains the soft limits S3
      deferred. The alternatives were hard limits, as both tools have them, and hard with a
      soft fall-back.
- [x] **Generator outages.** Decided: in the cuts, linearly: the lost generator's base output,
      a variable, spread over its area's participating generators by `α`, unprojected, so a
      cut stays linear in the base dispatch. The check uses the evaluator's projected response
      (86), so a cut that's wrong where limits bind is corrected by a later round's. The
      alternative was branch outages only, as PyPSA has it.
      - **Changed (2026-12-26, with the maintainer, planning item 4):** a later round would add
        the same row again, so nothing would correct it, and limits bind almost everywhere: at
        the DC OPF's dispatch, every checked generator outage has participants at a limit
        (Network 01: 51 of 51, 2,053 of 2,550 participants' responses; Network 10: 31 of 31,
        4,507 of 17,639). A cut is made at the response the check found instead, those at a
        limit held there and the rest sharing by `α`: still linear, exact at that dispatch and
        wherever the same participants are at their limits, and replaced by the loop when a
        later check of the pair moves. See item 4.
- [x] **How S5 is judged.** Decided: as a DC problem. Its survey records the rounds, the cuts,
      the time, the cost over the DC OPF's, and the DC overloads the check still finds.
      Scoring by the evaluator waits for S6, where an AC base case can use what S5 learns. The
      alternative was an AC trial now, the cuts added to the AC OPF.

**Settled by the scope:**
- **The data:** `contingency_case()`'s RATE_C for the cuts and the check, the base case's
  RATE_A for its own limits. In DC a current rating is the MVA one, since `v` is 1.
- **A cut's form:** a branch outage `k`'s flow on branch `l` is `Bf_l·Va + LODF_lk·Bf_k·Va`
  (plus the phase shifters' constants), a sparse row in the angles. A generator outage's is
  `Bf_l·Va + c_l·Pg_lost`, with `c_l` the PTDF row's weights on the participants' share minus
  the lost generator's bus: one more coefficient. Neither is a dense PTDF row.
- **Contingencies that island the network** are skipped by the check and reported, as S4's
  power flow refuses them.

**The items:**
- [x] **Soft limits in the DC OPF:** `DcOpfOptions` (or an argument, if the options must stay
      `Copy`) takes S3's `SoftLimits`' flow and real balance penalties; a reactive one is
      refused. Each penalty block is a variable bounded by its size, priced linearly, as S3's
      AC form. Tested: with no violation needed, the hard OPF's solution; with a limit no
      dispatch meets, the overload priced block by block.
      - **Done (2026-12-26):** `soft_limits` in `DcOpfOptions`, which is no longer `Copy`, as
        `AcOpfOptions` in S3. The slacks are the columns after the piecewise costs' helpers:
        each bus's surplus and shortfall blocks in its balance row, and each limited branch's
        blocks above its rating and below its negative in its one flow row, each bounded by
        its block's size and starting at 0, as the AC OPF starts them. `DcOpfSolution` reports
        `p_imbalance_mw`, `overload_mw` and `penalty`; a reactive balance is refused with
        `InvalidPenalty`; `DcOpfModel::with_options` builds for the blocks, and the slacks map
        by their keys in a warm start.
      - **Found: the objective must be scaled.** The DC OPF runs MATPOWER's QP unscaled, and
        Table 50's last block, 1e8 $/hr per p.u., makes MIPS and the predictor-corrector both
        fail on their first step on case30, as soon as any kind is soft. At `cost_mult` =
        1e-4, the AC OPF's scale, both converge on every variant tried (each kind, and both,
        at Table 50's prices and at 10/50/100 $/MW; case30 and case30 at twice its load), MIPS
        within 2e-6 of the predictor-corrector's objective. The default options stay unscaled,
        so the hard OPF still matches MATPOWER; `DcOpfOptions::with_soft_limits` scales both
        solvers. To the maintainer with the item: whether the scale should instead follow
        whenever a soft limit is set.
      - **Tests** (`opf_soft_limits_test.rs`, six beside S3's): case30 with its most loaded
        branch rated at 90% of its DC OPF flow, where the hard limit is worth 16.8 $/MWh.
        Priced at 10× that, the hard OPF's solution (objective within 5.9e-7, outputs within
        3.1e-5 MW); at ¼, 0.946 MW over and the limit worth its price. Each bus's balance at
        1 $/MW for its first 2 MW takes the block; twice the load is supplied from outside at
        Table 50's prices, MIPS converging itself, generation less load equal to the
        imbalance. The model is refused other blocks, and a reactive balance; a warm start
        maps the slacks. Mutations: 13 of 14 caught; the survivor swaps the flow slacks'
        directions, which share their blocks and prices, so no result changes.
- [x] **Constraints of the caller's in the DC OPF:** linear rows on the angles and outputs, in
      case rows and the case's units, each with bounds and optionally a penalty, as MATPOWER's
      `mpc.A`, `mpc.l`, `mpc.u`. The API is settled in this item from MATPOWER's and
      PowerModels'. Tested: a row that binds moves the dispatch as the same constraint written
      by hand into a case's limits does; a soft one pays its penalty.
      - **How others do it** (read 2026-12-26):
        - **MATPOWER** keeps the rows in the case, `mpc.A`, `mpc.l` and `mpc.u`, added as the
          constraint set `'usr'` (`opf_setup.m`). A DC OPF's columns are `[Va, Pg]` in its
          internal units, radians and per unit. An `A` written for the AC variables loses its
          `Vm` and `Qg` columns, or errors if they hold anything. It has no soft rows: a
          penalty needs user variables `z` with costs (`N`, `H`, `Cw`, `fparm`), and its DC
          OPF takes only quadratic ones, which can't price Table 50's blocks.
        - **PowerModels** has no table of the caller's constraints: a caller builds the model
          (`instantiate_model`) and adds JuMP constraints to it before solving.
        - **PowerModelsSecurityConstrained** keeps its cuts as data, appended each round to
          `network["branch_flow_cuts"]` (a branch and its bus injections), and turns them into
          rows by constraint functions with hard and `_soft` variants.
        - Not confirmed: how MATPOWER reports the rows' multipliers, what `ext2int` does with
          a row on a generator or bus it removes, and PyPSA's (its page didn't load).
      - **Decided (2026-12-26), with the maintainer:**
        - **Where:** `constraints` in `DcOpfOptions`, beside `soft_limits`. Only the DC OPF
          sees them, so nothing else that takes a `Case` has to refuse them.
        - **Soft form:** an optional `Penalty` per row, with slacks per block above its upper
          bound and below its lower, as the soft flow limits. MATPOWER's user variables and
          costs can't express Table 50.
        - **A term on a variable the OPF doesn't choose** (an out-of-service generator's
          output, an isolated bus's angle) is refused, with a new error naming the row and the
          term. The cuts never write one.
      - **Settled by the scope:**
        - Rows name case rows, in the case's units: MW and degrees, as `DcOpfSolution`
          reports them. A row with equal bounds is an equality.
        - The rows are the model's structure, as the soft limits are: `DcOpfModel::with_options`
          builds for their number and each one's blocks, a solve with others is refused with
          `OptionsMismatch`, and their coefficients, bounds and prices are read on each solve.
        - A row's warm-start key is its position. The loop only appends cuts, so a round's
          solution maps into the next round's model, the new rows' multipliers at 0.
        - The solution reports each row's value, its bounds' multipliers and its violation
          (names settled in the item). A row past a table's end is `RowOutOfRange`; a NaN or
          inverted bounds, the new error.
      - **Tests:** a row capping one output moves the dispatch as the same `pmax` does; a row
        on one branch's angle difference, as the same `rate_a` does; a soft row priced below
        its worth is violated until it's worth its price, and pays exactly its penalty; the
        refusals; a warm start into a model with one more row; mutations.
      - **Done (2026-12-26):** `constraints: Vec<LinearConstraint>` in `DcOpfOptions`, each
        with its terms on `DcVariable::Va` and `Pg`, its bounds and an optional `Penalty`. The
        model scales each row by `1/baseMVA`, as a power, and puts its rows after the
        piecewise costs' segments and before the ties, which a solve without them drops from
        the end; its slacks follow the soft limits'. The solution reports `constraint_value`,
        `mu_constraint_lower`, `mu_constraint_upper` and `constraint_violation`, and the new
        `PowerflowError::InvalidConstraint` refuses as decided.
      - **Tests** (`opf_constraints_test.rs`, and a unit test that the rows precede the ties):
        a cap and a floor on an output match the same `pmax` and `pmin` (outputs within
        1.6e-8 MW, multipliers within 1e-3); a row on a branch's angle difference matches the
        same `rate_a` (within 1.4e-10 MW, worth 16.8 $/MWh either way); an equality holds;
        a soft row at a quarter of its worth is violated 0.946 MW, its multiplier its price;
        two blocks are taken in turn; the refusals; a model refuses other rows or blocks; a
        warm start maps the rows by position. Mutations: 18 of 19 caught; the survivor swaps
        the slacks' directions, which share their blocks and prices.
      - **For item 5:** the warm start into the model with one more row reached the same
        objective in 18 iterations, to the cold start's 13, on case30. Whether the loop warm
        starts its rounds is for its trials to measure.
- [x] **The DC check:** for a DC dispatch, each contingency's post-outage flows, by LODF
      (branch outages) and PTDF with the projected `α` response (generator outages), their
      overloads against RATE_C, and each contingency's worst branch. Tested against a DC power
      flow of each outage, with the outputs set as the evaluator's (86) sets them.
      - **Planned (2026-12-26):**
        - **A branch outage `k`:** `f′ = f + LODF[:,k]·f_k`, from one LODF column, a sparse
          solve against the kept factorization. A bridge's column is NaN: the outage islands
          the network, and it's skipped and reported, as settled above.
        - **A generator outage:** the evaluator's response (86), each participant at
          `clamp(p_g + α_g·Δ)`. Without losses, Δ makes the participants make up the lost
          output exactly, and it's solved exactly, their total being piecewise linear in Δ.
          The flow change is one sparse solve of the lost generator's and the participants'
          injections, with `DcSensitivity`'s solve.
        - **A contingency with no event,** or on equipment already out of service: the base
          flows, against RATE_C.
        - **Where:** in `scopf::dc`, a checker built once per instance (the DC model and its
          factorization, the evaluator's participants and `α`), with a parallel variant under
          `rayon`, as `par_respond_all`.
        - **What it reports, per contingency:** its worst branch with its flow and overload,
          how many branches are over and by how much in all, and Δ for a generator outage; or
          why it was skipped.
        - **Tests:** on the evaluator's hand-built network, and data-gated on Network 01's
          scenario 1, every contingency's flows against a DC power flow of its outage
          (`solve_outage` for a branch; for a generator, the case with it out of service and
          the outputs set by (86)); the bridge skipped; a generator outage with participants
          at their limits; the serial and parallel checks bit for bit; mutations.
      - **Decided (2026-12-26), with the maintainer:**
        - **The base point** is the OPF's angles and outputs as given: the base flows are
          `Bf·Va` plus the phase shifts, so the check's flows are what item 4's cuts evaluate
          to there, even where the OPF's balance is soft. The alternative was the outputs only,
          with a DC power flow.
        - **A generator outage whose participants can't make up the lost output** is reported
          with its shortfall (MW) and its flows aren't checked, as an islanding outage. The
          alternative was checking it with the shortfall spread by `α` past the limits.
      - **Done (2026-12-26):** `scopf::dc::DcCheck`, built from an `Evaluator`: `check` (and
        `par_check`) gives each contingency's `ContingencyCheck`, its `Overloads` (the worst
        branch's `BranchExcess`, the first in row order among equals and never the outaged
        branch, the number over and their total, and `Δ`) or why it's `Unchecked` (`Islands`,
        `Short`, or `SeveralBranches`, which Challenge 1 has none of); `post_outage` gives one
        contingency's flows. A rating is the evaluator's, literally: a RATE_C of 0 allows no
        flow. `DcSensitivity` gained a crate-internal solve of balanced injections, and the
        evaluator a crate-internal view of a contingency's lost generators and participants.
      - **Tests** (`scopf_dc_check_test.rs`, and a unit test of the `Δ` solve): on the
        hand-built network closed into a ring, with (3, '2') in service, every contingency's
        flows match a DC power flow of its outage within 1e-9 MW, with the transformer
        shifting the phase too; the overloads are the flows past RATE_C; ties and the outaged
        branch; the chain's islands and a generator outage nobody can make up, short by its
        output; a participant made up to its maximum exactly; a branch already out; several
        branches; refusals; serial and parallel bit for bit. Data-gated, on Network 01's first
        scenario at the DC OPF's dispatch: all 377 contingencies (51 generator outages)
        checked, within 7.2e-12 MW of the DC power flows, 209 of them overloading a branch.
        Mutations: 16 of 18 caught; of the two left, one is equivalent (the total's `|excess|`
        inside `excess > 0`) and one moves the boundary to an excess of exactly 0.
      - **Measured** on Network 10's first scenario (7,977 buses, 11,445 branches, 2,402
        contingencies, a test build, at opt-level 1): the check in 1.19 s, 0.63 s in parallel,
        after 0.14 s to set it up; the DC OPF took 10.7 s. At its dispatch, 43 contingencies
        overload a branch, none islands, and none is short.
- [x] **The cuts:** a (contingency, branch) pair as a soft row of the previous items, in the
      form above. Tested: at a dispatch where no participant reaches a limit, the row's value
      is the check's flow.
      - **Planned (2026-12-26):** `DcCheck::cut(c, branch, va_deg, pg_mw)`, a hard
        `LinearConstraint` on the post-outage flow of `branch` (MW, in the angles and outputs),
        bounded by ±RATE_C, which the loop makes soft with the new
        `contingency_flow_penalty(K)`: Table 50 at `(1 − δ)/max(1, K)`, priced once per branch,
        as the evaluator prices a branch on the larger of its ends.
        - **No event:** `f_l = Bf_l·Va + pfinj_l`.
        - **A branch outage `k`:** `f_l + LODF_lk·f_k`, terms on both branches' end angles
          (merged where they share a bus), the phase shifts' constants in the bounds; one LODF
          column.
        - **A generator outage** (lost output `P_g`), at the check's response at the point:
          the participants it found at a limit, `A`, held at it (`lim_j`), the rest, `F`,
          sharing by `α`, so `Δ = (P_g − Σ_A (lim_j − p_j)) / Σ_F α_j`. With `w_l` the
          `α`-weighted mean of branch `l`'s PTDF over `F`'s buses, the flow is
          `Bf_l·Va + (w_l − PTDF_l,g)·P_g + Σ_A (w_l − PTDF_l,j)·p_j` plus the constant
          `Σ_A (PTDF_l,j − w_l)·lim_j`: one PTDF row, and slack-independent, every injection
          balancing. Exact at that dispatch, and wherever the same participants are at their
          limits.
        - **Refused,** with a new error naming the pair and why: an outage that islands the
          network, a response the check finds short or that takes out several branches, the
          outaged branch, or a branch out of service. `RowOutOfRange` for a row past its table.
        - **The loop** (item 5) replaces a pair's cut when a later check finds it still over:
          the same row, its position and blocks kept, the values read on the next solve.
        - **Tests:** at the point it's made from, every cut's value (its terms at the angles
          and outputs, less its constant) is the check's flow, within 1e-9 MW on the
          hand-built ring and data-gated on Network 01's first scenario for every overloaded
          contingency's worst branch; a branch outage's cut at any other point too; a
          generator outage's at another dispatch with the same participants at their limits,
          and not at one where a held participant comes off its limit; a DC OPF with a cut
          keeps the check's flow within the rating; the refusals; the penalty's prices;
          mutations.
      - **Done (2026-12-26):** as planned, with `DcCheck::cuts` added: each `cut` factors the
        network, 69 ms on Network 10 (43 cuts in 3.0 s, against the check's 1.2 s), so `cuts`
        makes several from one factorization, the same cuts in order (43 in 58 ms; Network
        10's 31 generator outages' worst branches in 41 ms, 148 terms each on average, from the
        held participants). A participant with `α = 0` within its limits takes no term. A
        contingency taking out a branch and a generator, which Challenge 1 has none of, is cut
        too: both branches' flows with the response, then the LODF.
      - **Tests** (`scopf_dc_check_test.rs`, 14 in all with the check's): every cut on the
        ring, with and without the phase shift, is the check's flow at its point within 1e-9
        MW, and a branch outage's at another point; with bus 2 in area 2, so (3, '1')'s outage
        has two participants, the cut holds with one held at its maximum as it moves there,
        is wrong by over 1 MW once it comes off, and holds with one held at its minimum (the
        lost generator drawing 20 MW); a mixed outage; a DC OPF of the ring at 150 MW of load
        with the cut on the transformer after line 1–2's outage, hard and at
        `contingency_flow_penalty`, raises (2, '1') from 50 to 90 MW and keeps the flow within
        1e-3 MW of RATE_C; the penalty's blocks; the refusals, and `cuts`'s first in order.
        Data-gated: Network 01's 209 overloaded contingencies' worst branches' cuts within
        2.3e-13 MW of the check's flows, and `cuts` equal to `cut` one by one. Mutations: 17
        of 17 caught, after the minimum hold was added for the one that survived.
- [x] **The screening loop:** `scopf::dc` (name settled in the item): the DC OPF with the base
      case's soft limits, then check, cut, and solve again. It reports each round's cuts, cost
      and largest overload. Its defaults (`N`, the tolerance, the round limit) are set from
      trials on Networks 01 and 10, and reported to the maintainer before they're fixed.
      - **Planned (2026-12-26):**
        - **The API:** `scopf::dc::dc_scopf(instance, &DcScopfOptions)` and, with `rayon`,
          `par_dc_scopf`, whose check runs in parallel (the OPF doesn't). The name follows
          `dc_opf`. `DcScopfOptions` holds the round's `DcOpfOptions` (its `soft_limits` and
          `constraints` set by the loop), the cuts per round `N`, the overload tolerance (MW),
          the round limit and whether rounds warm-start.
        - **Round 0** is the DC OPF of the instance's case with the base case's soft limits:
          `base_case_soft_limits()` less its reactive balance, the real balance and the flow
          limits at `δ` × Table 50, as the evaluator prices them and S6 will use; scaled by
          `DcOpfOptions::with_soft_limits`.
        - **Each round** checks every contingency at the round's dispatch (one
          factorization, `DcCheck`'s), then chooses its candidates: for each contingency, its
          worst overloaded branch, over the tolerance, whose pair isn't settled. A pair is
          settled if it has a cut whose flow at the dispatch is the check's within the
          tolerance: the OPF chose to pay its penalty, knowing it. So a contingency's second
          branch can be cut once its worst is settled. The `N` largest candidates by overload
          enter (ranking by overload is ranking by penalty, as decided): a new pair is
          appended as a soft cut at `contingency_flow_penalty(K)`; a pair already cut, whose
          cut no longer matches (a generator outage whose held participants changed), is
          re-made in its place, keeping its row's position. All by one `DcCheck::cuts`.
          (Revised after the survey's first run: see below.)
        - **It stops** when no candidate is left (`Secure`, even if settled pairs pay), at the
          round limit (`RoundLimit`), or when a round's OPF fails, MIPS and its fall-back both
          (`NotConverged`, with the solver's status), keeping the last converged round. A
          failed round 0 is an error, as `dc_opf`'s.
        - **Unchecked contingencies** (islands, short) are never cut; the solution reports them.
        - **Each round's model** is built for its rows (`DcOpfModel::with_options`); a warm
          start maps the last round's solution by its keys, the cuts by position, new rows at
          0. Warm or cold is for the trials, after item 2's 18 iterations to the cold 13.
        - **The solution:** the last converged round's `DcOpfSolution`, its cuts as
          `(contingency, branch, LinearConstraint)`, the last check, the stop reason, and each
          round's record: cuts added and re-made, generation cost, penalty (base case and
          cuts), the largest overload and the number over the tolerance, settled or not,
          iterations, and the time to solve and to check.
        - **Trials** on Networks 01 and 10 (scenario 1) for the defaults, reported to the
          maintainer before they're fixed: `N` of 10, 50 and every candidate; the tolerance at
          1e-3 and 1e-2 MW (PowerModelsSecurityConstrained's is 1 MW, 0.01 p.u.); warm and
          cold; the round limit from where the rounds stop.
      - **Decided (2026-12-26), with the maintainer:**
        - **The candidates:** each contingency's worst unsettled pair, as above. Refines the
          decided rule (each violated contingency's worst branch), under which soft cuts the OPF
          chooses to pay would keep the loop running to its limit. The alternatives were the
          worst pair only, settled or not, and stopping on the overloads alone.
        - **A failed round** stops the loop with the last converged round's dispatch. The
          alternative was an error.
        - **The base case's real balance** is soft, as the evaluator prices it. The alternative
          was a hard balance.
      - **Revised (2026-12-26), with the maintainer, after the survey's first run:** 26 of
        its first 91 scenarios stopped at `RoundLimit` (Network 03's scenarios 2, 3 and 9,
        offline and real-time; Network 07's 1, 2, 3 and 5 to 10; Network 10's offline 4 and
        6), missing the bar's item 1. Two causes:
        - **Cycling:** a generator outage's cut, re-made in place at each round's dispatch,
          traded the pair's dispatch back and forth between two sets of held participants,
          mostly every other round, never settling.
        - **Starving:** the re-made cuts counted against `N`, so on Network 10's sixth
          scenario, with 613 candidates, 50 were re-made each round and nothing new was cut.

        The fix, as decided: **every version kept,** a re-made cut appended beside its
        pair's others, and only new pairs count against `N`. That ended the cycling (Network
        03's offline second scenario `Secure` in 4 rounds, Network 07's first in 10, its fifth
        in 8, Network 10's fourth in 5), but Network 10's sixth scenario grew 28, 31, 92 and
        104 versions a round, and its solves took 25, 31, 48, 87 and 336 s by round 4, with
        505 cuts to solve with next: stopped there.
        - **Tried and rejected: at most two versions a pair, and cuts slack three rounds
          running dropped.** It bounded the rows (round 4 with 278 cuts in 76 s), but the
          dispatch kept losing versions it needed: by round 8, 306 versions made and 256
          retired in a round, 575 candidates, against 627 at round 0. The purge dropped 17
          cuts in all.
        - **The slowdown was the factorization's.** MIPS factored the KKT matrix by LU,
          COLAMD-ordered, as MATPOWER does. The cuts are dense rows, 138 terms each on round
          4's 278, 98% of them on generator outputs. Measured on that scenario's matrices (3
          iterations each): LU's factor grew from 7.56 M entries and 2.65 s a factorization
          with no cut to 18.5 M and 47.0 s with 478 (doubling between 378 and 428), the
          pivoted LDLᵀ's, AMD-ordered, from 1.07 M and 0.49 s to 1.64 M and 1.29 s; the
          matched ordering's matched AMD's.
        - **So, as decided:** every version kept, and each round's MIPS factoring by the
          LDLᵀ, AMD-ordered (the loop's default `opf`; the DC OPF's own default keeps LU, and
          MATPOWER's results). Network 10's sixth scenario is then `Secure` in 9 rounds, 710
          cuts, 147 s, 1.9 GB at peak, with another run beside it; its solves 9 to 24 s.
        - **Recorded for later:** purging cuts slack for several rounds, the usual management
          of a cutting-plane method's rows, untried with every version kept: if a scenario's
          OPF grows too large.
        - **Ties:** under the LDLᵀ, Network 01's round-0 cuts order contingencies 9 to 12, and
          39 to 43, on branch 308 differently, their overloads equal within 1e-13 MW (4.2402
          and 3.9774 MW) under both factorizations; the test now takes round 0 from the
          loop's own settings.
      - **Done (2026-12-26):** as planned, in `scopf/dc/screening.rs`: `dc_scopf(evaluator,
        &options)` and `par_dc_scopf`, `DcScopfOptions` (`opf`, `cuts_per_round`,
        `tolerance_mw`, `max_rounds`, `warm_start`), `DcScopfSolution` (`opf`, `cuts` as
        `DcCut`s, `check`, `rounds` as `DcScopfRound`s, `stop` as `DcScopfStop`),
        `dc_scopf_soft_limits`, and `PowerflowError::InvalidOption` for no cuts or rounds, or a
        tolerance that isn't a nonnegative number. One change from the plan: a failed round 0
        returns its own unconverged solution with `NotConverged { round: 0 }`, as `dc_opf`
        returns one with its status, not an error. Each round factors the network once for its
        check and its cuts.
      - **Trials** (scenario 1, the test build at opt-level 1, `par_dc_scopf`; 1e-3 MW unless
        noted):

        | Network | `N` | Start | Rounds | Cuts | Time | Cost |
        |---|---|---|---|---|---|---|
        | 01 | 10 | cold | 6 | 15 | 2.8 s | +18.55% |
        | 01 | 10 | warm | 6 | 15 | 2.8 s | +18.55% |
        | 01 | 50 | cold | 7 | 55 | 10.1 s | +18.36% |
        | 01 | 50 | warm | 7 | 55 | 10.6 s | +18.36% |
        | 01 | every | cold | 7 | 199 | 38.7 s | +18.36% |
        | 01 | every | warm | 7 | 199 | 23.2 s | +18.36% |
        | 01 | 50, 1e-2 MW | cold | 7 | 55 | 8.9 s | +18.36% |
        | 10 | 10 | cold | 9 | 76 | 322 s | +0.59% |
        | 10 | 10 | warm | 9 | 76 | 184 s | +0.59% |
        | 10 | 50 | cold | 7 | 92 | 252 s | +0.59% |
        | 10 | 50 | warm | 7 | 92 | 153 s | +0.59% |
        | 10 | every | cold | 7 | 92 | 226 s | +0.59% |
        | 10 | every | warm | 7 | 92 | 155 s | +0.59% |
        | 10 | 50, 1e-2 MW | cold | 7 | 92 | 260 s | +0.59% |

        Every run ended `Secure`. Network 01's pairs over the tolerance went from 269 to 7, all
        settled, the largest 30.6–32.5 MW over; Network 10's from 103 to 74, all settled, the
        largest 52 MW over: the OPF pays Table 50's first two blocks, 2 + 50 MW, at the
        contingency weight `(1 − δ)/K`, cheap with `K` in the hundreds or thousands, and stops at
        the third, 1e6 $/MW. The time is the OPF's: Network 10's check took 4–6 s in all. The
        cost is the generators' only; with `N` = 10, Network 01's cut penalty is 505 $/hr to
        `N` = 50's 681. A warm start took round 1 in about 50 iterations to the cold start's 24
        on Network 01, but Network 10's later rounds in 26, to the cold start's 37. A tolerance of 1e-2 MW
        changed nothing but the count at round 0.
      - **Trials again, after the revision** (every version kept, the LDLᵀ; a release build,
        `par_dc_scopf` on 4 threads; 1e-3 MW unless noted). Each run reached the dispatch,
        rounds and cuts above (Network 01 one more cut, 56, its pair's second version):

        | Network | `N` | Start | Rounds | Cuts | Time |
        |---|---|---|---|---|---|
        | 01 | 10 | cold / warm | 6 | 15 | 2.8 / 2.2 s |
        | 01 | 50 | cold / warm | 7 | 56 | 1.9 / 2.2 s |
        | 01 | every | cold / warm | 7 | 200 | 2.4 / 2.7 s |
        | 01 | 50, 1e-2 MW | warm | 7 | 56 | 2.2 s |
        | 10 | 10 | cold / warm | 9 | 76 | 57.4 / 47.4 s |
        | 10 | 50 | cold / warm | 7 | 92 | 44.4 / 38.7 s |
        | 10 | every | cold / warm | 7 | 92 | 43.3 / 38.1 s |
        | 10 | 50, 1e-2 MW | warm | 7 | 92 | 38.1 s |

        The survey's misses, at the defaults, all `Secure`: Network 03's offline second
        scenario in 4 rounds (72 cuts, 4 versions, 2.0 s), Network 07's first in 10 (75, 4,
        13.1 s) and fifth in 8 (118, 4, 11.4 s), Network 10's fourth in 5 (121, 15, 33.4 s)
        and sixth in 9 (710, 310, 101.5 s). The defaults stand: still the fastest on Network
        10; a warm start still loses a little on Network 01, round 1 in about 50 iterations
        to 24.
      - **Defaults, decided with the maintainer (2026-12-26):** `N` = 50, warm starts, 1e-3 MW,
        20 rounds: the fastest on Network 10, at 153 s (38.7 s after the revision); the most
        rounds seen was 9 (10 after it). The
        alternatives were `N` = 10, fastest on Network 01 (2.8 s) but 184 s on Network 10, and
        cold starts (252 s).
- [x] **Tests:** on the evaluator's hand-built network, a contingency whose overload makes the
      loop redispatch, ending with no overload over the tolerance and a cost at least the DC
      OPF's; a contingency no dispatch can meet, paying its penalty, the loop still ending.
      Data-gated, on Network 01's scenario 1: the loop ends within its limits, with fewer
      overloads than the DC OPF's dispatch.
      - **Done (2026-12-26),** with item 5 (`scopf_dc_screening_test.rs`, 10 tests, and a unit
        test of a violation's price), on the ring with bus 2's load raised:
        - **At 150 MW,** round 0 imports 100 MW, 40 over the transformer's or line 1–2's RATE_C
          after the other's outage; both pairs are cut and round 1 raises (2, '1') from 50 to
          90 MW, ending `Secure` with no overload and the cost 400 $/hr up, as 40 MW from 10
          to 20 $/MWh. Round 0 is the DC OPF with the soft limits, and the last check the
          dispatch's.
        - **At 250 MW,** no dispatch meets them: both pairs are settled, each cut's violation
          the check's overload, and the objective is the cost and the penalties.
        - **The settings:** one cut a round takes the earlier of two equal overloads, or the
          larger of unequal ones, and is enough; one round stops at `RoundLimit` with nothing
          cut; an overload within the tolerance (110.0005 MW of load, 0.5 kW over) is left. A
          round 0 limited to 2 iterations returns itself, unconverged; a round 1 limited to
          round 0's returns round 0's dispatch. Warm starts end at the cold loop's objective
          within 1e-6, round 1 in 8 iterations to 14; the parallel loop is the serial one.
          Unchecked contingencies (the chain's islands) are reported and never cut; bad
          settings are refused.
        - **Data-gated, Network 01:** `Secure` within the round limit; the overloads not
          settled fewer than round 0's; each round's cuts its predecessor's plus those added,
          at most `N` made a round; the objective at least round 0's; round 0's cuts its
          check's 50 largest worst overloads, in order; and round 1's re-made cut replaces its
          pair's in place, made at round 1's dispatch, no pair cut twice.
        - **Mutations:** 19 of 20 caught, after tests for the tolerance and the re-made cut
          were added for three that survived. The one left skips the outaged branch, whose
          post-outage flow is exactly 0, so it's equivalent.
- [x] **The survey's bar,** written before it runs. Written 2026-12-26 with the maintainer,
      after the trials on Network 01's and Network 10's first scenarios (item 5).

      **The bar.** `YBUS_BENCH_DC=1 scripts/benchmark-scopf.sh` on all 240 scenarios (Networks
      01, 03 and 07 sixty each, 05 forty, 10 twenty): a new mode, which runs a new example,
      `dc_scopf`, in place of `scopf_evaluate`, each scenario in its own process, built with
      `rayon` (`par_dc_scopf`: the check in parallel, the OPF serially), limited to 3600 s
      and 10 GiB, at the loop's defaults (`N` = 50, warm starts, 1e-3 MW, 20 rounds). It's
      judged as a DC problem, as decided: the evaluator's score waits for S6. Items 1 to 4 are
      hard: a miss goes to the maintainer before anything else is done, and the bar changes
      only with them. Items 5 to 9 are recorded, and each failure in them is diagnosed.
      1. **Every scenario ends secure:** `dc_scopf` returns for all 240 within the limits,
         round 0 converges, and the loop stops at `Secure` within its 20 rounds: no
         `RoundLimit`, no `NotConverged`.
      2. **The checks still hold:** the script first runs `go_opf_data_test`,
         `scopf_dc_check_test` and `scopf_dc_screening_test` with `YBUS_REQUIRE_CASES=1`, and
         stops if any fails.
      3. **The check is a DC power flow of each outage:** for each scenario, the final
         dispatch's ten contingencies with the largest worst-branch excess (overloaded or not)
         are recomputed by a DC power flow, every branch within 1e-6 MW of the check's flows.
         The power flow's case is the instance's with the final outputs and each bus's
         imbalance taken off its load, so its angles are the OPF's; a branch outage takes the
         branch out, and a generator outage sets the outputs as the evaluator's (86) does at
         the check's `Δ`, the lost generator's at 0. A miss is a bug in the check.
      4. **Every remaining overload is paid for knowingly:** at the final dispatch, every
         pair over the tolerance is settled, its cut's flow within the tolerance of the
         check's; and the cuts' penalty is their violations priced at
         `contingency_flow_penalty`. Both follow from `Secure` and the loop's bookkeeping, so
         a miss is a bug in the loop.
      5. **The rounds and cuts:** per scenario and network, the rounds, the cuts made and
         re-made, and how many cuts are generator outages'.
      6. **The cost:** the final generation cost against round 0's (the DC OPF with the base
         case's soft limits) and against the hard DC OPF's, per scenario and network; and the
         base case's and the cuts' penalties.
      7. **The overloads:** the pairs over the tolerance at round 0 and at the end, the
         largest overload at each, and how many of the settled pairs sit at Table 50's 52 MW
         block edge, as all of Network 10's first scenario's did.
      8. **The unchecked contingencies,** by kind (islands, short, several branches), per
         network: they are never cut.
      9. **Times and peak memory,** recorded, not targeted: the OPF's and the check's time,
         per round and in all, and the iterations per round.
- [x] **The survey:** run, and recorded in `docs/benchmarks/` against the bar, with the
      CHANGELOG entry.
      - **Done (2026-12-26), the bar met**
        ([`scopf-s5-dc-2026-12-26.md`](benchmarks/scopf-s5-dc-2026-12-26.md)), on its second
        run, after the revision of item 5; two scenarios at a time, as decided with the
        maintainer, so item 9's times are a shared machine's (25–30% longer a loop, measured):
        - **Items 1 to 4:** all 240 `Secure`, in 3 to 11 rounds, within the limits, every
          round 0 converged; the three data tests passed first; the cross-check within
          1.2e-9 MW; no pair left unsettled, the penalty's gap 0.
        - **The cost:** at the median 9.6% over round 0's on Network 01, 0.002% on 03, 0.30%
          on 05, 0.42% on 07, 0.12% on 10; Network 03's overloads all removed.
        - **The overloads:** 2 to 460 pairs a scenario left elsewhere, all settled, none past
          52 MW; 172 of the 5,560 settled at the edge. Item 7's note, that all of Network
          10's first scenario's were, was wrong: 1 of its 74.
        - **Unchecked:** 176 of 245,702 contingencies, 14 islanding, 162 short (Network 07).
        - **Times:** 30 min in all; the loops 54 min, 93% of it the OPF's; the slowest 153 s,
          the largest peak 1.8 GB.

## Phase S6: The AC SCOPF

Planned 2026-12-28. An AC base case chosen with its contingencies in mind, and scored: solve the
base case, answer every contingency by S4's responses, tighten the limits the responses broke,
and solve again. The full problem is too large to solve at once: Network 10 has 7,977 buses and
up to 2,402 contingencies, so a model with every contingency's voltages would have about 19
million buses. Here contingencies reach the OPF only as tighter voltage bounds and added linear
rows, so it stays about the base case's size.

**How others do it** (read 2026-12-28, by a summary of each paper, not checked in detail):
- **LLNL's gollnlp,** first in Challenge 1 ([Petra and Aravena](https://arxiv.org/abs/2110.01669)):
  a base case with a sparse surrogate of each important contingency's penalty, a function of the
  failing element's base case flow, calibrated by solving that contingency. Each contingency is
  a problem of its own, solved by an interior-point method with the complementarity relaxed.
- **GO-SNIP,** second ([Curtis et al.](https://arxiv.org/abs/2110.01737)): a base case with full
  copies of a few contingencies, about three added at a time, chosen by screening. The rest are
  evaluated by a fast Newton solve, and fully where that leaves a penalty. Warm starts didn't
  work well for them.

**What was measured first** (2026-12-28, i7-14700K, a throwaway probe). S4's responses' penalties
by source, on each network's Offline scenario 1 of the first bundle:

| Network | Contingency penalty | Voltage fall-backs | Failed | Costlier | Power flow's own |
|---|---|---|---|---|---|
| 01 | 1.01e7 | 63% | 30% | 0 | 6.5% |
| 03 | 1.12e6 | 0 | 0 | 99.8% | 0.2% |
| 05 | 1.45e7 | 100% | 0 | 0 | 0.0% |
| 07 | 8.56e5 | 0 | 30% | 0 | 70% |
| 10 | 1.85e7 | 99.3% | 0 | 0 | 0.7% |

The voltage excesses are small: 2.8e-4 to 5.1e-4 p.u. at the median, up to 7.6e-2. So the probe
lowered every bus's `vmax` by a margin, kept each generator's output within a fraction of its
range of S5's DC dispatch, or both, then ran S4's responses:

| Network | Contingencies | Objective, S4's | Best variant tried | Its objective | Fall |
|---|---|---|---|---|---|
| 01 | every | 1.02e7 | margin 0.003, band 2% | 1.28e6 | 87% |
| 03 | every | 1.15e6 | margin 0.003, band 5% | 2.46e4 | 98% |
| 05 | every 5th | 1.48e7 | margin 0.02 | 1.48e6 | 90% |
| 07 | every 3rd | 8.49e5 | band 2% | 4.82e5 | 43% |
| 10 | every 12th | 1.94e7 | margin 0.01 | 5.68e5 | 97% |

A sampled network's penalty is scaled up by its stride. It's one scenario a network and one
pass, no repeated rounds; the band wasn't tried on Networks 05 and 10; and Network 03's OPF failed
(`NumericalFailure`) at a 2% band with no margin.

**The algorithm:**
```text
ROUND 0: S4's answer
  best  = the AC OPF, untightened, and its responses
  cuts  = from those responses, as in step 4
  vmax' = vmax - margin, at every bus (vmin' = vmin + margin likewise)
  targets = none

EACH ROUND AFTER
  1. Base case:  the AC OPF, the base case's limits hard, within vmin' and vmax', with the
                 soft cuts and the soft voltage targets.
                 If it fails, retry once without the round's new cuts, else stop.
  2. Responses:  every contingency, in parallel, by S4's power flow, participants all at
                 their limits held there and the rest left as a priced imbalance.
                 The base case is carried over where that fails, breaks a hard bound or
                 costs more.
  3. Score:      by S2's evaluator. Better than best: best = this round's.
  4. Tighten:    a bus over its voltage bound in a discarded response: its upper target falls
                 to its base case voltage less its largest excess over the contingencies (the
                 lower one rises likewise).
                 A branch overloaded in a contingency: a soft cut for the pair, or its cut's
                 limit reset by the response's AC loading; at most N new pairs a round, the
                 largest overloads. A violation is priced as the evaluator charges it.
  5. Stop:       nothing left to tighten, the objective no longer improving, or the round
                 limit.

OUTPUT: best, as solution1.txt and solution2.txt
```
- **It can't score worse than S4,** whose answer is the first `best`.
- **It's a heuristic:** no optimality guarantee, and a round may score worse than the last.
- **Costs are weighed against contingency penalties** for overloads, by the cuts' prices. A voltage target's price is only a setting, not what the evaluator charges.

**Decisions** (decided with the maintainer, 2026-12-28):
- [x] **The architecture.** Decided: the loop above. It first began with S5's DC SCOPF, for its
      cuts, dropped with the maintainer after item 5's prototype, where the responses' own cuts
      did as well. The alternatives were full copies of a few
      contingencies in the OPF, as GO-SNIP has them, and surrogates of their penalties, as LLNL
      has them. Copies need soft limits, on which MIPS converged in none of S3's 240 scenarios:
      they wait for goal 7.
- [x] **Voltages.** Decided: a small uniform margin, hard, then a soft target at each bus the
      responses find past a bound: its base case voltage less its largest excess.
      - **First decided** as the hard bounds lowered by the excess. Changed with the maintainer
        after item 4's prototype (2026-12-28), where that often did nothing at first.
- [x] **Overloads.** Decided: S5's cuts in the AC OPF, soft, each priced by S5's
      `contingency_flow_penalty`, and written in the generators' outputs, not angles. Item 6
      tries them against the probe's band around the DC dispatch, and the choice returns to the
      maintainer if the band does better.
      - **First decided** as hard cuts, loosened by the overload the DC SCOPF paid for. Changed
        with the maintainer after item 3's prototype (2026-12-28): hard cuts failed on Network
        07's scenario 1, where soft ones in outputs converged in all 22 solves, and the AC OPF
        meets a cut in angles without moving the real flow as much.
- [x] **Failed responses.** Decided: with every participant at a limit, they're held there and
      the leftover imbalance is priced, S4's follow-up. Network 07's failures are all of this
      kind, 30% of its penalty and nearly all that's left with the band.
- [x] **The KKT systems' size.** Decided: nothing new is needed, since each OPF is about the
      base case's size. Goal 6's structure waits for a model with contingencies inside.
- [x] **The KKT factorization.** Decided: the SCOPF's OPFs, AC and DC, factor by the LDLᵀ
      ordered by AMD, by default. `ac_opf` and `dc_opf` on their own keep LU with COLAMD,
      MATPOWER's results bit for bit.
      - **DC:** `DcScopfOptions`' MIPS already does (S5). Its fall-back, the predictor-corrector,
        orders by the matched ordering, and moves to AMD.
      - **AC:** the loop's MIPS moves from LU. Its fall-back already uses the LDLᵀ and AMD.
      - **Measured first** (i7-14700K, one solve each, six at a time): the AC OPF by both, on
        14 scenarios of the first bundle's Offline networks, with and without a 0.01 p.u.
        voltage margin. All 28 pairs end alike, with the same iterations and fall-backs, the
        objectives within 5.5e-12 relative. One pair, Network 05's scenario 7 with the
        margin, fails both ways. No cuts were in these solves. Where MIPS itself converged:

        | Network | LU | LDLᵀ | Faster |
        |---|---|---|---|
        | 01 | 0.14–0.19 s | 0.06–0.08 s | 2.1–2.4× |
        | 03 | 0.20–0.24 s | 0.11–0.13 s | 1.7–2.2× |
        | 05 | 3.3–4.4 s | 0.75–1.03 s | 3.9–4.7× |
        | 07 | 2.9–3.3 s | 0.54–0.61 s | 5.1–5.5× |
        | 10 | 16.4–21.0 s | 2.1–2.6 s | 7.2–8.7× |

**The items:**
- [x] **Responses S4 left failing:** every participant held at its limit, the leftover imbalance
      priced; and an outage that cuts off only an empty bus, solved without that bus. Tested on
      the hand-built network, and data-gated on Network 07's LINE-570-571-1 and a bus 65
      islanding outage. No response pays more than S4's.
      - **Done (2026-12-28):**
        - **All participants held:** `DistributedSlack` gains `imbalance_weights`, one per bus.
          Once every weighted generator is held, the buses take what's left by those weights:
          the same one unknown in Newton's method, in `Δ`'s place. The responses weigh every
          bus alike, so a little at each stays in Table 50's cheapest block. If what's left
          could be met by a held generator, the nearest to coming off its limit is let go.
          Without the weights it's `RealPowerLimitsInfeasible`, as before.
          `AcSolution::imbalance_mw` and `ResponseSource::PowerFlow` report the total, and
          `scopf_evaluate`'s `sources.csv` has it as a new last column.
        - **An empty bus:** a bus at an end of an outaged branch, left with no branch, load,
          shunt or generator in service, is isolated in the response's case and keeps its base
          voltage. Any other split still fails.
      - **Measured,** on six scenarios against S4's build: the first bundle's Offline scenario 1
        of each network, and the second's Network 01 scenario 9. Only the failures meant
        changed, every other response keeping its source and penalty:
        - **Network 07:** all 52 failures answered, the contingency penalty from 8.56e5 to
          5.95e5 (30% less). They leave 0.017 MW at the median, the changed losses, and 134 MW
          at most.
        - **Network 01's scenario 9:** both outages that cut off an empty bus (buses 235 and
          271) answered. They gain almost nothing (5e-5 $/h each): the bus carried nothing.
        - **Still failing:** 3 and 2 on Network 01, which don't converge.
      - **Tests:** `ac_solve_test.rs` (the shortfall and the surplus shared by weight, each bus
        out by its share; nothing changed while a generator can move; a held generator let go,
        both ways; equal limits; the refusals) and `scopf_response_test.rs` (15 MW left on the
        hand-built network, its penalty by hand; an empty bus, and one with a shunt or load;
        data-gated, Network 07's LINE-570-571-1 and Network 01's transformer to bus 235).
        Mutations: 12 of 15 caught, after the equal limits' test was added; the 3 left change
        only Newton's starting point or which generator is let go first, not the solution.
- [x] **Reuse across responses:** each builds its model and lays out its Jacobian afresh; reuse
      the base case's where the outage allows. The same responses, and the time measured on
      Networks 05 and 10. One pass over the 240 scenarios is estimated at 35 minutes on the
      i7-14700K, from the five scenarios above, and every round takes one.
      - **Measured first (2026-12-28),** by a throwaway prototype on the first bundle's Offline
        scenario 1 of each network. A response takes 1.2 switching rounds on average on
        Network 03, 2.4 to 3.4 on 01, 07 and 10, and 4.1 on 05, and each lays out, orders and
        factors its Jacobian again: 64 to 80% of a response's time. Refactoring with the pivots
        kept takes a fifth or less of a factorization's time. Per response, one thread, a
        sample of the contingencies (all of them on 01 and 03):

        | Network | Today | One layout per response | + the base's analysis | + its factors |
        |---|---|---|---|---|
        | 01 | 2.66 ms | 1.35 ms | 1.09 ms | 0.85 ms |
        | 03 | 2.97 ms | 2.00 ms | 1.44 ms | 1.09 ms |
        | 05 | 33.2 ms | 13.4 ms | 11.6 ms | 8.6 ms |
        | 07 | 16.6 ms | 9.2 ms | 8.1 ms | 5.9 ms |
        | 10 | 115 ms | 54 ms | 47 ms | 36 ms |

        Every contingency, 28 threads, today against the last column:

        | Network | Contingencies | Today | Prototype | Faster |
        |---|---|---|---|---|
        | 05 | 3,150 | 9.7 s | 4.7 s | 2.1× |
        | 07 | 990 | 1.9 s | 1.2 s | 1.6× |
        | 10 | 2,402 | 45.3 s | 21.8 s | 2.1× |

        On all of these (7,010 contingencies with 01's and 03's), every response keeps its
        source and iterations, and its penalty to 4e-6 $/h.
      - **Why less in parallel:** neither version gains past 8 to 14 threads on Network 10,
        and keeping freed memory changes nothing, so it's most likely memory bandwidth, not
        allocation. Workspaces kept per thread aren't worth adding.
      - **Design** (decided with the maintainer, 2026-12-28):
        - **One Jacobian for every round and every contingency:** `SupersetJacobian`, which
          `solve_with_limits` already uses, gains the distributed slack. `Δ` takes the
          reference bus's angle column, which no round solves for, and the reference's real
          power balance that row. Its column stores every bus's real power row, so any weights
          fit, the imbalance's included, and it's ordered last, so it adds no other fill.
        - **Shared from the base case:** the layout over the base network, its ordering and its
          LU factors at the base case's voltages, made once per base case, private to the crate.
          Each response starts from its own copy of those factors, never the last response's,
          so the results stay the same at any thread count and in any order.
        - **An outaged branch** keeps its Ybus positions, restamped as exact zeros rather than
          subtracted.
        - **Kept as they are:** each contingency's own `AcModel` (8% of the prototype's time on
          Network 10), so the islanding checks and errors don't change; Newton's method, its
          tolerance and the switching rules. No held Jacobians or low-rank updates, which would
          change the iterates.
        - **Its own layout instead** where the outage changes the reference bus or isolates a
          bus, or where the base case's factorization fails.
        - **`solve_distributed` on its own** uses the same Jacobian, laid out per call, so the
          slack has one Newton path and `JacobianAssembly` loses its slack rows. The plain
          power flow isn't touched: MATPOWER's bit for bit.
      - **Rounding.** Decided: the responses' and `solve_distributed`'s answers may change in
        rounding, since the pivots and elimination order differ. By the prototype, voltages
        move by 2.3e-13 p.u. at most and powers by 1.5e-9 MW or MVAr, about 1,000 times below
        Newton's tolerance.
      - **Bar:** on scenario 1 of each network, Offline and Real-Time, of both bundles, every
        contingency: the same sources and iterations, and each penalty within 1e-5 $/h or
        1e-8 relative, whichever is larger. Any other difference is explained one by one.
        At least 1.8× faster over a parallel pass on Networks 05 and 10.
      - **Tests:** the slack's row and column against finite differences, as today, and the
        superset restricted to a round's unknowns against that round's own Jacobian; a zeroed
        branch against the model without it; `respond` equal to `respond_all` and to
        `par_respond_all`, bit for bit; an outage that moves the reference and one that isolates
        a bus, by their own layouts; a refactorization that has to pivot again; S4's and item
        1's tests unchanged.
      - **Left for later:** the factors' patterns shared between threads and 32-bit indices,
        which would cut the memory traffic. Both change `ybus_sparse`'s `Lu`.
      - **Done (2026-12-28),** as designed: `BaseJacobian` in `ac.rs`, private to the crate, and
        `SupersetJacobian` with the slack. No public item is added or changed.
        - **The bar, met:** on scenario 1 of all 18 network folders, 23,432 contingencies, every
          response keeps its source and iterations; penalties move by 3.3e-6 $/h at most, and
          voltages by 3.2e-13 p.u.
        - **Times,** a parallel pass with 28 threads, nothing else running: Network 05 from
          9.8 s to 4.7 s (2.1×), and Network 10 from 46.2 s to 20.8 s (2.2×).
        - **Tests:** in `ac.rs`, the slack's row and column by finite differences; a branch
          out of service, zero in the base's Ybus and Jacobian, bit for bit the outaged network's
          own; a base that doesn't cover the network (another reference, an isolated bus, a
          branch it lacks or has elsewhere) left unused; and pivots chosen again. In
          `scopf_response_test.rs`, an outage that moves the reference bus. All 11 mutations caught.
- [x] **Constraints of the caller's in the AC OPF:** S5's `LinearConstraint` in `AcOpfOptions`,
      on outputs, angles and voltage magnitudes, hard or soft. With none, MIPS stays
      MATPOWER's bit for bit.
      - **Measured first (2026-12-28),** by a throwaway prototype on the first bundle's Offline
        networks, with a 0.01 p.u. voltage margin. Each round solves the AC OPF with S5's DC
        cuts as rows, answers every contingency, and shifts each cut's bound by the gap between
        the row's value and the response's loading. The same cuts, written three ways:
        - **Angles,** as S5 writes them: `Va` and `Pg` terms.
        - **Linearised:** each base flow's AC derivatives at the last round, `Va` and `Vm`.
        - **Outputs:** each base flow by PTDF, `Pg` terms alone.

        The contingency penalty ($/h) with no cuts, then after the last of 3 rounds (2 on
        Networks 05 and 10). Soft rows are priced by S5's `contingency_flow_penalty`:

        | Scenario | No cuts | Angles, hard | Outputs, hard | Linearised, soft | Outputs, soft |
        |---|---|---|---|---|---|
        | 01, 1 | 5.60e6 | 9.6e5 | 5.2e5 | 1.0e7 | 5.2e5 |
        | 01, 5 | 2.13e6 | 1.3e6 | 1.3e6 | 8.6e6 | 5.0e5 |
        | 03, 1 | 1.15e6 | 2.0e3 | 20 | 0.0003 | 13 |
        | 03, 5 | 1.40e4 | 1.1e4 | 2.9e3 | 9.7e3 | 2.1e3 |
        | 05, 1 | 3.67e5 | – | 3.0e5 | 3.2e5 | 3.0e5 |
        | 07, 1 | 6.00e5 | failed | failed | 750 | 230 |
        | 07, 5 | 1.46e6 | – | 8.8e4 | 1.2e4 | 9.3e4 |
        | 10, 1 | 1.96e6 | – | – | – | 2.3e6 |

        - **Angles mislead the AC OPF.** It moves the angles without moving the real flow as
          much: on Network 03 a row's prediction of the next loading is off by 13 to 69% of the
          rating at the median in rounds 2 and 3, against 0.2 to 2.9% for the outputs.
        - **Hard rows can fail:** on Network 07's scenario 1, in round 1 written in angles or
          outputs and in round 3 linearised, MIPS and its fall-back alike (`NumericalFailure`).
        - **Soft rows converge.** All 22 solves with soft output rows, by MIPS itself. S3's
          240 failures priced every balance and flow limit; here only the cuts have slacks.
        - **Network 10's penalty rises** though its cuts work (the worst overload of a cut pair
          falls from 139% to 9% of the rating): 5 more responses fall back to the base case
          carried over. Why wasn't looked at; there it's nearly always a voltage bound, which
          the voltage tightening is for.
        - **What the outputs cost:** a row has a term per generator, so the OPF with soft rows
          takes 8.8 s against 0.7 s on Network 05, and 10 to 15 s against 2.7 s on Network 10,
          with other runs beside it. A round's responses on Network 10 take 21 s.
      - **Design:**
        - **One `LinearConstraint` for both OPFs,** moved from `opf::dc` to `opf`, its variable
          `DcVariable` renamed `OpfVariable` with `Va`, `Vm`, `Pg` and `Qg`. The DC OPF refuses
          the last two as `InvalidConstraint`. Both are S5's and unreleased, so nothing
          published breaks, and a DC cut goes into either OPF as it is.
        - **`constraints` in `AcOpfOptions`,** none by default, as `DcOpfOptions` has it: checked
          and scaled by the same code, the rows after the piecewise costs' segments and before
          the ties, the slacks after the soft limits'.
        - **Soft rows allowed,** by the row's own `Penalty`. They're linear, so they add columns
          with a price and no derivatives: the Hessian and nonlinear Jacobians gain none.
        - **The model** is built for the rows' number and blocks, and refuses others with
          `OptionsMismatch`; terms, bounds and prices are read on each solve. A warm start
          matches rows by position.
        - **The solution** reports `constraint_value`, `mu_constraint_lower`,
          `mu_constraint_upper` and `constraint_violation`, and `penalty` includes theirs.
        - **Not in this item:** writing the cuts. The loop's item gets them in outputs, from
          `DcCheck`.
      - **Decided with the maintainer (2026-12-28),** for the loop's item:
        - **Soft cuts,** not the hard ones first decided for S6. Each is priced in the AC OPF
          itself, so the DC SCOPF's paid overload no longer loosens it.
        - **Cuts in outputs** rather than angles, slower to solve as measured above.
      - **Tests:** a cap on an output against the same `pmax`, and on a reactive output against
        `qmax`; a cap on a magnitude against the same `vmax`; an equality; a soft row violated
        until it's worth its price, and its blocks in turn; the KKT residuals of a solve with
        soft rows; both solvers, and LU against the LDLᵀ; the refusals; a model refusing other
        rows; a warm start into one more row; and no rows, bit for bit today's results on the
        MATPOWER cases.
      - **Left for later,** if the OPF's time matters in the loop: output rows are dense, and
        one extra set of DC angles, tied to the outputs by the DC balance, would make them
        sparse with the same values.
      - **Done (2026-12-28),** as designed: `opf/constraints.rs` holds the rows' checks and
        scaling for both OPFs.
        - **Unchanged without rows,** bit for bit against the commit before: the AC OPF on 43
          MATPOWER cases, and on the 29 smaller of them also by `mehrotra()` and with soft
          limits. So is the DC OPF, on the 43 without rows and on 40 with two, one of them soft.
        - **Tests:** `ac_opf_constraints_test.rs`, on case30. Solved to 1e-10, a cap on a real
          output, a reactive one, a magnitude and an angle difference match the case's own limit:
          outputs within 1.1e-5 MW or MVAr, objectives within 3.6e-11, multipliers within
          3.5e-8. An equality over every kind of variable, its multiplier against the
          objective's slope; soft rows either way and in blocks, beside the soft limits; both
          solvers and both factorizations; the refusals; a kept model; and a warm start into one
          more row. A unit test holds the rows before the ties. All 21 mutations are caught, 3
          of them only after the tests were strengthened.
- [x] **Voltage tightening:** the uniform margin, hard, and a soft target at each bus with an
      excess in the discarded responses. The instance and the evaluator keep the true bounds.
      - **Measured first (2026-12-28),** by a throwaway prototype: the AC OPF and every response,
        round after round, with no cuts. The margin is hard and 0.005 p.u. An excess is a
        response's voltage past its emergency bound, the largest over the contingencies. Four
        ways to tighten a bus by it:
        - **From the bound,** as first decided: the hard bound moves by the excess.
        - **From the base voltage:** the hard bound moves to the base case's voltage less the
          excess (plus it, for a lower bound).
        - **Halved:** the same, going back half way to the last bounds solved, up to 4 times,
          when the OPF fails.
        - **Soft:** the same target as a soft row on the bus's `Vm`, priced in $/h per p.u. The
          hard bounds stay at the margin.

        The best objective ($/h) over the rounds run (4 or 5 on Network 01, fewer where nothing
        was left to tighten; 4 on 05's scenario 1; 2 on the rest). `–` wasn't run:

        | Scenario | Margin alone | From the bound | Halved | Soft, 1e4 | Soft, 1e5 | Soft, 1e6 |
        |---|---|---|---|---|---|---|
        | 01, 1 | 7.23e6 | 1.34e6 | 4.76e5 | 3.63e6 | 9.3e4 | 3.7e4 |
        | 01, 2 | 4.43e6 | – | 2.77e6 | 2.77e6 | 2.77e6 | 2.77e6 |
        | 01, 3 | 7.26e6 | – | 3.70e5 | 7.01e6 | 3.8e4 | 3.9e4 |
        | 01, 4 | 6.42e6 | – | 1.64e6 | 5.57e6 | 1.66e6 | 1.64e6 |
        | 01, 5 | 4.02e6 | – | 1.56e6 | 1.56e6 | 1.56e6 | 1.56e6 |
        | 01, 7 | 7.80e6 | – | 2.17e6 | 5.37e6 | 1.32e6 | 1.17e6 |
        | 05, 1 | 1.00e6 | 7.82e5 | 7.31e5 | – | 6.71e5 | 8.84e5 |
        | 05, 5 | 2.58e6 | – | 6.49e5 | – | 6.49e5 | – |
        | 05, 7 | 2.47e6 | – | – | – | 7.35e5 | – |
        | 10, 1 | 3.46e6 | 1.79e6 | – | – | 1.46e6 | – |

        - **From the bound does nothing at first** where the base voltage is already further
          inside it than the excess: all 16 offending buses on Network 01's scenario 1, whose
          objective doesn't move for two rounds, and 22 of 46 on Network 05's.
        - **From the base voltage, hard, asks too much:** on Network 01's scenario 1 the OPF
          fails (`NumericalFailure`) in the first round. Halving recovers, but took 3 rounds
          there to move the objective.
        - **Soft targets can't make the OPF infeasible.** At 1e5 all 29 tightened solves
          converged, one by the fall-back. At 1e6 one ended at `MaxIterations` on Network 05's
          scenario 1, and 1e4 is too cheap: targets are missed on 01's scenarios 1, 3, 4 and 7.
        - **Few rounds matter:** voltage fall-backs fall from 32 to 5 on Network 10 in two
          rounds, from 96 to 4 and 98 to 4 on Network 05's scenarios 5 and 7. A later round can
          score worse (6.7e5 to 7.6e5 on 05's scenario 1), so the best is kept.
        - **Failed responses go too:** Network 01's 3 on scenarios 1 and 3, and 2 on 4 and 7.
          Network 10's 6 stay, not looked into.
        - **Networks 03 and 07** have no voltage excess in the scenarios tried: nothing to do.
        - **Soft rows on voltages and soft cuts together** weren't tried: the loop's item does.
      - **Design:**
        - **The excesses kept:** `Fallback::Infeasible` lists the buses its power flow leaves
          past an emergency bound by more than `HARD_TOLERANCE`, with the signed excess (p.u.),
          as `voltage_excess`. Before, a discarded response left only its worst bus. A response
          that stands can't have one, so `Response` needs no field of its own.
        - **`scopf::voltage`,** public, with `VoltageTargets`:
          - *The margin:* every bus's `vmax` lowered and `vmin` raised by it, hard, at most a
            quarter of the bus's range.
          - *The targets:* per bus, an upper and a lower one, none at first. Each round, a bus's
            upper target falls to its base voltage less its largest excess, and its lower one
            rises likewise. A target only ever tightens, stays within the hard bounds, and stops
            1e-3 p.u. short of the other.
          - *The rows:* one `LinearConstraint` on `Vm` per bus with a target, soft, at the price.
        - **The price** 1e5 $/h per p.u., and the margin 0.005 p.u., both options of the loop's
          whose defaults the trials settle.
        - **The score** never sees the rows' penalty: the evaluator prices the solution with the
          true bounds.
        - **The OPF model** is rebuilt when a bus gets its first target, since a row is added;
          a row keeps its place after, so warm starts can follow.
      - **Decided with the maintainer (2026-12-28):** soft targets measured from the base
        voltage, in place of the hard bounds first decided, which hold only the margin.
      - **Tests:** on the evaluator's hand-built network, an excess of a response that stands
        and of one discarded, against the voltages by hand, and none within the tolerance;
        `respond_all`'s against `par_respond_all`'s; a target from the base voltage, both ways;
        one that only tightens; one held at the hard bound, and short of the other target; the
        margin's cap on a narrow bus; the rows as the OPF takes them; an OPF whose target can't
        be met, still solved. Data-gated: on Network 01's scenario 1, two rounds with fewer
        voltage fall-backs and a lower objective. Then mutations.
      - **Bar:** the prototype's soft column at 1e5 reproduced on Networks 01, 05 and 10, and
        S4's responses unchanged bit for bit but for the new field.
      - **Done (2026-12-28),** as designed.
        - **The bar, met:** the prototype's best objectives at 1e5 reproduced on the first
          scenario of Networks 01, 05 and 10 and on 05's seventh. To the first base case, all
          8,699 responses of the last three are bit for bit the commit before's. Only Network
          05's fourth round differs, 6.72e5 where the prototype had 7.6e5, most likely because the
          prototype also tightened by excesses within the tolerance, now left alone.
        - **Tests:** in `voltage.rs`, the margin and its cap, the targets, their limits, an
          isolated bus and the rows; in `scopf_voltage_test.rs`, a discarded response's list
          both ways and one within the tolerance on the hand-built network, and three rounds on
          Network 01's scenario 1, from 7.23e6 to 9.3e4 $/h and from 4 voltage fall-backs to
          none. All 20 mutations are caught, 3 of them only after tests were added.
- [x] **The loop,** `ac_scopf` (name settled in the item), and its parallel form, reporting each
      round's objective, tightenings, cuts, sources and times. Its cuts are soft and in the
      generators' outputs, as decided, which `DcCheck` has to write. Its default options factor
      by the LDLᵀ with AMD, as decided, and the DC SCOPF's fall-back moves to AMD with them,
      S5's data tests rerun.
      - **Measured first (2026-12-28),** by a throwaway prototype of the whole loop on the first
        bundle's Offline networks: the margin 0.005 p.u., the targets at 1e5, and soft cuts in
        outputs priced by `contingency_flow_penalty`. A cut's limit is shifted each round by the
        gap between the response's AC loading and the cut's value. The cuts' pairs came from:
        - **Neither:** voltages alone, as item 4 left it.
        - **The DC start and the responses:** the DC SCOPF's pairs, as the algorithm has it,
          and each round's new ones: each contingency's worst line and transformer more than
          0.1 MVA over its rating, the 50 largest, from discarded responses too.
        - **The responses alone:** no DC SCOPF, S4's answer giving the first pairs.

        The best objective ($/h) over the rounds run (4 to 6, but 3 on Network 10, where
        voltages alone ran 2):

        | Scenario | S4's answer | Voltages alone | DC start and responses | Responses alone |
        |---|---|---|---|---|
        | 01, 1 | 1.02e7 | 9.28e4 | 3.26e4 | 3.27e4 |
        | 01, 5 | 7.32e6 | 1.56e6 | 3.83e4 | 3.86e4 |
        | 03, 1 | 1.15e6 | 1.15e6 | 2.56e4 | 2.55e4 |
        | 03, 5 | 3.63e4 | 3.65e4 | 2.68e4 | 2.43e4 |
        | 05, 1 | 1.49e7 | 6.71e5 | 4.46e5 | 4.46e5 |
        | 07, 1 | 6.54e5 | 6.58e5 | 5.93e4 | 5.94e4 |
        | 07, 5 | 1.51e6 | 1.52e6 | 6.55e4 | 7.04e4 |
        | 10, 1 | 1.90e7 | 1.46e6 | 6.55e5 | 6.56e5 |

        - **The parts work together:** most of what's left is the generation cost (3.2e4 of the
          3.27e4 on 01's scenario 1, 4.42e5 of 4.46e5 on 05's, 5.71e5 of 6.56e5 on 10's).
        - **The DC start isn't worth it.** Its cuts do as well as the responses' alone within
          two or three rounds, take 25 s to find on Network 10, and slow the OPF: 99 cuts
          against 32 there. On 05's scenario 1 they made the second round's OPF fail.
        - **OPFs fail as cuts gather,** by MIPS and its fall-back alike (`NumericalFailure`, then
          `MaxIterations`), mostly on Network 03: 8 rounds over its 10 scenarios, with only the
          cuts within 10% of their limits given to the OPF. Also on 05's scenarios 5 and 7, up
          to 33 s a failure. The cause isn't known. Fewer cuts a round (10), a 1 MVA
          threshold, `cost_mult` at 1e-5 and 1e-6, and flatter prices each left 8 to 15.
        - **Leaving out the round's new cuts** solved it in 6 of those 8, and on Network 05. The
          other two ended the loop with an earlier round's best.
        - **Idle cuts matter:** dropping cuts further than 10% from their limits rescued 05's
          scenario 1 with the DC start, and changes the best on Networks 01 and 07 by nothing
          that shows.
        - **Rounds:** Network 01 settles in 2 or 3, while 05's scenario 1 still gained in its
          fourth. A round can score worse and a later one better (07's scenario 5).
        - **Network 10's 6 failed responses** cost under 0.01 $/h together: nothing to fix.
      - **Design:**
        - **`scopf::ac`,** `ac_scopf(evaluator, options)` and `par_ac_scopf` with `rayon`, laid
          out as `scopf::dc`'s screening. Both give the same answer, bit for bit.
        - **The algorithm** as S6 has it, but for stage 0: S4's answer is round 0 and the first
          `best`, and its responses give the first cuts. No DC SCOPF.
        - **The cuts:** `DcCheck::output_cuts`, as `cuts` but each base flow by PTDF, `Pg` terms
          alone. The loop keeps every pair it has cut, and gives the OPF those within 10% of
          their limits at the last base case.
        - **DC cuts on AC flows:** a cut's limit is the rating less its shift, the response's AC
          loading less the cut's value at that base case. A pair whose response was discarded
          keeps its last shift, or the DC flow's if it has none.
        - **When an OPF fails:** once more without the round's new cuts, then stop with `best`.
          The voltage targets stay, being soft.
        - **Stop:** nothing to tighten or cut, the best not bettered by 0.1% in two rounds,
          an OPF failure, or the round limit, `AcScopfStop` saying which.
        - **The answer,** `AcScopfSolution`: the best round's `ScopfSolution`, its evaluation
          and sources, which round it was, every round's report, and the stop.
        - **`AcScopfOptions`:** the OPF's options, the margin, the targets' price, the cuts per
          round, the overload that makes a pair a candidate, the 10%, the round limit and the
          0.1%. Item 6 settles the values.
      - **First step of the item:** an hour's look at why the OPFs fail, on Network 03's
        scenario 2 (its second round), since it bounds what the loop can reach there.
      - **Decided with the maintainer (2026-12-28):**
        - **No DC start,** in place of stage 0 as decided. `dc_scopf` stays as it is, on its own.
        - **The failure rule:** drop the new cuts, retry once, then stop.
      - **Tests:** an output cut's value against the angle cut's at balanced points, both kinds
        of outage; a shifted cut's limit by hand; on the hand-built network, a round's cuts,
        targets and stop by hand; the best kept when a later round is worse; each stop; a failed
        OPF retried without its new cuts; `ac_scopf` against `par_ac_scopf`, bit for bit; the
        evaluator's own score of the answer. Data-gated: Networks 01 and 03's scenario 1 against
        S4's answer. Then mutations.
      - **Bar:** the last column reproduced within 1% on Networks 01, 05, 07 and 10, never
        worse than S4's answer on any scenario tried, and every solution feasible.
      - **The OPF failures, looked into (2026-12-28):** on Network 03's scenario 2 MIPS
        nears the optimum, then its steps shrink to nothing. Over six of the network's failing
        OPFs, no setting of its step bound, centering, starting slacks, scaling or step control
        solved more than two, nor did LU or the matched ordering. What cured them is the
        **inertia correction in the fall-back** (`inertia_correction`, LDLᵀ only). Over the
        network's 10 scenarios, 5 rounds each:

        | Fall-back | Failed OPFs | Loops ended by one | Sum of the bests ($/h) |
        |---|---|---|---|
        | As it was | 8 | 2 | 2.725e5 |
        | Adaptive filter line search | 5 | 0 | 2.666e5 |
        | Monotone filter line search | 6 | 3 | 2.834e5 |
        | Inertia correction | 0 | 0 | 2.586e5 |

        - **As the first solver** the corrected predictor-corrector also failed on none there,
          but failed on Network 05's scenario 5, so MIPS stays first.
        - **On Network 05's scenario 5** the fall-back is still slow, 17 to 25 s an OPF, but no
          longer fails: its third round keeps the 50 cuts it dropped without the correction,
          7.80e5 against 8.69e5 $/h.
      - **Done (2026-12-28),** as designed, with these settled while building it:
        - **`AcScopfOptions`' fall-back** corrects its inertia, as above.
        - **A cut's reset limit counts as tightening** if it falls by more than the 0.1 MVA while
          its branch is still overloaded, so the loop goes on with no new pair to cut.
        - **A pair that can't be cut** (nobody to make up the lost output) doesn't use one of the
          round's 50 places.
        - **Round 0's voltage excesses** set no targets, unless the margin is 0: the margin may be
          all they need.
        - **`stall_rounds`,** the two rounds, is an option too, for item 6.
        - **The DC SCOPF's fall-back** orders by AMD; S5's data tests pass unchanged.
      - **The bar, met but for one scenario** (default options, 10 rounds at most, but 5 on
        Network 05 and 4 on Network 10). Every solution is feasible and better than S4's:

        | Scenario | Prototype | Loop | Best round | Stop |
        |---|---|---|---|---|
        | 01, 1 | 3.27e4 | 3.27e4 | 2 | nothing to tighten |
        | 01, 5 | 3.86e4 | 3.86e4 | 3 | nothing to tighten |
        | 03, 1 | 2.55e4 | 2.48e4 | 9 | nothing to tighten |
        | 03, 5 | 2.43e4 | 2.68e4 | 1 | not improving |
        | 05, 1 | 4.46e5 | 4.46e5 | 4 | round limit |
        | 07, 1 | 5.94e4 | 5.93e4 | 7 | not improving |
        | 07, 5 | 7.04e4 | 7.42e4 | 2 | not improving |
        | 10, 1 | 6.56e5 | 6.56e5 | 3 | round limit |

        - **The miss, 5% on Network 07's scenario 5,** is the two-round stop: its next four rounds
          leave a response discarded for a voltage, 1.5e5 $/h, and with the stop off it reaches
          6.82e4 in round 9. Network 03's scenario 5, not in the bar, reaches 2.45e4 likewise.
          Item 6 weighs the rounds against the time.
      - **Tests:** `scopf_ac_test.rs` (14, on the hand-built ring, and data-gated on Networks 01
        and 03), 4 in `ac.rs`, and the output cuts against the angle cuts in
        `scopf_dc_check_test.rs`. All 36 mutations that change anything are caught, 2 of them
        only after tests were added.
- [x] **Trials for the defaults,** on every network and more than one scenario each, reported to
      the maintainer before they're fixed: the soft cuts against the band; the margin; `N`; the
      round limit; what counts as no longer improving (item 5's two rounds stop Networks 03 and
      07 early); and how many rounds pay for themselves.
      - **Measured first (2026-12-28),** on the first bundle's Offline networks, 9 to 16 rounds a
        run with the two-round stop off:
        - **The band loses.** Every generator held within 2% or 10% of its range of the DC
          SCOPF's dispatch, with the cuts and targets as they are: 13 times the loop's objective
          or worse on Networks 01 (3 scenarios) and 07 (1), where one OPF failed too, and on
          Network 03 (4) an OPF fails in round 0 or 1 every time. As decided, the cuts stay.
        - **The margin and `N` hardly matter** where tried: 0.002 to 0.02 p.u. moves Network 01's
          bests by under 1%, as 10 cuts a round does. Network 03's differ by up to 14%, with
          no pattern. Networks 05 and 10, whose penalties are voltages, are
          still to be tried.
        - **Network 03 doesn't settle.** On six scenarios the objective swings between 2.3e4 and
          1.7e6 $/h from one round to the next, while the generation cost moves about 1%. The best
          comes in round 8 to 14, so more rounds are more draws, not convergence.
        - **On Network 07's scenario 5** one response discarded for a voltage costs 8e4 $/h for
          four rounds, its target not enough.
        - **The stopping rules, replayed** on nine recorded runs (six of Network 03, two of 07 and
          one of 05), against each run's best in its first 11 rounds:

          | Stop after | Rounds | Over the best, mean | Worst | Time, all nine |
          |---|---|---|---|---|
          | 2 rounds without 0.1% (now) | 5.2 | 9.3% | 18% | 232 s |
          | 3 | 6.8 | 7.9% | 18% | 276 s |
          | 4 | 7.8 | 7.3% | 18% | 316 s |
          | 5 | 9.0 | 5.8% | 18% | 359 s |
          | never, 11 rounds at most | 10.4 | 0 | 0 | 384 s |

          An improvement of 1% rather than 0.1% changes almost nothing.
        - **Two changes to the loop, prototyped** for Network 03's swings:
          - *A limit on each generator's step* from the best round's dispatch, halved after a
            worse round: OPFs fail, and the bests are mostly poorer. Dropped.
          - *A generator outage's cut remade each round,* since the generators at a limit in its
            response change with the dispatch (S5's loop keeps a version for each): half the
            wild rounds, and the best after 7 rounds 2 to 12% lower on five of the six scenarios
            and 4% higher on the other. After 11 it's 3% higher on average, and Network 07's
            scenario 5 is twice as high until round 9. Not settled: it goes to the trials.
      - **Design:**
        - **An `ac_scopf` example,** as `dc_scopf`'s, writing one row a scenario and one a round,
          every setting an argument, and `scripts/benchmark-scopf.sh`'s mode for it. The survey
          (item 8) uses them too. The remade cuts are an option of the loop while they're tried,
          and kept only if they win.
        - **The scenarios:** 20, four a network: two Offline and two Real-Time, half from the
          second bundle but for Network 10, which it lacks. None is one used above, so the
          defaults aren't chosen on the scenarios that suggested them. Item 5 ran all of Network
          03's first Offline ones, so its two Offline are from the second bundle.
        - **The score:** a run's best over the lowest any run found for that scenario, averaged
          (geometric mean) by network and then over the networks, so Network 03's swings and
          Network 05's size don't decide it.
        - **The noise first:** the same runs with settings changed by nothing that matters (`N` 49
          and 51, the overload 0.101 MVA), to see how far chance moves each network's score. A
          default changes only if it gains more than that, and no network loses over 1%.
        - **Stage 1, the rounds:** all 20 at today's settings, 16 rounds, no stop. Every round
          limit, stall count and improvement is then replayed from the records, at no more runs.
        - **Stage 2, one setting at a time,** on 10 of the 20: the margin (0.002, 0.01), the
          targets' price (1e4, 1e6), `N` (20, 100), the overload (1 MVA), the 10% (5%, 30%) and
          the remade cuts.
        - **Stage 3:** what gained, together, on all 20, against stage 1.
        - **The report** to the maintainer: the scores by network, and a curve of score against
          time for the rounds, before any default is fixed.
      - **Decided with the maintainer (2026-12-28):**
        - **The time a scenario may take:** 10 minutes on the i7-14700K, Network 10 included (26
          to 38 s a round there, beside other runs). The defaults are those that score best
          within it.
        - **The band is dropped** for now, with no more trials, on the figures above.
      - **Stage 1, the rounds (2026-12-28).** Each rule's answer over the same run's best in 16
        rounds, the 20 scenarios by network, and 16 fresh ones of Networks 03 and 07 (below):

        | Stop after | 01 | 03 | 05 | 07 | 10 | Mean | Worst | Fresh | Time, all 20 |
        |---|---|---|---|---|---|---|---|---|---|
        | 2, 10 at most (item 5's) | 0 | 1.8% | 36% | 2.1% | 27% | 12.5% | 107% | 2.9% | 1,192 s |
        | 3, 16 at most | 0 | 1.6% | 36% | 2.0% | 6.1% | 8.4% | 86% | 2.6% | 1,351 s |
        | 4, 16 at most | 0 | 1.1% | 0 | 2.0% | 0 | 0.6% | 8.2% | 1.2% | 1,849 s |
        | **5, 16 at most** | 0 | 1.1% | 0 | 0 | 0 | 0.2% | 4.3% | 0.2% | 1,900 s |
        | 6, 16 at most | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,923 s |
        | 5, 10 at most | 0 | 1.6% | 0 | 1.8% | 6.1% | 1.9% | 27% | 2.1% | 1,741 s |

        - **Networks 05 and 10** go several rounds with no gain, then drop as a last discarded
          response is mended. Two rounds stop on such a plateau.
        - **An improvement of 1%** in place of 0.1% gives 0.6% at five rounds.
        - **Against time,** every scenario cut off at a limit: 79% over at 30 s, 47% at 60, 13% at
          120, 8.6% at 180, 3.6% at 240 and 0 at 300. Networks 01 and 03 take seconds in all, and
          07 is within 4% by 15 s.
        - **The slowest scenario** took 443 s, Network 05's (05O-010, 4), in 11 rounds of up to
          76 s. The loop has no time limit, so one that ran all 16 such rounds would pass the 10
          minutes: the survey is to show whether any does. Peak memory is 4.1 GiB.
        - **Two runs ended on a failed OPF:** Network 07's (07O-020, 13) in round 7, after four
          rounds adrift from round 2's best, 8% over the lowest found, and Network 05's (05R-10,
          4) in round 8, its best round 7's.
      - **Stage 2, one setting at a time (2026-12-28),** on 16 of the 20, all but the four slowest,
        since the runs were cheaper than planned. Over the lowest any trial found, 16 rounds with
        no stop. Network 05 is at 0 in every one:

        | Setting | 01 | 03 | 07 | 10 | Mean |
        |---|---|---|---|---|---|
        | As it is | 0.1% | 3.2% | 2.8% | 0 | 1.2% |
        | The noise: `N` 49, 51, overload 0.101 | 0.1% | 2.7–3.9% | 2.8–3.4% | 0 | 1.2–1.4% |
        | Near limit 30% | 0.1% | 1.1% | 1.6% | 0 | 0.6% |
        | Margin 0.01 | 0.2% | 1.6% | 1.7% | 0.1% | 0.7% |
        | `N` 100 | 0.1% | 2.9% | 1.4% | 0 | 0.9% |
        | `N` 20 | 0.1% | 2.7% | 1.8% | 0 | 0.9% |
        | Near limit 5% | 0.1% | 3.8% | 2.5% | 0 | 1.3% |
        | Price 1e6 | 0.1% | 3.2% | 3.6% | 0 | 1.4% |
        | Remade generator cuts | 0.6% | 2.1% | 4.5% | 0 | 1.4% |
        | Overload 1 MVA | 1.2% | 2.5% | 3.4% | 0 | 1.4% |
        | Margin 0.002 | 0.1% | 2.7% | 7.8% | 0 | 2.1% |
        | Price 1e4 | 0.1% | 3.2% | 2.8% | 137% | 20% |

        `N` 20 and 100 gain alike, so chance moves the mean by more than the noise runs show.
      - **The gains on fresh scenarios (2026-12-28),** added since those above were picked on the
        scenarios that score them: 16 more of Networks 03 and 07, eight each, where the settings
        differ. None gains more than chance, so none is changed:

        | Setting | 03 | 07 | Both | Better, worse (by 0.2%) |
        |---|---|---|---|---|
        | As it is | 2.7% | 0.3% | 1.5% | |
        | Near limit 30% | 2.3% | 0.7% | 1.5% | 5, 6 |
        | Near limit 100% | 2.0% | 0.7% | 1.4% | 7, 5 |
        | Margin 0.01 | 1.1% | 0.6% | 0.8% | 7, 5 |
        | `N` 100 | 4.2% | 1.0% | 2.6% | 2, 10 |
        | Near limit 30%, margin 0.01 | 1.2% | 0.7% | 0.9% | 7, 6 |
        | Near limit 30%, `N` 100 | 3.0% | 1.4% | 2.2% | 6, 9 |
        | All three | 1.1% | 1.3% | 1.2% | 7, 7 |

        The margin of 0.01 comes nearest, 0.65% ± 0.52% (one standard error) better, but 0.4%
        ± 0.8% worse once the loop stops after five rounds.
      - **Stage 3 wasn't run:** with no setting changed there's nothing to try together.
      - **Decided with the maintainer (2026-12-28):** the loop stops after **5 rounds without a
        0.1% improvement, 16 at most,** the other settings stay as they were, and the remade
        generator cuts come out of the code.
      - **Done (2026-12-28).** The defaults, run as they are:
        - **The trials' 16 scenarios** give the replay's rounds exactly.
        - **Item 5's scenarios** meet its bar, Network 07's scenario 5 included, which had missed
          it. All 26 solutions are feasible and better than S4's:

          | Scenario | Item 5 | Now | Best round | Rounds |
          |---|---|---|---|---|
          | 01, 1 | 3.27e4 | 3.27e4 | 2 | 5 |
          | 01, 5 | 3.86e4 | 3.86e4 | 3 | 4 |
          | 03, 1 | 2.48e4 | 2.48e4 | 9 | 10 |
          | 03, 5 | 2.68e4 | 2.28e4 | 11 | 16 |
          | 05, 1 | 4.46e5 | 4.42e5 | 5 | 6 |
          | 05, 5 | | 4.12e5 | 10 | 11 |
          | 07, 1 | 5.93e4 | 5.93e4 | 10 | 11 |
          | 07, 5 | 7.42e4 | 6.68e4 | 10 | 16 |
          | 10, 1 | 6.56e5 | 5.72e5 | 8 | 9 |
          | 10, 5 | | 1.51e6 | 5 | 11 |

        - **The time,** for the three slowest, alone on the machine: Network 05's scenario 5 in
          240 s, and Network 10's 1 in 236 s and 5 in 424 s, its memory 5.4 GiB. Beside four other
          runs they took 712 to 918 s, so the survey's times need the large networks run alone.
        - **Tests:** the defaults, the five stalled rounds, and limits that move by less than
          `overload_mva` where an overload can't be avoided, a gap item 5's mutations had left. All
          8 mutations of the stopping rule and what counts as tightening are caught.
- [x] **The survey's bar,** written before it runs. Written 2026-12-28 with the maintainer, after
      item 6's trials on 46 scenarios.

      **The bar.** `YBUS_BENCH_AC=1 scripts/benchmark-scopf.sh` on all 240 scenarios (Networks
      01, 03 and 07 sixty each, 05 forty, 10 twenty): the `ac_scopf` example, each scenario in
      its own process, built with `rayon` (`par_ac_scopf`: the responses in parallel, the OPF
      serially), at the loop's defaults, limited to 3600 s and 12 GiB, on the i7-14700K.
      Networks 05 and 10 run one scenario at a time with the machine to themselves, and the
      others four at a time. Items 1 to 5 are hard: a miss goes to the maintainer before
      anything else is done, and the bar changes only with them. Items 6 to 10 are recorded,
      and each failure in them is diagnosed.
      1. **Every scenario is scored:** `ac_scopf` returns for all 240 within the limits, every
         contingency answered, and the evaluator's own score of the answer is the loop's.
      2. **The checks still hold:** the script first runs its data tests with
         `YBUS_REQUIRE_CASES=1`, `scopf_ac_test` among them, and stops if any fails.
      3. **Every solution is feasible** by S2's evaluator.
      4. **None scores worse than S4's,** by S4's committed record
         (`scopf-s4-responses-2026-12-25.csv`), nor than its own round 0. The second holds by
         the loop's choice of the best round, so a miss is a bug. On the trials' scenarios round
         0 is S4's answer within 1e-4, but on Network 07 27 to 47% lower, where item 1 answers
         the contingencies S4 left failing.
      5. **Every scenario takes at most 10 minutes,** the loop's time without the reading (item
         6's decision). One of Networks 01, 03 or 07 that's over is run again alone, and that
         time counts.
      6. **The score,** per scenario and network: the objective against S4's, `c_slack`'s and the
         solution's own generation cost, which no optimum is shown to reach but which shows what
         the penalties add. **One over 25% above its generation cost is diagnosed.** In the
         trials one was, Network 10's scenario 5 at 173%, the rest at most 17%.
      7. **The stops:** how many loops end by each `AcScopfStop`, and the rounds and the best
         round. Each `NotConverged` is diagnosed, round 0's above all. In the trials two of 46
         ended so.
      8. **The rounds' OPFs:** the fall-backs, the retries without the new cuts, and the
         iterations.
      9. **The responses at the best round,** by source, as S4's item 6, against S4's counts.
      10. **Times and peak memory:** the OPFs' and the responses', per round and in all. Round 0's
          time is S4's on this machine, so S4's survey isn't run again.

      **The first run missed item 5 (2026-12-28)** and met the other hard items: Network 10's
      scenario 2 took 634 s Offline and 642 s Real-Time, in 15 rounds. A round there grows from
      21 s to 49 s, its OPF from 2 s to 28 s, as the cuts reach 283. **Decided with the
      maintainer: 14 rounds at most, not 16,** the bar as it was, and the scenarios that went
      past 14 rounds run again. Replayed from the first run's rounds, no other rule changed:

      | Rounds at most | Slowest | Scenarios worse | By at most |
      |---|---|---|---|
      | 16 | 642 s | | |
      | 15 | 642 s | 5 | 0.9% |
      | **14** | 592 s | 8 | 1.1% |
      | 13 | 543 s | 23 | 10% |
      | 12 | 493 s | 27 | 10% |

      Two things to weigh: 592 s is only 8 s inside the limit, and the default was chosen on the
      survey's own scenarios.
- [x] **The survey:** the 240 scenarios scored by S2's evaluator, recorded in
      `docs/benchmarks/` against the bar, with the CHANGELOG entry. Its times are the
      i7-14700K's, where S1 to S5's were the i7-6600U laptop's, so S4's are taken from round 0
      (the bar's item 10).
      - **Done (2026-12-28),** the bar met on the second run
        ([`scopf-s6-ac-2026-12-28.md`](benchmarks/scopf-s6-ac-2026-12-28.md)): all 240 feasible
        and better than S4's, at 3.5% of its objective (the geometric mean), the slowest in 592 s.
      - **12 scenarios over 25% above their cost:** on Networks 05 and 10 a few responses
        discarded, many for a voltage a few 1e-3 p.u. past its bound; on Network 03 the OPF's
        balance residual and overloads.
      - **9 loops ended on a failed OPF,** 4 in round 0. Those 4 are feasible, and 3 solve with
        the loop's voltage margin.

- [x] **Round 0 again with the voltage margin,** when its OPF fails without it (a follow-up from
      the survey, taken up with the maintainer 2026-12-29). The margin's points all lie within the
      limits, so its solution is one of the untightened problem's. If it fails too, the first
      failure's answer stands, as now, and a round's record says whether its OPF had the margin.
      - **Done (2026-12-29),** by the bar below: the three loops expected to go past round 0 do,
        ending 27% to 32% lower. Network 05's 05R-10 scenario 6 fails with the margin too.
- [x] **Responses that hold a voltage bound** (likewise). Where a contingency's power flow leaves
      buses outside their emergency bounds, it's solved again with each such bus held at its
      bound, the reactive power that takes left as an imbalance at the bus, which the evaluator
      prices, where a voltage past its bound is infeasible at any size.
      - **In the power flow:** a voltage bound per bus for the distributed slack, switched as the
        reactive limits are: a bus that doesn't hold its voltage is held at a bound it passes,
        and let go once the bound no longer needs the imbalance.
      - **In the response:** the held solution stands if it's feasible and costs no more than the
        base case carried over. The source keeps the first power flow's excesses, so the loop's
        voltage targets tighten as before.
      - **The bar for both, written before they run:** the survey again, all 240 scenarios as
        before. 144 can change, those with a round holding a voltage discard or a failed round
        0. The other 96 are to give the survey's rounds exactly.
        1. The survey's hard items 1 to 5 hold.
        2. The survey's scenarios over 25% on Networks 05 and 10 with no failed power flow end
           within 25% of their cost, or are diagnosed.
        3. Of the four loops that failed in round 0, the three the margin solves go on past it.
        4. A scenario over 1% worse than in the survey is diagnosed.
      - **Done (2026-12-29),** the bar met
        ([`scopf-s6-ac-2026-12-29.md`](benchmarks/scopf-s6-ac-2026-12-29.md)): no response is
        discarded for a voltage in any round, and every scenario of Networks 05 and 10 is within
        25% of its cost, where nine weren't. 18 scenarios improve by over 1%, by up to 61%, none
        is worse by over 0.72%, and the 96 that couldn't change didn't.
      - **The slowest takes 394 s,** not 592 s: the loops reach their best in fewer rounds.
      - **What's left:** the power flows that don't converge, 32 at the best rounds, not
        diagnosed; and on Network 10's scenario 2 one bus held 2.3 p.u. short.

**Left for later:** responses that move the shunts, and contingencies inside the OPF, both
waiting on goal 7.

## Phase S7: The survey

- [x] **Covered by S6's survey** (decided with the maintainer, 2026-12-29): every scenario solved
      and scored by S2's evaluator, under a bar written before it ran, against `c_slack` and S4's
      record, with times
      ([`scopf-s6-ac-2026-12-28.md`](benchmarks/scopf-s6-ac-2026-12-28.md), and again with S6's
      follow-ups, [`scopf-s6-ac-2026-12-29.md`](benchmarks/scopf-s6-ac-2026-12-29.md)).

## Later

- **The competition's event scenarios and entrant scores** (deferred in S0, 2026-12-24), once
  the SCOPF is more mature. What's known (read 2026-12-24, from
  <https://data.openei.org/submissions/6153>):
  - **The scores:** `Challenge 1 Event 4 Final Scenario Results.xlsx`
    (`C1_E4_scenario_results_20200106.xlsx`, 318 kB) gives every team's score on every Final
    Event scenario, in two divisions (Real-Time and Offline networks), with an "ARPA-E
    Benchmark" column and each scenario's `c_slack` ("slack score"). It covers 20 networks: 17
    with 20 scenarios each, and Networks 40, 41 and 42 with 4. OEDI says the industry
    networks' data isn't public, which may be those three. Trial Events 1 to 3 have results
    files of their own.
  - **The scenarios:** `Challenge 1 Final Event Real-Time Synthetic Scenarios.zip` (171 MB) and
    `… Offline Synthetic Scenarios.zip` (145 MB), 340 scenarios each, 20 for each of 17
    networks. The reader hasn't been surveyed on them: that comes first, with a fetch script
    as `scripts/fetch-go-c1.sh` has.
  - **Comparable scores** need S2's evaluator to agree with the competition's.
- **Performance:** the contingency responses batched in parallel (`rayon`), and the time limits,
  if S0 decides to target them.
- **Challenge 2's model:** discrete shunt steps and the other features that challenge adds.
- **The C interface:** the SCOPF through `ybus_ffi`, after FFI phase F7's bindings.
