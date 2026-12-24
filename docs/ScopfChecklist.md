# Security-constrained OPF checklist

The roadmap for long-term goal 3 in [`LongTermGoals.md`](LongTermGoals.md): an optimal power flow
whose dispatch stays within limits, or pays for violating them, after each credible outage.
Its reference is the GO Competition's Challenge 1 formulation, whose data goal 4 reads
([`GoParserChecklist.md`](GoParserChecklist.md)). Started 2026-12-24 with its first phase planned
in detail. The later phases are coarse, and each is planned with the maintainer when its turn
comes. Each unchecked item of a planned phase is sized to be one commit.

**Decision points** are marked **(Decision)** and gathered in phase S0. None is decided yet.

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

To be decided with the maintainer before the phase that needs each. The recommendation, where
there is one, comes first.

- [ ] **(Decision) The formulation to target.** Challenge 1's, with its soft constraints,
      averaged contingency penalties and recourse (recommended: its data, evaluator and scoring
      exist, so results can be judged). Or a textbook preventive SCOPF: hard limits, no recourse,
      the base case dispatch feasible for every contingency. It's simpler, but has no reference
      results, and with hard limits it can have no solution where Challenge 1's soft ones still
      score.
- [ ] **(Decision) Where it lives.** A module of `ybus_powerflow`, `scopf`, beside `opf`
      (recommended, as `case::go` was decided). Or a crate of its own: a leaner `ybus_powerflow`,
      but another crate to version and publish.
- [ ] **(Decision) Keep the DC SCOPF phase (S5).** The goal's coarse plan put a DC preventive
      SCOPF first. It's cheap, reuses LODF and the DC outage machinery, and would test the
      screening loop before the AC phases need it. But Challenge 1 is AC throughout, so it's a
      stepping stone, not a deliverable.
- [ ] **(Decision) Reference results.** Whether the competition's per-scenario results (scores
      or objectives of the entrants) were published, and where. With them, the bar can compare
      against the best entrant's score; without them, only against `c_slack` and our own runs.
      To be found out before phase S7's bar.
- [ ] **(Decision) Timing.** Record times only (recommended, on this laptop), or aim at the
      competition's limits, which it set per division (Real-Time and Offline).

## Phase S1: Continuous switched shunts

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

**Decisions:**
- [ ] **(Decision) On by default, or an option.** Always on: only GO cases have switched shunts,
      so no MATPOWER result changes. Or an option, `SwitchedShunts::{Continuous, Fixed}`, with
      `Fixed` keeping today's behaviour, which is `psse2mpc`'s, for comparing with MATPOWER.
- [ ] **(Decision) Where BINIT lives.**
      - **(a) In `bus.bs_mvar` as now,** with the OPF subtracting it where a variable replaces
        it. The power flows and every current result stay unchanged, but the value is in two
        places.
      - **(b) Only in the switched shunts,** with the admittance matrix adding it. Cleaner, but
        every routine that builds the admittance matrix changes, and so does what a GO case's
        `bs_mvar` holds.
- [ ] **(Decision) The API break.** `Case` and `AcOpfSolution` aren't `#[non_exhaustive]`, so
      adding a field breaks code that builds them by struct literal: a minor release (0.6.0).
      Whether to mark them `#[non_exhaustive]` in the same release, so later fields don't break
      again.

**Settled by the scope above:** the power flows keep each shunt fixed at BINIT, since PSS/E's
discrete switching for voltage control is a power flow control loop. Discrete steps
(Challenge 2) are out of scope. The DC OPF and DC power flow don't read shunts.

**Items:**
- [ ] **The case model:** a `switched_shunt` list on `Case` (bus, status, BINIT, and the range
      in MVAr at 1 p.u.), empty from MATPOWER files, checked by `Case::validate`. `to_case`
      fills it from `RawCase`, as the BINIT decision says.
- [ ] **The AC OPF's variables:** one susceptance per in-service shunt, after the existing
      variables so a case without shunts keeps MATPOWER's layout bit for bit, bounded by its
      range. A cold start at BINIT, clamped into the range. A layout `Key` per shunt, so
      `map_start` carries it across outages.
- [ ] **The balance and its derivatives** (`opf/derivatives.rs`): the reactive balance gains
      `b_k·Vm_i²`; the Jacobian `2·b_k·Vm_i` (by Vm) and `Vm_i²` (by b); the Hessian
      `2·b_k·λq_i` on the Vm diagonal and `2·Vm_i·λq_i` across Vm and b. Through the kept
      evaluation plans, their parallel form and the kept KKT patterns. Tested against finite
      differences on a small case with shunts.
- [ ] **The pattern and the results:** `AcOpfModel::check_patterns` takes the set of in-service
      shunts as part of the pattern. `AcOpfSolution` gains each shunt's MVAr and its bound
      multipliers.
- [ ] **Tests:** a hand-built case whose optimum needs a shunt inside its range; the MATPOWER
      reference cases bit for bit; a warm start across an outage that keeps a shunt.
- [ ] **The survey:** the GO survey's AC items rerun, under a bar written first. Expected from
      the BINIT test: Offline Network 10's scenarios 2 to 4 converge. Recorded in
      `docs/benchmarks/`, with the CHANGELOG entry.

**Left out:** the C interface (FFI phase F7 can expose the list and the solution's values).

## Phase S2: The evaluator

Coarse. Our port of the competition's evaluation (F.1), so every later phase is judged as the
competition judged it, before there's anything to judge.
- **What it computes:** given a base case solution and each contingency's, it checks the
  bounds to 1e-4, recomputes the flows, `p_gk` by projection (86) and the minimal slacks, checks
  the reactive response (94, 95) to 1e-4, and gives feasibility and the objective (1).
- **`c_slack`** by D.3's construction, as the scoring needs it.
- **Reading and writing** `solution1.txt` and `solution2.txt` (E).
- **Cross-checked** against the competition's own `evaluation.py`, as `GoInstance` was against
  `data.py`: on our solutions, and on `c_slack`, which the competition's WorstCase code builds.
- **(Decision)** Whether to fetch the competition's evaluation code into `testdata/`, as
  MATPOWER is fetched, to run the cross-check in CI, or locally only, as `data.py` was.

## Phase S3: Soft limits and current ratings

Coarse. The single-network pieces of the formulation, as options of the existing OPFs, so that
Challenge 1's problem with no contingencies is solvable and scoreable.
- **Soft balance and flow limits:** three nonnegative slacks per constraint, each bounded and
  priced by its segment (Table 50), so the objective stays piecewise linear and convex.
  Network 05's failures, which reactive or voltage relaxations rescued, should become priced
  violations instead.
- **Line current ratings** (`√(p² + q²) ≤ R·v`) beside the MVA ratings, chosen per branch: lines
  current, transformers MVA.
- **(Decision)** How slacks enter the model: as variables with linear costs, as Challenge 1
  writes them, or folded into the existing piecewise-linear cost machinery. Also whether the
  soft mode is one option or one per kind of limit.
- **(Decision)** Whether soft limits stay off by default. Recommended: MIPS stays MATPOWER's
  unless asked.

## Phase S4: The contingency response

Coarse. One contingency's response to a given base case, the problem behind `solution2.txt`:
voltages, angles, reactive outputs, shunts and `Δ_k`, minimizing that contingency's penalty,
with the base case fixed. Each contingency is independent given the base case, so they batch
in parallel as `opf::batch` does, warm from the base case.
- **The real power response (86):** `p_gk` is a function of `Δ_k` alone, so the projection can
  be written as bounds and a few rows per generator, or handled by the complementarity
  technique below.
- **(Decision) The reactive response's complementarity (93 to 95):** an interior-point solver
  can't take a disjunction directly. The options to weigh:
  - **PV/PQ switching by repeated solves,** as `ac::ReactiveLimits` does for the power flow:
    each generator holds its voltage, and one at a limit is switched and the problem solved
    again. It reuses what we have, but the switching can cycle.
  - **A relaxed complementarity** (`x·y ≤ ε`, driven to 0), or a smoothing function, inside one
    NLP: one solve, but a degenerate problem for the solver.
  - **The big-M MIP (96 to 101):** out of scope, with no MIP solver.
- **(Decision) Prerequisite:** whether the warm-start fall-back (`OptimizationChecklist.md`)
  lands first, since every response starts warm, and the GO survey found warm starts that fail
  or run slower than cold.

## Phase S5: A DC SCOPF, and contingency screening

Coarse, and kept only if S0 decides so. The DC preventive SCOPF of the goal's coarse plan,
reshaped toward Challenge 1:
- **Post-contingency flows by LODF** (branch outages) and by participation (generator outages,
  `Δ_k` spread by `α_g`), as linear constraints on the base case dispatch, soft as in S3.
- **Screening:** solve with a few contingencies, check all of them by the fast DC machinery, add
  the worst, and solve again, until none is violated. This loop is what the AC SCOPF (S6) needs
  too, so it's tested here on the cheap model first.
- **(Decision)** The screening's rule: how many contingencies enter per round, and by which
  measure (largest violation, or penalty).

## Phase S6: The AC SCOPF

Coarse. The base case and the contingencies together. The full problem is too large to solve at
once on these networks: Network 10 has 7,977 buses and up to 2,402 contingencies, so a model
with every contingency's voltages would have about 19 million buses.
- **(Decision) The architecture.** The options to weigh:
  - **Screening with a subset:** the base case solved with a few contingencies' full models
    attached, the rest evaluated by S4's responses, and the worst added, as in S5.
  - **Decomposition:** the base case and the contingencies solved separately, coupled by cuts
    or penalties on the base case variables.
  - **Base case only, then responses:** S3's problem with tightened limits, then S4's responses.
    The simplest, and a baseline for the others.
- **(Decision) The KKT systems' size:** whether the subset problem's KKT matrices need the
  structure goal 6 studies, or the multifrontal LDLᵀ suffices at the subset sizes reached.
- **Scored** by S2's evaluator on every scenario.

## Phase S7: The survey

Coarse. Every scenario of the GO data solved and scored by S2's evaluator, under a bar written
before it runs: feasibility, the score against `c_slack`, and against the published results if
S0 finds them. Recorded in `docs/benchmarks/` with times, as the reader's survey was.

## Later

- **Performance:** the contingency responses batched in parallel (`rayon`), and the time limits,
  if S0 decides to target them.
- **Challenge 2's model:** discrete shunt steps and the other features that challenge adds.
- **The C interface:** the SCOPF through `ybus_ffi`, after FFI phase F7's bindings.
