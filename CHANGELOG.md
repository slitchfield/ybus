# Changelog

The notable changes to the four published crates of the `ybus` workspace: `ybus_sparse`,
`ybus_ipm`, `ybus_cuda` and `ybus_powerflow`. They share one version, so each release has one
entry here, with a subsection for each crate it changes. `ybus_ffi`, the C interface, isn't
published and isn't covered.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the crates
follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html). In the 0.x releases a minor
version bump (0.1 to 0.2) may break the API, and a patch bump doesn't.

## [Unreleased]

## [0.6.0](https://github.com/slitchfield/ybus/compare/v0.5.0...v0.6.0) - 2026-12-29

### Other

- Hold voltage bounds in the responses, and retry round 0 with the margin (S6)
- Lower the AC SCOPF's round limit to 14 (S6 item 8)
- Settle the AC SCOPF's defaults by trials (S6 item 6)
- Add the AC SCOPF's example and trial settings (S6 item 6)
- Add the AC SCOPF's loop, ac_scopf (S6 item 5)
- Tighten the base case's voltages by the responses (S6 item 4)
- Take the caller's linear constraints in the AC OPF (S6 item 3)
- Reuse the base case's Jacobian across the responses (S6 item 2)
- Answer the contingencies S4 left failing (S6 item 1)
- Keep every cut version, factor by LDLᵀ, and make the DC survey resumable
- Add the DC SCOPF's screening loop (S5 items 5 and 6)
- Add the DC contingency cuts (S5 item 4)
- Add the DC contingency check (S5 item 3)
- Add the caller's constraints to the DC OPF (S5 item 2)
- Add soft limits to the DC OPF (S5 item 1)
- Merge pull request #138 from slitchfield/dev/scopf-s4
- Record S4's survey: power flow responses on all 240 GO scenarios
- Write S4's survey bar, and add the responses to the SCOPF survey
- Answer each contingency by a power flow: scopf::response
- Switch voltage control both ways at reactive limits: ReactiveLimits::TwoWay
- Hold a distributed slack's generators within their real power limits
- Distribute the AC power flow's slack over weighted generators
- Trim the three slowest parallel-equals-serial tests
- Write S3's survey bar, and add the soft baseline to its script
- Defer the soft limits' robustness to goal 7, and check the data
- Add soft limits to the AC OPF, priced in Challenge 1's blocks
- Limit current-rated branches by current in the AC OPF
- Give each branch a rating kind: apparent power or current
- Write the evaluator survey's bar, and its script
- Cross-check the evaluator against evaluation.py
- Carry a base case over to the contingencies, for the baseline
- Build the c_slack solution and score with it
- Port the competition's evaluator
- Read and write the SCOPF's solution files
- Add the SCOPF's solution types
- Fall back from MIPS to the predictor-corrector method in the OPFs
- Rework the GO survey's diagnosis for continuous switched shunts
- Make switched shunts AC OPF variables, with a Fixed opt-out
- Keep switched shunts in a list of their own on Case
- Mark Case and the OPF solutions non_exhaustive, and add Case::new

### Added

#### `ybus_powerflow`

- **`Case::new(base_mva)`,** an empty case to push rows into, now that `Case` can't be built
  by struct literal outside the crate.
- **`Case::switched_shunt`, a list of `SwitchedShunt`s** (goal 3, phase S1): each with its bus,
  status, setting and the range it can be set to, which an OPF will be able to choose within.
  Empty for a MATPOWER case. `Case::validate` checks each one's bus. The AC power flow and AC
  OPF hold each in-service one at its setting, as part of its bus's shunt.
- **`SwitchedShunts`, in `AcOpfOptions`** (goal 3, phase S1): with `Continuous`, the default,
  the AC OPF makes each in-service switched shunt a variable, its susceptance chosen within its
  range and adding `b·Vm²` to its bus's reactive power, as Challenge 1's formulation does.
  `Fixed` holds each at its setting, as before. `AcOpfSolution` reports each one's susceptance
  (`switched_bs_mvar`) and its range's multipliers (`mu_bmin`, `mu_bmax`). A case without
  switched shunts, every MATPOWER case, solves exactly as before.
- **`AcOpfModel::with_options`,** a model built for the options' `switched_shunts`, which
  decides its structure. `AcOpfModel::new` builds for the default, and a solve with options
  that choose otherwise is refused with the new `PowerflowError::OptionsMismatch`. A kept
  model also refuses a case whose switched shunts' buses, statuses or number differ, with
  `TopologyMismatch`.
- **A solver fall-back, `fallback` in `AcOpfOptions` and `DcOpfOptions`** (goal 3, phase S1):
  when the OPF's solver ends without converging, the OPF solves the problem again, cold, with
  the fall-back, by default the predictor-corrector method at its `mehrotra()` settings. Set it
  to `None` for the failure as it ended, or to any `OpfSolver`, so either order is possible.
  The solutions' new `first_attempt` holds the first solver's result when the solve fell back,
  and `solver`, `status` and `iterations` are then the fall-back's. A refusal isn't retried.
  The `mehrotra()` presets have no fall-back.
- **The `scopf` module, with `ScopfSolution`** (goal 3, phase S2): a solution of a GO
  Challenge 1 instance, as the competition's `solution1.txt` and `solution2.txt` hold it. It's
  the base case's `OperatingPoint` (each bus's voltage and switched shunt susceptance, and each
  generator's output) and one `ContingencySolution` per contingency, with its real power change
  `Δ_k`. `OperatingPoint::from_ac_opf` builds a base case from an AC OPF of the instance's case,
  and `ScopfSolution::check` checks that a solution fits its instance, with the new
  `PowerflowError::SolutionMismatch`.
- **The SCOPF's solution files** (`scopf::solution_files`): `solution1.txt` and
  `solution2.txt` read and written, as `ScopfSolution::read_files` and `write_files` or on any
  reader or writer.
  - Reading follows the competition's evaluator: rows in any order, and IDs and labels
    compared without quotes or blanks.
  - Errors name the file and line, with the new `GoFile::Solution1` and `GoFile::Solution2`.
  - Floats are written in their shortest form that reads back exactly. A value that isn't
    finite is refused with the new `PowerflowError::WriteFailed`, which also reports I/O
    errors.
- **The competition's evaluator, ported** (`scopf::evaluation`): `evaluate`, or an
  `Evaluator` set up once per instance, scores a `ScopfSolution` as `evaluation.py` did.
  - It returns the objective, cost and penalty, feasibility, and the largest soft and hard
    violations. It also gives the base case's and each contingency's penalty and largest
    violation of each kind, and where it is.
  - It follows `evaluation.py` where the formulation document differs. A contingency's
    participating generators are those in the areas it touches. Table 50's blocks are sizes
    of 2 and 50, so the top price starts past 52 MW.
  - `evaluate_base`, `evaluate_contingency` and `contingency_real_power` score one part at
    a time.
  - It agrees with `evaluation.py` on all 240 Original Dataset scenarios, for both
    `c_slack` and the baseline: objectives within 3e-11 relative. A data-gated test checks
    `c_slack` against `evaluation.py`'s recorded numbers. The new `scopf_evaluate`
    example scores one scenario, and `scripts/benchmark-scopf.sh` scores every scenario
    (`docs/benchmarks/scopf-s2-evaluation-2026-12-25.md`). There, every baseline is
    feasible, and scores at most 1.4e-2 of `c_slack`.
- **`c_slack` and the score** (`scopf`): `ScopfSolution::c_slack` builds the competition's
  WorstCase solution, which meets every hard constraint, and `Evaluator::c_slack` evaluates
  it. `ScopfSolution::carry_over` carries any base case over to the contingencies the same
  way. From an AC OPF's base case, that's S2's baseline. `Evaluation::score` then gives a
  scenario's score: `c_slack` for an infeasible solution, and otherwise the smaller of its
  objective and `c_slack`.

- **Current ratings in the AC OPF** (goal 3, phase S3): a branch whose `rating_kind` is
  `RatingKind::Current` is limited to `|S| ≤ R·Vm` at each end, the limit MATPOWER's
  `opf.flow_lim = 'I'` sets for a whole case, `|I| ≤ R`. On case30 with every branch so rated,
  the optimum agrees with MATPOWER's within 1.2e-8 of the objective. `mu_sf` and `mu_st` stay
  per MVA of rating. A kept `AcOpfModel` refuses a case whose current-rated branches differ
  from its own.

- **Soft limits in the AC OPF, `soft_limits` in `AcOpfOptions`** (goal 3, phase S3): each
  bus's real and reactive balance and each branch's flow limit may be violated at a price, a
  `Penalty` of blocks, each with its size and price, as the GO Competition's Challenge 1 prices
  them. Each kind is set separately, and all are hard by default, so the OPF is unchanged
  unless one is set. A soft constraint has a slack per block and direction, so the objective's
  penalty is the formulation's exactly. A branch's two ends share its slack, which is added to
  its rating: `|S| ≤ R + s`, or `R·Vm + s` for a current rating. The solution reports each bus's
  `p_imbalance_mw` and `q_imbalance_mvar`, each branch's `overload_mva`, and the `penalty`,
  which `objective` includes. A kept `AcOpfModel` is built for each kind's number of blocks,
  and reads their sizes and prices on each solve. On case30 with twice its load, past what its
  generators can make, the hard OPF fails; with soft limits at Challenge 1's prices, the
  predictor-corrector fall-back converges, supplying 61 MW from outside the network.
- **`PowerflowError::InvalidPenalty`,** for a `Penalty` that isn't convex, or that has no
  blocks, a size that isn't positive, or a price that's negative or not finite.
- **Challenge 1's soft limits, `scopf::evaluation::base_case_soft_limits()`** (goal 3, phase
  S3): Table 50's blocks at the base case's weight, every kind on, so an AC OPF minimises the
  base case's cost and penalty as the evaluator scores them. `scopf_evaluate --soft` scores
  that OPF's base case too, and `scripts/benchmark-scopf.sh` passes it. Surveyed on all 240
  Original Dataset scenarios (`docs/benchmarks/scopf-s3-soft-limits-2026-12-25.md`): the
  current ratings remove every current-rating penalty S2's survey found, and every baseline
  is feasible. With the soft limits, though, MIPS converges on none: the predictor-corrector
  fall-back converges on 205 and fails on 35 of Network 05's 40. Their robustness is left to
  goal 7's solver.
- **A distributed slack in the AC power flow, `AcModel::solve_distributed`** (goal 3, phase
  S4), and `ac_power_flow_distributed`: the slack spread over generators by a
  `DistributedSlack`'s weights, one per generator, as pandapower's `distributed_slack`
  spreads it. Newton's method gains one unknown, `Δ`, and the reference bus's real power
  balance. Each weighted generator's output is its schedule plus its weight times `Δ`, which
  the solution reports as `delta_mw`. With GO Challenge 1's participation factors as the
  weights, `Δ` is the formulation's `Δ_k`. Newton's method only, with reactive limits ignored,
  on a network of one island; the other cases are refused as `InvalidSlack`.
  - **Real power limits,** with `real_power_limits` (off by default, as pandapower's
    `enforce_p_lims`): a weighted generator whose share would take it past a limit is held
    at it, and let go once it's back within, solving again until none changes, so each
    output is Challenge 1's projection, `max(pmin, min(pmax, pg + α·Δ))` (equation 86). The
    solution lists the held generators in `real_limited_generators`. New errors:
    `RealPowerLimitsInfeasible`, when every weighted generator is held, and
    `SwitchingDidNotSettle`, when the holding doesn't settle.
  - **What's left when every weighted generator is held,** with `imbalance_weights` (`None`
    by default; goal 3, phase S6): the buses take it, by one weight each, instead of
    `RealPowerLimitsInfeasible`. `AcSolution::imbalance_mw` reports the total. A held
    generator that could take it after all is let go.
- **Two-way reactive limits, `ReactiveLimits::TwoWay`** (goal 3, phase S4): GO Challenge 1's
  PV/PQ condition (equations 93 to 95), which MATPOWER's `enforce_q_lims` doesn't meet. A bus
  past its generators' reactive limits is made PQ with them at their limits, as MATPOWER does,
  and holds its voltage again once its voltage passes its set point the wrong way for the
  limit, which MATPOWER never does. Newton's method, with the distributed slack, where it
  settles together with the real power limits, or with the reference bus's (`AcModel::solve`
  takes the first generator at the first reference bus as the only weight). The reference
  bus may switch too, keeping the angles fixed. On case2383wp, MATPOWER's `AllAtOnce` holds
  266 generators and ends with the condition broken by up to 0.089 p.u.; `TwoWay` lets 18
  go and meets it.
- **Each contingency's response by a power flow, `scopf::response`** (goal 3, phase S4), as
  PowerModelsSecurityConstrained.jl answers Challenge 1's contingencies. Given a base case,
  `respond` answers one contingency and `respond_all` (`par_respond_all` with `rayon`) every
  one. Each is solved by the distributed slack over the contingency's participating
  generators, weighted by their factors and held within their real power limits, with
  `TwoWay` reactive limits around the base case's voltages and the switched shunts at the
  base case's values. Where the power flow fails, or no generator participates, or its
  response breaks a hard constraint or pays more than carrying the base case over, the
  response is the carried-over one, and `ResponseSource` says why. On GO Network 01's first
  scenario, from the AC OPF's base case, 305 of the 377 contingencies are answered by the
  power flow, and the objective falls from 34.1 million to 10.2 million, still feasible.
  - **The base case's Jacobian is reused** (goal 3, phase S6): laid out, ordered and factored
    once, with each response starting from a copy of its factors. Answering all 2,402 of GO
    Network 10's contingencies on 28 threads takes 20.8 s, against 46.2 s without the reuse.
  - `Evaluator::instance` and `Evaluator::participating_generators` (`G_Pk`).
  - `scopf_evaluate --respond` scores the responses too, and `scripts/benchmark-scopf.sh`
    passes it with `YBUS_BENCH_RESPOND=1`. Surveyed on all 240 Original Dataset scenarios
    (`docs/benchmarks/scopf-s4-responses-2026-12-25.md`): the power flow answers 83% of the
    245,702 contingencies, every solution stays feasible, and the summed objective falls to
    27% of the carried-over baseline's. Most of the rest fall back for a voltage past its
    emergency bounds, which only an OPF's response could avoid.
  - **Two kinds of failure answered since that survey** (goal 3, phase S6): participants all
    held at their limits, what's left spread evenly over the buses and reported in
    `ResponseSource::PowerFlow`'s `imbalance_mw`; and an outage that leaves a bus with
    nothing at it, solved without the bus. On GO Network 07's first scenario, the 52
    contingencies that failed are now answered, and the contingency penalties fall by 30%.
- **Soft limits in the DC OPF, `soft_limits` in `DcOpfOptions`** (goal 3, phase S5): S3's
  `SoftLimits`, of which the DC OPF takes the real power balance and the flow limits, as the
  AC OPF takes them: a slack per block and direction, bounded by the block's size and priced
  at its price, so the penalty is the formulation's exactly. A reactive balance is refused with
  `PowerflowError::InvalidPenalty`. All are hard by default, so the OPF is unchanged unless one
  is set. `DcOpfSolution` reports each bus's `p_imbalance_mw`, each branch's `overload_mw`, and
  the `penalty`, which `objective` includes.
- **`DcOpfOptions::with_soft_limits`,** the default options with soft limits and the objective
  scaled by `cost_mult` = 1e-4 in both solvers, as the AC OPF scales it. Unscaled, as
  MATPOWER's DC OPF runs and the default options keep, Table 50's last price, 1e6 $/MW-hr,
  makes both solvers fail on their first step on case30; scaled, MIPS converges itself, also
  on case30 with twice its load, which the hard OPF can't supply.
- **`DcOpfModel::with_options`,** a model built for the options' soft limits' number of blocks
  of each kind, which decide its structure, as `AcOpfModel::with_options`. `DcOpfModel::new`
  builds for the default, and a solve with options that choose otherwise is refused with
  `PowerflowError::OptionsMismatch`.
- **Constraints of the caller's in the DC OPF, `constraints` in `DcOpfOptions`** (goal 3,
  phase S5): `opf::LinearConstraint`s, `lower ≤ Σ coefficient·variable ≤ upper` over the angles
  and outputs (`OpfVariable::Va` and `Pg`, by case row), as MATPOWER's `mpc.A`, `mpc.l` and
  `mpc.u`, but in the case's units, degrees and MW. Each is hard, or soft with a `Penalty`
  priced above its upper bound and below its lower, as the soft limits are. `DcOpfSolution`
  reports each one's `constraint_value`, its bounds' multipliers (`mu_constraint_lower` and
  `mu_constraint_upper`) and its `constraint_violation`, and `penalty` includes the soft
  ones'. A kept `DcOpfModel` is built for their number and each one's blocks, and a warm start
  maps them by their position. The new `PowerflowError::InvalidConstraint` refuses one with no
  terms, a coefficient that isn't finite, bounds no value meets, or a term on a variable the
  OPF doesn't choose (an isolated bus's angle, or a generator that's out of service or at an
  isolated bus).
- **Constraints of the caller's in the AC OPF, `constraints` in `AcOpfOptions`** (goal 3,
  phase S6): the same `LinearConstraint`s, hard or soft, on the voltage magnitudes and reactive
  outputs too (`OpfVariable::Vm`, in p.u., and `Qg`), which the DC OPF refuses as
  `InvalidConstraint`. `AcOpfSolution` reports them as `DcOpfSolution` does, and a kept
  `AcOpfModel` is built for their number and each one's blocks. With none, the default, every
  case solves exactly as before.
- **The base case's voltages tightened by the responses, `scopf::voltage::VoltageTargets`**
  (goal 3, phase S6): a hard margin at every bus, and a soft target at each bus that the
  contingencies' responses leave past its emergency bounds, its base case voltage less its
  largest excess, as `LinearConstraint`s for the next AC OPF. `Fallback::Infeasible` lists the
  excesses, as `voltage_excess`. On GO Network 01's first scenario two rounds take the objective
  from 7.2 million to 93 thousand $/h. The new `PowerflowError::InvalidMargin` refuses a margin
  that's negative or not finite.
- **The AC SCOPF, `scopf::ac::ac_scopf`** (goal 3, phase S6, and `par_ac_scopf` with `rayon`): a
  loop around one AC OPF. Each round solves the base case, answers every contingency by a power
  flow, scores the solution by the competition's evaluator, tightens what the responses broke
  (voltages by `VoltageTargets`, overloads by soft cuts whose limits follow the responses' AC
  loadings) and solves again. `AcScopfSolution` holds the best round's solution, its evaluation
  and every round's record, so it never scores worse than the untightened AC OPF's. It stops as
  `AcScopfStop` says. A round whose OPF fails is tried once without its new cuts. Its OPFs
  factor by the pivoted LDLᵀ with AMD, the fall-back correcting its inertia. On GO Network 01's
  first scenario the objective falls from 10.2 million to 32.7 thousand $/h, and on Network
  10's from 19.0 million to 572 thousand.
  - If round 0's OPF fails, it's tried again with the voltage margin. `AcScopfRound::margin`
    says whether a round's OPF had it.
  - It stops after 5 rounds without a 0.1% improvement, 14 at most, as trials on Challenge 1's
    five networks and their survey settled (`docs/ScopfChecklist.md`).
  - The `ac_scopf` example, and `scripts/benchmark-scopf.sh`'s `YBUS_BENCH_AC=1` mode, which
    runs it at any settings.
  - Surveyed on all 240 scenarios of Challenge 1's original bundles
    (`docs/benchmarks/scopf-s6-ac-2026-12-29.md`): every solution is feasible and better than
    S4's, at 3.4% of its objective by the geometric mean, in at most 394 s on an i7-14700K.
- **Voltage bounds in the distributed slack, `DistributedSlack::voltage_bounds`** (goal 3, phase
  S6): a bus that would pass its bound is held at it, its reactive power left out of balance by
  what that takes (`AcSolution::voltage_held`). `scopf::response` uses it for a contingency whose
  power flow takes a voltage past its emergency bound, which was discarded for the base case
  carried over before. `ResponseSource::PowerFlow` reports `voltage_held` and the
  `voltage_excess` it had without that, and `SourceCounts` counts them.
- **`DcCheck::output_cuts`** (goal 3, phase S6): the DC contingency cuts written on the
  generators' outputs alone, for an AC OPF.
- **The DC contingency check, `scopf::dc::DcCheck`** (goal 3, phase S5): for a base case DC
  point, the OPF's angles and outputs, each contingency's post-outage DC flows and their
  overloads against the contingency ratings (RATE_C): its worst branch, how many branches are
  over and by how much in all, and `Δ` for a generator outage. A branch outage moves its flow
  by an LODF column; a generator outage is made up by its participants as the evaluator's
  response sets their outputs, with `Δ` found exactly. An outage that islands the network,
  or whose participants can't make up the lost output, is reported unchecked, with why.
  `post_outage` gives one contingency's flows, and `par_check` (feature `rayon`) checks in
  parallel, bit for bit. On Network 01's first scenario, every contingency's flows match a
  DC power flow of its outage within 7.2e-12 MW; on Network 10's, its 2,402 contingencies are
  checked in 1.2 s, or 0.63 s in parallel, in a test build (opt-level 1).
- **DC contingency cuts, `DcCheck::cut` and `DcCheck::cuts`** (goal 3, phase S5): a
  contingency's post-outage flow on a branch as a `LinearConstraint` on the base case's angles
  and outputs, bounded by the branch's contingency rating, for a DC OPF to keep. A branch
  outage's is exact at any point; a generator outage's is linearised at the response the check
  finds, its participants at a limit held there, exact wherever the same ones are at their
  limits. `cuts` makes several from one factorization (43 on Network 10 in 58 ms, against
  3.0 s one at a time). `scopf::evaluation::contingency_flow_penalty` prices a cut as the
  evaluator would charge its violation, and the new `PowerflowError::InvalidCut` refuses one
  that can't be written: for a contingency whose flows aren't checked, its own outaged branch,
  or a branch out of service.
- **The DC SCOPF by contingency screening, `scopf::dc::dc_scopf`** (goal 3, phase S5, and
  `par_dc_scopf` with `rayon`): round 0 is the DC OPF with the base case's soft limits
  (`dc_scopf_soft_limits`, the real balance and flow limits at δ × Table 50); each round checks
  every contingency, cuts the `N` largest of each contingency's worst overload whose pair isn't
  settled (cut, and the cut matching the check, so the OPF chose to pay it), and solves again.
  A pair already cut whose cut no longer matches (a generator outage's, made at another
  dispatch) gets another version beside its others, outside the `N`. Each round's DC OPF
  factors its KKT matrix by the pivoted LDLᵀ, which the cuts' dense rows don't slow as they
  slow LU.
  It stops when no candidate is left (`DcScopfStop::Secure`), at its round limit, or when a
  round's OPF doesn't converge, keeping the last converged round. `DcScopfSolution` holds the
  dispatch, the cuts, the last check and each round's record: cuts, costs, penalties, overloads
  and times. A new `PowerflowError::InvalidOption` refuses a setting that can't be used. The
  defaults (50 cuts a round, warm-started rounds, a 1e-3 MW tolerance, 20 rounds) are from
  trials on GO Networks 01 and 10, where every setting tried ended secure: Network 10 in 7
  rounds, 92 cuts and 38.7 s in a release build, its generation cost 0.59% over round 0's. The
  fall-back's LDLᵀ is ordered by AMD too.
  - The `dc_scopf` example, and `scripts/benchmark-scopf.sh`'s `YBUS_BENCH_DC=1` mode, which
    runs it. Surveyed on all 240 Original Dataset scenarios
    (`docs/benchmarks/scopf-s5-dc-2026-12-26.md`): every scenario ends secure, in 3 to 11
    rounds, its check matching a DC power flow within 1.2e-9 MW, at a median cost 0.002% to
    9.6% over the DC OPF's by network, in 30 min with two scenarios at a time.
  - `scripts/benchmark-scopf.sh` records each scenario's result as it ends, resumes an
    interrupted survey with `YBUS_BENCH_RESUME=1`, and runs `YBUS_BENCH_JOBS` scenarios at
    once.

### Changed

#### `ybus_powerflow`

- **The AC OPF's results change for GO cases,** whose lines are now limited by current, as
  Challenge 1 limits them (see `rating_kind` and current ratings above). A case read from a
  MATPOWER file is unchanged, bit for bit.
- **The AC OPF's results change for GO cases with switched shunts,** which are now variables
  by default (see `SwitchedShunts` above). `SwitchedShunts::Fixed` gives the earlier results,
  bit for bit. On the 240 GO Challenge 1 scenarios, with the fall-back below, the AC OPF fails
  on 6 base cases instead of 42, and every converged objective but 3 is lower, those 3 within
  7.3e-8 (`docs/benchmarks/scopf-s1-shunts-2026-12-24.md`).
- **A solve that MIPS doesn't finish now falls back to the predictor-corrector method by
  default** (see `fallback` above), and returns its result. Where the fall-back converges, a
  solve that used to fail now converges, with prices that may differ more from MATPOWER's than
  MIPS's would. A solve MIPS converges on is unchanged, bit for bit. `fallback: None` gives the
  earlier results, failures included.
- **Breaking: `Case`, `AcOpfSolution` and `DcOpfSolution` are `#[non_exhaustive]`** (goal 3,
  `docs/ScopfChecklist.md` phase S1), so later fields don't break code again. Code outside the
  crate can no longer build them by struct literal, or match them without `..`. Build a case
  with `Case::new` and push its rows, or read one from a file. Fields are still public, and
  reading and changing them is unaffected.
- **Breaking: a GO case's switched shunts are no longer in `Bus::bs_mvar`.**
  `RawCase::to_case` puts each in `Case::switched_shunt` instead, with BINIT as its setting, and
  `bs_mvar` holds the fixed shunts only. Power flow and OPF results are unchanged, bit for bit:
  the admittances add each in-service switched shunt's setting where `bs_mvar` held it. Code
  that reads a GO case's `bs_mvar` for the bus's whole shunt needs to add the switched shunts.
- **Breaking: `AcOpfOptions` is no longer `Copy`,** since its `soft_limits` hold their blocks
  in a `Vec` (goal 3, phase S3). Clone it where it was copied. `AcOpfSolution` has new fields,
  which its `#[non_exhaustive]` allows.
- **Breaking: `Branch` has a new field, `rating_kind`** (goal 3, phase S3): a `RatingKind`
  that says whether the branch's ratings limit its apparent power (`ApparentPower`, the
  default) or its current (`Current`, `|S| ≤ R·Vm` at each end). Code that builds a `Branch`
  by struct literal needs the field, or `..` from an existing branch. MATPOWER files read as
  `ApparentPower`. A GO case's lines read as `Current` and its transformers as
  `ApparentPower`, as Challenge 1 rates them.
- **Breaking: `AcSolution` is `#[non_exhaustive]`, with new fields, `delta_mw` and
  `imbalance_mw`** (goal 3, phases S4 and S6): the distributed slack's `Δ`, `None` with the
  reference bus's slack, and what it leaves unbalanced. Code outside
  the crate can no longer build one by struct literal, or match it without `..`.
- **Breaking: `DcOpfOptions` is no longer `Copy`,** since its `soft_limits` hold their blocks
  in a `Vec` (goal 3, phase S5), as `AcOpfOptions` in S3. Clone it where it was copied.
  `DcOpfSolution` has new fields, which its `#[non_exhaustive]` allows.

## [0.5.0](https://github.com/slitchfield/ybus/compare/v0.4.2...v0.5.0) - 2026-12-24

The GO Competition Challenge 1 reader's last step (`docs/GoParserChecklist.md`, goal 4,
phase G5), which completes it: the participation factors from `case.inl`, the contingencies
from `case.con`, and `GoInstance`, a whole instance read and checked together. Also two
changes to the OPF's defaults, found by the survey that closed the goal.
- **Why a minor release:** cargo-semver-checks reports the API changes as compatible, but two
  defaults change results for the same input, which the check can't see:
  - **The OPF ties identical generators' outputs.** On a case with identical units at one
    bus, the solver's path and iterations differ, and solves that failed may converge. A case
    without them solves exactly as before.
  - **MIPS's default `warm_shift` is 1e-6,** from 1e-4, which changes every warm-started solve
    with the default options. Cold starts are unchanged.
- **Checked** in all 240 scenarios of the GO data:
  - **By the tests CI runs:** each reads, and its counts match ones taken independently.
  - **Against the competition's own reader, `data.py`,** locally: every generator's cost and
    participation factor, and every contingency, agree.
  - **By a survey** (`docs/benchmarks/go-c1-reader-2026-12-24.md`): every DC OPF converges, and
    every AC OPF failure is diagnosed.
- **`ybus_sparse` and `ybus_cuda`** are unchanged apart from their READMEs, released at the
  shared version.

### Added

#### `ybus_powerflow`

- **`RawParticipation`, reading `case.inl`,** the GO Challenge 1 participation factors (goal 4,
  phase G5). `RawParticipation::parse`, `from_bytes` and `from_path` read each record's I, ID
  and R with its line, and `RawParticipation::to_factors` resolves them through the `GoKeys`
  into each generator's factor, in generator order.
  - **As the formulation's A.4 reads it:** a generator without a record has a factor of 0,
    since only the nonzero factors need be listed, and a negative R is an error.
  - **Strict:** a record for a generator `case.raw` doesn't have, a second record for one, and
    a file without its terminator are errors naming the line. ID is read with or without
    quotes, as `case.rop`'s GENID is.
- **`Contingencies`, reading `case.con`,** the GO Challenge 1 contingencies (goal 4, phase G5).
  `Contingencies::parse`, `from_bytes` and `from_path` read each `Contingency`: its label and
  its event, a `ContingencyEvent::Branch` or `ContingencyEvent::Generator`, or none.
  `Contingency::to_outage` maps it through the `GoKeys` onto the `OpfOutage` of its element's
  case row, ready for `ac_opf_outages` and `dc_opf_outages`, and `Contingencies::to_outages`
  maps them all.
  - **A contingency with no event** is an outage of nothing, the base case, and one of an
    element already out of service maps to its row like any other.
  - **Strict:** anything but the two events Challenge 1 uses, a second event, a repeated label,
    a blank line, a missing final `END` and an element `case.raw` doesn't have are errors naming
    the line. Branches are looked up in the direction written.
- **`GoInstance`, a whole GO Challenge 1 instance** (goal 4, phase G5): the network as read,
  the `Case` with each generator's cost from `case.rop`, the `GoKeys`, the participation
  factors, and the contingencies each with its `OpfOutage`, all checked to fit together.
  - **`GoInstance::from_paths`** reads it from the four files' paths, and
    **`GoInstance::from_scenario_dir`** from a scenario folder of the GO datasets, finding the
    files through its network folder's `inputfiles.ini`, whose errors name the new
    `GoFile::InputFiles`.
  - **`GoInstance::contingency_case`** gives the case with the contingency limits, the
    emergency ratings (RATEC) and voltage limits (EVHI and EVLO), for `ac_opf_outages` and
    `dc_opf_outages`.
- **The GO Challenge 1 reader is complete** (goal 4), with a section and an example in the
  crate's README. A survey of all 240 scenarios of the two original datasets checked it:
  each reads, matches the data's counts and the formulation's balance equations, and solves
  the DC OPF (`docs/benchmarks/go-c1-reader-2026-12-24.md`).
  - **What it doesn't model:** Challenge 1's switched shunts are continuous, and the `Case`
    fixes each at its BINIT. That's why 3 of the Offline scenarios' AC OPFs fail: those files
    set every BINIT to 0.
- **`opf::ties`, identical generators:** in-service units at the same bus with the same limits
  and costs.
  - **`identical_generators`** finds their groups.
  - **`IdenticalGenerators`,** a new field of `DcOpfOptions` and `AcOpfOptions`, chooses whether
    the OPF ties their outputs (`Tied`, the default; see Changed) or not (`Independent`).
  - **`marginal_ties`** is the tie analysis of a solve's point: the units inside a linear
    piece of their cost and off their limits, grouped by equal marginal cost, across the
    network for the DC OPF and by bus for the AC OPF (`OpfModel`). For a failed solve, it says
    whether a tie may be the cause.
  - The `opf_survey` example and `scripts/benchmark-opf.sh` take the option
    (`--identical-generators`, `YBUS_BENCH_IDENTICAL`) and record the groups and a failed
    solve's marginal ties.

### Changed

#### `ybus_powerflow`

- **The OPF ties identical generators' outputs by default.** Units at one bus with the same
  limits and costs are interchangeable: where their marginal cost is the price, any split of
  their output costs the same. The optimum isn't unique, the KKT matrix becomes singular near
  it, and MIPS can fail, as MATPOWER's does. It failed 13 of the 20 DC OPFs of bundle 1's
  Network 10 in the GO Challenge 1 data.
  - **The fix:** linear rows `Pg_i = Pg_lead` (and `Qg_i = Qg_lead` in the AC OPF) take the tie
    away. All 20 now converge.
  - **What's unchanged:** outputs, prices and objective agree with MATPOWER's within MIPS's
    tolerance. On a case with groups, the solver's path and iteration count differ.
  - **The opt-out:** `IdenticalGenerators::Independent` keeps MATPOWER's formulation, step for
    step. A case without identical generators solves exactly as before.

#### `ybus_ipm`

- **MIPS's default `warm_shift` is now 1e-6, from 1e-4.** A cold start is unchanged; a warm
  start, such as `BatchStart::Warm` and `OpfStart::Warm` or `Mapped` with the default
  options, now starts nearer the previous solution.
  - **Why:** at 1e-4, the warm-started AC contingencies of the GO Challenge 1 data's Networks
    03 and 07 failed in 21 of 23 scenarios, where the cold solves converged. At 1e-6 all 23
    converge, to the cold solve's optimum within 1.1e-8, in about half the iterations. 1e-6
    also had the fewer regressions and the larger speedups in both earlier warm-start surveys.
  - **The trade-off:** no shift is free of failed warm starts. At 1e-6 a few outages of
    case2383wp and case3120sp fail warm where they converge cold, 4 to 5 of about 1,100 in
    each outage survey; at 1e-4 it was case9241pegase's AC and the GO networks. Where that
    matters, set `warm_shift`, or re-solve a failed warm start cold. A fall-back in the
    library is left for later (`docs/OptimizationChecklist.md`, "Warm starts for OPF
    sequences").
  - **The predictor-corrector method's default stays at 1e-4,** still provisional.

## [0.4.2](https://github.com/slitchfield/ybus/compare/v0.4.1...v0.4.2) - 2026-12-22

The GO Competition Challenge 1 reader's fourth step (`docs/GoParserChecklist.md`, goal 4,
phase G5): the generators' costs, read from `case.rop`. Also two fixes from reviewing the
conversion released in 0.4.1.
- **Why a patch release:** the changes are new API and two errors for broken files, which
  cargo-semver-checks reports as compatible. Nothing else changes, and results don't: neither
  fix's case occurs in the GO data, and MATPOWER files are read as before.
- **Checked** against a hand-written fixture, and in all 240 scenarios of the GO data, which CI
  runs: every generator's cost resolves, and the counts of records, points and curve shapes
  match ones taken independently. Every curve in the data is convex, as the OPF's piecewise
  linear costs need.
- **`ybus_sparse`, `ybus_ipm` and `ybus_cuda`** are unchanged, released at the shared version.

### Added

#### `ybus_powerflow`

- **`RawCosts`, reading `case.rop`,** the GO Challenge 1 generator costs (goal 4, phase G5).
  `RawCosts::parse`, `from_bytes` and `from_path` read the generator dispatch units, active
  power dispatch tables and piecewise linear cost tables faithfully, each record with its line,
  and `RawCosts::to_gencost` resolves each generator's chain through the `GoKeys` into a
  `GenCost::PiecewiseLinear`, in generator order, for `Case::gencost`.
  - **Strict:** a record in one of the 13 sections Challenge 1 doesn't use, a broken chain, a
    repeated table, a generator without a dispatch unit, and cost points whose X doesn't
    increase are errors naming the line.
  - **GENID** is read with or without quotes: the formulation quotes it, and the data doesn't.

### Fixed

#### `ybus_powerflow`

- **`RawCase::to_case` refuses two kinds of broken `case.raw`** that it used to convert
  without an error. Neither occurs in the GO Competition data.
  - **A transformer whose WINDV1 or WINDV2 isn't positive.** A WINDV1 of 0 gave a tap of 0,
    which `Case` reads as a line's ratio of 1, so the case was solved as if the transformer
    were 1:1. A WINDV2 of 0 gave an infinite or NaN ratio.
  - **A branch repeated in the other direction,** (J, I, CKT) after (I, J, CKT). PSS/E names
    one branch by both, but it was read as two parallel branches.

## [0.4.1](https://github.com/slitchfield/ybus/compare/v0.4.0...v0.4.1) - 2026-12-22

The GO Competition Challenge 1 reader's third step (`docs/GoParserChecklist.md`, goal 4): a
`RawCase` read from `case.raw` converts into a `Case`, which the rest of `ybus_powerflow` can
solve.
- **Why a patch release:** the changes are new API only, which cargo-semver-checks reports as
  compatible. Nothing that exists changes, and there's no change in results.
- **Checked two ways** in the tests, which CI runs on the GO data:
  - **Against the formulation:** at every bus of all 240 scenarios, the converted case's power
    mismatch agrees to 1e-9 p.u. with the bus imbalance the formulation's own equations (38
    to 49) give.
  - **Against MATPOWER's `psse2mpc`:** in 18 scenarios, every compared bus, generator and
    branch value agrees, apart from the ways `psse2mpc` reads the files differently, which
    the test models: it drops the magnetizing admittance, counts out-of-service switched
    shunts, takes VG from VS and sorts the buses.
- **`ybus_sparse`, `ybus_ipm` and `ybus_cuda`** are unchanged, released at the shared version.

### Added

#### `ybus_powerflow`

- **`RawCase::to_case`** converts a `RawCase` into a validated `Case`, as the GO Challenge 1
  formulation's Appendix C reads it (goal 4, phase G4). Loads and shunts are summed into their
  buses, and transformers become branches with their magnetizing admittance. Records that refer
  to missing buses, repeated keys, and transformer unit codes Challenge 1's model doesn't read
  are errors naming the line.
- **`GoKeys`,** returned with the `Case`, finds its rows by the identifiers the GO files use:
  bus numbers, (bus, ID) pairs for generators and (from, to, circuit) triples for branches.
- **`RawSwitchedShunt::susceptance_range_mvar`,** a switched shunt's range by C.9, which `Case`
  can't hold.

## [0.4.0](https://github.com/slitchfield/ybus/compare/v0.3.0...v0.4.0) - 2026-11-27

The GO Competition Challenge 1 reader's second step (`docs/GoParserChecklist.md`, goal 4):
`ybus_powerflow` reads a `case.raw` file into the reader's own types.
- **Why 0.4.0:** cargo-semver-checks flagged the new `PowerflowError::GoParse` variant as a
  break, since it changes the implicit discriminant of the `cuda` feature's `Gpu` variant (27
  to 28). No code can observe that: `PowerflowError` has variants with fields, so it can't be
  cast with `as`, and it's `#[non_exhaustive]`, so matches already need a wildcard arm. The
  rest is new API (below): no other break, and no change in results.
- **`ybus_sparse`, `ybus_ipm` and `ybus_cuda`** are unchanged, released at the shared version.

### Added

#### `ybus_powerflow`

- **`case::go`, reading the GO Competition Challenge 1 input files** (goal 4,
  `docs/GoParserChecklist.md`). The first part is `RawCase::parse`, `from_bytes` and `from_path`.
  They read a `case.raw` file (PSS/E revision 33, in the subset Challenge 1 allows) faithfully into
  `RawCase`. It holds the fields Challenge 1 uses of buses, loads, fixed shunts, generators,
  lines, two-winding transformers and switched shunts, in the file's units, each with the line
  it came from.
  - **Strict:** fields separated by commas, strings in single quotes, every field present, as
    the formulation's A.1.3 requires. What full PSS/E allows outside that is an error, not
    read with a guess.
  - **The record types are `#[non_exhaustive]`,** so later phases can add fields without a
    breaking release.
  - **Converting to a `Case`** comes in phase G4.
- **`PowerflowError::GoParse { file, line, message }`,** with `GoFile` naming which of an
  instance's four files the problem is in, displayed as `case.raw line 7: …`.

## [0.3.0](https://github.com/slitchfield/ybus/compare/v0.2.1...v0.3.0) - 2026-11-24

The first step of the GO Competition Challenge 1 reader (`docs/GoParserChecklist.md`, goal 4):
a branch can now carry a transformer's magnetizing admittance, which PSS/E-based data has and
MATPOWER's format doesn't.
- **Why 0.3.0: one breaking change,** two new public fields on `Branch` (below). There's no
  other API change, and no change in results: every case read from a MATPOWER file has a zero
  magnetizing admittance, which leaves each stamp's value as it was, so it solves as in 0.2.1.
- **`ybus_sparse`, `ybus_ipm` and `ybus_cuda`** are unchanged, released at the shared version.

### Changed

#### `ybus_powerflow`

- **Breaking: `Branch` has two new public fields,** `g_mag` and `b_mag`.
  - **What breaks:** code that builds a `Branch` with a struct literal, or matches one with a
    pattern that names every field without `..`. Code that reads or writes a `Branch`'s fields,
    builds one with struct update syntax (`Branch { to_label: 3, ..branch.clone() }`) or gets
    its cases from `Case::parse` and the other readers is unaffected.
  - **To upgrade,** add `g_mag: 0.0, b_mag: 0.0` to each literal. That reproduces 0.2.1's
    model exactly, since 0 is what every MATPOWER case has.
  - **`Branch`'s `PartialEq`** compares the new fields too, so it's unchanged for branches
    whose fields are both 0.

### Added

#### `ybus_powerflow`

- **A transformer magnetizing admittance:** `Branch::g_mag` and `Branch::b_mag`, in p.u. on the
  system base, to ground at the from bus and not divided by the tap ratio. That's how PSS/E's
  MAG1 and MAG2 and the GO Competition's transformer model define it.
  - **Not in MATPOWER's format,** so the MATPOWER reader sets both to 0.
  - **The AC models** add it to Yff, and so to Ybus and Yf: the AC power flow, the AC OPF and
    its derivatives all include it, and a branch's from-end flow includes what it draws. The
    fast-decoupled B″ keeps its susceptance and B′ drops it, as with the other shunts.
  - **It's part of the branch,** so it leaves the network with it: when the branch's status is
    0, and in an `OpfOutage::branch` outage. Folding it into the from bus's shunt, as
    MATPOWER's `psse2mpc` does, would leave it behind in an outage.
  - **The DC models** ignore it, as they ignore line charging.

## [0.2.1](https://github.com/slitchfield/ybus/compare/v0.2.0...v0.2.1) - 2026-11-23

Completes the predictor-corrector method's line search (`docs/LineSearchChecklist.md`, goal 5).
- **It stays off by default,** in `MehrotraOptions` and in the OPF presets
  (`AcOpfOptions::mehrotra()`, `DcOpfOptions::mehrotra()`).
  - **The survey:** on the 73 MATPOWER cases with costs, neither filter met the rule written
    before it (`docs/benchmarks/line-search-2026-11-22.md`).
  - **Warm starts:** the filters make warm-started OPF solves converge far more often. With
    `Off`, case9241pegase's warm-started AC outages converge on none of 28; with either filter,
    on all 28.
- **`ybus_sparse` and `ybus_cuda`** are unchanged, released at the shared version.

### Added

#### `ybus_ipm`

- **Feasibility restoration** for `LineSearch::MonotoneFilter` (Wächter and Biegler, 2006,
  §3.3). Where the filter line search finds no acceptable step, or no step can be computed, the
  method minimizes the constraint violation until the filter accepts a point with less of it,
  then resumes from there.
  - A restoration that can't get there, as at a local minimizer of the violation, ends the
    solve as `NumericalFailure`, with its last record in `IterationMode::Restoration`.
  - `MehrotraIteration::restoration_iterations` counts each restoration phase's iterations,
    which `Solution::iterations` includes.
- **`LineSearch::AdaptiveFilter`:** Nocedal, Wächter and Waltz's adaptive barrier (2009).
  - **Free mode** takes `Off`'s predictor-corrector steps while the KKT error keeps falling.
    Where it does, the solve is `Off`'s with LDLᵀ and the inertia correction, bit for bit.
  - **Fixed mode** runs `MonotoneFilter`'s method when the error stops falling, and hands back
    to free mode once it does.
  - `MehrotraIteration::kkt_error` records the KKT error its test compares.

#### `ybus_powerflow`

- `opf` re-exports `LineSearch` and `IterationMode`. Without them, `MehrotraOptions::line_search`
  couldn't be set without depending on `ybus_ipm` directly.

### Fixed

#### `ybus_ipm`

- **`LineSearch::MonotoneFilter` no longer fails where it needs restoration.** In 0.2.0, a solve
  ended as `NumericalFailure` wherever the filter accepted no step.

## [0.2.0](https://github.com/slitchfield/ybus/compare/v0.1.0...v0.2.0) - 2026-11-22

A filter line search for the predictor-corrector method, as an option, off by default.
- **`LineSearch::Off`** is the predictor-corrector method as it was, bit for bit, and MIPS is
  unchanged.
- **`ybus_sparse`, `ybus_cuda` and `ybus_powerflow`** are unchanged, released at the shared
  version.
- **This section was rewritten after the release,** on 2026-11-23 in the 0.2.1 release PR, from
  release-plz's list of commits.

### Added

#### `ybus_ipm`

- **`MehrotraOptions::line_search`** (`LineSearch`, `Off` by default, `#[non_exhaustive]`).
  - **`LineSearch::MonotoneFilter`:** Wächter and Biegler's monotone barrier with their filter
    line search and second-order correction (2006). It needs LDLᵀ, and turns the inertia
    correction on.
  - **This release lacks the method's feasibility restoration.** A solve whose line search
    finds no acceptable step ends as `NumericalFailure`. 0.2.1 adds the restoration.
- **`InteriorPointError::LineSearchNeedsLdlt`:** a line search asked for with LU.
- **The line search's record, in `MehrotraIteration`:**
  - `mode` (`IterationMode`, `#[non_exhaustive]`)
  - `theta`, the constraint violation, recorded with `Off` too
  - `barrier`, `barrier_parameter` and `filter_size`
  - `backtracks` and `second_order`

### Changed

#### `ybus_ipm`

- **Breaking:** `MehrotraIteration` is `#[non_exhaustive]`, so it can no longer be built with a
  struct expression outside the crate. That's why this release is 0.2.0.

## [0.1.0] - 2026-11-22

The first release on crates.io. The API is young, so expect breaking changes in the 0.x
releases.

### Added

#### `ybus_sparse`

- `SparseMatrix` for building and editing a matrix, and `CompressedMatrix` (`CsrMatrix`,
  `CscMatrix`) for the numerical work, generic over the element type, `f64` by default.
- Arithmetic, sparse products, norms and selections, and refilling values into a fixed pattern
  through an assembly map.
- Cholesky and LDLᵀ analyses with a permutation of the caller's
  (`analyze_cholesky_with_permutation`, `analyze_ldlt_with_permutation`), for orderings that
  need more than the pattern.
- Product and sum plans (`ProductPlan`, `SumPlan`): a product or sum planned once for fixed
  patterns, then recomputed from new values bit for bit as `matmul` and `try_add` compute it,
  with no hashing, sorting or allocation.
- Factorizations: sparse LU with threshold partial pivoting, Cholesky, and LDLᵀ with
  Bunch–Kaufman pivoting, with orderings (AMD, COLAMD, reverse Cuthill–McKee), condition estimates,
  and solves with many right-hand sides.
- A symbolic LDLᵀ's front tree (`SymbolicLdlt::front_tree`, `FrontTree`): its fronts' work,
  height and critical path.
- `SymbolicLdlt::refactor`: a factorization into an earlier one's storage, bit for bit
  `factor`'s with fewer allocations. The interior-point solvers' KKT factorizations use it.
- With the `rayon` feature, the multifrontal LDLᵀ factors and solves in parallel: the
  independent subtrees of its front tree. Both are bit for bit the serial ones at any thread
  count. They run serially on a one-thread pool, and inside `ybus_powerflow`'s parallel
  batches, whose solves are the parallelism. The LDLᵀ's
  factorizations and solves require `T: Send + Sync`, which every scalar type here satisfies.
- Conjugate gradient, and Matrix Market reading and writing.
- Optional features: `serde`, and `rayon` for parallel products and solves.

#### `ybus_ipm`

- MIPS, the MATPOWER Interior Point Solver, reimplemented from MATPOWER's `mips.m` and checked
  against MATPOWER's own iterations and results (`mips::mips`, `mips::qps_mips`).
- A primal-dual method with Mehrotra's predictor-corrector (`mehrotra::mehrotra`,
  `mehrotra::qps_mehrotra`).
- The `Problem` trait for general nonlinear programs, and `QuadraticProblem` for quadratic and
  linear ones. Either solver factors its KKT systems by LU or by LDLᵀ. The predictor-corrector
  method corrects an indefinite Hessian using LDLᵀ's inertia.
- The matched ordering for the pivoted LDLᵀ (`kkt::KktOrdering::Matched`, Duff and Pralet,
  2005): each constraint paired with a variable it touches, so that its pivot isn't delayed.
  The DC OPF's predictor-corrector default (`DcOpfOptions::mehrotra()`) uses it; AMD stays the
  default elsewhere.
- The KKT factorizations' statistics on `Solution` (`kkt: KktStatistics`): factorizations,
  delayed pivots, 2×2 pivots and factor entries, totalled over a solve.
  With LDLᵀ, `tree` is the last analysis's front tree (`FrontTree`): its fronts' work and its
  critical path, the bound on parallelism over independent subtrees.
- Warm starts (`start::Start`, `WarmStart`; `mips_from`, `mehrotra_from` and their `qps_`
  forms): a solve started from a previous solution's point and multipliers, with every slack
  and inequality multiplier raised to at least `warm_shift`, for sequences of related problems.
  A cold start is the solvers' original path, bit for bit. `Solution::iterate_multipliers`
  keeps the final iterate's multipliers, unthresholded, which a warm start reads.
- Buffer-taking evaluations on `Problem` (`objective_hessian_into`, `constraints_into`,
  `lagrangian_hessian_into`), which the solvers keep across iterations, so a problem whose
  patterns don't change can refill values in place. Each defaults to its allocating method.
- The solvers keep the Newton system's product and sum, and the KKT matrix's assembly, planned
  for the solve while their patterns hold, with the same results bit for bit.
- Optional feature: `rayon`, which gives the KKT factorizations and solves `ybus_sparse`'s
  parallel LDLᵀ.

#### `ybus_cuda` (experimental)

- `Gpu` and `GpuFactor`: sparse triangular solves with many right-hand sides on CUDA through
  cuSPARSE, against a Cholesky or LU factorization made on the CPU.
- Blocks of right-hand sides built on the device, with rank-one updates, for the DC studies'
  PTDF columns and outages.
- CUDA is loaded at run time, so the crate builds without the CUDA toolkit.
- `GpuLdlt`: a sparse symmetric indefinite `L D Lᵀ` on the device through cuDSS 1.0, with its
  inertia, analyzed once and refactored for new values. cuDSS is loaded at run time too, and
  `GpuLdlt::new` returns `Ok(None)` without it. Its solves need refinement, since cuDSS
  perturbs small pivots, and `GpuLdlt::perturbed_pivots` counts them.
  `GpuLdlt::with_ordering` takes the elimination order, and `GpuLdlt::factor_entries` reports
  the fill. On the OPF's KKT matrices
  its inertia and solves were wrong, since their zero constraint block needs pivots cuDSS can't
  choose, so the interior-point solvers don't use it.

#### `ybus_powerflow`

- `Case`, read from MATPOWER case files.
- The DC power flow, and DC studies that reuse one factorization: batched injections,
  single-branch outages, and PTDF and LODF sensitivities.
- The AC power flow, by Newton's method or the fast-decoupled XB and BX methods, optionally
  enforcing generators' reactive limits.
- The DC and AC optimal power flows, solved with `ybus_ipm`'s MIPS or predictor-corrector
  method. The AC OPF keeps plans of its derivatives' sparse products and sums for the solve
  (`opf::derivatives::WeightedHessianPlan`, `SquaredMagnitudeHessianPlan`, `FlowsPlan`,
  `SquaredMagnitudesPlan`), with the same results bit for bit.
- OPF models (`opf::ac::AcOpfModel`, `opf::dc::DcOpfModel`): a network's OPF built once and
  solved for many cases on it, such as a load sweep, keeping the network, its matrices and the
  AC problem's plans. Bit for bit what the one-shot functions give, which now use them.
  `solve_from` starts a solve from a previous solution of the model (`opf::OpfStart`: cold,
  primal-only or warm), for sequences of cases. `map_start` maps a solution of one model onto
  another model of the same case's tables, such as with a branch or a generator out of
  service, matching every variable and constraint by its case row (`OpfStart::Mapped`,
  `OpfStart::MappedPrimal`).
- Batches of OPF solves (`opf::batch`): a base case and its outages (`OpfOutage`, any set of
  branches and generators), each on its own model, cold or warm from the base solution
  (`ac_opf_outages`, `dc_opf_outages`); and many cases on one model (`solve_many` on both
  models). With the `rayon` feature, their `par_` forms run the solves in parallel, bit for bit
  the serial results at any thread count.
- With the `rayon` feature, the AC OPF's evaluation runs its independent parts concurrently on
  networks of 1,000 buses or more: the bus and branch-end flows, the Lagrangian Hessian's bus and
  branch-end parts, and their parts in turn. It's bit for bit the serial evaluation, and serial
  in the same places the LDLᵀ is.
- Islands and bridges of a network.
- Each solver is tested against results computed by MATPOWER.
- Optional features: `rayon` for parallel outages, sensitivities, OPF batches and AC OPF
  evaluation (and `ybus_ipm`'s and `ybus_sparse`'s parallel LDLᵀ), and `cuda` (experimental)
  for the DC studies on a GPU, through `ybus_cuda`.

[Unreleased]: https://github.com/slitchfield/ybus/compare/v0.4.2...HEAD
[0.1.0]: https://github.com/slitchfield/ybus/releases/tag/v0.1.0
