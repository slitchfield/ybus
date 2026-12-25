# Current ratings and soft limits on the GO Challenge 1 scenarios, 2026-12-25

Goal 3's phase S3 survey ([`ScopfChecklist.md`](../ScopfChecklist.md)). It covers all 240
scenarios of GO Challenge 1's two original bundles. S2's evaluator (`scopf::evaluation`) scores
three solutions of each scenario on every contingency:
- **`c_slack`'s:** the competition's WorstCase solution, which caps the score;
- **the baseline:** the AC OPF's base case, with the library's defaults, carried over to every
  contingency, as in S2's survey. Its lines are now limited by current (`R·v`), as Challenge
  1 limits them (S3's item 2);
- **the soft baseline:** the same, with Challenge 1's soft balance and flow limits
  (`base_case_soft_limits()`, Table 50 at δ = 1/2).

The results are judged by the bar written before the survey ran. Between that bar and the
survey, the maintainer deferred the soft limits' robustness to goal 7 (S3's item 8): with them,
MIPS fails on GO networks it solves without them. This survey records how much.

**Outcome: the bar is met.**
- **Items 1 and 2, the hard ones, hold:**
  - all 720 solutions are scored on every contingency, with no error, no OPF error and within
    the limits;
  - the evaluator's and the OPF's data tests passed first.
- **Current ratings did what they were for.** The baseline's base case penalties over $1/h
  fall from S2's 146 to 69, and none comes from a current rating: the 121 that did are gone.
  What remains is the AC OPF's balance residual, Network 03's above all, and Network 05's
  unconverged base cases. Every baseline is still feasible, and scores at most 1.3e-2 of
  `c_slack`.
- **The soft limits are exact, and fragile, as item 8 found.**
  - MIPS converges on none of the 240. The predictor-corrector fall-back converges on 205,
    every scenario but 35 of Network 05's 40.
  - None of the 205 needs a violation: each OPF's own penalty is under $1/h. The evaluator's
    is higher than the OPF's by more than $1/h in 99, every one the balance (and Network 03's
    flow) residual the converged solver leaves, which the evaluator prices.
  - They take 3.1 times the baseline's OPF time in all.
- **Times:** the run took 2 h 13 min; the AC OPFs 31 min (baseline) and 98 min (soft).

## The survey

- **The machine:** as S2's survey: an Intel Core i7-6600U (2 cores, 4 threads), running Linux
  5.15, with Rust 1.99; one scenario at a time; single runs on a laptop, so times show scale,
  not performance.
- **The code:** commit 131f3d5 on `dev/scopf-s3`.
- **The run:** `scripts/benchmark-scopf.sh`, under `systemd-inhibit`, from 13:20 to 15:33
  EST, the data tests included. Each scenario ran `scopf_evaluate --no-files --soft` in its own
  process, limited to 3600 s and 10 GiB.
- **The rows** are in
  [`scopf-s3-soft-limits-2026-12-25.csv`](scopf-s3-soft-limits-2026-12-25.csv), three per
  scenario, in S2's columns (see
  [`scopf-s2-evaluation-2026-12-25.md`](scopf-s2-evaluation-2026-12-25.md)), and one more,
  `opf_penalty`, the OPF's own penalty (`AcOpfSolution::penalty`): 0 for the baseline,
  empty for `c_slack`.

## The bar

1. **Every scenario is scored:** met. All 240 scenarios, all three solutions, every
   contingency, all `ok`. No AC OPF returned an error. The contingency lists, and `c_slack`'s
   objectives, are S2's exactly.
2. **The checks still hold:** met. `go_evaluation_data_test` and `go_opf_data_test` passed with
   `YBUS_REQUIRE_CASES=1` before the survey started.
3. **The baseline against S2's:** recorded below.
4. **The soft baseline:** recorded below. Its failures are counted and categorised.
5. **The balance residual:** recorded below.
6. **Times and peak memory:** recorded below.

## By network

| Bundle | Network | Scenarios | Baseline score / `c_slack`, largest | Baseline base penalty over $1/h | Baseline OPF not converged | Baseline fall-backs | Soft: converged by the fall-back / not converged | Soft base penalty over $1/h | OPF s, baseline median / largest | OPF s, soft median / largest | Evaluation s, largest | Peak MiB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 01 | 20 | 1.3e-2 | 0 | 0 | 0 | 20 / 0 | 0 | 0.3 / 0.5 | 2.8 / 3.9 | 0.03 | 48 |
| 1 | 03 | 20 | 1.2e-3 | 20 | 0 | 0 | 20 / 0 | 20 | 0.5 / 0.6 | 4.2 / 5.0 | 0.01 | 66 |
| 1 | 05 | 20 | 1.1e-3 | 2 | 1 | 2 | 2 / 18 | 18 | 8.2 / 10.6 | 33.9 / 45.3 | 0.94 | 398 |
| 1 | 07 | 20 | 5.3e-4 | 0 | 0 | 0 | 20 / 0 | 18 | 7.7 / 53.0 | 24.1 / 177.0 | 3.22 | 276 |
| 1 | 10 | 20 | 1.2e-3 | 0 | 0 | 0 | 20 / 0 | 0 | 43.9 / 59.1 | 32.5 / 232.0 | 4.28 | 1202 |
| 2 | 01 | 40 | 1.3e-2 | 0 | 0 | 0 | 40 / 0 | 0 | 0.4 / 0.5 | 2.8 / 3.5 | 0.03 | 48 |
| 2 | 03 | 40 | 1.2e-3 | 40 | 0 | 0 | 40 / 0 | 40 | 0.5 / 0.7 | 4.5 / 5.6 | 0.01 | 66 |
| 2 | 05 | 20 | 1.4e-3 | 4 | 4 | 4 | 3 / 17 | 17 | 8.5 / 32.4 | 38.9 / 44.1 | 0.91 | 398 |
| 2 | 07 | 40 | 5.2e-4 | 3 | 0 | 0 | 40 / 0 | 21 | 8.0 / 11.5 | 25.3 / 121.0 | 0.29 | 277 |

## The baseline against S2's

- **Feasibility:** every baseline is feasible, with no infeasible contingency, as in S2.
- **The AC OPF:** 235 converge, against S2's 234. 6 fall back, against S2's 12: 1 converged by
  the predictor-corrector method, and 5 Network 05 base cases ended at the iteration limit
  there too. Current ratings change the problem, so the iterations match S2's in only 32
  scenarios.
- **Network 05's failures move.** Of S2's 6, 4 now converge with MIPS alone (bundle 1's
  Offline scenario 2 and Real-Time scenario 5, bundle 2's Real-Time scenarios 6 and 7), and 2
  still fail (bundle 2's Offline scenarios 6 and 7). 3 that converged in S2 now fail (bundle
  1's Real-Time scenario 6, bundle 2's Offline scenario 9 and Real-Time scenario 5). Those
  are goal 7's, with the rest of Network 05.
- **Scores:** against S2's baseline, 177 are lower (better) and 63 higher; the ratio runs from
  0.87 to 1.16, median 0.98. A current rating is tighter than the MVA one below 1 p.u. and
  looser above it, and the contingencies' penalties, which a carried-over base case doesn't
  respond to, move with the dispatch.

## Base case penalties

69 baselines pay over $1/h on the base case, against S2's 146. None is a current rating's:
every branch the evaluator finds over `R·v` by more than 1e-4 p.u. (26) is in Network 03,
beside a balance residual over 1e-4 p.u.

- **Network 03, all 60:** the AC OPF's balance residual, as in S2. MIPS's scaled feasibility
  test lets through a residual of up to 3.7e-3 p.u. (S2: 3.5e-3), and its flow limits'
  residual with it (up to 2.5e-3 p.u. over `R·v`). In S2, 54 of the 60 were over 1e-4 p.u.;
  now all 60 are. This is S4's and goal 7's.
- **Network 05, 6:** 5 base cases at the iteration limit (balance residuals up to 5.8e-2
  p.u., penalties up to $62k/h), and one converged by the fall-back with a residual of 1.7e-5
  p.u. ($49/h).
- **Network 07, 3:** converged, with residuals up to 1.7e-5 p.u., paying $1.04 to $1.19/h.

On Networks 01, 07 and 10, where most of S2's current-rating penalties were, S2's 8, 60 and
10 are now 0, 3 and 0.

## The soft baseline

- **How it solved:** MIPS converges on none of the 240. It fails with NumericalFailure in 228
  and MaxIterations in 12. The predictor-corrector fall-back converges on 205: every scenario
  of Networks 01, 03, 07 and 10, and 5 of Network 05's 40. On the other 35, all Network 05,
  it ends at its iteration limit. This is item 8's finding, at scale: MIPS lets a slack fall
  below its bound while that bound's row closes, and Table 50's prices dwarf its bound
  multipliers' start. Deferred to goal 7.
- **No converged one needs a violation.** Every converged soft baseline's OPF penalty is under
  $1/h: the base cases are feasible with every limit hard, so the slacks end at 0, within the
  interior point's margin.
- **The OPF's penalty against the evaluator's:** in the 205 converged, they differ by more than
  $1/h in 99, the evaluator's the higher in each:
  - Network 03's 60: its residual, as the baseline's, priced by the evaluator, up to $3,600/h.
  - Network 07's 39: the fall-back's own balance residual, up to 4.3e-5 p.u. (the baseline's,
    converged by MIPS, is up to 1.7e-5), summed over its buses, up to $71/h. Their flow
    violations are under 1.6e-8 p.u., so the balance is all of it.

  Where the OPF's is higher (14, all under $1/h), its slacks sit a little above 0 in both
  directions, which the OPF prices and the evaluator, seeing only the net imbalance, doesn't.
- **Scores:** converged, the soft baseline's score is within 0.94 to 1.08 of the baseline's
  (median 1.00): the same base cases, to the solvers' tolerances, with the contingency
  penalties moving with small dispatch differences. Network 05's 35 unconverged ones score
  0.86 to 1.37 of the baseline's. Every soft baseline is feasible, and scores at most 1.3e-2
  of `c_slack`.

## The balance residual

The largest base case imbalance of each converged OPF, by network (p.u.):

| Network | Baseline, S2 | Baseline, S3 | Soft baseline |
|---|---|---|---|
| 01 | 3.0e-6 | 8.4e-7 | 2.4e-7 |
| 03 | 3.5e-3 | 3.7e-3 | 3.6e-3 |
| 05 | 1.6e-5 | 1.7e-5 | 3.4e-7 |
| 07 | 2.1e-5 | 1.7e-5 | 4.3e-5 |
| 10 | 3.4e-7 | 1.9e-7 | 2.5e-7 |

Network 03's stays at S2's: soft balance doesn't change it, as S3's plan said, since the
residual is in the balance itself, not in its slacks.

## Times

- **The AC OPFs:** the baseline's took 1,885 s in all (S2: 1,553 s), the soft baseline's
  5,868 s, 3.1 times as long, mostly MIPS's failed attempts and the fall-back. The longest
  soft OPF took 232 s (Network 10).
- **The evaluations:** at most 4.3 s each (Network 10, 2,402 contingencies; S2: 2.3 s).
- **Memory:** a process's peak at most 1.2 GiB (Network 10; S2: 940 MiB), three solutions
  and two OPFs together.
