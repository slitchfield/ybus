# Each contingency's response by a power flow, on the GO Challenge 1 scenarios, 2026-12-25

Goal 3's phase S4 survey ([`ScopfChecklist.md`](../ScopfChecklist.md)). It covers all 240
scenarios of GO Challenge 1's two original bundles. S2's evaluator (`scopf::evaluation`) scores
three solutions of each scenario on every contingency:
- **`c_slack`'s:** the competition's WorstCase solution, which caps the score;
- **the baseline:** the AC OPF's base case, with the library's defaults, carried over to every
  contingency, as in S3's survey;
- **the response:** the baseline's base case, with each contingency's response by a power flow
  (`scopf::response`, S4's item 4). A response the power flow can't give, or whose response
  breaks a hard constraint or pays more, is the carried-over one.

The results are judged by the bar written before the survey ran.

**Outcome: the bar is met.**
- **Items 1 to 4, the hard ones, hold:**
  - all 720 solutions are scored on every contingency, with no error, no OPF error and within
    the limits;
  - the evaluator's, the OPF's and the responses' data tests passed first;
  - every response is feasible (the largest hard violation is 1.00e-4, at the tolerance), as
    every baseline is;
  - none scores worse than its baseline.
- **The responses cut the objective,** on every scenario. At the median, by about 4 times on
  Network 01, 100 to 500 on Network 03, 2 to 3 on Network 05, 11 to 20 on Network 07 and 1.6
  on Network 10. Summed over the
  240 scenarios, the objective falls from 7.41e9 to 2.01e9, to 27%.
- **The power flow answers 203,542 of the 245,702 contingencies (83%).** Of the rest, 38,591
  (16%) fall back because the power flow's response puts a voltage outside its emergency
  bounds, 306 because it overloads other branches more than the carried-over response's
  imbalance costs, 3,251 because the power flow fails, and 12 because nothing can respond.
  Each kind is diagnosed below. The voltages and the overloads are what a power flow can't
  fix: a response moving them is an OPF's, deferred to S6 and goal 7.
- **Times:** the run took 3 h 21 min, of which the responses took 2 h 46 min and the AC OPFs
  30 min.

## The survey

- **The machine:** as S3's survey: an Intel Core i7-6600U (2 cores, 4 threads), running Linux
  5.15, with Rust 1.99; one scenario at a time; single runs on a laptop, so times show scale,
  not performance.
- **The code:** commit 1e0330c on `dev/scopf-s4`.
- **The run:** `YBUS_BENCH_SOFT=0 YBUS_BENCH_RESPOND=1 scripts/benchmark-scopf.sh`, under
  `systemd-inhibit`, from 20:13 to 23:34 EST, after a full `check.sh`, the data tests included.
  Each scenario ran `scopf_evaluate --no-files --respond` in its own process, built with
  `rayon`, limited to 3600 s and 10 GiB. Each scenario's contingencies were answered in
  parallel on rayon's default pool (4 threads); each OPF's factorizations stayed serial.
- **The rows** are in
  [`scopf-s4-responses-2026-12-25.csv`](scopf-s4-responses-2026-12-25.csv), three per
  scenario, in S3's columns (see
  [`scopf-s2-evaluation-2026-12-25.md`](scopf-s2-evaluation-2026-12-25.md)), and nine more,
  filled in the response's row: how many responses came from the power flow
  (`responses_power_flow`) and from each fall-back (`responses_failed`,
  `responses_no_participants`, `responses_infeasible`, `responses_costlier`), the responses'
  time (`respond_seconds`) and largest iteration count, the failures by kind, and the
  infeasible power flow responses by their largest hard violation's kind. The response's row
  repeats the baseline's OPF columns. Each scenario's `sources.csv`, where each response came
  from, was kept below `target/scopf-survey-details/` for the diagnoses, not committed.

## The bar

1. **Every scenario is scored:** met. All 240 scenarios, all three solutions, every
   contingency, all `ok`. No AC OPF returned an error. The contingency lists, `c_slack`'s
   objectives and the baseline's are S3's exactly, bit for bit.
2. **The checks still hold:** met. `go_evaluation_data_test`, `go_opf_data_test` and
   `scopf_response_test` passed with `YBUS_REQUIRE_CASES=1` before the survey started.
3. **Every response is feasible where its baseline is:** met. Every baseline and every
   response is feasible.
4. **No response scores worse than its baseline:** met. Every response's objective is below
   its baseline's.
5. **The improvement:** recorded below.
6. **The responses' sources:** recorded and diagnosed below.
7. **The base case's balance residual:** the baseline is S3's bit for bit, so its residual is
   S3's: 69 base case penalties over $1/h, Network 03's 60 above all, the largest imbalance
   5.8e-2 p.u. The responses don't touch the base case.
8. **Times and peak memory:** recorded below.

## By network

| Bundle | Network | Scenarios | Response / baseline, median (range) | Response / `c_slack`, largest | By the power flow | Fell back: voltage bound | Fell back: costlier | Fell back: failed | Fell back: no participants | Responses s, median / largest | OPF s, median | Peak MiB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 01 | 20 | 0.270 (0.164 to 0.345) | 4.4e-3 | 6,286 of 7,788 (81%) | 1,476 | 2 | 24 | 0 | 1.4 / 1.6 | 0.4 | 39 |
| 1 | 03 | 20 | 0.002 (0.002 to 0.151) | 1.0e-4 | 1,880 of 1,950 (96%) | 0 | 70 | 0 | 0 | 0.5 / 0.6 | 0.5 | 46 |
| 1 | 05 | 20 | 0.516 (0.021 to 0.585) | 5.1e-4 | 48,340 of 63,108 (77%) | 14,751 | 0 | 17 | 0 | 127.7 / 133.3 | 8.8 | 599 |
| 1 | 07 | 20 | 0.087 (0.039 to 0.095) | 4.9e-5 | 19,092 of 20,210 (94%) | 0 | 36 | 1,082 | 0 | 19.8 / 20.3 | 7.3 | 259 |
| 1 | 10 | 20 | 0.625 (0.303 to 0.848) | 5.4e-4 | 22,210 of 29,838 (74%) | 7,608 | 0 | 8 | 12 | 172.4 / 352.6 | 43.5 | 1662 |
| 2 | 01 | 40 | 0.240 (0.172 to 0.372) | 3.7e-3 | 12,618 of 15,862 (80%) | 3,226 | 0 | 18 | 0 | 1.4 / 1.6 | 0.4 | 40 |
| 2 | 03 | 40 | 0.010 (0.002 to 0.270) | 1.4e-4 | 3,504 of 3,670 (95%) | 0 | 166 | 0 | 0 | 0.3 / 0.6 | 0.5 | 46 |
| 2 | 05 | 20 | 0.365 (0.019 to 0.437) | 5.7e-4 | 51,662 of 63,198 (82%) | 11,530 | 0 | 6 | 0 | 118.1 / 126.1 | 8.1 | 599 |
| 2 | 07 | 40 | 0.051 (0.036 to 0.095) | 5.0e-5 | 37,950 of 40,078 (95%) | 0 | 32 | 2,096 | 0 | 18.3 / 19.1 | 7.4 | 259 |

## The improvement

- **Network 03** gains most: its baseline's contingency penalties are nearly all the
  imbalance a branch outage leaves, which the power flow removes; the medians are 0.002 and
  0.010 of the baseline. Its worst scenarios (0.151 and 0.270) are those where the costlier
  fall-backs, below, leave the outage's imbalance.
- **Network 07** follows (about a twentieth to a tenth), then **Network 01** (about a quarter),
  **Network 05** (a third to a half) and **Network 10** (0.3 to 0.85), as the voltage
  fall-backs grow.
- **The five scenarios whose baseline OPF didn't converge** (Network 05's) fall to about 0.02
  of their baseline: their base cases leave large imbalances, which the responses don't carry
  into every contingency.
- **Against `c_slack`,** every response scores at most 4.4e-3 of it (Network 01), against the
  baseline's 1.3e-2.

## The responses' sources, diagnosed

- **Voltage bounds (38,591):** the power flow's response puts a bus above its emergency maximum
  (38,543) or below its minimum (48). Only Networks 01, 05 and 10 have them; on Network 01's
  first scenario, by up to 8.9e-3 p.u. A bus holding its voltage stays at the base case's,
  inside its bounds, so these are buses whose voltage the power flow lets go: PQ buses, and
  generator buses at a reactive limit. A response that moves the voltage set points or the
  shunts to keep them inside is an OPF's: the fall-back deferred to S6 and goal 7.
- **Costlier (306):** eight line outages (Network 03's LINE-116-153-1, LINE-142-143-1,
  LINE-142-211-1, LINE-153-154-1 and LINE-154-211-1, Network 07's LINE-805-806-1 and
  LINE-806-826-1, Network 01's L_000162IRMO0-000220UNION30C1), in most of their networks'
  scenarios. Checked on one scenario each: the power flow balances every bus, but the
  outaged line's flow, rerouted, overloads other branches past their RATE_C by about as much
  (Network 03: 0.79 p.u. over, against 0.78 p.u. of imbalance carried over; Network 07: 1.6
  against 1.9; Network 01: 2.2 and a transformer's 1.3 against 6.9), and the overloads pay
  more than the imbalance. Moving the flow off them is redispatch, an OPF's.
- **Real power limits infeasible (3,178):** Network 07's alone, 53 line outages in every one
  of its 60 scenarios. Checked on LINE-570-571-1: its areas have two participating
  generators, both at their maximum output in the base case, and the outage adds losses, so
  both are held and nothing is left to take up the slack. The carried-over response pays
  the outaged line's flow as imbalance (0.14 p.u. at bus 568); one holding both generators
  at their limits and leaving only the change in losses unbalanced would pay less. A
  follow-up, not a fix here.
- **Not converging (59):** Networks 01, 05 and 10, a few per scenario, Newton's method within
  its 10 iterations per round. Not diagnosed further; the starting point is the base case.
- **Islands (14):** five transformer outages, in bundle 2's Network 01 (scenarios 9, 10, 13
  and 15, both editions) and Network 05 (scenario 6). Each cuts off one bus with nothing at it
  (bus 65, checked: no load, generator or shunt), which the power flow refuses as an island
  without a reference. Solving the rest with the empty bus left out would answer them. A
  follow-up.
- **No participants (12):** Network 10's first scenario, both editions: six contingencies
  whose `case.con` entries name no event (checked: `G_00013213~1` and `G_007651500U` have
  none), so nothing changes and the base case is the right response.
- **Iterations:** at most 19 per response, summed over its switching rounds.

## Times and memory

- **The responses** took 9,959 s of the run, 4 threads answering each scenario's
  contingencies, against the OPFs' 1,780 s. Network 10's took 172 s at the median and 353 s
  at most (2,402 contingencies, about 0.07 s each in wall time, against 0.37 s each serially
  in a trial), and Network 05's about 125 s (3,150). Each contingency builds its model and lays
  out its Jacobian afresh; reusing the base case's is the obvious saving, for S6, which
  answers contingencies many times.
- **Peak memory** is below S3's (which had the soft baseline too) on Networks 01, 03 and 07,
  and above it on Network 05 (599 MiB, against 398) and Network 10 (1,662, against 1,202):
  the responses held at once, and the threads' models.
- **The OPFs** took S3's times (Network 10's median 43.5 s, against 43.9).
