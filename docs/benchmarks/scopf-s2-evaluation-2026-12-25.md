# The SCOPF's evaluator on the GO Challenge 1 scenarios, 2026-12-25

Goal 3's phase S2 survey ([`ScopfChecklist.md`](../ScopfChecklist.md)). It covers all 240
scenarios of GO Challenge 1's two original bundles. The ported evaluator (`scopf::evaluation`)
scores two solutions of each scenario on every contingency:
- **`c_slack`'s:** the competition's WorstCase solution, which caps the score
  (`ScopfSolution::c_slack`);
- **the baseline:** the AC OPF's base case, with the library's defaults, carried over to every
  contingency with no response (`ScopfSolution::carry_over`).

The results are judged by the bar written before the survey ran.

**Outcome: the bar is met.**
- **Items 1 to 3, the hard ones, hold:**
  - all 480 solutions are scored on every contingency, with no error and within the limits;
  - `c_slack` is feasible in every scenario, with a largest hard violation of 0;
  - the evaluator's data test passed first.
- **Every baseline is feasible,** with no infeasible contingency, and scores below `c_slack`:
  between 7.8e-5 and 1.4e-2 of it.
- **Base case penalties:** 146 baselines pay over $1/h on the base case. Every one is put down
  to a cause, and none is a fault of the evaluator.
  - 121 come from Challenge 1's current ratings: a line held at its MVA rating by the OPF is
    over its rating times its voltage. This is phase S3's work.
  - 25 come from the AC OPF's balance residual alone:
    - 6 are Network 05 base cases that end at the iteration limit;
    - the rest are "converged" base cases, whose residual passes MIPS's scaled feasibility
      test. These are for S4 and goal 7.
- **Times:**
  - an evaluation took at most 2.3 s (Network 10, 2,402 contingencies);
  - the AC OPFs took 26 min of the run's 28.

## The survey

- **The machine:**
  - an Intel Core i7-6600U (2 cores, 4 threads), running Linux 5.15, with Rust 1.99;
  - the release build ran one scenario at a time;
  - times are single runs on a laptop, so they show scale, not performance.
- **The code:** commit 29c31b0 on `dev/scopf-s2-evaluate`.
- **The run:**
  - `scripts/benchmark-scopf.sh`, under `systemd-inhibit`, from 10:20 to 10:48 EST: 28 min,
    the data test included;
  - each scenario ran `scopf_evaluate --no-files` in its own process, limited to 3600 s and
    10 GiB.
- **The rows** are in [`scopf-s2-evaluation-2026-12-25.csv`](scopf-s2-evaluation-2026-12-25.csv),
  two per scenario, `c_slack`'s and the baseline's. Money is in $/h, violations in p.u. on the
  scenario's base, times in seconds.
  - `objective`, `cost`, `penalty`, `infeasible` and the largest violations are the
    evaluator's;
  - `score` is the competition's: the objective, capped by `c_slack`'s;
  - `base_penalty`, `base_max_balance` and `base_max_flow` are the base case's, weighted
    penalty and largest violations;
  - `infeasible_contingencies` counts the contingencies over the hard tolerance;
  - the `opf_` columns are the baseline's AC OPF. `opf_first_attempt` is empty unless it fell
    back, and then gives MIPS's outcome;
  - `peak_mib` is the process's, both solutions and the OPF together.

## The bar

1. **Every scenario is scored:** met. All 240 scenarios, both solutions, every contingency,
   all `ok`. No AC OPF returned an error.
2. **`c_slack` is feasible everywhere:** met. Its largest hard violation is 0 in all 240.
3. **The port still scores as `evaluation.py` did:** met. `go_evaluation_data_test` passed
   with `YBUS_REQUIRE_CASES=1` before the survey started.
4. **The baseline:** recorded below. Every baseline is feasible.
5. **Base case penalties over $1/h:** 146, all put down to their causes, below.
6. **Times:** recorded below.

## By network

| Bundle | Network | Scenarios | Contingencies | `c_slack` objective | Baseline score / `c_slack`, largest | Base penalty over $1/h | OPF not converged | Fall-backs | OPF s, median / largest | Evaluation s, largest | Peak MiB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 01 | 20 | 371–409 | 2.6e9 – 3.6e9 | 1.4e-2 | 0 | 0 | 0 | 0.3 / 0.4 | 0.02 | 27 |
| 1 | 03 | 20 | 91–100 | 1.1e10 – 1.4e10 | 1.2e-3 | 20 | 0 | 0 | 0.5 / 0.5 | 0.01 | 35 |
| 1 | 05 | 20 | 3,145–3,187 | 4.4e10 – 5.2e10 | 1.1e-3 | 2 | 2 | 2 | 7.6 / 10.2 | 1.2 | 357 |
| 1 | 07 | 20 | 990–1,014 | 5.0e10 – 6.0e10 | 5.4e-4 | 20 | 0 | 0 | 6.8 / 17.4 | 0.32 | 163 |
| 1 | 10 | 20 | 629–2,402 | 4.8e10 – 4.4e11 | 1.2e-3 | 10 | 0 | 1 | 37.6 / 47.9 | 2.3 | 940 |
| 2 | 01 | 40 | 375–409 | 2.8e9 – 4.1e9 | 1.3e-2 | 8 | 0 | 0 | 0.3 / 0.3 | 0.03 | 27 |
| 2 | 03 | 40 | 86–100 | 1.0e10 – 1.4e10 | 1.2e-3 | 40 | 0 | 0 | 0.4 / 0.5 | 0.01 | 35 |
| 2 | 05 | 20 | 3,143–3,186 | 4.4e10 – 6.8e10 | 1.4e-3 | 6 | 4 | 6 | 6.5 / 19.6 | 0.99 | 357 |
| 2 | 07 | 40 | 979–1,014 | 4.7e10 – 6.0e10 | 5.4e-4 | 40 | 0 | 3 | 6.1 / 20.4 | 0.48 | 162 |

`c_slack`'s objectives are almost all penalty: its base case's cost is $18k to $783k/h. A
baseline's score is mostly its contingencies' penalties: with no response, the real power a
contingency takes out goes unbalanced.

## The baseline

- **Feasibility:** every baseline is feasible, with no infeasible contingency. A contingency
  keeps the base case's voltages and reactive outputs, and zeroes the generator it takes out,
  so the PV/PQ conditions and the reactive limits hold wherever the base case meets its own.
  That holds even for the 6 base cases at the iteration limit, whose bounds MIPS keeps.
- **The AC OPF matches S1's survey** ([`scopf-s1-shunts-2026-12-24.md`](scopf-s1-shunts-2026-12-24.md)):
  - the same iterations and fall-backs in all 240;
  - in the 234 that converged, the evaluator's cost is within 1.9e-7 of that survey's
    objective. The OPF's cost function and the evaluator's agree;
  - the 6 that don't converge are that survey's 6 Network 05 failures.
- **Fall-backs:** 12, the same as S1's survey: 6 converged by the predictor-corrector
  method, and 6 Network 05 base cases ended at the iteration limit there too.

## Base case penalties

146 baselines pay over $1/h on the base case. The survey's columns give each one's largest
balance and flow violations. A throwaway probe then solved the OPF again for each of the 128
baselines with a flow violation, and checked every branch against both ratings.

- **Current ratings, 121:** Bundle 1's Networks 03, 07 and 10 and bundle 2's Networks 01, 03
  and 07.
  - The OPF limits a branch's apparent power to its rating, `|S| ≤ R`. The evaluator limits a
    line's to `R·v`, Challenge 1's current rating, and a transformer's to `R`.
  - In all 128, the survey's flow violation equals the probe's excess over `R·v` within 1e-6
    p.u., and every transformer is within 8.8e-5 MVA of its rating. 6 of the 128 pay $1/h or
    less.
  - The largest is Network 10's line 6728–6733: 765 MVA, its rating, at 0.9649 p.u., 26.8 MVA
    over its current rating (bundle 1's scenario 2, both parts).
  - In all 121, the voltage's part of the excess, `R·(1 − v)`, is larger than the OPF's
    overshoot of the MVA rating, which is at most 0.39 MVA. In one
    more, Offline Network 03O-10 scenario 10, the overshoot (0.0245 MVA) is larger than the
    whole excess over `R·v`, so it is counted with the balance residuals below.
  - 81 of the 121 also have a balance residual over 1e-6 p.u., which adds to their penalty.
  - Phase S3 adds current ratings to the OPF.
- **Balance residuals, 25:** a balance violation with no flow violation, or (for Network 03O-10
  scenario 10) one larger than the flow's.
  - **6 at the iteration limit:** Network 05's, with residuals of 5.6e-3 to 0.11 p.u. and
    penalties of $17k to $145k/h.
  - **19 converged:** 17 of Network 03's, and 2 of Network 05's.
    - All 60 of Network 03's base cases have a residual over 1e-6 p.u., and 54 over 1e-4, up
      to 3.5e-3 p.u., although the OPF reports them converged. MIPS scales its feasibility
      test by `1 + max(‖x‖∞, ‖z‖∞)`, and the piecewise-linear cost's epigraph variables are
      in $/h. In bundle 1's Offline scenario 1, for example, that scale is 2,472, so an
      absolute residual of 8.9e-3 p.u. passes as 3.6e-6.
    - The 2 of Network 05 have residuals between 1e-6 and 1e-4 p.u.
    - S4's SCOPF prices every MW of imbalance, so it needs an absolute balance tolerance.
      This is for S4 and goal 7.
- **Anything else:** none.

## Times

- **Reading:** at most 0.08 s a scenario.
- **The evaluator:** 135 s over the 480 solutions; at most 2.3 s (bundle 1's Network 10,
  2,402 contingencies).
- **The AC OPF:** 1,554 s over the 240 base cases; at most 48 s (Network 10).
- **Memory:** at most 940 MiB a process (Network 10).
