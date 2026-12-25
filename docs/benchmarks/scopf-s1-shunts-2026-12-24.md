# Continuous switched shunts on the GO Challenge 1 scenarios, 2026-12-24

Goal 3's phase S1 survey ([`ScopfChecklist.md`](../ScopfChecklist.md)). It covers all 240
scenarios of GO Challenge 1's two original bundles. Each is solved by the DC OPF, the AC OPF
and one contingency, with switched shunts as AC OPF variables (`SwitchedShunts::Continuous`,
the new default). The results are compared with goal 4's survey
([`go-c1-reader-2026-12-24.md`](go-c1-reader-2026-12-24.md)), which held each shunt at BINIT
and stands for `Fixed`, and judged by the bar written before the survey ran.

This record covers the second run, made after the OPFs gained a solver fall-back. The first
run missed the bar, and its results are kept beside this run's.

**Outcome: the bar is met.**
- **Items 1 to 4, the hard ones, hold on all 240 scenarios:**
  - the reader's survey still holds;
  - the DC OPF is unchanged, bit for bit;
  - Offline Network 10's scenarios 2 to 4 converge;
  - nothing that converged before fails.
- **Failures fall:**
  - AC base cases: from 42 to 6;
  - contingency bases: from 41 to 6;
  - outages: from 40 to 3.
- **What's left:** all of the remaining failures are Network 05's, and each converges with its
  reactive or voltage limits relaxed, as before.
- **Objectives:** every AC objective is lower than with the shunts held at BINIT, except 3 that
  are within 7.3e-8 of it.

## The survey

- **The machine:**
  - an Intel Core i7-6600U (2 cores, 4 threads), running Linux 5.15, with Rust 1.99;
  - the release build ran one solve at a time;
  - times are single runs on a laptop, so they show scale, not performance.
- **The code:** commit d17cddb on `dev/scopf-s1-shunts`. It's stacked on #131's tip, with phase
  S1's switched shunts and the solver fall-back.
- **The run:**
  - `scripts/benchmark-go.sh`, under `systemd-inhibit`, from 19:36 to 21:00 EST: 1 h 24 min,
    diagnosis included;
  - its rows are in [`scopf-s1-shunts-2026-12-24.csv`](scopf-s1-shunts-2026-12-24.csv), one
    per scenario;
  - `go_survey` adds a `_fallback` column per solve. It's empty unless the OPF fell back, and
    then it gives MIPS's outcome and iterations.
- **The first run:**
  - the same survey at 741e264, before the fall-back, from 13:13 to 14:53;
  - its rows are in
    [`scopf-s1-shunts-2026-12-24-first-run.csv`](scopf-s1-shunts-2026-12-24-first-run.csv),
    which lacks the `_fallback` columns.

## The first run, and the fall-back

The first run met items 1 to 3 but missed item 4. It had 4 AC base regressions and 1
contingency base regression, all of which converged when the shunts were held at BINIT:

| Scenario | Earlier record | First run (MIPS) | This run |
|---|---|---|---|
| Bundle 1, Real-Time Network 10, scenario 2 | converged, 568,384.74 | numerical failure, iteration 15 | converged by the fall-back, 568,190.48 |
| Bundle 2, Offline Network 07, scenario 1 | converged, 63,875.62 | numerical failure, iteration 111 | converged by the fall-back, 63,857.70 |
| Bundle 2, Offline Network 07, scenario 18 | converged, 63,520.24 | iteration limit | converged by the fall-back, 63,500.41 |
| Bundle 2, Real-Time Network 07, scenario 1 | converged, 63,868.84 | iteration limit | converged by the fall-back, 63,857.70 |

Real-Time Network 10 scenario 2's contingency base regressed the same way, and it converges by
the fall-back too.

**The cause was MIPS, not the model.** This was diagnosed with a throwaway example; the
checklist's survey item gives the details.
- **Network 07:** MIPS reaches a feasible, complementary point near the optimum. Then its
  gradient condition sticks at 4e-6 to 9e-6, above its 1e-6 tolerance.
  - The cause is the 201 shunts, which cost nothing. At the predictor-corrector method's
    optimum, 94 of them sit inside their ranges where the reactive price is about 0, and 59
    sit at a limit with a multiplier under 1e-3.
  - Widening every range by 1e-4 to 1 MVAr converges or stalls with no pattern.
- **Real-Time Network 10, scenario 2:** MIPS's path collapses. It converges when the shunts
  start at 0, but not when they start at BINIT or at the midpoints of their ranges.
- **The predictor-corrector method** converges on all five, in 34 to 37 iterations.

**The fix: a solver fall-back** (decided with the maintainer, 2026-12-24).
- **What it does:** when MIPS ends without converging, the OPF solves the problem again with
  the predictor-corrector method, starting cold (`AcOpfOptions::fallback`,
  `DcOpfOptions::fallback`).
- **It's on by default,** and the solution keeps MIPS's attempt in `first_attempt`.
- **Converged solves are untouched:** on every scenario where MIPS converged in this run, the
  objective equals the first run's exactly (228 of 228).
- **Where it ran,** MIPS's attempt matched the first run's outcome and iteration count on all
  12 AC base cases.

## The bar, item by item

1. **The reader's survey still holds: met.**
   - Every scenario reads, in 3.9 s for all of them.
   - Every scenario's sizes equal the earlier record's, so they match G2's counts.
   - G4's tests pass before the survey starts.
   - Every DC OPF converges.
2. **The DC OPF is unchanged: met.** Every scenario's DC objective and iteration count equal
   the earlier record's. The fall-back never ran on DC.
3. **The fix: met.** Bundle 1's Offline Network 10 scenarios 2 to 4 converge: the AC base, the
   contingency base and the outage.
4. **No regressions: met.** No AC base, contingency base or outage that converged in the
   earlier record fails.
5. **The outcomes, recorded:** 36 AC bases, 35 contingency bases and 37 outages converge that
   failed before. 35 more outages start warm, since their bases now converge.

   | Bundle | Part | Network | Scenarios | AC failures | Contingency base failures | Outage failures |
   |---|---|---|---|---|---|---|
   | 1 | Offline | 05 | 10 | 1 (10) | 1 (10) | 1 (10) |
   | 1 | Offline | 10 | 10 | 0 (3) | 0 (2) | 0 (2) |
   | 1 | Real-Time | 05 | 10 | 1 (10) | 1 (10) | 0 (10) |
   | 2 | Offline | 05 | 10 | 2 (10) | 2 (10) | 2 (10) |
   | 2 | Real-Time | 05 | 10 | 2 (9) | 2 (9) | 0 (8) |
   | | | | **240** | **6 (42)** | **6 (41)** | **3 (40)** |

   The earlier record's counts are in parentheses. Every network and part not listed has no
   failures in either run.

   - **Where MIPS converged, against the earlier record:**
     - AC bases: 194 solves, with 6,602 iterations before and 7,076 now (+7%), and a median
       time ratio of 1.23;
     - contingency bases: 6,715 to 7,078 iterations, median time ratio 1.24;
     - outages: 6,754 to 6,956 iterations, median time ratio 1.29.

     The problem now has a variable per shunt, up to 5,082 of them on Network 10.
   - **Where the fall-back ran:**

     | Solve | Fell back | Converged |
     |---|---|---|
     | AC base | 12 | 6 |
     | Contingency base | 9 | 3 |
     | Outage | 6 | 3 |

     - MIPS's attempts ended in 9 numerical failures and 3 at the iteration limit.
     - Each converged fall-back took 34 to 37 iterations.
     - The 6 converged fall-backs took 8.2 to 25.0 s each, MIPS's failed attempt included.
       Where MIPS converges itself, its median times are 7.0 s on Network 05, 6.8 s on
       Network 07 and 40.2 s on Network 10.
6. **The objectives, recorded,** on the 198 scenarios where both runs converge:
   - **195 are lower than the earlier record's.** By network, the median changes are:
     - Network 01: −8.4e-4
     - Network 03: −8.4e-7
     - Network 07: −1.6e-4
     - Network 10: −1.7e-3
     - Network 05's one: −2.3e-3

     The largest drop is −1.1%, on Network 10.
   - **3 are higher:** bundle 2's Offline Network 03 scenarios 10, 11 and 15, by 7.3e-8,
     1.7e-8 and 1.1e-9.
     - None has a BINIT outside its range, which is where the bar expected a higher
       objective.
     - Each is under MIPS's cost tolerance, 1e-6 relative. Continuous shunts can't do worse
       than holding them at BINIT, which is inside their range. So these are differences in
       where the two solves stopped, within tolerance, not a worse optimum.
7. **The shunts, recorded:**

   | Network | Switched shunt variables | BINIT outside its range | At a limit |
   |---|---|---|---|
   | 01 | 11 to 19 | 0 | 3 to 10 |
   | 03 | 50 | 0 | 0 to 19 |
   | 05 | 149 to 157 | 0 | 0 to 35 |
   | 07 | 201 | 0 to 25 | 94 to 141 |
   | 10 | 6 to 5,082 | 0 | 3 to 362 |

   - Network 10's counts vary because its scenarios' files hold different numbers of switched
     shunts, all on the same 7,977 buses, and in the same pattern in both parts.
   - Only Real-Time Network 07 has BINITs outside their ranges, in 25 shunts in each
     scenario. Its objectives still fall, by a median of −1.5e-4 against the Offline part's
     −2.1e-4, so holding those shunts at BINIT didn't make them cheaper.

## The failures left: Network 05

Six AC bases fail:
- bundle 1's Offline scenario 2 and Real-Time scenario 5;
- bundle 2's Offline and Real-Time scenarios 6 and 7.

In each, MIPS fails numerically, and the predictor-corrector method then reaches the iteration
limit.
- **Each converges with the reactive limits widened alone, and with the voltage limits relaxed
  alone.** This is the earlier record's finding for Network 05: its data asks for more reactive
  power, or lower voltages, than its limits allow.
- **None converges with the shunts held at BINIT,** or with the predictor-corrector method
  alone.
- **The tie analysis** finds 2 units sharing a marginal cost, as it did in 35 of the earlier
  record's 39 failures there. The earlier record showed those ties aren't the cause.
- **The contingencies** fail in the same 6 scenarios. 3 of their outages converge cold, and
  each failed solve converges with either relaxation.

Phase S3's soft limits, which price these violations, are the planned answer.
