# MIPS's warm shift, rerun, 2026-12-23

The GO survey (goal 4, phase G5) found every AC contingency failure on Networks 03 and 07
was a warm start failing at `warm_shift` 1e-4 where the cold solve converged, and that 1e-6
solves them all. This reran November's outage survey
([`opf-outage-warm-start-2026-11-19.md`](opf-outage-warm-start-2026-11-19.md)) for MIPS at
those two shifts, on the current code, with identical generators tied, to check the change
of default against the MATPOWER cases.

**Outcome:** the default became 1e-6 (decided with the maintainer, 2026-12-23), with a
fall-back for failed warm starts required as a follow-up (`OptimizationChecklist.md`, "Warm
starts for OPF sequences"). Neither shift is free of regressions, and they fail on different
cases.

## The survey

- **The machine:** an Intel Core i7-6600U (2 cores, 4 threads), Linux 5.15. The release
  build ran one solve at a time. Times are single runs, so only their ratios are compared.
- **The run:** `YBUS_SEQUENCE_CASES="case9 case30 case118 case300 case2383wp case3120sp
  case9241pegase" YBUS_SEQUENCE_SEQUENCES="branch-outages generator-outages"
  YBUS_SEQUENCE_SOLVERS=mips YBUS_SEQUENCE_SHIFTS="1e-4,1e-6"
  scripts/benchmark-opf-sequence.sh`. Its rows are in
  [`opf-warm-shift-2026-12-23.csv.gz`](opf-warm-shift-2026-12-23.csv.gz).
- **What it didn't cover:** case9241pegase's AC branch outages ran over the 3,600 s limit
  per run after 43 of 50, and its generator outages were stopped unfinished, leaving no rows.
  November found 4 of its 6 regressions at 1e-4 in those generator outages.
- **The verdicts** are November's: a `regression` is a warm step that failed where the cold
  one converged; a `miss` is O3's bar without `LAM_Q`, against the cold step.

## The results

The 1,049 warm steps per shift that both runs have. Speedups are the medians, over the steps
where both solves converged, of the cold solve's time over the warm one's.

| Shift | Run | Median iterations | Regressions | Misses | Rescues | Local optima | Speedup DC, AC |
|---|---|---|---|---|---|---|---|
| 1e-4 | this rerun | 7 | 0 | 7 | 48 | 1 | ×1.72, ×2.89 |
| 1e-4 | November | 7 | 2 | 3 | 52 | 2 | |
| 1e-6 | this rerun | 5 | 5 | 5 | 46 | 1 | ×2.18, ×3.63 |
| 1e-6 | November | 5 | 4 | 5 | 49 | 1 | |

- **1e-6's regressions** are the same steps as November's: case2383wp's AC branch outage 8
  and generator outage 42, case3120sp's AC generator outage 29 and DC branch outage 7. The
  rerun adds case3120sp's DC branch outage 19.
- **1e-4's** are case9241pegase's AC. Its branch outages 31 and 41 regressed in November;
  this rerun has no regression there but five feasibility misses (7, 13, 19, 28 and 41). The
  tie rows are the one change to the problem between the runs; whether they're why isn't
  established.
- **The misses otherwise** are November's: `LAM_P` on case30's and case300's AC, and
  complementarity just over the bar on case2383wp and case3120sp at 1e-6.

## With the GO contingencies

The outage step of each GO scenario, warm from its contingency base, as the G5 survey solves
it:
- **Networks 03 and 07:** at 1e-4, 21 of 23 scenarios fail warm, the survey's 23 less two
  that converged in 49 and 54 iterations this time. At 1e-6 all 23 converge in 16–21
  iterations, against 29–41 cold, to the cold objective within 1.1e-8. At 1e-8 they take
  5–10.
- **Network 10, bundle 1:** all 18 scenarios whose contingency base converges converge warm
  at both shifts, usually in fewer iterations at 1e-6.

Across every record, 1e-4 has about 30 regressions (PR C's 3, November's outages' 6, the GO
networks' 21) and 1e-6 has 9 (November's 4, this rerun's 5).
