# GO Challenge 1 evaluation reference results

The numbers the ARPA-E Grid Optimization (GO) Competition's Challenge 1 evaluator scored for
each scenario's `c_slack` solution, for `tests/go_evaluation_data_test.rs`, which checks
`ybus_powerflow`'s port of that evaluator (`scopf::evaluation`) against them. The evaluator is
`evaluation.py` in [GOCompetition/Evaluation](https://github.com/GOCompetition/Evaluation), at
commit `6449d3c`. Its code has no license and isn't in this repository: it was run locally, and
only its output numbers are here (`docs/ScopfChecklist.md`, phase S2). The scenarios are the
Challenge 1 Original Datasets, which `scripts/fetch-go-c1.sh` fetches.

## How they were made

These files were made by hand, once, during phase S2's cross-check (2026-12-25). Nothing in the
repository regenerates them.

- **The solutions:** for each of the 240 scenarios, `examples/scopf_evaluate.rs` with
  `--trim 20` wrote the scenario's trimmed contingency list (the first 20 in `case.con`'s
  order, plus the first generator outage if none is among them) as a `case.con`. It also wrote
  the `c_slack` solution's `solution1.txt` and `solution2.txt`
  (`ScopfSolution::c_slack`, the competition's WorstCase solution).
- **The evaluation:** `evaluation.run` scored each one with the scenario's `case.raw`,
  `case.rop` and `case.inl`, the trimmed `case.con`, and the two solution files. It ran under
  Python 3.10.7 with numpy 1.26.4, scipy 1.13.1 and pandas 2.2.3.
- **The columns** are `run`'s return values, unchanged.

## `c_slack_trimmed.csv`

| Column | What it holds |
|---|---|
| `scenario` | The scenario's folder, below the data's folder |
| `contingencies` | How many contingencies the trimmed list has |
| `objective` | The objective: cost, plus the weighted penalties of the base case and the contingencies ($/h) |
| `cost` | The base case's generation cost ($/h) |
| `penalty` | `objective` − `cost` ($/h) |
| `max_soft_violation` | The largest violation of a constraint that is priced (p.u.) |
| `max_hard_violation` | The largest violation of a constraint that must hold (p.u.) |
| `infeasible` | 1 if the largest hard violation is over 1e-4 p.u., else 0 |
