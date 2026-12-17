# Changes

## 0.5.0

- A comparison can be made for protein-protein interfaces that contain no antibody (`refq --compare TABLE
  --table general`, `compare(rows, table="general")`). The changes of score come from the top-ranked
  predictions of Boltz-1 and Chai-1 for 94 targets, each scored against two experimental structures. The
  ranges were tested on targets held out from the pools, and the limits are printed with the comparison.
- With this table the number of verdicts in doubt is not given, because the interval for a single prediction
  was calibrated on antibody-antigen complexes only.
- `change_probability(score, threshold, "general")` gives the probability for one prediction; it was better
  than one rate for all predictions at the 0.80 boundary only.
- The self-test has 20 checks. All answers of version 0.4.0 are unchanged.

## 0.4.0

- Comparison of prediction methods on a benchmark (`refq --compare`, `compare`): success rates and paired
  differences with bootstrap intervals, the smallest difference that the benchmark resolves, the number of
  verdicts expected to change when the reference is exchanged, and whether the order of two methods would be kept.
- The probability that the verdict of a prediction changes is read from the changes of score observed in the
  calibration (`change_probability`). It needs the score alone and is given at the 0.23 and 0.80 boundaries.
  At 0.80 it replaces the logistic model of version 0.3.0, which it outperformed in all 20 divisions of the
  data. This is the only answer of version 0.3.0 that changed.
- The method, the resolution and Rfree of a reference are read from its PDBx/mmCIF file (`--reference`,
  the column `reference` of a batch table, `read_reference`).
- The documentation states which Rfree the models were fitted with, and `refq` says when a crystal reference
  is given without an Rfree.
- Version 0.3.0 was not released. The interval for predicted structures and all answers for experimental
  structures are unchanged.

## 0.3.0

- Answers for predicted structures (`refq SCORE --predicted`, `estimate_predicted`): a 95% conformal interval
  with one constant for predictions that score below 0.23 and one for those that score 0.23 or above, and the
  probability that the 0.80 boundary is crossed. The limits of the calibration are printed with every answer.
- How often the verdict at a threshold changes with the reference (`refq --threshold T`, `crossing`).
- Many scores at once from a comma-separated table (`refq --batch`).
- `refq --selftest` checks an installation against stored answers, with negative controls. `refq --version`.
- The answers for single cases say which class boundaries lie inside the interval.
- The answers for experimental structures (`estimate`, `query`) and their data files are those of version 0.2.0.

## 0.2.0

- Class tables and models rebuilt on the scores of the official DockQ program (v2.1.3, `no_align`).
- The output gives the date up to which the structures used for calibration were deposited.
- The Rfree is used only where the model was fitted with it.

## 0.1.0

- First version: the class table and the estimate for a single case.
