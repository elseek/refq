# refq

Version 0.5.0

A DockQ score is read against one reference structure. When another experimental determination of the
same complex is used as the reference, the same assessed structure receives a different score, and it
can receive a different quality class. `refq` reports how large that movement is. It answers three
kinds of question.

- **A predicted structure.** How far does its score move, and how likely is its verdict to change? The
  answer was calibrated on predicted structures of antibody–antigen complexes, each scored against two
  independent experimental structures of the same complex.
- **An experimental structure.** The answer was derived from triples of independent experimental
  structures of the same complex: one structure is assessed, and each of the other two serves in turn
  as the reference.
- **A benchmark.** Given the scores of several prediction methods on the same targets, how far can the
  success rates and their differences be trusted, and would the order of the methods be kept if the
  references were exchanged? This answer is given for antibody–antigen complexes and, from version 0.5.0,
  for other protein complexes (`--table general`).

All scores are those of the official DockQ program, v2.1.3, run with `no_align`. The classes are
incorrect (below 0.23), acceptable (0.23 to 0.49), medium (0.49 to 0.80) and high (0.80 and above).

## Contents

| file | content |
|---|---|
| `refq/` | the package (`predicted.py`, `percase.py`, `core.py`, `threshold.py`, `shifts.py`, `benchmark.py`, `reference.py`, `batch.py`, `selftest.py`, `cli.py`) |
| `refq/models/` | `antibody_predicted.json` for predicted structures; `antibody.json` and `general.json` for experimental structures |
| `refq/tables/` | the class tables `antibody.json` and `general.json`, `threshold_antibody.json`, and the changes of score `shifts_antibody.json` (antibody–antigen complexes) and `shifts_general.json` (other protein complexes) |
| `refq/selftest.json` | the answers that `refq --selftest` must reproduce |
| `examples/benchmark.csv` | a made-up table that shows the layout read by `refq --compare`; its scores are not data |
| `tests/` | the tests |
| `CHANGELOG.md`, `CITATION.cff`, `LICENSE` | the changes between versions, how to cite, and the MIT licence |
| `setup.cfg`, `pyproject.toml` | the metadata of the package and its build |

## Install

Python 3.8 or later is required, and no other package. From the unpacked folder:

```
pip install .
```

Installation takes less than one minute. This version was tested on Ubuntu 22.04 (x86_64) with Python 3.10.12
and on macOS 14.4.1 (x86_64) with Python 3.9.6.

## Check the installation

```
refq --selftest
```

The command takes about one second and prints:

```
refq 0.5.0 self-test
  class table of the antibody set, score 0.48                ok
  class table of the general set, score 0.62                 ok
  experimental structure, crystal reference at 2.0 A         ok
  experimental structure, cryo-EM reference at 3.8 A         ok
  experimental structure, general model, 2.4 A               ok
  predicted structure, score 0.78                            ok
  predicted structure, score 0.15                            ok
  predicted structure, score 0.85                            ok
  threshold 0.23                                             ok
  threshold 0.60                                             ok
  threshold 0.80                                             ok
  change of the verdict at 0.80, score 0.83                  ok
  change of the verdict at 0.23, score 0.25                  ok
  comparison of three methods on 24 targets                  ok
  other protein complexes: change at 0.80, score 0.83        ok
  other protein complexes: the same comparison               ok
  a changed interval model is detected                       ok
  a changed model for predictions is detected                ok
  a changed table of score changes is detected               ok
  a changed table for other complexes is detected            ok
All 20 checks passed.
```

The first sixteen lines are positive controls: each stored case returns its stored answer. The last
four are negative controls: a data file in which the numbers have been changed must fail the same
comparison. The tests are run with `python -m pytest tests`.

## Use

### A predicted structure

```
refq 0.78 --predicted
```

The answer needs the score alone. The command takes less than one second and prints:

```
DockQ 0.780   predicted structure; class with the reference at hand: medium
Calibration: antibody-antigen interfaces; predictions of Chai-1, Protenix v0.5.0, Boltz-1 and Boltz-2
(16,435 cases from 107 antibodies; DockQ v2.1.3, no_align)

If this reference is exchanged for another experimental structure of the same complex:
  the score moves by      -0.100 to +0.100   (95% conformal interval, predictions scoring 0.23 or above)
  Class boundaries inside this interval: 0.80.

  Probability that the 0.23 boundary is crossed:    0.0%
  Probability that the 0.80 boundary is crossed:   43.2%
  No probability is given for 0.49: there the estimate was no better than one rate for all predictions.

Coverage on antibodies held out from calibration: 95.7% (368 predictions);
over 20 divisions, median 96.1% (range 90.9 to 99.6%).

Limits
  - Few antibodies have predictions that score 0.23 or above, so the coverage on antibodies held
    out from calibration varied between divisions of the data (90.9 to 99.6% over 20 divisions).
  - The width differs between prediction models. Calibrated on all but one of the models and
    applied to the remaining one, the median coverage was 99.4% for Chai-1, 93.5% for Protenix
    v0.5.0, 97.3% for Boltz-1, 96.9% for Boltz-2. The interval is not established for a model
    that was not used for calibration.
  - For predictions in the acceptable class (0.23 to 0.49) the constant interval is narrow: its
    coverage was 80.6% in the analysis, where the calibration used 25% of the antibodies.
  - The calibration used antibody-antigen complexes only.
```

### An experimental structure

```
refq 0.78 --resolution 2.0 --rfree 0.24
refq 0.78 --resolution 3.8 --method em
refq 0.62 --resolution 2.4 --table general
refq 0.78 --reference 4nc0.cif.gz
```

The answer needs the reference against which the score was obtained: its resolution, whether it is a
crystal structure (`xray`, the default) or a cryo-EM model (`em`), and for a crystal structure its
Rfree. This answer is fitted on experimental structures. For a predicted structure it is wider than
needed, and `--predicted` should be used.

### The reference file

With `--reference FILE` the method, the resolution and Rfree are read from the coordinate file of the
reference. The file is a PDBx/mmCIF file as distributed by the Protein Data Bank, plain or compressed
with gzip. A value given by hand takes precedence over the file. In a table read by `--batch`, a
column `reference` names the file of each row. The items read are `_exptl.method`,
`_refine.ls_d_res_high` (or `_reflns.d_resolution_high`) for a crystal structure,
`_em_3d_reconstruction.resolution` for a cryo-EM model, and `_refine.ls_R_factor_R_free`. A file that
states another method, or more than one method, is not interpreted, and the values are then given by hand.

The Rfree needs one remark. The models were fitted with the Rfree that the wwPDB validation report
recalculates from the deposited data, whereas a coordinate file holds the value given by the
depositors. Over 4,373 crystal structures of the antibody set the two differed by a median of 0.003
(95th percentile 0.028), and the half-width of the interval moved by a median of 0.001 to 0.003 (95th
percentile 0.012 to 0.037, depending on the class of the score). Either value can therefore be given.
A crystal structure given without any Rfree is another matter: the half-width then moved by a median
of 0.03 to 0.10, because the models were fitted on crystal structures that have an Rfree. `refq` says
so when this happens.

### The class table

```
refq 0.48
refq 0.78 --table general
refq --list-tables
```

Given a score alone, `refq` reads the classes that experimental structures of that class receive when
another reference is used.

### A threshold of your own

```
refq --threshold 0.60
```

prints how often the verdict at that threshold depends on the reference:

```
Threshold 0.60

When the reference is exchanged for another experimental structure of the same complex,
the verdict (at or above the threshold, or below it) changes in:
    experimental structures          6.9%   95% CI 4.7-9.3%   (29,862 cases, 523 complexes)
    predicted, successful targets    2.1%   95% CI 0.5-5.0%   (998 cases, 55 complexes)
    predicted, all targets           0.6%   95% CI 0.1-1.5%   (3,287 cases, 107 complexes)

experimental structures: triples of independent experimental structures of the same complex; one
    structure is scored against each of the other two.
predicted, successful targets: top-ranked predictions of the targets on which at least one
    sample of the model scored 0.23 or above against either reference; each is scored against
    two experimental structures.
predicted, all targets: all top-ranked predictions; each is scored against two experimental
    structures.

Table: antibody (DockQ v2.1.3, no_align). The table describes how often a verdict depends on the
reference at each threshold. It does not propose a threshold.
```

### Many scores at once

```
refq --batch scores.csv --out answers.csv
```

The table needs a column `dockq`. The columns `kind` (`predicted` or `experimental`), `method` (`xray`
or `em`), `resolution`, `rfree` and `reference` (a coordinate file) are read where present, and every
other column is kept. A row without `kind` is taken as experimental unless `--predicted` is given. For
this table

```
id,dockq,kind,method,resolution,rfree
model_1,0.78,predicted,,,
model_2,0.15,predicted,,,
crystal_1,0.71,experimental,xray,2.0,0.24
cryoem_2,0.62,experimental,em,3.4,
```

the command prints

```
id,dockq,kind,method,resolution,rfree,class,half_width,low,high,class_low,class_high,p_cross_0.23,p_cross_0.49,p_cross_0.80,note
model_1,0.78,predicted,,,,medium,0.1000,0.6800,0.8800,medium,high,0.0000,,0.4316,
model_2,0.15,predicted,,,,incorrect,0.0079,0.1421,0.1579,incorrect,incorrect,0.0003,,0.0000,
crystal_1,0.71,experimental,xray,2.0,0.24,medium,0.2694,0.4406,0.9794,acceptable,high,0.0059,0.0205,0.2546,
cryoem_2,0.62,experimental,em,3.4,,medium,0.4203,0.1997,1.0000,incorrect,high,0.0059,0.0430,0.2546,
```

`low` and `high` are the ends of the interval around the score, kept between 0 and 1, and `class_low`
and `class_high` are their classes. A row that cannot be answered keeps its columns and says why in `note`.

### A benchmark

```
refq --compare examples/benchmark.csv --group entry
```

The table holds one row for each prediction: its target, the prediction method and the DockQ score.
The columns are named `target`, `model` and `dockq` unless `--target`, `--by` and `--score-column` say
otherwise. `--group` names a column that ties targets together, for example the PDB entry of several
interfaces; the bootstrap then draws groups. `--thresholds` and `--boot` set the thresholds and the
number of draws, and `--out` writes the full record as JSON. The example table is made up and serves
only to show the layout. The command takes a few seconds and prints:

```
Comparison of 3 methods; up to 24 targets, in 12 groups (column entry). Table of score changes: antibody.
Sampling: bootstrap over groups, 2,000 draws, 95% percentile intervals; a difference is paired.
Exchange: every reference exchanged for another experimental structure of the same complex (95% range).
The exchange is a part of the sampling uncertainty. It is not added to it.

Threshold 0.23
  method           n    rate   sampling 95% CI   in doubt   expected changes   rate after exchange
  A               24   75.0%    54.2 to  95.8%        2            0.5         70.8 to  75.0%
  B               24   75.0%    54.2 to  95.8%        2            0.3         66.7 to  75.0%
  C               24   66.7%    41.7 to  87.5%        4            0.4         58.3 to  66.7%

  difference (points)           value    sampling 95% CI    resolvable
  A - B                          +0.0      +0.0 to   +0.0          -
  A - C                          +8.3      +0.0 to  +25.0       18.0
  B - C                          +8.3      +0.0 to  +25.0       18.0

  after exchange                scores change independently       scores change together
                                range             order not kept   range             order not kept
  A - B                         -4.2 to +4.2      tie              -4.2 to +4.2      tie
  A - C                         +4.2 to +16.7     1.7%             +4.2 to +16.7     1.3%
  B - C                         +4.2 to +16.7     1.7%             +4.2 to +16.7     1.4%

Threshold 0.49
  method           n    rate   sampling 95% CI   in doubt   expected changes   rate after exchange
  A               24   58.3%    37.5 to  79.2%        4            1.3         50.0 to  66.7%
  B               24   66.7%    41.7 to  87.5%        4            0.8         58.3 to  70.8%
  C               24   25.0%     8.3 to  41.7%       11            3.3         12.5 to  37.5%

  difference (points)           value    sampling 95% CI    resolvable
  A - B                          -8.3     -20.8 to   +0.0       14.0
  A - C                         +33.3*    +16.7 to  +50.0       26.9
  B - C                         +41.7*    +20.8 to  +66.7       35.2

  after exchange                scores change independently       scores change together
                                range             order not kept   range             order not kept
  A - B                         -16.7 to +4.2     27.4%            -12.5 to +0.0     19.9%
  A - C                         +16.7 to +45.8    <0.1%            +20.8 to +45.8    <0.1%
  B - C                         +25.0 to +50.0    <0.1%            +25.0 to +50.0    <0.1%

Threshold 0.80
  method           n    rate   sampling 95% CI   in doubt   expected changes   rate after exchange
  A               24   25.0%     8.3 to  41.7%        9            3.2         16.7 to  37.5%
  B               24   29.2%    12.5 to  50.0%        9            3.2         12.5 to  33.3%
  C               24    0.0%     0.0 to   0.0%        0            0.2          0.0 to   4.2%

  difference (points)           value    sampling 95% CI    resolvable
  A - B                          -4.2     -12.5 to   +0.0        9.7
  A - C                         +25.0*     +8.3 to  +41.7       25.6
  B - C                         +29.2*    +12.5 to  +50.0       26.9

  after exchange                scores change independently       scores change together
                                range             order not kept   range             order not kept
  A - B                         -12.5 to +16.7    71.5%            -4.2 to +12.5     83.6%
  A - C                         +12.5 to +37.5    <0.1%            +12.5 to +37.5    <0.1%
  B - C                         +12.5 to +33.3    <0.1%            +12.5 to +33.3    <0.1%

in doubt: verdicts whose 95% interval holds the threshold (-: no interval for single predictions of these
  interfaces). expected changes: verdicts expected to change when the reference is exchanged.
*: the sampling interval excludes zero. resolvable: smallest difference detected with power 0.80 at a two-
  sided level of 0.05, in points (-: the two methods agree on every target).
after exchange: where the difference would lie if the scores of the two methods changed independently, or
  together. order not kept: probability that the difference reaches zero or changes its sign.

Limits
  - The changes of score come from predictions of 4 models for antibody-antigen complexes (Chai-1, Protenix
    v0.5.0, Boltz-1, Boltz-2). The probabilities are not established for another prediction model or another
    class of interface.
  - Few antibodies have predictions that score 0.23 or above, so the checks on antibodies held out from the
    pool varied between divisions of the data. At 0.80 the range of a success rate covered the observed change
    in 100.0% of benchmark draws (median of 20 divisions; 84.7 to 100.0%), and the range of a difference
    between two methods in 100.0% (78.0 to 100.0%).
  - Within 0.10 of the 0.80 boundary the probability is somewhat high: the boundary was crossed in 29.8% of
    cases where the pool gave 30.7% on average (medians of the divisions).
  - The pools rest on few antibodies: 12 for the high class (1,430 changes), 23 for the medium class (570) and
    23 for the acceptable class (180).
  - No probability is given for one prediction at 0.49: there the estimate was no better than one rate for all
    predictions. A comparison still sums the expected number of changes at that threshold from the pool.
  - A comparison takes the targets as independent. Several interfaces of one entry share their reference, so
    the range can be too narrow for them.
  - For the difference between two methods the range is given under two assumptions: their scores change
    independently, or together. On held-out antibodies both verdicts changed in 0 of 8 pairs of predictions
    that lay within their intervals of the 0.80 boundary; 2.0 were expected if independent and 0.5 if
    together.
  - The changes run from the reference of the target to a second reference and are not symmetric: 62% of the
    changes in the high class are negative, and 61% of those in the medium class are positive.
```

For protein–protein interfaces that contain no antibody, the changes of score are read from a second
table:

```
refq --compare examples/benchmark.csv --group entry --table general
```

The output has the same layout. The column of verdicts in doubt is left empty (`-`), because the
interval for a single prediction was calibrated on antibody–antigen complexes only. The limits of this
table are printed below the comparison.

Two questions are kept apart in this output. The sampling interval says how far a rate or a difference
would move if other targets had been drawn. The exchange says how far it would move if the same
predictions had been scored against other experimental structures of the same complexes. The second is
a part of the first: when the reference of each target is one of the experimental structures of its
complex, a bootstrap over the targets already contains the contribution of the reference. The exchange
is therefore not added to the sampling interval. It answers a question of its own, namely whether a
rate or an order of two methods rests on verdicts that the reference could change.

### From Python

```python
from refq import (change_probability, compare, crossing, estimate, estimate_predicted, query,
                  read_reference)

p = estimate_predicted(0.78)
p["interval"]            # 95% conformal interval on the change in score
p["boundaries_inside"]   # class boundaries that lie inside the interval
p["flip"]["0.8"]         # probability that the 0.80 boundary is crossed
p["limits"]              # where the answer should not be relied on

change_probability(0.83, 0.80)                # the same probability for any score and threshold

ref = read_reference("4nc0.cif.gz")           # method, resolution and Rfree of a reference
e = estimate(0.78, ref["method"], ref["resolution"], rfree=ref["rfree"])   # experimental structure
e["interval"], e["flip"], e["at_ceiling"], e["source"]

r = query(0.48, table="antibody")             # class table
r["class"], r["to"]["medium"]["fraction"], r["changes"]

c = crossing(0.60)                            # verdict at a threshold
c["experimental"]["fraction"], c["predicted"]["ci"]

b = compare(rows, group="entry")              # rows: dicts with target, model, dockq
g = compare(rows, group="entry", table="general")   # interfaces that contain no antibody
b["by_threshold"]["0.8"]["methods"], b["by_threshold"]["0.8"]["pairs"]
```

## What the answers rest on

### Predicted structures: the interval

The calibration used 16,435 cases from 107 antibodies. A case is a predicted structure scored against the
experimental structure of its target and against a second experimental structure of the same complex
from another publication. The predictions are those of Chai-1, Protenix v0.5.0, Boltz-1 and Boltz-2, five
samples of each model for each target, and every target was deposited after the training cutoff of the
model that predicted it. The absolute difference between the two scores was calibrated
by split-conformal prediction, separately for predictions that score below 0.23 and for those that
score 0.23 or above against the reference at hand. The antibodies were divided, so that the constants
come from 80 antibodies and were tested on the other 27. In the analysis, an interval that also used the
score and the resolution, method and Rfree of the reference was not better than one constant for each
category, so the package carries the constants.

| score against the reference at hand | half-width of the 95% interval | coverage on held-out antibodies, top-ranked predictions | coverage over 20 divisions (median, range) |
|---|---|---|---|
| 0.23 or above | 0.100 | 95.7% (368 predictions, 13 antibodies) | 96.1% (90.9 to 99.6%) |
| below 0.23 | 0.008 | 98.0% (928 predictions, 25 antibodies) | 94.2% (87.0 to 99.6%) |

### Predicted structures: the probability that a verdict changes

The same cases give the changes of score, that is, the second score minus the first. The changes are
kept in four pools, one for each class of the first score: 7,775 changes from 78 antibodies for the
incorrect class, 180 from 23 for the acceptable class, 570 from 23 for the medium class and 1,430 from 12
for the high class. The probability that the verdict of a score at a threshold changes is the fraction
of the changes in the pool of its class that carry the score across the threshold. Nothing is fitted.
The pools come from the same 80 antibodies as the constants of the interval.

The probabilities were tested in 20 divisions of the antibodies, each with the pools built on three
quarters of the antibodies and the top-ranked predictions of the remaining quarter held out.

| boundary | crossed, observed | probability, mean | Brier score: pools | one rate for all | divisions in which the pools were better |
|---|---|---|---|---|---|
| 0.23 | 0.10% | 0.09% | 0.0008 | 0.0010 | 16 of 20 |
| 0.49 | 0.31% | 0.25% | 0.0026 | 0.0031 | 11 of 20 |
| 0.80 | 6.03% | 6.00% | 0.0349 | 0.0570 | 20 of 20 |

(Medians of the 20 divisions.) By a rule set before the test, a probability is given for one
prediction where the pools were better than one rate in at least 15 divisions, that is, at 0.23 and at
0.80. Version 0.3.0 gave the probability at 0.80 from a logistic model that used the resolution, method
and Rfree of the reference. The pools were better than that model in all 20 divisions (Brier score
0.0349 against 0.0424) and replaced it. Within 0.10 of the 0.80 boundary the boundary was crossed in
29.8% of cases where the pools gave 30.7% on average, so the probability is somewhat high there.

### The comparison of a benchmark

For each method and threshold, `refq --compare` gives the success rate with a 95% percentile interval
from a bootstrap over the targets or groups (2,000 draws by default), the number of verdicts whose 95%
interval holds the threshold, the number of verdicts expected to change when the reference is
exchanged, and the range in which the rate would then lie. For each pair of methods it gives the
difference on their common targets with a paired interval, the smallest difference that the benchmark
detects with a power of 0.80 at a two-sided level of 0.05 (Connor, 1987, with a design effect for
grouped targets), and the range of the difference and the probability that the order is not kept when
the reference is exchanged.

The exchange is computed exactly from the probabilities of the single verdicts, with the targets taken
as independent. For two methods on the same target the joint behaviour is not modelled. Two
assumptions bracket it: the two scores change independently, or they receive the same quantile of
change and so move together.

The ranges were tested in the same 20 divisions. In each, 50 benchmarks were drawn from the held-out
antibodies with one second reference for each target, and the observed change was compared with the
range (benchmarks in which the range was a single point are left out of the percentages).

| threshold | range of a success rate covered the observed change | range of a difference: independent | together |
|---|---|---|---|
| 0.23 | 100.0% (92.0% to 100.0%) | 100.0% (94.7% to 100.0%) | 100.0% (94.7% to 100.0%) |
| 0.49 | 100.0% (66.7% to 100.0%) | 100.0% (72.7% to 100.0%) | 100.0% (72.7% to 100.0%) |
| 0.80 | 100.0% (84.7% to 100.0%) | 100.0% (78.0% to 100.0%) | 100.0% (76.0% to 100.0%) |

(Median and range of the 20 divisions; nominal 95%.) When the second score was taken from another
target instead, the coverage at 0.80 fell to 58.7%, which shows that the test can fail.

The comparison has these limits, which `refq` prints with every comparison.

- The changes of score come from predictions of 4 models for antibody-antigen complexes (Chai-1, Protenix v0.5.0, Boltz-1, Boltz-2). The probabilities are not established for another prediction model or another class of interface.
- Few antibodies have predictions that score 0.23 or above, so the checks on antibodies held out from the pool varied between divisions of the data. At 0.80 the range of a success rate covered the observed change in 100.0% of benchmark draws (median of 20 divisions; 84.7 to 100.0%), and the range of a difference between two methods in 100.0% (78.0 to 100.0%).
- Within 0.10 of the 0.80 boundary the probability is somewhat high: the boundary was crossed in 29.8% of cases where the pool gave 30.7% on average (medians of the divisions).
- The pools rest on few antibodies: 12 for the high class (1,430 changes), 23 for the medium class (570) and 23 for the acceptable class (180).
- No probability is given for one prediction at 0.49: there the estimate was no better than one rate for all predictions. A comparison still sums the expected number of changes at that threshold from the pool.
- A comparison takes the targets as independent. Several interfaces of one entry share their reference, so the range can be too narrow for them.
- For the difference between two methods the range is given under two assumptions: their scores change independently, or together. On held-out antibodies both verdicts changed in 0 of 8 pairs of predictions that lay within their intervals of the 0.80 boundary; 2.0 were expected if independent and 0.5 if together.
- The changes run from the reference of the target to a second reference and are not symmetric: 62% of the changes in the high class are negative, and 61% of those in the medium class are positive.

### Other protein complexes

The table `general` holds the changes of score of predictions of protein complexes that contain no
antibody. The predictions are the top-ranked models of Boltz-1 and Chai-1 in the public evaluation of
Boltz-1, and each was scored against the experimental structure of its target and against a second
experimental structure of the same proteins: 726 changes from 126 targets. The pools were built on
three quarters of the targets (94) and hold
169 changes for the incorrect class, 83 for the acceptable class, 168 for the medium class and 130 for the high
class. The probabilities and the ranges were tested
as for the antibody table, in 20 divisions of the targets with 50 benchmarks drawn in each.

| boundary | crossed, observed | probability, mean | Brier score: pools | one rate for all | divisions in which the pools were better |
|---|---|---|---|---|---|
| 0.23 | 7.6% | 6.9% | 0.0713 | 0.0706 | 3 of 20 |
| 0.49 | 8.9% | 7.6% | 0.0799 | 0.0812 | 9 of 20 |
| 0.80 | 12.2% | 13.8% | 0.0913 | 0.1078 | 17 of 20 |

| threshold | range of a success rate covered the observed change | range of a difference: independent | together |
|---|---|---|---|
| 0.23 | 100.0% (50.0% to 100.0%) | 100.0% (100.0% to 100.0%) | 100.0% (100.0% to 100.0%) |
| 0.49 | 100.0% (42.0% to 100.0%) | 100.0% (100.0% to 100.0%) | 100.0% (78.0% to 100.0%) |
| 0.80 | 100.0% (36.0% to 100.0%) | 100.0% (100.0% to 100.0%) | 100.0% (82.0% to 100.0%) |

(Median and range of the 20 divisions; nominal 95%.) By the same rule as for the antibody table, a
probability for one prediction is given at 0.80 only. The ranges of a comparison are given at all three
thresholds; they were wider than nominal in the median division and too narrow in some divisions, as
the ranges in the table show. When the second score was taken from another target instead, the coverage
at 0.80 fell to 76.5%, which shows that the test can fail. `src/refq_shifts_general.py` of the
analysis repository writes this table and runs these checks. The limits of this table are printed with
every comparison that uses it.

### Experimental structures

Given the resolution of the reference, whether it is a crystal structure or a cryo-EM model, and for a
crystal structure its Rfree, `refq` returns an interval on the change in score and a probability for
each class boundary. The interval is a normalized split-conformal interval. Its coverage holds in
finite samples without an assumption about the shape of the distribution, provided the calibration
sample and the case at hand are exchangeable. The probabilities come from a logistic model calibrated
by isotonic regression against the observed rate at which the boundary is crossed.

| model | complexes held out | coverage at a nominal 95% | median width | coverage over 20 divisions (median, range) |
|---|---|---|---|---|
| `antibody` | 131 | 96.0% | 0.340 | 94.2% (90.2 to 97.1%) |
| `general` | 234 | 94.1% | 0.232 | 95.0% (91.4 to 97.1%) |

The `general` model was fitted without the Rfree, which was not collected for that set, and an Rfree
given with it is not used. An Rfree given for a cryo-EM model is not used either. The output says when
this happens.

Two tests show where the estimate should not be trusted without recalibration.

- **Later structures.** When the model was fitted and calibrated on the earlier 75% of the complexes by
  deposition date and tested on the later 25%, the coverage at a nominal 95% was 92.5% (89.0 to 96.2%
  over 20 divisions) for the antibody set and 95.1% (93.1 to 96.3%) for the general set. The output
  gives the date up to which the structures used for fitting and calibration were deposited. For
  structures deposited well after that date, recalibrate.
- **Another class of interface.** The antibody model applied to the general set covered 94.6% of cases
  at a nominal 95% (93.3 to 95.6% over 20 divisions), but its intervals were too wide at lower levels
  (66.5% at a nominal 50%), and it predicted that the 0.80 boundary would be crossed in 4.1% of cases
  where 10.0% were observed. Use the model that matches your interfaces.

A probability reported at the calibration ceiling is the highest rate the calibration sample supports.
For the antibody model the ceiling at the 0.80 boundary is 45.7%. Read a probability at the ceiling as a
lower bound.

Applied to predicted structures that scored 0.49 or above (1,003 top-ranked predictions), this interval
contained the change in every case. It is valid for predictions but wider than needed, which is why the package carries a
separate calibration for them.

The reading of the reference file was checked against the values used for fitting. The method and the
resolution read from the file agreed with them in 9,302 of 9,318 entries of the antibody set, and the
Rfree read from the file equalled the deposited value recorded in the validation report in all 4,489
crystal structures that have both.

### The two class tables

| table | built from | triples | complexes | structures deposited up to |
|---|---|---|---|---|
| `antibody` | antibody–antigen interfaces | 29,862 | 523 | 2026-08-09 |
| `general` | protein–protein interfaces that contain no antibody | 33,729 | 934 | 2026-09-23 |

Each table has one row for each class. The row gives the classes that structures of that class receive
when the other reference is used, with 95% confidence intervals obtained by resampling complexes. Each
triple is read twice, once with each of its two references at hand. The class is kept in the following
fractions of cases.

| class with the reference at hand | `antibody` | `general` |
|---|---|---|
| incorrect | 46.6% (18 complexes) | 50.2% (50) |
| acceptable | 35.1% (63) | 53.7% (55) |
| medium | 57.6% (267) | 57.0% (205) |
| high | 87.4% (474) | 94.1% (899) |

The rows for the incorrect and acceptable classes rest on few complexes, because two experimental
structures of the same complex rarely differ that much, and their intervals are wide. The tables are
not interchangeable. `refq` prints the table it used.

### The threshold table

For every threshold from 0.05 to 0.95 in steps of 0.01, the table gives the fraction of cases in which
the score is at or above the threshold against one reference and below it against the other, with 95%
confidence intervals obtained by resampling complexes. It holds three sets of cases: the triples of
experimental structures of the antibody set, the top-ranked predictions of the targets on which the
model succeeded at least once, and all top-ranked predictions. The table describes how often a verdict
depends on the reference. It does not propose a threshold.

## Limits

The answers describe how far the verdict moves when the reference is exchanged, not how far the assessed
structure departs from the truth. The models and tables for experimental structures were derived from
experimental structures, most of which score above 0.49 against each other. Few such cases score below
0.23, and the estimate for experimental structures should not be relied on in that range. The answers
for predicted structures were calibrated on antibody–antigen complexes and on four prediction models.
The answers for benchmarks were calibrated on the same complexes and, for other protein complexes, on
the top-ranked predictions of two models. They have the limits listed above, which the package prints
with every answer.

## Rebuilding the data files

The data files are written by five scripts of the analysis repository. `src/refq_tool_build.py` writes
the models and class tables for experimental structures. `src/refq_tool_build_predicted.py` writes
the constants for predicted structures and the threshold table. `src/refq_tool_build_shifts.py` writes
the changes of score and validates the probabilities and the ranges, and `src/refq_shifts_general.py`
does the same for other protein complexes. `src/refq_tool_selftest.py`
writes the stored answers of the self-test and the example table. Each script checks, before it
writes, that the packaged calculation reproduces the analysis, and each runs negative controls in the
same run. `src/refq_reference_check.py` holds the check of the reference files.

## How to cite

Lee, K. refq: how far a DockQ verdict moves when the reference structure is exchanged, version 0.5.0.
Zenodo. https://doi.org/10.5281/zenodo.25316828. `CITATION.cff` holds the same information in a form that
reference managers read.

## Licence

MIT. Copyright (c) ELSEEK Inc.
