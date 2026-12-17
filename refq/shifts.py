"""Probability that a verdict changes when the reference is exchanged, read from observed changes of score.

For each class of score the table holds the changes of DockQ observed when predicted structures were scored against the
experimental structure of their target and against a second experimental structure of the same complex. The probability
that the verdict of a score at a threshold changes is the fraction of those changes that carry the score across the
threshold. Nothing is fitted. One table holds the changes of predictions of antibody-antigen complexes and one those of
predictions of other protein complexes. src/refq_tool_build_shifts.py and src/refq_shifts_general.py of the analysis
repository write the tables and validate them.
"""
import bisect
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = {"antibody": os.path.join(HERE, "tables", "shifts_antibody.json"), "general": os.path.join(HERE, "tables", "shifts_general.json")}
EPS = 1e-9
_LOADED = {}


def load_shifts(name="antibody"):
    """A bundled name, a path to a file, or a table already read. The pools are prepared once."""
    if isinstance(name, dict):
        return _prepare(name)
    p = TABLES.get(name, name)
    if p in _LOADED:
        return _LOADED[p]
    if not os.path.exists(p):
        raise FileNotFoundError(f"no table of score changes for {name}")
    with open(p) as fh:
        t = json.load(fh)
    _LOADED[p] = _prepare(t)
    return t


def _prepare(t):
    if "_ready" in t:
        return t
    ready = {}
    for c in t["classes"]:
        ready[c] = _cumulate(t["pools"][c]["values"], t["pools"][c]["counts"])
    merged = {}
    for c in t["classes"][1:]:
        for v, k in zip(t["pools"][c]["values"], t["pools"][c]["counts"]):
            merged[v] = merged.get(v, 0) + k
    vs = sorted(merged)
    ready["__success__"] = _cumulate(vs, [merged[v] for v in vs])
    t["_ready"] = ready
    return t


def _cumulate(values, counts):
    cum, total = [], 0
    for k in counts:
        total += k
        cum.append(total)
    return list(values), cum, total


def class_index(score, grades):
    return sum(score >= g for g in grades)


def pool_for(t, score):
    """Sorted changes, cumulative counts and size of the pool used for a score, and the name of that pool."""
    i = class_index(score, t["grades"])
    c = t["classes"][i]
    values, cum, n = t["_ready"][c]
    if n < t["min_n"] and i > 0:
        values, cum, n = t["_ready"]["__success__"]
        c = "success"
    return values, cum, n, c


def change_probability(score, threshold, table="antibody"):
    """Probability that the verdict (at or above the threshold, or below it) changes when the reference is exchanged."""
    score, threshold = float(score), float(threshold)
    if not 0.0 <= score <= 1.0:
        raise ValueError("DockQ must lie between 0 and 1")
    if not 0.0 < threshold < 1.0:
        raise ValueError("the threshold must lie between 0 and 1")
    t = load_shifts(table)
    values, cum, n, _ = pool_for(t, score)
    if n == 0:
        return 0.0
    k = bisect.bisect_left(values, threshold - score - EPS)
    below = cum[k - 1] if k else 0
    return below / n if score >= threshold else (n - below) / n
