"""How often the verdict at a threshold changes when the reference is exchanged.

The table holds, for thresholds from 0.05 to 0.95, the fraction of cases in which the score is at or above the threshold
against one reference and below it against the other. src/refq_tool_build_predicted.py of the analysis repository writes the
table from the sweep of the threshold (src/d23_threshold_sweep.py).
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = {"antibody": os.path.join(HERE, "tables", "threshold_antibody.json")}
KINDS = ("experimental", "predicted", "predicted_all")


def load_threshold(name="antibody"):
    """A bundled name or a path to a file."""
    p = TABLES.get(name, name)
    if not os.path.exists(p):
        raise FileNotFoundError(f"no threshold table for {name}")
    with open(p) as fh:
        return json.load(fh)


def crossing(threshold, table="antibody"):
    """Fraction of verdicts that change at the threshold, read at the nearest threshold of the table (steps of 0.01)."""
    t = load_threshold(table)
    grid = t["thresholds"]
    threshold = float(threshold)
    if not grid[0] - 1e-9 <= threshold <= grid[-1] + 1e-9:
        raise ValueError(f"the threshold must lie between {grid[0]:.2f} and {grid[-1]:.2f}")
    j = min(range(len(grid)), key=lambda i: abs(grid[i] - threshold))
    out = {"threshold": threshold, "read_at": grid[j], "table": table}
    for k in KINDS:
        s = t[k]
        out[k] = {"fraction": s["rate"][j], "ci": [s["ci_low"][j], s["ci_high"][j]], "n": s["n"], "n_complexes": s["n_complexes"],
                  "cases": s["cases"]}
    out["source"] = t.get("source", {})
    return out
