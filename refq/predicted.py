"""Answer for a predicted structure that was scored against one experimental reference.

The interval is one constant for each category of score: below the acceptable boundary, and at or above it. The constants
were calibrated by split-conformal prediction on predicted structures of antibody-antigen complexes, each scored against two
independent experimental structures of the same complex. The probability that a boundary is crossed is read from the changes
of score observed in the same predictions (refq.shifts); it is given at the boundaries where that estimate was better than
one rate for all predictions. src/refq_tool_build_predicted.py and src/refq_tool_build_shifts.py of the analysis repository
write the packaged files and check them against the analysis.
"""
import json
import os

from .shifts import change_probability, load_shifts

HERE = os.path.dirname(os.path.abspath(__file__))
MODELS = {"antibody": os.path.join(HERE, "models", "antibody_predicted.json")}


def load_predicted(name="antibody"):
    """A bundled name or a path to a file."""
    p = MODELS.get(name, name)
    if not os.path.exists(p):
        raise FileNotFoundError(f"no calibration on predicted structures for {name}")
    with open(p) as fh:
        return json.load(fh)


def estimate_predicted(score, method=None, resolution=None, rfree=None, model="antibody", shifts="antibody"):
    """Answer for one predicted structure, from its score alone. The method, resolution and rfree of the reference were
    used by version 0.3.0; they are accepted and not used. shifts names the table of score changes (None: no probability)."""
    if not 0.0 <= score <= 1.0:
        raise ValueError("DockQ must lie between 0 and 1")
    m = load_predicted(model)
    category = "success" if score >= m["cut"] else "incorrect"
    half = m["half_width"][category]
    flip = {}
    if shifts is not None:
        sh = load_shifts(shifts)
        for t in m["grades"]:
            if any(abs(t - float(x)) < 1e-9 for x in sh.get("per_case", [])):
                flip[str(t)] = round(change_probability(score, t, sh), 4)
    inside = [g for g in m["grades"] if score - half < g <= score + half]
    return {"score": float(score), "kind": "predicted", "model": model, "category": category, "boundaries_inside": inside,
            "cut": m["cut"], "half_width": round(half, 4), "interval": [round(-half, 4), round(half, 4)],
            "coverage": 1.0 - m["alpha"], "flip": flip, "flip_boundaries": sorted(flip),
            "at_ceiling": [], "reference": None, "grades": m["grades"],
            "limits": m.get("limits", []), "validation": m.get("validation", {}), "source": m.get("source", {})}
