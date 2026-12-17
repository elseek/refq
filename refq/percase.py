"""Per-case answer from the properties of the reference structure. Only coefficients are used, so no outside package is needed.

The interval is a normalized split-conformal interval, which holds its coverage in finite samples. The probability that a
boundary is crossed is a logistic regression followed by isotonic calibration. The fitting and its validation are in
src/refq_fit.py and src/refq_official.py of the analysis repository, and src/refq_tool_build.py writes the packaged files.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
MODELS = {"antibody": os.path.join(HERE, "models", "antibody.json"),
          "general": os.path.join(HERE, "models", "general.json")}


def load_model(name="antibody"):
    p = MODELS.get(name, name)
    if not os.path.exists(p):
        raise FileNotFoundError(f"no model for {name}")
    with open(p) as fh:
        return json.load(fh)


def _raw(score, grades, method, resolution, rfree, near=None):
    """The six raw columns of one case. The second column is the distance to a boundary: to the nearest boundary in the
    interval model, and to the boundary in question in the model of that boundary."""
    if near is None:
        near = min(abs(score - t) for t in grades)
    return [float(score), near, float(resolution),
            1.0 if method == "em" else 0.0,
            0.30 if rfree is None else float(rfree),
            0.0 if rfree is None else 1.0]


def _expand(raw):
    """The ten columns of the interval model, derived from the raw columns."""
    a, near, r, em, rf, has = raw
    return [a, a ** 2, near, math.sqrt(near + 1e-3), r, r ** 2, em, rf, has, em * r]


def _dot(c, x, b):
    if len(c) != len(x):
        raise ValueError(f"model expects {len(c)} columns, got {len(x)}")
    return sum(ci * xi for ci, xi in zip(c, x)) + b


def _isotonic(step, p):
    xs, ys = step["x"], step["y"]
    if p <= xs[0]:
        return ys[0]
    if p >= xs[-1]:
        return ys[-1]
    for i in range(1, len(xs)):
        if p <= xs[i]:
            x0, x1, y0, y1 = xs[i - 1], xs[i], ys[i - 1], ys[i]
            if x1 == x0:
                return y1
            return y0 + (y1 - y0) * (p - x0) / (x1 - x0)
    return ys[-1]


def estimate(score, method, resolution, rfree=None, model="antibody"):
    """Answer for one case. method is 'xray' or 'em', resolution is in angstrom, and rfree applies to crystal structures.
    The rfree is not used for a cryo-EM reference or with a model fitted without it (general); rfree_used reports this."""
    if not 0.0 <= score <= 1.0:
        raise ValueError("DockQ must lie between 0 and 1")
    if resolution is None or float(resolution) <= 0:
        raise ValueError("a positive resolution in angstrom is required")
    m = load_model(model)
    grades = m["grades"]
    used = rfree is not None and method != "em" and m.get("rfree", True)
    if not used:
        rfree = None
    raw = _raw(float(score), grades, method, resolution, rfree)
    x = _expand(raw)
    s = math.exp(_dot(m["interval"]["coef"], x, m["interval"]["intercept"])) + 1e-3
    half = m["q"] * s
    flip, at_ceiling = {}, []
    for t, f in m["flip"].items():
        rawt = _raw(float(score), grades, method, resolution, rfree,
                    near=abs(float(score) - float(t)))
        z = _dot(f["coef"], rawt, f["intercept"])
        p = 1.0 / (1.0 + math.exp(-z))
        v = _isotonic(f["isotonic"], p)
        flip[t] = round(v, 4)
        if v >= f["isotonic"]["y"][-1] - 1e-9:
            at_ceiling.append(t)
    return {"score": float(score), "model": model, "method": method,
            "resolution": float(resolution), "rfree": rfree, "rfree_used": used,
            "half_width": round(half, 4),
            "interval": [round(-half, 4), round(half, 4)],
            "coverage": 1.0 - m["alpha"], "flip": flip, "grades": grades,
            "at_ceiling": at_ceiling, "source": m.get("source", {})}
