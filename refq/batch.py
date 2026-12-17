"""Answers for many scores at once. Each row carries a score and, where known, the reference it was scored against."""
import os

from .core import class_of
from .percase import estimate, load_model
from .predicted import estimate_predicted
from .reference import read_reference

COLUMNS = ["class", "half_width", "low", "high", "class_low", "class_high",
           "p_cross_0.23", "p_cross_0.49", "p_cross_0.80", "note"]
CLASSES = ["incorrect", "acceptable", "medium", "high"]


def _number(row, key):
    v = (row.get(key) or "").strip() if isinstance(row.get(key), str) else row.get(key)
    return None if v in (None, "") else float(v)


_FILES = {}


def _reference(path, base):
    """The reference file of a row, read once. A relative path is taken from the folder of the table."""
    p = path if base is None or os.path.isabs(path) else os.path.join(base, path)
    if p not in _FILES:
        _FILES[p] = read_reference(p)
    return _FILES[p]


def answer(row, predicted=False, model="antibody", base=None):
    """One row. 'dockq' is required. 'kind' (predicted or experimental) overrides the default of the call. 'method' (xray or
    em, default xray), 'resolution' and 'rfree' describe the reference; 'reference' names its PDBx/mmCIF file, from which the
    values not given in the row are read. Returns the added columns; an error goes to 'note'."""
    out = {k: "" for k in COLUMNS}
    filled = {}
    try:
        score = _number(row, "dockq")
        if score is None:
            raise ValueError("no DockQ score")
        kind = (row.get("kind") or "").strip().lower()
        if kind not in ("", "predicted", "experimental"):
            raise ValueError("kind must be predicted or experimental")
        is_pred = predicted if kind == "" else kind == "predicted"
        method = (row.get("method") or "").strip().lower()
        resolution, rfree = _number(row, "resolution"), _number(row, "rfree")
        path = (row.get("reference") or "").strip()
        if path and not is_pred:
            ref = _reference(path, base)
            if not method:
                if ref["method"] is None:
                    raise ValueError(f"the reference file states a method that the models do not cover ({ref['method_stated']})")
                method = filled["method"] = ref["method"]
            if resolution is None and ref["resolution"] is not None:
                resolution = ref["resolution"]
                filled["resolution"] = f"{resolution:g}"
            if rfree is None and method == "xray" and ref["rfree"] is not None:
                rfree = ref["rfree"]
                filled["rfree"] = f"{rfree:g}"
        method = method or "xray"
        if method not in ("xray", "em"):
            raise ValueError("method must be xray or em")
        if is_pred:
            r = estimate_predicted(score, model=model)
            notes = []
        else:
            if not 0.0 <= score <= 1.0:
                raise ValueError("DockQ must lie between 0 and 1")
            if resolution is None:
                out["class"] = class_of(score, load_model(model)["grades"], CLASSES)
                out["note"] = "no resolution: interval not estimated"
                return out
            r = estimate(score, method, resolution, rfree, model=model)
            notes = []
        g, h = r["grades"], r["half_width"]
        low, high = max(0.0, score - h), min(1.0, score + h)
        out.update({"class": class_of(score, g, CLASSES), "half_width": f"{h:.4f}", "low": f"{low:.4f}", "high": f"{high:.4f}",
                    "class_low": class_of(low, g, CLASSES), "class_high": class_of(high, g, CLASSES)})
        for t in g:
            v = r["flip"].get(str(t))
            if v is not None:
                out[f"p_cross_{t:.2f}"] = f"{v:.4f}"
        if r["at_ceiling"]:
            notes.append("probability at the calibration ceiling for " + ", ".join(f"{float(t):.2f}" for t in r["at_ceiling"]))
        if method == "xray" and rfree is None and resolution is not None and not is_pred and load_model(model).get("rfree", True):
            notes.append("crystal reference without Rfree: outside the range of the fit")
        out["note"] = "; ".join(notes)
        out.update(filled)
    except (ValueError, OSError) as e:
        out = {k: "" for k in COLUMNS}
        out["note"] = f"error: {e}"
    return out


def run(rows, predicted=False, model="antibody", base=None):
    """Rows in, rows out: every row keeps its own columns and receives the added ones. A value read from the reference
    file of a row is written to its method, resolution or rfree column."""
    done = []
    for row in rows:
        new = dict(row)
        new.update(answer(row, predicted=predicted, model=model, base=base))
        done.append(new)
    return done
