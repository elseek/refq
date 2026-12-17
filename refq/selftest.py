"""Checks that the installed package reproduces the values it was shipped with.

Positive controls: every stored case returns its stored answer. Negative controls: a model in which one number has been
changed must fail the same comparison, which shows that the comparison can detect a damaged file.
"""
import json
import os
import tempfile

from . import __version__
from .core import query
from .percase import MODELS, estimate
from .predicted import MODELS as PREDICTED_MODELS
from .predicted import estimate_predicted
from .benchmark import compare
from .shifts import TABLES as SHIFT_TABLES
from .shifts import change_probability
from .threshold import crossing

HERE = os.path.dirname(os.path.abspath(__file__))
CALLS = {"query": query, "estimate": estimate, "estimate_predicted": estimate_predicted, "crossing": crossing,
         "change_probability": change_probability, "compare": compare}


def _same(expect, got):
    if isinstance(expect, dict):
        return isinstance(got, dict) and all(k in got and _same(v, got[k]) for k, v in expect.items())
    if isinstance(expect, list):
        return isinstance(got, list) and len(expect) == len(got) and all(_same(a, b) for a, b in zip(expect, got))
    if isinstance(expect, float) or isinstance(got, float):
        return got is not None and abs(float(expect) - float(got)) <= 1e-9
    return expect == got


def _mirror(t):
    """Every change of score takes the opposite sign."""
    for pool in t["pools"].values():
        pool["values"] = [-v for v in reversed(pool["values"])]
        pool["counts"] = list(reversed(pool["counts"]))


def _changed(path, edit):
    with open(path) as fh:
        m = json.load(fh)
    edit(m)
    fd, tmp = tempfile.mkstemp(suffix=".json")
    with os.fdopen(fd, "w") as fh:
        json.dump(m, fh)
    return tmp


def run():
    """Returns (passed, lines to print)."""
    with open(os.path.join(HERE, "selftest.json")) as fh:
        cases = json.load(fh)["cases"]
    lines, bad = [f"refq {__version__} self-test"], 0
    first = {}
    for c in cases:
        try:
            ok = _same(c["expect"], CALLS[c["call"]](*c["args"], **c["kwargs"]))
        except Exception as e:                      # a failure of any kind is a failed check
            ok = False
            c = dict(c, label=f"{c['label']} ({type(e).__name__}: {e})")
        first.setdefault(c["call"], c)
        bad += not ok
        lines.append(f"  {c['label']:<58} {'ok' if ok else 'FAILED'}")
    for label, call, path, edit, key in (
            ("a changed interval model is detected", "estimate", MODELS["antibody"], lambda m: m.update(q=m["q"] * 1.1), "model"),
            ("a changed model for predictions is detected", "estimate_predicted", PREDICTED_MODELS["antibody"],
             lambda m: m["half_width"].update(success=m["half_width"]["success"] * 1.1, incorrect=m["half_width"]["incorrect"] * 1.1), "model"),
            ("a changed table of score changes is detected", "change_probability", SHIFT_TABLES["antibody"], _mirror, "table"),
            ("a changed table for other complexes is detected", "change_probability", SHIFT_TABLES["general"], _mirror, "table")):
        c = first.get(call)
        if path == SHIFT_TABLES["general"]:
            c = next((x for x in cases if x["call"] == call and x["kwargs"].get("table") == "general"), None)
        tmp = _changed(path, edit)
        try:
            detected = c is not None and not _same(c["expect"], CALLS[call](*c["args"], **dict(c["kwargs"], **{key: tmp})))
        finally:
            os.remove(tmp)
        bad += not detected
        lines.append(f"  {label:<58} {'ok' if detected else 'FAILED'}")
    n = len(cases) + 4
    lines.append(f"All {n} checks passed." if not bad else f"{bad} of {n} checks FAILED. Install the package again from the archive.")
    return bad == 0, lines
