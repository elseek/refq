"""Comparison of prediction methods on a benchmark: success rates, their differences, and what the reference contributes.

Two questions are kept apart. Sampling: how far would a success rate, or the difference between two methods, move if other
targets had been drawn? This is answered by a bootstrap over the targets (or over groups of targets), and a paired one for
a difference. Exchange of the reference: how far would they move if the same predictions had been scored against other
experimental structures of the same complexes? This is answered from the observed changes of score (refq.shifts), with the
targets taken as independent. The second is a part of the first and is not added to it.
"""
import math
import random

from .predicted import load_predicted
from .shifts import change_probability, load_shifts

ZA, ZB = 1.959964, 0.841621          # two-sided 0.05 and power 0.80
N_BOOT, SEED = 2000, 20261115


def _percentile(sorted_values, q):
    """Linear interpolation between order statistics, q in percent."""
    n = len(sorted_values)
    if n == 0:
        return None
    h = (n - 1) * q / 100.0
    lo = int(math.floor(h))
    hi = min(lo + 1, n - 1)
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * (h - lo)


def convolve(steps):
    """Distribution of a sum of independent integer steps. Each step is a dict {value: probability}. Returns {sum: probability}."""
    pmf = {0: 1.0}
    for step in steps:
        moving = {v: p for v, p in step.items() if p > 0.0}
        if len(moving) == 1 and 0 in moving:
            continue
        new = {}
        for s, ps in pmf.items():
            for v, p in moving.items():
                new[s + v] = new.get(s + v, 0.0) + ps * p
        pmf = new
    return pmf


def summarize(pmf, level=0.95):
    """Mean, standard deviation and the central range of an integer distribution."""
    ks = sorted(pmf)
    mean = sum(k * pmf[k] for k in ks)
    var = sum((k - mean) ** 2 * pmf[k] for k in ks)
    lo_p, hi_p = (1.0 - level) / 2.0, 1.0 - (1.0 - level) / 2.0
    acc, lo, hi = 0.0, None, None
    for k in ks:
        acc += pmf[k]
        if lo is None and acc >= lo_p - 1e-12:
            lo = k
        if hi is None and acc >= hi_p - 1e-12:
            hi = k
    return {"mean": mean, "sd": math.sqrt(max(var, 0.0)), "low": lo, "high": hi if hi is not None else ks[-1]}


def single_step(verdict, p):
    """Change of the count of successes of one prediction: it loses a success, or gains one, with probability p."""
    return {(-1 if verdict else 1): p, 0: 1.0 - p}


def pair_steps(va, pa, vb, pb):
    """Change of (successes of A minus successes of B) on one target, under two assumptions about the two predictions:
    their scores change independently, or they receive the same quantile of change (they move together)."""
    sa, sb = (-1 if va else 1), (-1 if vb else 1)

    def step(both):
        out = {}
        for value, p in ((0, 1.0 - pa - pb + both), (sa, pa - both), (-sb, pb - both), (sa - sb, both)):
            if p > 0.0:
                out[value] = out.get(value, 0.0) + p
        return out

    together = min(pa, pb) if va == vb else max(0.0, pa + pb - 1.0)
    return step(pa * pb), step(together)


def order_not_kept(pmf, d0):
    """Probability that the sign of a difference d0 is not kept after the change described by pmf."""
    if d0 == 0:
        return None
    if d0 > 0:
        return sum(p for k, p in pmf.items() if d0 + k <= 0)
    return sum(p for k, p in pmf.items() if d0 + k >= 0)


def _mdd(p_d, n, k):
    """Smallest difference of two paired proportions detected with power 0.80 at a two-sided level of 0.05 (Connor 1987),
    with a design effect k for targets that come in groups. None when the two methods agree on every target."""
    if n == 0 or p_d <= 0:
        return None
    c = (ZA + ZB) ** 2 * k / n
    return math.sqrt(c * p_d / (1.0 + c))


def compare(rows, target="target", by="model", score="dockq", group=None, thresholds=None, table="antibody",
            predicted="auto", n_boot=N_BOOT, seed=SEED):
    """rows: dicts with a target, a method and a DockQ score (one row for each prediction; column names are arguments).
    group names a column whose values tie targets together (for example the PDB entry): the bootstrap then draws groups.
    predicted names the calibration of the interval for a single prediction, from which the verdicts in doubt are counted;
    it exists for antibody-antigen complexes only, and the count is None for the table of other protein complexes."""
    shifts = load_shifts(table)
    if predicted == "auto":
        predicted = None if table == "general" else "antibody"
    pred = load_predicted(predicted) if predicted is not None else None
    grades = thresholds if thresholds else shifts["grades"]
    grades = [float(t) for t in grades]
    data, groups = {}, {}
    for r in rows:
        m, tg = str(r[by]).strip(), str(r[target]).strip()
        if m == "" or tg == "":
            raise ValueError("a row lacks its target or its method")
        try:
            s = float(r[score])
        except (TypeError, ValueError):
            raise ValueError(f"the score of {tg} by {m} is not a number")
        if not 0.0 <= s <= 1.0:
            raise ValueError("DockQ must lie between 0 and 1")
        if tg in data.setdefault(m, {}):
            raise ValueError(f"{tg} appears more than once for {m}")
        data[m][tg] = s
        g = str(r[group]).strip() if group else tg
        if groups.setdefault(tg, g) != g:
            raise ValueError(f"{tg} is placed in two groups")
    models = sorted(data)
    if not models:
        raise ValueError("the table holds no predictions")
    gnames = sorted(set(groups.values()))
    gindex = {g: i for i, g in enumerate(gnames)}
    rng = random.Random(seed)
    picks = [[int(rng.random() * len(gnames)) for _ in gnames] for _ in range(n_boot)]

    def boot(num, den):
        """Bootstrap replicates of sum(num) / sum(den) over the drawn groups."""
        out = []
        for pk in picks:
            a = b = 0.0
            for i in pk:
                a += num[i]
                b += den[i]
            if b > 0:
                out.append(a / b)
        out.sort()
        return out

    half = pred["half_width"] if pred is not None else None
    validated = shifts.get("validated", {})

    def given(kind, t):
        return any(abs(t - float(x)) < 1e-9 for x in validated.get(kind, []))

    res = {"table": table if isinstance(table, str) else "given", "thresholds": grades, "methods": models,
           "n_bootstrap": n_boot, "seed": seed, "group": group, "n_groups": len(gnames), "by_threshold": {},
           "limits": shifts.get("limits", []), "source": shifts.get("source", {})}
    for t in grades:
        block = {"methods": {}, "pairs": []}
        prob = {m: {tg: change_probability(s, t, shifts) for tg, s in data[m].items()} for m in models}
        for m in models:
            num, den = [0.0] * len(gnames), [0.0] * len(gnames)
            inside, steps, succ = (0 if pred is not None else None), [], 0
            for tg, s in data[m].items():
                v = s >= t
                succ += v
                num[gindex[groups[tg]]] += v
                den[gindex[groups[tg]]] += 1
                if pred is not None:
                    h = half["success" if s >= pred["cut"] else "incorrect"]
                    inside += s - h < t <= s + h
                steps.append(single_step(v, prob[m][tg]))
            n = len(data[m])
            reps = boot(num, den)
            ex = summarize(convolve(steps))
            mean_r = sum(reps) / len(reps) if reps else None
            sd_s = math.sqrt(sum((x - mean_r) ** 2 for x in reps) / len(reps)) if reps else None
            block["methods"][m] = {
                "n": n, "successes": int(succ), "rate": succ / n,
                "sampling": {"ci": [_percentile(reps, 2.5), _percentile(reps, 97.5)], "sd": sd_s},
                "verdicts_with_threshold_inside_interval": int(inside) if inside is not None else None,
                "exchange": {"expected_changes": sum(prob[m].values()), "mean": ex["mean"] / n, "sd": ex["sd"] / n,
                             "range": [(succ + ex["low"]) / n, (succ + ex["high"]) / n]} if given("rate", t) else None}
        for i, a in enumerate(models):
            for b in models[i + 1:]:
                common = sorted(set(data[a]) & set(data[b]))
                n = len(common)
                if n == 0:
                    continue
                num, den = [0.0] * len(gnames), [0.0] * len(gnames)
                ind, tog, d0, disc = [], [], 0, 0
                for tg in common:
                    va, vb = data[a][tg] >= t, data[b][tg] >= t
                    d = int(va) - int(vb)
                    d0 += d
                    disc += d != 0
                    num[gindex[groups[tg]]] += d
                    den[gindex[groups[tg]]] += 1
                    s1, s2 = pair_steps(va, prob[a][tg], vb, prob[b][tg])
                    ind.append(s1)
                    tog.append(s2)
                reps = boot(num, den)
                delta, p_d = d0 / n, disc / n
                mean_r = sum(reps) / len(reps) if reps else None
                var_b = sum((x - mean_r) ** 2 for x in reps) / len(reps) if reps else None
                var_n = (p_d - delta ** 2) / n
                k = var_b / var_n if group and var_n > 0 and var_b is not None else 1.0
                lo, hi = _percentile(reps, 2.5), _percentile(reps, 97.5)
                exch = {}
                for name, steps in (("independent", ind), ("together", tog)):
                    pmf = convolve(steps)
                    sm = summarize(pmf)
                    exch[name] = {"mean": sm["mean"] / n, "sd": sm["sd"] / n, "range": [(d0 + sm["low"]) / n, (d0 + sm["high"]) / n],
                                  "order_not_kept": order_not_kept(pmf, d0)}
                block["pairs"].append({
                    "a": a, "b": b, "n": n, "difference": delta,
                    "sampling": {"ci": [lo, hi], "sd": math.sqrt(var_b) if var_b is not None else None,
                                 "separated": bool(lo is not None and (lo > 0 or hi < 0))},
                    "discordant": p_d, "design_effect": k, "smallest_resolvable_difference": _mdd(p_d, n, k),
                    "exchange": exch if given("difference", t) else None})
        res["by_threshold"][f"{t:g}"] = block
    return res
