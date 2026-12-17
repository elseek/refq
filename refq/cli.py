"""Command-line entry."""
import argparse
import csv
import json
import os
import sys
import textwrap

from . import __version__
from .batch import COLUMNS, run as run_batch
from .benchmark import compare
from .core import TableError, class_of, load_table, query
from .percase import estimate, load_model
from .predicted import estimate_predicted
from .reference import ReferenceFileError, read_reference
from .threshold import crossing


def _source(s):
    parts = [s.get("dockq", "")]
    if s.get("structures_deposited_through"):
        parts.append(f"structures deposited up to {s['structures_deposited_through']}")
    return "; ".join(x for x in parts if x)


def render(r):
    s = r["source"]
    out = [f"DockQ {r['score']:.3f}   class with the reference at hand: {r['class']}"]
    out.append(f"Table: {r['table']} ({s.get('n_triples', 0):,} triples of independent determinations; {_source(s)})")
    out.append("")
    out.append("Class of the same structure when another experimental structure of the same")
    out.append("complex is used as the reference:")
    for c in r["classes"]:
        f = r["to"][c]
        mark = "   (unchanged)" if c == r["class"] else ""
        out.append(f"    {c:<11}{100 * f['fraction']:5.1f}%   95% CI {100 * f['ci'][0]:.1f}-{100 * f['ci'][1]:.1f}%{mark}")
    out.append("")
    out.append(f"The class changes in {100 * r['changes']:.1f}% of cases. This row rests on {r['n_cases']:,} cases "
               f"from {r['n_complexes']:,} complexes.")
    if r["n_complexes"] < 100:
        out.append("Few complexes contribute to this row, so the intervals are wide.")
    out.append("")
    out.append("Read against the table built from the matching class of interface (--table antibody")
    out.append("or --table general). Give --resolution, and --rfree for a crystal structure, to obtain")
    out.append("an interval on the score for your own reference.")
    return "\n".join(out)


def render_case(r):
    s = r["source"]
    out = [f"DockQ {r['score']:.3f}   reference: {r['method']}, {r['resolution']:.2f} Å"
           + (f", Rfree {r['rfree']:.3f}" if r["rfree_used"] else "")]
    out.append(f"Model: {r['model']} ({s.get('n_triples_fitted', 0):,} triples from {s.get('n_complexes_fitted', 0):,} "
               f"complexes; {_source(s)})")
    out.append("")
    out.append("If this reference is exchanged for another determination of the same complex:")
    out.append(f"  the score moves by      {r['interval'][0]:+.3f} to {r['interval'][1]:+.3f}"
               f"   ({100 * r['coverage']:.0f}% conformal interval)")
    out.append("  " + _inside(r["score"], r["half_width"], r["grades"]))
    out.append("")
    out.append("  Probability that a class boundary is crossed")
    for g in r["grades"]:
        mark = "  (calibration ceiling)" if str(g) in r["at_ceiling"] else ""
        out.append(f"    boundary {g:.2f}:  {100 * r['flip'][str(g)]:5.1f}%{mark}")
    out.append("")
    if r["at_ceiling"]:
        out.append("A probability marked as at the calibration ceiling is the highest rate the")
        out.append("calibration sample supports, so the true rate may be higher and does not")
        out.append("respond to the reference here. Read it as a lower bound.")
        out.append("")
    out.append("The interval carries a finite-sample coverage guarantee for cases exchangeable")
    out.append("with the calibration sample. Both the interval and the probabilities are fitted")
    out.append("on the class of interface named above. For another class of interface, or for")
    out.append("structures deposited well after the date above, recalibrate on a matching sample.")
    out.append("")
    out.append("This answer is fitted on experimental structures. For a predicted structure it is")
    out.append("wider than needed; add --predicted to use the calibration on predicted structures.")
    return "\n".join(out)


CLASS_NAMES = ["incorrect", "acceptable", "medium", "high"]


def _inside(score, half, grades):
    """Which class boundaries lie inside the interval around the score."""
    hit = [g for g in grades if score - half < g <= score + half]
    if not hit:
        return "No class boundary lies inside this interval."
    return "Class boundaries inside this interval: " + ", ".join(f"{g:.2f}" for g in hit) + "."


def _models(names):
    return ", ".join(names[:-1]) + " and " + names[-1] if len(names) > 1 else "".join(names)


def render_predicted(r):
    s, v = r["source"], r["validation"]
    out = [f"DockQ {r['score']:.3f}   predicted structure; class with the reference at hand: "
           f"{class_of(r['score'], r['grades'], CLASS_NAMES)}"]
    out.append(f"Calibration: {s.get('interfaces', '')}; predictions of {_models(s.get('models', []))}")
    out.append(f"({s.get('n_cases', 0):,} cases from {s.get('n_antibodies', 0):,} antibodies; {s.get('dockq', '')})")
    out.append("")
    out.append("If this reference is exchanged for another experimental structure of the same complex:")
    which = f"scoring {r['cut']:.2f} or above" if r["category"] == "success" else f"scoring below {r['cut']:.2f}"
    out.append(f"  the score moves by      {r['interval'][0]:+.3f} to {r['interval'][1]:+.3f}"
               f"   ({100 * r['coverage']:.0f}% conformal interval, predictions {which})")
    out.append("  " + _inside(r["score"], r["half_width"], r["grades"]))
    out.append("")
    for g in r["grades"]:
        if str(g) in r["flip"]:
            out.append(f"  Probability that the {g:.2f} boundary is crossed:  {100 * r['flip'][str(g)]:5.1f}%")
    absent = [g for g in r["grades"] if str(g) not in r["flip"]]
    if absent and r["flip"]:
        out.append("  No probability is given for " + " and ".join(f"{g:.2f}" for g in absent)
                   + ": there the estimate was no better than one rate for all predictions.")
    out.append("")
    t = v.get("fixed_split", {}).get("test_top_ranked", {}).get(r["category"], {})
    d = v.get("divisions", {}).get(r["category"], {}).get("coverage", {})
    if t and d:
        out.append(f"Coverage on antibodies held out from calibration: {100 * t['coverage']:.1f}% ({t['n']:,} predictions);")
        out.append(f"over {d['n']} divisions, median {100 * d['median']:.1f}% (range {100 * d['min']:.1f} to {100 * d['max']:.1f}%).")
        out.append("")
    if r["limits"]:
        out.append("Limits")
        for x in r["limits"]:
            out.append(textwrap.fill(x, width=96, initial_indent="  - ", subsequent_indent="    "))
    return "\n".join(out)


def render_threshold(r):
    out = [f"Threshold {r['threshold']:.2f}" + ("" if abs(r["threshold"] - r["read_at"]) < 1e-9 else f" (read at {r['read_at']:.2f})")]
    out.append("")
    out.append("When the reference is exchanged for another experimental structure of the same complex,")
    out.append("the verdict (at or above the threshold, or below it) changes in:")
    names = {"experimental": "experimental structures", "predicted": "predicted, successful targets", "predicted_all": "predicted, all targets"}
    for k in ("experimental", "predicted", "predicted_all"):
        x = r[k]
        out.append(f"    {names[k]:<31}{100 * x['fraction']:5.1f}%   95% CI {100 * x['ci'][0]:.1f}-{100 * x['ci'][1]:.1f}%"
                   f"   ({x['n']:,} cases, {x['n_complexes']:,} complexes)")
    out.append("")
    for k in ("experimental", "predicted", "predicted_all"):
        out.append(textwrap.fill(f"{names[k]}: {r[k]['cases']}.", width=96, subsequent_indent="    "))
    out.append("")
    out.append(f"Table: {r['table']} ({r['source'].get('dockq', '')}). The table describes how often a verdict depends on the")
    out.append("reference at each threshold. It does not propose a threshold.")
    return "\n".join(out)


RFREE_NOTE = ("The models were fitted with the Rfree recalculated from the deposited data in the wwPDB validation report. "
              "The value in a coordinate file is the one given by the depositors; the two usually differ by a few thousandths.")
NO_RFREE_NOTE = ("No Rfree was given for a crystal reference. The model was fitted on crystal structures that have one, so this "
                 "answer lies outside the range of the fit. Give --rfree, or --reference with the coordinate file.")


def render_reference(ref, used_rfree):
    """What was read from the coordinate file of the reference."""
    parts = [ref["method_stated"].lower()]
    if ref["resolution"] is not None:
        parts.append(f"resolution {ref['resolution']:.2f} Å")
    if ref["rfree"] is not None:
        parts.append(f"Rfree {ref['rfree']:.4f} as deposited")
    out = [f"Read from {ref['file']}" + (f" (entry {ref['entry']})" if ref["entry"] else "") + ": " + ", ".join(parts) + "."]
    if used_rfree:
        out.append(textwrap.fill(RFREE_NOTE, width=96))
    return "\n".join(out)


def _points(x):
    return f"{100 * x:+.1f}"


def _chance(p):
    if p is None:
        return "tie"
    return "<0.1%" if p < 0.001 else f"{100 * p:.1f}%"


def render_compare(r):
    n_targets = max(e["n"] for blk in r["by_threshold"].values() for e in blk["methods"].values())
    what = f"in {r['n_groups']:,} groups (column {r['group']})" if r["group"] else "each drawn on its own"
    out = [f"Comparison of {len(r['methods'])} methods; up to {n_targets:,} targets, {what}. Table of score changes: {r['table']}."]
    out.append(f"Sampling: bootstrap over {'groups' if r['group'] else 'targets'}, {r['n_bootstrap']:,} draws, 95% percentile intervals; "
               "a difference is paired.")
    out.append("Exchange: every reference exchanged for another experimental structure of the same complex (95% range).")
    out.append("The exchange is a part of the sampling uncertainty. It is not added to it.")
    width = max(12, min(22, max(len(m) for m in r["methods"])))
    for t, blk in r["by_threshold"].items():
        out.append("")
        out.append(f"Threshold {float(t):.2f}")
        out.append(f"  {'method':<{width}}     n    rate   sampling 95% CI   in doubt   expected changes   rate after exchange")
        for m, e in blk["methods"].items():
            ci = e["sampling"]["ci"]
            line = (f"  {m[:width]:<{width}} {e['n']:>5}  {100 * e['rate']:5.1f}%   {100 * ci[0]:5.1f} to {100 * ci[1]:5.1f}%"
                    f"   {'-' if e['verdicts_with_threshold_inside_interval'] is None else e['verdicts_with_threshold_inside_interval']:>6}")
            x = e["exchange"]
            if x is None:
                line += "     not given at this threshold"
            else:
                line += f"   {x['expected_changes']:>12.1f}        {100 * x['range'][0]:5.1f} to {100 * x['range'][1]:5.1f}%"
            out.append(line)
        if blk["pairs"]:
            out.append("")
            out.append(f"  {'difference (points)':<{2 * width + 3}}   value    sampling 95% CI    resolvable")
        for e in blk["pairs"]:
            ci = e["sampling"]["ci"]
            name = f"{e['a'][:width]} - {e['b'][:width]}"
            out.append(f"  {name:<{2 * width + 3}}  {_points(e['difference']):>6}{'*' if e['sampling']['separated'] else ' '}"
                       f"   {_points(ci[0]):>6} to {_points(ci[1]):>6}   "
                       + (f"{100 * e['smallest_resolvable_difference']:>8.1f}" if e["smallest_resolvable_difference"] is not None else f"{'-':>8}"))
        if blk["pairs"]:
            out.append("")
            if blk["pairs"][0]["exchange"] is None:
                out.append("  after exchange: not given at this threshold")
            else:
                out.append(f"  {'after exchange':<{2 * width + 3}}   scores change independently       scores change together")
                out.append(f"  {'':<{2 * width + 3}}   range             order not kept   range             order not kept")
        for e in blk["pairs"]:
            x = e["exchange"]
            if x is None:
                continue
            name = f"{e['a'][:width]} - {e['b'][:width]}"
            line = f"  {name:<{2 * width + 3}}"
            for w in ("independent", "together"):
                rng = f"{_points(x[w]['range'][0])} to {_points(x[w]['range'][1])}"
                line += f"   {rng:<17} {_chance(x[w]['order_not_kept']):<14}"
            out.append(line.rstrip())
    out.append("")
    for x in ("in doubt: verdicts whose 95% interval holds the threshold (-: no interval for single predictions of these interfaces). expected changes: verdicts expected to change when the "
              "reference is exchanged.",
              "*: the sampling interval excludes zero. resolvable: smallest difference detected with power 0.80 at a two-sided "
              "level of 0.05, in points (-: the two methods agree on every target).",
              "after exchange: where the difference would lie if the scores of the two methods changed independently, or together. "
              "order not kept: probability that the difference reaches zero or changes its sign."):
        out.append(textwrap.fill(x, width=110, subsequent_indent="  "))
    if r["limits"]:
        out.append("")
        out.append("Limits")
        for x in r["limits"]:
            out.append(textwrap.fill(x, width=110, initial_indent="  - ", subsequent_indent="    "))
    return "\n".join(out)


def run_compare(path, a):
    fh = sys.stdin if path == "-" else open(path, newline="")
    try:
        head = fh.readline()
        delim = "\t" if "\t" in head and "," not in head else ","
        names = next(csv.reader([head], delimiter=delim))
        rows = list(csv.DictReader(fh, fieldnames=names, delimiter=delim))
    finally:
        if fh is not sys.stdin:
            fh.close()
    for col in (a.target, a.by, a.score_column) + ((a.group,) if a.group else ()):
        if col not in names:
            print(f"refq: the table has no column named {col}", file=sys.stderr)
            return 2
    try:
        thresholds = [float(x) for x in a.thresholds.split(",")] if a.thresholds else None
        r = compare(rows, target=a.target, by=a.by, score=a.score_column, group=a.group, thresholds=thresholds,
                    table=a.table, n_boot=a.boot)
    except (ValueError, FileNotFoundError) as e:
        print(f"refq: {e}", file=sys.stderr)
        return 2
    if a.out not in (None, "-"):
        with open(a.out, "w") as fo:
            json.dump(r, fo, indent=1)
            fo.write("\n")
    print(json.dumps(r, indent=2) if a.json and a.out in (None, "-") else render_compare(r))
    return 0


def batch(path, out_path, predicted, model):
    fh = sys.stdin if path == "-" else open(path, newline="")
    base = None if path == "-" else os.path.dirname(os.path.abspath(path))
    try:
        rd = csv.DictReader(fh)
        if not rd.fieldnames or "dockq" not in rd.fieldnames:
            print("refq: the table needs a column named dockq", file=sys.stderr)
            return 2
        rows = run_batch(list(rd), predicted=predicted, model=model, base=base)
        own = list(rd.fieldnames)
        if "reference" in own:
            own += [c for c in ("method", "resolution", "rfree") if c not in own]
        fields = own + [c for c in COLUMNS if c not in own]
    finally:
        if fh is not sys.stdin:
            fh.close()
    dst = sys.stdout if out_path in (None, "-") else open(out_path, "w", newline="")
    try:
        wr = csv.DictWriter(dst, fieldnames=fields)
        wr.writeheader()
        wr.writerows(rows)
    finally:
        if dst is not sys.stdout:
            dst.close()
    failed = sum(1 for r in rows if r["note"].startswith("error:"))
    if failed:
        print(f"refq: {failed} of {len(rows)} rows could not be answered (see the note column)", file=sys.stderr)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="refq",
        description="How far a DockQ verdict moves when the reference structure is exchanged.")
    ap.add_argument("score", type=float, nargs="?",
                    help="DockQ of the assessed structure, 0 to 1")
    ap.add_argument("--table", default="antibody",
                    help="antibody, general, or a path to a table (default: antibody)")
    ap.add_argument("--json", action="store_true", help="print the raw record")
    ap.add_argument("--list-tables", action="store_true", help="describe the bundled tables")
    ap.add_argument("--resolution", type=float,
                    help="resolution of the reference structure, in angstrom. Given this, the "
                         "answer is estimated for that reference rather than read from the table")
    ap.add_argument("--rfree", type=float,
                    help="Rfree of the reference structure (crystal structures, antibody model). The model was fitted with "
                         "the value recalculated in the wwPDB validation report; the deposited value is close to it")
    ap.add_argument("--method", choices=("xray", "em"), default=None,
                    help="how the reference structure was determined (default: xray, or as stated in --reference)")
    ap.add_argument("--reference", metavar="FILE",
                    help="coordinate file of the reference structure in PDBx/mmCIF format, plain or .gz. The method, the "
                         "resolution and Rfree are read from it; a value given by hand takes precedence")
    ap.add_argument("--predicted", action="store_true",
                    help="the assessed structure is a prediction: use the calibration on predicted structures")
    ap.add_argument("--threshold", type=float,
                    help="report how often the verdict at this threshold changes with the reference (0.05 to 0.95)")
    ap.add_argument("--batch", metavar="CSV",
                    help="answer every row of a comma-separated table with a column dockq and, where known, "
                         "kind, method, resolution, rfree and reference (a coordinate file; use - for standard input)")
    ap.add_argument("--out", metavar="FILE", help="where --batch writes its table (default: standard output), or where "
                                                  "--compare writes its full record as JSON")
    ap.add_argument("--compare", metavar="CSV",
                    help="compare prediction methods on a benchmark: a comma- or tab-separated table with one row for each "
                         "prediction, holding its target, its method and its DockQ (use - for standard input)")
    ap.add_argument("--target", default="target", help="column of --compare that names the target (default: target)")
    ap.add_argument("--by", default="model", help="column of --compare that names the prediction method (default: model)")
    ap.add_argument("--score-column", default="dockq", help="column of --compare that holds the DockQ score (default: dockq)")
    ap.add_argument("--group", help="column of --compare that ties targets together, for example the PDB entry; the bootstrap "
                                    "then draws groups")
    ap.add_argument("--thresholds", help="thresholds for --compare, separated by commas (default: 0.23,0.49,0.80)")
    ap.add_argument("--boot", type=int, default=2000, help="number of bootstrap draws for --compare (default: 2000)")
    ap.add_argument("--selftest", action="store_true", help="check that the installed package reproduces its stored answers")
    ap.add_argument("--version", action="version", version=f"refq {__version__}")
    a = ap.parse_args(argv)
    name = a.table if a.table in ("antibody", "general") else "antibody"
    if a.selftest:
        from .selftest import run as run_selftest
        ok, lines = run_selftest()
        print("\n".join(lines))
        return 0 if ok else 1
    if a.compare:
        try:
            return run_compare(a.compare, a)
        except OSError as e:
            print(f"refq: {e}", file=sys.stderr)
            return 2
    if a.batch:
        try:
            return batch(a.batch, a.out, a.predicted, name)
        except OSError as e:
            print(f"refq: {e}", file=sys.stderr)
            return 2
    if a.threshold is not None:
        try:
            r = crossing(a.threshold, name)
        except (ValueError, FileNotFoundError) as e:
            print(f"refq: {e}", file=sys.stderr)
            return 2
        print(json.dumps(r, indent=2) if a.json else render_threshold(r))
        return 0
    if a.list_tables:
        for name in ("antibody", "general"):
            s = load_table(name).get("source", {})
            print(f"{name:<10} {s.get('interfaces', '')}: {s.get('n_triples', 0):,} triples; {_source(s)}")
        return 0
    if a.score is None:
        ap.error("a DockQ score is required (or use --list-tables, --threshold, --batch, --compare or --selftest)")
    ref, rfree_from_file = None, False
    if a.reference and not a.predicted:
        try:
            ref = read_reference(a.reference)
        except (ReferenceFileError, OSError) as e:
            print(f"refq: {e}", file=sys.stderr)
            return 2
        if a.method is None:
            if ref["method"] is None:
                print(f"refq: the file states a method that the models do not cover ({ref['method_stated']}). "
                      "For a crystal or cryo-EM structure give --method, --resolution and --rfree by hand.", file=sys.stderr)
                return 2
            a.method = ref["method"]
        if a.resolution is None:
            a.resolution = ref["resolution"]
        if a.resolution is None:
            print("refq: the file gives no resolution; give --resolution", file=sys.stderr)
            return 2
        if a.rfree is None and a.method == "xray" and ref["rfree"] is not None:
            a.rfree, rfree_from_file = ref["rfree"], True
    a.method = a.method or "xray"
    if a.predicted:
        try:
            r = estimate_predicted(a.score, model=name)
        except (ValueError, FileNotFoundError) as e:
            print(f"refq: {e}", file=sys.stderr)
            return 2
        print(json.dumps(r, indent=2) if a.json else render_predicted(r))
        if not a.json and (a.resolution is not None or a.rfree is not None or a.reference):
            print("\nThe answer for a predicted structure uses its score alone; the reference given was not used.")
        return 0
    if a.resolution is not None:
        try:
            r = estimate(a.score, a.method, a.resolution, a.rfree,
                         a.table if a.table in ("antibody", "general") else "antibody")
        except (ValueError, FileNotFoundError) as e:
            print(f"refq: {e}", file=sys.stderr)
            return 2
        if ref is not None:
            r["reference_file"] = ref
        if a.json:
            print(json.dumps(r, indent=2))
        else:
            print(render_case(r))
            if ref is not None:
                print("\n" + render_reference(ref, rfree_from_file and r["rfree_used"]))
            if a.rfree is not None and not r["rfree_used"] and not rfree_from_file:
                why = "no Rfree is defined for a cryo-EM model" if a.method == "em" else "this model was fitted without it"
                print(f"\nThe Rfree was not used: {why}.")
            if a.method == "xray" and a.rfree is None and load_model(r["model"]).get("rfree", True):
                print("\n" + textwrap.fill(NO_RFREE_NOTE, width=96))
        return 0
    try:
        r = query(a.score, a.table)
    except (TableError, ValueError) as e:
        print(f"refq: {e}", file=sys.stderr)
        return 2
    print(json.dumps(r, indent=2) if a.json else render(r))
    return 0
