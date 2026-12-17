"""Tests of refq: the form of the tables and models, the answers, the boundaries and bad input."""
import csv
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import refq  # noqa: E402
from refq import (ReferenceFileError, TableError, change_probability, compare, crossing, estimate,  # noqa: E402
                  estimate_predicted, load_model, load_predicted, load_shifts, load_table, load_threshold, query, read_reference)
from refq.batch import COLUMNS, run as run_batch  # noqa: E402
from refq.cli import main  # noqa: E402
from refq.selftest import run as run_selftest  # noqa: E402

NAMES = ("antibody", "general")
CLASSES = ["incorrect", "acceptable", "medium", "high"]
EXAMPLE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples", "benchmark.csv")


@pytest.mark.parametrize("name", NAMES)
def test_table_is_well_formed(name):
    t = load_table(name)
    assert t["grades"] == [0.23, 0.49, 0.80]
    assert t["classes"] == CLASSES
    assert t["source"]["n_triples"] > 0
    assert len(t["source"]["structures_deposited_through"]) == 10
    for c in CLASSES:
        row = t["rows"][c]
        assert row["n"] >= 30 and row["n_complexes"] >= 1
        assert abs(sum(row["to"][k]["fraction"] for k in CLASSES) - 1.0) < 1e-3
        for k in CLASSES:
            f = row["to"][k]
            assert f["ci"][0] - 1e-9 <= f["fraction"] <= f["ci"][1] + 1e-9


@pytest.mark.parametrize("name", NAMES)
def test_the_number_of_triples_matches_the_rows(name):
    t = load_table(name)
    assert sum(t["rows"][c]["n"] for c in CLASSES) == 2 * t["source"]["n_triples"]


def test_a_score_on_a_boundary_takes_the_upper_class():
    assert [query(s)["class"] for s in (0.0, 0.2299, 0.23, 0.4899, 0.49, 0.7999, 0.80, 1.0)] == [
        "incorrect", "incorrect", "acceptable", "acceptable", "medium", "medium", "high", "high"]


@pytest.mark.parametrize("name", NAMES)
def test_query_reports_the_row_of_its_class(name):
    r = query(0.62, table=name)
    assert r["class"] == "medium" and r["table"] == name
    assert abs(r["changes"] - (1.0 - r["to"]["medium"]["fraction"])) < 1e-4


@pytest.mark.parametrize("name", NAMES)
def test_a_high_score_keeps_its_class_more_often_than_a_medium_score(name):
    assert query(0.95, table=name)["changes"] < query(0.62, table=name)["changes"]


def test_scores_outside_the_range_are_rejected():
    for s in (-0.1, 1.5):
        with pytest.raises(ValueError):
            query(s)


def test_unknown_table_is_rejected():
    with pytest.raises(TableError):
        query(0.5, table="no_such_table")


def test_cli_prints_the_table_it_used(capsys):
    assert main(["0.48", "--table", "general"]) == 0
    assert "Table: general" in capsys.readouterr().out


def test_cli_json_is_parsable(capsys):
    assert main(["0.48", "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert d["table"] == "antibody" and d["class"] == "acceptable"
    assert set(d["to"]) == set(CLASSES)


def test_cli_rejects_a_bad_score(capsys):
    assert main(["1.5"]) == 2
    assert "refq:" in capsys.readouterr().err


@pytest.mark.parametrize("name", NAMES)
def test_model_is_well_formed(name):
    m = load_model(name)
    assert m["grades"] == [0.23, 0.49, 0.80]
    assert m["q"] > 0
    assert len(m["interval"]["coef"]) == 10
    assert m["rfree"] is (name == "antibody")
    assert len(m["source"]["structures_deposited_through"]) == 10
    assert 0.9 < m["source"]["coverage_test"] < 1.0
    for t, f in m["flip"].items():
        assert len(f["coef"]) == 6
        xs, ys = f["isotonic"]["x"], f["isotonic"]["y"]
        assert xs == sorted(xs) and ys == sorted(ys)


def test_a_better_reference_gives_a_tighter_answer():
    good = estimate(0.78, "xray", 1.8, 0.20)
    poor = estimate(0.78, "xray", 3.5, 0.32)
    assert good["half_width"] < poor["half_width"]
    assert good["flip"]["0.8"] <= poor["flip"]["0.8"]


def test_probabilities_stay_in_range():
    for name in NAMES:
        for score in (0.1, 0.25, 0.5, 0.79, 0.99):
            r = estimate(score, "xray", 2.5, 0.25, model=name)
            assert r["half_width"] > 0
            for v in r["flip"].values():
                assert 0.0 <= v <= 1.0


def test_rfree_is_ignored_where_the_model_does_not_take_it():
    with_rfree = estimate(0.62, "xray", 2.4, 0.26, model="general")
    without = estimate(0.62, "xray", 2.4, None, model="general")
    assert with_rfree["rfree_used"] is False
    assert with_rfree["half_width"] == without["half_width"] and with_rfree["flip"] == without["flip"]
    em = estimate(0.62, "em", 3.4, 0.26)
    assert em["rfree_used"] is False
    assert em["half_width"] == estimate(0.62, "em", 3.4)["half_width"]
    assert estimate(0.62, "xray", 2.4, 0.26)["rfree_used"] is True


def test_estimate_rejects_bad_input():
    with pytest.raises(ValueError):
        estimate(1.5, "xray", 2.0, 0.25)
    with pytest.raises(ValueError):
        estimate(0.5, "xray", 0.0, 0.25)


def test_cli_per_case_is_used_when_a_resolution_is_given(capsys):
    assert main(["0.78", "--resolution", "2.0", "--rfree", "0.24"]) == 0
    out = capsys.readouterr().out
    assert "conformal interval" in out and "structures deposited up to" in out


def test_cli_says_when_the_rfree_was_not_used(capsys):
    assert main(["0.62", "--resolution", "2.4", "--rfree", "0.26", "--table", "general"]) == 0
    assert "The Rfree was not used" in capsys.readouterr().out


# ---------------------------------------------------------------- version 0.3.0

def test_the_answers_for_experimental_structures_are_those_of_version_0_2_0():
    r = estimate(0.78, "em", 3.8)
    assert r["half_width"] == 0.284
    assert r["flip"] == {"0.23": 0.0, "0.49": 0.0205, "0.8": 0.457}


def test_predicted_model_is_well_formed():
    m = load_predicted()
    assert m["kind"] == "predicted" and m["grades"] == [0.23, 0.49, 0.80] and m["cut"] == 0.23
    assert 0 < m["half_width"]["incorrect"] < m["half_width"]["success"] < 0.5
    assert "flip" not in m
    assert len(m["source"]["models"]) == 4 and m["source"]["n_antibodies"] > 0
    v = m["validation"]
    for c in ("success", "incorrect"):
        assert 0.8 < v["fixed_split"]["test_top_ranked"][c]["coverage"] <= 1.0
        d = v["divisions"][c]["coverage"]
        assert d["min"] <= d["median"] <= d["max"] and d["n"] == 20
    assert len(m["limits"]) >= 4


def test_the_interval_for_a_prediction_depends_on_its_category_alone():
    assert estimate_predicted(0.30)["half_width"] == estimate_predicted(0.95)["half_width"]
    assert estimate_predicted(0.05)["half_width"] == estimate_predicted(0.2299)["half_width"]
    assert estimate_predicted(0.2299)["category"] == "incorrect" and estimate_predicted(0.23)["category"] == "success"
    assert estimate_predicted(0.10)["half_width"] < estimate_predicted(0.50)["half_width"]


def test_the_interval_for_a_prediction_is_narrower_than_for_an_experimental_structure():
    assert estimate_predicted(0.78)["half_width"] < estimate(0.78, "xray", 1.5, 0.18)["half_width"]


def test_the_probability_for_a_prediction_needs_the_score_alone():
    r = estimate_predicted(0.78)
    assert set(r["flip"]) == {"0.23", "0.8"} and all(0.0 <= v <= 1.0 for v in r["flip"].values())
    assert r["flip"] == estimate_predicted(0.78, "em", 3.2, 0.24)["flip"] and r["reference"] is None
    assert estimate_predicted(0.78, shifts=None)["flip"] == {}
    assert r["flip"]["0.8"] == round(change_probability(0.78, 0.80), 4)


def test_the_probability_for_a_prediction_is_highest_near_the_boundary():
    p = {s: estimate_predicted(s)["flip"]["0.8"] for s in (0.30, 0.60, 0.79, 0.81, 0.99)}
    assert p[0.79] >= p[0.60] >= p[0.30] and p[0.81] >= p[0.99]
    assert p[0.79] > 0.2 and p[0.81] > 0.2 and p[0.30] == 0.0


def test_boundaries_inside_the_interval_are_reported():
    assert estimate_predicted(0.78)["boundaries_inside"] == [0.8]
    assert estimate_predicted(0.60)["boundaries_inside"] == []
    assert estimate_predicted(0.10)["boundaries_inside"] == []


def test_estimate_predicted_rejects_bad_input():
    for args in ((1.5,), (-0.1,)):
        with pytest.raises(ValueError):
            estimate_predicted(*args)
    with pytest.raises(FileNotFoundError):
        estimate_predicted(0.5, model="general")


def test_threshold_table_is_well_formed():
    t = load_threshold()
    g = t["thresholds"]
    assert g == sorted(g) and abs(g[0] - 0.05) < 1e-9 and abs(g[-1] - 0.95) < 1e-9 and len(g) == 91
    for k in ("experimental", "predicted", "predicted_all"):
        s = t[k]
        assert len(s["rate"]) == len(g) and s["n"] > 0 and s["n_complexes"] > 0
        for r, lo, hi in zip(s["rate"], s["ci_low"], s["ci_high"]):
            assert -1e-9 <= lo <= r + 1e-9 and r <= hi + 1e-9 and hi <= 1.0 + 1e-9


def test_crossing_reads_the_nearest_threshold():
    assert crossing(0.604)["read_at"] == 0.6 and crossing(0.8)["read_at"] == 0.8
    for bad in (0.01, 0.99):
        with pytest.raises(ValueError):
            crossing(bad)


def test_the_verdict_changes_more_often_at_the_high_boundary_than_at_the_acceptable_one():
    for k in ("experimental", "predicted"):
        assert crossing(0.80)[k]["fraction"] > 10 * crossing(0.23)[k]["fraction"]


def test_batch_answers_every_row_and_keeps_its_columns():
    rows = [dict(id="a", dockq="0.78", kind="predicted", method="xray", resolution="2.0", rfree="0.24"),
            dict(id="b", dockq="0.15", kind="predicted"),
            dict(id="c", dockq="0.62", kind="experimental", method="em", resolution="3.4"),
            dict(id="d", dockq="0.55"),
            dict(id="e", dockq="1.4", kind="predicted"),
            dict(id="f", dockq="0.81", kind="predicted", method="nmr", resolution="2.0")]
    out = run_batch(rows)
    assert [r["id"] for r in out] == list("abcdef") and all(set(COLUMNS) <= set(r) for r in out)
    a, b, c, d, e, f = out
    assert a["class"] == "medium" and a["class_high"] == "high" and float(a["half_width"]) == estimate_predicted(0.78)["half_width"]
    assert a["p_cross_0.80"] != "" and a["p_cross_0.23"] != "" and a["p_cross_0.49"] == ""
    assert b["class"] == "incorrect" and b["note"] == "" and b["p_cross_0.80"] == "0.0000"
    assert float(c["half_width"]) == estimate(0.62, "em", 3.4)["half_width"] and c["p_cross_0.49"] != ""
    assert d["class"] == "medium" and d["half_width"] == "" and "no resolution" in d["note"]
    assert e["note"].startswith("error:") and f["note"].startswith("error:")
    assert float(a["low"]) >= 0.0 and float(c["high"]) <= 1.0


def test_batch_takes_the_kind_from_the_call_when_the_row_has_none():
    row = dict(dockq="0.78", resolution="2.0")
    assert float(run_batch([row], predicted=True)[0]["half_width"]) == estimate_predicted(0.78)["half_width"]
    assert float(run_batch([row], predicted=False)[0]["half_width"]) == estimate(0.78, "xray", 2.0)["half_width"]


def test_cli_predicted(capsys):
    assert main(["0.78", "--predicted"]) == 0
    out = capsys.readouterr().out
    assert "predicted structure" in out and "Limits" in out and "Probability that the 0.80 boundary is crossed" in out
    assert "No probability is given for 0.49" in out
    assert main(["0.78", "--predicted", "--resolution", "2.0", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["kind"] == "predicted"
    assert main(["0.78", "--predicted", "--table", "general"]) == 2


def test_cli_points_to_predicted_from_the_experimental_answer(capsys):
    assert main(["0.78", "--resolution", "2.0"]) == 0
    assert "--predicted" in capsys.readouterr().out


def test_cli_threshold(capsys):
    assert main(["--threshold", "0.6"]) == 0
    assert "Threshold 0.60" in capsys.readouterr().out
    assert main(["--threshold", "0.99"]) == 2


def test_cli_batch_writes_a_table(tmp_path, capsys):
    src, dst = tmp_path / "in.csv", tmp_path / "out.csv"
    src.write_text("id,dockq,kind,resolution\nx,0.78,predicted,2.0\ny,0.40,experimental,\n")
    assert main(["--batch", str(src), "--out", str(dst)]) == 0
    lines = dst.read_text().strip().splitlines()
    assert lines[0].startswith("id,dockq,kind,resolution,class,half_width") and len(lines) == 3
    assert main(["--batch", str(tmp_path / "missing.csv")]) == 2
    bad = tmp_path / "bad.csv"
    bad.write_text("id,score\nx,0.5\n")
    assert main(["--batch", str(bad)]) == 2


def test_cli_version(capsys):
    with pytest.raises(SystemExit):
        main(["--version"])
    assert refq.__version__ in capsys.readouterr().out


def test_selftest_passes(capsys):
    ok, lines = run_selftest()
    assert ok and lines[-1].startswith("All ")
    assert main(["--selftest"]) == 0


def test_selftest_fails_on_a_damaged_model(tmp_path, monkeypatch):
    m = load_predicted()
    m["half_width"]["success"] *= 1.2
    p = tmp_path / "damaged.json"
    p.write_text(json.dumps(m))
    import refq.predicted as pred
    monkeypatch.setitem(pred.MODELS, "antibody", str(p))
    ok, lines = run_selftest()
    assert not ok and any("FAILED" in x for x in lines)


def test_the_readme_shows_the_current_answers(capsys):
    readme = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "README.md"), encoding="utf-8").read()
    example = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples", "benchmark.csv")
    for args in (["--selftest"], ["0.78", "--predicted"], ["--threshold", "0.60"], ["--compare", example, "--group", "entry"]):
        assert main(args) == 0
        assert capsys.readouterr().out.strip() in readme
    m = load_predicted()
    assert f"{m['half_width']['success']:.3f}" in readme and f"{m['half_width']['incorrect']:.3f}" in readme
    assert f"Version {refq.__version__}" in readme


# ---------------------------------------------------------------- version 0.4.0

CIF = """data_1ABC
#
_entry.id   1ABC
#
_exptl.entry_id          1ABC
_exptl.method            'X-RAY DIFFRACTION'
_exptl.crystals_number   1
#
_struct.title
;A complex
with a second line
;
#
_reflns.d_resolution_high   2.05
#
_refine.pdbx_refine_id          'X-RAY DIFFRACTION'
_refine.ls_d_res_high           2.10
_refine.ls_R_factor_R_free      0.2345
#
loop_
_atom_site.group_PDB
_atom_site.id
ATOM 1
ATOM 2
#
"""


def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_the_reference_file_of_a_crystal_structure_is_read(tmp_path):
    r = read_reference(_write(tmp_path, "x.cif", CIF))
    assert r["method"] == "xray" and r["resolution"] == 2.10 and r["rfree"] == 0.2345 and r["entry"] == "1ABC"
    import gzip
    gz = tmp_path / "x.cif.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(CIF)
    assert read_reference(str(gz)) == dict(r, file="x.cif.gz")


def test_the_reference_file_of_a_cryo_em_structure_is_read(tmp_path):
    text = CIF.replace("'X-RAY DIFFRACTION'", "'ELECTRON MICROSCOPY'").replace("_reflns.d_resolution_high   2.05", "_em_3d_reconstruction.resolution   3.4")
    r = read_reference(_write(tmp_path, "e.cif", text))
    assert r["method"] == "em" and r["resolution"] == 3.4 and r["rfree"] is None


def test_the_reference_file_is_read_from_loops_and_missing_values(tmp_path):
    text = CIF.replace("""_refine.pdbx_refine_id          'X-RAY DIFFRACTION'
_refine.ls_d_res_high           2.10
_refine.ls_R_factor_R_free      0.2345
""", """loop_
_refine.pdbx_refine_id
_refine.ls_d_res_high
_refine.ls_R_factor_R_free
'NEUTRON DIFFRACTION' 2.50 0.2900
'X-RAY DIFFRACTION'   1.90 ?
""")
    r = read_reference(_write(tmp_path, "l.cif", text))
    assert r["method"] == "xray" and r["resolution"] == 1.90 and r["rfree"] is None
    no_refine = CIF.replace("_refine.ls_d_res_high           2.10", "_refine.ls_d_res_high           ?")
    assert read_reference(_write(tmp_path, "n.cif", no_refine))["resolution"] == 2.05


def test_a_method_that_the_models_do_not_cover_is_not_guessed(tmp_path):
    nmr = CIF.replace("'X-RAY DIFFRACTION'", "'SOLUTION NMR'")
    assert read_reference(_write(tmp_path, "m.cif", nmr))["method"] is None
    two = CIF.replace("""_exptl.entry_id          1ABC
_exptl.method            'X-RAY DIFFRACTION'
_exptl.crystals_number   1
""", """loop_
_exptl.entry_id
_exptl.method
1ABC 'X-RAY DIFFRACTION'
1ABC 'SOLUTION SCATTERING'
""")
    r = read_reference(_write(tmp_path, "t.cif", two))
    assert r["method"] is None and "SOLUTION SCATTERING" in r["method_stated"]
    assert main(["0.7", "--reference", _write(tmp_path, "m2.cif", nmr)]) == 2


def test_files_that_are_not_coordinate_files_are_rejected(tmp_path):
    with pytest.raises(ReferenceFileError):
        read_reference(_write(tmp_path, "sf.cif", "data_r1abcsf\nloop_\n_refln.index_h\n1\n2\n"))
    with pytest.raises(ReferenceFileError):
        read_reference(_write(tmp_path, "noatoms.cif", CIF.split("loop_")[0]))
    with pytest.raises(ReferenceFileError):
        read_reference(_write(tmp_path, "cut.cif", CIF.split("with a second line")[0]))
    with pytest.raises(FileNotFoundError):
        read_reference(str(tmp_path / "missing.cif"))


def test_cli_reads_the_reference_file(tmp_path, capsys):
    path = _write(tmp_path, "x.cif", CIF)
    assert main(["0.78", "--reference", path, "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert d["method"] == "xray" and d["resolution"] == 2.10 and d["rfree"] == 0.2345
    assert d["half_width"] == estimate(0.78, "xray", 2.10, 0.2345)["half_width"]
    assert main(["0.78", "--reference", path, "--rfree", "0.30", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["rfree"] == 0.30
    assert main(["0.78", "--reference", path]) == 0
    out = capsys.readouterr().out
    assert "Read from x.cif (entry 1ABC)" in out and "as deposited" in out and "validation report" in out


def test_cli_does_not_use_the_reference_for_a_prediction(tmp_path, capsys):
    assert main(["0.78", "--predicted", "--reference", str(tmp_path / "nowhere.cif")]) == 0
    assert "the reference given was not used" in capsys.readouterr().out


def test_cli_says_when_a_crystal_reference_has_no_rfree(capsys):
    assert main(["0.78", "--resolution", "2.0"]) == 0
    assert "No Rfree was given for a crystal reference" in capsys.readouterr().out
    assert main(["0.78", "--resolution", "2.0", "--rfree", "0.24"]) == 0
    assert "No Rfree was given" not in capsys.readouterr().out
    assert main(["0.78", "--resolution", "3.5", "--method", "em"]) == 0
    assert "No Rfree was given" not in capsys.readouterr().out
    assert main(["0.62", "--resolution", "2.4", "--table", "general"]) == 0
    assert "No Rfree was given" not in capsys.readouterr().out


def test_batch_reads_the_reference_file_of_a_row(tmp_path):
    _write(tmp_path, "x.cif", CIF)
    rows = [dict(id="a", dockq="0.78", kind="experimental", reference="x.cif"),
            dict(id="b", dockq="0.78", kind="experimental", reference="x.cif", rfree="0.30"),
            dict(id="c", dockq="0.78", kind="experimental", reference="nowhere.cif"),
            dict(id="d", dockq="0.78", kind="experimental", resolution="2.0")]
    a, b, c, d = run_batch(rows, base=str(tmp_path))
    assert a["method"] == "xray" and a["resolution"] == "2.1" and a["rfree"] == "0.2345"
    assert float(a["half_width"]) == estimate(0.78, "xray", 2.10, 0.2345)["half_width"]
    assert float(b["half_width"]) == estimate(0.78, "xray", 2.10, 0.30)["half_width"]
    assert c["note"].startswith("error:") and "outside the range of the fit" in d["note"]
    e = run_batch([dict(id="e", dockq="0.78", kind="predicted", reference="nowhere.cif")], base=str(tmp_path))[0]
    assert e["note"] == "" and float(e["half_width"]) == estimate_predicted(0.78)["half_width"]


def test_the_table_of_score_changes_is_well_formed():
    t = load_shifts()
    assert t["kind"] == "shifts" and t["grades"] == [0.23, 0.49, 0.80] and t["classes"] == CLASSES
    for c in CLASSES:
        pool = t["pools"][c]
        assert pool["values"] == sorted(pool["values"]) and len(set(pool["values"])) == len(pool["values"])
        assert all(k > 0 for k in pool["counts"]) and sum(pool["counts"]) == pool["n"] >= t["min_n"]
        assert pool["n_antibodies"] > 0
    assert set(t["per_case"]) <= set(t["grades"]) and set(t["validated"]["rate"]) <= set(t["grades"])
    assert len(t["limits"]) >= 5 and len(t["source"]["models"]) == 4


TOY = {"kind": "shifts", "grades": [0.23, 0.49, 0.80], "classes": CLASSES, "min_n": 1, "per_case": [0.8],
       "validated": {"rate": [0.8], "difference": [0.8]},
       "pools": {"incorrect": {"values": [0.0], "counts": [4]}, "acceptable": {"values": [0.0], "counts": [4]},
                 "medium": {"values": [0.0], "counts": [4]}, "high": {"values": [-0.10, -0.02, 0.0, 0.03], "counts": [1, 1, 1, 1]}}}


def test_the_probability_of_a_change_is_the_fraction_of_changes_that_cross():
    toy = json.loads(json.dumps(TOY))
    assert change_probability(0.85, 0.80, toy) == 0.25 and change_probability(0.81, 0.80, toy) == 0.5
    assert change_probability(0.80, 0.80, toy) == 0.5 and change_probability(0.95, 0.80, toy) == 0.0
    assert change_probability(0.60, 0.80, toy) == 0.0 and change_probability(0.85, 0.23, toy) == 0.0
    toy["pools"]["medium"] = {"values": [-0.05, 0.02], "counts": [1, 3]}
    toy.pop("_ready", None)
    assert change_probability(0.79, 0.80, toy) == 0.75 and change_probability(0.50, 0.49, toy) == 0.25


def test_the_probability_of_a_change_behaves_on_the_packaged_table():
    assert change_probability(0.05, 0.80) == 0.0 and change_probability(0.99, 0.23) == 0.0
    assert change_probability(0.81, 0.80) > change_probability(0.90, 0.80) >= change_probability(0.99, 0.80)
    assert change_probability(0.79, 0.80) > change_probability(0.70, 0.80)
    for bad in ((1.2, 0.8), (0.5, 0.0), (0.5, 1.0)):
        with pytest.raises(ValueError):
            change_probability(*bad)
    with pytest.raises(FileNotFoundError):
        change_probability(0.5, 0.8, "nowhere")


def _toy_rows():
    return [dict(target="t1", model="A", dockq=0.85), dict(target="t2", model="A", dockq=0.85),
            dict(target="t1", model="B", dockq=0.60), dict(target="t2", model="B", dockq=0.60)]


def test_a_comparison_gives_the_exact_range_for_a_small_case():
    r = compare(_toy_rows(), table=json.loads(json.dumps(TOY)), n_boot=50)
    blk = r["by_threshold"]["0.8"]
    a, b = blk["methods"]["A"], blk["methods"]["B"]
    assert a["rate"] == 1.0 and b["rate"] == 0.0 and a["verdicts_with_threshold_inside_interval"] == 2
    assert abs(a["exchange"]["expected_changes"] - 0.5) < 1e-12 and abs(a["exchange"]["mean"] + 0.25) < 1e-12
    assert a["exchange"]["range"] == [0.0, 1.0] and b["exchange"]["range"] == [0.0, 0.0]
    pair = blk["pairs"][0]
    assert pair["a"] == "A" and pair["b"] == "B" and pair["difference"] == 1.0 and pair["n"] == 2
    for w in ("independent", "together"):
        assert abs(pair["exchange"][w]["order_not_kept"] - 0.0625) < 1e-12 and pair["exchange"][w]["range"] == [0.0, 1.0]
    assert r["by_threshold"]["0.23"]["methods"]["A"]["exchange"] is None and r["by_threshold"]["0.23"]["pairs"][0]["exchange"] is None


def test_two_predictions_with_the_same_verdict_change_together_or_apart():
    toy = json.loads(json.dumps(TOY))
    rows = [dict(target="t1", model="A", dockq=0.85), dict(target="t1", model="B", dockq=0.81)]
    pair = compare(rows, table=toy, n_boot=20)["by_threshold"]["0.8"]["pairs"][0]
    assert pair["difference"] == 0.0 and pair["exchange"]["independent"]["order_not_kept"] is None
    assert abs(pair["exchange"]["independent"]["sd"] - 0.4375 ** 0.5) < 1e-12        # -1 with 0.125, +1 with 0.375
    assert abs(pair["exchange"]["together"]["sd"] - 0.1875 ** 0.5) < 1e-12           # +1 with 0.25
    assert abs(pair["exchange"]["independent"]["mean"] - 0.25) < 1e-12 and abs(pair["exchange"]["together"]["mean"] - 0.25) < 1e-12


def test_a_comparison_is_reproducible_and_checks_its_input():
    rows = list(csv.DictReader(open(EXAMPLE)))
    one, two = compare(rows, group="entry", n_boot=200), compare(rows, group="entry", n_boot=200)
    assert one == two and one["n_groups"] == 12 and one["methods"] == ["A", "B", "C"]
    for blk in one["by_threshold"].values():
        for e in blk["methods"].values():
            lo, hi = e["sampling"]["ci"]
            assert lo <= e["rate"] <= hi and e["exchange"]["range"][0] <= e["exchange"]["range"][1]
        for e in blk["pairs"]:
            assert e["sampling"]["ci"][0] <= e["difference"] <= e["sampling"]["ci"][1]
            assert (e["smallest_resolvable_difference"] is None) == (e["discordant"] == 0)
    with pytest.raises(ValueError):
        compare(rows + [rows[0]])
    with pytest.raises(ValueError):
        compare([dict(target="t", model="A", dockq="1.5")])
    with pytest.raises(ValueError):
        compare([dict(target="t", entry="e1", model="A", dockq="0.5"), dict(target="t", entry="e2", model="B", dockq="0.5")], group="entry")


def test_cli_compare(tmp_path, capsys):
    assert main(["--compare", EXAMPLE, "--group", "entry"]) == 0
    out = capsys.readouterr().out
    assert "Threshold 0.80" in out and "A - B" in out and "Limits" in out
    dst = tmp_path / "record.json"
    assert main(["--compare", EXAMPLE, "--out", str(dst), "--thresholds", "0.8", "--boot", "100"]) == 0
    capsys.readouterr()
    assert list(json.loads(dst.read_text())["by_threshold"]) == ["0.8"]
    tsv = tmp_path / "b.tsv"
    tsv.write_text(open(EXAMPLE).read().replace(",", "\t"))
    assert main(["--compare", str(tsv), "--boot", "50"]) == 0
    capsys.readouterr()
    assert main(["--compare", EXAMPLE, "--by", "method"]) == 2
    assert main(["--compare", EXAMPLE, "--table", "nowhere"]) == 2
    capsys.readouterr()
    assert main(["--compare", EXAMPLE, "--group", "entry", "--table", "general", "--boot", "100"]) == 0
    out = capsys.readouterr().out
    assert "Table of score changes: general." in out and "no interval for single predictions" in out
    assert main(["--compare", str(tmp_path / "missing.csv")]) == 2


def test_selftest_counts_its_checks():
    ok, lines = run_selftest()
    assert ok and lines[-1] == "All 20 checks passed."


def test_the_table_for_other_protein_complexes():
    t = load_shifts("general")
    assert t["kind"] == "shifts" and t["grades"] == [0.23, 0.49, 0.80] and t["classes"] == CLASSES and t["per_case"] == [0.8]
    for c in CLASSES:
        pool = t["pools"][c]
        assert pool["values"] == sorted(pool["values"]) and sum(pool["counts"]) == pool["n"] >= t["min_n"]
    assert change_probability(0.81, 0.80, "general") > change_probability(0.99, 0.80, "general")
    assert change_probability(0.83, 0.80, "general") != change_probability(0.83, 0.80)
    rows = [dict(target=f"t{i}", model=m, dockq=x) for i, x in enumerate((0.9, 0.82, 0.6, 0.3, 0.1)) for m in ("A", "B")]
    r = compare(rows, table="general", n_boot=50)
    e = r["by_threshold"]["0.8"]["methods"]["A"]
    assert e["verdicts_with_threshold_inside_interval"] is None and e["exchange"]["expected_changes"] > 0
    assert compare(rows, n_boot=50)["by_threshold"]["0.8"]["methods"]["A"]["verdicts_with_threshold_inside_interval"] is not None
    assert any("no antibody" in x for x in r["limits"])
