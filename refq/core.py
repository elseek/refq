"""Reads a class table and answers a query. The tables are written by src/refq_tool_build.py of the analysis repository."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = {"antibody": os.path.join(HERE, "tables", "antibody.json"),
          "general": os.path.join(HERE, "tables", "general.json")}


class TableError(Exception):
    pass


def table_path(name):
    """A bundled name or a path to a file."""
    if name in TABLES:
        return TABLES[name]
    if os.path.exists(name):
        return name
    raise TableError(f"unknown table: {name} (known: {', '.join(sorted(TABLES))})")


def load_table(name="antibody"):
    with open(table_path(name)) as fh:
        t = json.load(fh)
    for k in ("grades", "classes", "rows"):
        if k not in t:
            raise TableError(f"table is missing {k!r}")
    return t


def class_of(score, grades, classes):
    """A score on a boundary takes the upper class (0.80 is high)."""
    return classes[sum(score >= g for g in grades)]


def query(score, table="antibody"):
    """Answer for one score: the classes that structures of its class receive when another experimental structure
    of the same complex is used as the reference."""
    if not 0.0 <= score <= 1.0:
        raise ValueError("DockQ must lie between 0 and 1")
    t = load_table(table)
    c = class_of(score, t["grades"], t["classes"])
    row = t["rows"][c]
    return {"score": score, "table": table, "class": c,
            "n_cases": row["n"], "n_complexes": row["n_complexes"],
            "to": row["to"], "changes": round(1.0 - row["to"][c]["fraction"], 4),
            "grades": t["grades"], "classes": t["classes"],
            "source": t.get("source", {})}
