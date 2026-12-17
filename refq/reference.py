"""Read the method, the resolution and Rfree of a reference structure from its coordinate file.

The file is a PDBx/mmCIF file as distributed by the Protein Data Bank, plain or compressed with gzip. Only the first data
block is read. The items are _exptl.method, _refine.ls_d_res_high (or _reflns.d_resolution_high) for a crystal structure,
_em_3d_reconstruction.resolution for a cryo-EM structure, and _refine.ls_R_factor_R_free.
"""
import gzip
import os

WANTED = ("_entry.id", "_exptl.method", "_refine.pdbx_refine_id", "_refine.ls_d_res_high", "_refine.ls_r_factor_r_free",
          "_reflns.d_resolution_high", "_em_3d_reconstruction.resolution")
METHODS = {"X-RAY DIFFRACTION": "xray", "ELECTRON MICROSCOPY": "em"}


class ReferenceFileError(ValueError):
    """The file cannot be read as the coordinate file of a reference structure."""


def _split(line):
    """Words of one line: (text, quoted). A quote closes only before white space or at the end of the line."""
    out, i, n = [], 0, len(line)
    while i < n:
        ch = line[i]
        if ch in " \t":
            i += 1
        elif ch == "#":
            break
        elif ch in "'\"":
            j = i + 1
            while True:
                j = line.find(ch, j)
                if j < 0:
                    raise ReferenceFileError("a quoted value is not closed")
                if j + 1 == n or line[j + 1] in " \t":
                    break
                j += 1
            out.append((line[i + 1:j], True))
            i = j + 1
        else:
            j = i
            while j < n and line[j] not in " \t":
                j += 1
            out.append((line[i:j], False))
            i = j
    return out


def _items(lines):
    """Values of the wanted items of the first data block, in the order of their rows, and whether atoms were listed."""
    found, state = {}, {"atoms": False}
    blocks, text, pending = 0, None, None
    in_loop, header, tags, wanted, values = False, False, [], False, []

    def close_loop():
        nonlocal in_loop, header, tags, wanted, values
        if wanted and tags:
            for k, v in enumerate(values):
                t = tags[k % len(tags)]
                if t in WANTED:
                    found.setdefault(t, []).append(v)
        in_loop, header, tags, wanted, values = False, False, [], False, []

    def give(v):
        nonlocal pending, header
        if pending is not None:
            if pending in WANTED:
                found.setdefault(pending, []).append(v)
            pending = None
        elif in_loop:
            header = False
            if wanted:
                values.append(v)

    for raw in lines:
        line = raw.rstrip("\r\n")
        if text is not None:
            if not line.startswith(";"):
                text.append(line)
                continue
            give("\n".join(text).strip() or None)
            text, line = None, line[1:]
        elif line.startswith(";"):
            text = [line[1:]]
            continue
        if in_loop and not header and not wanted and pending is None:
            head = line.lstrip()[:5].lower()
            if not (head.startswith("_") or head == "loop_" or head == "data_"):
                continue
        for tok, quoted in _split(line):
            low = tok.lower()
            if not quoted and low.startswith("data_"):
                close_loop()
                pending, blocks = None, blocks + 1
                if blocks > 1:
                    return found, state
            elif not quoted and low == "loop_":
                close_loop()
                pending, in_loop, header = None, True, True
            elif not quoted and tok.startswith("_"):
                if low.startswith("_atom_site."):
                    state["atoms"] = True
                if in_loop and header:
                    tags.append(low)
                    wanted = wanted or low in WANTED
                else:
                    close_loop()
                    pending = low
            else:
                give(None if not quoted and tok in ("?", ".") else tok)
    if text is not None:
        raise ReferenceFileError("the file ends inside a text field")
    close_loop()
    return found, state


def _number(v):
    if v is None:
        return None
    try:
        return float(v.split("(")[0])
    except ValueError:
        return None


def _first(values):
    for v in values:
        x = _number(v)
        if x is not None:
            return x
    return None


def read_reference(path):
    """Method ('xray', 'em' or None when the method is not one the models cover), resolution in angstrom and Rfree."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"no such file: {path}")
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            found, state = _items(fh)
    except (EOFError, gzip.BadGzipFile) as e:
        raise ReferenceFileError(f"the compressed file cannot be read: {e}")
    stated = [m.strip().upper() for m in found.get("_exptl.method", []) if m]
    if not stated:
        raise ReferenceFileError("the file does not state the experimental method (_exptl.method); "
                                 "a coordinate file in PDBx/mmCIF format is required")
    if not state["atoms"]:
        raise ReferenceFileError("the file holds no coordinates (_atom_site)")
    method = METHODS.get(stated[0]) if len(stated) == 1 else None
    res_rows = found.get("_refine.ls_d_res_high", [])
    free_rows = found.get("_refine.ls_r_factor_r_free", [])
    ids = [(x or "").strip().upper() for x in found.get("_refine.pdbx_refine_id", [])]
    row = None
    for k, v in enumerate(res_rows):
        if _number(v) is not None and (len(ids) != len(res_rows) or ids[k] == stated[0]):
            row = k
            break
    if row is None:
        row = next((k for k, v in enumerate(res_rows) if _number(v) is not None), None)
    refined = _number(res_rows[row]) if row is not None else None
    resolution, rfree = None, None
    if method == "xray":
        resolution = refined if refined is not None else _first(found.get("_reflns.d_resolution_high", []))
        if len(free_rows) == len(res_rows) and row is not None:
            rfree = _number(free_rows[row])
        else:
            rfree = _first(free_rows)
        if rfree is not None and not 0.0 < rfree < 1.0:
            rfree = None
    elif method == "em":
        resolution = _first(found.get("_em_3d_reconstruction.resolution", []))
        if resolution is None:
            resolution = refined
    if resolution is not None and resolution <= 0:
        resolution = None
    entry = next((e for e in found.get("_entry.id", []) if e), None)
    return {"file": os.path.basename(str(path)), "entry": entry, "method": method, "method_stated": "; ".join(stated),
            "resolution": resolution, "rfree": rfree}
