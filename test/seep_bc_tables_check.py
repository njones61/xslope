"""The seep bc sheet's boundary tables (Norm, template v29).

From template v29 each seep bc sheet is ten boundary tables, B/C across to AC/AD,
each with its own type cell (head, reservoir, flux or exit face) and value cell, its
points from row 5 to the first blank row. Every table is one boundary, so a set may
have several exit faces, and an exit face may be a single point. Before v29 the exit
face had a table of its own in B/C and up to five head or flux tables followed it.

The model is the book's earth dam (docs/inputs/seep/xslope_earth_dam1.xlsx, feet).

  A. THE LOADER (v29). The dam saved to v29, its tables then typed by hand: a head of
     18 ft, an exit face down the slope, a one-point exit face, a flux, and a stray
     point after a blank row in the exit face's table. It reads as one head, two exit
     faces and one flux; the stray point is not read (a blank row ends a table).
  B. THE WRITER (v29). Two heads, a flux and three exit faces save to six tables in
     that order from B/C, typed head, head, flux, exit face, exit face, exit face, and
     reopen as they went in. Eleven boundaries on one sheet are refused by name.
  C. OLDER FILES. The dam as shipped (an older template) reads its exit face from
     B/C and its heads from E/F on, as always. Saved to the v28 template, one exit
     face goes to B/C and reopens; two are refused, and so are six heads.
  D. A ONE-POINT EXIT FACE LETS WATER OUT. A drain on the base at (80, 0) given as a
     one-point exit face gives the same flow and heads, to 1e-6, as the same drain
     given as a one-point head of 0 (its elevation: zero pressure), on tri3 and tri6
     meshes. Before, the lone exit node took no part in the seepage-face test, went
     dry on the first update and stayed dry, and the flow was 21% lower on tri3 and
     18% on tri6.
  E. A ONE-POINT FLUX. A flux of one point is refused by preflight's
     seep.bc_polyline_too_short, naming it.
"""
import contextlib
import io
import os
import shutil
import sys
import tempfile
import warnings

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

DAM = os.path.join(_REPO, "docs", "inputs", "seep", "xslope_earth_dam1.xlsx")
TEMPLATE = os.path.join(_REPO, "docs", "inputs", "input_template.xlsx")
TEMPLATE_V28 = os.path.join(_REPO, "docs", "inputs", "input_template_v28.xlsx")
SIZE = 2.0
TABLE_COLS = ["B", "E", "H", "K", "N", "Q", "T", "W", "Z", "AC"]


def _face_y(x):
    """The dam's downstream face, (59, 22) to (105, 2)."""
    return 22.0 - (x - 59.0) * 20.0 / 46.0


SLOPE = [(59.0, 22.0), (105.0, 2.0)]
POINT = [(90.0, _face_y(90.0))]
HEAD = [(0.0, 0.0), (42.0, 18.0)]
FLUX = [(42.0, 18.0), (51.0, 22.0)]


def _quiet(fn, *a, **k):
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()):
        warnings.simplefilter("ignore")
        return fn(*a, **k)


def _load(path):
    from xslope.fileio import load_slope_data
    return _quiet(load_slope_data, path)


def _save(sd, path, template=TEMPLATE):
    from xslope.fileio import save_slope_data_to_xlsx
    _quiet(save_slope_data_to_xlsx, sd, path, template=template)


def _col(letter, k=0):
    """The column ``k`` places right of ``letter``."""
    from openpyxl.utils import column_index_from_string, get_column_letter
    return get_column_letter(column_index_from_string(letter) + k)


def _same(a, b, tol=1e-9):
    if len(a) != len(b):
        return False
    return all(len(p) == len(q) and np.allclose(np.asarray(p, float),
                                                np.asarray(q, float), atol=tol)
               for p, q in zip(a, b))


@contextlib.contextmanager
def _tmpdir():
    d = tempfile.mkdtemp(prefix="seep_bc_tables_")
    try:
        yield d
    finally:
        shutil.rmtree(d, ignore_errors=True)


def check_loader():
    """A. Typed tables read as typed; a blank row ends a table."""
    import openpyxl
    from xslope.seep import exit_faces
    fails = []
    with _tmpdir() as d:
        path = os.path.join(d, "dam_v29.xlsx")
        _save(_load(DAM), path)
        wb = openpyxl.load_workbook(path)
        ws = wb["seep bc"]
        for c in TABLE_COLS:                       # every table emptied
            ws[f"{c}3"] = "head"
            ws[f"{_col(c, 1)}3"] = None
            for r in range(5, 30):
                ws[f"{c}{r}"] = None
                ws[f"{_col(c, 1)}{r}"] = None
        tables = [("head", 18.0, HEAD), ("exit face", None, SLOPE),
                  ("exit face", None, POINT), ("flux", 0.01, FLUX)]
        for c, (kind, value, pts) in zip(TABLE_COLS, tables):
            ws[f"{c}3"] = kind
            ws[f"{_col(c, 1)}3"] = value
            for i, (x, y) in enumerate(pts):
                ws[f"{c}{5 + i}"], ws[f"{_col(c, 1)}{5 + i}"] = x, y
        ws["E8"], ws["F8"] = 0.0, 0.0              # after a blank row in E/F: not read
        wb.save(path)
        wb.close()
        sd = _load(path)
    bc = sd["seepage_bc"]
    got = exit_faces(bc)
    if not _same(got, [SLOPE, POINT]):
        fails.append(f"A: the exit faces read as {got}; expected {[SLOPE, POINT]}")
    heads = bc["specified_heads"]
    if len(heads) != 1 or heads[0]["head"] != 18.0 or not _same([heads[0]["coords"]], [HEAD]):
        fails.append(f"A: the heads read as {heads}; expected one of 18 ft along {HEAD}")
    fl = bc["specified_fluxes"]
    if len(fl) != 1 or fl[0]["flux"] != 0.01 or not _same([fl[0]["coords"]], [FLUX]):
        fails.append(f"A: the fluxes read as {fl}; expected one of 0.01 along {FLUX}")
    return fails


def check_writer():
    """B. Each boundary its own table, in order; eleven refused."""
    import openpyxl
    from xslope.seep import exit_faces
    fails = []
    sd = _load(DAM)
    bc = sd["seepage_bc"]
    bc["specified_heads"] = [{"head": 18.0, "coords": HEAD, "kind": "head"},
                             {"head": 2.0, "coords": [(105.0, 2.0), (110.0, 0.0)],
                              "kind": "head"}]
    bc["specified_fluxes"] = [{"flux": 0.01, "coords": FLUX}]
    bc["exit_face"] = [SLOPE, POINT, [(80.0, 0.0)]]
    with _tmpdir() as d:
        path = os.path.join(d, "out.xlsx")
        _save(sd, path)
        ws = openpyxl.load_workbook(path)["seep bc"]
        types = [ws[f"{c}3"].value for c in TABLE_COLS[:6]]
        want = ["head", "head", "flux", "exit face", "exit face", "exit face"]
        if types != want or ws["C3"].value != 18 or ws["L3"].value is not None \
                or ws["B5"].value != 0 or ws["K5"].value != 59:
            fails.append(f"B: the tables are typed {types} (C3 {ws['C3'].value}, "
                         f"L3 {ws['L3'].value}, K5 {ws['K5'].value}); expected {want}, "
                         f"the 18 ft head in B/C and the slope's exit face, with no "
                         f"value, in K/L")
        back = _load(path)["seepage_bc"]
    if not _same(exit_faces(back), [SLOPE, POINT, [(80.0, 0.0)]]):
        fails.append(f"B: saved and opened again, the exit faces are "
                     f"{exit_faces(back)}")
    if [h["head"] for h in back["specified_heads"]] != [18.0, 2.0] or \
            [f["flux"] for f in back["specified_fluxes"]] != [0.01]:
        fails.append(f"B: saved and opened again, heads "
                     f"{[h['head'] for h in back['specified_heads']]} and fluxes "
                     f"{[f['flux'] for f in back['specified_fluxes']]}")
    bc["specified_heads"] = [{"head": float(i), "coords": HEAD, "kind": "head"}
                             for i in range(8)]                # 8 + 1 flux + 3 exits
    with _tmpdir() as d:
        try:
            _save(sd, os.path.join(d, "eleven.xlsx"))
            fails.append("B: eleven boundaries on one sheet were saved; expected a "
                         "refusal")
        except ValueError as exc:
            if "holds 10 boundaries" not in str(exc) or "'seep bc'" not in str(exc):
                fails.append(f"B: eleven boundaries refused as {exc}")
    return fails


def check_older_files():
    """C. The old layout reads as always; the v28 template's limits hold."""
    from xslope.seep import exit_faces
    fails = []
    sd = _load(DAM)
    bc = sd["seepage_bc"]
    if not _same(exit_faces(bc), [SLOPE]) or \
            [h["head"] for h in bc["specified_heads"]] != [18.0, 2.0]:
        fails.append(f"C: the shipped dam read its exit face as "
                     f"{exit_faces(bc)} and heads "
                     f"{[h['head'] for h in bc['specified_heads']]}")
    with _tmpdir() as d:
        path = os.path.join(d, "v28.xlsx")
        _save(sd, path, template=TEMPLATE_V28)
        back = _load(path)["seepage_bc"]
        if not _same(exit_faces(back), [SLOPE]):
            fails.append(f"C: saved to v28, the exit face reopened as "
                         f"{exit_faces(back)}")
        bc["exit_face"] = [SLOPE, POINT]
        try:
            _save(sd, os.path.join(d, "two_exits.xlsx"), template=TEMPLATE_V28)
            fails.append("C: two exit faces were saved to the v28 template")
        except ValueError as exc:
            if "one exit face table" not in str(exc):
                fails.append(f"C: two exit faces on v28 refused as {exc}")
        bc["exit_face"] = SLOPE
        bc["specified_heads"] = [{"head": float(i), "coords": HEAD, "kind": "head"}
                                 for i in range(6)]
        try:
            _save(sd, os.path.join(d, "six.xlsx"), template=TEMPLATE_V28)
            fails.append("C: six heads were saved to the v28 template")
        except ValueError as exc:
            if "holds 5 head or flux" not in str(exc):
                fails.append(f"C: six heads on v28 refused as {exc}")
    return fails


def check_one_point_exit():
    """D. A one-point exit face on the base drains as zero pressure held there."""
    from xslope.mesh import build_mesh_from_polygons, get_material_polygons
    from xslope.seep import build_seep_data, run_seepage_analysis
    fails = []
    drain = (80.0, 0.0)
    as_exit = _load(DAM)
    face = [tuple(c) for c in as_exit["seepage_bc"]["exit_face"]]
    as_exit["seepage_bc"]["exit_face"] = [face, [drain]]
    as_head = _load(DAM)
    as_head["seepage_bc"]["specified_heads"].append(
        {"head": 0.0, "coords": [drain], "kind": "head"})
    for et in ("tri3", "tri6"):
        sols = []
        for sd in (as_exit, as_head):
            mesh = _quiet(build_mesh_from_polygons, get_material_polygons(sd), SIZE, et)
            seep = _quiet(build_seep_data, mesh, sd, check_inputs=False)
            sols.append((mesh, _quiet(run_seepage_analysis, seep, tol=1e-8,
                                      max_iter=1000)))
        (m1, s1), (m2, s2) = sols
        if len(m1["nodes"]) != len(m2["nodes"]) or \
                not np.allclose(m1["nodes"], m2["nodes"], rtol=0, atol=1e-9):
            fails.append(f"D: {et}: the one-point exit face and the one-point head "
                         f"meshed differently")
            continue
        dh = float(np.max(np.abs(np.asarray(s1["head"]) - np.asarray(s2["head"]))))
        dq = abs(s1["flowrate"] - s2["flowrate"]) / abs(s2["flowrate"])
        if dh > 1e-6 or dq > 1e-6:
            fails.append(f"D: {et}: the drain as a one-point exit face differs from "
                         f"zero pressure held there: heads by {dh:.3g} ft, flow by "
                         f"{100 * dq:.3g}% ({s1['flowrate']:.5g} against "
                         f"{s2['flowrate']:.5g})")
    return fails


def check_one_point_flux():
    """E. A flux of one point is refused, by name."""
    from xslope.preflight import preflight
    sd = _load(DAM)
    sd["seepage_bc"]["specified_fluxes"] = [
        {"flux": 0.01, "coords": [(51.0, 22.0), (55.0, 22.0)]},
        {"flux": 0.01, "coords": [(57.0, 22.0)]}]
    hits = [f.message for f in _quiet(preflight, sd, "seep", {}).errors
            if f.rule_id == "seep.bc_polyline_too_short"]
    if not any("Specified flux #2" in m for m in hits):
        return [f"E: a flux given as the one point (57, 22) was not refused by "
                f"seep.bc_polyline_too_short: {hits}"]
    return []


CHECKS = [
    ("A. the loader reads typed tables", check_loader),
    ("B. the writer gives each boundary a table", check_writer),
    ("C. older files and templates", check_older_files),
    ("D. a one-point exit face lets water out", check_one_point_exit),
    ("E. a one-point flux is refused", check_one_point_flux),
]


def run():
    """Every check; a list of failure strings (empty = pass)."""
    failures = []
    for name, fn in CHECKS:
        try:
            fs = fn()
        except Exception as exc:                      # a crash is a failure
            fs = [f"{name}: {type(exc).__name__}: {exc}"]
        failures.extend(fs)
        print(f"  {'ok  ' if not fs else 'FAIL'} {name}")
    return failures


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    fails = run()
    for f in fails:
        print("   -", f)
    sys.exit(1 if fails else 0)
