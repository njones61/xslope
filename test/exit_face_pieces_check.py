"""Boundary tables in pieces (Norm, 896c and 897b).

A table on the seep bc sheet may hold several pieces: one blank row separates two
pieces, and two blank rows in a row end the table. An exit-face piece may be a single
point, a seepage face one node long; a head piece may be too. A flux piece of one
point carries no flow and stays a preflight error.

The model is the book's earth dam (docs/inputs/seep/xslope_earth_dam1.xlsx, feet).

  A. THE LOADER. The dam's exit face typed as three pieces (a stretch, one point, a
     stretch) and its upstream head as two, with a stray point after two blank rows,
     reads as three exit pieces and two head boundaries of 18 ft; the stray point is
     not read.
  B. THE WRITER. Saved and opened again, the pieces come back as they went in.
  C. A ONE-POINT EXIT PIECE LETS WATER OUT. A drain on the base at (80, 0) given as
     a one-point exit piece gives the same flow and heads, to 1e-6, as the same
     drain given as a one-point head of 0 (its elevation: zero pressure), on tri3
     and tri6 meshes. Before, the lone exit node took no part in the seepage-face
     test, went dry on the first update and stayed dry, and the flow was 21% lower
     on tri3 and 18% on tri6.
  D. A ONE-POINT FLUX PIECE. A flux table whose second piece is one point is
     refused by preflight's seep.bc_polyline_too_short, naming the piece.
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
SIZE = 2.0


def _face_y(x):
    """The dam's downstream face, (59, 22) to (105, 2)."""
    return 22.0 - (x - 59.0) * 20.0 / 46.0


EXIT = [[(59.0, 22.0), (75.0, _face_y(75.0))],
        [(90.0, _face_y(90.0))],
        [(95.0, _face_y(95.0)), (105.0, 2.0)]]
HEADS = [[(0.0, 0.0), (14.0, 6.0)], [(28.0, 12.0), (42.0, 18.0)]]


def _quiet(fn, *a, **k):
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()):
        warnings.simplefilter("ignore")
        return fn(*a, **k)


def _load(path):
    from xslope.fileio import load_slope_data
    return _quiet(load_slope_data, path)


def _cells(pieces, x_col, y_col, first_row=5, stray=None):
    """{cell: value} writing ``pieces`` down a table, one blank row between two,
    and ``stray`` two blank rows after the last."""
    out, row = {}, first_row
    for k, piece in enumerate(pieces):
        if k:
            out[f"{x_col}{row}"], out[f"{y_col}{row}"] = None, None
            row += 1
        for x, y in piece:
            out[f"{x_col}{row}"], out[f"{y_col}{row}"] = x, y
            row += 1
    for _ in range(2):
        out[f"{x_col}{row}"], out[f"{y_col}{row}"] = None, None
        row += 1
    if stray is not None:
        out[f"{x_col}{row}"], out[f"{y_col}{row}"] = stray
    return out


@contextlib.contextmanager
def _edited(src, cells):
    """A temporary copy of ``src`` with ``cells`` written into its seep bc sheet
    through openpyxl, so the LOADER is what is tested, not the writer."""
    import openpyxl
    tmpdir = tempfile.mkdtemp(prefix="exit_pieces_")
    dst = os.path.join(tmpdir, os.path.basename(src))
    try:
        shutil.copy(src, dst)
        wb = openpyxl.load_workbook(dst)
        ws = wb["seep bc"]
        for ref, value in cells.items():
            ws[ref] = value
        wb.save(dst)
        wb.close()
        yield dst
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def _same(a, b, tol=1e-9):
    if len(a) != len(b):
        return False
    return all(len(p) == len(q) and np.allclose(np.asarray(p, float),
                                                np.asarray(q, float), atol=tol)
               for p, q in zip(a, b))


def _pieced_dam():
    """The dam read from a sheet with its exit face and upstream head in pieces."""
    cells = _cells(EXIT, "B", "C", stray=(0.0, 0.0))
    cells.update(_cells(HEADS, "E", "F", stray=(1.0, 0.4)))
    with _edited(DAM, cells) as path:
        return _load(path)


def check_loader():
    """A. Pieces read as typed; a point after two blank rows is not read."""
    from xslope.seep import exit_face_pieces
    sd = _pieced_dam()
    fails = []
    got = exit_face_pieces(sd["seepage_bc"])
    if not _same(got, EXIT):
        fails.append(f"A: the exit face read as {got}; expected {EXIT}")
    heads = [h for h in sd["seepage_bc"]["specified_heads"] if h.get("head") == 18.0]
    if not _same([h["coords"] for h in heads], HEADS):
        fails.append(f"A: the 18 ft head read as "
                     f"{[h['coords'] for h in heads]}; expected two boundaries {HEADS}")
    return fails


def check_writer():
    """B. Saved and opened again, the pieces are what went in."""
    from xslope.fileio import save_slope_data_to_xlsx
    from xslope.seep import exit_face_pieces
    sd = _pieced_dam()
    fd, tmp = tempfile.mkstemp(suffix=".xlsx")
    os.close(fd)
    try:
        _quiet(save_slope_data_to_xlsx, sd, tmp, template=TEMPLATE)
        back = _load(tmp)
    finally:
        os.unlink(tmp)
    fails = []
    got = exit_face_pieces(back["seepage_bc"])
    if not _same(got, EXIT):
        fails.append(f"B: saved and opened again, the exit face is {got}")
    heads = [h["coords"] for h in back["seepage_bc"]["specified_heads"]
             if h.get("head") == 18.0]
    if not _same(heads, HEADS):
        fails.append(f"B: saved and opened again, the 18 ft head is {heads}")
    return fails


def check_one_point_exit():
    """C. A one-point exit piece on the base drains as zero pressure held there."""
    from xslope.fileio import load_slope_data
    from xslope.mesh import build_mesh_from_polygons, get_material_polygons
    from xslope.seep import build_seep_data, run_seepage_analysis
    fails = []
    drain = (80.0, 0.0)
    as_exit = _quiet(load_slope_data, DAM)
    face = [tuple(c) for c in as_exit["seepage_bc"]["exit_face"]]
    as_exit["seepage_bc"]["exit_face"] = [face, [drain]]
    as_head = _quiet(load_slope_data, DAM)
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
            fails.append(f"C: {et}: the one-point exit piece and the one-point head "
                         f"meshed differently")
            continue
        dh = float(np.max(np.abs(np.asarray(s1["head"]) - np.asarray(s2["head"]))))
        dq = abs(s1["flowrate"] - s2["flowrate"]) / abs(s2["flowrate"])
        if dh > 1e-6 or dq > 1e-6:
            fails.append(f"C: {et}: the drain as a one-point exit piece differs from "
                         f"zero pressure held there: heads by {dh:.3g} ft, flow by "
                         f"{100 * dq:.3g}% ({s1['flowrate']:.5g} against "
                         f"{s2['flowrate']:.5g})")
    return fails


def check_one_point_flux():
    """D. A flux piece of one point is refused, by name."""
    from xslope.fileio import load_slope_data
    from xslope.preflight import preflight
    sd = _quiet(load_slope_data, DAM)
    sd["seepage_bc"]["specified_fluxes"] = [
        {"flux": 0.01, "coords": [(51.0, 22.0), (55.0, 22.0)]},
        {"flux": 0.01, "coords": [(57.0, 22.0)]}]
    hits = [f.message for f in _quiet(preflight, sd, "seep", {}).errors
            if f.rule_id == "seep.bc_polyline_too_short"]
    if not any("Specified flux #2" in m for m in hits):
        return [f"D: a flux given as the one point (57, 22) was not refused by "
                f"seep.bc_polyline_too_short: {hits}"]
    return []


CHECKS = [
    ("A. the loader reads pieces", check_loader),
    ("B. the writer keeps them", check_writer),
    ("C. a one-point exit piece lets water out", check_one_point_exit),
    ("D. a one-point flux piece is refused", check_one_point_flux),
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
