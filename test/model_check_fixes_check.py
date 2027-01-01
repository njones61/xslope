"""Standing checks on the fixes that move or delete a load or a seepage boundary.

Three model-check findings offer a fix that changes what the analysis is given: a
typed-in load that repeats the automatic water, a load off the ground surface, and a
seepage boundary line that just misses the zone edges. Each is judged here by what
the solver receives, against a model that never had the fault:

  A. DUPLICATE WATER: with the typed-in copy the factor of safety is wrong; after the
     fix it is the original's, in limit equilibrium and in the loads the finite
     element solution assembles. Other loads stay, each with its own direction. The
     finding is raised for a finite element run too. Both stages of a rapid drawdown
     model are covered, and manual mode is never offered the fix.
  B. LOAD OFF THE GROUND: a distributed load drawn above the ground moves onto it.
     Limit equilibrium already laid it there by its x values, so its answer does not
     change; the finite element solution, which had lost the load, gets the one drawn
     on the ground. The fix stands down for a load past the end of the section and for
     one drawn vertically. A line load goes straight to the ground.
  C. SEEPAGE LINE OFF THE EDGES: a rounded coordinate takes the head from most of its
     nodes; after the fix every node has the condition the original gave it. The end
     of a water line keeps its elevation. Only the line named is changed, and a line
     too far from any edge is declined.
  D. STUDIO: each finding shows its button, pressing it clears the finding, and with
     two loads to move each button names its load.

Part D skips when PySide6 is not installed.
"""
import contextlib
import copy
import io
import os
import sys
import warnings

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings                      # noqa: E402

UPSTREAM = os.path.join(_REPO, "docs/lem/files/xslope_earth_dam_up.xlsx")
RAPID = os.path.join(_REPO, "docs/lem/files/xslope_earth_dam_rapid.xlsx")
SEEP_DAM = os.path.join(_REPO, "docs/seep/files/xslope_johnson_res.xlsx")
SLOPE = os.path.join(_REPO, "docs/lem/files/xslope_acads_simple.xlsx")
EARTH_DAM = os.path.join(_REPO, "docs/seep/files/xslope_earth_dam2.xlsx")

DUPLICATE = "delete_duplicate_water_load"
TO_GROUND = "move_load_to_ground"
TO_EDGE = "move_seep_bc_to_edge"


def _quiet(fn, *args, **kwargs):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf), \
            warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return fn(*args, **kwargs)


def _load(path):
    from xslope.fileio import load_slope_data
    return _quiet(load_slope_data, path)


def _fs(sd):
    from xslope.slice import generate_slices
    from xslope.solve import spencer
    ok, r = _quiet(generate_slices, sd, circle=sd["circles"][0], num_slices=40)
    assert ok, r
    ok, s = _quiet(spencer, r[0])
    return s["FS"] if ok else float("nan")


def _ids(sd, analysis):
    from xslope.preflight import preflight
    return [f.rule_id for f in preflight(sd, analysis).findings]


def _declines(sd, remedy, target=None):
    from xslope import remedies as rm
    try:
        rm.apply_remedy(sd, remedy, target)
    except rm.RemedyDeclined:
        return True
    return False


# ------------------------------------------------------------ A. duplicate water
def _with_copy(sd, extra=True):
    """The model with its own automatic water typed in as well, after a surcharge."""
    from xslope.water import derive_water_loads
    out = copy.deepcopy(sd)
    d = derive_water_loads(out, stage=1)
    g = out["ground_surface"].coords[-1]
    other = [[{"X": g[0] - 5.0, "Y": g[1], "Normal": 1.0},
              {"X": g[0], "Y": g[1], "Normal": 1.0}]] if extra else []
    out["dloads"] = other + copy.deepcopy(d["blocks"])
    out["dload_dirs"] = (["vertical"] if extra else []) + list(d["dirs"])
    return out


def test_duplicate_water():
    from xslope import remedies as rm
    from xslope.fem import build_fem_data
    fails = []
    base = _load(UPSTREAM)
    want = _fs(base)
    two = _with_copy(base)
    rule = "water.auto_dload_double_count"
    if abs(_fs(two) - want) < 0.5:
        fails.append("the duplicated water load no longer changes the factor of safety, "
                     "so this check proves nothing")
    fixed, done = rm.apply_remedy(two, DUPLICATE)
    if abs(_fs(fixed) - want) > 1e-6:
        fails.append(f"after the fix the factor of safety is {_fs(fixed):.4f}, not the "
                     f"original {want:.4f}")
    if len(fixed["dloads"]) != 1 or fixed["dload_dirs"] != ["vertical"]:
        fails.append("the surcharge, or its direction, did not survive the fix: "
                     f"{len(fixed['dloads'])} loads, {fixed['dload_dirs']}")
    if len(two["dloads"]) < 2:
        fails.append("the fix changed the caller's model")
    if "#2" not in done.message or rule in _ids(fixed, "lem"):
        fails.append(f"the fix does not name load #2, or its finding stands: {done}")
    if rm.remedy_proposals(dict(two, water_loads="manual"), [DUPLICATE]):
        fails.append("the fix is offered in manual mode, where the typed-in load is the "
                     "only water there is")

    # the finite element solution doubles it too, and has to say so
    dam = _load(SEEP_DAM)
    two = _with_copy(dam, extra=False)
    def loads(sd):
        return np.asarray(_quiet(build_fem_data, sd, sd["mesh"])["bc_values"], float)
    ref = loads(dam)
    if abs(np.abs(loads(two)).sum() / np.abs(ref).sum() - 2.0) > 1e-6:
        fails.append("the finite element loads are not doubled by the typed-in copy")
    if rule not in _ids(two, "fem"):
        fails.append("a finite element run is not warned about the duplicated water")
    if not np.allclose(loads(rm.apply_remedy(two, DUPLICATE)[0]), ref):
        fails.append("after the fix the finite element loads are not the original's")

    # the second stage of a rapid drawdown model
    from xslope.water import derive_water_loads
    rapid = _load(RAPID)
    d2 = derive_water_loads(rapid, stage=2)
    if d2["blocks"]:
        both = copy.deepcopy(rapid)
        both["dloads2"], both["dload2_dirs"] = copy.deepcopy(d2["blocks"]), list(d2["dirs"])
        got, _ = rm.apply_remedy(both, DUPLICATE, "stage2")
        if got["dloads2"] or got["dload2_dirs"]:
            fails.append("the stage-2 duplicate was not deleted")
    return fails


# ------------------------------------------------------- B. load off the ground
def _block(xa, xb, ya, yb, qa, qb):
    return [{"X": xa, "Y": ya, "Normal": qa}, {"X": xb, "Y": yb, "Normal": qb}]


def test_load_to_ground():
    from xslope import remedies as rm
    from xslope.fem import build_fem_data
    from xslope.mesh import build_mesh_from_polygons, get_material_polygons
    from shapely.geometry import Point
    fails = []
    base = _load(SLOPE)          # ground (0,25) (30,25) (50,35) (90,35)
    ground = base["ground_surface"]
    off = dict(base, dloads=[_block(27.0, 54.0, 40.0, 40.0, 20.0, 47.0)],
               dload_dirs=["normal"])
    fixed, _ = rm.apply_remedy(off, TO_GROUND)
    pts = [(p["X"], round(p["Y"], 9), round(p["Normal"], 9)) for p in fixed["dloads"][0]]
    want = [(27.0, 25.0, 20.0), (30.0, 25.0, 23.0), (50.0, 35.0, 43.0), (54.0, 35.0, 47.0)]
    if pts != want:
        fails.append(f"the moved load is {pts}, want {want}")
    if abs(_fs(off) - _fs(fixed)) > 1e-9 or abs(_fs(off) - _fs(base)) < 1e-3:
        fails.append(f"moving the load changed the limit equilibrium answer, or the load "
                     f"does nothing: {_fs(off)}, {_fs(fixed)}, without it {_fs(base)}")
    for analysis, rule in (("lem", "dload.off_ground_surface"),
                           ("fem", "dload.off_ground_surface_fem")):
        if rule not in _ids(off, analysis) or rule in _ids(fixed, analysis):
            fails.append(f"{rule} is not raised before the fix, or still stands after it")

    fem = dict(base)
    fem["materials"] = [dict(m, E=m.get("E") or 2.0e4, nu=m.get("nu") or 0.3)
                        for m in base["materials"]]
    fem["dloads"], fem["dload_dirs"] = fixed["dloads"], ["normal"]
    mesh = _quiet(build_mesh_from_polygons, get_material_polygons(fem), 4.0,
                  element_type="tri6")
    def loads(blocks):
        sd = dict(fem, dloads=blocks)
        return np.asarray(_quiet(build_fem_data, sd, mesh)["bc_values"], float)
    drawn = [[{"X": x, "Y": y, "Normal": q} for x, y, q in want]]
    if np.abs(loads(off["dloads"])).sum() > 1e-9 or np.abs(loads(drawn)).sum() <= 0:
        fails.append("the finite element solution did not lose the load off the ground, "
                     "or has none on it, so the next line proves nothing")
    if not np.allclose(loads(fixed["dloads"]), loads(drawn)):
        fails.append("the finite element loads are not those of the load drawn on the ground")

    past = dict(base, dloads=[_block(80.0, 95.0, 40.0, 40.0, 5.0, 5.0)], dload_dirs=["normal"])
    upright = dict(base, dloads=[_block(60.0, 60.0, 38.0, 45.0, 5.0, 5.0)], dload_dirs=["normal"])
    for name, sd in (("past the end of the ground", past), ("drawn vertically", upright)):
        if not _declines(sd, TO_GROUND):
            fails.append(f"a load {name} was moved rather than declined")

    line = dict(base, line_loads=[{"x": 52.0, "y": 39.0, "P": 10.0, "angle": -90.0}])
    got, _ = rm.apply_remedy(line, TO_GROUND)
    ll = got["line_loads"][0]
    if (ll["x"], ll["P"]) != (52.0, 10.0) or ground.distance(Point(ll["x"], ll["y"])) > 1e-9:
        fails.append(f"the line load went to {ll}")
    if "lload.off_ground_surface" in _ids(got, "lem"):
        fails.append("the line load's finding stands after the fix")
    return fails


# ------------------------------------------------- C. seepage line off the edges
def test_seep_line_to_edge():
    from xslope import remedies as rm
    from xslope.seep import build_seep_data
    fails = []
    base = _load(EARTH_DAM)      # head 60 to (138.3, 60) on the face; exit face to (360, 0)
    def nodes(sd):
        return np.asarray(_quiet(build_seep_data, sd["mesh"], sd)["bc_type"])
    ref = nodes(base)
    rounded = copy.deepcopy(base)
    rounded["seepage_bc"]["specified_heads"][0]["coords"] = [(0.0, 0.0), (138.0, 60.0)]
    if (nodes(rounded) == 1).sum() > 0.5 * (ref == 1).sum():
        fails.append("the rounded head line still holds most of its nodes, so this check "
                     "proves nothing")
    fixed, _ = rm.apply_remedy(rounded, TO_EDGE)
    end = fixed["seepage_bc"]["specified_heads"][0]["coords"][-1]
    if end[1] != 60.0 or abs(end[0] - 138.3333333) > 1e-3:
        fails.append(f"the water line ends at {end}, not where elevation 60 meets the face")
    if not np.array_equal(nodes(fixed), ref):
        fails.append("after the fix the head is not on the nodes the original put it on")
    if fixed["seepage_bc"]["exit_face"] != base["seepage_bc"]["exit_face"]:
        fails.append("moving the head line changed the exit face")
    if "seep.bc_line_off_boundary" in _ids(fixed, "seep"):
        fails.append("the finding stands after the fix")

    face = [tuple(p) for p in base["seepage_bc"]["exit_face"]]
    two = copy.deepcopy(base)
    mid = ((face[0][0] + face[1][0]) / 2, (face[0][1] + face[1][1]) / 2)
    two["seepage_bc"]["exit_face"] = [[face[0], mid], [mid, (360.2, 0.1)]]
    got = rm.apply_remedy(two, TO_EDGE)[0]["seepage_bc"]["exit_face"]
    if got != [[face[0], mid], [mid, face[1]]]:
        fails.append(f"with two exit faces the fix gave {got}")

    far = copy.deepcopy(base)
    far["seepage_bc"]["exit_face"] = [(x + 8.0, y + 8.0) for x, y in face]
    if not _declines(far, TO_EDGE):
        fails.append("a line 8 off the section was moved rather than declined")
    return fails


# ------------------------------------------------------------------- D. Studio
def _buttons(panel):
    from PySide6.QtWidgets import QPushButton
    return {b.objectName(): b for b in panel.findChildren(QPushButton)
            if b.objectName().startswith("remedy_") and not b.isHidden()}


@studio_settings.isolated
def test_studio_buttons():
    try:
        from PySide6.QtCore import QEvent
        from PySide6.QtWidgets import QApplication
    except ImportError:
        print("  (PySide6 is not installed: the Studio part is skipped)")
        return []
    from studio.preflight_panel import PreflightPanel
    from xslope import remedies as rm
    fails = []
    app = QApplication.instance() or QApplication([])
    base = _load(SLOPE)
    rounded = _load(EARTH_DAM)
    rounded["seepage_bc"]["specified_heads"][0]["coords"] = [(0.0, 0.0), (138.0, 60.0)]
    off = dict(base, dload_dirs=["normal"],
               dloads=[_block(27.0, 54.0, 40.0, 40.0, 20.0, 47.0)])
    for name, sd, analysis, text in (
            ("duplicate", _with_copy(_load(UPSTREAM)), "lem", "Delete the duplicate load…"),
            ("load", off, "lem", "Move it onto the ground…"),
            ("seepage line", rounded, "seep", "Move it onto the boundary…")):
        panel = PreflightPanel(analysis, slope_data=sd)
        seen = _buttons(panel)
        if [b.text() for b in seen.values()] != [text]:
            fails.append(f"{name}: the panel shows {[b.text() for b in seen.values()]}, "
                         f"want [{text!r}]")
            continue
        remedy, target = next(iter(seen))[len("remedy_"):].split(":", 1)
        _quiet(panel.apply_proposal, rm.propose(sd, remedy, target))
        app.sendPostedEvents(None, QEvent.DeferredDelete)
        if _buttons(panel):
            fails.append(f"{name}: the button is still there after the fix")

    # the button is in sight when the small Run Seepage dialog opens
    from studio.dialogs import RunSeepDialog
    rounded = _load(EARTH_DAM)
    rounded["seepage_bc"]["specified_heads"][0]["coords"] = [(0.0, 0.0), (138.0, 60.0)]
    dialog = RunSeepDialog(slope_data=rounded)
    dialog.show()
    app.processEvents()
    button = next(iter(_buttons(dialog.preflight).values()))
    area = dialog.preflight._detail_scroll.viewport()
    if button.mapTo(area, button.rect().bottomLeft()).y() > area.height():
        fails.append("the button is below the visible part of the Run Seepage dialog")
    dialog.close()

    # two distributed loads and a line load: each button names its own, and the line
    # load's button is beside the line load's finding
    many = dict(base, dload_dirs=["normal"] * 2,
                dloads=[_block(27.0, 54.0, 40.0, 40.0, 20.0, 47.0),
                        _block(60.0, 70.0, 40.0, 40.0, 5.0, 5.0)],
                line_loads=[{"x": 52.0, "y": 39.0, "P": 10.0, "angle": -90.0}])
    panel = PreflightPanel("lem", slope_data=many)
    texts = set()
    for finding in panel.report.findings:
        panel._rendered_remedies = set()
        got = {b.text() for b in panel._remedy_buttons(finding)}
        texts |= got
        if finding.rule_id == "lload.off_ground_surface" and got != {"Move it onto the ground…"}:
            fails.append(f"the line load's finding shows {got}")
        if finding.rule_id == "dload.off_ground_surface" and len(got) != 2:
            fails.append(f"two loads off the ground show {got}")
    if not any(t.startswith("Distributed load #2: move") for t in texts):
        fails.append(f"no button names the second load: {sorted(texts)}")
    return fails


CHECKS = [
    ("a duplicated water load", test_duplicate_water),
    ("a load off the ground", test_load_to_ground),
    ("a seepage line off the edges", test_seep_line_to_edge),
    ("the buttons in Studio", test_studio_buttons),
]


def run():
    """Every failure, for run_tests.py; empty when all pass."""
    bad = []
    for name, fn in CHECKS:
        fails = fn()
        print(f"  {name:<44s} {'ok' if not fails else 'FAIL'}")
        bad += [f"{name}: {f}" for f in fails]
    return bad


def main():
    bad = run()
    for b in bad:
        print("    -", b)
    print("All model-check fix checks passed." if not bad else f"{len(bad)} failure(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
