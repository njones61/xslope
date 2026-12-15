"""Standing checks on what a double-click on the Studio Inputs canvas resolves to
when the click lands inside a material zone.

A polygon-based file has no profile sheet: its geometry IS the polygon sheet, so a
zone's interior is the most direct way to reach the row that defines it. The click
therefore opens the polygon editor on that zone. Getting this wrong is silent — a
wrong row opens a real editor on real geometry, and the user edits the wrong zone —
so the checks assert the RESOLVED ROW, not merely that something opened.

What is guarded here:

  A. PRECEDENCE — a line, point, or vertex within the pick tolerance still wins.
     A piezometric line drawn across a zone's interior, a failure circle whose arc
     crosses it, and a polygon boundary itself all beat the interior fallback; the
     interior is consulted ONLY when nothing is within tolerance. A click near a
     boundary shared by two zones resolves through the edge test, which is why it
     still answers from OUTSIDE the domain where no interior contains the point.
  B. THE INTERIOR — a click inside a zone, with nothing near, resolves to
     ('polygons', row) where row is that zone's position in slope_data['polygons'],
     which is the row the editor builds it at.
  C. OVERLAP — where zones nest or overlap, the SMALLEST containing zone wins. A
     zone wholly inside a larger one is otherwise unreachable by an interior click,
     and the innermost zone is what a click most specifically identifies.
  D. PROFILE FILES ARE UNCHANGED — a profile-based file's zones are derived from
     its profile lines and own no polygon-sheet row, so an interior click there
     still resolves to that zone's material, as it did before. A click inside no
     zone at all resolves to nothing, on either kind of file.
  E. THE WIRE — the canvas `picked` signal reaches MainWindow._on_canvas_pick, which
     hands the category and row to edit_category. edit_category is replaced by a
     recorder, so no modal dialog opens and the assertion is about the arguments.
  F. THE ROW LANDS — PolygonEditor.build(..., select=row) opens with that row
     current, and the row's vertices are the picked zone's. This is the check that
     fails if the polygon editor's merged list (material zones, then SSR overlays,
     then refine regions) ever stops putting the material zones first, which is the
     offset the resolved row assumes.
  G. JOINT LINES — a click on a joint line in FEM mode opens the joints editor on
     its row, inside a zone or not; in LEM and seepage mode, where the Inputs plot
     does not draw joint lines, the same click falls through to the zone.
  H. A ONE-POINT HEAD — a specified head given as a single point (a toe drain, a
     well point) is drawn as a dot and has no segment to measure to, so it is
     picked by its distance to the point at the same tolerance: a click on the dot
     opens the Seep BC editor on its row, ahead of the zone it sits in, in either
     boundary set; outside seepage mode, where the plot does not draw it, the click
     falls through to the zone. On the canvas, a real double-click on the rendered
     dot opens the editor with that row current (868a).
  I. ITS PREVIEW DOT — the Seep BC editor's preview draws the point as a dot when
     another boundary is the selection, as the canvas draws it, and not only when
     it is the selected row.
  J. EVERY EDITOR OPENS AT ITS PICK — a double-click on a reinforcement line, a
     pile, a joint, a line load, a starting circle, or (on a profile-based file) a
     zone opens that editor with the clicked item selected, through the window's
     own handler (MainWindow._on_canvas_pick -> edit_category, its exec() stubbed
     to Cancel). The LAST item is clicked, so an editor that drops the pick and
     opens on its first row fails; the editors with a Table and a List view are
     opened in each (1089a).

Legs A-D, G and H's resolver are file-less and Qt-free; E, F, H's double-click and
I open real Studio widgets offscreen and skip cleanly (exit 0) when PySide6 is not
installed.
"""
import contextlib
import io
import os
import shutil
import sys
import tempfile
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings                      # noqa: E402

#: A polygon-based section (no profile sheet) for the Studio legs.
POLY_FILE = os.path.join(_REPO, "docs/seep/files/xslope_levee_poly.xlsx")
#: A drain inside that levee's embankment, about 1.4 m from both its base and its
#: downstream face (the nearest other boundaries), so a click on its dot is nearer
#: the dot than anything else on the canvas.
LEVEE_DRAIN = (33.0, 11.5)

#: The pick tolerance MplCanvas derives from a ~12 px offset, in data units. The
#: synthetic sections below are ~100 units wide, so 1.0 is a realistic radius.
TOL = 1.0


def _quiet(fn, *args, **kwargs):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        return fn(*args, **kwargs)


def _zones():
    """Two stacked material zones sharing the boundary y = 50, as a polygon sheet
    loads them: lower 0 <= y <= 50, upper 50 <= y <= 80, both 0 <= x <= 100."""
    from shapely.geometry import Polygon
    lower = Polygon([(0, 0), (100, 0), (100, 50), (0, 50)])
    upper = Polygon([(0, 50), (100, 50), (100, 80), (0, 80)])
    return [{"polygon": lower, "mat_id": 0}, {"polygon": upper, "mat_id": 1}]


def _poly_data(**extra):
    """A polygon-based slope_data: material zones and no profile sheet."""
    d = {"polygons": _zones(), "materials": [{"name": "lower"}, {"name": "upper"}]}
    d.update(extra)
    return d


# --------------------------------------------------------------- A. precedence
def test_precedence():
    """Anything within the tolerance still wins; the interior is the last resort."""
    fails = []
    from studio.picking import pick_category

    # A piezometric line drawn ACROSS the lower zone's interior. A click on it is a
    # click inside the zone too — the line has to win, or the piezo line becomes
    # unpickable everywhere it crosses a zone, which is everywhere it exists.
    d = _poly_data(piezo_line=[(0, 25), (100, 25)])
    hit = pick_category(d, 50.0, 25.3, TOL)
    if hit != ("piezo", None):
        fails.append(f"click on a piezo line inside a zone resolved to {hit!r}, "
                     "want ('piezo', None) — the interior fallback pre-empted a feature")
    # Same file, same zone, away from the line: now the interior answers.
    hit = pick_category(d, 50.0, 40.0, TOL)
    if hit != ("polygons", 0):
        fails.append(f"click inside the lower zone away from the piezo line resolved "
                     f"to {hit!r}, want ('polygons', 0)")

    # A failure circle whose arc crosses the same interior.
    d = _poly_data(circles=[{"Xo": 50.0, "Yo": 80.0, "R": 40.0}])
    hit = pick_category(d, 50.0, 40.2, TOL)          # arc passes through (50, 40)
    if hit != ("circles", 0):
        fails.append(f"click on a circle arc inside a zone resolved to {hit!r}, "
                     "want ('circles', 0)")

    # Reinforcement inside the zone.
    d = _poly_data(reinforcement_lines=[{"x1": 10.0, "y1": 30.0,
                                         "x2": 90.0, "y2": 30.0}])
    hit = pick_category(d, 50.0, 30.4, TOL)
    if hit != ("reinforce", 0):
        fails.append(f"click on reinforcement inside a zone resolved to {hit!r}, "
                     "want ('reinforce', 0)")

    # The boundary the two zones SHARE is a polygon edge, and the edge test — not
    # the interior fallback — is what answers there. Probed from just outside the
    # domain, where no zone contains the point at all: a non-None answer can only
    # have come from the edge branch.
    d = _poly_data()
    hit = pick_category(d, 100.4, 50.0, TOL)
    if hit is None or hit[0] != "polygons":
        fails.append(f"click within tolerance of a shared polygon edge, outside the "
                     f"domain, resolved to {hit!r}, want a ('polygons', row) edge hit")
    return fails


# --------------------------------------------------------------- G. joint lines
def test_joint_lines():
    """A joint line is picked where the Inputs plot draws it: in FEM mode."""
    fails = []
    from studio.picking import pick_category

    d = _poly_data(joint_lines=[
        {"label": "bedding", "x1": 0.0, "y1": 10.0, "x2": 100.0, "y2": 70.0},
        {"label": "release", "x1": 60.0, "y1": 20.0, "x2": 60.0, "y2": 80.0}])
    for mode in ("fem", None):
        hit = pick_category(d, 60.3, 60.0, TOL, mode=mode)
        if hit != ("joints", 1):
            fails.append(f"click on a joint line (mode {mode!r}) resolved to {hit!r}, "
                         f"want ('joints', 1) -- the joints editor on its row")
    hit = pick_category(d, 50.0, 40.2, TOL, mode="fem")      # on the bedding trace
    if hit != ("joints", 0):
        fails.append(f"click on the first joint line resolved to {hit!r}, "
                     f"want ('joints', 0)")
    for mode in ("lem", "seep"):
        hit = pick_category(d, 60.3, 60.0, TOL, mode=mode)
        if hit != ("polygons", 1):
            fails.append(f"in {mode} mode, where no joint line is drawn, a click on "
                         f"one resolved to {hit!r}, want the zone ('polygons', 1)")
    # A reinforcement line that is also a slip joint lies on the same trace as a
    # joint row would: the reinforcement editor keeps it.
    d["reinforcement_lines"] = [{"x1": 60.0, "y1": 20.0, "x2": 60.0, "y2": 80.0}]
    hit = pick_category(d, 60.3, 60.0, TOL, mode="fem")
    if hit != ("reinforce", 0):
        fails.append(f"a reinforcement line on a joint trace resolved to {hit!r}, "
                     f"want ('reinforce', 0)")
    return fails


# ----------------------------------------------------------------- B. interior
def test_interior():
    """A click inside a zone, nothing near, opens the polygon editor on that zone."""
    fails = []
    from studio.picking import pick_category

    d = _poly_data()
    for (x, y), want in (((50.0, 25.0), 0), ((50.0, 65.0), 1),
                         ((5.0, 10.0), 0), ((95.0, 75.0), 1)):
        hit = pick_category(d, x, y, TOL)
        if hit != ("polygons", want):
            fails.append(f"click at ({x}, {y}) resolved to {hit!r}, "
                         f"want ('polygons', {want})")

    # The resolved row must genuinely be the zone under the click, not an accident
    # of list order: check containment for every zone from its own interior.
    for i, zone in enumerate(d["polygons"]):
        c = zone["polygon"].representative_point()
        hit = pick_category(d, c.x, c.y, 1e-9)
        if hit != ("polygons", i):
            fails.append(f"a point inside zone {i} resolved to {hit!r}, "
                         f"want ('polygons', {i})")
    return fails


# ------------------------------------------------------------------ C. overlap
def test_overlap():
    """Nested / overlapping zones: the smallest container wins."""
    fails = []
    from shapely.geometry import Polygon
    from studio.picking import pick_category

    big = Polygon([(0, 0), (100, 0), (100, 100), (0, 100)])
    small = Polygon([(40, 40), (60, 40), (60, 60), (40, 60)])
    # Listed big-first and small-first: the answer must be the small zone either
    # way, so it cannot be coming from list order.
    for order, want in (((big, small), 1), ((small, big), 0)):
        d = {"polygons": [{"polygon": p, "mat_id": i} for i, p in enumerate(order)],
             "materials": [{"name": "a"}, {"name": "b"}]}
        hit = pick_category(d, 50.0, 50.0, 1e-9)      # deep inside both
        if hit != ("polygons", want):
            fails.append(f"click inside nested zones (small at row {want}) resolved "
                         f"to {hit!r}, want ('polygons', {want})")

    # Partial overlap, not nesting: in the shared lens the smaller zone wins; in
    # the part of the big zone outside the lens the big zone answers.
    other = Polygon([(30, 30), (70, 30), (70, 70), (30, 70)])
    d = {"polygons": [{"polygon": big, "mat_id": 0}, {"polygon": other, "mat_id": 1}],
         "materials": [{"name": "a"}, {"name": "b"}]}
    hit = pick_category(d, 50.0, 50.0, 1e-9)
    if hit != ("polygons", 1):
        fails.append(f"click in the overlap of two zones resolved to {hit!r}, "
                     "want ('polygons', 1) — the smaller zone")
    hit = pick_category(d, 10.0, 10.0, 1e-9)
    if hit != ("polygons", 0):
        fails.append(f"click inside only the larger zone resolved to {hit!r}, "
                     "want ('polygons', 0)")
    return fails


# --------------------------------------------- D. profile files / nothing under
def test_profile_and_empty():
    """Profile-based files and clicks over empty space keep their old answers."""
    fails = []
    from studio.picking import pick_category

    # A profile-based file also carries `polygons` — the loader derives them from
    # the profile lines — but they own no polygon-sheet row, so an interior click
    # still edits the zone's material, exactly as before.
    zones = _zones()
    d = {"polygons": zones, "materials": [{"name": "lower"}, {"name": "upper"}],
         "profile_lines": [{"coords": [(0, 80), (100, 80)]}], "max_depth": 0.0}
    hit = pick_category(d, 50.0, 25.0, TOL)
    if hit != ("materials", 0):
        fails.append(f"interior click on a profile-based file resolved to {hit!r}, "
                     "want ('materials', 0) — unchanged behaviour")
    hit = pick_category(d, 50.0, 65.0, TOL)
    if hit != ("materials", 1):
        fails.append(f"interior click on the upper zone of a profile-based file "
                     f"resolved to {hit!r}, want ('materials', 1)")

    # Nothing under the click: still nothing, on either kind of file.
    for label, data in (("polygon-based", _poly_data()), ("profile-based", d)):
        hit = pick_category(data, 500.0, 500.0, TOL)
        if hit is not None:
            fails.append(f"click over empty space on a {label} file resolved to "
                         f"{hit!r}, want None")
    # An empty document resolves to nothing rather than raising.
    if pick_category({}, 0.0, 0.0, TOL) is not None:
        fails.append("click on an empty document did not resolve to None")
    return fails


# ---------------------------------------------------------------------- E. wire
def test_wire():
    """The canvas pick signal reaches edit_category with the category and row."""
    fails = []
    from studio.main_window import MainWindow

    mw = MainWindow()
    try:
        _quiet(mw.open_path, POLY_FILE)
        polys = mw.doc.slope_data.get("polygons") or []
        if not polys:
            return [f"{os.path.basename(POLY_FILE)} loaded with no polygons — "
                    "the wire leg has nothing to click inside"]
        if mw.doc.slope_data.get("profile_lines"):
            return [f"{os.path.basename(POLY_FILE)} is profile-based — "
                    "the wire leg needs a polygon-based file"]

        seen = []
        mw.edit_category = lambda category, select=None: seen.append((category, select))

        # Click deep inside each zone, through the canvas signal the double-click
        # emits, with a tolerance small enough that no boundary is in reach.
        for i, zone in enumerate(polys):
            geom = zone["polygon"]
            c = geom.representative_point()
            seen.clear()
            mw.canvas.picked.emit(c.x, c.y, 1e-9)
            if seen != [("polygons", i)]:
                fails.append(f"a canvas pick inside zone {i} of "
                             f"{os.path.basename(POLY_FILE)} reached edit_category as "
                             f"{seen!r}, want [('polygons', {i})]")

        # Far outside the section: nothing opens.
        xs = [x for z in polys for (x, _) in z["polygon"].exterior.coords]
        ys = [y for z in polys for (_, y) in z["polygon"].exterior.coords]
        seen.clear()
        mw.canvas.picked.emit(max(xs) + 1000.0, max(ys) + 1000.0, 1e-9)
        if seen:
            fails.append(f"a canvas pick far outside the section opened {seen!r}, "
                         "want nothing")
    finally:
        mw.close()
    return fails


# ------------------------------------------------------------------ F. the row
def test_row_lands():
    """The resolved row is the row the polygon editor opens on, with those vertices."""
    fails = []
    from studio.editors import CATEGORY_EDITORS
    from studio.main_window import MainWindow
    from studio.picking import pick_category

    editor = CATEGORY_EDITORS.get("polygons")
    if editor is None:
        return ["no 'polygons' category editor registered"]

    mw = MainWindow()
    try:
        _quiet(mw.open_path, POLY_FILE)
        data = mw.doc.slope_data
        polys = data.get("polygons") or []
        if not polys:
            return [f"{os.path.basename(POLY_FILE)} loaded with no polygons"]

        for i, zone in enumerate(polys):
            c = zone["polygon"].representative_point()
            hit = pick_category(data, c.x, c.y, 1e-9)
            if hit != ("polygons", i):
                fails.append(f"zone {i} of {os.path.basename(POLY_FILE)} resolved to "
                             f"{hit!r}, want ('polygons', {i})")
                continue
            dlg = editor.build(data, mw, select=hit[1])
            try:
                row = dlg.list.currentRow()
                if row != i:
                    fails.append(f"the polygon editor opened on row {row} for a click "
                                 f"inside zone {i}")
                    continue
                # ...and that row's vertices are this zone's (the merged list puts
                # material zones first; an overlay offset would show up here).
                want = list(zone["polygon"].exterior.coords)
                if len(want) >= 2 and want[0] == want[-1]:
                    want = want[:-1]
                got = dlg.result_lines()[row]["coords"]
                if [tuple(round(v, 6) for v in c) for c in got] != \
                        [tuple(round(v, 6) for v in c) for c in want]:
                    fails.append(f"the polygon editor row for zone {i} carries "
                                 f"{len(got)} vertices that are not that zone's")
            finally:
                dlg.deleteLater()
    finally:
        mw.close()
    return fails


# ------------------------------------------- J. every editor opens at its pick
_DAM = os.path.join(_REPO, "docs/inputs/slope/xslope_dam.xlsx")


def _on_item(category, data):
    """``(index, (x, y))``: the last item of ``category`` in ``data`` and a point
    exactly on it, where a user double-clicks."""
    import math
    if category in ("reinforce", "piles", "joints"):
        key = {"reinforce": "reinforcement_lines", "piles": "pile_lines",
               "joints": "joint_lines"}[category]
        rows = data.get(key) or []
        r = rows[-1]
        return len(rows) - 1, ((r["x1"] + r["x2"]) / 2, (r["y1"] + r["y2"]) / 2)
    if category == "line_loads":
        rows = data["line_loads"]
        return len(rows) - 1, (rows[-1]["x"], rows[-1]["y"])
    if category == "circles":
        rows = data["circles"]
        c, a = rows[-1], math.radians(210.0)       # low on the upstream side
        return len(rows) - 1, (c["Xo"] + c["R"] * math.cos(a),
                               c["Yo"] + c["R"] * math.sin(a))
    # A zone of the last material, on a profile-based file: its interior.
    k = max(z["mat_id"] for z in data["polygons"])
    zone = next(z for z in data["polygons"] if z["mat_id"] == k)
    c = zone["polygon"].representative_point()
    return k, (c.x, c.y)


def _shown_row(dlg):
    """The row the dialog shows selected, in whichever view it is showing."""
    mode = getattr(dlg, "_mode", None)
    if mode == "table":
        return dlg._table.selected_row()
    if mode == "list":
        return dlg._list_view.list.currentRow()
    return dlg._editable.selected_row()


def test_every_editor_opens_at_pick():
    """A double-click on the last item opens its editor with that item selected."""
    fails = []
    from studio import editors
    from studio.main_window import MainWindow

    cases = [  # category, file, mode index (0 LEM, 2 FEM), the views it has
        ("reinforce", os.path.join(_REPO, "docs/lem/files/xslope_reinforce.xlsx"), 0,
         ("list", "table")),
        ("piles", os.path.join(_REPO, "docs/lem/files/xslope_piles.xlsx"), 0,
         ("list", "table")),
        ("joints", os.path.join(_REPO, "docs/usage/sample_sheets/sheets_joints.xlsx"),
         2, ("list", "table")),
        ("line_loads", _DAM, 0, (None,)),
        ("circles", _DAM, 0, (None,)),
        ("materials", _DAM, 0, ("table", "list")),
    ]
    opened = []
    classes = (editors.TableEditorDialog, editors.MaterialsDialog,
               editors._LineEditorDialog)
    saved = {cls: cls.__dict__.get("exec") for cls in classes}
    views = (dict(editors._LAST_LINE_VIEW), editors._LAST_MATERIALS_VIEW)

    def cancel(dlg):
        opened.append(dlg)
        return 0

    mw = MainWindow()
    try:
        for cls in classes:
            cls.exec = cancel
        for category, path, mode, shown in cases:
            _quiet(mw.doc.load, path)
            data = mw.doc.slope_data
            if category == "line_loads":
                # Two loads on the dam's crest; the sample carries none.
                data["line_loads"] = [
                    {"x": 280.0, "y": 317.0, "P": 10.0, "angle": -90.0, "label": "A"},
                    {"x": 300.0, "y": 317.0, "P": 10.0, "angle": -90.0, "label": "B"}]
            mw.set_mode_index(mode)
            index, (x, y) = _on_item(category, data)
            if index < 1:
                fails.append(f"{category}: {os.path.basename(path)} has one item — "
                             "a pick of the first proves nothing")
                continue
            for view in shown:
                if category == "materials":
                    editors._LAST_MATERIALS_VIEW = view
                elif view is not None:
                    editors._LAST_LINE_VIEW[category] = view
                opened.clear()
                mw._on_canvas_pick(x, y, 1e-6)
                where = f"{category}" + (f" ({view} view)" if view else "")
                if len(opened) != 1:
                    fails.append(f"{where}: a double-click on item {index} opened "
                                 f"{len(opened)} editors, want 1")
                    continue
                dlg = opened[0]
                row = _shown_row(dlg)
                if row != index:
                    fails.append(f"{where}: a double-click on item {index} opened "
                                 f"the editor at row {row}")
                dlg.deleteLater()
    finally:
        for cls, fn in saved.items():
            if fn is None:
                del cls.exec
            else:
                cls.exec = fn
        editors._LAST_LINE_VIEW.clear()
        editors._LAST_LINE_VIEW.update(views[0])
        editors._LAST_MATERIALS_VIEW = views[1]
        mw.close()
    return fails


# ------------------------------------------------------- H. a one-point head
def test_one_point_head():
    """A head given as one point is picked by its distance to the point, ahead of
    the zone it sits in, in either boundary set and in seepage mode only."""
    fails = []
    from studio.picking import pick_category

    line = {"head": 75.0, "kind": "head", "coords": [(0, 70), (40, 70)]}
    point = {"head": 60.0, "kind": "head", "coords": [(70, 30)]}
    empty = {"specified_heads": [], "specified_fluxes": [], "exit_face": []}
    set1 = _poly_data(seepage_bc={"specified_heads": [line, point],
                                  "specified_fluxes": [], "exit_face": []})
    set2 = _poly_data(seepage_bc=dict(empty),
                      seepage_bc2={"specified_heads": [point],
                                   "specified_fluxes": [], "exit_face": []})
    on_dot = (70.3, 30.2)                  # within TOL of the point, inside zone 0
    cases = [
        ("a click on the dot", set1, on_dot, "seep", ("seep_bc", (0, 1))),
        ("a click on set 2's dot", set2, on_dot, "seep", ("seep_bc", (1, 0))),
        ("the same click outside seepage mode", set1, on_dot, "lem", ("polygons", 0)),
        ("a click beyond the tolerance", set1, (72.0, 30.0), "seep", ("polygons", 0)),
        ("a click on the head line", set1, (20.0, 70.4), "seep", ("seep_bc", (0, 0))),
    ]
    for what, data, (x, y), mode, want in cases:
        got = pick_category(data, x, y, TOL, mode=mode)
        if got != want:
            fails.append(f"one-point head: {what} at ({x}, {y}) in {mode} mode "
                         f"resolved to {got!r}, want {want!r}")
    return fails


def _levee_copy(tmp):
    """POLY_FILE copied into ``tmp``: Studio writes beside the model it opens."""
    dst = os.path.join(tmp, os.path.basename(POLY_FILE))
    shutil.copy(POLY_FILE, dst)
    return dst


def _add_drain(sd):
    """Add LEVEE_DRAIN to set 1 as a one-point head; return its row."""
    heads = sd["seepage_bc"].setdefault("specified_heads", [])
    heads.append({"head": 11.0, "kind": "head", "coords": [LEVEE_DRAIN]})
    return len(heads) - 1


def _pump(until, timeout=30.0):
    """Process Qt events until ``until()`` holds; False on timeout."""
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance()
    t0 = time.monotonic()
    while time.monotonic() - t0 < timeout:
        app.processEvents()
        if until():
            return True
        time.sleep(0.02)
    return False


def _dots_at(canvas, pt):
    """The visible single-point artists the canvas's main axes draws at ``pt``."""
    ax = canvas._main_axes()
    return [ln for ln in (ax.lines if ax is not None else [])
            if ln.get_visible() and len(ln.get_xdata()) == 1
            and (float(ln.get_xdata()[0]), float(ln.get_ydata()[0])) == tuple(pt)]


def _viewport_point(canvas, pt):
    """Where the data point ``pt`` lands in the canvas viewport, as last rastered."""
    import numpy as np
    from PySide6.QtCore import QPointF
    A, b, _ = canvas.scene_transform()
    s = np.asarray(pt, dtype=float) @ A.T + b
    return canvas.view.mapFromScene(QPointF(float(s[0]), float(s[1])))


def test_one_point_head_click():
    """A real double-click on the rendered dot opens the Seep BC editor on its row."""
    fails = []
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from studio.editors import SeepBcEditor
    from studio.main_window import MODES, MainWindow

    tmp = tempfile.mkdtemp(prefix="one_point_pick_")
    mw = MainWindow()
    try:
        mw.resize(1600, 1000)
        mw.show()
        _quiet(mw.open_path, _levee_copy(tmp))
        sd = mw.doc.slope_data
        row = _add_drain(sd)
        want = ("seep_bc", (0, row))
        mw.set_mode_index([key for _, key in MODES].index("seep"))
        mw._render()
        canvas = mw.canvas
        if not _pump(lambda: canvas.scene_transform() is not None
                     and _dots_at(canvas, LEVEE_DRAIN)):
            return [f"the seepage-mode Inputs canvas never drew the one-point head "
                    f"at {LEVEE_DRAIN}"]
        seen = []
        mw.edit_category = lambda category, select=None: seen.append((category, select))
        QTest.mouseDClick(canvas.view.viewport(), Qt.LeftButton, Qt.NoModifier,
                          _viewport_point(canvas, LEVEE_DRAIN))
        _pump(lambda: bool(seen), timeout=2.0)
        if seen != [want]:
            fails.append(f"a double-click on the one-point head's dot at "
                         f"{LEVEE_DRAIN} opened {seen!r}, want [{want!r}]")
            return fails
        dlg = SeepBcEditor().build(sd, mw, select=want[1])
        try:
            w = dlg._sets[0]
            got = w.list.currentRow()
            heads = w.result()["specified_heads"]
            coords = heads[got]["coords"] if 0 <= got < len(heads) else None
            if got != row or coords != [LEVEE_DRAIN]:
                fails.append(f"the Seep BC editor opened on row {got} ({coords!r}) "
                             f"for the one-point head at row {row}")
        finally:
            dlg.deleteLater()
    finally:
        mw.doc._dirty = False
        mw.close()
        shutil.rmtree(tmp, ignore_errors=True)
    return fails


# ------------------------------------------------------ I. its preview dot
def test_one_point_head_preview():
    """The Seep BC preview draws an unselected one-point head as a dot."""
    fails = []
    import studio.editors as ed
    from xslope.fileio import load_slope_data

    tmp = tempfile.mkdtemp(prefix="one_point_preview_")
    try:
        sd = _quiet(load_slope_data, _levee_copy(tmp))
        row = _add_drain(sd)
        dlg = ed.SeepBcEditor().build(sd, None, select=(0, 0))
        try:
            dlg.resize(1300, 720)
            dlg.show()
            w = dlg._sets[0]
            pane, canvas = w._preview, w._preview.canvas
            real = ed._draw_seep_bc_preview

            def without_drain(ax, entries, *args, **kwargs):
                # The same picture with the drain left out: the bare backdrop.
                return real(ax, [e for e in entries
                                 if list(e["coords"]) != [LEVEE_DRAIN]],
                            *args, **kwargs)

            def render(drawer):
                count = [0]

                def bump():
                    count[0] += 1
                canvas.rasterized.connect(bump)
                ed._draw_seep_bc_preview = drawer
                try:
                    pane.refresh_now()
                    ok = _pump(lambda: count[0] > 0
                               and canvas.scene_transform() is not None)
                finally:
                    ed._draw_seep_bc_preview = real
                    canvas.rasterized.disconnect(bump)
                if not ok:
                    return None, None
                img = canvas.view.viewport().grab().toImage()
                c = img.pixelColor(_viewport_point(canvas, LEVEE_DRAIN))
                return _dots_at(canvas, LEVEE_DRAIN), (c.red(), c.green(), c.blue())

            if w.list.currentRow() != 0:
                return [f"the Seep BC editor opened on row {w.list.currentRow()}, "
                        f"not row 0; the unselected leg needs another row selected"]
            bare_dots, bare = render(without_drain)
            dots, px = render(real)
            if bare is None or px is None:
                return ["the Seep BC preview never rendered"]
            if not any(ln.get_marker() == "o" for ln in dots):
                fails.append(f"the preview draws no dot for the unselected one-point "
                             f"head at {LEVEE_DRAIN} (artists there: "
                             f"{[ln.get_marker() for ln in dots]})")
            if bare_dots or px == bare:
                fails.append(f"the preview's pixel at the unselected one-point head "
                             f"is the backdrop's {bare}, not a dot")
            w.list.setCurrentRow(row)
            dots, _ = render(real)
            if not any(ln.get_marker() == "o" for ln in dots or []):
                fails.append("the preview draws no dot for the one-point head when it "
                             "is the selected row")
        finally:
            dlg.close()
            dlg.deleteLater()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return fails


@studio_settings.isolated
def run():
    legs = [("interior click -> polygons editor", test_interior),
            ("features win over the interior", test_precedence),
            ("overlapping zones: smallest wins", test_overlap),
            ("profile files and empty space unchanged", test_profile_and_empty),
            ("joint lines open the joints editor", test_joint_lines),
            ("a one-point head is picked at its point", test_one_point_head)]
    try:
        import PySide6                                   # noqa: F401
        legs += [("canvas pick -> edit_category", test_wire),
                 ("resolved row is the editor row", test_row_lands),
                 ("double-click on a one-point head's dot", test_one_point_head_click),
                 ("preview dots an unselected one-point head",
                  test_one_point_head_preview),
                 ("every editor opens at its pick", test_every_editor_opens_at_pick)]
    except Exception:
        print("  (PySide6 not installed — Studio legs skipped)")

    failures = []
    for name, fn in legs:
        try:
            fs = fn()
        except Exception as exc:
            import traceback
            traceback.print_exc()
            fs = [f"{name} raised: {exc!r}"]
        print(f"  {name:44s} {'ok' if not fs else f'FAIL ({len(fs)})'}")
        failures += fs
    return failures


def main():
    print("polygon interior picking (Studio):")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll polygon picking checks passed.")


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    try:
        from PySide6.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
    except Exception:
        pass
    main()
