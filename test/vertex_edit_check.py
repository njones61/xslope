"""Checks on vertex editing in the input editors' previews (Polygons, Profile lines,
Piezometric lines, Non-circular surface), the editors' undo history, and the size
every input editor with a preview opens at.

Every leg drives a real dialog, offscreen, through the events a person makes: mouse
presses, moves and releases sent to the preview's viewport at the pixel where a
data point is drawn, and key presses sent to the view. The assertions are on what
OK would save (the vertex tables and item records) and, for a traced polygon and
Cancel, on the model itself. What is guarded:

  A. SELECT. Hovering a vertex of the selected polygon rings it; a click on it
     selects its row and changes nothing; a click on another polygon's vertex
     still selects that polygon and that row.
  B. MOVE. A dragged vertex lands where it was dropped (rounded to the step one
     screen pixel allows), the drag does not pan, Esc puts it back; a redraw after
     the edit keeps the user's zoom and pan, and Fit re-frames.
  C. SNAP. Points: exactly onto another input's vertex (digits no cell shows), a
     square marker. Lines: exactly onto another input's segment, and onto the
     crossing of two segments, a diamond. Grid: onto the grid node, a cross, and
     points take priority over it. Option/Alt and unticked snaps place freely.
     Grid dots are drawn under the plot when Grid is on, thinned when the step is
     too fine for the zoom, and absent when it is off.
  D. INSERT. On an edge (the closing edge included) and, in Add point mode, after
     the selected row; a click on the item's own vertex only selects it.
  E. SHARED VERTICES. A drag moves the point in every polygon that shares it, and
     Shift-drag only the selected polygon's; an insert on a shared edge goes into
     both polygons' edges; Delete removes the point from every polygon that keeps
     three points without it, and a polygon that would not keeps its own.
  F. NUDGE. Arrow keys move the selected vertex (and its shared copies) one grid
     step, Shift ten; consecutive nudges are one undo step; a profile line's point
     stops at its neighbor's x.
  G. UNDO / REDO. Every kind of change: a drag, an insert, a delete, a traced
     polygon, a typed cell, Type, material and Size changes, an item added and an
     item removed — undone and redone, and by the platform's Undo key.
  H. SELF-CROSSING. A ring dragged into a bow-tie is drawn red (live during the
     drag and in the redrawn preview); OK refuses it, naming the polygon, with the
     dialog open and the edit kept; after Undo, OK goes through.
  I. TRACE. Add polygon switches to Add point; clicks trace; a double-click and
     Enter return to Select without closing the dialog; OK saves the ring.
  J. PROFILE LINES. A point is held between its neighbors' x; a snap target
     outside that range is passed over.
  K. PIEZOMETRIC LINES. The active tab's line is edited; the other line is a snap
     target; a line runs one way in x, either way (a line traced right to left is
     held right to left); undo.
  L. NON-CIRCULAR SURFACE. An inserted point takes the sheet's default Movement (a
     blank) and leaves the other points' types alone; a point is held between its
     neighbors' x; undo.
  M. CANCEL. Edits of every kind, then Cancel: the model is exactly as it was.
  N. PAN. Dragging empty space still pans a zoomed view.
  O. SIZE. On a 1920x1080 and a 3440x1440 screen (child processes), every input
     editor with a preview opens at min(1600 x 1000, 75% of the usable screen),
     never smaller than its old size, with the preview its widest pane; one with
     no preview keeps its size. A size and splitter the user leaves are remembered
     per editor and restored; a dialog closed untouched writes nothing.

Models are copies of shipped samples in a temp folder; Studio's settings store is a
scratch file for the length of the run (tools/studio_settings), and the size legs
use one of their own.

Run directly:
  env -C <repo> PYTHONPATH=<repo> QT_QPA_PLATFORM=offscreen python3 test/vertex_edit_check.py
Exits non-zero on any failure.
"""
import contextlib
import copy
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings                      # noqa: E402

#: A polygon-based levee (no profile sheet): four zones that share corners and
#: edges — (20, 10), (26, 10), (32, 10) and (38, 10) are each in two or three.
POLY_FILE = os.path.join(_REPO, "docs", "seep", "files", "xslope_levee_poly.xlsx")
#: A profile-line section with a piezometric line under it.
PROFILE_FILE = os.path.join(_REPO, "docs", "fem", "files", "xslope_noncircular_fem.xlsx")
#: A non-circular surface with Free and Horiz points.
NONCIRC_FILE = os.path.join(_REPO, "docs", "lem", "files", "xslope_noncircular.xlsx")
#: A piezometric-line vertex added to the levee copy, with more digits than a table
#: cell shows, so a snap that went through the cell's text would be caught.
PIEZO_PT = (24.123456789, 12.3456789)
PIEZO_LINE = [(0.0, 12.0), PIEZO_PT, (58.0, 11.0)]

FAILURES = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    print(f"  [{status}] {name}" + (f"  — {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name + (f" ({detail})" if detail else ""))


# --------------------------------------------------------------------------- #
# Plumbing
# --------------------------------------------------------------------------- #
def _app():
    from PySide6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _settle(n=25):
    app = _app()
    for _ in range(n):
        app.processEvents()
        time.sleep(0.01)


def _load(src, tmp):
    """A quiet load of a COPY of ``src`` in ``tmp`` (a shipped file is never the
    one opened)."""
    from xslope.fileio import load_slope_data
    dst = os.path.join(tmp, os.path.basename(src))
    shutil.copy(src, dst)
    with contextlib.redirect_stdout(io.StringIO()):
        return load_slope_data(dst)


def _open(dlg):
    """Show ``dlg`` and wait until its preview has rendered."""
    dlg.show()
    for _ in range(100):
        _settle(2)
        if dlg._preview.canvas.scene_transform() is not None:
            break
    _settle()
    return dlg


def _rerender(dlg):
    """Let a scheduled preview render land (debounce + raster)."""
    _settle(30)


def _vp(dlg, x, y, dx=0, dy=0):
    from PySide6.QtCore import QPoint
    p = dlg._preview.canvas.data_to_viewport(x, y)
    return p + QPoint(dx, dy)


def _mouse(dlg, kind, p, mods=None, held=False):
    """Send one mouse event to the preview viewport at viewport point ``p``."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent
    from PySide6.QtWidgets import QApplication
    mods = Qt.NoModifier if mods is None else mods
    w = dlg._preview.canvas.view.viewport()
    typ, button, buttons = {
        "press": (QEvent.MouseButtonPress, Qt.LeftButton, Qt.LeftButton),
        "release": (QEvent.MouseButtonRelease, Qt.LeftButton, Qt.NoButton),
        "dbl": (QEvent.MouseButtonDblClick, Qt.LeftButton, Qt.LeftButton),
        "move": (QEvent.MouseMove, Qt.NoButton,
                 Qt.LeftButton if held else Qt.NoButton),
    }[kind]
    ev = QMouseEvent(typ, QPointF(p), QPointF(w.mapToGlobal(p)), button, buttons, mods)
    QApplication.sendEvent(w, ev)


def _click(dlg, p, mods=None):
    _mouse(dlg, "move", p, mods)
    _mouse(dlg, "press", p, mods)
    _mouse(dlg, "release", p, mods)


def _drag(dlg, a, b, mods=None, steps=4):
    """Press at viewport point ``a``, move to ``b`` in a few steps, release."""
    from PySide6.QtCore import QPoint
    _mouse(dlg, "move", a, mods)
    _mouse(dlg, "press", a, mods)
    for k in range(1, steps + 1):
        q = QPoint(a.x() + (b.x() - a.x()) * k // steps,
                   a.y() + (b.y() - a.y()) * k // steps)
        _mouse(dlg, "move", q, mods, held=True)
    _mouse(dlg, "release", b, mods)


def _key(dlg, key, mods=None):
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication
    mods = Qt.NoModifier if mods is None else mods
    view = dlg._preview.canvas.view
    QApplication.sendEvent(view, QKeyEvent(QEvent.KeyPress, key, mods))
    QApplication.sendEvent(view, QKeyEvent(QEvent.KeyRelease, key, mods))


def _rows(dlg):
    return [(r["x"], r["y"]) for r in dlg.table.result_rows()]


def _items(dlg):
    return [list(map(tuple, it)) for it in dlg.vertex_edit_items()]


def _pixel(dlg, p):
    """The data size of one screen pixel at viewport point ``p``."""
    from PySide6.QtCore import QPoint
    c = dlg._preview.canvas
    a = c._viewport_to_data(p, clip=False)
    b = c._viewport_to_data(p + QPoint(10, 0), clip=False)
    return math.hypot(b[0] - a[0], b[1] - a[1]) / 10.0


def _on_step(v, step):
    """True when ``v`` is a whole multiple of ``step`` (to float noise)."""
    return abs(v / step - round(v / step)) < 1e-6


def _near(a, b, tol):
    return math.hypot(a[0] - b[0], a[1] - b[1]) <= tol


def _seg_dist(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy)
                     / (dx * dx + dy * dy)))
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


def _cross(p1, p2, p3, p4):
    """Where lines p1-p2 and p3-p4 cross (computed here, independently)."""
    x1, y1 = p1
    x2, y2 = p2
    x3, y3 = p3
    x4, y4 = p4
    den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    a = x1 * y2 - y1 * x2
    b = x3 * y4 - y3 * x4
    return ((a * (x3 - x4) - (x1 - x2) * b) / den,
            (a * (y3 - y4) - (y1 - y2) * b) / den)


def _poly_dialog(tmp):
    from studio.editors import PolygonEditor
    sd = _load(POLY_FILE, tmp)
    sd["piezo_line"] = list(PIEZO_LINE)
    return sd, _open(PolygonEditor().build(sd, None))


@contextlib.contextmanager
def _warnings():
    """Record QMessageBox.warning calls instead of showing them."""
    from PySide6.QtWidgets import QMessageBox
    seen, real = [], QMessageBox.warning
    QMessageBox.warning = staticmethod(lambda *a, **k: seen.append(a[2] if len(a) > 2
                                                                   else ""))
    try:
        yield seen
    finally:
        QMessageBox.warning = real


# --------------------------------------------------------------------------- #
# A-C. Select, move, zoom kept, snapping
# --------------------------------------------------------------------------- #
def check_select_move_snap(tmp):
    from PySide6.QtCore import QPoint, Qt
    from studio.vertex_edit import round_step, TOL_PX
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    c = dlg._preview.canvas
    try:
        check("A: the Polygons editor has the vertex tools over its preview",
              ve is not None and ve.mode == "select" and ve.snap_points()
              and ve.snap_lines() and not ve.snap_grid())
        before = _rows(dlg)
        v1 = before[1]                               # (26.4, 14) on the embankment
        p1 = _vp(dlg, *v1)
        _mouse(dlg, "move", p1 + QPoint(2, 1))
        check("A: hovering a vertex of the selected polygon rings it",
              ve.overlay.marks()["ring"] == v1, str(ve.overlay.marks()))
        check("A: the readout shows that vertex's coordinates",
              ve.bar.readout.text() == "x 26.4   y 14", repr(ve.bar.readout.text()))
        _click(dlg, p1)
        check("A: a click on the vertex selects its row and changes nothing",
              dlg.table.selected_row() == 1 and _rows(dlg) == before)
        k = dlg.vertex_edit_items()[1].index((0.0, 0.0))
        _click(dlg, _vp(dlg, 0.0, 0.0))
        check("A: a click on another polygon's vertex selects that polygon and row",
              dlg.list.currentRow() == 1 and dlg.table.selected_row() == k,
              f"list row {dlg.list.currentRow()}, table row {dlg.table.selected_row()}")
        dlg.list.setCurrentRow(0)
        _rerender(dlg)

        # B. Move.
        before = _rows(dlg)
        h0 = c.view.horizontalScrollBar().value(), c.view.verticalScrollBar().value()
        target = _vp(dlg, 25.0, 16.0)
        _drag(dlg, _vp(dlg, *before[1]), target)
        moved = _rows(dlg)[1]
        px = _pixel(dlg, target)
        step = round_step(px)
        check("B: the dragged vertex lands where it was dropped",
              _near(moved, (25.0, 16.0), 2 * px), f"{moved}, one pixel = {px:.4g}")
        check("B: the dropped point is rounded to the step one pixel allows",
              _on_step(moved[0], step) and _on_step(moved[1], step),
              f"{moved} on a {step:g} step")
        check("B: every other row is untouched",
              _rows(dlg)[:1] + _rows(dlg)[2:] == before[:1] + before[2:])
        check("B: dragging a vertex does not pan the view",
              (c.view.horizontalScrollBar().value(),
               c.view.verticalScrollBar().value()) == h0)
        _rerender(dlg)
        check("B: once the preview has redrawn, the drag's overlay is gone",
              ve.overlay.marks()["dot"] is None and not ve.overlay.marks()["lines"])

        before = _rows(dlg)
        a = _vp(dlg, *before[2])
        _mouse(dlg, "move", a)
        _mouse(dlg, "press", a)
        _mouse(dlg, "move", a + QPoint(30, -20), held=True)
        drawn = ve.overlay.marks()["dot"]
        _key(dlg, Qt.Key_Escape)
        _mouse(dlg, "release", a + QPoint(30, -20))
        check("B: Esc during a drag cancels it (nothing written, dialog open)",
              drawn is not None and _rows(dlg) == before and dlg.isVisible())

        # B. A redraw after an edit keeps the zoom and pan; Fit re-frames.
        c.zoom_in()
        c.zoom_in()
        _settle()
        mid = QPoint(c.view.viewport().width() // 2, c.view.viewport().height() // 2)
        center = c._viewport_to_data(mid, clip=False)
        k0 = c.view.transform().m11()
        before = _rows(dlg)
        _drag(dlg, _vp(dlg, *before[3]), _vp(dlg, *before[3], dx=12, dy=-9))
        _rerender(dlg)
        center2 = c._viewport_to_data(mid, clip=False)
        check("B: a redraw after an edit keeps the zoom",
              abs(c.view.transform().m11() - k0) < 0.02 * k0 and k0 > 1.2,
              f"{k0:.3f} -> {c.view.transform().m11():.3f}")
        check("B: ... and keeps the same part of the section in view",
              _near(center, center2, 2 * _pixel(dlg, mid)), f"{center} -> {center2}")
        c.fit()
        _settle()
        check("B: Fit re-frames the whole section", c.view.transform().m11() == 1.0)
        dlg._history.undo()
        _rerender(dlg)

        # C. Snap onto a piezometric-line vertex, exactly.
        before = _rows(dlg)
        tgt = _vp(dlg, *PIEZO_PT, dx=3, dy=-2)
        a = _vp(dlg, *before[1])
        _mouse(dlg, "move", a)
        _mouse(dlg, "press", a)
        _mouse(dlg, "move", tgt, held=True)
        marks = ve.overlay.marks()
        _mouse(dlg, "release", tgt)
        check("C: a square (point) marker marks the snap target during the drag",
              marks["snap"] == ("point", PIEZO_PT) and marks["dot"] == PIEZO_PT,
              str(marks["snap"]))
        check("C: the dropped vertex takes the other input's vertex exactly",
              _rows(dlg)[1] == PIEZO_PT
              and dlg.table.table.item(1, 0).text() == "24.1235"
              and dlg.result_lines()[0]["coords"][1] == PIEZO_PT)
        _rerender(dlg)

        # C. Lines: onto the middle of the piezometric line's second segment.
        a_, b_ = PIEZO_PT, PIEZO_LINE[2]
        mid_seg = ((a_[0] + b_[0]) / 2, (a_[1] + b_[1]) / 2)
        before = _rows(dlg)
        tgt = _vp(dlg, *mid_seg, dx=1, dy=-3)
        a = _vp(dlg, *before[3])
        _mouse(dlg, "move", a)
        _mouse(dlg, "press", a)
        _mouse(dlg, "move", tgt, held=True)
        kind = (ve.overlay.marks()["snap"] or (None,))[0]
        _mouse(dlg, "release", tgt)
        got = _rows(dlg)[3]
        check("C: a vertex dropped near another input's line lands exactly on it "
              "(diamond marker)",
              kind == "line" and _seg_dist(got, a_, b_) < 1e-9
              and _near(got, mid_seg, 3 * _pixel(dlg, tgt)),
              f"{got}, {_seg_dist(got, a_, b_):.2e} off the line, marker {kind}")
        _rerender(dlg)

        # C. Lines: onto where the piezometric line crosses the exit face.
        exit_a, exit_b = (30.8, 14.5), (38.0, 10.0)
        cross = _cross(a_, b_, exit_a, exit_b)
        before = _rows(dlg)
        _drag(dlg, _vp(dlg, *before[1]), _vp(dlg, *cross, dx=2, dy=2))
        got = _rows(dlg)[1]
        check("C: a vertex dropped near two crossing lines lands on the crossing",
              _near(got, cross, 1e-9), f"{got} vs {cross}")
        _rerender(dlg)

        # C. Option/Alt places freely; unticked Points and Lines place freely.
        before = _rows(dlg)
        tgt = _vp(dlg, 12.0, 20.0)
        _drag(dlg, _vp(dlg, *before[2]), _vp(dlg, *PIEZO_PT, dx=3, dy=3),
              mods=Qt.AltModifier)
        free = _rows(dlg)[2]
        px = _pixel(dlg, tgt)
        check("C: holding Option/Alt drops the vertex where the pointer is, unsnapped",
              free != PIEZO_PT and _near(free, PIEZO_PT, (TOL_PX + 2) * px)
              and _on_step(free[0], round_step(px)), repr(free))
        _rerender(dlg)
        ve.bar.snap_points.setChecked(False)
        ve.bar.snap_lines.setChecked(False)
        before = _rows(dlg)
        _drag(dlg, _vp(dlg, *before[3]), _vp(dlg, *PIEZO_PT, dx=-3, dy=2))
        check("C: with Points and Lines unticked the vertex is not snapped",
              _rows(dlg)[3] not in (PIEZO_PT, before[3]))
        ve.bar.snap_points.setChecked(True)
        ve.bar.snap_lines.setChecked(True)
        _rerender(dlg)

        # C. Grid.
        ve.bar.snap_grid.setChecked(True)
        g = ve.grid_step()
        before = _rows(dlg)
        tgt = _vp(dlg, 10.37, 20.62)
        a = _vp(dlg, *before[2])
        _mouse(dlg, "move", a)
        _mouse(dlg, "press", a)
        _mouse(dlg, "move", tgt, held=True)
        kind = (ve.overlay.marks()["snap"] or (None,))[0]
        _mouse(dlg, "release", tgt)
        got = _rows(dlg)[2]
        check("C: with Grid on a vertex dropped in open space lands on a grid node "
              "(cross marker)",
              kind == "grid" and _on_step(got[0], g) and _on_step(got[1], g)
              and _near(got, (10.37, 20.62), g), f"{got} on a {g:g} grid, {kind}")
        _rerender(dlg)
        before = _rows(dlg)
        _drag(dlg, _vp(dlg, *before[2]), _vp(dlg, *PIEZO_PT, dx=3, dy=-2))
        check("C: a vertex beats the grid (point snap first)",
              _rows(dlg)[2] == PIEZO_PT, repr(_rows(dlg)[2]))
        _rerender(dlg)

        # C. Grid dots: under the plot, present only with Grid on, thinned.
        pix = c._pixitem
        c.view.viewport().grab()
        check("C: with Grid on, grid dots are drawn under the plot",
              ve.grid.isVisible() and ve.grid.drawn_count > 0
              and ve.grid.zValue() < pix.zValue() and c._transparent,
              f"{ve.grid.drawn_count} dots, z {ve.grid.zValue()} vs {pix.zValue()}")
        ve.bar.grid_step.setCurrentIndex(0)          # 0.1, far finer than a pixel
        c.view.viewport().grab()
        check("C: a step too fine for the zoom is thinned (fewer, wider-spaced dots)",
              ve.grid.drawn_spacing is not None and ve.grid.drawn_spacing > 0.1
              and ve.grid.drawn_spacing * abs(c.scene_transform()[0][0, 0]) >= 6,
              f"drawn every {ve.grid.drawn_spacing}")
        ve.bar.snap_grid.setChecked(False)
        check("C: with Grid off, no dots", not ve.grid.isVisible())
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# D-F. Insert, shared vertices, delete, nudge
# --------------------------------------------------------------------------- #
def check_insert_shared_delete_nudge(tmp):
    from PySide6.QtCore import Qt
    from studio.vertex_edit import round_step
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    try:
        # D. Insert on an edge, then after the selected row.
        ve.bar.btn_add.click()
        before = _rows(dlg)
        n = len(before)
        a, b = before[2], before[3]                  # the crest
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        p = _vp(dlg, *mid, dy=3)
        _click(dlg, p)
        after = _rows(dlg)
        new = after[3] if len(after) == n + 1 else None
        check("D: a click near an edge inserts a point exactly on that edge",
              new is not None and after[2] == a and after[4] == b and new[1] == 14.5
              and _near(new, mid, 2 * _pixel(dlg, p)), f"{new} between {a} and {b}")
        check("D: the inserted point's row is selected", dlg.table.selected_row() == 3)
        _rerender(dlg)
        before = _rows(dlg)
        _click(dlg, _vp(dlg, *before[3]))
        check("D: in Add point a click on a vertex selects it and adds nothing",
              _rows(dlg) == before and dlg.table.selected_row() == 3)
        pts = [(10.0, 22.0), (14.0, 24.0)]
        for q in pts:
            _click(dlg, _vp(dlg, *q))
        after = _rows(dlg)
        check("D: clicks away from the edges insert after the selected row, in order",
              len(after) == len(before) + 2 and after[:4] == before[:4]
              and after[6:] == before[4:]
              and _near(after[4], pts[0], 2 * _pixel(dlg, _vp(dlg, *pts[0])))
              and _near(after[5], pts[1], 2 * _pixel(dlg, _vp(dlg, *pts[1])))
              and dlg.table.selected_row() == 5, str(after[3:7]))
        _key(dlg, Qt.Key_Backspace)
        _key(dlg, Qt.Key_Delete)
        check("D: Backspace and Delete take the two traced points back",
              _rows(dlg) == before and dlg.table.selected_row() == 3)
        _rerender(dlg)

        # E. An insert on an edge two polygons share goes into both.
        items = _items(dlg)
        a, b = (26.0, 10.0), (20.0, 10.0)            # polygon 1's closing edge
        k1 = items[1].index((20.0, 10.0))
        _click(dlg, _vp(dlg, 23.0, 10.0, dy=2))
        items2 = _items(dlg)
        new0 = items2[0][-1] if len(items2[0]) == len(items[0]) + 1 else None
        check("E: an insert on a shared edge goes into both polygons, at the same "
              "point, exactly on the edge",
              new0 is not None and new0[1] == 10.0 and 22.0 < new0[0] < 24.0
              and items2[1][k1 + 1] == new0 and len(items2[1]) == len(items[1]) + 1,
              f"{new0}; polygon 2 {items2[1]}")
        dlg._history.undo()
        ve.set_mode("select")
        _rerender(dlg)

        # E. A drag moves the point in every polygon that shares it.
        items = _items(dlg)
        r0 = items[0].index((20.0, 10.0))
        r1 = items[1].index((20.0, 10.0))
        _drag(dlg, _vp(dlg, 20.0, 10.0), _vp(dlg, 18.0, 12.0))
        items2 = _items(dlg)
        check("E: dragging a shared vertex moves it in both polygons, to one point",
              items2[0][r0] != (20.0, 10.0) and items2[0][r0] == items2[1][r1],
              f"{items2[0][r0]} / {items2[1][r1]}")
        _rerender(dlg)
        # Shift-drag: only the selected polygon's.
        items = _items(dlg)
        r0 = items[0].index((26.0, 10.0))
        _drag(dlg, _vp(dlg, 26.0, 10.0), _vp(dlg, 25.0, 6.0), mods=Qt.ShiftModifier)
        items2 = _items(dlg)
        check("E: Shift-drag moves the selected polygon's vertex alone",
              items2[0][r0] != (26.0, 10.0) and (26.0, 10.0) in items2[1]
              and (26.0, 10.0) in items2[2], str(items2[0][r0]))
        dlg._history.undo()
        dlg._history.undo()
        _rerender(dlg)

        # E. Delete removes the point from every polygon that keeps three points.
        items = _items(dlg)
        dlg.table.select_row(items[0].index((26.0, 10.0)))
        _key(dlg, Qt.Key_Delete)
        items2 = _items(dlg)
        check("E: Delete takes a shared vertex out of every polygon that shares it",
              all((26.0, 10.0) not in it for it in items2[:3])
              and [len(it) for it in items2[:3]] == [len(it) - 1 for it in items[:3]],
              f"{[len(it) for it in items]} -> {[len(it) for it in items2]}")
        dlg.table.select_row(items2[0].index((32.0, 10.0)))
        _key(dlg, Qt.Key_Delete)
        items3 = _items(dlg)
        check("E: a polygon the delete would leave with two points keeps its own",
              (32.0, 10.0) not in items3[0] and (32.0, 10.0) not in items3[3]
              and (32.0, 10.0) in items3[2] and len(items3[2]) == 3,
              f"polygon 3: {items3[2]}")
        dlg._history.undo()
        dlg._history.undo()
        _rerender(dlg)

        # F. Nudge.
        items = _items(dlg)
        g = ve.grid_step()
        r0 = items[0].index((20.0, 10.0))
        r1 = items[1].index((20.0, 10.0))
        dlg.table.select_row(r0)
        _key(dlg, Qt.Key_Right)
        _key(dlg, Qt.Key_Up, Qt.ShiftModifier)
        items2 = _items(dlg)
        want = (20.0 + g, 10.0 + 10 * g)
        check("F: the arrow keys move the selected vertex a grid step (Shift: ten), "
              "with its shared copy",
              items2[0][r0] == want and items2[1][r1] == want, f"{items2[0][r0]}")
        dlg._history.undo()
        check("F: consecutive nudges of one vertex are one undo step",
              _items(dlg) == items)
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# G-H. Undo / redo; self-crossing
# --------------------------------------------------------------------------- #
def check_undo_and_crossing(tmp):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtGui import QKeySequence
    from PySide6.QtWidgets import QPushButton
    sd, dlg = _poly_dialog(tmp)
    ve, hist = dlg._vertex_edit, dlg._history
    try:
        check("G: Undo and Redo start disabled (nothing done yet)",
              not ve.bar.btn_undo.isEnabled() and not ve.bar.btn_redo.isEnabled())
        start = dlg._capture()[0]

        def step(name, do):
            before = dlg._capture()[0]
            do()
            _settle(3)
            after = dlg._capture()[0]
            hist.undo()
            undone = dlg._capture()[0]
            hist.redo()
            redone = dlg._capture()[0]
            check(f"G: {name} is undone and redone",
                  after != before and undone == before and redone == after)

        rows = _rows(dlg)
        step("a drag", lambda: _drag(dlg, _vp(dlg, *rows[1]), _vp(dlg, *rows[1],
                                                                   dx=20, dy=-15)))
        check("G: the Undo button is live after an edit", ve.bar.btn_undo.isEnabled())

        def insert():
            ve.set_mode("add")
            a, b = _rows(dlg)[2], _rows(dlg)[3]
            _click(dlg, _vp(dlg, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, dy=2))
            ve.set_mode("select")
        step("an insert", insert)

        def delete():
            dlg.table.select_row(2)
            _key(dlg, Qt.Key_Delete)
        step("a delete", delete)
        step("a typed cell", lambda: dlg.table.table.item(0, 0).setText("19.5"))
        step("a Type change", lambda: dlg.type_combo.setCurrentIndex(3))
        dlg.type_combo.setCurrentIndex(0)
        step("a material change", lambda: dlg.mat_combo.setCurrentIndex(
            (dlg.mat_combo.currentIndex() + 1) % dlg.mat_combo.count()))

        def size():
            dlg.size_edit.setText("1")
            dlg.size_edit.setText("1.5")
        step("a Size typed (one step for the keystrokes)", size)
        step("an item removed", dlg._remove_line)

        add = next(b for b in dlg.findChildren(QPushButton)
                   if b.text() == "Add polygon")
        n_items = dlg.list.count()
        add.click()
        for q in [(4.0, 18.0), (12.0, 18.0), (12.0, 24.0)]:
            _click(dlg, _vp(dlg, *q))
        ve.set_mode("select")
        traced = dlg._capture()[0]
        for _ in range(4):
            hist.undo()
        check("G: a traced polygon (the item added, then each point) undoes step by "
              "step back to before it", dlg.list.count() == n_items)
        for _ in range(4):
            hist.redo()
        check("G: ... and redoes back to the traced polygon",
              dlg._capture()[0] == traced and dlg.list.count() == n_items + 1)

        # The platform's Undo and Redo keys (a window shortcut: the dialog has to
        # be the active window, as it is when someone is typing in it).
        from PySide6.QtGui import QShortcut
        from PySide6.QtTest import QTest
        from PySide6.QtWidgets import QApplication
        for _ in range(50):
            dlg.activateWindow()
            dlg.windowHandle().requestActivate()
            _settle(2)
            if QApplication.activeWindow() is dlg:
                break
        before = dlg._capture()[0]
        QTest.keySequence(dlg, QKeySequence(QKeySequence.Undo))
        _settle(3)
        undone = dlg._capture()[0]
        QTest.keySequence(dlg, QKeySequence(QKeySequence.Redo))
        _settle(3)
        keys = {sc.key().toString() for sc in dlg.findChildren(QShortcut)}
        want = {k.toString() for std in (QKeySequence.Undo, QKeySequence.Redo)
                for k in QKeySequence.keyBindings(std)}
        check("G: the platform's Undo and Redo keys undo and redo",
              undone != before and dlg._capture()[0] == before and want <= keys,
              f"active {QApplication.activeWindow()!r}; {sorted(keys)}")
        while hist.can_undo():
            hist.undo()
        check("G: undoing everything returns the dialog to how it opened",
              dlg._capture()[0] == start)
        _rerender(dlg)

        # H. Self-crossing: Shift-drag polygon 3's (32, 10) below its own base.
        dlg.list.setCurrentRow(2)
        _rerender(dlg)
        rows = _rows(dlg)
        r = rows.index((32.0, 10.0))
        a = _vp(dlg, 32.0, 10.0)
        tgt = _vp(dlg, 32.0, -5.0)
        _mouse(dlg, "move", a)
        _mouse(dlg, "press", a, Qt.ShiftModifier)
        _mouse(dlg, "move", tgt + QPoint(0, -1), Qt.ShiftModifier, held=True)
        _mouse(dlg, "move", tgt, Qt.ShiftModifier, held=True)
        live = ve.overlay.marks()["bad"]
        _mouse(dlg, "release", tgt, Qt.ShiftModifier)
        _rerender(dlg)
        ax = dlg._preview.canvas._main_axes()
        red = [ln for ln in ax.get_lines() if ln.get_gid() == "self_crossing"]
        check("H: a ring dragged into a bow-tie is drawn red, live and after the "
              "redraw", live and len(red) == 1, f"live {live}, {len(red)} red rings")
        edited = dlg._capture()[0]
        with _warnings() as said:
            dlg.accept()
        check("H: OK refuses it with a message naming the polygon",
              said and "Polygon 3 crosses itself" in said[0], str(said[:1]))
        check("H: ... the dialog stays open with the edit kept",
              dlg.isVisible() and dlg.result() == 0 and dlg._capture()[0] == edited
              and dlg.list.currentRow() == 2)
        hist.undo()
        with _warnings() as said:
            dlg.accept()
        check("H: after Undo, OK goes through", not said and dlg.result() == 1)
    finally:
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# I. A new polygon traced by clicks, saved by OK
# --------------------------------------------------------------------------- #
def check_trace_new_polygon(tmp):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import PolygonEditor
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    try:
        n_items, n_polys = dlg.list.count(), len(sd["polygons"])
        next(b for b in dlg.findChildren(QPushButton)
             if b.text() == "Add polygon").click()
        _settle()
        check("I: Add polygon makes an empty item and switches to Add point",
              dlg.list.count() == n_items + 1 and _rows(dlg) == []
              and ve.mode == "add" and ve.bar.btn_add.isChecked())
        ring = [(4.0, 18.0), (12.0, 18.0), (12.0, 24.0), (4.0, 24.0)]
        for q in ring:
            _click(dlg, _vp(dlg, *q))
        traced = _rows(dlg)
        check("I: four clicks trace a four-point ring, in click order",
              len(traced) == 4 and all(_near(t, q, 2 * _pixel(dlg, _vp(dlg, *q)))
                                       for t, q in zip(traced, ring)), str(traced))
        last = _vp(dlg, 2.0, 21.0)
        _click(dlg, last)
        _mouse(dlg, "dbl", last)
        _mouse(dlg, "release", last)
        check("I: a double-click places its point and returns to Select",
              ve.mode == "select" and len(_rows(dlg)) == 5)
        ve.set_mode("add")
        _key(dlg, Qt.Key_Return)
        check("I: Enter in Add point returns to Select and does not close the dialog",
              ve.mode == "select" and dlg.isVisible() and dlg.result() == 0)
        traced = _rows(dlg)
        dlg.accept()
        PolygonEditor().apply(sd, dlg)
        saved = list(sd["polygons"][-1]["polygon"].exterior.coords)[:-1]
        check("I: OK saves the traced polygon into the model",
              len(sd["polygons"]) == n_polys + 1
              and [tuple(map(float, c)) for c in saved] == traced)
    finally:
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# J. Profile lines
# --------------------------------------------------------------------------- #
def check_profile(tmp):
    from PySide6.QtCore import Qt
    from studio.editors import ProfileEditor
    sd = _load(PROFILE_FILE, tmp)
    dlg = _open(ProfileEditor().build(sd, None))
    try:
        check("J: profile line 1 is (0, 0), (30, 10), (50, 10)",
              _rows(dlg) == [(0.0, 0.0), (30.0, 10.0), (50.0, 10.0)], str(_rows(dlg)))
        _drag(dlg, _vp(dlg, 30.0, 10.0), _vp(dlg, 56.0, 12.0))
        moved = _rows(dlg)[1]
        check("J: dragged right of its next point, x is held at that point's x",
              moved[0] == 50.0 and abs(moved[1] - 12.0) < 0.5, repr(moved))
        _rerender(dlg)
        _drag(dlg, _vp(dlg, *moved), _vp(dlg, -20.0, -2.0, dx=2, dy=1))
        moved = _rows(dlg)[1]
        check("J: a snap target left of the previous point is passed over; x is held "
              "at the previous point's x", moved[0] == 0.0, repr(moved))
        dlg._history.undo()
        dlg._history.undo()
        g = dlg._vertex_edit.grid_step()
        dlg.table.select_row(1)
        for _ in range(3):
            _key(dlg, Qt.Key_Right, Qt.ShiftModifier)
        check("J: Shift-Right nudges stop at the next point's x",
              _rows(dlg)[1] == (50.0, 10.0) and 30.0 + 10 * g <= 50.0, str(_rows(dlg)))
        dlg._history.undo()
        dlg.table.select_row(0)
        dlg._vertex_edit.set_mode("add")
        _click(dlg, _vp(dlg, 40.0, 4.0))
        rows = _rows(dlg)
        check("J: a point inserted after row 1 is held between rows 1 and 2's x",
              len(rows) == 4 and rows[1][0] == 30.0, str(rows))
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# K. Piezometric lines
# --------------------------------------------------------------------------- #
def _piezo_rows(dlg, tab):
    return [(r["x"], r["y"]) for r in dlg.result_rows(tab)]


def check_piezo(tmp):
    from PySide6.QtCore import Qt
    from studio.editors import PiezoEditor
    sd = _load(PROFILE_FILE, tmp)
    dlg = _open(PiezoEditor().build(sd, None))
    ve = dlg._vertex_edit
    try:
        check("K: the Piezometric lines editor has the vertex tools and an undo "
              "history", ve is not None and dlg._history is not None
              and ve.bar.btn_undo is not None)
        ve.set_mode("add")
        _click(dlg, _vp(dlg, 15.0, -2.0, dy=2))
        line = _piezo_rows(dlg, 0)
        check("K: a click on line 1 inserts a point exactly on it",
              len(line) == 3 and line[1][1] == -2.0 and 13 < line[1][0] < 17, str(line))
        ve.set_mode("select")
        _rerender(dlg)
        _drag(dlg, _vp(dlg, *line[1]), _vp(dlg, 62.0, 0.0))
        check("K: a point is held between its neighbors' x",
              _piezo_rows(dlg, 0)[1][0] == 50.0, str(_piezo_rows(dlg, 0)))
        dlg._history.undo()
        check("K: undo puts it back", _piezo_rows(dlg, 0) == line)
        _rerender(dlg)

        # Line 2, traced right to left, snapping to line 1's end.
        dlg._tabs.setCurrentIndex(1)
        _rerender(dlg)
        ve.set_mode("add")
        _click(dlg, _vp(dlg, 50.0, -2.0, dx=2, dy=-2))
        first = _piezo_rows(dlg, 1)
        check("K: line 1's points are snap targets while line 2 is edited",
              first == [(50.0, -2.0)], str(first))
        _click(dlg, _vp(dlg, 10.0, 6.0))
        _click(dlg, _vp(dlg, 30.0, 4.0))
        line2 = _piezo_rows(dlg, 1)
        check("K: a line traced right to left is held right to left (a later point "
              "is kept at or left of the one before it)",
              len(line2) == 3 and line2[2][0] <= line2[1][0] < line2[0][0], str(line2))
        check("K: line 1 is left alone", _piezo_rows(dlg, 0) == line)
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# L. Non-circular surface
# --------------------------------------------------------------------------- #
def check_noncirc(tmp):
    from studio.editors import NonCircEditor
    sd = _load(NONCIRC_FILE, tmp)
    dlg = _open(NonCircEditor().build(sd, None))
    ve = dlg._vertex_edit
    try:
        rows = dlg.result_rows()
        moves = [r.get("Movement") for r in rows]
        pts = [(r["X"], r["Y"]) for r in rows]
        check("L: the Non-circular surface editor has the vertex tools",
              ve is not None and dlg._history is not None)
        ve.set_mode("add")
        a, b = pts[1], pts[2]
        _click(dlg, _vp(dlg, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, dy=2))
        rows2 = dlg.result_rows()
        check("L: an inserted point takes the sheet's default Movement (blank)",
              len(rows2) == 5 and rows2[2].get("Movement") is None
              and rows2[2]["Y"] == -5.8, str(rows2[2]))
        check("L: the other points keep their Movement",
              [r.get("Movement") for r in rows2[:2] + rows2[3:]] == moves)
        ve.set_mode("select")
        _rerender(dlg)
        p = (rows2[2]["X"], rows2[2]["Y"])
        _drag(dlg, _vp(dlg, *p), _vp(dlg, 34.0, -8.0))
        check("L: a point is held between its neighbors' x (the search moves each "
              "point there)", dlg.result_rows()[2]["X"] == 30.0,
              str(dlg.result_rows()[2]))
        dlg._history.undo()
        dlg._history.undo()
        check("L: undo takes back the drag and the insert",
              [(r["X"], r["Y"]) for r in dlg.result_rows()] == pts
              and [r.get("Movement") for r in dlg.result_rows()] == moves)
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# M-N. Cancel; pan
# --------------------------------------------------------------------------- #
def _geometry_snapshot(sd):
    keys = ("polygons", "ssr_zones", "refine_zones", "joint_zones", "profile_lines",
            "ground_surface", "domain_polygon", "piezo_line", "max_depth")
    out = {}
    for k in keys:
        v = sd.get(k)
        if k == "polygons":
            v = [(list(p["polygon"].exterior.coords), p.get("mat_id"), p.get("size"))
                 for p in v or []]
        elif hasattr(v, "wkt"):
            v = v.wkt
        out[k] = copy.deepcopy(v)
    return out


def check_cancel_and_pan(tmp):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtWidgets import QPushButton
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    before = _geometry_snapshot(sd)
    try:
        rows = _rows(dlg)
        _drag(dlg, _vp(dlg, 20.0, 10.0), _vp(dlg, *PIEZO_PT, dx=2))     # shared
        _rerender(dlg)
        ve.set_mode("add")
        _click(dlg, _vp(dlg, 10.0, 20.0))
        _key(dlg, Qt.Key_Delete)
        dlg.type_combo.setCurrentIndex(2)
        next(b for b in dlg.findChildren(QPushButton)
             if b.text() == "Add polygon").click()
        for q in [(4.0, 18.0), (12.0, 18.0), (12.0, 24.0)]:
            _click(dlg, _vp(dlg, *q))
        edited = dlg.result_lines()
        check("M: the dialog really holds edits before Cancel",
              len(edited) == len(sd["polygons"]) + 1
              and edited[1]["coords"][1] == PIEZO_PT)
        dlg.reject()
        check("M: Cancel leaves the model's geometry exactly as it was",
              _geometry_snapshot(sd) == before)
    finally:
        dlg.deleteLater()

    sd, dlg = _poly_dialog(tmp)
    c = dlg._preview.canvas
    try:
        c.zoom_in()
        c.zoom_in()
        _settle()
        hb, vb = c.view.horizontalScrollBar(), c.view.verticalScrollBar()
        h0 = (hb.value(), vb.value())
        before = _rows(dlg)
        a = _vp(dlg, 10.0, 20.0)
        _drag(dlg, a, a + QPoint(-60, -40))
        check("N: dragging empty space pans a zoomed view",
              (hb.value(), vb.value()) != h0 and _rows(dlg) == before)
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_other_preview_keeps_zoom(tmp):
    """Every preview pane keeps the zoom across an edit, not only the four with
    vertex tools: the line loads editor's, after a typed cell."""
    from studio.editors import CATEGORY_EDITORS
    sd = _load(PROFILE_FILE, tmp)
    sd["line_loads"] = [{"x": 30.0, "y": 10.0, "P": 10.0, "angle": -90.0}]
    dlg = _open(CATEGORY_EDITORS["line_loads"].build(sd, None))
    c = dlg._preview.canvas
    try:
        c.zoom_in()
        _settle()
        k0 = c.view.transform().m11()
        dlg._editable.table.item(0, 0).setText("31")
        _rerender(dlg)
        check("B: another editor's preview (line loads) keeps the zoom after an edit",
              k0 > 1.1 and abs(c.view.transform().m11() - k0) < 0.02 * k0,
              f"{k0:.3f} -> {c.view.transform().m11():.3f}")
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# O. Size (child processes on configured screens, each with its own settings)
# --------------------------------------------------------------------------- #
SCREENS = ((1920, 1080), (3440, 1440))


def _size_leg(ini):
    """In a child process whose offscreen screen is the configured size: open each
    editor with a preview and report its size against the screen; then remember
    and restore one."""
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication
    import studio.editors as ed
    from studio.network_dialog import BuildNetworkDialog
    out = {"dialogs": []}
    avail = QApplication.primaryScreen().availableGeometry()
    out["screen"] = [avail.width(), avail.height()]
    tmp = tempfile.mkdtemp()
    try:
        poly = _load(POLY_FILE, tmp)
        prof = _load(PROFILE_FILE, tmp)
        nonc = _load(NONCIRC_FILE, tmp)
        rein = _load(os.path.join(_REPO, "docs", "fem", "files",
                                  "xslope_reinforce_fem.xlsx"), tmp)
        E = ed.CATEGORY_EDITORS
        builds = [("Polygons", lambda: ed.PolygonEditor().build(poly, None), "_splitter"),
                  ("Profile lines", lambda: ed.ProfileEditor().build(prof, None), "_splitter"),
                  ("Piezometric lines", lambda: E["piezo"].build(prof, None), "_split"),
                  ("Non-circular surface", lambda: E["non_circ"].build(nonc, None), "_split"),
                  ("Starting circles", lambda: E["circles"].build(prof, None), None),
                  ("Line loads", lambda: E["line_loads"].build(prof, None), "_split"),
                  ("Reinforcement", lambda: E["reinforce"].build(rein, None), None),
                  ("Piles", lambda: E["piles"].build(rein, None), None),
                  ("Joints", lambda: E["joints"].build(rein, None), None),
                  ("Distributed loads", lambda: E["dloads"].build(rein, None), None),
                  ("Seep BC", lambda: E["seep_bc"].build(poly, None), None),
                  ("Transient seepage", lambda: E["transient"].build(poly, None), "_split"),
                  ("Build joint network", lambda: BuildNetworkDialog(rein, []), "_split")]
        for name, build, split_attr in builds:
            dlg = build()
            dlg.show()
            _settle(15)
            rec = {"name": name, "w": dlg.width(), "h": dlg.height()}
            if split_attr is not None:
                rec["sizes"] = getattr(dlg, split_attr).sizes()
            out["dialogs"].append(rec)
            dlg.reject()
            dlg.deleteLater()
        plain = ed.TableEditorDialog("Plain", [ed.Field("x", "x"), ed.Field("y", "y")],
                                     [{"x": 1.0, "y": 2.0}], ed._new_pt)
        out["plain"] = [plain.width(), plain.height()]

        # Remembered: a size and splitter left by the user come back; untouched
        # dialogs (all of the above) wrote nothing.
        store = QSettings(ini, QSettings.IniFormat)
        out["untouched_keys"] = [k for k in store.allKeys()
                                 if k.startswith("editor_geometry")]
        dlg = ed.PolygonEditor().build(poly, None)
        dlg.show()
        _settle(15)
        dlg.resize(1234, 777)
        sp = dlg._splitter
        sizes = sp.sizes()
        want = [sizes[0] + 40, sizes[1] + 60, max(50, sizes[2] - 100)]
        sp.setSizes(want)
        sp.splitterMoved.emit(want[0], 1)
        _settle(5)
        left = (dlg.width(), dlg.height(), sp.sizes())
        dlg.reject()
        dlg.deleteLater()
        dlg = ed.PolygonEditor().build(poly, None)
        dlg.show()
        _settle(15)
        out["remembered"] = {"left": [left[0], left[1], left[2]],
                             "back": [dlg.width(), dlg.height(), dlg._splitter.sizes()]}
        dlg.reject()
        dlg.deleteLater()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return out


def check_default_size():
    old = {"Reinforcement": (1200, 620), "Piles": (1200, 620), "Joints": (1200, 620)}
    for width, height in SCREENS:
        tag = f"{width}x{height}"
        with tempfile.TemporaryDirectory() as tmp:
            cfg = os.path.join(tmp, "screen.json")
            with open(cfg, "w") as fh:
                json.dump({"screens": [{"name": "check", "x": 0, "y": 0,
                                        "width": width, "height": height,
                                        "logicalDpi": 96, "logicalBaseDpi": 96,
                                        "dpr": 1}]}, fh)
            env = dict(os.environ, QT_QPA_PLATFORM=f"offscreen:configfile={cfg}",
                       MPLBACKEND="Agg", PYTHONPATH=_REPO)
            proc = subprocess.run([sys.executable, os.path.abspath(__file__),
                                   "--size-leg", os.path.join(tmp, "s.ini")],
                                  env=env, capture_output=True, text=True, cwd=_REPO)
        line = next((ln for ln in proc.stdout.splitlines()
                     if ln.startswith("SIZE-LEG ")), None)
        if line is None:
            check(f"O: the {tag} size leg ran", False,
                  (proc.stdout[-300:] + proc.stderr[-900:]).strip())
            continue
        res = json.loads(line[len("SIZE-LEG "):])
        aw, ah = res["screen"]
        check(f"O: the {tag} leg ran on a {tag} screen", [aw, ah] == [width, height])
        ew, eh = min(1600, int(0.75 * aw)), min(1000, int(0.75 * ah))
        for d in res["dialogs"]:
            ow, oh = old.get(d["name"], (0, 0))
            want_w, want_h = max(ew, ow), max(eh, oh)
            if d["name"] in ("Starting circles", "Build joint network"):
                # Sized from their content first (the circles' rows and a readable
                # preview; the network dialog's preview as wide as the section's
                # aspect asks, up to 90% of the screen), which is the old size the
                # editors' size never goes under.
                ok = (d["w"] >= want_w and d["h"] >= want_h and d["h"] <= ah
                      and d["w"] <= max(want_w, int(0.9 * aw)))
            else:
                ok = (d["w"], d["h"]) == (want_w, want_h)
            check(f"O ({tag}): {d['name']} opens at min(1600 x 1000, 75% of the "
                  f"screen), never under its old size", ok,
                  f"{d['w']} x {d['h']}, want {want_w} x {want_h}")
            if "sizes" in d:
                check(f"O ({tag}): {d['name']}'s preview takes the extra width",
                      d["sizes"][-1] == max(d["sizes"]), str(d["sizes"]))
        check(f"O ({tag}): a table editor without a preview keeps its size",
              res["plain"] == [min(1200, 160 + 110 * 2), 460], str(res["plain"]))
        check(f"O ({tag}): dialogs opened and closed untouched remember nothing",
              res["untouched_keys"] == [], str(res["untouched_keys"]))
        rem = res["remembered"]
        check(f"O ({tag}): the size and splitter the user left are restored",
              rem["back"] == rem["left"], f"left {rem['left']}, back {rem['back']}")


# --------------------------------------------------------------------------- #
@studio_settings.isolated
def run():
    """Every check; returns the list of failures (empty = pass)."""
    del FAILURES[:]
    try:
        import PySide6                                   # noqa: F401
    except ImportError:
        print("  [SKIP] PySide6 is not installed")
        return []
    import matplotlib
    matplotlib.use("Agg")
    _app()
    tmp = tempfile.mkdtemp()
    # A settings file of this check's own, so the sizes these legs leave are not
    # read by the next check in the same worker.
    with studio_settings.redirected(path=os.path.join(tmp, "vertex_edit.ini")):
        try:
            for fn in (check_select_move_snap, check_insert_shared_delete_nudge,
                       check_undo_and_crossing, check_trace_new_polygon,
                       check_profile, check_piezo, check_noncirc,
                       check_cancel_and_pan, check_other_preview_keeps_zoom):
                try:
                    fn(tmp)
                except Exception as exc:
                    import traceback
                    traceback.print_exc()
                    check(f"{fn.__name__} ran", False, repr(exc))
            try:
                check_default_size()
            except Exception as exc:
                import traceback
                traceback.print_exc()
                check("check_default_size ran", False, repr(exc))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    return list(FAILURES)


def main():
    if "--size-leg" in sys.argv:
        import matplotlib
        matplotlib.use("Agg")
        _app()
        ini = sys.argv[sys.argv.index("--size-leg") + 1]
        with studio_settings.redirected(path=ini):
            res = _size_leg(ini)
        print("SIZE-LEG " + json.dumps(res))
        return
    print("Vertex editing in the input editors' previews:")
    run()
    if FAILURES:
        print(f"\n{len(FAILURES)} FAILURE(S):")
        for name in FAILURES:
            print(f"  - {name}")
        raise SystemExit(1)
    print("\nAll vertex editing checks passed.")


if __name__ == "__main__":
    main()
