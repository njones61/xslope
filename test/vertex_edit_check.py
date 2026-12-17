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
  C. SNAP. Points: exactly onto another item's vertex (digits no cell shows), a
     square marker. Lines: exactly onto another item's segment, and onto the
     crossing of two segments, a diamond. Grid: onto the grid node, a cross, and
     points take priority over it. Option/Alt and unticked snaps place freely.
     Grid dots are drawn under the plot when Grid is on, thinned when the step is
     too fine for the zoom, and absent when it is off.
  D. INSERT (one tool, no modes). Hovering an edge of the selected polygon lights
     it and shows a + at the snapped point; a click there inserts the point and
     keeps it (exactly at the +, selected); press-and-drag inserts one and moves
     it, and one undo step takes it back; a click on the polygon's own vertex only
     selects it; Cmd-click (Ctrl-click) away from the edges adds points after the
     selected one, in order, and a plain click there adds nothing.
  E. SHARED VERTICES. A drag moves the point in every polygon that shares it, and
     Shift-drag only the selected polygon's; an insert on a shared edge goes into
     both polygons' edges; Delete removes the vertex from the selected polygon
     only (the polygons sharing it keep theirs), Backspace on a traced point that
     snapped onto another polygon's vertex leaves that polygon alone, and undo
     restores the deleted vertex.
  F. NUDGE. Arrow keys move the selected vertex (and its shared copies) one grid
     step, Shift ten; consecutive nudges are one undo step; a profile line's point
     stops at its neighbor's x.
  G. UNDO / REDO. Every kind of change: a drag, an insert, a delete, a traced
     polygon, a typed cell, Type, material and Size changes, an item added and an
     item removed — undone and redone, and by the platform's Undo key.
  H. SELF-CROSSING. A ring dragged into a bow-tie is drawn red (live during the
     drag and in the redrawn preview); OK refuses it, naming the polygon, with the
     dialog open and the edit kept; after Undo, OK goes through.
  I. DRAW. Add polygon makes a new polygon and starts drawing it (the caption
     says how); clicks place points; a double-click or Enter finishes without
     closing the dialog, leaving no point selected; Esc cancels and removes the new polygon, and Undo puts it
     back; OK saves the drawn ring.
  J. PROFILE LINES. A point is held between its neighbors' x; a snap target
     outside that range is passed over; Cmd-click past the selected end vertex
     extends the line, and a later point left of the new end is held at it.
  K. PIEZOMETRIC LINES. The active tab's line is edited; the empty line 2 starts
     drawing when its tab is chosen; the other line is a snap target; a line runs
     one way in x, either way (a line drawn right to left is held right to left);
     Esc takes the points drawn away and Undo puts them back.
  L. NON-CIRCULAR SURFACE. A blank Movement's wording ("Free (blank)") fits its
     column and the table pane in full. A point inserted between the ends is written
     Free (Norm 1067b) and leaves the other points' types alone; a point is held between its
     neighbors' x; undo.
  M. CANCEL. Edits of every kind, then Cancel: the model is exactly as it was.
  N. PAN. Dragging empty space still pans a zoomed view.
  O. SIZE. On a 1920x1080 and a 3440x1440 screen (child processes), every input
     editor with a preview opens at min(1600 x 1000, 75% of the usable screen),
     never smaller than its old size, with the preview its widest pane (Starting
     circles at the height its content asks for, Line loads at that or the
     circles' height, whichever is more; Norm), and at
     1600 px the four editors show the whole toolbar row; one with no preview
     keeps its size. A size and splitter the user leaves are remembered per editor
     and restored; a dialog closed untouched writes nothing.
  P. THE TOOLBAR. One row in all four editors, at 1600 px and at the dialog's
     minimum width: every control's top within 2 px and the same height, nothing
     cut off, the preview's own Fit / zoom / hand tools in it (the canvas's row
     gone, and holding none of them even in a dialog never shown), no Save…
     button (Save image… is the plot's right-click menu: test/plot_tools_check.py),
     the snap group folded into Snap ▾ at the minimum.
  R. THE COORDINATE BOX. Over the preview, a box in the lower-left of the visible
     plot shows the model coordinates under the pointer, at the default zoom and
     zoomed in; zoomed in it sits in the viewport's corner and stays there through
     a pan, moving to the lower-right while the pointer is inside it; it shows the
     snapped point exactly, with the snap's marker; it hides when the pointer
     leaves; an editor preview without the vertex tools has it too; the toolbar
     has no readout.
  T. SHIFT LOCKS THE ANGLE while drawing: a 40° pointer direction from the last
     point gives exactly 45°, an 8° one exactly 0°, as far along as the pointer's
     projection, and the rubber band and the coordinate box show the locked point
     first; a locked direction crossing another line shown near the pointer
     snaps to the crossing; Cmd-click extension with Shift does the same; a vertex
     dragged with Shift is not locked (Shift there detaches). (8° is past the 7.5°
     half-way mark and rounds to 15°, so 5° is the case checked for 0°.)
  AD. LINING UP (part of Points). A new profile line's first point 3 px right of
     the vertex at x = 0 takes x = 0 exactly and the pointer's y, with a dashed
     green guide from that vertex (drawn on screen) and the square in the
     coordinate box; lined up both ways, the guides' crossing; near a line, where
     the guide crosses it; Grid on, the free coordinate on the grid; Option or
     Points off, none; with Shift's lock, where the locked direction crosses the
     guide; a dragged vertex lines up; the + on the selected line's edge goes
     where the guide crosses it, and the click inserts exactly there.
  AE. ONLY WHAT IS SHOWN. The profile-line and non-circular editors do not snap
     to the piezometric line or line up with its ends (they do not draw it); the
     non-circular and piezometric-line editors snap to the profile lines and the
     max-depth line (they draw them); zoomed in, a vertex out of view is not
     lined up with.
  AF. ZOOM BUTTONS. Zoom in (three clicks) and out keep the middle of the view
     within 3 px, the first click included: just opened, and after the preview's
     splitter is moved.
  AG. OVERLAYS IN A PROFILE-LINE MODEL. The Inputs list says "Polygons (overlay)"
     with the overlay count (no SSR zones row); the polygon editor offers only the
     overlay Types, starts a new polygon as one, snaps it to the profile lines
     drawn under it; OK writes the zone and leaves the profile lines and their
     zones alone; save and reload keep it; a click on it in the main plot opens
     it; a polygon-based model's editor is unchanged. One "Polygons" row counts a
     polygon model's zones and overlays together (no SSR zones row), with Profile
     lines greyed and its tooltip saying why; with no material zones yet and an
     overlay only, both rows open.
  AI. AXIS LABELS. Every editor preview of the section (Starting circles,
     Non-circular surface, Piezometric lines, Distributed loads, Seepage
     boundaries, Piles, Reinforcement, Joints, Line loads, Profile lines,
     Polygons, Build joint network) labels its axes "x (ft)" and "y (ft)" in an
     imperial model and plain "x" and "y" in a model that declares no units.
  AH. SELECT NO POINT. In the Polygons, Piezometric lines and Non-circular
     surface editors, a click on empty space leaves no point selected (no table
     row, no marker), and Delete then removes the whole polygon (Norm 1027a),
     which Undo puts back; in the Polygons editor a
     click inside a polygon away from its points and edges selects that polygon
     and no point.
  U. EMPTY STARTS. Drawing a new polygon or profile line, an empty piezometric
     line on either tab, or an empty non-circular surface places nothing until
     the first click (one blank row, no rubber band), then exactly one point where the
     marker showed; OK on an untouched empty item, or with a row added by Add row
     and left blank, writes no point (never (0, 0)); a blank row is no point in the
     preview and anchors no rubber band; a line that turns back across a blank
     row is still refused on OK.
  V. TAKE BACK. Backspace while drawing (piezometric line, non-circular surface,
     new polygon) takes back the last point placed — not the selected one — and
     drawing goes on from the point before it, or, with none left, waits for a
     first click with the item's one blank row; Undo while drawing takes back the last click the same way; a
     line emptied by Delete after drawing ended starts drawing again.
  W. CLICK OR DRAG. The threshold is the platform's drag distance: a click with
     6 px of jitter places a point while drawing, inserts at the +, and selects a
     vertex without moving it; with the hand on, a 6 px wobble does not pan and a
     20 px drag does.
  X. THE HAND. Every editor preview has a hand button after the zoom box (not the
     main window, where a drag still pans); off, a drag on empty space does not
     pan; on, a drag pans and the editing gestures are inert (no +, no vertex
     drag, no point placed) while the coordinate box still reads; Esc leaves it
     and does not cancel a drawing; Space held pans mid-drawing and drawing goes on
     after; the hand and the zoom box are exclusive; starting to draw keeps the
     zoom.
  Y. EVERY POINT TABLE. Line loads, piles, joints, reinforcement, circles (table
     and list views), distributed loads (both sets) and seepage boundaries: Add
     row opens a row with blank coordinates (the other cells at their defaults),
     it is not drawn, and OK with it blank or half typed writes nothing extra; a
     circle center with no size is kept unsized; a paste still grows a table.
  Z. CURSOR. With the hand off the cursor is never the hand: the arrow idle and
     after every way a drawing ends (Enter, double-click, the first point, Esc,
     Undo), the move cursor on a vertex, the cross on the + and while drawing and
     with the zoom box; the hand on: open, closed while dragging; Space held: open,
     let go mid-drawing: the cross; at Fit and zoomed in.
  AA. PAN AT FIT. A 50 px hand drag at Fit moves the picture 50 px (editor
     preview and main window), the coordinate box follows the plot's corner, Save
     writes the same image, and Fit restores the framing.
  AB. THE FIGURE FILLS ITS PANE. Four editing dialogs (two opening mid-drawing)
     and two other previews, at 1600x1000, resized larger and smaller, and at a
     remembered size: the figure is drawn to the viewport; zoomed then resized,
     the middle of the view and the scale are kept.
  AC. LEFT PANES. The Piezometric dialog's tab labels in full (no scroll arrows)
     at its opening size and after its pane was dragged narrow; on the default
     screen and the 3440x1440 one.
  AJ. GENERATE ENDS DRAWING. An empty non-circular surface opens drawing;
     Generate fills the table and ends it, so a click after it adds no point.
  AK. LINES ON THE GRID. With Grid on, a point snapped onto a line has its
     coordinate along the line on the grid and stays exactly on the line (a
     click near (10, -4) on the y = -4 line writes (10, -4); on a sloping line, x
     on the grid and y on the line); the + on the selected line's edge the same.
  AL. TYPING ENDS DRAWING (Norm 1023a). A block pasted into a new polygon's
     table ends its drawing, so a click on the preview adds no point and Esc
     removes nothing; a new profile line's drawing ends at the first typed cell
     (Add row leaves it on), and Tab still carries the typing along the row.
  AM. TWO-POINT LINES. Reinforcement, piles and joints, in the table view and the
     list view: Add starts drawing the new row (the caption says how); the first
     click places one end and a double-click does not end it there; while the
     second end is placed the coordinate box shows the length and angle; the
     second click places it and drawing ends. Esc after one click takes the new
     row away. A dragged end moves alone; Shift-dragged, its direction from the
     other end is a multiple of 15 degrees; the middle dragged moves the line
     whole, its length and angle kept; Undo takes a drag back. A click on an end
     selects it (its x and y cells in the table, its fields tinted in the list);
     Delete on an end removes the whole line (a line cannot lose one end) and Undo
     puts it back; the toolbar has no Delete button. Typing a cell ends a drawing.
     OK saves the ends drawn.
  AN. LINE LOADS. Add row starts drawing; one click above the ground places the
     load on the ground surface and ends drawing; a dragged load stays on the
     ground; the arrow keys move it along the ground.
  AO. SEEPAGE BOUNDARIES. Add boundary starts drawing (the caption says to click
     along the outline); a click lands on the outline; the rubber band follows the
     outline round its corners; a click farther along adds the corners between, the
     shorter way round, and a click partway takes the long way; Backspace takes
     back a click with its corners; Esc removes a new boundary; a double-click
     makes one point; a point on a vertical side lands on it. A dragged end slides
     along the outline with the corners following, and stops short of its anchor;
     a corner between the ends is selected, not moved, and Delete leaves it; Delete
     removes an end; Cmd-click extends from either end. A click on another
     boundary's point selects it and its row. Undo covers drags, Type and value.
  AP. DISTRIBUTED LOADS. Drawn along the ground left to right whichever way it is
     clicked; a click between the ends adds nothing; Backspace takes back a click;
     a slid end keeps its stress and the corners it still passes keep theirs, a
     corner newly passed is interpolated, a corner left goes; ends stop short of
     their anchors; Delete takes an end; Cmd-click past an end extends it with the
     end's stress; set 2's tab draws set 2's load.
  AQ. DELETE A WHOLE ITEM. With an item selected and none of its points, Delete
     or Backspace on the preview removes the item (Seep BC, distributed loads,
     polygons) and Undo puts it back; a line load goes on Delete whichever is
     selected; a piezometric line is not removed, and its tooltip offers no such
     delete.
  AR. A NEW ITEM'S BLANK ROW. Add polygon, Add line, Add boundary and Add load
     give the new item one blank row with the cursor in it; a block pasted there
     fills it and the rows after, ending the drawing; the first click on the
     preview fills it; an empty piezometric line or non-circular surface opens
     with one. While drawing, Esc from the table takes the new item away and Enter
     from the list finishes, the dialog staying open.
  AS. UNDO A DRAWN ITEM WHOLE (Norm 1037a). In every editor that draws (polygons,
     seep boundaries, distributed loads, two-point lines, line loads, an empty
     piezometric line), once a drawing ends one Undo takes the item away whole,
     Add included, and Redo puts it back whole; while drawing, Undo takes back the
     last click and drawing goes on; after Esc, Undo brings the drawn item back
     whole and the next Undo takes it away; a paste that ends a drawing is its own
     step after the drawing's one.
  AT. STARTING CIRCLES. Add circle starts drawing one center first (Norm 1045a):
     the first click is the center, the circle grows from it with the pointer
     (failure arc, dashed radius, R and the Option in the box), and the second
     click sets the size by its snap: a sloping line gives a Radius circle, a
     vertex an Intercept circle through it, a horizontal line a Depth circle
     tangent to it. The center and an Intercept circle's point drag, each Option
     keeping its quantity; a center dragged below a Depth circle's line stays put.
     Delete removes the circle, one Undo takes a drawn one away whole, and OK saves
     R and Depth as the Option says.
  AU. DRAWING TIPS (Norm 1047a). While an item is drawn, a tip across the top of
     the preview says what to click next and changes with each step — a circle's
     center then its size, a line's one end then the other, where a load acts, a
     boundary's start then along the outline, a polygon's first point then the
     next — and is gone once the drawing ends.
  AW. VIEW… (Norm 1105a). The Profile lines and Polygons editors' rows have View…
     just before Fit; the editors that always open on their geometry do not.
     It asks for x min, x max and y min, prefilled with what is on screen, and
     refuses an x max not above x min. On an empty profile editor it sets the
     range exactly: x as typed, y min at the bottom, the top from the plot's shape
     at the same scale; a point clicked anywhere in it lands, and drawing inside it
     leaves the range alone. With data it zooms to the range, and Fit re-frames.
  S. ZOOM ICONS. The zoom in / out / box tools are magnifier icons (no "+" or "−"
     text) with their tooltips, Fit stays the word, in an editor preview and in the
     main window's Inputs view.
  Q. SELECTION, THE +, PICKING, DRAWING. The selected vertex keeps its marker
     through a hover over another vertex, a hover over an edge (crosshair, the edge
     lit, the + shown) and a redraw; a + that snaps keeps its snap shape; a click
     on an unselected polygon's edge selects it and inserts nothing; Cmd held away
     from the edges previews the point after the selected one with dashed lines,
     and nothing shows without it. Drawing shows a solid line from the last point
     after the first click and a dashed closing line after the second; a click on
     the first point finishes without repeating it; then every drawing overlay is
     gone and the polygon stays selected with no point selected.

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
#: A vertex of a mesh-refinement zone added to the levee copy, with more digits
#: than a table cell shows, so a snap that went through the cell's text would be
#: caught. The zone is one of the Polygons editor's own items, so it is drawn there
#: (an editor snaps only to what its preview shows): its upper edges run from
#: (0, 12) through REF_PT to (58, 11), and it closes along the levee's y = 10 line.
REF_PT = (24.123456789, 12.3456789)
REF_PATH = [(0.0, 12.0), REF_PT, (58.0, 11.0)]
REF_RING = REF_PATH + [(58.0, 10.0), (0.0, 10.0)]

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


def check_profile_max_depth(tmp):
    """The profile editor's max-depth base is a snap target like another profile
    line: a point dragged near it lands on it, one near its end lands on the end,
    and with the Max depth field blank there is nothing there to snap to."""
    from studio.editors import ProfileEditor
    sd = _load(PROFILE_FILE, tmp)            # max depth -10; lines span x -20..50
    dlg = _open(ProfileEditor().build(sd, None))
    try:
        check("J2: the file's max depth is -10 and the lines span x -20 to 50",
              dlg.vertex_edit_snap_lines() == [[(-20.0, -10.0), (50.0, -10.0)]],
              repr(dlg.vertex_edit_snap_lines()))
        dlg.table.select_row(1)
        _drag(dlg, _vp(dlg, 30.0, 10.0), _vp(dlg, 25.3, -9.7))
        moved = _rows(dlg)[1]
        check("J2: a vertex dragged near the max-depth line lands on it",
              moved[1] == -10.0 and abs(moved[0] - 25.3) < 1.0, repr(moved))
        dlg._history.undo()
        _rerender(dlg)
        dlg.list.setCurrentRow(3)
        _rerender(dlg)
        dlg.table.select_row(1)
        _drag(dlg, _vp(dlg, 50.0, -6.0), _vp(dlg, 50.0, -9.8, dx=-2))
        check("J2: the end vertex dragged near the max-depth line's end lands on it",
              _rows(dlg)[1] == (50.0, -10.0), str(_rows(dlg)))
        dlg._history.undo()
        _rerender(dlg)
        dlg.list.setCurrentRow(0)
        _rerender(dlg)
        dlg._max_depth_edit.setText("")
        _rerender(dlg)
        check("J2: with the Max depth field blank there is no max-depth line",
              dlg.vertex_edit_snap_lines() == [], repr(dlg.vertex_edit_snap_lines()))
        dlg.table.select_row(1)
        _drag(dlg, _vp(dlg, 30.0, 10.0), _vp(dlg, 25.3, -9.7))
        moved = _rows(dlg)[1]
        check("J2: ... and a vertex dragged there stays where it is put",
              moved[1] != -10.0, repr(moved))
    finally:
        dlg.reject()
        dlg.deleteLater()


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


#: The least size the Polygons legs run at. They hover and click the levee's
#: edges in screen pixels, and on this check's small default screen the dialog
#: otherwise opens at whatever an earlier leg left remembered, which there is
#: its minimum width: a short edge's middle then sits inside a vertex's hover
#: ring. This is the size it opens at there with nothing remembered.
POLY_SIZE = (1060, 700)


def _poly_dialog(tmp):
    from studio.editors import PolygonEditor
    sd = _load(POLY_FILE, tmp)
    sd["refine_zones"] = [{"polygon": list(REF_RING), "size": 1.0}]
    dlg = _open(PolygonEditor().build(sd, None))
    if dlg.width() < POLY_SIZE[0] or dlg.height() < POLY_SIZE[1]:
        dlg.resize(max(dlg.width(), POLY_SIZE[0]), max(dlg.height(), POLY_SIZE[1]))
        _rerender(dlg)
    return sd, dlg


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
              ve is not None and not ve.drawing and ve.snap_points()
              and ve.snap_lines() and not ve.snap_grid())
        before = _rows(dlg)
        v1 = before[1]                               # (26.4, 14) on the embankment
        p1 = _vp(dlg, *v1)
        _mouse(dlg, "move", p1 + QPoint(2, 1))
        check("A: hovering a vertex of the selected polygon rings it",
              ve.overlay.marks()["ring"] == v1, str(ve.overlay.marks()))
        check("A: the coordinate box shows that vertex's coordinates",
              c.coords_plain() == "x 26.4   y 14", repr(c.coords_plain()))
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
        target = _vp(dlg, 22.0, 16.0)          # clear of every vertex's x and y
        _drag(dlg, _vp(dlg, *before[1]), target)
        moved = _rows(dlg)[1]
        px = _pixel(dlg, target)
        step = round_step(px)
        check("B: the dragged vertex lands where it was dropped",
              _near(moved, (22.0, 16.0), 2 * px), f"{moved}, one pixel = {px:.4g}")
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
        tgt = _vp(dlg, *REF_PT, dx=3, dy=-2)
        a = _vp(dlg, *before[1])
        _mouse(dlg, "move", a)
        _mouse(dlg, "press", a)
        _mouse(dlg, "move", tgt, held=True)
        marks = ve.overlay.marks()
        _mouse(dlg, "release", tgt)
        check("C: a square (point) marker marks the snap target during the drag",
              marks["snap"] == ("point", REF_PT) and marks["dot"] == REF_PT,
              str(marks["snap"]))
        check("C: the dropped vertex takes the other item's vertex exactly",
              _rows(dlg)[1] == REF_PT
              and dlg.table.table.item(1, 0).text() == "24.1235"
              and dlg.result_lines()[0]["coords"][1] == REF_PT)
        _rerender(dlg)

        # C. Lines: onto the middle of the refinement zone's second segment.
        a_, b_ = REF_PT, REF_PATH[2]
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
        check("C: a vertex dropped near another item's line lands exactly on it "
              "(diamond marker)",
              kind == "line" and _seg_dist(got, a_, b_) < 1e-9
              and _near(got, mid_seg, 3 * _pixel(dlg, tgt)),
              f"{got}, {_seg_dist(got, a_, b_):.2e} off the line, marker {kind}")
        # Undone: row 3 is a corner of the embankment's downstream face, the line
        # the next leg crosses the zone's edge with.
        dlg._history.undo()
        _rerender(dlg)

        # C. Lines: onto where the refinement zone's edge crosses the embankment's
        # downstream face.
        exit_a, exit_b = (30.8, 14.5), (38.0, 10.0)
        cross = _cross(a_, b_, exit_a, exit_b)
        before = _rows(dlg)
        # Row 1 sits on the zone's vertex since the first snap leg, so the two now
        # share it: Shift moves this polygon's copy alone, leaving the zone's edge.
        _drag(dlg, _vp(dlg, *before[1]), _vp(dlg, *cross, dx=2, dy=2),
              mods=Qt.ShiftModifier)
        got = _rows(dlg)[1]
        check("C: a vertex dropped near two crossing lines lands on the crossing",
              _near(got, cross, 1e-9), f"{got} vs {cross}")
        _rerender(dlg)

        # C. Option/Alt places freely; unticked Points and Lines place freely.
        before = _rows(dlg)
        tgt = _vp(dlg, 12.0, 20.0)
        _drag(dlg, _vp(dlg, *before[2]), _vp(dlg, *REF_PT, dx=3, dy=3),
              mods=Qt.AltModifier)
        free = _rows(dlg)[2]
        px = _pixel(dlg, tgt)
        check("C: holding Option/Alt drops the vertex where the pointer is, unsnapped",
              free != REF_PT and _near(free, REF_PT, (TOL_PX + 2) * px)
              and _on_step(free[0], round_step(px)), repr(free))
        _rerender(dlg)
        ve.bar.snap_points.setChecked(False)
        ve.bar.snap_lines.setChecked(False)
        before = _rows(dlg)
        _drag(dlg, _vp(dlg, *before[3]), _vp(dlg, *REF_PT, dx=-3, dy=2))
        check("C: with Points and Lines unticked the vertex is not snapped",
              _rows(dlg)[3] not in (REF_PT, before[3]))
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
        _drag(dlg, _vp(dlg, *before[2]), _vp(dlg, *REF_PT, dx=3, dy=-2))
        check("C: a vertex beats the grid (point snap first)",
              _rows(dlg)[2] == REF_PT, repr(_rows(dlg)[2]))
        _rerender(dlg)

        # C. Grid dots: under the plot, present only with Grid on, thinned.
        pix = c._pixitem
        c.view.viewport().grab()
        check("C: with Grid on, grid dots are drawn under the plot",
              ve.grid.isVisible() and ve.grid.drawn_count > 0
              and ve.grid.zValue() < pix.zValue() and c._transparent,
              f"{ve.grid.drawn_count} dots, z {ve.grid.zValue()} vs {pix.zValue()}")
        ve.bar.set_step_index(0)                     # 0.1, far finer than a pixel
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
    from PySide6.QtCore import QPoint, Qt
    from studio.vertex_edit import round_step
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    try:
        # D. The "+" on an edge of the selected polygon: hover shows it, a click
        # inserts there and keeps it.
        before = _rows(dlg)
        n = len(before)
        a, b = before[2], before[3]                  # the crest
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        p = _vp(dlg, *mid, dy=3)
        _mouse(dlg, "move", p)
        m = ve.overlay.marks()
        plus = m["plus"][0] if m["plus"] else None
        check("D: hovering an edge of the selected polygon lights it and shows the + "
              "at the snapped point, exactly on the edge",
              m["edge"] == (a, b) and plus is not None and plus[1] == 14.5
              and _seg_dist(plus, a, b) < 1e-9 and _near(plus, mid, 2 * _pixel(dlg, p)),
              str(m["plus"]))
        _click(dlg, p)
        after = _rows(dlg)
        check("D: a click on the + inserts the point there and keeps it (one row more, "
              "at exactly the +, and selected)",
              len(after) == n + 1 and after[3] == plus and after[2] == a
              and after[4] == b and dlg.table.selected_row() == 3
              and ve.selection.point == plus, f"{after[3]} vs {plus}")
        _rerender(dlg)

        # D. Press on the + and drag: insert and move, one undo step.
        before = _rows(dlg)
        a, b = before[4], before[5]                  # (30.8, 14.5)-(38, 10)
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        start = _vp(dlg, *mid)
        _mouse(dlg, "move", start)
        _mouse(dlg, "press", start)
        _mouse(dlg, "move", start + QPoint(20, -30), held=True)
        mid_drag = ve.overlay.marks()
        _mouse(dlg, "release", start + QPoint(20, -30))
        after = _rows(dlg)
        new = after[5] if len(after) == len(before) + 1 else None
        check("D: press-drag on the + inserts a point and moves it with the pointer "
              "(drawn with the two segments it makes while dragged)",
              new is not None and _seg_dist(new, a, b) > 1.0
              and after[4] == a and after[6] == b and dlg.table.selected_row() == 5
              and mid_drag["lines"] and mid_drag["lines"][0][0] == a
              and mid_drag["lines"][0][-1] == b, f"{new}")
        dlg._history.undo()
        check("D: one undo step takes the drag-inserted point back",
              _rows(dlg) == before)
        _rerender(dlg)

        # D. A click on one of the polygon's vertices selects it, adds nothing.
        before = _rows(dlg)
        _click(dlg, _vp(dlg, *before[3]))
        check("D: a click on a vertex selects it and adds nothing",
              _rows(dlg) == before and dlg.table.selected_row() == 3)

        # D. Cmd-click (Ctrl-click) away from the edges: points after the selected
        # one, in order.
        pts = [(10.0, 22.0), (14.0, 24.0)]
        for q in pts:
            _click(dlg, _vp(dlg, *q), Qt.ControlModifier)
        after = _rows(dlg)
        check("D: Cmd-click away from the edges adds points after the selected one, "
              "in order",
              len(after) == len(before) + 2 and after[:4] == before[:4]
              and after[6:] == before[4:]
              and _near(after[4], pts[0], 2 * _pixel(dlg, _vp(dlg, *pts[0])))
              and _near(after[5], pts[1], 2 * _pixel(dlg, _vp(dlg, *pts[1])))
              and dlg.table.selected_row() == 5, str(after[3:7]))
        _click(dlg, _vp(dlg, 12.0, 30.0))
        check("D: a plain click in open space adds nothing and selects no point",
              len(_rows(dlg)) == len(after) and dlg.table.selected_row() == -1)
        _click(dlg, _vp(dlg, *after[5]))
        _key(dlg, Qt.Key_Backspace)
        _key(dlg, Qt.Key_Delete)
        check("D: Backspace and Delete take the two points back",
              _rows(dlg) == before and dlg.table.selected_row() == 3)
        dlg._history.undo()                         # the + click from the first leg
        _rerender(dlg)

        # E. An insert on an edge two polygons share goes into both.
        items = _items(dlg)
        a, b = (26.0, 10.0), (20.0, 10.0)            # polygon 1's closing edge
        k1 = items[1].index((20.0, 10.0))
        _click(dlg, _vp(dlg, 22.0, 10.0, dy=2))   # x clear of every vertex's x
        items2 = _items(dlg)
        new0 = items2[0][-1] if len(items2[0]) == len(items[0]) + 1 else None
        check("E: an insert on a shared edge goes into both polygons, at the same "
              "point, exactly on the edge",
              new0 is not None and new0[1] == 10.0 and 21.0 < new0[0] < 23.0
              and items2[1][k1 + 1] == new0 and len(items2[1]) == len(items[1]) + 1,
              f"{new0}; polygon 2 {items2[1]}")
        dlg._history.undo()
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

        # E. Delete removes the vertex from the SELECTED polygon only: the polygons
        # sharing the point keep their copies (Norm, 2026-12-09).
        items = _items(dlg)
        r = items[0].index((26.0, 10.0))
        dlg.table.select_row(r)
        _key(dlg, Qt.Key_Delete)
        items2 = _items(dlg)
        check("E: Delete takes a shared vertex out of the selected polygon only; the "
              "polygons sharing it keep theirs, row counts unchanged",
              (26.0, 10.0) not in items2[0] and len(items2[0]) == len(items[0]) - 1
              and items2[1:] == items[1:],
              f"{[len(it) for it in items]} -> {[len(it) for it in items2]}")
        check("E: ... the vertex before it is selected and marked",
              dlg.table.selected_row() == r - 1
              and ve.selection.point == items2[0][r - 1], str(ve.selection.point))
        dlg._history.undo()
        check("E: undo restores the deleted vertex", _items(dlg) == items)
        _rerender(dlg)

        # E. Backspace on a traced point that snapped onto another polygon's vertex
        # leaves that polygon alone.
        from PySide6.QtWidgets import QPushButton
        n_items = dlg.list.count()
        next(b for b in dlg.findChildren(QPushButton)
             if b.text() == "Add polygon").click()
        _settle()
        _click(dlg, _vp(dlg, 0.0, 10.0, dx=2, dy=-2))         # polygon 2's corner
        traced = _rows(dlg)
        _key(dlg, Qt.Key_Backspace)
        items3 = _items(dlg)
        check("E: Backspace on a traced point snapped onto another polygon's vertex "
              "leaves that polygon untouched",
              traced == [(0.0, 10.0)] and _blank_only(_rows(dlg))
              and items3[:n_items] == items,
              f"traced {traced}")
        dlg._history.undo()
        dlg._history.undo()
        dlg._history.undo()
        check("E: undoing the Add polygon ends its drawing", not ve.drawing)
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
            a, b = _rows(dlg)[2], _rows(dlg)[3]
            _click(dlg, _vp(dlg, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, dy=2))
        step("an insert (a click on the +)", insert)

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
        _key(dlg, Qt.Key_Return)
        traced = dlg._capture()[0]
        hist.undo()
        check("G: a traced polygon (the item added and its points) is one step: one "
              "Undo takes it away whole (Norm 1037a)", dlg.list.count() == n_items)
        hist.redo()
        check("G: ... and one Redo puts the traced polygon back",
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
        add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon")
        caption = dlg._preview.caption_text()

        # Esc cancels a drawing and takes the new polygon away; Undo brings it back.
        add.click()
        _settle()
        for q in [(4.0, 18.0), (12.0, 18.0)]:
            _click(dlg, _vp(dlg, *q))
        drawn = _rows(dlg)
        _key(dlg, Qt.Key_Escape)
        check("I: Esc while drawing cancels it and removes the new polygon (the "
              "dialog stays open)",
              len(drawn) == 2 and dlg.list.count() == n_items and not ve.drawing
              and dlg.isVisible() and dlg.result() == 0
              and dlg._preview.caption_text() == caption)
        dlg._history.undo()
        check("I: ... and Undo puts it back, with its points",
              dlg.list.count() == n_items + 1 and _rows(dlg) == drawn)
        dlg._history.undo()
        dlg._history.undo()
        dlg._history.undo()
        check("I: (undone back to before it)", dlg.list.count() == n_items)

        add.click()
        _settle()
        check("I: Add polygon makes an item with one blank row and starts drawing it, the "
              "tip saying how and the caption under the plot as it was (Norm 1063a)",
              dlg.list.count() == n_items + 1 and _blank_only(_rows(dlg)) and ve.drawing
              and ve.step_tip() == "Click the first point, or type the points in the "
                                   "table. Esc to cancel."
              and dlg._preview.caption_text() == caption)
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
        check("I: a double-click places its point and finishes the drawing, with "
              "no point left selected",
              not ve.drawing and len(_rows(dlg)) == 5
              and dlg._preview.caption_text() == caption
              and dlg.table.selected_row() == -1 and ve.selection.point is None)
        ve.start_drawing()
        _key(dlg, Qt.Key_Return)
        check("I: Enter finishes a drawing and does not close the dialog",
              not ve.drawing and dlg.isVisible() and dlg.result() == 0)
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
        _click(dlg, _vp(dlg, 40.0, 4.0), Qt.ControlModifier)
        rows = _rows(dlg)
        check("J: a Cmd-clicked point after row 1 is held between rows 1 and 2's x",
              len(rows) == 4 and rows[1][0] == 30.0, str(rows))
        dlg._history.undo()

        # Cmd-click past the end vertex extends the line; a later one left of the
        # new end is held at it (a line runs left to right).
        dlg.table.select_row(2)
        before = _rows(dlg)
        _click(dlg, _vp(dlg, 52.5, 12.5), Qt.ControlModifier)   # y clear of 10
        rows = _rows(dlg)
        px = _pixel(dlg, _vp(dlg, 52.5, 12.5))
        check("J: Cmd-click past the end of the selected end vertex extends the line",
              len(rows) == 4 and rows[:3] == before and _near(rows[3], (52.5, 12.5), 2 * px)
              and dlg.table.selected_row() == 3, str(rows))
        _click(dlg, _vp(dlg, 45.0, 12.0), Qt.ControlModifier)
        rows = _rows(dlg)
        check("J: ... and a point Cmd-clicked left of the new end is held at its x",
              len(rows) == 5 and rows[4][0] == rows[3][0], str(rows))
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
        _click(dlg, _vp(dlg, 15.0, -2.0, dy=2))
        line = _piezo_rows(dlg, 0)
        check("K: a click on the + on line 1 inserts a point exactly on it",
              len(line) == 3 and line[1][1] == -2.0 and 13 < line[1][0] < 17, str(line))
        _rerender(dlg)
        _drag(dlg, _vp(dlg, *line[1]), _vp(dlg, 62.0, 0.0))
        check("K: a point is held between its neighbors' x",
              _piezo_rows(dlg, 0)[1][0] == 50.0, str(_piezo_rows(dlg, 0)))
        dlg._history.undo()
        check("K: undo puts it back", _piezo_rows(dlg, 0) == line)
        _rerender(dlg)

        # Line 2 (empty) is drawn: traced right to left, snapping to line 1's end.
        dlg._tabs.setCurrentIndex(1)
        _rerender(dlg)
        check("K: switching to the empty line 2 starts drawing it", ve.drawing)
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
        _key(dlg, Qt.Key_Escape)
        check("K: Esc cancels the drawing and takes the points placed away again",
              _blank_only(_piezo_rows(dlg, 1)) and not ve.drawing and dlg.isVisible())
        dlg._history.undo()
        check("K: ... and Undo puts them back", _piezo_rows(dlg, 1) == line2)
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# L. Non-circular surface
# --------------------------------------------------------------------------- #
def check_noncirc(tmp):
    from PySide6.QtWidgets import QComboBox
    from studio.editors import NonCircEditor, _combo_need
    # Every Movement blank first: the boxes show "Free (blank)" (a blank is Free,
    # Norm 1069a), and the column and the pane must show that in full.
    blank = _load(NONCIRC_FILE, tmp)
    for r in blank["non_circ"]:
        r["Movement"] = None
    dlg = _open(NonCircEditor().build(blank, None))
    try:
        t = dlg._editable.table
        boxes = [t.cellWidget(r, 2) for r in range(t.rowCount())]
        col = t.horizontalHeader().sectionSize(2)
        need = max(_combo_need(b) for b in boxes if isinstance(b, QComboBox))
        words = sorted({b.placeholderText() for b in boxes if isinstance(b, QComboBox)})
        check("L: a blank Movement's wording fits its column in full",
              words == ["Free (blank)"] and col >= need,
              f"{words}: column {col} px, needs {need} px")
        pane = dlg._split.sizes()[0]
        check("L: ... and the table pane shows every column",
              pane >= dlg._editable.columns_width(),
              f"pane {pane} px, table {dlg._editable.columns_width()} px")
    finally:
        dlg.reject()
        dlg.deleteLater()

    sd = _load(NONCIRC_FILE, tmp)
    dlg = _open(NonCircEditor().build(sd, None))
    ve = dlg._vertex_edit
    try:
        rows = dlg.result_rows()
        moves = [r.get("Movement") for r in rows]
        pts = [(r["X"], r["Y"]) for r in rows]
        check("L: the Non-circular surface editor has the vertex tools",
              ve is not None and dlg._history is not None and not ve.drawing)
        a, b = pts[1], pts[2]
        _click(dlg, _vp(dlg, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, dy=2))
        rows2 = dlg.result_rows()
        check("L: a point inserted between the ends is written Free (Norm 1067b)",
              len(rows2) == 5 and rows2[2].get("Movement") == "Free"
              and rows2[2]["Y"] == -5.8, str(rows2[2]))
        check("L: the other points keep their Movement",
              [r.get("Movement") for r in rows2[:2] + rows2[3:]] == moves)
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
        _drag(dlg, _vp(dlg, 20.0, 10.0), _vp(dlg, *REF_PT, dx=2))     # shared
        _rerender(dlg)
        _click(dlg, _vp(dlg, 10.0, 20.0), Qt.ControlModifier)
        _key(dlg, Qt.Key_Delete)
        dlg.type_combo.setCurrentIndex(2)
        next(b for b in dlg.findChildren(QPushButton)
             if b.text() == "Add polygon").click()
        for q in [(4.0, 18.0), (12.0, 18.0), (12.0, 24.0)]:
            _click(dlg, _vp(dlg, *q))
        edited = dlg.result_lines()
        check("M: the dialog really holds edits before Cancel",
              len(edited) == len(sd["polygons"]) + len(sd["refine_zones"]) + 1
              and edited[1]["coords"][1] == REF_PT)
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
        check("N: with the hand off, dragging empty space does not pan (a drag in an "
              "editor preview is an editing gesture) and changes nothing",
              (hb.value(), vb.value()) == h0 and _rows(dlg) == before)
        c.set_hand(True)
        _drag(dlg, a, a + QPoint(-60, -40))
        check("N: with the hand on, dragging pans a zoomed view and changes nothing",
              (hb.value(), vb.value()) != h0 and _rows(dlg) == before)
        c.set_hand(False)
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
# P. The toolbar: one row, every control the same height, folding, readout
# --------------------------------------------------------------------------- #
def _row_controls(bar):
    """Every control the toolbar shows, with its top and height in the bar."""
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QCheckBox, QLabel, QToolButton, QWidget
    from studio.vertex_edit import _Separator
    kinds = (QToolButton, QCheckBox, QLabel, _Separator)
    out = []
    for w in bar.findChildren(QWidget):
        if isinstance(w, kinds) and w.isVisibleTo(bar):
            p = w.mapTo(bar, QPoint(0, 0))
            out.append((w, p.x(), p.y(), w.width(), w.height()))
    return out


def _four_editors(tmp):
    from studio.editors import CATEGORY_EDITORS, PolygonEditor, ProfileEditor
    poly = _load(POLY_FILE, tmp)
    prof = _load(PROFILE_FILE, tmp)
    nonc = _load(NONCIRC_FILE, tmp)
    return [("Polygons", lambda: PolygonEditor().build(poly, None)),
            ("Profile lines", lambda: ProfileEditor().build(prof, None)),
            ("Piezometric lines", lambda: CATEGORY_EDITORS["piezo"].build(prof, None)),
            ("Non-circular surface",
             lambda: CATEGORY_EDITORS["non_circ"].build(nonc, None))]


def check_toolbar_row(tmp):
    # Built and never shown (as a dialog opened by another check is): the
    # canvas's own row must have let go of the tools the editor's row took, or the
    # two rows both hold them and one is left pointing at deleted buttons when the
    # other goes (a crash at the main window's close, seen as a stale wrapper).
    for name, build in _four_editors(tmp):
        dlg = build()
        canvas = dlg._preview.canvas
        check(f"P ({name}): built unshown, the canvas's old row holds none of the "
              f"tools the editor's row took",
              all(canvas._toolbar.indexOf(b) == -1
                  for b in canvas.tool_buttons().values()))
        dlg.deleteLater()
    _settle(5)
    for name, build in _four_editors(tmp):
        dlg = _open(build())
        bar = dlg._vertex_edit.bar
        canvas = dlg._preview.canvas
        try:
            tools = canvas.tool_buttons()
            check(f"P ({name}): the preview's Fit / zoom / hand tools are in the "
                  f"editor's row, and the canvas's own row is gone",
                  set(tools) == {"fit", "zoom_in", "zoom_out", "zoom_box", "hand"}
                  and all(b.parentWidget() is bar for b in tools.values())
                  and canvas.layout().itemAt(0).widget() is bar, str(sorted(tools)))
            from PySide6.QtWidgets import QToolButton
            texts = {b.text() for b in bar.findChildren(QToolButton)}
            check(f"P ({name}): no Save… button in the row (Save image… is the "
                  f"plot's right-click menu)",
                  not any(t.startswith("Save") for t in texts), str(sorted(texts)))
            check(f"P ({name}): no mode switch in the row (one tool)",
                  not ({"Select", "Add point"} & texts)
                  and not hasattr(bar, "btn_select"), str(sorted(texts)))
            H = bar.control_height
            for label, width in (("1600 px", 1600), ("minimum", None)):
                if width is None:
                    width = dlg.minimumSizeHint().width()
                dlg.resize(width, max(dlg.height(), 700))
                _settle(10)
                ctl = _row_controls(bar)
                tops = [c[2] for c in ctl]
                heights = {c[4] for c in ctl}
                check(f"P ({name}, {label}): the toolbar is one row — every control's "
                      f"top within 2 px of the others' and the same height",
                      ctl and max(tops) - min(tops) <= 2 and heights == {H},
                      f"tops {min(tops)}..{max(tops)}, heights {sorted(heights)}")
                right = max(c[1] + c[3] for c in ctl)
                check(f"P ({name}, {label}): nothing in the row is cut off",
                      right <= bar.width(), f"controls end at {right} in a "
                                            f"{bar.width()} px row")
                if label == "minimum":
                    check(f"P ({name}): at the dialog's minimum width the snap group "
                          f"has folded into Snap ▾ (no second row)",
                          bar.fold_stage() >= 1 and bar._snap_menu_btn.isVisibleTo(bar))
        finally:
            dlg.reject()
            dlg.deleteLater()
    check_coordinate_box(tmp)


def _coord_values(canvas):
    """(x, y) parsed from the coordinate box."""
    parts = canvas.coords_plain().split()
    return float(parts[1]), float(parts[3])


def _leave(dlg):
    from PySide6.QtCore import QEvent
    from PySide6.QtWidgets import QApplication
    QApplication.sendEvent(dlg._preview.canvas.view.viewport(), QEvent(QEvent.Leave))


def check_coordinate_box(tmp):
    """R. The coordinate box in the preview's corner; no readout in the toolbar."""
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QLabel
    sd, dlg = _poly_dialog(tmp)
    c = dlg._preview.canvas
    bar = dlg._vertex_edit.bar
    try:
        dlg.resize(1600, 900)
        _settle(20)
        check("R: the toolbar carries no coordinate readout (one place to look)",
              not hasattr(bar, "readout")
              and not bar.findChild(QLabel, "vertex_readout"))
        for label in ("default zoom", "zoomed in"):
            if label == "zoomed in":
                c.zoom_in()
                c.zoom_in()
                _settle(15)
            q = _vp(dlg, 5.37, 22.81)
            _mouse(dlg, "move", q)
            _settle(2)
            data = c._viewport_to_data(q, clip=False)
            px = _pixel(dlg, q)
            got = _coord_values(c) if c.coords_plain() else None
            check(f"R ({label}): the box shows the model coordinates under the pointer",
                  got is not None and _near(got, data, 1.01 * px),
                  f"{c.coords_plain()!r} vs {data}")
        box = c.coord_box()
        vp = c.view.viewport().rect()
        g0 = box.geometry()
        check("R: zoomed in, the box sits in the lower-left corner of the visible plot",
              g0.left() == box.MARGIN and g0.bottom() == vp.bottom() - box.MARGIN,
              f"{g0} in {vp}")
        a = _vp(dlg, 5.0, 26.0)
        _drag(dlg, a, a + QPoint(-80, -50))
        _mouse(dlg, "move", _vp(dlg, 10.0, 22.0))
        check("R: ... and stays there after a pan",
              box.geometry() == g0 and box.isVisible(), str(box.geometry()))
        inside = g0.center()
        _mouse(dlg, "move", inside)
        check("R: with the pointer inside the box's corner, the box moves to the "
              "lower-right", box.geometry().right() == vp.right() - box.MARGIN,
              str(box.geometry()))
        c.fit()
        _settle(10)
        _mouse(dlg, "move", _vp(dlg, *REF_PT, dx=3, dy=-2))
        check("R: the box shows the snapped point (exact) with the snap's marker",
              c.coords_plain() == "x 24.1235   y 12.3457" and box._kind == "point",
              f"{c.coords_plain()!r} {box._kind}")
        _leave(dlg)
        check("R: the box hides when the pointer leaves the preview",
              not box.isVisible() and c.coords_plain() == "")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # A preview with no vertex tools (line loads) has the box too.
    from studio.editors import CATEGORY_EDITORS
    sd = _load(PROFILE_FILE, tmp)
    dlg = _open(CATEGORY_EDITORS["line_loads"].build(sd, None))
    c = dlg._preview.canvas
    try:
        q = _vp(dlg, 12.0, 4.0)
        _mouse(dlg, "move", q)
        got = _coord_values(c) if c.coords_plain() else None
        check("R: an editor preview without the vertex tools (line loads) shows the "
              "box too", got is not None and _near(got, (12.0, 4.0), 2 * _pixel(dlg, q)),
              repr(c.coords_plain()))
    finally:
        dlg.reject()
        dlg.deleteLater()


def _zoom_icon_failures(canvas, where):
    tools = canvas.tool_buttons()
    out = []
    for key, tip in (("zoom_in", "Zoom in"), ("zoom_out", "Zoom out"),
                     ("zoom_box", "Zoom to box (drag a rectangle)")):
        b = tools[key]
        if b.text() or b.icon().isNull() or b.toolTip() != tip:
            out.append(f"{where}: {key} text {b.text()!r}, icon "
                       f"{'none' if b.icon().isNull() else 'set'}, tip {b.toolTip()!r}")
    if tools["fit"].text() != "Fit":
        out.append(f"{where}: Fit reads {tools['fit'].text()!r}")
    return out


def check_zoom_icons(tmp):
    """S. Magnifiers, not "+" / "−" text, on every plot view's zoom tools."""
    sd, dlg = _poly_dialog(tmp)
    try:
        fails = _zoom_icon_failures(dlg._preview.canvas, "Polygons preview")
        check("S: an editor preview's zoom tools are magnifier icons (no + / − "
              "text), Fit stays the word", not fails, "; ".join(fails))
    finally:
        dlg.reject()
        dlg.deleteLater()
    from studio.main_window import MainWindow
    mw = MainWindow()
    try:
        fails = _zoom_icon_failures(mw.canvas, "Inputs view")
        check("S: the main window's Inputs view zoom tools are magnifier icons too",
              not fails, "; ".join(fails))
    finally:
        mw.doc._dirty = False
        mw.close()
        mw.deleteLater()


# --------------------------------------------------------------------------- #
# Q. Selection marker, the + on an edge, picking, drawing
# --------------------------------------------------------------------------- #
def check_overlays(tmp):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    try:
        rows = _rows(dlg)
        _click(dlg, _vp(dlg, *rows[1]))
        check("Q: a clicked vertex gets the selection marker",
              ve.selection.point == rows[1], str(ve.selection.point))
        _mouse(dlg, "move", _vp(dlg, *rows[3], dx=2))
        check("Q: hovering another vertex rings it and leaves the selection marker",
              ve.overlay.marks()["ring"] == rows[3] and ve.selection.point == rows[1])
        a, b = rows[2], rows[3]
        _mouse(dlg, "move", _vp(dlg, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, dy=3))
        m = ve.overlay.marks()
        check("Q: hovering an edge lights it and shows the + (the selection marker "
              "stays), with the crosshair cursor",
              m["edge"] == (a, b) and m["plus"] is not None
              and ve.selection.point == rows[1] and ve._cursor() == Qt.CrossCursor
              and dlg._preview.canvas.view.viewport().cursor().shape() == Qt.CrossCursor)
        dlg._preview.refresh_now()
        _rerender(dlg)
        check("Q: a redraw leaves the selection marker (and keeps it on its vertex)",
              ve.selection.point == rows[1] and ve.selection.affine.A is not None
              and ve.selection.isVisible())

        # A snapped "+": near the refinement zone's vertex, which sits a pixel off
        # the toe edge (20, 10)-(26.4, 14), the + takes its point and its square.
        _mouse(dlg, "move", _vp(dlg, *REF_PT, dx=-2, dy=2))
        m = ve.overlay.marks()
        check("Q: a + that snaps shows the snap (square round a point snap)",
              m["plus"] == (REF_PT, "point"), str(m["plus"]))

        # Click on an unselected polygon's edge: selects it, inserts nothing.
        items = _items(dlg)
        _click(dlg, _vp(dlg, 13.0, 0.0))             # polygon 2's base, unselected
        check("Q: a click on an unselected polygon's edge selects it and adds no "
              "point anywhere",
              dlg.list.currentRow() == 1 and _items(dlg) == items)
        dlg.list.setCurrentRow(0)
        _rerender(dlg)

        # Cmd held away from the edges: the dashed outline of the point after the
        # selected one.
        dlg.table.select_row(1)
        rows = _rows(dlg)
        _mouse(dlg, "move", _vp(dlg, 22.0, 20.0), Qt.ControlModifier)
        rub = ve.overlay.marks()["rubber"]
        check("Q: with Cmd held away from the edges, dashed lines preview the point "
              "after the selected one (selected -> pointer -> the next)",
              len(rub) == 2 and all(d for _ln, d in rub)
              and rub[0][0][0] == rows[1] and rub[1][0][1] == rows[2], str(rub))
        _mouse(dlg, "move", _vp(dlg, 22.0, 20.0))
        check("Q: without Cmd, no preview in open space",
              not ve.overlay.marks()["rubber"] and ve.overlay.marks()["plus"] is None)

        # Drawing a new polygon.
        next(bb for bb in dlg.findChildren(QPushButton)
             if bb.text() == "Add polygon").click()
        _settle()
        _click(dlg, _vp(dlg, 4.0, 18.0))
        p0 = _rows(dlg)[0]
        _mouse(dlg, "move", _vp(dlg, 12.0, 18.5))
        rub = ve.overlay.marks()["rubber"]
        check("Q: drawing: after the first click a solid line follows the pointer",
              len(rub) == 1 and rub[0][1] is False and rub[0][0][0] == p0, str(rub))
        _click(dlg, _vp(dlg, 12.0, 18.0))
        p1 = _rows(dlg)[1]
        _mouse(dlg, "move", _vp(dlg, 10.0, 24.0))
        rub = ve.overlay.marks()["rubber"]
        check("Q: after the second, the solid line from the last point and a dashed "
              "closing line back to the first",
              len(rub) == 2 and rub[0][1] is False and rub[0][0][0] == p1
              and rub[1][1] is True and rub[1][0][1] == p0, str(rub))
        _click(dlg, _vp(dlg, 10.0, 24.0))
        _mouse(dlg, "move", _vp(dlg, *p0))
        check("Q: over the first point of a polygon being drawn, the point is ringed "
              "(a click there finishes)", ve.overlay.marks()["ring"] == p0)
        _click(dlg, _vp(dlg, *p0))
        check("Q: a click on the first point finishes without placing it again",
              not ve.drawing and len(_rows(dlg)) == 3)
        _mouse(dlg, "move", _vp(dlg, 30.0, 22.0))
        m = ve.overlay.marks()
        check("Q: once drawing ends its overlays are gone, and the polygon drawn "
              "stays selected with no point selected",
              m["edge"] is None and not m["rubber"] and m["snap"] is None
              and m["plus"] is None and ve.selection.point is None
              and dlg.table.selected_row() == -1
              and dlg.list.currentRow() == dlg.list.count() - 1,
              f"marker {ve.selection.point}, row {dlg.table.selected_row()}, "
              f"polygon {dlg.list.currentRow()} of {dlg.list.count()}")
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# T. Shift locks the angle while drawing and Cmd-click extending
# --------------------------------------------------------------------------- #
def _locked_ok(new, prev, want_deg, raw, step):
    """(angle exact, length = the pointer's projection on the locked direction,
    its longer leg rounded to the step) for a point placed from ``prev``."""
    # Exact to the floating point of the coordinates themselves: a 45° step from
    # (4.1, 17.9) gives differences equal to ~1e-15, and a 0° one keeps y exactly.
    dx, dy = new[0] - prev[0], new[1] - prev[1]
    if want_deg == 0:
        angle = new[1] == prev[1] and dx > 0
        u = (1.0, 0.0)
    elif want_deg == 45:
        angle = abs(dx - dy) < 1e-9 and dx > 0
        u = (math.sqrt(0.5), math.sqrt(0.5))
    else:
        raise ValueError(want_deg)
    proj = (raw[0] - prev[0]) * u[0] + (raw[1] - prev[1]) * u[1]
    return angle, abs(dx - proj * u[0]) <= step / 2 + 1e-9


def check_angle_lock(tmp):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import ProfileEditor
    from studio.vertex_edit import round_step, round_to
    shift = Qt.ShiftModifier
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    c = dlg._preview.canvas
    add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon")
    try:
        add.click()
        _settle()
        _click(dlg, _vp(dlg, 4.0, 18.0))
        check("T: after the first point the drawing tip names the Shift lock",
              "Shift locks to 15°" in (ve.step_tip() or ""), repr(ve.step_tip()))
        # 40° and 5° (each well inside its 15° band: 8° is past the 7.5° half-way
        # mark, so it rounds to 15°, not 0°).
        for cursor_deg, want in ((40, 45), (5, 0)):
            prev = _rows(dlg)[-1]
            r = math.radians(cursor_deg)
            q = _vp(dlg, prev[0] + 6.0 * math.cos(r), prev[1] + 6.0 * math.sin(r))
            raw = c._viewport_to_data(q, clip=False)
            _mouse(dlg, "move", q, shift)
            shown = ve.overlay.marks()["snap"][1]
            box = _coord_values(c)
            _click(dlg, q, shift)
            new = _rows(dlg)[-1]
            step = round_step(_pixel(dlg, q))
            angle, length = _locked_ok(new, prev, want, raw, step)
            check(f"T: Shift while drawing turns a {cursor_deg}° pointer direction to "
                  f"exactly {want}°, as far along it as the pointer's projection",
                  angle and length, f"{prev} -> {new}")
            check(f"T: ... and the rubber band's marker and the coordinate box showed "
                  f"that locked point first ({want}°)",
                  shown == new and _near(box, new, step), f"{shown} / {box}")
            check(f"T: ... from a round point the {want}° step lands on round "
                  f"numbers (both legs a multiple of the {step:g} pixel step)",
                  all(round_to(v, step) == v for v in new), f"{new}")
        _key(dlg, Qt.Key_Escape)

        # Locked straight down onto the refinement zone's edge: the crossing.
        add.click()
        _settle()
        _click(dlg, _vp(dlg, 4.0, 18.0))
        prev = _rows(dlg)[0]
        _click(dlg, _vp(dlg, prev[0] + 0.3, 12.2), shift)
        new = _rows(dlg)[-1]
        want = _cross(prev, (prev[0], prev[1] - 1.0), REF_PATH[0], REF_PT)
        check("T: Shift with another item's line crossing the locked direction near "
              "the pointer snaps to the crossing (exact)",
              new[0] == prev[0] and abs(new[1] - want[1]) < 1e-9, f"{new} vs {want}")
        _key(dlg, Qt.Key_Escape)

        # A vertex dragged with Shift is not angle-locked: Shift still detaches.
        dlg.list.setCurrentRow(0)
        _rerender(dlg)
        rows = _rows(dlg)
        q = _vp(dlg, 22.4, 16.3)               # clear of every vertex's x and y
        _drag(dlg, _vp(dlg, *rows[1]), q, mods=shift)
        got = _rows(dlg)[1]
        a = math.degrees(math.atan2(got[1] - rows[0][1], got[0] - rows[0][0]))
        check("T: a vertex dragged with Shift lands at the pointer, not on a 15° step "
              "(Shift there detaches shared copies)",
              _near(got, (22.4, 16.3), 2 * _pixel(dlg, q))
              and abs(a - 15 * round(a / 15)) > 1.0, f"{got}, {a:.1f}°")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Cmd-click extension with Shift: the same lock, and the same crossing snap.
    sd = _load(PROFILE_FILE, tmp)
    dlg = _open(ProfileEditor().build(sd, None))
    c = dlg._preview.canvas
    try:
        dlg.table.select_row(2)                       # the end vertex (50, 10)
        prev = _rows(dlg)[2]
        r = math.radians(40)
        q = _vp(dlg, prev[0] + 4.0 * math.cos(r), prev[1] + 4.0 * math.sin(r))
        raw = c._viewport_to_data(q, clip=False)
        _click(dlg, q, Qt.ControlModifier | shift)
        new = _rows(dlg)[-1]
        angle, length = _locked_ok(new, prev, 45, raw, round_step(_pixel(dlg, q)))
        check("T: Shift during a Cmd-click extension locks the direction the same way "
              "(40° -> 45°, the projection's length)", angle and length,
              f"{prev} -> {new}")
        dlg._history.undo()
        dlg.table.select_row(1)                       # (30, 10): a point after it
        _click(dlg, _vp(dlg, 30.2, -0.2), Qt.ControlModifier | shift)
        new = _rows(dlg)[2]
        check("T: ... and snaps to where the locked direction crosses another line "
              "shown (profile line 2, y = 0, straight below (30, 10))",
              new == (30.0, 0.0), str(_rows(dlg)))
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# AD. Lining up with a vertex (part of Points)
# --------------------------------------------------------------------------- #
def _green_share(dlg, a, b, n=40):
    """The share of ``n`` pixels along the screen line from data point ``a`` to
    ``b`` (ends left out) with a green-dominant pixel within one pixel of them:
    how much of a dashed guide is on screen there (its antialiased edges blend
    the snap green with the white under it, so the test is the hue, not the
    exact color)."""
    img = dlg._preview.canvas.view.viewport().grab().toImage()
    pa, pb = _vp(dlg, *a), _vp(dlg, *b)
    hits = 0
    for k in range(1, n):
        t = k / n
        x = round(pa.x() + t * (pb.x() - pa.x()))
        y = round(pa.y() + t * (pb.y() - pa.y()))
        green = False
        for ox in (-1, 0, 1):
            for oy in (-1, 0, 1):
                c = img.pixelColor(x + ox, y + oy)
                green |= c.green() - c.red() > 25 and c.green() - c.blue() > 25
        hits += green
    return hits / (n - 1)


def check_align(tmp):
    """Points lines a point up with a vertex: the pointer within TOL_PX of a
    vertex's x takes that x exactly and keeps its own y (and the same for y), with
    a dashed green guide from the vertex; both ways, the guides' crossing; near a
    line, where the guide crosses it; on the selected item's edge, the + there;
    with Shift's lock, where the locked direction crosses the guide; with Grid on,
    the free coordinate on the grid. Points off or Option held: no lining up."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import ProfileEditor
    from studio.vertex_edit import TOL_PX, round_step
    sd = _load(PROFILE_FILE, tmp)       # lines (0,0)(30,10)(50,10); y 0,-4,-6 from -20 to 50
    dlg = _open(ProfileEditor().build(sd, None))
    ve = dlg._vertex_edit
    c = dlg._preview.canvas
    add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line")
    try:
        if dlg.width() < POLY_SIZE[0] or dlg.height() < POLY_SIZE[1]:
            dlg.resize(max(dlg.width(), POLY_SIZE[0]), max(dlg.height(), POLY_SIZE[1]))
            _rerender(dlg)
        px = _pixel(dlg, _vp(dlg, 10.0, 0.0))
        check("AD: the test spots are clear of other snaps at this zoom (each 3.8 "
              "units or more from any line or vertex it is not meant to meet)",
              3.5 > TOL_PX * px, f"reach {TOL_PX * px:.3g}")

        # Norm's case: a new line started 3 px right of x = 0, in open space.
        add.click()
        _settle()
        q = _vp(dlg, 0.0, 14.0, dx=3)
        _mouse(dlg, "move", q)
        m = ve.overlay.marks()
        snap = m["snap"] or (None, None)
        step = round_step(_pixel(dlg, q))
        check("AD: a new line's first point 3 px right of the vertex at x = 0 takes "
              "x = 0 exactly and keeps the pointer's y (square marker)",
              snap[0] == "align" and snap[1][0] == 0.0 and abs(snap[1][1] - 14.0) <= 2 * step,
              repr(snap))
        check("AD: ... with one guide, from that vertex (0, 0) up to the point",
              m["guides"] == [((0.0, 0.0), snap[1])], repr(m["guides"]))
        box = c.coord_box()
        check("AD: ... and the coordinate box shows x 0 with the square marker",
              _coord_values(c)[0] == 0.0 and box._kind == "align",
              f"{c.coords_plain()!r} {box._kind}")
        share = _green_share(dlg, (0.0, 0.0), snap[1])
        _mouse(dlg, "move", _vp(dlg, -10.0, 6.0))
        bare = _green_share(dlg, (0.0, 0.0), snap[1])
        check("AD: ... the guide is drawn: a dashed green line from the vertex to "
              "the point, gone when the pointer moves off (the other lines it crosses "
              "are there either way)", share > 0.5 and share - bare > 0.4,
              f"{share:.0%} of the line green, {bare:.0%} without the guide")
        _mouse(dlg, "move", q)
        _click(dlg, q)
        check("AD: ... and the click writes that point", _rows(dlg) == [snap[1]],
              str(_rows(dlg)))

        # Both ways: x with the point just placed (the nearest in y of the two
        # vertices at x = 0), y with (30, 10).
        first = _rows(dlg)[0]
        q = _vp(dlg, 0.0, 10.0, dx=3, dy=3)
        _mouse(dlg, "move", q)
        m = ve.overlay.marks()
        check("AD: lined up both ways (x with the first point, the nearer of the two "
              "at x = 0; y with (30, 10)) the point is where the two guides cross, "
              "exactly",
              m["snap"] == ("align", (0.0, 10.0))
              and sorted(m["guides"]) == sorted([(first, (0.0, 10.0)),
                                                 ((30.0, 10.0), (0.0, 10.0))]),
              f"{m['snap']} {m['guides']}")
        _key(dlg, Qt.Key_Escape)
        _settle()

        add.click()
        _settle()
        # Near a line: where the guide through (30, 10) crosses the y = 0 line.
        q = _vp(dlg, 30.0, 0.0, dx=3, dy=-2)
        _mouse(dlg, "move", q)
        m = ve.overlay.marks()
        check("AD: near a line, the point is where the guide crosses it, exactly "
              "(diamond marker)",
              m["snap"] == ("line", (30.0, 0.0))
              and m["guides"] == [((30.0, 10.0), (30.0, 0.0))],
              f"{m['snap']} {m['guides']}")

        # Grid on: the free coordinate on the grid.
        ve.bar.snap_grid.setChecked(True)
        ve.bar.set_step_index(2)                      # 1.0
        q = _vp(dlg, 30.0, 5.37, dx=3)
        _mouse(dlg, "move", q)
        m = ve.overlay.marks()
        check("AD: with Grid on, a point lined up in x takes the grid's y",
              m["snap"] == ("align", (30.0, 5.0)), repr(m["snap"]))
        ve.bar.snap_grid.setChecked(False)

        # Points off, or Option held: no lining up.
        _mouse(dlg, "move", q, Qt.AltModifier)
        m = ve.overlay.marks()
        check("AD: holding Option places freely (no lining up, no guide)",
              m["snap"][0] == "free" and m["snap"][1][0] != 30.0 and not m["guides"],
              f"{m['snap']} {m['guides']}")
        ve.bar.snap_points.setChecked(False)
        _mouse(dlg, "move", q)
        m = ve.overlay.marks()
        check("AD: with Points off there is no lining up either",
              m["snap"][0] == "free" and m["snap"][1][0] != 30.0 and not m["guides"],
              f"{m['snap']} {m['guides']}")
        ve.bar.snap_points.setChecked(True)
        _mouse(dlg, "move", _vp(dlg, -10.0, 6.0))
        check("AD: in open space, lined up with nothing, no guide is drawn",
              not ve.overlay.marks()["guides"], repr(ve.overlay.marks()["guides"]))

        # Shift's lock: the locked direction where it crosses the guide.
        _click(dlg, _vp(dlg, -10.0, 6.0))
        prev = _rows(dlg)[-1]
        q = _vp(dlg, 30.0, prev[1], dx=3, dy=-2)
        _mouse(dlg, "move", q, Qt.ShiftModifier)
        m = ve.overlay.marks()
        check("AD: with Shift's lock (level here), the point is where the locked "
              "direction crosses the guide through (30, 10)",
              m["snap"] == ("align", (30.0, prev[1]))
              and m["guides"] == [((30.0, 10.0), (30.0, prev[1]))],
              f"from {prev}: {m['snap']} {m['guides']}")
        _key(dlg, Qt.Key_Escape)
        _settle()

        # A dragged vertex lines up too (its own segments are not targets).
        dlg.list.setCurrentRow(0)
        _rerender(dlg)
        dlg.table.select_row(1)
        a, q = _vp(dlg, 30.0, 10.0), _vp(dlg, 0.0, 5.0, dx=3)
        _mouse(dlg, "move", a)
        _mouse(dlg, "press", a)
        _mouse(dlg, "move", _vp(dlg, 15.0, 7.0), held=True)
        _mouse(dlg, "move", q, held=True)
        m = ve.overlay.marks()
        _mouse(dlg, "release", q)
        got = _rows(dlg)[1]
        check("AD: a dragged vertex lines up with its line's first point, x = 0, "
              "shown by the guide while dragging",
              got[0] == 0.0 and abs(got[1] - 5.0) < 0.5
              and m["guides"] == [((0.0, 0.0), got)], f"{got} {m['guides']}")
        dlg._history.undo()
        _rerender(dlg)

        # On the selected item's own edge: the + where the guide crosses it.
        dlg.list.setCurrentRow(1)                     # y = 0 from -20 to 50
        _rerender(dlg)
        q = _vp(dlg, 30.0, 0.0, dx=3, dy=1)
        _mouse(dlg, "move", q)
        m = ve.overlay.marks()
        check("AD: on an edge of the selected line the + goes where the guide "
              "through (30, 10) crosses it (square round the +)",
              m["plus"] == ((30.0, 0.0), "align")
              and m["guides"] == [((30.0, 10.0), (30.0, 0.0))],
              f"{m['plus']} {m['guides']}")
        before = _rows(dlg)
        _click(dlg, q)
        check("AD: ... and the click inserts exactly (30, 0)",
              _rows(dlg) == [before[0], (30.0, 0.0), before[1]], str(_rows(dlg)))
        dlg._history.undo()
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# AE. Only what the preview shows is snapped to
# --------------------------------------------------------------------------- #
def check_visible_only(tmp):
    """An editor snaps and lines up only to what its preview shows. The profile
    model's piezometric line (y = -2, from x = -20 to 50) is drawn in the
    piezometric-line editor only: the profile-line and non-circular editors pass
    it over. The section (profile lines and the max-depth line) is drawn in the
    non-circular and piezometric-line editors and is snapped to there. A vertex
    scrolled out of view is not lined up with."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import CATEGORY_EDITORS, ProfileEditor
    sd = _load(PROFILE_FILE, tmp)
    check("AE: the model has a piezometric line at y = -2 from x = -20 to 50",
          [tuple(p) for p in sd.get("piezo_line") or []] == [(-20.0, -2.0), (50.0, -2.0)],
          repr(sd.get("piezo_line")))

    def snap_at(dlg, x, y, dx=0, dy=0, mods=None):
        _mouse(dlg, "move", _vp(dlg, x, y, dx=dx, dy=dy), mods)
        m = dlg._vertex_edit.overlay.marks()
        return m["snap"], m["guides"], m["plus"]

    # Profile lines: the piezometric line is not drawn, so it is no target. A new
    # line being drawn: its first point has no x range to keep to.
    dlg = _open(ProfileEditor().build(sd, None))
    try:
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line").click()
        _settle()
        snap, guides, _p = snap_at(dlg, 45.0, -2.0, dy=-2)
        check("AE: Profile lines: near the piezometric line (not drawn there) a point "
              "is not snapped onto it",
              snap is not None and snap[1][1] != -2.0
              and all(g[0][1] != -2.0 for g in guides), f"{snap} {guides}")
        snap, guides, _p = snap_at(dlg, 50.0, -2.0, dx=3, dy=-3)
        check("AE: ... nor lined up with its end (50, -2): only with the profile "
              "lines' ends at x = 50",
              snap is not None and snap[1][1] != -2.0
              and all(g[0][1] != -2.0 for g in guides), f"{snap} {guides}")

        # Zoomed in so that (30, 10) is above the view: no guide from it.
        c = dlg._preview.canvas
        snap, guides, _p = snap_at(dlg, 30.0, 3.0, dx=3)
        check("AE: at Fit, a point 3 px right of x = 30 lines up with (30, 10)",
              guides == [((30.0, 10.0), snap[1])], f"{snap} {guides}")
        vp = c.view.viewport().rect()
        for _ in range(16):                 # in until (30, 10) is off the top
            c.zoom_in()
            _settle(5)
            c.view.centerOn(c.view.mapToScene(_vp(dlg, 30.0, 2.0)))
            _settle(5)
            if not vp.contains(_vp(dlg, 30.0, 10.0)):
                break
        _rerender(dlg)
        off = _vp(dlg, 30.0, 10.0)
        snap, guides, _p = snap_at(dlg, 30.0, 3.0, dx=3)
        check("AE: zoomed in with (30, 10) out of view, the same point is not lined "
              "up with it",
              not vp.contains(off) and not guides and snap[1][0] != 30.0,
              f"(30, 10) at {off.x()},{off.y()} in {vp.width()}x{vp.height()}; "
              f"{snap} {guides}")
        c.fit()
        _settle()
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Non-circular surface: the section is drawn, the piezometric line is not.
    dlg = _open(CATEGORY_EDITORS["non_circ"].build(dict(sd, non_circ=[]), None))
    try:
        check("AE: Non-circular surface: an empty surface starts drawing",
              dlg._vertex_edit.drawing)
        snap, guides, _p = snap_at(dlg, 10.0, -2.0, dy=-2)
        check("AE: ... near the piezometric line (not drawn there) it is not snapped "
              "onto", snap[1][1] != -2.0 and all(g[0][1] != -2.0 for g in guides),
              f"{snap} {guides}")
        snap, guides, _p = snap_at(dlg, 10.0, -4.0, dy=-2)
        check("AE: ... near a profile line (drawn) it lands on it",
              snap[0] == "line" and snap[1][1] == -4.0, repr(snap))
        snap, guides, _p = snap_at(dlg, 10.0, -10.0, dy=-2)
        check("AE: ... and near the max-depth line (drawn) it lands on that",
              snap[0] == "line" and snap[1][1] == -10.0, repr(snap))
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Piezometric lines: its own lines and the section, max-depth line included.
    dlg = _open(CATEGORY_EDITORS["piezo"].build(sd, None))
    try:
        _drag(dlg, _vp(dlg, 50.0, -2.0), _vp(dlg, 45.0, -10.0, dy=-2))
        got = _piezo_rows(dlg, 0)[-1]
        check("AE: Piezometric lines: a vertex dropped near the max-depth line "
              "(drawn there) lands on it", got[1] == -10.0 and abs(got[0] - 45.0) < 1.0,
              repr(got))
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# AF. The zoom buttons zoom about the middle of the view
# --------------------------------------------------------------------------- #
def check_zoom_buttons_middle(tmp):
    """The zoom-in and zoom-out buttons keep the middle of the view where it is,
    on the first click too: just opened, after the preview's pane is resized by
    its splitter (a redraw at a new size), and over several clicks (no creep).
    They used to zoom about a centre the view remembered from its last scroll,
    which those redraws left stale: the first click jumped elsewhere."""
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QSplitter
    from studio.editors import ProfileEditor
    sd = _load(PROFILE_FILE, tmp)

    def run(label, prep):
        dlg = _open(ProfileEditor().build(sd, None))
        c = dlg._preview.canvas
        try:
            prep(dlg)
            vp = c.view.viewport().rect()
            mid = QPoint(vp.width() // 2, vp.height() // 2)
            px = _pixel(dlg, mid)
            start = c._viewport_to_data(mid, clip=False)
            seen = []
            for zoom in (c.zoom_in, c.zoom_in, c.zoom_in, c.zoom_out):
                zoom()
                _settle(60)
                seen.append(c._viewport_to_data(mid, clip=False))
            worst = max(math.hypot(p[0] - start[0], p[1] - start[1]) for p in seen) / px
            check(f"AF: the zoom buttons keep the middle of the view ({label}), "
                  "first click included", worst <= 3.0,
                  f"start {start}, then {[tuple(round(v, 2) for v in p) for p in seen]}; "
                  f"worst {worst:.1f} px")
        finally:
            dlg.reject()
            dlg.deleteLater()

    run("just opened", lambda d: None)

    def split(d):
        sp = d.findChildren(QSplitter)[0]
        s = sp.sizes()
        sp.setSizes([s[0] + 200] + s[1:-1] + [s[-1] - 200])
        _rerender(d)
    run("after the splitter is moved", split)


# --------------------------------------------------------------------------- #
# AG. Overlay polygons in a profile-line model
# --------------------------------------------------------------------------- #
def check_deselect(tmp):
    from PySide6.QtCore import Qt
    from studio.editors import NonCircEditor, PiezoEditor
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    try:
        rows = _rows(dlg)
        _click(dlg, _vp(dlg, *rows[1]))
        check("AH: (Polygons) a click on a vertex selects it, with its marker",
              dlg.table.selected_row() == 1 and ve.selection.point == rows[1])
        _click(dlg, _vp(dlg, *_frac(dlg, 0.5, 0.05)))
        check("AH: (Polygons) a click on empty space selects no point: no row, no "
              "marker, the same polygon",
              dlg.table.selected_row() == -1 and ve.selection.point is None
              and dlg.list.currentRow() == 0,
              f"row {dlg.table.selected_row()}, marker {ve.selection.point}, "
              f"polygon {dlg.list.currentRow()}")
        n_poly = dlg.list.count()
        _key(dlg, Qt.Key_Delete)
        gone = dlg.list.count() == n_poly - 1
        dlg._history.undo()
        _settle()
        check("AH: ... and Delete then removes the whole polygon (Norm 1027a), which "
              "Undo puts back", gone and dlg.list.count() == n_poly
              and _rows(dlg) == rows, f"gone {gone}, {dlg.list.count()} of {n_poly}")
        _click(dlg, _vp(dlg, *rows[1]))
        _click(dlg, _vp(dlg, 10.0, 5.0))
        k = dlg.list.currentRow()
        check("AH: (Polygons) a click inside another polygon selects that polygon "
              "and no point",
              k not in (-1, 0) and dlg.table.selected_row() == -1
              and ve.selection.point is None,
              f"polygon {k}, row {dlg.table.selected_row()}")
        _rerender(dlg)
        corner = _rows(dlg)[0]
        _click(dlg, _vp(dlg, *corner))
        sel = dlg.table.selected_row()
        _click(dlg, _vp(dlg, 10.0, 5.0))
        check("AH: (Polygons) a click inside the selected polygon, away from its "
              "points and edges, selects no point and keeps the polygon",
              sel == 0 and dlg.table.selected_row() == -1
              and ve.selection.point is None and dlg.list.currentRow() == k,
              f"selected first {sel}; then row {dlg.table.selected_row()}, "
              f"marker {ve.selection.point}, polygon {dlg.list.currentRow()}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    sd = _load(PROFILE_FILE, tmp)
    dlg = _open(PiezoEditor().build(sd, None))
    ve = dlg._vertex_edit
    try:
        line = _piezo_rows(dlg, 0)
        _click(dlg, _vp(dlg, *line[0]))
        check("AH: (Piezometric lines) a click on a vertex selects it",
              dlg._editables[0].selected_row() == 0 and ve.selection.point == line[0])
        _click(dlg, _vp(dlg, *_frac(dlg, 0.5, 0.05)))
        check("AH: (Piezometric lines) a click on empty space selects no point",
              dlg._editables[0].selected_row() == -1 and ve.selection.point is None,
              f"row {dlg._editables[0].selected_row()}, marker {ve.selection.point}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    sd = _load(NONCIRC_FILE, tmp)
    dlg = _open(NonCircEditor().build(sd, None))
    ve = dlg._vertex_edit
    try:
        pts = [(r["X"], r["Y"]) for r in dlg.result_rows()]
        _click(dlg, _vp(dlg, *pts[1]))
        check("AH: (Non-circular surface) a click on a vertex selects it",
              dlg._editable.selected_row() == 1 and ve.selection.point == pts[1])
        _click(dlg, _vp(dlg, *_frac(dlg, 0.5, 0.05)))
        check("AH: (Non-circular surface) a click on empty space selects no point",
              dlg._editable.selected_row() == -1 and ve.selection.point is None,
              f"row {dlg._editable.selected_row()}, marker {ve.selection.point}")
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_axis_labels(tmp):
    from studio.canvas import PreviewPane
    from studio.editors import CATEGORY_EDITORS
    from studio.network_dialog import BuildNetworkDialog
    keys = ("circles", "non_circ", "piezo", "dloads", "seep_bc", "piles", "reinforce",
            "joints", "line_loads", "profile")

    def labels(dlg):
        """(xlabel, ylabel) of every section preview in ``dlg``, drawn now."""
        dlg.show()
        _settle(5)
        got = []
        for pane in dlg.findChildren(PreviewPane):
            if not pane._section or not pane.isVisible():
                continue                 # a hidden view's preview draws when shown
            pane.refresh_now()
            for _ in range(60):
                _settle(2)
                if pane.canvas.figure.axes:
                    break
            if not pane.canvas.figure.axes:
                got.append("not drawn")
                continue
            ax = pane.canvas.figure.axes[0]
            got.append((ax.get_xlabel(), ax.get_ylabel()))
        return got

    for unit_system, want in (("imperial", ("x (ft)", "y (ft)")), (None, ("x", "y"))):
        sd = _load(PROFILE_FILE, tmp)
        sd["unit_system"] = unit_system
        bad = []
        for key in keys:
            dlg = CATEGORY_EDITORS[key].build(sd, None)
            try:
                got = labels(dlg)
                if not got or any(g != want for g in got):
                    bad.append(f"{key}: {got}")
            finally:
                dlg.reject()
                dlg.deleteLater()
        poly = _load(POLY_FILE, tmp)
        poly["unit_system"] = unit_system
        for name, make in (("polygons", lambda: CATEGORY_EDITORS["polygons"].build(poly, None)),
                           ("build network", lambda: BuildNetworkDialog(poly))):
            dlg = make()
            try:
                got = labels(dlg)
                if not got or any(g != want for g in got):
                    bad.append(f"{name}: {got}")
            finally:
                dlg.reject()
                dlg.deleteLater()
        check(f"AI: every editor preview labels its axes {want[0]!r} and {want[1]!r} "
              f"({unit_system or 'no unit system declared'})", not bad, "; ".join(bad))


def check_profile_overlays(tmp):
    """A profile-line model's material zones are its profile lines', so its
    polygon sheet holds only overlays. The Inputs list says "Polygons (overlay)"
    with their count (no separate SSR zones row), and the polygon editor offers
    only the overlay Types (never 'material'), draws the profile lines under them
    and snaps to them; OK writes the overlay and leaves the profile lines and the
    zones built from them alone; the file saves and reloads with it; a click on
    the zone in the main plot opens it. A polygon-based model is unchanged."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import PolygonEditor
    from studio.main_window import CATEGORY_ROLE, MainWindow
    from studio.picking import pick_category
    from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
    sd = _load(PROFILE_FILE, tmp)
    lines0 = copy.deepcopy(sd["profile_lines"])
    zones0 = [list(p["polygon"].exterior.coords) for p in sd["polygons"]]
    check("AG: a profile-line model is edited as overlays only",
          PolygonEditor.overlay_only(sd) and not sd.get("ssr_zones"))
    dlg = _open(PolygonEditor().build(sd, None))
    ve = dlg._vertex_edit
    try:
        words = [dlg.type_combo.itemText(i) for i in range(dlg.type_combo.count())]
        check("AG: its polygon editor is 'Polygons (overlay)', lists none of the zones "
              "built from the profile lines, and offers no 'material' Type",
              dlg.windowTitle() == "Polygons (overlay)" and dlg.list.count() == 0
              and words == ["ssr reduce", "ssr hold", "ssr elastic", "refine", "joints"],
              f"{dlg.windowTitle()!r}, {dlg.list.count()} item(s), {words}")
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon").click()
        _settle()
        check("AG: Add polygon starts an overlay (the first Type), with no material",
              dlg._lines[-1]["kind"] == "reduce" and dlg._lines[-1]["mat_id"] is None
              and not dlg.mat_combo.isEnabled() and ve.drawing,
              repr(dlg._lines[-1]))
        dlg.type_combo.setCurrentIndex(1)                     # ssr hold
        ring = [(-20.0, -4.0), (50.0, -4.0), (50.0, -6.0), (-20.0, -6.0)]
        for p in ring:
            _click(dlg, _vp(dlg, *p, dx=2, dy=-2))
        _key(dlg, Qt.Key_Return)
        check("AG: its points snap to the profile lines' ends, drawn under it",
              _rows(dlg) == ring, str(_rows(dlg)))
        dlg.accept()
        PolygonEditor().apply(sd, dlg)
        zones = sd.get("ssr_zones") or []
        check("AG: OK writes the SSR hold zone and leaves the profile lines and the "
              "zones built from them as they were",
              len(zones) == 1 and zones[0]["kind"] == "hold"
              and [tuple(c) for c in zones[0]["polygon"]] == ring
              and sd["profile_lines"] == lines0
              and [list(p["polygon"].exterior.coords) for p in sd["polygons"]] == zones0,
              repr(zones))
    finally:
        dlg.deleteLater()

    out = os.path.join(tmp, "profile_overlay.xlsx")
    with contextlib.redirect_stdout(io.StringIO()):
        save_slope_data_to_xlsx(sd, out)
        back = load_slope_data(out)
    check("AG: the file saves and reloads with the zone and its profile lines",
          [z["kind"] for z in back.get("ssr_zones") or []] == ["hold"]
          and len(back["profile_lines"]) == len(lines0), repr(back.get("ssr_zones")))
    # Its right edge (x = 50 between the profile lines at -4 and -6) is its own.
    hit = pick_category(back, 50.0 + 1e-3, -5.0, 0.2)
    check("AG: a click on the zone's edge in the main plot opens it: row 0 of the "
          "overlay editor (no zones ahead of it there)", hit == ("polygons", 0),
          repr(hit))

    mw = MainWindow()
    try:
        mw.open_path(out)
        _settle(40)
        rows = {}
        for i in range(mw.inputs_tree.topLevelItemCount()):
            it = mw.inputs_tree.topLevelItem(i)
            rows[it.text(0)] = (it.text(1), it.data(0, CATEGORY_ROLE))
        check("AG: the Inputs list has 'Polygons (overlay)' with its count, opening "
              "the polygon editor, and no separate SSR zones row",
              rows.get("Polygons (overlay)") == ("1", "polygons")
              and "Polygons" not in rows and "SSR zones" not in rows, repr(rows))
    finally:
        mw.close()
        mw.deleteLater()
        _settle()

    # The Inputs list's geometry rows, one row per sheet, in the three states a
    # model can be in (1014a): polygon zones (Profile lines greyed, saying why),
    # profile lines (above), and no material zones yet with an overlay only.
    from PySide6.QtGui import QPalette
    zone = {"kind": "hold", "polygon": [(0.0, 0.0), (5.0, 0.0), (5.0, 3.0)],
            "label": "SSR hold", "size": None}
    poly = _load(POLY_FILE, tmp)
    states = {
        "polygon zones": dict(poly, ssr_zones=[zone]),
        "no material zones yet": dict(poly, polygons=[], profile_lines=[],
                                      ssr_zones=[zone]),
    }
    mw = MainWindow()
    try:
        grey = mw.inputs_tree.palette().color(QPalette.Disabled, QPalette.Text)
        for label, d in states.items():
            mw.doc.slope_data = d
            mw._populate_inputs_tree()
            rows = {}
            for i in range(mw.inputs_tree.topLevelItemCount()):
                it = mw.inputs_tree.topLevelItem(i)
                rows[it.text(0)] = it
            pl, pg = rows.get("Profile lines"), rows.get("Polygons")
            if label == "polygon zones":
                check("AG: a polygon model: one 'Polygons' row counting the zones and "
                      "the overlay together (no SSR zones row); Profile lines greyed, "
                      "not openable, its tooltip saying why",
                      pg is not None and pg.text(1) == str(len(poly["polygons"]) + 1)
                      and "SSR zones" not in rows and pl.data(0, CATEGORY_ROLE) is None
                      and pl.foreground(0).color() == grey
                      and "material zones are polygons" in pl.toolTip(0),
                      f"Polygons {pg and pg.text(1)}, rows {sorted(rows)}, "
                      f"Profile lines tip {pl.toolTip(0)!r}")
            else:
                check("AG: no material zones yet, an overlay only: both geometry rows "
                      "open, and 'Polygons' counts the overlay",
                      pg is not None and pg.text(1) == "1"
                      and pg.data(0, CATEGORY_ROLE) == "polygons"
                      and pl.data(0, CATEGORY_ROLE) == "profile"
                      and "Polygons (overlay)" not in rows,
                      f"rows {sorted(rows)}, Polygons {pg and pg.text(1)}")
    finally:
        mw.close()
        mw.deleteLater()
        _settle()

    dlg = _open(PolygonEditor().build(poly, None))
    try:
        words = [dlg.type_combo.itemText(i) for i in range(dlg.type_combo.count())]
        check("AG: a polygon-based model's editor is unchanged ('Polygons', with "
              "'material' first)", dlg.windowTitle() == "Polygons"
              and words[0] == "material" and dlg.list.count() >= len(poly["polygons"]),
              f"{dlg.windowTitle()!r} {words}")
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# U. Starting an empty item places nothing; a blank row is no point
# --------------------------------------------------------------------------- #
def check_empty_start(tmp):
    from PySide6.QtWidgets import QDialog, QPushButton
    from studio.editors import (CATEGORY_EDITORS, PolygonEditor, ProfileEditor, _xy)
    poly = _load(POLY_FILE, tmp)
    prof = _load(PROFILE_FILE, tmp)
    nonc = _load(NONCIRC_FILE, tmp)

    def first_click(dlg, rows_fn, name, at=(10.0, 26.0)):
        ve = dlg._vertex_edit
        before = rows_fn()
        _mouse(dlg, "move", _vp(dlg, *at))
        marks = ve.overlay.marks()
        shown = marks["snap"][1] if marks["snap"] else None
        check(f"U ({name}): drawing an item with no points: one blank row, nothing "
              f"anchored, before the first click",
              ve.drawing and _blank_only(before) and not marks["rubber"],
              f"rows {before}, rubber {marks['rubber']}")
        _click(dlg, _vp(dlg, *at))
        after = rows_fn()
        check(f"U ({name}): the first click places one point, exactly where the "
              f"marker showed", after == [shown], f"{after} vs {shown}")

    # Polygons and Profile lines: the Add button.
    for name, build, label, xy in (
            ("Polygons", lambda: PolygonEditor().build(poly, None), "Add polygon",
             (10.0, 26.0)),
            ("Profile lines", lambda: ProfileEditor().build(prof, None), "Add line",
             (-10.0, 8.0))):
        dlg = _open(build())
        try:
            next(b for b in dlg.findChildren(QPushButton) if b.text() == label).click()
            _settle()
            first_click(dlg, lambda: _rows(dlg), name, xy)
        finally:
            dlg.reject()
            dlg.deleteLater()

    # Piezometric lines, both empty: drawing starts on each tab.
    sd = dict(prof, piezo_line=[], piezo_line2=[])
    dlg = _open(CATEGORY_EDITORS["piezo"].build(sd, None))
    try:
        first_click(dlg, lambda: _piezo_rows(dlg, 0), "Piezometric line 1", (-10.0, 8.0))
        dlg._tabs.setCurrentIndex(1)
        _rerender(dlg)
        first_click(dlg, lambda: _piezo_rows(dlg, 1), "Piezometric line 2", (10.0, 8.0))
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Non-circular surface, empty.
    sd = dict(nonc, non_circ=[])
    dlg = _open(CATEGORY_EDITORS["non_circ"].build(sd, None))
    try:
        first_click(dlg, lambda: [(r["X"], r["Y"]) for r in dlg.result_rows()],
                    "Non-circular surface", (10.0, -2.0))
    finally:
        dlg.reject()
        dlg.deleteLater()

    # OK on an untouched empty item, and on a row added (to type into) but left
    # blank, writes no point at all — never (0, 0).
    def no_origin(pts):
        return all(tuple(map(float, p)) != (0.0, 0.0) for p in pts)

    sd = dict(nonc, non_circ=[])
    editor = CATEGORY_EDITORS["non_circ"]
    dlg = editor.build(sd, None)
    dlg.accept()
    editor.apply(sd, dlg)
    check("U: OK on an untouched empty non-circular surface writes no point",
          sd["non_circ"] == [], str(sd["non_circ"]))
    dlg = editor.build(sd, None)
    dlg._editable._add_row()
    blank = dlg.result_rows()[0]
    dlg.accept()
    editor.apply(sd, dlg)
    check("U: a non-circular row added with Add row is blank, not (0, 0), is no "
          "point in the preview, and OK does not save it",
          _xy(blank, "X", "Y") is None and sd["non_circ"] == [], str(blank))

    sd = dict(prof, piezo_line=[], piezo_line2=[])
    editor = CATEGORY_EDITORS["piezo"]
    dlg = editor.build(sd, None)
    dlg._editables[1]._add_row()
    dlg.accept()
    editor.apply(sd, dlg)
    check("U: OK on empty piezometric lines (one with a blank row added) writes no "
          "point", sd["piezo_line"] == [] and sd["piezo_line2"] == [],
          f"{sd['piezo_line']} / {sd['piezo_line2']}")

    sd = dict(prof)
    editor = ProfileEditor()
    dlg = editor.build(sd, None)
    dlg._add_line()
    dlg.table._add_row()
    lines = dlg.result_lines()
    check("U: a new profile line with a blank row added saves no vertex for it "
          "(no (0, 0))", lines[-1]["coords"] == [], str(lines[-1]))
    dlg.reject()

    # The ordering check on OK reads the real points: a line that turns back
    # across a blank row is still refused, naming the table rows.
    sd = dict(prof, profile_lines=[])
    dlg = ProfileEditor().build(sd, None)
    dlg._add_line()
    for _ in range(3):
        dlg.table._add_row()
    for r, (x, y) in ((0, (20, 5)), (2, (10, 5))):
        dlg.table.table.item(r, 0).setText(str(x))
        dlg.table.table.item(r, 1).setText(str(y))
    with _warnings() as seen:
        dlg.accept()
    check("U: a profile line that turns back across a blank row is refused on OK "
          "(the blank row hides nothing), naming the table rows",
          dlg.result() != QDialog.Accepted and seen
          and "point 3 (10, 5) lies to the left of point 1 (20, 5)" in seen[0],
          str(seen))
    dlg.deleteLater()

    # A blank row added while drawing anchors nothing: the next click is the
    # line's first real point, with no rubber band from the origin.
    sd = dict(nonc, non_circ=[])
    dlg = _open(CATEGORY_EDITORS["non_circ"].build(sd, None))
    try:
        dlg._editable._add_row()
        _settle()
        _mouse(dlg, "move", _vp(dlg, 10.0, -2.0))
        rub = dlg._vertex_edit.overlay.marks()["rubber"]
        _click(dlg, _vp(dlg, 10.0, -2.0))
        pts = [_xy(r, "X", "Y") for r in dlg.result_rows()]
        check("U: a blank row in the table anchors no rubber band, and the click "
              "after it is the surface's only point",
              not rub and [p for p in pts if p is not None] != []
              and len([p for p in pts if p is not None]) == 1
              and no_origin([p for p in pts if p is not None]), f"{pts}, {rub}")
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# V. Backspace (and Undo) while drawing take back the last point
# --------------------------------------------------------------------------- #
def _key_event(dlg, kind, key, mods=None, repeat=False):
    """One key press or release on the preview's view (``kind`` "press"/"release")."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication
    mods = Qt.NoModifier if mods is None else mods
    typ = QEvent.KeyPress if kind == "press" else QEvent.KeyRelease
    ev = QKeyEvent(typ, key, mods, "", repeat)
    QApplication.sendEvent(dlg._preview.canvas.view, ev)
    return ev


def _room(canvas, n):
    """A horizontal drag of ``n`` px that the view has room to pan: dragging left
    scrolls right, so toward whichever end of the scroll range is farther."""
    from PySide6.QtCore import QPoint
    hb = canvas.view.horizontalScrollBar()
    return QPoint(-n, 0) if hb.maximum() - hb.value() >= hb.value() - hb.minimum() \
        else QPoint(n, 0)


def _frac(dlg, fx, fy):
    """The data point at fractions (fx, fy) of the plot's area on screen (from the
    top left): on the plot whatever size a remembered dialog opens at."""
    from PySide6.QtCore import QPoint
    c = dlg._preview.canvas
    r = c._visible_plot_rect()
    return c._viewport_to_data(QPoint(r.left() + int(r.width() * fx),
                                      r.top() + int(r.height() * fy)), clip=False)


def _draw_points(dlg, pts):
    """Click each data point while drawing; the placed points as the markers
    showed them."""
    ve = dlg._vertex_edit
    shown = []
    for q in pts:
        _mouse(dlg, "move", _vp(dlg, *q))
        m = ve.overlay.marks()["snap"]
        shown.append(m[1] if m else None)
        _click(dlg, _vp(dlg, *q))
    return shown


def check_generate_ends_drawing(tmp):
    """AJ: an empty non-circular surface opens drawing; Generate fills the table
    and ends it, so the next click on the preview adds nothing after the rows and
    the drawing prompt goes from the caption."""
    from studio.editors import CATEGORY_EDITORS
    nonc = _load(NONCIRC_FILE, tmp)
    sd = dict(nonc, non_circ=[])
    dlg = _open(CATEGORY_EDITORS["non_circ"].build(sd, None))
    try:
        ve = dlg._vertex_edit
        drawing0 = ve.drawing
        caption0 = dlg._preview.caption_text()
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()):
            dlg._run_generate()
        _settle()
        rows = [(r["X"], r["Y"]) for r in dlg.result_rows()]
        caption1 = dlg._preview.caption_text()
        check("AJ: an empty surface draws; Generate fills it and drawing ends, the "
              "tip gone and no point selected",
              drawing0 and not ve.drawing and len(rows) >= 3
              and ve.step_tip() is None and caption1 == caption0
              and dlg._editable.selected_row() in (None, -1),
              f"drawing {drawing0} -> {ve.drawing}, {len(rows)} rows, caption "
              f"{caption1[:50]!r}, selected {dlg._editable.selected_row()}")
        x0, y0 = rows[0]
        _click(dlg, _vp(dlg, x0 - 5.0, y0 + 5.0))
        after = [(r["X"], r["Y"]) for r in dlg.result_rows()]
        check("AJ: ... and a click on the preview after it adds no point",
              after == rows, f"{len(rows)} -> {len(after)} rows")
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_line_grid(tmp):
    """AK: with Grid on, a point snapped onto a line has its coordinate along the
    line on the grid (x on a line flatter than 45 degrees) and stays exactly on the
    line; the + on the selected line's edge the same. With Grid off it keeps the
    pointer's own place along the line."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import ProfileEditor
    from studio.vertex_edit import GRID_STEPS, TOL_PX, round_step
    sd = _load(PROFILE_FILE, tmp)       # lines (0,0)(30,10)(50,10); y 0,-4,-6 from -20 to 50
    dlg = _open(ProfileEditor().build(sd, None))
    ve = dlg._vertex_edit
    add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line")
    try:
        if dlg.width() < POLY_SIZE[0] or dlg.height() < POLY_SIZE[1]:
            dlg.resize(max(dlg.width(), POLY_SIZE[0]), max(dlg.height(), POLY_SIZE[1]))
            _rerender(dlg)
        ve.bar.set_step_index(GRID_STEPS.index(5.0))
        q = _vp(dlg, 11.3, -4.0, dy=-2)
        px = _pixel(dlg, q)
        check("AK: the test spots are clear of other snaps at this zoom (x = 11.3 "
              "and 21.3 are 8.7 units or more from any vertex's x)",
              3.5 > TOL_PX * px, f"reach {TOL_PX * px:.3g}")
        add.click()
        _settle()
        _mouse(dlg, "move", q)
        snap = ve.overlay.marks()["snap"] or (None, (None, None))
        check("AK: with Grid off, a new line's point near the y = -4 line lands on "
              "it at the pointer's own x",
              snap[0] == "line" and snap[1][1] == -4.0
              and abs(snap[1][0] - 11.3) <= 2 * round_step(px), repr(snap))
        ve.bar.snap_grid.setChecked(True)
        _mouse(dlg, "move", q)
        snap = ve.overlay.marks()["snap"]
        check("AK: with Grid on (step 5) the same pointer lands on (10, -4), the "
              "grid node on the line (diamond marker)",
              snap == ("line", (10.0, -4.0)), repr(snap))
        s = _vp(dlg, 11.3, 11.3 / 3.0, dx=2)          # the ground line (0,0)-(30,10)
        _mouse(dlg, "move", s)
        snap = ve.overlay.marks()["snap"] or (None, (None, None))
        check("AK: ... on the sloping ground line, x on the grid (10) and y exactly "
              "on the line (10/3)",
              snap[0] == "line" and snap[1][0] == 10.0
              and abs(snap[1][1] - 10.0 / 3.0) < 1e-12, repr(snap))
        _mouse(dlg, "move", q)
        _click(dlg, q)
        check("AK: ... and a click writes (10, -4)", _rows(dlg) == [(10.0, -4.0)],
              str(_rows(dlg)))
        _key(dlg, Qt.Key_Escape)
        _settle()

        dlg.list.setCurrentRow(2)                     # y = -4 from -20 to 50
        _rerender(dlg)
        e = _vp(dlg, 21.3, -4.0, dy=1)
        _mouse(dlg, "move", e)
        m = ve.overlay.marks()
        check("AK: with Grid on, the + on the selected line's edge sits on the grid "
              "node (20, -4)", m["plus"] == ((20.0, -4.0), "edge"), repr(m["plus"]))
        _click(dlg, e)
        check("AK: ... and a click inserts exactly (20, -4)",
              (20.0, -4.0) in _rows(dlg), str(_rows(dlg)))
        ve.bar.snap_grid.setChecked(False)
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_typing_ends_drawing(tmp):
    """AL (Norm 1023a): a new polygon starts drawing; a block pasted into its
    table ends it, so a later click on the preview adds no point and Esc takes
    nothing away. A new profile line's drawing ends at the first cell typed, and
    Tab still carries the typing along the row."""
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QKeySequence
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QPushButton
    from studio.editors import ProfileEditor
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    try:
        n = dlg.list.count()
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon").click()
        _settle()
        drawing0 = ve.drawing
        ring = [(4.0, 18.0), (12.0, 18.0), (12.0, 24.0)]
        QApplication.clipboard().setText("\n".join(f"{x:g}\t{y:g}" for x, y in ring))
        t = dlg.table.table
        t.setFocus()
        QTest.keySequence(t, QKeySequence.Paste)
        _settle()
        caption = dlg._preview.caption_text()
        check("AL: Add polygon starts drawing; pasting a block into its table ends "
              "it, the drawing prompt gone from the caption",
              drawing0 and not ve.drawing and _rows(dlg) == ring
              and not caption.startswith("Click to place points"),
              f"drawing {drawing0} -> {ve.drawing}, rows {_rows(dlg)}, "
              f"caption {caption[:40]!r}")
        _click(dlg, _vp(dlg, 8.0, 30.0))
        check("AL: ... so a click on the preview after it adds no point",
              _rows(dlg) == ring, str(_rows(dlg)))
        _key(dlg, Qt.Key_Escape)
        _settle()
        check("AL: ... and Esc takes nothing away (the pasted polygon stays)",
              dlg.list.count() == n + 1 and _rows(dlg) == ring,
              f"{dlg.list.count()} polygons, rows {_rows(dlg)}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    sd = _load(PROFILE_FILE, tmp)
    dlg = _open(ProfileEditor().build(sd, None))
    ve = dlg._vertex_edit
    try:
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line").click()
        _settle()
        drawing0 = ve.drawing
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add point").click()
        _settle()
        still = ve.drawing
        t = dlg.table.table
        t.setFocus()
        t.setCurrentCell(0, 0)
        QTest.keyClicks(t, "7")
        QTest.keyClick(t.focusWidget() or t, Qt.Key_Tab)
        _settle()
        after_x = ve.drawing
        QTest.keyClicks(QApplication.focusWidget() or t, "3")
        QTest.keyClick(QApplication.focusWidget() or t, Qt.Key_Return)
        _settle()
        check("AL: Add line starts drawing and Add row leaves it on; the first cell "
              "typed ends it, and Tab carries the typing to y",
              drawing0 and still and not after_x
              and [r for r in _rows(dlg) if _finite(r[0])] == [(7.0, 3.0)],
              f"drawing {drawing0}/{still}/{after_x}, rows {_rows(dlg)}")
    finally:
        dlg.reject()
        dlg.deleteLater()


class _ViewShim:
    """The harness reads ``dlg._preview``: a two-view dialog's active preview."""

    def __init__(self, preview):
        self._preview = preview


def _line_view(dlg, mode):
    """Switch a two-point line editor to ``mode`` and wait for its preview: (shim,
    host, controller)."""
    dlg.set_view_mode(mode)
    preview = dlg._table_preview if mode == "table" else dlg._list_view._preview
    for _ in range(100):
        _settle(2)
        if preview.canvas.scene_transform() is not None:
            break
    _settle()
    host, ve = dlg._ve[mode]
    return _ViewShim(preview), host, ve


def _ends(dlg, i):
    r = dlg.result_rows()[i]
    return (r["x1"], r["y1"]), (r["x2"], r["y2"])


def _snaps_off(ve):
    for cb in (ve.bar.snap_points, ve.bar.snap_lines, ve.bar.snap_grid):
        cb.setChecked(False)


def check_segment_editors(tmp):
    """AM: reinforcement, piles and joints draw and edit their lines on the
    preview, in both views."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import JointsEditor, PilesEditor, ReinforcementEditor
    src = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx")
    nouns = {"reinforcement_lines": "line", "pile_lines": "pile", "joint_lines": "joint"}
    for cls, key in ((ReinforcementEditor, "reinforcement_lines"),
                     (PilesEditor, "pile_lines"), (JointsEditor, "joint_lines")):
        name = cls.label
        for mode in ("table", "list"):
            sd = _load(src, tmp)
            dlg = cls().build(sd, None)
            dlg.resize(1500, 1000)
            dlg.show()
            try:
                v, host, ve = _line_view(dlg, mode)
                if mode == "table":
                    # The table's own rows leave the picture a strip; the test
                    # needs room to place points a few pixels apart.
                    dlg._table_split.setSizes([150, 800])
                    _rerender(v)
                _snaps_off(ve)
                tag = f"AM ({name}, {mode} view)"
                n0 = len(dlg.result_rows())
                bar = dlg._table if mode == "table" else dlg._list_view
                add = next(b for b in bar.findChildren(QPushButton)
                           if b.text() == f"Add {nouns[key]}")
                add.click()
                _settle()
                cap = ve.step_tip() or ""
                check(f"{tag}: Add makes a row and starts drawing it, the tip "
                      f"saying how",
                      len(dlg.result_rows()) == n0 + 1 and ve.drawing
                      and dlg.selected_row() == n0
                      and cap.startswith("Click one end"),
                      f"rows {len(dlg.result_rows())}, drawing {ve.drawing}, "
                      f"caption {cap[:40]!r}")
                p1, p2 = (60.0, 6.0), (72.0, 2.0)
                _click(v, _vp(v, *p1))
                _mouse(v, "dbl", _vp(v, *p1))
                _mouse(v, "release", _vp(v, *p1))
                _settle()
                a, b = _ends(dlg, n0)
                check(f"{tag}: the first click places one end, and a double-click "
                      f"does not end the line there",
                      ve.drawing and _near(a, p1, 2 * _pixel(v, _vp(v, *p1)))
                      and not math.isfinite(b[0]), f"{a} {b}, drawing {ve.drawing}")
                _mouse(v, "move", _vp(v, *p2))
                _settle(4)
                box = v._preview.canvas.coords_plain()
                check(f"{tag}: while the second end is placed the box shows the "
                      f"length and angle", "L " in box and "\u2220" in box, repr(box))
                _click(v, _vp(v, *p2))
                _settle()
                a, b = _ends(dlg, n0)
                tol = 2 * _pixel(v, _vp(v, *p2))
                check(f"{tag}: the second click places the other end and drawing ends",
                      not ve.drawing and _near(a, p1, tol) and _near(b, p2, tol),
                      f"{a} {b}, drawing {ve.drawing}")
                _rerender(v)

                # an end dragged alone; Shift locks its direction to 15 degrees
                _drag(v, _vp(v, *b), _vp(v, b[0] + 4.0, b[1] - 6.0))
                _rerender(v)
                a2, b2 = _ends(dlg, n0)
                check(f"{tag}: a dragged end moves alone",
                      a2 == a and _near(b2, (b[0] + 4.0, b[1] - 6.0), tol),
                      f"{a2} {b2}")
                _drag(v, _vp(v, *b2), _vp(v, b2[0] + 3.0, b2[1] + 4.3),
                      mods=Qt.ShiftModifier)
                _rerender(v)
                a3, b3 = _ends(dlg, n0)
                ang = math.degrees(math.atan2(b3[1] - a3[1], b3[0] - a3[0]))
                check(f"{tag}: Shift-dragged, the end's direction from the other "
                      f"end is a multiple of 15 degrees",
                      a3 == a and abs(ang / 15.0 - round(ang / 15.0)) < 1e-6
                      and b3 != b2, f"{a3} {b3}, {ang:.6f} deg")
                dlg._history.undo()
                _rerender(v)
                check(f"{tag}: Undo takes the drag back", _ends(dlg, n0) == (a2, b2),
                      str(_ends(dlg, n0)))

                # the middle dragged: the line moves whole
                a, b = _ends(dlg, n0)
                mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
                _drag(v, _vp(v, *mid), _vp(v, mid[0] - 5.0, mid[1] - 3.0))
                _rerender(v)
                a4, b4 = _ends(dlg, n0)
                d0 = (b[0] - a[0], b[1] - a[1])
                d1 = (b4[0] - a4[0], b4[1] - a4[1])
                check(f"{tag}: the middle dragged moves the line whole, its length "
                      f"and angle kept",
                      a4 != a and abs(d1[0] - d0[0]) < 1e-9 and abs(d1[1] - d0[1]) < 1e-9
                      and _near(a4, (a[0] - 5.0, a[1] - 3.0), 2 * tol),
                      f"{a}->{a4}, {b}->{b4}")

                # a click on an end selects it, shown in the table / form
                _click(v, _vp(v, *b4))
                _settle()
                if mode == "table":
                    t = dlg._table.table
                    col = dlg._table._key_column("x2")
                    shown = t.currentRow() == n0 and t.currentColumn() == col
                else:
                    shown = dlg._list_view._highlight == ("x2", "y2")
                check(f"{tag}: a click on an end selects it, shown in the "
                      f"{'table' if mode == 'table' else 'form'}",
                      host.vertex_edit_selected_row() == 1 and shown,
                      f"selected {host.vertex_edit_selected_row()}, shown {shown}")
                _key(v, Qt.Key_Delete)
                _settle()
                gone = len(dlg.result_rows()) == n0
                dlg._history.undo()
                _settle()
                check(f"{tag}: Delete on an end removes the whole line (a line cannot "
                      f"lose one end), Undo puts it back; there is no Delete button",
                      gone and len(dlg.result_rows()) == n0 + 1
                      and _ends(dlg, n0) == (a4, b4)
                      and not hasattr(ve.bar, "btn_delete"),
                      f"gone {gone}, rows {len(dlg.result_rows())}, {_ends(dlg, n0)}")
                if mode == "table":
                    dlg._table.select_row(n0)
                else:
                    dlg._list_view.select_row(n0)
                _settle()

                # Esc after one click takes the new row away
                add.click()
                _settle()
                _click(v, _vp(v, 50.0, 3.0))
                _settle()
                _key(v, Qt.Key_Escape)
                _settle()
                check(f"{tag}: Esc after one click takes the new row away",
                      len(dlg.result_rows()) == n0 + 1 and not ve.drawing,
                      f"rows {len(dlg.result_rows())}, drawing {ve.drawing}")

                # typing ends a drawing
                add.click()
                _settle()
                if mode == "table":
                    from PySide6.QtTest import QTest
                    t = dlg._table.table
                    t.setFocus()
                    t.setCurrentCell(n0 + 1, dlg._table._key_column("x1"))
                    QTest.keyClicks(t, "7")
                    QTest.keyClick(QApplication_focus(t), Qt.Key_Return)
                else:
                    w = dlg._list_view._edits["x1"]
                    w.setText("7")
                    w.editingFinished.emit()
                _settle()
                check(f"{tag}: typing a value ends the drawing", not ve.drawing,
                      f"drawing {ve.drawing}")

                dlg.accept()
                cls().apply(sd, dlg)
                saved = [((r["x1"], r["y1"]), (r["x2"], r["y2"])) for r in sd[key]]
                check(f"{tag}: OK saves the line drawn", (a4, b4) in saved,
                      f"drawn {(a4, b4)}, saved {saved[-3:]}")
            finally:
                dlg.reject()
                dlg.deleteLater()


def QApplication_focus(default):
    from PySide6.QtWidgets import QApplication
    return QApplication.focusWidget() or default


def check_line_loads(tmp):
    """AN: a line load is placed on, and dragged along, the ground surface."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from shapely.geometry import Point
    from studio.editors import LineLoadsEditor
    src = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx")
    sd = _load(src, tmp)
    gs = sd["ground_surface"]
    dlg = LineLoadsEditor().build(sd, None)
    dlg.resize(1400, 900)
    dlg = _open(dlg)
    ve = dlg._vertex_edit
    try:
        n0 = len(dlg._editable.result_rows())
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add load").click()
        _settle()
        drawing0 = ve.drawing
        _click(dlg, _vp(dlg, 70.0, 30.0))
        _settle()
        r = dlg._editable.result_rows()[n0]
        d = gs.distance(Point(r["x"], r["y"]))
        check("AN: Add row starts drawing; one click above the ground places the load "
              "on the ground surface and ends drawing",
              drawing0 and not ve.drawing and d < 1e-9,
              f"drawing {drawing0}->{ve.drawing}, ({r['x']}, {r['y']}) {d:g} off")
        _rerender(dlg)
        p = (r["x"], r["y"])
        _drag(dlg, _vp(dlg, *p), _vp(dlg, p[0] - 12.0, p[1] + 9.0))
        _rerender(dlg)
        r = dlg._editable.result_rows()[n0]
        d = gs.distance(Point(r["x"], r["y"]))
        check("AN: a dragged load stays on the ground surface",
              (r["x"], r["y"]) != p and d < 1e-9, f"({r['x']}, {r['y']}) {d:g} off")
        p = (r["x"], r["y"])
        _key(dlg, Qt.Key_Left)
        _settle()
        r = dlg._editable.result_rows()[n0]
        d = gs.distance(Point(r["x"], r["y"]))
        check("AN: the arrow keys move it along the ground surface",
              r["x"] < p[0] and d < 1e-9, f"{p} -> ({r['x']}, {r['y']}) {d:g} off")
    finally:
        dlg.reject()
        dlg.deleteLater()


def _open_preview(preview):
    """Wait until ``preview`` has rendered; a shim the harness reads it through."""
    for _ in range(100):
        _settle(2)
        if preview.canvas.scene_transform() is not None:
            break
    _settle()
    return _ViewShim(preview)


def _bc_rows(w):
    return [(r["x"], r["y"]) for r in w.table.result_rows()] if w.table else []


def _grid_one(ve, points=True):
    """Grid snapping on at a step of 1 (a point placed along a line lands on a whole
    number), and Points and Lines snapping as ``points`` says."""
    from studio.vertex_edit import GRID_STEPS
    ve.bar.snap_grid.setChecked(True)
    ve.bar.set_step_index(GRID_STEPS.index(1.0))
    ve.bar.snap_points.setChecked(points)
    ve.bar.snap_lines.setChecked(points)


def check_seep_bc(tmp):
    """AO: a seepage boundary is drawn and edited along the model's outline."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from shapely.geometry import LinearRing, Point
    from studio.editors import SeepBcEditor, _domain_outline
    src = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_dam.xlsx")
    sd = _load(src, tmp)
    ring = _domain_outline(sd)
    lr = LinearRing(ring)
    corners = set(ring)
    dlg = SeepBcEditor().build(sd, None)
    dlg.resize(1500, 900)
    dlg.show()
    w = dlg._sets[0]
    ve = w._ve
    v = _open_preview(w._preview)
    _grid_one(ve)
    add = next(b for b in w.findChildren(QPushButton) if b.text() == "Add boundary")

    def off(rows):
        return max((lr.distance(Point(p)) for p in rows), default=0.0)

    try:
        n0 = len(w._bcs)
        add.click()
        _settle()
        check("AO: Add boundary starts drawing a new boundary (the tip says to "
              "click on the outline)",
              ve.drawing and len(w._bcs) == n0 + 1
              and "the model's outline" in (ve.step_tip() or ""), repr(ve.step_tip()))
        _click(v, _vp(v, 300.0, 322.0))
        _settle()
        p = _bc_rows(w)[0]
        check("AO: the first click lands on the outline (the crest)",
              p == (300.0, 317.0), repr(p))
        _mouse(v, "move", _vp(v, 640.0, 197.0))
        _settle()
        rubber = ve.overlay.marks()["rubber"]
        want = [p, (311.0, 317.0), (581.0, 227.0), (638.0, 227.0), (638.0, 197.0)]
        check("AO: the rubber band follows the outline round its corners to the pointer",
              len(rubber) == 1 and rubber[0][0] == want, repr(rubber))
        _click(v, _vp(v, 640.0, 197.0))
        _settle()
        check("AO: a click farther along adds the outline's corners between, the "
              "shorter way round", _bc_rows(w) == want, repr(_bc_rows(w)))
        _key(v, Qt.Key_Backspace)
        _settle()
        check("AO: Backspace takes back the last click with its corners",
              _bc_rows(w) == [p] and ve.drawing, repr(_bc_rows(w)))
        _click(v, _vp(v, 640.0, 197.0))
        _settle()
        _key(v, Qt.Key_Return)
        _settle()
        first = _bc_rows(w)
        check("AO: Enter finishes; every point is on the outline",
              not ve.drawing and first == want and off(first) < 1e-9, repr(first))
        row_first = w._cur

        # The shorter way round, and a click partway for the long way.
        add.click()
        _settle()
        _click(v, _vp(v, -160.0, 197.0))
        _settle()
        _click(v, _vp(v, 640.0, 197.0))
        _settle()
        got = _bc_rows(w)
        check("AO: between the two sides the boundary goes the shorter way round, "
              "along the bottom",
              got == [(-158.0, 197.0), (-158.0, 182.0), (638.0, 182.0), (638.0, 197.0)],
              repr(got))
        _key(v, Qt.Key_Backspace)
        _settle()
        _click(v, _vp(v, 100.0, 262.0))
        _settle()
        _click(v, _vp(v, 640.0, 197.0))
        _settle()
        _key(v, Qt.Key_Return)
        _settle()
        got = _bc_rows(w)
        tops = [(-158.0, 197.0), (-158.0, 227.0), (0.0, 227.0), (270.0, 317.0),
                (311.0, 317.0), (581.0, 227.0), (638.0, 227.0), (638.0, 197.0)]
        check("AO: a click partway takes it the long way round, over the top",
              [q for q in got if q in corners] == tops and len(got) == len(tops) + 1
              and abs(got[3][0] - 100.0) <= 1.5 * _pixel(v, _vp(v, 100.0, 262.0))
              and off(got) < 1e-9, repr(got))

        # Esc on a new boundary takes it away; a double-click makes one point.
        n1 = len(w._bcs)
        add.click()
        _settle()
        _click(v, _vp(v, 450.0, 280.0))
        _settle()
        _key(v, Qt.Key_Escape)
        _settle()
        check("AO: Esc while a new boundary is drawn takes it away",
              len(w._bcs) == n1 and not ve.drawing, f"{n1} -> {len(w._bcs)}")
        add.click()
        _settle()
        q = _vp(v, -160.0, 212.0)
        _click(v, q)
        _mouse(v, "dbl", q)
        _mouse(v, "release", q)
        _settle()
        check("AO: a point on a vertical side lands on it, and a double-click makes "
              "a boundary one point long",
              not ve.drawing and _bc_rows(w) == [(-158.0, 212.0)], repr(_bc_rows(w)))

        # An end slides along the outline; the corners follow; not past its anchor.
        w.list.setCurrentRow(row_first)
        _rerender(v)
        _drag(v, _vp(v, 638.0, 197.0), _vp(v, 640.0, 215.0))
        _rerender(v)
        got = _bc_rows(w)
        check("AO: a dragged end slides along the outline and the corners it passes "
              "follow it",
              got == [p, (311.0, 317.0), (581.0, 227.0), (638.0, 227.0), (638.0, 215.0)],
              repr(got))
        before = got
        _drag(v, _vp(v, 638.0, 215.0), _vp(v, 200.0, 294.0))
        _rerender(v)
        got = _bc_rows(w)
        check("AO: an end dragged back past its anchor stops short of it (the boundary "
              "never turns back over itself)",
              got[0] == p and got[-1][0] > p[0] and off(got) < 1e-9
              and len(got) == len(set(got)), repr(got))
        dlg._history.undo()
        _rerender(v)
        check("AO: Undo puts the slid end and its corners back",
              _bc_rows(w) == before, repr(_bc_rows(w)))
        _drag(v, _vp(v, 581.0, 227.0), _vp(v, 560.0, 260.0))
        _rerender(v)
        check("AO: a corner between the ends is selected, not moved",
              _bc_rows(w) == before and w.table.selected_row() == 2,
              f"{_bc_rows(w)} row {w.table.selected_row()}")
        _key(v, Qt.Key_Delete)
        _settle()
        check("AO: Delete on a corner between the ends removes nothing",
              _bc_rows(w) == before, repr(_bc_rows(w)))
        _click(v, _vp(v, *before[-1]))
        _key(v, Qt.Key_Delete)
        _settle()
        check("AO: Delete removes the selected end",
              _bc_rows(w) == before[:-1], repr(_bc_rows(w)))
        _click(v, _vp(v, 638.0, 227.0))
        _grid_one(ve, points=False)
        _click(v, _vp(v, 640.0, 190.0), Qt.ControlModifier)
        _settle()
        _grid_one(ve)
        got = _bc_rows(w)
        check("AO: Cmd-click extends the boundary from its selected end, with the "
              "corners between",
              got == before[:-1] + [(638.0, 197.0), (638.0, 190.0)], repr(got))
        _click(v, _vp(v, *p))
        _click(v, _vp(v, 100.0, 262.0), Qt.ControlModifier)
        _settle()
        got = _bc_rows(w)
        check("AO: ... and from its first point, when that is selected",
              got[1:3] == [(270.0, 317.0), p]
              and abs(got[0][0] - 100.0) <= 1.5 * _pixel(v, _vp(v, 100.0, 262.0))
              and off(got) < 1e-9, repr(got))

        # A click on another boundary's point selects it and that row.
        _click(v, _vp(v, 0.0, 227.0))
        _settle()
        check("AO: a click on another boundary's point selects that boundary and "
              "its row", w._cur == 0 and w.table.selected_row() == 1
              and _bc_rows(w)[1] == (0.0, 227.0),
              f"row {w._cur} point {w.table.selected_row()}")
        res = w.result()
        drawn = [list(map(tuple, h["coords"])) for h in res["specified_heads"]]
        check("AO: OK saves the drawn boundaries", got in drawn and len(drawn) == 4,
              repr(drawn))
        # The dialog's undo covers a boundary's value and Type too.
        w.list.setCurrentRow(row_first)
        _settle()
        w.value_edit.setText("2")
        w.value_edit.setText("250")
        w.type_combo.setCurrentText("flux")
        _settle()
        flux = w._bcs[w._cur]["type"] == "flux"
        dlg._history.undo()
        _settle()
        b = w._bcs[w._cur]
        t1, v1 = b["type"], w.value_edit.text()
        dlg._history.undo()
        _settle()
        v2 = w.value_edit.text()
        check("AO: Undo takes back a Type change, then the value typed (one step)",
              flux and (t1, v1, v2) == ("head", "250", ""), repr((flux, t1, v1, v2)))
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_dloads(tmp):
    """AP: a distributed load is drawn and edited along the ground surface."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import DloadsEditor
    src = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx")
    sd = _load(src, tmp)
    dlg = DloadsEditor().build(sd, None)
    dlg.resize(1500, 900)
    dlg = _open(dlg)
    ve = dlg._vertex_edit
    w = dlg._sets[0]
    # Whole numbers along the ground, and no snap to the crest's two corners, 2
    # apart: the corners a load takes are the ground's own, snapped or not.
    _grid_one(ve, points=False)

    def rows():
        return [(r["X"], r["Y"], r["Normal"]) for r in w.table.result_rows()]

    def xy():
        return [(x, y) for x, y, _n in rows()]

    try:
        next(b for b in w.findChildren(QPushButton) if b.text() == "Add load").click()
        _settle()
        drawing0 = ve.drawing
        _click(dlg, _vp(dlg, 45.0, 26.0))
        _settle()
        _click(dlg, _vp(dlg, 22.0, 20.0))
        _settle()
        got = xy()
        check("AP: Add load starts drawing; a click left of the first goes before it, "
              "with the ground's corners between, left to right",
              drawing0 and len(got) == 4 and got[1:] == [(30.0, 24.0), (32.0, 24.0),
                                                       (45.0, 24.0)]
              and got[0][0] == 23.0 and abs(got[0][1] - 18.4) < 1e-9, repr(got))
        _click(dlg, _vp(dlg, 38.0, 26.0))
        _settle()
        check("AP: a click between the load's ends adds nothing", xy() == got,
              repr(xy()))
        _key(dlg, Qt.Key_Backspace)
        _settle()
        check("AP: Backspace takes back the last click and its corners",
              xy() == [(45.0, 24.0)], repr(xy()))
        _click(dlg, _vp(dlg, 22.0, 20.0))
        _settle()
        _key(dlg, Qt.Key_Return)
        _settle()
        check("AP: Enter finishes", not ve.drawing and xy() == got, repr(xy()))
        # Stresses typed at the ends; the corners keep theirs through a slide.
        w.table.set_row_values(0, {"Normal": 10.0})
        w.table.set_row_values(1, {"Normal": 12.0})
        w.table.set_row_values(3, {"Normal": 20.0})
        _rerender(dlg)
        _drag(dlg, _vp(dlg, 45.0, 24.0), _vp(dlg, 60.0, 30.0))
        _rerender(dlg)
        r = rows()
        check("AP: a dragged end slides along the ground; its stress and the corners' "
              "stay", [n for _x, _y, n in r] == [10.0, 12.0, 0.0, 20.0]
              and r[-1][:2] == (60.0, 24.0), repr(r))
        x0, y0 = r[0][:2]
        _drag(dlg, _vp(dlg, 60.0, 24.0), _vp(dlg, 31.0, 26.0))
        _rerender(dlg)
        r = rows()
        check("AP: a corner a dragged end no longer passes goes; the one it still "
              "passes keeps its stress", r == [(x0, y0, 10.0), (30.0, 24.0, 12.0),
                                               (31.0, 24.0, 20.0)], repr(r))
        _drag(dlg, _vp(dlg, 31.0, 24.0), _vp(dlg, 60.0, 26.0))
        _rerender(dlg)
        r = rows()
        want = 12.0 + (20.0 - 12.0) * 2.0 / 30.0
        check("AP: a corner a dragged end newly passes takes the stress interpolated "
              "between its neighbors", len(r) == 4 and r[2][:2] == (32.0, 24.0)
              and abs(r[2][2] - want) < 1e-9 and r[3] == (60.0, 24.0, 20.0), repr(r))
        _drag(dlg, _vp(dlg, 60.0, 24.0), _vp(dlg, 10.0, 6.0))
        _rerender(dlg)
        r = rows()
        check("AP: an end dragged back past its anchor stops short of it",
              r[0][:2] == (x0, y0) and r[-1][0] > x0 and r[-1][2] == 20.0,
              repr(r))
        dlg._history.undo()
        _rerender(dlg)
        _drag(dlg, _vp(dlg, x0, y0), _vp(dlg, 70.0, 26.0))
        _rerender(dlg)
        r = rows()
        check("AP: so does the first end dragged past its anchor",
              len(r) == 2 and r[0][0] < r[1][0] == 60.0 and r[0][2] == 10.0, repr(r))
        dlg._history.undo()
        _rerender(dlg)
        # Delete takes an end; Cmd-click extends past an end.
        _click(dlg, _vp(dlg, x0, y0))
        _key(dlg, Qt.Key_Delete)
        _settle()
        _key(dlg, Qt.Key_Delete)
        _settle()
        r1 = rows()
        _click(dlg, _vp(dlg, 10.0, 6.0), Qt.ControlModifier)
        _settle()
        r2 = rows()
        check("AP: Delete takes the first end, then the next; Cmd-click left of the "
              "load extends it with the ground's corners, the new points taking the "
              "end's stress", r1[0][:2] == (32.0, 24.0) and len(r2) == len(r1) + 2
              and r2[1][:2] == (30.0, 24.0)
              and [n for _x, _y, n in r2[:3]] == [r1[0][2]] * 3, f"{r1} -> {r2}")
        res = dlg._sets[0].result_blocks()
        check("AP: OK saves the drawn load", len(res) == 2 and len(res[1]) == len(r2),
              repr(res))
        # Set 2: its own blocks, on the same preview.
        dlg.findChild(__import__("PySide6.QtWidgets", fromlist=["QTabWidget"])
                      .QTabWidget).setCurrentIndex(1)
        _rerender(dlg)
        w2 = dlg._sets[1]
        n2 = len(w2._blocks)
        next(b for b in w2.findChildren(QPushButton) if b.text() == "Add load").click()
        _settle()
        _click(dlg, _vp(dlg, 50.0, 26.0))
        _click(dlg, _vp(dlg, 70.0, 26.0))
        _key(dlg, Qt.Key_Return)
        _settle()
        got2 = [(r["X"], r["Y"]) for r in w2.table.result_rows()]
        check("AP: set 2's tab draws set 2's load",
              len(w2._blocks) == n2 + 1 and got2 == [(50.0, 24.0), (70.0, 24.0)]
              and len(dlg._sets[0]._blocks) == 2, repr(got2))
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_delete_whole(tmp):
    """AQ: Delete with an item selected and none of its points removes the item
    (Norm 1027a), where the dialog removes items; Undo puts it back."""
    from PySide6.QtCore import Qt
    from studio.editors import (DloadsEditor, LineLoadsEditor, PiezoEditor,
                                SeepBcEditor)

    def focus(v):
        v._preview.canvas.view.setFocus()
        _settle(2)

    # Seep BC: a boundary.
    sd = _load(os.path.join(_REPO, "docs", "inputs", "slope", "xslope_dam.xlsx"), tmp)
    dlg = SeepBcEditor().build(sd, None)
    dlg.resize(1500, 900)
    dlg.show()
    try:
        w = dlg._sets[0]
        v = _open_preview(w._preview)
        w.list.setCurrentRow(0)
        w.table.clear_row()
        n = len(w._bcs)
        focus(v)
        _key(v, Qt.Key_Delete)
        _settle()
        gone = len(w._bcs) == n - 1
        dlg._history.undo()
        _settle()
        tip = w._preview.canvas.view.viewport().toolTip()
        check("AQ: Seep BC: Delete with a boundary selected and no point removes the "
              "boundary; Undo puts it back; the tooltip says so",
              gone and len(w._bcs) == n and "the whole boundary" in tip,
              f"gone {gone}, {len(w._bcs)} of {n}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Distributed loads: a load, through the preview both sets share.
    sd = _load(os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx"), tmp)
    dlg = DloadsEditor().build(sd, None)
    dlg.resize(1500, 900)
    dlg = _open(dlg)
    try:
        w = dlg._sets[0]
        w.list.setCurrentRow(0)
        w.table.clear_row()
        focus(dlg)
        _key(dlg, Qt.Key_Backspace)
        _settle()
        gone = len(w._blocks) == 0
        dlg._history.undo()
        _settle()
        check("AQ: Distributed loads: Backspace with a load selected and no point "
              "removes the load; Undo puts it back",
              gone and len(w._blocks) == 1 and len(w.result_blocks()[0]) == 2,
              f"gone {gone}, {len(w._blocks)}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Polygons: a polygon selected by a click inside it.
    sd, dlg = _poly_dialog(tmp)
    try:
        n = len(dlg._lines)
        dlg.list.setCurrentRow(0)
        dlg.table.clear_row()
        focus(dlg)
        _key(dlg, Qt.Key_Delete)
        _settle()
        gone = len(dlg._lines) == n - 1
        dlg._history.undo()
        _settle()
        check("AQ: Polygons: Delete with a polygon selected and no point removes the "
              "polygon; Undo puts it back", gone and len(dlg._lines) == n,
              f"gone {gone}, {len(dlg._lines)} of {n}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Line loads: a load is one point, so Delete takes the load whichever is selected.
    sd = _load(os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx"), tmp)
    sd["line_loads"] = [{"label": "a", "x": 50.0, "y": 24.0, "P": 10.0, "angle": -90.0}]
    dlg = LineLoadsEditor().build(sd, None)
    dlg.resize(1400, 900)
    dlg = _open(dlg)
    try:
        _click(dlg, _vp(dlg, 50.0, 24.0))
        _settle()
        _key(dlg, Qt.Key_Delete)
        _settle()
        gone = len(dlg._editable.result_rows()) == 0
        dlg._history.undo()
        _settle()
        check("AQ: Line loads: Delete on a load's point removes the load; Undo puts "
              "it back", gone and len(dlg._editable.result_rows()) == 1,
              f"gone {gone}, rows {len(dlg._editable.result_rows())}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Piezometric lines: a line is its tab, which Delete does not remove.
    sd = _load(PROFILE_FILE, tmp)
    dlg = _open(PiezoEditor().build(sd, None))
    try:
        before = _piezo_rows(dlg, 0)
        dlg._editables[0].clear_row()
        focus(dlg)
        _key(dlg, Qt.Key_Delete)
        _settle()
        tip = dlg._preview.canvas.view.viewport().toolTip()
        check("AQ: Piezometric lines: Delete with no point selected removes nothing, "
              "and the tooltip offers no whole-line delete",
              _piezo_rows(dlg, 0) == before and "the whole" not in tip,
              repr(_piezo_rows(dlg, 0)))
    finally:
        dlg.reject()
        dlg.deleteLater()


def _focus_key(key, target=None):
    """Send ``key`` to ``target``, else to whatever has the keyboard, as a
    person's key press goes. False when nothing has it."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication
    w = target if target is not None else QApplication.focusWidget()
    if w is None:
        return False
    QApplication.sendEvent(w, QKeyEvent(QEvent.KeyPress, key, Qt.NoModifier))
    _settle()
    # The release goes where the keyboard is now (the press may have replaced
    # the widget it went to).
    w = QApplication.focusWidget()
    if w is not None:
        QApplication.sendEvent(w, QKeyEvent(QEvent.KeyRelease, key, Qt.NoModifier))
    _settle()
    return True


def check_undo_whole_drawing(tmp):
    """AS: once a drawing ends, one Undo takes the drawn item away whole (Norm
    1037a), so Undo never leaves an item half drawn with drawing off; while
    drawing, Undo takes back the last click and drawing goes on."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication, QPushButton
    from studio.editors import (DloadsEditor, LineLoadsEditor, PiezoEditor,
                                ReinforcementEditor, SeepBcEditor)
    reinf = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx")
    dam = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_dam.xlsx")

    def snap(ve):
        """Every item's points, blanks as None (NaN is not equal to itself)."""
        return [[tuple(None if not _finite(c) else round(float(c), 9) for c in p)
                 for p in it] for it in ve.host.vertex_edit_items()]

    def same(a, b, tol):
        """Two snapshots alike to ``tol`` (a drawing clicked again may snap a
        pixel apart from the first)."""
        if len(a) != len(b) or any(len(i) != len(j) for i, j in zip(a, b)):
            return False
        for i, j in zip(a, b):
            for p, q in zip(i, j):
                if (p[0] is None) != (q[0] is None):
                    return False
                if p[0] is not None and math.hypot(p[0] - q[0], p[1] - q[1]) > tol:
                    return False
        return True

    def cases():
        """(name, dialog, click target, controller, Add button or None, clicks,
        whether Enter ends the drawing, the table a paste goes into or None)."""
        sd, dlg = _poly_dialog(tmp)
        add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon")
        yield ("Polygons", dlg, dlg, dlg._vertex_edit, add,
               [(4.0, 18.0), (12.0, 18.0), (12.0, 22.0)], True, None)
        dlg = SeepBcEditor().build(_load(dam, tmp), None)
        dlg.resize(1500, 900)
        dlg.show()
        w = dlg._sets[0]
        v = _open_preview(w._preview)
        add = next(b for b in w.findChildren(QPushButton) if b.text() == "Add boundary")
        yield ("Seep BC", dlg, v, w._ve, add, [(300.0, 322.0), (640.0, 197.0)], True,
               lambda: w.table)
        dlg = DloadsEditor().build(_load(reinf, tmp), None)
        dlg.resize(1500, 900)
        dlg = _open(dlg)
        w1 = dlg._sets[0]
        add = next(b for b in w1.findChildren(QPushButton) if b.text() == "Add load")
        yield ("Distributed loads", dlg, dlg, dlg._vertex_edit, add,
               [(45.0, 26.0), (22.0, 20.0)], True, None)
        dlg = ReinforcementEditor().build(_load(reinf, tmp), None)
        dlg.resize(1500, 1000)
        dlg.show()
        v, _host, ve = _line_view(dlg, "table")
        dlg._table_split.setSizes([150, 800])
        _rerender(v)
        _snaps_off(ve)
        add = next(b for b in dlg._table.findChildren(QPushButton)
                   if b.text() == "Add line")
        yield ("Reinforcement", dlg, v, ve, add, [(60.0, 6.0), (72.0, 2.0)], False, None)
        dlg = LineLoadsEditor().build(_load(reinf, tmp), None)
        dlg.resize(1400, 900)
        dlg = _open(dlg)
        add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add load")
        yield ("Line loads", dlg, dlg, dlg._vertex_edit, add, [(70.0, 30.0)], False, None)
        sd = _load(PROFILE_FILE, tmp)
        sd["piezo_line2"] = []
        dlg = _open(PiezoEditor().build(sd, None))
        dlg._tabs.setCurrentIndex(1)
        _rerender(dlg)
        yield ("Piezometric line (empty)", dlg, dlg, dlg._vertex_edit, None,
               [(10.0, 6.0), (30.0, 4.0)], True, None)

    for name, dlg, v, ve, add, clicks, enter, table in cases():
        try:
            hist = dlg._history

            def begin():
                if add is not None:
                    add.click()
                    _settle()

            def finish():
                if enter:
                    _key(v, Qt.Key_Return)
                    _settle()

            before = snap(ve)
            begin()
            for q in clicks:
                _click(v, _vp(v, *q))
                _settle()
            finish()
            drawn = snap(ve)
            hist.undo()
            _settle()
            gone = snap(ve)
            hist.redo()
            _settle()
            back = snap(ve)
            check(f"AS: {name}: once drawn, one Undo takes the item away whole and "
                  f"Redo puts it back whole",
                  drawn != before and gone == before and back == drawn
                  and not ve.drawing, f"before {before}\n drawn {drawn}\n "
                  f"undone {gone}\n redone {back}")
            hist.undo()
            _settle()
            if len(clicks) > 1:
                # While drawing (before the click that ends a two-point line), Undo
                # takes back the last click and drawing goes on; clicked again and
                # ended, the drawing is one step. An emptied line is drawn again.
                begin()
                for q in clicks[:-2]:
                    _click(v, _vp(v, *q))
                    _settle()
                less = snap(ve)
                _click(v, _vp(v, *clicks[-2]))
                _settle()
                hist.undo()
                _settle()
                mid, drawing_mid = snap(ve), ve.drawing
                for q in clicks[-2:]:
                    _click(v, _vp(v, *q))
                    _settle()
                finish()
                again = snap(ve)
                hist.undo()
                _settle()
                check(f"AS: {name}: while drawing, Undo takes back the last click and "
                      f"drawing goes on; once it ends, one Undo takes it all",
                      mid == less and drawing_mid
                      and same(again, drawn, 3 * _pixel(v, _vp(v, *clicks[-1])))
                      and snap(ve) == before and ve.drawing == (add is None),
                      f"less {less}\n after Undo {mid} drawing {drawing_mid}\n "
                      f"again {again}\n drawn {drawn}\n undone {snap(ve)} "
                      f"drawing {ve.drawing}")
                if add is not None and enter:
                    # Esc: the item goes; Undo brings it back whole, then takes it.
                    begin()
                    for q in clicks:
                        _click(v, _vp(v, *q))
                        _settle()
                    part = snap(ve)
                    _key(v, Qt.Key_Escape)
                    _settle()
                    esc = snap(ve)
                    hist.undo()
                    _settle()
                    u1 = snap(ve)
                    hist.undo()
                    _settle()
                    check(f"AS: {name}: after Esc, Undo brings the drawn item back "
                          f"whole and the next Undo takes it away",
                          esc == before and u1 == part and snap(ve) == before,
                          f"Esc {esc}\n Undo {u1}\n Undo {snap(ve)}")
            if table is not None:
                # A paste ends the drawing: it is one step, the drawing another.
                begin()
                for q in clicks:
                    _click(v, _vp(v, *q))
                    _settle()
                part = snap(ve)
                QApplication.clipboard().setText("1\t2\n3\t4\n")
                QApplication.sendEvent(table().table, QKeyEvent(
                    QEvent.KeyPress, Qt.Key_V, Qt.ControlModifier))
                _settle()
                pasted, drawing_after = snap(ve), ve.drawing
                hist.undo()
                _settle()
                u1 = snap(ve)
                hist.undo()
                _settle()
                check(f"AS: {name}: a paste that ends a drawing is undone on its own, "
                      f"then the drawn item whole",
                      pasted != part and not drawing_after and u1 == part
                      and snap(ve) == before,
                      f"drawn {part}\n pasted {pasted}\n Undo {u1}\n Undo {snap(ve)}")
        finally:
            dlg.reject()
            dlg.deleteLater()


def check_circles(tmp):
    """AT: starting circles are drawn center first (Norm 1045a): the second click
    sets the size by what it snapped to — a point it passes through (Intercept), a
    horizontal line it touches (Depth), anything else a radius (Radius) — and they
    are edited by dragging."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import CirclesEditor
    src = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx")
    sd = _load(src, tmp)
    dlg = CirclesEditor().build(sd, None)
    dlg.resize(1000, 1400)
    dlg = _open(dlg)
    ve, hist = dlg._vertex_edit, dlg._history
    try:
        # Opened, it is held inside this run's small screen; full size again, so a
        # click lands where it is aimed. The view has room above the slope for a
        # center (Norm 1038a).
        dlg.resize(1400, 1000)
        dlg._split.setSizes([580, 800])
        _rerender(dlg)
        add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add circle")

        def rows():
            return dlg._editable.result_rows()

        def near(row, kx, ky, p, tol):
            return (_finite(row.get(kx)) and _finite(row.get(ky))
                    and math.hypot(row[kx] - p[0], row[ky] - p[1]) <= tol)

        n0 = len(rows())
        c1, face = (20.0, 32.0), (15.0, 12.0)
        tol = 2 * _pixel(dlg, _vp(dlg, *c1))
        add.click()
        _settle()
        cap = ve.step_tip() or ""
        check("AT: Add circle starts drawing one, the tip saying to click the "
              "center first", ve.drawing and len(rows()) == n0 + 1
              and cap.startswith("Click the circle's center"), repr(cap))
        _click(dlg, _vp(dlg, *c1))
        _settle()
        r = rows()[-1]
        check("AT: the first click places the center, still drawing",
              ve.drawing and near(r, "Xo", "Yo", c1, tol), repr(r))
        _mouse(dlg, "move", _vp(dlg, *face))
        _settle(4)
        rub = ve.overlay.marks()["rubber"]
        box = dlg._preview.canvas.coords_plain()
        arcs = [ln for ln, d in rub if not d]
        dashed = [ln for ln, d in rub if d]
        check("AT: the circle grows from the center with the pointer: the whole "
              "circle and its radius dashed, its failure arc solid, R and the Option "
              "in the box",
              len(arcs) == 1 and len(arcs[0]) > 2 and any(len(ln) > 20 for ln in dashed)
              and any(len(ln) == 2 for ln in dashed)
              and "R " in box and "Radius" in box,
              f"{[(len(ln), d) for ln, d in rub]} {box!r}")
        _click(dlg, _vp(dlg, *face))
        _settle()
        r = rows()[-1]
        rr = math.hypot(face[0] - c1[0], face[1] - c1[1])
        check("AT: a second click on a sloping line (the slope face) sets a radius "
              "and ends the drawing", not ve.drawing and r["Option"] == "Radius"
              and abs(r["R"] - rr) <= tol, repr(r))
        drawn = dict(r)
        hist.undo()
        _settle()
        gone = len(rows()) == n0
        hist.redo()
        _settle()
        check("AT: one Undo takes the drawn circle away whole, Redo puts it back",
              gone and len(rows()) == n0 + 1 and near(rows()[-1], "Xo", "Yo", c1, tol),
              f"{len(rows())} rows")
        _rerender(dlg)
        ve.bar.snap_points.setChecked(False)   # the drags land as aimed, unaligned
        c1b = (c1[0] + 6.0, c1[1] + 4.0)
        _drag(dlg, _vp(dlg, drawn["Xo"], drawn["Yo"]), _vp(dlg, *c1b))
        _rerender(dlg)
        r = rows()[-1]
        check("AT: the center drags; a Radius circle keeps its radius",
              near(r, "Xo", "Yo", c1b, tol) and r["R"] == drawn["R"], repr(r))

        # Intercept: the second click on a point (the crest's vertex).
        ve.bar.snap_points.setChecked(True)
        c2, crest = (45.0, 40.0), (32.0, 24.0)
        add.click()
        _settle()
        _click(dlg, _vp(dlg, *c2))
        _settle()
        _click(dlg, _vp(dlg, *crest))
        _settle()
        r = rows()[-1]
        check("AT: a second click on a point makes an Intercept circle through it",
              not ve.drawing and r["Option"] == "Intercept"
              and near(r, "Xi", "Yi", crest, 1e-9), repr(r))
        _rerender(dlg)
        ve.bar.snap_points.setChecked(False)
        p2 = (60.0, 24.0)
        _drag(dlg, _vp(dlg, *crest), _vp(dlg, *p2))
        _rerender(dlg)
        r = rows()[-1]
        check("AT: an Intercept circle's point drags, the center staying",
              near(r, "Xi", "Yi", p2, tol) and near(r, "Xo", "Yo", c2, tol), repr(r))

        # Depth: the second click on a horizontal line (the model's bottom).
        c3, bottom = (60.0, 36.0), (70.0, 0.0)
        add.click()
        _settle()
        _click(dlg, _vp(dlg, *c3))
        _settle()
        _click(dlg, _vp(dlg, *bottom))
        _settle()
        r = rows()[-1]
        check("AT: a second click on a horizontal line makes a Depth circle tangent "
              "to it (Depth = the line's elevation)", not ve.drawing
              and r["Option"] == "Depth" and r["Depth"] == 0.0
              and near(r, "Xo", "Yo", c3, tol), repr(r))
        _rerender(dlg)
        c3b = (c3[0] - 5.0, c3[1] + 3.0)   # still a slip surface (engine: yes)
        _drag(dlg, _vp(dlg, r["Xo"], r["Yo"]), _vp(dlg, *c3b))
        _rerender(dlg)
        r = rows()[-1]
        check("AT: a Depth circle's center drags and the depth stays",
              near(r, "Xo", "Yo", c3b, tol) and r["Depth"] == 0.0, repr(r))
        _drag(dlg, _vp(dlg, r["Xo"], r["Yo"]), _vp(dlg, c3b[0], -3.0))
        _rerender(dlg)
        r2 = rows()[-1]
        check("AT: a center dragged below its depth line stays put",
              r2["Xo"] == r["Xo"] and r2["Yo"] == r["Yo"], repr(r2))

        # Delete removes the selected circle; Undo puts it back.
        n1 = len(rows())
        dlg._editable.select_row(n1 - 1)
        _settle()
        _key(dlg, Qt.Key_Delete)
        _settle()
        n2 = len(rows())
        hist.undo()
        _settle()
        check("AT: Delete removes the selected circle and Undo puts it back",
              n2 == n1 - 1 and len(rows()) == n1, f"{n1} -> {n2} -> {len(rows())}")

        # OK saves them sized as their Options say.
        CirclesEditor().apply(sd, dlg)
        saved = sd["circles"]
        a, b, c = saved[-3], saved[-2], saved[-1]
        rb = math.hypot(b["Xi"] - b["Xo"], b["Yi"] - b["Yo"])
        check("AT: OK saves the Radius circle's R, the Intercept circle's R through "
              "its point and the Depth circle's R down to its line",
              len(saved) == n0 + 3 and a["R"] == drawn["R"]
              and abs(a["Depth"] - (a["Yo"] - a["R"])) < 1e-9
              and abs(b["R"] - rb) < 1e-9 and abs(c["R"] - c["Yo"]) < 1e-9
              and c["Depth"] == 0.0, f"{a} {b} {c}")

        # The whole circle shows while it is sized, and below the model's bottom it
        # stays tangent to it (Norm).
        c4 = (40.0, 30.0)
        add.click()
        _settle()
        _click(dlg, _vp(dlg, *c4))
        _settle()
        _mouse(dlg, "move", _vp(dlg, c4[0], -6.0))
        _settle(4)
        rub = ve.overlay.marks()["rubber"]
        box = dlg._preview.canvas.coords_plain()
        outline = [ln for ln, d in rub if d and len(ln) > 20]
        check("AT: below the model's bottom the circle stays tangent to it, and the "
              "whole circle is drawn as it is sized",
              "Depth" in box and outline, f"{box!r} {[(len(ln), d) for ln, d in rub]}")
        _click(dlg, _vp(dlg, c4[0], -6.0))
        _settle()
        r = rows()[-1]
        check("AT: ... and a click there makes that circle (Depth = the bottom)",
              not ve.drawing and r["Option"] == "Depth" and r["Depth"] == 0.0, repr(r))

        # A circle with no slip surface (it leaves through the model's side) is red
        # while sized and is not placed; the engine is the judge of "none".
        from xslope.slice import generate_failure_surface
        c5, under = (90.0, 40.0), (80.0, 0.0)   # runs off the model's right end
        ok, _res = generate_failure_surface(
            sd["ground_surface"], circular=True,
            circle={"Xo": c5[0], "Yo": c5[1], "Depth": 0.0, "R": c5[1]},
            tcrack_depth=0)
        add.click()
        _settle()
        _click(dlg, _vp(dlg, *c5))
        _settle()
        _mouse(dlg, "move", _vp(dlg, *under))
        _settle(4)
        bad = ve.overlay.marks()["bad"]
        box = dlg._preview.canvas.coords_plain()
        n_before = len(rows())
        _click(dlg, _vp(dlg, *under))
        _settle()
        r = rows()[-1]
        check("AT: a circle with no slip surface turns to gray dots, says so, and a click does "
              "not place it", not ok and bad and "No slip surface" in box and ve.drawing
              and not _finite(r.get("Depth")) and len(rows()) == n_before,
              f"engine ok {ok}, bad {bad}, {box!r}, drawing {ve.drawing}, {r}")
        _key(dlg, Qt.Key_Escape)
        _settle()

        # Remove all (Norm): every circle, asked first; one Undo puts them back.
        from PySide6.QtWidgets import QMessageBox
        n_all = len(rows())
        real_q = QMessageBox.question
        QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
        try:
            next(b for b in dlg.findChildren(QPushButton)
                 if b.text() == "Remove all").click()
            _settle()
        finally:
            QMessageBox.question = real_q
        emptied = len(rows())
        hist.undo()
        _settle()
        check("AT: Remove all empties the table and one Undo puts every circle back",
              n_all > 0 and emptied == 0 and len(rows()) == n_all,
              f"{n_all} -> {emptied} -> {len(rows())}")
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_drawing_tips(tmp):
    """AU: the step tip while drawing, in every editor that draws (Norm 1047a)."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import (CirclesEditor, LineLoadsEditor, ReinforcementEditor,
                                SeepBcEditor)
    reinf = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx")
    dam = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_dam.xlsx")

    def tip(ve):
        return ve.tip.text() if ve.tip.isVisible() else None

    # Circles: center, then size; gone once drawn.
    dlg = _open(CirclesEditor().build(_load(reinf, tmp), None))
    try:
        dlg.resize(1400, 1000)
        dlg._split.setSizes([580, 800])
        _rerender(dlg)
        ve = dlg._vertex_edit
        before = tip(ve)
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add circle").click()
        _settle()
        t1 = tip(ve)
        narrow = ve.tip.width() < ve.tip.parentWidget().width() * 0.75
        _click(dlg, _vp(dlg, 20.0, 32.0))
        _settle()
        t2 = tip(ve)
        ax = dlg._preview.canvas._main_axes()
        corner = dlg._preview.canvas.data_to_viewport(min(ax.get_xlim()),
                                                      max(ax.get_ylim()))
        check("AU: the tip is a tag just inside the plot's top-left corner (Norm), "
              "only as wide as its words",
              narrow and corner is not None
              and 0 < ve.tip.x() - corner.x() <= 20 and 0 < ve.tip.y() - corner.y() <= 20,
              f"{ve.tip.geometry()} corner {corner} in {ve.tip.parentWidget().width()}")
        _click(dlg, _vp(dlg, 15.0, 12.0))
        _settle()
        check("AU: Circles: no tip until Add circle; then the center, or type it in "
              "the table (Norm 1049a), then the size; gone once the circle is drawn",
              before is None
              and t1 == "Click the circle's center, or type it in the table. Esc to "
                        "cancel."
              and t2 is not None and t2.startswith("Click to set its size")
              and tip(ve) is None and not ve.drawing, f"{before!r} {t1!r} {t2!r} {tip(ve)!r}")
        # A typed circle with no slip surface: the tag says why (Norm 1051a).
        i = len(dlg._editable.result_rows()) - 1
        dlg._editable.set_row_values(i, {"Xo": 90.0, "Yo": 40.0, "Option": "Depth",
                                         "Depth": 0.0})
        _settle()
        ve.refresh_selection()
        note = tip(ve)
        check("AU: a circle with no slip surface, selected, gets a note saying why",
              note == f"Circle {i + 1} has no slip surface: it doesn't cross the "
                      f"ground surface twice.", repr(note))
        # No selection mark on a circle, whatever cell is current — the + on the
        # selected circle marks its center (Norm 1055a) — and the arrow keys move
        # the center.
        rows = dlg._editable.result_rows()
        j = 0
        c = (rows[j]["Xo"], rows[j]["Yo"])
        marks = []
        for col in range(dlg._editable.table.columnCount()):
            dlg._editable.table.setCurrentCell(j, col)
            _settle()
            marks.append(ve.selection.point)
        _key(dlg, Qt.Key_Right)
        _settle()
        moved = dlg._editable.result_rows()[j]
        check("AU: a selected circle shows no selection mark whichever cell is "
              "current, and the arrow keys move its center",
              all(m is None for m in marks)
              and moved["Xo"] > c[0] and moved["Yo"] == c[1],
              f"marks {marks}, center {c} -> ({moved['Xo']}, {moved['Yo']})")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Reinforcement (two clicks).
    dlg = ReinforcementEditor().build(_load(reinf, tmp), None)
    dlg.resize(1500, 1000)
    dlg.show()
    try:
        v, _host, ve = _line_view(dlg, "table")
        dlg._table_split.setSizes([150, 800])
        _rerender(v)
        _snaps_off(ve)
        next(b for b in dlg._table.findChildren(QPushButton)
             if b.text() == "Add line").click()
        _settle()
        t1 = tip(ve)
        _click(v, _vp(v, 60.0, 6.0))
        _settle()
        t2 = tip(ve)
        check("AU: Reinforcement: one end (or type the ends), then the other end",
              t1 == "Click one end, or type the ends in the table. Esc to cancel."
              and t2 == "Click the other end. Shift locks to 15°. Esc to cancel.",
              f"{t1!r} {t2!r}")
        _key(v, Qt.Key_Escape)
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Line loads (one click on the ground).
    dlg = _open(LineLoadsEditor().build(_load(reinf, tmp), None))
    try:
        ve = dlg._vertex_edit
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add load").click()
        _settle()
        check("AU: Line loads: where the load acts on the ground, or type it",
              tip(ve) == "Click the ground surface where the load acts, or type it in "
                         "the table. Esc to cancel.", repr(tip(ve)))
        _key(dlg, Qt.Key_Escape)
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Seep BC (along the outline).
    dlg = SeepBcEditor().build(_load(dam, tmp), None)
    dlg.resize(1500, 900)
    dlg.show()
    try:
        w = dlg._sets[0]
        ve = w._ve
        v = _open_preview(w._preview)
        next(b for b in w.findChildren(QPushButton) if b.text() == "Add boundary").click()
        _settle()
        t1 = tip(ve)
        _click(v, _vp(v, 300.0, 322.0))
        _settle()
        t2 = tip(ve)
        check("AU: Seep BC: where the boundary starts, then along the outline",
              t1 is not None and t1.startswith("Click where the boundary starts")
              and t2 is not None and t2.startswith("Click along the"), f"{t1!r} {t2!r}")
        _key(v, Qt.Key_Escape)
    finally:
        dlg.reject()
        dlg.deleteLater()

    # A non-circular surface that crosses the ground only once: the tag says so
    # (Norm 1066a); one that crosses twice has no note.
    from studio.editors import NonCircEditor
    sd_nc = _load(reinf, tmp)
    sd_nc["non_circ"] = [{"X": x, "Y": y, "Movement": "Free"}
                         for x, y in ((0.5, -0.5), (20.0, 5.0), (40.0, 30.0))]
    dlg = _open(NonCircEditor().build(sd_nc, None))
    try:
        ve = dlg._vertex_edit
        ve.refresh_selection()
        bad = tip(ve)
        i = len(dlg._editable.result_rows()) - 1
        dlg._editable.set_row_values(0, {"X": -0.5, "Y": 2.0})
        _settle()
        ve.refresh_selection()
        good = tip(ve)
        check("AU: a non-circular surface with no slip surface gets a note saying why; "
              "a usable one gets none",
              bad is not None and bad.startswith("The surface ") and good is None,
              f"{bad!r} / {good!r}")
        # Movement written in for a new point, however it is added (Norm 1067b):
        # Free, between the ends and past them alike.
        ve.host.vertex_edit_apply([("insert", 0, 1, 10.0, 2.0)])        # the + between
        ve.host.vertex_edit_apply([("insert", 0, 4, 50.0, 30.0)])       # past the end
        _settle()
        mv = [r.get("Movement") for r in dlg._editable.result_rows()]
        check("AU: a point added between the ends or past an end is written Free",
              mv[1] == "Free" and mv[-1] == "Free", f"{mv}")
        # Remove all (Norm): the surface's points go, one blank row is left and
        # drawing starts; one Undo puts them back.
        from PySide6.QtWidgets import QMessageBox, QPushButton
        n_pts = len(dlg._editable.result_rows())
        real_q = QMessageBox.question
        QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
        try:
            next(b for b in dlg.findChildren(QPushButton)
                 if b.text() == "Remove all").click()
            _settle()
        finally:
            QMessageBox.question = real_q
        left = dlg._editable.result_rows()
        drawing = ve.drawing
        dlg._history.undo()
        _settle()
        check("AU: Non-circular Remove all leaves one blank row and starts drawing; "
              "one Undo puts the points back",
              len(left) == 1 and not _finite(left[0].get("X")) and drawing
              and len(dlg._editable.result_rows()) == n_pts,
              f"{n_pts} -> {len(left)} (drawing {drawing}) -> "
              f"{len(dlg._editable.result_rows())}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Zoomed in, the tag stays put through clicks and pans (Norm: it was carried
    # off with the picture when the view scrolled).
    _sd, dlg = _poly_dialog(tmp)
    try:
        ve, c = dlg._vertex_edit, dlg._preview.canvas
        for _ in range(3):
            c.zoom_in()
            _settle(5)
        _rerender(dlg)
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon").click()
        _settle()
        spots = [ve.tip.geometry().topLeft()]
        for q in [(4.0, 18.0), (8.0, 18.0), (8.0, 21.0)]:
            _click(dlg, _vp(dlg, *q))
            _settle()
            spots.append(ve.tip.geometry().topLeft())
        hs = c.view.horizontalScrollBar()
        hs.setValue(hs.value() + 150)
        _settle()
        spots.append(ve.tip.geometry().topLeft())
        check("AU: zoomed in, the tag stays in one place through clicks and a pan",
              ve.tip.isVisible() and len({(p.x(), p.y()) for p in spots}) == 1
              and 0 <= spots[0].x() < 40 and 0 <= spots[0].y() < 40, f"{spots}")
        _key(dlg, Qt.Key_Escape)
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Polygons (a ring).
    _sd, dlg = _poly_dialog(tmp)
    try:
        ve = dlg._vertex_edit
        next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon").click()
        _settle()
        t1 = tip(ve)
        _click(dlg, _vp(dlg, 4.0, 18.0))
        _settle()
        t2 = tip(ve)
        check("AU: Polygons: the first point (or type the points), then the next",
              t1 == "Click the first point, or type the points in the table. Esc to "
                    "cancel."
              and t2 == "Click the next point. Double-click or press Enter to finish. "
                        "Shift locks to 15°. Esc to cancel.", f"{t1!r} {t2!r}")
        _key(dlg, Qt.Key_Escape)
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_new_item_blank_row(tmp):
    """AR: Add gives a new item one blank row with the cursor in it, to type or
    paste into, which the first click on the preview fills; an empty line opens
    with one; while drawing, Esc and Enter from the table or list cancel or finish
    the drawing, never the dialog."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication, QPushButton
    from studio.editors import (DloadsEditor, NonCircEditor, PiezoEditor,
                                ProfileEditor, SeepBcEditor)
    reinf = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_reinf.xlsx")
    dam = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_dam.xlsx")

    def editors():
        """(name, dialog, the shim the preview is read through, its vertex tools,
        the widget holding the list and Add (a set's, in a two-set dialog: each
        set has its own Add), Add's label, the table getter, the item count, the
        (x, y) keys, a point on the preview)."""
        sd, dlg = _poly_dialog(tmp)
        yield ("Polygons", dlg, dlg, dlg._vertex_edit, dlg, "Add polygon",
               lambda: dlg.table, lambda: len(dlg._lines), ("x", "y"), (10.0, 26.0))
        dlg = _open(ProfileEditor().build(_load(PROFILE_FILE, tmp), None))
        yield ("Profile lines", dlg, dlg, dlg._vertex_edit, dlg, "Add line",
               lambda: dlg.table, lambda: len(dlg._lines), ("x", "y"), (10.0, 5.0))
        dlg = SeepBcEditor().build(_load(dam, tmp), None)
        dlg.resize(1500, 900)
        dlg.show()
        w = dlg._sets[0]
        v = _open_preview(w._preview)
        yield ("Seep BC", dlg, v, w._ve, w, "Add boundary", lambda: w.table,
               lambda: len(w._bcs), ("x", "y"), (-160.0, 212.0))
        dlg = DloadsEditor().build(_load(reinf, tmp), None)
        dlg.resize(1500, 900)
        dlg = _open(dlg)
        w1 = dlg._sets[0]
        yield ("Distributed loads", dlg, dlg, dlg._vertex_edit, w1, "Add load",
               lambda: w1.table, lambda: len(w1._blocks), ("X", "Y"), (60.0, 26.0))

    for name, dlg, v, ve, scope, label, table, count, (kx, ky), pt in editors():
        try:
            dlg.activateWindow()
            _settle()
            add = next(b for b in scope.findChildren(QPushButton) if b.text() == label)
            lst = scope.list
            n = count()
            add.click()
            _settle()
            t = table()
            rows = t.result_rows()
            blank = (len(rows) == 1 and not _finite(rows[0].get(kx))
                     and t.table.currentRow() == 0
                     and QApplication.focusWidget() is t.table)
            # Esc from the table: the drawing, and the new item, go; the dialog stays.
            _focus_key(Qt.Key_Escape, t.table)
            check(f"AR: {name}: Add gives the new item one blank row, the cursor in "
                  f"it; Esc from the table takes the new item away and leaves the "
                  f"dialog open", blank and count() == n and dlg.isVisible()
                  and not ve.drawing, f"blank {blank}, {count()} of {n}, "
                  f"visible {dlg.isVisible()}, drawing {ve.drawing}")
            # Paste at the blank row: the block's points, and drawing ends.
            add.click()
            _settle()
            QApplication.clipboard().setText("1\t2\n3\t4\n")
            QApplication.sendEvent(table().table, QKeyEvent(QEvent.KeyPress, Qt.Key_V,
                                                            Qt.ControlModifier))
            _settle()
            got = [(r[kx], r[ky]) for r in table().result_rows()]
            check(f"AR: {name}: a block pasted at the blank row fills it and the rows "
                  f"after it, and drawing ends", got == [(1.0, 2.0), (3.0, 4.0)]
                  and not ve.drawing, f"{got}, drawing {ve.drawing}")
            dlg._history.undo()
            dlg._history.undo()
            _settle()
            # The first click on the preview fills the blank row; Enter from the
            # list finishes.
            add.click()
            _settle()
            _click(v, _vp(v, *pt))
            _settle()
            got = [(r[kx], r[ky]) for r in table().result_rows()]
            _focus_key(Qt.Key_Return, lst)
            check(f"AR: {name}: the first click fills the blank row (no second row); "
                  f"Enter from the list finishes the drawing, the dialog open",
                  len(got) == 1 and _finite(got[0][0]) and not ve.drawing
                  and dlg.isVisible(), f"{got}, drawing {ve.drawing}")
        finally:
            dlg.reject()
            dlg.deleteLater()

    # An empty piezometric line and an empty non-circular surface open with one.
    sd = _load(PROFILE_FILE, tmp)
    sd["piezo_line2"] = []
    dlg = _open(PiezoEditor().build(sd, None))
    try:
        dlg._tabs.setCurrentIndex(1)
        _rerender(dlg)
        rows0 = _piezo_rows(dlg, 1)
        _click(dlg, _vp(dlg, 10.0, 0.0))
        _settle()
        rows1 = _piezo_rows(dlg, 1)
        check("AR: Piezometric lines: an empty line opens with one blank row, which "
              "the first click fills", len(rows0) == 1 and not _finite(rows0[0][0])
              and len(rows1) == 1 and _finite(rows1[0][0]), f"{rows0} -> {rows1}")
    finally:
        dlg.reject()
        dlg.deleteLater()
    sd = _load(PROFILE_FILE, tmp)
    sd["non_circ"] = []
    dlg = _open(NonCircEditor().build(sd, None))
    try:
        rows = dlg._editable.result_rows()
        check("AR: Non-circular surface: an empty surface opens with one blank row",
              len(rows) == 1 and not _finite(rows[0].get("X")), repr(rows))
    finally:
        dlg.reject()
        dlg.deleteLater()


def _blank_only(rows):
    """True for a table holding one blank row and nothing else: a new item's, or
    one drawn back to nothing (Norm: Add gives a row to type or paste into)."""
    return len(rows) == 1 and not _finite(rows[0][0])


def _finite(v):
    try:
        return math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


def check_take_back(tmp):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import CATEGORY_EDITORS, PolygonEditor
    prof = _load(PROFILE_FILE, tmp)
    nonc = _load(NONCIRC_FILE, tmp)
    poly = _load(POLY_FILE, tmp)
    cases = [
        ("Piezometric lines",
         lambda: CATEGORY_EDITORS["piezo"].build(dict(prof, piezo_line=[],
                                                      piezo_line2=[]), None),
         lambda d: _piezo_rows(d, 0), None,
         [(0.2, 0.3), (0.3, 0.3), (0.4, 0.3)], [(0.5, 0.3), (0.6, 0.3)]),
        ("Non-circular surface",
         lambda: CATEGORY_EDITORS["non_circ"].build(dict(nonc, non_circ=[]), None),
         lambda d: [(r["X"], r["Y"]) for r in d.result_rows()], None,
         [(0.2, 0.7), (0.3, 0.7), (0.4, 0.7)], [(0.5, 0.7), (0.6, 0.7)]),
        ("Polygons",
         lambda: PolygonEditor().build(poly, None), _rows, "Add polygon",
         [(0.2, 0.2), (0.35, 0.2), (0.35, 0.1)], [(0.5, 0.1), (0.25, 0.1)]),
    ]
    for name, build, rows_fn, add, first, more in cases:
        dlg = _open(build())
        ve = dlg._vertex_edit
        # Fractions of the viewport, as data points: on the plot at any size.
        first = [_frac(dlg, *f) for f in first]
        more = [_frac(dlg, *f) for f in more]
        try:
            if add:
                next(b for b in dlg.findChildren(QPushButton) if b.text() == add).click()
                _settle()
            caption = dlg._preview.caption_text()
            placed = _draw_points(dlg, first)
            # Another row selected in the table: Backspace still takes back the
            # last point placed, not the selected one.
            ve.host.vertex_edit_select_row(0)
            _key(dlg, Qt.Key_Backspace)
            _key(dlg, Qt.Key_Backspace)
            kept = rows_fn(dlg)
            _mouse(dlg, "move", _vp(dlg, *more[0]))
            rub = ve.overlay.marks()["rubber"]
            check(f"V ({name}): Backspace twice while drawing takes back the last two "
                  f"points, drawing still on, the rubber band from the point left",
                  kept == placed[:1] and ve.drawing
                  and dlg._preview.caption_text() == caption
                  and rub and rub[0][0][0] == placed[0], f"{kept}, {rub}")
            placed2 = _draw_points(dlg, more)
            got = rows_fn(dlg)
            check(f"V ({name}): ... and two more clicks place two more points: three, "
                  f"as clicked, still drawing",
                  got == placed[:1] + placed2 and ve.drawing, f"{got}")
            for _ in range(5):
                _key(dlg, Qt.Key_Backspace)
            empty = rows_fn(dlg)
            check(f"V ({name}): Backspace past the first point leaves the item with "
                  f"its one blank row and drawing on, waiting for a first click",
                  _blank_only(empty) and ve.drawing
                  and dlg._preview.caption_text() == caption, f"{empty}")
            one = _draw_points(dlg, more[:1])
            check(f"V ({name}): ... and the next click is its one point",
                  rows_fn(dlg) == one and ve.drawing, f"{rows_fn(dlg)}")
            # Undo mid-drawing: the last click undone, drawing goes on.
            two = _draw_points(dlg, first[1:3])
            ve.history.undo()
            _settle(3)
            after_undo = rows_fn(dlg)
            check(f"V ({name}): Undo while drawing takes back the last point placed "
                  f"and drawing goes on", after_undo == one + two[:1] and ve.drawing,
                  f"{after_undo}")
            again = _draw_points(dlg, [more[1]])
            check(f"V ({name}): ... and the next click places a point after it",
                  rows_fn(dlg) == one + two[:1] + again and ve.drawing,
                  f"{rows_fn(dlg)}")
        finally:
            dlg.reject()
            dlg.deleteLater()

    # A line emptied point by point after drawing has ended is drawn again from a
    # first click, with no tab switch.
    sd = dict(prof, piezo_line=[], piezo_line2=[])
    dlg = _open(CATEGORY_EDITORS["piezo"].build(sd, None))
    ve = dlg._vertex_edit
    try:
        _draw_points(dlg, [_frac(dlg, 0.2, 0.3), _frac(dlg, 0.4, 0.3)])
        _key(dlg, Qt.Key_Return)
        ended = not ve.drawing and dlg._editables[0].selected_row() == -1
        _rerender(dlg)
        _click(dlg, _vp(dlg, *_piezo_rows(dlg, 0)[-1]))     # select the last point
        _key(dlg, Qt.Key_Backspace)
        _key(dlg, Qt.Key_Backspace)
        check("V: a piezometric line emptied by Delete after drawing ended starts "
              "drawing again (no tab switch)",
              ended and _piezo_rows(dlg, 0) == [] and ve.drawing)
        one = _draw_points(dlg, [_frac(dlg, 0.5, 0.3)])
        check("V: ... and a click places its first point",
              _piezo_rows(dlg, 0) == one, f"{_piezo_rows(dlg, 0)}")
        from PySide6.QtCore import QPoint
        vpw = dlg._preview.canvas.view.viewport()
        _click(dlg, QPoint(2, vpw.height() // 2))          # the tick labels' margin
        check("V: a click off the plot while drawing places nothing (as its hover "
              "shows nothing)", _piezo_rows(dlg, 0) == one and ve.drawing,
              f"{_piezo_rows(dlg, 0)}")
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# W. A click that wobbles is a click: the platform drag distance
# --------------------------------------------------------------------------- #
def check_click_distance(tmp):
    from PySide6.QtCore import QPoint, Qt
    from studio.canvas import drag_distance
    from studio.editors import CATEGORY_EDITORS
    d = drag_distance()
    check("W: the click/drag threshold is the platform's drag distance",
          d >= 6, f"{d} px")
    jitter = QPoint(6, 0)
    prof = _load(PROFILE_FILE, tmp)
    dlg = _open(CATEGORY_EDITORS["piezo"].build(dict(prof, piezo_line=[],
                                                     piezo_line2=[]), None))
    ve = dlg._vertex_edit
    c = dlg._preview.canvas
    try:
        c.zoom_in()
        _settle()
        hb, vb = c.view.horizontalScrollBar(), c.view.verticalScrollBar()
        h0 = (hb.value(), vb.value())
        p = _vp(dlg, *_frac(dlg, 0.4, 0.3))
        q = p + jitter
        _mouse(dlg, "move", q)
        want = ve.overlay.marks()["snap"][1]          # what a click at q places
        _mouse(dlg, "move", p)
        _mouse(dlg, "press", p)
        _mouse(dlg, "move", q, held=True)
        _mouse(dlg, "release", q)
        rows = _piezo_rows(dlg, 0)
        check("W: while drawing, a click with 6 px of jitter places a point (where "
              "it was released), and the view does not move",
              rows == [want] and (hb.value(), vb.value()) == h0, f"{rows} vs {want}")
        # The same jitter with the hand on: still no pan (the canvas holds the
        # pan back until the drag distance).
        c.set_hand(True)
        _mouse(dlg, "press", p)
        _mouse(dlg, "move", q, held=True)
        _mouse(dlg, "release", q)
        check("W: with the hand on, a press that wobbles 6 px does not pan",
              (hb.value(), vb.value()) == h0)
        _drag(dlg, p, p + _room(c, 20))
        check("W: with the hand on, a 20 px drag pans",
              (hb.value(), vb.value()) != h0 and len(_piezo_rows(dlg, 0)) == 1)
        c.set_hand(False)
    finally:
        dlg.reject()
        dlg.deleteLater()

    # The + on an edge: a click with jitter inserts at the +, nothing moves.
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    try:
        before = _rows(dlg)
        a, b = before[2], before[3]
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        p = _vp(dlg, *mid, dy=3)
        _mouse(dlg, "move", p)
        plus = ve.overlay.marks()["plus"]
        _mouse(dlg, "press", p)
        _mouse(dlg, "move", p + jitter, held=True)
        _mouse(dlg, "release", p + jitter)
        after = _rows(dlg)
        check("W: a click on the + with 6 px of jitter inserts the point at the + "
              "(not a tiny drag), the other points unmoved",
              plus is not None and len(after) == len(before) + 1
              and after[3] == plus[0] and after[:3] == before[:3]
              and after[4:] == before[3:], f"{after[3] if len(after) > 3 else None}")
        # A vertex pressed with jitter is selected, not moved.
        v = after[1]
        pv = _vp(dlg, *v)
        _mouse(dlg, "move", pv)
        _mouse(dlg, "press", pv)
        _mouse(dlg, "move", pv + jitter, held=True)
        _mouse(dlg, "release", pv + jitter)
        check("W: a vertex pressed with 6 px of jitter is selected, not moved",
              _rows(dlg) == after and dlg.table.selected_row() == 1)
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# X. The hand: panning in an editor preview
# --------------------------------------------------------------------------- #
def check_hand(tmp):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import CATEGORY_EDITORS, PolygonEditor
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    c = dlg._preview.canvas
    try:
        tools = c.tool_buttons()
        hand = tools.get("hand")
        lay = ve.bar.layout()
        idx = {k: lay.indexOf(tools[k]) for k in ("zoom_box", "hand")}
        check("X: the editor toolbar has a hand button right after the zoom-to-box "
              "magnifier, the same size, with its tooltip",
              hand is not None and idx["hand"] == idx["zoom_box"] + 1
              and hand.size() == tools["zoom_box"].size()
              and hand.toolTip() == "Pan (Space to pan briefly; Esc to stop)"
              and hand.isCheckable() and not hand.isChecked(), str(idx))
        check("X: the preview caption and tooltip name the hand and Space",
              "hand" in dlg._preview.caption_text()
              and "Space" in dlg._preview.caption_text()
              and "Space" in c.view.viewport().toolTip()
              and "hand" in c.view.viewport().toolTip())
        c.zoom_in()
        c.zoom_in()
        _settle()
        hb, vb = c.view.horizontalScrollBar(), c.view.verticalScrollBar()
        pos = lambda: (hb.value(), vb.value())
        before = _rows(dlg)
        # Hand on: the cursor, no editing marks, inert gestures, pans.
        hand.click()
        _settle(3)
        on_axes = _vp(dlg, *((before[2][0] + before[3][0]) / 2, before[2][1]), dy=3)
        _mouse(dlg, "move", on_axes)
        m = ve.overlay.marks()
        box = c.coords_plain()
        check("X: hand on: the button is checked, the cursor an open hand, and hovering "
              "an edge shows no + (but the coordinate box still reads the pointer)",
              hand.isChecked() and c.pan_mode()
              and c.view.viewport().cursor().shape() == Qt.OpenHandCursor
              and m["plus"] is None and m["edge"] is None and box.startswith("x "),
              f"{m['plus']}, {box!r}")
        h0 = pos()
        v = before[1]
        _drag(dlg, _vp(dlg, *v), _vp(dlg, *v) + QPoint(-40, -30))
        check("X: hand on: dragging a vertex pans the view and moves no point",
              pos() != h0 and _rows(dlg) == before)
        _click(dlg, on_axes)
        check("X: hand on: a click on the + inserts nothing", _rows(dlg) == before)
        # Esc leaves the hand.
        _key(dlg, Qt.Key_Escape)
        check("X: Esc turns the hand off", not hand.isChecked() and not c.pan_mode()
              and dlg.isVisible())
        # Hand and zoom box: one at a time.
        hand.click()
        tools["zoom_box"].click()
        a = (hand.isChecked(), tools["zoom_box"].isChecked())
        hand.click()
        b = (hand.isChecked(), tools["zoom_box"].isChecked())
        hand.click()
        check("X: the hand and the zoom box are exclusive: turning one on turns the "
              "other off", a == (False, True) and b == (True, False)
              and not hand.isChecked(), f"{a} {b}")

        # Drawing: Esc with the hand on only leaves the hand; Space pans briefly.
        k0 = c.view.transform().m11()
        next(bt for bt in dlg.findChildren(QPushButton)
             if bt.text() == "Add polygon").click()
        _rerender(dlg)
        k1 = c.view.transform().m11()
        check("X: starting to draw (Add polygon) keeps the zoom: the drawing caption "
              "does not resize the preview", k0 > 1.1 and abs(k1 - k0) < 0.02 * k0,
              f"{k0:.3f} -> {k1:.3f}")
        n_items = len(dlg.result_lines())
        pts = _draw_points(dlg, [(4.0, 18.0), (12.0, 18.0)])
        hand.click()
        _settle(2)
        _click(dlg, _vp(dlg, 12.0, 24.0))
        check("X: hand on mid-drawing: a click places no point",
              _rows(dlg) == pts and ve.drawing)
        _key(dlg, Qt.Key_Escape)
        check("X: the first Esc leaves the hand and does not cancel the drawing",
              not hand.isChecked() and ve.drawing and _rows(dlg) == pts
              and len(dlg.result_lines()) == n_items)
        h0 = pos()
        p = _vp(dlg, 30.0, 5.0)
        _key_event(dlg, "press", Qt.Key_Space)
        held = (c.pan_mode(), c.view.viewport().cursor().shape() == Qt.OpenHandCursor)
        rep = _key_event(dlg, "press", Qt.Key_Space, repeat=True)
        _drag(dlg, p, p + _room(c, 50))
        panned = pos() != h0
        _key_event(dlg, "release", Qt.Key_Space)
        check("X: Space held mid-drawing pans (open hand), and its key repeats are "
              "kept from the table and buttons",
              held == (True, True) and panned and rep.isAccepted()
              and _rows(dlg) == pts, f"{held}, {panned}")
        third = _draw_points(dlg, [(12.0, 24.0)])
        check("X: after Space is let go, drawing goes on: the next click places a point",
              not c.pan_mode() and ve.drawing and _rows(dlg) == pts + third)
        _key(dlg, Qt.Key_Escape)
        check("X: with the hand off, Esc cancels the drawing as before",
              not ve.drawing and len(dlg.result_lines()) == n_items - 1)
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Every editor preview has the hand; the line loads' (no vertex tool): a drag
    # does not pan with it off, and does with it on.
    sd = _load(PROFILE_FILE, tmp)
    sd["line_loads"] = [{"x": 30.0, "y": 10.0, "P": 10.0, "angle": -90.0}]
    dlg = _open(CATEGORY_EDITORS["line_loads"].build(sd, None))
    c = dlg._preview.canvas
    try:
        c.zoom_in()
        c.zoom_in()
        _settle()
        hb, vb = c.view.horizontalScrollBar(), c.view.verticalScrollBar()
        h0 = (hb.value(), vb.value())
        a = _vp(dlg, 20.0, 5.0)
        _drag(dlg, a, a + QPoint(-60, -40))
        off = (hb.value(), vb.value()) == h0
        c.set_hand(True)
        _drag(dlg, a, a + QPoint(-60, -40))
        check("X: another editor's preview (line loads) has the hand: a drag pans "
              "only with it on", "hand" in c.tool_buttons() and off
              and (hb.value(), vb.value()) != h0)
    finally:
        dlg.reject()
        dlg.deleteLater()

    # The main window's plot views keep drag-to-pan, with no hand.
    from studio.main_window import MainWindow
    import shutil
    shutil.copy(POLY_FILE, os.path.join(tmp, "hand_main.xlsx"))
    mw = MainWindow()
    try:
        mw.resize(1400, 900)
        mw.show()
        mw.open_path(os.path.join(tmp, "hand_main.xlsx"))
        _settle(60)
        c = mw.canvas
        c.zoom_in()
        c.zoom_in()
        _settle()
        hb, vb = c.view.horizontalScrollBar(), c.view.verticalScrollBar()
        h0 = (hb.value(), vb.value())
        vpw = c.view.viewport()
        a = QPoint(vpw.width() // 2, vpw.height() // 2)

        class _Pane:
            _preview = type("P", (), {"canvas": c})()
        _drag(_Pane, a, a + QPoint(-60, -40))
        check("X: the main window's view has no hand and still pans by drag",
              "hand" not in c.tool_buttons() and (hb.value(), vb.value()) != h0)
    finally:
        mw.doc._dirty = False
        mw.close()
        mw.deleteLater()
        _settle(5)


# --------------------------------------------------------------------------- #
# Y. Every point table: a new row is blank, and a blank row is no point
# --------------------------------------------------------------------------- #
def _type_cell(table, row, key, text):
    """Type ``text`` into the cell of ``key`` in ``row`` of an _EditableTable."""
    j = next(j for j, f in enumerate(table._fields) if f.key == key)
    table.table.item(row, j).setText(text)


def check_view_range(tmp):
    """AW. View… (Norm 1105a): see the module docstring."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QDialog, QDialogButtonBox, QPushButton
    from studio import vertex_edit as V
    from studio.document import new_slope_data
    from studio.editors import ProfileEditor

    for name, build in _four_editors(tmp):
        dlg = _open(build())
        try:
            bar = dlg._vertex_edit.bar
            row = bar.layout()
            fit = bar._canvas_tools.get("fit")
            if name in ("Polygons", "Profile lines"):
                check(f"AW ({name}): View… is in the row, just before Fit",
                      bar.btn_view.isVisible() and bar.btn_view.text() == "View…"
                      and fit is not None
                      and row.indexOf(bar.btn_view) == row.indexOf(fit) - 1,
                      f"View at {row.indexOf(bar.btn_view)}, Fit at {row.indexOf(fit)}")
            else:
                check(f"AW ({name}): no View… (the editor opens on its geometry)",
                      not bar.btn_view.isVisible())
        finally:
            dlg.reject()
            dlg.deleteLater()

    d = V.ViewRangeDialog((0.0, 10.0, -5.0, 5.0))
    ok = d.buttons.button(QDialogButtonBox.Ok)
    pre = [e.text() for e in d.fields]
    d.fields[1].setText("-1")
    refused = not ok.isEnabled()
    d.fields[1].setText("20")
    check("AW: the form is prefilled and refuses an x max not above x min",
          pre == ["0", "10", "-5"] and refused and ok.isEnabled(), f"{pre}")
    d.deleteLater()

    typed = {}
    real = V.ViewRangeDialog.exec

    def fake(self):
        typed["prefill"] = [float(e.text()) for e in self.fields]
        for e, v in zip(self.fields, typed["want"]):
            e.setText(str(v))
        return QDialog.Accepted
    V.ViewRangeDialog.exec = fake
    try:
        sd = new_slope_data()
        sd["unit_system"] = "imperial"
        dlg = _open(ProfileEditor().build(sd, None))
        try:
            canvas = dlg._preview.canvas
            ax = lambda: canvas.figure.axes[0]
            shown = dlg._preview.shown_range()
            typed["want"] = (-40, 100, -20)
            dlg._vertex_edit.bar.btn_view.click()
            _rerender(dlg)
            check("AW (empty profile): the form opens on what is on screen",
                  # Four significant figures, as the fields show them.
                  all(abs(a - b) <= 5e-4 * max(1.0, abs(b))
                      for a, b in zip(typed["prefill"], shown[:3])),
                  f"{typed['prefill']} vs {shown[:3]}")
            (x0, x1), (y0, y1) = ax().get_xlim(), ax().get_ylim()
            bb = ax().get_window_extent()
            scale_x, scale_y = bb.width / (x1 - x0), bb.height / (y1 - y0)
            check("AW (empty profile): x as typed, y min at the bottom, the same "
                  "scale in x and y",
                  abs(x0 + 40) < 1e-6 and abs(x1 - 100) < 1e-6 and abs(y0 + 20) < 1e-6
                  and abs(scale_x / scale_y - 1) < 0.01,
                  f"x {x0:.2f}..{x1:.2f}, y {y0:.2f}..{y1:.2f}")
            dlg._vertex_edit.bar.snap_grid.setChecked(True)
            next(a for a in dlg._vertex_edit.bar._step_actions
                 if float(a.text()) == 10.0).trigger()
            next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line").click()
            _settle()
            for pt in ((-30.0, 0.0), (90.0, 0.0)):
                _click(dlg, _vp(dlg, *pt, 2, -2))
            _key(dlg, Qt.Key_Return)
            _rerender(dlg)
            check("AW (empty profile): a line drawn at x = -30 lands, and the range "
                  "stays as typed",
                  _rows(dlg) == [(-30.0, 0.0), (90.0, 0.0)]
                  and ax().get_xlim() == (x0, x1) and ax().get_ylim()[0] == y0,
                  f"rows {_rows(dlg)}, x {ax().get_xlim()}")
        finally:
            dlg.reject()
            dlg.deleteLater()

        prof = _load(PROFILE_FILE, tmp)
        dlg = _open(ProfileEditor().build(prof, None))
        try:
            canvas = dlg._preview.canvas
            (fx0, fx1), (fy0, _fy1) = (canvas.figure.axes[0].get_xlim(),
                                       canvas.figure.axes[0].get_ylim())
            want = (fx0 + 0.25 * (fx1 - fx0), fx0 + 0.5 * (fx1 - fx0), fy0 + 1.0)
            typed["want"] = want
            dlg._vertex_edit.bar.btn_view.click()
            _rerender(dlg)
            got = dlg._preview.shown_range()
            span = want[1] - want[0]
            check("AW (profile with data): View… zooms to the range",
                  not canvas._at_fit()
                  and abs(got[0] - want[0]) < 0.02 * span
                  and abs(got[1] - want[1]) < 0.02 * span
                  and abs(got[2] - want[2]) < 0.02 * span,
                  f"asked {want}, shows {got}")
            dlg._vertex_edit.bar._canvas_tools["fit"].click()
            _rerender(dlg)
            check("AW (profile with data): Fit re-frames", canvas._at_fit())
        finally:
            dlg.reject()
            dlg.deleteLater()
    finally:
        V.ViewRangeDialog.exec = real


def check_empty_view(tmp):
    """AV. A model with no geometry (Norm 1072a): the profile and polygon editors
    open on 0-200 by 0-100 ft (0-60 by 0-30 m), not matplotlib's 0-1; with no
    point in, the wheel changes that range about the pointer instead of magnifying
    the empty picture; the first points drawn do not shrink the view; and once
    there is data the wheel zooms as before. A model with data still fits it."""
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QApplication
    from studio.document import new_slope_data
    from studio.editors import PolygonEditor, ProfileEditor, _StartView

    def lims(dlg):
        ax = dlg._preview.canvas.figure.axes[0]
        return ax.get_xlim(), ax.get_ylim()

    def covers(dlg, box):
        (x0, x1), (y0, y1) = lims(dlg)
        (bx0, bx1), (by0, by1) = box
        return x0 <= bx0 and x1 >= bx1 and y0 <= by0 and y1 >= by1

    def wheel(dlg, vp, notches=1):
        view = dlg._preview.canvas.view
        ev = QWheelEvent(QPointF(vp), QPointF(view.viewport().mapToGlobal(vp)),
                         QPoint(0, 0), QPoint(0, 120 * notches), Qt.NoButton,
                         Qt.NoModifier, Qt.NoScrollPhase, False)
        QApplication.sendEvent(view.viewport(), ev)
        for _ in range(60):
            _settle(2)
        _settle()

    for unit, box, wide in (("imperial", ((0, 200), (0, 100)), 400),
                            ("si", ((0, 60), (0, 30)), 120)):
        for name, editor in (("Profile lines", ProfileEditor()),
                             ("Polygons", PolygonEditor())):
            sd = new_slope_data()
            sd["unit_system"] = unit
            dlg = _open(editor.build(sd, None))
            try:
                (x0, x1), (y0, y1) = lims(dlg)
                check(f"AV ({name}, {unit}): an empty model opens on the start box",
                      covers(dlg, box) and x1 - x0 < wide,
                      f"x {x0:.0f}..{x1:.0f}, y {y0:.0f}..{y1:.0f}")
                if unit != "imperial":
                    continue
                canvas = dlg._preview.canvas
                # At y = 0, so the zoomed range still holds the max-depth line the
                # profile editor draws there once a line exists.
                at = _vp(dlg, 150.0, 0.0)
                before = canvas._viewport_to_data(at)
                wheel(dlg, at)
                (u0, u1), _ = lims(dlg)
                after = canvas._viewport_to_data(at)
                # A step of the wheel, about the pointer; the re-laid-out tick
                # labels move the frame a percent or so either way.
                check(f"AV ({name}): with no data the wheel narrows the range about "
                      f"the pointer, the picture unmagnified",
                      canvas._at_fit() and 1.15 < (x1 - x0) / (u1 - u0) < 1.35
                      and math.dist(before, after) < 0.02 * (u1 - u0),
                      f"width {x1 - x0:.1f} -> {u1 - u0:.1f}, point {before} -> "
                      f"{after}, fit {canvas._at_fit()}")
                if name != "Profile lines":
                    continue
                zoomed = lims(dlg)
                from PySide6.QtWidgets import QPushButton
                next(b for b in dlg.findChildren(QPushButton)
                     if b.text() == "Add line").click()
                _settle()
                _click(dlg, _vp(dlg, 130.0, 60.0))
                _click(dlg, _vp(dlg, 160.0, 60.0))
                _settle(40)
                (v0, v1), _ = lims(dlg)
                check("AV: the first points drawn keep the view the wheel set",
                      len(_rows(dlg)) == 2
                      and abs((v1 - v0) - (zoomed[0][1] - zoomed[0][0])) < 0.05 * (v1 - v0),
                      f"rows {_rows(dlg)}, width {zoomed[0][1] - zoomed[0][0]:.1f} -> "
                      f"{v1 - v0:.1f}")
                wheel(dlg, _vp(dlg, 145.0, 60.0))
                check("AV: with points in, the wheel zooms the picture as before",
                      abs(canvas.view.transform().m11() - 1.25) < 0.01,
                      f"scale {canvas.view.transform().m11():.3f}")
            finally:
                dlg.reject()
                dlg.deleteLater()
    prof = _load(PROFILE_FILE, tmp)
    check("AV: a model with profile lines has no start box (it fits its data)",
          _StartView.for_model(prof).box is None)

    # Every polygon deleted (Norm): the view keeps the extent of what was there,
    # never matplotlib's 0-1, and the wheel changes that range.
    from PySide6.QtWidgets import QPushButton
    poly = _load(POLY_FILE, tmp)
    dlg = _open(PolygonEditor().build(poly, None))
    try:
        # From the top of the list, so the last one left is a small zone: the
        # view once shrank to it (Norm). One at a time, each deletion drawn
        # before the next, as a reader deletes: while zones remain the view fits
        # them, so the view to keep is the one on screen as the last one goes.
        # (Compared with the full model's view instead, the check passed only
        # when the redraws between quick deletions were skipped.)
        from PySide6.QtWidgets import QListWidget
        lst = dlg.findChildren(QListWidget)[0]
        rem = next(b for b in dlg.findChildren(QPushButton)
                   if b.text() == "Remove polygon")
        for _ in range(len(poly["polygons"]) + 2):
            if lst.count():
                lst.setCurrentRow(0)
                for _ in range(40):
                    _settle(2)
                if lst.count() == 1:
                    (a0, a1), (b0, b1) = lims(dlg)
                rem.click()
                _settle(5)
        for _ in range(40):
            _settle(2)
        (x0, x1), (y0, y1) = lims(dlg)
        check("AV: with every polygon deleted the view stays as it was",
              not any(_finite(q[0]) for q in _rows(dlg))
              and abs(x0 - a0) < 0.02 * (a1 - a0) and abs(x1 - a1) < 0.02 * (a1 - a0)
              and abs(y0 - b0) < 0.02 * (b1 - b0) and abs(y1 - b1) < 0.02 * (b1 - b0),
              f"x {a0:.0f}..{a1:.0f} -> {x0:.0f}..{x1:.0f}, "
              f"y {b0:.0f}..{b1:.0f} -> {y0:.0f}..{y1:.0f}")
        canvas = dlg._preview.canvas
        wheel(dlg, _vp(dlg, (x0 + x1) / 2, (y0 + y1) / 2))
        (u0, u1), _ = lims(dlg)
        check("AV: ... and the wheel then changes the range, the picture unmagnified",
              canvas._at_fit() and 1.15 < (x1 - x0) / (u1 - u0) < 1.35,
              f"width {x1 - x0:.1f} -> {u1 - u0:.1f}, fit {canvas._at_fit()}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Zoomed in, then every polygon deleted: the view stays as it was, and the
    # wheel's first step starts from that picture, not the whole old extent.
    poly = _load(POLY_FILE, tmp)
    dlg = _open(PolygonEditor().build(poly, None))
    try:
        canvas = dlg._preview.canvas
        mid = QPoint(canvas.view.viewport().width() // 2,
                     canvas.view.viewport().height() // 2)
        for _ in range(3):
            canvas.zoom_in()
        _settle(20)
        vp = canvas.view.viewport()
        def shown():
            a = canvas._viewport_to_data(QPoint(0, vp.height()), clip=False)
            b = canvas._viewport_to_data(QPoint(vp.width(), 0), clip=False)
            return b[0] - a[0]
        w0 = shown()
        rem = next(b for b in dlg.findChildren(QPushButton)
                   if b.text() == "Remove polygon")
        for _ in range(len(poly["polygons"]) + 2):
            if rem.isEnabled():
                rem.click()
                _settle(5)
        for _ in range(40):
            _settle(2)
        w1 = shown()
        wheel(dlg, mid)
        w2 = shown()
        check("AV: zoomed in, every polygon deleted: the view stays, and the wheel "
              "steps from it",
              abs(w1 - w0) < 0.02 * w0 and 1.05 < w1 / w2 < 1.45,
              f"shown width {w0:.1f} -> {w1:.1f} after the delete -> {w2:.1f} "
              f"after a step")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # Every profile line deleted: the same, the max-depth line's floor included.
    dlg = _open(ProfileEditor().build(prof, None))
    try:
        (a0, a1), (b0, b1) = lims(dlg)
        rem = next(b for b in dlg.findChildren(QPushButton)
                   if b.text() == "Remove line")
        for _ in range(len(prof["profile_lines"]) + 2):
            if rem.isEnabled():
                rem.click()
                _settle(5)
        for _ in range(40):
            _settle(2)
        (x0, x1), (y0, y1) = lims(dlg)
        check("AV: with every profile line deleted the view keeps the section's "
              "extent, its floor included",
              not any(_finite(q[0]) for q in _rows(dlg))
              and abs((x1 - x0) - (a1 - a0)) < 0.1 * (a1 - a0)
              and y0 <= b0 + 0.1 * (b1 - b0),
              f"x {a0:.0f}..{a1:.0f} -> {x0:.0f}..{x1:.0f}, "
              f"y {b0:.0f}..{b1:.0f} -> {y0:.0f}..{y1:.0f}")
    finally:
        dlg.reject()
        dlg.deleteLater()


def check_blank_rows_all_tables(tmp):
    import math as _m
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication
    from studio.editors import CATEGORY_EDITORS, _xy

    def blank(v):
        try:
            return not _m.isfinite(float(v))
        except (TypeError, ValueError):
            return True

    prof = _load(PROFILE_FILE, tmp)

    # --- table dialogs and the line dialogs (table view) -------------------
    one_line = {"x1": 10.0, "y1": 12.0, "x2": 30.0, "y2": 8.0}
    cases = [
        ("Line loads", "line_loads",
         [{"x": 30.0, "y": 10.0, "P": 10.0, "angle": -90.0, "label": "a"}],
         "x", ("x", "y"), "P = 0, Angle = -90, Label 'Load'"),
        ("Piles", "piles", None, "x1", ("x1", "y1", "x2", "y2"),
         "Label 'Pile', Appl active, fixities free"),
        ("Joints", "joints", None, "x1", ("x1", "y1", "x2", "y2"),
         "c = 0, phi = 0, t_cut = 0"),
        ("Reinforcement", "reinforce", None, "x1", ("x1", "y1", "x2", "y2"),
         "Tmax/E/Area 0, Spacing 1, Dir tangent, Appl active"),
        ("Circles", "circles",
         [{"Xo": 20.0, "Yo": 30.0, "Option": "Depth", "Depth": 0.0, "Xi": 0.0,
           "Yi": 0.0, "R": 30.0}], "Xo", ("Xo", "Yo"), "Option Depth"),
    ]
    from studio import editors as E
    keys = {"line_loads": "line_loads", "piles": "pile_lines", "joints": "joint_lines",
            "reinforce": "reinforcement_lines", "circles": "circles"}
    for name, cat, rows0, first_key, coord_keys, kept in cases:
        editor = CATEGORY_EDITORS[cat]
        if rows0 is None:
            new = {"joints": E._new_joint, "reinforce": E._new_reinf,
                   "piles": E._new_pile}[cat]
            rows0 = [dict(new(), **one_line, label="a")]
        sd = dict(prof)
        sd[keys[cat]] = copy.deepcopy(rows0)
        if cat == "reinforce":
            sd["reinforce_lines"] = []

        def table_of(dlg):
            if hasattr(dlg, "set_view_mode"):
                dlg.set_view_mode("table")
                return dlg._table
            return dlg._editable

        dlg = editor.build(sd, None)
        t = table_of(dlg)
        t._add_row()
        fresh = t.result_rows()[-1]
        nothing = dict(sd)
        editor.apply(nothing, dlg)
        saved = nothing[keys[cat]]
        check(f"Y ({name}): Add row opens a row with its coordinates blank, and OK "
              f"with it left blank writes nothing extra",
              all(blank(fresh[k]) for k in coord_keys) and len(saved) == len(rows0),
              f"{[fresh[k] for k in coord_keys]}, {len(saved)} vs {len(rows0)}")
        dlg.deleteLater()

        dlg = editor.build(sd, None)
        t = table_of(dlg)
        t._add_row()
        _type_cell(t, len(rows0), first_key, "15")
        half = dict(sd)
        editor.apply(half, dlg)
        check(f"Y ({name}): a row with only {first_key} typed is ignored (not "
              f"saved), as the vertex editors treat a half-typed point",
              len(half[keys[cat]]) == len(rows0), f"{len(half[keys[cat]])}")
        dlg.deleteLater()

        # A real row still saves; the non-coordinate defaults are kept.
        dlg = editor.build(dict(sd, **{keys[cat]: []}), None)
        t = table_of(dlg)
        t._add_row()
        for k in coord_keys:
            _type_cell(t, 0, k, "21" if k.startswith("x") or k == "Xo" else "9")
        full = dict(sd)
        editor.apply(full, dlg)
        check(f"Y ({name}): a row with its coordinates typed saves, its other "
              f"cells at their defaults ({kept})",
              len(full[keys[cat]]) == 1, f"{full[keys[cat]]}")
        dlg.deleteLater()

    # Circles: a center with no size is kept unsized, as the sheet keeps it.
    editor = CATEGORY_EDITORS["circles"]
    sd = dict(prof, circles=[])
    dlg = editor.build(sd, None)
    dlg._editable._add_row()
    _type_cell(dlg._editable, 0, "Xo", "20")
    _type_cell(dlg._editable, 0, "Yo", "30")
    editor.apply(sd, dlg)
    c0 = sd["circles"][0] if sd["circles"] else {}
    check("Y (Circles): a center typed with Depth left blank is kept as an unsized "
          "circle (R and Depth undefined, as the loader reads it), not a Depth of 0",
          len(sd["circles"]) == 1 and blank(c0.get("R")) and blank(c0.get("Depth")),
          str(c0))
    dlg.deleteLater()

    # Piles in the list view: Add, then OK, saves nothing.
    editor = CATEGORY_EDITORS["piles"]
    sd = dict(prof, pile_lines=[])
    dlg = editor.build(sd, None)
    dlg.set_view_mode("list")
    dlg._list_view._add()
    label = dlg._list_view.list.item(0).text()
    editor.apply(sd, dlg)
    check("Y (Piles, list view): Add makes a pile with blank end points, listed by "
          "name alone, and OK with it unplaced saves nothing",
          sd["pile_lines"] == [] and label == "1. Pile", f"{label!r}, {sd['pile_lines']}")
    dlg.deleteLater()

    # Distributed loads, both sets: an existing load plus a blank or half row.
    editor = CATEGORY_EDITORS["dloads"]
    load = [{"X": 25.0, "Y": 20.0, "Normal": 750.0}, {"X": 35.0, "Y": 20.0,
                                                      "Normal": 750.0}]
    for si, key in ((0, "dloads"), (1, "dloads2")):
        sd = dict(prof, dloads=[], dloads2=[], dload_dirs=[], dload2_dirs=[])
        sd[key] = [copy.deepcopy(load)]
        dlg = editor.build(sd, None)
        w = dlg._sets[si]
        w.list.setCurrentRow(0)
        w.table._add_row()
        fresh = w.table.result_rows()[-1]
        preview = w.pending_blocks()[0]
        w.table._add_row()
        _type_cell(w.table, 3, "X", "45")
        editor.apply(sd, dlg)
        check(f"Y (Distributed loads, set {si + 1}): Add row opens a blank point "
              f"(Normal 0), not drawn; it and a half-typed row are not saved",
              blank(fresh["X"]) and blank(fresh["Y"]) and fresh["Normal"] == 0.0
              and len(preview) == 2 and sd[key] == [load], f"{sd[key]}")
        dlg.deleteLater()
    # Paste into an empty load grows its table and saves both points.
    sd = dict(prof, dloads=[], dloads2=[], dload_dirs=[], dload2_dirs=[])
    dlg = editor.build(sd, None)
    w = dlg._sets[0]
    w._add_block()
    QApplication.clipboard().setText("25\t20\t750\n35\t20\t750")
    w.table.table.setCurrentCell(0, 0)
    QApplication.sendEvent(w.table.table, QKeyEvent(QEvent.KeyPress, Qt.Key_V,
                                                    Qt.ControlModifier, "v"))
    editor.apply(sd, dlg)
    check("Y (Distributed loads): a pasted block grows an empty load's table and "
          "saves as typed", sd["dloads"] == [load], f"{sd['dloads']}")
    dlg.deleteLater()

    # Seepage boundaries: an existing head plus a blank or half row.
    editor = CATEGORY_EDITORS["seep_bc"]
    sd = dict(prof)
    sd["seepage_bc"] = {"specified_heads": [{"head": 13.0, "kind": "head",
                                             "coords": [(0.0, 10.0), (20.0, 10.0)]}],
                        "specified_fluxes": [], "exit_face": []}
    sd["seepage_bc2"] = {"specified_heads": [], "specified_fluxes": [], "exit_face": []}
    dlg = editor.build(sd, None)
    w = dlg._sets[0]
    w.list.setCurrentRow(0)
    w.table._add_row()
    fresh = w.table.result_rows()[-1]
    drawn = w._pending_entries()[0]["coords"]
    w.table._add_row()
    _type_cell(w.table, 3, "x", "30")
    editor.apply(sd, dlg)
    got = sd["seepage_bc"]["specified_heads"][0]["coords"]
    check("Y (Seep BC): Add row opens a blank point, not drawn; it and a half-typed "
          "row are not saved", blank(fresh["x"]) and blank(fresh["y"])
          and drawn == [(0.0, 10.0), (20.0, 10.0)]
          and [tuple(p) for p in got] == [(0.0, 10.0), (20.0, 10.0)], f"{got}")
    dlg.deleteLater()


# --------------------------------------------------------------------------- #
# Z. The cursor follows the state, never the hand with the hand off
# --------------------------------------------------------------------------- #
def _cursor(dlg):
    return dlg._preview.canvas.view.viewport().cursor().shape()


def check_cursor_states(tmp):
    from PySide6.QtCore import QEvent, QPoint, Qt
    from PySide6.QtWidgets import QApplication, QPushButton
    hands = (Qt.OpenHandCursor, Qt.ClosedHandCursor)
    sd, dlg = _poly_dialog(tmp)
    ve = dlg._vertex_edit
    c = dlg._preview.canvas
    seen = []                 # (state, cursor) with the hand off

    def note(state):
        seen.append((state, _cursor(dlg)))
        return _cursor(dlg)

    first = dlg.list.currentRow()
    try:
        for zoomed in (False, True):
            tag = "zoomed in" if zoomed else "at Fit"
            dlg.list.setCurrentRow(first)        # the dam, whatever was drawn since
            _settle(3)
            if zoomed:
                c.zoom_in()
                c.zoom_in()
                _settle()
            rows = _rows(dlg)
            empty = _vp(dlg, *_frac(dlg, 0.1, 0.1))
            _mouse(dlg, "move", empty)
            idle = note(f"idle ({tag})")
            _mouse(dlg, "move", _vp(dlg, *rows[1]))
            on_vertex = note(f"over a vertex ({tag})")
            a, b = rows[2], rows[3]
            _mouse(dlg, "move", _vp(dlg, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, dy=3))
            on_plus = note(f"over the + ({tag})")
            check(f"Z ({tag}): hand off: the arrow idle, the move cursor on a vertex, "
                  f"the cross on the +",
                  (idle, on_vertex, on_plus)
                  == (Qt.ArrowCursor, Qt.SizeAllCursor, Qt.CrossCursor),
                  f"{idle}, {on_vertex}, {on_plus}")
            add = next(bt for bt in dlg.findChildren(QPushButton)
                       if bt.text() == "Add polygon")
            pts = [_frac(dlg, 0.15, 0.15), _frac(dlg, 0.3, 0.15), _frac(dlg, 0.3, 0.05)]

            def ended(how, finish):
                add.click()
                _settle(2)
                drawing = note(f"drawing ({tag})")
                finish()
                _settle(3)
                _mouse(dlg, "move", empty)
                after = note(f"after {how} ({tag})")
                check(f"Z ({tag}): the cross while drawing, the arrow after it ends by "
                      f"{how} (never the hand)",
                      drawing == Qt.CrossCursor and after == Qt.ArrowCursor
                      and not ve.drawing, f"{drawing} -> {after}")

            def by_enter():
                _draw_points(dlg, pts)
                _key(dlg, Qt.Key_Return)

            def by_double():
                _draw_points(dlg, pts[:2])
                q = _vp(dlg, *pts[2])
                _mouse(dlg, "move", q)
                _mouse(dlg, "press", q)
                _mouse(dlg, "release", q)
                _mouse(dlg, "dbl", q)
                _mouse(dlg, "release", q)

            def by_first_point():
                _draw_points(dlg, pts)
                _click(dlg, _vp(dlg, *_rows(dlg)[0]))

            def by_esc():
                _draw_points(dlg, pts[:2])
                _key(dlg, Qt.Key_Escape)

            def by_undo():
                _draw_points(dlg, pts[:1])
                ve.history.undo()
                ve.history.undo()        # past Add polygon: the drawing goes with it

            for how, fn in (("Enter", by_enter), ("a double-click", by_double),
                            ("a click on the first point", by_first_point),
                            ("Esc", by_esc), ("Undo", by_undo)):
                ended(how, fn)
            # Zoom box on and off.
            c.tool_buttons()["zoom_box"].click()
            box = note(f"zoom box on ({tag})")
            c.tool_buttons()["zoom_box"].click()
            _mouse(dlg, "move", empty)
            off = note(f"zoom box off ({tag})")
            check(f"Z ({tag}): the cross with the zoom box on, the arrow after it",
                  (box, off) == (Qt.CrossCursor, Qt.ArrowCursor), f"{box}, {off}")
            # The hand: open, closed while dragging, open, then the arrow again.
            c.set_hand(True)
            on = _cursor(dlg)
            _mouse(dlg, "press", empty)
            closed = _cursor(dlg)
            _mouse(dlg, "move", empty + QPoint(20, 0), held=True)
            _mouse(dlg, "release", empty + QPoint(20, 0))
            _settle(2)
            reopened = _cursor(dlg)
            c.set_hand(False)
            _mouse(dlg, "move", empty)
            back = note(f"hand off again ({tag})")
            check(f"Z ({tag}): the hand on: open, closed while dragging, open after; "
                  f"off: the arrow",
                  (on, closed, reopened, back) == (Qt.OpenHandCursor,
                                                   Qt.ClosedHandCursor,
                                                   Qt.OpenHandCursor, Qt.ArrowCursor),
                  f"{on}, {closed}, {reopened}, {back}")
            # Space held: the hand, then the state's cursor (the cross mid-drawing).
            add.click()
            _settle(2)
            _key_event(dlg, "press", Qt.Key_Space)
            held = _cursor(dlg)
            _key_event(dlg, "release", Qt.Key_Space)
            let_go = note(f"Space let go mid-drawing ({tag})")
            _key(dlg, Qt.Key_Escape)
            _mouse(dlg, "move", empty)
            note(f"drawing cancelled ({tag})")
            check(f"Z ({tag}): Space held shows the open hand; let go mid-drawing, "
                  f"the cross", (held, let_go) == (Qt.OpenHandCursor, Qt.CrossCursor),
                  f"{held}, {let_go}")
            # Leaving and coming back: the state's cursor.
            QApplication.sendEvent(c.view.viewport(), QEvent(QEvent.Leave))
            QApplication.sendEvent(c.view.viewport(), QEvent(QEvent.Enter))
            note(f"left and came back ({tag})")
            c.fit()
            _settle()
        bad = [(st, cur) for st, cur in seen if cur in hands]
        check("Z: with the hand off the cursor is never the open or closed hand, in "
              "any state", not bad, str(bad))
    finally:
        dlg.reject()
        dlg.deleteLater()


# --------------------------------------------------------------------------- #
# AA. A pan moves the picture at any zoom, Fit included
# --------------------------------------------------------------------------- #
def check_pan_at_fit(tmp):
    from PySide6.QtCore import QPoint, QPointF
    from PySide6.QtWidgets import QFileDialog, QInputDialog
    from PySide6.QtGui import QImage

    def origin(c):
        return c.view.mapFromScene(QPointF(0.0, 0.0))

    sd, dlg = _poly_dialog(tmp)
    c = dlg._preview.canvas
    try:
        _rerender(dlg)                   # a remembered size settles first
        fitted = (c._at_fit(), origin(c), c.view.transform().m11())
        rect0 = c._visible_plot_rect()
        size0 = c._rendered_vp
        ve = dlg._vertex_edit
        _click(dlg, _vp(dlg, *_rows(dlg)[1]))           # the selection marker on it

        def marker():
            sel = ve.selection
            return (c.view.mapFromScene(sel.affine.scene(sel.point)),
                    c.data_to_viewport(*sel.point))
        m0 = marker()
        a = _vp(dlg, *_frac(dlg, 0.5, 0.5))
        c.set_hand(True)
        _drag(dlg, a, a + QPoint(50, 0))
        moved = origin(c)
        m1 = marker()
        check("AA: after a pan at Fit the overlays (the selection marker) still sit "
              "on the plot's point, both moved 50 px",
              m1[0] == m1[1] and m1[0] - m0[0] == QPoint(50, 0), f"{m0} -> {m1}")
        box = c.coord_box()
        _mouse(dlg, "move", a + QPoint(60, 10))
        area = c._visible_plot_rect()
        check("AA: at Fit, a hand drag of 50 px moves the picture 50 px (editor "
              "preview), and the coordinate box follows the plot's corner",
              fitted[0] and fitted[1] == QPoint(0, 0) and moved == QPoint(50, 0)
              and area.left() == rect0.left() + 50
              and box.x() == area.left() + box.MARGIN, f"{fitted} -> {moved}")
        # Save writes the figure, not the scene: the same image after the pan.
        out = []
        real_get, real_int = QFileDialog.getSaveFileName, QInputDialog.getInt
        try:
            for name in ("before.png", "after.png"):
                path = os.path.join(tmp, name)
                QFileDialog.getSaveFileName = staticmethod(
                    lambda *a, **k: (path, "PNG image (*.png)"))
                QInputDialog.getInt = staticmethod(lambda *a, **k: (100, True))
                if name == "after.png":
                    c.set_hand(False)
                c.save_image()
                out.append(QImage(path))
        finally:
            QFileDialog.getSaveFileName, QInputDialog.getInt = real_get, real_int
        check("AA: Save after a pan at Fit writes the same image as the plot "
              "(not the padded scene)", out[0] == out[1] and not out[0].isNull(),
              f"{out[0].size()} vs {out[1].size()}")
        c.fit()
        _settle()
        check("AA: Fit afterwards restores the original framing (the figure at 1:1, "
              "its corner at the viewport's, drawn at the viewport's size)",
              c._at_fit() and origin(c) == QPoint(0, 0)
              and c.view.transform().m11() == 1.0 and c._rendered_vp == size0,
              f"{c._at_fit()}, {origin(c)}, {c._rendered_vp} vs {size0}")
    finally:
        dlg.reject()
        dlg.deleteLater()

    # The main window's view pans by drag at Fit too.
    from studio.main_window import MainWindow
    shutil.copy(POLY_FILE, os.path.join(tmp, "pan_fit.xlsx"))
    mw = MainWindow()
    try:
        mw.resize(1400, 900)
        mw.show()
        mw.open_path(os.path.join(tmp, "pan_fit.xlsx"))
        _settle(60)
        c = mw.canvas
        c.fit()
        _settle()
        o0 = origin(c)
        vpw = c.view.viewport()
        a = QPoint(vpw.width() // 2, vpw.height() // 2)

        class _Pane:
            _preview = type("P", (), {"canvas": c})()
        _drag(_Pane, a, a + QPoint(50, 0))
        check("AA: at Fit, a 50 px drag in the main window's view moves the picture "
              "50 px", c._at_fit() is False and origin(c) - o0 == QPoint(50, 0),
              f"{o0} -> {origin(c)}")
        c.fit()
        _settle()
        check("AA: ... and Fit puts it back", c._at_fit() and origin(c) == o0)
    finally:
        mw.doc._dirty = False
        mw.close()
        mw.deleteLater()
        _settle(5)


# --------------------------------------------------------------------------- #
# AB. The preview's figure fills its pane, through opening and every resize
# --------------------------------------------------------------------------- #
def _fills(dlg):
    """(figure footprint == viewport within a pixel, detail)."""
    c = dlg._preview.canvas
    it = c._pixitem
    vp = c.view.viewport()
    if it is None:
        return False, "no raster"
    pm = it.pixmap()
    w, h = pm.width() * it.scale(), pm.height() * it.scale()
    k = c.view.transform().m11()
    ok = abs(w * k - vp.width()) <= 1.01 or abs(h * k - vp.height()) <= 1.01
    ok = ok and abs(w - vp.width() / k) <= 1.5 and abs(h - vp.height() / k) <= 1.5
    return ok, f"figure {w:.0f}x{h:.0f} at x{k:.3f}, viewport {vp.width()}x{vp.height()}"


def check_preview_fills(tmp, big=False):
    """``big``: in the child on a 3440 x 1440 (2x) screen (``--fill-leg``), where
    the dialogs open at their real large size, so the open-then-redraw path is the
    one checked; otherwise on the default small screen, resized to 1600 x 1000."""
    from studio.editors import CATEGORY_EDITORS, PolygonEditor, ProfileEditor
    prof = _load(PROFILE_FILE, tmp)
    nonc = _load(NONCIRC_FILE, tmp)
    poly = _load(POLY_FILE, tmp)
    prof_ll = dict(prof, line_loads=[{"x": 30.0, "y": 10.0, "P": 10.0,
                                       "angle": -90.0, "label": "a"}])
    builds = [
        ("Polygons", lambda: PolygonEditor().build(poly, None)),
        ("Profile lines", lambda: ProfileEditor().build(prof, None)),
        ("Piezometric lines (empty: drawing at open)",
         lambda: CATEGORY_EDITORS["piezo"].build(dict(prof, piezo_line=[],
                                                      piezo_line2=[]), None)),
        ("Non-circular surface (empty: drawing at open)",
         lambda: CATEGORY_EDITORS["non_circ"].build(dict(nonc, non_circ=[]), None)),
        ("Line loads", lambda: CATEGORY_EDITORS["line_loads"].build(prof_ll, None)),
        ("Circles", lambda: CATEGORY_EDITORS["circles"].build(prof, None)),
    ]
    for name, build in builds:
        dlg = build()
        _open(dlg)
        if big:
            where = f"opening at {dlg.width()}x{dlg.height()} on a 3440x1440 screen"
        else:
            dlg.resize(1600, 1000)
            where = "at 1600x1000"
        _rerender(dlg)
        c = dlg._preview.canvas
        ok, det = _fills(dlg)
        cap = dlg._preview._caption
        check(f"AB ({name}): {where}, the figure fills the preview before any "
              f"interaction, and the caption takes only its lines",
              ok and (cap is None or cap.height() <= 4 * cap.fontMetrics().lineSpacing()
                      + 8), f"{det}, caption {cap.height() if cap else None}")
        sizes = []
        for wh in ((1800, 1100), (1150, 760)):
            dlg.resize(*wh)
            _rerender(dlg)
            sizes.append(_fills(dlg))
        check(f"AB ({name}): resized larger and smaller, the figure is redrawn to "
              f"fill it", all(o for o, _ in sizes), str([d for _, d in sizes]))
        # Zoomed, then resized: the same data point in the middle, the same scale.
        c.zoom_in()
        c.zoom_in()
        _settle()
        before = c._view_anchor()
        dlg.resize(1500, 950)
        _rerender(dlg)
        after = c._view_anchor()
        kept = (before and after and _near(before[0], after[0],
                                           2.0 / before[1])
                and abs(after[1] - before[1]) <= 0.01 * before[1])
        check(f"AB ({name}): zoomed, then resized: the middle of the view and the "
              f"scale are kept", bool(kept), f"{before} -> {after}")
        dlg.reject()
        dlg.deleteLater()
        _settle(3)

    # A remembered size: the dialog reopens at it with the figure filling it. (On
    # the small default screen a remembered size is held to the screen, so the
    # size itself is checked on the big one.)
    dlg = CATEGORY_EDITORS["non_circ"].build(dict(nonc, non_circ=[]), None)
    _open(dlg)
    dlg.resize(1300, 880)
    _rerender(dlg)
    dlg.reject()
    dlg.deleteLater()
    _settle(3)
    dlg = CATEGORY_EDITORS["non_circ"].build(dict(nonc, non_circ=[]), None)
    _open(dlg)
    _rerender(dlg)
    ok, det = _fills(dlg)
    size_ok = (dlg.width(), dlg.height()) == (1300, 880) or not big
    check("AB: reopened at its remembered size, the non-circular editor's figure "
          "fills the preview", size_ok and ok, f"{dlg.width()}x{dlg.height()}, {det}")
    dlg.reject()
    dlg.deleteLater()


# --------------------------------------------------------------------------- #
# AC. Left panes open wide enough for their text
# --------------------------------------------------------------------------- #
def check_left_panes(tmp, big=False):
    """The Piezometric dialog's tab bar shows both labels in full (no scroll
    arrows), at its opening size and at a remembered size with the pane dragged
    narrow."""
    from PySide6.QtWidgets import QToolButton
    from studio.editors import CATEGORY_EDITORS
    where = "on a 3440x1440 screen" if big else "on the default screen"
    prof = _load(PROFILE_FILE, tmp)

    def tab_fit(dlg):
        tb = dlg._tabs.tabBar()
        arrows = [b for b in tb.findChildren(QToolButton) if b.isVisible()]
        labels = [tb.tabText(i) for i in range(tb.count())]
        return (tb.sizeHint().width() <= tb.width() and not arrows,
                f"{labels}: needs {tb.sizeHint().width()}, has {tb.width()}, "
                f"{len(arrows)} scroll arrow(s)")

    dlg = _open(CATEGORY_EDITORS["piezo"].build(prof, None))
    _rerender(dlg)
    ok, det = tab_fit(dlg)
    pv = dlg._preview.width()
    check(f"AC: the Piezometric dialog opens ({where}) with both tab labels in full, "
          f"no scroll arrows, and the preview keeps its room",
          ok and pv >= dlg._preview.minimumSizeHint().width(), f"{det}; preview {pv}")
    # The user drags the pane narrow; reopened, it is wide enough again.
    sp = dlg._split
    sizes = sp.sizes()
    sp.setSizes([60, sum(sizes) - 60])
    sp.splitterMoved.emit(60, 1)
    _settle(5)
    dlg.reject()
    dlg.deleteLater()
    _settle(3)
    dlg = _open(CATEGORY_EDITORS["piezo"].build(prof, None))
    _rerender(dlg)
    ok, det = tab_fit(dlg)
    check(f"AC: reopened at a remembered size ({where}) after the tab pane was "
          f"dragged narrow, both tab labels are still in full", ok, det)
    dlg.reject()
    dlg.deleteLater()


#: Norm's display: 3440 x 1440 at 2x.
BIG_SCREEN = {"name": "big", "x": 0, "y": 0, "width": 3440, "height": 1440,
              "logicalDpi": 96, "logicalBaseDpi": 96, "dpr": 2}


def check_fill_big_screen():
    """AB on a 3440 x 1440 (2x) screen, in a child process of its own."""
    with tempfile.TemporaryDirectory() as tmp:
        cfg = os.path.join(tmp, "screen.json")
        with open(cfg, "w") as fh:
            json.dump({"synchronousWindowSystemEvents": False,
                       "windowFrameMargins": False, "screens": [BIG_SCREEN]}, fh)
        env = dict(os.environ, QT_QPA_PLATFORM=f"offscreen:configfile={cfg}",
                   MPLBACKEND="Agg", PYTHONPATH=_REPO)
        proc = subprocess.run([sys.executable, os.path.abspath(__file__),
                               "--fill-leg", os.path.join(tmp, "f.ini")],
                              env=env, capture_output=True, text=True, cwd=_REPO)
    line = next((ln for ln in proc.stdout.splitlines()
                 if ln.startswith("FILL-LEG ")), None)
    if line is None:
        check("AB: the 3440x1440 fill leg ran", False,
              (proc.stdout[-300:] + proc.stderr[-900:]).strip())
        return
    for name, ok, detail in json.loads(line[len("FILL-LEG "):]):
        check(name, ok, detail)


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
            rec = {"name": name, "w": dlg.width(), "h": dlg.height(),
                   "hint_h": max(dlg.sizeHint().height(),
                                 dlg.minimumSizeHint().height())}
            if split_attr is not None:
                rec["sizes"] = getattr(dlg, split_attr).sizes()
            ve = getattr(dlg, "_vertex_edit", None)
            if ve is not None:
                rec["fold"] = ve.bar.fold_stage()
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
        circles_h = next(d["h"] for d in res["dialogs"] if d["name"] == "Starting circles")
        for d in res["dialogs"]:
            ow, oh = old.get(d["name"], (0, 0))
            want_w, want_h = max(ew, ow), max(eh, oh)
            if d["name"] in ("Starting circles", "Line loads"):
                # Their tables rarely hold more than a few rows: they open at the
                # height their content asks for, never over the editors' height
                # (Norm), at the editors' width.
                want_h = min(eh, d["hint_h"])
                if d["name"] == "Line loads":
                    # Never shorter than Starting circles (Norm 1108a): its own
                    # content, a short table, would leave the plot a strip.
                    want_h = min(eh, max(d["hint_h"], circles_h))
                ok = (d["w"] >= want_w and d["w"] <= max(want_w, int(0.9 * aw))
                      and abs(d["h"] - want_h) <= 2)
                check(f"O ({tag}): {d['name']} opens at its content's height "
                      f"(capped at the editors'), at the editors' width", ok,
                      f"{d['w']} x {d['h']}, want {want_w} x {want_h}")
                if "sizes" in d:
                    check(f"O ({tag}): {d['name']}'s preview takes the extra width",
                          d["sizes"][-1] == max(d["sizes"]), str(d["sizes"]))
                continue
            if d["name"] == "Build joint network":
                # Sized from its content first (the preview as wide as the
                # section's aspect asks, up to 90% of the screen), which is the old
                # size the editors' size never goes under.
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
            if "fold" in d and d["w"] >= 1600:
                check(f"O ({tag}): at {d['w']} px {d['name']} shows the whole toolbar "
                      f"row, nothing folded", d["fold"] == 0, f"stage {d['fold']}")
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
                       check_profile, check_profile_max_depth,
                       check_piezo, check_noncirc,
                       check_cancel_and_pan, check_other_preview_keeps_zoom,
                       check_toolbar_row, check_overlays, check_zoom_icons,
                       check_angle_lock, check_align, check_visible_only,
                       check_zoom_buttons_middle, check_profile_overlays,
                       check_deselect, check_axis_labels,
                       check_empty_start, check_generate_ends_drawing,
                       check_line_grid, check_typing_ends_drawing,
                       check_segment_editors, check_line_loads,
                       check_seep_bc, check_dloads, check_delete_whole,
                       check_new_item_blank_row, check_undo_whole_drawing,
                       check_circles, check_drawing_tips, check_empty_view,
                       check_view_range,
                       check_take_back,
                       check_click_distance, check_hand,
                       check_blank_rows_all_tables, check_cursor_states,
                       check_pan_at_fit, check_preview_fills, check_left_panes):
                try:
                    fn(tmp)
                except Exception as exc:
                    import traceback
                    traceback.print_exc()
                    check(f"{fn.__name__} ran", False, repr(exc))
            try:
                check_fill_big_screen()
            except Exception as exc:
                import traceback
                traceback.print_exc()
                check("check_fill_big_screen ran", False, repr(exc))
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
    if "--fill-leg" in sys.argv:
        import matplotlib
        matplotlib.use("Agg")
        _app()
        ini = sys.argv[sys.argv.index("--fill-leg") + 1]
        results = []
        real = globals()["check"]

        def record(name, cond, detail=""):
            results.append((name, bool(cond), str(detail)))
        globals()["check"] = record
        tmp = tempfile.mkdtemp()
        try:
            with studio_settings.redirected(path=ini):
                screen = _app().primaryScreen()
                record("AB: the fill leg runs on a 3440x1440 screen at 2x",
                       (screen.size().width(), screen.size().height(),
                        screen.devicePixelRatio()) == (3440, 1440, 2.0),
                       f"{screen.size()} x{screen.devicePixelRatio()}")
                check_preview_fills(tmp, big=True)
                check_left_panes(tmp, big=True)
        except Exception as exc:
            record("AB: the fill leg ran", False, repr(exc))
        finally:
            globals()["check"] = real
            shutil.rmtree(tmp, ignore_errors=True)
        print("FILL-LEG " + json.dumps(results))
        return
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
