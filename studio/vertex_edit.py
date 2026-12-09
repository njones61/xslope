"""Interactive vertex editing on a geometry editor's preview: select, drag, insert,
nudge and delete the vertices of the item an editor has selected, with snapping to
the other inputs, and an undo history for everything the dialog edits.

Four editors carry it: Polygons and Profile lines (``MatGeometryDialog``), the
piezometric lines (``TabbedTableEditorDialog``, the active tab's line) and the
non-circular surface (``TableEditorDialog``).

The preview is a Matplotlib figure rendered to a pixmap (:class:`~studio.canvas.
MplCanvas`), and redrawing the figure on every mouse move would leave the vertex
trailing behind the pointer. So a drag is drawn as a Qt item over the pixmap, in
scene coordinates that follow the plot's axes through zoom and pan — the moving
vertex and the segments that meet at it — and the figure is redrawn once, from the
table, when the vertex is dropped. The seepage view's flow trace draws over the
same pixmap the same way. The grid dots are a second item, drawn UNDER the pixmap,
whose background is left transparent so they show through behind the plot.

The controller reads the host dialog's pending geometry and writes through the
host, so a point placed with the mouse lands exactly where a typed one does: in the
table, pending until OK, and discarded by Cancel. Each gesture is one change in the
dialog's :class:`EditHistory`.

Gestures, by mode:

* **Select** — hovering a vertex of the selected item rings it; pressing on one
  selects its row, and dragging moves it, together with every vertex of the other
  items this dialog edits that sits at the same point. Shift-drag moves the selected
  item's vertex alone. The press is kept from the view, so the drag does not pan. A
  press anywhere else is the view's: a drag pans and a click selects the line, zone
  or vertex under it. Esc during a drag puts the vertex back.
* **Add point** — a click near an edge of the selected item inserts a point on that
  edge (a polygon's closing edge, last point to first, included), and into the same
  edge of every other edited item that shares it; a click near one of its vertices
  selects that row; a click anywhere else inserts a point after the selected row
  (or at the end), and the new row is selected, so successive clicks trace an
  outline. A drag still pans. Enter, Esc or a double-click goes back to Select.
* Delete or Backspace on the preview (or the Delete button) removes the selected
  vertex, and the same point from every other edited item, unless that would leave
  the other item too few points to be a polygon (three) or a line (two). The arrow
  keys move the selected vertex by the grid step (Shift: ten steps).

Snapping, in priority order: **Points** (a vertex of any input within
:data:`TOL_PX` screen pixels: a square marks it), **Lines** (the nearest point on
any input's segment, or where two segments cross: a diamond) and **Grid** (the
nearest node of the chosen step: a cross). Holding Option (Alt) places the point
freely. A point that does not snap is rounded to the power of ten at or just under
one screen pixel (:func:`round_step`), so the digits written are the digits the
pointer could actually place.
"""

from __future__ import annotations

import math
import sys
from contextlib import contextmanager

import numpy as np
from PySide6.QtCore import QEvent, QObject, QPoint, QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QBrush, QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QButtonGroup, QCheckBox, QComboBox, QGraphicsItem, QHBoxLayout, QLabel,
    QSizePolicy, QToolButton, QVBoxLayout, QWidget,
)

#: Pick and snap radius, in screen pixels: the preview's own click-pick radius, so
#: a vertex that rings under the pointer is the vertex a click would pick.
TOL_PX = 8
#: Pointer travel, in screen pixels, that turns a press into a drag: the preview's
#: own click threshold, so a click and a drag are told apart the same way.
DRAG_PX = 4
#: The grid steps offered, in model units.
GRID_STEPS = (0.1, 0.5, 1.0, 2.0, 5.0, 10.0)
#: Grid dots closer than this on screen are thinned (every 2nd, 5th, 10th... drawn).
GRID_DOT_MIN_PX = 6
#: Two vertices of different items are the same point when they are this close,
#: as a share of the model's extent: well below anything typed or placed on
#: purpose, well above the floating-point noise of a computed coordinate.
SAME_POINT_FRAC = 1e-6
#: Arrow keys move a vertex one grid step; with Shift, this many.
NUDGE_FAST = 10

#: The moving vertex and its segments: the preview's emphasis color, the color the
#: selected item is drawn in, so the drag reads as the selected item moving.
_DRAG_COLOR = "#ff6d00"
#: A ring that would cross itself where the vertex is being dropped.
_BAD_COLOR = "#d50000"
#: The ring on the vertex under the pointer: a dark blue, which stands apart from
#: the orange the selected item is drawn in.
_HOVER_COLOR = "#0d47a1"
#: Snap markers: the green CAD programs use for an object snap.
_SNAP_COLOR = "#2e7d32"
#: Grid dots: light enough to sit behind the section without competing with it.
_GRID_COLOR = "#b4b4b4"
#: Marker sizes, in screen pixels (they keep their size at any zoom).
_RING_PX = 7
_SNAP_PX = 6
_DOT_PX = 4.5

#: The modifier key that turns snapping off for one placement, by the name the
#: keyboard in front of the user prints on it.
_FREE_KEY = "Option" if sys.platform == "darwin" else "Alt"


# --------------------------------------------------------------------------- #
# Geometry helpers (Qt-free)
# --------------------------------------------------------------------------- #
def round_step(pixel):
    """The rounding step for a point placed with the pointer: the power of ten at
    or just under ``pixel``, the data size of one screen pixel. A pointer cannot
    place a point more finely than a pixel, so digits below it are noise; a power of
    ten keeps the written numbers plain (23.45, never 23.4375). At the fitted view
    of a 70 m section in a preview a thousand pixels wide this is 0.01; zoomed in
    ten times it is 0.001. None when the pixel size is unusable."""
    if not (pixel and pixel > 0 and math.isfinite(pixel)):
        return None
    return 10.0 ** math.floor(math.log10(pixel))


def round_to(value, step):
    """``value`` rounded to a multiple of ``step``, written without the binary
    noise a plain multiply leaves (23.450000000000003)."""
    if not step:
        return float(value)
    places = max(0, -int(math.floor(math.log10(step) + 1e-9)))
    return round(round(value / step) * step, places) + 0.0       # -0.0 reads as 0


def _clean(value):
    """A sum like 24.1 + 0.1 without its binary tail (24.200000000000003)."""
    return float(f"{value:.12g}") + 0.0


def _finite_xy(x, y):
    """(x, y) as floats, or None when either is missing or not a number."""
    try:
        fx, fy = float(x), float(y)
    except (TypeError, ValueError):
        return None
    if not (math.isfinite(fx) and math.isfinite(fy)):
        return None
    return fx, fy


def _coords(seq):
    out = []
    for c in seq or []:
        try:
            p = _finite_xy(c[0], c[1])
        except (TypeError, IndexError, KeyError):
            p = None
        if p is not None:
            out.append(p)
    return out


def model_geometry(slope_data, skip=()):
    """Every geometric input ``slope_data`` carries, as ``(coords, closed)``
    polylines — what a placed point can snap to.

    Read from the inputs as they were entered. The ground surface and the domain
    outline are built from the profile lines or polygons, so while a dialog edits
    those sources the built copy is stale (a snap to it would land where the
    preview no longer draws anything): they are included only when neither source
    is being edited. ``skip`` names the keys the calling dialog edits itself; it
    supplies their pending vertices separately."""
    sd = slope_data or {}
    out = []

    def add(coords, closed=False):
        c = _coords(coords)
        if c:
            out.append((c, closed and len(c) >= 3))

    if "profile_lines" not in skip:
        for ln in sd.get("profile_lines") or []:
            if isinstance(ln, dict):
                add(ln.get("coords"))
    if "polygons" not in skip:
        for p in sd.get("polygons") or []:
            poly = p.get("polygon") if isinstance(p, dict) else p
            if poly is not None and hasattr(poly, "exterior"):
                add(list(poly.exterior.coords)[:-1], closed=True)
            elif isinstance(p, dict):
                add(p.get("coords"), closed=True)
    for key in ("ssr_zones", "refine_zones", "joint_zones"):
        if key in skip:
            continue
        for z in sd.get(key) or []:
            if isinstance(z, dict):
                add(z.get("polygon"), closed=True)
    if "profile_lines" not in skip and "polygons" not in skip:
        gs = sd.get("ground_surface")
        if gs is not None and not getattr(gs, "is_empty", True):
            add(list(gs.coords))
        dom = sd.get("domain_polygon")
        if dom is not None and hasattr(dom, "exterior") and not dom.is_empty:
            add(list(dom.exterior.coords)[:-1], closed=True)
    for key in ("piezo_line", "piezo_line2"):
        if key not in skip:
            add(sd.get(key))
    if "non_circ" not in skip:
        add([(r.get("X"), r.get("Y")) for r in sd.get("non_circ") or []
             if isinstance(r, dict)])
    for key in ("dloads", "dloads2"):
        for block in sd.get(key) or []:
            add([(r.get("X"), r.get("Y")) for r in block or [] if isinstance(r, dict)])
    # Two-point lines: the reinforcement, joint and pile rows as entered (the
    # per-point reinforce_lines list is built from reinforcement_lines).
    for key in ("reinforcement_lines", "joint_lines", "pile_lines"):
        for r in sd.get(key) or []:
            if isinstance(r, dict):
                add([(r.get("x1"), r.get("y1")), (r.get("x2"), r.get("y2"))])
    for r in sd.get("line_loads") or []:
        if isinstance(r, dict):
            add([(r.get("x"), r.get("y"))])
    for key in ("seepage_bc", "seepage_bc2"):
        bc = sd.get(key) or {}
        if not isinstance(bc, dict):
            continue
        for kind in ("specified_heads", "specified_fluxes"):
            for b in bc.get(kind) or []:
                if isinstance(b, dict):
                    add(b.get("coords"))
        add(bc.get("exit_face"))
    return out


def model_vertices(slope_data, skip=()):
    """Every vertex of :func:`model_geometry`, as (x, y) pairs."""
    return [p for coords, _closed in model_geometry(slope_data, skip) for p in coords]


def model_segments(slope_data, skip=()):
    """Every segment of :func:`model_geometry`, as ((x1, y1), (x2, y2)) pairs."""
    return [(a, b) for coords, closed in model_geometry(slope_data, skip)
            for _k, a, b in _segments(coords, closed)]


def _nearest(points, x, y, tol, skip=None):
    """Index of the point of ``points`` nearest (x, y) within ``tol``, or None.
    ``skip`` is a set of indexes left out (the vertices being dragged)."""
    best, best_d = None, tol
    for i, p in enumerate(points):
        if (skip and i in skip) or p is None:
            continue
        d = math.hypot(p[0] - x, p[1] - y)
        if d <= best_d:
            best, best_d = i, d
    return best


def _project(x, y, a, b):
    """The foot of (x, y) on segment a-b, and its distance from (x, y)."""
    ax, ay = a
    dx, dy = b[0] - ax, b[1] - ay
    L2 = dx * dx + dy * dy
    t = 0.0 if L2 <= 0 else max(0.0, min(1.0, ((x - ax) * dx + (y - ay) * dy) / L2))
    px, py = ax + t * dx, ay + t * dy
    return (px, py), math.hypot(x - px, y - py)


def _on_segment(foot, a, b, step):
    """``foot`` (a point on segment a-b) moved along the segment so that its
    coordinate along the segment's main direction is a multiple of ``step``, with
    the other computed from the segment itself: the point stays EXACTLY on the line
    (a horizontal edge keeps its y to the last digit) while its position along it
    is written in plain digits rather than a pointer's floating-point x."""
    if not step:
        return foot
    dx, dy = b[0] - a[0], b[1] - a[1]
    if abs(dx) >= abs(dy):
        if dx == 0:
            return foot
        lo, hi = sorted((a[0], b[0]))
        x = min(max(round_to(foot[0], step), lo), hi)
        y = a[1] if dy == 0 else a[1] + (x - a[0]) * dy / dx
        return (x, y)
    lo, hi = sorted((a[1], b[1]))
    y = min(max(round_to(foot[1], step), lo), hi)
    x = a[0] if dx == 0 else a[0] + (y - a[1]) * dx / dy
    return (x, y)


def _segments(coords, closed):
    """The (k, a, b) segments of a vertex list; a closed ring adds last -> first."""
    n = len(coords)
    out = [(k, coords[k], coords[k + 1]) for k in range(n - 1)]
    if closed and n >= 3:
        out.append((n - 1, coords[n - 1], coords[0]))
    return out


def _crossing(p1, p2, p3, p4):
    """Where segments p1-p2 and p3-p4 cross, or None (parallel, or apart)."""
    d1x, d1y = p2[0] - p1[0], p2[1] - p1[1]
    d2x, d2y = p4[0] - p3[0], p4[1] - p3[1]
    den = d1x * d2y - d1y * d2x
    if abs(den) <= 1e-15 * (abs(d1x) + abs(d1y)) * (abs(d2x) + abs(d2y)):
        return None
    ex, ey = p3[0] - p1[0], p3[1] - p1[1]
    t = (ex * d2y - ey * d2x) / den
    u = (ex * d1y - ey * d1x) / den
    eps = 1e-9
    if -eps <= t <= 1 + eps and -eps <= u <= 1 + eps:
        return (p1[0] + t * d1x, p1[1] + t * d1y)
    return None


def _direction(coords, order):
    """+1 when a line with an ordering rule runs left to right, -1 right to left,
    0 for no rule. ``order`` is "ascending" (profile lines: always left to right)
    or "monotone" (piezometric lines, the non-circular surface: either way, as
    entered, decided by the first and last points)."""
    if order == "ascending":
        return 1
    if order == "monotone":
        # Undecided until the line has two points: the second point placed sets
        # the direction a line being traced runs in.
        xs = [c[0] for c in coords if c is not None and math.isfinite(c[0])]
        if len(xs) < 2 or xs[-1] == xs[0]:
            return 0 if len(xs) < 2 else 1
        return -1 if xs[-1] < xs[0] else 1
    return 0


def _x_bounds(coords, before, after, sign):
    """The x range a point between rows ``before`` and ``after`` (either may be
    off the end) may take on a line running in direction ``sign``."""
    if not sign:
        return (None, None)
    n = len(coords)
    a = coords[before][0] if 0 <= before < n else None
    b = coords[after][0] if 0 <= after < n else None
    return (a, b) if sign > 0 else (b, a)


def _merge_bounds(bounds):
    """The intersection of several x ranges ((None, None) for none)."""
    lo = hi = None
    for a, b in bounds:
        if a is not None:
            lo = a if lo is None else max(lo, a)
        if b is not None:
            hi = b if hi is None else min(hi, b)
    return (lo, hi)


def _clamp_x(x, lo, hi):
    """``x`` held between ``lo`` and ``hi`` (either may be None). A pair that is
    itself out of order (a line that already turns back there) clamps nothing: the
    dialog's OK check names that turn, and holding the point to an impossible range
    would only hide it."""
    if lo is not None and hi is not None and lo > hi:
        return x
    if lo is not None and x < lo:
        x = lo
    if hi is not None and x > hi:
        x = hi
    return x


def _in_range(x, lo, hi):
    if lo is not None and hi is not None and lo > hi:
        return True
    return (lo is None or x >= lo) and (hi is None or x <= hi)


def ring_crossing(coords):
    """Where the closed ring through ``coords`` crosses itself, as (x, y), or None.

    A crossing, not a touch: GEOS's own validity reason, the test the union that
    builds the ground surface fails on ("Self-intersection"). A ring that only
    touches itself at a point is left alone, as the loader leaves it."""
    pts = _coords(coords)
    if len(pts) < 4:
        return None                     # a triangle cannot cross itself
    try:
        from shapely.geometry import Polygon
        from shapely.validation import explain_validity
        why = explain_validity(Polygon(pts))
    except Exception:
        return None
    if not why.startswith("Self-intersection"):
        return None
    import re
    m = re.search(r"\[\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\]", why)
    if m is None:
        return pts[0]
    return float(m.group(1)), float(m.group(2))


# --------------------------------------------------------------------------- #
# The dialog's edit history
# --------------------------------------------------------------------------- #
class EditHistory(QObject):
    """Undo and redo for an editor dialog, as snapshots of everything it edits.

    ``capture() -> (data, selection)`` reads the dialog's whole pending state and
    ``restore(data, selection)`` puts it back. :meth:`record` is called after every
    change; a call that finds the data unchanged (a selection moved, a redraw) adds
    nothing, so the history holds edits only. Consecutive changes that share a
    ``merge`` key (keystrokes in one field, arrow-key nudges of one vertex) are one
    step. A :meth:`batch` makes a compound edit (a shared vertex moved in four
    polygons) one step however many writes it takes.

    Snapshots rather than inverse operations because every kind of edit the dialog
    allows — a typed cell, a pasted block, a Type change, an item added — has to be
    undoable, and a snapshot is the one record that cannot forget a field."""

    changed = Signal()

    def __init__(self, capture, restore, parent=None):
        super().__init__(parent)
        self._capture = capture
        self._restore = restore
        self._states = []
        self._i = 0
        self._merge = None
        self._depth = 0
        self._restoring = False

    def start(self):
        """Take the state the dialog opened with as the bottom of the history.
        Called once the dialog is built; changes before it are not edits."""
        self._states = [self._capture()]
        self._i = 0
        self._merge = None
        self.changed.emit()

    @staticmethod
    def _key(data):
        return repr(data)

    def record(self, merge=None):
        if self._depth or self._restoring or not self._states:
            return
        data, sel = self._capture()
        if self._key(data) == self._key(self._states[self._i][0]):
            return
        top = self._i == len(self._states) - 1
        if merge is not None and merge == self._merge and top and self._i > 0:
            self._states[self._i] = (data, sel)
        else:
            del self._states[self._i + 1:]
            self._states.append((data, sel))
            self._i += 1
        self._merge = merge
        self.changed.emit()

    @contextmanager
    def batch(self, merge=None):
        """Changes made inside the block are recorded as one step at its end."""
        self._depth += 1
        try:
            yield
        finally:
            self._depth -= 1
            if not self._depth:
                self.record(merge)

    def restoring(self):
        return self._restoring

    def can_undo(self):
        return self._i > 0

    def can_redo(self):
        return self._i < len(self._states) - 1

    def undo(self):
        if not self.can_undo():
            return False
        # The step undone is shown where it happened: its selection, not the
        # older one, so the vertex that moved back is the one selected.
        sel = self._states[self._i][1]
        self._i -= 1
        self._apply(self._states[self._i][0], sel)
        return True

    def redo(self):
        if not self.can_redo():
            return False
        self._i += 1
        self._apply(*self._states[self._i])
        return True

    def _apply(self, data, sel):
        self._restoring = True
        try:
            self._restore(data, sel)
        finally:
            self._restoring = False
        self._merge = None
        self.changed.emit()


def install_undo_shortcuts(dialog, history):
    """Cmd/Ctrl-Z and Shift-Cmd/Ctrl-Z (the platform's own Undo and Redo keys) on
    ``dialog``. A line edit being typed in keeps them for its own text, as it does
    everywhere: Qt hands a focused editor the standard keys first."""
    from PySide6.QtGui import QKeySequence, QShortcut
    for std, slot in ((QKeySequence.Undo, history.undo),
                      (QKeySequence.Redo, history.redo)):
        # Every binding the platform gives the standard key (Redo is Shift-Cmd-Z on
        # macOS, Ctrl-Y and Shift-Ctrl-Z elsewhere).
        for seq in QKeySequence.keyBindings(std):
            sc = QShortcut(seq, dialog)
            sc.activated.connect(slot)
    return dialog


# --------------------------------------------------------------------------- #
# Items drawn over (and under) the preview's pixmap
# --------------------------------------------------------------------------- #
class _Affine:
    """The axes' data -> scene map as of the last raster."""

    def __init__(self):
        self.A = None
        self.b = None
        self.rect = QRectF()

    def set(self, m):
        if m is None:
            self.A = self.b = None
            self.rect = QRectF()
        else:
            self.A, self.b, self.rect = m[0], m[1], QRectF(m[2])

    def scene(self, p):
        A, b = self.A, self.b
        return QPointF(float(A[0, 0] * p[0] + A[0, 1] * p[1] + b[0]),
                       float(A[1, 0] * p[0] + A[1, 1] * p[1] + b[1]))


class _VertexOverlay(QGraphicsItem):
    """The vertex editor's live marks, drawn over the plot's pixmap in scene
    coordinates: the ring on the vertex under the pointer, the snap marker (square
    for a point, diamond for a line, cross for the grid), and, during a drag, the
    moving vertex with the segments that meet at it (red when the ring it belongs
    to would cross itself).

    Points are held in DATA coordinates and mapped through the axes' affine map
    (:meth:`MplCanvas.scene_transform`) as they are painted, so the marks follow the
    plot through a resize or a refine. Lines use a cosmetic pen and markers are
    drawn in device pixels, so both keep their on-screen size at any zoom."""

    def __init__(self):
        super().__init__()
        self.setZValue(20)
        self.affine = _Affine()
        self._ring = None
        self._snap = None           # (kind, (x, y))
        self._dot = None
        self._lines = []
        self._bad = False
        self._rect = QRectF()

    def set_affine(self, m):
        self.affine.set(m)
        self._refresh()

    def set_marks(self, ring=None, snap=None, dot=None, lines=(), bad=False):
        self._ring, self._snap, self._dot, self._bad = ring, snap, dot, bool(bad)
        self._lines = [list(ln) for ln in lines if len(ln) >= 2]
        self._refresh()

    def drag_marks(self):
        """The dropped vertex's marks, kept until the preview has the edit."""
        return {"dot": self._dot, "lines": self._lines, "bad": self._bad}

    def marks(self):
        """What is drawn, in data coordinates (for checks)."""
        return {"ring": self._ring, "snap": self._snap, "dot": self._dot,
                "lines": [list(ln) for ln in self._lines], "bad": self._bad}

    def _refresh(self):
        """Re-bound the item around what it draws, padded by the markers' size in
        scene units at the current zoom, so a repaint covers only that patch."""
        pts = [p for p in (self._ring, self._dot) if p is not None]
        if self._snap is not None:
            pts.append(self._snap[1])
        for ln in self._lines:
            pts.extend(ln)
        self.prepareGeometryChange()
        if self.affine.A is None or not pts:
            self._rect = QRectF()
        else:
            sp = [self.affine.scene(p) for p in pts]
            xs = [p.x() for p in sp]
            ys = [p.y() for p in sp]
            scale = 1.0
            sc = self.scene()
            if sc is not None and sc.views():
                scale = sc.views()[0].transform().m11() or 1.0
            pad = (2 * _RING_PX + 4) / scale
            self._rect = QRectF(min(xs) - pad, min(ys) - pad,
                                max(xs) - min(xs) + 2 * pad,
                                max(ys) - min(ys) + 2 * pad)
        self.update()

    def boundingRect(self):
        return self._rect

    def paint(self, painter, option, widget=None):
        if self.affine.A is None:
            return
        painter.setRenderHint(QPainter.Antialiasing, True)
        if self._lines:
            pen = QPen(QColor(_BAD_COLOR if self._bad else _DRAG_COLOR))
            pen.setCosmetic(True)
            pen.setWidthF(2.0)
            painter.setPen(pen)
            painter.setBrush(Qt.NoBrush)
            for ln in self._lines:
                painter.drawPolyline(QPolygonF([self.affine.scene(p) for p in ln]))
        # Markers in device pixels: map each point through the painter's transform,
        # then draw with none, so a ring is the same size at every zoom.
        world = painter.worldTransform()
        painter.save()
        painter.resetTransform()
        if self._dot is not None:
            c = world.map(self.affine.scene(self._dot))
            painter.setPen(QPen(QColor("white"), 1.5))
            painter.setBrush(QBrush(QColor(_BAD_COLOR if self._bad else _DRAG_COLOR)))
            painter.drawEllipse(c, _DOT_PX, _DOT_PX)
        painter.setBrush(Qt.NoBrush)
        if self._ring is not None:
            c = world.map(self.affine.scene(self._ring))
            for color, width in (("white", 4.0), (_HOVER_COLOR, 2.0)):
                painter.setPen(QPen(QColor(color), width))
                painter.drawEllipse(c, _RING_PX, _RING_PX)
        if self._snap is not None:
            kind, xy = self._snap
            c = world.map(self.affine.scene(xy))
            s = _SNAP_PX
            for color, width in (("white", 4.0), (_SNAP_COLOR, 2.0)):
                painter.setPen(QPen(QColor(color), width))
                if kind == "point":
                    painter.drawRect(QRectF(c.x() - s, c.y() - s, 2 * s, 2 * s))
                elif kind == "line":
                    painter.drawPolygon(QPolygonF([
                        QPointF(c.x(), c.y() - s - 1), QPointF(c.x() + s + 1, c.y()),
                        QPointF(c.x(), c.y() + s + 1), QPointF(c.x() - s - 1, c.y())]))
                else:
                    painter.drawLine(QPointF(c.x() - s, c.y()), QPointF(c.x() + s, c.y()))
                    painter.drawLine(QPointF(c.x(), c.y() - s), QPointF(c.x(), c.y() + s))
        painter.restore()


def _points_polygon(xs, ys):
    """A QPolygonF of the points (xs, ys), read in one go from QPolygonF's own
    stream format rather than built one Python call per point (the flow trace's
    way with its streaks): a screenful of grid dots is tens of thousands."""
    from PySide6.QtCore import QByteArray, QDataStream
    rec = np.empty(len(xs), dtype=[("x", ">f8"), ("y", ">f8")])
    rec["x"], rec["y"] = xs, ys
    poly = QPolygonF()
    QDataStream(QByteArray(np.array([len(xs)], ">u4").tobytes() + rec.tobytes())) >> poly
    return poly


class _GridDots(QGraphicsItem):
    """Dots at the snap grid's nodes, drawn UNDER the plot's pixmap so they sit
    behind the section (the preview renders its figure with a transparent
    background for them to show through). Only the exposed part of the plot area is
    drawn, and when the step is under :data:`GRID_DOT_MIN_PX` on screen every 2nd,
    5th, 10th... node is drawn instead, so the dots thin out as the view zooms out
    rather than turning the plot gray."""

    def __init__(self):
        super().__init__()
        self.setZValue(-1)
        # Paint only the exposed part: a small overlay update must not redraw
        # every dot in the view.
        self.setFlag(QGraphicsItem.ItemUsesExtendedStyleOption, True)
        self.affine = _Affine()
        self.step = 1.0
        self.drawn_spacing = None   # the spacing last drawn (for checks)
        self.drawn_count = 0

    def set_affine(self, m):
        self.prepareGeometryChange()
        self.affine.set(m)
        self.update()

    def set_step(self, step):
        self.step = float(step)
        self.update()

    def boundingRect(self):
        return self.affine.rect

    def paint(self, painter, option, widget=None):
        A = self.affine.A
        if A is None or not (self.step > 0):
            return
        world = painter.worldTransform()
        px_per_unit = abs(A[0, 0]) * abs(world.m11())
        if not (px_per_unit > 0):
            return
        spacing = self.step
        for mult in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000):
            spacing = self.step * mult
            if spacing * px_per_unit >= GRID_DOT_MIN_PX:
                break
        else:
            return
        area = option.exposedRect.intersected(self.affine.rect)
        if area.isEmpty():
            return
        b = self.affine.b
        # Scene -> data for the axis-aligned, equal-aspect map: x = (sx - b0) / A00.
        x0 = (area.left() - b[0]) / A[0, 0]
        x1 = (area.right() - b[0]) / A[0, 0]
        y0 = (area.top() - b[1]) / A[1, 1]
        y1 = (area.bottom() - b[1]) / A[1, 1]
        xs = np.arange(math.ceil(min(x0, x1) / spacing),
                       math.floor(max(x0, x1) / spacing) + 1) * spacing
        ys = np.arange(math.ceil(min(y0, y1) / spacing),
                       math.floor(max(y0, y1) / spacing) + 1) * spacing
        self.drawn_spacing = spacing
        self.drawn_count = len(xs) * len(ys)
        if not len(xs) or not len(ys):
            return
        SX, SY = np.meshgrid(A[0, 0] * xs + b[0], A[1, 1] * ys + b[1])
        pen = QPen(QColor(_GRID_COLOR))
        pen.setCosmetic(True)
        pen.setWidthF(2.0)
        pen.setCapStyle(Qt.RoundCap)
        painter.setPen(pen)
        painter.drawPoints(_points_polygon(SX.ravel(), SY.ravel()))


# --------------------------------------------------------------------------- #
# The tool rows above the preview
# --------------------------------------------------------------------------- #
def _tool(text, tip, checkable=False):
    b = QToolButton()
    b.setText(text)
    b.setToolTip(tip)
    b.setCheckable(checkable)
    return b


class VertexEditBar(QWidget):
    """Two rows over the preview: the edit tools (Select / Add point, Delete,
    Undo / Redo, and the pointer's coordinates) and the snaps (Points, Lines, Grid
    and its step). Two rows rather than one, so the tools do not hold the preview
    pane — and with it the dialog — wider than the picture needs."""

    def __init__(self, item_label="item", undo=False, grid_step=1.0, parent=None):
        super().__init__(parent)
        noun = item_label.lower()
        rows = QVBoxLayout(self)
        rows.setContentsMargins(0, 0, 0, 0)
        rows.setSpacing(2)
        top = QHBoxLayout()
        top.setContentsMargins(0, 0, 0, 0)
        self.btn_select = _tool(
            "Select",
            f"Click a {noun} or a vertex to select it. Drag a vertex of the selected "
            f"{noun} to move it, with every vertex of the other {noun}s at the same "
            f"point; Shift-drag moves this {noun}'s alone. Esc during the drag puts "
            f"it back. The arrow keys move the selected vertex one grid step (Shift: "
            f"ten). Drag anywhere else to pan.", checkable=True)
        self.btn_select.setChecked(True)
        self.btn_add = _tool(
            "Add point",
            f"Click near an edge of the selected {noun} to insert a point on it (and "
            f"on the same edge of any other {noun} that shares it), or anywhere else "
            f"to add a point after the selected vertex, so successive clicks trace an "
            f"outline. Enter, Esc, or a double-click returns to Select.",
            checkable=True)
        self.mode_group = QButtonGroup(self)
        self.mode_group.setExclusive(True)
        self.mode_group.addButton(self.btn_select)
        self.mode_group.addButton(self.btn_add)
        self.btn_delete = _tool(
            "Delete",
            f"Delete the selected vertex, from every {noun} that shares it (Delete "
            f"or Backspace with the preview focused). A {noun} left too few points "
            f"keeps its own.")
        top.addWidget(self.btn_select)
        top.addWidget(self.btn_add)
        top.addSpacing(8)
        top.addWidget(self.btn_delete)
        self.btn_undo = self.btn_redo = None
        if undo:
            self.btn_undo = _tool("Undo", "Undo the last change in this dialog "
                                          "(Cmd/Ctrl-Z).")
            self.btn_redo = _tool("Redo", "Redo the change undone (Shift-Cmd/Ctrl-Z).")
            top.addSpacing(8)
            top.addWidget(self.btn_undo)
            top.addWidget(self.btn_redo)
        self.readout = QLabel("")
        self.readout.setStyleSheet("color: gray;")
        self.readout.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        # The readout takes the rest of the row rather than asking for a width of
        # its own: the numbers change length as the pointer moves, and a label sized
        # to its text would shift the row, and would hold the preview pane (and so
        # the dialog) wider than its tools need.
        self.readout.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        top.addWidget(self.readout, 1)
        rows.addLayout(top)

        bottom = QHBoxLayout()
        bottom.setContentsMargins(0, 0, 0, 0)
        bottom.addWidget(QLabel("Snap to:"))
        self.snap_points = QCheckBox("Points")
        self.snap_points.setChecked(True)
        self.snap_points.setToolTip(
            f"A point within {TOL_PX} screen pixels of a vertex of any input takes "
            f"that vertex's exact coordinates (square marker). Hold {_FREE_KEY} to "
            f"place freely.")
        self.snap_lines = QCheckBox("Lines")
        self.snap_lines.setChecked(True)
        self.snap_lines.setToolTip(
            f"A point within {TOL_PX} screen pixels of an input's line lands exactly "
            f"on it, or where two lines cross (diamond marker). Points take "
            f"priority. Hold {_FREE_KEY} to place freely.")
        self.snap_grid = QCheckBox("Grid")
        self.snap_grid.setChecked(False)
        self.snap_grid.setToolTip(
            f"A point goes to the nearest node of a grid at this step (cross "
            f"marker), shown as dots behind the section. Points and lines take "
            f"priority. The arrow keys move a vertex by this step. Hold {_FREE_KEY} "
            f"to place freely.")
        self.grid_step = QComboBox()
        for s in GRID_STEPS:
            self.grid_step.addItem(f"{s:g}", s)
        k = min(range(len(GRID_STEPS)), key=lambda i: abs(GRID_STEPS[i] - grid_step))
        self.grid_step.setCurrentIndex(k)
        self.grid_step.setToolTip("Grid step, in model units.")
        for w in (self.snap_points, self.snap_lines, self.snap_grid, self.grid_step):
            bottom.addWidget(w)
        bottom.addStretch(1)
        rows.addLayout(bottom)

    def step(self):
        return float(self.grid_step.currentData())


def default_grid_step(extent):
    """The offered step nearest a fortieth of the model's extent, so the grid has
    a few dozen cells across the section."""
    if not (extent and extent > 0):
        return 1.0
    want = extent / 40.0
    below = [s for s in GRID_STEPS if s <= want]
    return below[-1] if below else GRID_STEPS[0]


# --------------------------------------------------------------------------- #
# The controller
# --------------------------------------------------------------------------- #
class VertexEditController(QObject):
    """Vertex editing for one host dialog on one preview pane.

    ``host`` provides the pending geometry and the writes:
    ``vertex_edit_items()`` (every edited item's vertex list, live),
    ``vertex_edit_current()`` (the active item, -1 for none),
    ``vertex_edit_selected_row()``, ``vertex_edit_select_row(row)`` and
    ``vertex_edit_apply(ops, select=None, merge=None)``, which applies a list of
    ``("move", item, row, x, y)``, ``("insert", item, at, x, y)`` and
    ``("delete", item, row)`` in order as ONE change of the dialog's history.

    ``closed`` makes the last-to-first edge an edge (polygons). ``order`` is the
    items' ordering rule: None, "ascending" (profile lines) or "monotone"
    (piezometric lines, the non-circular surface) — a moved or inserted point's x
    is held between its neighbors'. ``model`` is ``(points, segments)`` of the
    inputs the dialog does not edit (:func:`model_geometry`), for snapping.
    ``history`` (an :class:`EditHistory`) gets the Undo / Redo buttons."""

    def __init__(self, preview, host, closed=False, order=None, model=((), ()),
                 item_label="item", history=None):
        super().__init__(preview)
        self.preview = preview
        self.canvas = preview.canvas
        self.host = host
        self.closed = bool(closed)
        self.order = order
        self.min_points = 3 if closed else 2
        pts, segs = model
        self.model_points = [p for p in (_finite_xy(*q) for q in pts or ()) if p is not None]
        self.model_segs = np.array([[a[0], a[1], b[0], b[1]] for a, b in segs or ()],
                                   dtype=float).reshape(-1, 4)
        self.history = history
        self.mode = "select"
        self._press = None          # viewport point of a left press the view also got
        self._grab = None           # the vertex being dragged (see _on_press)
        self._hover_vp = None       # last pointer position over the viewport
        self._hover_vertex = False  # pointer is over a grab-able vertex (cursor)
        self._pending_fn = None     # the figure a dropped vertex is waiting to be in

        self.bar = VertexEditBar(item_label, undo=history is not None,
                                 grid_step=default_grid_step(self._extent()))
        preview.add_top_bar(self.bar)
        self.bar.btn_select.clicked.connect(lambda: self.set_mode("select"))
        self.bar.btn_add.clicked.connect(lambda: self.set_mode("add"))
        self.bar.btn_delete.clicked.connect(self.delete_selected)
        for cb in (self.bar.snap_points, self.bar.snap_lines):
            cb.toggled.connect(lambda _on: self._rehover())
        self.bar.snap_grid.toggled.connect(self._on_grid_toggled)
        self.bar.grid_step.currentIndexChanged.connect(self._on_grid_step)
        if history is not None:
            self.bar.btn_undo.clicked.connect(history.undo)
            self.bar.btn_redo.clicked.connect(history.redo)
            history.changed.connect(self._sync_history_buttons)
            self._sync_history_buttons()

        self.overlay = _VertexOverlay()
        self.grid = _GridDots()
        self.grid.set_step(self.bar.step())
        self.grid.setVisible(False)
        self.canvas.scene.addItem(self.overlay)
        self.canvas.scene.addItem(self.grid)
        # The figure's background is left transparent, so the grid dots under the
        # pixmap show through behind the plot; the view's own white is what the
        # transparent background shows anywhere else, so the picture is unchanged.
        self.canvas.set_transparent_background(True)
        self.canvas.rasterized.connect(self._on_rasterized)
        # Held, not looked up per event: at shutdown events still arrive while the
        # view is being torn down, and asking a deleted view for its viewport raises.
        self._view = self.canvas.view
        self._viewport = self.canvas.view.viewport()
        self._viewport.installEventFilter(self)
        self._view.installEventFilter(self)
        self.canvas.set_cursor_hook(self._cursor)

    # --- public -------------------------------------------------------------
    def snap_points(self):
        return self.bar.snap_points.isChecked()

    def snap_lines(self):
        return self.bar.snap_lines.isChecked()

    def snap_grid(self):
        return self.bar.snap_grid.isChecked()

    def grid_step(self):
        return self.bar.step()

    def set_mode(self, mode):
        """Switch between "select" and "add" (Add point)."""
        mode = "add" if mode == "add" else "select"
        if self._grab is not None:
            self.cancel_drag()
        self.mode = mode
        (self.bar.btn_add if mode == "add" else self.bar.btn_select).setChecked(True)
        self._rehover()
        self.canvas.refresh_cursor()

    def item_changed(self):
        """The host selected another item (or none), or its geometry was replaced
        (an undo): drop any drag and hover marks, which belong to what was there."""
        self._grab = None
        self._pending_fn = None
        self._hover_vertex = False
        self.overlay.set_marks()
        self._rehover()

    def delete_selected(self):
        """Remove the selected vertex row, and the same point from every other
        edited item that keeps enough points without it (no-op with none)."""
        if self._grab is not None:
            return
        items, cur = self._items()
        row = self.host.vertex_edit_selected_row()
        if not (0 <= cur < len(items)) or row is None or not (0 <= row < len(items[cur])):
            return
        ops = [("delete", cur, row)]
        for item, rows in self._group(items, items[cur][row], skip_item=cur).items():
            if len(items[item]) - len(rows) < self.min_points:
                continue            # too few points left: that item keeps its own
            ops.extend(("delete", item, r) for r in sorted(rows, reverse=True))
        left = len(items[cur]) - 1
        self.host.vertex_edit_apply(ops, select=max(0, row - 1) if left else None)
        self._rehover()

    def cancel_drag(self):
        """Esc during a drag: the vertex goes back where it was, nothing written."""
        self._grab = None
        self.overlay.set_marks()
        self._rehover()
        self.canvas.refresh_cursor()

    def nudge(self, dx, dy, fast=False):
        """Move the selected vertex (and the vertices at the same point) by
        (dx, dy) grid steps, ten times that with ``fast``. False with nothing to
        move."""
        items, cur = self._items()
        row = self.host.vertex_edit_selected_row()
        if (self._grab is not None or not (0 <= cur < len(items)) or row is None
                or not (0 <= row < len(items[cur]))):
            return False
        step = self.grid_step() * (NUDGE_FAST if fast else 1)
        p = items[cur][row]
        members = self._members(items, cur, row, shared=True)
        lo, hi = self._group_bounds(items, members)
        x = _clamp_x(_clean(p[0] + dx * step), lo, hi) if self.order else _clean(p[0] + dx * step)
        y = _clean(p[1] + dy * step)
        if (x, y) == tuple(p):
            return True
        ops = [("move", i, r, x, y) for i, r in members]
        self.host.vertex_edit_apply(ops, select=row, merge=("nudge", cur, row))
        self._rehover()
        return True

    # --- coordinates --------------------------------------------------------
    def _data(self, vp):
        return self.canvas._viewport_to_data(vp, clip=False)

    def _pixel(self, vp):
        """The data size of one screen pixel at ``vp`` (the axes are equal-aspect,
        so one number serves both directions)."""
        a = self._data(vp)
        b = self._data(vp + QPoint(TOL_PX, 0))
        if a is None or b is None:
            return None
        px = math.hypot(b[0] - a[0], b[1] - a[1]) / TOL_PX
        return px if px > 0 else None

    def _on_axes(self, vp):
        return self.canvas._viewport_to_data(vp) is not None

    def _items(self):
        try:
            items = self.host.vertex_edit_items()
        except Exception:
            return [], -1
        cur = self.host.vertex_edit_current()
        out = []
        for it in items:
            coords = []
            for c in it or []:
                p = _finite_xy(c[0], c[1])
                coords.append(p if p is not None else (float("nan"), float("nan")))
            out.append(coords)
        return out, cur

    def _extent(self):
        """The diagonal of everything the dialog can see: its items and the other
        inputs (the scale the same-point tolerance and the default grid step take
        from)."""
        try:
            items, _cur = self._items()
        except Exception:
            items = []
        pts = [p for it in items for p in it if math.isfinite(p[0])]
        pts += list(self.model_points)
        if len(pts) < 2:
            return 0.0
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        return math.hypot(max(xs) - min(xs), max(ys) - min(ys))

    def _same_tol(self):
        ext = self._extent()
        return SAME_POINT_FRAC * ext if ext > 0 else 1e-12

    def _group(self, items, p, skip_item=None):
        """{item: [rows]} of every vertex of the edited items at point ``p``."""
        tol = self._same_tol()
        out = {}
        for i, coords in enumerate(items):
            if i == skip_item:
                continue
            for r, c in enumerate(coords):
                if math.hypot(c[0] - p[0], c[1] - p[1]) <= tol:
                    out.setdefault(i, []).append(r)
        return out

    def _members(self, items, cur, row, shared=True):
        """The (item, row) vertices that move with row ``row`` of item ``cur``:
        itself, and with ``shared`` every vertex of another item at its point."""
        members = [(cur, row)]
        if shared:
            for i, rows in self._group(items, items[cur][row], skip_item=cur).items():
                members.extend((i, r) for r in rows)
        return members

    def _group_bounds(self, items, members):
        """The x range every moving vertex's own line allows (the intersection)."""
        if not self.order:
            return (None, None)
        return _merge_bounds(
            _x_bounds(items[i], r - 1, r + 1, _direction(items[i], self.order))
            for i, r in members)

    # --- snapping -------------------------------------------------------------
    def _snap_point_targets(self, items, moving):
        pts = [c for i, coords in enumerate(items) for r, c in enumerate(coords)
               if (i, r) not in moving]
        pts.extend(self.model_points)
        return pts

    def _segment_array(self, items, moving):
        """Every segment a point may snap onto: each edited item's (those meeting a
        moving vertex left out, since they move with it) and the other inputs'."""
        rows = []
        for i, coords in enumerate(items):
            for k, a, b in _segments(coords, self.closed):
                n = len(coords)
                if (i, k) in moving or (i, (k + 1) % n) in moving:
                    continue
                rows.append((a[0], a[1], b[0], b[1]))
        arr = np.array(rows, dtype=float).reshape(-1, 4)
        if len(self.model_segs):
            arr = np.vstack([arr, self.model_segs])
        return arr[np.all(np.isfinite(arr), axis=1)]

    @staticmethod
    def _near_segments(segs, x, y, tol):
        """The segments of ``segs`` within ``tol`` of (x, y), nearest first, each
        with the foot of the perpendicular: [(distance, foot, row)]."""
        if not len(segs):
            return []
        ax, ay, bx, by = segs[:, 0], segs[:, 1], segs[:, 2], segs[:, 3]
        dx, dy = bx - ax, by - ay
        L2 = dx * dx + dy * dy
        with np.errstate(invalid="ignore", divide="ignore"):
            t = np.where(L2 > 0, ((x - ax) * dx + (y - ay) * dy) / L2, 0.0)
        t = np.clip(t, 0.0, 1.0)
        fx, fy = ax + t * dx, ay + t * dy
        d = np.hypot(x - fx, y - fy)
        idx = np.nonzero(d <= tol)[0]
        idx = idx[np.argsort(d[idx])]
        return [(float(d[k]), (float(fx[k]), float(fy[k])), segs[k]) for k in idx]

    def _line_snap(self, segs, x, y, tol, step=None):
        """The line snap for pointer (x, y): where two nearby segments cross, if
        that is within reach, else the nearest point on the nearest segment (its
        position along the segment tidied to ``step``, :func:`_on_segment`)."""
        near = self._near_segments(segs, x, y, tol)
        if not near:
            return None
        best, best_d = None, tol
        for i in range(len(near)):
            for j in range(i + 1, len(near)):
                a, b = near[i][2], near[j][2]
                c = _crossing((a[0], a[1]), (a[2], a[3]), (b[0], b[1]), (b[2], b[3]))
                if c is not None:
                    d = math.hypot(c[0] - x, c[1] - y)
                    if d <= best_d:
                        best, best_d = c, d
        if best is not None:
            return best
        s = near[0][2]
        return _on_segment(near[0][1], (s[0], s[1]), (s[2], s[3]), step)

    def _place(self, raw, mods, px, items, moving=(), bounds=(None, None), edge=None):
        """Where a point placed at pointer position ``raw`` lands, and the snap that
        put it there: ("point" | "line" | "grid" | None). Snaps are tried in
        priority order — a vertex, then a line (``edge``, when inserting on one of
        the item's own edges, stands in for the lines: the point goes on it, at a
        crossing with another input's line if one is in reach), then the grid — and
        one that would put the point outside the line's x range is passed over.
        Option/Alt, or no snap, places the pointer itself rounded to the pixel."""
        tol = TOL_PX * px
        lo, hi = bounds
        moving = set(moving)

        def ok(p):
            return not self.order or _in_range(p[0], lo, hi)

        if not (mods & Qt.AltModifier):
            if self.snap_points():
                pts = self._snap_point_targets(items, moving)
                k = _nearest(pts, raw[0], raw[1], tol)
                if k is not None and ok(pts[k]):
                    return pts[k], "point"
            if edge is not None:
                a, b = edge
                foot, _d = _project(raw[0], raw[1], a, b)
                if self.snap_lines():
                    segs = self._segment_array(items, moving)
                    for _d2, _f, s in self._near_segments(segs, raw[0], raw[1], tol):
                        c = _crossing(a, b, (s[0], s[1]), (s[2], s[3]))
                        if c is not None and math.hypot(c[0] - raw[0], c[1] - raw[1]) <= tol \
                                and math.hypot(c[0] - a[0], c[1] - a[1]) > 0 \
                                and math.hypot(c[0] - b[0], c[1] - b[1]) > 0:
                            return c, "line"
                return _on_segment(foot, a, b, round_step(px)), "line"
            if self.snap_lines():
                p = self._line_snap(self._segment_array(items, moving), raw[0], raw[1],
                                    tol, round_step(px))
                if p is not None and ok(p):
                    return p, "line"
            if self.snap_grid():
                g = self.grid_step()
                p = (round_to(raw[0], g), round_to(raw[1], g))
                if ok(p):
                    return p, "grid"
        step = round_step(px)
        x, y = round_to(raw[0], step), round_to(raw[1], step)
        if self.order:
            x = _clamp_x(x, lo, hi)
        return (x, y), None

    # --- plans ------------------------------------------------------------------
    def _own_vertex(self, vp):
        """The row of the selected item's vertex under ``vp`` (within the pick
        radius), or None. The selected item wins over a coincident vertex of
        another item, so a corner two zones share is grabbed through whichever of
        them is selected."""
        items, cur = self._items()
        if not (0 <= cur < len(items)):
            return None
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None
        return _nearest(items[cur], raw[0], raw[1], TOL_PX * px)

    def _add_plan(self, vp, mods):
        """What an Add point click at ``vp`` would do: ("select", row, (x, y)) on a
        vertex of the selected item; ("insert", ops, at, (x, y), snap) otherwise; or
        None when there is no selected item or no plot."""
        items, cur = self._items()
        if not (0 <= cur < len(items)):
            return None
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None
        tol = TOL_PX * px
        coords = items[cur]
        k = _nearest(coords, raw[0], raw[1], tol)
        if k is not None:
            return ("select", k, coords[k])
        seg, seg_d = None, tol
        for s, a, b in _segments(coords, self.closed):
            _foot, d = _project(raw[0], raw[1], a, b)
            if d <= seg_d:
                seg, seg_d = (s, a, b), d
        n = len(coords)
        sign = _direction(coords, self.order)
        if seg is not None:
            s, a, b = seg
            at = s + 1
            where, snap = self._place(raw, mods, px, items, edge=(a, b),
                                      bounds=_x_bounds(coords, s, (s + 1) % n, sign))
            ops = [("insert", cur, at, where[0], where[1])]
            # The same edge of every other edited item that shares it gets the
            # same point, so a boundary two zones share stays shared.
            ops += self._shared_edge_inserts(items, cur, a, b, where)
        else:
            r = self.host.vertex_edit_selected_row()
            at = r + 1 if r is not None and 0 <= r < n else n
            # Past the last point the bounds are one-sided: a line with an ordering
            # rule keeps its direction, so a new end is held beyond the old one.
            bounds = _x_bounds(coords, at - 1, at, sign)
            where, snap = self._place(raw, mods, px, items, bounds=bounds)
            ops = [("insert", cur, at, where[0], where[1])]
        return ("insert", ops, at, where, snap)

    def _shared_edge_inserts(self, items, cur, a, b, where):
        tol = self._same_tol()

        def same(p, q):
            return math.hypot(p[0] - q[0], p[1] - q[1]) <= tol

        ops = []
        for j, coords in enumerate(items):
            if j == cur:
                continue
            for k, a2, b2 in _segments(coords, self.closed):
                if (same(a, a2) and same(b, b2)) or (same(a, b2) and same(b, a2)):
                    ops.append(("insert", j, k + 1, where[0], where[1]))
                    break
        return ops

    # --- readout -------------------------------------------------------------
    def _show(self, xy, step=None, exact=False):
        if xy is None:
            self.bar.readout.setText("")
            return
        from .editors import _display_number
        if exact or not step:
            fx, fy = _display_number(float(xy[0])), _display_number(float(xy[1]))
        else:
            places = max(0, -int(math.floor(math.log10(step) + 1e-9)))
            fx, fy = f"{xy[0]:.{places}f}", f"{xy[1]:.{places}f}"
        self.bar.readout.setText(f"x {fx}   y {fy}")

    # --- hover ---------------------------------------------------------------
    def _kept(self):
        """A dropped vertex's marks, kept over the old picture until the preview
        has been redrawn with the edit in it."""
        if self._pending_fn is None:
            return {}
        return self.overlay.drag_marks()

    def _rehover(self):
        """Redraw the hover marks for where the pointer last was (after a mode,
        snap or Option change, which the pointer has not moved to report)."""
        if self._grab is not None:
            return
        if self._hover_vp is None:
            self.overlay.set_marks(**self._kept())
            self._show(None)
            return
        from PySide6.QtGui import QGuiApplication
        self._hover(self._hover_vp, QGuiApplication.keyboardModifiers())

    def _hover(self, vp, mods):
        self._hover_vp = vp
        keep = self._kept()
        was = self._hover_vertex
        self._hover_vertex = False
        if self.canvas.zoom_box_active() or not self._on_axes(vp):
            self.overlay.set_marks(**keep)
            self._show(None)
        elif self.mode == "add":
            plan = self._add_plan(vp, mods)
            px = self._pixel(vp)
            if plan is None:
                self.overlay.set_marks(**keep)
                raw = self._data(vp)
                step = round_step(px)
                self._show(None if raw is None else
                           (round_to(raw[0], step), round_to(raw[1], step)), step)
            elif plan[0] == "select":
                self.overlay.set_marks(ring=plan[2], **keep)
                self._show(plan[2], exact=True)
            else:
                _kind, _ops, _at, where, snap = plan
                self.overlay.set_marks(snap=(snap, where) if snap else None, **keep)
                self._show(where, round_step(px), exact=snap is not None)
        else:
            row = self._own_vertex(vp)
            if row is not None:
                items, cur = self._items()
                xy = items[cur][row]
                self.overlay.set_marks(ring=xy, **keep)
                self._show(xy, exact=True)
                self._hover_vertex = True
            else:
                self.overlay.set_marks(**keep)
                raw, px = self._data(vp), self._pixel(vp)
                step = round_step(px)
                self._show(None if raw is None else
                           (round_to(raw[0], step), round_to(raw[1], step)), step)
        if was != self._hover_vertex:
            self.canvas.refresh_cursor()

    def _leave(self):
        self._hover_vp = None
        if self._grab is None:
            self.overlay.set_marks(**self._kept())
            self._show(None)
        if self._hover_vertex:
            self._hover_vertex = False
            self.canvas.refresh_cursor()

    def _cursor(self):
        if self._grab is not None and self._grab["dragging"]:
            return Qt.SizeAllCursor
        if self.mode == "add":
            return Qt.CrossCursor
        if self._hover_vertex:
            return Qt.SizeAllCursor
        return None

    # --- drag ----------------------------------------------------------------
    def _drag_place(self, vp, mods):
        """Where the grabbed vertex goes for pointer ``vp``: (point, snap, the
        vertices moving with it, items)."""
        items, cur = self._items()
        row = self._grab["row"]
        if not (0 <= cur < len(items)) or not (0 <= row < len(items[cur])):
            return None, None, [], items
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None, None, [], items
        members = self._members(items, cur, row, shared=not (mods & Qt.ShiftModifier))
        where, snap = self._place(raw, mods, px, items, moving=members,
                                  bounds=self._group_bounds(items, members))
        self._grab["step"] = round_step(px)
        return where, snap, members, items

    def _drag_lines(self, items, members, where):
        """The segments meeting at the moving vertices, with them at ``where``."""
        out = []
        for i, r in members:
            coords = items[i]
            n = len(coords)
            nbrs = []
            if r > 0:
                nbrs.append(coords[r - 1])
            elif self.closed and n >= 3:
                nbrs.append(coords[n - 1])
            if r < n - 1:
                nbrs.append(coords[r + 1])
            elif self.closed and n >= 3:
                nbrs.append(coords[0])
            if len(nbrs) == 1:
                out.append([nbrs[0], where])
            elif len(nbrs) == 2:
                out.append([nbrs[0], where, nbrs[1]])
        return out

    def _would_cross(self, items, members, where):
        """True when a ring a moving vertex belongs to would cross itself."""
        if not self.closed:
            return False
        for i in {i for i, _r in members}:
            coords = list(items[i])
            for j, r in members:
                if j == i:
                    coords[r] = where
            if ring_crossing(coords) is not None:
                return True
        return False

    def _update_drag(self, vp, mods):
        where, snap, members, items = self._drag_place(vp, mods)
        if where is None:
            return
        self._grab["place"] = where
        self._grab["members"] = members
        self.overlay.set_marks(snap=(snap, where) if snap else None, dot=where,
                               lines=self._drag_lines(items, members, where),
                               bad=self._would_cross(items, members, where))
        self._show(where, self._grab.get("step"), exact=snap is not None)

    def _commit_drag(self):
        grab, self._grab = self._grab, None
        where = grab.get("place")
        if where is None or tuple(where) == tuple(grab["origin"]):
            self.overlay.set_marks()
            return
        # The moved geometry stays drawn over the old picture until the preview has
        # been redrawn from the table, so the vertex does not jump back for the
        # debounce and the render.
        self._pending_fn = self.canvas._draw_fn
        ops = [("move", i, r, float(where[0]), float(where[1]))
               for i, r in grab["members"]]
        self.host.vertex_edit_apply(ops, select=grab["row"])
        self.overlay.set_marks(**self.overlay.drag_marks())

    # --- add -----------------------------------------------------------------
    def _add_click(self, vp, mods):
        plan = self._add_plan(vp, mods)
        if plan is None:
            return
        if plan[0] == "select":
            self.host.vertex_edit_select_row(plan[1])
        else:
            _kind, ops, at, _where, _snap = plan
            self.host.vertex_edit_apply(ops, select=at)
        self._hover(vp, mods)

    # --- grid ----------------------------------------------------------------
    def _on_grid_toggled(self, on):
        self.grid.setVisible(bool(on))
        self._rehover()

    def _on_grid_step(self, _i):
        self.grid.set_step(self.grid_step())
        self._rehover()

    # --- history -------------------------------------------------------------
    def _sync_history_buttons(self):
        if self.history is None:
            return
        self.bar.btn_undo.setEnabled(self.history.can_undo())
        self.bar.btn_redo.setEnabled(self.history.can_redo())

    # --- events --------------------------------------------------------------
    def _on_rasterized(self):
        m = self.canvas.scene_transform()
        self.overlay.set_affine(m)
        self.grid.set_affine(m)
        if self._pending_fn is not None and self.canvas._draw_fn is not self._pending_fn:
            # The figure now carries the edit: the overlay's copy of it can go.
            self._pending_fn = None
            if self._grab is None:
                marks = self.overlay.marks()
                self.overlay.set_marks(ring=marks["ring"], snap=marks["snap"])

    def eventFilter(self, obj, event):
        try:
            return self._filter(obj, event)
        except RuntimeError:
            return False            # the view is being deleted (application exit)

    def _filter(self, obj, event):
        view, vp_widget = self._view, self._viewport
        t = event.type()
        if obj is vp_widget:
            if t == QEvent.MouseButtonPress and event.button() == Qt.LeftButton:
                return self._on_press(event)
            if t == QEvent.MouseMove:
                return self._on_move(event)
            if t == QEvent.MouseButtonRelease and event.button() == Qt.LeftButton:
                return self._on_release(event)
            if t == QEvent.MouseButtonDblClick and event.button() == Qt.LeftButton:
                if self.mode == "add" and not self.canvas.zoom_box_active():
                    self.set_mode("select")
                    return True
                return False
            if t == QEvent.Leave:
                self._leave()
                return False
        if obj is view or obj is vp_widget:
            if t == QEvent.KeyPress:
                return self._on_key(event)
            if t == QEvent.KeyRelease and event.key() in (Qt.Key_Alt, Qt.Key_Shift):
                self._rehover()
        return False

    def _on_press(self, event):
        if self.canvas.zoom_box_active():
            return False
        vp = event.position().toPoint()
        self.canvas.view.setFocus(Qt.MouseFocusReason)
        if self.mode == "select":
            row = self._own_vertex(vp)
            if row is not None:
                items, cur = self._items()
                # Selecting the row at once is the click's existing meaning, and it
                # names the vertex the drag is moving.
                self.host.vertex_edit_select_row(row)
                self._grab = {"row": row, "press": vp, "origin": items[cur][row],
                              "dragging": False, "place": None, "members": []}
                # Kept from the view: a press it saw would start a pan.
                return True
        self._press = vp
        return False

    def _on_move(self, event):
        vp = event.position().toPoint()
        mods = event.modifiers()
        if self._grab is not None:
            if not self._grab["dragging"]:
                if (vp - self._grab["press"]).manhattanLength() <= DRAG_PX:
                    return True
                self._grab["dragging"] = True
                self.canvas.refresh_cursor()
            self._update_drag(vp, mods)
            return True
        if event.buttons() == Qt.NoButton:
            self._hover(vp, mods)
        return False

    def _on_release(self, event):
        vp = event.position().toPoint()
        mods = event.modifiers()
        if self._grab is not None:
            if self._grab["dragging"]:
                self._update_drag(vp, mods)
                self._commit_drag()
            else:
                self._grab = None
            self.canvas.refresh_cursor()
            self._hover(vp, mods)
            return True
        press, self._press = self._press, None
        if (self.mode == "add" and press is not None
                and not self.canvas.zoom_box_active()
                and (vp - press).manhattanLength() <= DRAG_PX):
            self._add_click(vp, mods)
        # The view's pan puts its open hand back on release; this tool's cursor is
        # re-asserted after it.
        QTimer.singleShot(0, self.canvas.refresh_cursor)
        return False

    _ARROWS = {Qt.Key_Left: (-1, 0), Qt.Key_Right: (1, 0),
               Qt.Key_Up: (0, 1), Qt.Key_Down: (0, -1)}

    def _on_key(self, event):
        key = event.key()
        mods = event.modifiers()
        if self._grab is not None and key == Qt.Key_Escape:
            # Kept from the dialog too, which would take Esc as Cancel with the
            # mouse button still down on the vertex.
            self.cancel_drag()
            return True
        if (key in (Qt.Key_Delete, Qt.Key_Backspace)
                and mods in (Qt.NoModifier, Qt.KeypadModifier)):
            self.delete_selected()
            return True
        if key in self._ARROWS and not (mods & ~(Qt.ShiftModifier | Qt.KeypadModifier)):
            dx, dy = self._ARROWS[key]
            # Consumed only when there is a vertex to move: otherwise the arrows
            # scroll the view, as they always have.
            return self.nudge(dx, dy, fast=bool(mods & Qt.ShiftModifier))
        if self.mode == "add" and key in (Qt.Key_Return, Qt.Key_Enter, Qt.Key_Escape):
            # Kept from the dialog, which would take Enter as OK and Esc as Cancel
            # and close with the outline half traced.
            self.set_mode("select")
            return True
        if key in (Qt.Key_Alt, Qt.Key_Shift):
            from PySide6.QtGui import QGuiApplication
            if self._hover_vp is not None and self._grab is None:
                self._hover(self._hover_vp, QGuiApplication.keyboardModifiers() | mods)
        return False
