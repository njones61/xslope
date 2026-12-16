"""Interactive vertex editing on a geometry editor's preview: select, drag, insert,
nudge and delete the vertices of the item an editor has selected, with snapping to
what its preview shows, and an undo history for everything the dialog edits.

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

One tool, no modes:

* Hovering a vertex of the selected item rings it; pressing on one selects its row,
  and dragging moves it, together with every vertex of the other items this dialog
  edits that sits at the same point (Shift-drag: the selected item's alone). The
  press is kept from the view, so the drag does not pan. Esc during a drag puts the
  vertex back.
* Hovering an edge of the selected item lights it and shows a "+" where a point
  would go (after snapping). A click inserts the point there; press-and-drag
  inserts it and moves it with the pointer. A shared edge gets the point in every
  item sharing it, and the new vertex is selected.
* Cmd-click (Ctrl-click elsewhere) away from the item adds a point after the
  selected vertex: how a line is extended past its end or an outline continued.
* Any other click selects the item under it; a drag on empty space does nothing.
  Panning is the hand's (the toolbar button, until it is clicked again or Esc),
  Space's (while held, mid-drawing included) or a middle-button drag's (the
  canvas's own, as on every cross-section view); while any of them pans, these
  gestures rest. The wheel always zooms. A click is a press that moves less than the platform's drag distance.
* A new item (the dialog's Add button), or a piezometric line or non-circular
  surface with no points, is drawn: each click places a point at the end, with a
  rubber band from the last one (and a dashed closing line for a polygon); Enter, a
  double-click or a click on a polygon's first point finishes; Esc cancels and
  takes the new item (or the points placed) away again.
* While drawing or Cmd-click extending, Shift locks the direction from the last
  point to the nearest 15 degrees (and the point to where that direction crosses
  another input's line, when it does near the pointer). On an existing vertex,
  Shift keeps its other meaning: drag this item's copy alone.
* The selected vertex keeps a filled marker of its own through hover, pans, zooms
  and redraws, until another is selected.
* Delete or Backspace on the preview removes the selected vertex from the selected
  item only: another item with a vertex at the same point keeps it. With the item
  selected and no point of it, they remove the whole item (Norm 1027a). The arrow
  keys move the selected vertex by the grid step (Shift: ten).

Snapping, in priority order: **Points** (a vertex within :data:`TOL_PX` screen
pixels: a square marks it), **Lines** (the nearest point on a line, or where two
lines cross: a diamond) and **Grid** (the nearest node of the chosen step: a
cross). Only what the preview draws is snapped to — the dialog's own items, the
host's extra lines (:meth:`VertexEditController._host_snap_lines`) and the
``model`` it is given — never an input the picture leaves out. Points also lines a point up with a
vertex on screen: when the pointer's x is within :data:`TOL_PX` of a vertex's x,
the point takes that x exactly and keeps the pointer's y (the same for y), with a
dashed green guide from the vertex to the point (a vertex scrolled out of view is
not lined up with). Lined up both ways, the point is where the two
guides cross; near a line, where the guide crosses it (a diamond); on an edge of the
selected item, where the guide crosses the edge; with Shift's lock, where the locked
direction crosses the guide; with Grid on, the coordinate left free is on the grid.
With Grid on, a point snapped onto a line (or an edge it is inserted on) also has
its coordinate along the line on the grid, the other following the line, so a
click near a grid node that a line passes through lands on that node.
A crossing of two lines comes before a guide. Holding Option (Alt) places the point
freely. A point that does not snap is rounded to the power of ten at or just under
one screen pixel (:func:`round_step`), so the digits written are the digits the
pointer could actually place.
"""

from __future__ import annotations

import math
import sys
from contextlib import contextmanager

import numpy as np
from PySide6.QtCore import (QEvent, QObject, QPoint, QPointF, QRectF, QSize, Qt, QTimer,
                            Signal)
from PySide6.QtGui import (QAction, QActionGroup, QBrush, QColor, QFont, QFontMetrics,
                           QPainter, QPen, QPolygonF)
from PySide6.QtWidgets import (
    QButtonGroup, QCheckBox, QDialog, QDialogButtonBox, QFormLayout, QGraphicsItem,
    QHBoxLayout, QLabel, QLineEdit, QMenu, QToolButton, QWidget,
)

from .canvas import is_click

#: The drawing's step tip, a tag at the top left of the preview (Norm 1047a,
#: 1049a): the drag color's border, dark text on a near-opaque ground so it reads
#: over any fill, only as wide as its words.
TIP_CSS = ("QLabel#drawing_tip { background: rgba(255, 255, 255, 235); color: #6b2e00; "
           "border: 1.5px solid #ff6d00; border-radius: 5px; padding: 5px 10px; "
           "font-weight: 600; font-size: 12px; }")
#: The tip's gap from the preview's edges, in pixels.
TIP_MARGIN_PX = 8
#: How many points an item of each kind has; a line has as many as are placed.
MAX_POINTS = {"segment": 2, "point": 1, "circle": 2}
#: Pick and snap radius, in screen pixels: the preview's own click-pick radius, so
#: a vertex that rings under the pointer is the vertex a click would pick.
TOL_PX = 8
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
#: While drawing (or extending with Cmd-click), Shift holds the direction from the
#: previous point to a multiple of this many degrees.
ANGLE_LOCK_DEG = 15

#: The moving vertex and its segments: the preview's emphasis color, the color the
#: selected item is drawn in, so the drag reads as the selected item moving.
_DRAG_COLOR = "#ff6d00"
#: A ring that would cross itself where the vertex is being dropped.
_BAD_COLOR = "#d50000"
#: A circle being drawn or dragged that cannot be placed (no slip surface): the
#: gray dots a circle with no slip surface has in the table (Norm 1052a), one look
#: for "no slip surface" wherever it is.
_CIRCLE_BAD_COLOR = "#616161"
#: The ring on the vertex under the pointer: a dark blue, which stands apart from
#: the orange the selected item is drawn in.
_HOVER_COLOR = "#0d47a1"
#: Snap markers: the green CAD programs use for an object snap.
_SNAP_COLOR = "#2e7d32"
#: Grid dots: light enough to sit behind the section without competing with it.
_GRID_COLOR = "#b4b4b4"
#: The selected vertex: the selection color of a standard blue, filled.
_SEL_COLOR = "#1e63d6"
#: The edge of the selected item under the pointer, where a click would insert a
#: point: a wide amber stroke over the item's own orange, so the edge reads as lit.
_EDGE_COLOR = "#ffc61a"
#: Marker sizes, in screen pixels (they keep their size at any zoom). The hover
#: ring is drawn wider than the selection marker, so a hovered selected vertex
#: shows both.
_RING_PX = 10
_SNAP_PX = 6
#: Half-size of the small x on the vertex an alignment guide starts from.
_GUIDE_X_PX = 3.5
_PLUS_PX = 7.5
_DOT_PX = 4.5
_SEL_PX = 6.0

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


def section_geometry(slope_data):
    """The cross-section as :func:`xslope.plot.plot_base_geometry` draws it under an
    editor's own items, as ``(coords, closed)`` polylines: the profile lines and the
    max-depth line across their x range, or, for a polygon model, the material
    zones. An editor snaps only to what its preview shows, so this — not every
    input in the model (:func:`model_geometry`) — is what the non-circular surface
    and piezometric-line editors snap to besides their own lines."""
    sd = slope_data or {}
    out = []
    lines = sd.get("profile_lines") or []
    if lines:
        xs = []
        for ln in lines:
            c = _coords(ln.get("coords")) if isinstance(ln, dict) else []
            if c:
                out.append((c, False))
                xs.extend(p[0] for p in c)
        md = _finite_xy(0.0, sd.get("max_depth"))
        if md is not None and xs:
            out.append(([(min(xs), md[1]), (max(xs), md[1])], False))
    else:
        for p in sd.get("polygons") or []:
            poly = p.get("polygon") if isinstance(p, dict) else p
            if poly is not None and hasattr(poly, "exterior"):
                c = _coords(list(poly.exterior.coords)[:-1])
            elif isinstance(p, dict):
                c = _coords(p.get("coords"))
            else:
                c = []
            if len(c) >= 2:
                out.append((c, len(c) >= 3))
    return out


def snap_model(polylines):
    """``(points, segments)`` of ``(coords, closed)`` polylines: what a vertex
    editor's ``model`` takes."""
    return ([p for coords, _closed in polylines for p in coords],
            [(a, b) for coords, closed in polylines
             for _k, a, b in _segments(coords, closed)])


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


def _aligned(points, x, y, tol):
    """The vertices of ``points`` that (x, y) lines up with, as (in x, in y): the
    point whose x is nearest the pointer's x within ``tol`` (of several sharing it,
    the nearest in y, so the guide is the shortest), and the same for y; None for
    either when nothing is in reach."""
    bx = by = kx = ky = None
    for p in points:
        if p is None:
            continue
        dx, dy = abs(p[0] - x), abs(p[1] - y)
        if dx <= tol and (kx is None or (dx, dy) < kx):
            bx, kx = p, (dx, dy)
        if dy <= tol and (ky is None or (dy, dx) < ky):
            by, ky = p, (dy, dx)
    return bx, by


def _guide_crossing(seg, ax, ay):
    """Where segment ``seg`` crosses the vertical guide through vertex ``ax`` or
    the horizontal one through ``ay``: [(point, vertex)]. The guide's coordinate is
    kept exactly; a segment lying along a guide gives nothing (the line snap has
    it)."""
    (x1, y1), (x2, y2) = seg
    out = []
    if ax is not None and x1 != x2 and min(x1, x2) <= ax[0] <= max(x1, x2):
        X = ax[0]
        Y = y1 if y1 == y2 else y1 + (X - x1) * (y2 - y1) / (x2 - x1)
        out.append(((X, Y), ax))
    if ay is not None and y1 != y2 and min(y1, y2) <= ay[1] <= max(y1, y2):
        Y = ay[1]
        X = x1 if x1 == x2 else x1 + (Y - y1) * (x2 - x1) / (y2 - y1)
        out.append(((X, Y), ay))
    return out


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


def locked_direction(dx, dy, step_deg=ANGLE_LOCK_DEG):
    """The unit vector of (dx, dy) turned to the nearest multiple of ``step_deg``
    degrees from horizontal (model units). Exact at the multiples of 45 degrees, so
    a locked horizontal, vertical or diagonal step is exactly one: (1, 0), not
    (1, 6e-17), and the two components of a diagonal equal."""
    k = int(round(math.degrees(math.atan2(dy, dx)) / step_deg))
    deg = (k * step_deg) % 360
    if deg % 90 == 0:
        return {0: (1.0, 0.0), 90: (0.0, 1.0), 180: (-1.0, 0.0), 270: (0.0, -1.0)}[deg]
    if deg % 45 == 0:
        h = math.sqrt(0.5)
        return {45: (h, h), 135: (-h, h), 225: (-h, -h), 315: (h, -h)}[deg]
    a = math.radians(deg)
    return (math.cos(a), math.sin(a))


def _line_crossing(p, u, a, b):
    """Where the line through ``p`` in direction ``u`` crosses segment a-b, as
    (point, s) with s the distance along u, or None."""
    ex, ey = b[0] - a[0], b[1] - a[1]
    den = u[0] * ey - u[1] * ex
    if abs(den) <= 1e-15 * (abs(ex) + abs(ey)):
        return None
    wx, wy = a[0] - p[0], a[1] - p[1]
    s_ = (wx * ey - wy * ex) / den
    t = (wx * u[1] - wy * u[0]) / den
    if -1e-9 <= t <= 1 + 1e-9:
        if u[0] == 0.0:                  # a locked vertical keeps its x exactly
            return (p[0], p[1] + s_ * u[1]), s_
        if u[1] == 0.0:                  # and a locked horizontal its y
            return (p[0] + s_ * u[0], p[1]), s_
        return (p[0] + s_ * u[0], p[1] + s_ * u[1]), s_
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


def _y_on_line(line, x):
    """The highest y of polyline ``line`` at ``x`` (the ground surface's, where a
    vertical face makes two), or None where the line does not reach ``x``."""
    best = None
    for a, b in zip(line, line[1:]):
        lo, hi = sorted((a[0], b[0]))
        if not (lo <= x <= hi):
            continue
        if b[0] == a[0]:
            y = max(a[1], b[1])
        else:
            y = a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0])
        best = y if best is None else max(best, y)
    return best


def _arc_position(line, closed, p):
    """Where point ``p`` lies along polyline ``line`` (a ring when ``closed``): its
    distance from the first vertex measured along the line, of the nearest point of
    the line to ``p``."""
    best, s0 = None, 0.0
    for a, b in zip(line, line[1:] + (line[:1] if closed else [])):
        foot, d = _project(p[0], p[1], a, b)
        along = s0 + math.hypot(foot[0] - a[0], foot[1] - a[1])
        if best is None or d < best[0]:
            best = (d, along)
        s0 += math.hypot(b[0] - a[0], b[1] - a[1])
    return best[1] if best is not None else 0.0


def path_corners(line, closed, a, b, way="short", tol=1e-9):
    """The vertices of polyline ``line`` (a ring when ``closed``) passed going along
    it from point ``a`` to point ``b``, both on it, in the order passed: what a
    boundary drawn from ``a`` to ``b`` along the model's outline takes in between.
    A vertex within ``tol`` (along the line) of ``a`` or ``b`` is that end, not
    passed. On an open line there is one way; on a ring, ``way`` "short" goes the
    shorter way round, "forward" in the ring's own order and "back" against it."""
    pts = list(line)
    if len(pts) < 2:
        return []
    seg = [math.hypot(q[0] - p[0], q[1] - p[1])
           for p, q in zip(pts, pts[1:] + (pts[:1] if closed else []))]
    at = [0.0]
    for d in seg[:-1] if closed else seg:
        at.append(at[-1] + d)
    at = at[:len(pts)]
    total = sum(seg)
    sa, sb = _arc_position(pts, closed, a), _arc_position(pts, closed, b)
    if not closed:
        lo, hi = sorted((sa, sb))
        inner = [k for k in range(len(pts)) if lo + tol < at[k] < hi - tol]
        inner.sort(key=lambda k: at[k], reverse=sb < sa)
        return [pts[k] for k in inner]
    fwd = (sb - sa) % total if total > 0 else 0.0
    if way == "forward":
        forward = True
    elif way == "back":
        forward = False
    else:
        forward = fwd <= total - fwd
    out = []
    for k in range(len(pts)):
        d = (at[k] - sa) % total if forward else (sa - at[k]) % total
        span = fwd if forward else total - fwd
        if tol < d < span - tol:
            out.append((d, pts[k]))
    out.sort(key=lambda e: e[0])
    return [q for _d, q in out]


def _line_length(line, closed):
    """The length of polyline ``line`` measured along it (round a ring when
    ``closed``)."""
    pts = list(line)
    return sum(math.hypot(q[0] - p[0], q[1] - p[1])
               for p, q in zip(pts, pts[1:] + (pts[:1] if closed else [])))


def path_drag_rows(coords, row, line, closed, tol=1e-9):
    """How an end of a boundary drawn along ``line`` (a ring when ``closed``)
    slides: its anchor, the nearest point inward from the end that is not one of
    the line's own vertices (the far end when every point between is one), and
    which way the boundary runs from the anchor to the end. The points between the
    end and its anchor are the corners the slide recomputes; every other point
    stays. Returns {"anchor", "forward"} (forward: the ring's own order; on an open
    line, the line's), or {"anchor": None} for a boundary one point long, and None
    when ``row`` is not an end."""
    real = [k for k, c in enumerate(coords)
            if math.isfinite(c[0]) and math.isfinite(c[1])]
    if not real or row not in (real[0], real[-1]):
        return None
    if len(real) == 1:
        return {"anchor": None, "forward": True}
    first = row == real[0]
    inward = real[1:] if first else real[-2::-1]

    def corner(p):
        return any(math.hypot(p[0] - v[0], p[1] - v[1]) <= tol for v in line)

    anchor = next((k for k in inward if not corner(coords[k])), inward[-1])
    between = [k for k in inward if (k < anchor if first else k > anchor)]
    s_a = _arc_position(line, closed, coords[anchor])
    s_e = _arc_position(line, closed, coords[row])
    if not closed:
        return {"anchor": anchor, "forward": s_e > s_a}
    total = _line_length(line, closed)
    fwd = (s_e - s_a) % total if total > 0 else 0.0
    if between:
        mid = coords[between[len(between) // 2]]
        forward = (_arc_position(line, closed, mid) - s_a) % total < fwd
    else:
        forward = fwd <= total - fwd
    return {"anchor": anchor, "forward": forward}


def segment_readout(a, b, step=None):
    """The length and angle of the segment from ``a`` to ``b``, as the coordinate
    box shows them: "L 8.00   ∠ −15.0°". The angle is from horizontal, positive
    up and negative down, whichever way the segment runs (−90° is straight down,
    as a line load's angle). The length takes ``step``'s decimal places."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    length = math.hypot(dx, dy)
    ang = math.degrees(math.atan2(dy, abs(dx))) if length > 0 else 0.0
    places = (max(0, -int(math.floor(math.log10(step) + 1e-9))) if step else 2)
    text = f"L {length:.{places}f}   \u2220 {ang:.1f}\u00b0"
    return text.replace("-", "\u2212")


def circle_readout(r, step=None, option=None):
    """A circle's radius as the coordinate box shows it: "R 12.50", to ``step``'s
    decimal places, and the Option the click would give ("R 12.50  Depth");
    "R —" for no circle (a depth line at or above the center)."""
    if r is None:
        return "R \u2014"
    places = (max(0, -int(math.floor(math.log10(step) + 1e-9))) if step else 2)
    text = f"R {r:.{places}f}"
    return f"{text}   {option.capitalize()}" if option else text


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
    ``restore(data, selection, fallback)`` puts it back, selecting ``fallback``
    where ``selection`` no longer exists. :meth:`record` is called after every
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

    def token(self):
        """The current step, as ``(index, snapshot)``: what :meth:`collapse` is
        given to name a step, and checks is still there. None before :meth:`start`."""
        if not self._states:
            return None
        return (self._i, self._states[self._i])

    def mark(self, new=False):
        """The step a drawing starts from (:meth:`token`). With ``new`` it is the
        one before the item's Add, when the Add is already the current step, so
        the Add and the drawing are one step once they are collapsed."""
        tok = self.token()
        if tok is None or self._restoring:
            # An Undo or Redo restarting a drawing (an emptied line) restores the
            # current step: that is where it starts.
            return tok
        if new and self._i > 0:
            data, _sel = self._capture()
            if self._key(data) == self._key(self._states[self._i][0]):
                return (self._i - 1, self._states[self._i - 1])
        return tok

    def redo_states(self):
        """The snapshots Redo would step through, newest last."""
        return tuple(self._states[self._i + 1:])

    def _valid(self, tok):
        return (tok is not None and 0 <= tok[0] < len(self._states)
                and self._states[tok[0]] is tok[1])

    def collapse(self, mark, upto=None):
        """The steps after ``mark`` up to ``upto`` (a :meth:`token`; by default the
        current step, the undone steps after it dropped) made one step, so one Undo
        takes them all back: a drawn item goes whole (Norm 1037a). Nothing is done
        when either step is gone from the history (undone past and replaced)."""
        if not self._valid(mark):
            return
        since = mark[0]
        if upto is None:
            if self._i <= since:
                return
            end = self._i
            del self._states[end + 1:]
        else:
            if not self._valid(upto):
                return
            end = upto[0]
        if end - since > 1:
            del self._states[since + 1:end]
            if self._i >= end:
                self._i -= end - since - 1
            elif self._i > since:
                self._i = since + 1
        self._merge = None
        self.changed.emit()

    def can_undo(self):
        return self._i > 0

    def can_redo(self):
        return self._i < len(self._states) - 1

    def undo(self):
        if not self.can_undo():
            return False
        # The step undone is shown where it happened: its selection, not the
        # older one, so the vertex that moved back is the one selected. Where that
        # selection is gone with the step (an item that was added), the older one.
        sel = self._states[self._i][1]
        self._i -= 1
        self._apply(self._states[self._i][0], sel, self._states[self._i][1])
        return True

    def redo(self):
        if not self.can_redo():
            return False
        self._i += 1
        self._apply(*self._states[self._i])
        return True

    def _apply(self, data, sel, fallback=None):
        self._restoring = True
        try:
            self._restore(data, sel, fallback)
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


def draw_snap_glyph(painter, kind, c, s):
    """The marker of snap ``kind`` at device point ``c``, half-size ``s``: square
    a point (or lined up with one, "align"), diamond a line, cross the grid, "+" an
    edge of the selected item, circle a point placed freely. The overlay's markers
    and the coordinate box's swatch, so the box says which snap placed the point in
    the same shape."""
    color = _DRAG_COLOR if kind == "free" else _SNAP_COLOR
    painter.save()
    painter.setBrush(Qt.NoBrush)
    for pen_color, width in (("white", 3.5), (color, 1.8)):
        pen = QPen(QColor(pen_color), width)
        pen.setCapStyle(Qt.RoundCap)
        painter.setPen(pen)
        if kind in ("point", "align"):
            painter.drawRect(QRectF(c.x() - s, c.y() - s, 2 * s, 2 * s))
        elif kind == "line":
            painter.drawPolygon(QPolygonF([
                QPointF(c.x(), c.y() - s - 1), QPointF(c.x() + s + 1, c.y()),
                QPointF(c.x(), c.y() + s + 1), QPointF(c.x() - s - 1, c.y())]))
        elif kind in ("grid", "edge"):
            painter.drawLine(QPointF(c.x() - s, c.y()), QPointF(c.x() + s, c.y()))
            painter.drawLine(QPointF(c.x(), c.y() - s), QPointF(c.x(), c.y() + s))
        else:
            painter.drawEllipse(c, s - 1, s - 1)
    painter.restore()


class _VertexOverlay(QGraphicsItem):
    """The vertex editor's live marks, drawn over the plot's pixmap in scene
    coordinates: the ring on the vertex under the pointer; on an edge of the
    selected item, the edge lit with the "+" where a click would add a point (a
    square or diamond round it when it has snapped to another input's vertex or
    line); during a drag, the moving vertex with the segments that meet at it (red
    when the ring it belongs to would cross itself); and, while drawing or
    extending, the new outline as rubber-band lines (solid from the last point
    while drawing, dashed otherwise) with a hollow marker where the point would go,
    its shape saying which snap put it there (square a point, diamond a line, cross
    the grid, circle none). The selected vertex has its own item
    (:class:`_SelectionMark`), so nothing drawn here can hide it.

    Points are held in DATA coordinates and mapped through the axes' affine map
    (:meth:`MplCanvas.scene_transform`) as they are painted, so the marks follow the
    plot through a resize or a refine. Lines use a cosmetic pen and markers are
    drawn in device pixels, so both keep their on-screen size at any zoom."""

    def __init__(self):
        super().__init__()
        self.setZValue(20)
        self.affine = _Affine()
        self.bad_color = _BAD_COLOR      # what cannot be placed is drawn in this
        self.bad_dotted = False          # ... and dotted (a circle with no surface)
        self._ring = None
        self._snap = None           # (kind, (x, y)); kind point | line | grid | free
        self._dot = None
        self._lines = []            # drag: segments meeting at the moving vertex
        self._edge = None           # the edge a click would insert on, lit
        self._rubber = []           # drawing / extending: [(polyline, dashed)]
        self._plus = None           # ((x, y), snap kind): the "+" on an edge
        self._guides = []           # [(vertex, point)]: a point lined up with a vertex
        self._bad = False
        self._rect = QRectF()

    def set_affine(self, m):
        self.affine.set(m)
        self._refresh()

    def set_marks(self, ring=None, snap=None, dot=None, lines=(), bad=False,
                  edge=None, rubber=(), plus=None, guides=()):
        self._ring, self._snap, self._dot, self._bad = ring, snap, dot, bool(bad)
        self._plus = plus
        self._guides = [(tuple(a), tuple(b)) for a, b in guides]
        self._lines = [list(ln) for ln in lines if len(ln) >= 2]
        self._edge = tuple(edge) if edge is not None else None
        self._rubber = [(list(ln), bool(d)) for ln, d in rubber if len(ln) >= 2]
        self._refresh()

    def drag_marks(self):
        """The dropped vertex's marks, kept until the preview has the edit."""
        return {"dot": self._dot, "lines": self._lines, "bad": self._bad}

    def marks(self):
        """What is drawn, in data coordinates (for checks)."""
        return {"ring": self._ring, "snap": self._snap, "dot": self._dot,
                "lines": [list(ln) for ln in self._lines], "bad": self._bad,
                "edge": self._edge, "plus": self._plus,
                "rubber": [(list(ln), d) for ln, d in self._rubber],
                "guides": list(self._guides)}

    def _refresh(self):
        """Re-bound the item around what it draws, padded by the markers' size in
        scene units at the current zoom, so a repaint covers only that patch."""
        pts = [p for p in (self._ring, self._dot) if p is not None]
        if self._snap is not None:
            pts.append(self._snap[1])
        if self._plus is not None:
            pts.append(self._plus[0])
        if self._edge is not None:
            pts.extend(self._edge)
        for ln in self._lines:
            pts.extend(ln)
        for ln, _d in self._rubber:
            pts.extend(ln)
        for a, b in self._guides:
            pts.extend((a, b))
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

    def _pen(self, color, width, dashed=False):
        pen = QPen(QColor(color))
        pen.setCosmetic(True)
        pen.setWidthF(width)
        pen.setCapStyle(Qt.RoundCap)
        if dashed:
            pen.setStyle(Qt.CustomDashLine)
            pen.setDashPattern([3.0, 3.0])
        return pen

    def paint(self, painter, option, widget=None):
        if self.affine.A is None:
            return
        painter.setRenderHint(QPainter.Antialiasing, True)
        painter.setBrush(Qt.NoBrush)
        sc = self.affine.scene
        if self._edge is not None:
            painter.setPen(self._pen(_EDGE_COLOR, 7.0))
            painter.drawLine(sc(self._edge[0]), sc(self._edge[1]))
        if self._lines:
            painter.setPen(self._pen(self.bad_color if self._bad else _DRAG_COLOR, 2.0))
            for ln in self._lines:
                painter.drawPolyline(QPolygonF([sc(p) for p in ln]))
        # Red when what is being drawn cannot be placed (a circle with no slip
        # surface, Norm), as a dragged vertex's lines are.
        for ln, dashed in self._rubber:
            if self._bad and self.bad_dotted:
                pen = self._pen(self.bad_color, 2.4)
                pen.setStyle(Qt.CustomDashLine)
                pen.setDashPattern([0.1, 2.2])
            else:
                pen = self._pen(self.bad_color if self._bad else _DRAG_COLOR, 2.0, dashed)
            painter.setPen(pen)
            painter.drawPolyline(QPolygonF([sc(p) for p in ln]))
        # Alignment guides: dashed green, from the vertex to the point lined up
        # with it, over a white line so they read on any fill.
        for a, b in self._guides:
            painter.setPen(self._pen("white", 3.0))
            painter.drawLine(sc(a), sc(b))
            painter.setPen(self._pen(_SNAP_COLOR, 1.5, dashed=True))
            painter.drawLine(sc(a), sc(b))
        # Markers in device pixels: map each point through the painter's transform,
        # then draw with none, so a ring is the same size at every zoom.
        world = painter.worldTransform()
        painter.save()
        painter.resetTransform()
        if self._dot is not None:
            c = world.map(sc(self._dot))
            painter.setPen(QPen(QColor("white"), 1.5))
            painter.setBrush(QBrush(QColor(self.bad_color if self._bad else _DRAG_COLOR)))
            painter.drawEllipse(c, _DOT_PX, _DOT_PX)
        painter.setBrush(Qt.NoBrush)
        for a, _b in self._guides:
            # A small x on the vertex the guide starts from.
            c, s = world.map(sc(a)), _GUIDE_X_PX
            for color, width in (("white", 3.5), (_SNAP_COLOR, 1.6)):
                pen = QPen(QColor(color), width)
                pen.setCapStyle(Qt.RoundCap)
                painter.setPen(pen)
                painter.drawLine(QPointF(c.x() - s, c.y() - s), QPointF(c.x() + s, c.y() + s))
                painter.drawLine(QPointF(c.x() - s, c.y() + s), QPointF(c.x() + s, c.y() - s))
        if self._ring is not None:
            c = world.map(sc(self._ring))
            for color, width in (("white", 4.0), (_HOVER_COLOR, 2.0)):
                painter.setPen(QPen(QColor(color), width))
                painter.drawEllipse(c, _RING_PX, _RING_PX)
        if self._snap is not None:
            kind, xy = self._snap
            c = world.map(sc(xy))
            s = _SNAP_PX
            color = _DRAG_COLOR if kind == "free" else _SNAP_COLOR
            for pen_color, width in (("white", 4.0), (color, 2.0)):
                painter.setPen(QPen(QColor(pen_color), width))
                if kind in ("point", "align"):
                    painter.drawRect(QRectF(c.x() - s, c.y() - s, 2 * s, 2 * s))
                elif kind == "line":
                    painter.drawPolygon(QPolygonF([
                        QPointF(c.x(), c.y() - s - 1), QPointF(c.x() + s + 1, c.y()),
                        QPointF(c.x(), c.y() + s + 1), QPointF(c.x() - s - 1, c.y())]))
                elif kind == "grid":
                    painter.drawLine(QPointF(c.x() - s, c.y()), QPointF(c.x() + s, c.y()))
                    painter.drawLine(QPointF(c.x(), c.y() - s), QPointF(c.x(), c.y() + s))
                else:
                    painter.drawEllipse(c, s - 1, s - 1)
        if self._plus is not None:
            xy, kind = self._plus
            c = world.map(sc(xy))
            s = _PLUS_PX
            color = _DRAG_COLOR if kind is None else _SNAP_COLOR
            for pen_color, width in (("white", 5.0), (color, 2.5)):
                pen = QPen(QColor(pen_color), width)
                pen.setCapStyle(Qt.RoundCap)
                painter.setPen(pen)
                painter.drawLine(QPointF(c.x() - s, c.y()), QPointF(c.x() + s, c.y()))
                painter.drawLine(QPointF(c.x(), c.y() - s), QPointF(c.x(), c.y() + s))
                # A real snap keeps its shape round the "+", so the snap shows.
                r = s + 2.5
                if kind in ("point", "align"):
                    painter.drawRect(QRectF(c.x() - r, c.y() - r, 2 * r, 2 * r))
                elif kind == "line":
                    painter.drawPolygon(QPolygonF([
                        QPointF(c.x(), c.y() - r - 1), QPointF(c.x() + r + 1, c.y()),
                        QPointF(c.x(), c.y() + r + 1), QPointF(c.x() - r - 1, c.y())]))
        painter.restore()


class _SelectionMark(QGraphicsItem):
    """The selected vertex: a filled marker, larger than the preview's vertex dots,
    in the selection color. An item of its own, above every other mark, so the
    hover ring, a drag or a drawing preview can never hide or clear it; it
    follows the plot through a pan, a zoom and a redraw like the other marks."""

    def __init__(self):
        super().__init__()
        self.setZValue(22)
        self.affine = _Affine()
        self.point = None
        self._rect = QRectF()

    def set_affine(self, m):
        self.affine.set(m)
        self._refresh()

    def set_point(self, xy):
        self.point = None if xy is None else (float(xy[0]), float(xy[1]))
        self._refresh()

    def _refresh(self):
        self.prepareGeometryChange()
        if self.affine.A is None or self.point is None:
            self._rect = QRectF()
        else:
            c = self.affine.scene(self.point)
            scale = 1.0
            sc = self.scene()
            if sc is not None and sc.views():
                scale = sc.views()[0].transform().m11() or 1.0
            pad = (_SEL_PX + 4) / scale
            self._rect = QRectF(c.x() - pad, c.y() - pad, 2 * pad, 2 * pad)
        self.update()

    def boundingRect(self):
        return self._rect

    def paint(self, painter, option, widget=None):
        if self.affine.A is None or self.point is None:
            return
        painter.setRenderHint(QPainter.Antialiasing, True)
        c = painter.worldTransform().map(self.affine.scene(self.point))
        painter.save()
        painter.resetTransform()
        painter.setPen(QPen(QColor("white"), 2.0))
        painter.setBrush(QBrush(QColor(_SEL_COLOR)))
        painter.drawEllipse(c, _SEL_PX, _SEL_PX)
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
# The toolbar over the preview
# --------------------------------------------------------------------------- #


def _icon_pixmap(kind, px, color):
    """One of the toolbar's line icons, drawn at ``px`` logical pixels in ``color``
    (2x backing, so it stays crisp on Retina), in the stroke the zoom magnifiers
    are drawn with (studio.canvas.zoom_icon), so the row's icons read as one set."""
    from PySide6.QtGui import QPainterPath, QPixmap
    dpr = 2
    pm = QPixmap(px * dpr, px * dpr)
    pm.setDevicePixelRatio(dpr)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing, True)
    pen = QPen(QColor(color))
    pen.setWidthF(px * 0.11)
    pen.setCapStyle(Qt.RoundCap)
    pen.setJoinStyle(Qt.RoundJoin)
    p.setPen(pen)
    s = float(px)

    def pt(x, y):
        return QPointF(x * s, y * s)

    if kind in ("undo", "redo"):
        if kind == "redo":
            p.translate(s, 0)
            p.scale(-1, 1)
        path = QPainterPath(pt(0.80, 0.82))
        path.cubicTo(pt(0.92, 0.48), pt(0.66, 0.26), pt(0.40, 0.30))
        path.lineTo(pt(0.20, 0.30))
        p.drawPath(path)
        p.drawPolyline([pt(0.34, 0.14), pt(0.17, 0.30), pt(0.34, 0.46)])
    p.end()
    return pm


def _row_icon(kind, px, normal, on=None, disabled=None):
    """A QIcon in the row's colors: ``normal``; ``on`` for a checked button (drawn
    on the selection fill); ``disabled`` for Undo/Redo with nothing to do."""
    from PySide6.QtGui import QIcon
    icon = QIcon()
    icon.addPixmap(_icon_pixmap(kind, px, normal), QIcon.Normal, QIcon.Off)
    if on is not None:
        icon.addPixmap(_icon_pixmap(kind, px, on), QIcon.Normal, QIcon.On)
        icon.addPixmap(_icon_pixmap(kind, px, on), QIcon.Active, QIcon.On)
    if disabled is not None:
        icon.addPixmap(_icon_pixmap(kind, px, disabled), QIcon.Disabled, QIcon.Off)
    return icon


class _Separator(QWidget):
    """A thin vertical rule between the toolbar's groups, as tall as the row's
    controls with the line drawn over its middle part."""

    def __init__(self, height, color, parent=None):
        super().__init__(parent)
        self.setFixedSize(7, height)
        self._color = QColor(color)

    def paintEvent(self, event):
        p = QPainter(self)
        p.setPen(QPen(self._color, 1))
        x = self.width() // 2
        h = self.height()
        p.drawLine(x, int(h * 0.15), x, int(h * 0.85))


def _key_text(std):
    """The platform's own name for a standard key ("⌘Z" on macOS)."""
    from PySide6.QtGui import QKeySequence
    return QKeySequence(std).toString(QKeySequence.NativeText)


def _nice(v):
    """A range end as a field shows it: at most four significant figures."""
    return f"{float(v):.4g}"


class ViewRangeDialog(QDialog):
    """The range View… shows: x min, x max and y min. Only three numbers, because
    the scale is the same in x and y: the top follows from the window's shape."""

    def __init__(self, shown, unit=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("View")
        form = QFormLayout(self)
        u = f" ({unit})" if unit else ""
        self.fields = []
        for label, val in (("x min", shown[0]), ("x max", shown[1]), ("y min", shown[2])):
            edit = QLineEdit(_nice(val))
            edit.textChanged.connect(self._check)
            form.addRow(label + u, edit)
            self.fields.append(edit)
        note = QLabel("The scale is the same in x and y, so the top of the view "
                      "follows from the window's shape.")
        note.setWordWrap(True)
        form.addRow(note)
        self.buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        form.addRow(self.buttons)
        self._check()

    def values(self):
        """(x min, x max, y min), or None while a field is not a number."""
        try:
            return tuple(float(e.text()) for e in self.fields)
        except ValueError:
            return None

    def _check(self):
        v = self.values()
        ok = v is not None and all(math.isfinite(x) for x in v) and v[1] > v[0]
        self.buttons.button(QDialogButtonBox.Ok).setEnabled(ok)


class VertexEditBar(QWidget):
    """The one row of tools over an editor's preview, in three groups:

    * edit — Undo and Redo as icon buttons (the editing itself is one tool on the
      preview, with no mode to switch, and Delete is the key's: see
      VertexEditController);
    * snap — Points, Lines, Grid and the grid step;
    * view — the preview's own Fit, zoom in, zoom out, zoom-to-box and hand
      tools, taken out of the row the canvas drew them in.

    (The pointer's coordinates are in a box in the plot's corner, where the eye
    already is: MplCanvas.enable_coords. Save image… is the plot's right-click
    menu, as on every plot.)

    Every control is the same height and the row is drawn by its own stylesheet,
    as the main window's mode switch is, so it is the same row on macOS and on
    Windows rather than whatever each native style makes of a tool button.

    It never wraps. When the preview pane is too narrow for the whole row, the snap
    group folds into one "Snap ▾" menu button, and comes back as soon as there is
    room for it. The folded row is the row's minimum width, so the dialog can still
    be made as narrow as it could before the row was there."""

    stepChanged = Signal(float)
    #: View… was pressed: the controller asks for the range to show.
    viewRequested = Signal()

    def __init__(self, item_label="item", undo=False, grid_step=1.0, canvas=None,
                 parent=None):
        super().__init__(parent)
        self.setObjectName("vertex_toolbar")
        pal = self.palette()
        text = pal.buttonText().color().name()
        dim = pal.color(pal.ColorGroup.Disabled, pal.ColorRole.ButtonText).name()
        on = pal.highlightedText().color().name()
        fm = self.fontMetrics()
        #: The height of every control in the row.
        self.control_height = H = max(24, fm.height() + 10)
        icon_px = max(14, H - 10)

        row = QHBoxLayout(self)
        row.setContentsMargins(0, 2, 0, 2)
        row.setSpacing(4)

        # --- edit group: Undo, Redo -------------------------------------------
        # No Delete button: the Delete and Backspace keys are how a drawing program
        # deletes, and the list's own Remove takes an item with the mouse (Norm).
        self.btn_undo = self.btn_redo = None
        if undo:
            from PySide6.QtGui import QKeySequence
            self.btn_undo = self._button(
                "", f"Undo the last change in this dialog "
                f"({_key_text(QKeySequence.Undo)})",
                icon=_row_icon("undo", icon_px, text, disabled=dim), square=True)
            self.btn_redo = self._button(
                "", f"Redo the change undone ({_key_text(QKeySequence.Redo)})",
                icon=_row_icon("redo", icon_px, text, disabled=dim), square=True)
            row.addWidget(self.btn_undo)
            row.addWidget(self.btn_redo)
            row.addWidget(_Separator(H, pal.mid().color().name()))

        # --- snap group (folds into a menu button when the row is short) ------
        self._snap_group = QWidget()
        gl = QHBoxLayout(self._snap_group)
        gl.setContentsMargins(0, 0, 0, 0)
        gl.setSpacing(0)
        snap_label = QLabel("Snap:")
        gl.addWidget(snap_label)
        gl.addSpacing(6)
        self.snap_points = QCheckBox("Points")
        self.snap_points.setToolTip(
            f"Snap to points: a point within {TOL_PX} screen pixels of a vertex "
            f"shown takes its exact coordinates (square marker). A point whose "
            f"x or y is within {TOL_PX} pixels of a vertex's lines up with it: it "
            f"takes that x or y exactly, shown by a dashed green line from the "
            f"vertex. Hold {_FREE_KEY} to place freely.")
        self.snap_lines = QCheckBox("Lines")
        self.snap_lines.setToolTip(
            f"Snap to lines: a point within {TOL_PX} screen pixels of a line shown "
            f"lands exactly on it, or where two lines cross (diamond marker). With "
            f"Grid on, its place along the line is on the grid. Points come first.")
        self.snap_grid = QCheckBox("Grid")
        self.snap_grid.setToolTip(
            "Snap to the grid at this step (cross marker), shown as dots behind the "
            "section. Points and lines come first. The arrow keys move a vertex by "
            "the step.")
        self.snap_points.setChecked(True)
        self.snap_lines.setChecked(True)
        for i, cb in enumerate((self.snap_points, self.snap_lines, self.snap_grid)):
            if i:
                gl.addSpacing(12)      # a label's width apart, not touching
            gl.addWidget(cb)
        gl.addSpacing(6)
        self._step_actions = []
        steps = QActionGroup(self)
        steps.setExclusive(True)
        for s in GRID_STEPS:
            act = QAction(f"{s:g}", self, checkable=True)
            act.setData(s)
            act.triggered.connect(lambda _c=False, a=act: self._on_step(a))
            steps.addAction(act)
            self._step_actions.append(act)
        self.grid_step = self._button("", "Grid step, in model units")
        self.grid_step.setPopupMode(QToolButton.InstantPopup)
        step_menu = QMenu(self.grid_step)
        step_menu.addActions(self._step_actions)
        self.grid_step.setMenu(step_menu)
        gl.addWidget(self.grid_step)
        row.addWidget(self._snap_group)

        self._snap_menu_btn = self._button("Snap ▾", "Snap to points, lines or the "
                                           "grid")
        self._snap_menu_btn.setPopupMode(QToolButton.InstantPopup)
        menu = QMenu(self._snap_menu_btn)
        for cb in (self.snap_points, self.snap_lines, self.snap_grid):
            act = QAction(cb.text(), self, checkable=True)
            act.setChecked(cb.isChecked())
            act.toggled.connect(cb.setChecked)
            cb.toggled.connect(act.setChecked)
            menu.addAction(act)
        sub = menu.addMenu("Grid step")
        sub.addActions(self._step_actions)
        self._snap_menu_btn.setMenu(menu)
        self._snap_menu_btn.setVisible(False)
        row.addWidget(self._snap_menu_btn)
        row.addWidget(_Separator(H, pal.mid().color().name()))

        # --- view group: the canvas's own tools -----------------------------
        self._canvas_tools = canvas.take_tool_buttons() if canvas is not None else {}
        # View…: a typed range, just before Fit (Norm 1105a).
        self.btn_view = self._button(
            "View…", "Show a chosen part of the section: x from min to max, with y "
            "min at the bottom. The scale is the same in x and y, so the top "
            "follows from the window's shape.")
        self.btn_view.clicked.connect(self.viewRequested)
        for key in ("fit", "zoom_in", "zoom_out", "zoom_box", "hand"):
            b = self._canvas_tools.get(key)
            if b is None:
                continue
            if key == "fit":
                b.setFixedHeight(H)
                row.addWidget(self.btn_view)
                row.addWidget(b)
                continue
            else:
                # The canvas's magnifiers and hand, redrawn in this row's colors
                # (white on the selection fill while the zoom box or hand is on).
                from .canvas import zoom_icon
                kind = {"zoom_in": "in", "zoom_out": "out", "zoom_box": "box",
                        "hand": "hand"}[key]
                b.setIcon(zoom_icon(kind, icon_px + 2, text, on))
                b.setIconSize(QSize(icon_px + 2, icon_px + 2))
                b.setText("")
                b.setMinimumHeight(0)
                b.setFixedSize(H, H)
                b.setProperty("square", True)
            row.addWidget(b)
        row.addStretch(1)

        if "fit" not in self._canvas_tools:
            row.insertWidget(row.count() - 1, self.btn_view)
        for b in (self.btn_undo, self.btn_redo, self.grid_step,
                  self._snap_menu_btn, self.btn_view):
            if b is not None:
                b.setFixedHeight(H)
                b.setIconSize(QSize(icon_px, icon_px))
                b.setFocusPolicy(Qt.NoFocus)
        for w in (snap_label, self.snap_points, self.snap_lines, self.snap_grid):
            w.setFixedHeight(H)
            w.setFocusPolicy(Qt.NoFocus)
        for b in self._canvas_tools.values():
            b.setFocusPolicy(Qt.NoFocus)
        self.setStyleSheet(self._css())
        k = min(range(len(GRID_STEPS)), key=lambda i: abs(GRID_STEPS[i] - grid_step))
        self.set_step_index(k)
        self._stage = 0
        self._parts = None                 # widths the folding needs (see _measure)
        if canvas is not None:
            canvas.adopt_toolbar(self)

    # --- construction -------------------------------------------------------
    def _button(self, text, tip, checkable=False, icon=None, square=False):
        b = QToolButton(self)
        b.setText(text)
        b.setToolTip(tip)
        b.setCheckable(checkable)
        if icon is not None:
            b.setIcon(icon)
            if not text:
                b.setToolButtonStyle(Qt.ToolButtonIconOnly)
        if square:
            b.setFixedWidth(self.control_height)
            b.setProperty("square", True)
        return b

    def _css(self):
        """The row's stylesheet: flat, bordered, the checked state (the zoom box)
        filled with the selection color — the main window's mode switch
        (``MainWindow._mode_segment_css``), so the two read as one design.
        Font size spelled out: macOS draws a text-only tool button in a larger font
        than a label unless told."""
        pal = self.palette()
        line = pal.mid().color().name()
        text = pal.buttonText().color().name()
        hover = pal.midlight().color().name()
        down = pal.mid().color().name()
        sel = pal.highlight().color().name()
        sel_text = pal.highlightedText().color().name()
        pt = self.font().pointSizeF()
        size = f"font-size: {pt:g}pt;" if pt > 0 else ""
        return f"""
        QWidget#vertex_toolbar QToolButton {{
            {size} padding: 0px 8px; margin: 0px;
            border: 1px solid {line}; border-radius: 4px;
            background: transparent; color: {text};
        }}
        QWidget#vertex_toolbar QToolButton[square="true"] {{ padding: 0px; }}
        QWidget#vertex_toolbar QToolButton::menu-indicator {{ image: none; width: 0px; }}
        QWidget#vertex_toolbar QToolButton:hover:!checked {{ background: {hover}; }}
        QWidget#vertex_toolbar QToolButton:pressed {{ background: {down}; }}
        QWidget#vertex_toolbar QToolButton:checked {{
            background: {sel}; color: {sel_text}; border-color: {sel};
        }}
        """

    # --- the grid step ------------------------------------------------------
    def _on_step(self, act):
        self.grid_step.setText(f"{act.data():g} ▾")
        self.stepChanged.emit(float(act.data()))

    def set_step_index(self, i):
        act = self._step_actions[i]
        act.setChecked(True)
        self._on_step(act)

    def step(self):
        for act in self._step_actions:
            if act.isChecked():
                return float(act.data())
        return 1.0

    # --- folding ---------------------------------------------------------------
    def _measure(self):
        """The width the folding trades, measured once the row is styled: the snap
        group over its menu button."""
        if self._parts is None:
            self.ensurePolished()
            for w in (self._snap_group, self._snap_menu_btn):
                w.ensurePolished()
            self._parts = [
                self._snap_group.sizeHint().width() - self._snap_menu_btn.sizeHint().width(),
            ]
        return self._parts

    def _full_width(self):
        """The row's width with nothing folded."""
        self.layout().activate()
        return self.layout().minimumSize().width() + sum(self._measure()[:self._stage])

    def minimumSizeHint(self):
        sh = super().minimumSizeHint()
        return QSize(self._full_width() - sum(self._measure()), sh.height())

    def sizeHint(self):
        sh = super().sizeHint()
        return QSize(self._full_width(), sh.height())

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit()

    def _fit(self):
        """Fold just as far as this width needs (see the class docstring)."""
        need = self._full_width()
        stage = 0
        for d in self._measure():
            if self.width() >= need:
                break
            need -= d
            stage += 1
        if stage != self._stage:
            self._set_stage(stage)

    def _set_stage(self, stage):
        self._stage = stage
        self._snap_group.setVisible(stage < 1)
        self._snap_menu_btn.setVisible(stage >= 1)
        self.layout().invalidate()

    def fold_stage(self):
        """0: the whole row; 1: the snaps in a "Snap ▾" menu."""
        return self._stage

    def is_snap_folded(self):
        return self._stage >= 1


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
    """Vertex editing for one host dialog on one preview pane: one tool, no modes.

    * Press on a vertex of the selected item and drag: move it (with every vertex
      of the other edited items at the same point; Shift: this item's alone). A
      click on it selects it.
    * Hover over an edge of the selected item: the edge lights and a "+" follows
      the pointer along it, where a point would go (after snapping). Click: insert
      a point there. Press and drag: insert one and move it with the pointer. A
      shared edge gets the point in every item sharing it; the new vertex is
      selected.
    * Cmd-click (Ctrl-click elsewhere) away from the item: a new point after the
      selected vertex — how a line is extended past its end or an outline
      continued. With Shift, its direction from that vertex is locked to 15
      degrees, as while drawing.
    * A click anywhere else selects the item under it; a drag on empty space does
      nothing (the hand, or Space held, pans — and pauses all of this).
    * Drawing — a new item (the host's Add button), or a piezometric line or
      non-circular surface with no points: each click places a point at the end,
      with a rubber band from the last point (and, for a polygon, a dashed closing
      line back to the first); Enter, a double-click, or a click on a polygon's
      first point finishes; Esc cancels and takes the new item (or the points
      placed) away. Shift locks each step's direction to 15 degrees.

    ``host`` provides the pending geometry and the writes:
    ``vertex_edit_items()`` (every edited item's vertex list, live),
    ``vertex_edit_current()`` (the active item, -1 for none),
    ``vertex_edit_selected_row()``, ``vertex_edit_select_row(row)`` (None selects
    no point) and
    ``vertex_edit_apply(ops, select=None, merge=None)``, which applies a list of
    ``("move", item, row, x, y)``, ``("insert", item, at, x, y)`` and
    ``("delete", item, row)`` in order as ONE change of the dialog's history; and,
    for a host with an Add button, ``vertex_edit_remove_item()`` (Esc while drawing
    a new item; Delete with the item selected and none of its points).

    ``closed`` makes the last-to-first edge an edge (polygons). ``order`` is the
    items' ordering rule: None, "ascending" (profile lines) or "monotone"
    (piezometric lines, the non-circular surface) — a moved or inserted point's x
    is held between its neighbors'. ``model`` is ``(points, segments)`` of what
    the preview draws besides the dialog's own items (:func:`section_geometry`,
    :func:`snap_model`), for snapping: nothing the picture leaves out.
    ``history`` (an :class:`EditHistory`) gets the Undo / Redo buttons.
    ``draw_empty`` starts drawing whenever the active item has no points.

    ``kind`` is what an item is: "line" (any number of points: the above),
    "segment" (two points: a reinforcement line, a pile, a joint) or "point" (one:
    a line load). A segment or a point is drawn by clicking its points, and drawing
    ends by itself with the last; it has no "+" on its edge, no Cmd-click
    extension and no Delete of a point (its row's Remove button takes the item
    away), and its points never move with another item's. Shift on a segment's end
    keeps its direction from the other end at 15-degree steps, and dragging a
    segment's middle moves it whole, its length and angle kept (the end nearer the
    press snaps). While a segment's second end is placed or an end dragged, the
    coordinate box also shows its length and angle. ``along`` (a callable giving a
    polyline of (x, y)) keeps every point placed on that line, the nearest point of
    it to the pointer: a line load on the ground surface. ``along_label`` names the
    line in the preview's help.

    "path" is a boundary drawn along ``along`` (a ring when ``along_closed``: the
    model's outline; else an open line: the ground surface): every point is on it,
    and each click adds the line's own vertices between the last point and the
    click as well as the click, the rubber band following the line. Round a ring
    the shorter way (Norm 1024a: a click partway takes it the long way); along an
    open line a click before the first point or past the last extends that end,
    so the points keep the line's order. Only an end is dragged: it slides along
    the line and the corners between it and its anchor (:func:`path_drag_rows`)
    are recomputed, never past the anchor. Delete removes an end; Cmd-click
    extends from the selected end; there is no "+" on an edge.

    "circle" is a starting circle, drawn center first (Norm 1045a): the first click
    is its center, and the circle (its failure arc on the section, ``circle_arc``)
    grows from it with the pointer until the second click sets its size by what
    that click snapped to: a point (a vertex, or where lines cross) it passes
    through (Option Intercept), a horizontal line it is tangent to (Option Depth,
    the line's elevation), anything else a radius (Option Radius). Its points are
    the host's: the center, and the point it passes through for an Intercept
    circle. Dragging one keeps what the Option holds (the point, the depth or the
    radius); a center at or below a Depth circle's line is no circle, drawn red and
    not placed. The host gives ``vertex_edit_circle(item)`` (its Option, center,
    point, depth and radius) and takes the second click as ``("circle_size", item,
    option, a, b)``: "intercept" x, y; "depth" y; "radius" r."""

    def __init__(self, preview, host, closed=False, order=None, model=((), ()),
                 item_label="item", history=None, draw_empty=False, kind="line",
                 along=None, along_label="ground surface", along_closed=False,
                 circle_arc=None, circle_floor=None, note=None):
        super().__init__(preview)
        self.preview = preview
        self.canvas = preview.canvas
        self.host = host
        self.closed = bool(closed)
        self.order = order
        self.item_label = item_label
        self.draw_empty = bool(draw_empty)
        self.kind = kind
        self.max_points = MAX_POINTS.get(kind)
        self.path = kind == "path"
        self._along = along
        self._along_closed = bool(along_closed)
        # A circle's failure arc on the section, (xo, yo, r) -> [(x, y), ...] or
        # None, drawn while a circle is placed or dragged (kind "circle").
        self._circle_arc = circle_arc
        # The model's bottom: no circle reaches below it; past it, a circle being
        # sized stays tangent to it (Norm).
        self._circle_floor = circle_floor
        # Why the active item makes no slip surface, (points) -> text or None, for
        # the tag when not drawing (the non-circular surface, Norm 1066a).
        self._note = note
        self.along_label = along_label
        pts, segs = model
        self.model_points = [p for p in (_finite_xy(*q) for q in pts or ()) if p is not None]
        self.model_segs = np.array([[a[0], a[1], b[0], b[1]] for a, b in segs or ()],
                                   dtype=float).reshape(-1, 4)
        self.history = history
        self._drawing = None        # {"item", "new", "start"} while drawing an item
        self._suspended = None      # the drawing an Undo/Redo is reloading past
        self._press = None          # viewport point of a left press the view also got
        self._grab = None           # a vertex being moved or inserted (_on_press)
        self._click_used = False    # the last click placed a point or ended drawing
        self._hover_vp = None       # last pointer position over the viewport
        self._hover_cursor = None   # the cursor the pointer's hover asks for
        self._pending_fn = None     # the figure a dropped vertex is waiting to be in

        # The row takes the canvas's own Fit / zoom / hand tools into it and takes
        # the place of the canvas's row, so the preview has one row of tools.
        self.bar = VertexEditBar(item_label, undo=history is not None,
                                 grid_step=default_grid_step(self._extent()),
                                 canvas=self.canvas)
        for cb in (self.bar.snap_points, self.bar.snap_lines):
            cb.toggled.connect(lambda _on: self._rehover())
        self.bar.snap_grid.toggled.connect(self._on_grid_toggled)
        self.bar.stepChanged.connect(self._on_grid_step)
        self.bar.viewRequested.connect(self.choose_view)
        # View… only where a preview can open with nothing in it: the Profile
        # lines and Polygons editors (Norm). Every other editor opens on its
        # geometry.
        if getattr(preview, "start_view", None) is None:
            self.bar.btn_view.hide()
        if history is not None:
            self.bar.btn_undo.clicked.connect(history.undo)
            self.bar.btn_redo.clicked.connect(history.redo)
            history.changed.connect(self._sync_history_buttons)
            # A restore is over when the history says it changed: a drawing it
            # dropped and did not select again has ended.
            history.changed.connect(self._drop_suspended)
            self._sync_history_buttons()

        self.overlay = _VertexOverlay()
        if kind == "circle":
            self.overlay.bad_color = _CIRCLE_BAD_COLOR
            self.overlay.bad_dotted = True
        self.selection = _SelectionMark()
        self.grid = _GridDots()
        self.grid.set_step(self.bar.step())
        self.grid.setVisible(False)
        self.canvas.scene.addItem(self.overlay)
        self.canvas.scene.addItem(self.selection)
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
        # What to click next while drawing, over the top of the plot. A child of
        # the view, not of its viewport: a viewport's children are scrolled with
        # the picture when the view pans, which threw the tag about (Norm).
        self.tip = QLabel(self._view)
        self.tip.setObjectName("drawing_tip")
        self.tip.setWordWrap(True)
        self.tip.setAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        self.tip.setAttribute(Qt.WA_TransparentForMouseEvents)
        self.tip.setStyleSheet(TIP_CSS)
        self.tip.hide()
        for bar in (self._view.horizontalScrollBar(), self._view.verticalScrollBar()):
            bar.valueChanged.connect(lambda *_: self.tip.isVisible() and self._place_tip())
        self._viewport.installEventFilter(self)
        self._view.installEventFilter(self)
        self._viewport.setToolTip(gesture_help(
            item_label, closed, kind, along_label if along is not None else None,
            removable=hasattr(host, "vertex_edit_remove_item")))
        self.canvas.set_cursor_hook(self._cursor)
        self.canvas.pan_changed.connect(self._on_pan_changed)
        # The coordinate box in the plot's corner shows the point a click or drop
        # would place (snapped), not just the pointer, so this tool fills it.
        self.canvas.enable_coords()
        self.canvas.set_coord_owner(True)
        self._last_vp = None

    # --- public -------------------------------------------------------------
    @property
    def drawing(self):
        """True while a new item is being drawn (each click places a point)."""
        return self._drawing is not None

    def click_used(self):
        """True when the last click placed a point or ended a drawing. The host's
        own click handling (picking an item or a point) leaves such a click alone:
        the click on a polygon's first point that closes it is not also a pick of
        that point."""
        return self._click_used

    def snap_points(self):
        return self.bar.snap_points.isChecked()

    def snap_lines(self):
        return self.bar.snap_lines.isChecked()

    def snap_grid(self):
        return self.bar.snap_grid.isChecked()

    def grid_step(self):
        return self.bar.step()

    def start_drawing(self, new=False):
        """Draw the active item: each click places a point at its end. ``new`` for
        an item the host has just added, which Esc takes away again."""
        items, cur = self._items()
        if not (0 <= cur < len(items)):
            return
        if self._grab is not None:
            self.cancel_drag()
        real = [k for k, c in enumerate(items[cur]) if math.isfinite(c[0])]
        # The drawing's points start after the item's last point: a blank row the
        # item opened with (Add gives a new item one to type into) is the first
        # click's to fill.
        # "mark": the history step the drawing started from. Every click is a
        # step while drawing (Undo takes back the last one and drawing goes on);
        # once it ends they are one, with the item's Add (Norm 1037a).
        # "redo": the steps Redo would bring back when the drawing started (an
        # emptied line's: the line as it was drawn before); restoring one of
        # them ends the drawing.
        hist = self.history
        self._drawing = {"item": cur, "new": bool(new),
                         "start": real[-1] + 1 if real else 0,
                         "mark": hist.mark(new) if hist is not None else None,
                         "redo": hist.redo_states() if hist is not None else ()}
        self._watch_window()
        self._rehover()
        self._update_tip()
        self.canvas.refresh_cursor()

    def finish_drawing(self):
        """Keep what has been drawn and go back to the one tool. The item drawn
        stays selected and no point of it does: placing points is done."""
        if self._drawing is None:
            return
        self._collapse_drawing(self._drawing)
        self._drawing = None
        self.overlay.set_marks()
        self.host.vertex_edit_select_row(None)
        self.refresh_selection()
        self._rehover()
        self.canvas.refresh_cursor()

    def _collapse_drawing(self, d, upto=None):
        """The drawing's steps (its item's Add and every click) made one step of
        the history, so one Undo takes the drawn item away whole and none leaves
        it half drawn with drawing off (Norm 1037a). ``upto`` (a history token)
        ends the steps there, the later ones kept as they are."""
        if self.history is not None and d.get("mark") is not None:
            self.history.collapse(d["mark"], upto)

    def _note_drawn(self):
        """A drawing step was just recorded: the last step that is the drawing's,
        for :meth:`stop_drawing`, whose typed edit may be recorded after it."""
        if self._drawing is not None and self.history is not None:
            self._drawing["upto"] = self.history.token()

    def cancel_drawing(self):
        """Esc while drawing: a new item is taken away again, and on an item that
        was already there (an empty line) the points placed are; one change, which
        Undo puts back."""
        d = self._drawing
        if d is None:
            return
        self._collapse_drawing(d)
        self._drawing = None
        self.overlay.set_marks()
        items, cur = self._items()
        if d["new"] and cur == d["item"] and hasattr(self.host, "vertex_edit_remove_item"):
            self.host.vertex_edit_remove_item()
        elif cur == d["item"] and 0 <= cur < len(items):
            coords = items[cur]
            placed = [r for r in range(d["start"], len(coords))
                      if math.isfinite(coords[r][0])]
            if placed:
                ops = [("delete", cur, r) for r in reversed(placed)]
                self.host.vertex_edit_apply(
                    ops + self._keep_blank_row(cur, len(coords) - len(placed)),
                    select=d["start"] - 1 if d["start"] else None)
        self.refresh_selection()
        self._rehover()
        self.canvas.refresh_cursor()

    def stop_drawing(self, select_none=True):
        """The host filled the item drawn from elsewhere (a generator, or rows
        typed or pasted into its table): drawing ends and nothing is removed.
        With ``select_none`` no point is left selected; without it the table's
        selection stays where the typing left it."""
        if self._drawing is None:
            return
        # The typed edit may already be a step of its own after the last click's:
        # it is kept apart, and the drawing up to it is one step. With no click
        # yet there is nothing to join (the Add stays its own step).
        if self._drawing.get("upto") is not None:
            self._collapse_drawing(self._drawing, self._drawing["upto"])
        self._drawing = None
        self._grab = None
        self.overlay.set_marks()
        if select_none:
            self.host.vertex_edit_select_row(None)
        self.refresh_selection()
        self._rehover()
        self.canvas.refresh_cursor()

    def item_changed(self):
        """The host selected another item (or none), or its geometry was replaced
        (an undo): drop any drag and hover marks, which belong to what was there.
        Drawing ends when the item drawn is no longer the active one; with
        ``draw_empty``, an active item with no points starts it."""
        self._grab = None
        self._pending_fn = None
        self.overlay.set_marks()
        items, cur = self._items()
        restoring = self.history is not None and self.history.restoring()
        if self._drawing is not None and self._drawing["item"] != cur:
            if restoring:
                # An Undo or Redo that reloads the table drops the selection on
                # the way: the drawing goes on if its item is selected again.
                self._suspended = self._drawing
            self._drawing = None
        elif (self._drawing is None and restoring and self._suspended is not None
              and self._suspended["item"] == cur and 0 <= cur < len(items)):
            self._drawing, self._suspended = self._suspended, None
        if self._drawing is not None and restoring:
            tok = self.history.token()
            if tok is not None and any(s is tok[1] for s in self._drawing["redo"]):
                # Redo brought back the item as drawn before this drawing began
                # (a line emptied by Undo, then redone): it is finished.
                self._drawing = None
            else:
                self._note_drawn()      # an Undo or Redo of one of its clicks
        if (self._drawing is None and self.draw_empty and 0 <= cur < len(items)
                and not any(math.isfinite(p[0]) for p in items[cur])):
            self.start_drawing(new=False)
        self.refresh_selection()
        self._rehover()

    # --- the step tip (Norm 1047a) -----------------------------------------------
    def step_tip(self):
        """What to click next while drawing; or, not drawing, why the selected
        circle is drawn gray (Norm 1051a); else None."""
        d = self._drawing
        if d is None:
            if self._note is not None:
                items, cur = self._items()
                if 0 <= cur < len(items):
                    pts = [q for q in items[cur] if math.isfinite(q[0])]
                    return self._note(pts)
                return None
            return self._circle_note()
        items, cur = self._items()
        pts = [q for q in (items[cur] if 0 <= cur < len(items) else [])
               if math.isfinite(q[0])]
        n = len(pts)
        noun = self.item_label.lower()
        # Each first step says the table is the other way in (Norm 1049a): typing
        # or pasting there ends the drawing, and the tip with it. Every tip ends
        # with how to cancel (Norm 1056a).
        esc = " Esc to cancel."
        if self.kind == "circle":
            if self._circle_info(cur).get("center") is None:
                return "Click the circle's center, or type it in the table." + esc
            return ("Click to set its size: a point it passes through, a horizontal "
                    "line it touches, or anywhere for a radius." + esc)
        if self.kind == "segment":
            return ("Click one end, or type the ends in the table." if n == 0
                    else "Click the other end. Shift locks to 15°.") + esc
        if self.kind == "point":
            return (f"Click the {self.along_label} where the {noun} acts, or type it "
                    f"in the table." + esc)
        if self.path:
            if n == 0:
                return (f"Click where the {noun} starts on the {self.along_label}, or "
                        f"type the points in the table." + esc)
            return (f"Click along the {self.along_label}. Double-click or press Enter "
                    f"to finish." + esc)
        if n == 0:
            return "Click the first point, or type the points in the table." + esc
        if self.closed and n >= 3:
            return ("Click the next point. Double-click, press Enter, or click the "
                    "first point to finish. Shift locks to 15°." + esc)
        return ("Click the next point. Double-click or press Enter to finish. Shift "
                "locks to 15°." + esc)

    def _circle_note(self):
        """The selected circle's reason for having no slip surface, or None: a
        circle with its size set that the section cannot make a slip surface
        from."""
        if self.kind != "circle" or self._circle_arc is None:
            return None
        _items, cur = self._items()
        if cur < 0:
            return None
        info = self._circle_info(cur)
        if not self._circle_sized(info):
            return None
        arc, _radius, r = self._circle_shape(info["center"], info)
        if r is None or arc is not None:
            return None
        return (f"Circle {cur + 1} has no slip surface: it doesn't cross the ground "
                f"surface twice.")

    def _update_tip(self):
        try:
            text = self.step_tip()
            if not text:
                self.tip.hide()
                return
            self.tip.setText(text)
            self._place_tip()
            self.tip.show()
            self.tip.raise_()
        except RuntimeError:
            pass                         # the view is being torn down

    def _place_tip(self):
        """The tag just inside the plot's top-left corner (Norm), following it as
        the view is zoomed and panned and held inside the preview, as wide as its
        words up to the room there (then wrapped)."""
        try:
            vp = self._viewport
            x0 = y0 = TIP_MARGIN_PX
            try:
                ax = self.canvas._main_axes()
                corner = self.canvas.data_to_viewport(min(ax.get_xlim()),
                                                      max(ax.get_ylim()))
            except Exception:
                corner = None
            if corner is not None:
                x0 = min(max(TIP_MARGIN_PX, corner.x() + TIP_MARGIN_PX),
                         max(TIP_MARGIN_PX, vp.width() // 2))
                y0 = min(max(TIP_MARGIN_PX, corner.y() + TIP_MARGIN_PX),
                         max(TIP_MARGIN_PX, vp.height() // 2))
            room = max(0, vp.width() - x0 - TIP_MARGIN_PX)
            # Viewport pixels to the view's own, where the tag lives.
            origin = vp.geometry().topLeft()
            self.tip.ensurePolished()
            self.tip.setMinimumSize(0, 0)
            self.tip.setMaximumSize(16777215, 16777215)
            # Its one-line width (padding and border included), then wrapped only
            # if the preview is narrower than that.
            self.tip.setWordWrap(False)
            one_line = self.tip.sizeHint()
            self.tip.setWordWrap(True)
            w = max(0, min(room, one_line.width()))
            h = (one_line.height() if w >= one_line.width()
                 else max(one_line.height(), self.tip.heightForWidth(w)))
            self.tip.setFixedSize(w, h)
            self.tip.move(origin.x() + x0, origin.y() + y0)
        except RuntimeError:
            pass

    def refresh_selection(self, *_):
        """Put the selection marker on the selected vertex (or the vertex being
        dragged or inserted, which is the selected one), or take it away when none
        is. Called whenever the selection or the geometry under it may have
        changed."""
        try:
            items, cur = self._items()
            row = self.host.vertex_edit_selected_row()
        except RuntimeError:
            return
        xy = None
        if (self._grab is not None and self._grab.get("place") is not None
                and self._grab.get("dragging")):
            xy = self._grab["place"]
        elif 0 <= cur < len(items) and row is not None and 0 <= row < len(items[cur]):
            p = items[cur][row]
            if math.isfinite(p[0]) and math.isfinite(p[1]):
                xy = p
        if self.kind == "circle":
            # The + is drawn on the selected circle alone, so it already marks the
            # center (Norm 1055a); the arrow keys still move it.
            xy = None
        self.selection.set_point(xy)
        self._update_tip()

    def delete_selected(self):
        """Delete or Backspace on the preview. Remove the selected vertex from the
        selected item only — never from another item that has a vertex at the same
        point (that item's outline is its own to change), and select the vertex
        before it. With the item selected and none of its points, remove the whole
        item (Norm 1027a), as Delete does to a selected object in a drawing
        program; so too an item that cannot lose one point (a two-point line, a
        line load), whichever of its points is selected. An item the dialog cannot
        remove (a piezometric line's tab, the non-circular surface) stays. While
        drawing, the last point placed is taken back instead (see
        :meth:`take_back_point`)."""
        if self._grab is not None:
            return
        if self._drawing is not None:
            self.take_back_point()
            return
        items, cur = self._items()
        if not (0 <= cur < len(items)):
            return
        row = self.host.vertex_edit_selected_row()
        if (self.max_points is not None or row is None
                or not (0 <= row < len(items[cur]))):
            self._remove_item()
            return
        if self.path:
            # A boundary loses a point only at an end: a corner between is the
            # line's own, and a point taken from the middle would cut across it.
            real = [k for k, c in enumerate(items[cur]) if math.isfinite(c[0])]
            if row not in (real[0], real[-1]):
                return
        left = len(items[cur]) - 1
        self.host.vertex_edit_apply([("delete", cur, row)],
                                    select=max(0, row - 1) if left else None)
        # A line emptied point by point is drawn again from its first click, as
        # an empty line is when it is opened (``draw_empty``).
        items, cur = self._items()
        if (self.draw_empty and self._drawing is None and 0 <= cur < len(items)
                and not any(math.isfinite(p[0]) for p in items[cur])):
            self.start_drawing(new=False)
        self.refresh_selection()
        self._rehover()

    def _keep_blank_row(self, cur, rows_left):
        """The insert that leaves item ``cur`` one blank row when the points taken
        back or cancelled were all its rows: a new item opens with a row to type or
        paste into, and drawing it back to nothing leaves it that way."""
        if rows_left > 0 or self.max_points is not None:
            return []
        nan = float("nan")
        return [("insert", cur, 0, nan, nan)]

    def _watch_window(self):
        """Esc and Enter anywhere in the dialog cancel or finish a drawing, not the
        dialog: watch the dialog's own key events (a key the focused field does
        not use reaches the dialog, which would take Esc as Cancel and Enter as
        OK). Once per window."""
        try:
            win = self.canvas.window()
        except RuntimeError:
            return
        if win is not None and win is not self._view and win is not getattr(
                self, "_window", None):
            win.installEventFilter(self)
            self._window = win

    def _remove_item(self):
        """The selected item taken away whole, through the host's own Remove (one
        change of the dialog's history), when the host has one."""
        remove = getattr(self.host, "vertex_edit_remove_item", None)
        if remove is None:
            return
        self._grab = None
        self.overlay.set_marks()
        remove()
        self.refresh_selection()
        self._rehover()

    def _on_pan_changed(self, panning):
        """The hand turned on or off, or Space pressed or let go: a drag under way
        is dropped (nothing written) and the hover marks follow the mode. Drawing
        stays as it was, and goes on when panning stops."""
        self._press = None
        if panning and self._grab is not None:
            self.cancel_drag()
        self._rehover()
        self.canvas.refresh_cursor()

    def take_back_point(self):
        """Backspace or Delete while drawing: the last point placed goes, and the
        drawing goes on — the rubber band from the point before it, or, with none
        left, waiting for a first click again. Only the drawing's own points are
        taken back; drawing ends only on Enter, a double-click, a click on a
        polygon's first point, or Esc."""
        d = self._drawing
        items, cur = self._items()
        if d is None or cur != d["item"] or not (0 <= cur < len(items)):
            return
        coords = items[cur]
        placed = [r for r in range(d["start"], len(coords))
                  if math.isfinite(coords[r][0])]
        if not placed:
            return
        if self.path and d.get("groups"):
            # A boundary's click placed its corners too: they all go with it, from
            # the end that click extended.
            side, n = d["groups"].pop()
            rows = placed[:n] if side == "front" else placed[-n:]
            left = [k for k in placed if k not in rows]
            ops = [("delete", cur, k) for k in sorted(rows, reverse=True)]
            sel = None
            if left:
                sel = placed[0] if side == "front" else left[-1]
            self.host.vertex_edit_apply(
                ops + self._keep_blank_row(cur, len(coords) - len(rows)), select=sel)
            self._note_drawn()
            self.refresh_selection()
            self._rehover()
            return
        r = placed[-1]
        before = [k for k in range(r) if math.isfinite(coords[k][0])]
        self.host.vertex_edit_apply(
            [("delete", cur, r)] + self._keep_blank_row(cur, len(coords) - 1),
            select=before[-1] if before else None)
        self._note_drawn()
        self.refresh_selection()
        self._rehover()

    def cancel_drag(self):
        """Esc during a drag: the vertex goes back where it was (an inserted one
        is not inserted), nothing written."""
        self._grab = None
        self.overlay.set_marks()
        self.refresh_selection()
        self._rehover()
        self.canvas.refresh_cursor()

    def nudge(self, dx, dy, fast=False):
        """Move the selected vertex (and the vertices at the same point) by
        (dx, dy) grid steps, ten times that with ``fast``. False with nothing to
        move."""
        items, cur = self._items()
        row = self.host.vertex_edit_selected_row()
        if (self._grab is not None or not (0 <= cur < len(items)) or row is None
                or not (0 <= row < len(items[cur])) or self.path):
            # A boundary's point stays on its line, which may run up a side: the
            # arrows keep their meaning of scrolling the view.
            return False
        step = self.grid_step() * (NUDGE_FAST if fast else 1)
        p = items[cur][row]
        members = self._members(items, cur, row, shared=True)
        lo, hi = self._group_bounds(items, members)
        x = _clamp_x(_clean(p[0] + dx * step), lo, hi) if self.order else _clean(p[0] + dx * step)
        y = _clean(p[1] + dy * step)
        line = self._along_line()
        if line is not None:
            # On its line: left and right move it along, and up and down are the
            # view's (the point cannot leave the line).
            if dy:
                return False
            y = _y_on_line(line, x)
            if y is None:
                return True
            y = float(y)
        if (x, y) == tuple(p):
            return True
        ops = [("move", i, r, x, y) for i, r in members]
        self.host.vertex_edit_apply(ops, select=row, merge=("nudge", cur, row))
        self.refresh_selection()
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
        if shared and self.max_points is None and not self.path:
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
    def _host_snap_lines(self):
        """Lines the host draws from its own pending fields, which a point snaps to
        as it does to an edited item (the profile editor's max-depth base):
        ``host.vertex_edit_snap_lines()``, when the host has one, as open polylines
        of (x, y)."""
        fn = getattr(self.host, "vertex_edit_snap_lines", None)
        if fn is None:
            return []
        try:
            lines = fn() or []
        except Exception:
            return []
        out = []
        for ln in lines:
            pts = [p for p in (_finite_xy(c[0], c[1]) for c in ln or ()) if p is not None]
            if pts:
                out.append(pts)
        return out

    def _on_screen(self, pts):
        """The points of ``pts`` inside the part of the plot the viewport shows:
        what a point may line up with. A vertex scrolled out of view is not
        visible, so a guide from it would move the point for no reason on
        screen. (A point or line snap needs its target within the snap reach of
        the pointer, so it is on screen already.)"""
        vp = self.canvas.view.viewport().rect()
        a = self.canvas._viewport_to_data(vp.topLeft(), clip=False)
        b = self.canvas._viewport_to_data(vp.bottomRight(), clip=False)
        if a is None or b is None:
            return pts
        x0, x1 = sorted((a[0], b[0]))
        y0, y1 = sorted((a[1], b[1]))
        return [p for p in pts if x0 <= p[0] <= x1 and y0 <= p[1] <= y1]

    def _snap_point_targets(self, items, moving):
        pts = [c for i, coords in enumerate(items) for r, c in enumerate(coords)
               if (i, r) not in moving]
        pts.extend(self.model_points)
        pts.extend(p for ln in self._host_snap_lines() for p in ln)
        return pts

    def _segment_array(self, items, moving):
        """Every segment a point may snap onto: each edited item's (those meeting a
        moving vertex left out, since they move with it), the host's own pending
        lines' and the other inputs'."""
        rows = []
        for i, coords in enumerate(items):
            if self.kind == "circle":
                break               # a circle's point and center are no line
            for k, a, b in _segments(coords, self.closed):
                n = len(coords)
                if (i, k) in moving or (i, (k + 1) % n) in moving:
                    continue
                rows.append((a[0], a[1], b[0], b[1]))
        for ln in self._host_snap_lines():
            rows.extend((a[0], a[1], b[0], b[1]) for a, b in zip(ln, ln[1:]))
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

    @staticmethod
    def _near_crossing(near, x, y, tol):
        """Where two of the segments ``near`` (:meth:`_near_segments`) cross,
        nearest (x, y) within ``tol``, or None."""
        best, best_d = None, tol
        for i in range(len(near)):
            for j in range(i + 1, len(near)):
                a, b = near[i][2], near[j][2]
                c = _crossing((a[0], a[1]), (a[2], a[3]), (b[0], b[1]), (b[2], b[3]))
                if c is not None:
                    d = math.hypot(c[0] - x, c[1] - y)
                    if d <= best_d:
                        best, best_d = c, d
        return best

    @staticmethod
    def _guide_hit(segs, ax, ay, x, y, tol, ok=None):
        """Where a guide (upright through vertex ``ax``, level through ``ay``)
        crosses one of ``segs`` (pairs of points), nearest (x, y) within ``tol`` and
        passing ``ok``: (point, vertex), or None."""
        best, best_d = None, tol
        for seg in segs:
            for p, v in _guide_crossing(seg, ax, ay):
                d = math.hypot(p[0] - x, p[1] - y)
                if d <= best_d and (ok is None or ok(p)):
                    best, best_d = (p, v), d
        return best

    def _free_coord(self, v, px):
        """A coordinate the pointer sets beside a guide's: on the grid with Grid
        on, else rounded to the pixel step."""
        if self.snap_grid():
            return round_to(v, self.grid_step())
        return round_to(v, round_step(px))

    def _line_step(self, px):
        """The step a point snapped onto a line is written to along the line: the
        grid step with Grid on, so a click near a grid node on a line lands on it
        (the coordinate along the line is on the grid, the other follows the line),
        else the pixel step."""
        return self.grid_step() if self.snap_grid() else round_step(px)

    def _along_line(self):
        """The polyline every point is kept on (``along``), or None."""
        if self._along is None:
            return None
        try:
            pts = self._along() or []
        except Exception:
            return None
        pts = [p for p in (_finite_xy(c[0], c[1]) for c in pts) if p is not None]
        return pts if len(pts) >= 2 else None

    def _place_along(self, raw, mods, px, items, moving, line):
        """A point kept on ``line``: its nearest point to the pointer. Snapping
        picks the line's own vertex within reach, or a point of another edited item
        lying on the line (a boundary's end where the next begins) (Points), else
        where another line crosses it (Lines), else rounds the coordinate along it
        to the grid step (Grid on) or the pixel step, the other coordinate following
        the line. Option/Alt places it at the pixel step along the line."""
        tol = TOL_PX * px
        x, y = raw
        best = None
        for _k, a, b in _segments(line, self._along_closed):
            foot, d = _project(x, y, a, b)
            if best is None or d < best[0]:
                best = (d, foot, a, b)
        _d, foot, a, b = best
        if not (mods & Qt.AltModifier):
            if self.snap_points():
                k = _nearest(line, foot[0], foot[1], tol)
                if k is not None:
                    return line[k], "point", []
                on_line = []
                for i, coords in enumerate(items):
                    for r, c in enumerate(coords):
                        if ((i, r) in moving or not math.isfinite(c[0])
                                or math.hypot(c[0] - foot[0], c[1] - foot[1]) > tol):
                            continue
                        if min(_project(c[0], c[1], p, q)[1]
                               for _k, p, q in _segments(line, self._along_closed)) <= 0.5 * px:
                            on_line.append(c)
                k = _nearest(on_line, foot[0], foot[1], tol)
                if k is not None:
                    return on_line[k], "point", []
            if self.snap_lines():
                segs = self._segment_array(items, moving)
                for _d2, _f, sg in self._near_segments(segs, foot[0], foot[1], tol):
                    c = _crossing(a, b, (sg[0], sg[1]), (sg[2], sg[3]))
                    if c is not None and math.hypot(c[0] - foot[0], c[1] - foot[1]) <= tol:
                        return c, "line", []
            return _on_segment(foot, a, b, self._line_step(px)), "line", []
        return _on_segment(foot, a, b, round_step(px)), None, []

    def _place(self, raw, mods, px, items, moving=(), bounds=(None, None), edge=None):
        """Where a point placed at ``raw`` lands, the snap that put it there, and
        the alignment guides to draw: [(vertex, point)]."""
        line = self._along_line()
        if line is not None:
            where, snap, srcs = self._place_along(raw, mods, px, items, set(moving), line)
            return (float(where[0]), float(where[1])), snap, []
        where, snap, srcs = self._place_raw(raw, mods, px, items, moving, bounds, edge)
        # Plain floats: a line snap is computed on numpy arrays, and its scalars
        # must not reach the table or the model as numpy types.
        where = (float(where[0]), float(where[1]))
        return where, snap, [((float(v[0]), float(v[1])), where) for v in srcs]

    def _place_raw(self, raw, mods, px, items, moving=(), bounds=(None, None),
                   edge=None):
        """Where a point placed at pointer position ``raw`` lands, the snap that
        put it there ("point" | "align" | "line" | "edge" | "grid" | None), and the
        vertices it is lined up with (where its guides start). Snaps are tried in
        priority order — a vertex; then the lines: where two cross, where a guide
        crosses one, the nearest point on one (``edge``, when inserting on one of
        the item's own edges, stands in for the lines: the point goes on it, where
        another input's line or a guide crosses it if one is in reach); then lined
        up with a vertex (Points on); then the grid — and one that would put the
        point outside the line's x range is passed over. Option/Alt, or no snap,
        places the pointer itself rounded to the pixel."""
        tol = TOL_PX * px
        lo, hi = bounds
        moving = set(moving)
        x, y = raw

        def ok(p):
            return not self.order or _in_range(p[0], lo, hi)

        if not (mods & Qt.AltModifier):
            ax = ay = None
            if self.snap_points():
                pts = self._snap_point_targets(items, moving)
                k = _nearest(pts, x, y, tol)
                if k is not None and ok(pts[k]):
                    return pts[k], "point", []
                ax, ay = _aligned(self._on_screen(pts), x, y, tol)
            if edge is not None:
                a, b = edge

                def inside(p):          # not on the edge's own ends
                    return (math.hypot(p[0] - a[0], p[1] - a[1]) > 0
                            and math.hypot(p[0] - b[0], p[1] - b[1]) > 0)

                foot, _d = _project(x, y, a, b)
                if self.snap_lines():
                    segs = self._segment_array(items, moving)
                    for _d2, _f, s in self._near_segments(segs, x, y, tol):
                        c = _crossing(a, b, (s[0], s[1]), (s[2], s[3]))
                        if c is not None and math.hypot(c[0] - x, c[1] - y) <= tol \
                                and inside(c):
                            return c, "line", []
                hit = self._guide_hit([(a, b)], ax, ay, x, y, tol, inside)
                if hit is not None:
                    return hit[0], "align", [hit[1]]
                return _on_segment(foot, a, b, self._line_step(px)), "edge", []
            if self.snap_lines():
                near = self._near_segments(self._segment_array(items, moving), x, y, tol)
                c = self._near_crossing(near, x, y, tol)
                if c is not None and ok(c):
                    return c, "line", []
                hit = self._guide_hit([((s[0], s[1]), (s[2], s[3])) for _d, _f, s in near],
                                      ax, ay, x, y, tol, ok)
                if hit is not None:
                    return hit[0], "line", [hit[1]]
                if near:
                    s = near[0][2]
                    p = _on_segment(near[0][1], (s[0], s[1]), (s[2], s[3]),
                                    self._line_step(px))
                    if ok(p):
                        return p, "line", []
            if ax is not None or ay is not None:
                if ax is not None and ax == ay:
                    p, kind, srcs = ax, "point", []    # lined up both ways with one
                else:
                    p = (ax[0] if ax is not None else self._free_coord(x, px),
                         ay[1] if ay is not None else self._free_coord(y, px))
                    kind, srcs = "align", [v for v in (ax, ay) if v is not None]
                if ok(p):
                    return p, kind, srcs
            if self.snap_grid():
                g = self.grid_step()
                p = (round_to(x, g), round_to(y, g))
                if ok(p):
                    return p, "grid", []
        step = round_step(px)
        fx, fy = round_to(x, step), round_to(y, step)
        if self.order:
            fx = _clamp_x(fx, lo, hi)
        return (fx, fy), None, []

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

    def _edge_plan(self, vp, mods):
        """The "+" on an edge of the selected item under ``vp``: {"a", "b", "at",
        "where", "snap", "ops", "bounds"} for a point inserted where the pointer is
        on that edge (after snapping), or None when no edge is in reach."""
        items, cur = self._items()
        if (self.max_points is not None or self.path or not (0 <= cur < len(items))
                or len(items[cur]) < 2):
            return None
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None
        coords = items[cur]
        seg, seg_d = None, TOL_PX * px
        for s, a, b in _segments(coords, self.closed):
            _foot, d = _project(raw[0], raw[1], a, b)
            if d <= seg_d:
                seg, seg_d = (s, a, b), d
        if seg is None:
            return None
        s, a, b = seg
        n = len(coords)
        bounds = _x_bounds(coords, s, (s + 1) % n, _direction(coords, self.order))
        where, snap, guides = self._place(raw, mods, px, items, edge=(a, b),
                                          bounds=bounds)
        return {"a": a, "b": b, "at": s + 1, "where": where, "snap": snap,
                "guides": guides, "bounds": bounds,
                "ops": self._insert_ops(items, cur, s + 1, a, b, where)}

    def _insert_ops(self, items, cur, at, a, b, where):
        """The insert of ``where`` at row ``at`` of the selected item, and into the
        same edge of every other edited item that shares edge a-b, so a boundary two
        zones share stays shared."""
        return ([("insert", cur, at, where[0], where[1])]
                + self._shared_edge_inserts(items, cur, a, b, where))

    def _end_plan(self, vp, mods, append=False):
        """A point placed after the selected vertex (``append``: after the last, as
        while drawing) at ``vp``: {"at", "where", "snap", "prev", "next", "ops"}, or
        None with no active item or no plot."""
        if self.path:
            return self._path_plan(vp, mods, append)
        items, cur = self._items()
        if not (0 <= cur < len(items)):
            return None
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None
        coords = items[cur]
        n = len(coords)
        r = self.host.vertex_edit_selected_row()
        at = n if append or r is None or not (0 <= r < n) else r + 1
        fill = None
        if append:
            # A blank row after the last point (the one a new item opens with, or
            # one added to type into) takes the point rather than a new row.
            real = [k for k in range(n) if math.isfinite(coords[k][0])]
            fill = next((k for k in range(real[-1] + 1 if real else 0, n)
                         if not math.isfinite(coords[k][0])), None)
            if fill is not None:
                at = fill
        # The neighbors are the nearest real points on either side: a blank row
        # (one added to type into) is no point, so it anchors nothing.
        before = next((k for k in range(at - 1, -1, -1)
                       if math.isfinite(coords[k][0])), -1)
        after = next((k for k in range(at, n) if math.isfinite(coords[k][0])), n)
        # Past the last point the bounds are one-sided: a line with an ordering
        # rule keeps its direction, so a new end is held beyond the old one.
        bounds = _x_bounds(coords, before, after, _direction(coords, self.order))
        prev = coords[before] if before >= 0 else None
        if mods & Qt.ShiftModifier and prev is not None:
            where, snap, guides = self._place_locked(raw, prev, mods, px, items, bounds)
        else:
            where, snap, guides = self._place(raw, mods, px, items, bounds=bounds)
        real = [c for c in coords if math.isfinite(c[0])]
        nxt = (coords[after] if after < n
               else real[0] if self.closed and len(real) >= 2 else None)
        op = ("move" if fill is not None else "insert", cur, at, where[0], where[1])
        return {"at": at, "where": where, "snap": snap, "prev": prev, "next": nxt,
                "guides": guides,
                "locked": bool(mods & Qt.ShiftModifier and prev is not None),
                "ops": [op]}

    def _path_plan(self, vp, mods, append=False):
        """A click on a boundary drawn along its line (``kind`` "path"): the point
        where the pointer is on the line, with the line's corners between the
        boundary's end and it before it. Round a ring the boundary grows from its
        last point the shorter way (while drawing, or Cmd-click with any point but
        the first selected) or from its first (Cmd-click with the first selected);
        along an open line it grows from whichever end the click is beyond, so the
        points keep the line's order, and a click between its ends adds nothing.
        {"at" (the row selected after), "where", "snap", "prev" (the end it grows
        from), "next": None, "trace" (the rubber band: the end, the corners, the
        point), "side" ("front" | "end"), "guides": [], "ops"}, or None with no
        active item or no plot."""
        items, cur = self._items()
        if not (0 <= cur < len(items)):
            return None
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None
        coords = items[cur]
        line = self._along_line()
        where, snap, _guides = self._place(raw, mods, px, items)
        real = [k for k, c in enumerate(coords)
                if math.isfinite(c[0]) and math.isfinite(c[1])]
        plan = {"where": where, "snap": snap, "prev": None, "next": None,
                "trace": None, "guides": [], "locked": False, "side": "end",
                "at": len(coords), "ops": []}
        if not real:
            # The item's first point: into its blank row, when it has one.
            blank = next((k for k, c in enumerate(coords)
                          if not math.isfinite(c[0])), None)
            if blank is not None:
                plan.update(at=blank, ops=[("move", cur, blank, where[0], where[1])])
            else:
                plan["ops"] = [("insert", cur, len(coords), where[0], where[1])]
            return plan
        closed = self._along_closed
        tol = self._same_tol()
        if line is not None and not closed:
            s = _arc_position(line, False, where)
            s0 = _arc_position(line, False, coords[real[0]])
            s1 = _arc_position(line, False, coords[real[-1]])
            lo, hi = sorted((s0, s1))
            if lo - tol <= s <= hi + tol:
                return plan                # between its ends: no point
            # The end the click is beyond: the one nearer it along the line.
            front = (s0 <= s1) if s < lo else (s0 > s1)
        else:
            r = self.host.vertex_edit_selected_row()
            front = not append and len(real) > 1 and r == real[0]
        end = coords[real[0]] if front else coords[real[-1]]
        if math.hypot(where[0] - end[0], where[1] - end[1]) <= tol:
            return plan                    # never the same point twice
        corners = []
        if line is not None:
            a, b = (where, end) if front else (end, where)
            corners = path_corners(line, closed, a, b, way="short", tol=tol)
        if front:
            at = real[0]
            pts = [where] + corners
            select = at
            trace = [end] + corners[::-1] + [where]
        else:
            at = real[-1] + 1
            pts = corners + [where]
            select = at + len(corners)
            trace = [end] + corners + [where]
        plan.update(at=select, prev=end, trace=trace, side="front" if front else "end",
                    ops=[("insert", cur, at + k, float(p[0]), float(p[1]))
                         for k, p in enumerate(pts)])
        return plan

    def _place_locked(self, raw, prev, mods, px, items, bounds, moving=()):
        """Shift while drawing or extending: the point on the line from ``prev`` at
        the nearest 15 degrees to the pointer's direction, as far along it as the
        pointer is (its projection). The step's longer leg is rounded to the pixel
        step and the other follows the exact angle, so a 0, 45 or 90 degree step
        from a round point lands on round numbers. Where that line
        crosses another input's line within the snap radius of the pointer, the
        point is the crossing (Lines snapping on, Option not held); else, where it
        crosses a vertex's guide (the point takes that vertex's x or y: Points on).
        A line's ordering rule (its x range) still applies on top. Returns (point,
        snap, guides) as :meth:`_place` does."""
        u = locked_direction(raw[0] - prev[0], raw[1] - prev[1])
        tol = TOL_PX * px
        where, snap, srcs = None, None, []
        if self.snap_lines() and not (mods & Qt.AltModifier):
            segs = self._segment_array(items, set(moving))
            best = None
            for _d, _f, sg in self._near_segments(segs, raw[0], raw[1], tol):
                hit = _line_crossing(prev, u, (sg[0], sg[1]), (sg[2], sg[3]))
                if hit is None or hit[1] <= 0:
                    continue
                d = math.hypot(hit[0][0] - raw[0], hit[0][1] - raw[1])
                if d <= tol and (best is None or d < best[0]):
                    best = (d, hit[0])
            if best is not None:
                where, snap = best[1], "line"
        if where is None and self.snap_points() and not (mods & Qt.AltModifier):
            best = None
            for v in self._on_screen(self._snap_point_targets(items, set(moving))):
                cands = []
                if u[0] != 0.0:                 # the locked line at x = the vertex's
                    s_ = (v[0] - prev[0]) / u[0]
                    cands.append((s_, (v[0], prev[1] if u[1] == 0.0
                                       else prev[1] + s_ * u[1])))
                if u[1] != 0.0:                 # ... and at y = the vertex's
                    s_ = (v[1] - prev[1]) / u[1]
                    cands.append((s_, (prev[0] if u[0] == 0.0
                                       else prev[0] + s_ * u[0], v[1])))
                for s_, p in cands:
                    if s_ <= 0:
                        continue
                    d = math.hypot(p[0] - raw[0], p[1] - raw[1])
                    if d <= tol and (best is None or d < best[0]):
                        best = (d, p, v)
            if best is not None:
                _d, where, v = best
                on_it = math.hypot(where[0] - v[0], where[1] - v[1]) == 0
                snap, srcs = ("point", []) if on_it else ("align", [v])
        if where is None:
            t = (raw[0] - prev[0]) * u[0] + (raw[1] - prev[1]) * u[1]
            step = round_step(px)
            if abs(u[0]) >= abs(u[1]):          # mostly across: x is the round one
                dx = round_to(t * u[0], step)
                dy = dx * (u[1] / u[0]) if u[1] else 0.0
                where = (_clean(prev[0] + dx), prev[1] + dy)
            else:                               # mostly up or down: y is round
                dy = round_to(t * u[1], step)
                dx = dy * (u[0] / u[1]) if u[0] else 0.0
                where = (prev[0] + dx, _clean(prev[1] + dy))
            if abs(abs(u[0]) - abs(u[1])) < 1e-12:   # 45 degrees: both legs round
                where = (_clean(where[0]), _clean(where[1]))
        if self.order:
            where = (_clamp_x(where[0], *bounds), where[1])
        where = (float(where[0]), float(where[1]))
        return where, snap, [((float(v[0]), float(v[1])), where) for v in srcs]

    def _closes_drawing(self, vp):
        """True when ``vp`` is on the first point of a polygon being drawn that
        has three or more: a click there finishes it (the ring closes by itself, so
        the first point is not placed again)."""
        if self._drawing is None or not self.closed:
            return False
        items, cur = self._items()
        if not (0 <= cur < len(items)) or len(items[cur]) < 3:
            return False
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return False
        p = items[cur][0]
        return math.hypot(p[0] - raw[0], p[1] - raw[1]) <= TOL_PX * px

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

    # --- the coordinate box --------------------------------------------------
    def _show(self, xy, step=None, exact=False, kind=None, extra=None):
        """The coordinate box: the point ``xy`` (exact, or rounded to ``step``) and
        the marker of the snap ``kind`` that placed it; hidden for None. ``extra``
        is a second line under the numbers (a segment's length and angle). The box
        keeps clear of the pointer and of the point itself."""
        if xy is None:
            self.canvas.hide_coords()
            return
        from .editors import _display_number
        if not step:
            fx, fy = _display_number(float(xy[0])), _display_number(float(xy[1]))
        else:
            # To the pixel step's places; an exact value that is not a multiple of
            # the step (a snapped crossing, a locked step's off-axis leg) in full.
            places = max(0, -int(math.floor(math.log10(step) + 1e-9)))

            def fmt(v):
                v = float(v)
                if exact and round_to(v, step) != v:
                    return _display_number(v)
                return f"{v:.{places}f}"
            fx, fy = fmt(xy[0]), fmt(xy[1])
        self.canvas.show_coords(fx, fy, kind,
                                avoid=(self._last_vp, self.canvas.data_to_viewport(*xy)),
                                extra=extra)

    # --- hover ---------------------------------------------------------------
    def _kept(self):
        """A dropped vertex's marks, kept over the old picture until the preview
        has been redrawn with the edit in it."""
        if self._pending_fn is None:
            return {}
        return self.overlay.drag_marks()

    def _rehover(self):
        """Redraw the hover marks for where the pointer last was (after a snap,
        drawing or modifier change, which the pointer has not moved to report)."""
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
        self._last_vp = vp
        keep = self._kept()
        was = self._hover_cursor
        self._hover_cursor = None
        px = self._pixel(vp)
        if self.canvas.pan_mode():
            # Panning: no editing marks, but the box still reads the pointer.
            self.overlay.set_marks(**keep)
            raw = self._data(vp) if self._on_axes(vp) else None
            step = round_step(px) if px else None
            self._show(None if raw is None or not step else
                       (round_to(raw[0], step), round_to(raw[1], step)), step)
        elif self.canvas.zoom_box_active() or not self._on_axes(vp):
            self.overlay.set_marks(**keep)
            self._show(None)
        elif self._drawing is not None:
            if self._closes_drawing(vp):
                items, cur = self._items()
                self.overlay.set_marks(ring=items[cur][0], **keep)
                self._show(items[cur][0], exact=True)
            else:
                plan = self._end_plan(vp, mods, append=True)
                self._show_end_plan(plan, px, keep, tracing=True)
        else:
            row = self._own_vertex(vp)
            edge = self._edge_plan(vp, mods) if row is None else None
            body = self._body_hit(vp) if row is None else None
            if row is not None:
                items, cur = self._items()
                xy = items[cur][row]
                self.overlay.set_marks(ring=xy, **keep)
                self._show(xy, exact=True)
                # A boundary's corner between its ends is selected, not moved.
                if not self.path or self._path_end(items[cur], row):
                    self._hover_cursor = Qt.SizeAllCursor
            elif edge is not None:
                # The edge lit, and the "+" where a click would put the point.
                self.overlay.set_marks(edge=(edge["a"], edge["b"]),
                                       plus=(edge["where"], edge["snap"]),
                                       guides=edge["guides"], **keep)
                self._show(edge["where"], round_step(px), exact=True,
                           kind=edge["snap"] or "free")
                self._hover_cursor = Qt.CrossCursor
            elif body is not None:
                # A segment's middle: it lights, and a drag moves it whole.
                self.overlay.set_marks(edge=body["origin"], **keep)
                raw = self._data(vp)
                step = round_step(px)
                self._show(None if raw is None else
                           (round_to(raw[0], step), round_to(raw[1], step)), step)
                self._hover_cursor = Qt.SizeAllCursor
            elif mods & Qt.ControlModifier and self.max_points is None:
                plan = self._end_plan(vp, mods)
                self._show_end_plan(plan, px, keep, tracing=False)
                if plan is not None:
                    self._hover_cursor = Qt.CrossCursor
            else:
                self.overlay.set_marks(**keep)
                raw = self._data(vp)
                step = round_step(px)
                self._show(None if raw is None else
                           (round_to(raw[0], step), round_to(raw[1], step)), step)
        if was != self._hover_cursor:
            self.canvas.refresh_cursor()

    def _show_end_plan(self, plan, px, keep, tracing):
        """The rubber band for a point placed at an end or after the selected
        vertex: solid from the last point while drawing, dashed where the point
        would go between two others; a dashed closing line back to the first point
        for a polygon."""
        if plan is None:
            self.overlay.set_marks(**keep)
            self._show(None)
            return
        where = plan["where"]
        if self.kind == "circle" and plan["prev"] is not None:
            # The circle the click would make, grown from the center: its failure
            # arc and a dashed radius, R and its Option in the box.
            center = plan["prev"]
            size = self._circle_size(center, where, plan["snap"])
            if size is not None and size[0] == "depth":
                arc, radius, r = self._circle_shape(
                    center, {"option": "depth", "depth": size[1]})
            else:
                arc, radius, r = self._circle_shape(
                    center, {"option": "intercept"}, edge=where)
            # A circle that cuts the ground nowhere usable (off the model's end, or
            # wholly in or above it) has no slip surface: red, and not placed.
            no_slip = self._circle_arc is not None and arc is None
            rubber = ([(ln, True) for ln in self._circle_outline(center, r)]
                      + [(ln, d) for ln, d in ((arc, False), (radius, True)) if ln])
            self.overlay.set_marks(snap=(plan["snap"] or "free", where), rubber=rubber,
                                   guides=plan["guides"], bad=size is None or no_slip,
                                   **keep)
            label = None if size is None else ("no slip surface" if no_slip else size[0])
            self._show(where, round_step(px),
                       exact=plan["snap"] is not None or plan.get("locked", False),
                       kind=plan["snap"],
                       extra=circle_readout(r if size is not None else None,
                                            round_step(px), label))
            return
        rubber = []
        if plan.get("trace"):
            rubber.append((plan["trace"], not tracing))    # along the line
        elif plan["prev"] is not None:
            rubber.append(([plan["prev"], where], not tracing))
        if plan["next"] is not None:
            rubber.append(([where, plan["next"]], True))
        self.overlay.set_marks(snap=(plan["snap"] or "free", where), rubber=rubber,
                               guides=plan["guides"], **keep)
        extra = None
        if self.kind == "segment" and plan["prev"] is not None:
            extra = segment_readout(plan["prev"], where, round_step(px))
        # A locked step's point is shown as placed (its off-axis leg follows the
        # exact angle, so it need not be a round number).
        self._show(where, round_step(px),
                   exact=plan["snap"] is not None or plan.get("locked", False),
                   kind=plan["snap"], extra=extra)

    def _leave(self):
        self._hover_vp = None
        if self._grab is None:
            self.overlay.set_marks(**self._kept())
            self._show(None)
        if self._hover_cursor is not None:
            self._hover_cursor = None
            self.canvas.refresh_cursor()

    def _cursor(self):
        if self._grab is not None and self._grab["dragging"]:
            return Qt.SizeAllCursor
        if self._drawing is not None:
            return Qt.CrossCursor
        return self._hover_cursor

    # --- drag ----------------------------------------------------------------
    def _drag_place(self, vp, mods):
        """Where the grabbed vertex goes for pointer ``vp``: (point, snap, the
        vertices moving with it, items, alignment guides)."""
        items, cur = self._items()
        row = self._grab["row"]
        if not (0 <= cur < len(items)) or not (0 <= row < len(items[cur])):
            return None, None, [], items, []
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None, None, [], items, []
        members = self._members(items, cur, row, shared=not (mods & Qt.ShiftModifier))
        other = self._other_end(items[cur], row)
        if mods & Qt.ShiftModifier and other is not None:
            where, snap, guides = self._place_locked(raw, other, mods, px, items,
                                                     (None, None), moving=members)
        else:
            where, snap, guides = self._place(raw, mods, px, items, moving=members,
                                              bounds=self._group_bounds(items, members))
        self._grab["step"] = round_step(px)
        return where, snap, members, items, guides

    @staticmethod
    def _path_end(coords, row):
        """True when row ``row`` is the first or last point of ``coords``."""
        real = [k for k, c in enumerate(coords) if math.isfinite(c[0])]
        return bool(real) and row in (real[0], real[-1])

    def _path_drag_start(self, items, cur, row):
        """The slide of a boundary's end ``row``: its anchor and direction
        (:func:`path_drag_rows`), with the anchor's place along the line, or None
        for a point that is not an end (or no line)."""
        line = self._along_line()
        if line is None:
            return None
        info = path_drag_rows(items[cur], row, line, self._along_closed,
                              tol=self._same_tol())
        if info is None:
            return None
        if info["anchor"] is not None:
            a = items[cur][info["anchor"]]
            info["s_a"] = _arc_position(line, self._along_closed, a)
            info["total"] = _line_length(line, self._along_closed)
            info["last"] = self._path_along(info, items[cur][row], line)
        info["corners"] = None
        return info

    def _path_along(self, info, p, line):
        """How far along the line from the anchor point ``p`` is, the way the
        boundary runs from it (round a ring, 0 to the ring's length)."""
        s = _arc_position(line, self._along_closed, p)
        if self._along_closed:
            total = info["total"]
            return ((s - info["s_a"]) % total if info["forward"]
                    else (info["s_a"] - s) % total)
        return s - info["s_a"] if info["forward"] else info["s_a"] - s

    def _update_path_drag(self, vp, mods):
        """A boundary's end slid along its line: the corners between it and its
        anchor follow it (recomputed the way the boundary runs). The end stops
        short of its anchor: a place on the anchor's far side (or round a ring,
        a jump across it) is passed over and the end stays where it last was."""
        grab = self._grab
        info = grab["path"]
        items, cur = self._items()
        raw, px = self._data(vp), self._pixel(vp)
        line = self._along_line()
        if raw is None or px is None or line is None or not (0 <= cur < len(items)):
            return
        row = grab["row"]
        where, snap, _guides = self._place(raw, mods, px, items, moving=[(cur, row)])
        anchor = info["anchor"]
        if anchor is not None:
            s = self._path_along(info, where, line)
            tol = self._same_tol()
            ok = s > tol
            if self._along_closed:
                ok = (ok and s < info["total"] - tol
                      and abs(s - info["last"]) <= 0.5 * info["total"])
            if not ok:
                return                   # stays where it last was
            info["last"] = s
            a = items[cur][anchor]
            info["corners"] = path_corners(line, self._along_closed, a, where,
                                           way="forward" if info["forward"] else "back",
                                           tol=tol)
            trace = [a] + info["corners"] + [where]
        else:
            trace = []
        grab["place"] = where
        self.overlay.set_marks(snap=(snap, where) if snap else None, dot=where,
                               lines=[trace] if trace else [])
        self.refresh_selection()
        self._show(where, round_step(px), exact=snap is not None, kind=snap)

    def _path_drag_ops(self, grab, cur, coords):
        """The writes of a slid end: the end moved (so its other columns stay its
        own), the corners between it and its anchor that it no longer passes out,
        and the ones it now passes in. A corner it still passes is kept, with
        whatever else its row holds (a load's stress typed there). Returns (ops, the
        end's row after them)."""
        info, row, where = grab["path"], grab["row"], grab["place"]
        anchor = info["anchor"]
        move = ("move", cur, row, float(where[0]), float(where[1]))
        if anchor is None:
            return [move], row
        corners = info["corners"] or []
        tol = self._same_tol()
        # The rows between the anchor and the end, in order going out from the
        # anchor, as the new corners are; both follow the line from the anchor, so
        # what they share is a run at the anchor's side.
        old = (list(range(anchor - 1, row, -1)) if row < anchor
               else list(range(anchor + 1, row)))
        keep = 0
        while (keep < min(len(old), len(corners))
               and math.hypot(coords[old[keep]][0] - corners[keep][0],
                              coords[old[keep]][1] - corners[keep][1]) <= tol):
            keep += 1
        gone, new = old[keep:], corners[keep:]
        ops = [("delete", cur, k) for k in sorted(gone, reverse=True)]
        if row < anchor:
            # The end is first: it keeps its row; the new corners go after it, the
            # one nearest the end first.
            ops.append(move)
            ops += [("insert", cur, row + 1 + k, float(p[0]), float(p[1]))
                    for k, p in enumerate(new[::-1])]
            return ops, row
        end = row - len(gone)
        ops.append(("move", cur, end, float(where[0]), float(where[1])))
        ops += [("insert", cur, end + k, float(p[0]), float(p[1]))
                for k, p in enumerate(new)]
        return ops, end + len(new)

    # --- circles ---------------------------------------------------------------
    def _circle_info(self, cur=None):
        """The host's account of circle ``cur`` (the active one by default):
        {"option", "center", "edge", "depth", "r"}, or {}."""
        get = getattr(self.host, "vertex_edit_circle", None)
        if get is None:
            return {}
        if cur is None:
            _items, cur = self._items()
        return get(cur) or {}

    def _circle_shape(self, center, info, edge=None):
        """The circle centered at ``center`` with the size ``info``'s Option keeps
        (through ``edge`` for an Intercept circle, tangent to the depth line for a
        Depth one, the radius for a Radius one): (its failure arc on the section or
        None, the radius line, the radius). The radius is None for no circle: a
        center at or below the depth line, or on the point it passes through."""
        opt = info.get("option") or "intercept"
        depth, r0 = info.get("depth"), info.get("r")
        if opt == "depth" and depth is not None:
            r, foot = center[1] - depth, (center[0], depth)
        elif opt == "radius" and r0 is not None:
            r, foot = r0, (center[0], center[1] - r0)
        else:
            e = edge if edge is not None else info.get("edge")
            if e is None:
                return None, None, None
            r, foot = math.hypot(center[0] - e[0], center[1] - e[1]), tuple(e)
        if not (r > self._same_tol()):
            return None, None, None
        arc = None
        if self._circle_arc is not None:
            try:
                arc = self._circle_arc(float(center[0]), float(center[1]), float(r))
            except Exception:
                arc = None
        return (list(arc) if arc else None), [tuple(center), foot], float(r)

    def _circle_outline(self, center, r, n=240):
        """The whole circle as polylines inside the plot (an arc that leaves the
        axes is cut there, so it never draws over the tick labels): shown the whole
        time a circle is placed or dragged, whether or not it makes a slip surface."""
        if r is None or not r > 0:
            return []
        try:
            ax = self.canvas._main_axes()
            (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
        except Exception:
            return []
        x0, x1 = min(x0, x1), max(x0, x1)
        y0, y1 = min(y0, y1), max(y0, y1)
        runs, run = [], []
        for k in range(n + 1):
            t = 2 * math.pi * k / n
            q = (center[0] + r * math.cos(t), center[1] + r * math.sin(t))
            if x0 <= q[0] <= x1 and y0 <= q[1] <= y1:
                run.append(q)
            else:
                if len(run) >= 2:
                    runs.append(run)
                run = []
        if len(run) >= 2:
            runs.append(run)
        if len(runs) >= 2 and runs[0][0] == runs[-1][-1]:
            runs[0] = runs.pop() + runs[0][1:]      # joined across the start angle
        return runs

    def _circle_size(self, center, p, snap):
        """The size a circle centered at ``center`` gets from a click at ``p`` that
        snapped to ``snap`` (Norm 1045a): ("intercept", x, y) on a point — a vertex,
        or where lines cross; ("depth", y, None) on a horizontal line, tangent to
        it; ("radius", r, None) anywhere else. None for no circle: the click on the
        center, or a depth line at or above it."""
        tol = self._same_tol()
        x, y = float(p[0]), float(p[1])
        mode = "radius"
        level = None
        if snap == "point":
            mode = "intercept"
        elif snap == "line" and len(self.model_segs):
            through = [sg for sg in self.model_segs
                       if _project(x, y, (sg[0], sg[1]), (sg[2], sg[3]))[1] <= tol]
            on_vertex = any(math.hypot(x - sg[0], y - sg[1]) <= tol
                            or math.hypot(x - sg[2], y - sg[3]) <= tol for sg in through)
            flat = [sg for sg in through if abs(sg[1] - sg[3]) <= tol]
            if on_vertex or (len(through) >= 2 and len(flat) < len(through)):
                mode = "intercept"           # a vertex, or where lines cross
            elif through and len(flat) == len(through):
                mode, level = "depth", float(flat[0][1])
        floor = self._circle_floor
        if floor is not None and center[1] - floor <= tol:
            return None                      # a center on or below the bottom
        if mode == "depth":
            return ("depth", level, None) if center[1] - level > tol else None
        r = math.hypot(x - center[0], y - center[1])
        if not r > tol:
            return None
        if floor is not None and center[1] - r < floor:
            # Below the model's bottom: held tangent to it (Norm).
            return ("depth", float(floor), None)
        return ("intercept", x, y) if mode == "intercept" else ("radius", float(r), None)

    def _sized_arc(self, center, size, where):
        """True when the circle ``size`` gives (see :meth:`_circle_size`) makes a
        slip surface, or when there is no section to tell (no ``circle_arc``)."""
        if self._circle_arc is None:
            return True
        if size[0] == "depth":
            arc = self._circle_shape(center, {"option": "depth", "depth": size[1]})[0]
        else:
            arc = self._circle_shape(center, {"option": "intercept"}, edge=where)[0]
        return arc is not None

    @staticmethod
    def _circle_sized(info):
        """True when the host's circle has a center and the size its Option
        names."""
        if not info or info.get("center") is None:
            return False
        opt = info.get("option")
        return ((opt == "intercept" and info.get("edge") is not None)
                or (opt == "depth" and info.get("depth") is not None)
                or (opt == "radius" and info.get("r") is not None))

    def _other_end(self, coords, row):
        """A segment's other end from row ``row``, or None (not a segment, or the
        other end not placed)."""
        if self.kind != "segment" or len(coords) != 2 or row not in (0, 1):
            return None
        p = coords[1 - row]
        return p if math.isfinite(p[0]) and math.isfinite(p[1]) else None

    def _body_hit(self, vp):
        """A press or hover on the selected segment's middle (within the pick radius
        of it, not on an end): {"origin": (end 0, end 1), "anchor": the end nearer
        the pointer, "start": the pointer}, or None."""
        if self.kind != "segment":
            return None
        items, cur = self._items()
        if not (0 <= cur < len(items)) or len(items[cur]) != 2:
            return None
        a, b = items[cur]
        if not all(math.isfinite(v) for v in (*a, *b)):
            return None
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None:
            return None
        _foot, d = _project(raw[0], raw[1], a, b)
        if d > TOL_PX * px:
            return None
        da = math.hypot(raw[0] - a[0], raw[1] - a[1])
        db = math.hypot(raw[0] - b[0], raw[1] - b[1])
        return {"origin": (a, b), "anchor": 0 if da <= db else 1,
                "start": (raw[0], raw[1])}

    def _update_body_drag(self, vp, mods):
        """The selected segment moved whole: the end nearer the press goes where
        the pointer has taken it, snapped as a dragged point is, and the other end
        keeps its offset, so the length and angle stay."""
        body = self._grab["body"]
        items, cur = self._items()
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None or not (0 <= cur < len(items)):
            return
        k = body["anchor"]
        ends = body["origin"]
        o = ends[k]
        cand = (o[0] + raw[0] - body["start"][0], o[1] + raw[1] - body["start"][1])
        where, snap, guides = self._place(cand, mods, px, items,
                                          moving=[(cur, 0), (cur, 1)])
        dx, dy = where[0] - o[0], where[1] - o[1]
        moved = [(float(_clean(p[0] + dx)), float(_clean(p[1] + dy))) for p in ends]
        moved[k] = where
        self._grab["place"] = where
        self._grab["ends"] = moved
        self.overlay.set_marks(snap=(snap, where) if snap else None, dot=where,
                               lines=[[moved[0], moved[1]]], guides=guides)
        self.refresh_selection()
        self._show(where, round_step(px), exact=snap is not None, kind=snap)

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
            nbrs = [q for q in nbrs if math.isfinite(q[0])]    # blank rows: no point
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
        if self._grab.get("insert") is not None:
            return self._update_insert_drag(vp, mods)
        if self._grab.get("body") is not None:
            return self._update_body_drag(vp, mods)
        if self._grab.get("path") is not None:
            return self._update_path_drag(vp, mods)
        where, snap, members, items, guides = self._drag_place(vp, mods)
        if where is None:
            return
        self._grab["place"] = where
        self._grab["members"] = members
        if self.kind == "circle":
            _items, cur = self._items()
            pts = items[cur] if 0 <= cur < len(items) else []
            row = self._grab["row"]
            if row == len(pts) - 1:          # the center (the last point)
                center, edge = where, (pts[0] if len(pts) == 2 else None)
            else:                            # the point it passes through
                center, edge = pts[-1], where
            arc, radius, r = self._circle_shape(center, self._circle_info(), edge=edge)
            floor = self._circle_floor
            if r is not None and floor is not None and center[1] - r < floor - 1e-9:
                r = None                     # below the model's bottom: no circle
            no_slip = r is not None and self._circle_arc is not None and arc is None
            self._grab["bad"] = r is None or no_slip
            self.overlay.set_marks(snap=(snap, where) if snap else None, dot=where,
                                   lines=[ln for ln in (arc,) if ln],
                                   rubber=[(ln, True) for ln in
                                           self._circle_outline(center, r)]
                                   + ([(radius, True)] if radius else []),
                                   bad=r is None or no_slip, guides=guides)
            self.refresh_selection()
            self._show(where, self._grab.get("step"), exact=snap is not None,
                       kind=snap, extra=circle_readout(
                           r, self._grab.get("step"),
                           "no slip surface" if no_slip else None))
            return
        self.overlay.set_marks(snap=(snap, where) if snap else None, dot=where,
                               lines=self._drag_lines(items, members, where),
                               bad=self._would_cross(items, members, where),
                               guides=guides)
        self.refresh_selection()
        _items, cur = self._items()
        other = (self._other_end(items[cur], self._grab["row"])
                 if 0 <= cur < len(items) else None)
        extra = (segment_readout(other, where, self._grab.get("step"))
                 if other is not None else None)
        self._show(where, self._grab.get("step"), exact=snap is not None, kind=snap,
                   extra=extra)

    def _update_insert_drag(self, vp, mods):
        """A point pulled off an edge with the press that inserted it: it follows
        the pointer (snapping as a drag does), drawn with the two segments it makes
        of the edge, before anything is written."""
        plan = self._grab["insert"]
        items, cur = self._items()
        raw, px = self._data(vp), self._pixel(vp)
        if raw is None or px is None or not (0 <= cur < len(items)):
            return
        where, snap, guides = self._place(raw, mods, px, items, bounds=plan["bounds"])
        self._grab["place"] = where
        a, b = plan["a"], plan["b"]
        bad = False
        if self.closed:
            coords = list(items[cur])
            coords.insert(plan["at"], where)
            bad = ring_crossing(coords) is not None
        self.overlay.set_marks(snap=(snap, where) if snap else None, dot=where,
                               lines=[[a, where, b]], bad=bad, guides=guides)
        self.refresh_selection()
        self._show(where, round_step(px), exact=snap is not None, kind=snap)

    def _commit_drag(self):
        grab, self._grab = self._grab, None
        where = grab.get("place")
        if grab.get("path") is not None:
            items, cur = self._items()
            if (where is None or tuple(where) == tuple(grab["origin"])
                    or not (0 <= cur < len(items))):
                self.overlay.set_marks()
                self.refresh_selection()
                return
            ops, sel = self._path_drag_ops(grab, cur, items[cur])
            self._pending_fn = self.canvas._draw_fn
            self.host.vertex_edit_apply(ops, select=sel)
            self.overlay.set_marks(**self.overlay.drag_marks())
            self.refresh_selection()
            return
        if grab.get("body") is not None:
            ends = grab.get("ends")
            items, cur = self._items()
            if not ends or not (0 <= cur < len(items)) or \
                    [tuple(p) for p in ends] == [tuple(p) for p in grab["body"]["origin"]]:
                self.overlay.set_marks()
                self.refresh_selection()
                return
            self._pending_fn = self.canvas._draw_fn
            self.host.vertex_edit_apply(
                [("move", cur, r, float(ends[r][0]), float(ends[r][1])) for r in (0, 1)],
                select=grab["body"]["anchor"])
            self.overlay.set_marks(**self.overlay.drag_marks())
            self.refresh_selection()
            return
        if grab.get("insert") is not None:
            # One change: the point inserted at the press and moved to the drop.
            plan = grab["insert"]
            items, cur = self._items()
            self._pending_fn = self.canvas._draw_fn
            self.host.vertex_edit_apply(
                self._insert_ops(items, cur, plan["at"], plan["a"], plan["b"], where),
                select=plan["at"])
            self.overlay.set_marks(**self.overlay.drag_marks())
            self.refresh_selection()
            return
        if where is None or tuple(where) == tuple(grab["origin"]) or grab.get("bad"):
            # (A circle dragged to no circle — a center at or below its depth
            # line, or onto the point it passes through — goes back.)
            self.overlay.set_marks()
            self.refresh_selection()
            return
        # The moved geometry stays drawn over the old picture until the preview has
        # been redrawn from the table, so the vertex does not jump back for the
        # debounce and the render.
        self._pending_fn = self.canvas._draw_fn
        ops = [("move", i, r, float(where[0]), float(where[1]))
               for i, r in grab["members"]]
        self.host.vertex_edit_apply(ops, select=grab["row"])
        self.overlay.set_marks(**self.overlay.drag_marks())
        self.refresh_selection()

    # --- placing points --------------------------------------------------------
    def _apply_plan(self, plan):
        if plan is not None and plan["ops"]:
            self.host.vertex_edit_apply(plan["ops"], select=plan["at"])
            self.refresh_selection()

    def _draw_click(self, vp, mods):
        """A click while drawing: the next point at the end, or, on the first
        point of a polygon with three or more, the drawing finished."""
        if self._closes_drawing(vp):
            self.finish_drawing()
            return
        if not self._on_axes(vp):
            return                       # off the plot: no point (and no marker)
        if self._own_vertex(vp) is not None:
            return                       # never the same point twice in a row
        plan = self._end_plan(vp, mods, append=True)
        if self.kind == "circle" and plan is not None and plan["prev"] is not None:
            # The size, from what the second click snapped to (Norm 1045a).
            size = self._circle_size(plan["prev"], plan["where"], plan["snap"])
            if size is None or not self._sized_arc(plan["prev"], size, plan["where"]):
                return                   # no circle there, or one with no slip surface
            plan = dict(plan, ops=[("circle_size", plan["ops"][0][1]) + size])
        self._apply_plan(plan)
        self._note_drawn()
        self._update_tip()
        if self.path and plan is not None and plan["ops"] and self._drawing is not None:
            # A click and the corners it brought: taken back together.
            self._drawing.setdefault("groups", []).append((plan["side"], len(plan["ops"])))
        if self.max_points is not None:
            items, cur = self._items()
            done = 0 <= cur < len(items) and len(items[cur]) >= self.max_points
            if self.kind == "circle":
                # Drawn once it has a center and a size.
                done = self._circle_sized(self._circle_info(cur))
            if done:
                self.finish_drawing()    # its last point: the item is drawn
                return
        self._hover(vp, mods)

    # --- grid ----------------------------------------------------------------
    def choose_view(self):
        """View…: ask for x min, x max and y min, prefilled with what is on screen,
        and show that range (``PreviewPane.set_view_range``)."""
        shown = self.preview.shown_range()
        if shown is None:
            return
        dlg = ViewRangeDialog(shown, getattr(self.preview, "_length_unit", None),
                              self.canvas.window())
        if dlg.exec() == QDialog.Accepted:
            self.preview.set_view_range(*dlg.values())

    def _on_grid_toggled(self, on):
        self.grid.setVisible(bool(on))
        self._rehover()

    def _on_grid_step(self, *_):
        self.grid.set_step(self.grid_step())
        self._rehover()

    # --- history -------------------------------------------------------------
    def _drop_suspended(self):
        self._suspended = None

    def _sync_history_buttons(self):
        if self.history is None:
            return
        self.bar.btn_undo.setEnabled(self.history.can_undo())
        self.bar.btn_redo.setEnabled(self.history.can_redo())

    # --- events --------------------------------------------------------------
    def _on_rasterized(self):
        m = self.canvas.scene_transform()
        self.overlay.set_affine(m)
        self.selection.set_affine(m)
        self.grid.set_affine(m)
        self.refresh_selection()
        if self._pending_fn is not None and self.canvas._draw_fn is not self._pending_fn:
            # The figure now carries the edit: the overlay's copy of it can go.
            self._pending_fn = None
            if self._grab is None:
                marks = self.overlay.marks()
                self.overlay.set_marks(ring=marks["ring"], snap=marks["snap"],
                                       edge=marks["edge"], plus=marks["plus"],
                                       rubber=marks["rubber"], guides=marks["guides"])

    def eventFilter(self, obj, event):
        try:
            return self._filter(obj, event)
        except RuntimeError:
            return False            # the view is being deleted (application exit)

    def _filter(self, obj, event):
        view, vp_widget = self._view, self._viewport
        t = event.type()
        if obj is getattr(self, "_window", None) and obj is not None:
            return self._on_window_key(event) if t == QEvent.KeyPress else False
        if obj is vp_widget:
            if t == QEvent.MouseButtonPress and event.button() == Qt.LeftButton:
                return self._on_press(event)
            if t == QEvent.MouseMove:
                return self._on_move(event)
            if t == QEvent.MouseButtonRelease and event.button() == Qt.LeftButton:
                return self._on_release(event)
            if t == QEvent.MouseButtonDblClick and event.button() == Qt.LeftButton:
                if (self._drawing is not None and not self.canvas.zoom_box_active()
                        and not self.canvas.pan_mode()):
                    # Its first click has placed the last point; the second ends.
                    # A segment ends with its second end and no sooner: a
                    # double-click is taken as its one click.
                    self._click_used = True
                    if self.max_points is None:
                        self.finish_drawing()
                    return True
                return False
            if t == QEvent.Leave:
                self._leave()
                return False
            if t == QEvent.Resize:
                self._place_tip()
        if obj is view or obj is vp_widget:
            if t == QEvent.KeyPress:
                return self._on_key(event)
            if t == QEvent.KeyRelease and event.key() in (
                    Qt.Key_Alt, Qt.Key_Shift, Qt.Key_Control, Qt.Key_Meta):
                self._rehover()
        return False

    def _on_press(self, event):
        self._click_used = False
        if self.canvas.zoom_box_active():
            return False
        vp = event.position().toPoint()
        mods = event.modifiers()
        self.canvas.view.setFocus(Qt.MouseFocusReason)
        if self.canvas.pan_mode():
            self._press = None
            return False                 # the view's: the hand (or Space) pans
        if self._drawing is not None:
            # A click places a point (on release); a drag places nothing.
            self._press = vp
            return False
        row = self._own_vertex(vp)
        if row is not None:
            items, cur = self._items()
            # Selecting the row at once is the click's existing meaning, and it
            # names the vertex the drag is moving.
            self.host.vertex_edit_select_row(row)
            self._grab = {"row": row, "press": vp, "origin": items[cur][row],
                          "dragging": False, "place": None, "members": []}
            if self.path:
                # A boundary's end slides along its line; a corner between its
                # ends is the line's own, and is only selected.
                info = self._path_drag_start(items, cur, row)
                if info is None:
                    self._grab["fixed"] = True
                else:
                    self._grab["path"] = info
            self.refresh_selection()
            return True                  # kept from the view: it would start a pan
        edge = None if mods & Qt.ControlModifier else self._edge_plan(vp, mods)
        if edge is not None:
            self._grab = {"insert": edge, "press": vp, "dragging": False,
                          "place": edge["where"]}
            return True
        body = self._body_hit(vp)
        if body is not None:
            self._grab = {"body": body, "press": vp, "dragging": False, "place": None}
            return True                  # kept from the view: it would start a pan
        if (mods & Qt.ControlModifier and self.max_points is None and self._on_axes(vp)
                and self._end_plan(vp, mods) is not None):
            self._grab = {"extend": True, "press": vp, "dragging": False}
            return True
        self._press = vp
        return False

    def _on_move(self, event):
        vp = event.position().toPoint()
        mods = event.modifiers()
        self._last_vp = vp
        if self._grab is not None:
            if self._grab.get("extend") or self._grab.get("fixed"):
                return True
            if not self._grab["dragging"]:
                if is_click(self._grab["press"], vp):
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
            grab = self._grab
            if grab.get("extend"):
                self._grab = None
                self._apply_plan(self._end_plan(vp, mods))
            elif grab["dragging"]:
                self._update_drag(vp, mods)
                self._commit_drag()
            elif grab.get("insert") is not None:
                # A click on the "+": the point goes where the "+" showed.
                self._grab = None
                plan = grab["insert"]
                self.host.vertex_edit_apply(plan["ops"], select=plan["at"])
                self.refresh_selection()
            else:
                self._grab = None
            self.canvas.refresh_cursor()
            self._hover(vp, mods)
            return True
        press, self._press = self._press, None
        # While drawing, a press released within the drag distance places a point;
        # a longer drag places nothing (and pans only with the hand or Space).
        if (self._drawing is not None and press is not None
                and not self.canvas.zoom_box_active() and not self.canvas.pan_mode()
                and is_click(press, vp)):
            self._click_used = True
            self._draw_click(vp, mods)
        # The view's pan puts its open hand back on release; this tool's cursor is
        # re-asserted after it.
        QTimer.singleShot(0, self.canvas.refresh_cursor)
        return False

    def _on_window_key(self, event):
        """A key the focused field did not use, reaching the dialog while this
        preview's item is drawn: Esc cancels the drawing and Enter finishes it, as
        on the preview, rather than closing the dialog. The preview of a tab not
        shown leaves them alone."""
        if self._drawing is None or not self.preview.isVisible():
            return False
        if event.modifiers() not in (Qt.NoModifier, Qt.KeypadModifier):
            return False
        key = event.key()
        # Done once the key's own delivery is over: cancelling a new item removes
        # it, and the dialog rebuilds the table the key came from.
        if key == Qt.Key_Escape:
            QTimer.singleShot(0, self.cancel_drawing)
            return True
        if key in (Qt.Key_Return, Qt.Key_Enter):
            if self.max_points is None:
                QTimer.singleShot(0, self.finish_drawing)
            return True
        return False

    _ARROWS = {Qt.Key_Left: (-1, 0), Qt.Key_Right: (1, 0),
               Qt.Key_Up: (0, 1), Qt.Key_Down: (0, -1)}

    def _on_key(self, event):
        # Space (pan while held) and, with the hand on, Esc (leave it, and nothing
        # else) are the pan tool's before anything here sees them.
        if self.canvas.pan_key(event):
            return True
        key = event.key()
        mods = event.modifiers()
        if key == Qt.Key_Escape and self._grab is not None:
            # Kept from the dialog too, which would take Esc as Cancel with the
            # mouse button still down on the vertex.
            self.cancel_drag()
            return True
        if self._drawing is not None and key == Qt.Key_Escape:
            # Kept from the dialog, which would take Esc as Cancel.
            self.cancel_drawing()
            return True
        if self._drawing is not None and key in (Qt.Key_Return, Qt.Key_Enter):
            # Kept from the dialog, which would take Enter as OK. A segment ends
            # with its second end, not before.
            if self.max_points is None:
                self.finish_drawing()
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
        if key in (Qt.Key_Alt, Qt.Key_Shift, Qt.Key_Control, Qt.Key_Meta):
            from PySide6.QtGui import QGuiApplication
            if self._hover_vp is not None and self._grab is None:
                self._hover(self._hover_vp, QGuiApplication.keyboardModifiers() | mods)
        return False


def gesture_help(item_label, closed, kind="line", along=None, removable=False):
    """How the one tool is used, in a sentence per gesture: the preview's tooltip.
    ``along`` names the line a point is kept on (a line load's ground surface).
    ``removable``: the dialog removes an item, so Delete with no point selected
    takes the whole item."""
    noun = item_label.lower()
    pan = (f"Drag with the middle button or with Space held to pan, or turn on "
           f"the hand (Esc turns it off).")
    whole = (f"; with no point selected, the whole {noun}" if removable else "")
    if kind == "segment":
        return (f"Click a {noun} to select it.\n"
                f"Drag an end of the selected {noun} to move it (Shift: keep its "
                f"direction from the other end at 15° steps).\n"
                f"Drag the middle of the selected {noun} to move it whole.\n"
                f"The arrow keys nudge the selected end one grid step (Shift: ten).\n"
                f"To add a {noun}, click Add {noun}, then click one end and then the "
                f"other (Shift locks the direction to 15° steps).\n"
                f"Delete or Backspace removes the selected {noun}.\n" + pan)
    if kind == "circle":
        return (f"Click a {noun} to select it.\n"
                f"To add a {noun}, click Add {noun}, then click its center, then its "
                f"size: a point it passes through (Intercept), a horizontal line it "
                f"touches (Depth), or anywhere else for a radius (Radius).\n"
                f"Drag the center of the selected {noun} to move it; it keeps its "
                f"depth, its radius or the point it passes through, as its Option "
                f"says. Drag that point to move it.\n"
                f"The arrow keys nudge the selected {noun}'s center one grid step "
                f"(Shift: ten).\n"
                f"Delete or Backspace removes the selected {noun}.\n" + pan)
    if kind == "point":
        on = f" along the {along}" if along else ""
        put = f" on the {along}" if along else ""
        return (f"Click a {noun} to select it.\n"
                f"Drag the selected {noun}'s point to move it{on}.\n"
                f"The left and right arrow keys nudge it one grid step{on} (Shift: "
                f"ten).\n"
                f"To add a {noun}, click Add {noun}, then click{put} where it goes.\n"
                f"Delete or Backspace removes the selected {noun}.\n" + pan)
    ext = "Cmd-click" if sys.platform == "darwin" else "Ctrl-click"
    if kind == "path":
        line = along or "boundary"
        return (f"Click a {noun} to select it.\n"
                f"To add a {noun}, click Add {noun}, then click along the {line}: the "
                f"corners between clicks are added. Enter or a double-click "
                f"finishes.\n"
                f"Drag an end of the selected {noun} to slide it along the {line}.\n"
                f"{ext} to extend the selected {noun} from its end.\n"
                f"Delete or Backspace removes the selected end{whole}; while "
                f"drawing, it takes back the last click.\n" + pan)
    shape = "outline" if closed else noun
    return (f"Click a {noun} to select it.\n"
            f"Drag a point of the selected {noun} to move it (Shift: this {noun}'s "
            f"point alone).\n"
            f"Click the + on an edge to add a point there, or drag it to add one and "
            f"move it.\n"
            f"{ext} to add a point after the selected one (extend the {shape}).\n"
            f"The arrow keys nudge the selected point one grid step (Shift: ten).\n"
            f"While drawing or {ext}ing, Shift locks the direction from the last "
            f"point to 15° steps.\n"
            f"Delete or Backspace removes the selected point{whole}; while "
            f"drawing, it takes back the last point placed.\n"
            f"Drag with the middle button or with Space held to pan, or turn on "
            f"the hand (Esc turns it off).")
