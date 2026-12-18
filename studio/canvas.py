"""MplCanvas — renders the engine's Matplotlib figure and shows it in a
QGraphicsView so the WHOLE figure (axes, title, labels, margins) zooms and pans
uniformly, like an image/PDF viewer — not the axes-only data zoom of the
Matplotlib navigation toolbar.

The figure is still produced by the engine's plotting (``plot_inputs(fig=…)``).
To keep text crisp at any zoom (a plain pixmap pixelates as you zoom in), the
figure is re-rasterized **on demand**: the scene works in fixed *logical* units
(inches × ``BASE_DPI``), but the backing pixmap is redrawn at a DPI matched to the
current zoom (× ``SUPERSAMPLE``), so the bitmap always has enough pixels for the
on-screen size instead of being upscaled. Re-draws are debounced and the DPI is
capped to bound memory.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_API", "pyside6")

import math

from PySide6.QtCore import QEvent, QPoint, QPointF, QRectF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import (
    QColor, QFont, QFontMetrics, QGuiApplication, QIcon, QImage, QPainter, QPen,
    QPixmap,
)
from PySide6.QtWidgets import (
    QFileDialog, QGraphicsScene, QGraphicsView, QHBoxLayout, QInputDialog,
    QLabel, QMenu, QMessageBox, QToolButton, QVBoxLayout, QWidget,
)
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from xslope.plot import (
    plot_circular_search_results, plot_inputs, plot_mesh,
    plot_noncircular_search_results, plot_reliability_results, plot_solution,
)
from xslope.plot_seep import plot_seep_data, plot_seep_solution, seep_solution_plot_kwargs
from xslope.plot_fem import plot_fem_data, plot_fem_results

ZOOM_STEP = 1.25


def drag_distance():
    """Pointer travel, in screen pixels, that turns a press into a drag: the
    platform's own drag distance (about 10 px), so a hand click on a trackpad or
    mouse, which often moves a few pixels, is still a click and never a pan or a
    tiny drag. Every place a plot view tells a click from a drag asks here."""
    from PySide6.QtGui import QGuiApplication
    try:
        d = int(QGuiApplication.styleHints().startDragDistance())
    except Exception:
        d = 0
    return d if d > 0 else 10


def is_click(press, release):
    """True when a press at ``press`` released at ``release`` (viewport points)
    is a click rather than a drag."""
    return (release - press).manhattanLength() < drag_distance()
BASE_DPI = 100        # logical scene units per inch (1 unit ≈ 1 screen px at 100%)
SUPERSAMPLE = 1.0     # bitmap px per *device* px. 1.0 renders the figure at exactly
                      # the device resolution and shows it 1:1, so Matplotlib's own
                      # text antialiasing stays crisp with no bilinear resample
                      # (>1 forces a downscale that grains thin text). The tight
                      # refine band re-rasterizes on zoom so lines don't alias.
MIN_DPI = 100
MAX_DPI = 900         # caps pixmap memory (raised for Retina, where the effective
                      # DPI is doubled by devicePixelRatio)
REFINE_MS = 90        # debounce before re-rasterizing after a zoom change
RENDER_DEBOUNCE_MS = 50   # debounce before rendering after draw/show/resize, so the
                          # file-open / drag-resize layout burst settles first (one
                          # render at the final size, no wrong-size-then-refit flash)
FIT_PAD = 0.04        # cushion around the content when fitting (fraction per side)
PAN_ROOM = 2          # the scene reaches this many viewports past the figure on
                      # every side, so a pan moves the picture at any zoom, Fit
                      # included (see MplCanvas._update_scene_rect)


def _hand_path(px):
    """An open hand's outline at ``px``: four fingers, the palm and the thumb, as
    one shape (their union), so the outline is drawn once with no inner seams."""
    from PySide6.QtGui import QPainterPath, QTransform

    def capsule(cx, top, bottom, w):
        path = QPainterPath()
        path.addRoundedRect(QRectF((cx - w / 2) * px, top * px, w * px,
                                   (bottom - top) * px), w * px / 2, w * px / 2)
        return path

    w = 0.135
    shape = QPainterPath()
    for cx, top in ((0.365, 0.17), (0.505, 0.10), (0.645, 0.15), (0.775, 0.27)):
        shape = shape.united(capsule(cx, top, 0.62, w))
    palm = QPainterPath()
    palm.addRoundedRect(QRectF(0.30 * px, 0.44 * px, 0.545 * px, 0.47 * px),
                        0.17 * px, 0.17 * px)
    shape = shape.united(palm)
    thumb = capsule(0.0, -0.20, 0.07, w)
    turn = QTransform()
    turn.translate(0.34 * px, 0.74 * px)
    turn.rotate(-42)
    shape = shape.united(turn.map(thumb))
    return shape.simplified()


def _zoom_pixmap(kind, px, color):
    """One of the view tools' icons at ``px`` logical size in ``color``: the zoom
    magnifiers with a + in the lens (``"in"``), a − (``"out"``), or over a small
    dashed rectangle (``"box"``, zoom to box), and the pan tool's open hand
    (``"hand"``). Drawn rather than taken from a font glyph like "⌕", which renders
    tiny inside its em-box: a drawn icon fills the button predictably and stays
    crisp on Retina via the 2x backing pixmap."""
    dpr = 2
    pm = QPixmap(px * dpr, px * dpr)
    pm.setDevicePixelRatio(dpr)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing, True)
    pen = QPen(QColor(color))
    pen.setWidthF(px * 0.11)
    pen.setCapStyle(Qt.RoundCap)
    if kind == "hand":
        outline = QPen(QColor(color))
        outline.setWidthF(px * 0.075)
        outline.setJoinStyle(Qt.RoundJoin)
        p.setPen(outline)
        p.setBrush(Qt.NoBrush)
        p.drawPath(_hand_path(px))
        p.end()
        return pm
    if kind == "box":
        # The box first, dashed, then the lens over its lower-right corner with
        # the inside of the lens cleared, so the two read as two shapes.
        dash = QPen(QColor(color))
        dash.setWidthF(px * 0.07)
        dash.setStyle(Qt.CustomDashLine)
        dash.setDashPattern([1.6, 1.4])
        p.setPen(dash)
        p.drawRect(QRectF(px * 0.08, px * 0.10, px * 0.56, px * 0.46))
        r = px * 0.22
        cx = cy = px * 0.58
    else:
        r = px * 0.30
        cx = cy = px * 0.40
    p.setCompositionMode(QPainter.CompositionMode_Clear)
    p.setPen(Qt.NoPen)
    p.setBrush(QColor(0, 0, 0))
    p.drawEllipse(QPointF(cx, cy), r + pen.widthF() / 2, r + pen.widthF() / 2)
    p.setCompositionMode(QPainter.CompositionMode_SourceOver)
    p.setBrush(Qt.NoBrush)
    p.setPen(pen)
    p.drawEllipse(QPointF(cx, cy), r, r)
    a = math.radians(45)               # the handle runs out from the lens at 45°
    p.drawLine(QPointF(cx + r * math.cos(a), cy + r * math.sin(a)),
               QPointF(px * 0.88, px * 0.88))
    if kind in ("in", "out"):
        sign = QPen(QColor(color))
        sign.setWidthF(px * 0.09)
        sign.setCapStyle(Qt.RoundCap)
        p.setPen(sign)
        h = r * 0.52
        p.drawLine(QPointF(cx - h, cy), QPointF(cx + h, cy))
        if kind == "in":
            p.drawLine(QPointF(cx, cy - h), QPointF(cx, cy + h))
    p.end()
    return pm


def zoom_icon(kind, px=20, color="#2b2b2b", on=None):
    """The view tool icon ``kind`` ("in", "out", "box" or "hand", see
    :func:`_zoom_pixmap`)
    as a QIcon, drawn in ``on`` when its button is checked (a toolbar that fills a
    checked button with a dark color)."""
    icon = QIcon(_zoom_pixmap(kind, px, color))
    if on is not None:
        for mode in (QIcon.Normal, QIcon.Active):
            icon.addPixmap(_zoom_pixmap(kind, px, on), mode, QIcon.On)
    return icon


#: A figure space is as wide as a digit in a font with tabular figures: the
#: coordinate box pads its numbers with it, so a number never moves sideways as its
#: digits change.
_FIGSP = "\u2007"
#: Characters in each coordinate (sign, digits, point and decimals): room for
#: -12345.67 or 1234.567, the longest a section's coordinates usually print.
_COORD_CHARS = 9


class _CoordBox(QWidget):
    """The pointer's model coordinates in a small box over a preview's plot: a
    fixed-size, semi-opaque panel in the corner of the visible plot area, with the
    snap's marker beside the numbers when a snap has placed the point.

    A child of the view's viewport rather than an item in its scene, so it stays
    in its corner through every zoom and pan, and is never folded away the way a
    toolbar item is when the pane is narrow."""

    MARGIN = 6

    def __init__(self, parent):
        super().__init__(parent)
        self.setAttribute(Qt.WA_TransparentForMouseEvents, True)
        f = QFont(self.font())
        try:
            f.setFeature(QFont.Tag("tnum"), 1)        # tabular figures
        except Exception:
            pass
        self.setFont(f)
        fm = QFontMetrics(f)
        self._text = ""
        self._extra = ""
        self.plain = ""
        self._kind = None
        self._glyph = fm.height() - 4
        self._line_h = fm.height()
        widest = "x " + "0" * _COORD_CHARS + "   y " + "0" * _COORD_CHARS
        self.setFixedSize(fm.horizontalAdvance(widest) + self._glyph + 22,
                          fm.height() + 8)
        self.hide()

    def set_values(self, x, y, kind=None, extra=None):
        """The numbers, the snap's marker, and ``extra``: a second line under them
        (a segment's length and angle), for which the box grows a line taller."""
        self.plain = f"x {x}   y {y}" + (f"   {extra}" if extra else "")
        self._kind = kind
        self._extra = extra or ""
        lines = 2 if self._extra else 1
        self.setFixedHeight(lines * self._line_h + 8)

        def field(letter, v):
            # Padded in front of the letter, so each number keeps its letter
            # beside it and its right edge (and decimal point) in place.
            v = v.replace("-", "\u2212")
            return _FIGSP * max(0, _COORD_CHARS - len(v)) + f"{letter} {v}"
        self._text = f"{field('x', x)}   {field('y', y)}"
        self.update()

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing, True)
        p.setPen(QPen(QColor(0, 0, 0, 60), 1))
        p.setBrush(QColor(255, 255, 255, 225))
        p.drawRoundedRect(QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5), 4, 4)
        top = self.rect().adjusted(0, 0, -8, 0)
        if self._extra:
            top.setHeight(self._line_h + 8)
        if self._kind:
            from .vertex_edit import draw_snap_glyph
            c = QPointF(8 + self._glyph / 2, top.center().y())
            draw_snap_glyph(p, self._kind, c, self._glyph / 2 - 1)
        p.setPen(QColor("#202020"))
        p.drawText(top, Qt.AlignRight | Qt.AlignVCenter, self._text)
        if self._extra:
            low = self.rect().adjusted(0, self._line_h + 2, -8, -4)
            p.drawText(low, Qt.AlignRight | Qt.AlignVCenter, self._extra)


class MplCanvas(QWidget):
    # Emitted on a double-click that lands inside the main axes: (data_x, data_y,
    # tol) where tol is ~a dozen screen px expressed in data units. The Inputs
    # view connects this to open the editor for the feature under the cursor.
    picked = Signal(float, float, float)
    # Emitted on a SINGLE click (not part of a pan/zoom-box drag) that lands inside
    # the main axes, when click-picking is enabled (the editor preview panes). Same
    # (data_x, data_y, tol) payload, with tol from ~8 screen px — so zooming in
    # shrinks the pick tolerance in data units and fine picks become precise.
    clicked = Signal(float, float, float)
    # Emitted after every raster of the figure (a new render, a resize, a zoom
    # refine, a clear), so an item drawn over the pixmap in scene coordinates
    # (the seepage view's flow trace) can follow the plot's axes.
    rasterized = Signal()
    # Emitted when a drag starts or stops panning in an editor preview
    # (:meth:`enable_hand`): the hand turned on or off, or Space pressed or let go.
    # True while a drag pans and the editing gestures are paused.
    pan_changed = Signal(bool)

    #: The one item of the menu a right-click on any plot opens.
    SAVE_ITEM = "Save image…"

    def __init__(self, parent=None, nav=True):
        """``nav`` False makes the canvas a chart (a histogram, a curve, a
        profile): no toolbar row, no zoom (buttons, wheel, pinch) and no pan by
        drag or sideways. It is drawn to its pane's width, and a resize redraws
        it; one taller than its pane (a tornado of many parameters) gets a
        vertical scroll bar, and the wheel and the trackpad scroll it up and down
        (:meth:`_render_chart`). A right-click still opens the Save image… menu,
        and a double-click still picks where picking is on."""
        super().__init__(parent)
        self._nav = bool(nav)
        self.figure = Figure(figsize=(12, 7), dpi=BASE_DPI)
        self._agg = FigureCanvasAgg(self.figure)
        self._pixitem = None
        self._rendered_vp = None      # viewport (w, h) the current draw_fn was last
                                      # rasterized at; None = not yet rendered (or a
                                      # forced re-fit). _render_current renders only
                                      # when this differs from the live viewport, so a
                                      # settle/resize re-renders but a user zoom (same
                                      # size) is preserved, and a hidden tab (no size)
                                      # stays pending until shown.
        self._render_dpi = 0          # DPI the current pixmap was rasterized at
        self._content_rect = None     # tight bbox of inked content, in scene coords
        self._dxf_supported = False   # current view exports to DXF (set per render)
        self._zoom_box_mode = False   # drag-a-rectangle zoom (vs. drag-to-pan)
        # The pan tool of an editor preview (enable_hand): without it a drag pans,
        # as in the main window's views; with it a drag edits unless the hand is
        # on or Space is held.
        self._hand_btn = None
        self._hand_on = False
        self._space_held = False
        # The pointer's last place during a middle-button drag, which pans any
        # cross-section view (None when no such drag is under way).
        self._mid_pan = None
        self._band_scene = None       # scene rect of the in-progress rubber band
        self._pick_enabled = False    # double-click selects a feature (Inputs view)
        self._click_pick_enabled = False  # single-click emits `clicked` (preview panes)
        self._hold_vp = None          # a left press the view has not yet panned from
        self._press_vp = None         # viewport point of the last left-press, so a
                                      # click can be told apart from a pan/box drag
        self._cursor_hook = None      # optional () -> cursor|None from a tool that
                                      # edits on this canvas (the vertex editor)
        self._transparent = False     # raster the figure with no background (the
                                      # vertex editor's grid dots show through)
        self._coord_box = None        # the pointer's coordinates (enable_coords)
        self._coord_owner = False     # an editing tool fills the box (show_coords)
        self._coord_avoid = ()        # viewport points the box must not cover
        self._content_dirty = False   # new content waiting to replace the current
                                      # raster with the user's zoom and pan kept
        self._figure_rect = None      # the figure's footprint in scene coordinates
        # How the view stood before a burst of viewport resizes, noted at the first
        # of them: None (nothing to keep: re-fit) or the data anchor to put back.
        self._resize_anchor = None
        self._resize_noted = False
        # The scroll position noted as the view was hidden, put back as it is
        # shown again (hideEvent, showEvent).
        self._hidden_scroll = None
        # A chart's scroll position at its next render (see _render_chart): "top"
        # for new content, "keep" for content redrawn in place, None (a resize)
        # for the same part of the chart at the top of the pane.
        self._chart_scroll = "top"

        self.scene = QGraphicsScene(self)
        self.view = QGraphicsView(self.scene)
        self.view.setDragMode(QGraphicsView.ScrollHandDrag if self._nav
                              else QGraphicsView.NoDrag)
        self.view.setRenderHints(QPainter.Antialiasing | QPainter.SmoothPixmapTransform)
        self.view.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.view.setBackgroundBrush(Qt.white)
        # Top-left, not Qt's default centered: a figure with a content-driven
        # height shorter than the viewport (e.g. a categorical bar chart — see
        # plot_tornado's _bar_chart_height_in) should sit at the top with empty
        # canvas below, like a document, rather than floating centered. The scene
        # is now always bigger than the viewport (room to pan), so the fitted view
        # puts the figure's corner there itself (_show_figure_origin).
        self.view.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        # Never show scrollbars. The figure is sized to the viewport and fit 1:1, so
        # a scrollbar only ever appears transiently (rounding/settle) — and when it
        # does it steals ~16px of viewport, shrinking it, which forces a re-raster at
        # the smaller size, which drops the scrollbar, which grows it back… a
        # feedback loop seen as a flash on load. Panning is by drag (ScrollHandDrag),
        # so hidden scrollbars lose nothing.
        self.view.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.view.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        if not self._nav:
            # A chart never moves sideways. The scene is as wide as the viewport,
            # but the view reckons its sideways range from its own estimate of
            # the room a vertical bar leaves, which is wrong where the style
            # draws the bar over the content (macOS): the range is held at none.
            self.view.horizontalScrollBar().rangeChanged.connect(self._no_sideways)
        self.view.viewport().installEventFilter(self)
        # In zoom-box mode the view uses RubberBandDrag; this fires as the band is
        # dragged (and once with a null rect on release) so we can fit to it.
        self.view.rubberBandChanged.connect(self._on_rubber_band)

        # Debounce re-rasterization so a flurry of wheel ticks redraws once.
        self._refine_timer = QTimer(self)
        self._refine_timer.setSingleShot(True)
        self._refine_timer.setInterval(REFINE_MS)
        self._refine_timer.timeout.connect(self._refine_resolution)

        # The figure is sized to the viewport, so any layout change (new draw, tab
        # shown, window/dock resize) needs a re-raster at the new size. Route them ALL
        # through one debounced timer: a burst of layout changes — a drag-resize, or
        # the flurry during file-open (result tabs added, Display dock switching
        # panels) — then coalesces into a SINGLE render at the settled size, instead
        # of rendering at a transient size and visibly re-rastering when it settles
        # (the load flash). The debounce restarts on every trigger, so it fires only
        # once the layout has stopped changing.
        self._draw_fn = None
        self._render_timer = QTimer(self)
        self._render_timer.setSingleShot(True)
        self._render_timer.setInterval(RENDER_DEBOUNCE_MS)
        self._render_timer.timeout.connect(self._render_current)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        # A chart has no toolbar row: nothing in it to zoom or pan, and Save image…
        # is the right-click menu's, as on every plot.
        self._toolbar = None
        self._view_buttons = {}
        self._zoom_box_btn = None
        self._hint_label = None
        if self._nav:
            layout.addLayout(self._build_toolbar())
        layout.addWidget(self.view)

    def _build_toolbar(self):
        """The view tools' row over a plot that zooms and pans: Fit, zoom in,
        zoom out and zoom to box at the left, the pick hint beside them, and room
        at the right for a view's own buttons (:meth:`add_tool_button`)."""
        bar = QHBoxLayout()
        # The figure is sized to the viewport, so "Fit" shows the whole plot at an
        # exact 1:1 (crisp); a separate "100%" would be identical, so it's gone.
        fit = QToolButton()
        fit.setText("Fit")
        fit.setToolTip("Fit plot to window")
        fit.clicked.connect(self.fit)
        bar.addWidget(fit)
        self._view_buttons = {"fit": fit}
        # The zoom tools are magnifiers, not "+" and "−" text: in the input
        # editors a "+" on an edge adds a point, and a zoom button must not look
        # like that tool. They match the Fit button's height (an icon button is
        # otherwise taller), with the glyph filling it less a small margin.
        _bh = fit.sizeHint().height()
        for key, kind, tip, slot in [
            ("zoom_in", "in", "Zoom in", self.zoom_in),
            ("zoom_out", "out", "Zoom out", self.zoom_out),
        ]:
            btn = QToolButton()
            btn.setIcon(zoom_icon(kind))
            btn.setToolTip(tip)
            btn.clicked.connect(slot)
            btn.setFixedHeight(_bh)
            btn.setIconSize(QSize(_bh - 4, _bh - 4))
            bar.addWidget(btn)
            self._view_buttons[key] = btn
        # Zoom-to-box: a checkable mode that swaps drag-to-pan for drag-a-rectangle.
        self._zoom_box_btn = QToolButton()
        self._zoom_box_btn.setIcon(zoom_icon("box"))
        self._zoom_box_btn.setToolTip("Zoom to box (drag a rectangle)")
        self._zoom_box_btn.setCheckable(True)
        self._zoom_box_btn.toggled.connect(self._toggle_zoom_box)
        self._zoom_box_btn.setFixedHeight(_bh)
        self._zoom_box_btn.setIconSize(QSize(_bh - 4, _bh - 4))
        bar.addWidget(self._zoom_box_btn)
        # Pick hint, just right of the zoom tools — shown only on the Inputs view
        # (pick enabled) and hidden while the zoom-box tool is active.
        bar.addSpacing(10)
        self._hint_label = QLabel("(double-click on a feature to edit)")
        self._hint_label.setStyleSheet("color: gray;")
        self._hint_label.setVisible(False)
        bar.addWidget(self._hint_label)
        bar.addStretch(1)
        self._toolbar = bar          # so a view can add its own tool (add_tool_button)
        return bar

    def has_nav(self):
        """False for a chart (``nav=False``): no toolbar, no zoom, no pan."""
        return self._nav

    # --- rendering -------------------------------------------------------
    def render_inputs(self, slope_data, mode="lem", opts=None, style=None):
        opts = opts or {}
        self._draw(lambda fig: plot_inputs(
            slope_data, fig=fig, mode=mode,
            label_coordinates=opts.get("label_coordinates", False),
            coord_label_size=opts.get("coord_label_size", 7),
            coord_arrows=opts.get("coord_arrows", False),
            legend_ncol=opts.get("legend_ncol", "auto"), legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), style=style))

    def render_solution(self, slope_data, slice_df, failure_surface, results, opts=None, style=None):
        opts = opts or {}
        self._draw(lambda fig: plot_solution(
            slope_data, slice_df, failure_surface, results,
            slice_numbers=opts.get("slice_numbers", False),
            seep_contours=opts.get("seep_contours", True),
            legend_ncol=opts.get("legend_ncol", "auto"), legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig, style=style))

    def render_search(self, slope_data, search, opts=None, style=None):
        """Render auto-search results (all trial surfaces + critical + search path)."""
        opts = opts or {}
        highlight = opts.get("highlight_fs", True)
        ncol = opts.get("legend_ncol", "auto")
        if search["kind"] == "circular":
            self._draw(lambda fig: plot_circular_search_results(
                slope_data, search["fs_cache"], search["search_path"],
                circle_cache=search["circle_cache"], highlight_fs=highlight,
                legend_ncol=ncol, legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig, style=style))
        else:
            self._draw(lambda fig: plot_noncircular_search_results(
                slope_data, search["fs_cache"], search["search_path"],
                highlight_fs=highlight, legend_ncol=ncol, legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig, style=style))

    def render_reliability(self, slope_data, reliability_data, opts=None, style=None):
        opts = opts or {}
        self._draw(lambda fig: plot_reliability_results(
            slope_data, reliability_data,
            legend_ncol=opts.get("legend_ncol", "auto"), legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig, style=style))

    def render_reliability_histogram(self, reliability_data, opts=None, style=None):
        opts = opts or {}
        from xslope.plot import plot_reliability_histogram
        self._draw(lambda fig: plot_reliability_histogram(
            reliability_data, show_fits=opts.get("show_fits", True),
            show_title=opts.get("show_title", True),
            show_legend=opts.get("show_legend", True), fig=fig, style=style), dxf=False)

    def render_reliability_convergence(self, reliability_data, opts=None,
                                       converge_rel=None):
        """The Monte Carlo running P_f against realization count, drawn by the
        engine's own plot_reliability_convergence (the same figure a script gets)."""
        opts = opts or {}
        from xslope.plot import plot_reliability_convergence
        self._draw(lambda fig: plot_reliability_convergence(
            reliability_data, show_title=opts.get("show_title", True),
            show_legend=opts.get("show_legend", True), fig=fig,
            converge_rel=converge_rel), dxf=False)

    def render_mesh(self, mesh, materials=None, opts=None, style=None):
        opts = opts or {}
        self._draw(lambda fig: plot_mesh(
            mesh, materials=materials, show_nodes=opts.get("show_nodes", True),
            label_elements=opts.get("label_elements", False),
            label_nodes=opts.get("label_nodes", False),
            pad_frac=opts.get("pad_frac", 0.05),
            legend_ncol=opts.get("legend_ncol", "auto"), legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig, style=style))

    def render_seep_data(self, seep_data, opts=None, style=None):
        opts = opts or {}
        self._draw(lambda fig: plot_seep_data(
            seep_data, show_nodes=opts.get("show_nodes", False),
            show_bc=opts.get("show_bc", True),
            label_elements=opts.get("label_elements", False),
            label_nodes=opts.get("label_nodes", False),
            alpha=opts.get("alpha", 0.6),
            legend_ncol=opts.get("legend_ncol", "auto"), legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig, style=style))

    def render_seep_solution(self, seep_data, solution, opts, style=None):
        opts = opts or {}
        # One option-to-keyword mapping, shared with the animation export, so a
        # saved animation draws each frame as this view does.
        kw = seep_solution_plot_kwargs(opts)
        self._draw(lambda fig: plot_seep_solution(
            seep_data, solution, fig=fig, style=style, **kw))

    def render_fem_data(self, fem_data, opts=None, style=None):
        opts = opts or {}
        self._draw(lambda fig: plot_fem_data(
            fem_data, show_nodes=opts.get("show_nodes", False),
            show_bc=opts.get("show_bc", True),
            label_elements=opts.get("label_elements", False),
            label_nodes=opts.get("label_nodes", False),
            alpha=opts.get("alpha", 0.6),
            bc_symbol_size=opts.get("bc_symbol_size", 0.03),
            legend_ncol=opts.get("legend_ncol", "auto"), legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig, style=style))

    def render_fem_results(self, fem_data, solution, opts):
        opts = opts or {}
        if opts.get("plot_type") == "ssrm_curve":
            # Drawn from the run's trial record, which a single solve and a file
            # saved before the record existed do not carry: say so in one line
            # rather than showing an empty axes.
            from xslope.plot_fem import ssrm_curve_unavailable
            why = ssrm_curve_unavailable(opts.get("ssrm_record"))
            if why:
                self._draw(lambda fig: fig.text(0.5, 0.5, why, ha="center",
                                                va="center", wrap=True,
                                                color="0.35", fontsize=10),
                           dxf=False)
                return
        self._draw(lambda fig: plot_fem_results(
            fem_data, solution,
            plot_type=[opts.get("plot_type", "shear_strain")],
            cmap=opts.get("cmap"),
            cbar_shrink=opts.get("cbar_shrink"),
            deform_percent=opts.get("deform_percent", 15),
            deform_scale=opts.get("deform_scale"),
            show_original=opts.get("show_original", "outline"),
            deformed_color=opts.get("deformed_color", "k"),
            failure_solution=opts.get("failure_solution"),
            field_state=opts.get("field_state", "failure"),
            show_mesh=opts.get("show_mesh", True),
            mesh_on_fields=opts.get("mesh_on_fields", False),
            block_grid=opts.get("block_grid"),
            joint_linewidth=opts.get("joint_linewidth"),
            color_blocks=opts.get("color_blocks", False),
            show_reinforcement=opts.get("show_reinforcement", True),
            show_joints=opts.get("show_joints"),
            label_elements=opts.get("label_elements", False),
            plot_boundary=opts.get("plot_boundary", True),
            plot_nodes=opts.get("plot_nodes", False),
            plot_elements=opts.get("plot_elements", False),
            scale_vectors=opts.get("scale_vectors", True),
            displacement_tolerance=opts.get("displacement_tolerance", 0.5),
            color_by_magnitude=opts.get("color_by_magnitude", False),
            fs=opts.get("fs"),
            fs_is_lower_bound=opts.get("fs_is_lower_bound"),
            ssrm_record=opts.get("ssrm_record"),
            legend_ncol=opts.get("legend_ncol", "auto"), legend_frame=opts.get("legend_frame", False), show_title=opts.get("show_title", True), show_legend=opts.get("show_legend", True), fig=fig))

    def render_axes(self, plot_fn, dxf=False, keep_view=False):
        """Render a single-axes figure by calling ``plot_fn(ax)`` — a lightweight
        entry point for property plots (e.g. the Materials list view's strength /
        kr panels) that want one Axes rather than a full engine figure. Rides the
        same deferred, viewport-sized, 1:1 render path as the engine plots, so the
        panel stays crisp and needs no hand-tuned sizing. ``dxf`` is False by
        default (these plots aren't geometry, so the Save dialog omits DXF)."""
        def _draw(fig):
            ax = fig.add_subplot(111)
            plot_fn(ax)
            try:
                fig.tight_layout()
            except Exception:
                pass
        self._draw(_draw, dxf=dxf, keep_view=keep_view)

    def render_figure(self, draw_fn, dxf=False):
        """Render a whole-figure plot by calling ``draw_fn(fig)`` — the entry point
        for engine plots that lay out their own panels (e.g. the 1D detail
        profiles) rather than filling a single Axes. Rides the same deferred,
        viewport-sized, 1:1 path as every other view. ``dxf`` is False by default:
        profile plots are not geometry, so the Save dialog omits DXF."""
        self._draw(draw_fn, dxf=dxf)

    # --- toolbar ---------------------------------------------------------
    def add_tool_button(self, text, tooltip, slot):
        """Add a view-specific button at the right end of this canvas's toolbar,
        and return it.

        The bar is built with the zoom tools on the left and a stretch after
        them, so a view's own buttons sit at the right, in the order added."""
        btn = QToolButton()
        btn.setText(text)
        btn.setToolTip(tooltip)
        btn.clicked.connect(slot)
        self._toolbar.addWidget(btn)
        return btn

    def tool_buttons(self):
        """This canvas's own tools, by name: ``fit``, ``zoom_in``, ``zoom_out``,
        ``zoom_box`` and ``hand`` (an editor preview's, :meth:`enable_hand`).
        Empty on a chart (``nav=False``)."""
        if not self._nav:
            return {}
        tools = dict(self._view_buttons, zoom_box=self._zoom_box_btn)
        if self._hand_btn is not None:
            tools["hand"] = self._hand_btn
        return tools

    # --- the pan tool (editor previews) ------------------------------------
    def enable_hand(self):
        """Make this an editor preview's canvas: a drag on the plot is an editing
        gesture, not a pan. Panning is the hand button's (on until clicked again or
        Esc) or Space's (while held, whatever else is on). The main window's views
        do not call this: nothing is edited there, so a drag pans. A chart
        (``nav=False``) has nothing to pan."""
        if self._hand_btn is not None or not self._nav:
            return
        btn = QToolButton()
        btn.setIcon(zoom_icon("hand"))
        btn.setToolTip("Pan (Space to pan briefly; Esc to stop)")
        btn.setCheckable(True)
        btn.toggled.connect(self._toggle_hand)
        btn.setFixedHeight(self._zoom_box_btn.maximumHeight())
        btn.setIconSize(self._zoom_box_btn.iconSize())
        self._toolbar.insertWidget(self._toolbar.indexOf(self._zoom_box_btn) + 1, btn)
        self._hand_btn = btn
        # The two drag tools show "on" as the editors' toolbar does (the selection
        # fill, the glyph in its text color), so an on hand reads at a glance in
        # every editor preview, with the vertex toolbar or without it.
        pal = self.palette()
        sel = pal.highlight().color().name()
        sel_text = pal.highlightedText().color().name()
        for b, kind in ((self._zoom_box_btn, "box"), (btn, "hand")):
            b.setIcon(zoom_icon(kind, on=sel_text))
            b.setStyleSheet(f"QToolButton:checked {{ background: {sel}; "
                            f"border: 1px solid {sel}; border-radius: 4px; }}")
        # Space and Esc reach the view while it has the focus (a press gives it).
        self.view.installEventFilter(self)
        self._apply_drag_mode()
        self._restore_pan_cursor()

    def hand_enabled(self):
        return self._hand_btn is not None

    def hand_on(self):
        """True while the hand button is on."""
        return self._hand_on

    def set_hand(self, on):
        """Turn the hand on or off (as its button does)."""
        if self._hand_btn is not None:
            self._hand_btn.setChecked(bool(on))

    def pan_mode(self):
        """True while a drag pans and an editor preview's editing gestures are
        paused: a middle-button drag is under way (any cross-section view), or, on
        an editor preview, the hand is on or Space is held."""
        if self._mid_pan is not None:
            return True
        return self._hand_btn is not None and (self._hand_on or self._space_held)

    def _middle_pan(self, event):
        """A drag with the middle button (the wheel pressed) pans a cross-section
        view, whatever tool is on, as in CAD and GIS programs. True when the event
        was the drag's."""
        t = event.type()
        if (t == QEvent.MouseButtonPress and event.button() == Qt.MiddleButton
                and self._mid_pan is None):
            self._mid_pan = event.position().toPoint()
            self._pan_state_changed()
            return True
        if self._mid_pan is None:
            return False
        if t == QEvent.MouseMove:
            if not event.buttons() & Qt.MiddleButton:
                self._end_middle_pan()        # released outside the window
                return False
            p = event.position().toPoint()
            d = p - self._mid_pan
            self._mid_pan = p
            h, v = self.view.horizontalScrollBar(), self.view.verticalScrollBar()
            h.setValue(h.value() - d.x())
            v.setValue(v.value() - d.y())
            return True
        if t == QEvent.MouseButtonRelease and event.button() == Qt.MiddleButton:
            self._end_middle_pan()
            return True
        if t in (QEvent.MouseButtonPress, QEvent.MouseButtonRelease,
                 QEvent.MouseButtonDblClick):
            return True                      # another button mid-pan: nothing
        return False

    def _end_middle_pan(self):
        self._mid_pan = None
        self._pan_state_changed()

    def _toggle_hand(self, on):
        self._hand_on = bool(on)
        if on:
            if self._zoom_box_mode:
                self._zoom_box_btn.setChecked(False)      # one drag tool at a time
            # The keys that leave it (Esc) and pan briefly (Space) go to the view.
            self.view.setFocus(Qt.OtherFocusReason)
        self._pan_state_changed()

    def _pan_state_changed(self):
        self._apply_drag_mode()
        self._restore_pan_cursor()
        self.pan_changed.emit(self.pan_mode())

    def _apply_drag_mode(self):
        """The view's own drag: a rectangle for the zoom box; the hand's scroll
        while panning (or always, on a canvas with no pan tool); none otherwise,
        so a drag on an editor preview is the editor's. None on a chart."""
        if not self._nav:
            mode = QGraphicsView.NoDrag
        elif self._space_held:
            mode = QGraphicsView.ScrollHandDrag
        elif self._zoom_box_mode:
            mode = QGraphicsView.RubberBandDrag
        elif self._hand_btn is not None and not self._hand_on:
            mode = QGraphicsView.NoDrag
        else:
            mode = QGraphicsView.ScrollHandDrag
        self.view.setDragMode(mode)

    def pan_key(self, event):
        """Space and Esc on an editor preview: Space held pans (its repeats are
        kept too, so a held Space never types into a table or presses a button),
        and Esc turns the hand off — and does nothing else, not cancelling a
        drawing or the dialog. True when the key was the pan tool's."""
        if self._hand_btn is None:
            return False
        t = event.type()
        key = event.key() if t in (QEvent.KeyPress, QEvent.KeyRelease,
                                   QEvent.ShortcutOverride) else None
        if key == Qt.Key_Space and not (event.modifiers() & ~Qt.KeypadModifier):
            if t == QEvent.ShortcutOverride:
                event.accept()
                return True
            if not event.isAutoRepeat():
                held = t == QEvent.KeyPress
                if held != self._space_held:
                    self._space_held = held
                    self._pan_state_changed()
            return True
        if key == Qt.Key_Escape and self._hand_on:
            if t == QEvent.ShortcutOverride:
                event.accept()
                return True
            if t == QEvent.KeyPress:
                self.set_hand(False)
            return True
        return False

    def take_tool_buttons(self):
        """:meth:`tool_buttons`, taken out of this canvas's own row, for an editor
        that lays them out in a toolbar of its own (:meth:`adopt_toolbar`).

        Taken out explicitly: adding a widget to another layout moves it out of
        its old one only if it has already been laid out, and an editor builds its
        row before the dialog is ever shown. Left in both rows, a button would be
        deleted with one while the other still pointed at it."""
        tools = self.tool_buttons()
        for b in tools.values():
            self._toolbar.removeWidget(b)
        return tools

    def adopt_toolbar(self, row):
        """Put ``row`` where this canvas's own toolbar row was, and take that row
        out. The editor's row holds the canvas's tools already
        (:meth:`take_tool_buttons`), so the preview has one row of tools, not
        two."""
        lay = self.layout()
        self._hint_label.setVisible(False)
        lay.removeItem(self._toolbar)
        lay.insertWidget(0, row)
        return row

    def add_bottom_bar(self, widget):
        """Add a view-specific bar below the plot (the steady seepage view's flow
        trace play bar), as the transient view's play bar sits below its plot."""
        self.layout().addWidget(widget)
        return widget

    def scene_transform(self, ax=None):
        """The map from ``ax``'s data coordinates (default the main axes) to scene
        coordinates, and the axes' plot area in the scene, as of the last raster.

        Returns ``(A, b, rect)`` with scene = ``xy @ A.T + b`` for (n, 2) data
        points and ``rect`` a QRectF, or None when there is no axes. Valid for
        linear axes (every geometry plot); the scene is the figure in inches x
        BASE_DPI with y down, so it does not change with the render DPI."""
        ax = ax or self._main_axes()
        if ax is None or self._pixitem is None:
            return None
        import numpy as np
        s = BASE_DPI / self.figure.dpi
        h = self.figure.get_size_inches()[1] * BASE_DPI
        d = ax.transData.transform([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
        sc = np.column_stack([d[:, 0] * s, h - d[:, 1] * s])
        A = np.column_stack([sc[1] - sc[0], sc[2] - sc[0]])
        bb = ax.bbox
        rect = QRectF(bb.x0 * s, h - bb.y1 * s, bb.width * s, bb.height * s)
        return A, sc[0], rect

    # --- export ----------------------------------------------------------
    def save_image(self, _checked=False, suggested_name=""):
        """Export the current figure to a file. PNG prompts for a DPI; PDF/SVG/DXF
        are vector and need none. Raster/vector image formats save at the figure's
        true size in inches, so output resolution is independent of the on-screen
        zoom. DXF re-emits the rendered geometry layer-by-layer via the engine's
        ``axes_to_dxf`` (the same path as the plot functions' ``save_dxf`` kwarg),
        offered only for views whose engine plot supports it (§ not Reliability)."""
        filters = ["PNG image (*.png)", "PDF document (*.pdf)", "SVG image (*.svg)"]
        if self._dxf_supported:
            filters.append("DXF drawing (*.dxf)")
        path, sel = QFileDialog.getSaveFileName(
            self, "Save view", suggested_name, ";;".join(filters))
        if not path:
            return
        # The on-screen render is debounced; if it hasn't fired yet, populate the
        # figure now so we export the current content, not stale/empty axes.
        self.render_now()
        ext = os.path.splitext(path)[1].lower()
        if not ext:                       # user typed no extension — infer from filter
            ext = {"PDF document (*.pdf)": ".pdf",
                   "SVG image (*.svg)": ".svg",
                   "DXF drawing (*.dxf)": ".dxf"}.get(sel, ".png")
            path += ext
        try:
            if ext == ".dxf":
                ax = self._main_axes()
                if ax is None:
                    raise RuntimeError("no geometry axes to export")
                from xslope.cad import axes_to_dxf
                axes_to_dxf(ax, path)
            else:
                dpi = 300
                if ext not in (".pdf", ".svg"):   # raster formats need a resolution
                    dpi, ok = QInputDialog.getInt(self, "Image resolution",
                                                  "DPI:", 300, 50, 1200, 50)
                    if not ok:
                        return
                # Restore the on-screen render DPI afterwards so the live pixmap is
                # unaffected by the export DPI.
                self.figure.savefig(path, dpi=dpi, bbox_inches="tight")
                self.figure.set_dpi(self._render_dpi or BASE_DPI)
        except Exception:
            import traceback
            traceback.print_exc()
            QMessageBox.warning(self, "Save view failed",
                                "Could not write the file — see the Log pane.")
            return
        # Visible confirmation via the window's status bar if available.
        win = self.window()
        if hasattr(win, "statusBar"):
            win.statusBar().showMessage(f"Saved {os.path.basename(path)}")

    def context_menu(self):
        """The menu a right-click on the plot opens: one item, Save image…
        (:meth:`save_image`)."""
        menu = QMenu(self)
        menu.addAction(self.SAVE_ITEM)
        return menu

    def _show_context_menu(self, global_pos):
        """Open the right-click menu at ``global_pos``; save when its item is
        chosen. The save runs after the menu has closed, not inside it."""
        menu = self.context_menu()
        try:
            chosen = menu.exec(global_pos)
            if chosen is not None and chosen.text() == self.SAVE_ITEM:
                self.save_image()
        finally:
            menu.deleteLater()

    def _main_axes(self):
        """The largest axes on the figure — the main geometry plot, which is what
        the engine's ``axes_to_dxf`` expects (legends/colorbars/tables are smaller
        sibling axes). Returns None for an empty figure."""
        axs = self.figure.get_axes()
        if not axs:
            return None
        def area(a):
            bb = a.get_position()
            return bb.width * bb.height
        return max(axs, key=area)

    def _draw(self, draw_fn, dxf=True, keep_view=False):
        """Store ``draw_fn(fig)`` as this canvas's content and schedule a render.

        ``dxf`` records whether this view's geometry can be exported to DXF (every
        engine plot here can except an empty canvas), gating the DXF option in the
        Save dialog.

        The raster itself is done by ``_render_current`` (debounced), at the canvas's
        real, settled size. New content resets ``_rendered_vp`` so it fits afresh; if
        the canvas is hidden or still laying out when the timer fires, the render
        stays pending until it's shown/settled — so the figure is never rasterized at
        the wrong size and then visibly re-fitted (the "loads wrong, flashes, refits"
        flash).

        ``keep_view`` (the editor previews, redrawn after every edit) keeps the
        user's zoom and pan across the new content, when there is any to keep: a
        view still at its fitted 1:1 is re-fitted as before, so a section that grew
        is shown whole. Fit re-fits either way. A resize always redraws the figure
        at the new size: fitted if the view was fitted, otherwise keeping the data
        point at the middle of the view and the scale (:meth:`_note_resize`). A
        chart (``nav=False``) has no zoom or pan to keep: it is drawn afresh,
        scrolled to its top for new content and kept where it was with
        ``keep_view`` (:meth:`_render_chart`)."""
        self._dxf_supported = dxf
        self._draw_fn = draw_fn          # remembered so a resize can re-layout it
        if not self._nav:
            self._content_dirty = False
            self._rendered_vp = None
            self._chart_scroll = "keep" if keep_view else "top"
            self._schedule_render()
            return
        if (keep_view and self._rendered_vp is not None
                and not self._at_fit()):
            self._content_dirty = True   # same size, new content: keep the view
        else:
            self._content_dirty = False
            self._rendered_vp = None     # new content: render/fit afresh
        self._schedule_render()

    def _at_fit(self):
        """True while the view is the fitted 1:1 render: no zoom, no pan."""
        t = self.view.transform()
        if abs(t.m11() - 1.0) > 1e-9 or abs(t.m22() - 1.0) > 1e-9:
            return False
        return self.view.mapFromScene(QPointF(0.0, 0.0)) == QPoint(0, 0)

    def _view_anchor(self, middle=None):
        """The data point at the middle of the viewport (or at ``middle``) and the
        screen pixels per data unit, from the raster on screen — what a redraw must
        keep so the same part of the section stays under the user's eye at the same
        size, even when the new content moves the axes' limits or the viewport
        changes size."""
        m = self.scene_transform()
        if m is None:
            return None
        if middle is None:
            vp = self.view.viewport()
            middle = QPoint(vp.width() // 2, vp.height() // 2)
        mid = self._viewport_to_data(middle, clip=False)
        scale = abs(float(m[0][0, 0])) * self.view.transform().m11()
        if mid is None or not scale > 0:
            return None
        return mid, scale

    def _apply_view_anchor(self, anchor):
        from PySide6.QtGui import QTransform
        m = self.scene_transform()
        if m is None or anchor is None:
            return
        (x, y), scale = anchor
        A, b, _rect = m
        s_new = abs(float(A[0, 0]))
        if not s_new > 0:
            return
        k = scale / s_new
        self.view.setTransform(QTransform.fromScale(k, k))
        self._update_scene_rect()
        self.view.centerOn(QPointF(float(A[0, 0] * x + A[0, 1] * y + b[0]),
                                   float(A[1, 0] * x + A[1, 1] * y + b[1])))

    def _schedule_render(self):
        """(Re)start the debounce so a burst of layout changes coalesces into one
        render at the settled size. Every trigger (draw, show, resize, tab-change)
        routes through here."""
        self._render_timer.start()

    def _render_current(self):
        """Rasterize the stored draw_fn at the current viewport size, 1:1.

        Renders only when visible and laid out (real size) AND the size differs from
        the last raster — so a settle/resize re-renders, a hidden/zero-size tab stays
        pending (``_rendered_vp`` left None; a later show/resize reschedules), and a
        re-trigger at an unchanged size is a no-op that preserves the user's zoom.
        A chart has a render of its own (:meth:`_render_chart`)."""
        if self._draw_fn is None:
            return
        if not self._nav:
            self._render_chart()
            return
        vp = self.view.viewport()
        w, h = vp.width(), vp.height()
        if not self.isVisible() or w <= 1 or h <= 1:
            return                       # can't render yet; show/resize will retry
        resized = self._rendered_vp is not None and self._rendered_vp != (w, h)
        keep = self._content_dirty and self._rendered_vp == (w, h)
        if self._rendered_vp == (w, h) and not keep:
            return                       # unchanged size: keep the pixmap and any zoom
        self._content_dirty = False
        anchor = None
        if keep:
            # New content under the user's zoom and pan: note where the view is in
            # DATA terms before the figure is replaced, and put it back after.
            anchor = self._view_anchor()
        elif resized and self._resize_anchor is not None:
            # A resize of a zoomed or panned view: the figure is drawn afresh at the
            # new size, and the data point that was at the middle of the view stays
            # there at the same data units per pixel.
            anchor = self._resize_anchor
        self._resize_anchor = None
        self._resize_noted = False
        if anchor is None:
            # Reset the view to 1:1 BEFORE rasterizing so (a) the pixmap lands at
            # the fitted transform from its first frame — not briefly at the
            # previous view's zoom/pan — and (b) _target_dpi() reads scale 1.0, so
            # the first raster is already at the final DPI and the refine pass
            # doesn't swap it. Both of those single-frame swaps would read as a
            # flash.
            self.view.resetTransform()
        self.figure.set_size_inches(w / BASE_DPI, h / BASE_DPI, forward=False)
        # The figure is laid out (tight layout, text extents) at the dpi it is
        # rasterized at, not at whatever dpi the last raster or a Save left it at:
        # otherwise the same figure at the same size framed its axes a few pixels
        # differently from one render to the next.
        dpi = max(MIN_DPI, min(MAX_DPI, int(self._target_dpi())))
        self.figure.set_dpi(dpi)
        self.figure.clear()
        try:
            self._draw_fn(self.figure)
        except Exception:
            return
        self._rasterize(dpi)
        if anchor is not None:
            self._apply_view_anchor(anchor)
        else:
            self._show_figure_origin()   # the fitted view: the figure fills it
        self._restore_pan_cursor()
        self._rendered_vp = (w, h)
        self._schedule_refine()

    # --- a chart taller than its pane (nav=False) ---------------------------
    def _chart_pane(self):
        """The chart's pane: the view inside its frame, the same with the scroll
        bar showing or not, so nothing a render does to the bar changes it."""
        r = self.view.contentsRect()
        return r.width(), r.height()

    def _chart_bar_width(self):
        """The width a vertical scroll bar takes from the pane, by the style, as
        the view itself reckons it: the bar's own width less what the style lets
        it overlap the content, so nothing where it is drawn over the content
        (macOS's transient bars)."""
        from PySide6.QtWidgets import QStyle, QStyleOption
        bar = self.view.verticalScrollBar()
        opt = QStyleOption()
        opt.initFrom(self.view)
        overlap = bar.style().pixelMetric(QStyle.PM_ScrollView_ScrollBarOverlap,
                                          opt, bar)
        return max(0, bar.sizeHint().width() - overlap)

    def render_size(self):
        """The size a render is drawn for: the viewport's, or a chart's pane
        (:meth:`_chart_pane`). The last render's equals it once it has settled."""
        if not self._nav:
            return self._chart_pane()
        vp = self.view.viewport()
        return vp.width(), vp.height()

    def _render_chart(self):
        """Draw a chart at its pane's size. A chart taller than the pane (a
        tornado of many parameters, a member profile whose height follows its
        width) gets a vertical scroll bar and is drawn at the width left beside
        it; one that fits gets none. Never a horizontal scroll range.

        Decided from the pane and the content alone, never from whether the bar
        is showing: the chart is drawn at the pane's full width first, and if it
        is taller than the pane there, the bar is turned on and the chart drawn
        again at the width the view then really leaves beside it (all of it
        where the style draws the bar over the content), the bar kept even if
        the narrower drawing would fit (a profile, shallower when narrower, then
        has a bar with nothing to scroll rather than flipping between the two).
        Showing or hiding the bar does not change the pane, so it never asks for
        another render, and the scene is kept exactly as wide as the viewport
        whatever the bar does later (:meth:`_update_scene_rect`), so there is
        never a sideways range.

        The scroll position: new content starts at the top, content redrawn in
        place keeps its position, and a resize keeps the same part of the chart
        at the top of the pane."""
        w, h = self._chart_pane()
        if not self.isVisible() or w <= 1 or h <= 1:
            return
        if self._rendered_vp == (w, h):
            return
        bar = self.view.verticalScrollBar()
        mode, self._chart_scroll = self._chart_scroll, None
        old = bar.value()
        old_h = self._figure_rect.height() if self._figure_rect is not None else 0
        self.view.resetTransform()
        dpi = max(MIN_DPI, min(MAX_DPI, int(self._target_dpi())))

        def draw_at(width):
            self.figure.set_size_inches(width / BASE_DPI, h / BASE_DPI, forward=False)
            self.figure.set_dpi(dpi)
            self.figure.clear()
            self._draw_fn(self.figure)
            return self.figure.get_size_inches()[1] * BASE_DPI

        try:
            full = draw_at(w)
            tall = full > h + 0.5
            self.view.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
            if tall:
                # The bar laid out as it will stand, with the chart's height to
                # scroll: a style's transient bar shows (and may take width)
                # only while there is something to scroll. Its policy set after
                # the scene, so the view lays it out at once against that range.
                self.scene.setSceneRect(QRectF(0, 0, self.view.viewport().width(),
                                               full))
                self.view.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOn)
                # The width the view really leaves beside the bar, whatever the
                # style does with it (all of the pane where it is drawn over the
                # content).
                beside = self.view.viewport().width()
                if beside != w:
                    draw_at(beside)
        except Exception:
            return
        self._rasterize(dpi)
        self.view.horizontalScrollBar().setValue(0)
        if mode == "top" or not tall:
            bar.setValue(0)
        elif mode == "keep":
            bar.setValue(old)
        elif old_h > 0:
            bar.setValue(round(old / old_h * self._figure_rect.height()))
        self._restore_pan_cursor()
        self._rendered_vp = (w, h)

    def _no_sideways(self, low, high):
        if low or high:
            self.view.horizontalScrollBar().setRange(0, 0)

    def _chart_wheel(self, event):
        """A mouse wheel or a trackpad scrolls a chart up and down, never across
        and never zooming."""
        from PySide6.QtWidgets import QApplication
        bar = self.view.verticalScrollBar()
        dy = event.pixelDelta().y()
        if not dy:
            dy = round(event.angleDelta().y() / 120.0 * QApplication.wheelScrollLines()
                       * bar.singleStep())
        if dy:
            bar.setValue(bar.value() - dy)

    def render_now(self):
        """Populate ``self.figure`` with the current content right away.

        The on-screen render is debounced and only runs for a visible, laid-out
        canvas, so an export that fires first — or one from a canvas that was
        never shown — would otherwise write empty axes. This forces the pending
        render, and falls back to drawing straight into the figure at its
        declared size when the widget has no viewport to render against."""
        if self._render_timer.isActive() or self._content_dirty or (
                self._draw_fn is not None and self._rendered_vp is None):
            self._render_timer.stop()
            self._render_current()
        if self._draw_fn is not None and self._rendered_vp is None:
            self.figure.clear()
            self._draw_fn(self.figure)

    def ensure_fitted(self):
        """Re-render at the current size if it changed since the last raster — e.g.
        this tab was last drawn at a different viewport size, or was drawn while
        hidden and is now shown. A no-op when the size is unchanged, so a user's zoom
        is preserved. Debounced. Called when a tab becomes the current one."""
        self._schedule_render()

    def reset_fit(self):
        """Force the next render to re-fit to the window (e.g. when a different file
        is loaded), discarding any zoom from the previous view."""
        self._rendered_vp = None

    def clear(self):
        self.figure.clear()
        self._draw_fn = None
        self._rendered_vp = None
        self._dxf_supported = False
        self._content_rect = None
        if not self._nav:
            # Nothing to scroll: the empty figure is the pane's size, no bar.
            self._chart_scroll = "top"
            w, h = self._chart_pane()
            if w > 1 and h > 1:
                self.figure.set_size_inches(w / BASE_DPI, h / BASE_DPI, forward=False)
            self.view.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
            self.view.verticalScrollBar().setValue(0)
        self._rasterize(BASE_DPI)

    def _rasterize(self, dpi):
        """(Re)draw the figure to a pixmap at ``dpi`` and place it at its fixed
        logical footprint (inches × BASE_DPI), so a higher DPI yields more pixels
        for the same on-screen size rather than changing the layout."""
        dpi = max(MIN_DPI, min(MAX_DPI, int(dpi)))
        self.figure.set_dpi(dpi)
        if self._transparent:
            # The figure and axes backgrounds are left out of the on-screen raster
            # only (they are put back at once, so Save image… still writes them).
            patches = [self.figure.patch] + [a.patch for a in self.figure.get_axes()]
            alphas = [pt.get_alpha() for pt in patches]
            for pt in patches:
                pt.set_alpha(0.0)
            try:
                self._agg.draw()
            finally:
                for pt, a in zip(patches, alphas):
                    pt.set_alpha(a)
        else:
            self._agg.draw()
        w, h = self._agg.get_width_height()
        img = QImage(bytes(self._agg.buffer_rgba()), w, h, QImage.Format_RGBA8888)
        pix = QPixmap.fromImage(img)  # fromImage copies, so the buffer can be freed
        if self._pixitem is None:
            self._pixitem = self.scene.addPixmap(pix)
            self._pixitem.setTransformationMode(Qt.SmoothTransformation)
        else:
            self._pixitem.setPixmap(pix)
        # Shrink the dpi-resolution pixmap to the logical footprint so scene
        # coordinates stay independent of the render DPI.
        self._pixitem.setScale(BASE_DPI / dpi)
        w_in, h_in = self.figure.get_size_inches()
        self._figure_rect = QRectF(0, 0, w_in * BASE_DPI, h_in * BASE_DPI)
        self._update_scene_rect()
        self._render_dpi = dpi
        self._content_rect = self._tight_content_rect(w_in, h_in)
        self._place_coord_box()
        self.rasterized.emit()

    def _tight_content_rect(self, w_in, h_in):
        """The inked content's bounding box in scene coords (inches × BASE_DPI),
        so Fit frames the actual plot rather than the whole figure — which, with
        equal-aspect axes, leaves wide margins on one side. Mirrors what Save's
        bbox_inches='tight' crops to. Returns None if it can't be computed (Fit
        then falls back to the full figure)."""
        try:
            tb = self.figure.get_tightbbox(self._agg.get_renderer())  # inches, btm-left
        except Exception:
            return None
        # Matplotlib bbox origin is bottom-left; the scene's is top-left, so flip y.
        rect = QRectF(tb.x0 * BASE_DPI, (h_in - tb.y1) * BASE_DPI,
                      tb.width * BASE_DPI, tb.height * BASE_DPI)
        return rect.intersected(QRectF(0, 0, w_in * BASE_DPI, h_in * BASE_DPI))

    def _device_pixel_ratio(self):
        """The display's device-pixel ratio (2.0 on Retina). Read from the screen
        rather than the widget's devicePixelRatioF(), which returns 1.0 when the
        widget has no backing store yet — e.g. a result tab rendered while hidden,
        which is exactly when result canvases are first drawn."""
        scr = self.screen() or QGuiApplication.primaryScreen()
        return scr.devicePixelRatio() if scr is not None else 1.0

    def _target_dpi(self):
        """DPI needed so the pixmap has SUPERSAMPLE bitmap px per *device* px at
        the current zoom. Includes the display's devicePixelRatio so text stays
        crisp on Retina/HiDPI screens (where one logical px is 2+ device px)."""
        scale = self.view.transform().m11() or 1.0
        return BASE_DPI * scale * self._device_pixel_ratio() * SUPERSAMPLE

    def _note_resize(self, event):
        """At the first viewport resize of a burst (before the view itself reacts
        to it), note how the view stood: fitted (the redraw at the new size fits
        again) or zoomed/panned (the data point then at the middle of the view, and
        its scale, to keep). A chart is always fitted, so it re-fits."""
        if self._resize_noted or self._rendered_vp is None:
            return
        self._resize_noted = True
        if self._at_fit() or not self._nav:
            self._resize_anchor = None
            return
        old = event.oldSize()
        if old.width() <= 1 or old.height() <= 1:
            self._resize_anchor = None
            return
        self._resize_anchor = self._view_anchor(
            QPoint(old.width() // 2, old.height() // 2))

    def _update_scene_rect(self):
        """The scene: the figure with PAN_ROOM viewports of empty room on every
        side, at the current zoom. A scene no bigger than the viewport (the figure
        at Fit) has nothing to scroll, so a pan did nothing there; with the room a
        pan moves the picture at any zoom. Kept up to date on every raster, zoom
        and resize. Only the view uses it: the pixmap, the overlays' coordinates
        and Save image… (the figure itself) are unchanged.

        A chart (``nav=False``) gets no room: its scene is the viewport's width
        and the chart's height, so there is nothing to scroll to sideways by any
        means, and up and down only on a chart taller than its pane."""
        fig = self._figure_rect
        if fig is None:
            return
        vp = self.view.viewport()
        if not self._nav:
            self.scene.setSceneRect(QRectF(0, 0, max(vp.width(), 1),
                                           max(vp.height(), fig.height(), 1)))
            return
        k = abs(self.view.transform().m11()) or 1.0
        room_x = PAN_ROOM * max(vp.width(), 1) / k
        room_y = PAN_ROOM * max(vp.height(), 1) / k
        self.scene.setSceneRect(fig.adjusted(-room_x, -room_y, room_x, room_y))

    def _show_figure_origin(self):
        """Put the figure's top-left corner at the viewport's (the fitted view,
        as the view's top-left alignment did when the scene was the figure)."""
        self.view.horizontalScrollBar().setValue(0)
        self.view.verticalScrollBar().setValue(0)
        o = self.view.mapFromScene(QPointF(0.0, 0.0))
        if o.x() or o.y():                 # the scroll values' origin is Qt's own
            self.view.horizontalScrollBar().setValue(
                self.view.horizontalScrollBar().value() + o.x())
            self.view.verticalScrollBar().setValue(
                self.view.verticalScrollBar().value() + o.y())

    def _schedule_refine(self):
        self._update_scene_rect()        # a zoom changes how much room a viewport is
        self._refine_timer.start()
        self._place_coord_box()          # a zoom moves the visible plot's corner

    def _refine_resolution(self):
        """After a zoom/fit change, re-rasterize if the pixmap no longer matches
        the on-screen size: too coarse (pixelated/upscaled) OR too fine (a large
        downscale, which bilinear sampling renders grainy — and wastes memory).
        The initial render happens before Fit, so the post-fit scale almost always
        differs; keep the band tight so the bitmap tracks it."""
        if self._pixitem is None:
            return
        need = max(MIN_DPI, min(MAX_DPI, self._target_dpi()))
        ratio = need / self._render_dpi
        # Tight band so the bitmap tracks the on-screen size closely — any residual
        # fractional up/down-scale by the view transform softens text. Re-rasterize
        # (debounced) on a small zoom-in especially, where upscaling blurs most.
        if ratio > 1.02 or ratio < 0.88:
            self._rasterize(need)

    # --- zoom / pan ------------------------------------------------------
    def _can_pan(self):
        """True when the scene is larger than the viewport in either axis, i.e.
        there is somewhere to scroll to: once a figure is drawn, always (the
        scene's room past the figure, :meth:`_update_scene_rect`), so a view that
        pans by drag shows the hand at Fit too."""
        h = self.view.horizontalScrollBar()
        v = self.view.verticalScrollBar()
        return h.minimum() != h.maximum() or v.minimum() != v.maximum()

    def _restore_pan_cursor(self):
        """Set the viewport cursor for the active mode. fitInView / resetTransform
        / scale otherwise leave it as a plain arrow until the next mouse press.
        From the current state alone: the pan tool on (or Space held) → open hand;
        box-zoom → cross; a tool's cursor hook (:meth:`set_cursor_hook`) next; an
        editor preview (:meth:`enable_hand`) with the hand off → the arrow, never
        the hand; a pick-enabled view (Inputs) → a standard arrow (select) rather
        than the pan grab; otherwise (a view that pans by drag) → open hand."""
        override = None
        if (self._cursor_hook is not None and not self._zoom_box_mode
                and not self.pan_mode()):
            override = self._cursor_hook()
        if self._mid_pan is not None:
            cursor = Qt.ClosedHandCursor     # a middle-button drag under way
        elif self.pan_mode():
            # The open hand while the pan tool is on (the view closes it while a
            # drag scrolls).
            cursor = Qt.OpenHandCursor
        elif self._zoom_box_mode:
            cursor = Qt.CrossCursor
        elif override is not None:
            cursor = override
        elif self._hand_btn is not None:
            # An editor preview with the hand off: a drag edits, never pans, so
            # the cursor is the editing tool's (above) or the arrow — never the
            # hand, however far the view could scroll.
            cursor = Qt.ArrowCursor
        elif self._pick_enabled or not self._nav:
            # A chart does not pan by drag, scroll bar or not.
            cursor = Qt.ArrowCursor
        elif self._can_pan():
            cursor = Qt.OpenHandCursor
        else:
            cursor = Qt.ArrowCursor
        self.view.viewport().setCursor(cursor)

    def set_pick_enabled(self, on):
        """Enable double-click-to-select on this canvas (the Inputs view). Shows a
        standard arrow (select) cursor instead of the pan/grab hand, plus a hint."""
        self._pick_enabled = bool(on)
        self._restore_pan_cursor()
        self._update_hint()

    def set_click_pick_enabled(self, on):
        """Enable single-click-to-select on this canvas (the editor preview panes):
        a click that isn't part of a pan/zoom-box drag emits `clicked` (not while
        the pan tool pans). Panning and box-zoom still work — only a press that
        moved less than the drag distance picks."""
        self._click_pick_enabled = bool(on)

    def set_cursor_hook(self, hook):
        """Let a tool that edits on this canvas choose the cursor: ``hook()`` returns
        a cursor shape, or None for the canvas's own choice. Asked wherever the
        canvas re-asserts its cursor (after a zoom, a render, a pan), so a tool's
        cross or move cursor is not lost to the pan hand the view puts back."""
        self._cursor_hook = hook
        self._restore_pan_cursor()

    def set_transparent_background(self, on):
        """Raster the figure with no background, so an item drawn UNDER the pixmap
        (the vertex editor's grid dots) shows through behind the plot. The view's
        white shows wherever nothing is drawn, so the picture looks the same."""
        self._transparent = bool(on)

    # --- the coordinate box ----------------------------------------------
    def enable_coords(self):
        """Show the pointer's model coordinates in a box in the corner of the
        visible plot area while the pointer is over the plot (the input editors'
        previews). Rounded to the step one screen pixel allows, unless an editing
        tool fills the box itself (:meth:`set_coord_owner`)."""
        if self._coord_box is None:
            self._coord_box = _CoordBox(self.view.viewport())
            for bar in (self.view.horizontalScrollBar(), self.view.verticalScrollBar()):
                bar.valueChanged.connect(lambda *_: self._place_coord_box())
                bar.rangeChanged.connect(lambda *_: self._place_coord_box())
        return self._coord_box

    def set_coord_owner(self, owner):
        """An editing tool (the vertex editor) supplies the box's values — the
        snapped point rather than the pointer — through :meth:`show_coords`."""
        self._coord_owner = bool(owner)

    def show_coords(self, x, y, kind=None, avoid=(), extra=None):
        """Show coordinates ``x`` and ``y`` (already formatted) in the box, with the
        marker of the snap ``kind`` that placed them; ``avoid``: viewport points
        the box must not cover (the pointer, the point being placed). ``extra`` is
        a second line under them (a segment's length and angle)."""
        box = self.enable_coords()
        box.set_values(x, y, kind, extra)
        self._coord_avoid = tuple(p for p in avoid if p is not None)
        self._place_coord_box()
        box.show()
        box.raise_()

    def hide_coords(self):
        if self._coord_box is not None:
            self._coord_box.hide()
            self._coord_box.plain = ""

    def coords_plain(self):
        """What the box shows, without its padding ("" when hidden)."""
        box = self._coord_box
        return box.plain if box is not None and box.isVisible() else ""

    def coord_box(self):
        return self._coord_box

    def _visible_plot_rect(self):
        """The part of the plot's axes on screen, in viewport pixels: the box's
        corner. While zoomed in that is the viewport itself, so the box stays put
        through a pan."""
        from PySide6.QtCore import QRect
        vp = self.view.viewport().rect()
        m = self.scene_transform()
        if m is None:
            return vp
        r = self.view.mapFromScene(m[2]).boundingRect().intersected(vp)
        return r if r.width() > 40 and r.height() > 20 else QRect(vp)

    def _place_coord_box(self):
        box = self._coord_box
        if box is None:
            return
        area = self._visible_plot_rect()
        m = box.MARGIN
        left = QPoint(area.left() + m, area.bottom() - m - box.height() + 1)
        rect = box.rect().translated(left)
        # The pointer (or the point being placed) under the box: the box moves to
        # the lower-right corner while that is so.
        if any(rect.adjusted(-6, -6, 6, 6).contains(p) for p in self._coord_avoid):
            left = QPoint(area.right() - m - box.width() + 1, left.y())
        box.move(left)

    def _plain_coords(self, vp_point):
        """The box for a preview with no editing tool: the pointer's coordinates
        over the plot, rounded to the step one pixel allows; hidden off it."""
        hit = self._viewport_to_data(vp_point)
        if hit is None:
            self.hide_coords()
            return
        off = self._viewport_to_data(vp_point + QPoint(8, 0), clip=False)
        from .vertex_edit import round_step, round_to
        step = round_step(math.hypot(off[0] - hit[0], off[1] - hit[1]) / 8.0
                          if off else 0.0)
        places = max(0, -int(math.floor(math.log10(step) + 1e-9))) if step else 2
        self.show_coords(f"{round_to(hit[0], step):.{places}f}",
                         f"{round_to(hit[1], step):.{places}f}", avoid=(vp_point,))

    def refresh_cursor(self):
        """Re-assert the cursor for the current mode (and the cursor hook's say)."""
        self._restore_pan_cursor()

    def zoom_box_active(self):
        """True while the zoom-to-box tool has the drag."""
        return self._zoom_box_mode

    def _update_hint(self):
        """The double-click hint is shown only when picking is active — i.e. on
        the Inputs view and not while the zoom-box tool has taken over the drag.
        A chart has no toolbar to show it in."""
        if self._hint_label is not None:
            self._hint_label.setVisible(self._pick_enabled and not self._zoom_box_mode)

    def _toggle_zoom_box(self, on):
        """Switch between the view's own drag (a pan, or in an editor preview
        nothing — see :meth:`_apply_drag_mode`) and drag-a-rectangle zoom
        (RubberBandDrag). Stays active until toggled off, so several box-zooms can
        be done in a row. Turning it on turns the hand off: one drag tool at a
        time."""
        self._zoom_box_mode = on
        if on and self._hand_on:
            self.set_hand(False)                      # one drag tool at a time
        self._apply_drag_mode()
        self._restore_pan_cursor()
        self._update_hint()

    def _on_rubber_band(self, rect, from_pt, to_pt):
        """Capture the rubber-band extent while dragging and, on release, zoom to
        it. On release the rect is null and the end-points come back null too, so
        the scene rect is remembered from the last non-null update. Tiny bands
        (an accidental click) are ignored."""
        if not rect.isNull():
            self._band_scene = QRectF(from_pt, to_pt).normalized()
            return
        band, self._band_scene = self._band_scene, None
        if self._zoom_box_mode and band is not None \
                and band.width() > 2 and band.height() > 2:
            self.view.fitInView(band, Qt.KeepAspectRatio)
            self._schedule_refine()

    def fit(self):
        # The figure is sized to the viewport, so the whole plot already spans the
        # canvas at 100%. Force a fresh 1:1 render at the current size (resetTransform
        # happens inside _render_current) — not fitInView, whose fractional scale
        # (~0.99) smooth-scales the bitmap and softens it. Immediate (not debounced):
        # the Fit button should respond at once.
        if self._pixitem is None:
            return
        self._render_timer.stop()
        self._rendered_vp = None        # force a re-render even at the current size
        self._render_current()
        self._restore_pan_cursor()

    #: ``callable(factor, viewport_point) -> bool``, or None: a preview that sets
    #: its range itself while it has no data takes the wheel and the pinch first
    #: (an empty profile or polygon editor, Norm 1072a); False zooms as usual.
    range_zoom = None

    def _range_zoomed(self, factor, vp_point):
        hook = self.range_zoom
        return bool(hook is not None and hook(factor, vp_point))

    def _zoom_about_middle(self, factor):
        """Scale the view by ``factor`` about the middle of what it shows: the
        zoom buttons' anchor. Not the view's own anchor: that is the pointer (for
        the wheel and a pinch), and with the pointer on a button Qt falls back to
        a centre it remembers from the last scroll, which a redraw at a new size
        (the dialog opening, a splitter dragged, an edit redrawn) leaves stale —
        the first click then zoomed somewhere else entirely."""
        vp = self.view.viewport().rect()
        if self._range_zoomed(factor, QPoint(vp.width() // 2, vp.height() // 2)):
            return
        inv, _ok = self.view.viewportTransform().inverted()
        middle = inv.map(QPointF(vp.width() / 2.0, vp.height() / 2.0))
        # Consecutive clicks keep the middle they started from: the scroll bars
        # hold whole pixels, so a middle read back from them would creep a pixel
        # per click. A pan since then moves it further than that, and wins.
        kept = getattr(self, "_zoom_middle", None)
        k = self.view.transform().m11() or 1.0
        if kept is not None and (abs(kept.x() - middle.x()) * k <= 1.5
                                 and abs(kept.y() - middle.y()) * k <= 1.5):
            middle = kept
        anchor = self.view.transformationAnchor()
        self.view.setTransformationAnchor(QGraphicsView.NoAnchor)
        try:
            self.view.scale(factor, factor)
            self.view.centerOn(middle)
        finally:
            self.view.setTransformationAnchor(anchor)
        self._zoom_middle = middle

    def zoom_in(self):
        if not self._nav:
            return                       # a chart is always shown fitted
        self._zoom_about_middle(ZOOM_STEP)
        self._schedule_refine()
        self._restore_pan_cursor()

    def zoom_out(self):
        if not self._nav:
            return
        self._zoom_about_middle(1 / ZOOM_STEP)
        self._schedule_refine()
        self._restore_pan_cursor()

    def hideEvent(self, event):
        # Where the view stands as it is hidden (another tab chosen): put back
        # when it is shown again (showEvent).
        if self._rendered_vp is not None:
            self._hidden_scroll = (self.view.horizontalScrollBar().value(),
                                   self.view.verticalScrollBar().value())
        super().hideEvent(event)

    def showEvent(self, event):
        super().showEvent(event)
        # Shown again: Qt re-centers a view as it is shown, on the point it last
        # recorded as the middle or, with the pointer over it, on the point last
        # under the pointer. The fitted view is set by its scroll bars, which Qt
        # does not record, so a tab first drawn while hidden came back with the
        # figure's corner in the middle of the pane. Put the view back where it
        # stood when hidden: the fitted view, or the user's zoom and pan.
        saved, self._hidden_scroll = self._hidden_scroll, None
        if saved is not None:
            self.view.horizontalScrollBar().setValue(saved[0])
            self.view.verticalScrollBar().setValue(saved[1])
        # First time shown (hidden result tab) or shown at a new size: schedule a
        # (debounced) render. _render_current no-ops if the size is unchanged, so
        # switching to an already-rendered tab keeps its pixmap and any zoom.
        self._schedule_render()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._update_scene_rect()
        # The figure is sized to the viewport, so a resize re-lays it out at the new
        # size (debounced, coalescing a drag) — see _schedule_render / _render_current.
        self._schedule_render()

    def eventFilter(self, obj, event):
        if obj is self.view and event.type() in (QEvent.KeyPress, QEvent.KeyRelease,
                                                 QEvent.ShortcutOverride):
            if self.pan_key(event):
                return True
            return super().eventFilter(obj, event)
        if obj is self.view.viewport() and self._right_click(event):
            return True
        if obj is self.view.viewport() and self._nav and self._middle_pan(event):
            return True
        if (self._coord_box is not None and not self._coord_owner
                and obj is self.view.viewport()):
            if event.type() == QEvent.MouseMove:
                self._plain_coords(event.position().toPoint())
            elif event.type() == QEvent.Leave:
                self.hide_coords()
        if obj is self.view.viewport() and event.type() == QEvent.Resize:
            self._note_resize(event)
            if not self._nav:
                # Whatever moves the viewport's edge (a style's bar showing or
                # hiding as the range comes and goes), the scene stays exactly as
                # wide as it: never a sideways range.
                self._update_scene_rect()
        if obj is self.view.viewport() and event.type() == QEvent.Enter:
            self._restore_pan_cursor()   # whatever changed while the pointer was away
        if (obj is self.view.viewport() and not self._nav
                and event.type() in (QEvent.NativeGesture, QEvent.Wheel)):
            if event.type() == QEvent.Wheel:
                self._chart_wheel(event)  # up and down only, a tall chart
            return True                  # a chart never zooms
        if obj is self.view.viewport() and event.type() == QEvent.NativeGesture:
            # Trackpad pinch-to-zoom (macOS): value() is the incremental
            # magnification — positive when spreading fingers (zoom in), negative
            # when pinching (zoom out), anchored under the cursor.
            if event.gestureType() == Qt.ZoomNativeGesture:
                factor = 1.0 + event.value()
                if factor > 0 and self._range_zoomed(factor, event.position().toPoint()):
                    return True
                if factor > 0:
                    self.view.scale(factor, factor)
                    self._schedule_refine()
                    self._restore_pan_cursor()
                return True
            return False
        if obj is self.view.viewport() and event.type() == QEvent.Wheel:
            # The wheel zooms about the pointer, always, whatever tool is on (Norm
            # 1021a): a mouse and a trackpad's two-finger scroll alike, since many
            # Mac mice report smooth (pixel) scrolling just as a trackpad does and
            # nothing tells the two apart. Panning is a drag (the middle button
            # anywhere; in an editor preview the hand or Space). The zoom follows
            # the distance scrolled: ZOOM_STEP per wheel notch (120), a fraction of
            # it per small trackpad step. The glide after a flick is not taken, so
            # the zoom stops when the fingers do. Sideways scrolling does nothing.
            # Pinch arrives as a NativeGesture, handled above.
            if event.phase() == Qt.ScrollMomentum:
                return True
            dy = event.angleDelta().y() or 2 * event.pixelDelta().y()
            if dy:
                factor = ZOOM_STEP ** (dy / 120.0)
                if self._range_zoomed(factor, event.position().toPoint()):
                    return True
                self.view.scale(factor, factor)
                self._schedule_refine()
                self._restore_pan_cursor()
            return True
        if (obj is self.view.viewport()
                and event.type() == QEvent.MouseButtonDblClick
                and event.button() == Qt.LeftButton and not self._zoom_box_mode
                and not self.pan_mode()):
            self._emit_pick(event.position().toPoint())
            return True
        if obj is self.view.viewport() and not self._zoom_box_mode:
            # A press pans only once the pointer has gone the drag distance: the
            # view's hand drag would scroll on the first pixel, so a click that
            # wobbled a little moved the picture. The held moves are not lost —
            # the first one passed on scrolls by the whole way from the press.
            et = event.type()
            if et == QEvent.MouseButtonPress and event.button() == Qt.LeftButton:
                self._hold_vp = event.position().toPoint()
            elif et == QEvent.MouseButtonRelease and event.button() == Qt.LeftButton:
                self._hold_vp = None
            elif (et == QEvent.MouseMove and self._hold_vp is not None
                  and event.buttons() & Qt.LeftButton):
                if is_click(self._hold_vp, event.position().toPoint()):
                    return True
                self._hold_vp = None
        if (obj is self.view.viewport() and self._click_pick_enabled
                and event.type() == QEvent.MouseButtonPress
                and event.button() == Qt.LeftButton):
            # Remember where the press landed so the matching release can tell a
            # stationary click (a pick) from a pan/box drag. Don't consume — the
            # view still needs the press to start a pan (ScrollHandDrag).
            self._press_vp = event.position().toPoint()
        if (obj is self.view.viewport() and self._click_pick_enabled
                and event.type() == QEvent.MouseButtonRelease
                and event.button() == Qt.LeftButton and not self._zoom_box_mode):
            press, self._press_vp = self._press_vp, None
            rel = event.position().toPoint()
            # A click that barely moved is a pick; a drag (pan) is not. Threshold in
            # viewport px so it's zoom-independent.
            if press is not None and is_click(press, rel) and not self.pan_mode():
                self._emit_click_pick(rel)
            # Don't consume — let the view finish its own release handling.
        if (obj is self.view.viewport() and self._pick_enabled
                and event.type() == QEvent.MouseButtonRelease):
            # ScrollHandDrag resets the cursor to the open hand on release; re-assert
            # the select cursor after Qt's own handler runs. Don't consume the event.
            QTimer.singleShot(0, self._restore_pan_cursor)
        return super().eventFilter(obj, event)

    def _right_click(self, event):
        """The right button on the plot is the Save image… menu's and nothing
        else's: its press, release and double-click are kept from the view, which
        would start a zoom box on any button, and from the picks; the context-menu
        event that follows (on the press on macOS, where a Ctrl-click arrives as a
        right-click, and on the release on Windows) opens the menu. True when the
        event was the right button's.

        An editing tool's own filter on the viewport (the vertex editor's) sees
        the events first and acts on the left button only, so a right-click
        leaves an edit or a drawing in progress exactly as it was."""
        t = event.type()
        if t in (QEvent.MouseButtonPress, QEvent.MouseButtonRelease,
                 QEvent.MouseButtonDblClick):
            return event.button() == Qt.RightButton
        if t == QEvent.ContextMenu:
            self._show_context_menu(event.globalPos())
            return True
        return False

    # --- pick (double-click to edit) -------------------------------------
    def _emit_pick(self, vp_point):
        """Map a viewport double-click to axes data coords and emit `picked`,
        with a tolerance set from a ~12px offset so picking stays pixel-accurate
        at any zoom (more zoomed in → tighter tolerance)."""
        hit = self._viewport_to_data(vp_point)
        if hit is None:
            return
        x, y = hit
        off = self._viewport_to_data(vp_point + QPoint(12, 0))
        tol = math.hypot(x - off[0], y - off[1]) if off else 0.0
        self.picked.emit(x, y, tol)

    def _emit_click_pick(self, vp_point, tol_px=8):
        """Map a single-click viewport point to axes data coords and emit `clicked`,
        with a tolerance from an `tol_px`-pixel offset — so the ~8px pick radius is
        expressed in data units at the CURRENT zoom (zoomed in → tighter tolerance →
        precise fine picks). Silent when the click falls outside the main axes."""
        hit = self._viewport_to_data(vp_point)
        if hit is None:
            return
        x, y = hit
        off = self._viewport_to_data(vp_point + QPoint(tol_px, 0))
        tol = math.hypot(x - off[0], y - off[1]) if off else 0.0
        self.clicked.emit(x, y, tol)

    def _viewport_to_data(self, vp_point, clip=True):
        """Map a point in viewport pixels to (x, y) in the main axes' data coords,
        or None if there's no figure or the click falls outside the axes. Goes
        viewport → scene → figure fraction → display px → data; the transFigure /
        transData pair is DPI-independent so it works at the current render DPI.

        ``clip=False`` maps a point outside the axes too, for a vertex being dragged
        past the plot's edge: the drag has to keep following the pointer there."""
        ax = self._main_axes()
        if ax is None or self._pixitem is None:
            return None
        scene_pt = self.view.mapToScene(vp_point)
        w_in, h_in = self.figure.get_size_inches()
        W, H = w_in * BASE_DPI, h_in * BASE_DPI
        if W <= 0 or H <= 0:
            return None
        # scene origin is top-left, y down; Matplotlib figure fraction is y up.
        disp = self.figure.transFigure.transform(
            (scene_pt.x() / W, 1.0 - scene_pt.y() / H))
        if clip:
            try:
                bb = ax.get_window_extent()
                pad = 6.0
                if not (bb.x0 - pad <= disp[0] <= bb.x1 + pad
                        and bb.y0 - pad <= disp[1] <= bb.y1 + pad):
                    return None
            except Exception:
                pass
        x, y = ax.transData.inverted().transform(disp)
        return float(x), float(y)

    def data_to_viewport(self, x, y):
        """The viewport pixel (QPoint) where data point (x, y) of the main axes is
        drawn at the current zoom and pan, or None before the first render. The
        inverse of :meth:`_viewport_to_data`, through the same scene map the
        overlays use (:meth:`scene_transform`)."""
        m = self.scene_transform()
        if m is None:
            return None
        A, b, _rect = m
        sx = A[0, 0] * x + A[0, 1] * y + b[0]
        sy = A[1, 0] * x + A[1, 1] * y + b[1]
        return self.view.mapFromScene(QPointF(float(sx), float(sy)))


class _Caption(QLabel):
    """A preview's caption, as tall at any width as the tallest of its own text
    and the lines shown in its place (the vertex editor's drawing line), so
    switching between them never moves the plot's bottom edge.

    Its height is asked of the layout like any wrapped label's, never pinned to a
    measured size: a pinned height taken before the dialog was first laid out was
    the unlaid-out label's 480 px, which took the preview's room."""

    # The dialog's own text size, in dark gray: the gray 11 px it was could hardly
    # be read (Norm 1059a).
    STYLE = "color: #333333;"

    def __init__(self, text, parent=None):
        super().__init__(text, parent)
        self.setWordWrap(True)
        self.setStyleSheet(self.STYLE)
        # Under the plot, whatever the reserved height: a shorter line sits at the
        # top of it, not floating in the middle.
        self.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        self._alternates = [text]        # its own text, whatever is shown now
        self._probe = None

    def add_alternate(self, text):
        if text and text not in self._alternates:
            self._alternates.append(text)
            self.updateGeometry()

    def heightForWidth(self, width):
        h = super().heightForWidth(width)
        if self._probe is None:
            self._probe = QLabel()
            self._probe.setWordWrap(True)
            self._probe.setStyleSheet(self.STYLE)
        self._probe.setFont(self.font())
        for text in self._alternates:
            self._probe.setText(text)
            self._probe.ensurePolished()
            h = max(h, self._probe.heightForWidth(width))
        return h


class PreviewPane(QWidget):
    """A debounced live preview for the input editors: an ``MplCanvas`` plus an
    optional caption, driven by a per-editor ``draw(ax)`` hook that renders the full
    cross-section with the object being edited highlighted (the shared mechanism
    behind the profile-line / polygon / starting-circle previews — the Materials
    list-view plots generalized).

    Editors call :meth:`schedule` on any field / table / selection change; renders
    are debounced (so the preview never lags typing) and ride ``render_axes``'
    deferred, viewport-sized path. The ``draw`` hook reads the editor's LIVE pending
    state, so the picture always reflects the latest edit. If the hook raises — a
    half-typed, unparseable row mid-edit — ``MplCanvas`` keeps the last good pixmap,
    so a blank cell never blanks or errors the preview."""

    # Forwarded from the inner canvas: a single click (not a pan/box drag) inside the
    # axes, as (data_x, data_y, tol). Editors connect this to their pick resolver so a
    # click in the preview selects the object/row under it.
    clicked = Signal(float, float, float)

    #: The caption's last sentence in a preview with the pan tool.
    PAN_NOTE = "Pan with the hand or by holding Space."

    def __init__(self, draw_fn, caption=None, debounce_ms=140, dxf=True, parent=None,
                 coords=True, hand=True, nav=True):
        super().__init__(parent)
        self._draw_fn = draw_fn
        self._dxf = dxf
        # A section (``coords`` and ``nav``) has its axes labeled x and y, with
        # the model's length unit when it declares one (set_length_unit).
        self._section = bool(coords and nav)
        self._length_unit = None
        # ``nav`` False: a chart (a time series), with no toolbar, zoom or pan
        # (see MplCanvas); it then has no pan tool either.
        self.canvas = MplCanvas(nav=nav)
        self.canvas.set_click_pick_enabled(True)   # click-to-select in the preview
        # The pointer's model coordinates in the corner of the plot (``coords``:
        # False for a preview that is not a section, such as a time series).
        if coords:
            self.canvas.enable_coords()
        # An editor's preview: a drag edits (selects, moves, places), and panning
        # is the hand's or Space's. ``hand`` False for a preview where nothing is
        # edited with the pointer (a generator's result), where a drag pans as in
        # the main window.
        if hand and nav:
            self.canvas.enable_hand()
            if caption:
                caption = f"{caption.rstrip()} {self.PAN_NOTE}"
        self.canvas.clicked.connect(self.clicked)   # re-expose at the pane level
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        v.addWidget(self.canvas, 1)
        self._caption = None
        if caption:
            cap = _Caption(caption)
            v.addWidget(cap)
            self._caption = cap
            self._caption_text = caption
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(debounce_ms)
        self._timer.timeout.connect(self._render)

    def add_caption_alternate(self, text):
        """A line that will be shown in place of the caption (the vertex editor's
        drawing line): the caption is kept as tall as the taller of the two, so
        swapping them never resizes the plot."""
        if self._caption is not None:
            self._caption.add_alternate(text)

    def set_caption_override(self, text):
        """Show ``text`` in place of the caption (the vertex editor's line while a
        new item is drawn), or put the caption back with None. The caption's height
        does not change (see :class:`_Caption`)."""
        cap = self._caption
        if cap is None:
            return
        if text is None:
            cap.setText(self._caption_text)
            return
        cap.add_alternate(text)
        cap.setText(text)

    def caption_text(self):
        """The caption as it reads now."""
        return self._caption.text() if self._caption is not None else ""

    def reserve_caption(self, width):
        """Reserve the caption's full wrapped height at ``width``, and return it.

        A wrapped caption's height depends on how wide it is allowed to be, which no
        layout minimum knows until someone asks. Without this the pane's minimum
        covers the canvas alone and the last line of the caption is cut off along the
        bottom edge — the words are there, just not visible. Reserving the height
        makes a tight layout shrink the canvas instead, and lets the dialog's own
        minimum account for the caption."""
        if self._caption is None:
            return 0
        height = self._caption.heightForWidth(width)
        if height < 0:
            height = self._caption.sizeHint().height()
        self._caption.setMinimumHeight(height)
        return height

    def schedule(self):
        """(Re)start the debounce so a burst of edits coalesces into one render."""
        self._timer.start()

    def refresh_now(self):
        """Render immediately (skip the debounce) — used for the first paint."""
        self._timer.stop()
        self._render()

    #: The editor's start view (``studio.editors._StartView``) when it has one, a
    #: profile or polygon editor: while that preview has no point, its range is
    #: the start view's box.
    start_view = None

    def shown_range(self):
        """The part of the section on screen, ``(x0, x1, y0, y1)`` in model units:
        the plot's limits cut to the viewport. None before the first render."""
        c = self.canvas
        ax = c._main_axes()
        if ax is None or c._pixitem is None:
            return None
        (ax0, ax1), (ay0, ay1) = ax.get_xlim(), ax.get_ylim()
        vp = c.view.viewport().rect()
        a = c._viewport_to_data(QPoint(0, vp.height()), clip=False)
        b = c._viewport_to_data(QPoint(vp.width(), 0), clip=False)
        if a is None or b is None:
            return ax0, ax1, ay0, ay1
        return max(ax0, a[0]), min(ax1, b[0]), max(ay0, a[1]), min(ay1, b[1])

    def set_view_range(self, x0, x1, y0):
        """Show x from ``x0`` to ``x1`` with ``y0`` at the bottom (the toolbar's
        View…, Norm 1105a). The scale is the same in x and y, so the top follows
        from the plot's shape. An empty profile or polygon preview takes it as its
        range and draws its axes there, so a point anywhere in it can be clicked;
        any other preview zooms to it, as a zoom box does. False when there is
        nothing drawn yet or the range is empty."""
        c = self.canvas
        ax = c._main_axes()
        if ax is None or c._pixitem is None or not x1 > x0:
            return False
        sv = self.start_view
        if sv is not None and sv.empty:
            bb = ax.get_window_extent()
            r = bb.height / bb.width if bb.width > 0 else 0.5
            sv.box = ((x0, x1), (y0, y0 + (x1 - x0) * r))
            sv.exact = True
            sv._anchor = None
            c.fit()
            self.schedule()
            return True
        m = c.scene_transform()
        vp = c.view.viewport().rect()
        if m is None or vp.width() <= 0:
            return False
        y1 = y0 + (x1 - x0) * vp.height() / vp.width()
        A, b, _rect = m

        def scene(x, y):
            return QPointF(float(A[0, 0] * x + A[0, 1] * y + b[0]),
                           float(A[1, 0] * x + A[1, 1] * y + b[1]))
        c.view.fitInView(QRectF(scene(x0, y0), scene(x1, y1)).normalized(),
                         Qt.KeepAspectRatio)
        c._schedule_refine()
        return True

    def set_length_unit(self, unit):
        """The model's length unit for the axis labels ("x (ft)", "y (ft)"), or
        None for a model that declares no unit system (plain "x" and "y")."""
        self._length_unit = unit or None

    def _draw_section(self, ax):
        self._draw_fn(ax)
        unit = self._length_unit
        ax.set_xlabel(f"x ({unit})" if unit else "x")
        ax.set_ylabel(f"y ({unit})" if unit else "y")

    def _render(self):
        # Every redraw after an edit keeps the user's zoom and pan; Fit re-frames.
        draw = self._draw_section if self._section else self._draw_fn
        self.canvas.render_axes(draw, dxf=self._dxf, keep_view=True)
