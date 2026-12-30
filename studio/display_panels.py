"""Per-plot-type display-options panels for the context-sensitive Display dock.

Display options vary by plot type and are *not* solve inputs, so each result view
has its own small panel of controls. A panel only holds widgets, exposes the
current values via ``options()``, and emits ``changed`` when any control moves;
the main window re-renders the associated view (no re-solve) in response.

Every control here maps to a keyword argument the underlying ``plot_*`` function
already accepts. Styling that those functions hardcode (colors, line widths,
fonts, fills) is not exposed yet — that arrives with the Phase 5 ``StyleConfig``.
"""

from __future__ import annotations

import numpy as np
from matplotlib import colormaps as _mpl_colormaps
from PySide6.QtCore import QSize, QTimer, Signal
from PySide6.QtGui import QIcon, QImage, QPixmap
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDoubleSpinBox, QFormLayout, QSpinBox, QWidget,
)

from xslope.colormaps import FS_RAMP_CHOICES, RAMP_CHOICES
from xslope.plot_fem import (PORE_PRESSURE_CMAP,
                              SHEAR_STRAIN_LABEL, SSRM_CURVE_LABEL)
from .dialogs import SEEP_VARIABLES

# Size of the gradient preview swatch shown beside each colormap name.
_CMAP_ICON_SIZE = QSize(72, 14)

# FEM · Solution plot types (one shown at a time). plot_fem_results also supports
# displace_mag / stress / strain / yield, but those are diagnostic and omitted here.
# The strain entry is named from SHEAR_STRAIN_LABEL, the one name the colorbar
# beside it and the report's caption for the same figure also carry: this list
# read "Shear strain", which is neither that name nor the name of the other
# strain field it could be confused with.
# The fourth is not a field: it is the strength reduction run's own trials, the
# maximum displacement of each against its F, drawn from the run record
# (SSRM_CURVE_LABEL, the one name the plot, this list and the report use).
# The pore pressure each element is given is not here: it is an input, the same
# at every F, and is drawn on the FEM · Mesh view (FeDataDisplayPanel).
# The report prints these same four plots, under these same names, in this same
# order (xslope.report.FEM_PANELS) — held together by
# test_fem_panels_mirror_the_fem_view. The deformation entry read "Deformation"
# while the report captioned the same plot "Deformed mesh".
FEM_PLOT_TYPES = [
    ("shear_strain", SHEAR_STRAIN_LABEL),
    ("deformation", "Deformed mesh"),
    ("displace_vector", "Displacement vectors"),
    ("ssrm_curve", SSRM_CURVE_LABEL),
]


# Minimum width for spin boxes so the value isn't clipped by the up/down arrows
# (notably 3-decimal values like "0.050").
_SPIN_MIN_W = 78


def _dspin(lo, hi, val, step, decimals=2, suffix=""):
    s = QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(decimals)
    s.setSingleStep(step)
    s.setValue(val)
    if suffix:
        s.setSuffix(suffix)
    s.setMinimumWidth(_SPIN_MIN_W)
    return s


def _ispin(lo, hi, val, suffix="", step=1):
    s = QSpinBox()
    s.setRange(lo, hi)
    s.setValue(val)
    s.setSingleStep(step)
    if suffix:
        s.setSuffix(suffix)
    s.setMinimumWidth(_SPIN_MIN_W)
    return s


def _add_legend_controls(panel, form):
    """Append the shared legend controls to a panel's form, grouped: a 'Legend'
    on/off toggle first, then 'Auto legend columns' + an explicit 'Legend columns'
    count + a 'Legend frame' toggle. All wired to ``panel._emit``. When Legend is
    off the layout controls disable. Stashes the widgets and exposes the values via
    ``_legend_option`` / ``_legend_frame_option`` / ``_show_legend_option``."""
    legend = QCheckBox("Legend")                 # on/off; heads the legend group
    legend.setChecked(True)
    auto = QCheckBox("Auto legend columns")
    auto.setChecked(True)
    ncol = _ispin(1, 12, 3)
    frame = QCheckBox("Legend frame")            # frameless by default
    frame.setChecked(False)
    form.addRow("", legend)
    form.addRow("", auto)
    form.addRow("Legend columns", ncol)
    form.addRow("", frame)

    def sync(*_):
        on = legend.isChecked()
        auto.setEnabled(on)
        frame.setEnabled(on)
        ncol.setEnabled(on and not auto.isChecked())

    legend.toggled.connect(sync)
    legend.toggled.connect(panel._emit)
    auto.toggled.connect(sync)
    auto.toggled.connect(panel._emit)
    ncol.valueChanged.connect(panel._emit)
    frame.toggled.connect(panel._emit)
    sync()
    panel._show_legend = legend
    panel._legend_auto = auto
    panel._legend_ncol = ncol
    panel._legend_frame = frame


def _legend_option(panel):
    """The legend_ncol value for a panel built with _add_legend_controls:
    "auto" when the Auto box is checked, else the explicit column count."""
    return "auto" if panel._legend_auto.isChecked() else panel._legend_ncol.value()


def _legend_frame_option(panel):
    """Whether the legend frame is shown (panels built with _add_legend_controls)."""
    return panel._legend_frame.isChecked()


def _add_title_toggle(panel, form):
    """Prepend a 'Title' on/off checkbox (on) to a panel's form, wired to
    ``panel._emit`` — every plot type can hide its title. Read via
    ``_show_title_option``. Also initializes ``panel._show_legend = None``; panels
    that draw a legend add their own 'Legend' toggle grouped with the legend
    controls (via ``_add_legend_controls`` or inline)."""
    title = QCheckBox("Title")
    title.setChecked(True)
    form.addRow("", title)
    title.toggled.connect(panel._emit)
    panel._show_title = title
    panel._show_legend = None


def _show_title_option(panel):
    """Whether the title is shown (panels built with _add_title_toggle)."""
    return panel._show_title.isChecked()


def _show_legend_option(panel):
    """Whether the legend is shown (True when the panel has no legend toggle)."""
    lg = getattr(panel, "_show_legend", None)
    return lg is None or lg.isChecked()


def _cmap_icon(name):
    """A horizontal gradient swatch of colormap ``name`` as a QIcon, so the
    selector previews each ramp the way the screenshot does."""
    w, h = _CMAP_ICON_SIZE.width(), _CMAP_ICON_SIZE.height()
    cmap = _mpl_colormaps[name]
    row = (cmap(np.linspace(0.0, 1.0, w)) * 255).astype(np.uint8)   # (w, 4) RGBA
    arr = np.ascontiguousarray(np.broadcast_to(row, (h, w, 4)))     # (h, w, 4)
    img = QImage(arr.data, w, h, 4 * w, QImage.Format_RGBA8888).copy()
    return QIcon(QPixmap.fromImage(img))


def _make_cmap_combo(default, choices=RAMP_CHOICES):
    """A QComboBox of the curated color ramps (``choices``), each shown with a gradient
    preview, with ``default`` (a matplotlib colormap name) pre-selected.
    ``currentData()`` returns the selected colormap name to pass through as ``cmap=…``."""
    combo = QComboBox()
    combo.setIconSize(_CMAP_ICON_SIZE)
    names = [name for name, _ in choices]
    for name, label in choices:
        combo.addItem(_cmap_icon(name), label, name)
    if default not in names:   # keep an off-list default selectable
        combo.addItem(_cmap_icon(default), default, default)
    combo.setCurrentIndex(combo.findData(default))
    return combo


class _CheckboxPanel(QWidget):
    """Base for panels that are just a column of checkboxes (plus, optionally, the
    shared legend controls). Subclasses list ``_FIELDS`` as ``(key, label,
    default)`` and set ``_WITH_LEGEND`` to add the legend column controls; values
    are read via ``options()``."""

    changed = Signal()
    _FIELDS = ()
    _WITH_LEGEND = False

    def __init__(self, parent=None):
        super().__init__(parent)
        form = QFormLayout(self)
        _add_title_toggle(self, form)
        self._boxes = {}
        for key, label, default in self._FIELDS:
            box = QCheckBox(label)
            box.setChecked(default)
            box.toggled.connect(self._emit)
            form.addRow("", box)
            self._boxes[key] = box
        if self._WITH_LEGEND:
            _add_legend_controls(self, form)

    def _emit(self, *_):
        self.changed.emit()

    def options(self):
        d = {key: box.isChecked() for key, box in self._boxes.items()}
        d["show_title"] = _show_title_option(self)
        d["show_legend"] = _show_legend_option(self)
        if self._WITH_LEGEND:
            d["legend_ncol"] = _legend_option(self)
            d["legend_frame"] = _legend_frame_option(self)
        return d


class SolutionDisplayPanel(_CheckboxPanel):
    """Display options for an LEM solution plot."""
    _WITH_LEGEND = True
    _FIELDS = (
        ("slice_numbers", "Slice numbers", False),
        ("tension_crack", "Tension crack", True),
        ("seep_contours", "Seepage contours", True),
    )


class SearchDisplayPanel(_CheckboxPanel):
    """Display options for an LEM auto-search plot."""
    _WITH_LEGEND = True
    _FIELDS = (("highlight_fs", "Highlight critical surface", True),
               ("color_by_fs", "Color search results", False))

    def __init__(self, parent=None):
        super().__init__(parent)
        box = self._boxes["color_by_fs"]
        box.setToolTip("Color the trial surfaces and circle centers by factor of safety.")
        self.cmap = _make_cmap_combo("Spectral", FS_RAMP_CHOICES)
        self.cmap.setToolTip("Color ramp, with the lowest factor of safety at the left.")
        self.cmap.setEnabled(box.isChecked())
        box.toggled.connect(self.cmap.setEnabled)
        self.cmap.currentIndexChanged.connect(self._emit)
        form = self.layout()
        row, _role = form.getWidgetPosition(box)
        form.insertRow(row + 1, "Color ramp", self.cmap)

    def options(self):
        return {**super().options(), "cmap": self.cmap.currentData()}


class ReliabilityDisplayPanel(_CheckboxPanel):
    """Display options for an LEM reliability plot — just the legend controls (the
    plot itself has no other toggles)."""
    _WITH_LEGEND = True


class ReliabilityMcDisplayPanel(_CheckboxPanel):
    """Display options for the Monte Carlo reliability FS histogram: a toggle for
    the fitted normal / lognormal overlays (plus the shared title/legend toggles,
    which the Convergence sub-tab follows too)."""
    _FIELDS = (("show_fits", "Fitted normal / lognormal overlays", True),)

    def set_sub_tab(self, which):
        """Gray what the showing sub-tab ignores: the overlays belong to the
        histogram ("plot") alone, and the title to the two plots — the Table
        ("table") draws neither."""
        self._boxes["show_fits"].setEnabled(which == "plot")
        self._show_title.setEnabled(which in ("plot", "convergence"))


class InputsDisplayPanel(QWidget):
    """Display options for the Inputs view: coordinate labels plus legend column
    layout."""

    changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        form = QFormLayout(self)
        _add_title_toggle(self, form)

        self.label_coords = QCheckBox("Coordinate labels")
        self.coord_size = _ispin(4, 16, 7, suffix=" pt")
        form.addRow("", self.label_coords)
        form.addRow("Coordinate label size", self.coord_size)
        _add_legend_controls(self, form)         # 'Legend' toggle + column layout

        self.label_coords.toggled.connect(self._sync)
        self.label_coords.toggled.connect(self._emit)
        self.coord_size.valueChanged.connect(self._emit)
        self._sync()

    def _sync(self, *_):
        self.coord_size.setEnabled(self.label_coords.isChecked())

    def _emit(self, *_):
        self.changed.emit()

    def options(self):
        return {
            "label_coordinates": self.label_coords.isChecked(),
            "coord_label_size": self.coord_size.value(),
            "legend_ncol": _legend_option(self),
            "legend_frame": _legend_frame_option(self),
            "show_title": _show_title_option(self),
            "show_legend": _show_legend_option(self),
        }


class FeDataDisplayPanel(QWidget):
    """Display options for a Seep · Mesh or FEM · Mesh view (the mesh and that
    engine's boundary conditions). ``include_bc_symbol`` adds the BC symbol-size
    control (FEM only: the seepage plot has no such parameter).
    ``include_pore_pressure`` (FEM only) adds the pore pressure each element is
    given: a box that fills the elements with it in place of the material colors,
    its color ramp, its contour interval (Auto: twenty levels) and the water table
    line. The pore pressure is an input of the finite element run, so it is drawn
    here rather than on the solution."""

    changed = Signal()

    def __init__(self, include_bc_symbol=False, include_pore_pressure=False,
                 parent=None):
        super().__init__(parent)
        form = QFormLayout(self)
        _add_title_toggle(self, form)
        self.show_bc = QCheckBox("Boundary conditions")
        self.show_bc.setChecked(True)
        self.show_nodes = QCheckBox("Show nodes")
        self.label_elements = QCheckBox("Element numbers")
        self.label_nodes = QCheckBox("Node numbers")
        for c in (self.show_bc, self.show_nodes, self.label_elements, self.label_nodes):
            form.addRow("", c)
            c.toggled.connect(self._emit)

        self.alpha = _dspin(0.0, 1.0, 0.6, 0.05)   # match the inputs view's zone opacity
        form.addRow("Fill opacity", self.alpha)
        self.alpha.valueChanged.connect(self._emit)

        self.bc_symbol_size = None
        if include_bc_symbol:
            self.bc_symbol_size = _dspin(0.0, 1.0, 0.03, 0.01, decimals=3)
            form.addRow("BC symbol size", self.bc_symbol_size)
            self.bc_symbol_size.valueChanged.connect(self._emit)

        self.pore_pressure = None
        self._pp_available = True
        if include_pore_pressure:
            self.pore_pressure = QCheckBox("Pore pressure")
            self._pp_tip = (
                "Fill the elements with the pore pressure each one is given, from "
                "its material's u (piezometric line, seepage solution or pore "
                "pressure ratio), in place of the material colors.")
            self.pore_pressure.setToolTip(self._pp_tip)
            self.pp_cmap = _make_cmap_combo(PORE_PRESSURE_CMAP)
            self.pp_cmap.setToolTip("Color ramp for the pore pressure. Dry ground "
                                    "is white.")
            self.pp_interval = _dspin(0.0, 1.0e6, 0.0, 1.0, decimals=2)
            self.pp_interval.setSpecialValueText("Auto")
            self.pp_interval.setToolTip("Contour interval, in the model's pressure "
                                        "units. Auto draws twenty levels.")
            self.water_table = QCheckBox("Water table")
            self.water_table.setChecked(True)
            self.water_table.setToolTip("The piezometric line, or a seepage "
                                        "solution's phreatic surface.")
            form.addRow("", self.pore_pressure)
            form.addRow("Color ramp", self.pp_cmap)
            form.addRow("Contour interval", self.pp_interval)
            form.addRow("", self.water_table)
            self.pore_pressure.toggled.connect(self._emit)
            self.pore_pressure.toggled.connect(self._sync_pore_pressure)
            self.pp_cmap.currentIndexChanged.connect(self._emit)
            self.pp_interval.valueChanged.connect(self._emit)
            self.water_table.toggled.connect(self._emit)
            self._sync_pore_pressure()

        _add_legend_controls(self, form)

    def set_pore_pressure_available(self, available):
        """Dim the Pore pressure box and its controls on a model where no
        material takes a pore pressure (every u is none), where the plot would be
        a white mesh (1138a); live again as soon as one does. The box keeps its
        tick for then."""
        if self.pore_pressure is None:
            return
        self._pp_available = bool(available)
        self.pore_pressure.setEnabled(self._pp_available)
        self.pore_pressure.setToolTip(
            self._pp_tip if self._pp_available else
            "No material takes a pore pressure: every material's u is none.")
        self._sync_pore_pressure()

    def _pp_on(self):
        return (self.pore_pressure is not None and self._pp_available
                and self.pore_pressure.isChecked())

    def _sync_pore_pressure(self, *_):
        on = self._pp_on()
        for w in (self.pp_cmap, self.pp_interval, self.water_table):
            w.setEnabled(on)
        # The material colors are not drawn under the pore pressure.
        self.alpha.setEnabled(not on)

    def _emit(self, *_):
        self.changed.emit()

    def options(self):
        d = {
            "show_bc": self.show_bc.isChecked(),
            "show_nodes": self.show_nodes.isChecked(),
            "label_elements": self.label_elements.isChecked(),
            "label_nodes": self.label_nodes.isChecked(),
            "alpha": self.alpha.value(),
            "legend_ncol": _legend_option(self),
            "legend_frame": _legend_frame_option(self),
            "show_title": _show_title_option(self),
            "show_legend": _show_legend_option(self),
        }
        if self.bc_symbol_size is not None:
            d["bc_symbol_size"] = self.bc_symbol_size.value()
        if self.pore_pressure is not None:
            d["pore_pressure"] = self._pp_on()
            d["pp_cmap"] = self.pp_cmap.currentData()
            d["pp_interval"] = self.pp_interval.value() or None
            d["show_water_table"] = self.water_table.isChecked()
        return d


class SeepDisplayPanel(QWidget):
    """Display options for a seepage solution plot.

    ``transient=True`` tailors the panel for a transient (frame-series) view: the
    'Water levels' overlay defaults ON (the pool visibly drops through a playback —
    the natural reading aid), and the flow-net-only 'Flow lines' + 'Base material'
    controls are OMITTED entirely. A flow net requires divergence-free through-flow,
    which a transient storage-release state is not, so flow-line channels (and the
    base-material channel-count control that sizes them) have no meaning for a
    transient frame; velocity vectors read its instantaneous flow direction instead.
    A steady view keeps every control and defaults Water levels OFF (byte-stable)."""

    changed = Signal()
    # The flow trace's controls: they start, stop or rebuild the animation drawn
    # over the plot, and leave the plot itself alone (no re-render).
    traceChanged = Signal()

    def __init__(self, materials, transient=False, parent=None):
        super().__init__(parent)
        self._transient = bool(transient)
        form = QFormLayout(self)
        _add_title_toggle(self, form)

        self.variable = QComboBox()
        for key, label in SEEP_VARIABLES:
            self.variable.addItem(label, key)

        self.base_mat = QComboBox()
        for i, m in enumerate(materials or []):
            self.base_mat.addItem(f"{i + 1}: {m.get('name', '')}", i + 1)
        if self.base_mat.count() == 0:
            self.base_mat.addItem("1", 1)
        self.base_mat.setToolTip("Reference material for the flow-net "
                                 "(base permeability / number of flow channels). "
                                 "Follows the zone whose conductivity draws the "
                                 "net nearest to squares until you pick one "
                                 "yourself.")
        # The combo FOLLOWS flownet_base_material's pick (suggest_base_mat, called
        # with each rendered solution) until the user chooses a material by hand —
        # ``activated`` fires only on human interaction, so a programmatic suggest
        # never claims the choice for the user.
        self._base_mat_user_set = False
        self.base_mat.activated.connect(self._base_mat_touched)

        self.levels = _ispin(2, 100, 20, step=5)
        self.alpha = _dspin(0.0, 1.0, 0.85, 0.05)   # contour-fill wash opacity
        self.vector_scale = _dspin(0.001, 10.0, 0.05, 0.01, decimals=3)
        self.pad_frac = _dspin(0.0, 1.0, 0.05, 0.01)
        self.cmap = _make_cmap_combo("Spectral_r")
        self.cmap.setToolTip("Color ramp for the filled contours.")
        self.cbar_size = _dspin(0.1, 1.0, 1.0, 0.05)
        self.cbar_size.setToolTip("Length of the color-ramp legend (colorbar) as "
                                  "a fraction of the plot height.")

        self.flowlines = QCheckBox("Flow lines")
        self.flowlines.setChecked(True)
        # Steady only, like Flow lines: a transient run's frames each have their
        # own velocity field, so there is no one field for particles to follow.
        self.flow_trace = QCheckBox("Flow trace")
        self.flow_trace.setToolTip(
            "Animate particles that follow the Darcy velocity over the plot. "
            "Streaks are long where the flow is fast and short where it is slow; "
            "slow zones are sped up (square-root pace) so they still move. "
            "A play bar below the plot pauses it and saves it as an animation.")
        from xslope.plot_seep import FLOW_TRACE_DEFAULTS
        self.trace_particles = _ispin(200, 5000, FLOW_TRACE_DEFAULTS["n_particles"],
                                      step=100)
        self.trace_particles.setToolTip(
            "Streak density: about how many particles are lit at any moment.")
        self.vectors = QCheckBox("Velocity vectors")
        self.fill = QCheckBox("Filled contours")
        self.contour_lines = QCheckBox("Contour lines")
        self.contour_lines.setChecked(True)
        self.contour_lines.setToolTip(
            "Draw the contour lines of the variable shown (for total head, the "
            "equipotential lines of the flow net).")
        self.phreatic = QCheckBox("Phreatic surface")
        self.phreatic.setChecked(True)
        # Water-level overlay: each head/reservoir boundary's instantaneous level
        # (thin waterline + apex-down symbol). ON by default for a transient view (the
        # pool drops as it plays); OFF for a steady view (keeps committed figures
        # byte-stable). Follows the display-panel checkbox conventions + a tooltip.
        self.bc_levels = QCheckBox("Water levels")
        self.bc_levels.setChecked(self._transient)
        self.bc_levels.setToolTip(
            "Draw each head / reservoir boundary's water level for this frame — a thin "
            "waterline + apex-down symbol. On a transient frame the reservoir pool "
            "drops with the schedule; on a steady solution it is the constant level.")

        # The contour toggles sit around the Variable they contour: lines above it,
        # fill below it (Norm). Flow lines + base material are flow-net-only, so a
        # transient view omits them (hidden, not just disabled — they cannot apply).
        # Vectors stay: they read a transient frame's instantaneous flow direction.
        form.addRow("", self.contour_lines)
        form.addRow("Variable", self.variable)
        form.addRow("", self.fill)
        if not self._transient:
            form.addRow("", self.flowlines)
            form.addRow("", self.flow_trace)
        form.addRow("", self.vectors)
        form.addRow("", self.phreatic)
        form.addRow("", self.bc_levels)
        if not self._transient:
            form.addRow("Base material", self.base_mat)
        form.addRow("Contour levels", self.levels)
        form.addRow("Color ramp", self.cmap)
        form.addRow("Colorbar size", self.cbar_size)
        form.addRow("Fill opacity", self.alpha)
        form.addRow("Vector scale", self.vector_scale)
        if not self._transient:
            form.addRow("Trace particles", self.trace_particles)
        form.addRow("Padding", self.pad_frac)
        _add_legend_controls(self, form)

        self.variable.currentIndexChanged.connect(self._on_variable)
        self.base_mat.currentIndexChanged.connect(self._emit)
        self.cmap.currentIndexChanged.connect(self._emit)
        for s in (self.levels, self.alpha, self.vector_scale, self.pad_frac,
                  self.cbar_size):
            s.valueChanged.connect(self._emit)
        for c in (self.flowlines, self.vectors, self.contour_lines, self.fill,
                  self.phreatic, self.bc_levels):
            c.toggled.connect(self._emit)
        self.vectors.toggled.connect(self._sync_enabled)
        self.fill.toggled.connect(self._sync_enabled)
        self.flow_trace.toggled.connect(self._sync_enabled)
        self.flow_trace.toggled.connect(self._emit_trace)
        # Debounced: typing 2500, or a run of arrow clicks, builds one trace, not
        # one for every value on the way.
        self._trace_debounce = QTimer(self)
        self._trace_debounce.setSingleShot(True)
        self._trace_debounce.setInterval(400)
        self._trace_debounce.timeout.connect(self._emit_trace)
        self.trace_particles.valueChanged.connect(self._trace_debounce.start)
        self._sync_enabled()

    def _base_mat_touched(self, *_):
        self._base_mat_user_set = True

    def suggest_base_mat(self, mat_id):
        """Adopt ``flownet_base_material``'s pick unless the user chose by hand.

        Silent (signals blocked): the caller renders with ``options()`` right
        after, so an extra changed-emit would only double the render."""
        if self._base_mat_user_set:
            return
        j = self.base_mat.findData(int(mat_id))
        if j >= 0 and j != self.base_mat.currentIndex():
            self.base_mat.blockSignals(True)
            self.base_mat.setCurrentIndex(j)
            self.base_mat.blockSignals(False)

    def _on_variable(self, *_):
        self._sync_enabled()
        self.changed.emit()

    def _emit(self, *_):
        self.changed.emit()

    def _emit_trace(self, *_):
        self.traceChanged.emit()

    def trace_options(self):
        """The flow trace's state: on (never on a transient view) and its
        particle count. Kept out of :meth:`options`, which is the plot's."""
        return {"on": (not self._transient) and self.flow_trace.isChecked(),
                "n_particles": int(self.trace_particles.value())}

    def _sync_enabled(self):
        # Flow lines / base material only apply to the head flow-net; vector scale
        # only matters when vectors are drawn. (A transient panel omits the flow-net
        # controls entirely, so guard them.)
        head = self.variable.currentData() == "head"
        if not self._transient:
            self.flowlines.setEnabled(head)
            self.base_mat.setEnabled(head)
        self.vector_scale.setEnabled(self.vectors.isChecked())
        self.trace_particles.setEnabled(self.flow_trace.isChecked())
        # The ramp and its colorbar only apply to the filled contours.
        self.cmap.setEnabled(self.fill.isChecked())
        self.cbar_size.setEnabled(self.fill.isChecked())

    def options(self):
        return {
            "variable": self.variable.currentData(),
            "base_mat": self.base_mat.currentData(),
            "levels": self.levels.value(),
            "alpha": self.alpha.value(),
            "vector_scale": self.vector_scale.value(),
            "pad_frac": self.pad_frac.value(),
            # A transient view offers no flow-line control (no flow net exists), so it
            # never requests them regardless of the widget's stored state.
            "flowlines": (not self._transient) and self.flowlines.isChecked(),
            "vectors": self.vectors.isChecked(),
            "fill_contours": self.fill.isChecked(),
            "contour_lines": self.contour_lines.isChecked(),
            "phreatic": self.phreatic.isChecked(),
            "show_bc_levels": self.bc_levels.isChecked(),
            "cmap": self.cmap.currentData(),
            "cbar_shrink": self.cbar_size.value(),
            "legend_ncol": _legend_option(self),
            "legend_frame": _legend_frame_option(self),
            "show_title": _show_title_option(self),
            "show_legend": _show_legend_option(self),
        }


class FemResultsDisplayPanel(QWidget):
    """Display options for an FEM results plot: plot type, deformation scale, and
    the mesh/reinforcement/vector toggles. Controls dim to the active plot type —
    color ramp + colorbar for shear strain, deform scale for
    deformation, the boundary/node/vector controls for displacement vectors, and
    every section control for the displacement-vs-F curve, which draws the run's
    trials rather than the mesh. A single "Element edges" toggle drives the mesh overlay in
    every section plot (the undeformed mesh on the deformation plot)."""

    changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        form = QFormLayout(self)
        _add_title_toggle(self, form)

        self.plot_type = QComboBox()
        for key, label in FEM_PLOT_TYPES:
            self.plot_type.addItem(label, key)

        self.deform_percent = _ispin(0, 100, 15, suffix=" %")
        self.deform_percent.setToolTip("The size Auto aims for: the largest "
                                       "displacement draws at this percent of the "
                                       "mesh height. Ignored while Scale x holds "
                                       "an explicit value.")

        # Deformation-plot-only controls (the Variant E look): the original-mesh
        # reference as a tri-state (dashed outline / full grid / off, default outline),
        # the deformed-grid color (black default, blue available), and an explicit
        # displacement multiplier whose "Auto" (blank) state defers to Deform percent.
        self.show_original = QComboBox()
        for key, label in (("outline", "Outline"), ("mesh", "Full mesh"), ("off", "Off")):
            self.show_original.addItem(label, key)
        self.show_original.setToolTip(
            "Original (undeformed) mesh on the deformation plot:\n"
            "Outline — dashed boundary only (default);  Full mesh — light-gray grid;  "
            "Off — none.")
        self.deformed_color = QComboBox()
        for key, label in (("k", "Black"), ("blue", "Blue")):
            self.deformed_color.addItem(label, key)
        self.deformed_color.setToolTip("Color of the deformed mesh grid.")
        self.deform_scale = _dspin(0.0, 100000.0, 0.0, 1.0, decimals=3)
        self.deform_scale.setSpecialValueText("Auto")   # shown at the minimum (0)
        self.deform_scale.setToolTip(
            "Displacement exaggeration — the multiplier the plot title prints. "
            "Auto picks whatever draws the largest displacement at the Auto size "
            "percent of mesh height; a value pins it explicitly.")

        self.cmap = _make_cmap_combo("coolwarm")
        self.cmap.setToolTip("Color ramp for the shear-strain contours.")
        # The contoured plot keeps its own ramp, the way Element edges keeps its
        # own state per plot type.
        self._cmap_state = {"shear_strain": "coolwarm"}
        # The shear strain color scale's own limits. Auto (0, the minimum) takes
        # the field's own end; a value fixes that end, and strains beyond it draw
        # in the end color, with an arrow on the colorbar. A local concentration
        # then no longer pales the mechanism that matters.
        self.strain_min = _dspin(0.0, 1.0e6, 0.0, 0.05, decimals=4)
        self.strain_min.setSpecialValueText("Auto")
        self.strain_min.setToolTip(
            "Lower end of the shear strain color scale. Auto uses the smallest "
            "strain in the field; lower strains draw in the bottom color.")
        self.strain_max = _dspin(0.0, 1.0e6, 0.0, 0.05, decimals=4)
        self.strain_max.setSpecialValueText("Auto")
        self.strain_max.setToolTip(
            "Upper end of the shear strain color scale. Auto uses the largest "
            "strain in the field; higher strains draw in the top color, with an "
            "arrow on the colorbar.")
        # (No "Colorbar size" control: the colorbar now tracks the plot height
        # automatically via make_axes_locatable, so there's nothing to tune.)

        # Universal (deformation / shear-strain / displace_vector alike): which field
        # the panel renders when an at-failure (unconverged) field was captured by
        # SSRM. "At failure" (default) renders the developed collapse mechanism —
        # deformation gets the at-failure mesh + "…at Failure  FS = X" title
        # (on a run that found no failure, the undecided top trial, titled
        # "…Last trial (undecided)  FS ≥ X"),
        # displace_vector the at-failure arrows, shear-strain the at-failure band —
        # so every panel tells the SAME story. "Last converged" switches ALL of them
        # to the sub-critical converged solution instead (deformation's own auto-
        # scale exaggeration on that field, and the established dual-title
        # convention "FS = X (rendered at last converged F = Y)"). A no-op when no
        # at-failure field exists (nothing to opt out of).
        self.field_state = QComboBox()
        for key, label in (("failure", "At failure"), ("converged", "Last converged")):
            self.field_state.addItem(label, key)
        self.field_state.setToolTip(
            "Field rendered by this panel when SSRM captured an at-failure "
            "(unconverged) mechanism:\n"
            "At failure — the developed collapse mechanism (default).\n"
            "Last converged — the sub-critical converged solution instead.\n"
            "Applies to deformation, shear strain, and displacement vectors alike.")

        # Universal control, but with a per-plot-type default (and per-type memory
        # of the user's choice): off for the contour/vector plots (keep them
        # clean), on for the deformation plot (the undeformed reference).
        self._edges_state = {"shear_strain": False, "deformation": True,
                               "displace_vector": False, "ssrm_curve": False}
        self._current_pt = self.plot_type.currentData()
        self.element_edges = QCheckBox("Element edges")
        self.element_edges.setChecked(self._edges_state.get(self._current_pt, False))
        self.element_edges.setToolTip(
            "Overlay the mesh element edges (light gray). On the deformation plot "
            "this is the original, undeformed mesh. On a jointed model's "
            "deformation plot it is the deformed grid under the blocks, on by "
            "default up to eight jointed lines and off past that; set it either way.")
        self.show_reinforcement = QCheckBox("Reinforcement")
        self.show_reinforcement.setChecked(True)
        self.material_boundaries = QCheckBox("Material boundaries")
        self.material_boundaries.setToolTip(
            "Draw the boundaries between material zones as thin dark lines, on "
            "the deformed mesh on the deformation plot.")
        # The interface (joint) elements' own reading, on a model whose mesh was
        # split along a line. A joint carries no strain, so it does not appear in
        # the strain field at all; this draws its state on the line itself.
        # Like Element edges, the box keeps one state per plot: the deformation
        # plot (the joints over the blocks) and the shear strain plot (every
        # joint colored by slip, a jointed sheet as its two faces either side
        # of the bar) are set independently, both on by default on every
        # jointed model and off otherwise. Until a model is supplied there are
        # no joints. The box shows and edits the current plot's state.
        self._joints_state = {"deformation": False, "shear_strain": False}
        self.show_joints = QCheckBox("Show joints")
        # The faces' weight on the deformation plot, in points: a thin trace
        # disappears on a wide section, a heavy one hides the blocks.
        from xslope.plot_fem import JOINT_FACE_LINEWIDTH
        self.joint_width = _dspin(0.5, 10.0, JOINT_FACE_LINEWIDTH, 0.5, decimals=1)
        self.joint_width.setToolTip(
            "Width of the joint faces drawn on the deformation plot, in points.")
        self.joint_width.valueChanged.connect(lambda *_: self.changed.emit())
        self.show_joints.setChecked(self._joints_state.get(self._current_pt, False))
        self.show_joints.setToolTip(
            "Set separately for the deformation plot and the shear strain plot; "
            "on by default for both on every jointed model.\n"
            "Deformation plot: draw every joint over the blocks, gray where "
            "closed and colored by how far it has slid, with the slip "
            "colorbar and a key. Off, the blocks are drawn without their "
            "joints.\n"
            "Shear strain plot: draw every joint as a thin line colored by its "
            "slip, with the slip colorbar and a key; a jointed reinforcement "
            "sheet is drawn as its two faces either side of the bar. On a "
            "model whose only strength is its joints that plot is titled "
            "Joint slip.")
        # How the blocks are filled on a jointed model's deformation plot: off
        # (the default), one faint tint per material zone; on, each block (a
        # connected piece of the mesh after the joint split) under its own tint.
        # Enabled only on that plot of a jointed model, with that plot's Show
        # joints on, since the fill is part of the block drawing.
        self._jointed = False
        self.color_blocks = QCheckBox("Color by block")
        self.color_blocks.setChecked(False)
        self.color_blocks.setToolTip(
            "On the deformation plot of a jointed model, fill each block with "
            "its own tint so the bodies can be told apart. Off, the fill is one "
            "tint per material.")
        self.label_elements = QCheckBox("Element numbers")

        # Displacement-vector-only controls.
        self.plot_boundary = QCheckBox("Boundary edges")
        self.plot_boundary.setChecked(True)
        self.plot_boundary.setToolTip("Outline the domain boundary (black).")
        self.plot_nodes = QCheckBox("Node dots")
        self.scale_vectors = QCheckBox("Auto-scale vectors")
        self.scale_vectors.setChecked(True)
        self.scale_vectors.setToolTip(
            "On: size arrows for visibility (relative magnitudes kept).\n"
            "Off: draw arrows at true displacement magnitude (may be tiny).")
        self.displacement_tolerance = _dspin(0.0, 1.0, 0.5, 0.05)
        self.displacement_tolerance.setToolTip(
            "Hide vectors below this fraction of the max displacement.")
        self.color_by_magnitude = QCheckBox("Color by magnitude")
        self.color_by_magnitude.setToolTip(
            "Color each arrow by its |u| (viridis) with a colorbar, instead of "
            "solid black.")

        form.addRow("Plot type", self.plot_type)
        form.addRow("Color ramp", self.cmap)
        form.addRow("Strain min", self.strain_min)
        form.addRow("Strain max", self.strain_max)
        form.addRow("Field state", self.field_state)
        form.addRow("Auto size", self.deform_percent)
        form.addRow("Scale ×", self.deform_scale)
        form.addRow("Original mesh", self.show_original)
        form.addRow("Deformed color", self.deformed_color)
        form.addRow("", self.element_edges)
        form.addRow("", self.material_boundaries)
        form.addRow("", self.show_reinforcement)
        form.addRow("", self.show_joints)
        form.addRow("", self.color_blocks)
        form.addRow("Joint width (pt)", self.joint_width)
        form.addRow("", self.label_elements)
        form.addRow("", self.plot_boundary)
        form.addRow("", self.plot_nodes)
        form.addRow("", self.scale_vectors)
        form.addRow("Vector cutoff", self.displacement_tolerance)
        form.addRow("", self.color_by_magnitude)
        # Show joints is set per plot (deformation and shear strain each keep
        # their own state, both on by default on a jointed model).
        # No legend controls. With Show joints on (the default) the deformation
        # panel carries no grid legend, because the block look carries its
        # meaning in the drawing, with Color by block on or off; where the
        # field measured the joints' state it carries the joint key (closed,
        # slipping, opened) off the section, beside the slip colorbar. With
        # Show joints off it names the original and deformed grids, and the
        # reinforcement in both configurations, in a legend placed by
        # _place_deform_legend. On a jointed model with Show joints on, the
        # strain panel carries the joint key beside the slip colorbar, over the
        # strain field where the soil can yield and on the Joint slip panel of
        # an all-elastic model. Every joint is drawn there, a jointed
        # reinforcement sheet as its two faces either side of the bar, so a
        # model whose only joints are sheets carries the key too. With Show
        # joints off it carries none, and neither does an unjointed model's.
        # The vector panel carries none either way. The panels keep the legend
        # they were designed with, so there is nothing here to set.

        self.plot_type.currentIndexChanged.connect(self._on_plot_type)
        self.cmap.currentIndexChanged.connect(self._emit)
        self.field_state.currentIndexChanged.connect(self._emit)
        self.deform_percent.valueChanged.connect(self._emit)
        self.deform_scale.valueChanged.connect(self._on_scale)
        self.show_original.currentIndexChanged.connect(self._emit)
        self.deformed_color.currentIndexChanged.connect(self._emit)
        self.displacement_tolerance.valueChanged.connect(self._emit)
        self.strain_min.valueChanged.connect(self._emit)
        self.strain_max.valueChanged.connect(self._emit)
        for c in (self.element_edges, self.material_boundaries,
                  self.show_reinforcement, self.show_joints,
                  self.label_elements,
                  self.plot_boundary, self.plot_nodes, self.scale_vectors,
                  self.color_by_magnitude, self.color_blocks):
            c.toggled.connect(self._emit)
        # Color by block follows Show joints: the fill belongs to the block look.
        self.show_joints.toggled.connect(self._on_show_joints)
        self._sync_enabled()

    def _on_show_joints(self, checked):
        # The box edits the current plot's own Show joints state.
        if self._current_pt in self._joints_state:
            self._joints_state[self._current_pt] = bool(checked)
        self._sync_enabled()

    @property
    def _vector_widgets(self):
        return (self.plot_boundary, self.plot_nodes,
                self.scale_vectors, self.displacement_tolerance,
                self.color_by_magnitude)

    def set_block_grid_default(self, flag):
        """Set the deformation plot's "Element edges" default for a new jointed
        result from the plotter's own rule (``block_grid_default``): on up to
        eight jointed lines, off past that. Called once per result, so a user's
        own setting survives view switches and re-renders and yields only to
        the next solve."""
        flag = bool(flag)
        self._edges_state["deformation"] = flag
        if self._current_pt == "deformation":
            self.element_edges.blockSignals(True)
            self.element_edges.setChecked(flag)
            self.element_edges.blockSignals(False)
            self._sync_enabled()

    def set_jointed(self, flag):
        """Tell the panel whether the result on screen is a jointed model, which
        is the only model the Color by block box applies to. Called once per
        new result, which resets Show joints for both plots to whether the
        model has joints; a user's per-plot setting survives
        view switches and re-renders and yields only to the next solve."""
        self._jointed = bool(flag)
        for k in self._joints_state:
            self._joints_state[k] = self._jointed
        self.show_joints.blockSignals(True)
        self.show_joints.setChecked(self._joints_state.get(self._current_pt, self._jointed))
        self.show_joints.blockSignals(False)
        self._sync_enabled()

    def _on_plot_type(self, *_):
        # "Element edges" carries a per-type default and remembers the user's
        # toggle per plot type: save the state we're leaving, load the one we're
        # entering (falling back to that type's default the first time it's seen).
        new_pt = self.plot_type.currentData()
        if new_pt != self._current_pt:
            self._edges_state[self._current_pt] = self.element_edges.isChecked()
            self.element_edges.blockSignals(True)
            self.element_edges.setChecked(self._edges_state.get(new_pt, False))
            self.element_edges.blockSignals(False)
            # The color ramp too, on the two contoured plots.
            if self._current_pt in self._cmap_state:
                self._cmap_state[self._current_pt] = self.cmap.currentData()
            if new_pt in self._cmap_state:
                self.cmap.blockSignals(True)
                self.cmap.setCurrentIndex(self.cmap.findData(self._cmap_state[new_pt]))
                self.cmap.blockSignals(False)
            # Show joints keeps its own state per plot the same way.
            if self._current_pt in self._joints_state:
                self._joints_state[self._current_pt] = self.show_joints.isChecked()
            self.show_joints.blockSignals(True)
            self.show_joints.setChecked(self._joints_state.get(new_pt, self._jointed))
            self.show_joints.blockSignals(False)
            self._current_pt = new_pt
        self._sync_enabled()
        self.changed.emit()

    def _emit(self, *_):
        self.changed.emit()

    def _on_scale(self, *_):
        # An explicit Scale x dims Auto size; back on Auto (0) it wakes.
        self._sync_enabled()
        self.changed.emit()

    def _sync_enabled(self):
        pt = self.plot_type.currentData()
        # Vector-only controls.
        for w in self._vector_widgets:
            w.setEnabled(pt == "displace_vector")
        # Color ramp: the contoured plot, shear strain.
        # Field state: deformation, shear-strain AND displace_vector all read the
        # same at-failure/converged switch. Deformation-only controls: percent, explicit
        # multiplier, original-mesh tri-state, and deformed-grid color.
        self.cmap.setEnabled(pt in self._cmap_state)
        for w in (self.strain_min, self.strain_max):
            w.setEnabled(pt == "shear_strain")
        self.field_state.setEnabled(
            pt in ("shear_strain", "deformation", "displace_vector"))
        # The displacement curve draws the run's trials, not the section: none of
        # the mesh, member or joint overlays has anything to draw on it.
        section = pt != "ssrm_curve"
        for w in (self.element_edges, self.material_boundaries,
                  self.show_reinforcement, self.show_joints,
                  self.joint_width, self.label_elements):
            w.setEnabled(section)
        for w in (self.deform_percent, self.deform_scale,
                  self.show_original, self.deformed_color):
            w.setEnabled(pt == "deformation")
        self.color_blocks.setEnabled(
            pt == "deformation" and self._jointed
            and self._joints_state.get("deformation", True)
            and self.show_joints.isChecked())
        # Auto size is Auto's target: dead while Scale x pins the multiplier.
        if pt == "deformation":
            self.deform_percent.setEnabled(self.deform_scale.value() == 0.0)

    def options(self):
        # One universal "Element edges" toggle drives the mesh overlay in every
        # plot type: show_mesh for the deformation plot (grid is the content),
        # mesh_on_fields for the filled-field contour plots (shear_strain /
        # pore_pressure / stress /
        # strain / displace_mag / yield — edges are opt-in there so the fill reads
        # clean), and plot_elements for the vector plot.
        edges = self.element_edges.isChecked()
        # Deformation-panel controls: tri-state original ("off" -> False), deformed
        # color, and the explicit multiplier ("Auto"/0 -> None, i.e. use deform_percent).
        orig = self.show_original.currentData()
        scale = self.deform_scale.value()
        # The strain scale's ends: 0 is Auto. A minimum at or above the maximum
        # bounds nothing, so it is left to the field.
        smin = self.strain_min.value() or None
        smax = self.strain_max.value() or None
        if smin is not None and smax is not None and smin >= smax:
            smin = None
        return {
            "plot_type": self.plot_type.currentData(),
            "cmap": self.cmap.currentData(),
            "field_state": self.field_state.currentData(),
            "deform_percent": self.deform_percent.value(),
            "deform_scale": None if scale <= 0 else scale,
            "show_original": False if orig == "off" else orig,
            "deformed_color": self.deformed_color.currentData(),
            "show_mesh": edges,
            "mesh_on_fields": edges,
            "plot_elements": edges,
            # A jointed model's deformation panel reads the same box for the
            # grid under its blocks; the plotter ignores it everywhere else.
            "block_grid": edges,
            "show_reinforcement": self.show_reinforcement.isChecked(),
            "material_boundaries": self.material_boundaries.isChecked(),
            "vmin": smin,
            "vmax": smax,
            # The current plot's own Show joints state (the box shows it).
            "show_joints": self.show_joints.isChecked(),
            # Per-block fill on a jointed model only; an unjointed model keeps
            # its material tint whatever the box says.
            "color_blocks": self.color_blocks.isChecked() and self._jointed,
            "joint_linewidth": float(self.joint_width.value()),
            "label_elements": self.label_elements.isChecked(),
            "plot_boundary": self.plot_boundary.isChecked(),
            "plot_nodes": self.plot_nodes.isChecked(),
            "scale_vectors": self.scale_vectors.isChecked(),
            "displacement_tolerance": self.displacement_tolerance.value(),
            "color_by_magnitude": self.color_by_magnitude.isChecked(),
            "show_title": _show_title_option(self),
            "show_legend": _show_legend_option(self),
        }
