"""MainWindow — the XSLOPE Studio shell (Phase 1: read-only viewer).

Provides the app frame: menus, a dockable Inputs summary panel, a Log pane that
captures engine stdout/stderr, a mode selector (LEM / Seep / FEM), recent-files,
and the central embedded Matplotlib canvas. File -> Open loads an Excel input
file via ProjectDocument and renders the Inputs view. Editing, running analyses,
and saving arrive in later phases.
"""

from __future__ import annotations

import html
import json
import os
import re
import sys
import threading
import time
import traceback
from urllib.parse import urlparse

from PySide6.QtCore import (Qt, QEvent, QEventLoop, QObject, QSettings, QSize, QStandardPaths, QThread,
                            QTimer, Signal)
from PySide6.QtGui import QAction, QKeySequence, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QButtonGroup, QDialog, QDockWidget, QFileDialog,
    QHBoxLayout, QInputDialog, QLabel, QMainWindow, QMenu, QMessageBox,
    QPlainTextEdit, QProgressBar, QPushButton, QSizePolicy, QStackedWidget,
    QTableWidget, QTableWidgetItem, QTabWidget, QToolBar, QToolButton, QTreeWidget,
    QTreeWidgetItem, QVBoxLayout, QWidget,
)

from xslope.fileio import default_template_path
from xslope.package import (FEM_SOLUTION_SIDECARS as _FEM_SOLUTION_SIDECARS,
                            PACKAGE_EXT, is_package, pack, package_contents, unpack)

from . import links, second_window, show_input, urlscheme
from .canvas import MplCanvas
from .dialogs import (
    BuildMeshDialog, DxfImportDialog, GszImportDialog, ReliabilityDialog,
    MAX_ITERATIONS_LIMIT as _MAX_ITERATIONS_LIMIT,
    NewmarkDialog, RunFemDialog, RunLemDialog, RunSeepDialog, RunSettings,
    SensitivityDialog, Slide2ImportDialog,
    UnpackPackageDialog,
)
from .display_panels import (
    FeDataDisplayPanel, FemResultsDisplayPanel, InputsDisplayPanel,
    ReliabilityDisplayPanel, ReliabilityMcDisplayPanel,
    SearchDisplayPanel, SeepDisplayPanel, SolutionDisplayPanel,
)
from .document import ProjectDocument
from .editors import CATEGORY_EDITORS, RunLock
from .runners import (FemRunner, LemRunner, MeshWorker, ReliabilityRunner,
                      ReportRunner, SeepRunner, SensitivityRunner,
                      resume_cycle_gc, suspend_cycle_gc)
from .sweep_table import (SweepResultView, curve_table, parametric_table,
                          reliability_table)
from .update_ui import UpdateController
from .welcome import WelcomeDialog

#: The app's display name — title bar, About box, menus. Matches the name the
#: installers give it on disk ("XSLOPE Studio.app", the Windows Add/Remove entry).
APP_NAME = "XSLOPE Studio"
ORG_NAME = "XSlope"
#: The QSettings identity, deliberately NOT the display name: it is the on-disk
#: settings path, and renaming it would orphan every existing user's preferences,
#: recent files and assistant configuration. studio/ai/config.py and the editors
#: open the same store with the same literal pair.
SETTINGS_APP = "XSlope Studio"
MAX_RECENT = 8
#: The Log pane's font size until the user picks one. Windows draws a point a third
#: larger than macOS does (96 pixels per inch against 72), so 9 pt there reads about
#: like 12 pt on a Mac.
LOG_FONT_DEFAULT_PT = 9 if sys.platform == "win32" else 12
LOG_FONT_RANGE = (6, 28)
MODES = [("LEM", "lem"), ("Seepage", "seep"), ("FEM", "fem")]
# Each view tab is named "<prefix> · <view>" for the mode it belongs to (1137a).
MODE_TAB_PREFIX = {"lem": "LEM", "seep": "Seep", "fem": "FEM"}
# Blank template used to create files on Save As — the single copy bundled with
# the engine package (xslope/resources), so the GUI and library share one source.
TEMPLATE = default_template_path()
CATEGORY_ROLE = Qt.UserRole + 1

#: Every file ``xslope.fem.export_fem_solution`` writes beside a model, by suffix.
#: Imported from ``xslope.package``, where the whole companion convention lives, so
#: that the list this window deletes a solution by and the list the packager
#: attributes files with are the same list. (Re-exported here because the name is
#: part of this module's vocabulary and the editors import it from here.)
FEM_SOLUTION_SIDECARS = _FEM_SOLUTION_SIDECARS


# The engine prints color-emoji markers (🔁 ✅ ❌ ⚠️). Apple Color Emoji is a bitmap
# font with fixed, large metrics, so QPlainTextEdit — which sizes each line to its
# tallest glyph — stretches every emoji line, and shrinking the point size does not
# help. For the LOG PANE we map the markers to text-style symbols that render at the
# normal text height (the console keeps the color emoji), then strip any other color
# emoji as a fallback. The strip ranges skip U+2713–2717 so the ✓/✗ replacements
# survive, and stay above box-drawing/Greek/±/Δ so tables and math symbols are safe.
_LOG_EMOJI_MAP = {"🔁": "↻", "🔄": "↻", "✅": "✓", "❌": "✗", "⚠️": "!", "⚠": "!"}
_LOG_EMOJI_STRIP_RE = re.compile(
    "[\U0001F000-\U0001FAFF\U00002600-\U00002712\U00002718-\U000027BF"
    "\U00002B00-\U00002BFF\U0000FE00-\U0000FE0F]+")


def _log_sanitize(text):
    """Map the engine's color-emoji markers to text-style symbols (and strip any
    other color emoji) so the Log pane's lines stay a single text-height."""
    for k, v in _LOG_EMOJI_MAP.items():
        if k in text:
            text = text.replace(k, v)
    return _LOG_EMOJI_STRIP_RE.sub("", text)


def studio_platform_label():
    """This copy of Studio as the bug-report form's "How you ran it" names it."""
    if sys.platform == "darwin":
        return "XSLOPE Studio on macOS"
    if sys.platform.startswith("win"):
        return "XSLOPE Studio on Windows"
    return "Other"


class _LogStream(QObject):
    """stdout/stderr tee: forwards to the original stream and the log pane.

    Writes are marshaled to the GUI thread via a queued signal, so engine output
    printed from a worker thread (e.g. an LEM solve) streams into the log pane
    live and safely — Qt widgets must not be touched off the GUI thread.
    """

    _emitted = Signal(str)

    def __init__(self, widget, original):
        super().__init__()
        self._original = original
        # Queued so a worker-thread write() appends on the widget's (GUI) thread.
        self._emitted.connect(widget.appendPlainText, Qt.QueuedConnection)
        # print() hands its arguments, the spaces between them and the closing
        # newline to write() as separate calls, and appendPlainText starts a new
        # line on every call: emitting each piece printed
        # print("Number of fixed-head nodes:", 82) on three lines. So only whole
        # lines are emitted; a partial line waits here for its newline. The lock
        # keeps a worker thread's pieces from interleaving with the GUI thread's.
        self._pending = ""
        self._lock = threading.Lock()

    def write(self, text):
        if self._original is not None:
            try:
                self._original.write(text)   # console: keep color emoji
            except Exception:
                pass
        with self._lock:
            self._pending += text
            if "\n" not in self._pending:
                return
            done, self._pending = self._pending.rsplit("\n", 1)
        done = done.rstrip("\n")
        if done:
            self._emitted.emit(_log_sanitize(done))   # log pane: text-style markers

    def flush(self):
        # An explicit flush (print(..., end="", flush=True)) shows a partial line
        # now rather than whenever its newline comes.
        with self._lock:
            done, self._pending = self._pending, ""
        if done.strip():
            self._emitted.emit(_log_sanitize(done))
        if self._original is not None:
            try:
                self._original.flush()
            except Exception:
                pass


class _FittedTable(QTableWidget):
    """A read-only table whose size hint is its content, so a layout sets it at
    the width its columns need and lets it shrink, with a scroll bar, below
    that. A plain QTableWidget hints a fixed 256 pixels whatever it holds."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._hint = None
        self.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)

    def fit_to(self, rows_shown):
        """Size the hint to every column and to ``rows_shown`` rows."""
        self.resizeColumnsToContents()
        self.resizeRowsToContents()
        frame = 2 * self.frameWidth()
        width = sum(self.columnWidth(j) for j in range(self.columnCount())) + frame
        if self.rowCount() > rows_shown:
            width += self.verticalScrollBar().sizeHint().width()
        height = (self.horizontalHeader().sizeHint().height() + frame
                  + sum(self.rowHeight(i) for i in range(min(rows_shown,
                                                             self.rowCount()))))
        self._hint = QSize(width, height)
        self.setFixedHeight(height)
        self.updateGeometry()

    def sizeHint(self):
        return self._hint if self._hint is not None else super().sizeHint()


def _drained_rapid_note(bundle):
    """The sentence a rapid drawdown result carries when its surface crossed no
    material with d and ψ, or ``""`` — the Log's own line, for the LEM Solution
    tab and the status bar (:data:`xslope.advanced.NO_LOW_K_SENTENCE`)."""
    from xslope.advanced import no_low_k_sentence
    from xslope.search import analyzed_surface_noun
    results = (bundle or {}).get("results")
    circular = ((bundle or {}).get("options") or {}).get("surface") != "noncircular"
    return no_low_k_sentence(results,
                             analyzed_surface_noun(bool(bundle.get("search")),
                                                   circular))


def _seismic2_note(bundle):
    """The stage line a two-stage seismic result carries on the LEM Solution tab,
    or ``""`` — the Log's own line (:func:`xslope.advanced.seismic_stages_line`)."""
    from xslope.advanced import seismic_stages_line
    from xslope.search import analyzed_surface_noun
    results = (bundle or {}).get("results")
    if not isinstance(results, dict) or "seismic_stage1_FS" not in results:
        return ""
    circular = ((bundle or {}).get("options") or {}).get("surface") != "noncircular"
    where = "the " + analyzed_surface_noun(bool(bundle.get("search")), circular)
    return seismic_stages_line(results, where)


def _yield_note(bundle):
    """The k_y sentence a yield coefficient result carries on the LEM Solution
    tab, or ``""`` — the Log's own last line (:func:`xslope.seismic.yield_line`)."""
    from xslope.seismic import yield_line
    from xslope.search import analyzed_surface_noun
    info = (bundle or {}).get("yield")
    if not info:
        return ""
    circular = ((bundle or {}).get("options") or {}).get("surface") != "noncircular"
    return yield_line(info, analyzed_surface_noun(bool(info.get("search")), circular)
                      ).replace("\n", " ")


def _solved_method(bundle, last_opts=None):
    """The method a LEM solution was solved with: its own record, or the last run's
    options for a bundle without one. The last run may have been cancelled, so its
    options do not outrank the record."""
    return (bundle or {}).get("method") or (last_opts or {}).get("method")


def _ky_of_run(bundle, method=None):
    """``(k_y, phrase)`` from a yield coefficient run, for the Newmark dialog: the
    coefficient, and the method and surface it was found on. ``(None, None)``
    when the run found no k_y."""
    from xslope.report import method_label
    from xslope.search import analyzed_surface_noun
    info = (bundle or {}).get("yield")
    if not info:
        return None, None
    circular = ((bundle or {}).get("options") or {}).get("surface") != "noncircular"
    name = method_label(method or (bundle.get("results") or {}).get("method")
                        or bundle.get("method"))
    noun = analyzed_surface_noun(bool(info.get("search")), circular)
    return info["k_y"], f"{name}, on the {noun}, k_y = {info['k_y']:.4f}"


def _at_k(slope_data, k):
    """The model as a view should draw it for a run made at coefficient ``k``:
    a yield coefficient run is solved at k_y, not at the model's own k, and the
    seismic arrow on the plot says which."""
    if k is None:
        return slope_data
    # A vertical coefficient rides with k at the model's own ratio, so a view drawn
    # at k_y shows k_v at it too.
    from xslope.seismic import model_at
    return model_at(slope_data, k)


def lem_done_message(bundle):
    """The status-bar line a finished LEM run leaves: the method and its factor of
    safety, and, for a rapid drawdown whose surface crossed no material with d
    and ψ, the first clause of :func:`_drained_rapid_note` — the status bar is
    one line, and the LEM Solution tab carries the whole sentence."""
    res = bundle["results"]
    info = bundle.get("yield")
    if info:
        message = f"LEM done — {res.get('method')} k_y = {info['k_y']:.4f}"
        if "seismic_stage1_FS" in res:
            message += " (two-stage seismic)"
        return message
    message = f"LEM done — {res.get('method')} FS = {res.get('FS'):.3f}"
    drained = _drained_rapid_note(bundle)
    if drained:
        clause = drained.split(", so ")[0]
        message += f"; {clause[:1].lower()}{clause[1:]}"
    if "seismic_stage1_FS" in res:
        message += f" (two-stage seismic; stage 1 FS = {res['seismic_stage1_FS']:.3f})"
    return message


class SolutionView(QWidget):
    """The LEM Solution tab: an admissibility-warning strip stacked above the
    result canvas.

    The solvers return ``results['warnings']`` — Duncan & Wright admissibility
    notes on an already-accepted solution (base tension on cohesionless slices,
    interslice tension, thrust line outside the slices; see
    ``solve._admissibility_warnings``) — and ``search.run_lem_analysis`` adds the
    crest-tension note (``search.crest_tension_note``), which can suggest a
    tension crack. A single-surface run prints them to the Log pane via the
    stdout tee (a search prints only the crest-tension note),
    but a Studio user reading only the plot would take an inadmissible FS as a
    clean success. This strip surfaces them beside the solution: hidden when the
    list is empty, otherwise one amber line per note. It refreshes from the fresh
    results on every render, so it clears on the next (clean) solve.

    Below the canvas, a model with reinforcement lines gets the crossing table:
    one row per point where the surface crosses a line, with the tension
    available there, the force applied, and the term of the capacity envelope
    that limits it (:mod:`xslope.crossings`, the table the report prints). The
    plot draws the forces without numbers, and the slice table totals them per
    slice without saying which line each came from. A model without
    reinforcement lines never shows the table.

    A rapid drawdown whose surface crosses no material with d and ψ gets a note
    above the plot (:meth:`set_note`): every stage of it was a drained analysis,
    which the Log says in a line a user reading only the plot would not see.

    The view quacks like the ``MplCanvas`` it wraps for the two calls the main
    window makes on a result view — ``render_solution`` and ``ensure_fitted`` — so
    it slots into the existing tab / display / clear machinery with no
    special-casing beyond the one-line class swap that builds it.
    """

    #: Rows the crossing table shows before it scrolls: enough for a reinforced
    #: wall's usual six to eight layers, few enough to leave the plot its room.
    CROSSING_ROWS_SHOWN = 8

    def __init__(self, parent=None):
        super().__init__(parent)
        self.canvas = MplCanvas(self)
        self._warning = QLabel()
        self._warning.setWordWrap(True)
        self._warning.setTextInteractionFlags(Qt.TextSelectableByMouse)
        # Amber wash + deep-amber text, matching the app's existing warning hue
        # (#9a6700, used in the chat dock). Padding/radius follow the chat blocks;
        # the strip sizes to its wrapped text (no fixed height) and the canvas
        # takes the rest, so it self-adjusts to width and to the number of notes.
        self._warning.setStyleSheet(
            "QLabel {"
            " background-color: #fff4d6;"
            " color: #7a5200;"
            " border: 1px solid #e0b400;"
            " border-radius: 4px;"
            " padding: 6px 10px;"
            " }")
        self._warning.setVisible(False)

        # A neutral note — a statement about how the result was computed, not a
        # warning about it — in the blue-gray of an information strip.
        self._note = QLabel()
        self._note.setWordWrap(True)
        self._note.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self._note.setStyleSheet(
            "QLabel {"
            " background-color: #eaf2fa;"
            " color: #24435c;"
            " border: 1px solid #b7cde3;"
            " border-radius: 4px;"
            " padding: 6px 10px;"
            " }")
        self._note.setVisible(False)

        self._crossings_title = QLabel()
        self._crossings_title.setWordWrap(True)
        self._crossings_title.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self._crossings = _FittedTable()
        self._crossings.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._crossings.setSelectionBehavior(QAbstractItemView.SelectItems)
        self._crossings.setAlternatingRowColors(True)
        self._crossings.verticalHeader().setVisible(False)
        self._crossings.horizontalHeader().setStretchLastSection(False)
        self._crossings_box = QWidget()
        box = QVBoxLayout(self._crossings_box)
        box.setContentsMargins(6, 0, 6, 4)
        box.setSpacing(2)
        box.addWidget(self._crossings_title)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self._crossings)
        row.addStretch(1)
        box.addLayout(row)
        self._crossings_box.setVisible(False)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addWidget(self._note)           # how the result was computed
        layout.addWidget(self._warning)        # strip above the plot
        layout.addWidget(self.canvas, 1)       # canvas takes the remaining height
        layout.addWidget(self._crossings_box)  # crossing table below it

    def render_solution(self, *args, **kwargs):
        # The main window passes ``results`` as the 4th positional arg; refresh the
        # strip from it (empty -> hidden) before drawing, so it tracks each solve.
        results = args[3] if len(args) > 3 else kwargs.get("results")
        self._set_warnings(results)
        slope_data = args[0] if args else kwargs.get("slope_data")
        slice_df = args[1] if len(args) > 1 else kwargs.get("slice_df")
        self._set_crossings(slope_data, slice_df, results)
        self.canvas.render_solution(*args, **kwargs)

    def ensure_fitted(self):
        self.canvas.ensure_fitted()

    def set_note(self, title, text):
        """Show ``title`` over ``text`` above the plot, or hide the note when
        ``text`` is empty."""
        if not text:
            self._note.setVisible(False)
            self._note.clear()
            return
        self._note.setText(f"<b>{html.escape(title)}</b><br>{html.escape(text)}")
        self._note.setVisible(True)

    def _set_warnings(self, results):
        warns = list(results.get("warnings") or []) if isinstance(results, dict) else []
        if not warns:
            self._warning.setVisible(False)
            self._warning.clear()
            return
        method = (results.get("method") or "").strip()
        plural = "s" if len(warns) > 1 else ""
        head = (f"{method.title()} — admissibility warning{plural}" if method
                else f"Admissibility warning{plural}")
        body = "<br>".join("&#8226;&nbsp;" + html.escape(w) for w in warns)
        self._warning.setText(f"<b>{html.escape(head)}</b><br>{body}")
        self._warning.setVisible(True)

    def _set_crossings(self, slope_data, slice_df, results):
        """Fill the crossing table from this solve, or hide it."""
        made = None
        try:
            from xslope.crossings import DEFINITIONS, crossing_table
            from xslope.plot import declared_unit_labels
            if slope_data and slice_df is not None:
                fs = results.get("FS") if isinstance(results, dict) else None
                made = crossing_table(slice_df, slope_data, fs,
                                      declared_unit_labels(slope_data))
        except Exception:
            traceback.print_exc()
            made = None
        if made is None:
            self._crossings_box.setVisible(False)
            self._crossings.clear()
            self._crossings.setRowCount(0)
            return
        headers, rows, found = made
        title = "<b>Reinforcement forces at the crossings</b>"
        notes = []
        if not rows:
            notes.append("The surface crosses none of the reinforcement lines.")
        if found["passive"] and isinstance(results, dict) \
                and results.get("FS") is not None:
            notes.append(f"Passive lines apply their available tension divided "
                         f"by F = {float(results['FS']):.3f}.")
        if rows and found["uncrossed"]:
            names = ", ".join(found["uncrossed"])
            notes.append(f"Not crossed: {html.escape(names)}.")
        self._crossings_title.setText(
            title + ("<br>" + " ".join(notes) if notes else ""))
        self._crossings.clear()
        self._crossings.setColumnCount(len(headers))
        self._crossings.setRowCount(len(rows))
        self._crossings.setHorizontalHeaderLabels(headers)
        for j, tip in enumerate(DEFINITIONS):
            item = self._crossings.horizontalHeaderItem(j)
            if item is not None:
                item.setToolTip(tip)
        for i, row in enumerate(rows):
            for j, cell in enumerate(row):
                item = QTableWidgetItem(cell)
                # Numbers right, words left, as the sweep tables set them.
                if 1 <= j <= 3 or j in (5, 6):
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self._crossings.setItem(i, j, item)
        self._crossings.setCurrentCell(-1, -1)
        self._crossings.setVisible(bool(rows))
        self._crossings.fit_to(self.CROSSING_ROWS_SHOWN)
        self._crossings_box.setVisible(True)


class SweepCanvas(MplCanvas):
    """Result canvas for sensitivity / design sweeps.

    A thin MplCanvas subclass that renders the three sweep plots through the base
    canvas's ``_draw`` — so the right-click Save image… menu and the pick
    machinery come for free. Every sweep view builds it as a chart
    (``nav=False``): no toolbar, zoom or pan. It reuses the engine's
    ``plot_tornado`` / ``plot_sensitivity`` as-is; the design view adds the
    target-FS crossing annotation on top (the engine plot draws the target line
    but not the interpolated crossing).
    """

    def render_tornado(self, result):
        from xslope.plot import plot_tornado
        self._draw(lambda fig: plot_tornado(result, fig=fig), dxf=False)

    def render_scaled(self, result, scaling="elasticity"):
        from xslope.plot import plot_scaled_sensitivity
        self._draw(lambda fig: plot_scaled_sensitivity(result, scaling=scaling,
                                                       fig=fig), dxf=False)

    def render_spider(self, sweeps):
        from xslope.plot import plot_spider
        self._draw(lambda fig: plot_spider(sweeps, fig=fig), dxf=False)

    def render_variance(self, result):
        from xslope.plot import plot_variance_pareto
        self._draw(lambda fig: plot_variance_pareto(result, fig=fig), dxf=False)

    def render_rank(self, result):
        from xslope.plot import plot_mc_rank_correlation
        self._draw(lambda fig: plot_mc_rank_correlation(result, fig=fig), dxf=False)

    def render_curve(self, df, target_fs=None):
        from xslope.plot import plot_sensitivity
        self._draw(lambda fig: plot_sensitivity(df, target_fs=target_fs, fig=fig),
                   dxf=False)

    def render_newmark(self, result):
        from xslope.plot import plot_newmark
        self._draw(lambda fig: plot_newmark(result, fig=fig), dxf=False)

    def render_fs_vs_time(self, result, slope_data=None):
        from xslope.plot import plot_fs_vs_time
        self._draw(lambda fig: plot_fs_vs_time(result, slope_data=slope_data,
                                               fig=fig), dxf=False)

    def render_design(self, df, target_fs, summary):
        from xslope.plot import plot_sensitivity

        def draw(fig):
            plot_sensitivity(df, target_fs=target_fs, fig=fig)
            self._annotate_crossing(fig, target_fs, summary)

        self._draw(draw, dxf=False)

    def _annotate_crossing(self, fig, target_fs, summary):
        """Mark the interpolated output=target crossing (or an honest miss note).

        The drawing itself is ``xslope.plot.annotate_design_crossing`` — pure
        matplotlib, so anything that draws a design sweep outside Studio (the
        tutorial figure producer) puts the same crossing on the same curve
        rather than a lookalike of it.
        """
        from xslope.plot import annotate_design_crossing
        ax = self._main_axes()
        if ax is None:
            return
        annotate_design_crossing(ax, target_fs, summary)


_DROP_EVENTS = (QEvent.DragEnter, QEvent.DragMove, QEvent.Drop)


def _dropped_project(mime):
    """The one file a drag carries, when it is something File → Open opens (an
    input workbook or a project package); else None. A drag of several files is
    refused rather than opening one of them."""
    urls = mime.urls() if mime.hasUrls() else []
    if len(urls) != 1 or not urls[0].isLocalFile():
        return None
    path = urls[0].toLocalFile()
    ext = os.path.splitext(path)[1].lower()
    return path if ext in (".xlsx", PACKAGE_EXT) and os.path.isfile(path) else None


class MainWindow(QMainWindow):
    # Emitted to hand a mesh build to the persistent mesh thread (queued).
    _mesh_requested = Signal(object, object)

    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP_NAME)
        # Launch large — the canvas is the main feature. Cap to the screen.
        from PySide6.QtGui import QGuiApplication
        screen = QGuiApplication.primaryScreen()
        avail = screen.availableGeometry() if screen else None
        if avail is not None:
            self.resize(min(1680, avail.width() - 80), min(1040, avail.height() - 120))
        else:
            self.resize(1680, 1040)
        self.settings = QSettings(ORG_NAME, SETTINGS_APP)
        # Help → Check for Updates… and the once-a-day silent startup check. The
        # controller is created here (it needs ``settings``) but never checks
        # anything on its own: the manual item and app.py's deferred startup call
        # are the only two triggers, so constructing a MainWindow touches no network.
        self.updates = UpdateController(self)

        self.doc = ProjectDocument(self)
        self.doc.loaded.connect(self._on_loaded)
        self.doc.changed.connect(self._render)
        self.doc.dirty_changed.connect(lambda *_: self._update_title())

        # A project file dropped anywhere on the window opens as File → Open would.
        # The filter is application-wide because the canvases and text panes take
        # drags of their own; it acts only on drags over this window.
        self.setAcceptDrops(True)
        QApplication.instance().installEventFilter(self)

        # Central area: a tab strip of views (plan §7). Each view belongs to one mode
        # and is named "<mode> · <view>"; only the mode in force shows its views
        # (1137a). The Inputs view is in every mode, named for the one in force.
        self.canvas = MplCanvas(self)
        # Double-click an input on the Inputs canvas to edit it (plan §6/§8).
        # Only the Inputs view is wired; result-view canvases stay view-only.
        self.canvas.picked.connect(self._on_canvas_pick)
        self.canvas.set_pick_enabled(True)  # show the select cursor on the Inputs view
        self.search_canvas = None
        self.solution_canvas = None
        self.reliability_canvas = None
        self.newmark_canvas = None
        self.reliability_hist_canvas = None      # Monte Carlo FS histogram
        # Sensitivity / design study result tabs.
        self.sens_canvas = None            # tornado
        self.sens_curve_canvas = None      # click-through FS-vs-value curve
        self.design_canvas = None          # design curve + target crossing
        self.fs_time_canvas = None         # factor of safety vs time (transient)
        self.seep_data_canvas = {}        # bc set -> MplCanvas (Seep · Mesh views)
        self.seep_solution_canvas = {}    # bc set -> MplCanvas
        self.transient_seep_view = None   # TransientSeepView (frames + play bar)
        self.fem_data_canvas = None       # the FEM · Mesh view
        self.fem_results_canvas = None    # the FEM · Solution view
        self.fem_details_btn = None       # "1D Details…" on the FEM results toolbar
        # "Continue with a higher limit…" on the same toolbar, shown only while the
        # displayed strength reduction run can be continued (see continue_fem).
        self.fem_continue_btn = None
        self.fem_details_dlg = None       # the open (non-modal) details dialog
        self.view_tabs = QTabWidget()
        self.view_tabs.addTab(self.canvas, "LEM · Inputs")
        self._view_meta = {}              # view widget -> (mode, view name)
        self._last_view = {}              # mode -> the view last chosen in it
        self._sens_mode = "lem"           # the mode the last Parametric study ran in
        self.view_tabs.currentChanged.connect(self._on_view_tab_changed)
        self.setCentralWidget(self.view_tabs)

        self._mode = "lem"
        self._runner = None
        self._seep_runner = None
        self._seep_run_record = {}
        self._fem_runner = None
        self._sens_runner = None
        self._rel_runner = None
        self._report_runner = None
        self._update_dl_runner = None    # in-flight update download (Help → Updates)
        self._mesh_busy = False
        self._editor_lock = None         # the open input editor's (_apply_run_lock)
        self._outlasted = []             # threads that didn't stop in time (_stop_thread)
        self._second_windows = set()     # files sent to a second window
        self._hold_message_until = 0.0   # run progress leaves the status bar alone till then
        # Counts the models opened here, and which one the mesh being built is for:
        # each run carries the count it started at (_for_another_model).
        self._loaded_id = 0
        self._mesh_loaded_id = 0
        # A stability run waiting on a transient re-march: ("lem"|"fem", options).
        # ``_pending_run_ok`` records whether that re-march actually produced frames,
        # so a failed or cancelled march never lets the analysis through.
        self._pending_run = None
        self._pending_run_ok = False
        # What the run in progress changes in the model once it finishes.
        self._run_inputs = {}
        self._run_implemented = {"lem", "seep", "fem"}   # modes whose Run is wired up
        self._last_lem_opts = {}
        # Run LEM's search tolerances, one entry per surface family: a circular and a
        # non-circular search have different defaults, so the last run's values are
        # handed back only to a run of the same family.
        self._lem_search_tols = {}
        self._last_sens_opts = {}          # keyed by engine mode (lem/fem/seep)
        # The transient solution each mode's last FS-vs-time ticks were made on
        # (``_transient_token``): they are handed back only to that solution.
        self._last_sens_token = {}
        self._last_rel_opts = {}           # keyed by engine mode (lem/fem)
        self._last_mesh_opts = {}
        self._last_seep_opts = {}
        self._last_fem_opts = {}

        # gmsh must run on one consistent thread (it segfaults if re-initialized on
        # a fresh thread each build), so a single persistent worker thread handles
        # every mesh build via a queued request signal.
        self._mesh_thread = QThread(self)
        self._mesh_worker = MeshWorker()
        self._mesh_worker.moveToThread(self._mesh_thread)
        self._mesh_requested.connect(self._mesh_worker.build)
        self._mesh_worker.succeeded.connect(self._on_mesh_succeeded)
        self._mesh_worker.failed.connect(self._on_mesh_failed)
        self._mesh_thread.start()
        # Quit is not always a window close — Cmd-Q on macOS ends exec() without
        # sending one — and a QThread destroyed while it is still running aborts
        # the process. So the teardown hangs off the application's own quit as
        # well as off closeEvent; see stop_threads.
        app = QApplication.instance()
        if app is not None:
            app.aboutToQuit.connect(self.stop_threads)
        self._recent = [p for p in (self.settings.value("recent_files") or []) if p]

        self._display_panels = {}     # result tab widget -> its display-options panel
        self._make_inputs_dock()
        self._make_display_dock()
        self._make_log_dock()
        self._make_chat_dock()
        # Give both side columns the full window height (they own the bottom
        # corners), so the Log dock spans only the central canvas's width and the
        # left (Inputs/Display) and right (Assistant) columns run top to bottom.
        self.setCorner(Qt.BottomLeftCorner, Qt.LeftDockWidgetArea)
        self.setCorner(Qt.BottomRightCorner, Qt.RightDockWidgetArea)
        self._arrange_docks()
        self._make_actions()
        self._make_menus()
        self._make_toolbar()
        self._update_recent_menu()
        self._update_title()
        self._install_log_capture()
        # A run progress bar + Cancel button live at the right of the status bar
        # (hidden when idle).
        self.progress_bar = QProgressBar()
        self.progress_bar.setMaximumWidth(220)
        self.progress_bar.setVisible(False)
        self.statusBar().addPermanentWidget(self.progress_bar)
        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.setVisible(False)
        self.cancel_btn.clicked.connect(self._cancel_run)
        self.statusBar().addPermanentWidget(self.cancel_btn)
        self._update_run_actions()    # initial labels / visibility (no file yet)
        self.statusBar().showMessage("Open an Excel input file to begin.")

    # --- docks -----------------------------------------------------------
    def _make_inputs_dock(self):
        self.inputs_tree = QTreeWidget()
        self.inputs_tree.setHeaderLabels(["Input", "Count"])
        self.inputs_tree.setColumnWidth(0, 180)
        self.inputs_tree.itemClicked.connect(self._on_tree_click)
        dock = QDockWidget("Inputs", self)
        dock.setObjectName("inputs_dock")
        dock.setWidget(self.inputs_tree)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)
        self.inputs_dock = dock

    def _make_display_dock(self):
        # Context-sensitive display options: a stack whose page follows the active
        # result tab. Sits under the Inputs tree.
        self.display_stack = QStackedWidget()
        self._display_placeholder = QLabel("No display options for this view.")
        self._display_placeholder.setWordWrap(True)
        self._display_placeholder.setContentsMargins(8, 8, 8, 8)
        self._display_placeholder.setAlignment(Qt.AlignTop)
        self.display_stack.addWidget(self._display_placeholder)
        # The panel stack + a Styles button pinned at the bottom (plan §8a): styles
        # are project-global, so one button here opens the shared Styles dialog.
        display_container = QWidget()
        dv = QVBoxLayout(display_container)
        dv.setContentsMargins(0, 0, 0, 0)
        dv.addWidget(self.display_stack, 1)
        self.styles_btn = QPushButton("Styles…")
        self.styles_btn.setEnabled(False)
        self.styles_btn.setToolTip("Edit per-feature styles (color, hatch, opacity)")
        self.styles_btn.clicked.connect(self.open_styles_dialog)
        dv.addWidget(self.styles_btn)
        dock = QDockWidget("Display", self)
        dock.setObjectName("display_dock")
        dock.setWidget(display_container)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)
        self.splitDockWidget(self.inputs_dock, dock, Qt.Vertical)
        self.display_dock = dock

        # The Inputs view's display options (always present — the Inputs canvas
        # exists for the life of the window and survives _clear_result_tabs).
        self.inputs_panel = InputsDisplayPanel()
        self.inputs_panel.changed.connect(self._render)
        self.display_stack.addWidget(self.inputs_panel)
        self._display_panels[self.canvas] = self.inputs_panel

    def _make_log_dock(self):
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(5000)
        # Fixed-width font so ASCII/tabulate grid tables (e.g. the reliability
        # results table) line up — a proportional font misaligns the columns.
        # Prefer an explicit terminal-style monospace (Menlo / SF Mono on macOS) so
        # the log's line spacing matches the console; the generic system fixed font
        # can render looser. Size is adjustable via the spinner in the title bar.
        from PySide6.QtGui import QFont
        self._log_font = QFont()
        self._log_font.setFamilies(["Menlo", "SF Mono", "Monaco", "DejaVu Sans Mono",
                                    "Consolas", "Courier New", "monospace"])
        self._log_font.setStyleHint(QFont.Monospace)
        self._log_font.setFixedPitch(True)
        self._log_font.setPointSize(self._saved_log_font_pt())
        self.log.setFont(self._log_font)
        # Long lines wrap at the pane's width, so a run's closing summary (one
        # sentence-long line) reads without scrolling sideways. A table narrower
        # than the pane, which is every table the Log prints at a normal window
        # width, keeps its columns; only one wider than the pane wraps.
        self.log.setLineWrapMode(QPlainTextEdit.WidgetWidth)
        dock = QDockWidget("Log", self)
        dock.setObjectName("log_dock")
        dock.setWidget(self.log)
        # Custom title bar: the "Log" label plus a right-aligned Clear button that
        # empties the pane (like clearing a terminal). The custom widget is still
        # the dock's drag handle; visibility is toggled from the View menu.
        title = QWidget()
        row = QHBoxLayout(title)
        row.setContentsMargins(6, 2, 4, 2)
        row.addWidget(QLabel("Log"))
        row.addStretch(1)
        # Font-size control, just left of Clear.
        from PySide6.QtWidgets import QSpinBox
        font_spin = QSpinBox()
        font_spin.setRange(*LOG_FONT_RANGE)
        font_spin.setValue(self._log_font.pointSize())
        font_spin.setSuffix(" pt")
        font_spin.setToolTip("Log font size")
        # Slightly smaller widget font so the "11 pt" reading isn't oversized.
        _sf = font_spin.font()
        _sf.setPointSize(11)
        font_spin.setFont(_sf)
        font_spin.valueChanged.connect(self._set_log_font_size)
        clear_btn = QToolButton()
        clear_btn.setText("Clear")
        clear_btn.setAutoRaise(True)
        clear_btn.setToolTip("Clear the log output")
        clear_btn.clicked.connect(self.log.clear)
        # Give both the same height (the taller of the two) so the spinner's native
        # up/down arrows sit centered next to the button, and vertically center them.
        _h = max(font_spin.sizeHint().height(), clear_btn.sizeHint().height())
        font_spin.setFixedHeight(_h)
        clear_btn.setFixedHeight(_h)
        row.addWidget(font_spin, 0, Qt.AlignVCenter)
        row.addWidget(clear_btn, 0, Qt.AlignVCenter)
        dock.setTitleBarWidget(title)
        self.addDockWidget(Qt.BottomDockWidgetArea, dock)
        self.log_dock = dock

    def _saved_log_font_pt(self):
        """The Log pane's font size: the one last chosen, or the platform default.

        It is saved rather than held by the window because a file opened from
        Explorer, or an Open in Studio link, starts a new copy of Studio on Windows,
        and every new copy began at the default again.
        """
        try:
            pt = int(self.settings.value("log_font_pt", LOG_FONT_DEFAULT_PT))
        except (TypeError, ValueError):
            pt = LOG_FONT_DEFAULT_PT
        lo, hi = LOG_FONT_RANGE
        return min(max(pt, lo), hi)

    def _set_log_font_size(self, pt):
        """Resize the Log pane's (fixed-width) font from the title-bar spinner, and
        remember the size for the next window."""
        self._log_font.setPointSize(int(pt))
        self.log.setFont(self._log_font)
        self.settings.setValue("log_font_pt", int(pt))

    def _arrange_docks(self):
        # A QTreeWidget gives the dock almost no width hint, so without an explicit
        # width the left column collapses to ~90px. Size it to fit the Inputs tree
        # (180px name col + Count) without being wide.
        self.resizeDocks([self.inputs_dock, self.display_dock], [290, 290],
                         Qt.Horizontal)
        # The left column spans the full height (it owns the bottom-left corner).
        # Give the Inputs tree enough height to show all categories without
        # scrolling; the Display panel takes the larger remaining share.
        self.resizeDocks([self.inputs_dock, self.display_dock], [300, 430],
                         Qt.Vertical)
        # Keep the Assistant a relatively narrow right column so the canvas stays
        # the main feature.
        self.resizeDocks([self.chat_dock], [380], Qt.Horizontal)

    def _make_chat_dock(self):
        # AI assistant (Phase A spike) — a chat that drives the app/engine via an
        # in-process run_python tool. The anthropic dep is optional and imported
        # lazily, so the dock loads even without it (sending then reports it).
        from .ai.assistant import Assistant
        from .chat_dock import ChatDock
        self.assistant = Assistant(self)
        chat = ChatDock(self.assistant, self)
        dock = QDockWidget("Assistant", self)
        dock.setObjectName("chat_dock")
        dock.setWidget(chat)
        self.addDockWidget(Qt.RightDockWidgetArea, dock)
        self.chat_dock = dock

    def refresh_inputs_view(self):
        """Re-render the Inputs canvas and the inputs tree after an external edit
        (e.g. the assistant mutated slope_data via run_python). Resyncs derived
        structures first, since the renderer reads those — e.g. reinforcement is
        plotted from the derived ``reinforce_lines``, not the ``reinforcement_lines``
        table the assistant edits, and geometry from ``polygons``/``ground_surface``."""
        if not self.doc.is_open:
            return
        sd = self.doc.slope_data
        try:
            from .editors import _resync_geometry
            _resync_geometry(sd)          # polygons/ground surface from profile_lines
        except Exception:
            traceback.print_exc()
        try:
            from xslope.fileio import build_reinforce_lines
            if sd.get("reinforcement_lines") is not None:
                sd["reinforce_lines"] = build_reinforce_lines(sd["reinforcement_lines"])
        except Exception:
            traceback.print_exc()
        self._render()
        self._populate_inputs_tree()

    def _install_log_capture(self):
        sys.stdout = _LogStream(self.log, sys.__stdout__)
        sys.stderr = _LogStream(self.log, sys.__stderr__)

    # --- actions / menus -------------------------------------------------
    def _make_actions(self):
        self.act_new = QAction("&New", self, shortcut=QKeySequence.New,
                               triggered=self.new_project)
        self.act_open = QAction("&Open…", self, shortcut=QKeySequence.Open,
                                triggered=self.open_dialog)
        self.act_import_dxf = QAction("&Import DXF…", self,
                                      triggered=self.import_dxf_dialog)
        self.act_import_gsz = QAction("Import &GeoStudio (SLOPE/W)…", self,
                                      triggered=self.import_gsz_dialog)
        self.act_import_slide2 = QAction("Import &Slide2…", self,
                                         triggered=self.import_slide2_dialog)
        self.act_import_rs2 = QAction("Import &RS2 (.fez)…", self,
                                      triggered=self.import_rs2_dialog)
        self.act_export_dxf = QAction("&Export Geometry (DXF)…", self, enabled=False,
                                      triggered=self.export_dxf_dialog)
        self.act_export_gsz = QAction("Export to GeoStudio (SLOPE/&W)…", self,
                                      enabled=False, triggered=self.export_gsz_dialog)
        self.act_export_pkg = QAction("Export &Project Package…", self, enabled=False,
                                      triggered=self.export_package_dialog)
        self.act_quit = QAction("&Quit", self, shortcut=QKeySequence.Quit,
                                triggered=self.close)
        self.act_undo = QAction("&Undo", self, shortcut=QKeySequence.Undo,
                                triggered=self._undo, enabled=False)
        self.act_redo = QAction("&Redo", self, shortcut=QKeySequence.Redo,
                                triggered=self._redo, enabled=False)
        self.act_about = QAction("&About", self, triggered=self._about)
        # The documentation is one click from anywhere in the app: it is the manual,
        # and it is also where the samples and the verification problems are listed,
        # so Studio keeps no in-app copy of either list.
        self.act_documentation = QAction("&Documentation", self,
                                         triggered=self.open_documentation)
        self.act_welcome = QAction("&Welcome", self, triggered=self.show_welcome)
        # The bug-report form on GitHub, with the version and platform filled in.
        # Its role is explicit so macOS leaves it in Help.
        self.act_report_problem = QAction("Report a &Problem…", self,
                                          triggered=self.report_problem)
        self.act_report_problem.setMenuRole(QAction.ApplicationSpecificRole)
        # Update items live in Help on every platform. macOS would otherwise be
        # free to re-home them by matching the text, so the role is explicit.
        self.act_check_updates = QAction("Check for &Updates…", self,
                                         triggered=self._check_updates)
        self.act_check_updates.setMenuRole(QAction.ApplicationSpecificRole)
        self.act_startup_check = QAction("Check for Updates at Startup", self,
                                         checkable=True)
        self.act_startup_check.setMenuRole(QAction.ApplicationSpecificRole)
        self.act_startup_check.setChecked(self.updates.startup_check_enabled())
        self.act_startup_check.toggled.connect(self.updates.set_startup_check_enabled)
        self.act_save = QAction("&Save", self, shortcut=QKeySequence.Save,
                                enabled=False, triggered=self.save)
        self.act_save_as = QAction("Save &As…", self, enabled=False, triggered=self.save_as)
        self.act_run = QAction("Run &LEM…", self, enabled=False, triggered=self.run_current)
        self.act_sensitivity = QAction("&Parametric…", self, enabled=False,
                                       triggered=self.run_sensitivity)
        self.act_reliability = QAction("&Reliability…", self, enabled=False,
                                       triggered=self.run_reliability)
        self.act_newmark = QAction("&Newmark…", self, enabled=False,
                                   triggered=self.run_newmark)
        self.act_build_mesh = QAction("Build &Mesh…", self, enabled=False,
                                      triggered=self.build_mesh)
        self.act_report = QAction("&Generate Report…", self, enabled=False,
                                  triggered=self.generate_report)

    def _make_menus(self):
        mb = self.menuBar()

        m_file = mb.addMenu("&File")
        m_file.addAction(self.act_new)
        m_file.addAction(self.act_open)
        self.recent_menu = m_file.addMenu("Open &Recent")
        m_file.addSeparator()
        m_file.addAction(self.act_import_dxf)
        m_file.addAction(self.act_import_gsz)
        m_file.addAction(self.act_import_slide2)
        m_file.addAction(self.act_import_rs2)
        m_file.addAction(self.act_export_dxf)
        m_file.addAction(self.act_export_gsz)
        m_file.addAction(self.act_export_pkg)
        m_file.addSeparator()
        m_file.addAction(self.act_report)
        m_file.addSeparator()
        m_file.addAction(self.act_save)
        m_file.addAction(self.act_save_as)
        m_file.addSeparator()
        m_file.addAction(self.act_quit)

        m_edit = mb.addMenu("&Edit")
        m_edit.addAction(self.act_undo)
        m_edit.addAction(self.act_redo)

        m_run = mb.addMenu("&Run")
        m_run.addAction(self.act_build_mesh)
        m_run.addSeparator()
        m_run.addAction(self.act_run)
        m_run.addAction(self.act_sensitivity)
        m_run.addAction(self.act_reliability)
        m_run.addAction(self.act_newmark)

        m_view = mb.addMenu("&View")
        m_view.addAction(self.inputs_dock.toggleViewAction())
        m_view.addAction(self.display_dock.toggleViewAction())
        m_view.addAction(self.log_dock.toggleViewAction())
        m_view.addAction(self.chat_dock.toggleViewAction())

        # Help reads outward first (the documentation and the welcome window),
        # then the update items, then About — which macOS moves to the application
        # menu on its own, by the action's text.
        m_help = mb.addMenu("&Help")
        m_help.addAction(self.act_documentation)
        m_help.addAction(self.act_welcome)
        m_help.addAction(self.act_report_problem)
        m_help.addSeparator()
        m_help.addAction(self.act_check_updates)
        m_help.addAction(self.act_startup_check)
        m_help.addSeparator()
        m_help.addAction(self.act_about)

    def _make_toolbar(self):
        tb = QToolBar("Main", self)
        tb.setObjectName("main_toolbar")
        self.addToolBar(tb)
        tb.addAction(self.act_new)
        tb.addAction(self.act_open)
        tb.addSeparator()
        # Undo / Redo split-buttons: the button does a single step; the dropdown
        # lists the labeled history and jumps to a chosen point (plan §Phase 2).
        self.undo_btn = self._make_history_button(self.act_undo, redo=False)
        self.redo_btn = self._make_history_button(self.act_redo, redo=True)
        tb.addWidget(self.undo_btn)
        tb.addWidget(self.redo_btn)
        tb.addSeparator()
        self.mode_label = QLabel(" Mode: ")
        tb.addWidget(self.mode_label)
        tb.addWidget(self._make_mode_segments())
        tb.addSeparator()
        tb.addAction(self.act_build_mesh)
        tb.addAction(self.act_run)
        # The Parametric study lives on the toolbar too (Norm's ask); the action's
        # existing mode-visibility hides the button where it does not apply.
        tb.addAction(self.act_sensitivity)
        # Reliability is a sibling of Parametric: deterministic what-ifs vs the
        # probabilistic (β / probability-of-failure) study.
        tb.addAction(self.act_reliability)
        # Newmark follows a yield coefficient run, and is rerun with each record
        # and scale, so it is one click away like the studies beside it.
        tb.addAction(self.act_newmark)
        # The report is the end of the workflow, so it sits at the end of the strip.
        tb.addSeparator()
        tb.addAction(self.act_report)
        # macOS's native style draws text-only toolbar buttons in the larger system
        # font and ignores setFont; a stylesheet forces the size so New/Open/Run LEM
        # match the "Mode:" label. pointSizeF() is -1 for pixel-defined fonts.
        pt = self.mode_label.font().pointSizeF()
        css = f"QToolButton {{ font-size: {pt:g}pt; }}\n" if pt > 0 else ""
        tb.setStyleSheet(css + self._mode_segment_css())

    # --- analysis mode ----------------------------------------------------
    def _make_mode_segments(self):
        """The analysis-mode switch: one checkable segment per entry in MODES,
        joined into a single strip, exclusive, one click to switch.

        The segments live in their own container with zero spacing rather than
        being added to the toolbar one by one: a toolbar's gap between widgets is
        the platform style's to choose, and this control has to read as one strip
        on Windows and on macOS alike. Each segment also answers to Ctrl+N (⌘N on
        macOS) in MODES order, and says so in its tooltip.

        Clicks go through :meth:`set_mode_index`, which calls the same
        ``_on_mode_changed`` slot the drop-down this replaced was wired to, so
        every side effect of a mode change is unchanged."""
        box = QWidget(self)
        box.setObjectName("mode_segments")
        row = QHBoxLayout(box)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(0)
        self.mode_buttons = QButtonGroup(self)
        self.mode_buttons.setExclusive(True)
        self.mode_actions = []
        last = len(MODES) - 1
        for i, (label, key) in enumerate(MODES):
            btn = QToolButton(box)
            btn.setObjectName(f"mode_segment_{key}")
            btn.setText(label)
            btn.setCheckable(True)
            btn.setToolButtonStyle(Qt.ToolButtonTextOnly)
            btn.setFocusPolicy(Qt.NoFocus)   # the strip is a switch, not a tab stop
            btn.setProperty("segment",
                            "first" if i == 0 else "last" if i == last else "middle")
            tip = f"{label} analysis mode"
            if i < 9:                        # Ctrl+1..9; a 10th mode would need more
                seq = QKeySequence(f"Ctrl+{i + 1}")
                act = QAction(label, self)
                act.setShortcut(seq)
                act.triggered.connect(lambda _=False, n=i: self.set_mode_index(n))
                self.addAction(act)          # window-level: no menu entry needed
                self.mode_actions.append(act)
                tip += f"  ({seq.toString(QKeySequence.NativeText)})"
            btn.setToolTip(tip)
            self.mode_buttons.addButton(btn, i)
            row.addWidget(btn)
        self.mode_buttons.idClicked.connect(self.set_mode_index)
        self._show_mode(self._mode)
        return box

    def _mode_segment_css(self):
        """Stylesheet for the mode strip: flat, joined, modestly padded.

        The metrics are spelled out because the native styles disagree about a
        text-only tool button — macOS pads it generously, Windows draws its own
        hover and checked chrome — and a strip that is tight on one platform and
        loose on the other is the complaint this control answers. The colors come
        from the palette, so the strip follows a light or dark system theme."""
        pal = self.palette()
        line = pal.mid().color().name()
        text = pal.buttonText().color().name()
        hover = pal.midlight().color().name()
        sel = pal.highlight().color().name()
        sel_text = pal.highlightedText().color().name()
        return f"""
        QWidget#mode_segments QToolButton {{
            padding: 3px 12px; margin: 0px;
            border: 1px solid {line}; border-left-width: 0px; border-radius: 0px;
            background: transparent; color: {text};
        }}
        QWidget#mode_segments QToolButton[segment="first"] {{
            border-left-width: 1px;
            border-top-left-radius: 4px; border-bottom-left-radius: 4px;
        }}
        QWidget#mode_segments QToolButton[segment="last"] {{
            border-top-right-radius: 4px; border-bottom-right-radius: 4px;
        }}
        QWidget#mode_segments QToolButton:hover:!checked {{ background: {hover}; }}
        QWidget#mode_segments QToolButton:checked {{
            background: {sel}; color: {sel_text}; border-color: {sel};
        }}
        """

    def _show_mode(self, mode):
        """Highlight the segment for ``mode`` without running a mode change.

        Only ``idClicked`` reaches the handler, and setChecked does not emit it,
        so this is the silent set the drop-down needed blockSignals for."""
        keys = [m for _, m in MODES]
        if mode not in keys:
            return
        btn = self.mode_buttons.button(keys.index(mode))
        if btn is not None:
            btn.setChecked(True)

    def set_mode_index(self, index):
        """Switch to ``MODES[index]`` from a segment click or its shortcut.

        Re-selecting the mode already in force does nothing, matching the
        drop-down this replaced: it signalled on a change of index, not on every
        pick, so nothing re-rendered when the user chose what was already set."""
        if not 0 <= index < len(MODES):
            return
        mode = MODES[index][1]
        self._show_mode(mode)       # a shortcut has to move the highlight too
        if mode == self._mode:
            return
        self._on_mode_changed(index)

    # --- undo / redo history ---------------------------------------------
    def _make_history_button(self, action, redo):
        """A toolbar split-button: clicking runs ``action`` (single step); the
        dropdown lists the labeled history and jumps to a chosen point."""
        btn = QToolButton(self)
        btn.setDefaultAction(action)
        btn.setToolButtonStyle(Qt.ToolButtonTextOnly)
        btn.setPopupMode(QToolButton.MenuButtonPopup)
        menu = QMenu(btn)
        menu.aboutToShow.connect(lambda m=menu, r=redo: self._populate_history_menu(m, r))
        btn.setMenu(menu)
        return btn

    def _populate_history_menu(self, menu, redo):
        menu.clear()
        labels = self.doc.redo_labels() if redo else self.doc.undo_labels()
        verb = "Redo" if redo else "Undo"
        if not labels:
            menu.addAction(f"Nothing to {verb.lower()}").setEnabled(False)
            return
        for i, label in enumerate(labels):
            # Selecting entry i means jump past steps 0..i, i.e. i+1 steps.
            act = menu.addAction(f"{verb} {label}")
            act.triggered.connect(lambda _=False, n=i + 1, r=redo: self._history_multi(n, r))

    def _undo(self):
        self._history_step(self.doc.undo)

    def _redo(self):
        self._history_step(self.doc.redo)

    def _history_multi(self, n, redo):
        self._history_step((lambda: self.doc.redo_steps(n)) if redo
                           else (lambda: self.doc.undo_steps(n)))

    def _history_step(self, fn):
        """Run an undo/redo on the document, then reconcile derived state: the
        restored ``slope_data`` (mesh included) time-travels inside the snapshot, but
        cached LEM/seep/FEM *solutions* live outside it and are now stale, so drop
        them and re-sync the mesh/run gating to the restored geometry."""
        if not self.doc.is_open:
            return
        fn()                                  # emits changed -> _render (redraw + enable)
        self.invalidate_results(clear_mesh=False)   # drop stale solution tabs; keep mesh
        self.doc.results["mesh"] = self.doc.slope_data.get("mesh")
        self._update_run_actions()            # Seep/FEM gate follows the restored mesh
        self._populate_inputs_tree()

    # --- new / open / recent ---------------------------------------------
    # --- a run keeps the model it started on ------------------------------
    def _run_going(self):
        """Whether a run is going: an analysis, a mesh, or a report."""
        return (self._runner is not None or self._seep_runner is not None
                or self._fem_runner is not None or self._sens_runner is not None
                or self._rel_runner is not None
                or self._report_runner is not None or self._mesh_busy)

    def _apply_run_lock(self):
        """While a run is going the model can be looked at and not changed: an open
        editor's OK waits, and so do Undo and Redo."""
        going = self._run_going()
        self.act_undo.setEnabled(self.doc.can_undo() and not going)
        self.act_redo.setEnabled(self.doc.can_redo() and not going)
        if self._editor_lock is not None:
            self._editor_lock.hold(going)

    def _open_in_second_window(self, argument):
        """Open what was asked for in a second Studio, leaving this model to its run.

        ``argument`` is a file, or a key of ``second_window.ACTIONS``. A file that is
        already open here is refused instead: both windows would save results under
        its name.
        """
        name = os.path.basename(str(argument))
        action = argument in second_window.ACTIONS
        here = self.doc.path
        if (not action and here and os.path.exists(here) and os.path.exists(argument)
                and os.path.samefile(here, argument)):
            QMessageBox.information(
                self, "Run in progress",
                f"{name} is already open, and a run is going on it. To open it again, "
                f"wait for the run to finish or cancel it.")
            return
        sent = None if action else os.path.realpath(argument)
        if sent in self._second_windows and QMessageBox.question(
                self, "Already opened in a second window",
                f"{name} was already opened in a second window. If it is still open there, "
                f"saving in one window overwrites what was saved in the other.\n\n"
                f"Open another window on it?",
                QMessageBox.Open | QMessageBox.Cancel,
                QMessageBox.Cancel) != QMessageBox.Open:
            return
        try:
            second_window.start(argument, second_window.beside(self))
        except OSError as exc:
            traceback.print_exc()
            QMessageBox.warning(
                self, "Run in progress",
                f"A run is going, and a second window could not be started for "
                f"{'the new project' if action else name}. Wait for the run to finish "
                f"or cancel it, then try again.\n\n{exc}")
            return
        if sent:
            self._second_windows.add(sent)
        self.statusBar().showMessage(
            ("Opening a second window" if action else f"Opening {name} in a second window")
            + ". The run continues in this one.")
        # Long enough to be read, and for the other window to come up and say it too.
        self._hold_message_until = time.monotonic() + 10.0

    def _for_another_model(self, runner):
        """Whether ``runner`` started on a model that is no longer the open one. Its
        results are dropped: shown or saved here, they would pass for this model's."""
        return getattr(runner, "loaded_id", self._loaded_id) != self._loaded_id

    def new_project(self):
        if self._run_going():
            self._open_in_second_window("--new")
            return
        if not self._confirm_discard():
            return
        self.log.clear()          # the log described the project being replaced
        self.doc.new()
        self.statusBar().showMessage(
            "New project — edit the inputs, then Save As to write an Excel file.")

    def _confirm_discard(self):
        """Prompt to save/discard if the current doc has unsaved edits.
        Returns False if the user cancels (caller should abort)."""
        if not (self.doc.is_open and self.doc.dirty):
            return True
        res = QMessageBox.question(
            self, "Unsaved changes", "Discard unsaved changes to the current project?",
            QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel)
        if res == QMessageBox.Cancel:
            return False
        if res == QMessageBox.Save:
            self.save()
            return not self.doc.dirty   # abort if the save failed/was cancelled
        return True

    def open_dialog(self):
        start = os.path.dirname(self._recent[0]) if self._recent else ""
        path, _ = QFileDialog.getOpenFileName(
            self, "Open XSLOPE input file", start,
            "XSLOPE projects (*.xlsx *.xslz);;Excel files (*.xlsx);;"
            "Project packages (*.xslz);;All files (*)")
        if path:
            self.open_path(path)

    def eventFilter(self, obj, event):
        if (event.type() in _DROP_EVENTS and isinstance(obj, QWidget)
                and (obj is self or self.isAncestorOf(obj))):
            path = _dropped_project(event.mimeData())
            if path:
                event.acceptProposedAction()
                if event.type() == QEvent.Drop:
                    # After the drop returns: opening may ask about unsaved
                    # changes, and a dialog inside a drop handler holds the
                    # drag open in the file manager it came from.
                    QTimer.singleShot(0, lambda: self.open_path(path))
                return True
        return super().eventFilter(obj, event)

    def open_path(self, path):
        going = self._run_going()
        if not going and not self._confirm_discard():
            return
        if is_package(path):
            # A package is transport: unpack it to loose files first, then open the
            # workbook that comes out through this same path — so recent files, the
            # window title and everything downstream see an ordinary .xlsx.
            path = self._unpack_package(path)
            if not path:
                return
        if going:
            self._open_in_second_window(path)
            return
        try:
            self.doc.load(path)
        except Exception as exc:  # ValueError from the loader, or anything else
            traceback.print_exc()
            QMessageBox.critical(self, "Could not open file",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return
        self._add_recent(path)

    def _unpack_package(self, package):
        """Turn a .xslz package back into loose files; return the workbook to open.

        Returns None if the user cancels or the extraction fails. The destination is
        never reused or written over without being asked: the dialog offers the
        project already in an existing folder, or a fresh folder beside it.
        """
        try:
            names = package_contents(package)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not open package",
                                 f"{os.path.basename(package)}:\n\n{exc}")
            return None
        dlg = UnpackPackageDialog(package, self)
        if not dlg.exec():
            return None
        dest, mode = dlg.chosen()
        workbook = os.path.join(dest, names[0])
        if mode == "existing":
            if not os.path.isfile(workbook):
                QMessageBox.critical(
                    self, "Could not open package",
                    f"{dest} holds no {names[0]}, so there is no project in it to "
                    f"open. Choose another folder, or Extract Fresh.")
                return None
            self.statusBar().showMessage(
                f"Opened the project already in {os.path.basename(dest)}")
            return workbook
        try:
            workbook = unpack(package, dest=dest)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not unpack package",
                                 f"{os.path.basename(package)}:\n\n{exc}")
            return None
        self.statusBar().showMessage(
            f"Unpacked {os.path.basename(package)} to {dest}")
        return workbook

    # --- xslope:// links (the docs' "Open in Studio") ----------------------
    def download_dir(self):
        """Where a package fetched from a link is saved — the user's Downloads
        folder, or the home folder on a system that has none. Somewhere durable and
        visible, like every other destination in the packaging flow: what comes out
        of the package is a workbook the user is going to open in Excel."""
        for kind in (QStandardPaths.DownloadLocation, QStandardPaths.HomeLocation):
            path = QStandardPaths.writableLocation(kind)
            if path:
                return path
        return os.path.expanduser("~")

    def open_scheme_url(self, uri):
        """Act on an ``xslope://open?url=...`` link — the docs' Open in Studio.

        The link arrives from the operating system, which got it from a web page,
        which can be any page anywhere: the scheme is registered system-wide, not
        for one site. So the order here is the order of :mod:`studio.urlscheme`'s
        promises — understand the verb, check the host, ASK, and only then touch the
        network — and the last step is the ordinary :meth:`open_path`, so a package
        that arrives this way is unpacked and opened exactly like one that was
        double-clicked.

        Returns the downloaded package's path, or None if the link was refused, the
        user cancelled, or the download failed. Every refusal is shown to the user
        with the thing that was refused named in it.
        """
        try:
            _verb, url = urlscheme.parse_request(uri)
            urlscheme.check_url(url)
        except urlscheme.SchemeError as exc:
            QMessageBox.warning(self, "XSLOPE link", str(exc))
            return None
        except Exception as exc:
            # urlscheme's contract is that every refusal is a SchemeError, and a
            # check stands here anyway: whatever a link contains, the outcome has to
            # be a dialog. An exception reaching Qt from an OS-delivered link takes
            # the window down with the user's unsaved work in it.
            traceback.print_exc()
            QMessageBox.warning(self, "XSLOPE link",
                                f"{uri} could not be read as an XSLOPE link:\n\n{exc}")
            return None
        name = urlscheme.package_name(url)
        dest_dir = self.download_dir()
        answer = QMessageBox.question(
            self, "Open a project from the web?",
            f"XSLOPE Studio will download the project package\n\n    {name}\n\n"
            f"from {urlparse(url).hostname}, save it in {dest_dir}, and open it.\n\n"
            f"{url}\n\nDownload it?",
            QMessageBox.Yes | QMessageBox.Cancel, QMessageBox.Cancel)
        if answer != QMessageBox.Yes:
            return None
        self.statusBar().showMessage(f"Downloading {name}...")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            package = urlscheme.download_package(url, dest_dir)
        except Exception as exc:
            if not isinstance(exc, urlscheme.SchemeError):
                traceback.print_exc()          # as above: never out to Qt
            QApplication.restoreOverrideCursor()
            self.statusBar().clearMessage()
            QMessageBox.critical(self, "Could not download the project", str(exc))
            return None
        finally:
            if QApplication.overrideCursor() is not None:
                QApplication.restoreOverrideCursor()
        self.statusBar().showMessage(f"Downloaded {name}")
        self.open_path(package)
        return package

    def _results_off_disk(self):
        """True if the session holds a mesh or solution with no sidecar beside the
        workbook yet — the state in which packaging would ship a project without the
        results the user is looking at. A run does not dirty the document (results
        are not edits), so the dirty flag alone does not see this."""
        if not self.doc.path:
            return True
        stem = os.path.splitext(self.doc.path)[0]
        results = self.doc.results
        if (self.doc.slope_data.get("mesh") is not None
                and not os.path.exists(f"{stem}_mesh.json")):
            return True
        for bc in (results.get("seep_solutions") or {}):
            suffix = "_seep.csv" if bc == 1 else f"_seep{bc}.csv"
            if not os.path.exists(f"{stem}{suffix}"):
                return True
        if results.get("transient_seep") and not os.path.exists(f"{stem}_tseep.csv"):
            return True
        if results.get("fem_solution") and not os.path.exists(f"{stem}_fem_nodes.csv"):
            return True
        return False

    def export_package_dialog(self):
        """Collect the project into one .xslz package — the workbook plus every
        sidecar written beside it — so it can be emailed, uploaded or handed over as
        a single file.

        The package is built from the files ON DISK, so a project with edits or with
        a mesh/solution this session has not written out yet is saved first. A
        package whose workbook disagreed with the results zipped beside it would be
        exactly the stale-sidecar trouble the format exists to prevent."""
        if not self.doc.is_open:
            return
        if self.doc.dirty or not self.doc.path or self._results_off_disk():
            res = QMessageBox.question(
                self, "Save before packaging?",
                "A package holds the project as it stands on disk, and this one has "
                "work that is not written out yet. Save it first?",
                QMessageBox.Save | QMessageBox.Cancel)
            if res != QMessageBox.Save:
                return
            self.save()
            if self.doc.dirty or not self.doc.path:
                return          # the save failed or was cancelled
        stem = os.path.splitext(self.doc.path)[0]
        # The dialog appends the extension itself (setDefaultSuffix) rather than this
        # code appending it afterwards: a name typed without one has to become
        # "name.xslz" BEFORE the dialog checks whether that file exists, or the
        # overwrite confirmation is asked about a file nobody is going to write.
        dlg = QFileDialog(self, "Export project package", stem + PACKAGE_EXT,
                          f"XSLOPE project packages (*{PACKAGE_EXT})")
        dlg.setAcceptMode(QFileDialog.AcceptSave)
        dlg.setDefaultSuffix(PACKAGE_EXT.lstrip("."))
        if not dlg.exec():
            return
        selected = dlg.selectedFiles()
        if not selected:
            return
        path = selected[0]
        try:
            pack(self.doc.path, dest=path, overwrite=True)   # the dialog confirmed
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not export package",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return
        n = len(package_contents(path))
        self.statusBar().showMessage(
            f"Exported {os.path.basename(path)} — {n} file(s)")

    def import_dxf_dialog(self):
        """Import a DXF into a fresh project (confirm discard first, like Open). A
        wizard maps each DXF layer to an input feature — material zone, profile
        line, piezo line, distributed load, reinforcement, failure circles, or
        ignore. Geometry populates the features; non-geometric properties come in
        as editable placeholders. Left unsaved so the user fills those in and
        Saves As."""
        if self._run_going():
            self._open_in_second_window("--import-dxf")
            return
        if not self._confirm_discard():
            return
        start = os.path.dirname(self._recent[0]) if self._recent else ""
        path, _ = QFileDialog.getOpenFileName(
            self, "Import DXF", start, "DXF drawings (*.dxf);;All files (*)")
        if not path:
            return
        try:
            layers, warnings = self.doc.read_dxf_layers(path)
        except ImportError:
            traceback.print_exc()
            QMessageBox.critical(
                self, "DXF support not installed",
                "Reading and writing DXF files needs the 'ezdxf' package, which "
                "isn't installed in this environment.\n\nInstall it with:\n\n"
                "    pip install ezdxf\n\n(or reinstall with the 'cad'/'gui' extra: "
                "pip install \"xslope[gui]\"), then restart XSLOPE Studio.")
            return
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not import DXF",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return
        from xslope.cad import suggest_dxf_target
        wizard = DxfImportDialog(layers, suggest_dxf_target, self)
        if not wizard.exec():
            return
        try:
            notes = self.doc.build_from_dxf_mapping(layers, wizard.result())
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not import DXF",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return
        d = self.doc.slope_data
        for w in warnings:                         # surface to the Log pane
            print(f"DXF import warning: {w}")
        self.statusBar().showMessage(
            f"Imported {os.path.basename(path)} — "
            f"{len(d.get('materials') or [])} material(s), "
            f"{len(d.get('profile_lines') or d.get('polygons') or [])} geometry item(s), "
            f"{len(d.get('circles') or [])} circle(s). Fill in properties, then Save As.")
        allnotes = list(notes) + list(warnings)
        if allnotes:
            QMessageBox.information(
                self, "DXF imported",
                "Imported with notes:\n\n• " + "\n• ".join(allnotes) +
                "\n\nSee the Log pane for details.")

    def import_gsz_dialog(self):
        """Import a GeoStudio SLOPE/W model (.gsz) into a fresh project (confirm
        discard first, like Open).

        A .gsz needs no mapping wizard — its geometry, materials and water conditions
        are already identified — so the only prompt is which analysis to import, since
        a file usually holds several and they can differ in materials. Whatever the
        import does not bring across (among others SLOPE/W's search definition and
        strength or pore-pressure options XSLOPE does not have) comes back as notes
        and is shown, not dropped quietly. Left unsaved so the user reviews it and Saves As."""
        if self._run_going():
            self._open_in_second_window("--import-geostudio")
            return
        if not self._confirm_discard():
            return
        start = os.path.dirname(self._recent[0]) if self._recent else ""
        path, _ = QFileDialog.getOpenFileName(
            self, "Import GeoStudio", start,
            "GeoStudio projects (*.gsz);;All files (*)")
        if not path:
            return
        try:
            gsz, analyses = self.doc.read_gsz_analyses(path)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not import GeoStudio file",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return

        if len(analyses) == 1:
            analysis_id = analyses[0]["id"]        # nothing to choose
        else:
            picker = GszImportDialog(analyses, self)
            if not picker.exec():
                return
            analysis_id = picker.result()

        try:
            caveats = self.doc.build_from_gsz(gsz, analysis_id)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not import GeoStudio file",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return

        d = self.doc.slope_data
        for c in caveats:                          # surface to the Log pane
            print(f"GeoStudio import note: {c}")
        self.statusBar().showMessage(
            f"Imported {os.path.basename(path)} — "
            f"{len(d.get('materials') or [])} material(s), "
            f"{len(d.get('polygons') or [])} zone(s), "
            f"{len(d.get('circles') or [])} circle(s). Review, then Save As.")
        if caveats:
            QMessageBox.information(
                self, "GeoStudio imported",
                "Imported with notes:\n\n• " + "\n• ".join(caveats) +
                "\n\nSee the Log pane for details.")

    def import_slide2_dialog(self):
        """Import a Rocscience Slide2 model (.sli/.slim/.slmd) into a fresh project
        (confirm discard first, like Open).

        Like a .gsz, a Slide2 file needs no mapping wizard — its geometry, materials
        and water conditions are already identified — so the only prompt is which
        scenario to import, since a .slmd usually holds several (a base case plus
        variants) and they can differ in geometry and water as well as materials.
        Whatever the import does not bring across (Slide2's search itself, for
        one, which arrives as a search window) comes back as caveats and is shown,
        not dropped quietly. Most Slide2 tutorial models are search-only, so the
        import routinely arrives with no failure circle — the document still opens for editing (the caveat says
        so) and the user defines circles afterward. Left unsaved so the user reviews
        it and Saves As."""
        if self._run_going():
            self._open_in_second_window("--import-slide2")
            return
        if not self._confirm_discard():
            return
        start = os.path.dirname(self._recent[0]) if self._recent else ""
        path, _ = QFileDialog.getOpenFileName(
            self, "Import Slide2", start,
            "Slide2 models (*.slmd *.slim *.sli);;All files (*)")
        if not path:
            return
        try:
            d, scenarios = self.doc.read_slide2_scenarios(path)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not import Slide2 file",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return

        if len(scenarios) == 1:
            scenario = scenarios[0]["index"]        # nothing to choose
        else:
            picker = Slide2ImportDialog(scenarios, self)
            if not picker.exec():
                return
            scenario = picker.result()

        try:
            caveats = self.doc.build_from_slide2(d, scenario)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not import Slide2 file",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return

        d2 = self.doc.slope_data
        for c in caveats:                          # surface to the Log pane
            print(f"Slide2 import note: {c}")
        self.statusBar().showMessage(
            f"Imported {os.path.basename(path)} — "
            f"{len(d2.get('materials') or [])} material(s), "
            f"{len(d2.get('polygons') or [])} zone(s), "
            f"{len(d2.get('circles') or [])} circle(s). Review, then Save As.")
        if caveats:
            QMessageBox.information(
                self, "Slide2 imported",
                "Imported with notes:\n\n• " + "\n• ".join(caveats) +
                "\n\nSee the Log pane for details.")

    def import_rs2_dialog(self):
        """Import a Rocscience RS2 finite-element model (.fez) into a fresh project
        (confirm discard first, like Open).

        A .fez holds exactly one model — RS2 has no notion of bundling several
        scenarios/analyses in one file the way a .gsz or .slmd does — so there is no
        scenario picker: the only prompt is which file to open. Geometry, materials
        and water conditions import directly, and so do the strength-reduction search
        areas, joints and supports; what the import does not bring across (a finite
        element groundwater analysis, for one) comes back as caveats and is shown,
        not dropped quietly. RS2's slope-stability
        result is a finite-element SSR field, not a limit-equilibrium search, so the
        import NEVER carries a failure surface — the document still opens for
        editing (the caveat says so) and the user defines circles afterward, same as
        a search-only Slide2 import. Left unsaved so the user reviews it and Saves
        As."""
        if self._run_going():
            self._open_in_second_window("--import-rs2")
            return
        if not self._confirm_discard():
            return
        start = os.path.dirname(self._recent[0]) if self._recent else ""
        path, _ = QFileDialog.getOpenFileName(
            self, "Import RS2", start, "RS2 models (*.fez);;All files (*)")
        if not path:
            return
        try:
            caveats = self.doc.build_from_fez(path)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not import RS2 file",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return

        d = self.doc.slope_data
        for c in caveats:                          # surface to the Log pane
            print(f"RS2 import note: {c}")
        self.statusBar().showMessage(
            f"Imported {os.path.basename(path)} — "
            f"{len(d.get('materials') or [])} material(s), "
            f"{len(d.get('polygons') or [])} zone(s), "
            f"{len(d.get('circles') or [])} circle(s). Review, then Save As.")
        if caveats:
            QMessageBox.information(
                self, "RS2 imported",
                "Imported with notes:\n\n• " + "\n• ".join(caveats) +
                "\n\nSee the Log pane for details.")

    def export_gsz_dialog(self):
        """Export the current model to a GeoStudio SLOPE/W project (.gsz) — material
        zones become regions, materials become SLOPE/W materials, and the water,
        loads, reinforcement, piles, tension crack and slip surface their SLOPE/W
        counterparts. The analysis is written with the LEM method and slice count the
        Run LEM dialog would use on this file.

        A .gsz cannot carry everything xslope models. What does not cross comes back
        as caveats and is shown, so the user knows what to re-create on the GeoStudio
        side."""
        from xslope.geostudio import export_gsz
        stem = (os.path.splitext(os.path.basename(self.doc.path))[0]
                if self.doc.path else "model")
        start = (os.path.join(os.path.dirname(self.doc.path), stem + ".gsz")
                 if self.doc.path else stem + ".gsz")
        path, _ = QFileDialog.getSaveFileName(
            self, "Export to GeoStudio", start, "GeoStudio projects (*.gsz)")
        if not path:
            return
        if not path.lower().endswith(".gsz"):
            path += ".gsz"
        # The method and slice count a run of this file would use: the last Run LEM
        # dialog choice on it, else the file's own, else the dialog's own defaults
        # (Spencer, 40 slices; dialogs.py).
        lem = self._file_defaults("lem")
        try:
            caveats = export_gsz(self.doc.slope_data, path, analysis_name=stem,
                                 method=lem.get("method") or "spencer",
                                 num_slices=lem.get("num_slices") or 40)
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not export to GeoStudio", f"{exc}")
            return
        for c in caveats:
            print(f"GeoStudio export note: {c}")
        self.statusBar().showMessage(f"Exported {os.path.basename(path)}")
        if caveats:
            QMessageBox.information(
                self, "Exported to GeoStudio",
                "Exported with notes:\n\n• " + "\n• ".join(caveats) +
                "\n\nSee the Log pane for details.")

    def export_dxf_dialog(self):
        """Export the current model's geometry to a structured (layered) DXF via
        the engine's ``export_dxf`` — material zones on per-material layers, and
        profile lines / circles / reinforcement / dloads / piezo on their reserved
        feature layers. Unlike the per-view canvas Save→DXF (which writes the
        rendered picture), this is the clean geometry export meant for re-import."""
        if not self.doc.is_open:
            return
        stem = os.path.splitext(os.path.basename(self.doc.path))[0] if self.doc.path else "geometry"
        start = os.path.join(os.path.dirname(self.doc.path), stem + ".dxf") if self.doc.path else stem + ".dxf"
        path, _ = QFileDialog.getSaveFileName(
            self, "Export geometry (DXF)", start, "DXF drawings (*.dxf)")
        if not path:
            return
        if not path.lower().endswith(".dxf"):
            path += ".dxf"
        try:
            from xslope.cad import export_dxf
            export_dxf(self.doc.slope_data, path)
        except ImportError:
            traceback.print_exc()
            QMessageBox.critical(
                self, "DXF support not installed",
                "Writing DXF files needs the 'ezdxf' package.\n\nInstall it with:\n\n"
                "    pip install ezdxf\n\nthen restart XSLOPE Studio.")
            return
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Could not export DXF",
                                 f"{os.path.basename(path)}:\n\n{exc}")
            return
        self.statusBar().showMessage(f"Exported geometry to {os.path.basename(path)}")

    def _add_recent(self, path):
        path = os.path.abspath(path)
        self._recent = [path] + [p for p in self._recent if p != path]
        self._recent = self._recent[:MAX_RECENT]
        self.settings.setValue("recent_files", self._recent)
        self._update_recent_menu()

    def _update_recent_menu(self):
        self.recent_menu.clear()
        if not self._recent:
            empty = self.recent_menu.addAction("(none)")
            empty.setEnabled(False)
            return
        for path in self._recent:
            act = self.recent_menu.addAction(path)
            act.triggered.connect(lambda _=False, p=path: self.open_path(p))

    # --- document signal handlers ---------------------------------------
    def _on_loaded(self):
        self._loaded_id += 1          # see _for_another_model
        self.act_save.setEnabled(True)
        self.act_save_as.setEnabled(True)
        self.act_export_dxf.setEnabled(True)
        self.act_export_gsz.setEnabled(True)
        self.act_export_pkg.setEnabled(True)
        self.styles_btn.setEnabled(True)
        self.assistant.reset()        # new project -> fresh conversation
        # The Run LEM, Build Mesh, and Run FEM dialogs remember their last choices
        # only while the file they were made on is open: a newly opened file opens
        # them on the run options it declares (main sheet), not on the last file's.
        self._last_lem_opts = {}
        self._last_mesh_opts = {}
        self._last_fem_opts = {}
        self._run_inputs = {}         # a run still going was for the file before
        self._clear_result_tabs()
        # Restore saved solutions first so the default mode can see whether an FEM
        # solution exists, then pick the mode that fits this file.
        self._load_solution_sidecars()
        self._mode = self._default_mode()
        self._show_mode(self._mode)   # set silently; we render explicitly below
        self._sync_mesh_views()       # Seep · Mesh and FEM · Mesh, when it has a mesh
        self._apply_mode_to_views()
        self._update_run_actions()
        self.canvas.reset_fit()       # fit the fresh file to the window
        self._render()
        self._populate_inputs_tree()
        self._update_title()
        n = len(self.doc.slope_data.get("materials", []))
        name = os.path.basename(self.doc.path) if self.doc.path else "untitled"
        self.statusBar().showMessage(
            f"Loaded {name} — {n} material(s). "
            f"Click an underlined input to edit it.")

    def _default_mode(self):
        """Pick the mode that fits the loaded file. In priority order: FEM if a mesh
        and a restored FEM solution are present; Seep if the materials carry only
        seepage properties (conductivity, no strength); FEM if a mesh is present and
        the materials define the elastic properties FEM needs (E, nu) — the mesh is
        there for a stress analysis, not for seepage pore pressures; otherwise LEM."""
        sd = self.doc.slope_data
        has_mesh = sd.get("mesh") is not None
        materials = sd.get("materials", [])
        if has_mesh and "fem_solution" in self.doc.results:
            return "fem"
        if self._materials_seep_only(materials):
            return "seep"
        if has_mesh and self._materials_fem_ready(materials):
            return "fem"
        return "lem"

    @staticmethod
    def _materials_fem_ready(materials):
        """True when every material carries the elastic properties an FEM stress
        analysis needs — Young's modulus E > 0 (fileio defaults E to 0 when blank,
        so a non-zero E on all materials means FEM was deliberately set up). This is
        the same precondition build_fem_data enforces, so it flags a file that is
        ready to run FEM rather than one that merely has a mesh for seepage."""
        def num(v):
            try:
                return float(v)
            except (TypeError, ValueError):
                return 0.0

        if not materials:
            return False
        return all(num(m.get("E")) > 0 for m in materials)

    @staticmethod
    def _materials_seep_only(materials):
        """True when at least one material defines seepage conductivity and none
        defines strength — i.e. a pure seepage problem. A material is usable for
        LEM only if it has unit weight / cohesion / friction angle; when gamma, c
        and phi are all blank for every material, the file cannot be analyzed by
        LEM."""
        def num(v):
            try:
                return float(v or 0)
            except (TypeError, ValueError):
                return 0.0

        def lem_capable(m):
            return num(m.get("gamma")) > 0 or num(m.get("c")) > 0 or num(m.get("phi")) > 0

        def has_seep(m):
            return num(m.get("k1")) > 0 or num(m.get("k2")) > 0

        if not materials:
            return False
        return any(has_seep(m) for m in materials) and not any(
            lem_capable(m) for m in materials)

    def _load_solution_sidecars(self):
        """Restore any saved seep / FEM solution sidecars next to the .xlsx so
        their result tabs appear immediately — no re-solve needed. The mesh is
        loaded by ``load_slope_data`` (``{stem}_mesh.json``); we rebuild the
        seep/FEM data on it and read the saved nodal/element results back in.
        Best-effort: a mismatched or unreadable sidecar is skipped, not fatal."""
        if not self.doc.path:
            return
        mesh = self.doc.slope_data.get("mesh")
        if mesh is None:                       # no mesh -> no FE solution to restore
            return
        stem = os.path.splitext(self.doc.path)[0]
        self._restore_seep_sidecar(mesh, stem)
        self._restore_transient_sidecar(mesh, stem)
        self._restore_fem_sidecar(mesh, stem)

    def _restore_seep_sidecar(self, mesh, stem):
        # Restore each BC set that has a sidecar: _seep.csv (BC 1) and _seep2.csv
        # (BC 2, rapid drawdown). Each lands in its own pair of tabs.
        for bc, suffix in ((1, "_seep.csv"), (2, "_seep2.csv")):
            path = f"{stem}{suffix}"
            if not os.path.exists(path):
                continue
            try:
                from xslope.seep import build_seep_data, import_seep_solution
                seep_data = build_seep_data(mesh, self.doc.slope_data, seep_bc=bc)
                solution = import_seep_solution(seep_data, path)
            except Exception:
                traceback.print_exc()   # streams to the Log pane; load still succeeds
                continue
            bundle = {"seep_data": seep_data, "solution": solution,
                      "options": {"bc": bc},
                      "solved_from": self._seepage_record(bc)}
            self.doc.results.setdefault("seep_solutions", {})[bc] = bundle
            # load_slope_data has normally already read this same sidecar into
            # seep_u/seep_u2. Applying it again here costs nothing and closes the
            # gap where it did not: the loader's read is best-effort and warns on
            # failure, and it reads nothing at all when no material declares
            # u = seep at load time.
            self._apply_seep_field(bundle, bc)
            self._show_seep_data(seep_data, bc)
            self._show_seep_solution(bc)
            print(f"Restored saved seepage solution (BC set {bc}) from "
                  f"{os.path.basename(path)}.")

    def _restore_transient_sidecar(self, mesh, stem):
        # Restore a saved transient run ({stem}_tseep.csv + _tseep_meta.json) into the
        # Seep · Transient tab (frames + play bar). Best-effort: a mismatched or
        # unreadable sidecar is skipped, not fatal.
        if not os.path.exists(f"{stem}_tseep.csv"):
            return
        try:
            from xslope.seep import build_seep_data, import_transient_solution
            seep_data = build_seep_data(mesh, self.doc.slope_data, seep_bc=1)
            loaded = import_transient_solution(seep_data, stem)
        except Exception:
            traceback.print_exc()   # streams to the Log pane; load still succeeds
            return
        bundle = {"mode": "transient", "seep_data": seep_data,
                  "transient": loaded, "frames": loaded["frames"],
                  "options": {"mode": "transient"},
                  "solved_from": self._seepage_record("transient")}
        self.doc.results["transient_seep"] = bundle
        self._show_transient_seep(bundle, keep_index=False)
        print(f"Restored saved transient seepage solution "
              f"({len(loaded['frames'])} frame(s)) from "
              f"{os.path.basename(stem)}_tseep.csv.")

    def _restore_fem_sidecar(self, mesh, stem):
        if not os.path.exists(f"{stem}_fem_nodes.csv"):
            return
        try:
            from xslope.fem import build_fem_data, import_fem_solution, import_fem_meta
            fem_data = build_fem_data(self.doc.slope_data, mesh)
            try:
                solution = import_fem_solution(fem_data, stem)
            except ValueError as exc:
                # Stale sidecar: saved against a different mesh than the one now on
                # disk (e.g. the mesh was rebuilt in an older build that left the
                # sidecar behind). Skip it quietly — no traceback — rather than
                # failing the load; a fresh solve + Save re-syncs it.
                print(f"Skipping stale FEM solution sidecar: {exc}")
                return
            meta = import_fem_meta(stem) or {}
            # The strength-reduction factor the saved field was solved at, where
            # the file records one. It is NOT the factor of safety: F is the last
            # trial the solve converged at, FS the bracket midpoint the run
            # reported, and the subplot titles name them differently. Falling back
            # to FS printed it as "rendered at last converged F" over a trial that
            # was never run — rs2_28a records FS = 1.606 and no F at all, and its
            # only recorded trial is the 1.847 in its failure sidecar. Absent F is
            # absent: _fs_title then titles the panel without one.
            F_saved = meta.get("F")
            if F_saved is not None:
                solution["F"] = F_saved
        except Exception:
            traceback.print_exc()
            return
        # import_fem_solution nests the reconstructed at-failure snapshot under
        # solution["failure_solution"] (absent for sidecars saved before it
        # existed, or an SSRM run with no capture). Lift it onto the bundle
        # itself — that's the shape _rerender_fem_results/_on_fem_succeeded use
        # to thread it into the canvas render opts (see render_fem_results).
        failure_solution = solution.pop("failure_solution", None)
        # What was run is "analysis" in the sidecar Studio writes and
        # "analysis_type" in the ones the benchmark figures were built with. Both
        # are read, because a restored strength reduction run that arrives as
        # "loaded" is one whose factor of safety the report will not state.
        analysis = meta.get("analysis") or meta.get("analysis_type") or "loaded"
        self.doc.results["fem_solution"] = {
            "fem_data": fem_data, "solution": solution, "FS": meta.get("FS"),
            "fs_is_lower_bound": bool(meta.get("fs_is_lower_bound")),
            "analysis": analysis,
            "failure_solution": failure_solution,
            # The whole record the run kept of itself, carried the way a live run
            # carries it, so a report generated from a reopened model says how the
            # answer was reached and not only what it was. This is the shape
            # xslope.report.solutions_from_sidecars builds for the same files.
            "meta": meta}
        self._show_fem_data(fem_data)
        self._show_fem_results()
        fs = meta.get("FS")
        from xslope.fem import ssrm_fs_text
        fs_note = (f" (SSRM {ssrm_fs_text(fs, bool(meta.get('fs_is_lower_bound')))})"
                   if isinstance(fs, (int, float)) else "")
        print(f"Restored saved FEM solution from {os.path.basename(stem)}_fem_*.csv{fs_note}.")

    def _render(self):
        if not self.doc.is_open:
            self.canvas.clear()
            return
        sd = self.doc.slope_data
        if not (sd.get("profile_lines") or sd.get("polygons")):
            # Empty project (e.g. freshly created with New) — no geometry to draw
            # yet. Leave the canvas blank until the user adds inputs.
            self.canvas.clear()
        else:
            try:
                self.canvas.render_inputs(sd, mode=self._mode,
                                          opts=self.inputs_panel.options(),
                                          style=self.doc.style or None)
            except Exception:
                traceback.print_exc()
        self._apply_run_lock()

    def _on_mode_changed(self, index):
        self._mode = MODES[index][1]
        self._apply_mode_to_views()
        self._update_run_actions()
        if self.doc.is_open:
            self._render()
            self._populate_inputs_tree()

    def _update_run_actions(self):
        """Keep the single Run action's label and the Build Mesh action in sync
        with the current mode: Run text follows LEM/Seep/FEM; Build Mesh shows only
        in Seep/FEM (LEM needs no mesh); Seep/FEM Run is gated on a built mesh."""
        self._apply_run_lock()
        mode = self._mode
        self.act_run.setText({"lem": "Run &LEM…", "seep": "Run &Seep…",
                              "fem": "Run &FEM…"}.get(mode, "Run…"))
        open_ = self.doc.is_open
        busy = self._run_going()
        has_mesh = open_ and self.doc.slope_data.get("mesh") is not None
        # The Parametric study has a version for every mode (LEM: FS; FEM: FS via
        # SSRM; Seep: discharge q). Always visible; the FEM/Seep sweeps run on the
        # mesh, so gate those on a built mesh exactly like Run.
        self.act_sensitivity.setVisible(True)
        if mode == "lem":
            self.act_sensitivity.setEnabled(open_ and not busy)
            self.act_sensitivity.setToolTip("")
        else:
            self.act_sensitivity.setEnabled(open_ and has_mesh and not busy)
            self.act_sensitivity.setToolTip(
                "" if has_mesh else "Build a mesh first (Build Mesh…).")
        # Reliability is probabilistic; it applies to LEM (Taylor / Monte Carlo) and
        # FEM (Taylor / SSRM), but not to a seepage analysis. Hidden in Seep mode;
        # the FEM sweep runs on the mesh, so gate it on a built mesh like Run.
        self.act_reliability.setVisible(mode in ("lem", "fem"))
        if mode == "lem":
            self.act_reliability.setEnabled(open_ and not busy)
            self.act_reliability.setToolTip("")
        elif mode == "fem":
            self.act_reliability.setEnabled(open_ and has_mesh and not busy)
            self.act_reliability.setToolTip(
                "" if has_mesh else "Build a mesh first (Build Mesh…).")
        # Newmark integrates a limit equilibrium yield coefficient, so it is an
        # LEM tool; it runs in the GUI thread in a fraction of a second.
        self.act_newmark.setVisible(mode == "lem")
        self.act_newmark.setEnabled(open_ and not busy and mode == "lem")
        if mode == "lem":
            self.act_run.setEnabled(open_ and not busy)
            self.act_run.setToolTip("")
        else:
            implemented = mode in self._run_implemented
            self.act_run.setEnabled(open_ and has_mesh and implemented and not busy)
            self.act_run.setToolTip(
                "Coming soon." if not implemented
                else "Build a mesh first (Build Mesh…)." if not has_mesh else "")
        # Meshing only applies to the FE workflows.
        self.act_build_mesh.setVisible(mode in ("seep", "fem"))
        self.act_build_mesh.setEnabled(open_ and mode in ("seep", "fem") and not busy)
        # A report documents a solved model, so it waits for a solution and says
        # so. Any engine's solution is one: a seepage run and a strength
        # reduction run each get a section of their own.
        solved = bool(self.report_solutions()) if open_ else False
        self.act_report.setEnabled(open_ and solved and not busy)
        self.act_report.setToolTip(
            "" if solved else "Run an analysis first — a report documents results.")
        self._update_fem_continue_action()

    def run_current(self):
        """Dispatch the Run action by the current mode."""
        if self._mode == "lem":
            self.run_lem()
        elif self._mode == "seep":
            self.run_seep()
        elif self._mode == "fem":
            self.run_fem()

    def _populate_inputs_tree(self):
        d = self.doc.slope_data
        self.inputs_tree.clear()
        font_editable = None

        def add(name, value, category=None, why=None):
            item = QTreeWidgetItem(self.inputs_tree, [name, str(value)])
            if category is not None:
                item.setData(0, CATEGORY_ROLE, category)
                f = item.font(0)
                f.setUnderline(True)
                item.setFont(0, f)
                item.setToolTip(0, "Click to edit")
            elif why:
                # A row that cannot be opened is greyed, and says why.
                grey = self.inputs_tree.palette().color(QPalette.Disabled,
                                                        QPalette.Text)
                for col in (0, 1):
                    item.setForeground(col, grey)
                    item.setToolTip(col, why)
            return item

        sbc = d.get("seepage_bc") or {}
        profile_lines = d.get("profile_lines") or []
        polygons = d.get("polygons") or []
        add("Global parameters", "", category="global")
        add("Materials", len(d.get("materials", [])), category="materials")
        # A project is profile-based unless it has polygons but no profile lines.
        # An empty (new) project can start down either path, so both rows are
        # live until the first geometry lands; the first profile line makes the
        # file profile-based, the first polygon makes it polygon-based.
        profile_based = bool(profile_lines) or not polygons
        empty_geometry = not profile_lines and not polygons
        add("Profile lines", len(profile_lines),
            category="profile" if profile_based else None,
            why=None if profile_based else (
                "This model's material zones are polygons. A model's material zones "
                "come from either profile lines or polygons."))
        # Polygons are derived from profile lines for profile-based files (edit them
        # via the profile editor); polygon-based files — and an empty project —
        # edit polygons directly.
        # A profile-based file's polygon sheet holds only overlays (SSR zones,
        # refine and joint regions: its material zones are the profile lines'), so
        # its row says so, counts those, and opens the polygon editor limited to
        # them. One row per sheet either way.
        _overlays = sum(len(d.get(k) or []) for k in ("ssr_zones", "refine_zones",
                                                     "joint_zones"))
        # Otherwise the row counts every polygon on the sheet, material zones and
        # overlays together (no separate SSR zones row: one row per sheet).
        if profile_based and not empty_geometry:
            add("Polygons (overlay)", _overlays, category="polygons")
        else:
            add("Polygons", len(polygons) + _overlays, category="polygons")
        add("Circles", len(d.get("circles") or []), category="circles")
        add("Non-circular pts", len(d.get("non_circ") or []), category="non_circ")
        add("Piezometric lines", len(d.get("piezo_line") or []), category="piezo")
        add("Distributed loads", len(d.get("dloads") or []), category="dloads")
        add("Reinforcement lines", len(d.get("reinforcement_lines") or []),
            category="reinforce")
        add("Joints", len(d.get("joint_lines") or []), category="joints")
        add("Line loads", len(d.get("line_loads") or []), category="line_loads")
        add("Piles", len(d.get("pile_lines") or []), category="piles")
        add("Seep BC", len(sbc.get("specified_heads", [])), category="seep_bc")
        # Transient seepage (the optional tseep sheet). Shown for every file — like
        # Seep BC — with an "on/off" summary; the editor carries the enable affordance.
        add("Transient", "on" if d.get("tseep") else "off", category="transient")
        self.inputs_tree.expandAll()

    # --- editing ---------------------------------------------------------
    def _on_tree_click(self, item, _column):
        category = item.data(0, CATEGORY_ROLE)
        if category:
            self.edit_category(category)

    def open_styles_dialog(self):
        """Edit per-feature styles (plan §8a). Previews live on the canvas; OK keeps
        the change (and marks dirty → written to {stem}_styles.json on Save). Cancel,
        or OK with nothing changed, restores the prior style."""
        if not self.doc.is_open:
            return
        import copy as _copy
        from .styles_dialog import StylesDialog
        orig = _copy.deepcopy(self.doc.style)

        def preview(style):
            self.doc.style = style
            self._render()                 # Inputs
            self._rerender_styled_results()  # LEM solution/search/reliability

        dlg = StylesDialog(self.doc.slope_data.get("materials") or [],
                           self.doc.style, preview, self)
        if dlg.exec() and (dlg.result() or {}) != (orig or {}):
            self.doc.set_style(dlg.result())     # mark dirty + re-render Inputs
            self._rerender_styled_results()
        else:
            self.doc.style = orig
            self._render()
            self._rerender_styled_results()

    def _rerender_styled_results(self):
        """Re-render the styled result views (so a Styles change previews there too)."""
        self._rerender_solution()
        self._rerender_search()
        self._rerender_reliability()
        for bc in list(self.seep_data_canvas):
            self._rerender_seep_data(bc)
        for bc in list(self.doc.results.get("seep_solutions", {})):
            self._rerender_seep_solution(bc)
        self._rerender_transient_seep()
        self._rerender_fem_data()

    def _on_canvas_pick(self, x, y, tol):
        """Open the editor for the input feature the user double-clicked on the
        Inputs canvas. The hit-test maps the click back to a slope_data object and
        returns its editor category and index (plan §6/§8)."""
        if not self.doc.is_open:
            return
        from .picking import pick_category
        hit = pick_category(self.doc.slope_data, x, y, max(tol, 1e-9), mode=self._mode)
        if hit:
            category, index = hit
            self.edit_category(category, select=index)

    def edit_category(self, category, select=None, place=None, over=None):
        """Open an input editor; True when it changed the model.

        ``select`` is the item to open on. ``place`` (:class:`studio.show_input.Place`)
        also puts the cursor on a cell of it, and ``over`` is the open dialog the
        editor goes on top of."""
        editor = CATEGORY_EDITORS.get(category)
        if editor is None or not self.doc.is_open:
            return False
        # Pass the picked index to editors that can pre-highlight it (profile /
        # polygon dialogs); others keep the simple build(slope_data, parent) shape.
        import inspect
        if "select" in inspect.signature(editor.build).parameters:
            dlg = editor.build(self.doc.slope_data, self, select=select)
        else:
            dlg = editor.build(self.doc.slope_data, self)
        self._editor_lock = RunLock(dlg)
        self._apply_run_lock()
        if over is not None:
            dlg.winId()
            over.winId()
            dlg.windowHandle().setTransientParent(over.windowHandle())
        if place is not None:
            # Once it is on screen: a table scrolls to a cell only when it has a size.
            QTimer.singleShot(0, lambda: show_input.reveal(dlg, place))
        try:
            accepted = dlg.exec()
        finally:
            self._editor_lock = None
        if not accepted:
            return False
        return self._edit_model(f"Edit {self.EDIT_LABELS.get(category, category)}",
                                lambda sd: editor.apply(sd, dlg))

    def _edit_model(self, label, change):
        """Make one undoable edit, ``change(slope_data)``, and drop what it leaves
        stale. True when it changed the model."""
        mesh_before = self.mesh_signature(self.doc.slope_data)
        self.doc.begin_edit(label)
        try:
            change(self.doc.slope_data)
        except Exception:
            # A failed edit must not leave a partial one on the undo stack —
            # restore the snapshot and bail (the document is unchanged).
            traceback.print_exc()
            self.doc.rollback_edit()
            return False
        if self.doc.edit_changed_nothing():
            # OK on an editor that changed nothing: no undo step, no dirty
            # flag, and every result stays. Dropping them here used to take a
            # loaded transient seepage solution with them, and a Save after
            # that deleted its files beside the workbook.
            self.doc.drop_noop_edit()
            return False
        self.doc.commit_edit()            # -> re-render + mark dirty
        self._populate_inputs_tree()
        # inputs changed -> solution is stale; if the geometry changed, the
        # mesh is stale too (it embeds the profile/polygon/reinforce/pile lines).
        geom_changed = self.mesh_signature(self.doc.slope_data) != mesh_before
        self.invalidate_results(clear_mesh=geom_changed)
        return True

    def _ask_run(self, build):
        """Show a Run dialog until the user runs or cancels it; the dialog, or None
        for Cancel. ``build(changed)`` makes it, ``changed`` being options to lay over
        its defaults.

        Its model checks can change the model: a fix, or an input editor opened on top
        of it. What a Run dialog offers is read from the model as it opens (its
        surfaces, its seepage times, its tables), so a change puts a new one in its
        place, with the settings the user had made."""
        dlg, where = build({}), None
        settings = RunSettings(dlg)
        while True:
            replacement = []
            model = self.doc.slope_data

            def edited(changed, dlg=dlg, settings=settings):
                # A failed edit puts the model back as another object.
                if (changed or self.doc.slope_data is not model) and not replacement:
                    new = build(settings.changed()[0])
                    settings.restore(new)
                    replacement.append((new, RunSettings(new, before=settings),
                                        dlg.geometry()))
                    dlg.done(0)
                return changed

            dlg.preflight.connect_model(
                lambda place, dlg=dlg: edited(self.edit_category(
                    place.category, place.select, place=place, over=dlg)),
                lambda label, change: edited(self._edit_model(label, change)))
            if where is not None:
                dlg.layout().activate()     # sized to its rows, and a window of its
                dlg.winId()                 # own, so that it goes exactly there
                dlg.setGeometry(where)
            accepted = dlg.exec()
            if not replacement:
                return dlg if accepted else None
            dlg.deleteLater()
            dlg, settings, where = replacement[0]

    # Human labels for the undo-history dropdown, keyed by CATEGORY_EDITORS key.
    EDIT_LABELS = {
        "global": "Global Parameters", "materials": "Materials", "circles": "Circles",
        "non_circ": "Non-Circular Surface", "piezo": "Piezometric Lines",
        "dloads": "Distributed Loads", "seep_bc": "Seepage BC", "piles": "Piles",
        "reinforce": "Reinforcement", "joints": "Joints", "line_loads": "Line Loads",
        "profile": "Profile Lines", "polygons": "Polygons",
        "transient": "Transient Seepage",
    }

    # Source inputs whose change makes the mesh stale — everything the Build mesh
    # runner hands the mesher (runners.MeshBuilder.build) that comes from the model
    # rather than the dialog:
    #   * the domain geometry and its zones' Sizes (profile lines, polygons, bottom);
    #   * the reinforcement, pile and joint lines baked in as constraint lines, and
    #     for a reinforcement line also whether it is a joint (the mesh is split
    #     along it) and, when it is, its end anchorages (a tied end is recorded in
    #     the mesh with its capacity, which the FEM reads from there);
    #   * the refine, joint-network and SSR regions, whose Sizes size the mesh;
    #   * the points the mesher pins as polygon vertices so element edges meet
    #     them: the distributed-load vertices (and, with automatic water loads, the
    #     derived ones) and the seepage boundary-condition vertices — read through
    #     the zone polygons they are inserted into, so only a vertex that lands
    #     part way along a zone edge counts (mesh_signature);
    #   * the point constraints it puts a node at: each line load's point of
    #     application (its position, not its magnitude or angle).
    MESH_KEYS = ("profile_lines", "polygons", "max_depth", "reinforcement_lines",
                 "pile_lines", "joint_lines", "refine_zones", "joint_zones",
                 "ssr_zones", "dloads", "dloads2", "seepage_bc", "seepage_bc2",
                 "line_loads")

    @staticmethod
    def mesh_signature(sd):
        """JSON signature of the mesh-affecting inputs, to detect geometry edits.

        Built from the model's own keys (``MESH_KEYS``), each cut down to what the
        mesher reads of it, so a property edit — a Tmax, a pile's D, a load's
        magnitude, a head value — keeps the mesh. Two parts come from the mesher's
        own readers, so the signature follows them: the size regions
        (``extract_size_regions``) and the zone polygons as the mesher receives
        them (``get_material_polygons``), which is where the distributed-load and
        seepage-boundary vertices act — including, in automatic water-load mode,
        the derived water-load blocks. A load or boundary edit therefore drops the
        mesh only when it pins a point the zones did not already have, or unpins
        one they did."""
        def clean(o):
            if hasattr(o, "wkt"):
                return o.wkt
            try:
                import numpy as np
                if isinstance(o, np.ndarray):
                    return o.tolist()
                if isinstance(o, np.generic):
                    return o.item()
            except Exception:
                pass
            if isinstance(o, dict):
                return {k: clean(v) for k, v in o.items()}
            if isinstance(o, (list, tuple)):
                return [clean(x) for x in o]
            return o
        def load_points(blocks):
            # A distributed-load block's vertices, in either of the forms a block
            # takes (a list of X/Y/Normal points, or a dict carrying 'xy'), as
            # mesh.add_dload_points_to_polygons reads them. The magnitudes are not
            # mesh input.
            out = []
            for block in blocks or []:
                if isinstance(block, list):
                    out.append([[clean(p.get("X")), clean(p.get("Y"))]
                                for p in block if isinstance(p, dict)])
                elif isinstance(block, dict) and "xy" in block:
                    out.append(clean(block["xy"]))
            return out

        def geometry_only(key, rows):
            # A reinforcement, pile or joint row enters the mesh as a constraint
            # line: its endpoints (and how many rows there are) can change the
            # mesh. A reinforcement line's Joint column also does — a jointed line
            # is split, and each of its ends with an anchorage is tied in the mesh
            # at that capacity — so a jointed line carries its Tend1/Tend2 too.
            # Editing S, D, Tmax, Appl, a joint's strength or any other property
            # must not throw the mesh away.
            if not rows:
                return clean(rows)
            try:
                if key in ("reinforcement_lines", "pile_lines", "joint_lines"):
                    from xslope.mesh import line_is_jointed
                    out = []
                    for r in rows:
                        sig = [clean(r.get("x1")), clean(r.get("y1")),
                               clean(r.get("x2")), clean(r.get("y2"))]
                        if key == "reinforcement_lines" and line_is_jointed(r):
                            # The values extract_joint_options hands the mesher, to
                            # 12 digits: the editor stores Tend per unit width by
                            # dividing what it shows by Spacing, and that round trip
                            # can move the last bit of an untouched value.
                            sig += ["joint"] + [
                                f"{float(clean(r.get(k)) or 0.0):.12g}"
                                for k in ("tend1", "tend2")]
                        out.append(sig)
                    return out
                if key in ("dloads", "dloads2"):
                    return load_points(rows)
                if key == "line_loads":
                    # Where each load acts is mesh input (a node is put there);
                    # how hard it pushes, and in which direction, is not.
                    return [[clean(r.get("x")), clean(r.get("y"))] for r in rows]
                if key in ("seepage_bc", "seepage_bc2"):
                    # Only the vertices are mesh input (pinned by
                    # mesh.add_seep_bc_points_to_polygons); heads and fluxes are not.
                    return {"blocks": [clean(b.get("coords"))
                                       for b in ((rows.get("specified_heads") or [])
                                                 + (rows.get("specified_fluxes") or []))],
                            "exit_face": clean(rows.get("exit_face"))}
                if key == "ssr_zones":
                    # An SSR overlay is not meshed; only a Size on one sizes the
                    # mesh. Its kind and label are analysis input, not mesh input.
                    return [[clean(z.get("polygon")), clean(z.get("size"))]
                            for z in rows if z.get("size") is not None]
            except Exception:
                pass
            return clean(rows)

        def zones_as_meshed():
            # The zone polygons exactly as the Build mesh runner hands them to the
            # mesher (runners.MeshWorker.build: get_material_polygons with the
            # constraint lines), after the distributed-load vertices (typed and, in
            # automatic mode, derived) and the seepage boundary vertices have been
            # inserted. That insertion is the ONLY way a load or boundary vertex
            # reaches the mesh: a vertex that falls part way along a zone edge
            # becomes a polygon vertex, so the mesh gets a node there; one that is
            # already a vertex, or lies on no zone edge, changes nothing. A head
            # given as one point inside a zone is handed over as that zone's
            # embed_points instead (mesh._place_bc_points), so they are read too.
            # Reading the result rather than the raw vertex lists keeps the mesh
            # through a boundary block drawn over existing vertices (SEEP-4's rain
            # blocks on the dam faces) and drops it for one that pins a new point.
            from xslope.mesh import (extract_constraint_line_geometry,
                                     get_material_polygons)
            lines = extract_constraint_line_geometry(sd)[0]
            return [[clean(p.get("coords")), clean(p.get("mat_id")),
                     clean(p.get("size")), clean(p.get("embed_points"))]
                    if isinstance(p, dict) else clean(p)
                    for p in get_material_polygons(sd, reinf_lines=lines)]

        def mesher_view(zones):
            # What the mesher's own readers make of the model, where it is not a
            # key read directly: the size regions it is handed, and the zone
            # polygons with their pinned vertices. When the zones cannot be built
            # (a model part way through being drawn), the vertex lists themselves
            # stand in for them, and so do the water loads the mesher would derive
            # in automatic mode -- every vertex counted, as before the zones were
            # read.
            out = {}
            try:
                from xslope.mesh import extract_size_regions
                out["size_regions"] = clean(extract_size_regions(sd))
            except Exception as e:
                out["size_regions"] = f"error: {type(e).__name__}"
            if zones is not None:
                out["zones"] = zones
                return out
            try:
                from xslope.water import DERIVED_KEYS, water_loads_mode, with_water_loads
                if water_loads_mode(sd) == "auto":
                    derived = with_water_loads(sd)
                    out["water_loads"] = [load_points(derived.get(DERIVED_KEYS[s]))
                                          for s in (1, 2)]
            except Exception as e:
                out["water_loads"] = f"error: {type(e).__name__}"
            return out

        try:
            try:
                zones = zones_as_meshed()
            except Exception:
                zones = None
            pinned_only = ("dloads", "dloads2", "seepage_bc", "seepage_bc2")
            sig = {k: geometry_only(k, sd.get(k)) for k in MainWindow.MESH_KEYS
                   if zones is None or k not in pinned_only}
            sig["_mesher"] = mesher_view(zones)
            return json.dumps(sig, sort_keys=True, default=str)
        except Exception:
            return None

    # What a seepage solve reads of each material (xslope.seep.build_seep_data):
    # the conductivities and their angle, and the unsaturated model with its
    # parameters. A transient march also reads the storage. Nothing else on the
    # Materials table reaches a seepage solution: unit weights, strengths, E and ν,
    # u and the standard deviations are read only by the stability and finite
    # element engines, and a name only labels the plots.
    SEEP_MATERIAL_KEYS = ("k1", "k2", "alpha", "unsat", "kr0", "h0",
                          "vg_a", "vg_n", "vg_l")
    TSEEP_MATERIAL_KEYS = SEEP_MATERIAL_KEYS + ("Ss", "Sy")
    # The transient controls that say where a stability run READS the march rather
    # than what it solves. A run that needs an instant the solution did not save
    # re-runs the march with that instant added (_start_remarch), which is also
    # what happens when a run is started with these changed.
    TSEEP_READ_POINTS = ("stage_1", "stage_2", "stability_time")

    @classmethod
    def seepage_inputs(cls, sd, which):
        """Everything besides the mesh that the seepage solve ``which`` reads from
        the model: 1 or 2 for the steady solve of that boundary set, "transient"
        for the march (which runs on set 1).

        Read from the solver's own inputs (``build_seep_data``,
        ``build_tseep_data``): each material's seepage parameters
        (``SEEP_MATERIAL_KEYS``, with the storage for the march), the boundary set,
        the unit weight of water (pore pressure is γw times pressure head) and the
        declared units. A steady set reads the tseep sheet only through a boundary
        bound to a series, at t = 0, so only such a series is part of it; the
        march reads the whole sheet except the instants a stability run reads it
        at (``TSEEP_READ_POINTS``). Returned as a copy, so a later edit of the
        model cannot change a record taken from it."""
        import copy
        keys = cls.TSEEP_MATERIAL_KEYS if which == "transient" else cls.SEEP_MATERIAL_KEYS
        mats = [{k: m.get(k) for k in keys} if isinstance(m, dict) else m
                for m in (sd.get("materials") or [])]
        tseep = sd.get("tseep")
        if which == "transient":
            bc = sd.get("seepage_bc")
            ts = (None if tseep is None else
                  {k: v for k, v in tseep.items() if k not in cls.TSEEP_READ_POINTS})
        else:
            bc = sd.get("seepage_bc" if which == 1 else "seepage_bc2")
            bound = sorted({str(b.get(v)) for v, blocks in
                            (("head", (bc or {}).get("specified_heads")),
                             ("flux", (bc or {}).get("specified_fluxes")))
                            for b in (blocks or [])
                            if isinstance(b, dict) and isinstance(b.get(v), str)})
            ts = None
            if bound:
                series = (tseep or {}).get("series") or {}
                ts = {"times": (tseep or {}).get("times"),
                      "series": {name: series.get(name) for name in bound}}
        return copy.deepcopy({"materials": mats, "bc": bc, "tseep": ts,
                              "gamma_water": sd.get("gamma_water"),
                              "unit_system": sd.get("unit_system"),
                              "time_unit": sd.get("time_unit")})

    def _seepage_record(self, which, sd=None):
        """What a seepage result is solved from, kept on its bundle so that a
        later change to the model can be tested against it: the mesh object it
        was solved on and ``seepage_inputs``."""
        sd = self.doc.slope_data if sd is None else sd
        return {"mesh": sd.get("mesh"), "inputs": self.seepage_inputs(sd, which)}

    def _seepage_result_holds(self, bundle, which):
        """True when ``bundle`` (a steady set's or the transient march's result) is
        still the solution of the model as it stands: solved on the mesh the model
        holds now, from the same seepage inputs. A bundle that carries no record
        of its inputs (one an assistant run stored) never holds."""
        from .document import _same_value
        rec = bundle.get("solved_from") if isinstance(bundle, dict) else None
        sd = self.doc.slope_data
        if not rec or sd is None:
            return False
        mesh = sd.get("mesh")
        if mesh is None or rec.get("mesh") is not mesh:
            return False
        try:
            return _same_value(rec.get("inputs"), self.seepage_inputs(sd, which))
        except Exception:
            return False

    # Each cached analysis result and the views that draw it.
    RESULT_CANVASES = {
        "lem_solution": ("search_canvas", "solution_canvas"),
        "reliability": ("reliability_canvas", "reliability_hist_canvas"),
        "sensitivity": ("sens_canvas", "sens_curve_canvas"),
        "design": ("design_canvas",),
        "fs_vs_time": ("fs_time_canvas",),
        "newmark": ("newmark_canvas",),
        "fem_solution": ("fem_results_canvas",),
    }

    def invalidate_results(self, clear_mesh=False, engine=None):
        """Inputs changed (via an editor, the assistant, an undo or a new mesh), so
        the cached analysis solutions are stale — drop the result tabs and their
        cached results. ``clear_mesh`` (set when the geometry changed) also drops
        the mesh, which is then rebuilt explicitly. Leaves the user on a valid view
        (Inputs), which is why an edit visibly refreshes.

        A seepage result (each steady boundary set's, and the transient march) is
        kept when it still holds (``_seepage_result_holds``): the change left its
        mesh and every input its solve reads alone — a strength, a circle, a load,
        a seismic coefficient. Every other result is dropped: a stability or
        finite element run reads nearly everything the editors edit.

        ``engine`` ("lem" or "fem") is for an input only that method reads (the
        tension cutoff; K0 and Tension SRF): the other method's solution, and a
        reliability or parametric study made with it, are kept."""
        if not self.doc.is_open:
            return
        keep_bc, keep_transient = set(), False
        if not clear_mesh:
            keep_bc = {bc for bc, bundle in
                       (self.doc.results.get("seep_solutions") or {}).items()
                       if self._seepage_result_holds(bundle, bc)}
            tbundle = self.doc.results.get("transient_seep")
            keep_transient = bool(tbundle) and self._seepage_result_holds(
                tbundle, "transient")
        # The Monte Carlo / response-surface histogram goes too: it was missing
        # here (opening a file cleared it, an edit did not), so a reliability
        # result outlived the strengths and deviations it was sampled from.
        # The Mesh views are not results: they draw the inputs, so they stay and
        # are redrawn (_sync_mesh_views, below), or go with the mesh.
        def made_with(key):
            fem = (key == "fem_solution"
                   or (self.doc.results.get(key) or {}).get("app_mode") == "fem")
            return "fem" if fem else "lem"

        stale = [key for key in self.RESULT_CANVASES
                 if engine is None or made_with(key) == engine]
        single = [a for key in stale for a in self.RESULT_CANVASES[key]]
        canvases = [getattr(self, a) for a in single]
        canvases += [c for bc, c in self.seep_solution_canvas.items()
                     if bc not in keep_bc]
        if self.transient_seep_view is not None and not keep_transient:
            canvases.append(self.transient_seep_view)
        removed = False
        for canvas in canvases:
            if canvas is not None:
                self._stop_flow_trace(canvas)
                self._forget_view(canvas)
                idx = self.view_tabs.indexOf(canvas)
                if idx >= 0:
                    self.view_tabs.removeTab(idx)
                    removed = True
                panel = self._display_panels.pop(canvas, None)
                if panel is not None:
                    self.display_stack.removeWidget(panel)
                    panel.deleteLater()
                canvas.deleteLater()
        for a in single:
            setattr(self, a, None)
        # The FEM results toolbar's buttons went with its canvas; a later Run
        # menu update must not reach the deleted widgets.
        if "fem_solution" in stale:
            self.fem_details_btn = None
            self.fem_continue_btn = None
        self.seep_solution_canvas = {bc: c for bc, c in self.seep_solution_canvas.items()
                                     if bc in keep_bc}
        if not keep_transient:
            self.transient_seep_view = None
        for key in stale:
            self.doc.results.pop(key, None)
        self._clear_dropped_seep_fields(keep_bc, keep_transient)
        steady = {bc: b for bc, b in (self.doc.results.get("seep_solutions") or {}).items()
                  if bc in keep_bc}
        if steady:
            self.doc.results["seep_solutions"] = steady
        else:
            self.doc.results.pop("seep_solutions", None)
        if not keep_transient:
            self.doc.results.pop("transient_seep", None)
        if keep_bc or keep_transient:
            self._relabel_kept_seepage(keep_bc, keep_transient)
        if clear_mesh:
            self.doc.slope_data["mesh"] = None
            self.doc.results.pop("mesh", None)
            self._update_run_actions()       # Seep/FEM Run re-gated on a built mesh
        if removed:
            self._show_display_for_tab(self.view_tabs.currentWidget())
            what = "results and mesh" if clear_mesh else "result(s)"
            kept = (" The seepage solution is kept: nothing it is solved from "
                    "changed." if (keep_bc or keep_transient) else "")
            self.statusBar().showMessage(
                f"Inputs changed — cleared the now-stale {what}.{kept}")
        # The Mesh views draw the inputs: redrawn now, or gone with the mesh.
        self._sync_mesh_views()

    def _clear_dropped_seep_fields(self, keep_bc, keep_transient):
        """Take out of the model the pore-pressure field a dropped seepage solution
        put there, so a stability run, the model checks and Save no longer read or
        write it.

        A solved field belongs to the model (``seep_u`` for boundary set 1,
        ``seep_u2`` for set 2): a steady solve writes its own ``u`` there
        (``apply_steady_stability_field``), and a run on a transient solution
        writes the frame or the two stage frames it reads, with the instants they
        belong to (``seep_u_time``, ``seep_u2_time``). The model carries no mark
        of where a field came from, so the field is matched by value against the
        dropped solution: the steady set's ``u``, or any saved frame of the march.
        Equal values mean that solution put them there (a copy restored by undo
        still matches). A field nothing here matches — one imported from SEEP/W,
        or a saved ``_seep.csv`` the loader read with no solution restored beside
        it — has no Studio solve behind it, so there is nothing to test it
        against, and it stays.

        A cleared field reads as the loader leaves a ``u = seep`` model with no
        companion file (``seep_u`` None, no ``seep_u2``); Save then deletes the
        companion instead of rewriting it (``_sync_sidecars``), and the model
        checks ask for a seepage solution again (seep_field.missing). A steady
        solution that stays puts its own field back where the dropped transient
        frame had replaced it, as its solve did."""
        import numpy as np
        sd = self.doc.slope_data
        res = self.doc.results

        def same(field, u):
            try:
                a = np.asarray(field, dtype=float)
                b = np.asarray(u, dtype=float)
                return a.size > 0 and a.shape == b.shape and bool(np.array_equal(a, b))
            except Exception:
                return False

        cleared = set()

        def clear(key):
            if key == "seep_u":
                sd["seep_u"] = None
            else:
                sd.pop(key, None)
            sd.pop(f"{key}_time", None)
            cleared.add(key)

        for bc, bundle in (res.get("seep_solutions") or {}).items():
            if bc in keep_bc:
                continue
            key = "seep_u" if bc == 1 else "seep_u2"
            try:
                u = bundle["solution"]["u"]
            except Exception:
                continue
            if sd.get(key) is not None and same(sd[key], u):
                clear(key)
        tbundle = res.get("transient_seep")
        if tbundle and not keep_transient:
            try:
                frames = [fr["u"] for fr in tbundle["transient"]["frames"]]
            except Exception:
                frames = []
            for key in ("seep_u", "seep_u2"):
                field = sd.get(key)
                if field is not None and any(same(field, u) for u in frames):
                    clear(key)
        for bc in keep_bc:
            key = "seep_u" if bc == 1 else "seep_u2"
            if key in cleared:
                self._apply_seep_field(res["seep_solutions"][bc], bc)
        return cleared

    def _relabel_kept_seepage(self, keep_bc, keep_transient):
        """A kept seepage result labels its zones with the material names it was
        solved under; a rename (which a solve does not read) is carried into it
        and its views redrawn, so the plots name the materials the model does."""
        names = [m.get("name", f"Material {i + 1}") if isinstance(m, dict)
                 else f"Material {i + 1}"
                 for i, m in enumerate(self.doc.slope_data.get("materials") or [])]
        bundles = [(bc, self.doc.results["seep_solutions"][bc]) for bc in keep_bc]
        if keep_transient:
            bundles.append(("transient", self.doc.results["transient_seep"]))
        for which, bundle in bundles:
            seep_data = bundle.get("seep_data") if isinstance(bundle, dict) else None
            if not isinstance(seep_data, dict) or seep_data.get("material_names") == names:
                continue
            seep_data["material_names"] = list(names)
            if which == "transient":
                self._rerender_transient_seep()
            else:
                self._rerender_seep_data(which)
                self._rerender_seep_solution(which)

    def _file_defaults(self, which):
        """Dialog defaults for ``which`` ("lem" | "mesh" | "fem"), seeded from the
        run options the OPEN FILE declares (template v19, main sheet and circles
        sheet).

        Precedence is: the last dialog choice made on this file > the file > the
        dialog's own hardcoded default. The cache is checked first because an
        explicit choice the user has already made on this file must never be
        overwritten by the file on the next open of the dialog; it is emptied
        whenever a file is opened or a new one started (``_on_loaded``), so a newly
        opened file's declaration is what greets them, never the last file's choice.
        A key the file leaves blank is simply absent, and the dialog falls through
        to its own default exactly as before.
        """
        cache = {"lem": self._last_lem_opts, "mesh": self._last_mesh_opts,
                 "fem": self._last_fem_opts}[which]
        d = dict(cache)
        sd = self.doc.slope_data or {}

        def seed(key, value, ok=lambda v: v is not None):
            if key not in d and ok(value):
                d[key] = value

        if which == "lem":
            # 'all' is a batch-report mode with no Studio equivalent — the run
            # dialog solves one method — so it seeds nothing and the default stands.
            seed("method", sd.get("lem_method"),
                 lambda v: bool(v) and v != "all")
            seed("num_slices", sd.get("num_slices"))
            # Per surface family; the flat fs_tol/max_iter the cache carries belong to
            # the family its "surface" names, which the dialog sorts out.
            d["search_tols"] = {s: dict(v) for s, v in self._lem_search_tols.items()}
        elif which == "mesh":
            seed("element_type", sd.get("element_type"), bool)
            # Refine thin zones guards a strength reduction against a thin band meshed
            # too coarsely to carry a shear band (its F comes out too high). A model
            # whose materials are not set up for FEM (no E) is meshed for seepage,
            # where the refinement multiplies the elements without changing the
            # answers (period 21's dam: 7,492 elements against 2,140, F and flows the
            # same to 0.1%), so the box starts ticked only on an FEM-ready model
            # (Norm 669a). A seepage mesh later used for FEM is caught before the run
            # by mesh.thin_zone_unresolved, which measures the rows the mesh has.
            seed("refine_thin_zones",
                 self._materials_fem_ready(sd.get("materials", [])))
            # The 1D element size is a model input the dialog writes back, so the
            # model wins over the last run's value: the box always shows what the
            # file states, including a value cleared since the last build.
            d["element_size_1d"] = sd.get("element_size_1d")
            if "target_size" not in d and sd.get("target_size") is not None:
                d["target_size"] = float(sd["target_size"])
                # An explicit size in the file means the file MEANT that size, so
                # turn auto-sizing off — otherwise the value would sit in a
                # disabled box and the mesh would come out at the auto size.
                d.setdefault("auto_size", False)
        else:                                   # fem
            seed("F_min", sd.get("ssrm_f_min"))
            seed("F_max", sd.get("ssrm_f_max"))
            # K0 and Tension SRF are model inputs the dialog writes back (Norm
            # 1144a), so the model wins over the last run's value, as for the 1D
            # element size: an undo, or an edit by the assistant, is what the
            # next dialog shows. A blank Tension SRF opens on the box's default.
            d["k0"] = sd.get("k0")
            if sd.get("tension_srf") is None:
                d.pop("tension_srf", None)
            else:
                d["tension_srf"] = bool(sd["tension_srf"])
        return d

    # --- meshing ---------------------------------------------------------
    def build_mesh(self):
        if not self.doc.is_open or self._mesh_busy:
            return
        dlg = BuildMeshDialog(self, defaults=self._file_defaults("mesh"))
        if not dlg.exec():
            return
        opts = dlg.options()
        self._last_mesh_opts = opts
        # The 1D element size is a model input (main!D20), not a per-run choice, so
        # an entry goes back into the model — saved with the file and undoable like
        # any other edit. Nothing is recorded when the value is unchanged, so opening
        # the dialog and building does not by itself dirty the document.
        if opts.get("element_size_1d") != self.doc.slope_data.get("element_size_1d"):
            self.doc.begin_edit("1D element size")
            self.doc.slope_data["element_size_1d"] = opts["element_size_1d"]
            self.doc.commit_edit()
        self._mesh_busy = True
        self._mesh_loaded_id = self._loaded_id
        self._update_run_actions()    # disable Run/Build while meshing
        self.statusBar().showMessage("Building mesh …")
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setVisible(True)
        # Runs on the persistent mesh thread (queued connection). A mesh build is a
        # background run like any other, so it takes the cyclic collector with it —
        # see runners.suspend_cycle_gc. The RunnerThread base does this for the
        # QThread runners; this one is a worker on a shared thread, so the pair is
        # explicit: taken here, returned in _mesh_done, both on the GUI thread.
        suspend_cycle_gc()
        self._mesh_requested.emit(self.doc.slope_data, opts)

    def _on_mesh_succeeded(self, mesh):
        if self._mesh_busy and self._mesh_loaded_id != self._loaded_id:
            self._mesh_done()
            return
        self.doc.slope_data["mesh"] = mesh   # used by Inputs render, Seep and FEM
        self.doc.results["mesh"] = mesh
        # A new mesh invalidates any previously computed seep/FEM solution (and the
        # LEM solution, whose pore pressures come from seepage): they were built on
        # the old node/element set. Drop the stale in-memory results and their tabs
        # so they can't be re-shown or re-saved against the new mesh.
        self.invalidate_results()
        # Persist the mesh alongside the .xlsx ({stem}_mesh.json) — this write is
        # eager (before Save), so the on-disk solution sidecars, which are stale vs
        # the new mesh, must be removed now too. Otherwise the next load pairs the
        # new mesh with an old {stem}_fem_nodes.csv and import_fem_solution raises a
        # node-count mismatch.
        if self.doc.path:
            try:
                from xslope.mesh import export_mesh_to_json
                stem = os.path.splitext(self.doc.path)[0]
                export_mesh_to_json(mesh, f"{stem}_mesh.json")
                self._remove_solution_sidecars(stem)
            except Exception:
                traceback.print_exc()
        self._sync_mesh_views()              # Seep · Mesh and FEM · Mesh
        self._select_view({"seep": self.seep_data_canvas.get(1),
                           "fem": self.fem_data_canvas}.get(self._mode))
        self._render()                       # mesh now appears in the Inputs view
        e1d = mesh.get("elements_1d")            # a numpy array when present;
        n1d = len(e1d) if e1d is not None else 0  # `array or []` raises (ambiguous truth)
        self.statusBar().showMessage(
            f"Mesh built — {len(mesh['nodes'])} nodes, {len(mesh['elements'])} elements"
            + (f", {n1d} 1D elements." if n1d else "."))
        self._mesh_done()

    def _on_mesh_failed(self, message):
        QMessageBox.warning(self, "Build mesh failed", message)
        self.statusBar().showMessage("Build mesh failed.")
        self._mesh_done()

    @staticmethod
    def _remove_solution_sidecars(stem):
        """Delete the on-disk seep/FEM solution sidecars for ``stem``. Called when
        the mesh is rebuilt (they no longer match the new node/element set) so the
        persisted files stay self-consistent; a fresh solve re-writes them on Save."""
        for name in ("_seep.csv", "_seep2.csv") + FEM_SOLUTION_SIDECARS:
            path = f"{stem}{name}"
            try:
                if os.path.exists(path):
                    os.remove(path)
            except Exception:
                traceback.print_exc()

    def _mesh_done(self):
        self._mesh_busy = False
        self.progress_bar.setVisible(False)
        self.progress_bar.setRange(0, 100)
        resume_cycle_gc()             # the pair of build_mesh's suspension
        self._update_run_actions()

    def run_seep(self):
        if not self.doc.is_open or self._seep_runner is not None:
            return
        if self.doc.slope_data.get("mesh") is None:
            QMessageBox.information(self, "Run Seepage",
                                    "Build a mesh first (Build Mesh…).")
            return
        dlg = self._ask_run(lambda changed: RunSeepDialog(
            self, defaults={**(self._last_seep_opts or {}), **changed},
            has_bc2=bool(self.doc.slope_data.get("has_seepage_bc2")),
            has_tseep=bool(self.doc.slope_data.get("tseep")),
            slope_data=self.doc.slope_data, document=self.doc))
        if dlg is None:
            return
        opts = dlg.options()
        self._last_seep_opts = opts
        # Rapid-drawdown stage times are model inputs (edited under Inputs →
        # Transient); the transient runner reads them from the document's tseep data,
        # so the dialog carries none and there is nothing to persist here.
        transient = opts.get("mode") == "transient"
        self.statusBar().showMessage("Running seepage …")
        # A transient run marches over a known duration, so it reports determinate
        # progress (t / duration) and can be cancelled; a steady solve is seconds-
        # scale and stays a busy indicator with no cancel.
        self.progress_bar.setRange(0, 100 if transient else 0)
        self.progress_bar.setValue(0)
        self.progress_bar.setVisible(True)
        # What this run solves from, taken as it starts: kept on each result it
        # returns, so a later edit can be tested against it (invalidate_results).
        self._seep_run_record = {w: self._seepage_record(w)
                                 for w in (1, 2, "transient")}
        self._seep_runner = SeepRunner(self.doc.slope_data, opts, parent=self)
        self._seep_runner.loaded_id = self._loaded_id
        self._seep_runner.succeeded.connect(self._on_seep_succeeded)
        self._seep_runner.failed.connect(self._on_seep_failed)
        self._seep_runner.cancelled.connect(self._on_seep_cancelled)
        self._seep_runner.progress.connect(self._on_run_progress)
        self._seep_runner.finished.connect(self._on_seep_finished)
        if transient:
            self.cancel_btn.setEnabled(True)
            self.cancel_btn.setVisible(True)
        self._update_run_actions()
        self._seep_runner.start()

    def _on_seep_succeeded(self, bundle):
        if self._for_another_model(self._seep_runner):
            return
        if bundle.get("mode") == "transient":
            self._on_transient_seep_succeeded(bundle)
            return
        bc = bundle["options"].get("bc", 1)
        # Keep one solution per BC set so BC 1 and BC 2 (rapid drawdown) coexist
        # in separate tabs and can be compared side by side.
        bundle["solved_from"] = self._seep_run_record.get(bc)
        self.doc.results.setdefault("seep_solutions", {})[bc] = bundle
        # A solved field belongs to the MODEL, not only to a results tab: a stability
        # run with u = seep reads slope_data['seep_u'], and so does the gate that
        # decides whether the run may start. Applied here, right where the solve
        # lands, for the same reason the mesh is: it is a computed artifact the rest
        # of the session depends on, written directly (no undo step, no dirty flag)
        # and persisted to its own sidecar just below.
        self._apply_seep_field(bundle, bc)
        # Persist the solution next to the .xlsx ({stem}_seep.csv / _seep2.csv).
        if self.doc.path:
            try:
                from xslope.seep import export_seep_solution
                stem = os.path.splitext(self.doc.path)[0]
                suffix = "_seep.csv" if bc == 1 else f"_seep{bc}.csv"
                export_seep_solution(bundle["seep_data"], bundle["solution"], stem + suffix)
            except Exception:
                traceback.print_exc()
        self._show_seep_data(bundle["seep_data"], bc)
        self._show_seep_solution(bc)
        canvas = self.seep_solution_canvas.get(bc)
        if canvas is not None:
            self._select_view(canvas)
        if bundle["solution"].get("converged") is False:
            # The field is still drawn and attached, so a stability run can read it,
            # but the solve ran out of sweeps before it settled, and the user is told
            # in the status bar and the plot title rather than only in the log.
            self.statusBar().showMessage(
                f"Seepage (BC set {bc}) did not converge: the field shown is the "
                f"solve's last iterate (the log has the sweeps).")
        else:
            self.statusBar().showMessage(f"Seepage done (BC set {bc}).")

    def _apply_seep_field(self, bundle, bc):
        """Place a steady solution's nodal pore pressures into the model (seep_u for
        BC set 1, seep_u2 for set 2).

        Shared by a fresh solve and by the restore of a saved sidecar, so a field is
        in the model on the same terms however it got here. A refusal — the field was
        computed on a different mesh — is reported and the previous field is left
        alone rather than replaced by one that does not fit the geometry.
        """
        try:
            from xslope.seep import apply_steady_stability_field
            apply_steady_stability_field(self.doc.slope_data, bundle["solution"], bc=bc)
        except Exception as e:
            traceback.print_exc()
            QMessageBox.warning(
                self, "Seepage solution",
                f"The seepage solution was computed but could not be attached to the "
                f"model, so a stability run will not read it.\n\n{e}")

    def _on_seep_failed(self, message):
        self._pending_run = None
        QMessageBox.warning(self, "Seepage run failed", message)
        self.statusBar().showMessage("Seepage run failed.")

    def _on_seep_cancelled(self):
        # A cancelled transient march stores no partial result — just reset to idle.
        # A re-march started for a stability run takes that run down with it.
        if self._pending_run is not None:
            self._pending_run = None
            self.statusBar().showMessage("Seepage re-run cancelled — the analysis was not run.")
            return
        self.statusBar().showMessage("Run cancelled.")

    def _on_seep_finished(self):
        self.progress_bar.setVisible(False)
        self.progress_bar.setRange(0, 100)
        self.cancel_btn.setVisible(False)
        self.cancel_btn.setEnabled(True)
        if self._seep_runner is not None:
            self._seep_runner.deleteLater()
            self._seep_runner = None
        self._update_run_actions()
        # A re-march runs so that a stability analysis can read an instant the old
        # solution never saved; with the new frames in hand, start that analysis.
        pending, self._pending_run = self._pending_run, None
        if pending and self._pending_run_ok:
            kind, opts = pending
            self._pending_run_ok = False
            {"lem": self._start_lem, "fem": self._start_fem}[kind](opts)

    def _start_remarch(self, times, pending):
        """Re-run the transient march with ``times`` added to the save schedule, then
        start the stability run that needs them.

        A time that is not a saved frame has no pore-pressure field yet, and a field
        blended between two frames is not a solution of anything — so it is COMPUTED,
        never interpolated. That costs a full re-solve, which on a long march is
        minutes, so the cost is stated before it is incurred and the march reports
        progress and can be cancelled like any other.
        """
        if self._seep_runner is not None:
            QMessageBox.information(self, "Seepage time",
                                    "A seepage run is already in progress.")
            return
        if self.doc.slope_data.get("mesh") is None:
            QMessageBox.information(self, "Seepage time",
                                    "Build a mesh first (Build Mesh…).")
            return
        unit = self.doc.slope_data.get("time_unit")
        listed = ", ".join(f"t = {t:g}" + (f" {unit}" if unit else "") for t in times)
        if QMessageBox.question(
                self, "Re-run the transient seepage analysis",
                f"The loaded transient solution has no saved frame at {listed}.\n\n"
                f"Pore pressures are never interpolated between frames, so the "
                f"transient seepage analysis will be re-run with {'this instant' if len(times) == 1 else 'these instants'} "
                f"added to the save schedule, and the analysis will start when it "
                f"finishes. It is a full re-solve — seconds on a short run, "
                f"minutes on a long one. It can be cancelled.\n\nRe-run now?",
                QMessageBox.Yes | QMessageBox.Cancel,
                QMessageBox.Yes) != QMessageBox.Yes:
            return
        self._pending_run = pending
        self._pending_run_ok = False
        opts = {"mode": "transient", "bc": 1,
                "tol": (self._last_seep_opts or {}).get("tol", 1e-4),
                "extra_save_times": [float(t) for t in times]}
        self.statusBar().showMessage("Re-running transient seepage …")
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setValue(0)
        self.progress_bar.setVisible(True)
        # What this run solves from, taken as it starts: kept on each result it
        # returns, so a later edit can be tested against it (invalidate_results).
        self._seep_run_record = {w: self._seepage_record(w)
                                 for w in (1, 2, "transient")}
        self._seep_runner = SeepRunner(self.doc.slope_data, opts, parent=self)
        self._seep_runner.loaded_id = self._loaded_id
        self._seep_runner.succeeded.connect(self._on_seep_succeeded)
        self._seep_runner.failed.connect(self._on_seep_failed)
        self._seep_runner.cancelled.connect(self._on_seep_cancelled)
        self._seep_runner.progress.connect(self._on_run_progress)
        self._seep_runner.finished.connect(self._on_seep_finished)
        self.cancel_btn.setEnabled(True)
        self.cancel_btn.setVisible(True)
        self._update_run_actions()
        self._seep_runner.start()

    @staticmethod
    def _seep_tab_label(base, bc):
        return base if bc == 1 else f"{base} {bc}"

    def _show_seep_data(self, _seep_data=None, bc=1):
        """The Seep · Mesh view of boundary set ``bc`` (Seep · Mesh 2 for set 2): the
        mesh and that set's boundary conditions, drawn from the current inputs. A
        solve's own seepage data (the argument callers pass) is the same thing."""
        if self.doc.slope_data.get("mesh") is None:
            return
        if bc not in self.seep_data_canvas:
            canvas = MplCanvas(self)
            self.seep_data_canvas[bc] = canvas
            self._add_view(canvas, "seep", self._seep_tab_label("Mesh", bc),
                           index=self._mesh_view_index())
            panel = FeDataDisplayPanel()
            panel.changed.connect(lambda *_dummy, b=bc: self._rerender_seep_data(b))
            self.display_stack.addWidget(panel)
            self._display_panels[canvas] = panel
        self._rerender_seep_data(bc)

    def _rerender_seep_data(self, bc=1):
        """Redraw Seep · Mesh for set ``bc``. The seepage data is built when the view
        is drawn, from the inputs as they are then, so a hidden view costs nothing;
        a model whose boundary conditions cannot be built yet draws its plain mesh
        and says why."""
        canvas = self.seep_data_canvas.get(bc)
        panel = self._display_panels.get(canvas)
        if panel is None or canvas is None:
            return

        def draw(fig):
            sd = self.doc.slope_data
            mesh = sd.get("mesh")
            if mesh is None:
                return
            opts = panel.options()
            style = self.doc.style or None
            try:
                from xslope.seep import build_seep_data
                seep_data = build_seep_data(mesh, sd, seep_bc=bc)
            except Exception as exc:
                self._draw_plain_mesh(fig, mesh, sd, opts, style,
                                      f"Boundary conditions not shown: {exc}")
                return
            from xslope.plot_seep import plot_seep_data
            plot_seep_data(
                seep_data, show_nodes=opts.get("show_nodes", False),
                show_bc=opts.get("show_bc", True),
                label_elements=opts.get("label_elements", False),
                label_nodes=opts.get("label_nodes", False),
                alpha=opts.get("alpha", 0.6),
                legend_ncol=opts.get("legend_ncol", "auto"),
                legend_frame=opts.get("legend_frame", False),
                show_title=opts.get("show_title", True),
                show_legend=opts.get("show_legend", True), fig=fig, style=style)
        canvas.render_drawing(draw)

    def _draw_plain_mesh(self, fig, mesh, sd, opts, style, note):
        """A Mesh view whose engine data cannot be built yet: the mesh and its
        materials, with the reason as the title's second line."""
        import textwrap
        from xslope.plot import plot_mesh
        plot_mesh(mesh, materials=sd.get("materials"),
                  show_nodes=opts.get("show_nodes", False),
                  label_elements=opts.get("label_elements", False),
                  label_nodes=opts.get("label_nodes", False),
                  legend_ncol=opts.get("legend_ncol", "auto"),
                  legend_frame=opts.get("legend_frame", False),
                  show_title=True, show_legend=opts.get("show_legend", True),
                  fig=fig, style=style)
        if fig.axes:
            ax = fig.axes[0]
            title = ax.get_title() if opts.get("show_title", True) else ""
            ax.set_title((title + "\n" if title else "") + textwrap.fill(note, 110))

    def _show_seep_solution(self, bc=1):
        if bc not in self.seep_solution_canvas:
            canvas = MplCanvas(self)
            self.seep_solution_canvas[bc] = canvas
            self._add_view(canvas, "seep", self._seep_tab_label("Solution", bc))
            panel = SeepDisplayPanel(self.doc.slope_data.get("materials"))
            panel.changed.connect(lambda *_dummy, b=bc: self._rerender_seep_solution(b))
            panel.traceChanged.connect(lambda *_dummy, b=bc: self._sync_flow_trace(b))
            self.display_stack.addWidget(panel)
            self._display_panels[canvas] = panel
        self._rerender_seep_solution(bc)

    def _rerender_seep_solution(self, bc=1):
        """Re-render a cached seep solution (per BC set) with its Display options."""
        bundle = self.doc.results.get("seep_solutions", {}).get(bc)
        canvas = self.seep_solution_canvas.get(bc)
        panel = self._display_panels.get(canvas)
        if bundle and panel and canvas is not None:
            try:
                # Default the flow-net base material to the solver-side pick
                # (nearest-to-squares) until the user chooses one by hand.
                from xslope.plot_seep import flownet_base_material
                panel.suggest_base_mat(flownet_base_material(
                    bundle["seep_data"], bundle["solution"]))
                canvas.render_seep_solution(
                    bundle["seep_data"], bundle["solution"], panel.options(),
                    style=self.doc.style or None)
            except Exception:
                traceback.print_exc()
            # A new solution under a ticked Flow trace box rebuilds the trace.
            self._sync_flow_trace(bc)

    def _sync_flow_trace(self, bc=1):
        """Start, rebuild or stop the flow trace on a steady seep solution view to
        match its Display panel's Flow trace box and particle count."""
        bundle = self.doc.results.get("seep_solutions", {}).get(bc)
        canvas = self.seep_solution_canvas.get(bc)
        panel = self._display_panels.get(canvas)
        if canvas is None or panel is None:
            return
        want = panel.trace_options()
        player = getattr(canvas, "flow_trace", None)
        if not want["on"] or not bundle:
            if player is not None:
                player.stop()
            return
        if player is None:
            from .flow_trace_view import FlowTracePlayer, suggested_name
            player = FlowTracePlayer(
                canvas, suggested_name=lambda b=bc: suggested_name(self.doc, b))
            canvas.flow_trace = player
        player.start(bundle["seep_data"], bundle["solution"], want["n_particles"],
                     opts_getter=panel.options,
                     style_getter=lambda: self.doc.style or None)

    @staticmethod
    def _stop_flow_trace(widget):
        """Stop a view's flow trace before the view is removed."""
        player = getattr(widget, "flow_trace", None)
        if player is not None:
            player.stop()

    # --- transient seepage (frames + play bar) ---------------------------
    def _on_transient_seep_succeeded(self, bundle):
        bundle["solved_from"] = self._seep_run_record.get("transient")
        self.doc.results["transient_seep"] = bundle
        # Persist the frame bundle next to the .xlsx ({stem}_tseep.csv + meta).
        if self.doc.path:
            try:
                from xslope.seep import export_transient_solution
                stem = os.path.splitext(self.doc.path)[0]
                export_transient_solution(
                    bundle["seep_data"], bundle["transient"], stem,
                    input_file=self.doc.path,
                    mesh_file=f"{os.path.basename(stem)}_mesh.json")
            except Exception:
                traceback.print_exc()
        self._show_transient_seep(bundle, keep_index=False)
        if self.transient_seep_view is not None:
            self._select_view(self.transient_seep_view)
        self.statusBar().showMessage(
            f"Transient seepage done — {len(bundle['frames'])} saved frame(s).")
        # A re-march started for a stability run: the frames it was waiting on now
        # exist, so the run may go ahead once this thread has wound down.
        if self._pending_run is not None:
            self._pending_run_ok = True

    def _show_transient_seep(self, bundle, keep_index=True):
        if self.transient_seep_view is None:
            from .transient import TransientSeepView
            view = TransientSeepView(self)
            self.transient_seep_view = view
            self._add_view(view, "seep", "Transient")
            # transient=True: Water levels default ON (the pool drops through playback)
            # and the flow-net-only Flow lines / Base material controls are omitted (a
            # transient storage-release state has no stream function / flow net).
            panel = SeepDisplayPanel(self.doc.slope_data.get("materials"),
                                     transient=True)
            panel.changed.connect(self._rerender_transient_seep)
            self.display_stack.addWidget(panel)
            self._display_panels[view] = panel
        view = self.transient_seep_view
        panel = self._display_panels.get(view)
        view.set_frames(bundle["seep_data"], bundle["frames"],
                        opts_getter=(panel.options if panel else None),
                        style_getter=(lambda: self.doc.style or None),
                        keep_index=keep_index)

    def _rerender_transient_seep(self):
        if self.transient_seep_view is not None:
            self.transient_seep_view.rerender()

    def transient_solution(self):
        """The loaded transient seepage solution, or ``None``. The run dialogs need
        it to offer a frame to choose from."""
        bundle = self.doc.results.get("transient_seep") or {}
        return bundle.get("transient")

    def _transient_token(self):
        """A name for the transient solution now loaded, ``None`` without one.

        Kept on the result bundle, so the same solution shown again answers to the
        same name, and anything that replaces the bundle — a new solve, a restored
        sidecar, the assistant's run, another file — answers to a new one.
        """
        bundle = self.doc.results.get("transient_seep")
        if not bundle or not bundle.get("transient"):
            return None
        if not bundle.get("sweep_token"):
            import uuid
            bundle["sweep_token"] = uuid.uuid4().hex
        return bundle["sweep_token"]

    def transient_current_time(self):
        """The instant the transient results viewer is showing, or ``None`` when no
        transient results tab is open."""
        view = self.transient_seep_view
        return None if view is None else view.current_time

    def _apply_transient_analysis_frame(self, sd, rapid=False, time=None):
        """Point the pending run, on the model ``sd``, at one instant of the loaded
        transient solution.

        Places that frame's pore pressures into ``sd['seep_u']`` (and, for a
        rapid drawdown with stage times set, the stage_1/stage_2 frames into
        ``seep_u`` / ``seep_u2``) so an LEM or FEM run with ``u = seep`` reads the
        chosen instant. No transient result → untouched, and the steady field stands.

        ``time`` is the Run dialog's choice. Without one the model's own
        ``stability_time`` decides, and with that blank too the last saved frame does
        — the meaning of a blank stability time, stated in the log either way.

        The write is TRANSACTIONAL and failure is LOUD. Staging a rapid drawdown can
        fail for real reasons — stage times with no saved frames, one stage blank,
        stage 1 after stage 2 — and a run that went ahead would report a factor of
        safety for pore pressures nobody asked for. A failure leaves ``sd`` as it was
        and returns False, and the caller abandons the run.

        Returns True when the run may proceed.
        """
        sol = self.transient_solution()
        if sol is None:
            return True
        from xslope.seep import apply_transient_stability_frame
        ts = sd.get("tseep") or {}
        staged = rapid and ts.get("stage_1") is not None and ts.get("stage_2") is not None
        framed = dict(sd)
        try:
            apply_transient_stability_frame(framed, sol, time=time, rapid=staged)
        except Exception as e:
            traceback.print_exc()
            QMessageBox.warning(
                self, "Transient seepage frame",
                f"The run was not started: the pore pressures for this analysis could "
                f"not be read out of the transient seepage solution.\n\n{e}")
            self.statusBar().showMessage("Run not started — no usable seepage frame.")
            return False
        sd.update(framed)
        return True

    def _remarch_times_needed(self, opts):
        """The instants this run needs that the loaded solution has not saved.

        Empty when nothing has to be recomputed — which is the dominant case, since a
        saved frame and the viewer's frame are both already computed states."""
        from xslope.seep import has_transient_frame
        sol = self.transient_solution()
        if sol is None:
            return []
        wanted = []
        st = opts.get("stage_times")
        if st and st.get("stage_1") is not None and st.get("stage_2") is not None:
            wanted += [float(st["stage_1"]), float(st["stage_2"])]
        elif opts.get("seep_time") and opts["seep_time"].get("time") is not None:
            wanted.append(float(opts["seep_time"]["time"]))
        # t = 0 is the initial condition and is always saved, and nothing past the
        # duration can be reached — neither is a re-march's business.
        dur = (self.doc.slope_data.get("tseep") or {}).get("duration")
        return [t for t in wanted
                if not has_transient_frame(sol, t)
                and t > 0 and (dur is None or t <= float(dur))]

    @staticmethod
    def _run_transient_times(sd, opts):
        """The model's ``tseep`` with the dialog's times in it, where they change it:
        ``{"tseep": ...}``, or nothing.

        Stage times are model inputs shown at their point of use, so an edit always
        lands. The single-run stability time is different: the dialog choice governs
        this run only, and storing it is the explicit act that makes a scripted re-run
        reproduce it — hence the checkbox rather than an automatic write.
        """
        st = opts.get("stage_times")
        seep_time = opts.get("seep_time")
        want = {}
        if st and st.get("changed"):
            want["stage_1"] = st.get("stage_1")
            want["stage_2"] = st.get("stage_2")
        if seep_time and seep_time.get("write_back"):
            want["stability_time"] = seep_time.get("time")
        if not want or sd.get("tseep") is None:
            return {}
        return {"tseep": {**sd["tseep"], **want}}

    # What an edit made by a run is called in the undo list, by the model key it set.
    _RUN_INPUT_LABELS = {
        "tension_cutoff": "Tension cutoff", "k0": "K0", "tension_srf": "Tension SRF",
        "surface_family": "Surface family", "circular": "Surface family",
        "tseep": "Transient times", "seep_u": "Seepage frame",
        "seep_u2": "Seepage frame", "seep_u_time": "Seepage frame",
        "seep_u2_time": "Seepage frame"}

    def _model_for_run(self, opts):
        """The model a LEM or FEM run solves, or None when it cannot be run.

        A Run dialog sets some of the model's own inputs (``opts["model_inputs"]``:
        the tension cutoff, the surface family, K0, Tension SRF; and the transient
        times), and a run against a transient seepage solution reads one of its
        frames. They go into a copy of the model, which is what the run solves, and
        reach the model itself when the run finishes (``_keep_run_inputs``). A run
        that is cancelled or fails leaves the model, and the results shown for it, as
        they were (Norm 1178a). With nothing changed it is the model itself."""
        from .document import _same_value
        sd = self.doc.slope_data
        run = {**sd, **(opts.get("model_inputs") or {}),
               **self._run_transient_times(sd, opts)}
        self._run_inputs = {}
        if not self._apply_transient_analysis_frame(
                run, rapid=opts.get("rapid", False),
                time=(opts.get("seep_time") or {}).get("time")):
            return None
        self._run_inputs = {k: v for k, v in run.items()
                            if not _same_value(v, sd.get(k))}
        return run if self._run_inputs else sd

    def _keep_run_inputs(self):
        """Put what a finished run set into the model, as one edit: saved with the
        file and undoable. The other results solved under the old setting go, as they
        do after any edit. A run that changed nothing records nothing."""
        changed, self._run_inputs = self._run_inputs, {}
        if not changed:
            return
        names = dict.fromkeys(name for k, name in self._RUN_INPUT_LABELS.items()
                              if k in changed)
        self.doc.begin_edit(" and ".join(names) or "Run inputs")
        self.doc.slope_data.update(changed)
        self.doc.commit_edit()
        if self._editor_lock is not None:
            self._editor_lock.stale = True
        if "tension_cutoff" in changed:
            self.invalidate_results(engine="lem")
        if "k0" in changed or "tension_srf" in changed:
            self.invalidate_results(engine="fem")

    # --- FEM -------------------------------------------------------------
    def run_fem(self):
        if not self.doc.is_open or self._fem_runner is not None:
            return
        if self.doc.slope_data.get("mesh") is None:
            QMessageBox.information(self, "Run FEM", "Build a mesh first (Build Mesh…).")
            return
        dlg = self._ask_run(lambda changed: RunFemDialog(
            self, defaults={**self._file_defaults("fem"), **changed},
            material_names=[
                m.get("name", f"Material {i + 1}")
                for i, m in enumerate(self.doc.slope_data.get("materials", []))],
            slope_data=self.doc.slope_data, document=self.doc,
            transient=self.transient_solution(),
            current_time=self.transient_current_time()))
        if dlg is None:
            return
        opts = dlg.options()
        self._last_fem_opts = opts
        opts = {**opts, "model_inputs": dlg.model_inputs()}
        need = self._remarch_times_needed(opts)
        if need:
            self._start_remarch(need, ("fem", opts))
            return
        self._start_fem(opts)

    def _start_fem(self, opts):
        """Begin the FEM run itself, once the seepage frame it reads is in hand."""
        # SSRM supports cooperative cancel (a single-trial solve is quick).
        supports_cancel = opts["analysis"] == "ssrm"
        # A continued run solves on the model its trials were made on, so the
        # inputs and the seepage frame that model was built with are already in it.
        model = self.doc.slope_data
        if opts.get("continue_from") is None:
            model = self._model_for_run(opts)
            if model is None:
                return
        self.statusBar().showMessage("Running FEM …")
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setVisible(True)
        self._fem_runner = FemRunner(model, opts, parent=self)
        self._fem_runner.loaded_id = self._loaded_id
        self._fem_runner.succeeded.connect(self._on_fem_succeeded)
        self._fem_runner.failed.connect(self._on_fem_failed)
        self._fem_runner.cancelled.connect(self._on_fem_cancelled)
        self._fem_runner.progress.connect(self._on_run_progress)
        self._fem_runner.finished.connect(self._on_fem_finished)
        if supports_cancel:
            self.cancel_btn.setEnabled(True)
            self.cancel_btn.setVisible(True)
        self._update_run_actions()
        self._fem_runner.start()

    @staticmethod
    def _fem_meta(bundle):
        """The meta sidecar for one finite element bundle, written by both paths
        that save one — the run that just finished, and File → Save.

        The run's own record (:func:`xslope.fem.ssrm_run_record`, put on the
        bundle by the runner) is the base, and the three facts about the bundle
        are laid over it: they are what this writer knows and the run record does
        not name. Layered rather than merged blindly so a key can only ever mean
        what this function says it means.
        """
        meta = dict(bundle.get("meta") or {})
        meta["FS"] = bundle.get("FS")
        meta["analysis"] = bundle.get("analysis")
        # The strength-reduction factor the written field was solved at
        # (solution["F"]). NOT the factor of safety, which is a different number.
        meta["F"] = (bundle.get("solution") or {}).get("F")
        return meta

    def _on_fem_succeeded(self, bundle):
        if self._for_another_model(self._fem_runner):
            return
        self._keep_run_inputs()
        self.doc.results["fem_solution"] = bundle
        if self.doc.path:
            try:
                from xslope.fem import export_fem_solution
                export_fem_solution(bundle["fem_data"], bundle["solution"],
                                    os.path.splitext(self.doc.path)[0],
                                    # What the run knows and the arrays do not.
                                    # The solve's OWN facts — whether it closed,
                                    # its iterations, its residual, how far the
                                    # section moved — are added by
                                    # export_fem_solution off the solution being
                                    # written, so a reload can state them instead
                                    # of assuming them.
                                    meta=self._fem_meta(bundle),
                                    failure_solution=bundle.get("failure_solution"))
            except Exception:
                traceback.print_exc()
        self._show_fem_data(bundle["fem_data"])
        self._show_fem_results()
        if self.fem_results_canvas is not None:
            self._select_view(self.fem_results_canvas)
        if bundle.get("FS") is not None:
            from xslope.fem import ssrm_fs_text
            self.statusBar().showMessage(
                f"FEM done — SSRM "
                f"{ssrm_fs_text(bundle['FS'], bool(bundle.get('fs_is_lower_bound')))}")
        else:
            conv = bundle["solution"].get("converged")
            self.statusBar().showMessage(f"FEM single solve done (converged={conv}).")

    def _on_fem_failed(self, message):
        QMessageBox.warning(self, "FEM run failed", message)
        self.statusBar().showMessage("FEM run failed.")

    def _on_fem_cancelled(self):
        self.statusBar().showMessage("Run cancelled.")

    def _on_fem_finished(self):
        self.progress_bar.setVisible(False)
        self.progress_bar.setRange(0, 100)
        self.cancel_btn.setVisible(False)
        if self._fem_runner is not None:
            self._fem_runner.deleteLater()
            self._fem_runner = None
        self._run_inputs = {}
        self._update_run_actions()

    def _show_fem_data(self, _fem_data=None):
        """The FEM · Mesh view: the mesh, its supports and loads, and the pore
        pressure each element is given, drawn from the current inputs. A run's own
        finite element data (the argument callers pass) is the same thing."""
        if self.doc.slope_data.get("mesh") is None:
            return
        if self.fem_data_canvas is None:
            self.fem_data_canvas = MplCanvas(self)
            self._add_view(self.fem_data_canvas, "fem", "Mesh",
                           index=self._mesh_view_index())
            panel = FeDataDisplayPanel(include_bc_symbol=True,
                                       include_pore_pressure=True)
            panel.changed.connect(self._rerender_fem_data)
            self.display_stack.addWidget(panel)
            self._display_panels[self.fem_data_canvas] = panel
        self._rerender_fem_data()

    def _rerender_fem_data(self):
        """Redraw FEM · Mesh. The data is built when the view is drawn, from the
        inputs as they are then, for drawing only (build_fem_data strict=False):
        the supports, loads and pore pressure need none of the strength or
        stiffness inputs a run checks. A model it still cannot be built for draws
        its plain mesh and says why."""
        canvas = self.fem_data_canvas
        panel = self._display_panels.get(canvas)
        if panel is None or canvas is None:
            return
        panel.set_pore_pressure_available(self._mesh_takes_pore_pressure())

        def draw(fig):
            sd = self.doc.slope_data
            mesh = sd.get("mesh")
            if mesh is None:
                return
            opts = panel.options()
            style = self.doc.style or None
            try:
                from xslope.fem import build_fem_data
                fem_data = build_fem_data(sd, mesh, strict=False)
            except Exception as exc:
                self._draw_plain_mesh(fig, mesh, sd, opts, style,
                                      f"Supports and loads not shown: {exc}")
                return
            pp = bool(opts.get("pore_pressure"))
            from xslope.plot_fem import plot_fem_data
            plot_fem_data(
                fem_data, show_nodes=opts.get("show_nodes", False),
                show_bc=opts.get("show_bc", True),
                label_elements=opts.get("label_elements", False),
                label_nodes=opts.get("label_nodes", False),
                alpha=opts.get("alpha", 0.6),
                bc_symbol_size=opts.get("bc_symbol_size", 0.03),
                legend_ncol=opts.get("legend_ncol", "auto"),
                legend_frame=opts.get("legend_frame", False),
                show_title=opts.get("show_title", True),
                show_legend=opts.get("show_legend", True), fig=fig, style=style,
                pore_pressure=pp, pp_colormap=opts.get("pp_cmap"),
                pp_interval=opts.get("pp_interval"),
                show_water_table=opts.get("show_water_table", True),
                note=self._pore_pressure_gaps(fem_data, sd) if pp else None)
        canvas.render_drawing(draw)

    def _mesh_takes_pore_pressure(self):
        """Whether any meshed material takes a pore pressure (its u is not none):
        the FEM · Mesh Pore pressure box is dimmed on a model where none does
        (1138a)."""
        import numpy as np
        from xslope.fem import _normalize_pp_option
        sd = self.doc.slope_data
        mesh = sd.get("mesh")
        if mesh is None:
            return False
        materials = sd.get("materials") or []
        for mid in np.unique(np.asarray(mesh["element_materials"], dtype=int)):
            if 0 < mid <= len(materials) and _normalize_pp_option(
                    materials[mid - 1].get("u", "none")) != "none":
                return True
        return False

    @staticmethod
    def _pore_pressure_gaps(fem_data, sd):
        """The materials the FEM · Mesh pore pressure cannot show yet, as one line:
        a u = seep material with no seepage solution in the model, and a u = piezo
        material with no piezometric line. None when there are none."""
        import numpy as np
        from xslope.fem import _normalize_pp_option
        materials = sd.get("materials") or []
        names = fem_data.get("material_names") or []
        seep_u = sd.get("seep_u")
        has_seep = (isinstance(seep_u, np.ndarray)
                    and len(seep_u) == len(fem_data["nodes"]))
        has_piezo = len(fem_data.get("piezo_line_coords") or []) >= 2
        no_seep, no_piezo = [], []
        for mid in sorted(set(int(m) for m in fem_data["element_materials"])):
            if not 0 < mid <= len(materials):
                continue
            opt = _normalize_pp_option(materials[mid - 1].get("u", "none"))
            name = names[mid - 1] if mid - 1 < len(names) else f"Material {mid}"
            if opt == "seep" and not has_seep:
                no_seep.append(name)
            elif opt == "piezo" and not has_piezo:
                no_piezo.append(name)
        parts = []
        if no_seep:
            parts.append("No seepage solution yet for " + ", ".join(no_seep))
        if no_piezo:
            parts.append("No piezometric line for " + ", ".join(no_piezo))
        return "; ".join(parts) + "." if parts else None

    def _show_fem_results(self):
        if self.fem_results_canvas is None:
            self.fem_results_canvas = MplCanvas(self)
            self._add_view(self.fem_results_canvas, "fem", "Solution")
            panel = FemResultsDisplayPanel()
            panel.changed.connect(self._rerender_fem_results)
            self.display_stack.addWidget(panel)
            self._display_panels[self.fem_results_canvas] = panel
            self.fem_details_btn = self.fem_results_canvas.add_tool_button(
                "1D Details…",
                "Per-line profiles for reinforcement and piles.",
                self.open_fem_details)
            self.fem_continue_btn = self.fem_results_canvas.add_tool_button(
                "Continue with a higher limit…",
                "Continue this strength reduction run from where its trials "
                "stopped, with a higher Max iterations per trial.",
                self.continue_fem)
            self.fem_continue_btn.setVisible(False)
        self._rerender_fem_results()

    def _rerender_fem_results(self):
        bundle = self.doc.results.get("fem_solution")
        panel = self._display_panels.get(self.fem_results_canvas)
        if bundle and panel and self.fem_results_canvas is not None:
            # A new result sets the deformation plot's element-edges default
            # from the plotter's jointed-line rule; the same result re-rendered
            # keeps whatever the user set.
            if getattr(panel, "_grid_default_for", None) is not id(bundle):
                from xslope.plot_fem import block_grid_default
                panel.set_block_grid_default(block_grid_default(bundle["fem_data"]))
                panel.set_jointed(bool(
                    (bundle["fem_data"].get("joint_data") or {}).get("n")))
                panel._grid_default_for = id(bundle)
            try:
                self.fem_results_canvas.render_fem_results(
                    bundle["fem_data"], bundle["solution"],
                    {**panel.options(), "fs": bundle.get("FS"),
                     "fs_is_lower_bound": bool(bundle.get("fs_is_lower_bound")),
                     "failure_solution": bundle.get("failure_solution"),
                     # The run's own record — its trials, bracket and factor of
                     # safety — which the displacement-vs-F curve is drawn from.
                     # A live run and a reopened one carry it the same way.
                     "ssrm_record": {**(bundle.get("meta") or {}),
                                     "FS": bundle.get("FS")}})
            except Exception:
                traceback.print_exc()
        self._update_fem_details_action()

    def _update_fem_details_action(self):
        """Gate the FEM results view's "1D Details…" button (and show or hide
        "Continue with a higher limit…" beside it).

        The button stays on the toolbar and dims with its reason when there is
        nothing to detail — a model with no reinforcement lines and no piles has
        no 1D elements, and the dialog would open empty."""
        self._update_fem_continue_action()
        if self.fem_details_btn is None:
            return
        from xslope.fem_details import has_1d_details
        bundle = self.doc.results.get("fem_solution")
        fem_data = (bundle or {}).get("fem_data")
        ok = bool(bundle) and has_1d_details(fem_data)
        self.fem_details_btn.setEnabled(ok)
        self.fem_details_btn.setToolTip(
            "Per-line profiles for reinforcement and piles."
            if ok else
            "This model has no reinforcement lines or piles to detail.")

    def _fem_continuable(self):
        """The displayed strength reduction run's result where it can be
        continued with a higher limit, else None."""
        bundle = self.doc.results.get("fem_solution") or {}
        result = bundle.get("ssrm_result")
        if result is None:
            return None
        from xslope.fem import ssrm_can_continue
        return result if ssrm_can_continue(result) is not None else None

    def _update_fem_continue_action(self):
        """Show "Continue with a higher limit…" beside the results while the
        displayed run can be continued: its top trial ended undecided, or was
        counted failed while still slowing, and its trials' end states are held
        in this session. Disabled while any run is going."""
        btn = self.fem_continue_btn
        if btn is None:
            return
        busy = self._run_going()
        btn.setVisible(self._fem_continuable() is not None)
        btn.setEnabled(not busy)

    def continue_fem(self):
        """Continue the displayed strength reduction run with a higher Max
        iterations per trial.

        Asks for the new value (prefilled at five times the limit the run
        stopped at), then runs the continuation in the worker exactly as an
        ordinary run: the same Cancel, the same progress bar, the Log carrying
        on, and the results replaced when it ends. The Run FEM dialog takes the
        new value too, so a later fresh run uses it."""
        if self._fem_runner is not None:
            return
        result = self._fem_continuable()
        if result is None:
            from xslope.fem import ssrm_continue_refusal
            bundle = self.doc.results.get("fem_solution") or {}
            QMessageBox.information(
                self, "Continue with a higher limit",
                ssrm_continue_refusal(bundle.get("ssrm_result"))
                or "This run cannot be continued.")
            return
        limit = int((result.get("resumable") or {}).get("limit") or 0)
        top = float(result["final_interval"][1])
        value, ok = QInputDialog.getInt(
            self, "Continue with a higher limit",
            f"The run stopped at F = {top:.4f} with Max iterations per trial "
            f"{limit:,}.\nContinue it from where its trials stopped with Max "
            f"iterations per trial:",
            max(limit + 1, 5 * limit), limit + 1, _MAX_ITERATIONS_LIMIT,
            max(1000, limit // 10))
        if not ok:
            return
        opts = dict(self._last_fem_opts or {})
        opts["analysis"] = "ssrm"
        opts["max_iterations"] = int(value)
        opts["max_iterations_ceiling"] = max(
            int(value), int(opts.get("max_iterations_ceiling") or 0))
        # The Run FEM dialog opens on the new value, so a later fresh run uses it.
        self._last_fem_opts = dict(opts)
        # The run being continued may not be the last one the dialog started (that
        # one may have been cancelled): its record is the one its trials were made
        # under.
        meta = (self.doc.results.get("fem_solution") or {}).get("meta") or {}
        made = {k: meta[k] for k in ("tolerance", "F_min", "F_max", "ssr_exclude")
                if k in meta}
        self._start_fem({**opts, **made, "continue_from": result})

    def open_fem_details(self):
        """Open the non-modal reinforcement/pile details dialog.

        The dialog holds the solution it was opened with, so a second press
        replaces any open one rather than raising a stale copy — the results
        may have been re-solved since."""
        bundle = self.doc.results.get("fem_solution")
        if not bundle:
            return
        from xslope.fem_details import has_1d_details
        if not has_1d_details(bundle.get("fem_data")):
            return
        if self.fem_details_dlg is not None:
            self.fem_details_dlg.close()
        from .fem_details_dialog import FemDetailsDialog
        self.fem_details_dlg = FemDetailsDialog(
            bundle["fem_data"], bundle["solution"], self.doc.slope_data,
            model_path=self.doc.path, parent=self,
            # The at-failure snapshot sits beside the solution on the bundle
            # (both the fresh-solve and the reload path put it there) — the same
            # field the results view's own Field state switch renders.
            failure_solution=bundle.get("failure_solution"))
        self.fem_details_dlg.show()
        self.fem_details_dlg.raise_()
        return self.fem_details_dlg

    # --- LEM analysis ----------------------------------------------------
    def run_lem(self):
        if not self.doc.is_open or self._runner is not None:
            return
        dlg = self._ask_run(lambda changed: RunLemDialog(
            self, defaults={**self._file_defaults("lem"), **changed},
            slope_data=self.doc.slope_data, document=self.doc,
            transient=self.transient_solution(),
            current_time=self.transient_current_time()))
        if dlg is None:
            return
        opts = dlg.options()
        self._last_lem_opts = opts
        self._lem_search_tols = dlg.search_tolerances()
        opts = {**opts, "model_inputs": {**dlg.model_inputs(),
                                         **self._run_surface_family(opts.get("surface"))}}
        need = self._remarch_times_needed(opts)
        if need:
            self._start_remarch(need, ("lem", opts))
            return
        self._start_lem(opts)

    def _start_lem(self, opts):
        """Begin the LEM run itself, once the seepage frame(s) it reads are in hand."""
        model = self._model_for_run(opts)
        if model is None:
            return
        verb = {"auto_search": "Searching"}.get(opts["analysis"], "Running")
        self.statusBar().showMessage(f"{verb} {opts['method']} …")
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setVisible(True)
        self.cancel_btn.setEnabled(True)
        self.cancel_btn.setVisible(True)
        self._runner = LemRunner(model, opts, parent=self)
        self._runner.loaded_id = self._loaded_id
        self._runner.succeeded.connect(self._on_lem_succeeded)
        self._runner.failed.connect(self._on_lem_failed)
        self._runner.cancelled.connect(self._on_lem_cancelled)
        self._runner.progress.connect(self._on_run_progress)
        self._runner.finished.connect(self._on_lem_finished)
        self._update_run_actions()
        self._runner.start()

    def _run_surface_family(self, surface):
        """The model keys that record which surface family this run chose, when the
        deck carries both and the choice is new.

        The file stores and the dialog edits: a model defining both a circular and a
        non-circular surface has no way, in its geometry, to say which one it means,
        and the circles simply win. The dialog's choice goes into the
        model's ``surface_family`` — the ``main`` sheet's **Surface family** cell
        (D25), so it survives save and reload — and the legacy ``circular`` flag is
        kept in step with it, because that flag is what the runners, the plots and
        the sensitivity sweep read when nobody hands them a family.
        """
        sd = self.doc.slope_data
        if not (sd.get("circles") and sd.get("non_circ")):
            return {}                           # only one family: nothing to choose
        want = "noncircular" if surface == "noncircular" else "circular"
        if (sd.get("surface_family") == want
                and bool(sd.get("circular")) == (want == "circular")):
            return {}
        return {"surface_family": want, "circular": want == "circular"}

    def _cancel_run(self):
        runner = next((r for r in (self._runner, self._fem_runner, self._sens_runner,
                                   self._rel_runner, self._seep_runner,
                                   self._report_runner, self._update_dl_runner)
                       if r is not None and r.isRunning()), None)
        if runner is not None:
            runner.cancel()
            self.cancel_btn.setEnabled(False)
            self.progress_bar.setRange(0, 0)   # back to busy while it winds down
            self.statusBar().showMessage("Cancelling…")

    def _on_run_progress(self, done, total, label):
        if total <= 0:                       # indeterminate
            self.progress_bar.setRange(0, 0)
        else:
            self.progress_bar.setRange(0, total)
            self.progress_bar.setValue(min(done, total))
        if label and time.monotonic() >= self._hold_message_until:
            self.statusBar().showMessage(f"{label}  ({done}/{total})" if total > 0 else label)

    def _on_lem_succeeded(self, bundle):
        if self._for_another_model(self._runner):
            return
        self._keep_run_inputs()
        self.doc.results["lem_solution"] = bundle
        if bundle.get("search"):
            self._show_search(bundle["search"])
        if isinstance(bundle.get("results"), dict):
            self._show_solution(bundle)
        # Lead with the most specific result view produced by this run.
        lead = (self.search_canvas if bundle.get("search") else self.solution_canvas)
        if lead is not None:
            self._select_view(lead)
        self.statusBar().showMessage(lem_done_message(bundle))

    def _on_lem_failed(self, message):
        QMessageBox.warning(self, "LEM run failed", message)
        self.statusBar().showMessage("LEM run failed.")

    def _on_lem_cancelled(self):
        self.statusBar().showMessage("Run cancelled.")

    def _on_lem_finished(self):
        self.progress_bar.setVisible(False)
        self.progress_bar.setRange(0, 100)
        self.cancel_btn.setVisible(False)
        if self._runner is not None:
            self._runner.deleteLater()
            self._runner = None
        self._run_inputs = {}
        self._update_run_actions()

    # --- report ----------------------------------------------------------
    def report_solutions(self):
        """What the report can document, in :mod:`xslope.report`'s shape.

        Every engine the session has solved, keyed as the report reads them:
        ``lem`` per method, ``seep`` per boundary condition set, ``tseep`` for a
        transient march, ``fem`` for the stress or strength reduction run. The
        runners' own bundles are the shape the report takes, so they are passed
        through as they are — the seepage ones in boundary-condition order, so the
        section that documents BC 1 and BC 2 documents them in that order, and the
        march after them, being the run between the states they hold.

        The LEM bundle alone is carried with the method it was run under, and with
        the rest of that run's options: a report asked for a method this run did
        not solve runs it, and runs it the way this run was run rather than
        inferring it from the answer.
        """
        out = {}
        bundle = self.doc.results.get("lem_solution")
        if bundle:
            opts = self._last_lem_opts or {}
            # The run's own record wins; the dialog's options are the fallback
            # for a bundle that predates the runner recording them. They are the
            # last run STARTED, which may have been cancelled.
            out["lem"] = [dict(bundle, method=_solved_method(bundle, opts),
                               options=bundle.get("options") or dict(opts))]
        seep = self.doc.results.get("seep_solutions") or {}
        if seep:
            out["seep"] = [seep[bc] for bc in sorted(seep)]
        transient = self.doc.results.get("transient_seep")
        if transient:
            out["tseep"] = [transient]
        fem = self.doc.results.get("fem_solution")
        if fem:
            out["fem"] = [fem]
        newmark = self.doc.results.get("newmark")
        if newmark:
            out["newmark"] = [newmark]
        return out

    def generate_report(self):
        """File → Generate Report…: compose a report, build it off the GUI
        thread, and open it.

        The build is a run like any other — a dozen plots and then Word — so it
        gets a run's treatment: a worker thread, the progress bar counting the
        figures by name, a Cancel button, and a window that stays live
        throughout. The action is disabled while it builds, so a second report
        cannot be started over the first.
        """
        from .report_dialog import ReportDialog, finalization_enabled

        if self._report_runner is not None:
            return
        solutions = self.report_solutions()
        dlg = ReportDialog(self, slope_data=self.doc.slope_data,
                           solutions=solutions, model_path=self.doc.path,
                           default_method=_solved_method(
                               self.doc.results.get("lem_solution"),
                               self._last_lem_opts),
                           settings=self.settings)
        if dlg.exec() != QDialog.Accepted:
            return
        path, fmt, options = dlg.output_path(), dlg.output_format(), dlg.options()
        options["style"] = self.doc.style

        self.statusBar().showMessage("Generating the report…")
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setValue(0)
        self.progress_bar.setVisible(True)
        self.cancel_btn.setEnabled(True)
        self.cancel_btn.setVisible(True)
        self._report_runner = ReportRunner(
            self.doc.slope_data, solutions, options, path, fmt=fmt,
            finalize=finalization_enabled(self.settings), parent=self)
        self._report_runner.succeeded.connect(self._on_report_succeeded)
        self._report_runner.failed.connect(self._on_report_failed)
        self._report_runner.cancelled.connect(self._on_report_cancelled)
        self._report_runner.progress.connect(self._on_report_progress)
        self._report_runner.finished.connect(self._on_report_finished)
        self._update_run_actions()     # the report action dims while it builds
        self._report_runner.start()

    def _on_report_progress(self, done, total, label):
        """The run's progress line, plus what Word's stretch does to Cancel.

        Word is one call that returns when it is finished, so its stretch is
        indeterminate — and it is not interruptible: a report half-updated by
        Word is worse than one whose contents page the reader refreshes. Cancel
        goes out with the determinate phase.
        """
        if total <= 0:
            self.cancel_btn.setEnabled(False)
        self._on_run_progress(done, total, label)

    def _on_report_succeeded(self, out):
        from .report_dialog import open_output

        # The Word finish already ran on the worker thread; this only shows it.
        shown = open_output(out["path"], out.get("fmt"), finalize=False)
        self.statusBar().showMessage(
            f"Report written to {os.path.basename(out['path'])} "
            f"({len(out['figures'])} figures) — opening the {shown}.")

    def _on_report_failed(self, message):
        QMessageBox.warning(self, "Generate Report", message)
        self.statusBar().showMessage("The report could not be generated.")

    def _on_report_cancelled(self):
        self.statusBar().showMessage("Report cancelled.")

    def _on_report_finished(self):
        self.progress_bar.setVisible(False)
        self.progress_bar.setRange(0, 100)
        self.cancel_btn.setVisible(False)
        self.cancel_btn.setEnabled(True)
        if self._report_runner is not None:
            self._report_runner.deleteLater()
            self._report_runner = None
        self._update_run_actions()

    def _show_search(self, search):
        if self.search_canvas is None:
            self.search_canvas = MplCanvas(self)
            # Keep order Inputs → Search → Solution.
            self._add_view(self.search_canvas, "lem", "Search", index=1)
            panel = SearchDisplayPanel()
            panel.changed.connect(self._rerender_search)
            self.display_stack.addWidget(panel)
            self._display_panels[self.search_canvas] = panel
        self._rerender_search()

    def _rerender_search(self):
        bundle = self.doc.results.get("lem_solution")
        search = bundle.get("search") if bundle else None
        panel = self._display_panels.get(self.search_canvas)
        if search and panel and self.search_canvas is not None:
            try:
                self.search_canvas.render_search(_at_k(self.doc.slope_data,
                                                       search.get("k_seismic")),
                                                 search,
                                                 panel.options(), style=self.doc.style or None)
            except Exception:
                traceback.print_exc()

    def _show_reliability(self, reliability_data):
        if self.reliability_canvas is None:
            self.reliability_canvas = SweepResultView(MplCanvas(self), self)
            self._add_view(self.reliability_canvas, "lem", "Reliability", index=1)
            panel = ReliabilityDisplayPanel()
            panel.changed.connect(self._rerender_reliability)
            self.display_stack.addWidget(panel)
            self._display_panels[self.reliability_canvas] = panel
        self._rerender_reliability()

    def _rerender_reliability(self):
        """Re-render the Taylor-series LEM reliability surface plot (fs_cache of the
        MLV / F± surfaces). Only the LEM Taylor engine produces those surfaces."""
        bundle = self.doc.results.get("reliability")
        rel = bundle.get("reliability") if bundle else None
        panel = self._display_panels.get(self.reliability_canvas)
        if rel and self.reliability_canvas is not None:
            # The per-parameter table stands whether or not the run kept the
            # surfaces the plot needs.
            self._fill_result_table(self.reliability_canvas,
                                    reliability_table(rel, bundle.get("engine")))
        if (rel and panel and self.reliability_canvas is not None
                and rel.get("fs_cache")):
            try:
                self.reliability_canvas.render_reliability(
                    self.doc.slope_data, rel, panel.options(), style=self.doc.style or None)
            except Exception:
                traceback.print_exc()

    def _show_reliability_histogram(self):
        if self.reliability_hist_canvas is None:
            # Charts (nav=False): no toolbar, zoom or pan.
            self.reliability_hist_canvas = SweepResultView(
                MplCanvas(self, nav=False), self)
            # Monte Carlo's running P_f against realization count, beside the
            # histogram; a response-surface result hides it (_rerender_…).
            self.reliability_hist_canvas.add_plot_tab(MplCanvas(self, nav=False),
                                                      "Convergence")
            self._add_view(self.reliability_hist_canvas, "lem", "Reliability MC",
                           index=1)
            panel = ReliabilityMcDisplayPanel()
            panel.changed.connect(self._rerender_reliability_histogram)
            self.display_stack.addWidget(panel)
            self._display_panels[self.reliability_hist_canvas] = panel
            self.reliability_hist_canvas.tabs.currentChanged.connect(
                self._sync_reliability_mc_panel)
            self._sync_reliability_mc_panel()
        # One tab serves both sampling engines, named for the one that filled it.
        bundle = self.doc.results.get("reliability") or {}
        self._file_view(self.reliability_hist_canvas, "lem",
                        "Reliability RS" if bundle.get("engine") == "rs"
                        else "Reliability MC")
        self._rerender_reliability_histogram()

    def _rerender_reliability_histogram(self):
        bundle = self.doc.results.get("reliability")
        rel = bundle.get("reliability") if bundle else None
        panel = self._display_panels.get(self.reliability_hist_canvas)
        if rel and self.reliability_hist_canvas is not None:
            self._fill_result_table(
                self.reliability_hist_canvas,
                reliability_table(rel, bundle.get("engine") or "mc"))
        if (rel and panel and self.reliability_hist_canvas is not None
                and rel.get("fs_samples") is not None):
            try:
                self.reliability_hist_canvas.render_reliability_histogram(
                    rel, panel.options())
            except Exception:
                traceback.print_exc()
        self._rerender_reliability_convergence()

    def _sync_reliability_mc_panel(self, *_):
        """Point the Display panel's graying at the MC tab's showing sub-tab."""
        view = self.reliability_hist_canvas
        panel = self._display_panels.get(view) if view is not None else None
        if panel is None:
            return
        w = view.tabs.currentWidget()
        panel.set_sub_tab("plot" if w is view.canvas else
                          "convergence" if w is view.plot_tab("Convergence")
                          else "table")

    def _rerender_reliability_convergence(self):
        """The Monte Carlo tab's Convergence sub-tab: the running P_f over the
        run's realizations in order. Shown only for a Monte Carlo result; the
        response surface's samples are a stride through its surrogate draws, not
        a sequence that converged."""
        view = self.reliability_hist_canvas
        conv = view.plot_tab("Convergence") if view is not None else None
        if conv is None:
            return
        bundle = self.doc.results.get("reliability") or {}
        rel = bundle.get("reliability")
        show = bool(rel and (bundle.get("engine") or "mc") == "mc"
                    and rel.get("fs_samples") is not None)
        view.set_plot_tab_shown("Convergence", show)
        if not show:
            conv.clear()
            return
        panel = self._display_panels.get(view)
        try:
            conv.render_reliability_convergence(
                rel, panel.options() if panel else None,
                converge_rel=bundle.get("converge_rel"))
        except Exception:
            traceback.print_exc()

    # --- Newmark ----------------------------------------------------------
    def run_newmark(self):
        """Run → Newmark…: integrate an acceleration record as a rigid sliding
        block at the yield coefficient (:func:`xslope.seismic.newmark_displacement`).

        k_y comes from the last LEM run when that run found one. The record is
        read when the dialog picks it, and the integration takes a fraction of a
        second, so it runs here rather than on a worker thread.
        """
        from xslope.seismic import newmark_displacement, newmark_line
        from xslope.units import infer_system_from_gamma_water, normalize_unit_system
        if not self.doc.is_open or self._mode != "lem":
            return
        sd = self.doc.slope_data
        bundle = self.doc.results.get("lem_solution")
        ky, source = _ky_of_run(bundle, _solved_method(bundle, self._last_lem_opts))
        units = (normalize_unit_system(sd.get("unit_system"))
                 or infer_system_from_gamma_water(sd.get("gamma_water")) or "si")
        last = self.settings.value("newmark_last_record", "") or ""
        dlg = NewmarkDialog(self, ky=ky, ky_source=source, units=units,
                            last_path=last)
        if not dlg.exec():
            return
        opts = dlg.options()
        self.settings.setValue("newmark_last_record", opts["path"])
        try:
            result = newmark_displacement(opts["record"], opts["ky"],
                                          scale=opts["scale"], units=units)
        except ValueError as e:
            QMessageBox.warning(self, "Newmark", str(e))
            return
        result["ky_source"] = opts["ky_source"]
        self.doc.results["newmark"] = result
        print(newmark_line(result))
        self._show_newmark()
        self._select_view(self.newmark_canvas)
        self.statusBar().showMessage(
            f"Newmark done — D = {result['D']:.2f} {result['D_unit']} at "
            f"k_y = {result['ky']:.4f}")
        self._update_run_actions()       # the report now has a run to document

    def _show_newmark(self):
        if self.newmark_canvas is None:
            self.newmark_canvas = SweepResultView(SweepCanvas(self, nav=False), self)
            self._add_view(self.newmark_canvas, "lem", "Newmark")
        self._rerender_newmark()

    def _rerender_newmark(self):
        from .sweep_table import newmark_table
        result = self.doc.results.get("newmark")
        if result and self.newmark_canvas is not None:
            try:
                self.newmark_canvas.render_newmark(result)
                self._fill_result_table(self.newmark_canvas, newmark_table(result))
                self.newmark_canvas.show_plot()
            except Exception:
                traceback.print_exc()

    # --- reliability run -------------------------------------------------
    def run_reliability(self):
        """Open the Reliability dialog and start a probabilistic run (the sibling of
        the Parametric study). LEM offers Taylor series / Monte Carlo; FEM offers the
        Taylor series over SSRM solves."""
        if not self.doc.is_open or self._rel_runner is not None:
            return
        if self._mode not in ("lem", "fem"):
            return
        if self._mode == "fem" and self.doc.slope_data.get("mesh") is None:
            QMessageBox.warning(self, "No mesh",
                                "Build a finite-element mesh first (Build Mesh…) — "
                                "FEM reliability runs on the mesh.")
            return
        dlg = self._ask_run(lambda changed: ReliabilityDialog(
            self, defaults={**self._last_rel_opts.get(self._mode, {}), **changed},
            slope_data=self.doc.slope_data, app_mode=self._mode,
            document=self.doc))
        if dlg is None:
            return
        opts = dlg.options()
        self._last_rel_opts[self._mode] = opts
        self.act_reliability.setEnabled(False)
        self.act_run.setEnabled(False)
        eng = {"taylor": "Taylor series", "mc": "Monte Carlo",
               "rs": "Response surface"}.get(opts["engine"], opts["engine"])
        self.statusBar().showMessage(f"Reliability ({eng}) …")
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setVisible(True)
        self.cancel_btn.setEnabled(True)
        self.cancel_btn.setVisible(True)
        self._rel_runner = ReliabilityRunner(self.doc.slope_data, opts, parent=self)
        self._rel_runner.loaded_id = self._loaded_id
        self._rel_runner.succeeded.connect(self._on_rel_succeeded)
        self._rel_runner.failed.connect(self._on_rel_failed)
        self._rel_runner.cancelled.connect(self._on_rel_cancelled)
        self._rel_runner.progress.connect(self._on_run_progress)
        self._rel_runner.finished.connect(self._on_rel_finished)
        self._update_run_actions()
        self._rel_runner.start()

    def _on_rel_succeeded(self, bundle):
        if self._for_another_model(self._rel_runner):
            return
        self.doc.results["reliability"] = bundle
        rel = bundle["reliability"]
        engine = bundle.get("engine")
        app_mode = bundle.get("app_mode")
        if engine in ("mc", "rs"):
            # Both sampling engines report an FS distribution; the response
            # surface's histogram is drawn from a fixed-stride subsample of its
            # ten million realizations.
            self._show_reliability_histogram()
            lead = self.reliability_hist_canvas
        elif app_mode == "fem":
            # Reuse the FEM · Mesh / Solution views for the deformation at the mean values.
            self.doc.results["fem_solution"] = {
                "fem_data": bundle["fem_data"], "solution": bundle["solution"],
                "FS": bundle["FS"], "analysis": "reliability", "reliability": rel}
            self._show_fem_data(bundle["fem_data"])
            self._show_fem_results()
            lead = self.fem_results_canvas
        else:  # LEM Taylor — the MLV / F± surface plot
            self._show_reliability(rel)
            lead = self.reliability_canvas
        if lead is not None:
            self._select_view(lead)
        self.statusBar().showMessage(self._reliability_status(rel, engine))
        QMessageBox.information(self, "Reliability results",
                                self._reliability_summary(rel, engine, app_mode))

    def _on_rel_failed(self, message):
        QMessageBox.warning(self, "Reliability run failed", message)
        self.statusBar().showMessage("Reliability run failed.")

    def _on_rel_cancelled(self):
        self.statusBar().showMessage("Reliability run cancelled.")

    def _on_rel_finished(self):
        self.progress_bar.setVisible(False)
        self.progress_bar.setRange(0, 100)
        self.cancel_btn.setVisible(False)
        if self._rel_runner is not None:
            self._rel_runner.deleteLater()
            self._rel_runner = None
        self._update_run_actions()

    @staticmethod
    def _reliability_status(rel, engine):
        if engine in ("mc", "rs"):
            return (f"Reliability ({'MC' if engine == 'mc' else 'RS'}) — mean FS = "
                    f"{rel['mean_FS']:.3f}, β_ln = {rel['beta_ln']:.3f}, "
                    f"Pf = {rel['pf_empirical'] * 100:.2f}%")
        return (f"Reliability — F_MLV = {rel['F_MLV']:.3f}, "
                f"β_normal = {rel['beta_normal']:.3f}, "
                f"β_ln = {rel['beta_ln']:.3f}, "
                f"Pf = {rel['pf_normal'] * 100:.2f}% (normal), "
                f"{rel['prob_failure'] * 100:.2f}% (lognormal)")

    @staticmethod
    def _reliability_summary(rel, engine, app_mode):
        if engine == "rs":
            return (
                f"Response surface ({rel.get('distribution', 'normal')}, "
                f"{rel.get('n_surrogate', 0):,} surrogate realizations)\n\n"
                f"mean FS = {rel['mean_FS']:.3f}\n"
                f"σ_F = {rel['sigma_F']:.3f}    COV_F = {rel['COV_F']:.3f}\n"
                f"β (normal) = {rel['beta_normal']:.3f}\n"
                f"β (lognormal) = {rel['beta_ln']:.3f}\n"
                f"Pf (empirical) = {rel['pf_empirical'] * 100:.3f}%\n"
                f"Pf (normal) = {rel['pf_normal'] * 100:.3f}%\n"
                f"Pf (lognormal) = {rel['pf_lognormal'] * 100:.3f}%\n\n"
                f"Surrogate: {rel['n_design']} design solves, checked against "
                f"{rel['n_gate_valid']} held-out solves — R² = {rel['gate_r2']:.5f}, "
                f"RMS error {rel['gate_rms']:.4f} of a spread of "
                f"{rel['gate_sigma']:.3f}, {rel['gate_pf_disagree_n']} draw(s) on "
                f"the wrong side of F = 1.\n\n"
                "The FS histogram is on the LEM · Reliability RS tab; the fit and gate "
                "summary is in the Log pane.")
        if engine == "mc":
            return (
                f"Monte Carlo ({rel.get('distribution', 'normal')}, "
                f"{rel.get('n_valid')} of {rel.get('n_samples')} valid)\n\n"
                f"mean FS = {rel['mean_FS']:.3f}\n"
                f"σ_F = {rel['sigma_F']:.3f}    COV_F = {rel['COV_F']:.3f}\n"
                f"β (normal) = {rel['beta_normal']:.3f}\n"
                f"β (lognormal) = {rel['beta_ln']:.3f}\n"
                f"Pf (empirical) = {rel['pf_empirical'] * 100:.2f}%\n"
                f"Pf (normal) = {rel['pf_normal'] * 100:.2f}%\n"
                f"Pf (lognormal) = {rel['pf_lognormal'] * 100:.2f}%\n\n"
                "The FS histogram is on the LEM · Reliability MC tab, with the running "
                "Pf on its Convergence sub-tab; the per-parameter "
                "table is in the Log pane.")
        tag = "FEM (SSRM)" if app_mode == "fem" else "Taylor series (TSPM)"
        extra = ("\n\nThe FEM · Solution view shows the deformation at the most-likely "
                 "values." if app_mode == "fem" else "")
        return (
            f"{tag}\n\n"
            f"F_MLV = {rel['F_MLV']:.3f}\n"
            f"σ_F = {rel['sigma_F']:.3f}    COV_F = {rel['COV_F']:.3f}\n"
            f"β (normal) = {rel['beta_normal']:.3f}\n"
            f"β (lognormal) = {rel['beta_ln']:.3f}\n"
            f"Pf (normal) = {rel['pf_normal'] * 100:.2f}%\n"
            f"Pf (lognormal) = {rel['prob_failure'] * 100:.2f}%\n"
            f"Reliability (lognormal) = {rel['reliability'] * 100:.2f}%"
            + extra + "\n\nThe per-parameter ΔF table is in the Log pane.")

    def _show_solution(self, bundle):
        if self.solution_canvas is None:
            # A SolutionView (warning strip + canvas) rather than a bare MplCanvas,
            # so non-empty admissibility warnings surface above the plot. It forwards
            # render_solution/ensure_fitted, so the tab machinery is unchanged.
            self.solution_canvas = SolutionView(self)
            self._add_view(self.solution_canvas, "lem", "Solution")
            panel = SolutionDisplayPanel()
            panel.changed.connect(self._rerender_solution)
            self.display_stack.addWidget(panel)
            self._display_panels[self.solution_canvas] = panel
        self._rerender_solution()

    def _rerender_solution(self):
        bundle = self.doc.results.get("lem_solution")
        panel = self._display_panels.get(self.solution_canvas)
        if (bundle and panel and self.solution_canvas is not None
                and isinstance(bundle.get("results"), dict)):
            seismic2 = _seismic2_note(bundle)
            ky = _yield_note(bundle)
            if ky:
                self.solution_canvas.set_note(
                    "Yield coefficient", " ".join(t for t in (ky, seismic2) if t))
            elif seismic2:
                self.solution_canvas.set_note("Two-stage seismic", seismic2)
            else:
                self.solution_canvas.set_note("Rapid drawdown",
                                              _drained_rapid_note(bundle))
            info = bundle.get("yield")
            try:
                self.solution_canvas.render_solution(
                    _at_k(self.doc.slope_data, info["k_y"] if info else None),
                    bundle["slice_df"],
                    bundle["failure_surface"], bundle["results"], panel.options(),
                    style=self.doc.style or None)
            except Exception:
                traceback.print_exc()

    # --- sensitivity / design study --------------------------------------
    def run_sensitivity(self):
        if not self.doc.is_open or self._sens_runner is not None:
            return
        # FEM/Seep sweeps run on the mesh — require one, like Run.
        if self._mode != "lem" and self.doc.slope_data.get("mesh") is None:
            QMessageBox.warning(self, "No mesh",
                                "Build a finite-element mesh first (Build Mesh…) — "
                                "FEM and seepage sweeps run on the mesh.")
            return
        defaults = dict(self._last_sens_opts.get(self._mode, {}))
        # The saved-frame ticks belong to the solution they were made on. Another
        # one — a new solve, another file, another list of times — opens on the
        # dialog's own default (every frame), so a curve never silently inherits
        # gaps left by a sweep of a different march.
        token = self._transient_token()
        if token is None or self._last_sens_token.get(self._mode) != token:
            defaults.pop("times", None)
        dlg = self._ask_run(lambda changed: SensitivityDialog(
            self, defaults={**defaults, **changed},
            slope_data=self.doc.slope_data, app_mode=self._mode,
            document=self.doc,
            transient=self.transient_solution()))
        if dlg is None:
            return
        token = self._transient_token()       # an edit made from the dialog can end it
        opts = dlg.options()
        self._last_sens_opts[self._mode] = opts
        self._last_sens_token[self._mode] = token
        study = opts["mode"]
        if study in ("design", "back_analysis") and not opts.get("param"):
            QMessageBox.warning(self, "Nothing to sweep",
                                "Pick a material and property to sweep.")
            return
        # The variance / MC-rank plots use every σ-carrying material, so an empty
        # table is fine for them; the tornado / scaled / spider plots need a table.
        if (study == "sensitivity" and not opts.get("params")
                and opts.get("plot_type", "tornado") in ("tornado", "scaled", "spider")):
            QMessageBox.warning(self, "Nothing to sweep",
                                "Add at least one parameter to the table.")
            return
        self.act_sensitivity.setEnabled(False)
        self.act_run.setEnabled(False)
        verb = {"design": "Design sweep", "back_analysis": "Back-analysis",
                "fs_vs_time": ("Rapid drawdown vs time" if opts.get("rapid")
                               else "FS vs time")}.get(study, "Sensitivity sweep")
        self.statusBar().showMessage(f"{verb} — {opts['method']} …")
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setVisible(True)
        self.cancel_btn.setEnabled(True)
        self.cancel_btn.setVisible(True)
        self._sens_mode = self._mode      # its result views are filed under this mode
        self._sens_runner = SensitivityRunner(self.doc.slope_data, opts, parent=self,
                                             transient=self.transient_solution())
        self._sens_runner.loaded_id = self._loaded_id
        self._sens_runner.succeeded.connect(self._on_sens_succeeded)
        self._sens_runner.failed.connect(self._on_sens_failed)
        self._sens_runner.cancelled.connect(self._on_sens_cancelled)
        self._sens_runner.progress.connect(self._on_run_progress)
        self._sens_runner.finished.connect(self._on_sens_finished)
        self._update_run_actions()
        self._sens_runner.start()

    def _on_sens_succeeded(self, bundle):
        if self._for_another_model(self._sens_runner):
            return
        # The result belongs to the mode its study ran in (1137a).
        bundle.setdefault("app_mode", self._sens_mode)
        if bundle.get("kind") == "fs_vs_time":
            self.doc.results["fs_vs_time"] = bundle
            self._show_fs_vs_time()
            if self.fs_time_canvas is not None:
                self._select_view(self.fs_time_canvas)
            unit = str(self.doc.slope_data.get("time_unit") or "").strip()
            what = ("Rapid drawdown vs time" if bundle.get("rapid")
                    else "FS vs time")
            if bundle.get("min_fs") is not None:
                self.statusBar().showMessage(
                    f"{what} — lowest {bundle['min_fs']:.3f} at t = "
                    f"{bundle['critical_time']:g}{(' ' + unit) if unit else ''} "
                    f"over {len(bundle.get('times', []))} instant(s)")
            else:
                self.statusBar().showMessage(
                    f"{what} — no instant produced a result; see the Log pane.")
        elif bundle.get("kind") == "design":
            self.doc.results["design"] = bundle
            self._show_design()
            if self.design_canvas is not None:
                self._select_view(self.design_canvas)
            verb = ("Back-analysis" if bundle.get("study") == "back_analysis"
                    else "Design")
            if bundle.get("bracketed"):
                self.statusBar().showMessage(
                    f"{verb} — {bundle.get('output', 'FS')} = "
                    f"{bundle['target_fs']:g} at "
                    f"{bundle['param'].split(':')[-1]} = {bundle['crossing']:.4g}")
            else:
                self.statusBar().showMessage(bundle.get("message", f"{verb} done."))
        else:
            self.doc.results["sensitivity"] = bundle
            self._show_sensitivity()
            if self.sens_canvas is not None:
                self._select_view(self.sens_canvas)
            pt = bundle.get("plot_type", "tornado")
            msg = {
                "tornado": (f"Sensitivity — {len(bundle.get('sweeps', {}))} "
                            f"parameter(s); double-click a tornado bar for its curve."),
                "scaled": (f"Scaled sensitivity — "
                           f"{len(bundle.get('scaled', {}).get('bars', []))} "
                           f"parameter(s), {bundle.get('scaling', 'elasticity')}."),
                "spider": (f"Spider — {len(bundle.get('sweeps', {}))} parameter(s)."),
                "variance": (f"Variance contribution — "
                             f"{len(bundle.get('variance', {}).get('bars', []))} "
                             f"uncertain parameter(s)."),
                "rank": (f"Monte Carlo rank correlation — "
                         f"{bundle.get('rank', {}).get('n_valid')} valid samples."),
            }.get(pt, "Sensitivity done.")
            self.statusBar().showMessage(msg)

    def _on_sens_failed(self, message):
        QMessageBox.warning(self, "Sweep failed", message)
        self.statusBar().showMessage("Sweep failed.")

    def _on_sens_cancelled(self):
        self.statusBar().showMessage("Sweep cancelled.")

    def _on_sens_finished(self):
        self.progress_bar.setVisible(False)
        self.progress_bar.setRange(0, 100)
        self.cancel_btn.setVisible(False)
        if self._sens_runner is not None:
            self._sens_runner.deleteLater()
            self._sens_runner = None
        self._update_run_actions()

    # --- the numbers behind a Parametric plot ----------------------------
    def _sweep_csv_path(self, stem):
        """Where Save CSV… offers to write a result table: ``<model>_<mode>.csv``
        beside the project, so a sweep's numbers land next to the file they came
        from. An unsaved project has no directory to sit beside, so the name alone
        is offered and the dialog opens wherever it last was."""
        path = self.doc.path
        if not path:
            return f"{stem}.csv"
        base = os.path.splitext(os.path.basename(path))[0]
        return os.path.join(os.path.dirname(path), f"{base}_{stem}.csv")

    def _fill_result_table(self, view, built):
        """Hand a builder's ``(headers, rows, stem)`` to a result view's Table
        sub-tab, with the CSV name the stem implies."""
        if view is None:
            return
        headers, rows, stem = built
        view.set_table(headers, rows, self._sweep_csv_path(stem))

    def _show_fs_vs_time(self):
        if self.fs_time_canvas is None:
            self.fs_time_canvas = SweepResultView(SweepCanvas(self, nav=False), self)
        # The tab says which curve it is holding: a drawdown curve and a
        # single-stage curve are different analyses of the same march, and the tab
        # is reused for whichever ran last, in the mode it ran in.
        bundle = self.doc.results.get("fs_vs_time") or {}
        self._file_view(self.fs_time_canvas, self._study_mode(bundle),
                        "Drawdown vs Time" if bundle.get("rapid") else "FS vs Time")
        self._rerender_fs_vs_time()

    def _rerender_fs_vs_time(self):
        bundle = self.doc.results.get("fs_vs_time")
        if bundle and self.fs_time_canvas is not None:
            try:
                self.fs_time_canvas.render_fs_vs_time(bundle,
                                                      slope_data=self.doc.slope_data)
                self._fill_result_table(
                    self.fs_time_canvas,
                    parametric_table(bundle, self.doc.slope_data))
            except Exception:
                traceback.print_exc()

    def _show_design(self):
        if self.design_canvas is None:
            self.design_canvas = SweepResultView(SweepCanvas(self, nav=False), self)
            # No display-option panel: the curve/target are set at run time. The
            # Display dock tracks the tab (shows the placeholder), like other views.
        self._file_view(self.design_canvas,
                        self._study_mode(self.doc.results.get("design")), "Design")
        self._rerender_design()

    def _rerender_design(self):
        bundle = self.doc.results.get("design")
        if bundle and self.design_canvas is not None:
            try:
                self.design_canvas.render_design(bundle["df"], bundle["target_fs"],
                                                 bundle)
                self._fill_result_table(self.design_canvas,
                                        parametric_table(bundle))
            except Exception:
                traceback.print_exc()

    def _show_sensitivity(self):
        # A fresh sweep invalidates any prior click-through curve (different data),
        # so drop the curve tab; the user re-clicks a bar on the new tornado.
        if self.sens_curve_canvas is not None:
            idx = self.view_tabs.indexOf(self.sens_curve_canvas)
            if idx >= 0:
                self.view_tabs.removeTab(idx)
            self.sens_curve_canvas.deleteLater()
            self.sens_curve_canvas = None
        if self.sens_canvas is None:
            self.sens_canvas = SweepResultView(SweepCanvas(self, nav=False), self)
            # Double-click a bar to open that parameter's FS-vs-value curve (tornado
            # only; enabled per-render below).
            self.sens_canvas.picked.connect(self._on_tornado_pick)
        self._file_view(self.sens_canvas,
                        self._study_mode(self.doc.results.get("sensitivity")),
                        "Sensitivity")
        # Click-through is a tornado affordance; disable it for the other plots.
        bundle = self.doc.results.get("sensitivity") or {}
        tornado_like = bundle.get("plot_type", "tornado") == "tornado"
        self.sens_canvas.set_pick_enabled(tornado_like)
        self._rerender_sensitivity()

    def _rerender_sensitivity(self):
        bundle = self.doc.results.get("sensitivity")
        if not bundle or self.sens_canvas is None:
            return
        pt = bundle.get("plot_type", "tornado")
        try:
            if pt == "scaled":
                self.sens_canvas.render_scaled(
                    bundle["scaled"], scaling=bundle.get("scaling", "elasticity"))
            elif pt == "spider":
                self.sens_canvas.render_spider(bundle["sweeps"])
            elif pt == "variance":
                self.sens_canvas.render_variance(bundle["variance"])
            elif pt == "rank":
                self.sens_canvas.render_rank(bundle["rank"])
            else:
                self.sens_canvas.render_tornado(bundle["tornado"])
            self._fill_result_table(self.sens_canvas, parametric_table(bundle))
        except Exception:
            traceback.print_exc()

    def _on_tornado_pick(self, x, y, _tol):
        """Map a double-clicked tornado bar (its y row) to a parameter and show
        that parameter's FS-vs-value curve in a companion tab."""
        bundle = self.doc.results.get("sensitivity")
        if not bundle or self.sens_canvas is None:
            return
        ax = self.sens_canvas._main_axes()
        if ax is None:
            return
        labels = [t.get_text() for t in ax.get_yticklabels()]
        k = int(round(y))
        if not (0 <= k < len(labels)):
            return
        param = labels[k]
        df = bundle["sweeps"].get(param)
        if df is None:
            return
        if self.sens_curve_canvas is None:
            self.sens_curve_canvas = SweepResultView(SweepCanvas(self, nav=False),
                                                     self)
            self._file_view(self.sens_curve_canvas, self._study_mode(bundle),
                            "Sensitivity Curve")
        self.sens_curve_canvas.render_curve(df, target_fs=bundle.get("target_fs"))
        self._fill_result_table(
            self.sens_curve_canvas,
            curve_table(param, df, output=bundle.get("tornado", {}).get("output",
                                                                       "FS")))
        self.sens_curve_canvas.show_plot()
        self._select_view(self.sens_curve_canvas)

    def _clear_result_tabs(self):
        """Drop result views (e.g. on opening another file) so they don't show
        stale results from the previous project."""
        single = ("search_canvas", "solution_canvas",
                  "reliability_canvas", "reliability_hist_canvas", "sens_canvas",
                  "sens_curve_canvas", "design_canvas", "fs_time_canvas",
                  "newmark_canvas", "fem_data_canvas", "fem_results_canvas")
        # The seep canvases are per-BC dicts; flatten them in with the rest, along
        # with the transient view (frames + play bar) when present.
        canvases = [getattr(self, a) for a in single]
        canvases += list(self.seep_data_canvas.values())
        canvases += list(self.seep_solution_canvas.values())
        if self.transient_seep_view is not None:
            canvases.append(self.transient_seep_view)
        for canvas in canvases:
            if canvas is not None:
                self._drop_view(canvas)
        for a in single:
            setattr(self, a, None)
        self._last_view = {}
        # The FEM results toolbar's buttons went with its canvas; a later Run
        # menu update must not reach the deleted widgets.
        self.fem_details_btn = None
        self.fem_continue_btn = None
        self.seep_data_canvas = {}
        self.seep_solution_canvas = {}
        self.transient_seep_view = None
        # Removing tabs may not fire currentChanged if Inputs was already active,
        # so point the Display dock at whatever tab remains current.
        self._show_display_for_tab(self.view_tabs.currentWidget())

    def _on_view_tab_changed(self, index):
        w = self.view_tabs.widget(index)
        if w is not None and self._view_meta.get(w, (None,))[0] in (None, self._mode):
            self._last_view[self._mode] = w
        if hasattr(w, "ensure_fitted"):
            w.ensure_fitted()
        self._show_display_for_tab(w)

    # --- views by mode (1137a) ----------------------------------------------
    def _view_label(self, mode, view):
        return f"{MODE_TAB_PREFIX[mode]} · {view}"

    def _add_view(self, widget, mode, view, index=None):
        """Add ``widget`` to the view tabs as ``mode``'s view ``view``: named
        "<mode> · <view>" and shown only while that mode is in force."""
        label = self._view_label(mode, view)
        if index is None:
            i = self.view_tabs.addTab(widget, label)
        else:
            i = self.view_tabs.insertTab(index, widget, label)
        self._view_meta[widget] = (mode, view)
        self.view_tabs.setTabVisible(i, mode == self._mode)
        return i

    def _file_view(self, widget, mode, view):
        """Name ``widget`` ``mode``'s view ``view``, adding it to the tabs if it is
        not there yet: a Parametric study's result belongs to the mode it ran in,
        and the view it reuses moves to that mode."""
        i = self.view_tabs.indexOf(widget)
        if i < 0:
            return self._add_view(widget, mode, view)
        self._view_meta[widget] = (mode, view)
        self.view_tabs.setTabText(i, self._view_label(mode, view))
        self.view_tabs.setTabVisible(i, mode == self._mode)
        return i

    def _forget_view(self, widget):
        self._view_meta.pop(widget, None)
        for mode, w in list(self._last_view.items()):
            if w is widget:
                del self._last_view[mode]

    def _drop_view(self, widget):
        """Take a view out of the tabs, with its Display panel."""
        self._stop_flow_trace(widget)
        self._forget_view(widget)
        idx = self.view_tabs.indexOf(widget)
        if idx >= 0:
            self.view_tabs.removeTab(idx)
        panel = self._display_panels.pop(widget, None)
        if panel is not None:
            self.display_stack.removeWidget(panel)
            panel.deleteLater()
        widget.deleteLater()

    def _select_view(self, widget):
        """Show ``widget``, a view a run or a study just drew, if its mode is in
        force. A run that ends after the user moved to another mode does not pull
        them back: the view is remembered as its own mode's, shown when that mode
        is chosen again."""
        if widget is None:
            return
        mode = self._view_meta.get(widget, (None,))[0]
        if mode is None or mode == self._mode:
            self.view_tabs.setCurrentWidget(widget)
        else:
            self._last_view[mode] = widget

    def show_view_in_its_mode(self, widget):
        """Show ``widget``, switching to its mode first: for a result asked for
        from outside the mode in force (the assistant's runs), which the user is
        waiting to see."""
        mode = self._view_meta.get(widget, (None,))[0]
        if mode is not None and mode != self._mode:
            self.set_mode_index([m for _l, m in MODES].index(mode))
        self.view_tabs.setCurrentWidget(widget)

    def _apply_mode_to_views(self):
        """Show the views of the mode in force and hide the rest, name the Inputs
        view for the mode, and land on the view last chosen in this mode (its
        Inputs view the first time)."""
        mode = self._mode
        self.view_tabs.setTabText(self.view_tabs.indexOf(self.canvas),
                                  self._view_label(mode, "Inputs"))
        target = self._last_view.get(mode)
        if target is None or self.view_tabs.indexOf(target) < 0:
            target = self.canvas
        # The view to land on is made current first, so hiding the others never
        # hides the current tab and lets Qt pick a neighbor of its own.
        self.view_tabs.setTabVisible(self.view_tabs.indexOf(target), True)
        self.view_tabs.setCurrentWidget(target)
        for i in range(self.view_tabs.count()):
            m = self._view_meta.get(self.view_tabs.widget(i), (None,))[0]
            self.view_tabs.setTabVisible(i, m is None or m == mode)
        self._show_display_for_tab(self.view_tabs.currentWidget())

    def _study_mode(self, bundle):
        """The mode a Parametric study's result belongs to: the one it ran in,
        which the result carries (the Parametric dialog's run records it, and the
        assistant's factor of safety vs time names its engine)."""
        mode = (bundle or {}).get("app_mode")
        return mode if mode in MODE_TAB_PREFIX else self._sens_mode

    def _mesh_view_index(self):
        """Where a Mesh view goes: after the Inputs view and the Mesh views there."""
        i = 1
        while (i < self.view_tabs.count() and self._view_meta.get(
                self.view_tabs.widget(i), (None, ""))[1].startswith("Mesh")):
            i += 1
        return i

    def _sync_mesh_views(self):
        """Seep · Mesh (and Seep · Mesh 2 on a model with a second boundary set) and
        FEM · Mesh follow the model: present while it has a mesh, drawn from its
        current inputs and redrawn after every change (each view builds and draws
        only when it is shown), and gone with the mesh."""
        sd = self.doc.slope_data if self.doc.is_open else None
        mesh = sd.get("mesh") if sd is not None else None
        sets = [] if mesh is None else (
            [1, 2] if sd.get("has_seepage_bc2") else [1])
        for bc in list(self.seep_data_canvas):
            if bc not in sets:
                self._drop_view(self.seep_data_canvas.pop(bc))
        for bc in sets:
            self._show_seep_data(None, bc)
        if mesh is None:
            if self.fem_data_canvas is not None:
                self._drop_view(self.fem_data_canvas)
                self.fem_data_canvas = None
        else:
            self._show_fem_data(None)

    def _show_display_for_tab(self, widget):
        """Point the Display dock at the active view's options panel (or a
        placeholder when the view has none)."""
        panel = self._display_panels.get(widget)
        self.display_stack.setCurrentWidget(panel or self._display_placeholder)

    # --- save ------------------------------------------------------------
    def save(self):
        if not self.doc.path:
            return self.save_as()
        # Heads-up: saving in place onto an older-format file that now uses a
        # v11-only feature (e.g. a van Genuchten material) will upgrade the file to
        # the current template format. Use the engine's own predicate so the dialog
        # appears exactly when the upgrade will happen.
        try:
            from xslope.fileio import _inplace_save_would_drop
            if _inplace_save_would_drop(self.doc.path,
                                        self.doc.slope_data.get("materials", [])):
                QMessageBox.information(
                    self, "File will be upgraded",
                    f"“{os.path.basename(self.doc.path)}” was created in an "
                    "older template version that lacks columns this model now uses "
                    "(e.g. van Genuchten unsaturated parameters). Saving will upgrade "
                    "it to the current template format.")
        except Exception:
            pass
        try:
            self.doc.save(template=None)   # edit in place, preserve formatting
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Save failed", str(exc))
            return
        self._sync_sidecars(os.path.splitext(self.doc.path)[0])
        self.statusBar().showMessage(f"Saved {os.path.basename(self.doc.path)}")

    def _sync_sidecars(self, stem):
        """Make the mesh / seep / FEM sidecars next to the saved .xlsx match the
        in-memory project. (Re)write those whose artifact is present (so Save As
        carries them to the new name), and DELETE those whose artifact was
        invalidated — e.g. a geometry edit cleared the mesh and solutions. Without
        this, a stale ``{stem}_mesh.json`` / ``_seep.csv`` / ``_fem_*.csv`` would be
        auto-loaded on the next Open and silently mismatch the edited inputs.
        Best-effort: a failure on one sidecar is logged, not fatal."""
        sd = self.doc.slope_data
        results = self.doc.results

        def remove(path):
            try:
                if os.path.exists(path):
                    os.remove(path)
            except Exception:
                traceback.print_exc()

        # Mesh ({stem}_mesh.json), auto-loaded by load_slope_data.
        mesh = sd.get("mesh")
        if mesh is not None:
            try:
                from xslope.mesh import export_mesh_to_json
                export_mesh_to_json(mesh, f"{stem}_mesh.json")
            except Exception:
                traceback.print_exc()
        else:
            remove(f"{stem}_mesh.json")

        # Seepage solutions, per BC set ({stem}_seep.csv / _seep2.csv).
        seep = results.get("seep_solutions", {})
        for bc, suffix, key in ((1, "_seep.csv", "seep_u"), (2, "_seep2.csv", "seep_u2")):
            path = stem + suffix
            bundle = seep.get(bc)
            imported = sd.get(key)
            if bundle:
                try:
                    from xslope.seep import export_seep_solution
                    export_seep_solution(bundle["seep_data"], bundle["solution"], path)
                except Exception:
                    traceback.print_exc()
            elif mesh is not None and imported is not None and len(imported):
                # A pore-pressure field xslope did not solve for -- lifted out of a solved
                # SEEP/W analysis by the GeoStudio importer. There is no solver bundle
                # behind it, and deleting the file on that basis would silently strip the
                # water out of the model: it would reload dry, with every material still
                # asking for a seepage solution that no longer existed.
                try:
                    from xslope.seep import export_seep_u
                    from xslope.units import require_gamma_water
                    export_seep_u(mesh["nodes"], imported, path,
                                  require_gamma_water(sd, "seep-field re-export"))
                except Exception:
                    traceback.print_exc()
            else:
                remove(path)

        # Transient seepage frames ({stem}_tseep.csv + _tseep_meta.json). Written when
        # a transient run is present (so Save As carries it), removed otherwise.
        tview = results.get("transient_seep")
        if tview:
            try:
                from xslope.seep import export_transient_solution
                export_transient_solution(
                    tview["seep_data"], tview["transient"], stem,
                    input_file=self.doc.path,
                    mesh_file=f"{os.path.basename(stem)}_mesh.json")
            except Exception:
                traceback.print_exc()
        else:
            remove(f"{stem}_tseep.csv")
            remove(f"{stem}_tseep_meta.json")

        # FEM solution ({stem}_fem_nodes.csv / _fem_elements.csv / _fem_meta.json).
        fem = results.get("fem_solution")
        if fem:
            try:
                from xslope.fem import export_fem_solution
                export_fem_solution(fem["fem_data"], fem["solution"], stem,
                                    meta=self._fem_meta(fem),
                                    failure_solution=fem.get("failure_solution"))
            except Exception:
                traceback.print_exc()
        else:
            for suffix in FEM_SOLUTION_SIDECARS:
                remove(f"{stem}{suffix}")

    def save_as(self):
        start = self.doc.path or (self._recent[0] if self._recent else "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Save As", start, "Excel files (*.xlsx)")
        if not path:
            return
        if not path.lower().endswith(".xlsx"):
            path += ".xlsx"
        try:
            self.doc.save(path=path, template=str(TEMPLATE))  # fresh file from template
        except Exception as exc:
            traceback.print_exc()
            QMessageBox.critical(self, "Save failed", str(exc))
            return
        self._sync_sidecars(os.path.splitext(path)[0])
        self._add_recent(path)
        self._update_title()
        self.statusBar().showMessage(f"Saved {os.path.basename(path)}")

    # --- misc ------------------------------------------------------------
    def _update_title(self):
        if self.doc.is_open:
            name = os.path.basename(self.doc.path) if self.doc.path else "untitled"
            star = "*" if self.doc.dirty else ""
            self.setWindowTitle(f"{name}{star} — {APP_NAME}")
        else:
            self.setWindowTitle(APP_NAME)

    def _about(self):
        from xslope import __version__
        QMessageBox.about(
            self, f"About {APP_NAME}",
            f"<b>{APP_NAME}</b> {__version__}<br>Desktop GUI for the xslope "
            f"slope-stability engine.<br><br>Open an Excel input file to view its "
            f"geometry and inputs.")

    # --- documentation and welcome ---------------------------------------
    def open_documentation(self):
        """Help → Documentation — the documentation root, in the browser."""
        from PySide6.QtCore import QUrl
        from PySide6.QtGui import QDesktopServices

        return QDesktopServices.openUrl(QUrl(links.DOCS_URL))

    def report_problem(self):
        """Help → Report a Problem… — GitHub's bug-report form, in the browser,
        with this copy's version and platform already entered."""
        from PySide6.QtCore import QUrl
        from PySide6.QtGui import QDesktopServices
        from xslope import __version__

        return QDesktopServices.openUrl(
            QUrl(links.bug_report_url(__version__, studio_platform_label())))

    def show_welcome(self):
        """Help → Welcome, and the first launch (opened from ``studio.app``).

        Modal: it is a page of text with links on it, and the window behind it has
        nothing on it yet the first time this runs.
        """
        dlg = WelcomeDialog(self, settings=self.settings)
        return dlg.exec()

    # --- updates ---------------------------------------------------------
    def _check_updates(self):
        """Help → Check for Updates… — always answers with one dialog."""
        self.updates.check_manual()

    def check_updates_at_startup(self):
        """The silent once-a-day check. Called by app.py after the window is up
        (never from ``__init__``, so tests and embedded uses stay offline)."""
        return self.updates.check_at_startup()

    def stop_threads(self):
        """Bring every background thread down, and wait for it.

        Called from :meth:`closeEvent` and from the application's ``aboutToQuit``,
        because closing the window is not the only way the app ends. On macOS,
        Quit (Cmd-Q) ends ``exec()`` without ever sending the window a close
        event, and the window is then destroyed by PySide's own teardown at
        interpreter shutdown — with the mesh thread still in its event loop.
        ``QThread``'s destructor calls ``qFatal`` on a thread that is still
        running, so that exit aborts the process: the "python quit unexpectedly"
        report a user gets after quitting normally.

        Idempotent, so the two paths can both run it (a window closed with Cmd-W
        and then quit, say) and the second call finds nothing left to stop. Some
        runs can be canceled only between solves, so one may still be going after
        its wait; the second call doesn't wait for it again, and ``app.main`` ends
        the process around it (:meth:`threads_running`).
        """
        # The assistant's turn: a reply still on its way is abandoned, not waited
        # out (quitting during one aborted the process, 2026-11-04).
        assistant = getattr(self, "assistant", None)
        if assistant is not None:
            assistant.stop()
        self._stop_thread(self._runner, 5000)
        self._stop_thread(self._seep_runner, 10000)   # a transient stops at the next step
        self._stop_thread(self._fem_runner, 15000)    # stops at the next iteration
        self._stop_thread(self._sens_runner, 15000)   # stops at the next point
        self._stop_thread(self._rel_runner, 15000)    # stops at the next sample
        # The report stops at the next figure. The wait is long enough to outlast a
        # Word finish, which is never cut short: the document Word is holding is the
        # user's report.
        self._stop_thread(self._report_runner, 90000)
        self._stop_thread(self._update_dl_runner, 5000)   # a part-downloaded installer
        # The persistent mesh thread (lets an in-flight build finish first).
        self._stop_thread(self._mesh_thread, 10000)

    def _stop_thread(self, thread, wait_ms):
        """Tell ``thread`` to stop and wait up to ``wait_ms`` for it to end, once: one
        that outlasted the wait isn't waited for again."""
        if thread is None or not thread.isRunning() or thread in self._outlasted:
            return
        getattr(thread, "cancel", thread.quit)()
        if thread.wait(300):
            return
        # The window can't answer until the wait is over, so it says why first.
        self.statusBar().showMessage("Closing Studio and stopping the run…")
        QApplication.processEvents(QEventLoop.ExcludeUserInputEvents)
        if not thread.wait(wait_ms):
            self._outlasted.append(thread)

    def threads_running(self):
        """The threads of this window that are still going. Destroying the window
        around one aborts the process."""
        return [t for t in self.findChildren(QThread) if t.isRunning()]

    def closeEvent(self, event):
        self.stop_threads()
        if self.doc.is_open and self.doc.dirty:
            box = QMessageBox(self)
            box.setIcon(QMessageBox.Question)
            box.setWindowTitle("Unsaved changes")
            box.setText("Save changes before closing?")
            save_btn = box.addButton(QMessageBox.Save)
            discard_btn = box.addButton(QMessageBox.Discard)
            cancel_btn = box.addButton(QMessageBox.Cancel)
            box.setDefaultButton(save_btn)
            box.exec()
            # Compare the actual clicked button by identity — the StandardButton
            # return value is unreliable for Discard ("Don't Save") on macOS.
            clicked = box.clickedButton()
            if clicked is cancel_btn or clicked is None:
                event.ignore()
                return
            if clicked is save_btn:
                self.save()
                if self.doc.dirty:        # save failed or was cancelled
                    event.ignore()
                    return
            # discard_btn → fall through and close without saving
        sys.stdout = sys.__stdout__
        sys.stderr = sys.__stderr__
        super().closeEvent(event)
