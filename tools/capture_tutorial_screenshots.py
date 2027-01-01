"""Studio dialog captures for the tutorial pages, headlessly (offscreen Qt).

Same practice as ``tools/capture_studio_screenshots.py``, which captures the
dialogs the Studio reference pages embed: build the real Studio widget, ``.show()``
it under the ``offscreen`` QPA platform, let the layout settle, then
``QWidget.grab()`` it to a PNG. Nothing here touches a live display.

The difference is the subject. The reference pages photograph a dialog to show what
the dialog *is*, and pick whichever sample makes its controls render live. A
tutorial photographs a dialog to show the reader **their own model at a named point
in the build**, so every shot here runs on that tutorial's model and in the state
the step before it leaves behind — the materials editor with this problem's one
material in it, the Run LEM dialog before the circles exist and after.

Full main-window captures are the owner's and are not attempted here; the tutorial
carries a generated placeholder for each (see ``tools/make_tutorial_figures.py``).

Run:  python3 tools/capture_tutorial_screenshots.py lem01     # by name (substring)
      python3 tools/capture_tutorial_screenshots.py --all     # every shot
      python3 tools/capture_tutorial_screenshots.py w1        # a recorded session
      python3 tools/capture_tutorial_screenshots.py w1 --dry-run   # no API call

**A bare run writes nothing.** Every shot is regenerated from live Qt, so a sweep
rewrites every committed PNG whether or not it changed -- which is a diff nobody
asked for on top of whichever figure was meant. With no shot name on the command
line the script prints its usage and the shot list and exits; ``--all`` is the
explicit way to sweep. ``--dry-run`` gates the W-1 provider calls only, so it is
no protection here.

The W-1 entries are not dialog captures but recorded assistant conversations, each
of which makes a real (billed) provider call; they run only when named, never in an
argument-less sweep. See ``tools/assistant_sessions.py``.

Exits 0 with a note if PySide6 is not installed (engine-only install — no Studio
layer to capture), mirroring the Studio capture pipeline.
"""

from __future__ import annotations

import contextlib
import io
import os
import sys
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

import matplotlib
matplotlib.use("Agg")

# Studio's machine-wide settings store (recent files, editor toggles, the
# assistant's provider) is replaced by a scratch ini for every capture that builds
# a window or opens a file: a screenshot run must never edit the settings of
# whoever runs it. main() runs the whole sweep inside one redirection, and every
# function that builds a MainWindow carries its own, so calling one directly is
# just as safe. See tools/studio_settings.py.
from tools import studio_settings                     # noqa: E402

try:
    from PySide6.QtWidgets import QApplication, QMessageBox
except Exception:                       # engine-only install — no studio layer
    print("capture_tutorial_screenshots: PySide6 not installed — skipped.")
    sys.exit(0)

OUT_DIR = os.path.join(REPO_ROOT, "docs", "tutorials", "images")
LEM01 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_simple_embankment.xlsx")

_app = QApplication.instance() or QApplication([])
# Modal dialogs must never block a headless run.
QMessageBox.warning = staticmethod(lambda *a, **k: QMessageBox.Ok)
QMessageBox.information = staticmethod(lambda *a, **k: QMessageBox.Ok)
QMessageBox.critical = staticmethod(lambda *a, **k: QMessageBox.Ok)


def _settle(cycles=12):
    """Pump the event loop so deferred layout + the canvas's debounced render fire."""
    for _ in range(cycles):
        _app.processEvents()
        time.sleep(0.02)


def _grab(dlg, name, settle=True):
    dlg.show()
    if settle:
        _settle()
    out = os.path.join(OUT_DIR, name)
    dlg.grab().save(out)
    dlg.close()
    print("-> %s" % name)
    return out


def _as_in_the_window(dlg):
    """Give a Run dialog's model checks the buttons they have when the main window
    opens it: the ones that open an input editor."""
    dlg.preflight.connect_model(lambda place: False, lambda label, change: False)
    dlg.resize(dlg.sizeHint())
    return dlg


#: The circles editor's width in the tutorial shots: wide enough for every column
#: of the table (Xo to R) beside a preview that shows the section.
CIRCLES_SHOT_WIDTH = 1180


def _circles_sized(dlg):
    """The circles editor at a page-friendly width and the height its own content
    asks for (its size hint: the table, the buttons and the whole Search window),
    no taller (Norm): a taller dialog only gives the preview blank space above and
    below the section. Resized once shown: showing it sizes it for the screen it
    is on (the offscreen 800 x 800)."""
    dlg.show()
    _settle()
    dlg.resize(CIRCLES_SHOT_WIDTH,
               max(dlg.sizeHint().height(), dlg.minimumSizeHint().height()))
    _settle()
    # The preview re-fits a resize on a debounce timer; drawn now, as
    # _size_preview does.
    dlg._preview.refresh_now()
    _settle()
    dlg._preview.canvas._render_current()
    _settle()
    return dlg


def _build_mesh_dialog(defaults):
    """Open Build mesh the way ``MainWindow._build_mesh`` opens it.

    ``MainWindow._file_defaults("mesh")`` seeds ``target_size`` only from a size
    the FILE declares, and a declared size is what turns auto-sizing off. So an
    auto-sized run reaches the dialog with no target size at all and its grayed
    box shows the dialog's own 1.000 — the auto size is computed by the build,
    after the dialog closes, and never appears in the box. Passing a computed
    size in here photographed a state the model cannot produce, which is why the
    key is dropped whenever auto-sizing is on.
    """
    from studio.dialogs import BuildMeshDialog

    d = dict(defaults)
    if d.get("auto_size", True):
        d.pop("target_size", None)
    dlg = BuildMeshDialog(defaults=d)
    dlg.resize(dlg.sizeHint())
    return dlg


def _list_view(dlg, width):
    """Put a two-view line editor in its LIST view and size it to the whole form.

    The view is set explicitly because the editor opens on the last one USED (a
    session setting), and the height is measured off the form rather than guessed:
    the shot's subject is the groups, and the last of them must not fall below the
    scroll when a group is added.
    """
    dlg.set_view_mode("list")
    dlg.resize(width, dlg.height())
    dlg.show()
    _settle()
    scroll = dlg._list_view._form_scroll
    chrome = dlg.height() - scroll.viewport().height()
    dlg.resize(width, scroll.widget().sizeHint().height() + chrome)
    _settle()
    return dlg


def _mat_table(dlg, through="u"):
    """Put the materials editor in its TABLE view, wide enough to reach ``through``
    and tall enough for every row.

    Both dimensions are measured off the built table rather than guessed. The width
    is taken to the right edge of the column named ``through`` — the last one the
    tutorial's own material rows fill — because a shot cut off at ``c`` photographs
    a table whose pore-pressure column the reader is being told to set. The height
    is the rows' own, so the last material never falls below the scroll.

    The view is set explicitly for the reason ``_list_view`` documents: the editor
    opens on the last one used.
    """
    from studio.editors import MaterialsEditor

    dlg._set_mode("table")
    dlg.show()
    _settle()
    tbl = dlg._table.table
    hh = tbl.horizontalHeader()
    col = [f.key for f in MaterialsEditor.FIELDS].index(through)
    rows = sum(tbl.rowHeight(r) for r in range(tbl.rowCount()))
    # Until the size stops changing: the first resize takes the slack out of the
    # layout's stretches, and the chrome measured against a roomy dialog is larger
    # than the chrome of the tight one it produces. The later passes measure the
    # tight one (the first editor a run opens can need a third).
    for _ in range(4):
        w = (hh.sectionPosition(col) + hh.sectionSize(col)
             + (dlg.width() - tbl.viewport().width()))
        size = (w, rows + (dlg.height() - tbl.viewport().height()))
        if (dlg.width(), dlg.height()) == size:
            break
        dlg.resize(*size)
        _settle()
    return dlg


def _fit_material_form(dlg, width, height):
    """Size a materials editor in its LIST view so the whole form shows.

    ``height`` is the floor: the plots beside the form need room of their own. The
    form itself is measured, not guessed: which groups it carries follows the
    usage toggles and the material's options, and a fixed height that is too
    short cuts the form off mid-field at the scroll.
    """
    from PySide6.QtWidgets import QGroupBox, QScrollArea

    dlg.resize(width, height)
    dlg.show()
    _settle()
    scroll = next(sa for sa in dlg._list_view.findChildren(QScrollArea)
                  if sa.widget() is not None
                  and any(g.title() == "Identity"
                          for g in sa.widget().findChildren(QGroupBox)))
    for _ in range(4):
        need = scroll.widget().sizeHint().height() - scroll.viewport().height()
        if need <= 0:
            break
        dlg.resize(width, dlg.height() + need)
        _settle()
    return dlg


def _line_table(dlg, through):
    """Put a two-view line editor in its TABLE view, sized to reach ``through``.

    The line editors' own default is the LIST view and the last view used is a
    session setting, so the mode is set explicitly — the same reason ``_mat_table``
    gives. Width and height are measured off the built table for the same reason
    too: a reinforcement table cut off before its last column photographs a row
    whose columns the page is telling the reader to fill.
    """
    dlg._set_mode("table")
    dlg.show()
    _settle()
    tbl = dlg._table.table
    hh = tbl.horizontalHeader()
    keys = [f.key for f in dlg._fields]
    col = keys.index(through)
    rows = sum(tbl.rowHeight(r) for r in range(tbl.rowCount()))
    want = rows + tbl.horizontalHeader().height()
    # Height is grown by the measured deficit rather than computed once: the table
    # shares a splitter with the section preview, so a taller dialog does not hand
    # the table all of the extra — and a table one row short photographs a file
    # whose last line the reader cannot see.
    from PySide6.QtWidgets import QSplitter

    for _ in range(4):
        w = (hh.sectionPosition(col) + hh.sectionSize(col)
             + (dlg.width() - tbl.viewport().width()))
        deficit = max(0, want - tbl.viewport().height())
        dlg.resize(w, dlg.height() + deficit)
        # The splitter keeps its own proportions through a resize, so the extra
        # height lands on the preview unless the table's pane is asked for it.
        for sp in dlg.findChildren(QSplitter):
            sizes = sp.sizes()
            if len(sizes) == 2 and sp.isAncestorOf(tbl) and deficit:
                sp.setSizes([sizes[0] + deficit, max(1, sizes[1])])
        _settle()
    # The table's pane keeps what its rows need and no more: rows grown past it
    # (the loop above overshoots when the deficit is measured before the pane has
    # settled) would leave the preview, which carries its own toolbar row, a strip
    # in which the section draws small. What is spare goes to the preview, and the
    # preview gets at least LINE_TABLE_PREVIEW_PX.
    for sp in dlg.findChildren(QSplitter):
        sizes = sp.sizes()
        if len(sizes) == 2 and sp.isAncestorOf(tbl):
            spare = max(0, tbl.viewport().height() - want)
            if spare:
                sp.setSizes([sizes[0] - spare, sizes[1] + spare])
                _settle()
            short = LINE_TABLE_PREVIEW_PX - sp.sizes()[1]
            if short > 0:
                _grow_preview(dlg, short)
    return dlg


#: The least height a line editor's section preview (its toolbar row, plot and
#: caption) is photographed at under the table: the section's own height in it is
#: what the reader reads the lines against.
LINE_TABLE_PREVIEW_PX = 360


def _grow_preview(dlg, extra):
    """Give a line editor's section preview ``extra`` pixels more height.

    ``_line_table`` sizes the dialog to the TABLE, and the preview under it keeps
    whatever height is left — on a short, wide section that is a strip in which
    the section fits by its height and draws small. The table's rows are kept;
    the extra goes to the preview pane, and the canvas refits to it.
    """
    from PySide6.QtWidgets import QSplitter

    tbl = dlg._table.table
    dlg.resize(dlg.width(), dlg.height() + extra)
    for sp in dlg.findChildren(QSplitter):
        sizes = sp.sizes()
        if len(sizes) == 2 and sp.isAncestorOf(tbl):
            sp.setSizes([sizes[0], sizes[1] + extra])
    _settle()
    canvas = getattr(dlg, "_preview", None) or getattr(dlg, "_canvas", None)
    if canvas is not None and hasattr(canvas, "fit"):
        canvas.fit()
        _settle()
    return dlg


@contextlib.contextmanager
def _app_defaults():
    """Run a capture against the app's OWN defaults, not this machine's stored ones.

    The usage toggles above an editor's table — LEM / FEM / Seepage / Reliability —
    decide WHICH COLUMNS the table view shows, and each is remembered in QSettings
    the moment anyone clicks it. A capture that simply opened the editor would
    therefore photograph whatever the person running the producer last had ticked,
    and the material rows a tutorial teaches would gain or lose columns between one
    machine and the next. Every ``editor_toggles`` key is removed for the length of
    the run — each dialog then falls back to the default coded beside it — and the
    machine's own settings are put back afterwards, whatever happens.
    """
    from PySide6.QtCore import QSettings

    settings = QSettings("XSlope", "XSlope Studio")
    settings.beginGroup("editor_toggles")
    stashed = {k: settings.value(k) for k in settings.allKeys()}
    for key in stashed:
        settings.remove(key)
    settings.endGroup()
    settings.sync()
    try:
        yield
    finally:
        settings.beginGroup("editor_toggles")
        for key, value in stashed.items():
            settings.setValue(key, value)
        settings.endGroup()
        settings.sync()


def _load(path):
    from xslope.fileio import load_slope_data
    with contextlib.redirect_stdout(io.StringIO()):
        return load_slope_data(path)


# --------------------------------------------------------------------------- #
# LEM-1 — Simple Embankment
# --------------------------------------------------------------------------- #
def lem01_materials():
    """The materials editor, **list view**, on this problem's one material.

    List view rather than the table it opens on: with a single material the table
    is one row of a very wide sheet, while the list view puts the strength envelope
    beside the numbers — and on a φ = 0 material that plot is a horizontal line at
    τ = c, which is the point the tutorial's step is making.
    """
    from studio.editors import MaterialsEditor

    # A material added in Studio opens with t_cut = 0; the completed workbook leaves
    # the cell blank.
    d = _load(LEM01)
    d["materials"] = [dict(m, t_cut=0.0) for m in d["materials"]]
    dlg = _lem_only(MaterialsEditor().build(d, None))
    dlg._set_mode("list")
    return _grab(_fit_material_form(dlg, 1180, 720), "lem01_studio_materials.png")


#: LEM-1's ground surface, the points the Studio step clicks.
LEM01_POINTS = [(0.0, 0.0), (20.0, 20.0), (60.0, 20.0)]


def _grid_on(dlg, step):
    """Tick **Grid** on the editor's preview toolbar and pick ``step``, as the
    page's step tells the reader to."""
    bar = dlg._vertex_edit.bar
    bar.snap_grid.setChecked(True)
    next(a for a in bar._step_actions if float(a.text()) == float(step)).trigger()
    _settle()


def _preview_wheel(dlg, x, y, notches):
    """Scroll the wheel ``notches`` notches (positive zooms in) over the preview,
    with the pointer at model point (x, y)."""
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QWheelEvent
    canvas = dlg._preview.canvas
    vp = canvas.view.viewport()
    p = canvas.data_to_viewport(x, y)
    for _ in range(notches):
        _app.sendEvent(vp, QWheelEvent(QPointF(p), QPointF(vp.mapToGlobal(p)),
                                       QPoint(0, 0), QPoint(0, 120), Qt.NoButton,
                                       Qt.NoModifier, Qt.NoScrollPhase, False))
        _settle(30)


def lem01_profile():
    """The profile-lines editor midway through LEM-1's Studio step, on a model
    with no geometry yet: Max depth 0, the view set with View… to x -10 to 70 from
    y -10, Grid on at step 10, **Add line** pressed, the toe
    and the crest break clicked (each a few pixels off, as a hand lands), and the
    pointer resting near the back of the crest with the rubber band to it."""
    from PySide6.QtWidgets import QPushButton
    from studio.editors import ProfileEditor

    d = _load(LEM01)
    d["profile_lines"] = []
    d["circles"] = []
    d["circular"] = False
    dlg = ProfileEditor().build(d, None)
    dlg.show()
    _settle()
    dlg.resize(1180, 720)
    for _ in range(100):
        _settle(2)
        if dlg._preview.canvas.scene_transform() is not None:
            break
    _settle(20)
    dlg._preview.set_view_range(-10.0, 70.0, -10.0)
    _settle(20)
    ve = dlg._vertex_edit
    ve.bar.snap_grid.setChecked(True)
    next(a for a in ve.bar._step_actions if float(a.text()) == 10.0).trigger()
    _settle()
    next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line").click()
    _settle()
    for (x, y), (dx, dy) in zip(LEM01_POINTS[:2], [(3, -2), (-3, 2)]):
        _preview_mouse(dlg, ("move", "press", "release"), x, y, dx, dy)
    _preview_mouse(dlg, ("move",), *LEM01_POINTS[2], 2, 3)
    _settle(30)
    got = [(r["x"], r["y"]) for r in dlg.table.result_rows()]
    if got != LEM01_POINTS[:2]:
        raise RuntimeError("lem01_profile: the clicks wrote %s" % got)
    return _grab(dlg, "lem01_studio_profile.png")


def lem01_run_lem_no_surface():
    """Run LEM on the model as the geometry steps leave it — no failure surface yet.

    The circles are dropped from the loaded model (never from the file): the model
    checks then report the missing surface as an error, **Run** is disabled, and the
    remedy button beside the finding is the starting-circle generator the tutorial's
    next step presses.
    """
    from studio.dialogs import RunLemDialog

    d = _load(LEM01)
    d["circles"] = []
    d["circular"] = False
    dlg = RunLemDialog(defaults={}, slope_data=d)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem01_studio_run_lem_no_surface.png")


def lem01_circles():
    """The circles editor just after **Generate starting circles…** — what the
    reader audits.

    The button is *pressed* here rather than the rows being pre-loaded, because the
    summary line the step teaches the reader to read ("one candidate dropped for not
    daylighting inside the model") only exists as the answer to a press. The model
    arrives the way the geometry steps leave it — no circles — so the generator's
    table is empty and it fills it without asking, which is also the flow the page
    describes.
    """
    from studio.editors import CirclesEditor

    d = _load(LEM01)
    d["circles"] = []
    d["circular"] = False
    dlg = CirclesEditor().build(d, None)
    with contextlib.redirect_stdout(io.StringIO()):
        dlg._run_generate()
    return _grab(_circles_sized(dlg), "lem01_studio_circles.png")


def lem01_run_lem():
    """The Run LEM dialog on the complete model, filled in the way the step beside
    it dictates: Spencer, an auto search, 40 slices — and a clean model-checks
    column.

    The dialog is photographed in the state the reader's own dialog is in when
    they press **Run**, not in the state it opens in: the page's numbered list is
    read against this figure, and a capture showing the defaults would have the
    reader checking their choices against a picture of the choices not yet made.
    Surface takes no default — this model defines circles and no non-circular
    surface, so the row is the fixed label the step describes.
    """
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM01))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem01_studio_run_lem.png")


SHOTS = {
    "lem01_materials": lem01_materials,
    "lem01_profile": lem01_profile,
    "lem01_run_lem": lem01_run_lem,
    "lem01_circles": lem01_circles,
    # lem01_run_lem_no_surface retired with the preflight-remedy flow the page
    # no longer teaches.
}



@studio_settings.isolated
def lem01_canvas():
    """The main window at the end of the Studio path's step 3: geometry entered,
    no circles yet. A full-window offscreen grab — the deferred canvas render
    needs a forced synchronous kick (no real screen, no paint events), and the
    only loss vs a hand capture is the macOS title bar. The assistant dock is
    hidden (the Studio path does not use it) and the log cleared."""
    from studio.main_window import MainWindow
    win = MainWindow()
    win.resize(1600, 1000)
    win.open_path(os.path.join(REPO_ROOT, "docs/lem/files/xslope_simple_embankment.xlsx"))
    win.doc.slope_data["circles"] = []
    win._populate_inputs_tree()
    for name in ("assistant_dock", "chat_dock", "ai_dock"):
        d = getattr(win, name, None)
        if d is not None:
            d.hide()
    win.show()
    _settle()
    win.canvas.render_inputs(win.doc.slope_data)
    _settle()
    win.canvas._render_timer.stop()
    win.canvas._render_current()
    win.log.clear()
    _settle()
    pix = win.grab()
    out = os.path.join(OUT_DIR, "lem01_studio_canvas.png")
    pix.save(out)
    print("-> lem01_studio_canvas.png  (%dx%d, offscreen main window)"
          % (pix.width(), pix.height()))
    win.close()


SHOTS["lem01_canvas"] = lem01_canvas


# --------------------------------------------------------------------------- #
# Tutorial 0 — Building Models Three Ways
# --------------------------------------------------------------------------- #
@studio_settings.isolated
def t0_studio_window():
    """The whole Studio window, with both of the paths it hosts on screen at once.

    Tutorial 0's claim is that the editors and the assistant are two ways into one
    open project, so this shot keeps the Assistant dock rather than hiding it the
    way LEM-1's canvas figure does — the Inputs tree on the left, the section in the
    middle, the assistant on the right, all of one document. Same offscreen
    main-window technique as ``lem01_canvas`` (forced synchronous canvas render, no
    real screen), on LEM-1's model, so the reader recognises the section when they
    reach their first build.

    The dock's caption names the active provider and model, which it reads from the
    machine's stored settings — so an uncaptioned capture photographs whatever the
    person running it happens to have selected, which for this figure meant a model
    a reader could neither find in the list nor reach. The capture therefore pins
    the selection to the shipped default (Claude, and the first entry of the
    provider's static list) for the length of the grab and puts the machine's own
    settings back afterwards, whatever happens. The pinned model is read from the
    provider table rather than spelled here, so the figure follows the default if it
    changes.

    Pinned rather than deleted: with no model stored, the dock falls back to the
    recommendations manifest when one has been fetched into these same settings,
    which is again machine-dependent.
    """
    from PySide6.QtCore import QSettings

    from studio.ai.config import PROVIDERS
    from studio.main_window import MainWindow

    #: The settings the app itself uses — a scratch store here (studio_settings),
    #: and every write below is undone in the finally block all the same.
    settings = QSettings("XSlope", "XSlope Studio")
    pinned = {"ai/provider": "anthropic",
              "ai/model/anthropic": PROVIDERS["anthropic"]["models"][0]}
    # `None` records "this key was not set", which must be restored by REMOVING it
    # again rather than by writing an empty string.
    stashed = {k: (settings.value(k) if settings.contains(k) else None)
               for k in pinned}
    win = None
    try:
        for key, value in pinned.items():
            settings.setValue(key, value)
        settings.sync()

        win = MainWindow()
        win.resize(1600, 1000)
        win.open_path(LEM01)
        win.show()
        _settle()
        win.canvas.render_inputs(win.doc.slope_data)
        _settle()
        win.canvas._render_timer.stop()
        win.canvas._render_current()
        win.log.clear()
        _settle()
        pix = win.grab()
        out = os.path.join(OUT_DIR, "t0_studio_window.png")
        pix.save(out)
        print("-> t0_studio_window.png  (%dx%d, offscreen main window, %s)"
              % (pix.width(), pix.height(), pinned["ai/model/anthropic"]))
        return out
    finally:
        for key, value in stashed.items():
            if value is None:
                settings.remove(key)
            else:
                settings.setValue(key, value)
        settings.sync()
        if win is not None:
            win.close()


SHOTS["t0_studio_window"] = t0_studio_window


def t0_unpack_exists():
    """The package-open dialog on a destination that is ALREADY THERE.

    The two states are mutually exclusive — ``UnpackPackageDialog._refresh`` hides
    **Unpack and Open** exactly when **Open Existing** and **Extract Fresh** appear
    — so the Studio reference page's capture (a free destination) cannot illustrate
    the question this state asks, and the tutorial shows both.

    The path in the figure is the same stand-in its sibling uses, so the two read as
    one dialog in two states rather than two dialogs. Making that path *exist* is
    the whole difficulty: the dialog asks the filesystem. So the filesystem's answer
    is stubbed for the one path, rather than the dialog being driven into the state
    by hand — the visibility rule, the status line and the numbered fresh folder are
    then all the dialog's own work, which is what the tutorial's prose describes.
    The stub answers True for that path ONLY: ``_fresh_dest`` probes ``-2``, ``-3``
    … for the first free name and would not terminate against a blanket True.
    """
    from studio import dialogs
    from studio.dialogs import UnpackPackageDialog

    dest = "/Users/you/Projects/xslope_earth_dam"
    dlg = UnpackPackageDialog(dest + ".xslz")
    real_exists = dialogs.os.path.exists
    dialogs.os.path.exists = lambda p: p == dest or real_exists(p)
    try:
        dlg._refresh()
        dlg.resize(dlg.sizeHint())
        return _grab(dlg, "t0_unpack_exists.png")
    finally:
        dialogs.os.path.exists = real_exists


SHOTS["t0_unpack_exists"] = t0_unpack_exists


# --------------------------------------------------------------------------- #
# LEM-2 — Loads on the Crest
# --------------------------------------------------------------------------- #
LEM02 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_crest_surcharge.xlsx")


def lem02_dloads():
    """The distributed-loads editor holding the crest surcharge.

    The model arrives with the load already in it, because this is the state the
    Studio path's step *ends* in and the figure is what the reader checks their
    own screen against: the two points, the intensity in both, and the Direction
    the level crest makes irrelevant. The preview beside the table draws the load
    on the section, which is where a mistyped X shows up.
    """
    from studio.editors import DloadsEditor

    dlg = DloadsEditor().build(_load(LEM02), None)
    # Wide enough that the preview's toolbar shows the Snap boxes the step ticks,
    # not the folded Snap menu.
    dlg.resize(1180, 720)
    _grid_on(dlg, 5.0)
    return _grab(dlg, "lem02_studio_dloads.png")


def lem02_lloads():
    """The line-loads editor with the surcharge re-stated as a single force.

    Built on the model with its distributed load REMOVED, since the page's line
    load replaces the surcharge rather than joining it — the preview would
    otherwise draw a section carrying twice the force the step describes.
    """
    from studio.editors import LineLoadsEditor

    d = _load(LEM02)
    d["dloads"], d["dload_dirs"] = [], []
    d["line_loads"] = [{"x": 30.0, "y": 20.0, "P": 7500.0, "angle": -90.0,
                        "label": "footing"}]
    dlg = LineLoadsEditor().build(d, None)
    dlg.resize(1000, 620)
    _grid_on(dlg, 5.0)
    return _grab(dlg, "lem02_studio_lloads.png")


def lem02_parametric():
    """The Parametric dialog in **Design** mode, set up for the page's sweep.

    Every control is driven the way a reader drives it rather than pre-filled:
    the mode is chosen, then the material and the property, and only then the
    bounds — because the dialog seeds From/To from the property the picker lands
    on, and a dialog whose fields were written before its parameter was picked
    photographs a range the reader could not have got to. The **Sweeping** echo
    reads the picked parameter for the same reason: it is the picker's answer,
    not a caption.
    """
    from studio.dialogs import SensitivityDialog

    dlg = SensitivityDialog(defaults={"mode": "design", "method": "spencer",
                                      "num_slices": 40, "search": True},
                            slope_data=_load(LEM02))
    for combo, text in ((dlg.mode, "Design"), (dlg.material, "soil")):
        i = next(n for n in range(combo.count()) if text in combo.itemText(n))
        combo.setCurrentIndex(i)
    i = next(n for n in range(dlg.prop.count()) if dlg.prop.itemText(n) == "c")
    dlg.prop.setCurrentIndex(i)
    dlg.d_from.setValue(500.0)
    dlg.d_to.setValue(1200.0)
    dlg.d_steps.setValue(8)
    dlg.d_target.setValue(1.5)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem02_studio_parametric.png")


# --------------------------------------------------------------------------- #
# LEM-3 — A Layered Slope
# --------------------------------------------------------------------------- #
LEM03 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_simple_mult_layers.xlsx")


def lem03_materials():
    """The materials editor, **table view**, on this problem's two materials.

    Table view rather than the list view LEM-1 photographs: with two materials the
    subject is the pair — the order that fixes the Mat IDs the profile lines
    reference, and one row's numbers read against the other's. The list view shows
    one material at a time, which is the wrong shape for that comparison.
    """
    from studio.editors import MaterialsEditor

    return _grab(_mat_table(_lem_only(MaterialsEditor().build(_load(LEM03), None))),
                 "lem03_studio_materials.png")


def lem03_circles():
    """The circles editor just after **Generate starting circles…** on layered ground.

    The button is pressed rather than the rows pre-loaded, for the reason LEM-1's
    shot documents: the summary line is the answer to a press. The model arrives
    with its circles dropped, the state the geometry steps leave — so what the
    table holds is the generator's own set, three circles on a two-layer section,
    and the tutorial's audit is read against it.
    """
    from studio.editors import CirclesEditor

    d = _load(LEM03)
    d["circles"] = []
    d["circular"] = False
    dlg = CirclesEditor().build(d, None)
    with contextlib.redirect_stdout(io.StringIO()):
        dlg._run_generate()
    return _grab(_circles_sized(dlg), "lem03_studio_circles.png")


SHOTS["lem03_materials"] = lem03_materials
SHOTS["lem03_circles"] = lem03_circles


# --------------------------------------------------------------------------- #
# LEM-5 — A Weak Layer, Non-Circular
# --------------------------------------------------------------------------- #
LEM05 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_noncircular.xlsx")


def lem05_generate():
    """The same editor just after **Generate from the weak zone…** is pressed.

    The table arrives empty — the state a reader who has entered no surface is in
    — so the generator fills it without asking, and the summary line under the
    button is the answer to the press rather than a caption: which zone it chose,
    the strengths it compared to choose it, and the ramp angles it built. Pressing
    the button is the whole point of the shot; pre-loading the rows would lose
    the line the page teaches the reader to read.
    """
    from studio.editors import NonCircEditor

    d = _load(LEM05)
    d["non_circ"] = []
    dlg = NonCircEditor().build(d, None)
    with contextlib.redirect_stdout(io.StringIO()):
        dlg._run_generate()
    dlg.resize(1100, 640)
    return _grab(dlg, "lem05_studio_generate.png")


def lem05_run_lem():
    """Run LEM on the finished model, filled the way the step beside it dictates.

    **Surface** is the row that differs from every earlier tutorial: this model
    defines a non-circular surface and no circles, so the selector is a fixed
    label reading *Non-circular*, the mirror of the fixed *Circular* label LEM-2's
    model produces.

    **Analysis** is *Auto search*, which is the first analysis the page runs: the
    four points the model carries are where a search starts, not what it answers.
    The page's held-surface comparisons switch the same row to *Single surface*
    and say so.
    """
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM05))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem05_studio_run_lem.png")


SHOTS["lem05_generate"] = lem05_generate
SHOTS["lem05_run_lem"] = lem05_run_lem

SHOTS["lem02_dloads"] = lem02_dloads
SHOTS["lem02_lloads"] = lem02_lloads
SHOTS["lem02_parametric"] = lem02_parametric


# --------------------------------------------------------------------------- #
# LEM-4 — Water in the Slope
# --------------------------------------------------------------------------- #
LEM04 = os.path.join(REPO_ROOT,
                     "docs/lem/files/xslope_method_slices_problem.xlsx")


def lem04_piezo():
    """The piezometric-lines editor holding the eight points, as the step leaves it.

    The model arrives with the line already in it, because this is the state the
    Studio path's step ends in: the point table on the **Line 1** tab, the empty
    **Line 2 (rapid drawdown)** tab beside it, and the preview drawing the line
    falling across the section — which is where a mistyped elevation shows up,
    as a point off the smooth descent from 80 to 40.
    """
    from studio.editors import PiezoEditor

    dlg = PiezoEditor().build(_load(LEM04), None)
    dlg.resize(1100, 640)
    return _grab(dlg, "lem04_studio_piezo.png")


SHOTS["lem04_piezo"] = lem04_piezo


# --------------------------------------------------------------------------- #
# LEM-6 — Polygon Geometry
# --------------------------------------------------------------------------- #
LEM06 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_sloping_bottom.xlsx")


def _preview_mouse(dlg, kinds, x, y, dx=0, dy=0):
    """Mouse events on an editor's preview at model point (x, y), ``dx``/``dy``
    screen pixels off it: ``kinds`` from "move", "press", "release"."""
    from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
    from PySide6.QtGui import QMouseEvent
    from PySide6.QtWidgets import QApplication
    canvas = dlg._preview.canvas
    p = canvas.data_to_viewport(x, y) + QPoint(dx, dy)
    vp = canvas.view.viewport()
    table = {"move": (QEvent.MouseMove, Qt.NoButton, Qt.NoButton),
             "press": (QEvent.MouseButtonPress, Qt.LeftButton, Qt.LeftButton),
             "release": (QEvent.MouseButtonRelease, Qt.LeftButton, Qt.NoButton)}
    for k in kinds:
        typ, button, buttons = table[k]
        QApplication.sendEvent(vp, QMouseEvent(typ, QPointF(p), QPointF(vp.mapToGlobal(p)),
                                               button, buttons, Qt.NoModifier))
        _settle()


def lem06_polygons():
    """The polygons editor midway through LEM-6's Studio step: the foundation
    drawn, Grid on at step 5, and the embankment (Material 1) being drawn by
    clicks. Three
    corners are placed, each click a few pixels off its corner as a hand lands,
    and the pointer rests near the foundation's corner (120, 0), its square
    snap marker showing, with the rubber band and the dashed closing line.

    Built on the completed model with the embankment taken out, so the foundation
    is the only polygon, as the page has it when the drawing starts.
    """
    from PySide6.QtWidgets import QComboBox, QPushButton
    from studio.editors import PolygonEditor

    sd = _load(LEM06)
    sd["polygons"] = [pg for pg in sd["polygons"] if pg["mat_id"] == 1]
    dlg = PolygonEditor().build(sd, None, select=0)
    dlg.show()
    _settle()
    dlg.resize(1400, 620)
    _settle()
    dlg._preview.refresh_now()
    _settle()
    ve = dlg._vertex_edit
    ve.bar.snap_grid.setChecked(True)
    next(a for a in ve.bar._step_actions if float(a.text()) == 5.0).trigger()
    _settle()
    next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add polygon").click()
    _settle()
    mat = next(cb for cb in dlg.findChildren(QComboBox)
               if any("embankment" in cb.itemText(i) for i in range(cb.count())))
    mat.setCurrentIndex(next(i for i in range(mat.count())
                             if "embankment" in mat.itemText(i)))
    _settle()
    for (x, y), (dx, dy) in zip([(0.0, 0.0), (40.0, 20.0), (120.0, 20.0)],
                                [(3, -2), (-3, 2), (2, 3)]):
        _preview_mouse(dlg, ("move", "press", "release"), x, y, dx, dy)
    _preview_mouse(dlg, ("move",), 120.0, 0.0, -2, -3)
    got = [(r["x"], r["y"]) for r in dlg.table.result_rows()]
    if got != [(0.0, 0.0), (40.0, 20.0), (120.0, 20.0)]:
        raise RuntimeError("lem06_polygons: the clicks wrote %s" % got)
    return _grab(dlg, "lem06_studio_polygons.png")


SHOTS["lem06_polygons"] = lem06_polygons


# --------------------------------------------------------------------------- #
# LEM-8 — A Reinforced Slope
# --------------------------------------------------------------------------- #
LEM08 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_reinforce.xlsx")




def _all_usages(dlg):
    """Tick every usage toggle except Reliability — the app's own default.

    Explicit for the same reason the paste tests pin it: toggle state persists
    per editor, so a dry page's _lem_only capture earlier in the same batch
    would otherwise leak into a wet page's shot and hide the columns its
    14-column paste needs."""
    for tag, cb in (getattr(dlg, "_toggles", None) or {}).items():
        cb.setChecked(tag != "rel")
    return dlg


def _lem_only(dlg):
    """Untick every non-LEM usage toggle so the capture shows the LEM problem.

    The owner's rule for the LEM tutorials: an LEM page's editor capture carries
    no FEM or seepage columns, and the page tells the reader to set the toggles
    to LEM alone. The toggles are real checkboxes, so unticking them is the same
    action a reader takes, and the toggle bar in the capture shows the state that
    produced it.
    """
    toggles = getattr(dlg, "_toggles", None) or {}
    for tag, cb in toggles.items():
        cb.setChecked(tag == "lem")
    return dlg

def lem08_reinforcement():
    """The reinforcement editor on the six geogrid layers, in its list view.

    The list view rather than the table, because it is the view the editor opens
    on and the one that groups a line the way the page teaches it — Identity,
    Geometry, Capacity, Anchorage, Type — beside a preview that draws the pullout
    breakpoints the capacity envelope is built from. The first line is selected,
    which is the line the page reads the envelope on: the one the critical
    surface passes beneath.
    """
    from studio.editors import ReinforcementEditor

    dlg = ReinforcementEditor().build(_load(LEM08), None)
    return _grab(_list_view(_lem_only(dlg), 1400), "lem08_studio_reinforcement.png")


SHOTS["lem08_reinforcement"] = lem08_reinforcement

def lem08_reinforcement_table():
    """The reinforcement editor's table view on the six geogrid layers — the
    view the page teaches first, because the two Problem-section blocks paste
    straight into it. LEM columns only, per the page's toggles."""
    from studio.editors import ReinforcementEditor

    dlg = ReinforcementEditor().build(_load(LEM08), None)
    _lem_only(dlg)
    # The preview stacks below the table, so the width is just the columns:
    # measured out to Spacing, the last LEM column.
    return _grab(_line_table(dlg, through="spacing"),
                 "lem08_studio_reinforcement_table.png")


SHOTS["lem08_reinforcement_table"] = lem08_reinforcement_table



# --------------------------------------------------------------------------- #
# LEM-9 — A Tieback Wall
# --------------------------------------------------------------------------- #
LEM09 = os.path.join(REPO_ROOT,
                     "docs/verification/files/rocscience/vp049.xlsx")


def lem09_reinforcement_table():
    """The reinforcement editor's table view on the two tiebacks — the view the
    page teaches first, because the two Problem-section blocks paste straight
    into it. LEM columns only, per the page's toggles."""
    from studio.editors import ReinforcementEditor

    dlg = ReinforcementEditor().build(_load(LEM09), None)
    _lem_only(dlg)
    return _grab(_line_table(dlg, through="spacing"),
                 "lem09_studio_reinforcement_table.png")


SHOTS["lem09_reinforcement_table"] = lem09_reinforcement_table


def lem09_reinforcement():
    """The reinforcement editor on the upper tieback, in its list view.

    The same editor LEM-8 photographs, on a row whose Type is ``tieback`` rather
    than blank: the shot's subject is the Type group at the bottom of the form,
    where the preset has filled Dir with ``axial`` and Appl with ``active``, and
    the Anchorage group above it, where Lp1 is 0 at the wall, Lp2 is the
    development length at the far end, and Adhesion and Delta are blank. The
    first line is selected because it is the one the page reads its capacity off.
    """
    from studio.editors import ReinforcementEditor

    dlg = ReinforcementEditor().build(_load(LEM09), None)
    return _grab(_list_view(_lem_only(dlg), 1400), "lem09_studio_reinforcement.png")


def lem09_piles_table():
    """The piles editor's table view on the soldier pile — the view the page
    teaches first: the worksheet's LEM columns, Label through Mcap, in the
    sheet's order, so the Problem-section row pastes in as one block. LEM
    columns only, per the page's toggles."""
    from studio.editors import PilesEditor

    dlg = PilesEditor().build(_load(LEM09), None)
    _lem_only(dlg)
    return _grab(_line_table(dlg, through="M_cap"),
                 "lem09_studio_piles_table.png")


SHOTS["lem09_piles_table"] = lem09_piles_table


def lem09_piles():
    """The piles editor on the soldier pile, in its list view.

    Built on LEM-9's model, so the form holds the pile the page enters — the
    vertical axis at the wall face, the shear force per foot of wall, and the
    diameter and spacing beside it — rather than an empty row.
    """
    from studio.editors import PilesEditor

    dlg = PilesEditor().build(_load(LEM09), None)
    return _grab(_list_view(_lem_only(dlg), 1400), "lem09_studio_piles.png")


SHOTS["lem09_reinforcement"] = lem09_reinforcement
SHOTS["lem09_piles"] = lem09_piles


# --------------------------------------------------------------------------- #
# Studio-path parity — a completed dialog for every build step
#
# The Excel path shows the finished worksheet under each of its steps; the Studio
# path shows the finished dialog under each of its. The shots below fill in the
# steps that carried none, and every one of them photographs the editor in the
# state its own step ends in, on that tutorial's own model.
#
# The Run LEM dialog is captured per page for the same reason: the numbered choices
# under "Running the analysis" are read against a picture of the choices MADE, so
# each page's shot carries that page's method and that page's surface row — which
# is a fixed label on a model defining one surface family and a selector on a model
# defining both.
# --------------------------------------------------------------------------- #
def _run_lem(model, name, method="spencer", analysis="auto_search"):
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": method, "analysis": analysis,
                                 "num_slices": 40},
                       slope_data=_load(model))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, name)


# --------------------------------------------------------------------------- #
# LEM-10 — Finding the Global Minimum (open-and-run: the file is the start)
# --------------------------------------------------------------------------- #
LEM10 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_mult_min_KEY.xlsx")


def lem10_run_lem():
    """The Run LEM dialog on the loaded file, in the state the first run is made
    in: Spencer, auto search, 40 slices — nothing else touched, because the
    whole point of the first run is the file exactly as downloaded."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM10))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem10_studio_run_lem.png")


def lem10_run_lem_filtered():
    """The same dialog with the surficial filter on at 5 ft — the state Part A's
    filter step tells the reader to put it in. Grid search stays unticked; that
    tool belongs to Part B."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40,
                                 "min_slip_depth": 5.0},
                       slope_data=_load(LEM10))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem10_studio_run_lem_filtered.png")


def lem10_circles():
    """The circles editor after the tutorial's one edit: the file's deep circle
    replaced by the embankment circle (16.875, 30, Depth 0) — tangent to the top
    of the foundation, the seed the second search runs from."""
    from studio.editors import CirclesEditor

    d = _load(LEM10)
    shallow = dict(d["circles"][0])
    shallow.update({"Xo": 16.875, "Yo": 30.0, "Depth": 0.0, "R": None})
    dlg = CirclesEditor().build(dict(d, circles=[shallow]), None)
    return _grab(_circles_sized(dlg), "lem10_studio_circles.png")


LEM10_JB = os.path.join(REPO_ROOT, "docs/lem/files/xslope_james_bay.xlsx")


def lem10_jb_run_lem():
    """Part B's first run: the dike's single seed, Spencer auto search with the
    surficial filter at the metric 2 m — the state the step dictates."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40, "min_slip_depth": 2.0},
                       slope_data=_load(LEM10_JB))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem10_jb_run_lem.png")


def lem10_jb_run_lem_grid():
    """Part B's second run: the same dialog with Grid search ticked."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40, "min_slip_depth": 2.0,
                                 "grid_seed": True},
                       slope_data=_load(LEM10_JB))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem10_jb_run_lem_grid.png")


SHOTS["lem10_run_lem"] = lem10_run_lem
SHOTS["lem10_run_lem_filtered"] = lem10_run_lem_filtered
SHOTS["lem10_circles"] = lem10_circles
SHOTS["lem10_jb_run_lem"] = lem10_jb_run_lem
SHOTS["lem10_jb_run_lem_grid"] = lem10_jb_run_lem_grid


def lem01_global():
    """The global-parameters form as LEM-1's first Studio step leaves it.

    The model carries the answers the step dictates — Imperial, water at 62.4, and
    the tension crack and seismic fields at 0 — so the shot is the form filled,
    which is what the reader checks their own against. The unit-weight field is the
    one Units autofills, and it is photographed holding the autofilled value rather
    than a typed one.
    """
    from studio.editors import GlobalEditor

    dlg = GlobalEditor().build(_load(LEM01), None)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem01_studio_global.png")


def lem02_run_lem():
    return _run_lem(LEM02, "lem02_studio_run_lem.png")


#: LEM-3's two profile lines as the page draws them: the ground surface, then the
#: contact, which starts at x = -30, left of the empty preview's opening view.
LEM03_LINES = [[(0.0, 0.0), (40.0, 20.0), (90.0, 20.0)], [(-30.0, 0.0), (90.0, 0.0)]]


def lem03_profile():
    """The profile-lines editor just after LEM-3's two lines are drawn, the way the
    page's steps draw them: View… on the empty preview (x -40 to 100, y min -20),
    Grid on at 10, the ground surface clicked and finished with Enter, then
    the contact clicked and finished. The contact is the line left selected, which is the one
    the paragraph beside the figure is about.
    """
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication, QPushButton

    from studio.editors import ProfileEditor

    d = _load(LEM03)
    d["profile_lines"] = []
    d["circles"] = []
    d["circular"] = False
    dlg = ProfileEditor().build(d, None)
    dlg.show()
    _settle()
    dlg.resize(1180, 720)
    for _ in range(100):
        _settle(2)
        if dlg._preview.canvas.scene_transform() is not None:
            break
    _settle(20)
    ve = dlg._vertex_edit
    # View… on the empty preview, as the page's first step sets it: x from -40 to
    # 100, y min -20 (Norm 1105a).
    dlg._preview.set_view_range(-40.0, 100.0, -20.0)
    for _ in range(20):
        _settle(10)
        if abs(dlg._preview.canvas.figure.axes[0].get_xlim()[0] + 40.0) < 1e-6:
            break
    else:
        raise RuntimeError("lem03_profile: View… did not set x from -40")
    ve.bar.snap_grid.setChecked(True)
    next(a for a in ve.bar._step_actions if float(a.text()) == 10.0).trigger()
    _settle()
    add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line")
    vp = dlg._preview.canvas.view.viewport()
    for pts in LEM03_LINES:
        add.click()
        _settle()
        for (x, y), (dx, dy) in zip(pts, [(3, -2), (-3, 2), (2, 3)]):
            _preview_mouse(dlg, ("move", "press", "release"), x, y, dx, dy)
        for typ in (QEvent.KeyPress, QEvent.KeyRelease):
            QApplication.sendEvent(vp, QKeyEvent(typ, Qt.Key_Return, Qt.NoModifier))
        # The preview redraws on a timer after a line is finished.
        _settle(60)
    rows = [(r["x"], r["y"]) for r in dlg.table.result_rows()]
    if rows != LEM03_LINES[1]:
        raise RuntimeError("lem03_profile: the selected line holds %s" % rows)
    _settle(30)
    return _grab(dlg, "lem03_studio_profile.png")


def lem03_run_lem():
    return _run_lem(LEM03, "lem03_studio_run_lem.png")


def lem04_materials():
    """The materials editor, table view, on LEM-4's three soils.

    Table view for the reason LEM-3's shot documents — the row order is what fixes
    the Mat IDs, and three rows are read against each other. This is the first
    tutorial whose materials fill BOTH unit-weight columns and set ``u`` to
    ``piezo``, so the frame runs through the ``u`` column rather than stopping at
    the strength values.
    """
    from studio.editors import MaterialsEditor

    return _grab(_mat_table(_lem_only(MaterialsEditor().build(_load(LEM04), None))),
                 "lem04_studio_materials.png")


def lem04_profile():
    """The profile-lines editor on LEM-4's three lines, the third selected: the
    state the page's steps leave, each line pasted in turn."""
    from studio.editors import ProfileEditor

    dlg = ProfileEditor().build(_load(LEM04), None, select=2)
    dlg.resize(1180, 720)
    return _grab(dlg, "lem04_studio_profile.png")


def lem04_circles():
    """The circles editor holding LEM-4's single starting circle.

    Typed rather than generated: this page's step enters one circle by hand, and
    the preview below the table is where its Depth is read — an elevation, drawn
    bottoming out below the toe.
    """
    from studio.editors import CirclesEditor

    return _grab(_circles_sized(CirclesEditor().build(_load(LEM04), None)),
                 "lem04_studio_circles.png")


def lem04_run_lem():
    return _run_lem(LEM04, "lem04_studio_run_lem.png")


def lem05_materials():
    """The materials editor, table view, on LEM-5's four soils — the seam of soft
    clay among them, told from the sand fill by its cohesion.

    The completed file carries stiffnesses the page's table leaves empty (E, ν
    and a zero t_cut, which a run with the tension cutoff off never reads). They
    are cleared here, so the shot shows the rows the reader pastes from the table,
    not the saved model's extra cells.
    """
    from studio.editors import MaterialsEditor

    d = _load(LEM05)
    d = dict(d, materials=[dict(m, E=0.0, nu=0.0, t_cut=None)
                           for m in d["materials"]])
    return _grab(_mat_table(_lem_only(MaterialsEditor().build(d, None))),
                 "lem05_studio_materials.png")


#: LEM-5's four profile lines as the page draws them, top down.
LEM05_LINES = [[(0.0, 0.0), (30.0, 10.0), (50.0, 10.0)], [(-20.0, 0.0), (50.0, 0.0)],
               [(-20.0, -4.0), (50.0, -4.0)], [(-20.0, -6.0), (50.0, -6.0)]]


def lem05_profile():
    """The profile-lines editor just after LEM-5's four lines are drawn, the way
    the page's steps draw them: View… on the empty preview (x -30 to 60, y min
    -15), Grid on at 2, then each line clicked and finished with Enter. The last
    line drawn, the base of the clay seam, is the one left selected."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication, QPushButton

    from studio.editors import ProfileEditor

    d = _load(LEM05)
    d["profile_lines"] = []
    d["non_circ"] = []
    dlg = ProfileEditor().build(d, None)
    dlg.show()
    _settle()
    dlg.resize(1180, 720)
    for _ in range(100):
        _settle(2)
        if dlg._preview.canvas.scene_transform() is not None:
            break
    _settle(20)
    dlg._preview.set_view_range(-30.0, 60.0, -15.0)
    for _ in range(20):
        _settle(10)
        if abs(dlg._preview.canvas.figure.axes[0].get_xlim()[0] + 30.0) < 1e-6:
            break
    else:
        raise RuntimeError("lem05_profile: View… did not set x from -30")
    _grid_on(dlg, 2.0)
    add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line")
    vp = dlg._preview.canvas.view.viewport()
    for pts in LEM05_LINES:
        add.click()
        _settle()
        for (x, y), (dx, dy) in zip(pts, [(3, -2), (-3, 2), (2, 3)]):
            _preview_mouse(dlg, ("move", "press", "release"), x, y, dx, dy)
        for typ in (QEvent.KeyPress, QEvent.KeyRelease):
            QApplication.sendEvent(vp, QKeyEvent(typ, Qt.Key_Return, Qt.NoModifier))
        _settle(60)
    rows = [(r["x"], r["y"]) for r in dlg.table.result_rows()]
    if rows != LEM05_LINES[-1]:
        raise RuntimeError("lem05_profile: the selected line holds %s" % rows)
    _settle(30)
    return _grab(dlg, "lem05_studio_profile.png")


def lem05_piezo():
    """The piezometric-lines editor holding LEM-5's two-point water table.

    The first tab is selected explicitly: the second is the rapid-drawdown line,
    which this model leaves empty, and the shot's subject is the pair — a flat
    line at elevation −2 on Line 1, nothing on Line 2.
    """
    from studio.editors import PiezoEditor

    dlg = PiezoEditor().build(_load(LEM05), None)
    dlg._tabs.setCurrentIndex(0)
    dlg.resize(1100, 560)
    _grid_on(dlg, 2.0)               # the step ticks Grid at 2 to draw the line
    return _grab(dlg, "lem05_studio_piezo.png")


def lem06_materials():
    """The materials editor, table view, on LEM-6's two soils — the pair the
    polygon rings reference by the Mat ID their row order fixes."""
    from studio.editors import MaterialsEditor

    return _grab(_mat_table(_lem_only(MaterialsEditor().build(_load(LEM06), None))),
                 "lem06_studio_materials.png")


def lem06_circles():
    """The circles editor as LEM-6's step leaves it: the generator's pair with the
    toe circle turned into a Depth circle (its Option set to Depth, its Depth
    typed over).

    The generator cannot propose the deep seed on a dipping base — there is no
    single base elevation to target — so the step presses it and then edits one
    cell. The model as delivered carries exactly that result, which is why the shot
    is built on the model rather than on a press: the table holds the edited value
    the step ends with, not the value the button produced.
    """
    from studio.editors import CirclesEditor

    return _grab(_circles_sized(CirclesEditor().build(_load(LEM06), None)),
                 "lem06_studio_circles.png")


def lem06_run_lem():
    return _run_lem(LEM06, "lem06_studio_run_lem.png")


def lem08_materials():
    """The materials editor, table view, on LEM-8's two soils — the same γ and φ on
    both rows, told apart by the cohesion of the face band."""
    from studio.editors import MaterialsEditor

    return _grab(_mat_table(_lem_only(MaterialsEditor().build(_load(LEM08), None))),
                 "lem08_studio_materials.png")


def lem08_profile():
    """The profile-lines editor on LEM-8's two lines, the face band selected.

    Line 1 is the band of cohesive fill along the face — three vertices, the toe,
    the top of the 1.25:1 face and 2 ft of crest — and the preview draws it against
    line 2 running out in front of the toe and back along the crest, which is the
    pair the step describes.
    """
    from studio.editors import ProfileEditor

    dlg = ProfileEditor().build(_load(LEM08), None, select=0)
    dlg.resize(1180, 720)
    return _grab(dlg, "lem08_studio_profile.png")


def lem08_dloads():
    """The distributed-loads editor holding LEM-8's crest surcharge — two points at
    240 psf, and the Direction the level crest makes irrelevant."""
    from studio.editors import DloadsEditor

    dlg = DloadsEditor().build(_load(LEM08), None)
    dlg.resize(1000, 620)
    return _grab(dlg, "lem08_studio_dloads.png")


def lem08_circles():
    """The circles editor holding LEM-8's two starting circles, typed rather than
    generated: one tangent to the toe elevation, one to the bottom of the model.

    Photographed as the step leaves it, before **OK**: the editor computes ``R``
    only when OK applies the rows, so a typed or pasted row shows R = 0 until
    then. The file stores the computed radii, and they are cleared here so the
    shot shows the reader's screen rather than the saved model.
    """
    from studio.editors import CirclesEditor

    d = _load(LEM08)
    d = dict(d, circles=[dict(c, R=0.0) for c in d["circles"]])
    return _grab(_circles_sized(CirclesEditor().build(d, None)),
                 "lem08_studio_circles.png")


def lem08_run_lem():
    return _run_lem(LEM08, "lem08_studio_run_lem.png")


def lem09_materials():
    """The materials editor, table view, on LEM-9's two soils — both unit-weight
    columns filled at the same value, and no water in either row."""
    from studio.editors import MaterialsEditor

    return _grab(_mat_table(_lem_only(MaterialsEditor().build(_load(LEM09), None))),
                 "lem09_studio_materials.png")


def lem09_profile():
    """The profile-lines editor on LEM-9's two lines, the lower layer selected.

    Line 2 carries the wall face itself — the vertical run at x = 0 — so it is the
    one selected, and the preview draws the face against the ground surface behind
    it, which is the shape a reader most needs to check on this model.
    """
    from studio.editors import ProfileEditor

    dlg = ProfileEditor().build(_load(LEM09), None, select=1)
    dlg.resize(1180, 720)
    return _grab(dlg, "lem09_studio_profile.png")


def lem09_noncirc():
    """The non-circular editor holding LEM-9's failure surface as entered — the
    wedge running back from the wall toe, one vertex per row with its Movement."""
    from studio.editors import NonCircEditor

    dlg = NonCircEditor().build(_load(LEM09), None)
    dlg.resize(1100, 640)
    return _grab(dlg, "lem09_studio_noncirc.png")


def lem09_run_lem():
    """Run LEM on the wall, filled as LEM-9's step dictates — Janbu (Corrected)
    rather than Spencer, on a model whose Surface row is the fixed non-circular
    label."""
    return _run_lem(LEM09, "lem09_studio_run_lem.png", method="janbu")


SHOTS.update({
    "lem01_global": lem01_global,
    "lem02_run_lem": lem02_run_lem,
    "lem03_profile": lem03_profile,
    "lem03_run_lem": lem03_run_lem,
    "lem04_materials": lem04_materials,
    "lem04_profile": lem04_profile,
    "lem04_circles": lem04_circles,
    "lem04_run_lem": lem04_run_lem,
    "lem05_materials": lem05_materials,
    "lem05_profile": lem05_profile,
    "lem05_piezo": lem05_piezo,
    "lem06_materials": lem06_materials,
    "lem06_circles": lem06_circles,
    "lem06_run_lem": lem06_run_lem,
    "lem08_materials": lem08_materials,
    "lem08_profile": lem08_profile,
    "lem08_dloads": lem08_dloads,
    "lem08_circles": lem08_circles,
    "lem08_run_lem": lem08_run_lem,
    "lem09_materials": lem09_materials,
    "lem09_profile": lem09_profile,
    "lem09_noncirc": lem09_noncirc,
    "lem09_run_lem": lem09_run_lem,
})


# --------------------------------------------------------------------------- #
# LEM-7 — Strength Options Beyond Mohr-Coulomb (open-and-run, one edit per part)
#
# Every materials shot is the LIST view: the subject of this page is the strength
# option, and only the list view puts the option's own fields and the strength plot
# that confirms them beside each other. Each part is photographed twice — the row
# as the file carries it, and the row after the page's one edit — so the reader
# checks both states against a picture.
# --------------------------------------------------------------------------- #
LEM07_A = os.path.join(REPO_ROOT, "docs/lem/files/xslope_baker_clay.xlsx")
LEM07_B = os.path.join(REPO_ROOT, "docs/lem/files/xslope_low_clay.xlsx")


def _lem07_material(model, name, row=0, edit=None, width=1180, height=760):
    """The materials editor in list view, on one material of ``model``.

    ``edit`` is applied to that material's row before the editor is built, so the
    shot carries the state the tutorial's step ends in rather than a pre-edit row
    dressed up in prose. The LEM-only toggles are the owner's rule for an LEM
    page's editor captures.
    """
    from studio.editors import MaterialsEditor

    d = _load(model)
    if edit:
        mats = [dict(m) for m in d["materials"]]
        mats[row].update(edit)
        d = dict(d, materials=mats)
    dlg = _lem_only(MaterialsEditor().build(d, None))
    dlg.set_view_mode("list")
    dlg._list_view.list.setCurrentRow(row)
    return _grab(_fit_material_form(dlg, width, height), name)


def lem07_materials_pow():
    """Part A's material as the file carries it: option `pow`, with the power-curve
    coefficients and the strength plot that draws the curve they define."""
    return _lem07_material(LEM07_A, "lem07_studio_materials_pow.png")


def lem07_materials_mc():
    """The same material after Part A's one edit — option `mc` with Baker's fitted
    c′ = 11.64 kPa and φ′ = 24.7°. The power-curve fields are gone from the form
    and the plot is a straight line."""
    return _lem07_material(LEM07_A, "lem07_studio_materials_mc.png",
                           edit={"option": "mc", "c": 11.64, "phi": 24.7})


def lem07_run_lem():
    """Part A's run: Spencer, auto search, the dialog's own 40 slices — the state
    the first run is made in, on the file exactly as downloaded."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM07_A))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem07_studio_run_lem.png")


def lem07_low_materials_cp():
    """Part B's lower layer as the file carries it: option `cp`, with the c/p rate
    and the reference elevation the profile is measured from."""
    return _lem07_material(LEM07_B, "lem07_studio_low_materials_cp.png", row=2)


def lem07_low_materials_const():
    """The same layer after Part B's edit — option `mc` at a constant 22.5 kN/m²,
    φ = 0. The c/p and r-elev fields leave the form with the option that read
    them."""
    return _lem07_material(LEM07_B, "lem07_studio_low_materials_const.png", row=2,
                           edit={"option": "mc", "c": 22.5})


def lem07_low_materials_ratio():
    """Part C's edit: the lower layer as option `ratio`, ratio 0.1875 in c/p and a
    15 kN/m² minimum in c. Under the bench, where the clay carries only its own
    weight, this is the c/p profile exactly; under the slope it is stronger."""
    return _lem07_material(LEM07_B, "lem07_studio_low_materials_ratio.png", row=2,
                           edit={"option": "ratio", "c": 15.0, "cp": 0.1875})


def lem07_low_run_lem():
    """Part B's run: Bishop's Simplified, auto search, 50 slices — the slice count
    the step raises from the dialog's default."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "bishop", "analysis": "auto_search",
                                 "num_slices": 50},
                       slope_data=_load(LEM07_B))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem07_studio_low_run_lem.png")


SHOTS.update({
    "lem07_materials_pow": lem07_materials_pow,
    "lem07_materials_mc": lem07_materials_mc,
    "lem07_run_lem": lem07_run_lem,
    "lem07_low_materials_cp": lem07_low_materials_cp,
    "lem07_low_materials_const": lem07_low_materials_const,
    "lem07_low_materials_ratio": lem07_low_materials_ratio,
    "lem07_low_run_lem": lem07_low_run_lem,
})


# --------------------------------------------------------------------------- #
# LEM-11 — Reliability (open-and-run, one edit)
#
# The only tutorial whose subject is a column set that is HIDDEN by default: the
# mat sheet's standard deviations appear when the materials editor's Reliability
# toggle is ticked. Every materials shot here therefore pins LEM *and* Reliability
# rather than reusing _lem_only (which unticks Reliability) or _all_usages (which
# unticks it too) — a page whose sentence is "tick Reliability and the σ columns
# appear" cannot be illustrated by an editor with the box clear.
# --------------------------------------------------------------------------- #
LEM11 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_reliability.xlsx")


def _lem_and_rel(dlg):
    """Tick LEM and Reliability, untick FEM and Seepage.

    Pinned rather than defaulted for the reason ``_all_usages`` documents: the
    toggles persist per editor, and Reliability's coded default is OFF, so this
    page's subject would vanish from the shot on any machine that had not just
    ticked it by hand.
    """
    for tag, cb in (getattr(dlg, "_toggles", None) or {}).items():
        cb.setChecked(tag in ("lem", "rel"))
    return dlg


def _lem11_materials(name, sigma_c=None):
    """The materials editor in list view with the Reliability toggle on.

    List view rather than the table: the σ of a parameter is a property OF that
    parameter, and only the list view puts the two in one field — ``γ`` and its
    ``± σ`` box side by side — where the table separates them by twenty columns.
    ``sigma_c`` applies the page's edit before the editor is built, so the second
    shot carries the state its step ends in.
    """
    from studio.editors import MaterialsEditor

    d = _load(LEM11)
    if sigma_c is not None:
        mats = [dict(m) for m in d["materials"]]
        mats[0]["sigma_c"] = sigma_c
        d = dict(d, materials=mats)
    dlg = _lem_and_rel(MaterialsEditor().build(d, None))
    dlg.set_view_mode("list")
    dlg._list_view.list.setCurrentRow(0)
    return _grab(_fit_material_form(dlg, 1180, 620), name)


def lem11_materials():
    """The clay as the file carries it — γ = 120 ± 8, c = 400 ± 100 — with the
    Reliability toggle ticked so both σ boxes are on the form."""
    return _lem11_materials("lem11_studio_materials.png")


def lem11_materials_edit():
    """The clay after the page's one edit: s(c) halved to 50 psf, everything else
    — γ, its σ, c itself — untouched."""
    return _lem11_materials("lem11_studio_materials_edit.png", sigma_c=50.0)


def lem11_run_lem():
    """The deterministic run the page makes first: Spencer, auto search, the
    dialog's own 40 slices, on the file exactly as downloaded."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM11))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem11_studio_run_lem.png")


def _lem11_reliability_dialog(engine, name):
    from studio.dialogs import ReliabilityDialog

    dlg = ReliabilityDialog(defaults={"engine": engine, "method": "spencer",
                                      "num_slices": 40, "search": True},
                            slope_data=_load(LEM11), app_mode="lem")
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, name)


def lem11_reliability_taylor():
    """The Reliability dialog on the Taylor series, Spencer — including the
    read-only σ summary, which is where the run states what it will vary."""
    return _lem11_reliability_dialog("taylor",
                                     "lem11_studio_reliability_taylor.png")


def lem11_reliability_mc():
    """The same dialog switched to Monte Carlo: the sample count, seed and
    distribution come live, which is the whole difference in the inputs."""
    return _lem11_reliability_dialog("mc", "lem11_studio_reliability_mc.png")


def lem11_reliability_rs():
    """The dialog on the response surface: seed, distribution and sampling stay
    live (they describe the draws); the sample count and the convergence stop
    gray out, because a surrogate's realizations cost arithmetic."""
    return _lem11_reliability_dialog("rs", "lem11_studio_reliability_rs.png")


def lem11_parametric_variance():
    """The Parametric dialog set to the variance Pareto — the plot type that is
    offered only because this model carries standard deviations.

    The sweep table is left empty, which is the state the step's two changes
    (Method, Plot type) actually leave behind: the Pareto reads every σ-carrying
    material and ignores the table, as the dialog's own note under it says.
    """
    from studio.dialogs import SensitivityDialog

    dlg = SensitivityDialog(slope_data=_load(LEM11), app_mode="lem",
                            defaults={"method": "spencer", "plot_type": "variance"})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem11_studio_parametric_variance.png")


SHOTS.update({
    "lem11_materials": lem11_materials,
    "lem11_materials_edit": lem11_materials_edit,
    "lem11_run_lem": lem11_run_lem,
    "lem11_reliability_taylor": lem11_reliability_taylor,
    "lem11_reliability_mc": lem11_reliability_mc,
    "lem11_reliability_rs": lem11_reliability_rs,
    "lem11_parametric_variance": lem11_parametric_variance,
})


# --------------------------------------------------------------------------- #
# LEM-12 — Piles (open-and-explore)
#
# The subject is a column that is EMPTY in the shipped file: H is blank on both
# pile rows, which is what puts the run on the Ito & Matsui path. Every piles shot
# here pins LEM only, so the FEM tail (E, I, Area, Head, Tip) is out of the way and
# the blank H sits among the columns that feed it — D, S, Vcap and Mcap.
# --------------------------------------------------------------------------- #
LEM12 = os.path.join(REPO_ROOT, "docs/lem/files/xslope_piles.xlsx")
#: The page's two edits, each applied before its editor is built so the shot
#: carries the state its own step ends in.
LEM12_H = (2551.2, 1831.2)
LEM12_S = 12.0


def _lem12_model(H=None, S=None):
    d = _load(LEM12)
    rows = []
    for i, p in enumerate(d["pile_lines"]):
        row = dict(p)
        if H is not None:
            row["H"] = H[i]
        if S is not None:
            row["S"] = S
        rows.append(row)
    return dict(d, pile_lines=rows)


def _lem12_piles_table(name, **edit):
    """The piles editor's table view on both rows, LEM columns only."""
    from studio.editors import PilesEditor

    dlg = PilesEditor().build(_lem12_model(**edit), None)
    _lem_only(dlg)
    return _grab(_line_table(dlg, through="M_cap"), name)


def lem12_piles_table():
    """The two pile rows as the file carries them: H empty on both, D = 2 and
    S = 6 beside it, and the two structural capacities at the end of the LEM
    columns. The empty H is the shot's subject."""
    return _lem12_piles_table("lem12_studio_piles_table.png")


def lem12_piles_h():
    """The same table after the page's specified-force edit — one number typed
    into each row's H — with every other cell as it was."""
    return _lem12_piles_table("lem12_studio_piles_h.png", H=LEM12_H)


def lem12_piles_spacing():
    """The same table after the spacing edit: S = 12 on both rows, H still
    blank, so the force is recomputed at the wider spacing."""
    return _lem12_piles_table("lem12_studio_piles_spacing.png", S=LEM12_S)


def lem12_piles():
    """The upper pile in the editor's list view, where the Capacity / design
    group puts the blank H above the D and S it is computed from and the two
    capacities that bound it."""
    from studio.editors import PilesEditor

    dlg = PilesEditor().build(_load(LEM12), None)
    return _grab(_list_view(_lem_only(dlg), 1400), "lem12_studio_piles.png")


def lem12_run_lem():
    """The first run: Spencer, auto search, 40 slices, on the file as
    downloaded."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM12))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem12_studio_run_lem.png")


def lem12_run_lem_grid():
    """The same dialog with Grid search ticked — the state the bypass step
    leaves behind, everything else unchanged."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40, "grid_seed": True},
                       slope_data=_load(LEM12))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem12_studio_run_lem_grid.png")


SHOTS.update({
    "lem12_piles_table": lem12_piles_table,
    "lem12_piles": lem12_piles,
    "lem12_piles_h": lem12_piles_h,
    "lem12_piles_spacing": lem12_piles_spacing,
    "lem12_run_lem": lem12_run_lem,
    "lem12_run_lem_grid": lem12_run_lem_grid,
})


# --------------------------------------------------------------------------- #
# SEEP-1 — Seepage Under a Sheetpile (built from scratch)
#
# The first seepage tutorial, so its captures follow the build from an empty
# project: the global parameters that declare the unit system and the time unit
# every conductivity and discharge is quoted in, the one soil, the profile line
# whose notch IS the sheetpile, and the boundary conditions — the step the page
# says is the one that decides the answer.
#
# Every editor shot pins the Seepage toggle and unticks the rest, the mirror of
# the LEM pages' _lem_only: a seepage page's material row has no business showing
# a cohesion, and the k columns it does teach are hidden unless Seepage is on.
#
# Then the two dialogs that have no LEM counterpart at all — Build Mesh (twice:
# the uniform mesh, and the same dialog with the tip refinement turned on) and
# Run Seepage — and the Parametric dialog in its seepage mode, whose output
# quantity is the discharge rather than a factor of safety.
# --------------------------------------------------------------------------- #
SEEP01 = os.path.join(REPO_ROOT, "docs/seep/files/xslope_clay_blanket.xlsx")
#: The mesh the page builds first, in the Build mesh dialog's own controls:
#: tri3 (the seepage default), auto-sized at 100 divisions across the 50 m
#: section, which is the 0.5 m target size the figures are computed at.
SEEP01_MESH = {"element_type": "tri3", "auto_size": True, "size_divisions": 100,
               "target_size": 0.5}
#: The refinement the page turns on afterwards, everything else unchanged.
SEEP01_REFINE = 4.0


def _seep_only(dlg):
    """Untick every usage toggle but Seepage, so the capture shows the seepage
    problem.

    The counterpart of ``_lem_only``, and pinned for the same reason: the toggles
    are remembered per editor in QSettings, so a materials shot that simply opened
    the editor would carry whatever the last person to click had ticked — and on
    this page the k columns being visible is the whole point of the shot.
    """
    for tag, cb in (getattr(dlg, "_toggles", None) or {}).items():
        cb.setChecked(tag == "seep")
    return dlg


def seep01_global():
    """Global parameters as the seepage build leaves them: SI, and a declared
    Time of years.

    The time unit is why this shot exists on a page whose LEM siblings skip it —
    conductivity, flux and discharge all carry a time dimension, and the declared
    unit is what puts `m/yr` on the input forms and `m³/yr per m` on the flow
    net's title.
    """
    from studio.editors import GlobalEditor

    dlg = GlobalEditor().build(_load(SEEP01), None)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "seep01_studio_global.png")


def seep01_materials():
    """The one soil in table view, with Seepage ticked and nothing else.

    The table rather than the list view, which is what the LEM pages photograph:
    with only the Seepage toggle on, the table IS the seepage row — name, the two
    principal conductivities, the rotation, the unsaturated model and its
    parameters, in the mat sheet's own order — while the list view puts those
    fields in a group below three strength groups a confined seepage problem never
    fills.

    Widened through the last seepage column rather than through ``unsat``, because
    the page's claim is that this view shows the seepage band AND NOTHING ELSE: a
    shot cut off inside the band shows a column with no header, which is neither
    the band nor a table.
    """
    from studio.editors import MaterialsEditor

    dlg = _seep_only(MaterialsEditor().build(_load(SEEP01), None))
    return _grab(_mat_table(dlg, through="vg_n"),
                 "seep01_studio_materials.png")


def seep01_profile():
    """The profile line, whose six vertices carry the sheetpile: the pair either
    side of x = 30 and the vertex at (30, 7) between them make the slot the mesh
    opens as a no-flow face."""
    from studio.editors import ProfileEditor

    dlg = ProfileEditor().build(_load(SEEP01), None, select=0)
    dlg.resize(1180, 720)
    return _grab(dlg, "seep01_studio_profile.png")



#: The size the Seep BC click diagrams are taken at: wide enough that the numbered
#: click markers on a dam section don't crowd each other.
BC_CLICK_SIZE = (1400, 640)


def _grab_bc_clicks(dlg, set_index, marks, name, view=None, crop=False):
    """Grab the Seep BC editor with each boundary's clicks marked (Norm 1118a): a
    numbered dot where the page says to click, in the order the page gives them,
    and the boundary's name beside its first click. Two clicks on one point share
    a dot ("2, 3"). ``marks`` is ``[(label, (x1, y1), (x2, y2)), ...]`` in model
    coordinates, mapped through the set's own preview, so the dots sit where a
    reader's clicks land on this very drawing. ``view`` (x min, x max, y min)
    zooms the preview first, as **View…** does, and ``crop`` keeps only the
    preview: a close-up of one place on the outline."""
    from PySide6.QtCore import QPoint, QRect, Qt
    from PySide6.QtGui import QColor, QFont, QPainter, QPen
    from PySide6.QtWidgets import QTabWidget

    dlg.resize(*BC_CLICK_SIZE)
    dlg.show()
    _settle()
    tabs = dlg.findChildren(QTabWidget)[0]
    tabs.setCurrentIndex(set_index)
    _settle()
    widget = tabs.widget(set_index)
    canvas = widget._preview.canvas
    for _ in range(200):
        if canvas.scene_transform() is not None:
            break
        _settle(2)
    widget._preview.refresh_now()
    _settle(20)
    if view is not None:
        widget._preview.set_view_range(*view)
        widget._preview.refresh_now()
        _settle(20)
    vp = canvas.view.viewport()
    to_dlg = lambda x, y: vp.mapTo(dlg, canvas.data_to_viewport(x, y))
    pix = dlg.grab()
    dpr = pix.devicePixelRatio() or 1.0
    paint = QPainter(pix)
    paint.setRenderHint(QPainter.Antialiasing)
    dots, n = {}, 0
    names = []
    for label, a, b in marks:
        for q in (a, b):
            n += 1
            dots.setdefault((round(q[0], 6), round(q[1], 6)), []).append(n)
        names.append((label, a))
    font = QFont()
    font.setBold(True)
    font.setPointSizeF(9.5)
    paint.setFont(font)
    fm = paint.fontMetrics()
    for (x, y), nums in dots.items():
        c = to_dlg(x, y)
        text = ", ".join(str(k) for k in nums)
        w = max(20, fm.horizontalAdvance(text) + 12)
        r = QRect(c.x() - w // 2, c.y() - 10, w, 20)
        paint.setPen(QPen(QColor("white"), 2))
        paint.setBrush(QColor("#1f3b73"))
        paint.drawRoundedRect(r, 10, 10)
        paint.setPen(QColor("white"))
        paint.drawText(r, Qt.AlignCenter, text)
    font.setBold(False)
    font.setPointSizeF(9)
    paint.setFont(font)
    fm = paint.fontMetrics()
    for label, a in names:
        c = to_dlg(*a)
        w = fm.horizontalAdvance(label) + 10
        r = QRect(c.x() - w // 2, c.y() - 36, w, 18)
        paint.setPen(QPen(QColor("#1f3b73"), 1))
        paint.setBrush(QColor(255, 255, 255, 235))
        paint.drawRect(r)
        paint.setPen(QColor("#1f3b73"))
        paint.drawText(r, Qt.AlignCenter, label)
    paint.end()
    if crop:
        r = QRect(vp.mapTo(dlg, QPoint(0, 0)), vp.size())
        pix = pix.copy(QRect(int(r.x() * dpr), int(r.y() * dpr),
                             int(r.width() * dpr), int(r.height() * dpr)))
    out = os.path.join(OUT_DIR, name)
    pix.save(out)
    dlg.close()
    print("-> %s" % name)
    return out


def seep01_seep_bc():
    """The seepage boundary conditions on Set 1, upstream boundary selected — the
    head value and the two points it is held along."""
    from studio.editors import SeepBcEditor

    dlg = SeepBcEditor().build(_load(SEEP01), None, select=(0, 0))
    return _grab_bc_clicks(dlg, 0, [("Head 1", (0.0, 10.0), (20.0, 10.0)),
                                    ("Head 2", (30.1, 10.0), (50.0, 10.0))],
                           "seep01_studio_seep_bc.png")


def seep01_seep_bc_slot():
    """A close-up of the sheetpile slot with the same click marks: click 3, Head 2's
    first end, sits on the slot's right-hand corner at (30.1, 10), which the whole
    section's view draws 3 pixels from the left-hand one (Norm, 2026-12-16)."""
    from studio.editors import SeepBcEditor

    dlg = SeepBcEditor().build(_load(SEEP01), None, select=(0, 0))
    return _grab_bc_clicks(dlg, 0, [("Head 1", (0.0, 10.0), (20.0, 10.0)),
                                    ("Head 2", (30.1, 10.0), (50.0, 10.0))],
                           "seep01_studio_seep_bc_slot.png", view=(27.0, 33.0, 8.5),
                           crop=True)


def _seep01_build_mesh(name, **over):
    return _grab(_build_mesh_dialog(dict(SEEP01_MESH, **over)), name)


def seep01_build_mesh():
    """Build Mesh as the page's first run leaves it: tri3, auto-sized at 100
    divisions, no refinement. The quadrilateral style is dimmed, because a
    triangular element type has none, and the target-size box is dimmed at the
    dialog's own 1.000 because auto-sizing computes the size after the dialog
    closes (see ``_build_mesh_dialog``)."""
    return _seep01_build_mesh("seep01_studio_build_mesh.png")


def seep01_build_mesh_refine():
    """The same dialog with **Refine near features** ticked and the factor at 4 —
    the one change the tip-refinement step makes, with the element type and the
    target size where they were."""
    return _seep01_build_mesh("seep01_studio_build_mesh_refine.png",
                              refine_near_features=True,
                              refine_factor=SEEP01_REFINE)


def seep01_run_seep():
    """Run Seepage on the meshed model: one BC set, the solve tolerance, and the
    model checks beside them. This file defines no transient sheet and no second
    BC set, so neither the Run type selector nor the extra BC choices appear."""
    from studio.dialogs import RunSeepDialog

    data = _load(SEEP01)
    dlg = RunSeepDialog(defaults={"tol": 1e-4}, slope_data=data,
                        has_bc2=bool((data.get("seepage_bc2") or {})
                                     .get("specified_heads")),
                        has_tseep=bool(data.get("tseep")))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "seep01_studio_run_seep.png")


def seep01_parametric():
    """The Parametric dialog in seepage mode, filled in as the page's conductivity
    sweep: Design mode, the soil's k₁ swept from 30 to 300 m/day in ten steps, and
    a target discharge of 100.

    The bounds are pinned rather than left at the dialog's own ±50% default,
    because the numbers the page's sweep quotes are measured at exactly these
    ones, and a shot showing 15 to 45 would be a picture of a different study.
    """
    from studio.dialogs import SensitivityDialog

    dlg = SensitivityDialog(slope_data=_load(SEEP01), app_mode="seep",
                            defaults={"mode": "design", "low": 30.0, "high": 300.0,
                                      "steps": 10, "target_fs": 100.0})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "seep01_studio_parametric.png")


SHOTS.update({
    "seep01_global": seep01_global,
    "seep01_materials": seep01_materials,
    "seep01_profile": seep01_profile,
    "seep01_seep_bc": seep01_seep_bc,
    "seep01_seep_bc_slot": seep01_seep_bc_slot,
    "seep01_build_mesh": seep01_build_mesh,
    "seep01_build_mesh_refine": seep01_build_mesh_refine,
    "seep01_run_seep": seep01_run_seep,
    "seep01_parametric": seep01_parametric,
})


# --------------------------------------------------------------------------- #
# SEEP-2 — Unconfined Seepage Through a Zoned Dam (open and explore)
#
# The reader opens a finished file rather than building one, so these shots
# photograph what is already in it: three materials with their conductivities and
# their unsaturated model, the boundary set whose exit face is what makes the
# problem unconfined, and the two dialogs the run goes through.
#
# The materials editor is photographed twice on purpose. The table is where the
# three zones are read against each other — three conductivities three orders of
# magnitude apart, on one screen. The list view is where a single zone's
# unsaturated model is changed, and it draws the kr curve of whichever model is
# selected, which is the control this page spends its length on.
# --------------------------------------------------------------------------- #
SEEP02 = os.path.join(REPO_ROOT, "docs/seep/files/xslope_johnson_res.xlsx")
#: SEEP-2's (and COMBO-2's Set 1) boundary clicks, as the page gives them.
SEEP02_BC_CLICKS = [("Head 1", (0.0, 100.0), (320.0, 160.0)),
                    ("Exit face", (380.0, 180.0), (550.0, 100.0)),
                    ("Head 2", (550.0, 100.0), (750.0, 100.0))]
#: The mesh the page builds, in the Build mesh dialog's own controls: tri3,
#: auto-sized at 120 divisions across the 750 ft section — the 6.25 ft target the
#: sample page's discharge and its SEEP2D cross-check were both computed on.
SEEP02_MESH = {"element_type": "tri3", "auto_size": True, "size_divisions": 120,
               "target_size": 6.25}


def seep02_materials():
    """The three zones in table view with only the Seepage columns showing.

    The whole seepage material is on one screen this way: a shell at 1 ft/day, a
    core a thousand times tighter, a foundation between them, and the unsaturated
    model and its parameters carried per row rather than once for the model.
    """
    from studio.editors import MaterialsEditor

    dlg = _seep_only(MaterialsEditor().build(_load(SEEP02), None))
    return _grab(_mat_table(dlg, through="vg_n"), "seep02_studio_materials.png")


def seep02_materials_unsat():
    """The shell in list view, where the unsaturated model is chosen.

    List view rather than the table, because this is the one control the page
    changes and the form draws the selected model's own conductivity curve beside
    it — so the reader sees what picking `vg` instead of `lf` does to the curve
    before running anything.
    """
    from studio.editors import MaterialsEditor

    dlg = _seep_only(MaterialsEditor().build(_load(SEEP02), None))
    dlg._set_mode("list")
    dlg.resize(1180, 780)
    dlg.show()
    _settle()
    # Scrolled to the foot of the form rather than left at its head: the group
    # this page is about is the last one, and a shot of the Identity fields with
    # the conductivity model below the fold photographs the wrong end of it.
    from PySide6.QtWidgets import QScrollArea

    scroll = dlg._list_view.findChildren(QScrollArea)[0]
    scroll.verticalScrollBar().setValue(scroll.verticalScrollBar().maximum())
    _settle()
    return _grab(dlg, "seep02_studio_materials_unsat.png")


def seep02_seep_bc():
    """The boundary set with the **exit face** selected — the entry that makes this
    problem unconfined, and the one SEEP-1's confined model does without."""
    from studio.editors import SeepBcEditor

    dlg = SeepBcEditor().build(_load(SEEP02), None, select=(0, 2))
    return _grab_bc_clicks(dlg, 0, SEEP02_BC_CLICKS, "seep02_studio_seep_bc.png")


def seep02_build_mesh():
    """Build Mesh as this page sets it: tri3 again, and 120 divisions rather than
    the dialog's own 100, which is what puts the target size at the 6.25 ft the
    sample page's discharge was computed on."""
    return _grab(_build_mesh_dialog(SEEP02_MESH), "seep02_studio_build_mesh.png")


def seep02_run_seep():
    """Run Seepage on the meshed dam. The same dialog SEEP-1 photographs, on a
    model where its **Convergence tol** is not inert: this problem iterates, and
    the page's convergence section is about what that field is compared against."""
    from studio.dialogs import RunSeepDialog

    data = _load(SEEP02)
    dlg = RunSeepDialog(defaults={"tol": 1e-4}, slope_data=data,
                        has_bc2=bool((data.get("seepage_bc2") or {})
                                     .get("specified_heads")),
                        has_tseep=bool(data.get("tseep")))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "seep02_studio_run_seep.png")


def seep02_profile():
    """The profile-lines editor on the foundation line, whose dive to elevation
    60 carves the cutoff key out of the foundation. The build step's featured
    lesson — three stacked lines, the selected one emphasized in the preview."""
    from studio.editors import ProfileEditor

    dlg = ProfileEditor().build(_load(SEEP02), None, select=2)
    dlg.resize(1180, 720)
    return _grab(dlg, "seep02_studio_profile.png")


SHOTS.update({
    "seep02_materials": seep02_materials,
    "seep02_materials_unsat": seep02_materials_unsat,
    "seep02_profile": seep02_profile,
    "seep02_seep_bc": seep02_seep_bc,
    "seep02_build_mesh": seep02_build_mesh,
    "seep02_run_seep": seep02_run_seep,
})


# --------------------------------------------------------------------------- #
# SEEP-3 — Transient Seepage: Reservoir Drawdown Through a Cored Earth Dam
#
# The page's build has two halves, and the captures follow them in order. The
# reader first builds an ordinary STEADY seepage model — three boundary entries on
# one set — and solves it at full pool; the BC shot photographs that set. Then the
# model is made transient, and the last three shots are the three controls that do
# it: the Transient editor where the schedule and the pool series are entered, the
# Run Seepage dialog with the Run type selector that only a file with a tseep sheet
# has, and the results view a transient run lands in, which is a canvas with a play
# bar under it rather than a single picture.
# --------------------------------------------------------------------------- #
SEEP03 = os.path.join(REPO_ROOT,
                      "docs/tutorials/files/xslope_earth_dam_drawdown.xlsx")
#: The mesh the page builds, in the Build Mesh dialog's own controls: tri3,
#: auto-sized at 64 divisions across the 110 m section — the 1.71875 m target
#: every SEEP-3 figure is computed at.
SEEP03_DIVISIONS = 64
#: The instant the play bar is parked on for its shot: the pool is a third of the
#: way through its fall and the interior surface is visibly above it, which is what
#: the page is pointing at when it tells the reader to scrub.
SEEP03_PLAYBAR_TIME = 30.0


def seep03_seep_bc():
    """The boundary set as the page's STEADY half leaves it: the upstream face held
    at full pool, the tailwater, and the exit face on the downstream slope, with the
    upstream entry selected.

    The head is shown as the number 18, not as the ``pool`` series the finished file
    binds there. That binding is the next section's work — the reader types a series
    name into this same cell after the schedule exists — so the value is set back to
    the number here, on the loaded dict only. The file on disk is untouched.
    """
    from studio.editors import SeepBcEditor

    data = _load(SEEP03)
    head = data["seepage_bc"]["specified_heads"][0]
    head["kind"] = "head"
    head["head"] = float(data["tseep"]["series"]["pool"][0])
    dlg = SeepBcEditor().build(data, None, select=(0, 0))
    return _grab_bc_clicks(dlg, 0, [("Head 1", (0.0, 0.0), (42.0, 18.0)),
                                    ("Exit face", (59.0, 22.0), (105.0, 2.0)),
                                    ("Head 2", (105.0, 2.0), (110.0, 0.0))],
                           "seep03_studio_seep_bc.png")


def seep03_transient_editor():
    """The Transient editor holding this model's whole schedule.

    Everything the page's transient half asks for is on this one form: the run
    duration and the save interval, the extra save times, and the series table with
    its first column renamed from the template's default ``t1`` to ``pool`` — the
    name the upstream boundary's value cell refers to. The stage-time fields are
    deliberately EMPTY: they flag the rapid-drawdown states a stability analysis
    reads, and SEEP-3 stops at the pore-pressure field.

    The preview is rendered explicitly rather than waited for: the pane's redraw is
    debounced, so a grab taken straight after ``show()`` catches a blank canvas.
    """
    from studio.editors import TransientDialog

    data = _load(SEEP03)
    dlg = TransientDialog(data.get("tseep"), data, None)
    dlg.resize(1220, 640)
    dlg.show()
    _settle()
    dlg._preview.refresh_now()
    _settle()
    dlg._preview.canvas._render_current()
    _settle()
    out = os.path.join(OUT_DIR, "seep03_studio_transient.png")
    dlg.grab().save(out)
    dlg.close()
    print("-> seep03_studio_transient.png")
    return out


def seep03_run_transient():
    """Run Seepage in **Transient** mode — the Run type selector the file's tseep
    sheet adds, and the model checks a transient run is held to.

    Transient checks are stricter than steady ones (a declared time base, storage on
    every material), so the panel beside the controls is reporting on the transient
    rules here, not the steady ones.
    """
    from studio.dialogs import RunSeepDialog

    data = _load(SEEP03)
    dlg = RunSeepDialog(defaults={"mode": "transient", "tol": 1e-4},
                        slope_data=data,
                        has_bc2=bool((data.get("seepage_bc2") or {})
                                     .get("specified_heads")),
                        has_tseep=bool(data.get("tseep")))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "seep03_studio_run_seep.png")


def seep03_playbar():
    """The **Seep · Transient** results tab, parked mid-drawdown.

    The run is the page's own: the tutorial's file on the page's own mesh, marched
    through ``SeepRunner`` — the same call the Run button makes — so the frame under
    the play bar is a frame the reader will have. The display options are the
    transient panel's defaults: no flow lines (a storage-release state has no flow
    net), the instantaneous water levels on, and velocity vectors, which is how a
    transient frame's flow direction is read.
    """
    from xslope.mesh import build_mesh_from_polygons, get_material_polygons
    from studio.runners import SeepRunner
    from studio.transient import TransientSeepView

    data = _load(SEEP03)
    xs = [x for x, _ in data["ground_surface"].coords]
    with contextlib.redirect_stdout(io.StringIO()):
        mesh = build_mesh_from_polygons(get_material_polygons(data),
                                        (max(xs) - min(xs)) / SEEP03_DIVISIONS,
                                        "tri3")
    data["mesh"] = mesh
    runner = SeepRunner(data, {"mode": "transient"})
    bundle, err = {}, {}
    runner.succeeded.connect(lambda b: bundle.update(b))
    runner.failed.connect(lambda m: err.setdefault("msg", m))
    with contextlib.redirect_stdout(io.StringIO()):
        runner._run_transient(data, mesh)
    if err:
        raise RuntimeError("seep03_playbar: transient run failed: %s" % err["msg"])

    opts = {"variable": "head", "levels": 12, "flowlines": False,
            "vectors": True, "phreatic": True, "show_bc_levels": True}
    view = TransientSeepView()
    # The canvas sizes its figure to the viewport, and this dam is five times as
    # wide as it is tall, so a tall view leaves the frame stranded in white space.
    view.resize(1000, 540)
    view.set_frames(bundle["seep_data"], bundle["frames"],
                    opts_getter=lambda: opts, style_getter=lambda: None,
                    keep_index=False)
    view.show()
    _settle()
    times = [float(f["time"]) for f in bundle["frames"]]
    view.set_index(min(range(len(times)),
                       key=lambda i: abs(times[i] - SEEP03_PLAYBAR_TIME)))
    _settle()
    view.canvas._render_current()          # force the raster into the scene
    _settle()
    out = os.path.join(OUT_DIR, "seep03_studio_playbar.png")
    view.grab().save(out)
    view.close()
    print("-> seep03_studio_playbar.png")
    return out


SHOTS.update({
    "seep03_seep_bc": seep03_seep_bc,
    "seep03_transient_editor": seep03_transient_editor,
    "seep03_run_transient": seep03_run_transient,
    "seep03_playbar": seep03_playbar,
})


# --------------------------------------------------------------------------- #
# SEEP-4 — Infiltration & Flux Boundaries
#
# The page's whole subject is one editor: the boundary set, with three flux
# entries in it beside the reservoir head and the toe drain. So the first shot is
# the Seep BC dialog with a flux entry open — the one on the upstream face, whose
# first point is the same (20, 10) the head boundary ends on, which is the shared
# node the page's collision rule is about. The second is the Run Seepage dialog in
# steady mode, the state the reader solves from.
#
# There is no results-view shot: the two solved fields are drawn by
# ``tools/make_tutorial_figures.py`` (seep04_dry.png / seep04_wet.png) on one
# pinned color scale so the pair compares, and a Studio grab of the same plot in
# its panel chrome adds nothing the earlier seepage tutorials have not already
# shown of that view.
# --------------------------------------------------------------------------- #
SEEP04 = os.path.join(REPO_ROOT,
                      "docs/tutorials/files/xslope_dam_infiltration.xlsx")
#: The boundary-list row the BC shot opens: 0 is the reservoir head, 1-3 the three
#: infiltration blocks, 4 the toe drain. Row 1 is the upstream-face block, which
#: starts at the waterline the head boundary ends on.
SEEP04_BC_ROW = 1


def seep04_seep_bc():
    """The boundary set complete: the reservoir head, the three infiltration
    blocks and the toe drain, with the upstream-face block open.

    Its points table reads (20, 10) → (24, 12): the block starts exactly where the
    reservoir head boundary stops, so the two share a node, and its value is the
    projected 8.94427191e-09 rather than the vertical rain rate.
    """
    from studio.editors import SeepBcEditor

    data = _load(SEEP04)
    dlg = SeepBcEditor().build(data, None, select=(0, SEEP04_BC_ROW))
    return _grab_bc_clicks(dlg, 0, [("Flux 1", (20.0, 10.0), (24.0, 12.0)),
                                    ("Flux 2", (24.0, 12.0), (28.0, 12.0)),
                                    ("Flux 3", (28.0, 12.0), (52.0, 0.0))],
                           "seep04_studio_seep_bc.png")


def seep04_seep_bc_dry():
    """The boundary set before the rain: the reservoir head and the toe drain, with
    their clicks marked. The flux blocks are dropped from the loaded dict only, as
    the page has the set at that step."""
    from studio.editors import SeepBcEditor

    data = _load(SEEP04)
    bc = data["seepage_bc"]
    bc["specified_fluxes"] = []
    dlg = SeepBcEditor().build(data, None, select=(0, 0))
    return _grab_bc_clicks(dlg, 0, [("Head 1", (0.0, 0.0), (20.0, 10.0)),
                                    ("Exit face", (40.0, 0.0), (52.0, 0.0))],
                           "seep04_studio_seep_bc_dry.png")


def seep04_run_seep():
    """Run Seepage in **Steady** mode — the model checks a steady unconfined run is
    held to, on a model whose boundary set is a head, three fluxes and an exit face.
    """
    from studio.dialogs import RunSeepDialog

    data = _load(SEEP04)
    dlg = RunSeepDialog(defaults={"mode": "steady", "tol": 1e-4},
                        slope_data=data,
                        has_bc2=bool((data.get("seepage_bc2") or {})
                                     .get("specified_heads")),
                        has_tseep=bool(data.get("tseep")))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "seep04_studio_run_seep.png")


#: The storm model — the same dam with its three flux values bound to time series
#: instead of numbers, built by ``tools/build_seep04_transient.py``. It ships its
#: mesh beside it, so ``_load`` attaches the page's own 473-node mesh and the
#: play-bar shots march on it rather than on a freshly generated one.
SEEP04_STORM = os.path.join(
    REPO_ROOT, "docs/tutorials/files/xslope_dam_infiltration_storm.xlsx")
#: Seconds in a day: the model's Time unit is sec, and the page reads in days.
SEEP04_DAY = 86400.0
#: The two instants the play bar is parked on. Day 200 is the end of the hold —
#: the wettest the dam gets, the frame the page's lock is taken from. Day 300 is
#: seventy days after the rain stopped, with the mound draining toward the toe.
SEEP04_FRAME_DAYS = (200.0, 300.0)


def seep04_transient_editor():
    """The Transient editor holding the storm.

    Both series are on the one form: ``storm`` is the vertical rain the crest block
    takes, ``storm_face`` the same curve at 2/√5 for the two 2:1 faces, and the plot
    beside them draws the pair — flat, ramp, hold, fall, flat — so the schedule can
    be read at a glance rather than off five rows of seconds. The stage-time fields
    are empty: they flag the rapid-drawdown states a stability analysis reads, and
    SEEP-4 stops at the seepage field.

    The preview is rendered explicitly rather than waited for: the pane's redraw is
    debounced, so a grab taken straight after ``show()`` catches a blank canvas.
    """
    from studio.editors import TransientDialog

    data = _load(SEEP04_STORM)
    dlg = TransientDialog(data.get("tseep"), data, None)
    dlg.resize(1220, 640)
    dlg.show()
    _settle()
    dlg._preview.refresh_now()
    _settle()
    dlg._preview.canvas._render_current()
    _settle()
    out = os.path.join(OUT_DIR, "seep04_studio_transient.png")
    dlg.grab().save(out)
    dlg.close()
    print("-> seep04_studio_transient.png")
    return out


def seep04_seep_bc_series():
    """The same boundary set with the rain made time-varying: the upstream-face
    block open, and ``storm_face`` in its **Flux value (m/sec):** box where the
    number 8.94427191e-09 stood.

    The list behind it shows what a series-bound set reads like — the head still a
    number, the three flux rows carrying names rather than rates — which is the
    difference between this shot and ``seep04_studio_seep_bc.png``.
    """
    from studio.editors import SeepBcEditor

    data = _load(SEEP04_STORM)
    dlg = SeepBcEditor().build(data, None, select=(0, SEEP04_BC_ROW))
    dlg.resize(1080, 560)
    return _grab(dlg, "seep04_studio_seep_bc_series.png")


def _seep04_frames():
    """March the storm model once and return (bundle, times in days).

    The run is the page's own: the shipped file on the mesh shipped beside it,
    through ``SeepRunner`` — the same call the Run button makes — so every frame
    under the play bar is a frame the reader will have.
    """
    from studio.runners import SeepRunner

    data = _load(SEEP04_STORM)
    mesh = data["mesh"]                  # the sidecar beside the workbook
    runner = SeepRunner(data, {"mode": "transient"})
    bundle, err = {}, {}
    runner.succeeded.connect(lambda b: bundle.update(b))
    runner.failed.connect(lambda m: err.setdefault("msg", m))
    with contextlib.redirect_stdout(io.StringIO()):
        runner._run_transient(data, mesh)
    if err:
        raise RuntimeError("seep04 play bar: transient run failed: %s" % err["msg"])
    times = [float(f["time"]) / SEEP04_DAY for f in bundle["frames"]]
    return bundle, times


def seep04_playbar():
    """The **Seep · Transient** results tab at the two instants the page reads.

    One march, two grabs, so the pair is the same run and the same color scale. The
    display options are the transient panel's defaults: no flow lines (a
    storage-release state has no flow net), the instantaneous water levels on, and
    velocity vectors, which is how a transient frame's flow direction is read.
    """
    from studio.transient import TransientSeepView

    bundle, times = _seep04_frames()
    opts = {"variable": "head", "levels": 12, "flowlines": False,
            "vectors": True, "phreatic": True, "show_bc_levels": True}
    view = TransientSeepView()
    # The canvas sizes its figure to the viewport, and this dam is four times as
    # wide as it is tall, so a tall view leaves the frame stranded in white space.
    view.resize(1000, 460)
    view.set_frames(bundle["seep_data"], bundle["frames"],
                    opts_getter=lambda: opts, style_getter=lambda: None,
                    keep_index=False)
    view.show()
    _settle()
    written = []
    for day in SEEP04_FRAME_DAYS:
        view.set_index(min(range(len(times)), key=lambda i: abs(times[i] - day)))
        _settle()
        view.canvas._render_current()      # force the raster into the scene
        _settle()
        name = "seep04_studio_playbar_day%g.png" % day
        out = os.path.join(OUT_DIR, name)
        view.grab().save(out)
        print("-> %s" % name)
        written.append(out)
    view.close()
    return written


SHOTS.update({
    "seep04_seep_bc": seep04_seep_bc,
    "seep04_seep_bc_dry": seep04_seep_bc_dry,
    "seep04_run_seep": seep04_run_seep,
    "seep04_transient_editor": seep04_transient_editor,
    "seep04_seep_bc_series": seep04_seep_bc_series,
    "seep04_playbar": seep04_playbar,
})


# --------------------------------------------------------------------------- #
# FEM-1 — Strength Reduction Basics
# --------------------------------------------------------------------------- #
FEM01_START = os.path.join(REPO_ROOT,
                           "docs/tutorials/files/xslope_ssrm_embankment_start.xlsx")
FEM01_DONE = os.path.join(REPO_ROOT,
                          "docs/tutorials/files/xslope_ssrm_embankment.xlsx")


def _fem_only(dlg):
    """Untick every usage toggle but FEM, the mirror of ``_lem_only``.

    The FEM band is not a band of its own: unit weight, the strength option and
    c/φ are shared with the limit-equilibrium set, so ticking FEM alone still
    shows the whole material — with E and ν, which is what the page's step adds,
    at the right of the row instead of forty columns away.
    """
    toggles = getattr(dlg, "_toggles", None) or {}
    for tag, cb in toggles.items():
        cb.setChecked(tag == "fem")
    return dlg


def _fem01_meshed(path=FEM01_DONE):
    """The completed model with the tutorial's own mesh attached.

    The mesh is BUILT here rather than read from a sidecar: neither tutorial file
    ships one, because building it is a step the page teaches. Studio's Run FEM
    action is unreachable without a mesh, so the dialog is photographed in the
    state the Build Mesh step leaves behind.

    The element type and size are the COMPLETED file's, whichever model is being
    meshed: the starter declares neither (the reader types them into Build Mesh),
    and photographing its Run FEM dialog on a different discretization would put
    two meshes in one tutorial.
    """
    from xslope.mesh import (build_mesh_from_polygons, extract_size_regions,
                             get_material_polygons)

    done = _load(FEM01_DONE)
    data = done if path == FEM01_DONE else _load(path)
    with contextlib.redirect_stdout(io.StringIO()):
        data["mesh"] = build_mesh_from_polygons(
            get_material_polygons(data), done["target_size"], done["element_type"],
            size_regions=extract_size_regions(data))
    return data


def fem01_materials():
    """The materials editor, table view, FEM columns: the row the page's second
    step completes.

    Photographed on the COMPLETED file, so the figure is the state the reader is
    working toward — E = 2,088,500 psf and ν = 0.3 filled in beside the strength
    the limit-equilibrium run already used. The window reaches through ``nu``,
    the last column this problem fills.
    """
    from studio.editors import MaterialsEditor

    dlg = _fem_only(MaterialsEditor().build(_load(FEM01_DONE), None))
    return _grab(_mat_table(dlg, through="nu"), "fem01_studio_materials.png")


def fem01_run_lem():
    """Run LEM on the STARTER — the model with no elastic constants at all.

    The page opens on a factor of safety by slices, and this is the figure that
    says why it can: the checks column beside the controls is clean and **Run** is
    enabled on a material whose E and ν cells are empty, because neither is a
    limit-equilibrium input. The same file will not run the finite element engine
    until they are filled, which is the next shot's subject.
    """
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(FEM01_START))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "fem01_studio_run_lem.png")


def fem01_build_mesh():
    """Build Mesh set to the tutorial's mesh: tri6, auto-sizing off, 3.5 ft.

    Auto-size is unticked so the target size box is live — the completed file
    declares 3.5, and a declared size is what turns auto-sizing off (see
    ``MainWindow._file_defaults``), so this is the dialog the reader's own file
    opens. tri6 is the element type the dialog already defaults to; the page's
    point is that the default is quadratic and must stay that way.
    """
    from studio.dialogs import BuildMeshDialog

    data = _load(FEM01_DONE)
    dlg = BuildMeshDialog(defaults={"element_type": data["element_type"],
                                    "target_size": float(data["target_size"]),
                                    "auto_size": False})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "fem01_studio_build_mesh.png")


def fem01_run_fem():
    """The Run FEM dialog on the meshed model, as the reader presses **Run**.

    SSRM with the bracket the page walks — F min 1.0, F max 2.0 — the 0.01
    bisection tolerance, and the rest at the dialog's own defaults: rollers on the
    sides, no K0 initialization, non-convergence as the failure criterion, and the
    at-failure capture on with its 0.15 margin, which is what produces the
    mechanism the results figures draw.
    """
    from studio.dialogs import RunFemDialog

    data = _fem01_meshed()
    dlg = RunFemDialog(defaults={"analysis": "ssrm", "F_min": 1.0, "F_max": 2.0,
                                 "tolerance": 0.01},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    return _grab(_as_in_the_window(dlg), "fem01_studio_run_fem.png")


def fem01_run_fem_no_elastic():
    """The same dialog on the STARTER, meshed but with E and ν still blank.

    **Run** is disabled and the checks column names both missing constants. This
    is the page's transition figure: the limit-equilibrium run above needed
    neither, and the finite element run refuses without them.
    """
    from studio.dialogs import RunFemDialog

    data = _fem01_meshed(FEM01_START)
    dlg = RunFemDialog(defaults={"analysis": "ssrm", "F_min": 1.0, "F_max": 2.0,
                                 "tolerance": 0.01},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    return _grab(_as_in_the_window(dlg), "fem01_studio_run_fem_no_elastic.png")


SHOTS.update({
    "fem01_materials": fem01_materials,
    "fem01_run_lem": fem01_run_lem,
    "fem01_build_mesh": fem01_build_mesh,
    "fem01_run_fem": fem01_run_fem,
    "fem01_run_fem_no_elastic": fem01_run_fem_no_elastic,
})


# --------------------------------------------------------------------------- #
# FEM-2 — Reinforcement: LEM against FEM
# --------------------------------------------------------------------------- #
FEM02_START = os.path.join(REPO_ROOT,
                           "docs/tutorials/files/xslope_reinforced_slope_start.xlsx")
FEM02_DONE = os.path.join(REPO_ROOT,
                          "docs/tutorials/files/xslope_reinforced_slope.xlsx")
#: The line whose detail panel is photographed: the most heavily loaded of the six.
FEM02_DETAIL_LINE = "Line 5"


def _fem02_meshed(path=FEM02_DONE):
    """The model with the tutorial's own mesh attached — the state the Build Mesh
    step leaves behind, and the only state Studio's Run FEM action is reachable in.

    The element type and target size are the COMPLETED file's whichever model is
    meshed, and the reinforcement lines go in as constraint lines so the bars land
    on mesh edges, exactly as ``studio.runners.MeshWorker`` does it. **Refine thin
    zones is off**, which is what the page instructs: the dialog's own default is
    on, and on this section it moves the mesh from 2,101 elements to 5,096 and the
    peak-residual factor of safety from 1.5117 to 1.4414.
    """
    from xslope.mesh import (build_mesh_from_polygons,
                             extract_constraint_line_geometry,
                             extract_size_regions, get_material_polygons)

    done = _load(FEM02_DONE)
    data = done if path == FEM02_DONE else _load(path)
    lines, _n_reinf, _n_pile = extract_constraint_line_geometry(data)
    with contextlib.redirect_stdout(io.StringIO()):
        data["mesh"] = build_mesh_from_polygons(
            get_material_polygons(data, reinf_lines=lines), done["target_size"],
            done["element_type"], lines=lines or None,
            element_size_1d=done.get("element_size_1d"),
            size_regions=extract_size_regions(data))
    return data


def fem02_materials():
    """The materials editor, table view, FEM columns, AFTER the elastic pair is
    entered — the state the page's Materials step leaves behind.

    The starter delivers both soils with E and nu blank, so this is the filled
    state the reader is working toward, photographed on the COMPLETED file the
    way FEM-1's ``fem01_studio_materials`` is. The blank state is not shot: the
    Run FEM refusal above it is what shows the reader the cells are empty.
    """
    from studio.editors import MaterialsEditor

    dlg = _fem_only(MaterialsEditor().build(_load(FEM02_DONE), None))
    return _grab(_mat_table(dlg, through="nu"), "fem02_studio_materials.png")


def fem02_reinforce_blank():
    """The reinforcement table as the STARTER delivers it: six lines with their
    geometry, tensile capacity and pullout lengths, and Tres, E and Area empty.

    Only the FEM toggle is ticked: the table then hides the LEM-only Type, Dir
    and Appl, keeps the columns both engines read, and adds the FEM-only columns
    at the right. The frame runs to the last of them, Jred, so every column the
    toggle shows is in the shot.
    """
    from studio.editors import ReinforcementEditor

    dlg = ReinforcementEditor().build(_load(FEM02_START), None)
    for tag, cb in (getattr(dlg, "_toggles", None) or {}).items():
        cb.setChecked(tag == "fem")
    return _grab(_line_table(dlg, through="jred"),
                 "fem02_studio_reinforce_blank.png")


def fem02_reinforce_filled():
    """The same table on the COMPLETED file — Tres, E and Area entered on all six
    lines. The state the reader is working toward, beside the blank one."""
    from studio.editors import ReinforcementEditor

    dlg = ReinforcementEditor().build(_load(FEM02_DONE), None)
    for tag, cb in (getattr(dlg, "_toggles", None) or {}).items():
        cb.setChecked(tag == "fem")
    return _grab(_line_table(dlg, through="jred"),
                 "fem02_studio_reinforce_filled.png")


def fem02_build_mesh():
    """Build Mesh set to the tutorial's mesh: tri6, auto-sizing off, 2 ft, and
    **Refine thin zones unticked**.

    The last of those is the only box on this dialog the page asks the reader to
    change from its default. The shell is a 1.19 ft facing band, thinner than one
    element at 2 ft, so the refinement fires on it — and the mesh it produces is a
    different answer, not a better-resolved version of this one.
    """
    from studio.dialogs import BuildMeshDialog

    data = _load(FEM02_DONE)
    dlg = BuildMeshDialog(defaults={"element_type": data["element_type"],
                                    "target_size": float(data["target_size"]),
                                    "auto_size": False,
                                    "refine_thin_zones": False})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "fem02_studio_build_mesh.png")


def fem02_run_fem():
    """Run FEM on the meshed completed model, with the checks column beside it.

    SSRM over the dialog's own bracket, and everything else at the dialog's own
    defaults — including **Max iterations per trial**, which opens at 12,000. The
    budget is where the automatic extension starts rather than where a trial dies,
    so the reader changes nothing here.
    """
    from studio.dialogs import RunFemDialog

    data = _fem02_meshed()
    dlg = RunFemDialog(defaults={"analysis": "ssrm", "F_min": 1.0, "F_max": 2.0,
                                 "tolerance": 0.01},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    return _grab(_as_in_the_window(dlg), "fem02_studio_run_fem.png")



def fem02_details():
    """The 1D Details panel on the most heavily loaded line of the peak-residual
    run — the axial force along the bar over its capacity envelope, and the bond
    transfer rate under it.

    The run is made HERE rather than read from a sidecar: neither tutorial file
    ships companions, so the panel is photographed on a solve at the page's own
    settings (tri6 at 2 ft with the thin-zone refinement off, the dialog's
    bracket, 12,000 iterations a trial). That costs about two minutes.
    """
    from studio.fem_details_dialog import FemDetailsDialog
    from PySide6.QtCore import Qt
    from xslope.fem import build_fem_data, solve_ssrm

    data = _fem02_meshed()
    fem_data = build_fem_data(data, data["mesh"])
    with contextlib.redirect_stdout(io.StringIO()):
        result = solve_ssrm(fem_data, F_min=1.0, F_max=2.0, tolerance=0.01,
                            debug_level=0, failure_criterion="non_convergence",
                            max_iterations=12000)
    dlg = FemDetailsDialog(fem_data, result["last_solution"], data,
                           model_path=FEM02_DONE,
                           failure_solution=result.get("failure_solution"))
    dlg.resize(1140, 660)
    for row in range(dlg.list.count()):
        entry = dlg.list.item(row).data(Qt.UserRole)
        if entry and entry["label"] == FEM02_DETAIL_LINE:
            dlg.list.setCurrentRow(row)
            break
    return _grab(dlg, "fem02_studio_1d_details.png")


SHOTS.update({
    "fem02_materials": fem02_materials,
    "fem02_reinforce_blank": fem02_reinforce_blank,
    "fem02_reinforce_filled": fem02_reinforce_filled,
    "fem02_build_mesh": fem02_build_mesh,
    "fem02_run_fem": fem02_run_fem,
    "fem02_details": fem02_details,
})


# --------------------------------------------------------------------------- #
# FEM-4 — Piles: LEM against FEM
# --------------------------------------------------------------------------- #
#: The discrete row: one model, two sample pages.  The page links the
#: limit-equilibrium copy and enters the mesh and the bracket by hand, so every
#: dialog below is photographed on a mesh built here at the page's own settings
#: rather than on a committed companion.
FEM04_PILES = os.path.join(REPO_ROOT, "docs/lem/files/xslope_piles.xlsx")
#: The continuous wall: the completed file of the page's second half, written by
#: ``tools/build_pile_wall_tutorial.py`` on the same slope.
FEM04_WALL_DONE = os.path.join(REPO_ROOT,
                               "docs/tutorials/files/xslope_pile_wall.xlsx")
#: The mesh the page builds for both models, and the finer 1D element size its
#: optional refinement step enters.
FEM04_ELEMENT_TYPE = "tri6"
FEM04_TARGET_SIZE = 2.0
FEM04_REFINED_1D = 0.5
#: The strength-reduction settings the page runs every trial at.  The bracket
#: reaches 2.0 because the socketed runs stand at 1.6 and above; everything else
#: is the dialog as it opens.
FEM04_BRACKET = (1.0, 2.0)
FEM04_TOLERANCE = 0.01
FEM04_MAX_ITERATIONS = 12000
FEM04_CRITERION = "non_convergence"


def _fem04_meshed(path, element_size_1d=None):
    """The model with a mesh attached — the state Build Mesh leaves behind, and
    the only state Studio's Run FEM action is reachable in.

    The mesh is built at the page's own settings, tri6 at 2 ft, with the pile or
    wall lines carried in as constraint lines.
    """
    from xslope.mesh import (build_mesh_from_polygons,
                             extract_constraint_line_geometry,
                             extract_point_constraints,
                             extract_size_regions, get_material_polygons)

    data = _load(path)
    lines, _n_reinf, _n_pile = extract_constraint_line_geometry(data)
    with contextlib.redirect_stdout(io.StringIO()):
        data["mesh"] = build_mesh_from_polygons(
            get_material_polygons(data, reinf_lines=lines),
            FEM04_TARGET_SIZE, FEM04_ELEMENT_TYPE, lines=lines or None,
            element_size_1d=element_size_1d,
            point_constraints=extract_point_constraints(data),
            size_regions=extract_size_regions(data))
    return data


def fem04_piles_table():
    """The two pile rows with BOTH usage bands shown — every column the two
    engines read, side by side.

    E is given on both rows and I and Area are blank: the beam formulation
    computes the section constants from the diameter when those cells are empty,
    and then divides EA and EI by the spacing.  So the pair of cells the finite
    element engine ultimately reads its stiffness from is D and S, which the
    editor shows in both bands, uncolored, the way it shows the reinforcement
    editor's Spacing.  Both bands are photographed rather than FEM alone because
    the subject is one row read two ways: the same D and S feed the Ito & Matsui
    force on the left and the smeared beam section on the right.

    The table is taken out to Tip, the last column, because the page's spacing
    section turns on what Head and Tip are set to.
    """
    from studio.editors import PilesEditor

    dlg = PilesEditor().build(_load(FEM04_PILES), None)
    for _tag, cb in (getattr(dlg, "_toggles", None) or {}).items():
        cb.setChecked(True)
    return _grab(_line_table(dlg, through="tip_fixity"),
                 "fem04_studio_piles_table.png")


def fem04_run_fem_piles():
    """Run FEM on the meshed pile model: strength reduction over the page's
    bracket, with the checks column beside it."""
    from studio.dialogs import RunFemDialog

    data = _fem04_meshed(FEM04_PILES)
    dlg = RunFemDialog(defaults={"analysis": "ssrm",
                                 "F_min": FEM04_BRACKET[0],
                                 "F_max": FEM04_BRACKET[1],
                                 "tolerance": FEM04_TOLERANCE},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "fem04_studio_run_fem_piles.png")


def fem04_wall_row():
    """The one row the reader adds, in the editor's table view: the wall's two
    endpoints, its axial and bending section constants entered directly, spacing
    1, a moment capacity, and D and Vcap left empty.

    FEM band only: this section runs the strength reduction and nothing else, so
    the limit equilibrium cells (H, Appl) are not shown.  D, S, Vcap and Mcap
    apply to both engines and stay.  The table reaches Tip, which is the cell the
    page's second run changes.
    """
    from studio.editors import PilesEditor

    dlg = _fem_only(PilesEditor().build(_load(FEM04_WALL_DONE), None))
    return _grab(_line_table(dlg, through="tip_fixity"),
                 "fem04_studio_wall_row.png")


def fem04_build_mesh_1d():
    """Build Mesh with the page's optional refinement entered: tri6 at 2 ft, and
    a 1D element size of 0.5 ft.

    The 1D size box is the only one the refinement step changes.  Left blank it
    follows the mesh element size, which is what every other run on the page
    uses.  Every other control is left at the dialog's own default, Refine thin
    zones included: this section carries one material, so the thin-zone plan is
    empty and the box changes nothing.
    """
    from studio.dialogs import BuildMeshDialog

    dlg = BuildMeshDialog(defaults={"element_type": FEM04_ELEMENT_TYPE,
                                    "target_size": FEM04_TARGET_SIZE,
                                    "auto_size": False,
                                    "element_size_1d": FEM04_REFINED_1D})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "fem04_studio_build_mesh_1d.png")


def fem04_run_fem_wall():
    """Run FEM on the meshed wall model, at the bracket the page's numbers are
    measured over."""
    from studio.dialogs import RunFemDialog

    data = _fem04_meshed(FEM04_WALL_DONE)
    dlg = RunFemDialog(defaults={"analysis": "ssrm",
                                 "F_min": FEM04_BRACKET[0],
                                 "F_max": FEM04_BRACKET[1],
                                 "tolerance": FEM04_TOLERANCE},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "fem04_studio_run_fem_wall.png")


SHOTS.update({
    "fem04_piles_table": fem04_piles_table,
    "fem04_run_fem_piles": fem04_run_fem_piles,
    "fem04_wall_row": fem04_wall_row,
    "fem04_build_mesh_1d": fem04_build_mesh_1d,
    "fem04_run_fem_wall": fem04_run_fem_wall,
})


# --------------------------------------------------------------------------- #
# FEM-5 — A Rock Slope on Its Joints
#
# Three dialogs, one for each thing the page asks the reader to do that a
# worksheet cannot show: type two joint lines into the joints editor, run the
# strength reduction at the settings a jointed model needs, and describe a whole
# column set in one form instead of typing forty lines.
# --------------------------------------------------------------------------- #
FEM05_SLAB = os.path.join(REPO_ROOT,
                          "docs/tutorials/files/xslope_rock_joints.xlsx")
FEM05_TOPPLE = os.path.join(REPO_ROOT,
                            "docs/tutorials/files/xslope_rock_toppling.xlsx")
#: The mesh the page builds for both halves: quadratic triangles at 1.5 m.
FEM05_ELEMENT_TYPE = "tri6"
FEM05_TARGET_SIZE = 1.5
#: Run FEM, as the page has the reader set it.  The failure criterion is NOT in
#: this list, and that is the point of the shot: the dialog opens on Hybrid by
#: itself when the model it is given carries a joint, so what is photographed is
#: the choice the reader does not have to make.  The bracket and the tolerance are
#: the dialog's own; the sweep budget is raised to 100,000, which is the model
#: checks' floor for a jointed model and the box's own ceiling.
FEM05_BRACKET = (1.0, 2.0)
FEM05_TOLERANCE = 0.01
FEM05_MAX_ITERATIONS = 100000
#: The set the page's second half builds: 110 degrees is 70 degrees dipping INTO
#: the face, at 1.5 m centers, over the joint region the polygon sheet carries.
FEM05_SET = {"name": "col", "dip": "110", "spacing": "1.5", "offset": "1.25"}
FEM05_REGION = "Toppling zone"


def _fem05_meshed(path):
    """The model with a SPLIT mesh attached — the state Build Mesh leaves behind,
    and the only state Studio's Run FEM action is reachable in.

    ``extract_joint_options`` is what makes it a jointed mesh rather than a mesh
    with lines drawn on it: it tells the mesher which constraint lines to split
    along.  Run FEM's own dialog reads the same function to decide which failure
    criterion to open on, so a shot taken on a mesh built without it would
    photograph the wrong default.
    """
    from xslope.mesh import (build_mesh_from_polygons,
                             extract_constraint_line_geometry,
                             extract_joint_options,
                             extract_point_constraints,
                             extract_size_regions, get_material_polygons)

    data = _load(path)
    lines, _n_reinf, _n_pile = extract_constraint_line_geometry(data)
    with contextlib.redirect_stdout(io.StringIO()):
        data["mesh"] = build_mesh_from_polygons(
            get_material_polygons(data, reinf_lines=lines),
            FEM05_TARGET_SIZE, FEM05_ELEMENT_TYPE, lines=lines or None,
            element_size_1d=data.get("element_size_1d"),
            point_constraints=extract_point_constraints(data),
            size_regions=extract_size_regions(data),
            joint_lines=extract_joint_options(data))
    return data


def fem05_joints_editor():
    """The joints editor, table view, with the two lines of part 1 in it.

    The table is taken out to Jred, its last column, rather than to the last
    column the two rows fill.  Everything past t_cut is BLANK on both rows and the
    page is telling the reader to leave it blank — the normal and shear
    stiffnesses derived from the rock around the joint, the strength reduction
    reducing the joint with it — so a shot cut off at t_cut would photograph a
    table whose empty cells are the instruction.

    No usage band is set: every field of a joint line is FEM-only, so the editor
    shows one band and there is nothing to untick.
    """
    from studio.editors import JointsEditor

    dlg = JointsEditor().build(_load(FEM05_SLAB), None)
    return _grab(_grow_preview(_line_table(dlg, through="jred"), 140),
                 "fem05_studio_joints_editor.png")


def fem05_run_fem():
    """Run FEM on the meshed slab model, at the page's settings.

    Only the bracket, the tolerance and the sweep budget are passed.  The failure
    criterion is left to the dialog, which opens a jointed model on Hybrid and
    every other model on Non-convergence, so the shot shows the reader the box
    already reading what their model needs.
    """
    from studio.dialogs import RunFemDialog

    data = _fem05_meshed(FEM05_SLAB)
    dlg = RunFemDialog(defaults={"analysis": "ssrm",
                                 "F_min": FEM05_BRACKET[0],
                                 "F_max": FEM05_BRACKET[1],
                                 "tolerance": FEM05_TOLERANCE,
                                 "max_iterations": FEM05_MAX_ITERATIONS},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "fem05_studio_run_fem.png")


def fem05_build_network():
    """Build network, describing the column set the page's second half generates.

    The dialog is opened on the model as it stands BEFORE the set exists — the
    base plane and nothing else — because that is the state the reader is in when
    they press the button, and because a dialog opened on the finished file would
    have to name the set something other than ``col`` to avoid writing over the
    rows already there.

    ``_flush`` is called rather than waited on: the preview and the count are
    regenerated on a debounce, and reading them back flushes the timer.
    """
    from studio import network_dialog
    from studio.network_dialog import BuildNetworkDialog

    data = _load(FEM05_TOPPLE)
    # The base plane is the hand-entered row the builder puts first; the rows
    # after it are the set this dialog is being photographed describing.
    data["joint_lines"] = [dict(data["joint_lines"][0])]
    # The dialog reopens on whatever this session last built (see _LAST_SET), so
    # a capture clears it: the shot has to be of the page's set, not of the last
    # one some other producer in this process happened to describe.
    network_dialog._LAST_SET = None

    dlg = BuildNetworkDialog(data, data["joint_lines"], None)
    dlg._name.setText(FEM05_SET["name"])
    dlg._kind.setCurrentIndex(0)                       # Parallel set
    edits = dlg._param_edits["parallel"]
    for key in ("dip", "spacing", "offset"):
        edits[key].setText(FEM05_SET[key])
    region = "Joint region: %s" % FEM05_REGION
    index = [dlg._region.itemText(i) for i in range(dlg._region.count())]
    dlg._region.setCurrentIndex(index.index(region))
    dlg._prop_edits["c"].setText("0")
    dlg._prop_edits["phi"].setText("35")
    dlg._flush()
    # The dialog opens at the height its form asks for capped by the screen, and
    # an offscreen screen is not the reader's: the property group — the c and phi
    # the page has the reader type — falls below the scroll. The height is grown
    # by the form's own measured deficit, the idiom ``_list_view`` uses.
    dlg.show()
    _settle()
    scroll = dlg._form_scroll
    # Twice, for the reason ``_mat_table`` gives: the chrome measured against the
    # opening dialog is not the chrome of the taller one the first pass produces,
    # and one pass leaves the last row of the property grid under the scroll.
    for _ in range(3):
        deficit = max(0, scroll.widget().sizeHint().height()
                      - scroll.viewport().height())
        if not deficit:
            break
        dlg.resize(dlg.width(), dlg.height() + deficit)
        _settle()
    out = _grab(dlg, "fem05_studio_build_network.png")
    network_dialog._LAST_SET = None      # a capture leaves no session state behind
    print("   %s -> %d trace(s): %s"
          % (region, len(dlg.result_rows()), dlg._status.text()))
    return out


SHOTS.update({
    "fem05_joints_editor": fem05_joints_editor,
    "fem05_run_fem": fem05_run_fem,
    "fem05_build_network": fem05_build_network,
})


# --------------------------------------------------------------------------- #
# COMBO-1 — Seepage into Stability
#
# The reader opens a finished file and runs it three ways, so these shots
# photograph the three run dialogs and the one table that connects them: the
# materials sheet's pore-pressure column, which is what makes a seepage solution
# reach a stability run at all.
#
# Every dialog is photographed on a model that has been meshed AND solved for
# seepage, because that is the state the reader is in when each one is opened —
# and because the checks column is the subject of half of them: a material set to
# u = seep with no solved field is an error that blocks the run.
# --------------------------------------------------------------------------- #
COMBO01 = os.path.join(REPO_ROOT, "docs/tutorials/files/xslope_johnson_res.xlsx")
#: Build Mesh at the dialog's own defaults — quadratic triangles, auto-sizing on,
#: 100 divisions across the 750 ft section.
COMBO01_MESH = {"element_type": "tri6", "auto_size": True, "size_divisions": 100,
                "target_size": 7.5}
COMBO01_METHOD = "spencer"
COMBO01_SLICES = 40
COMBO01_BRACKET = (1.0, 2.0)
COMBO01_TOLERANCE = 0.01

_combo01_cache = {}


def _combo01_solved():
    """The workbook with the tutorial's mesh built on it and the seepage solution
    attached, exactly as the reader's session carries it after the seepage run.

    Built here rather than read from a companion file: the tutorial copy of the
    workbook ships no sidecars, because building the mesh and solving the seepage
    are the first two steps the page teaches. Cached, because three dialogs are
    photographed on the same state and the solve is not free.
    """
    if "data" not in _combo01_cache:
        from xslope.mesh import (build_mesh_from_polygons, extract_size_regions,
                                 get_material_polygons)
        from xslope.seep import (apply_steady_stability_field, build_seep_data,
                                 run_seepage_analysis)

        data = _load(COMBO01)
        with contextlib.redirect_stdout(io.StringIO()):
            data["mesh"] = build_mesh_from_polygons(
                get_material_polygons(data), COMBO01_MESH["target_size"],
                COMBO01_MESH["element_type"],
                size_regions=extract_size_regions(data))
            seep_data = build_seep_data(data["mesh"], data)
            solution = run_seepage_analysis(seep_data, tol=1e-4, max_iter=400)
            apply_steady_stability_field(data, solution, bc=1)
        _combo01_cache["data"] = data
    return _combo01_cache["data"]


def combo01_build_mesh():
    """Build Mesh with nothing changed: quadratic triangles, auto-sizing on, 100
    divisions.

    The element type is the shot's subject. It is the dialog's own default, and on
    this file it is also a requirement rather than a preference — the same mesh
    goes on to carry the strength reduction, which linear elements cannot run
    honestly.
    """
    return _grab(_build_mesh_dialog(COMBO01_MESH), "combo01_studio_build_mesh.png")


def combo01_run_seep():
    """Run Seepage on the meshed dam, at the dialog's own two defaults."""
    from studio.dialogs import RunSeepDialog

    data = _load(COMBO01)
    dlg = RunSeepDialog(defaults={"tol": 1e-4, "max_iter": 400}, slope_data=data,
                        has_bc2=bool((data.get("seepage_bc2") or {})
                                     .get("specified_heads")),
                        has_tseep=bool(data.get("tseep")))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "combo01_studio_run_seep.png")


def combo01_materials():
    """The three zones in table view with the LEM columns showing — the shot the
    page's hinge is read off.

    The **u** column is the subject: all three rows read `seep`, which is what
    sends the solved seepage field to every slice base and every Gauss point.
    The LEM band rather than the seepage band, because u is a stability input —
    it says what the stability engines do with a field the seepage run produced,
    and a row left on `none` runs the same seepage solve and then ignores it.
    """
    from studio.editors import MaterialsEditor

    dlg = _lem_only(MaterialsEditor().build(_load(COMBO01), None))
    return _grab(_mat_table(dlg, through="u"), "combo01_studio_materials.png")


def combo01_run_lem():
    """Run LEM on the solved model, with Method set to Spencer — the one field
    the page changes from the dialog's defaults.

    Photographed with the seepage solution attached, so the checks column is
    clean. The same dialog on the same file before the seepage run carries an
    error instead: three materials read u = seep and there is no field for them
    to read.
    """
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": COMBO01_METHOD,
                                 "analysis": "auto_search",
                                 "num_slices": COMBO01_SLICES},
                       slope_data=_combo01_solved())
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "combo01_studio_run_lem.png")


def combo01_run_fem():
    """Run FEM on the same solved model, at the dialog's own defaults: strength
    reduction over [1.0, 2.0], a 0.01 bisection tolerance, 12,000 iterations a
    trial, rollers on the sides and non-convergence as the failure criterion.

    Nothing here names the seepage solution, which is the point: the pore
    pressures reach the Gauss points through the materials' own u column, and the
    run dialog has no water control of its own.
    """
    from studio.dialogs import RunFemDialog

    data = _combo01_solved()
    dlg = RunFemDialog(defaults={"analysis": "ssrm", "F_min": COMBO01_BRACKET[0],
                                 "F_max": COMBO01_BRACKET[1],
                                 "tolerance": COMBO01_TOLERANCE},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "combo01_studio_run_fem.png")


#: The solved companion of COMBO-1's workbook (tools/build_combo01_solved.py): the
#: same model with its mesh, seepage field and strength-reduction solution beside
#: it, under the sidecar names Studio restores on open.
COMBO01_SOLVED = os.path.join(REPO_ROOT,
                              "docs/tutorials/files/xslope_johnson_res_solved.xlsx")


@studio_settings.isolated
def combo01_fem_pore_pressure():
    """The **FEM · Mesh** tab after the strength reduction, with **Pore pressure**
    ticked: the water the run was given, read off its elements.

    The whole window, so the reader sees where the view is: the tab, and the
    Display panel with the box ticked. The window is brought to the state the
    page's own sequence leaves, in the page's order, so the tab row is the
    reader's: the workbook opened with its mesh (and the Mesh tabs it brings) and
    its steady seepage field; the u-column edit and its Undo, which leave Redo
    live on the toolbar; the page's Spencer search, through the Run LEM dialog's
    own options and Studio's own run path, which adds the LEM · Search and LEM ·
    Solution tabs; then the strength reduction's result, which adds FEM ·
    Solution. Every file is the solved companion's
    (tools/build_combo01_solved.py), copied under the reader's file name into a
    scratch folder (opening a workbook in Studio can write beside it, so never
    the shipped one). The mesh and seepage field are the page's own; the strength
    reduction is restored from the companion's sidecars rather than re-run, by
    the call Studio makes on open. It is the same run the page makes (same mesh,
    same bracket, FS 1.262), and the pore pressure this view draws is its input,
    the same at every F and in either field state.

    The display options are the panel's own defaults apart from the box;
    the assistant dock is hidden and the log cleared, as in ``_main_window``; the
    status bar reads what a finished strength reduction leaves there.
    """
    import glob
    import shutil
    import tempfile

    from studio.dialogs import RunLemDialog
    from studio.main_window import MODES, MainWindow

    name = "combo01_studio_fem_pore_pressure.png"
    modes = [m[0] for m in MODES]
    src = os.path.splitext(COMBO01_SOLVED)[0]
    with tempfile.TemporaryDirectory() as tmp:
        # The reader's file name; the strength-reduction sidecars stay out of the
        # folder until the page's FEM step, so the open restores none of them.
        stem = os.path.join(tmp, os.path.splitext(os.path.basename(COMBO01))[0])
        held = []
        for f in glob.glob(src + "*"):
            dst = stem + f[len(src):]
            if f[len(src):].startswith("_fem"):
                held.append((f, dst))
            else:
                shutil.copy(f, dst)
        win = MainWindow()
        win.resize(1500, 950)
        win.open_path(stem + ".xlsx")
        for dock in ("assistant_dock", "chat_dock", "ai_dock"):
            d = getattr(win, dock, None)
            if d is not None:
                d.hide()
        win.show()
        _settle()
        mesh = win.doc.slope_data.get("mesh")
        if mesh is None or not win.doc.results.get("seep_solutions"):
            raise RuntimeError("combo01_fem_pore_pressure: the copy opened without "
                               "its mesh and seepage solution")
        _settle()

        # The page's u-column step: every material set to none (one Materials
        # edit, as the editor commits it), then Edit → Undo. Its search with
        # u = none is not repeated: the Undo clears that result and its tabs. What
        # the step leaves is the toolbar's Redo, live.
        win.doc.begin_edit("Edit Materials")
        for m in win.doc.slope_data["materials"]:
            m["u"] = "none"
        win.doc.commit_edit()
        _settle()
        win.act_undo.trigger()
        _settle()
        if ([m["u"] for m in win.doc.slope_data["materials"]] != ["seep"] * 3
                or not win.doc.results.get("seep_solutions")
                or not win.doc.can_redo()):
            raise RuntimeError("combo01_fem_pore_pressure: the u edit and its "
                               "Undo did not leave the page's state")

        # The page's limit equilibrium run: Run LEM's own options, Spencer and
        # Auto search, through the path the dialog's Run button takes.
        win.set_mode_index(modes.index("LEM"))
        _settle()
        dlg = RunLemDialog(win, defaults=win._file_defaults("lem"),
                           slope_data=win.doc.slope_data, document=win.doc,
                           transient=win.transient_solution(),
                           current_time=win.transient_current_time())
        dlg.method.setCurrentIndex(dlg.method.findData(COMBO01_METHOD))
        dlg.analysis.setCurrentIndex(dlg.analysis.findData("auto_search"))
        opts = dlg.options()
        win._last_lem_opts = opts
        win._lem_search_tols = dlg.search_tolerances()
        dlg.deleteLater()
        with contextlib.redirect_stdout(io.StringIO()):
            win._start_lem(opts)
            t0 = time.time()
            while win._runner is not None:
                _app.processEvents()
                time.sleep(0.05)
                if time.time() - t0 > 600:
                    raise RuntimeError("combo01_fem_pore_pressure: the search ran "
                                       "past 10 minutes")
        lem = win.doc.results.get("lem_solution") or {}
        if not lem.get("results"):
            raise RuntimeError("combo01_fem_pore_pressure: the search left no "
                               "solution")
        print("   Spencer search FS %.4f" % lem["results"]["FS"])

        # The page's finite element run: its result as Studio restores it, then
        # shown the way a finished run shows it (MainWindow._on_fem_succeeded).
        win.set_mode_index(modes.index("FEM"))
        _settle()
        for f, dst in held:
            shutil.copy(f, dst)
        win._restore_fem_sidecar(mesh, stem)
        if win.fem_results_canvas is None:
            raise RuntimeError("combo01_fem_pore_pressure: no FEM solution was "
                               "restored")
        canvas = win.fem_data_canvas
        win.view_tabs.setCurrentWidget(canvas)
        _settle()
        panel = win._display_panels[canvas]
        panel.pore_pressure.setChecked(True)
        _settle()
        canvas._render_timer.stop()
        canvas._render_current()
        win.log.clear()
        from xslope.fem import ssrm_fs_text
        b = win.doc.results["fem_solution"]
        win.statusBar().showMessage(
            f"FEM done — SSRM "
            f"{ssrm_fs_text(b['FS'], bool(b.get('fs_is_lower_bound')))}")
        _settle()
        print("   tabs: %s" % " | ".join(win.view_tabs.tabText(i)
                                         for i in range(win.view_tabs.count())))
        pix = win.grab()
        out = os.path.join(OUT_DIR, name)
        pix.save(out)
        print("-> %s  (%dx%d, offscreen main window)" % (name, pix.width(), pix.height()))
        win.doc._dirty = False
        win.close()
    return out


SHOTS.update({
    "combo01_build_mesh": combo01_build_mesh,
    "combo01_run_seep": combo01_run_seep,
    "combo01_materials": combo01_materials,
    "combo01_run_lem": combo01_run_lem,
    "combo01_run_fem": combo01_run_fem,
    "combo01_fem_pore_pressure": combo01_fem_pore_pressure,
})


# --------------------------------------------------------------------------- #
# COMBO-2 — Rapid Drawdown
#
# Two workbooks, photographed at the point in the page where each dialog is
# opened. The starter's shots carry the piezometric pair and u = piezo; the
# completed model's carry the second boundary set, the schedule and the Run LEM
# dialog with the drawdown checkbox on, where the two stage-time fields appear.
# --------------------------------------------------------------------------- #
COMBO02_START = os.path.join(REPO_ROOT,
                             "docs/tutorials/files/xslope_johnson_rapid_start.xlsx")
COMBO02 = os.path.join(REPO_ROOT,
                       "docs/tutorials/files/xslope_johnson_rapid.xlsx")
#: The mesh the page builds: linear triangles, auto-sizing on, 100 divisions
#: across the 750 ft section.
COMBO02_MESH = {"element_type": "tri3", "auto_size": True, "size_divisions": 100,
                "target_size": 7.5}
COMBO02_METHOD = "spencer"
COMBO02_SLICES = 40

_combo02_cache = {}


def _combo02_solved():
    """The completed workbook with the page's mesh built and BOTH steady fields
    attached — the state the reader is in when Run LEM is opened for the
    two-steady run, and the state the drawdown checks are reported against.

    Cached: two solves and a mesh for one dialog is not free, and the shipped file
    carries no sidecars because solving is what the page teaches.
    """
    if "data" not in _combo02_cache:
        from xslope.mesh import (build_mesh_from_polygons, extract_size_regions,
                                 get_material_polygons)
        from xslope.seep import (apply_steady_stability_field, build_seep_data,
                                 run_seepage_analysis)

        data = _load(COMBO02)
        with contextlib.redirect_stdout(io.StringIO()):
            data["mesh"] = build_mesh_from_polygons(
                get_material_polygons(data), COMBO02_MESH["target_size"],
                COMBO02_MESH["element_type"],
                size_regions=extract_size_regions(data))
            for bc in (1, 2):
                seep_data = build_seep_data(data["mesh"], data, seep_bc=bc)
                solution = run_seepage_analysis(seep_data, tol=1e-4, max_iter=400)
                apply_steady_stability_field(data, solution, bc=bc)
        _combo02_cache["data"] = data
    return _combo02_cache["data"]


#: Widest a preview-bearing editor is photographed at. A docs figure is rendered
#: at 1000 px, so a dialog wider than this is downscaled past the point where its
#: field labels stay legible.
_PREVIEW_MAX_WIDTH = 1400


def _size_preview(dlg, slope_data, width=_PREVIEW_MAX_WIDTH):
    """Size a preview-bearing editor so its canvas carries the section's own aspect.

    The preview figure is drawn to the canvas viewport, so a tall pane on a section
    four times as wide as it is high strands the drawing in white space with the
    padding all in y. Both dimensions are measured off the built dialog rather than
    guessed: the height is the form's own ``sizeHint`` — the table is then never
    clipped and the preview is no taller than it has to be — and the width is
    solved for from two measurements of how much of it the layout gives the
    canvas, so the viewport comes out as close to the section's width-to-height
    ratio as the cap allows.
    """
    dlg.show()
    _settle()
    dlg.resize(dlg.width(), dlg.sizeHint().height())
    _settle()
    samples = []
    for w in (900, width):
        dlg.resize(w, dlg.height())
        _settle()
        samples.append((w, dlg._preview.canvas.view.viewport().width()))
    (w0, v0), (w1, v1) = samples
    xs = [x for x, _ in slope_data["ground_surface"].coords]
    ys = [y for _, y in slope_data["ground_surface"].coords]
    aspect = (max(xs) - min(xs)) / max(1e-9, max(ys) - min(ys))
    want = aspect * dlg._preview.canvas.view.viewport().height()
    slope = (v1 - v0) / float(w1 - w0) if w1 != w0 else 0.0
    target = w1 if slope <= 0 else w0 + (want - v0) / slope
    dlg.resize(int(min(max(target, w0), width)), dlg.height())
    _settle()
    # The form's sizeHint can still leave a visible table scrolling (a tab's table
    # under the preview's toolbar row): grow until every one shows all its rows.
    from PySide6.QtWidgets import QTableView
    for _ in range(60):
        clipped = [t for t in dlg.findChildren(QTableView)
                   if t.isVisible() and t.verticalScrollBar().maximum() > 0]
        if not clipped:
            break
        dlg.resize(dlg.width(), dlg.height() + 8)
        _settle()
    dlg._preview.refresh_now()
    _settle()
    dlg._preview.canvas._render_current()
    _settle()
    return dlg


def combo02_materials():
    """The three zones in table view with the LEM columns showing.

    The **d** and **psi** columns are the subject: only the core carries the pair,
    which is what makes it the one material the drawdown procedure treats as
    undrained. The LEM band, because both columns are read by the limit
    equilibrium engine alone.
    """
    from studio.editors import MaterialsEditor

    dlg = _lem_only(MaterialsEditor().build(_load(COMBO02_START), None))
    return _grab(_mat_table(dlg, through="u"), "combo02_studio_materials.png")


def combo02_piezo():
    """The piezometric editor with **Line 2** active.

    Both lines are on the preview — the active one bold with its vertices, the
    other dimmed — so the pair reads as what it is: one surface at full pool and
    one at the end of the drawdown, six points and five, meeting again downstream
    of the core where the drawdown has not reached.
    """
    from studio.editors import PiezoEditor

    data = _load(COMBO02_START)
    dlg = PiezoEditor().build(data, None)
    dlg._tabs.setCurrentIndex(1)
    _size_preview(dlg, data)
    return _grab(dlg, "combo02_studio_piezo.png", settle=False)


def combo02_seep_bc2():
    """The boundary editor on its **Set 2 (rapid drawdown)** tab, with the
    upstream entry selected.

    Set 2 is the drawn-down steady problem: the residual pool, the tailwater and the
    exit face. Its Type list has no reservoir — a reservoir boundary and a
    series-bound value both belong on Set 1 — which is what the help line above the
    tabs says.
    """
    from studio.editors import SeepBcEditor

    dlg = SeepBcEditor().build(_load(COMBO02), None, select=(1, 0))
    return _grab_bc_clicks(dlg, 1, [("Head 1", (0.0, 100.0), (220.0, 110.0)),
                                    ("Exit face", (380.0, 180.0), (550.0, 100.0)),
                                    ("Head 2", (550.0, 100.0), (750.0, 100.0))],
                           "combo02_studio_seep_bc2.png")


def combo02_seep_bc1():
    """Set 1 of the drawdown model, the full-pool boundaries, with their clicks
    marked: the same three SEEP-2 draws."""
    from studio.editors import SeepBcEditor

    dlg = SeepBcEditor().build(_load(COMBO02), None, select=(0, 0))
    return _grab_bc_clicks(dlg, 0, SEEP02_BC_CLICKS, "combo02_studio_seep_bc1.png")


def combo02_transient():
    """The Transient editor with the pool schedule and BOTH stage times filled.

    The stage fields are the difference between this shot and SEEP-3's, where they
    are deliberately blank: they name the two saved frames the drawdown analysis
    reads, stage 1 at t = 0 with the reservoir still full and stage 2 at t = 50
    with it down. Both are forced into the saved-frame schedule, so each is a
    computed frame.

    The preview is rendered explicitly rather than waited for: the pane's redraw
    is debounced, so a grab taken straight after ``show()`` catches a blank canvas.
    """
    from studio.editors import TransientDialog

    data = _load(COMBO02)
    dlg = TransientDialog(data.get("tseep"), data, None)
    dlg.resize(1220, 640)
    dlg.show()
    _settle()
    dlg._preview.refresh_now()
    _settle()
    dlg._preview.canvas._render_current()
    _settle()
    out = os.path.join(OUT_DIR, "combo02_studio_run_transient.png")
    dlg.grab().save(out)
    dlg.close()
    print("-> combo02_studio_run_transient.png")
    return out


def _combo02_march():
    """The solved transient march, as the Run LEM dialog receives it from the
    results document once Part 3's seepage run has finished.

    The dialog needs it for two things the drawdown page photographs: the stage
    fields offer instants out of a solved march, and the model checks read the two
    stage times as the statement that this run takes both of its states from the
    march rather than from boundary set 2. Cached beside the mesh, since the march
    is the long run of the page.
    """
    if "march" not in _combo02_cache:
        from xslope.seep import (build_seep_data, build_tseep_data,
                                 run_seepage_analysis, run_transient_seepage)

        data = _combo02_solved()
        with contextlib.redirect_stdout(io.StringIO()):
            seep_data = build_seep_data(data["mesh"], data, seep_bc=1)
            run_seepage_analysis(seep_data, tol=1e-4, max_iter=400)
            _combo02_cache["march"] = run_transient_seepage(
                seep_data, build_tseep_data(data))
    return _combo02_cache["march"]


def _combo02_cleared_bc2(slope_data):
    """``slope_data`` with boundary set 2 emptied, as Part 3 has the reader clear it."""
    return dict(slope_data,
                seepage_bc2={"specified_heads": [], "specified_fluxes": [],
                             "exit_face": []})


def _combo02_run_lem(slope_data, name, transient=None):
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": COMBO02_METHOD,
                                 "analysis": "auto_search",
                                 "num_slices": COMBO02_SLICES, "rapid": True},
                       slope_data=slope_data, transient=transient)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, name)


def combo02_run_lem():
    """Run LEM with **Rapid drawdown** ticked, on the starter file.

    Two fields differ from the dialog's defaults: Method (Spencer) and the
    drawdown checkbox itself, which runs the three-stage procedure and puts the
    run through the drawdown checks as well as the ordinary limit equilibrium
    ones. Analysis stays on Auto search, so the run finds its own critical circle
    from the starting circle the file carries. The starter carries no transient
    schedule, so no stage-time fields are on the form yet.
    """
    return _combo02_run_lem(_load(COMBO02_START), "combo02_studio_run_lem.png")


def combo02_run_lem_staged():
    """The same dialog on the completed model, which carries the schedule.

    The **Rapid-drawdown stage times** group is what the schedule adds: two
    instants rather than the single seepage time an ordinary run on a transient
    model selects, holding the tseep sheet's own stage_1 and stage_2.

    The model is Part 3's: the march solved, and boundary set 2 cleared, which is
    what leaves the checks column carrying the page's one standing warning.
    """
    return _combo02_run_lem(_combo02_cleared_bc2(_combo02_solved()),
                            "combo02_studio_run_lem_staged.png",
                            transient=_combo02_march())


def combo02_run_lem_staged_bc2():
    """The same dialog with boundary set 2 still on the file.

    Two stage times and a solved march say the drawn-down state comes from the
    march, so the second boundary set states an analysis this run neither solves
    nor reads, and the checks say so rather than letting it look consulted.
    """
    return _combo02_run_lem(_combo02_solved(),
                            "combo02_studio_run_lem_staged_bc2.png",
                            transient=_combo02_march())


SHOTS.update({
    "combo02_materials": combo02_materials,
    "combo02_piezo": combo02_piezo,
    "combo02_seep_bc2": combo02_seep_bc2,
    "combo02_seep_bc1": combo02_seep_bc1,
    "combo02_transient": combo02_transient,
    "combo02_run_lem": combo02_run_lem,
    "combo02_run_lem_staged": combo02_run_lem_staged,
    "combo02_run_lem_staged_bc2": combo02_run_lem_staged_bc2,
})


# --------------------------------------------------------------------------- #
#  COMBO-3 — factor of safety versus time
# --------------------------------------------------------------------------- #
COMBO03_START = os.path.join(
    REPO_ROOT, "docs/tutorials/files/xslope_earth_dam_fs_time_start.xlsx")
COMBO03 = os.path.join(REPO_ROOT,
                       "docs/tutorials/files/xslope_earth_dam_fs_time.xlsx")
#: The ten cells the page's materials step has the reader type, five per zone, in
#: the order the Materials editor lists them. Applied to the START file for the
#: materials shot, so the photographed table is the one the reader has just filled
#: rather than a table that shipped filled.
COMBO03_TYPED = ({"gamma": 20.0, "gamma_sat": 21.0, "c": 0.0, "phi": 32.0, "u": "seep"},
                 {"gamma": 19.0, "gamma_sat": 20.0, "c": 10.0, "phi": 25.0, "u": "seep"})
COMBO03_METHOD = "spencer"
COMBO03_SLICES = 40
#: The instants the shipped march saves, which the Run LEM and Parametric dialogs
#: offer as a list. Named here rather than read off the march: both selectors read
#: the times off the solution and nothing else, and importing nineteen frames of
#: nodal head for a dialog shot is work the shot does not need. The producer in
#: ``make_tutorial_figures.py`` reads the real march and prints the same nineteen.
COMBO03_TIMES = (0.0, 2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 47.0,
                 55.0, 65.0, 80.0, 100.0, 130.0, 180.0, 240.0, 300.0)
#: The frame the Run LEM shot is set to: the page's first single-instant run, the
#: full reservoir the march starts from. The dialog opens on the LAST saved frame,
#: so a shot on this one is the reader having changed it, which is what the page is
#: showing.
COMBO03_DIALOG_TIME = 0.0
#: The frame the play bar is parked on: three quarters of the way down the fall,
#: where the pool has left the upper face and the core still holds its head.
COMBO03_PLAYBAR_TIME = 35.0
#: The instants the refinement step adds to the Transient editor's extra-save-times
#: list: the midpoint of every gap the schedule leaves between day 20 and day 40,
#: where the curve dips. The rest of what that step asks for — 20, 25, 30, 35 and

_combo03_cache = {}


def _combo03_solved():
    """The shipped model with the mesh and the march it carries, one frame staged.

    The state the reader is in at the first stability run: the loader attaches the
    companion mesh, the march is read off ``_tseep.csv``, and one instant of it is
    placed on the model — which a file whose materials read ``u = seep`` needs
    before Run LEM will report anything but an error panel. Cached, because the
    import is the same work for every shot.
    """
    if "data" not in _combo03_cache:
        from xslope.seep import (build_seep_data, import_transient_solution,
                                 select_transient_frame_u)

        data = _load(COMBO03)
        with contextlib.redirect_stdout(io.StringIO()):
            seep_data = build_seep_data(data["mesh"], data, seep_bc=1)
            solution = import_transient_solution(seep_data,
                                                 os.path.splitext(COMBO03)[0])
            select_transient_frame_u(data, solution, time=COMBO03_DIALOG_TIME)
        _combo03_cache["data"] = data
        _combo03_cache["solution"] = solution
        _combo03_cache["seep_data"] = seep_data
    return _combo03_cache["data"]


def combo03_materials():
    """The two zones in table view with the LEM columns showing, the strengths in.

    The band this page reads out: a unit weight above the water table and a
    saturated one below it, a drained effective-stress envelope on each zone, and
    ``u`` on ``seep`` so every slice base reads its pore pressure from the solved
    field.

    Photographed on the START file with the ten cells the page has the reader type
    written in first, so the table in the figure is the table the reader has just
    finished filling. The completed workbook carries the same ten values, and this
    shot must show what the reader's screen shows, not what a second file ships.
    """
    from studio.editors import MaterialsEditor

    data = _load(COMBO03_START)
    for mat, typed in zip(data["materials"], COMBO03_TYPED):
        mat.update(typed)
    dlg = _lem_only(MaterialsEditor().build(data, None))
    return _grab(_mat_table(dlg, through="u"), "combo03_studio_materials.png")


def combo03_materials_blank():
    """The two zones in table view, before the reader has typed a thing.

    Same dialog, same START file, same **Show parameters for: LEM** toggle as
    ``combo03_materials`` — but taken before the ten cells are written in, so both
    unit weights, both strengths and the pore-pressure option read blank or zero
    as the file ships. Pairs with that shot on the page: this one first, so the
    reader sees what they are about to fill.
    """
    from studio.editors import MaterialsEditor

    data = _load(COMBO03_START)
    dlg = _lem_only(MaterialsEditor().build(data, None))
    return _grab(_mat_table(dlg, through="u"), "combo03_studio_materials_blank.png")


def combo03_circles():
    """The circles editor on the dam: a starting circle on each face.

    The page's starting-circle step is read off this shot — two rows in the table,
    the two arcs the preview draws over the two slopes, and a **Search window**
    group holding one value, the minimum slip depth. Which face governs is what the
    curve measures, so the entry and exit ranges that would confine the search to
    one of them are left blank.
    """
    from studio.editors import CirclesEditor

    return _grab(_circles_sized(CirclesEditor().build(_load(COMBO03), None)),
                 "combo03_studio_circles.png")


def combo03_run_lem():
    """Run LEM on the shipped model, with the **Seepage time** group set to the
    instant the page runs.

    The group is what a march adds: an ordinary run reads ONE instant, and this is
    where that instant is named. Its **Saved frame** list holds the nineteen the
    march stored, the note under it restates which field the run will read, and
    the checkbox writes the choice to the model so a scripted re-run reads the
    same frame. The shot is taken on the frame the page's first run uses rather
    than on the dialog's opening one, because the page is showing the reader how to
    change it.
    """
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": COMBO03_METHOD,
                                 "analysis": "auto_search",
                                 "num_slices": COMBO03_SLICES},
                       slope_data=_combo03_solved(),
                       transient={"times": list(COMBO03_TIMES)})
    dlg.seep_time.frame.setCurrentIndex(COMBO03_TIMES.index(COMBO03_DIALOG_TIME))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "combo03_studio_run_lem.png")


def combo03_playbar():
    """The **Seep · Transient** results tab on the march the file ships.

    Every pore pressure the page reads comes from one of the frames under this play
    bar, and the reader gets them without solving anything: the workbook arrives
    with ``_tseep.csv`` beside it. Parked mid-drawdown, at the instant the page
    runs singly, where the pool has left the upper face and the core still holds
    its head. The display options are the transient panel's defaults — no flow
    lines, since a storage-release state has no flow net.
    """
    from studio.transient import TransientSeepView

    data = _combo03_solved()
    seep_data = _combo03_cache["seep_data"]
    solution = _combo03_cache["solution"]

    opts = {"variable": "head", "levels": 12, "flowlines": False,
            "vectors": True, "phreatic": True, "show_bc_levels": True}
    view = TransientSeepView()
    # The canvas sizes its figure to the viewport, and this dam is five times as
    # wide as it is tall, so a tall view leaves the frame stranded in white space.
    view.resize(1000, 540)
    view.set_frames(seep_data, solution["frames"],
                    opts_getter=lambda: opts, style_getter=lambda: None,
                    keep_index=False)
    view.show()
    _settle()
    times = [float(f["time"]) for f in solution["frames"]]
    view.set_index(min(range(len(times)),
                       key=lambda i: abs(times[i] - COMBO03_PLAYBAR_TIME)))
    _settle()
    view.canvas._render_current()          # force the raster into the scene
    _settle()
    out = os.path.join(OUT_DIR, "combo03_studio_playbar.png")
    view.grab().save(out)
    view.close()
    print("-> combo03_studio_playbar.png")
    return out


def combo03_parametric():
    """Run → Parametric… in Factor-of-safety-vs-time mode.

    The whole curve in one run: the parameter picker steps aside (no input is
    substituted at any point) and the march's nineteen saved frames take its place,
    every one ticked. Method and slice count are the single-instant run's, and
    every solver control is at its default — the two circles the file carries reach
    both faces of the dam, so nothing here has to be turned on.
    """
    from studio.dialogs import SensitivityDialog

    dlg = SensitivityDialog(defaults={"method": COMBO03_METHOD,
                                      "num_slices": COMBO03_SLICES},
                            slope_data=_combo03_solved(), app_mode="lem",
                            transient={"times": list(COMBO03_TIMES)})
    dlg.mode.setCurrentIndex(dlg.mode.findData("fs_vs_time"))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "combo03_studio_parametric.png")


#: Part 2's shipped model. It carries the mesh and the march as companions, so
#: loading it is the whole of the state the reader opens the dialog in, and the
#: loader attaches the mesh without a build.
COMBO03R_FILE = os.path.join(REPO_ROOT,
                             "docs/tutorials/files/xslope_johnson_fs_time.xlsx")

#: The instants the shipped march saves, which the Parametric dialog offers as a
#: checklist. Named here rather than read off the march: the frames list reads the
#: times off the solution and nothing else, and importing 12 frames of nodal head
#: for one dialog shot is work the shot does not need. The producer in
#: ``make_tutorial_figures.py`` reads the real march and prints the same twelve.
COMBO03R_TIMES = (0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0,
                  60.0, 70.0, 80.0, 100.0, 130.0, 170.0, 220.0, 300.0, 400.0, 500.0)


def combo03_rapid_parametric():
    """Run → Parametric… in Factor-of-safety-vs-time mode with **Rapid
    drawdown at each time** ticked, on Part 2's shipped model.

    The checkbox is Part 2's whole control: it sits under the frames list because
    it changes what a ticked instant means — stage 2 of a fall that began at the
    march's initial pool rather than a state on its own — and ticking it holds
    **Re-search the critical surface at each step** on and greys it, which the shot
    has to show along with the note the dialog rewrites underneath.

    Shot on the shipped model rather than on COMBO-2's, because the Model checks
    panel beside the controls is part of what the page reads: that file carries no
    boundary set 2, so the drawdown's one remaining warning is the free-draining
    one.
    """
    from studio.dialogs import SensitivityDialog

    dlg = SensitivityDialog(defaults={"method": COMBO03_METHOD,
                                      "num_slices": COMBO03_SLICES},
                            slope_data=_load(COMBO03R_FILE), app_mode="lem",
                            transient={"times": list(COMBO03R_TIMES)})
    dlg.mode.setCurrentIndex(dlg.mode.findData("fs_vs_time"))
    dlg.rapid.setChecked(True)
    return _grab(_as_in_the_window(dlg), "combo03_rapid_parametric.png")


SHOTS.update({
    "combo03_materials": combo03_materials,
    "combo03_materials_blank": combo03_materials_blank,
    "combo03_circles": combo03_circles,
    "combo03_run_lem": combo03_run_lem,
    "combo03_playbar": combo03_playbar,
    "combo03_parametric": combo03_parametric,
    "combo03_rapid_parametric": combo03_rapid_parametric,
})


# --------------------------------------------------------------------------- #
# LEM-13 — Rock Slope (Hoek-Brown)
#
# The materials shot is LIST view: only the list view puts the four Hoek-Brown
# field inputs beside the derived mb/s/a readout and the envelope those constants
# draw, which is the whole subject of Part A. Part B photographs the Parametric
# dialog in its Design mode, set to the GSI sweep the page runs.
# --------------------------------------------------------------------------- #
LEM13_A = os.path.join(REPO_ROOT, "docs/tutorials/files/xslope_rock_slope.xlsx")


def _lem13_material(model, name, edit=None, width=1180, height=780):
    """The materials editor in list view, on the one rock material.

    ``edit`` is applied before the editor is built, so the shot carries the state
    the step ends in rather than a pre-edit row described in prose.
    """
    from studio.editors import MaterialsEditor

    d = _load(model)
    if edit:
        d = dict(d, materials=[dict(d["materials"][0], **edit)])
    dlg = _lem_only(MaterialsEditor().build(d, None))
    dlg.set_view_mode("list")
    dlg._list_view.list.setCurrentRow(0)
    return _grab(_fit_material_form(dlg, width, height), name)


def lem13_materials():
    """Part A's rock as the file carries it: option `hb`, the four field inputs, and
    the mb / s / a the editor derives from them beside the envelope they define."""
    return _lem13_material(LEM13_A, "lem13_studio_materials.png")


def lem13_run_lem():
    """Part A's run: Spencer, auto search, the dialog's own 40 slices."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM13_A))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem13_studio_run_lem.png")


def lem13_run_fem():
    """Part A's strength reduction, on the meshed model, at the bracket the
    completed file declares.

    The mesh is built here because the file ships no sidecar — Studio's Run FEM
    action is unreachable without one, so the dialog is photographed in the state
    the Build Mesh step leaves behind.
    """
    from studio.dialogs import RunFemDialog
    from xslope.mesh import (build_mesh_from_polygons, extract_size_regions,
                             get_material_polygons)

    data = _load(LEM13_A)
    with contextlib.redirect_stdout(io.StringIO()):
        data["mesh"] = build_mesh_from_polygons(
            get_material_polygons(data), data["target_size"], data["element_type"],
            size_regions=extract_size_regions(data))
    dlg = RunFemDialog(defaults={"analysis": "ssrm",
                                 "F_min": float(data["ssrm_f_min"]),
                                 "F_max": float(data["ssrm_f_max"]),
                                 "tolerance": 0.01,
                                 "k0": float(data["k0"])},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem13_studio_run_fem.png")


def lem13_build_mesh():
    """Build Mesh on the size the completed file declares: tri6 at 0.9 m, with
    auto-sizing off because a declared size is what turns it off."""
    from studio.dialogs import BuildMeshDialog

    data = _load(LEM13_A)
    dlg = BuildMeshDialog(defaults={"element_type": data["element_type"],
                                    "target_size": float(data["target_size"]),
                                    "auto_size": False})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem13_studio_build_mesh.png")


def lem13_run_lem_corps():
    """Run LEM with the Corps of Engineers method selected on the Hoek-Brown rock.

    The method-and-material pairing raises its own check: a fixed-inclination
    force-equilibrium method against an envelope whose instantaneous friction angle
    can pass 55 degrees at low confinement. Nothing else on the dialog changes.
    """
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "corps", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_load(LEM13_A))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem13_studio_run_lem_corps.png")


def lem13_parametric():
    """The Parametric dialog set up for Part B's GSI sweep.

    Design mode rather than Sensitivity: the page wants the whole curve across an
    explicit range, not a percentage band about the current value. The parameter
    picker is driven to ``mat:rock:hb_gsi`` the same way a reader drives it — pick
    the material, then the property — so the shot carries the reference the run
    actually sweeps, echoed on the **Sweeping** row.
    """
    from studio.dialogs import SensitivityDialog

    data = _load(LEM13_A)
    dlg = SensitivityDialog(defaults={"mode": "design", "method": "spencer",
                                     "num_slices": 40, "low": 5.0, "high": 20.0,
                                     "steps": 6, "target_fs": 1.5,
                                     "search": True},
                           slope_data=data, app_mode="lem")
    i = dlg.prop.findData("mat:rock:hb_gsi")
    if i < 0:
        raise SystemExit("the Parametric dialog cannot reference mat:rock:hb_gsi")
    dlg.prop.setCurrentIndex(i)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem13_studio_parametric.png")


SHOTS.update({
    "lem13_materials": lem13_materials,
    "lem13_run_lem": lem13_run_lem,
    "lem13_build_mesh": lem13_build_mesh,
    "lem13_run_fem": lem13_run_fem,
    "lem13_run_lem_corps": lem13_run_lem_corps,
    "lem13_parametric": lem13_parametric,
})


# --------------------------------------------------------------------------- #
# LEM-14 — Pseudostatic Analysis (open-and-run on a starter, edited step by step)
#
# Every shot is the dialog in the state the page's step leaves it: the starter
# with k entered, then the two-stage strengths in place of the R envelope, then the
# water table and u = piezo, then the R envelope back (the completed file).
# --------------------------------------------------------------------------- #
LEM14_START = os.path.join(REPO_ROOT, "docs/tutorials/files/xslope_pseudostatic_start.xlsx")
LEM14_DONE = os.path.join(REPO_ROOT, "docs/tutorials/files/xslope_pseudostatic.xlsx")
#: The two-stage strength set (Duncan, Wright, and Brandon 2014, Table 10.3, soil 1).
LEM14_TWO_STAGE = {"c": 0.0, "phi": 45.0, "d": 64.0, "psi": 24.4}


def _lem14(path, k=0.15, **mat):
    d = _load(path)
    d["k_seismic"] = k
    if mat:
        d["materials"] = [dict(m, **mat) for m in d["materials"]]
    return d


def _lem14_materials(data, name):
    from studio.editors import MaterialsEditor

    dlg = _lem_only(MaterialsEditor().build(data, None))
    return _grab(_mat_table(dlg, through="u"), name)


def lem14_global():
    """Global parameters with the seismic coefficient entered on the starter."""
    from studio.editors import GlobalEditor

    dlg = GlobalEditor().build(_lem14(LEM14_START), None)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem14_studio_global.png")


def lem14_run_lem():
    """The first run: Spencer, auto search, 40 slices, no seismic option ticked."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40},
                       slope_data=_lem14(LEM14_START))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem14_studio_run_lem.png")


def lem14_materials_r_dry():
    """The fill as the starter carries it: the R envelope as c and phi, d and psi
    at 0, u = none."""
    return _lem14_materials(_lem14(LEM14_START), "lem14_studio_materials_r_dry.png")


def lem14_materials_two_stage():
    """The fill with c', phi', d, and psi in place of the R envelope, dry."""
    return _lem14_materials(_lem14(LEM14_START, **LEM14_TWO_STAGE),
                            "lem14_studio_materials_two_stage.png")


def lem14_run_lem_two_stage():
    """Two-stage seismic ticked, Stage 2 strength on Kc = 1 envelope."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40, "seismic2": "kc1"},
                       slope_data=_lem14(LEM14_START, **LEM14_TWO_STAGE))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem14_studio_run_lem_two_stage.png")


def lem14_piezo():
    """The piezometric editor holding the water table, on Line 1."""
    from studio.editors import PiezoEditor

    data = _lem14(LEM14_DONE, **LEM14_TWO_STAGE)
    dlg = PiezoEditor().build(data, None)
    _size_preview(dlg, data)
    return _grab(dlg, "lem14_studio_piezo.png", settle=False)


def lem14_materials_piezo():
    """The two-stage strengths with u = piezo, after the water table goes in."""
    return _lem14_materials(_lem14(LEM14_DONE, **LEM14_TWO_STAGE),
                            "lem14_studio_materials_piezo.png")


def lem14_materials_r():
    """The R envelope back in c and phi, d and psi cleared, u = piezo: the
    completed file."""
    return _lem14_materials(_lem14(LEM14_DONE), "lem14_studio_materials_r.png")


def lem14_build_mesh():
    """Build Mesh on the size the completed file declares."""
    from studio.dialogs import BuildMeshDialog

    data = _load(LEM14_DONE)
    dlg = BuildMeshDialog(defaults={"element_type": data["element_type"],
                                    "target_size": float(data["target_size"]),
                                    "auto_size": False})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem14_studio_build_mesh.png")


def lem14_run_fem():
    """Run FEM on the meshed completed file, at the bracket it declares."""
    from studio.dialogs import RunFemDialog
    from xslope.mesh import (build_mesh_from_polygons, extract_size_regions,
                             get_material_polygons)

    data = _load(LEM14_DONE)
    with contextlib.redirect_stdout(io.StringIO()):
        data["mesh"] = build_mesh_from_polygons(
            get_material_polygons(data), data["target_size"], data["element_type"],
            size_regions=extract_size_regions(data))
    dlg = RunFemDialog(defaults={"analysis": "ssrm",
                                 "F_min": float(data["ssrm_f_min"]),
                                 "F_max": float(data["ssrm_f_max"]),
                                 "tolerance": 0.01,
                                 "k0": data["k0"]},
                       material_names=[m.get("name") for m in data["materials"]],
                       slope_data=data)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem14_studio_run_fem.png")


# --------------------------------------------------------------------------- #
# LEM-15 — Yield Coefficient and Newmark Displacement (LEM-14's dry starter)
# --------------------------------------------------------------------------- #
LEM15_RECORD = os.path.join(REPO_ROOT, "docs/tutorials/files/anderson_dam_1989_243.txt")


def lem15_run_lem_ky():
    """Run LEM with Find the yield coefficient k_y ticked, auto search."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"method": "spencer", "analysis": "auto_search",
                                 "num_slices": 40, "ky": True},
                       slope_data=_load(LEM14_START))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "lem15_studio_run_lem_ky.png")


def _lem15_newmark(name, factor=None):
    """Run → Newmark… with the record chosen and k_y from the yield coefficient run,
    worded as Studio words it (main_window._ky_of_run)."""
    from studio.dialogs import NewmarkDialog
    from studio.main_window import _ky_of_run
    from xslope.search import run_lem_analysis

    data = _load(LEM14_START)
    with contextlib.redirect_stdout(io.StringIO()):
        bundle = run_lem_analysis(data, "spencer", analysis="auto_search",
                                  num_slices=40, ky=True, announce=False)
    ky, source = _ky_of_run(bundle, "spencer")
    here = os.getcwd()
    # Opened from the record's folder, so the Record field shows the file's name.
    os.chdir(os.path.dirname(LEM15_RECORD))
    try:
        dlg = NewmarkDialog(ky=ky, units=data.get("unit_system") or "si",
                            last_path=os.path.basename(LEM15_RECORD), ky_source=source)
        if factor is not None:
            dlg.scale_factor_btn.setChecked(True)
            dlg.factor.setValue(float(factor))
        dlg.resize(dlg.sizeHint())
        return _grab(dlg, name)
    finally:
        os.chdir(here)


def lem15_newmark():
    """The Newmark dialog with the record as recorded."""
    return _lem15_newmark("lem15_studio_newmark.png")


def lem15_newmark_scaled():
    """The Newmark dialog with the record scaled by 2."""
    return _lem15_newmark("lem15_studio_newmark_scaled.png", factor=2.0)


SHOTS.update({
    "lem15_run_lem_ky": lem15_run_lem_ky,
    "lem15_newmark": lem15_newmark,
    "lem15_newmark_scaled": lem15_newmark_scaled,
})


SHOTS.update({
    "lem14_global": lem14_global,
    "lem14_run_lem": lem14_run_lem,
    "lem14_materials_r_dry": lem14_materials_r_dry,
    "lem14_materials_two_stage": lem14_materials_two_stage,
    "lem14_run_lem_two_stage": lem14_run_lem_two_stage,
    "lem14_piezo": lem14_piezo,
    "lem14_materials_piezo": lem14_materials_piezo,
    "lem14_materials_r": lem14_materials_r,
    "lem14_build_mesh": lem14_build_mesh,
    "lem14_run_fem": lem14_run_fem,
})


# --------------------------------------------------------------------------- #
# W-1 — The AI Assistant: the setup shots
#
# The two figures the tutorial's "Setting it up" section needs, and the only W-1
# figures that are ordinary offscreen grabs: the settings dialog and the dock, both
# in the state a first open leaves them in. Everything else on that page is a
# recorded conversation and lives in the session registry below.
# --------------------------------------------------------------------------- #
def w01_settings():
    """The Assistant settings dialog as a first open finds it.

    A throwaway settings file and a config whose stored key is empty, for the reason
    ``tools/capture_studio_screenshots.py`` gives: the shot must not depend on which
    provider the person running it uses, and it must never read the keychain. Empty
    rather than a dummy key, because this figure's subject is the setup a reader has
    not done yet — the field shows its ``sk-…`` placeholder, and the caption under
    the model box says the list is the offline fallback until a key is entered.

    ``auto_refresh=False`` keeps the grab off the network. The provider and model are
    the shipped defaults, read from the provider table rather than spelled here, so
    the figure follows the default if it changes.
    """
    import tempfile

    from PySide6.QtCore import QSettings

    from studio.ai.config import PROVIDERS, AssistantConfig
    from studio.ai.settings_dialog import AssistantSettingsDialog

    class _EmptyKeyConfig(AssistantConfig):
        def api_key(self, provider):
            return ""

    with tempfile.TemporaryDirectory() as tmp:
        settings = QSettings(os.path.join(tmp, "w01.ini"), QSettings.IniFormat)
        settings.setValue("ai/provider", "anthropic")
        settings.setValue("ai/model/anthropic", PROVIDERS["anthropic"]["models"][0])
        dlg = AssistantSettingsDialog(_EmptyKeyConfig(settings), auto_refresh=False)
        dlg.resize(dlg.sizeHint())
        return _grab(dlg, "w01_settings.png")


@studio_settings.isolated
def w01_chat_dock():
    """The Assistant dock, empty, on an open project.

    Grabbed off a real ``MainWindow`` rather than a bare ``ChatDock`` so the shot
    carries the dock's own title bar and the width Studio gives it, and on LEM-1's
    model so the dock is the one a reader would be looking at with a project open.

    The provider and model caption is read from the machine's stored settings, so the
    selection is pinned to the shipped default for the length of the grab and put
    back afterwards — the same reason and the same technique as ``t0_studio_window``.

    The transcript is empty and so is the usage line: that line is written when a
    turn reports its tokens, and this dock has not run one. The page's session
    figures show it filled.
    """
    from PySide6.QtCore import QSettings, Qt

    from studio.ai.config import PROVIDERS
    from studio.main_window import MainWindow

    settings = QSettings("XSlope", "XSlope Studio")
    pinned = {"ai/provider": "anthropic",
              "ai/model/anthropic": PROVIDERS["anthropic"]["models"][0]}
    stashed = {k: (settings.value(k) if settings.contains(k) else None)
               for k in pinned}
    win = None
    try:
        for key, value in pinned.items():
            settings.setValue(key, value)
        settings.sync()

        # Short on purpose: the dock's own height is the main window's, and an
        # empty transcript stretched to 1000 px is a figure that is mostly blank
        # paper. This is tall enough for the controls above and below it.
        win = MainWindow()
        win.resize(1400, 560)
        win.open_path(LEM01)
        win.show()
        _settle()
        win.resizeDocks([win.chat_dock], [430], Qt.Horizontal)
        _settle()
        pix = win.chat_dock.grab()
        out = os.path.join(OUT_DIR, "w01_chat_dock.png")
        pix.save(out)
        print("-> w01_chat_dock.png  (%dx%d, %s)"
              % (pix.width(), pix.height(), pinned["ai/model/anthropic"]))
        return out
    finally:
        for key, value in stashed.items():
            if value is None:
                settings.remove(key)
            else:
                settings.setValue(key, value)
        settings.sync()
        if win is not None:
            win.close()


SHOTS.update({
    "w01_settings": w01_settings,
    "w01_chat_dock": w01_chat_dock,
})


# --------------------------------------------------------------------------- #
# W-2 — Bringing in models from CAD and other programs
#
# Three importers, and only the first of them runs on a file this repository ships.
# The DXF shots use ``docs/tutorials/files/w02_section.dxf``, built by
# ``tools/build_w02_import_dxf.py``. The GeoStudio and Slide2 shots need the
# vendors' own model files, which are theirs and are never committed here: they are
# read from a local archive whose root is ``$XSLOPE_VENDOR_FILES`` (default
# ``~/python_projects/vendor_files``), and each shot SKIPS with a message when its
# file is not there, so an argument-less sweep runs clean on a machine without the
# archive. Both files are public downloads, and the tutorial says where each comes
# from.
# --------------------------------------------------------------------------- #
W02_DXF = os.path.join(REPO_ROOT, "docs/tutorials/files/w02_section.dxf")
W02_XLSX = os.path.join(REPO_ROOT, "docs/tutorials/files/w02_section_imported.xlsx")

VENDOR_FILES = os.environ.get(
    "XSLOPE_VENDOR_FILES", os.path.expanduser("~/python_projects/vendor_files"))

#: Seequent's SLOPE/W verification example for manual §2.25 — files.seequent.com.
W02_GSZ = os.path.join(VENDOR_FILES, "gsz_corpus",
                       "Baker and Leschinsky - Earth Dam.gsz")

#: Rocscience's Slide2 Tutorial 28 model, from the public deprecated-tutorials zip.
W02_SLMD_NAME = "Tutorial 28 Seismic.slmd"


def _find_vendor(name):
    """The first copy of ``name`` under the vendor archive, or None.

    The Slide2 tutorial models arrive as one zip that unpacks into nested folders
    whose names carry the release, so the file is located by search rather than by
    a path spelled here — which would break on the next release.
    """
    import glob

    for depth in range(1, 7):
        hits = glob.glob(os.path.join(VENDOR_FILES, *(["*"] * depth), name))
        if hits:
            return sorted(hits)[0]
    return None


#: Shots that ran but wrote nothing, so the closing count can report writes rather
#: than attempts.
SKIPPED = []


def _skip(shot, path, source):
    print("skipped %s — %s not in the vendor archive (%s)"
          % (shot, os.path.basename(path), source))
    SKIPPED.append(shot)
    return None


@studio_settings.isolated
def _main_window(model_or_builder, name, width=1500, height=950):
    """The whole Studio window on a model, offscreen.

    Same technique as ``lem01_canvas``: the canvas render is deferred and there are
    no paint events without a screen, so it is kicked synchronously; the assistant
    dock is hidden (W-2 does not use it) and the log cleared, because what the log
    holds at this point is the capture's own doing rather than the reader's.

    ``model_or_builder`` is either a path to open or a callable taking the window,
    which is how the vendor shots put an *imported* model on the canvas: they run
    the same ``ProjectDocument`` call File → Import … makes.
    """
    from studio.main_window import MainWindow

    win = MainWindow()
    win.resize(width, height)
    if callable(model_or_builder):
        model_or_builder(win)
    else:
        win.open_path(model_or_builder)
    for dock in ("assistant_dock", "chat_dock", "ai_dock"):
        d = getattr(win, dock, None)
        if d is not None:
            d.hide()
    win.show()
    _settle()
    # Studio's own render, not the canvas's bare one: it passes the document's
    # style, which is where an import keeps the source program's material colors.
    # Drawn without it, an imported model comes out in the default palette, which
    # is not what the reader sees.
    win._render()
    _settle()
    win.canvas._render_timer.stop()
    win.canvas._render_current()
    win.log.clear()
    _settle()
    pix = win.grab()
    out = os.path.join(OUT_DIR, name)
    pix.save(out)
    print("-> %s  (%dx%d, offscreen main window)" % (name, pix.width(), pix.height()))
    # An imported project is unsaved by design, and closing one puts up the modal
    # "Save changes before closing?" question — which the capture harness does not
    # stub (it replaces only the static warning/information/critical helpers) and
    # which would hang a headless run. The document is marked clean first; nothing
    # here is meant to be kept.
    win.doc._dirty = False
    win.close()
    return out


def w02_dxf_wizard():
    """The DXF import wizard on W-2's own drawing.

    Read with the reader the importer uses and mapped with the wizard's own
    suggestion function, so the six rows, their Contents summaries and every
    suggested target are the ones the reader sees — three material zones, the
    search circles, the load and the piezometric line.
    """
    from xslope.cad import read_dxf_layers, suggest_dxf_target
    from studio.dialogs import DxfImportDialog

    layers, _warnings = read_dxf_layers(W02_DXF)
    dlg = DxfImportDialog(layers, suggest_dxf_target)
    # Trimmed to its own six rows: the wizard opens at a height sized for a drawing
    # with far more layers than this one, and the blank half of it is not the shot's
    # subject. Measured off the built table rather than guessed.
    dlg.show()
    _settle()
    table = dlg.table
    rows = sum(table.rowHeight(r) for r in range(table.rowCount()))
    chrome = dlg.height() - table.viewport().height()
    dlg.resize(dlg.width(), rows + chrome + 2 * table.frameWidth())
    return _grab(dlg, "w02_dxf_wizard.png")


def w02_dxf_window():
    """The imported section on the canvas, with the properties filled in.

    Driven through the import rather than by opening the shipped workbook: the two
    look almost alike, but the status bar does not — an imported project is
    untitled and unsaved, which is the state Part 1 describes, and a shot that read
    "Loaded w02_section_imported.xlsx" would photograph the step after the one its
    caption names. The mapping and the property values come from the page's own
    builder, so the figure cannot drift from the workbook the page ships.
    """
    from xslope.cad import read_dxf_layers
    from tools.build_w02_import_dxf import default_mapping, fill_properties

    layers, _warnings = read_dxf_layers(W02_DXF)

    def build(win):
        win.doc.build_from_dxf_mapping(layers, default_mapping(layers))
        fill_properties(win.doc.slope_data)
        win._populate_inputs_tree()

    return _main_window(build, "w02_dxf_window.png")


def _gsz_import(analysis_name="Spencer"):
    """Read W-2's GeoStudio file and return ``(gsz, analysis_id, analyses)``."""
    from xslope.geostudio import read_gsz, list_analyses

    gsz = read_gsz(W02_GSZ)
    analyses = list_analyses(gsz)
    chosen = next(a for a in analyses if a["name"] == analysis_name)
    return gsz, chosen["id"], analyses


def w02_gsz_analyses():
    """The analysis picker on the Baker & Leshchinsky dam: the two Spencer
    analyses the file holds, which is the choice the import asks for."""
    from studio.dialogs import GszImportDialog

    if not os.path.exists(W02_GSZ):
        return _skip("w02_gsz_analyses", W02_GSZ, "Seequent verification examples")
    _gsz, _id, analyses = _gsz_import()
    dlg = GszImportDialog(analyses)
    return _grab(dlg, "w02_gsz_analyses.png")


def w02_gsz_notes():
    """The notes the GeoStudio import reports, in the box Studio shows them in.

    The box is built here rather than driven out of ``MainWindow`` because the
    capture harness replaces the static ``QMessageBox`` helpers so that nothing
    blocks a headless run. The title, the wording and the caveats are the real
    ones — ``build_from_gsz`` produces the list.
    """
    from PySide6.QtWidgets import QMessageBox
    from studio.document import ProjectDocument

    if not os.path.exists(W02_GSZ):
        return _skip("w02_gsz_notes", W02_GSZ, "Seequent verification examples")
    gsz, analysis_id, _analyses = _gsz_import()
    doc = ProjectDocument()
    caveats = doc.build_from_gsz(gsz, analysis_id)

    box = QMessageBox()
    box.setIcon(QMessageBox.Information)
    box.setWindowTitle("GeoStudio imported")
    box.setText("Imported with notes:\n\n• " + "\n• ".join(caveats)
                + "\n\nSee the Log pane for details.")
    box.setStandardButtons(QMessageBox.Ok)
    # A QMessageBox sizes itself to its text and wraps hard; four caveats of full
    # sentences come out a column two words wide. The width is forced through the
    # layout's own spacer row, which is the only handle the class offers.
    from PySide6.QtWidgets import QSpacerItem, QSizePolicy
    layout = box.layout()
    layout.addItem(QSpacerItem(660, 0, QSizePolicy.Minimum, QSizePolicy.Expanding),
                   layout.rowCount(), 0, 1, layout.columnCount())
    return _grab(box, "w02_gsz_notes.png")


def w02_gsz_window():
    """The imported dam on the canvas: three zones, the piezometric line through
    the core, and SLOPE/W's own solved circle."""
    if not os.path.exists(W02_GSZ):
        return _skip("w02_gsz_window", W02_GSZ, "Seequent verification examples")
    gsz, analysis_id, _analyses = _gsz_import()

    def build(win):
        win.doc.build_from_gsz(gsz, analysis_id)

    return _main_window(build, "w02_gsz_window.png")


def _slmd_import(scenario_name="No Seismic"):
    """Read W-2's Slide2 file and return ``(d, scenario_index, scenarios, path)``."""
    from xslope.slide2 import read_slmd, list_scenarios

    path = _find_vendor(W02_SLMD_NAME)
    if path is None:
        return None
    d = read_slmd(path)
    scenarios = list_scenarios(d)
    chosen = next(s for s in scenarios if s["name"] == scenario_name)
    return d, chosen["index"], scenarios, path


def w02_slide2_scenarios():
    """The scenario picker on Slide2's Tutorial 28 model: the master scenario and
    the four the tutorial builds on it."""
    from studio.dialogs import Slide2ImportDialog

    found = _slmd_import()
    if found is None:
        return _skip("w02_slide2_scenarios", W02_SLMD_NAME,
                     "Slide2 deprecated tutorials")
    _d, _index, scenarios, _path = found
    dlg = Slide2ImportDialog(scenarios)
    return _grab(dlg, "w02_slide2_scenarios.png")


def w02_slide2_window():
    """The imported three-layer slope on the canvas, with the starting circle
    Part 3 has the reader add — a Slide2 scenario defines a search, so the import
    arrives with no surface."""
    import math

    found = _slmd_import()
    if found is None:
        return _skip("w02_slide2_window", W02_SLMD_NAME,
                     "Slide2 deprecated tutorials")
    d, index, _scenarios, _path = found

    def build(win):
        win.doc.build_from_slide2(d, index)
        sd = win.doc.slope_data
        # Part 3's starting circle: centered over the middle of the face, two slope
        # heights above the toe, through the toe itself.
        Xo, Yo, toe = 40.0, 45.0, (30.0, 25.0)
        R = math.hypot(Xo - toe[0], Yo - toe[1])
        sd["circles"] = [{"Xo": Xo, "Yo": Yo, "R": R, "Depth": Yo - R}]
        sd["circular"] = True
        win._populate_inputs_tree()

    return _main_window(build, "w02_slide2_window.png")


SHOTS.update({
    "w02_dxf_wizard": w02_dxf_wizard,
    "w02_dxf_window": w02_dxf_window,
    "w02_gsz_analyses": w02_gsz_analyses,
    "w02_gsz_notes": w02_gsz_notes,
    "w02_gsz_window": w02_gsz_window,
    "w02_slide2_scenarios": w02_slide2_scenarios,
    "w02_slide2_window": w02_slide2_window,
})


# --------------------------------------------------------------------------- #
# W-3 — Generating the analysis report
#
# Two kinds of shot. The dialog pair is captured the way every other dialog here
# is: the real ReportDialog on W-3's own model, in the state the step before it
# leaves behind. The page shots are photographs of the DOCUMENTS the page links,
# not of freshly built ones — ``tools/build_w03_report_files.py`` writes those,
# and rendering them here is what keeps a figure and the file a reader downloads
# the same document. They go through LibreOffice and poppler, the same route
# ``tools/capture_report_pages.py`` takes for the Studio reference page, and each
# page is found by text that is on it and on no page above it.
# --------------------------------------------------------------------------- #
W03_MODEL = os.path.join(REPO_ROOT,
                         "docs/tutorials/files/xslope_johnson_res_solved.xlsx")
W03_TEMPLATE = os.path.join(REPO_ROOT,
                            "docs/tutorials/files/report_template_example.docx")
W03_REPORT = os.path.join(REPO_ROOT, "docs/tutorials/files/w03_report.docx")
W03_REPORT_TEMPLATED = os.path.join(
    REPO_ROOT, "docs/tutorials/files/w03_report_example_template.docx")

#: The title page as W-3 has the reader fill it in, and as the shipped reports
#: carry it (``tools/build_w03_report_files.py``).
W03_META = {"title": "Johnson Reservoir Dam — Steady Seepage and Stability",
            "project_number": "2026-231",
            "organization": "Example Engineering",
            "author": "A. Engineer"}

#: Rasterizing resolution for the page shots, in dpi — readable at the width the
#: page embeds them without shipping a megabyte each.
W03_PAGE_DPI = 110


def _w03_dialog():
    """The Generate Report dialog on W-3's model, composed as the page composes
    it: Bishop and Spencer ticked, the title page filled in.

    The seepage and finite element solutions are the model's own, read from the
    companion files beside it — which is what Studio does when the file is opened
    and what makes the report a document about solutions rather than a second
    run. The limit equilibrium bundle is stated at the factor of safety COMBO-1
    publishes rather than searched for, because what the shot is of is the
    dialog.
    """
    from PySide6.QtCore import Qt

    from xslope.report import solutions_from_sidecars
    from studio.report_dialog import ReportDialog

    slope_data = _load(W03_MODEL)
    with contextlib.redirect_stdout(io.StringIO()):
        solutions = solutions_from_sidecars(W03_MODEL, slope_data)
    solutions["lem"] = [{"results": {"FS": 1.248, "method": "spencer"},
                         "method": "spencer"}]
    dlg = ReportDialog(slope_data=slope_data, solutions=solutions,
                       model_path=W03_MODEL, default_method="spencer")
    for item in dlg._method_items():
        if item.data(Qt.UserRole) == "bishop":
            item.setCheckState(Qt.Checked)
    # The folder is illustrative — the real default is wherever this script was
    # run from, which is nobody's project folder — but the FILE NAME is the
    # dialog's own default for this model, which is what the page describes and
    # tells the reader to leave alone.
    dlg.path.setText("/Users/you/projects/johnson/"
                     "xslope_johnson_res_solved_report.docx")
    dlg.title.setText(W03_META["title"])
    dlg.project_number.setText(W03_META["project_number"])
    dlg.organization.setText(W03_META["organization"])
    dlg.author.setText(W03_META["author"])
    return dlg


def w03_report_dialog():
    """File → Generate Report… on the solved model, with both methods ticked.

    The contents tree is opened to its own height for the reason
    ``tools/capture_studio_screenshots.py`` gives: sized to the controls beside
    it, the last engine branch falls below a scrollbar.
    """
    from tools.capture_studio_screenshots import _open_tree

    dlg = _w03_dialog()
    _open_tree(dlg.contents)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "w03_report_dialog.png")


def w03_report_template():
    """The Output group alone, with the example company template chosen.

    Only that group: what the step changes is one field, and a second shot of the
    whole dialog would photograph three controls the reader has already been
    shown to say one thing about the fourth.

    Both paths are illustrative, for the reason ``_w03_dialog`` gives about the
    output path — and the template's more so, since the real one is wherever this
    checkout happens to sit, elided from the left to a stub of a path.
    """
    from PySide6.QtWidgets import QGroupBox

    dlg = _w03_dialog()
    dlg.set_template("/Users/you/templates/report_template_example.docx")
    dlg.path.setText("/Users/you/projects/johnson/w03_report_example_template.docx")
    dlg.resize(dlg.sizeHint())
    dlg.show()
    _settle()
    box = next(b for b in dlg.findChildren(QGroupBox) if b.title() == "Output")
    out = os.path.join(OUT_DIR, "w03_report_template.png")
    box.grab().save(out)
    dlg.close()
    print("-> w03_report_template.png")
    return out


def _soffice():
    """LibreOffice, wherever it is on this machine, or None."""
    import shutil

    for name in (os.environ.get("XSLOPE_SOFFICE"), "soffice",
                 "/Applications/LibreOffice.app/Contents/MacOS/soffice"):
        if not name:
            continue
        found = name if os.path.isabs(name) and os.path.exists(name) \
            else shutil.which(name)
        if found:
            return found
    return None


def _report_page(docx, marker, name):
    """Rasterize the page of ``docx`` that carries ``marker``.

    The page is found by its text, never by its number: a sentence added anywhere
    above moves every page after it, and a figure captioned "the flow net"
    showing whatever landed on page 7 is worse than no figure.
    """
    import glob
    import shutil
    import subprocess
    import tempfile

    soffice = _soffice()
    poppler = all(shutil.which(t) for t in ("pdftoppm", "pdftotext", "pdfinfo"))
    if soffice is None or not poppler:
        return _skip(name, "LibreOffice/poppler", "page rendering")
    with tempfile.TemporaryDirectory(prefix="xslope_w03_page_") as tmp:
        subprocess.run([soffice, "--headless", "--convert-to", "pdf",
                        "--outdir", tmp, docx],
                       check=True, capture_output=True, timeout=600)
        pdf = os.path.join(tmp,
                           os.path.splitext(os.path.basename(docx))[0] + ".pdf")
        total = int(subprocess.run(["pdfinfo", pdf], capture_output=True,
                                   text=True).stdout.split("Pages:")[1].split()[0])
        page = None
        for n in range(1, total + 1):
            text = subprocess.run(["pdftotext", "-f", str(n), "-l", str(n),
                                   pdf, "-"], capture_output=True,
                                  text=True).stdout
            if marker in " ".join(text.split()):
                page = n
                break
        if page is None:
            raise RuntimeError(f"no page of {os.path.basename(docx)} carries "
                               f"{marker!r}")
        stem = os.path.join(tmp, "page")
        subprocess.run(["pdftoppm", "-r", str(W03_PAGE_DPI), "-png",
                        "-f", str(page), "-l", str(page), "-singlefile",
                        pdf, stem], check=True)
        out = os.path.join(OUT_DIR, name)
        shutil.copyfile(glob.glob(stem + ".png")[0], out)
    print("-> %s  (page %d of %s)" % (name, page, os.path.basename(docx)))
    return out


def w03_page_seep():
    """The seepage results page: the flow net, the pore pressure field and the
    velocity magnitude, under the computed flow through the section."""
    return _report_page(W03_REPORT, "The flow through the section is",
                        "w03_page_seep.png")


def w03_page_spencer():
    """Spencer's calculations, section 4.6.4: the equations the solver evaluated
    and the nomenclature under them.

    The page picked is the one that carries the calculations and nothing else.
    The page after it opens the finite element section a third of the way down,
    so a shot of it is captioned for one section and shows two."""
    return _report_page(W03_REPORT, "There is no equation for F",
                        "w03_page_spencer.png")


def w03_page_template():
    """The first body page of the report built on the example company template:
    the letterhead in the head, the firm's line in the foot."""
    return _report_page(W03_REPORT_TEMPLATED, "digest identifies",
                        "w03_page_template.png")


SHOTS.update({
    "w03_report_dialog": w03_report_dialog,
    "w03_report_template": w03_report_template,
    "w03_page_seep": w03_page_seep,
    "w03_page_spencer": w03_page_spencer,
    "w03_page_template": w03_page_template,
})


# --------------------------------------------------------------------------- #
# W-1 — Working with the assistant
#
# Not a dialog capture. The assistant tutorial's figures are recorded CONVERSATIONS
# — a real provider call, a real run_python in the live document — so they come
# from their own harness, and from their own registry: a session is run only when
# it is named on the command line, never by an argument-less sweep, because each
# one spends API credit. See tools/assistant_sessions.py.
# --------------------------------------------------------------------------- #
from tools.assistant_sessions import SESSIONS  # noqa: E402


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    dry_run = "--dry-run" in argv
    sweep = "--all" in argv
    argv = [a for a in argv if not a.startswith("-")]
    # A bare run used to sweep, which rewrote every committed PNG from live Qt and
    # buried the one figure being worked on. Naming nothing now asks for the list.
    if not argv and not sweep:
        print(__doc__.split("Run:")[0].strip())
        print("\nName a shot (substring match), or --all to sweep.\n")
        print("shots:    %s" % ", ".join(sorted(SHOTS)))
        print("sessions: %s" % ", ".join(sorted(SESSIONS)))
        return 1
    os.makedirs(OUT_DIR, exist_ok=True)
    names = [n for n in SHOTS if not argv or any(a in n for a in argv)]
    # Recorded assistant sessions cost real money against the key in the keychain,
    # so they are NEVER swept: an argument-less run captures every dialog and no
    # session. They run only when named.
    sessions = [n for n in SESSIONS if argv and any(a in n for a in argv)]
    if not names and not sessions:
        print("no shot matching %s; known shots: %s\nknown sessions: %s"
              % (argv, ", ".join(sorted(SHOTS)), ", ".join(sorted(SESSIONS))))
        return 1
    with studio_settings.redirected(prefix="capture_tutorial"), _app_defaults():
        for name in names:
            # Each shot from a fresh editor geometry: an editor remembers the size
            # and splits it was left at, so a shot would otherwise open where the
            # one before it left the same editor (the table view's split, say).
            from PySide6.QtCore import QSettings     # the redirected store here
            from studio.editors import _EditorGeometry
            QSettings("XSlope", "XSlope Studio").remove(_EditorGeometry.KEY)
            SHOTS[name]()
        for name in sessions:
            SESSIONS[name](dry_run=dry_run)
    print("\nwrote %d screenshot(s) to docs/tutorials/images/"
          % (len(names) - len(SKIPPED)))
    if SKIPPED:
        print("skipped %d (vendor file not in the archive)" % len(SKIPPED))
    if sessions:
        print("recorded %d assistant session(s)%s"
              % (len(sessions), " (dry run)" if dry_run else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
