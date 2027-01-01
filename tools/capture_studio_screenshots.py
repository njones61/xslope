"""Studio-capture pipeline: regenerate the Studio dialog/editor screenshots that
``docs/studio/analysis.md`` and ``docs/studio/editing.md`` embed, headlessly
(offscreen Qt) so it needs no display and produces byte-stable, native-quality grabs.

This is the same offscreen-grab practice the reliability / parametric dialog
images were captured with: build the real Studio widget, ``.show()`` it under the
``offscreen`` QPA platform, let the layout settle, then ``QWidget.grab()`` the
widget to a PNG. Nothing here touches a live display or the user's window. Every
dialog image is generated here, and so are the LEM result views, The Interface's
annotated window and the main-window picture on the home page; the remaining full
main-window shots are captured by hand.

The v21 input captures — the polygon Type/Size row, the profile Size, the
distributed-load Direction and the Run FEM Side BC — run on real sample models with
the v21 field set IN MEMORY for the shot. The corpus files stay untouched: a
screenshot fixture is not a reason to edit a sample model.

Transient captures:

  * ``analysis_run_seep_transient.png`` — the Run Seepage dialog in **Transient**
    mode. Built from :class:`studio.dialogs.RunSeepDialog` with a tseep sheet present
    (so the Transient choice appears and defaults on). The dialog carries NO
    rapid-drawdown stage fields — those are model inputs, edited under Inputs →
    Transient — just a caption pointing there. Sized to its ``sizeHint`` to match the
    neighboring ``analysis_*_dialog.png`` images.
  * ``analysis_seep_transient_playbar.png`` — the **Seep · Transient** results view
    with the play bar (transport buttons, frame slider, ``t =`` readout, Speed
    selector — no stage-tag buttons) under a rendered flow-net frame, grabbed on a
    through-flow frame so the flow net is fully developed.
  * ``editing_transient_editor.png`` — the **Transient** inputs editor
    (:class:`studio.editors.TransientDialog`): run controls, the extra-save-times
    list, the named time-series table, and the live series-vs-time plot with the
    rapid-drawdown stage reference lines. Captured on the earth-dam reservoir fixture
    (its ``pool`` drawdown series makes a clear plot).

Both transient captures solve the SMALLEST viable transient model — the earth-dam
reservoir-drawdown fixture on a coarse tri3 mesh, a handful of frames (a
seconds-long solve) — through the real :class:`studio.runners.SeepRunner` transient
path. The heavy solver is owned elsewhere; this stays deliberately trivial.

v21 input captures:

  * ``editing_polygon_dialog.png`` / ``editing_polygon_dialog_refine.png`` — the
    Polygons editor on the levee model, once on a material zone carrying a local
    mesh Size and once on the ``refine`` region, where the Type dropdown greys out
    Mat ID and the material name.
  * ``editing_geometry_dialog.png`` — the Profile lines editor, with a Size on the
    selected line.
  * ``editing_dloads_editor.png`` — the Distributed loads editor showing two loads
    with different Directions, one normal and one vertical (the preview draws the
    vertical one's arrows straight up).
  * ``editing_line_loads_editor.png`` — the Line loads editor with two loads on the
    embankment's crest, the first selected and its arrow emphasized.
  * ``analysis_run_fem_dialog.png`` — the Run FEM dialog, now carrying Side BC.

Editing geometry in the preview:

  * ``editing_preview_toolbar.png`` — the row of tools over an editor's preview.
  * ``editing_preview_insert.png`` — the Polygons editor on the levee: the + on an
    edge of the selected polygon.
  * ``editing_preview_lineup.png`` — the Profile lines editor drawing a new layer
    boundary across a layered slope: the right end lined up with the other lines'
    right ends, with the dashed guide showing.
  * ``interface_view_tools.png`` — the main window's view tools over the Inputs view.
  * ``editing_preview_segment.png`` — the Reinforcement editor drawing a new
    layer: one end placed on the face, the pointer at the other with Shift held.
  * ``editing_preview_path.png`` — the Seep BC editor drawing the levee's
    river-side head boundary on a levee with none yet: the rubber band follows the
    ground and turns up the slope at the toe.

  These four are cropped from the preview at the size an editor opens at, never
  zoomed, and driven by mouse events sent to the preview, as a hand would.
  * ``editing_preview_circle.png`` — the Circles editor drawing a starting circle:
    the center placed above the slope and the pointer snapped to the toe, so the
    circle is an Intercept one; the drawing tag on the shot.
  * ``editing_double_click.png`` — the Profile lines editor a double-click on the
    dam's core outline opens, found by Studio's own hit-test, the core selected.
  * ``editing_undo_history.png`` — the Undo button's history list after four real
    edits, one labeled as the assistant's.
  * ``editing_styles_dialog.png`` — the Styles dialog on the dam, tall enough to
    show every feature style.

Stability-time captures (the Run dialogs' transient controls):

  * ``analysis_run_lem_dialog.png`` — the Run LEM dialog on a model that carries a
    transient seepage solution, so the **Seepage time** group renders live rather
    than disabled. The solution is a real march of the Johnson reservoir-drawdown
    fixture, so the saved-frame dropdown lists the instants that solve actually
    saved.

Parametric captures:

  * ``analysis_sensitivity_fs_time_dialog.png`` / ``analysis_sensitivity_fs_time.png`` —
    the Parametric dialog in **Factor of safety vs time** mode and the **FS vs Time**
    result tab it opens. Both come off ONE real march of the COMBO-3 tutorial dam on
    the mesh that page builds, because the mode reads saved frames: a synthesized
    ledger would list instants no field stands behind, and the result tab would draw
    a curve nothing computed. The march is the minute in this producer.
  * ``analysis_sensitivity_dialog*.png`` and the tornado, curve, design-curve,
    design-miss and back-analysis result tabs — the dialog in each study mode and
    the result each one opens, all on the ACADS simple slope and set up as the
    Parametric pages' worked examples are, so a shot shows the numbers its text
    quotes. The FEM and Seepage versions of the dialog are grabbed unrun.

The main window and the LEM result views:

  * ``studio_main_window.png`` — the home page's and the Studio overview's
    picture of the whole window: FEM mode on RS2 sample 51, meshed and run
    through Build Mesh and Run FEM on their defaults, FEM · Solution in front on
    the shear strain at failure.
  * ``interface_overview.png`` — The Interface's opening figure: the whole window
    after a Spencer search on the dam sample, each part named in red with the
    labels the hand-made figure had. Each label sits on the clearest patch of its
    part, so the figure follows the model and the window's layout.
  * ``analysis_lem_search.png`` / ``analysis_lem_solution.png`` — LEM · Search and
    LEM · Solution after that search, run through the Run LEM path.
  * ``analysis_solution_warnings.png`` — LEM · Solution with its amber
    admissibility strip, Spencer on LEM-1's circle.
  * ``analysis_lem_reliability.png`` — LEM · Reliability after a Taylor series
    run, searched, on the ACADS simple slope.

Crossing-table captures (the LEM Solution view's reinforcement forces):

  * ``analysis_crossing_table.png`` — the **LEM · Solution** view on the LEM-8
    geogrid slope's critical circle, Spencer, with the crossing table under the
    plot. The search is the real one the tutorial runs.
  * ``docs/tutorials/images/lem08_crossings.png`` — that table alone, for LEM-8.
  * ``docs/lem/images/reinf_crossings_pullout.png`` — the table on the same circle
    with ``Lp1 = Lp2 = 10`` ft, set in memory and solved as a single surface, so
    pullout limits every crossing (the reference page's example).

The remaining dialogs and dock panels — Build mesh, the steady Run Seepage dialog,
the welcome window, the DXF import wizard, the GeoStudio and Slide2 import pickers
(which read the vendors' own example files from the local vendor archive and skip
when it is absent), the Global parameters form, the two
Assistant dialogs, the Inputs tree and the two Display panels — are captured the
same way. The Display docks
and the Inputs tree are grabbed off a real :class:`studio.main_window.MainWindow`
built offscreen, so the dock frame, its title bar and the pinned **Styles…** button
are the window's own rather than a stand-in assembled here.

The Assistant settings dialog runs against a THROWAWAY ``QSettings`` file and a
config whose ``api_key`` returns a fixed dummy: the shot must not depend on (or
show anything about) whoever runs it, and it must never touch the real keychain.

Run:  python tools/capture_studio_screenshots.py              # regenerate every PNG
      python tools/capture_studio_screenshots.py parametric   # the Parametric set only
      python tools/capture_studio_screenshots.py crossings    # the crossing tables only
      python tools/capture_studio_screenshots.py preview      # the preview-editing images only
      python tools/capture_studio_screenshots.py imports      # the import pickers only

Exits 0 with a note if PySide6 is not installed (engine-only install — no Studio
layer to capture), mirroring the transient studio smoke test.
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

# Studio's machine-wide settings store is replaced by a scratch ini for the run:
# main() works inside one redirection, and the window builder carries its own, so
# a capture called directly is just as safe. See tools/studio_settings.py.
from tools import studio_settings                     # noqa: E402

try:
    from PySide6.QtWidgets import QApplication, QMessageBox
except Exception:                       # engine-only install — no studio layer
    print("capture_studio_screenshots: PySide6 not installed — skipped.")
    sys.exit(0)

OUT_DIR = os.path.join(REPO_ROOT, "docs", "studio", "images")
# A real reservoir-drawdown transient fixture (materials carry Ss/Sy, the tseep sheet
# carries the pool series + stage times), so nothing needs to be synthesized here.
DAM = os.path.join(REPO_ROOT, "docs/seep/files/xslope_earth_dam_tseep.xlsx")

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


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def capture_run_dialog():
    """Run Seepage dialog, Transient mode — no stage fields, just the caption.

    Built on the earth-dam fixture rather than an empty model, so the model-checks
    box carries what that model actually reports (two anisotropy notes) instead of
    an empty pane."""
    from xslope.fileio import load_slope_data
    from studio.dialogs import RunSeepDialog

    dlg = RunSeepDialog(has_bc2=True, has_tseep=True, defaults={"mode": "transient"},
                        slope_data=load_slope_data(DAM))
    dlg.resize(dlg.sizeHint())
    dlg.show()
    _settle()
    out = os.path.join(OUT_DIR, "analysis_run_seep_transient.png")
    dlg.grab().save(out)
    dlg.close()
    return out


def _solve_transient(path=None, divisions=16):
    """A transient solve of a reservoir-drawdown fixture on a tri3 mesh sized as the
    slope width over ``divisions``: coarse (16) where only the saved times matter, as
    in the Run LEM dialog; Studio's Build Mesh default (100) where the field is drawn.
    Returns (slope_data, runner bundle {seep_data, frames, transient, ...})."""
    from xslope.fileio import load_slope_data
    from xslope.mesh import get_material_polygons, build_mesh_from_polygons
    from studio.runners import SeepRunner

    d = load_slope_data(path or DAM)
    polys = get_material_polygons(d)
    xs = [x for x, _ in d["ground_surface"].coords]
    mesh = _quiet(build_mesh_from_polygons, polys, (max(xs) - min(xs)) / divisions, "tri3")
    d["mesh"] = mesh
    runner = SeepRunner(d, {"mode": "transient"})
    bundle, err = {}, {}
    runner.succeeded.connect(lambda b: bundle.update(b))
    runner.failed.connect(lambda msg: err.setdefault("msg", msg))
    _quiet(runner._run_transient, d, mesh)
    if err:
        raise RuntimeError(f"transient solve failed: {err['msg']}")
    return d, bundle


def capture_playbar():
    """Seep · Transient results view with the play bar under a through-flow frame."""
    from studio.transient import TransientSeepView

    _d, bundle = _solve_transient(divisions=100)     # Build Mesh's default mesh
    seep_data, frames = bundle["seep_data"], bundle["frames"]
    # Match the transient display panel's defaults: NO flow lines (a transient state
    # has no flow net), the instantaneous water levels on, and velocity vectors to read
    # the flow direction.
    opts = {"variable": "head", "levels": 20, "flowlines": False,
            "vectors": True, "phreatic": True, "show_bc_levels": True}
    view = TransientSeepView()
    view.resize(1000, 560)               # the dam's 5:1 section, without empty bands
    view.set_frames(seep_data, frames, opts_getter=lambda: opts,
                    style_getter=lambda: None, keep_index=False)
    view.show()
    _settle()
    # A mid frame: the reservoir has drawn down, so the pool water level sits well below
    # the crest and the velocity vectors show the drainage direction.
    view.set_index(max(view.frame_count() // 3, 1))
    _settle()
    view.canvas._render_current()            # force the raster into the scene
    _settle()
    out = os.path.join(OUT_DIR, "analysis_seep_transient_playbar.png")
    view.grab().save(out)
    view.close()
    return out


def capture_transient_editor():
    """The Transient inputs editor with its live series-vs-time plot populated."""
    from xslope.fileio import load_slope_data
    from studio.editors import TransientDialog

    d = load_slope_data(DAM)
    dlg = TransientDialog(d.get("tseep"), d, None)
    dlg.resize(1220, 640)
    dlg.show()
    _settle()
    dlg._preview.refresh_now()
    _settle()
    dlg._preview.canvas._render_current()     # force the plot raster into the scene
    _settle()
    out = os.path.join(OUT_DIR, "editing_transient_editor.png")
    dlg.grab().save(out)
    dlg.close()
    return out


# --------------------------------------------------------------------------- #
# v21 input fields: polygon Type / Size, profile Size, dload Direction, Side BC
# --------------------------------------------------------------------------- #
# A polygon-based model (no profile sheet, so the Polygons editor is the geometry
# editor) and a profile-based one, both small enough to read at dialog size.
LEVEE_POLY = os.path.join(REPO_ROOT, "docs/seep/files/xslope_levee_poly.xlsx")
LAYERS = os.path.join(REPO_ROOT, "docs/lem/files/xslope_eight_layers.xlsx")
EMBANKMENT = os.path.join(REPO_ROOT, "docs/lem/files/xslope_simple_embankment_mods.xlsx")
# A finite element sample (E/nu set) and an LEM sample: the models the
# preflight/Run-dialog captures are taken on.
GRIFFITHS = os.path.join(REPO_ROOT, "docs/fem/files/xslope_griffiths2.xlsx")
DAM_LEM = os.path.join(REPO_ROOT, "docs/inputs/slope/xslope_dam.xlsx")


def _grab(dlg, name, settle=True):
    """Show, settle and grab a dialog to ``docs/studio/images/<name>``."""
    dlg.show()
    if settle:
        _settle()
    out = os.path.join(OUT_DIR, name)
    dlg.grab().save(out)
    dlg.close()
    return out


def _as_in_the_window(dlg):
    """Give a Run dialog's model checks the buttons they have when the main window
    opens it: the ones that open an input editor."""
    dlg.preflight.connect_model(lambda place: False, lambda label, change: False)
    dlg.resize(dlg.sizeHint())
    return dlg


def _polygon_dialog(select):
    """The Polygons editor on the levee model, with the v21 fields populated for the
    shot: a local mesh Size on the levee zone and a refine region over the grout
    curtain's tip (where a real model would want finer elements). Both are set on the
    loaded dict, never written back to the sample file."""
    from xslope.fileio import load_slope_data
    from studio.editors import PolygonEditor

    d = load_slope_data(LEVEE_POLY)
    d["polygons"][0]["size"] = 1.5
    # The grout curtain's TIP — where the flow field turns hardest and a mesh most
    # needs resolving. Straddles the curtain and the foundation on both sides, which
    # is the case a material Size cannot express and a refine region can.
    grout = next(p["polygon"] for p in d["polygons"]
                 if (d["materials"][p["mat_id"]].get("name") or "") == "grout")
    gx0, gy0, gx1, _gy1 = grout.bounds
    pad = 3.0
    d["refine_zones"] = [{"polygon": [(gx0 - pad, gy0), (gx1 + pad, gy0),
                                      (gx1 + pad, gy0 + 3.5), (gx0 - pad, gy0 + 3.5)],
                          "size": 0.6}]
    return PolygonEditor().build(d, None, select=select)


def capture_polygon_editor():
    """Polygons editor on a material zone: Type 'material', Mat ID live, Size set."""
    return _grab(_polygon_dialog(select=0), "editing_polygon_dialog.png")


def capture_polygon_editor_refine():
    """Polygons editor on the refine region: Mat ID and the material name greyed."""
    dlg = _polygon_dialog(select=None)
    dlg.list.setCurrentRow(dlg.list.count() - 1)      # the refine row, listed last
    return _grab(dlg, "editing_polygon_dialog_refine.png")


def capture_profile_editor():
    """Profile lines editor with a Size on the selected line."""
    from xslope.fileio import load_slope_data
    from studio.editors import ProfileEditor

    d = load_slope_data(LAYERS)
    d["profile_lines"][3]["size"] = 2.5
    return _grab(ProfileEditor().build(d, None, select=3),
                 "editing_geometry_dialog.png")


# --------------------------------------------------------------------------- #
# Editing geometry in the preview: the toolbar row, the + on an edge, a point
# lined up with a vertex, and the main window's view tools
# --------------------------------------------------------------------------- #
# The Polygons editor on the levee model, as in the shots above. The two preview
# shots are the preview's viewport alone, zoomed in on the levee so the gesture
# fills it; the toolbar shot is the row alone, at a width that shows it whole.

#: The editor's size for these shots: wide enough that the toolbar row is whole
#: (narrower, its snap settings fold into a menu), and small enough that the
#: preview's viewport, about 635 x 414 px, is a page-sized picture.
PREVIEW_EDITOR_SIZE = (1200, 640)
#: The levee's right slope, (30.8, 14.5) to (38, 10): its middle is where the +
#: is shown. No other vertex lines up with it there.
LEVEE_RIGHT_SLOPE = ((30.8, 14.5), (38.0, 10.0))
#: The line-up shot draws a new, gently dipping layer boundary across the
#: three-layer slope, below the foundation's top: its left end under the other
#: lines' left ends, and the pointer at the right end (model units).
LINEUP_LEFT = (-30.0, -4.0)
LINEUP_RIGHT = (90.0, -9.0)
#: The max depth for the shot, deeper than the sample's, so the right end lines up
#: with the lines above it (a long guide) rather than the max-depth line's corner
#: just under it.
LINEUP_MAX_DEPTH = -25.0
#: How far off the lined-up x and y the pointer rests, in screen pixels: inside the
#: 8 px reach of lining up (studio.vertex_edit.TOL_PX), so the guides show.
LINEUP_OFFSET_PX = 4


def _preview_mouse(dlg, kind, p, mods=None):
    """One mouse event on the preview's viewport at viewport point ``p``, as a
    person's hand sends it (the vertex editor reads the viewport's events)."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    mods = Qt.NoModifier if mods is None else mods
    w = dlg._preview.canvas.view.viewport()
    typ, button, buttons = {
        "press": (QEvent.MouseButtonPress, Qt.LeftButton, Qt.LeftButton),
        "release": (QEvent.MouseButtonRelease, Qt.LeftButton, Qt.NoButton),
        "move": (QEvent.MouseMove, Qt.NoButton, Qt.NoButton),
    }[kind]
    _app.sendEvent(w, QMouseEvent(typ, QPointF(p), QPointF(w.mapToGlobal(p)),
                                  button, buttons, mods))


def _preview_editor():
    """The levee's Polygons editor with the levee zone selected, shown at
    :data:`PREVIEW_EDITOR_SIZE` and rendered."""
    dlg = _polygon_dialog(select=0)
    dlg.resize(*PREVIEW_EDITOR_SIZE)
    dlg.show()
    for _ in range(100):
        _settle(2)
        if dlg._preview.canvas.scene_transform() is not None:
            break
    _settle()
    return dlg


#: The size an editor with a preview opens at (studio.editors), so the gesture shots
#: show the preview at the scale a person first sees it, with no zoom (Norm 1087a).
OPEN_EDITOR_SIZE = (1600, 1000)


def _open_preview(dlg, preview):
    """Show ``dlg`` at :data:`OPEN_EDITOR_SIZE` (sized after show(), which holds a
    dialog to the small offscreen screen) and let ``preview`` render at Fit."""
    dlg.show()
    dlg.resize(*OPEN_EDITOR_SIZE)
    for _ in range(100):
        _settle(2)
        if preview.canvas.scene_transform() is not None:
            break
    _settle(40)
    preview.canvas.fit()
    _settle()


def _grab_box(preview, name, x0, y0, x1, y1, pad=10):
    """Grab the part of the preview's viewport over the model box (x0, y0)-(x1, y1),
    at the view the editor opens with: cropped, never zoomed, so lines and marks are
    drawn at the size the editor draws them."""
    from PySide6.QtCore import QRect

    canvas = preview.canvas
    vp = canvas.view.viewport()
    a = canvas.data_to_viewport(x0, y1)
    b = canvas.data_to_viewport(x1, y0)
    rect = QRect(a, b).normalized().adjusted(-pad, -pad, pad, pad) & vp.rect()
    out = os.path.join(OUT_DIR, name)
    vp.grab(rect).save(out)
    return out


def _grab_preview_viewport(dlg, name, top_y=None):
    """Grab the preview's viewport, from the model elevation ``top_y`` (the empty
    sky above it left out) down to the bottom edge, where the coordinate box is."""
    from PySide6.QtCore import QRect

    vp = dlg._preview.canvas.view.viewport()
    top = 0
    if top_y is not None:
        top = max(0, dlg._preview.canvas.data_to_viewport(0.0, top_y).y())
    out = os.path.join(OUT_DIR, name)
    vp.grab(QRect(0, top, vp.width(), vp.height() - top)).save(out)
    dlg.close()
    return out


def capture_preview_toolbar():
    """The row of tools over an editor's preview — Delete, Undo, Redo; the snap
    settings; Fit, the zoom magnifiers and the hand — cut at its last control (the
    row's stretch is empty space)."""
    from PySide6.QtCore import QRect, Qt
    from PySide6.QtWidgets import QWidget

    dlg = _preview_editor()
    bar = dlg._vertex_edit.bar
    right = max(w.geometry().right()
                for w in bar.findChildren(QWidget, options=Qt.FindDirectChildrenOnly)
                if w.isVisible())
    out = os.path.join(OUT_DIR, "editing_preview_toolbar.png")
    bar.grab(QRect(0, 0, right + 1, bar.height())).save(out)
    dlg.close()
    return out


def capture_preview_insert():
    """The + on an edge of the selected polygon: the pointer on the middle of the
    levee's right slope, the edge lit, the coordinate box showing the point."""
    dlg = _polygon_dialog(select=0)
    _open_preview(dlg, dlg._preview)
    (xa, ya), (xb, yb) = LEVEE_RIGHT_SLOPE
    p = dlg._preview.canvas.data_to_viewport((xa + xb) / 2, (ya + yb) / 2)
    _preview_mouse(dlg, "move", p)
    _settle()
    out = _grab_box(dlg._preview, "editing_preview_insert.png", 0.0, 8.0, 58.0, 16.5)
    dlg.close()
    return out


def capture_preview_lineup():
    """A new layer boundary being drawn across a layered slope in the Profile lines
    editor: the left end placed a few pixels off the other lines' left ends, so it
    lines up under them, and the pointer a few pixels off their right ends, so the
    point takes that x exactly and the dashed green guide shows: a line spanning
    the model, end to end."""
    from PySide6.QtWidgets import QPushButton
    from xslope.fileio import load_slope_data
    from studio.editors import ProfileEditor

    d = _quiet(load_slope_data, MULT_LAYERS)
    d["max_depth"] = LINEUP_MAX_DEPTH
    dlg = ProfileEditor().build(d, None)
    _open_preview(dlg, dlg._preview)
    add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add line")
    add.click()
    _settle()
    canvas = dlg._preview.canvas
    q = canvas.data_to_viewport(*LINEUP_LEFT)
    q.setX(q.x() + LINEUP_OFFSET_PX)
    for kind in ("move", "press", "release"):
        _preview_mouse(dlg, kind, q)
    _settle()
    p = canvas.data_to_viewport(*LINEUP_RIGHT)
    p.setX(p.x() - LINEUP_OFFSET_PX)
    _preview_mouse(dlg, "move", p)
    _settle()
    out = _grab_box(dlg._preview, "editing_preview_lineup.png", -30.0, -12.0, 90.0, 20.0)
    dlg.close()
    return out


def capture_view_tools():
    """The main window's view tools over the Inputs view — Fit, zoom in, zoom out,
    zoom to box — and the double-click hint beside them, cut at the hint."""
    from PySide6.QtCore import QRect

    mw = _main_window()
    canvas = mw.canvas
    mw.view_tabs.setCurrentWidget(canvas)
    _settle()
    hint = canvas._hint_label
    top = min(b.geometry().top() for b in canvas.tool_buttons().values())
    bottom = max(b.geometry().bottom() for b in canvas.tool_buttons().values())
    right = hint.geometry().right() if hint.isVisible() else max(
        b.geometry().right() for b in canvas.tool_buttons().values())
    out = os.path.join(OUT_DIR, "interface_view_tools.png")
    pad = 4
    # Down to the plot's frame but not onto it: the row alone.
    low = min(bottom + pad, canvas.view.geometry().top() - 1)
    canvas.grab(QRect(0, max(0, top - pad), right + 2 * pad,
                      low - max(0, top - pad) + 1)).save(out)
    return out


#: The new geogrid layer drawn in the segment shot: from the face (y = 0.8 x on the
#: reinforced-wall sample) out level to the other layers' length, between the top
#: layer (y = 20) and the crest (y = 24).
SEGMENT_NEW_LAYER = ((27.5, 22.0), (47.5, 22.0))


def capture_preview_segment():
    """A new reinforcement layer being drawn, in the list view: Add, one end placed
    on the face, and the pointer at the other end with Shift held (a few pixels of
    a hand's wobble, which the lock takes out), so the rubber band runs level and
    the coordinate box gives the length and angle."""
    from types import SimpleNamespace
    from PySide6.QtCore import QRect, Qt
    from PySide6.QtWidgets import QPushButton
    from xslope.fileio import load_slope_data
    from studio.editors import ReinforcementEditor

    dlg = ReinforcementEditor().build(_quiet(load_slope_data, REINFORCE), None)
    dlg.set_view_mode("list")
    lv = dlg._list_view
    view = SimpleNamespace(_preview=lv._preview)
    _open_preview(dlg, lv._preview)
    add = next(b for b in lv.findChildren(QPushButton) if b.text() == "Add line")
    add.click()
    _settle()
    canvas = view._preview.canvas
    a, b = SEGMENT_NEW_LAYER
    pa = canvas.data_to_viewport(*a)
    for kind in ("move", "press", "release"):
        _preview_mouse(view, kind, pa)
    _settle()
    pb = canvas.data_to_viewport(*b)
    pb.setY(pb.y() + 3)
    _preview_mouse(view, "move", pb, Qt.ShiftModifier)
    _settle()
    out = _grab_box(lv._preview, "editing_preview_segment.png", -10.0, -2.0, 70.0, 27.0)
    dlg.close()
    return out


#: The seepage boundary drawn in the path shot: the levee's river-side head, on a
#: levee with no boundaries yet. The first point is on the river-side ground and the
#: pointer partway up the river-side slope, so the rubber band runs along the ground
#: and turns the corner at the toe (the boundary the levee model itself has).
PATH_FIRST_POINT = (5.0, 10.0)
PATH_POINTER = (24.0, 12.5)


def capture_preview_path():
    """A new seepage boundary being drawn along the model's outline: Add boundary,
    one point placed on the river-side ground, and the pointer partway up the
    river-side slope, so the rubber band follows the ground round the toe."""
    from types import SimpleNamespace
    from PySide6.QtWidgets import QPushButton
    from xslope.fileio import load_slope_data
    from studio.editors import SeepBcEditor

    data = _quiet(load_slope_data, LEVEE_POLY)
    data["seepage_bc"] = {"specified_heads": [], "specified_fluxes": [],
                          "exit_face": []}
    dlg = SeepBcEditor().build(data, None)
    w = dlg._sets[0]
    view = SimpleNamespace(_preview=w._preview)
    _open_preview(dlg, w._preview)
    add = next(b for b in w.findChildren(QPushButton) if b.text() == "Add boundary")
    add.click()
    _settle()
    canvas = view._preview.canvas
    pa = canvas.data_to_viewport(*PATH_FIRST_POINT)
    for kind in ("move", "press", "release"):
        _preview_mouse(view, kind, pa)
    _settle()
    _preview_mouse(view, "move", canvas.data_to_viewport(*PATH_POINTER))
    _settle()
    out = _grab_box(w._preview, "editing_preview_path.png", 0.0, 8.0, 58.0, 16.5)
    dlg.close()
    return out


CIRCLE_CENTER = (10.0, 40.0)
CIRCLE_POINTER = (0.4, 0.5)        # a few pixels off the toe: the point snap takes it


def capture_preview_circle():
    """A starting circle being drawn in the Circles editor: Add circle, the center
    placed above the slope, and the pointer on the toe, where the point snap makes
    it an Intercept circle. The whole circle follows the pointer, and the drawing
    tag names the step. Grabbed from the view, so the tag is on the shot."""
    from types import SimpleNamespace
    from PySide6.QtWidgets import QPushButton
    from xslope.fileio import load_slope_data
    from studio.editors import CirclesEditor

    d = _quiet(load_slope_data, PILES)
    d["piles"] = []                    # the section alone under the circle
    d["circles"] = []
    dlg = CirclesEditor().build(d, None)
    # Wide enough that the preview beside the circle table is a real plot; sized
    # after show(), which holds a dialog to the (small) offscreen screen.
    dlg.show()
    dlg.resize(1200, 720)
    view = SimpleNamespace(_preview=dlg._preview)
    for _ in range(100):
        _settle(2)
        if view._preview.canvas.scene_transform() is not None:
            break
    _settle(40)                        # the render at the new size lands
    add = next(b for b in dlg.findChildren(QPushButton) if b.text() == "Add circle")
    add.click()
    _settle()
    canvas = view._preview.canvas
    pc = canvas.data_to_viewport(*CIRCLE_CENTER)
    for kind in ("move", "press", "release"):
        _preview_mouse(view, kind, pc)
    _settle()
    _preview_mouse(view, "move", canvas.data_to_viewport(*CIRCLE_POINTER))
    _settle()
    out = os.path.join(OUT_DIR, "editing_preview_circle.png")
    canvas.view.grab().save(out)
    dlg.close()
    return out


PREVIEW_SHOTS = (capture_preview_toolbar, capture_preview_insert,
                 capture_preview_lineup, capture_view_tools, capture_preview_segment,
                 capture_preview_path, capture_preview_circle)


def capture_dloads_editor():
    """Distributed loads editor with one normal load and one vertical."""
    from xslope.fileio import load_slope_data
    from studio.editors import DloadsEditor

    d = load_slope_data(EMBANKMENT)
    # Two loads on this model; make the second a gravity surcharge so the dialog
    # shows both Directions at once and the preview shows the vertical arrows.
    d["dload_dirs"] = ["normal", "vertical"]
    dlg = DloadsEditor().build(d, None, select=(0, 1))
    dlg.show()
    _settle()
    dlg._preview.refresh_now()
    _settle()
    dlg._preview.canvas._render_current()
    _settle()
    out = os.path.join(OUT_DIR, "editing_dloads_editor.png")
    dlg.grab().save(out)
    dlg.close()
    return out


def capture_line_loads_editor():
    """Line loads editor with two loads on the embankment's crest — a facing plate
    straight down and a crane pad leaning out — the first selected, so the preview
    draws its arrow emphasized beside the other's dimmed one."""
    from xslope.fileio import load_slope_data
    from studio.editors import LineLoadsEditor

    d = _quiet(load_slope_data, EMBANKMENT)
    d["line_loads"] = [
        {"label": "Facing plate", "x": 30.0, "y": 20.0, "P": 500.0, "angle": -90.0},
        {"label": "Crane pad", "x": 50.0, "y": 20.0, "P": 250.0, "angle": -75.0}]
    dlg = LineLoadsEditor().build(d, None)
    dlg.resize(1100, 560)
    dlg.show()
    _settle()
    dlg._editable.select_row(0)
    dlg._preview.refresh_now()
    _settle()
    out = os.path.join(OUT_DIR, "editing_line_loads_editor.png")
    dlg.grab().save(out)
    dlg.close()
    return out


MULT_LAYERS = os.path.join(REPO_ROOT, "docs/lem/files/xslope_simple_mult_layers.xlsx")
WEAK_LAYER = os.path.join(REPO_ROOT, "docs/lem/files/xslope_acads_weak_layer.xlsx")


def _grab_wide(dlg, name, size, preview=None):
    """Show a dialog, size it (after show(), which holds a dialog to the small
    offscreen screen), let its preview render at that size, and grab it."""
    dlg.show()
    dlg.resize(*size)
    if preview is not None:
        for _ in range(100):
            _settle(2)
            if preview.canvas.scene_transform() is not None:
                break
    _settle(40)
    if preview is not None:
        preview.refresh_now()
        _settle()
    out = os.path.join(OUT_DIR, name)
    dlg.grab().save(out)
    dlg.close()
    return out


def capture_circles_editor():
    """Circles editor on a three-layer slope, holding the circles Generate starting
    circles builds (a toe Intercept circle and two Depth circles), with entry and exit
    ranges in the search window. The toe circle is selected, so its Depth and R cells
    are grayed and the preview emphasizes it."""
    from xslope.fileio import load_slope_data
    from xslope.generators import generate_starting_circles
    from studio.editors import CirclesEditor

    d = _quiet(load_slope_data, MULT_LAYERS)
    d["circles"] = _quiet(generate_starting_circles, d)
    d["search_window"] = {"entry_x_min": 45.0, "entry_x_max": 70.0,
                          "exit_x_min": -10.0, "exit_x_max": 5.0}
    dlg = CirclesEditor().build(d, None)
    dlg._editable.select_row(0)
    return _grab_wide(dlg, "editing_circles_editor.png", (1200, 760), dlg._preview)


def capture_noncirc_editor():
    """Non-circular surface editor on the weak-layer model: four points, the two in
    the weak layer Horiz and the two ends Free, with one of the Horiz points
    selected."""
    from xslope.fileio import load_slope_data
    from studio.editors import NonCircEditor

    d = _quiet(load_slope_data, WEAK_LAYER)
    dlg = NonCircEditor().build(d, None)
    dlg._editable.select_row(1)
    return _grab_wide(dlg, "editing_noncirc_editor.png", (1100, 600), dlg._preview)


def capture_piezo_editor():
    """Piezometric lines editor on the earth dam: Line 1 (the dam's phreatic line)
    in its tab, with the Line 2 tab beside it for rapid drawdown."""
    from xslope.fileio import load_slope_data
    from studio.editors import PiezoEditor

    d = _quiet(load_slope_data, DAM_LEM)
    dlg = PiezoEditor().build(d, None)
    return _grab_wide(dlg, "editing_piezo_editor.png", (1100, 600),
                      getattr(dlg, "_preview", None))


def capture_run_fem_dialog():
    """Run FEM dialog: the v21 Side BC selector and the model checks.

    On a real finite element sample (Griffiths & Lane's slope), so the checks box
    shows a finding the model genuinely carries — the material has no tensile cap,
    which grants it unbounded tension and raises the strength-reduction factor of
    safety with nothing else on screen to show it."""
    from xslope.fileio import load_slope_data
    from studio.dialogs import RunFemDialog

    d = load_slope_data(GRIFFITHS)
    dlg = RunFemDialog(defaults={}, slope_data=d,
                       material_names=[m.get("name", "") for m in d["materials"]])
    return _grab(_as_in_the_window(dlg), "analysis_run_fem_dialog.png")


# --------------------------------------------------------------------------- #
# Preflight: the findings a Run dialog shows, and the methods it dims
# --------------------------------------------------------------------------- #
# Both run on real sample models with ONE thing changed in memory for the shot, and
# both changes are the ones a user actually makes: a model whose starting circles
# have not been entered yet, and a model carrying both surface families.

def capture_run_lem_preflight():
    """Run LEM with an error standing: Run refused, and the fix offered as a button.

    The dam sample with its circles sheet emptied — the state every model passes
    through while it is being built. The error is the registry's own sentence, and
    the remedy button beside it is the starting-circle generator."""
    from xslope.fileio import load_slope_data
    from studio.dialogs import RunLemDialog

    d = load_slope_data(DAM_LEM)
    d["circles"] = []
    dlg = _as_in_the_window(RunLemDialog(defaults={}, slope_data=d))
    return _grab(dlg, "analysis_run_lem_preflight.png")


def capture_model_checks():
    """Run LEM with an error and a warning, the warning selected with its two fixes.

    The dam sample with two changes a user makes: the core's unit weight left blank,
    and Water loads set to manual with no water entered on the dloads sheet."""
    from xslope.fileio import load_slope_data
    from studio.dialogs import RunLemDialog

    d = _quiet(load_slope_data, DAM_LEM)
    d["materials"][1]["gamma"] = 0.0
    d["water_loads"] = "manual"
    d["dloads"] = []
    dlg = _as_in_the_window(RunLemDialog(defaults={}, slope_data=d))
    dlg.show()
    _settle()
    dlg.preflight._list.setCurrentRow(1)
    return _grab(dlg, "model_checks.png")


# --------------------------------------------------------------------------- #
# The Run LEM dialog against a transient seepage solution
# --------------------------------------------------------------------------- #
# The Johnson reservoir-drawdown fixture: a rapid-drawdown LEM model that also
# carries a tseep sheet, so it is the one sample where the Run LEM dialog shows
# every control it has — the seepage-time selector included.
JOHNSON_TSEEP = os.path.join(REPO_ROOT, "docs/lem/files/xslope_johnson_res_rapid.xlsx")


def capture_run_lem_dialog():
    """The Run LEM dialog with the Seepage time group live.

    A stability run against a transient seepage march reads ONE instant of it, so
    the dialog names which. The group is only meaningful with a solution in hand —
    the saved-frame dropdown lists the instants a march actually saved — so this is
    taken after really marching the fixture, on the same coarse tri3 mesh and
    through the same runner the transient captures use.

    The model handed to the dialog is the one the solve worked on — mesh included —
    because that is the state a user is in when they open Run LEM: the seepage
    analysis has just run, and its frames are what the stability run will read. One
    frame is staged into ``seep_u`` first, which is what a run leaves behind, so the
    model checks read a model that is ready rather than one still missing its
    pore-pressure field."""
    from xslope.seep import select_transient_frame_u
    from studio.dialogs import RunLemDialog

    d, bundle = _solve_transient(JOHNSON_TSEEP)
    select_transient_frame_u(d, bundle["transient"])
    dlg = RunLemDialog(defaults={}, slope_data=d, transient=bundle["transient"])
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_run_lem_dialog.png")


# --------------------------------------------------------------------------- #
# Build mesh, steady Run Seepage, DXF import, Global parameters
# --------------------------------------------------------------------------- #
# A steady seepage sample with a second BC set, so the Run Seepage dialog shows the
# BC-set choice the docs describe rather than a lone "Set 1".
SEEP_TWO_BC = os.path.join(REPO_ROOT, "docs/lem/files/xslope_earth_dam_rapid.xlsx")


def capture_build_mesh_dialog():
    """Build mesh, as it opens: auto-size on, feature refinement off, and a blank
    1D element size — the state a model that says nothing opens in."""
    from studio.dialogs import BuildMeshDialog

    dlg = BuildMeshDialog(defaults={})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_build_mesh_dialog.png")


def capture_build_mesh_dialog_refine():
    """Build mesh with an explicit target size, a stated 1D element size and
    feature refinement on, so the Refinement factor is live, Size divisions is
    greyed, and the pair of shots covers both states of the 1D size box."""
    from studio.dialogs import BuildMeshDialog

    dlg = BuildMeshDialog(defaults={"auto_size": False, "target_size": 1.0,
                                    "element_size_1d": 0.5,
                                    "refine_near_features": True})
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_build_mesh_dialog_refine.png")


def capture_unpack_package_dialog():
    """Opening a project package: where its files will be unpacked to.

    The package path is a stand-in that does not exist on this machine, which is
    what the shot wants — a destination that is still free, so the dialog shows the
    default folder and the plain Unpack and Open button rather than the
    already-exists question."""
    from studio.dialogs import UnpackPackageDialog

    dlg = UnpackPackageDialog("/Users/you/Projects/xslope_earth_dam.xslz")
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "usage_unpack_package_dialog.png")


def capture_welcome_dialog():
    """The welcome window as a first launch shows it.

    On a throwaway settings file, for two reasons: the shot must not read (or
    write) the preferences of whoever runs the capture, and a store with nothing in
    it is what a first launch is — so **Don't show this again** appears ticked, the
    way the person in the screenshot would find it."""
    import tempfile
    from PySide6.QtCore import QSettings
    from studio.welcome import WelcomeDialog

    with tempfile.TemporaryDirectory() as tmp:
        settings = QSettings(os.path.join(tmp, "welcome.ini"), QSettings.IniFormat)
        dlg = WelcomeDialog(settings=settings)
        dlg.resize(dlg.sizeHint())
        return _grab(dlg, "overview_welcome_window.png")


def capture_run_seep_dialog():
    """The Run Seepage dialog in Steady mode, on a model with two BC sets.

    Two sets is what makes the both-sets caption appear (a steady run solves
    both automatically), which is the thing the surrounding prose describes; a
    one-set model shows the tolerance alone."""
    from xslope.fileio import load_slope_data
    from studio.dialogs import RunSeepDialog

    d = load_slope_data(SEEP_TWO_BC)
    dlg = RunSeepDialog(has_bc2=True, has_tseep=False, defaults={"mode": "steady"},
                        slope_data=d)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_run_seep_dialog.png")


def capture_report_dialog():
    """File → Generate Report…, composed the way a real submittal would be.

    The solutions are stated rather than solved: the Methods list marks which
    bundles were run, so a synthetic pair shows the control doing its job without
    this script running an analysis. Two methods are ticked, which is the picture
    the surrounding prose describes — a report that documents both in full. The
    metadata fields are filled in because empty boxes photograph as a broken
    dialog.

    The contents tree is opened to its full height before the grab. The dialog's
    own size hint sizes the tree to the controls beside it, which on a tree of
    four engine branches leaves the last of them below a scrollbar — a picture of
    a control with most of it cut off. Measured from the rows themselves, so a row
    added to :data:`studio.report_dialog.CONTENT_TREE` grows the shot with it."""
    from PySide6.QtCore import Qt

    from xslope.fileio import load_slope_data
    from studio.report_dialog import ReportDialog

    d = _quiet(load_slope_data, DAM_LEM)
    solutions = {"lem": [{"results": {"FS": 1.532, "method": "spencer"},
                          "method": "spencer"},
                         {"results": {"FS": 1.548, "method": "bishop"},
                          "method": "bishop"}]}
    dlg = ReportDialog(slope_data=d, solutions=solutions, model_path=DAM_LEM,
                       default_method="spencer")
    for item in dlg._method_items():
        if item.data(Qt.UserRole) == "bishop":
            item.setCheckState(Qt.Checked)
    # The output path is overwritten with an illustrative one: the real default
    # is wherever this script happens to run, which is nobody's project folder.
    dlg.path.setText("/Users/you/projects/riverside/xslope_dam_report.docx")
    dlg.title.setText("Riverside Dam — Downstream Slope")
    dlg.project_number.setText("2026-114")
    dlg.organization.setText("Example Engineering")
    dlg.author.setText("N. L. Jones")
    _open_tree(dlg.contents)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "reports_dialog.png")


def _open_tree(tree):
    """Size ``tree`` to its own contents: every expanded row showing at once, and
    every label printed rather than elided."""
    from PySide6.QtWidgets import QTreeWidgetItemIterator

    rows = 0
    it = QTreeWidgetItemIterator(tree, QTreeWidgetItemIterator.NotHidden)
    while it.value():
        rows += tree.visualItemRect(it.value()).height()
        it += 1
    tree.setMinimumHeight(rows + tree.header().height() + 2 * tree.frameWidth())
    tree.setMinimumWidth(tree.sizeHintForColumn(0) + 2 * tree.frameWidth())


def capture_dxf_wizard():
    """The DXF import wizard on a drawing xslope wrote itself.

    The dam sample is exported through :func:`xslope.cad.export_dxf` to a temporary
    file and read straight back with the reader the importer uses, so the layer list
    and the suggested targets are the real ones — material zones, per-material
    profile lines, the search circles and the piezometric line — rather than a
    hand-written fixture."""
    import tempfile
    from xslope.cad import export_dxf, read_dxf_layers, suggest_dxf_target
    from xslope.fileio import load_slope_data
    from studio.dialogs import DxfImportDialog

    d = load_slope_data(DAM_LEM)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "dam.dxf")
        _quiet(export_dxf, d, path)
        layers, _warnings = read_dxf_layers(path)
    dlg = DxfImportDialog(layers, suggest_dxf_target)
    return _grab(dlg, "analysis_dxf_import_wizard.png")


# --------------------------------------------------------------------------- #
# The two-view line editors (reinforcement, piles)
#
# Both views of each, on the rich samples: the LIST view is what the editor opens
# on and what the reference page describes, the TABLE view is the bulk-entry path
# and is shot with EVERY column on show (both usage toggles) and the preview
# collapsed, because its subject is the column run itself — which is the sheet's,
# and which is what makes a block copied out of a worksheet or a tutorial land.
# --------------------------------------------------------------------------- #
REINFORCE = os.path.join(REPO_ROOT, "docs/lem/files/xslope_reinforce.xlsx")
PILES = os.path.join(REPO_ROOT, "docs/lem/files/xslope_piles.xlsx")
# The joints sheet showcase built for the input-template page: the same slope as
# REINFORCE with four joint lines, one of each reading the columns carry.
JOINTS = os.path.join(REPO_ROOT, "docs/usage/sample_sheets/sheets_joints.xlsx")


def _line_editor(editor_cls, path, mode, size):
    """A two-view line editor on ``path``, switched to ``mode`` and sized for a shot."""
    from xslope.fileio import load_slope_data

    dlg = editor_cls().build(_quiet(load_slope_data, path), None)
    dlg.set_view_mode(mode)
    for cb in dlg._toggles.values():        # every column, LEM and FEM
        if not cb.isChecked():
            cb.setChecked(True)
    dlg.resize(*size)
    if mode == "table":
        # The table's columns are the subject here. The dialog is widened to
        # whatever the columns need, measured — every column has to be on the shot,
        # and which columns there are is the point of it — and the table gets the
        # height of all its rows, the preview (which no longer collapses: the
        # splitter's grip only shares the height) the rest.
        #
        # The column widths are the editor's own (studio.editors fits every table to
        # its content when it builds it), not a width imposed for the photograph:
        # what the reader is shown is what the dialog does.
        table = dlg._table.table
        split = dlg._table_split
        # Shown before measuring, and measured twice: an unshown dialog's viewport
        # has not been laid out yet, and the difference it reports between the dialog
        # and the viewport is a couple of hundred pixels of chrome that do not exist
        # — which is a blank band to the right of the last column on the shot. The
        # second pass measures the dialog the first one produced.
        dlg.show()
        for _ in range(2):
            _settle()
            chrome = dlg.width() - table.viewport().width()  # all but the columns
            dlg.resize(table.horizontalHeader().length() + chrome, size[1])
            _settle()
            top = split.widget(0)
            rows = sum(table.rowHeight(r) for r in range(table.rowCount()))
            need = top.height() - table.viewport().height() + rows + 2
            total = sum(split.sizes())
            split.setSizes([need, max(0, total - need)])
    else:
        dlg._list_view.list.setCurrentRow(0)
        # Tall enough for the whole form: the groups are the shot's subject, and the
        # last of them (Type, with the Dir and Appl its preset fills) must not be
        # below the scroll. Measured from the form itself rather than guessed.
        _settle()
        scroll = dlg._list_view._form_scroll
        chrome = dlg.height() - scroll.viewport().height()
        dlg.resize(size[0], scroll.widget().sizeHint().height() + chrome)
    return dlg


def capture_reinforcement_editor():
    """Reinforcement editor, list view: the five form groups on the first geogrid
    layer, with the Type group's filled Dir/Appl and the preview's pullout markers."""
    from studio.editors import ReinforcementEditor

    return _grab(_line_editor(ReinforcementEditor, REINFORCE, "list", (1240, 660)),
                 "editing_reinforcement_editor.png")


def capture_reinforcement_table():
    """Reinforcement editor, table view: every column, in the reinforce sheet's
    order, Label first."""
    from studio.editors import ReinforcementEditor

    return _grab(_line_editor(ReinforcementEditor, REINFORCE, "table", (930, 720)),
                 "editing_reinforcement_table.png")


def capture_joints_editor():
    """Joints editor, list view: the four form groups on the first joint line, with
    the section preview drawing every line in the joint style."""
    from studio.editors import JointsEditor

    return _grab(_line_editor(JointsEditor, JOINTS, "list", (1240, 700)),
                 "editing_joints_editor.png")


def _joints_network_model():
    """The joints showcase with a joint REGION drawn on it.

    The region is a polygon of Type 'joints' — an authoring region the network
    generators clip a set to, which is how a set is confined to ground no
    material boundary draws. Set on the loaded dict, never written back to the
    sample file, exactly as the refine region on the polygon shot is.
    """
    from xslope.fileio import load_slope_data

    d = _quiet(load_slope_data, JOINTS)
    x0, y0, x1, y1 = d["domain_polygon"].bounds
    d["joint_zones"] = [{
        "polygon": [(x0 + 0.35 * (x1 - x0), y0 + 0.30 * (y1 - y0)),
                    (x0 + 0.75 * (x1 - x0), y0 + 0.30 * (y1 - y0)),
                    (x0 + 0.75 * (x1 - x0), y0 + 0.72 * (y1 - y0)),
                    (x0 + 0.35 * (x1 - x0), y0 + 0.72 * (y1 - y0))],
        "label": "North block", "size": None, "mat_id": None}]
    return d


def _rock_slope_model():
    """A rock cut with a 60-degree face and one rock material, built in memory.

    The network shot's subject is a bedding set over a whole rock slope, and no
    committed model is one: the sample models are soil slopes, and a set drawn on
    one reads as hatching rather than as bedding. The section is a polygon and a
    material, so the preview draws exactly what a rock cut looks like, and the
    sample files stay untouched.
    """
    from shapely.geometry import LineString, Polygon
    from xslope.fileio import load_slope_data

    d = _quiet(load_slope_data, JOINTS)
    pts = [(0.0, 0.0), (62.0, 0.0), (62.0, 26.0), (36.0, 26.0), (24.0, 5.0),
           (0.0, 5.0)]
    rock = dict(d["materials"][0])
    rock.update({"name": "rock", "gamma": 26.0, "option": "mc", "c": 400.0,
                 "phi": 40.0, "E": 5.0e6, "nu": 0.25, "t_cut": 0.0, "u": "none",
                 "ru": 0.0})
    d["materials"] = [rock]
    d["polygons"] = [{"polygon": Polygon(pts), "mat_id": 0, "size": None}]
    d["domain_polygon"] = Polygon(pts)
    d["ground_surface"] = LineString([(0.0, 5.0), (24.0, 5.0), (36.0, 26.0),
                                      (62.0, 26.0)])
    d["profile_lines"] = []
    d["max_depth"] = 0.0
    d["unit_system"] = "si"
    d["gamma_water"] = 9.81
    for key in ("joint_lines", "joint_zones", "reinforce_lines",
                "reinforcement_lines", "pile_lines", "dloads", "dloads2",
                "dload_dirs", "dload2_dirs", "circles", "non_circ", "line_loads",
                "piezo_line", "piezo_line2", "refine_zones", "ssr_zones"):
        d[key] = []
    return d


def capture_joint_network_dialog():
    """The Build network dialog: a bedding set over a rock cut, with the traces it
    resolves to previewed beside the parameters."""
    from studio.network_dialog import BuildNetworkDialog

    d = _rock_slope_model()
    dlg = BuildNetworkDialog(d, d.get("joint_lines") or [], None)
    dlg._name.setText("bed")
    dlg._kind.setCurrentIndex(0)                       # parallel set
    # The face descends to the LEFT, so the bedding has to as well to daylight in
    # it — the case a user reaches for slip joints over. The dialog's dip is
    # counter-clockwise from horizontal, so that is the positive sign here.
    for key, value in (("dip", "35"), ("spacing", "2.5"), ("offset", "0")):
        dlg._param_edits["parallel"][key].setText(value)
    for key, value in (("c", "0"), ("phi", "38"), ("dil", "5"), ("t_cut", "0")):
        dlg._prop_edits[key].setText(value)
    dlg.show()
    _settle()
    # The dialog sizes its preview against the screen it is on, and the offscreen
    # platform reports a small one — so the WIDTH is set here for the shot, as
    # the two-view editors' shots set theirs.
    dlg.resize(1180, dlg.height())
    _settle()
    # The height is measured, not chosen: the parameters, the region and the
    # property set are the shot's subject and none of them may be below the
    # scroll. Measured twice, the way the two-view line editors are — the first
    # pass reports the chrome of an unshown layout,
    # which is a band of nothing along the bottom of the shot; the second
    # measures the dialog the first one produced.
    scroll = dlg._form_scroll
    for _ in range(2):
        chrome = dlg.height() - scroll.viewport().height()
        dlg.resize(dlg.width(), scroll.widget().sizeHint().height() + chrome)
        _settle()
    dlg._preview.refresh_now()
    _settle()
    return _grab(dlg, "editing_joint_network_dialog.png", settle=False)


def capture_joints_editor_network():
    """The joints editor after a network was built: the generated rows named for
    their set, the Build network button that made them, and the Remove set /
    Remove all buttons that take one network or all of them."""
    from studio.editors import JointsEditor
    from xslope.joints import JointSet

    d = _joints_network_model()
    jset = JointSet("bed", "parallel", {"dip": 25.0, "spacing": 2.5},
                    region="poly:North block",
                    props={"c": 0.0, "phi": 34.0, "dil": 5.0})
    typed = d.get("joint_lines") or []
    first_generated = len(typed)
    d["joint_lines"] = typed + jset.generate(d)
    dlg = JointsEditor().build(d, None)
    dlg.set_view_mode("table")
    dlg.resize(1000, 760)
    dlg.show()
    # The dialog widened to whatever the columns need, measured: the generated
    # rows and their Label column are the subject, and a column cut off at the
    # right edge is the one thing the shot must not do. Two passes, as the
    # two-view editor shots take. The table gets ten rows' height, the preview
    # (which no longer collapses) the rest.
    table = dlg._table.table
    split = dlg._table_split
    for _ in range(2):
        _settle()
        chrome = dlg.width() - table.viewport().width()
        dlg.resize(table.horizontalHeader().length() + chrome, dlg.height())
        _settle()
        top = split.widget(0)
        rows = sum(table.rowHeight(r) for r in range(min(10, table.rowCount())))
        need = top.height() - table.viewport().height() + rows + 2
        split.setSizes([need, max(0, sum(split.sizes()) - need)])
    # On one of the generated rows: Remove set acts on the set the selection
    # belongs to, so a shot of it grayed would show the one state the button is
    # not in when a network is what you are looking at.
    dlg._table.select_row(first_generated + 1)
    _settle()
    return _grab(dlg, "editing_joints_network_rows.png", settle=False)


def capture_piles_editor():
    """Piles editor, list view: the four form groups on the first pile."""
    from studio.editors import PilesEditor

    return _grab(_line_editor(PilesEditor, PILES, "list", (1240, 660)),
                 "editing_piles_editor.png")


def capture_piles_table():
    """Piles editor, table view: every column, in the piles sheet's order."""
    from studio.editors import PilesEditor

    return _grab(_line_editor(PilesEditor, PILES, "table", (830, 660)),
                 "editing_piles_table.png")


def _materials_demo():
    """The editing page's four-material demo — one row per strength option
    (mc / cp / pow / hb), sigmas on the first for the Reliability fields, and a
    linear-front unsat curve so both confirmation plots draw. No unit system is
    declared, so the shots stay unit-neutral."""
    return [
        {"name": "Embankment (mc)", "gamma": 125.0, "gamma_sat": 128.0,
         "option": "mc", "c": 12.0, "phi": 28.0, "d": 2.0, "psi": 6.0,
         "sigma_gamma": 4.0, "sigma_c": 3.0, "sigma_phi": 2.5,
         "sigma_d": 0.5, "sigma_psi": 1.0,
         "E": 30000.0, "nu": 0.3, "u": "none",
         "k1": 0.0001, "k2": 0.0001, "alpha": 0.0,
         "unsat": "lf", "kr0": 0.001, "h0": -0.4},
        {"name": "Middle Clay (cp)", "gamma": 118.0, "gamma_sat": 120.0,
         "option": "cp", "c": 8.49, "cp": -4.70625, "r_elev": -1.0},
        {"name": "Soil (pow)", "gamma": 120.0, "gamma_sat": 122.0,
         "option": "pow", "pow_a": 1.107, "pow_b": 0.86},
        {"name": "Rock (hb)", "gamma": 155.0, "gamma_sat": 158.0, "option": "hb"},
    ]


def _materials_dialog(materials, view, toggles, size):
    """The Materials editor on a bare model, in ``view``, with exactly the named
    usage ``toggles`` ticked."""
    from studio.editors import MaterialsEditor

    dlg = MaterialsEditor().build({"materials": materials}, None)
    for t, cb in dlg._toggles.items():
        cb.setChecked(t in toggles)
    dlg.set_view_mode(view)
    dlg.resize(*size)
    return dlg


def capture_materials_table():
    """Materials table view on the four-strength-model demo: the mat worksheet
    row-for-row, LEM/Seepage/FEM columns showing, Reliability off."""
    dlg = _materials_dialog(_materials_demo(), "table",
                            ("lem", "seep", "fem"), (1230, 670))
    return _grab(dlg, "editing_materials_table.png")


def capture_materials_list():
    """Materials list view on the same demo, everything ticked: the grouped form
    with the ± sigma fields and both confirmation plots."""
    dlg = _materials_dialog(_materials_demo(), "list",
                            ("lem", "seep", "fem", "rel"), (1230, 670))
    return _grab(dlg, "editing_materials_list.png")


def capture_materials_table_color():
    """The color-swatch column, on three bare rows wearing the default palette."""
    mats = [{"name": n, "option": ""} for n in ("levee", "grout", "foundation")]
    dlg = _materials_dialog(mats, "table", ("lem", "seep", "fem"), (760, 420))
    return _grab(dlg, "editing_materials_table_color.png")


def capture_seep_bc_editor():
    """Seep BC editor on the earth dam's boundary set, with a demonstration
    infiltration flux added across the crest (the no-flow strip between the pool
    head and the exit face) and selected — so the shot shows the flux value field,
    its points, and the preview's emphasis on the selected boundary. A second exit
    face, a drain's outlet as a single point on the base at x = 80, is added too, so
    the list shows Exit face 1 and Exit face 2 and the preview draws the point as a
    dot. The shot shows the Type dropdown on the selected flux and the Add/Remove
    boundary buttons (template v29, Norm 902)."""
    from xslope.fileio import load_slope_data
    from studio.editors import SeepBcEditor

    data = _quiet(load_slope_data, DAM)
    bc = data["seepage_bc"]
    x0 = max(x for x, _ in bc["specified_heads"][0]["coords"])
    x1 = min(x for x, _ in bc["exit_face"])
    crest = [(x, y) for x, y in data["ground_surface"].coords if x0 <= x <= x1]
    bc["specified_fluxes"] = [{"flux": 1.5, "coords": crest}]
    bc["exit_face"] = [[tuple(c) for c in bc["exit_face"]], [(80.0, 0.0)]]
    dlg = SeepBcEditor().build(data, None,
                               select=(0, len(bc["specified_heads"])))
    dlg.resize(1080, 560)
    return _grab(dlg, "editing_seep_bc_editor.png")


def capture_global_form():
    """The Global parameters form: the Units / Time / Tension SRF selectors above
    the numeric fields, on a sample that declares a unit system (so the unit-weight
    row carries its unit suffix)."""
    from xslope.fileio import load_slope_data
    from studio.editors import GlobalEditor

    dlg = GlobalEditor().build(load_slope_data(DAM_LEM), None)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "editing_global_form.png")


# --------------------------------------------------------------------------- #
# Assistant dialogs
# --------------------------------------------------------------------------- #

def capture_assistant_settings():
    """The Assistant settings dialog on a throwaway settings file.

    Never the real one: the shot must not depend on which provider the person
    running it happens to use, and the key field must not be filled from the
    keychain. A stub config returns a fixed dummy key, which renders as the same
    row of dots a stored key does.

    ``auto_refresh=False`` for the same reason: the dialog normally enumerates the
    provider's models when it opens, and a screenshot must not depend on a network
    round trip (or make one). The shot therefore shows the offline fallback list,
    which is what a first open looks like anyway."""
    import tempfile
    from PySide6.QtCore import QSettings
    from studio.ai.config import AssistantConfig
    from studio.ai.settings_dialog import AssistantSettingsDialog

    class _CaptureConfig(AssistantConfig):
        def api_key(self, provider):
            return "x" * 48            # a stored key, without reading anyone's

    with tempfile.TemporaryDirectory() as tmp:
        settings = QSettings(os.path.join(tmp, "capture.ini"), QSettings.IniFormat)
        dlg = AssistantSettingsDialog(_CaptureConfig(settings), auto_refresh=False)
        dlg.resize(dlg.sizeHint())
        return _grab(dlg, "assistant_settings.png")


def capture_assistant_signin():
    """The Assistant settings dialog with the ChatGPT plan chosen, before signing
    in: the Continue with ChatGPT button where the key field is for the other
    providers. A throwaway settings file, no keychain and no model listing, as
    for :func:`capture_assistant_settings`."""
    import tempfile
    from PySide6.QtCore import QSettings
    import studio.ai.chatgpt_plan as cp
    from studio.ai.config import AssistantConfig
    from studio.ai.settings_dialog import AssistantSettingsDialog

    saved = cp._keyring
    cp._keyring = lambda: None               # never read anyone's sign-in
    try:
        with tempfile.TemporaryDirectory() as tmp:
            settings = QSettings(os.path.join(tmp, "capture.ini"), QSettings.IniFormat)
            settings.setValue("ai/provider", "chatgpt")
            dlg = AssistantSettingsDialog(AssistantConfig(settings), auto_refresh=False)
            dlg.resize(dlg.sizeHint())
            return _grab(dlg, "assistant_signin.png")
    finally:
        cp._keyring = saved


def capture_assistant_confirm():
    """The confirm-before-run dialog, built by the assistant's own ``_confirm_run``.

    That method ends in ``exec()``, so the grab happens from inside a patched
    ``QDialog.exec`` — the dialog on screen is the one the assistant would show, not
    a copy of it assembled here."""
    from PySide6.QtWidgets import QDialog
    from studio.ai.assistant import Assistant

    code = (
        "# Set material properties (undrained clay, phi=0)\n"
        "slope_data['materials'] = [{\n"
        "    'name': 'Clay', 'gamma': 130.0, 'option': 'mc', 'c': 400.0, 'phi': 0.0,\n"
        "    'u': 'none', 'cp': 0.0, 'r_elev': 0.0, 'd': 0.0, 'psi': 0.0,\n"
        "}]\n"
        "\n"
        "# Geometry: toe (0,10), crest (40,30), base at elev 0\n"
        "slope_data['profile_lines'] = [\n"
        "    {'coords': [(-60.0, 10.0), (0.0, 10.0), (40.0, 30.0), (120.0, 30.0)],\n"
        "     'mat_id': 0}]\n"
        "slope_data['max_depth'] = 0.0   # rigid base 10 ft below toe\n"
        "slope_data['gamma_water'] = 62.4\n"
        "print('material & profile set')\n"
    )
    out = os.path.join(OUT_DIR, "assistant_confirm.png")
    real_exec = QDialog.exec

    def _grab_instead(dlg):
        dlg.show()
        _settle()
        dlg.grab().save(out)
        dlg.close()
        return QDialog.Rejected

    class _Host:                       # _confirm_run only parents the dialog
        _mw = None

    QDialog.exec = _grab_instead
    try:
        Assistant._confirm_run(_Host(), code)
    finally:
        QDialog.exec = real_exec
    return out


# --------------------------------------------------------------------------- #
# Dock panels: the Inputs tree and the two Display panels
# --------------------------------------------------------------------------- #
# These live in a QDockWidget, and the dock's own title bar is part of what the
# docs point at — so they are grabbed off a real MainWindow rather than a
# stand-in dock assembled here. One window serves all three.

_MW = None


@studio_settings.isolated
def _main_window(path=DAM_LEM):
    """A real Studio window, built offscreen, with ``path`` loaded.

    ``doc.load`` rather than ``open_path``: opening also writes the file into the
    recent-files list, and a screenshot run must not edit anyone's settings."""
    global _MW
    from studio.main_window import MainWindow

    if _MW is None:
        _MW = MainWindow()
        _MW.resize(1400, 900)
        _MW.show()
        _settle()
    _quiet(_MW.doc.load, path)
    _MW._populate_inputs_tree()
    _settle()
    return _MW


DOCK_WIDTH = 290                       # what MainWindow._arrange_docks gives the column


def _grab_dock(dock, name, content_height):
    """Grab a dock sized to show ``content_height`` pixels of its widget.

    The dock's own chrome — title bar, frame — is MEASURED (the difference between
    the dock and its widget once laid out) rather than guessed at, so the same call
    fits a tree and a form panel without a tuned constant per image."""
    dock.resize(DOCK_WIDTH, 400)
    _settle()
    chrome = dock.height() - dock.widget().height()
    dock.resize(DOCK_WIDTH, chrome + int(content_height))
    _settle()
    out = os.path.join(OUT_DIR, name)
    dock.grab().save(out)
    return out


def capture_inputs_tree():
    """The Inputs dock: every input category with its count, the editable ones
    underlined. On the dam sample, which fills most of the list.

    Sized to the rows it actually has: the header plus the bottom of the last item,
    so adding a category grows the image instead of scrolling out of it."""
    mw = _main_window()
    tree = mw.inputs_tree
    last = tree.topLevelItem(tree.topLevelItemCount() - 1)
    height = (tree.header().height() + tree.visualItemRect(last).bottom()
              + 2 * tree.frameWidth() + 4)
    return _grab_dock(mw.inputs_dock, "editing_inputs_tree.png", height)


def capture_mode_selector():
    """The toolbar's analysis-mode strip, shown on FEM.

    Grabbed off the real toolbar rather than a stand-in: the strip's whole point is
    how it sits next to its neighbours, so the crop runs from the **Mode:** label to
    the right edge of the Run button and MEASURES those two positions instead of
    carrying a tuned rectangle."""
    from PySide6.QtCore import QRect
    from PySide6.QtWidgets import QToolBar

    mw = _main_window()
    bar = next(tb for tb in mw.findChildren(QToolBar)
               if tb.objectName() == "main_toolbar")
    mw.set_mode_index(2)               # FEM: Build Mesh and Run FEM both showing
    _settle()
    left = mw.mode_label.geometry().left()
    right = bar.widgetForAction(mw.act_run).geometry().right()
    rect = QRect(left, 0, right - left + 1, bar.height())
    out = os.path.join(OUT_DIR, "interface_mode_selector.png")
    bar.grab(rect).save(out)
    mw.set_mode_index(0)               # leave the shared window as it was found
    return out


def _grab_display_dock(mw, panel, name):
    """Show ``panel`` in the window's own Display dock and grab the dock.

    The panel is pushed onto the dock's stack directly instead of being reached by
    solving and switching tabs: the widget is the real one either way, and a
    screenshot is not a reason to run an SSRM."""
    mw.display_stack.addWidget(panel)
    mw.display_stack.setCurrentWidget(panel)
    mw.styles_btn.setEnabled(True)
    _settle()
    try:
        return _grab_dock(mw.display_dock, name,
                          mw.display_dock.widget().sizeHint().height())
    finally:
        mw.display_stack.removeWidget(panel)
        panel.deleteLater()


def capture_display_panel_seep():
    """The Display panel for a steady seepage solution: the plotted variable,
    contour levels, the flow-net controls (steady-only), and the legend layout."""
    from studio.display_panels import SeepDisplayPanel

    mw = _main_window()
    panel = SeepDisplayPanel(mw.doc.slope_data.get("materials") or [])
    return _grab_display_dock(mw, panel, "analysis_display_panel.png")


def capture_display_dock_fem():
    """The Display panel for FEM results: plot type, the deformation controls, the
    field-state switch, and the mesh/reinforcement overlays."""
    from studio.display_panels import FemResultsDisplayPanel

    mw = _main_window()
    panel = FemResultsDisplayPanel()
    return _grab_display_dock(mw, panel, "interface_display_dock.png")


#: A point on the dam's core outline (its crest), where a user double-clicks.
DOUBLE_CLICK_POINT = (291.0, 309.0)


def capture_double_click():
    """The editor a double-click on the canvas opens: the dam's core outline
    double-clicked, so the Profile lines editor opens with the core's line selected.

    The editor is found by Studio's own hit-test (``studio.picking.pick_category``,
    which ``MainWindow._on_canvas_pick`` runs) and built the way
    ``MainWindow.edit_category`` builds it, with the picked index as ``select``; only
    ``exec()``, which would block, is left out."""
    from xslope.fileio import load_slope_data
    from studio.editors import CATEGORY_EDITORS
    from studio.picking import pick_category

    d = _quiet(load_slope_data, DAM_LEM)
    category, index = pick_category(d, *DOUBLE_CLICK_POINT, 0.5, mode="lem")
    dlg = CATEGORY_EDITORS[category].build(d, None, select=index)
    return _grab_wide(dlg, "editing_double_click.png", (1100, 600),
                      getattr(dlg, "_preview", None))


def _undo_edits(mw):
    """Four real edits to the dam, oldest first, each between the document's own
    ``begin_edit`` and ``commit_edit`` under the label Studio gives it: an editor's
    ``EDIT_LABELS`` entry, or the assistant's label for the keys it changed."""
    from studio.ai.assistant import _assistant_edit_label

    doc, d = mw.doc, mw.doc.slope_data

    def edit(label, change):
        doc.begin_edit(label)
        change()
        doc.commit_edit()

    def move_core_crest():
        pts = d["profile_lines"][1]["coords"]
        pts[1], pts[2] = (pts[1][0], pts[1][1] + 2.0), (pts[2][0], pts[2][1] + 2.0)

    def assistant_change():
        d["materials"][0]["phi"] = d["materials"][0]["phi"] + 2.0
        d["piezo_line"] = [(x, y - 1.0) for x, y in d["piezo_line"]]

    edit(f"Edit {mw.EDIT_LABELS['profile']}", move_core_crest)
    edit(f"Edit {mw.EDIT_LABELS['materials']}",
         lambda: d["materials"][1].update(c=d["materials"][1]["c"] + 50.0))
    edit(_assistant_edit_label(["materials", "piezo_line"]), assistant_change)
    edit(f"Edit {mw.EDIT_LABELS['circles']}",
         lambda: d["circles"][0].update(R=d["circles"][0]["R"] + 5.0))
    _settle()


def capture_undo_history():
    """The Undo button's history list after four edits, one of them the assistant's.

    The list is the button's own menu, filled by the window's own code. It is shown
    under the button, grabbed, and laid on a grab of the window's top-left corner
    where the screen shows it (an offscreen grab of the window leaves popups out)."""
    from PySide6.QtCore import QPoint, QRect
    from PySide6.QtGui import QPainter

    mw = _main_window(DAM_LEM)
    _undo_edits(mw)
    btn, menu = mw.undo_btn, mw.undo_btn.menu()
    mw._populate_history_menu(menu, False)
    at = btn.mapTo(mw, QPoint(0, btn.height()))
    menu.popup(btn.mapToGlobal(QPoint(0, btn.height())))
    _settle()
    shot = menu.grab()
    menu.hide()
    # Cropped just before the Run button (always shown; Build Mesh is hidden in
    # LEM), so the mode switch shows whole.
    run = btn.parentWidget().widgetForAction(mw.act_run)
    right = max(at.x() + shot.width(), run.mapTo(mw, QPoint(0, 0)).x() - 4)
    bottom = at.y() + shot.height() + 12
    img = mw.grab(QRect(0, 0, right, bottom))
    painter = QPainter(img)
    painter.drawPixmap(at, shot)
    painter.end()
    out = os.path.join(OUT_DIR, "editing_undo_history.png")
    img.save(out)
    _main_window(DAM_LEM)              # reload: the next shot starts unedited
    return out


def capture_styles_dialog():
    """The Styles dialog on the dam: its four materials, then every feature style."""
    from studio.styles_dialog import StylesDialog

    mw = _main_window(DAM_LEM)
    dlg = StylesDialog(mw.doc.slope_data.get("materials") or [], mw.doc.style,
                       lambda style: None, mw)
    # Taller than it opens, by what the feature list would otherwise scroll:
    # every style it sets is on the shot. Measured from the list itself.
    dlg.show()
    _settle()
    table = dlg.ftable
    rows = sum(table.rowHeight(r) for r in range(table.rowCount()))
    hidden = rows + table.horizontalHeader().height() + 2 * table.frameWidth() \
        - table.height()
    dlg.resize(dlg.width(), dlg.height() + max(0, hidden))
    return _grab(dlg, "editing_styles_dialog.png")



def analysis_reliability_dialog_lem():
    """The LEM Reliability dialog for the Studio docs — engine, MC controls
    including the convergence stop, and the read-only σ summary. Generated so
    the image tracks the dialog; the FEM variant's image predates this producer
    and its dialog is unchanged by the LEM-only rows."""
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    import contextlib, io
    from xslope.fileio import load_slope_data
    from studio.dialogs import ReliabilityDialog
    with contextlib.redirect_stdout(io.StringIO()):
        d = load_slope_data(os.path.join(REPO_ROOT, "docs/lem/files/xslope_prob_submerged_KEY.xlsx"))
    dlg = ReliabilityDialog(defaults={"engine": "mc", "method": "spencer",
                                      "num_slices": 40, "search": True},
                            slope_data=d, app_mode="lem")
    dlg.resize(dlg.sizeHint())
    dlg.show()
    app.processEvents()
    pix = dlg.grab()
    out = os.path.join(REPO_ROOT, "docs/studio/images/analysis_reliability_dialog_lem.png")
    pix.save(out)
    print("  wrote", os.path.relpath(out, REPO_ROOT))

# --------------------------------------------------------------------------- #
# Parametric study — Factor of safety vs time
# --------------------------------------------------------------------------- #
#: The tutorial dam whose drawdown the FS-versus-time mode is documented on. Its
#: march is the one COMBO-3 publishes, so the dialog lists the twelve instants the
#: page names and the result tab draws the page's curve rather than a stand-in.
COMBO03 = os.path.join(REPO_ROOT,
                       "docs/tutorials/files/xslope_earth_dam_fs_time.xlsx")
COMBO03_DIVISIONS = 64
_combo03 = {}


def _combo03_marched():
    """The COMBO-3 dam meshed and marched: ``(slope_data, transient_solution)``.

    A real march, because the mode reads saved frames and a synthesized ledger
    would put times in the list that no field stands behind. Cached — the dialog
    shot and the result shot are two views of the same run, and the march is the
    minute in it.
    """
    if "sol" not in _combo03:
        from xslope.fileio import load_slope_data
        from xslope.mesh import (build_mesh_from_polygons, extract_size_regions,
                                 get_material_polygons)
        from xslope.seep import (build_seep_data, build_tseep_data,
                                 run_transient_seepage)

        d = _quiet(load_slope_data, COMBO03)
        xs = [x for x, _ in d["ground_surface"].coords]
        d["mesh"] = _quiet(build_mesh_from_polygons, get_material_polygons(d),
                           (max(xs) - min(xs)) / COMBO03_DIVISIONS, "tri3",
                           size_regions=extract_size_regions(d))
        seep_data = _quiet(build_seep_data, d["mesh"], d, seep_bc=1)
        _combo03["data"] = d
        _combo03["sol"] = _quiet(run_transient_seepage, seep_data,
                                 build_tseep_data(d), verbose=False)
    return _combo03["data"], _combo03["sol"]


def capture_sensitivity_fs_time_dialog():
    """The Parametric dialog in Factor-of-safety-vs-time mode.

    The parameter picker is gone — no input is substituted at any point of this
    run — and the saved frames of the march take its place, all ticked."""
    from studio.dialogs import SensitivityDialog

    d, sol = _combo03_marched()
    dlg = SensitivityDialog(defaults={"method": "spencer", "num_slices": 40},
                            slope_data=d, app_mode="lem", transient=sol)
    dlg.mode.setCurrentIndex(dlg.mode.findData("fs_vs_time"))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_sensitivity_fs_time_dialog.png")


def capture_sensitivity_fs_time_result():
    """The FS vs Time result tab: the curve, its lowest instant annotated, and the
    reservoir schedule that drives it drawn faintly behind."""
    from studio.main_window import SweepCanvas
    from studio.runners import SensitivityRunner

    d, sol = _combo03_marched()
    opts = {"mode": "fs_vs_time", "engine_mode": "lem", "method": "spencer",
            "num_slices": 40, "search": True,
            "times": [float(t) for t in sol["times"]]}
    runner = SensitivityRunner(d, opts, transient=sol)
    bundle, err = {}, {}
    runner.succeeded.connect(lambda b: bundle.update(b))
    runner.failed.connect(lambda m: err.setdefault("msg", m))
    _quiet(runner._run_fs_vs_time)
    if err or not bundle:
        raise RuntimeError("FS-vs-time run failed: %s" % err.get("msg", "no result"))
    canvas = SweepCanvas(nav=False)        # as the app builds it: a chart
    canvas.resize(1000, 620)
    canvas.show()
    _settle()
    canvas.render_fs_vs_time(bundle, slope_data=d)
    _settle()
    canvas._render_current()
    _settle()
    out = os.path.join(OUT_DIR, "analysis_sensitivity_fs_time.png")
    canvas.grab().save(out)
    canvas.close()
    return out


# The Parametric pages' worked examples all run on the ACADS simple slope, so the
# dialog and result shots do too, set up as those examples are: each picture carries
# the numbers the text beside it quotes.
ACADS = os.path.join(REPO_ROOT, "docs/lem/files/xslope_acads_simple.xlsx")
ACADS_TORNADO = ("mat:Soil:c", "mat:Soil:phi", "mat:Soil:gamma")
ACADS_DESIGN = {"low": 6.0, "high": 18.0, "steps": 7, "target_fs": 1.5}
ACADS_DESIGN_MISS = {"low": 3.0, "high": 9.0, "steps": 7, "target_fs": 1.5}
ACADS_BACK = {"low": 1.0, "high": 6.0, "steps": 11}
EARTH_DAM1 = os.path.join(REPO_ROOT, "docs/seep/files/xslope_earth_dam1.xlsx")


def _parametric_dialog(mode, path=ACADS, app_mode="lem", **defaults):
    """The Parametric dialog on a sample, in one study mode, sized to its layout."""
    from xslope.fileio import load_slope_data
    from studio.dialogs import SensitivityDialog

    d = _quiet(load_slope_data, path)
    base = {"mode": mode, "method": "bishop", "num_slices": 30}
    dlg = SensitivityDialog(defaults={**base, **defaults}, slope_data=d,
                            app_mode=app_mode)
    dlg.mode.setCurrentIndex(dlg.mode.findData(mode))
    return d, dlg


def _tornado_dialog():
    rows = [{"ref": r, "pct": 25.0} for r in ACADS_TORNADO]
    return _parametric_dialog("sensitivity", default_pct=25.0, n=5,
                              _remember_params=rows)


def _design_dialog(mode="design", ranges=ACADS_DESIGN):
    d, dlg = _parametric_dialog(mode, **ranges)
    dlg.prop.setCurrentIndex(dlg.prop.findData("mat:Soil:c"))
    return d, dlg


def _sweep(d, dlg):
    """Run the study the dialog is set up for, through Studio's own runner."""
    from studio.runners import SensitivityRunner

    runner = SensitivityRunner(d, dlg.options())
    bundle, err = {}, {}
    runner.succeeded.connect(lambda b: bundle.update(b))
    runner.failed.connect(lambda m: err.setdefault("msg", m))
    _quiet(runner.run)
    dlg.close()
    if err or not bundle:
        raise RuntimeError("sweep failed: %s" % err.get("msg", "no result"))
    return bundle


def _grab_result(name, render, table, size=(760, 540)):
    """A Parametric result tab — the plot with its Plot and Table sub-tabs, as the
    main window shows it — grabbed on its Plot sub-tab. The tornado draws at a
    compact bar-chart scale, so its tab is grabbed shorter."""
    from studio.main_window import SweepCanvas
    from studio.sweep_table import SweepResultView

    view = SweepResultView(SweepCanvas(nav=False))   # as the app builds it
    view.resize(*size)
    view.show()
    _settle()
    render(view)
    view.set_table(*table[:2])
    _settle()
    view.canvas._render_current()
    _settle()
    out = os.path.join(OUT_DIR, name)
    view.grab().save(out)
    view.close()
    return out


_acads_tornado = {}


def _acads_tornado_bundle():
    """The three-parameter tornado, run once: the result shot and the click-through
    curve are two views of the same sweep."""
    if "bundle" not in _acads_tornado:
        _acads_tornado["bundle"] = _sweep(*_tornado_dialog())
    return _acads_tornado["bundle"]


def capture_parametric_dialog():
    """Sensitivity mode, the tornado set up: c, phi and gamma at +/-25%."""
    _, dlg = _tornado_dialog()
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_sensitivity_dialog.png")


def capture_parametric_design_dialog():
    """Design mode: cohesion from 6 to 18 kPa in seven solves, toward FS = 1.5."""
    _, dlg = _design_dialog()
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_sensitivity_dialog_design.png")


def capture_parametric_back_dialog():
    """Back-Analysis mode: the target drops to FS = 1.0 on its own."""
    _, dlg = _design_dialog("back_analysis", ACADS_BACK)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_sensitivity_dialog_backanalysis.png")


def capture_parametric_fem_dialog():
    """FEM mode: the SSRM settings take the Method and slices rows' place."""
    _, dlg = _parametric_dialog("design", app_mode="fem", **ACADS_DESIGN)
    dlg.prop.setCurrentIndex(dlg.prop.findData("mat:Soil:c"))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_sensitivity_dialog_fem.png")


def capture_parametric_seep_dialog():
    """Seepage mode on the earth dam: the target is a discharge, and the picker
    offers hydraulic conductivities and boundary heads. The shell's k1 range the
    dialog seeds (23 to 69) carries q from about 30 to 43 through the section, so
    q = 40 is a target the sweep reaches."""
    _, dlg = _parametric_dialog("design", path=EARTH_DAM1, app_mode="seep",
                                steps=5, target_fs=40.0)
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_sensitivity_dialog_seep.png")


def capture_parametric_tornado():
    from studio.sweep_table import parametric_table

    b = _acads_tornado_bundle()
    return _grab_result("analysis_sensitivity_tornado.png",
                        lambda v: v.render_tornado(b["tornado"]),
                        parametric_table(b), size=(760, 340))


def capture_parametric_curve():
    """The click-through curve of the tornado's widest bar (phi)."""
    from studio.sweep_table import curve_table

    b = _acads_tornado_bundle()
    df = b["sweeps"]["mat:Soil:phi"]
    return _grab_result("analysis_sensitivity_curve.png",
                        lambda v: v.render_curve(df),
                        curve_table("mat:Soil:phi", df))


def _design_result(name, mode="design", ranges=ACADS_DESIGN):
    from studio.sweep_table import parametric_table

    b = _sweep(*_design_dialog(mode, ranges))
    return _grab_result(name,
                        lambda v: v.render_design(b["df"], b["target_fs"], b),
                        parametric_table(b))


def capture_parametric_design_curve():
    return _design_result("analysis_sensitivity_design_curve.png")


def capture_parametric_design_miss():
    """The same question over a range that never reaches the target."""
    return _design_result("analysis_sensitivity_design_miss.png",
                          ranges=ACADS_DESIGN_MISS)


def capture_parametric_back_curve():
    return _design_result("analysis_sensitivity_backanalysis_curve.png",
                          mode="back_analysis", ranges=ACADS_BACK)


#: The LEM-8 geogrid slope, as the tutorial ships it.
LEM8 = os.path.join(REPO_ROOT, "docs", "lem", "files", "xslope_reinforce.xlsx")
_LEM8_SOLVED = {}


def _lem8_critical():
    """The LEM-8 model and its Spencer search, run once for the three shots."""
    if "it" not in _LEM8_SOLVED:
        from xslope.fileio import load_slope_data
        from xslope.search import run_lem_analysis
        sd = _quiet(load_slope_data, LEM8)
        bundle = _quiet(run_lem_analysis, sd, "spencer", analysis="auto_search",
                        announce=False)
        _LEM8_SOLVED["it"] = (sd, bundle)
    return _LEM8_SOLVED["it"]


def _solution_view(sd, bundle):
    """A LEM Solution view showing one solve, laid out at the window size the
    other result-view shots use, with its plot rendered."""
    from studio.display_panels import SolutionDisplayPanel
    from studio.main_window import SolutionView
    view = SolutionView()
    view.resize(1500, 1050)
    view.show()
    view.render_solution(sd, bundle["slice_df"], bundle["failure_surface"],
                         bundle["results"], SolutionDisplayPanel().options())
    _settle()
    view.canvas.render_now()
    _settle()
    return view


def _grab_table(view, out):
    """The crossing table and its note, cropped at the table's right edge: the
    strip under the plot spans the window, and the table fills a third of it."""
    from PIL import Image, ImageChops
    view._crossings_box.grab().save(out)
    im = Image.open(out).convert("RGB")
    bg = Image.new("RGB", im.size, im.getpixel((im.width - 1, 0)))
    box = ImageChops.difference(im, bg).getbbox()
    im.crop((0, 0, min(im.width, box[2] + 8), im.height)).save(out)
    return out


def capture_crossing_table():
    """The LEM Solution view with the crossing table, on LEM-8's critical circle."""
    sd, bundle = _lem8_critical()
    view = _solution_view(sd, bundle)
    out = os.path.join(OUT_DIR, "analysis_crossing_table.png")
    view.grab().save(out)
    view.close()
    return out


def capture_lem8_crossings():
    """The crossing table alone, for LEM-8's Where the surface meets the lines."""
    sd, bundle = _lem8_critical()
    view = _solution_view(sd, bundle)
    out = _grab_table(view, os.path.join(REPO_ROOT, "docs", "tutorials", "images",
                                         "lem08_crossings.png"))
    view.close()
    return out


def capture_crossings_pullout():
    """The crossing table on the same circle with 10 ft pullout lengths, solved as
    a single surface: every crossing is then limited by pullout from one end."""
    from xslope.fileio import load_slope_data
    from xslope.search import run_lem_analysis
    _sd, searched = _lem8_critical()
    critical = searched["search"]["fs_cache"][0]
    sd = _quiet(load_slope_data, LEM8)
    for line in sd["reinforcement_lines"]:
        line["lp1"] = line["lp2"] = 10.0
    sd["circles"] = [dict(sd["circles"][0], Xo=critical["Xo"], Yo=critical["Yo"],
                          Depth=critical["Depth"],
                          R=critical["Yo"] - critical["Depth"])]
    bundle = _quiet(run_lem_analysis, sd, "spencer", analysis="single_surface",
                    announce=False)
    view = _solution_view(sd, bundle)
    out = _grab_table(view, os.path.join(REPO_ROOT, "docs", "lem", "images",
                                         "reinf_crossings_pullout.png"))
    view.close()
    return out


JOHNSON_SEEP = os.path.join(REPO_ROOT, "docs/seep/files/xslope_johnson_res.xlsx")


def _seep_view(kind, name):
    """The Seep · Mesh or Seep · Solution view of a real Studio window in Seepage
    mode, on the Johnson Reservoir sample, whose committed mesh and seepage solution
    restore with it (so the flow net is the one the shipped solution carries). The
    bar shows the Seepage mode's own views. Grabbed off the view tabs, bar
    included."""
    mw = _main_window(JOHNSON_SEEP)
    mw.set_mode_index(1)
    _settle()
    canvas = (mw.seep_data_canvas if kind == "mesh" else mw.seep_solution_canvas)[1]
    mw.view_tabs.setCurrentWidget(canvas)
    _settle()
    canvas.render_now()
    _settle()
    out = os.path.join(OUT_DIR, name)
    mw.view_tabs.grab().save(out)
    return out


def capture_seep_mesh_view():
    return _seep_view("mesh", "analysis_seep_mesh.png")


def capture_seep_solution_view():
    return _seep_view("solution", "analysis_seep_solution.png")


def _fem_view(kind, name, pore_pressure=False):
    """The FEM · Mesh or FEM · Solution view of a real Studio window in FEM mode,
    on the Johnson Reservoir sample, whose committed mesh, seepage solution and FEM
    solution restore with it. ``pore_pressure`` ticks the FEM · Mesh view's Pore
    pressure box for the shot (the sample's materials take their water from the
    seepage solution). Grabbed off the view tabs, bar included."""
    mw = _main_window(JOHNSON_SEEP)
    mw.set_mode_index(2)
    _settle()
    canvas = mw.fem_data_canvas if kind == "mesh" else mw.fem_results_canvas
    if canvas is None:
        raise RuntimeError(f"the Johnson sample opened no FEM {kind} view")
    mw.view_tabs.setCurrentWidget(canvas)
    panel = mw._display_panels.get(canvas)
    if kind == "mesh":
        panel.pore_pressure.setChecked(pore_pressure)
    _settle()
    canvas.render_now()
    _settle()
    out = os.path.join(OUT_DIR, name)
    mw.view_tabs.grab().save(out)
    if kind == "mesh" and pore_pressure:
        panel.pore_pressure.setChecked(False)
        _settle()
    return out


def capture_fem_mesh_view():
    return _fem_view("mesh", "analysis_fem_mesh.png")


def capture_fem_mesh_pore_pressure():
    return _fem_view("mesh", "analysis_fem_mesh_pore_pressure.png", pore_pressure=True)


def capture_fem_solution_view():
    return _fem_view("solution", "analysis_fem_solution.png")


def capture_fem_solution_limits():
    """FEM · Solution with the shear strain scale capped and the material
    boundaries drawn, on the Johnson sample: at the field's own scale the
    concentration at the toe takes the top of the ramp and the band along the rest
    of the surface is pale. Strain max is set to a third of the drawn field's peak,
    to one significant figure, so the whole band reads; Material boundaries shows
    the zones it crosses. Both are put back after the grab."""
    import numpy as np
    from xslope.plot_fem import shear_strain_field

    mw = _main_window(JOHNSON_SEEP)
    mw.set_mode_index(2)
    _settle()
    canvas = mw.fem_results_canvas
    if canvas is None:
        raise RuntimeError("the Johnson sample opened no FEM · Solution view")
    mw.view_tabs.setCurrentWidget(canvas)
    panel = mw._display_panels.get(canvas)
    bundle = mw.doc.results["fem_solution"]
    drawn = bundle.get("failure_solution") or bundle["solution"]
    peak = float(np.nanmax(shear_strain_field(bundle["fem_data"], drawn)))
    panel.strain_max.setValue(float(f"{peak / 3:.1g}"))
    panel.material_boundaries.setChecked(True)
    _settle()
    canvas.render_now()
    _settle()
    out = os.path.join(OUT_DIR, "analysis_fem_solution_limits.png")
    mw.view_tabs.grab().save(out)
    panel.strain_max.setValue(0.0)
    panel.material_boundaries.setChecked(False)
    _settle()
    return out


def capture_view_tabs():
    """The view tabs of the Seepage mode on the Johnson Reservoir sample, its
    solution showing: each mode's own tabs, named for it."""
    mw = _main_window(JOHNSON_SEEP)
    mw.set_mode_index(1)
    _settle()
    mw.view_tabs.setCurrentWidget(mw.seep_solution_canvas[1])
    _settle()
    out = os.path.join(OUT_DIR, "interface_view_tabs.png")
    mw.view_tabs.tabBar().grab().save(out)
    return out


#: The admissibility-warnings shot's model: LEM-1's embankment, whose own circle
#: Spencer solves with interslice tension, a line of thrust outside the slices and
#: tension at the crest, three of the four defects the strip reports.
LEM01_EMBANKMENT = os.path.join(REPO_ROOT, "docs/lem/files/xslope_simple_embankment.xlsx")
#: The LEM · Reliability shot's model: the ACADS simple slope (the Parametric
#: pages' example), whose c, φ and γ each carry a σ. Searched at every perturbed
#: value, it moves the critical circle, so the F+ and F- surfaces stand apart from
#: the most-likely-value one (on the reliability sample they all fall on one
#: circle, as LEM-11 shows).
RELIABILITY_LEM = os.path.join(REPO_ROOT, "docs/lem/files/xslope_acads_simple.xlsx")


def _lem_run(mw, method="spencer", analysis="auto_search"):
    """Run LEM on the window's model the way the Run LEM button does: the dialog's
    options for this model, with ``method`` and ``analysis`` set, started through
    the window's own runner and waited for. The Log pane and the status line get
    what a reader's run gives them."""
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(mw, defaults=mw._file_defaults("lem"),
                       slope_data=mw.doc.slope_data, document=mw.doc)
    opts = dlg.options()
    opts.update(method=method, analysis=analysis)
    mw._last_lem_opts = opts
    mw._lem_search_tols = dlg.search_tolerances()
    dlg.deleteLater()
    mw._start_lem(opts)
    start = time.time()
    while mw._runner is not None:
        _app.processEvents()
        time.sleep(0.02)
        if time.time() - start > 300:
            raise RuntimeError("the LEM run did not finish in 5 minutes")
    _settle()
    if mw.solution_canvas is None:
        raise RuntimeError("the LEM run opened no Solution view")


def _show_view(mw, view):
    """Bring ``view`` to the front and draw it now (offscreen, nothing paints)."""
    mw._select_view(view)
    _settle()
    getattr(view, "canvas", view).render_now()
    _settle()


def _lem_view(path, attr, name, analysis="auto_search"):
    """One LEM result view of a real Studio window in LEM mode, after a Spencer
    run on ``path``, grabbed off the view tabs, bar included (as the Seepage and
    FEM views are)."""
    mw = _main_window(path)
    mw.set_mode_index(0)
    _settle()
    _lem_run(mw, analysis=analysis)
    view = getattr(mw, attr)
    _show_view(mw, view)
    out = os.path.join(OUT_DIR, name)
    mw.view_tabs.grab().save(out)
    return out


def capture_lem_search_view():
    """LEM · Search after the dam's search: every circle tried, the critical one
    and the path the search took."""
    return _lem_view(DAM_LEM, "search_canvas", "analysis_lem_search.png")


def capture_lem_solution_view():
    """LEM · Solution on the dam's critical circle: slices, base stresses and the
    line of thrust."""
    return _lem_view(DAM_LEM, "solution_canvas", "analysis_lem_solution.png")


def capture_solution_warnings():
    """LEM · Solution with its amber admissibility strip, on LEM-1's circle."""
    return _lem_view(LEM01_EMBANKMENT, "solution_canvas",
                     "analysis_solution_warnings.png", analysis="single_surface")


def capture_lem_reliability_view():
    """LEM · Reliability after a Taylor series run with the search on: the
    most-likely-value surface with the F+ and F- surfaces. Run through Studio's
    own reliability runner, its result handed to the window as the Run button's
    path hands it."""
    from studio.runners import ReliabilityRunner

    mw = _main_window(RELIABILITY_LEM)
    mw.set_mode_index(0)
    _settle()
    got = []
    runner = ReliabilityRunner(mw.doc.slope_data, {
        "app_mode": "lem", "engine": "taylor", "method": "bishop", "search": True,
        "num_slices": 40})
    runner.succeeded.connect(got.append)
    runner.failed.connect(lambda m: got.append(RuntimeError(m)))
    _quiet(runner.run)
    if not got or isinstance(got[0], Exception):
        raise RuntimeError(f"the Taylor series run failed: {got}")
    _quiet(mw._on_rel_succeeded, got[0])
    _settle()
    _show_view(mw, mw.reliability_canvas)
    out = os.path.join(OUT_DIR, "analysis_lem_reliability.png")
    mw.view_tabs.grab().save(out)
    return out


#: The annotated overview's labels: the red, size and weight of the hand-made
#: labels this capture replaced, so the figure reads as it always has.
OVERVIEW_RED = "#e11920"
OVERVIEW_LABEL_PX = 25


def _blank_spot(arr, region, size, pad):
    """The top-left corner of the ``size`` box inside ``region`` (x0, y0, x1, y1,
    window pixels) that covers the fewest drawn pixels, nearest the region's middle
    among equals. "Drawn" is any pixel unlike the region's commonest color, so a
    label lands on the background beside a plot or a list rather than on it; ``pad``
    keeps that much clear space round the box too."""
    import numpy as np

    x0, y0, x1, y1 = region
    sub = arr[y0:y1, x0:x1].reshape(-1, 3)
    colors, counts = np.unique(sub, axis=0, return_counts=True)
    background = colors[counts.argmax()]
    drawn = np.any(arr[y0:y1, x0:x1] != background, axis=2).astype(np.int32)
    total = np.pad(drawn.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    w, h = size[0] + 2 * pad, size[1] + 2 * pad
    if w > x1 - x0 or h > y1 - y0:
        raise RuntimeError(f"no room for a {size} label in {region}")
    ys, xs = np.mgrid[0:y1 - y0 - h + 1, 0:x1 - x0 - w + 1]
    covered = (total[ys + h, xs + w] - total[ys, xs + w]
               - total[ys + h, xs] + total[ys, xs])
    middle = np.hypot(xs + w / 2 - (x1 - x0) / 2, ys + h / 2 - (y1 - y0) / 2)
    best = np.lexsort((middle.ravel(), covered.ravel()))[0]
    by, bx = np.unravel_index(best, covered.shape)
    return x0 + int(bx) + pad, y0 + int(by) + pad


RS2_51 = os.path.join(REPO_ROOT, "docs/verification/files/rocscience/rs2_51.xlsx")


def _pinned_assistant():
    """Pin the Assistant's caption to the shipped default provider and model (as
    Tutorial 0's window is), so a figure does not show whatever the machine running
    this has chosen. Returns a function that puts the stored values back."""
    from PySide6.QtCore import QSettings
    from studio.ai.config import PROVIDERS

    settings = QSettings("XSlope", "XSlope Studio")
    pinned = {"ai/provider": "anthropic",
              "ai/model/anthropic": PROVIDERS["anthropic"]["models"][0]}
    stashed = {k: (settings.value(k) if settings.contains(k) else None) for k in pinned}
    for key, value in pinned.items():
        settings.setValue(key, value)
    settings.sync()

    def restore():
        for key, value in stashed.items():
            if value is None:
                settings.remove(key)
            else:
                settings.setValue(key, value)
        settings.sync()
    return restore


def capture_main_window():
    """The whole Studio window, as the home page and the Studio overview show it.

    A real window, built offscreen at 1600 by 1050 (about the size the hand shot
    was taken at, which gives the Inputs list room above the FEM Display panel),
    in FEM mode on RS2 sample 51.
    The mesh is built and the strength reduction run through the window's own
    Build Mesh and Run FEM, each dialog accepted on its defaults, so the mesh is
    the tri6 one a reader gets (the sample's committed mesh is a linear one) and
    the toolbar, the FEM view tabs, the Display panel, the Log and the status line
    are the ones a reader sees after a run. FEM · Solution is in front, on the
    shear strain at failure.

    The model is a copy in a scratch folder, because a run writes its mesh and
    results beside the model and the shipped sample stays as it is. The result
    files are not written at all: the Log would otherwise end on lines naming the
    scratch folder. The Assistant's caption is pinned (:func:`_pinned_assistant`)."""
    import shutil
    import tempfile
    from unittest.mock import patch

    import xslope.fem as fem_mod
    from studio.dialogs import BuildMeshDialog, RunFemDialog
    from studio.main_window import MainWindow

    def wait(busy, what, limit):
        start = time.time()
        while busy():
            _app.processEvents()
            time.sleep(0.05)
            if time.time() - start > limit:
                raise RuntimeError(f"{what} did not finish in {limit} s")
        _settle()

    restore = _pinned_assistant()
    win = None
    try:
        with tempfile.TemporaryDirectory() as tmp:
            model = os.path.join(tmp, "rs2_51.xlsx")
            shutil.copy(RS2_51, model)
            win = MainWindow()
            win.resize(1600, 1050)
            win.show()
            _settle()
            _quiet(win.doc.load, model)
            win._populate_inputs_tree()
            win.set_mode_index(2)
            _settle()
            with patch.object(BuildMeshDialog, "exec", lambda self: 1):
                win.build_mesh()
            wait(lambda: win._mesh_busy, "Build Mesh", 300)
            if win.doc.slope_data.get("mesh") is None:
                raise RuntimeError("Build Mesh left the model without a mesh")
            with patch.object(RunFemDialog, "exec", lambda self: 1), \
                    patch.object(fem_mod, "export_fem_solution", lambda *a, **k: None):
                win.run_fem()
                wait(lambda: win._fem_runner is not None, "the FEM run", 900)
            if win.fem_results_canvas is None:
                raise RuntimeError("the FEM run opened no FEM · Solution view")
            _show_view(win, win.fem_results_canvas)
            out = os.path.join(OUT_DIR, "studio_main_window.png")
            win.grab().save(out)
            win.close()
            return out
    finally:
        restore()


def capture_interface_overview():
    """The Interface page's opening figure: the whole Studio window, each part of it
    named in red, as the region table under it lists them.

    A real window, built offscreen at the size the hand-made figure was (1400 by
    900), on the dam sample, with Studio's own Spencer search run through the Run
    LEM path, so the toolbar, the LEM view tabs, the Log and the status line are
    the ones a reader sees after a search. The Solution view is in front.

    The labels are drawn on the grab. A region's label goes on the clearest patch of
    it, nearest its middle (:func:`_blank_spot`), so it sits on background rather
    than on the plot or the list whatever the model draws; the Toolbar and View Tabs
    labels sit in the empty end of their row with an arrow back to the last button
    or tab. The Assistant's caption is pinned to the shipped default provider and
    model (as Tutorial 0's window is), so the figure does not show whatever the
    machine running this has chosen."""
    import numpy as np
    from PySide6.QtCore import QPoint, QPointF, QRect, QSettings, Qt
    from PySide6.QtGui import QColor, QFont, QFontMetrics, QImage, QPainter, QPen, QPolygonF
    from PySide6.QtWidgets import QToolBar

    from studio.ai.config import PROVIDERS
    from studio.main_window import MainWindow

    settings = QSettings("XSlope", "XSlope Studio")
    pinned = {"ai/provider": "anthropic",
              "ai/model/anthropic": PROVIDERS["anthropic"]["models"][0]}
    stashed = {k: (settings.value(k) if settings.contains(k) else None) for k in pinned}
    win = None
    try:
        for key, value in pinned.items():
            settings.setValue(key, value)
        settings.sync()
        win = MainWindow()
        win.resize(1400, 900)
        win.show()
        _settle()
        _quiet(win.doc.load, DAM_LEM)
        win._populate_inputs_tree()
        _settle()

        _lem_run(win)
        _show_view(win, win.solution_canvas)

        pix = win.grab()
        img = pix.toImage().convertToFormat(QImage.Format_RGB888)
        arr = np.frombuffer(img.constBits(), np.uint8, img.sizeInBytes()).reshape(
            img.height(), img.bytesPerLine())[:, :img.width() * 3].reshape(
            img.height(), img.width(), 3)

        def rect_of(widget):
            top_left = widget.mapTo(win, QPoint(0, 0))
            return QRect(top_left, widget.size())

        font = QFont()
        font.setBold(True)
        font.setUnderline(True)
        font.setPixelSize(OVERVIEW_LABEL_PX)
        fm = QFontMetrics(font)
        em = fm.height()
        red = QColor(OVERVIEW_RED)

        painter = QPainter(pix)
        painter.setRenderHint(QPainter.Antialiasing)
        painter.setRenderHint(QPainter.TextAntialiasing)
        painter.setFont(font)

        def label(text, x, y):
            painter.setPen(red)
            painter.drawText(QRect(x, y, fm.horizontalAdvance(text), em),
                             Qt.AlignLeft | Qt.AlignTop, text)

        def in_region(text, widget):
            r = rect_of(widget)
            size = (fm.horizontalAdvance(text), em)
            x, y = _blank_spot(arr, (r.left(), r.top(), r.right() + 1, r.bottom() + 1),
                               size, pad=em // 3)
            label(text, x, y)

        def after(text, target_right, row):
            """``text`` in the empty end of ``row`` (a window rect), an arrow from
            it back to ``target_right``, the right edge of the last item in the
            row."""
            gap, length = em // 3, 3 * em
            mid = row.center().y()
            x = target_right + gap + length + gap
            label(text, x, mid - em // 2)
            tip = QPointF(target_right + gap, mid)
            tail = QPointF(target_right + gap + length, mid)
            head = em / 2
            painter.setPen(QPen(red, max(2, em // 8), Qt.SolidLine, Qt.FlatCap))
            painter.drawLine(QPointF(tip.x() + head, mid), tail)
            painter.setPen(Qt.NoPen)
            painter.setBrush(red)
            painter.drawPolygon(QPolygonF([tip, QPointF(tip.x() + head, mid - head / 2),
                                           QPointF(tip.x() + head, mid + head / 2)]))
            painter.setBrush(Qt.NoBrush)

        bar = next(tb for tb in win.findChildren(QToolBar)
                   if tb.objectName() == "main_toolbar")
        shown = [bar.widgetForAction(a) for a in bar.actions() if a.isVisible()]
        last = max((w for w in shown if w is not None and w.isVisible()),
                   key=lambda w: rect_of(w).right())
        after("Toolbar", rect_of(last).right(), rect_of(bar))

        tabs = win.view_tabs.tabBar()
        last_tab = max(i for i in range(tabs.count()) if tabs.isTabVisible(i))
        tab_rect = tabs.tabRect(last_tab).translated(rect_of(tabs).topLeft())
        after("View Tabs", tab_rect.right(), tab_rect)

        view = win.solution_canvas
        plot = getattr(getattr(view, "canvas", view), "view", view)
        in_region("Canvas Window", plot)
        in_region("Inputs Tree", win.inputs_tree)
        in_region("Display Dock", win.display_dock)
        in_region("Log Pane", win.log.viewport())
        in_region("Assistant Dock", win.chat_dock.widget().transcript.viewport())
        painter.end()

        out = os.path.join(OUT_DIR, "interface_overview.png")
        pix.save(out)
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


EARTH_DAM2 = os.path.join(REPO_ROOT, "docs/seep/files/xslope_earth_dam2.xlsx")
#: The loop time the flow trace still is taken at (display seconds): any time
#: gives the same picture on every run (the trace's particles are seeded).
FLOW_TRACE_STILL_T = 4.0


def capture_seep_flow_trace():
    """The Seep · Solution view with Flow trace ticked and its play bar, on a copy
    of the earth dam sample (its saved mesh and steady solution restore with it,
    so nothing is solved). Paused at a fixed loop time, so the still repeats."""
    import shutil
    import tempfile
    tmp = tempfile.mkdtemp(prefix="flow_trace_shot_")
    stem = os.path.splitext(os.path.basename(EARTH_DAM2))[0]
    src = os.path.dirname(EARTH_DAM2)
    for f in os.listdir(src):
        if f.startswith(stem + ".") or f.startswith(stem + "_"):
            shutil.copy(os.path.join(src, f), tmp)
    mw = _main_window(os.path.join(tmp, stem + ".xlsx"))
    mw.set_mode_index(1)
    _settle()
    canvas = mw.seep_solution_canvas[1]
    mw.view_tabs.setCurrentWidget(canvas)
    _settle()
    canvas.render_now()
    _settle()
    panel = mw._display_panels[canvas]
    # Flow lines and contour lines off and the zones paler, so the streaks read on
    # their own in a page-sized still (the page tells the reader to do the same).
    panel.flowlines.setChecked(False)
    panel.contour_lines.setChecked(False)
    panel.alpha.setValue(0.3)
    _settle()
    canvas.render_now()
    _settle()
    panel.flow_trace.setChecked(True)
    player = canvas.flow_trace
    from PySide6.QtWidgets import QApplication
    import time
    t0 = time.time()
    while player.trace is None and time.time() - t0 < 30:
        QApplication.processEvents()
        time.sleep(0.01)
    if player.trace is None:
        raise RuntimeError("the flow trace was not built")
    _settle()
    # Hold the clock at a fixed loop time and grab at once (no events between):
    # the bar still reads Pause, as it does while the trace plays.
    player._halt()
    player._t = FLOW_TRACE_STILL_T
    player._draw(player.display_time())
    out = os.path.join(OUT_DIR, "analysis_seep_flow_trace.png")
    mw.view_tabs.grab().save(out)
    panel.flow_trace.setChecked(False)
    panel.flowlines.setChecked(True)
    panel.contour_lines.setChecked(True)
    panel.alpha.setValue(0.85)
    _settle()
    shutil.rmtree(tmp, ignore_errors=True)
    return out


# --------------------------------------------------------------------------- #
# Seismic: the Run LEM seismic options and the Newmark dialog
# --------------------------------------------------------------------------- #
# Duncan, Wright & Brandon's Table 10.4 slope: its materials carry d and psi, so
# the model checks have nothing against a two-stage run.
DWB_T10_4 = os.path.join(REPO_ROOT, "docs/verification/files/published/dwb_t10_4_dry.xlsx")


def capture_run_lem_seismic():
    """The Run LEM dialog with Two-stage seismic checked, so its Stage 2 strength is
    live under it, on a model whose materials carry d and psi."""
    from xslope.fileio import load_slope_data
    from studio.dialogs import RunLemDialog

    dlg = RunLemDialog(defaults={"seismic2": "interpolated"},
                       slope_data=load_slope_data(DWB_T10_4))
    dlg.resize(dlg.sizeHint())
    return _grab(dlg, "analysis_run_lem_seismic.png")


def capture_newmark_dialog():
    """Run → Newmark… on VP104's record, with k_y filled from a yield coefficient
    run in the words Studio uses for one (main_window._ky_of_run)."""
    from studio.dialogs import NewmarkDialog

    # VP104's record is inside Rocscience's own tutorial model, which is not in this
    # repository: it is read from the local vendor archive and written as a
    # two-column file in a temporary folder. The dialog is opened from that folder,
    # so the Record field shows the file's name rather than the folder's path.
    import shutil
    import tempfile
    sys.path.insert(0, os.path.join(REPO_ROOT, "benchmarks", "rocscience"))
    from newmark_vp104 import MODEL_NAME, write_record
    tmp = tempfile.mkdtemp()
    record = write_record(os.path.join(tmp, "vp104_record.txt"))
    if record is None:
        print(f"  skipped analysis_newmark_dialog.png: {MODEL_NAME} is not in the "
              f"vendor archive")
        return None
    here = os.getcwd()
    os.chdir(tmp)
    try:
        dlg = NewmarkDialog(ky=0.1445, units="si", last_path=os.path.basename(record),
                            ky_source="Spencer, on the critical circle, k_y = 0.1445")
        dlg.resize(dlg.sizeHint())
        return _grab(dlg, "analysis_newmark_dialog.png")
    finally:
        os.chdir(here)
        shutil.rmtree(tmp, ignore_errors=True)


SEISMIC_SHOTS = (capture_run_lem_seismic, capture_newmark_dialog)


# The two vendor import pickers. Both run on the vendors' own public example files,
# which are theirs and are never committed here: they are read from the local
# archive whose root is ``$XSLOPE_VENDOR_FILES`` (default
# ``~/python_projects/vendor_files``), and each shot skips with a message when its
# file is not there.
VENDOR_FILES = os.environ.get(
    "XSLOPE_VENDOR_FILES", os.path.expanduser("~/python_projects/vendor_files"))


def _find_vendor(name):
    """The first copy of ``name`` under the vendor archive, or None. Searched for
    rather than spelled out, because the Slide2 tutorial zip unpacks into folders
    named for its release."""
    import glob

    for depth in range(1, 7):
        hits = glob.glob(os.path.join(VENDOR_FILES, *(["*"] * depth), name))
        if hits:
            return sorted(hits)[0]
    return None


def capture_gsz_import_dialog():
    """File → Import GeoStudio's analysis picker, on Seequent's Zhu four-layer
    slope: six SLOPE/W analyses over one geometry, one per method."""
    from xslope.geostudio import read_gsz, list_analyses
    from studio.dialogs import GszImportDialog

    name = "Zhu - Four Layer Slope.gsz"
    path = _find_vendor(name)
    if path is None:
        print(f"  skipped analysis_gsz_import_dialog.png: {name} is not in the "
              f"vendor archive")
        return None
    dlg = GszImportDialog(list_analyses(_quiet(read_gsz, path)))
    return _grab(dlg, "analysis_gsz_import_dialog.png")


def capture_slide2_import_dialog():
    """File → Import Slide2's scenario chooser, on Slide2's Tutorial 04 model: one
    file holding two Slide2 models, so each row carries its model's name."""
    from xslope.slide2 import read_slide2, list_scenarios
    from studio.dialogs import Slide2ImportDialog

    name = "Tutorial 04 Composite Surfaces.slmd"
    path = _find_vendor(name)
    if path is None:
        print(f"  skipped analysis_slide2_import_dialog.png: {name} is not in the "
              f"vendor archive")
        return None
    dlg = Slide2ImportDialog(list_scenarios(_quiet(read_slide2, path)))
    return _grab(dlg, "analysis_slide2_import_dialog.png")


IMPORT_SHOTS = (capture_gsz_import_dialog, capture_slide2_import_dialog)


CROSSING_SHOTS = (capture_crossing_table, capture_lem8_crossings,
                  capture_crossings_pullout)


PARAMETRIC_SHOTS = (capture_parametric_dialog, capture_parametric_design_dialog,
                    capture_parametric_back_dialog, capture_parametric_fem_dialog,
                    capture_parametric_seep_dialog, capture_parametric_tornado,
                    capture_parametric_curve, capture_parametric_design_curve,
                    capture_parametric_design_miss, capture_parametric_back_curve)


def main():
    with studio_settings.redirected(prefix="capture_studio"):
        _main()


def _main():
    if len(sys.argv) > 1 and sys.argv[1] == "parametric":
        print("capture_studio_screenshots: regenerating the Parametric images")
        for fn in PARAMETRIC_SHOTS:
            print(f"  wrote {os.path.relpath(fn(), REPO_ROOT)}")
        return
    if len(sys.argv) > 1 and sys.argv[1] == "seismic":
        print("capture_studio_screenshots: regenerating the seismic images")
        for fn in SEISMIC_SHOTS:
            path = fn()             # None: a shot that needs a vendor file skipped
            if path:
                print(f"  wrote {os.path.relpath(path, REPO_ROOT)}")
        return
    if len(sys.argv) > 1 and sys.argv[1] == "imports":
        print("capture_studio_screenshots: regenerating the import pickers")
        for fn in IMPORT_SHOTS:
            path = fn()             # None: the vendor file is not in the archive
            if path:
                print(f"  wrote {os.path.relpath(path, REPO_ROOT)}")
        return
    if len(sys.argv) > 1 and sys.argv[1] == "preview":
        print("capture_studio_screenshots: regenerating the preview-editing images")
        for fn in PREVIEW_SHOTS:
            print(f"  wrote {os.path.relpath(fn(), REPO_ROOT)}")
        return
    if len(sys.argv) > 1 and sys.argv[1] == "crossings":
        print("capture_studio_screenshots: regenerating the crossing tables")
        for fn in CROSSING_SHOTS:
            print(f"  wrote {os.path.relpath(fn(), REPO_ROOT)}")
        return
    if len(sys.argv) > 1:
        # One capture by name, e.g. capture_report_dialog.
        fn = globals().get(sys.argv[1])
        if not callable(fn):
            raise SystemExit(f"no capture named {sys.argv[1]!r}")
        print(f"  wrote {os.path.relpath(fn(), REPO_ROOT)}")
        return
    print("capture_studio_screenshots: regenerating Studio dialog images")
    analysis_reliability_dialog_lem()
    for fn in (capture_run_dialog, capture_playbar, capture_transient_editor,
               capture_polygon_editor, capture_polygon_editor_refine,
               capture_profile_editor, capture_circles_editor, capture_noncirc_editor,
               capture_piezo_editor, capture_dloads_editor,
               capture_line_loads_editor,
               capture_run_fem_dialog, capture_run_lem_preflight,
               capture_model_checks,
               capture_run_lem_dialog,
               capture_sensitivity_fs_time_dialog,
               capture_sensitivity_fs_time_result,
               capture_build_mesh_dialog, capture_build_mesh_dialog_refine,
               capture_run_seep_dialog, capture_unpack_package_dialog,
               capture_welcome_dialog,
               capture_report_dialog,
               capture_reinforcement_editor, capture_reinforcement_table,
               capture_joints_editor, capture_joint_network_dialog,
               capture_joints_editor_network,
               capture_piles_editor, capture_piles_table,
               capture_seep_bc_editor,
               capture_materials_table, capture_materials_list,
               capture_materials_table_color,
               capture_dxf_wizard, capture_global_form,
               capture_assistant_settings, capture_assistant_signin,
               capture_assistant_confirm,
               capture_inputs_tree, capture_display_panel_seep,
               capture_display_dock_fem, capture_double_click,
               capture_undo_history, capture_styles_dialog,
               capture_seep_mesh_view, capture_seep_solution_view,
               capture_seep_flow_trace, capture_fem_mesh_view,
               capture_fem_mesh_pore_pressure, capture_fem_solution_view,
               capture_fem_solution_limits,
               capture_view_tabs, capture_lem_search_view,
               capture_lem_solution_view, capture_solution_warnings,
               capture_lem_reliability_view,
               capture_interface_overview, capture_main_window) + PREVIEW_SHOTS + PARAMETRIC_SHOTS + CROSSING_SHOTS + SEISMIC_SHOTS + IMPORT_SHOTS:
        path = fn()                 # None: a shot that needs a vendor file skipped
        if path:
            print(f"  wrote {os.path.relpath(path, REPO_ROOT)}")
    global _MW
    if _MW is not None:                 # closes the assistant's worker thread too
        _MW.close()
        _MW = None
    print("done")


if __name__ == "__main__":
    main()
