"""Checks on Studio's plot tools (996a): Save image… on every plot's right-click
menu, charts without navigation; and two editors' layouts, the Materials editor's
opening height and the Transient seepage editor's time-data block.

Every leg drives real windows offscreen. A right-click goes through the window
system (QTest on the window), so Qt makes the context-menu event itself, as it
does for a person's click; the menu that opens is answered with the keys a
person would press. What is guarded:

  A. NO SAVE BUTTON. No button reading "Save…" anywhere: not on any canvas's
     toolbar, not in the vertex editors' row, with every plot below built at
     once; no canvas lists a "save" tool.
  B. THE RIGHT-CLICK MENU. On a cross-section (the main window's Inputs view), on
     every chart and on every editor preview, a right-click opens a menu whose
     one item is Save image…, and choosing it opens the save dialog (stubbed),
     with DXF offered on a cross-section and not on a chart. It opens on the
     press (macOS), on a Ctrl-click (which macOS delivers as a right-click with
     the Control key) and on the release (Windows). A right-click never pans,
     never starts a zoom box, never click-picks in an editor preview and never
     double-click-picks on the Inputs view (each against a left-button control
     that does).
  C. A DRAWING SURVIVES A RIGHT-CLICK. In the Polygons editor with a new polygon
     being drawn: a right-click (press and release triggers), a Ctrl-click and a
     right drag each open the menu and leave the drawing exactly as it was (still
     drawing, the same points, the same view), and the next left click goes on
     drawing.
  D. CHARTS. LEM · Reliability MC (and its Convergence sub-tab), LEM · Newmark,
     and the Parametric views LEM · FS vs Time, LEM · Design, LEM · Sensitivity
     and LEM · Sensitivity Curve in the main window, the
     member profile of the FEM details window, the transient series preview and
     the Materials list view's strength and kr plots: no toolbar row, no tool
     buttons; a drag, a mouse wheel, a trackpad scroll, a pinch, the scrolling
     keys and the zoom keys leave the view exactly as it was, fitted; a resize
     re-fits.
  E. CROSS-SECTION VIEWS keep their tools, each shown in its own mode: LEM ·
     Inputs, LEM · Search, LEM · Solution, LEM · Reliability, Seep · Mesh (on a
     coarse mesh built for the run), Seep · Solution, Seep · Transient (its play
     bar and Save animation… still there), FEM · Mesh, FEM · Solution (its own
     buttons at the right of the row), the FEM details locator map,
     every editor's preview and Build joint network: Fit, zoom in, zoom out and
     zoom box in the row, zoom in zooms, Fit re-fits, and a drag pans (with the
     hand on, in a preview that has one). The wheel always zooms (1021a): a
     mouse notch, a Mac mouse's smooth scroll (pixels and angle both), a pixel
     scroll alone (a trackpad), with the hand on as well as off; the glide after
     a flick and a sideways scroll do nothing; a middle-button drag pans with no
     zoom, hand or no hand.
  F. MATERIALS OPENING HEIGHT. On a 3440x1440 screen (a child process), the
     Materials editor opens, in the table view and in the list view, at the
     height every input editor opens at, min(1000, 75% of the usable height),
     never under its old 640, its width as before: the list view's 1180, the
     table view's fitted columns up to 1180.
  G. THE TRANSIENT SEEPAGE EDITOR on the same screen: it opens at the editors'
     size; the series table shows the time column and all five series columns
     in full (every header inside the table's view, no sideways scrolling) at
     the opening size, with a long series name, with rows added past nine (a
     wider row-number gutter), dragged narrow and resized, reopened at that
     remembered size and at a split the old layout remembered; Extra save
     times stays beside it with its one column filling the list; and the two
     rows of Add / Remove buttons are on one line.
  H. A CHART TALLER THAN ITS PANE (1000a), on the same screen: the Sensitivity
     tornado of 14 parameters at the main window's default size and a member
     profile in a short, wide FEM details window show a vertical scroll bar and
     are drawn at the width beside it, with no sideways range; the wheel scrolls
     down to the chart's bottom edge, a trackpad scroll moves it up and down
     only, a drag does nothing; forced re-renders and a resize there and back
     land on identical sizes and nothing redraws after (no loop); Save image…
     from the right-click menu while scrolled writes the whole chart; a resize
     keeps the same part at the top and a new result opens at the top; a chart
     that fits (two parameters) and a cross-section view show no bar. The same
     for the tornado and the profile with macOS's kind of bar, transient (a
     QProxyStyle), beside the chart and drawn over it: vertical range, never a
     sideways one, the chart exactly the viewport's width.
  I. A VIEW SHOWN AGAIN stands where it stood when another tab was chosen. Every
     cross-section view of E, fitted, is left for another tab and chosen again
     three times, the third with the pointer over the pane (Qt re-centers a view
     it shows on the point last under the pointer, or on the middle it last
     recorded, and the fitted view's corner used to land in the middle of the
     pane on a view drawn while hidden): still fitted, the figure at the corner.
     A zoomed and panned view comes back zoomed and panned the same.

Models are copies of shipped samples in a temp folder; Studio's settings store is
a scratch file for the length of the run (tools/studio_settings). One FEM solve
of the reinforcement sample (a few seconds) feeds the FEM details window.

Run directly:
  env -C <repo> PYTHONPATH=<repo> QT_QPA_PLATFORM=offscreen python3 test/plot_tools_check.py
Exits non-zero on any failure.
"""
import contextlib
import io
import json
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

POLY_FILE = os.path.join(_REPO, "docs", "seep", "files", "xslope_levee_poly.xlsx")
PROFILE_FILE = os.path.join(_REPO, "docs", "fem", "files", "xslope_noncircular_fem.xlsx")
NONCIRC_FILE = os.path.join(_REPO, "docs", "lem", "files", "xslope_noncircular.xlsx")
REINF_FILE = os.path.join(_REPO, "docs", "fem", "files", "xslope_reinforce_fem.xlsx")
#: COMBO-3's model, the geometry an FS-vs-time table reads its faces against.
DAM_FILE = os.path.join(_REPO, "docs", "tutorials", "files",
                        "xslope_earth_dam_fs_time.xlsx")

SAVE_ITEM = "Save image…"
NAV_TOOLS = ("fit", "zoom_in", "zoom_out", "zoom_box")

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
    """A quiet load of a COPY of ``src`` in ``tmp``."""
    from xslope.fileio import load_slope_data
    dst = os.path.join(tmp, os.path.basename(src))
    if not os.path.exists(dst):
        shutil.copy(src, dst)
    with contextlib.redirect_stdout(io.StringIO()):
        return load_slope_data(dst)


def _rendered(canvas, tries=300):
    """Wait until ``canvas`` shows a raster drawn at its size (the viewport's, or
    a chart's pane), and stays so (a preview may redraw once more as it settles
    after opening)."""
    def drawn():
        return (canvas._pixitem is not None and not canvas._render_timer.isActive()
                and canvas._rendered_vp == canvas.render_size())
    steady = 0
    for _ in range(tries):
        _settle(5)
        steady = steady + 1 if drawn() else 0
        if steady >= 4:
            break
    return drawn()


def _canvas_of(view):
    from studio.canvas import MplCanvas
    return view if isinstance(view, MplCanvas) else view.canvas


def _state(canvas):
    """Everything a zoom or a pan would change."""
    from PySide6.QtCore import QPointF
    v = canvas.view
    t = v.transform()
    o = v.mapFromScene(QPointF(0.0, 0.0))
    return (round(t.m11(), 9), round(t.m22(), 9), v.horizontalScrollBar().value(),
            v.verticalScrollBar().value(), o.x(), o.y())


def _middle(canvas):
    from PySide6.QtCore import QPoint
    vp = canvas.view.viewport()
    return QPoint(vp.width() // 2, vp.height() // 2)


def _send_mouse(canvas, kind, p, button=None, held=False, mods=None):
    """One mouse event sent straight to the viewport (as vertex_edit_check does)."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent
    from PySide6.QtWidgets import QApplication
    button = Qt.LeftButton if button is None else button
    mods = Qt.NoModifier if mods is None else mods
    w = canvas.view.viewport()
    typ, b, bs = {
        "press": (QEvent.MouseButtonPress, button, button),
        "release": (QEvent.MouseButtonRelease, button, Qt.NoButton),
        "dbl": (QEvent.MouseButtonDblClick, button, button),
        "move": (QEvent.MouseMove, Qt.NoButton, button if held else Qt.NoButton),
    }[kind]
    QApplication.sendEvent(w, QMouseEvent(typ, QPointF(p), QPointF(w.mapToGlobal(p)),
                                          b, bs, mods))


def _left_drag(canvas, a, d, steps=4):
    from PySide6.QtCore import QPoint
    _send_mouse(canvas, "move", a)
    _send_mouse(canvas, "press", a)
    for k in range(1, steps + 1):
        _send_mouse(canvas, "move", QPoint(a.x() + d.x() * k // steps,
                                           a.y() + d.y() * k // steps), held=True)
    _send_mouse(canvas, "release", a + d)
    _settle(3)


def _left_click(canvas, p):
    _send_mouse(canvas, "move", p)
    _send_mouse(canvas, "press", p)
    _send_mouse(canvas, "release", p)
    _settle(2)


@contextlib.contextmanager
def _save_dialog():
    """Record the save dialog's calls (its filters) and cancel it."""
    from PySide6.QtWidgets import QFileDialog
    calls = []
    real = QFileDialog.getSaveFileName

    def fake(parent, caption="", directory="", filters="", *a, **k):
        calls.append(filters)
        return "", ""
    QFileDialog.getSaveFileName = staticmethod(fake)
    try:
        yield calls
    finally:
        QFileDialog.getSaveFileName = real


@contextlib.contextmanager
def _trigger(kind):
    """The platform's context-menu trigger for the block: "press" (macOS, X11) or
    "release" (Windows)."""
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QGuiApplication
    hints = QGuiApplication.styleHints()
    real = hints.contextMenuTrigger()
    hints.setContextMenuTrigger(Qt.ContextMenuTrigger.Press if kind == "press"
                                else Qt.ContextMenuTrigger.Release)
    try:
        yield
    finally:
        hints.setContextMenuTrigger(real)


def _right_click(canvas, p, mods=None, choose=True, drag=None, double=False):
    """A right-click at viewport point ``p`` through the window system, so Qt
    makes the context-menu event. Every menu that opens is answered: its items
    recorded, then the first one chosen (Down, Return) or the menu dismissed
    (Esc). ``drag``: a right-button drag by that much; ``double``: a right
    double-click. Returns the item lists of the menus that opened."""
    from PySide6.QtCore import QPoint, QTimer, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication
    mods = Qt.NoModifier if mods is None else mods
    vp = canvas.view.viewport()
    top = vp.window()
    handle = top.windowHandle()
    state = {"done": False, "menus": []}

    def answer():
        m = QApplication.activePopupWidget()
        if m is not None:
            state["menus"].append([a.text() for a in m.actions()
                                   if not a.isSeparator()])
            if choose:
                QTest.keyClick(m, Qt.Key_Down)
                QTest.keyClick(m, Qt.Key_Return)
            else:
                QTest.keyClick(m, Qt.Key_Escape)
        if not state["done"]:
            QTimer.singleShot(10, answer)
    QTimer.singleShot(10, answer)
    a = vp.mapTo(top, p)
    # The pointer comes to the spot first, as a hand on a mouse brings it: Qt
    # sends the context-menu event to the widget the pointer last moved over.
    # From a few pixels away, since a move to where the pointer already is is
    # no move at all (and the offscreen platform loses track of the pointer
    # when a menu closes).
    QTest.mouseMove(handle, a + QPoint(4, 4))
    QTest.mouseMove(handle, a)
    _settle(2)
    if double:
        QTest.mouseDClick(handle, Qt.RightButton, mods, a)
    else:
        QTest.mousePress(handle, Qt.RightButton, mods, a)
        end = a
        if drag is not None:
            for k in range(1, 5):
                end = vp.mapTo(top, p + drag * (k / 4))
                QTest.mouseMove(handle, end)
        QTest.mouseRelease(handle, Qt.RightButton, mods, end)
    _settle(8)
    state["done"] = True
    _settle(3)
    return state["menus"]


def _menu_saves(canvas, where, dxf):
    """B: a right-click opens the one-item menu, and the item opens the save
    dialog (DXF offered only when ``dxf``)."""
    with _save_dialog() as calls:
        menus = _right_click(canvas, _middle(canvas))
    filters = calls[0] if calls else ""
    check(f"B ({where}): a right-click opens a menu whose only item is "
          f"{SAVE_ITEM}, and choosing it opens the save dialog"
          + (" with DXF" if dxf else " without DXF"),
          menus == [[SAVE_ITEM]] and len(calls) == 1
          and ("DXF" in filters) == dxf, f"menus {menus}, filters {filters!r}")


def _no_save_buttons(where):
    from PySide6.QtWidgets import QAbstractButton, QApplication
    from studio.canvas import MplCanvas
    found = [w.text() for w in QApplication.allWidgets()
             if isinstance(w, QAbstractButton)
             and w.text().replace("…", "").replace("...", "").strip() == "Save"]
    canvases = [w for w in QApplication.allWidgets() if isinstance(w, MplCanvas)]
    listed = [c for c in canvases if "save" in c.tool_buttons()
              or hasattr(c, "_save_btn")]
    check(f"A ({where}): no Save… button anywhere ({len(canvases)} canvases), and "
          f"no canvas lists a save tool", not found and not listed and canvases,
          f"buttons {found}, canvases listing one {len(listed)}")


def _wheel(canvas, angle=None, pixel=None, phase=None):
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QApplication
    vp = canvas.view.viewport()
    p = QPointF(_middle(canvas))
    ev = QWheelEvent(p, QPointF(vp.mapToGlobal(p.toPoint())),
                     pixel or QPoint(0, 0), angle or QPoint(0, 0),
                     Qt.NoButton, Qt.NoModifier,
                     Qt.NoScrollPhase if phase is None else phase, False)
    QApplication.sendEvent(vp, ev)
    _settle(3)


def _pinch(canvas, value=0.5):
    from PySide6.QtCore import QPointF, Qt
    from PySide6.QtGui import QNativeGestureEvent, QPointingDevice
    from PySide6.QtWidgets import QApplication
    vp = canvas.view.viewport()
    p = QPointF(_middle(canvas))
    ev = QNativeGestureEvent(Qt.ZoomNativeGesture,
                             QPointingDevice.primaryPointingDevice(), 2, p, p,
                             QPointF(vp.mapToGlobal(p.toPoint())), value,
                             QPointF(0, 0), 0)
    QApplication.sendEvent(vp, ev)
    _settle(3)


def _keys(canvas):
    """The scrolling keys and the zoom keys, to the view."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication
    for key, mods in ((Qt.Key_Down, Qt.NoModifier), (Qt.Key_Right, Qt.NoModifier),
                      (Qt.Key_PageDown, Qt.NoModifier), (Qt.Key_End, Qt.NoModifier),
                      (Qt.Key_Plus, Qt.ControlModifier),
                      (Qt.Key_Equal, Qt.ControlModifier),
                      (Qt.Key_Minus, Qt.ControlModifier)):
        for typ in (QEvent.KeyPress, QEvent.KeyRelease):
            QApplication.sendEvent(canvas.view, QKeyEvent(typ, key, mods))
    _settle(3)


# --------------------------------------------------------------------------- #
# D. Charts
# --------------------------------------------------------------------------- #
def _check_chart(canvas, where, menu=True):
    """D on one chart that is on screen and drawn."""
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QToolButton
    ok = _rendered(canvas)
    check(f"D ({where}): the chart is drawn", ok)
    if not ok:
        return
    buttons = [b.text() or b.toolTip() for b in canvas.findChildren(QToolButton)]
    check(f"D ({where}): no toolbar row and no tool buttons (the plot only)",
          not canvas.has_nav() and canvas.tool_buttons() == {} and not buttons
          and canvas.layout().count() == 1
          and canvas.layout().itemAt(0).widget() is canvas.view, str(buttons))
    s0 = _state(canvas)
    fitted = canvas._at_fit()
    _left_drag(canvas, _middle(canvas), QPoint(-90, -60))
    s1 = _state(canvas)
    _wheel(canvas, angle=QPoint(0, 120))
    _wheel(canvas, angle=QPoint(0, -120))
    s2 = _state(canvas)
    _wheel(canvas, pixel=QPoint(-40, -60))
    s3 = _state(canvas)
    _pinch(canvas, 0.5)
    s4 = _state(canvas)
    _keys(canvas)
    canvas.zoom_in()
    s5 = _state(canvas)
    check(f"D ({where}): fitted, and a drag does not move the view", fitted
          and s1 == s0, f"{s0} -> {s1}")
    check(f"D ({where}): a mouse wheel does not zoom", s2 == s0, f"{s0} -> {s2}")
    check(f"D ({where}): a trackpad scroll does not pan", s3 == s0, f"{s0} -> {s3}")
    check(f"D ({where}): a pinch does not zoom", s4 == s0, f"{s0} -> {s4}")
    check(f"D ({where}): the scrolling and zoom keys do nothing, and it is still "
          f"fitted", s5 == s0 and canvas._at_fit(), f"{s0} -> {s5}")
    if menu:
        _menu_saves(canvas, where, dxf=False)


def _check_refit(canvas, window, where, size):
    """D: a resize re-fits the chart (drawn at the new size, 1:1)."""
    old = canvas._rendered_vp
    window.resize(*size)
    _rendered(canvas)
    vp = canvas.view.viewport()
    check(f"D ({where}): a resize re-fits it (drawn at the new size, 1:1, at the "
          f"corner)", canvas._rendered_vp == canvas.render_size()
          and canvas._rendered_vp != old and canvas._at_fit()
          and abs(canvas._figure_rect.width() - vp.width()) < 1.0,
          f"{old} -> {canvas._rendered_vp}")


def _sweep(param, base, values, fs_at):
    """One parameter's sweep, shaped as the sensitivity runner emits it."""
    import pandas as pd
    rows = [{"param": param, "value": v, "rel": (v - base) / base,
             "is_base": i == 0, "analysis": "lem", "method": "spencer",
             "fs": fs_at(v), "success": True, "msg": "", "Xo": 60.0,
             "Yo": 90.0, "R": 55.0} for i, v in enumerate([base] + values)]
    df = pd.DataFrame(rows)
    df["output"] = "FS"
    df["output_label"] = "Factor of Safety"
    return df


def _tornado_bundle(n):
    """A Sensitivity result over ``n`` parameters, each swinging FS by a
    different amount (so the bars sort)."""
    from xslope.sensitivity import tornado_from_sweeps
    sweeps = {}
    for i in range(n):
        name = f"mat:Clay:p{i + 1}"
        k = 0.002 * (i + 1)
        sweeps[name] = _sweep(name, 20.0, [10.0, 20.0, 30.0],
                              lambda v, k=k: 1.0 + k * v)
    tornado = tornado_from_sweeps(sweeps, base_fs=1.0 + 0.02 * 20.0, method="spencer")
    return {"kind": "sensitivity", "plot_type": "tornado", "sweeps": sweeps,
            "tornado": tornado, "method": "spencer"}


def _chart_bundles(tmp):
    """A result for every chart view in the main window, shaped as its runner
    emits it; small synthetic sweeps, nothing solved."""
    import numpy as np
    import pandas as pd
    from xslope.seismic import newmark_displacement
    from xslope.sensitivity import _fs_vs_time_table, tornado_from_sweeps
    sweep = _sweep

    sweeps = {"mat:Clay:c": sweep("mat:Clay:c", 20.0, [10.0, 20.0, 30.0],
                                  lambda v: 1.0 + 0.02 * v),
              "mat:Clay:phi": sweep("mat:Clay:phi", 30.0, [25.0, 30.0, 35.0],
                                    lambda v: 0.9 + 0.015 * v)}
    tornado = tornado_from_sweeps(sweeps, base_fs=1.40, method="spencer")
    design_df = sweep("mat:Clay:c", 20.0, [10.0, 15.0, 25.0, 30.0],
                      lambda v: 1.0 + 0.02 * v)

    dam = _load(DAM_FILE, tmp)
    recs = []
    for t, fs in ((0.0, 1.53), (5.0, 1.51), (20.0, 1.38), (80.0, 1.52)):
        recs.append({"param": "time", "value": t, "rel": np.nan, "is_base": False,
                     "analysis": "lem", "method": "spencer", "fs": fs,
                     "success": True, "msg": "", "Xo": 7.0, "Yo": 57.0, "R": 57.0,
                     "output": "FS", "output_label": "Factor of Safety"})
    df = pd.DataFrame(recs)
    table, _text = _fs_vs_time_table(df, dam, False)
    march = {"kind": "fs_vs_time", "df": df, "table": table, "rapid": False,
             "param": "time", "times": list(df["value"]), "critical_time": 20.0,
             "min_fs": 1.38, "method": "spencer", "mode": "lem", "output": "FS",
             "output_label": "Factor of Safety"}

    t = np.linspace(0.0, 10.0, 1001)
    record = {"time": t, "accel": 0.3 * np.sin(2 * np.pi * 1.5 * t)}
    newmark = newmark_displacement(record, 0.1, units="si")
    newmark["ky_source"] = "entered"

    rng = np.random.default_rng(7)
    mc = {"mean_FS": 1.40, "sigma_F": 0.10, "COV_F": 0.071, "beta_normal": 4.0,
          "beta_ln": 4.2, "pf_empirical": 0.0, "pf_normal": 0.00003,
          "pf_lognormal": 0.00001, "n_valid": 2000, "n_samples": 2000,
          "distribution": "normal", "fs_samples": rng.normal(1.4, 0.1, 2000)}
    return {
        "sensitivity": {"kind": "sensitivity", "plot_type": "tornado",
                        "sweeps": sweeps, "tornado": tornado, "method": "spencer"},
        "design": {"kind": "design", "study": "design", "df": design_df,
                   "param": "mat:Clay:c", "target_fs": 1.5, "crossing": 25.0,
                   "bracketed": True, "output": "FS",
                   "message": "FS = 1.5 at mat:Clay:c = 25"},
        "fs_vs_time": march, "newmark": newmark, "dam": dam,
        "reliability": {"engine": "mc", "app_mode": "lem", "reliability": mc},
    }


def _set_mode(mw, mode):
    """Put ``mw`` in ``mode`` ("lem" | "seep" | "fem"): each view is shown only
    in its own mode (1137a)."""
    from studio.main_window import MODES
    if mode is not None and mode != mw._mode:
        mw.set_mode_index([m for _l, m in MODES].index(mode))
        _settle(5)


def _show_tab(mw, view, sub=None):
    _set_mode(mw, mw._view_meta.get(view, (None,))[0])
    mw.view_tabs.setCurrentWidget(view)
    if sub is not None:
        view.tabs.setCurrentWidget(sub)
    _settle(5)


def check_main_window(tmp, fem):
    """A, B, D and E in the main window: every chart and cross-section view."""
    from PySide6.QtWidgets import QMessageBox
    from studio.main_window import MainWindow
    mw = MainWindow()
    real_info = QMessageBox.information
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    try:
        mw.resize(1400, 900)
        mw.show()
        path = os.path.join(tmp, "main_" + os.path.basename(POLY_FILE))
        shutil.copy(POLY_FILE, path)
        with contextlib.redirect_stdout(io.StringIO()):
            mw.open_path(path)
        _settle(40)

        # --- the charts ------------------------------------------------------
        b = _chart_bundles(tmp)
        sd = mw.doc.slope_data
        mw.doc.results["sensitivity"] = b["sensitivity"]
        mw._show_sensitivity()
        mw.doc.results["design"] = b["design"]
        mw._show_design()
        mw.doc.slope_data = b["dam"]
        mw.doc.results["fs_vs_time"] = b["fs_vs_time"]
        mw._show_fs_vs_time()
        mw.doc.slope_data = sd
        mw.doc.results["newmark"] = b["newmark"]
        mw._show_newmark()
        mw.doc.results["reliability"] = b["reliability"]
        mw._show_reliability_histogram()
        mw.sens_canvas.canvas.render_now()
        mw._on_tornado_pick(0.0, 0.0, 0.1)
        hist = mw.reliability_hist_canvas
        charts = [
            ("LEM · Reliability MC", hist, hist.canvas),
            ("LEM · Reliability MC, Convergence", hist, hist.plot_tab("Convergence")),
            ("LEM · Newmark", mw.newmark_canvas, mw.newmark_canvas.canvas),
            ("LEM · FS vs Time", mw.fs_time_canvas, mw.fs_time_canvas.canvas),
            ("LEM · Design", mw.design_canvas, mw.design_canvas.canvas),
            ("LEM · Sensitivity", mw.sens_canvas, mw.sens_canvas.canvas),
            ("LEM · Sensitivity Curve", mw.sens_curve_canvas,
             None if mw.sens_curve_canvas is None else mw.sens_curve_canvas.canvas),
        ]
        for name, view, canvas in charts:
            if canvas is None:
                check(f"D ({name}): the view was built", False)
                continue
            _show_tab(mw, view, canvas)
            _check_chart(canvas, name)
        _show_tab(mw, mw.design_canvas, mw.design_canvas.canvas)
        _check_refit(mw.design_canvas.canvas, mw, "LEM · Design", (1250, 820))
        mw.resize(1400, 900)
        _settle(10)

        # --- the cross-section views ----------------------------------------
        # The Mesh views follow the model's mesh: a coarse one, built here.
        from xslope.mesh import build_mesh_from_polygons, get_material_polygons
        polys = get_material_polygons(mw.doc.slope_data)
        xs = [x for p in polys for x, _y in p["coords"]]
        with contextlib.redirect_stdout(io.StringIO()):
            mesh = build_mesh_from_polygons(polys, target_size=(max(xs) - min(xs)) / 40,
                                            element_type="tri3")
        mw.doc.slope_data["mesh"] = mesh
        mw.doc.results["mesh"] = mesh
        mw._sync_mesh_views()
        mw._show_search(None)
        mw._show_solution(None)
        mw._show_reliability(None)
        mw._show_seep_data(None)
        mw._show_seep_solution()
        mw._show_transient_seep({"seep_data": None, "frames": []})
        mw._show_fem_data(None)
        mw._show_fem_results()
        views = [("LEM · Inputs", mw.canvas),
                 ("LEM · Search", mw.search_canvas),
                 ("LEM · Solution", mw.solution_canvas),
                 ("LEM · Reliability", mw.reliability_canvas),
                 ("Seep · Mesh", mw.seep_data_canvas.get(1)),
                 ("Seep · Solution", mw.seep_solution_canvas[1]),
                 ("Seep · Transient", mw.transient_seep_view),
                 ("FEM · Mesh", mw.fem_data_canvas),
                 ("FEM · Solution", mw.fem_results_canvas)]
        _set_mode(mw, "lem")
        for name, view in views:
            if view is None:
                check(f"E ({name}): the view was built", False)
                continue
            _show_tab(mw, view)
            if hasattr(view, "tabs"):
                view.show_plot()
            _settle(5)
            canvas = _canvas_of(view)
            if canvas._draw_fn is None:
                # Built without a result here: any drawing will do to pan over.
                canvas.render_axes(lambda ax: ax.plot([0, 100], [0, 40]), dxf=True)
            _check_nav_view(canvas, name)
            _menu_saves(canvas, name, dxf=canvas._dxf_supported)
        # --- I: a view shown again stands where it stood ---------------------
        for name, view in views:
            if view is not None:
                _check_shown_again(mw, view, name)
        sv = mw.transient_seep_view
        _show_tab(mw, sv)
        check("E (Seep · Transient): the play bar and Save animation… are still there",
              sv._bar.isVisibleTo(sv) and sv._btn_save.text().startswith("Save animation"),
              sv._btn_save.text())
        fr = mw.fem_results_canvas
        _show_tab(mw, fr)
        row = fr._toolbar
        order = [row.itemAt(i).widget() for i in range(row.count())]
        stretch = next(i for i in range(row.count()) if row.itemAt(i).spacerItem()
                       and row.itemAt(i).spacerItem().expandingDirections())
        check("E (FEM · Solution): 1D Details… and Continue… sit at the right end of "
              "the row, after the stretch, in that order",
              order.index(mw.fem_details_btn) > stretch
              and order.index(mw.fem_continue_btn) == order.index(mw.fem_details_btn) + 1
              and order.index(mw.fem_continue_btn) == row.count() - 1)

        # --- B: what a right-click must not do ------------------------------
        _set_mode(mw, "lem")
        mw.view_tabs.setCurrentWidget(mw.canvas)
        _rendered(mw.canvas)
        # A pick here opens the picked feature's editor, modally: the picks are
        # counted instead while this runs.
        mw.canvas.picked.disconnect(mw._on_canvas_pick)
        try:
            _check_right_click_inert(mw.canvas)
        finally:
            mw.canvas.picked.connect(mw._on_canvas_pick)

        # --- A, with the FEM details window open too -------------------------
        from studio.fem_details_dialog import FemDetailsDialog
        dlg = FemDetailsDialog(fem[1], fem[2], fem[0])
        dlg.show()
        _settle(20)
        try:
            check_fem_details(dlg)
            _no_save_buttons("main window with every view, and the FEM details window")
        finally:
            dlg.close()
            dlg.deleteLater()
    finally:
        QMessageBox.information = real_info
        mw.doc._dirty = False
        mw.close()
        mw.deleteLater()
        _settle(5)


def _check_nav_view(canvas, where, hand=False):
    """E on one view that is on screen: its tools, zoom, Fit and a pan."""
    from PySide6.QtCore import QPoint
    ok = _rendered(canvas)
    tools = canvas.tool_buttons()
    top = canvas.window()
    check(f"E ({where}): Fit, zoom in, zoom out and zoom box are in its row",
          ok and canvas.has_nav() and all(k in tools for k in NAV_TOOLS)
          and all(tools[k].isVisibleTo(top) for k in NAV_TOOLS),
          f"drawn {ok}, tools {sorted(tools)}")
    if not ok or not all(k in tools for k in NAV_TOOLS):
        return
    tools["zoom_in"].click()
    _settle(5)
    zoomed = canvas.view.transform().m11()
    tools["fit"].click()
    _settle(5)
    check(f"E ({where}): zoom in zooms and Fit re-fits",
          zoomed > 1.1 and canvas._at_fit(), f"x{zoomed:.3f}")
    if hand:
        canvas.set_hand(True)
    s0 = _state(canvas)
    _left_drag(canvas, _middle(canvas), QPoint(-80, -50))
    s1 = _state(canvas)
    if hand:
        canvas.set_hand(False)
    check(f"E ({where}): a drag pans" + (" (with the hand on)" if hand else ""),
          s1[2:4] != s0[2:4], f"{s0} -> {s1}")
    canvas.fit()
    _settle(3)
    _check_wheel_and_middle(canvas, where, hand)


def _check_shown_again(mw, view, where):
    """I on one view: left for another tab and chosen again, it stands where it
    stood, fitted or zoomed and panned, with the pointer away from the pane or
    over it."""
    from PySide6.QtCore import QPoint, Qt
    canvas = _canvas_of(view)
    mode = mw._view_meta.get(view, (None,))[0] or "lem"
    _set_mode(mw, mode)
    other = (mw.canvas if view is not mw.canvas else
             next(w for w, (m, _v) in mw._view_meta.items() if m == mode))

    def choose(w, over=False):
        targets = (canvas.view, canvas.view.viewport())
        for t in targets:
            t.setAttribute(Qt.WA_UnderMouse, over)
        mw.view_tabs.setCurrentWidget(w)
        if hasattr(w, "show_plot"):
            w.show_plot()
        if w is view:
            _rendered(canvas)
        else:
            _settle(10)
        for t in targets:
            t.setAttribute(Qt.WA_UnderMouse, False)

    choose(view)
    canvas.fit()
    _rendered(canvas)
    s0 = _state(canvas)
    again = []
    for over in (False, False, True):
        choose(other)
        choose(view, over)
        again.append(_state(canvas))
    check(f"I ({where}): chosen again three times (the last with the pointer over "
          f"it), it is still fitted with the figure at the corner",
          all(s == s0 for s in again) and canvas._at_fit() and s0[4:] == (0, 0),
          f"{s0} -> {again}")
    canvas.tool_buttons()["zoom_in"].click()
    _settle(5)
    _left_drag(canvas, _middle(canvas), QPoint(-60, -40))
    s1 = _state(canvas)
    choose(other)
    choose(view, True)
    s2 = _state(canvas)
    check(f"I ({where}): zoomed and panned, chosen again with the pointer over it, "
          f"it is zoomed and panned the same", s2 == s1 and s1 != s0, f"{s1} -> {s2}")
    canvas.fit()
    _rendered(canvas)


def _check_wheel_and_middle(canvas, where, hand):
    """E (1021a): the wheel always zooms; a middle-button drag pans."""
    from PySide6.QtCore import QPoint, Qt
    scale = lambda: canvas.view.transform().m11()          # noqa: E731
    cases = [("a mouse notch", dict(angle=QPoint(0, 120)), 1.25),
             ("a Mac mouse's smooth scroll", dict(angle=QPoint(0, 120),
                                                  pixel=QPoint(0, 60)), 1.25),
             ("a trackpad's pixel scroll", dict(pixel=QPoint(0, 30)),
              1.25 ** 0.5)]
    if hand:
        cases.append(("a mouse notch with the hand on", dict(angle=QPoint(0, 120)),
                      1.25))
    for label, kw, want in cases:
        if "hand on" in label:
            canvas.set_hand(True)
        s0 = scale()
        _wheel(canvas, **kw)
        got = scale() / s0
        if "hand on" in label:
            canvas.set_hand(False)
        check(f"E ({where}): {label} zooms", abs(got - want) < 1e-6,
              f"x{got:.4f}, want x{want:.4f}")
        _wheel(canvas, angle=QPoint(0, -120))                  # and back out
    canvas.fit()
    _settle(3)
    s0 = _state(canvas)
    _wheel(canvas, angle=QPoint(0, 120), pixel=QPoint(0, 60),
           phase=Qt.ScrollMomentum)
    _wheel(canvas, angle=QPoint(120, 0), pixel=QPoint(60, 0))
    check(f"E ({where}): the glide after a flick and a sideways scroll do nothing",
          _state(canvas) == s0, f"{s0} -> {_state(canvas)}")
    canvas.zoom_in()
    _settle(3)
    s0 = _state(canvas)
    a, d = _middle(canvas), QPoint(-60, -40)
    _send_mouse(canvas, "move", a)
    _send_mouse(canvas, "press", a, button=Qt.MiddleButton)
    panning = canvas.pan_mode()
    for k in range(1, 5):
        _send_mouse(canvas, "move", QPoint(a.x() + d.x() * k // 4,
                                           a.y() + d.y() * k // 4),
                    button=Qt.MiddleButton, held=True)
    _send_mouse(canvas, "release", a + d, button=Qt.MiddleButton)
    _settle(3)
    s1 = _state(canvas)
    check(f"E ({where}): a middle-button drag pans, without zooming, and ends "
          f"with the release",
          panning and not canvas.pan_mode() and s1[:2] == s0[:2]
          and s1[2:4] != s0[2:4], f"{s0} -> {s1}, panning {panning}")
    canvas.fit()
    _settle(3)


def _check_right_click_inert(canvas):
    """B: on the Inputs view (drag pans, double-click picks), a right drag does not
    pan, a right drag with the zoom box on does not zoom, and a right double-click
    does not pick; each against the left button doing so."""
    picks = []
    record = lambda *a: picks.append(a)                       # noqa: E731
    canvas.picked.connect(record)
    try:
        _right_click_inert(canvas, picks)
    finally:
        canvas.picked.disconnect(record)


def _right_click_inert(canvas, picks):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest
    p = _middle(canvas)
    # Controls: the left button through the same window path pans and picks.
    vp = canvas.view.viewport()
    top = vp.window()
    h = top.windowHandle()
    s0 = _state(canvas)
    QTest.mousePress(h, Qt.LeftButton, Qt.NoModifier, vp.mapTo(top, p))
    for k in range(1, 5):
        QTest.mouseMove(h, vp.mapTo(top, p + QPoint(-20 * k, -12 * k)))
    QTest.mouseRelease(h, Qt.LeftButton, Qt.NoModifier, vp.mapTo(top, p + QPoint(-80, -48)))
    _settle(5)
    left_pans = _state(canvas)[2:4] != s0[2:4]
    canvas.fit()
    _settle(5)
    _send_mouse(canvas, "dbl", p)
    _settle(3)
    left_picks = len(picks)
    del picks[:]

    s0 = _state(canvas)
    with _save_dialog() as calls:
        menus = _right_click(canvas, p, drag=QPoint(-80, -48), choose=False)
    check("B (Inputs): a right drag opens the menu and does not pan (a left drag "
          "there does)", left_pans and _state(canvas) == s0 and menus == [[SAVE_ITEM]]
          and not calls, f"left pans {left_pans}; {s0} -> {_state(canvas)}; {menus}")
    with _save_dialog() as calls:
        menus = _right_click(canvas, p, double=True, choose=False)
    check("B (Inputs): a right double-click does not pick a feature (a left one "
          "does)", left_picks == 1 and not picks and menus and not calls,
          f"left picks {left_picks}, right picks {len(picks)}, menus {menus}")

    bands = []
    canvas.view.rubberBandChanged.connect(lambda r, a, b: bands.append(r))
    canvas.tool_buttons()["zoom_box"].click()
    try:
        s0 = _state(canvas)
        with _save_dialog():
            menus = _right_click(canvas, p, drag=QPoint(-120, -70), choose=False)
        check("B (Inputs): with the zoom box on, a right drag starts no box and "
              "does not zoom", not bands and _state(canvas) == s0 and menus,
              f"{len(bands)} band updates; {s0} -> {_state(canvas)}")
    finally:
        canvas.tool_buttons()["zoom_box"].click()
    for kind in ("press", "release"):
        with _trigger(kind):
            _menu_saves(canvas, f"Inputs, the menu on the {kind}", dxf=True)
    with _save_dialog() as calls:
        menus = _right_click(canvas, p, mods=Qt.MetaModifier)
    check("B (Inputs): a Ctrl-click (macOS delivers it as a right-click with the "
          "Control key) opens the same menu", menus == [[SAVE_ITEM]] and len(calls) == 1,
          str(menus))


def check_fem_details(dlg):
    """D on the member profile (a chart) and E on the locator map (keeps its
    tools)."""
    from PySide6.QtCore import Qt
    if dlg.list.currentRow() < 0:
        for i in range(dlg.list.count()):
            if dlg.list.item(i).flags() & Qt.ItemIsSelectable:
                dlg.list.setCurrentRow(i)
                break
    _settle(20)
    _check_chart(dlg.canvas, "FEM details, member profile")
    _check_nav_view(dlg.map_canvas, "FEM details, locator map")
    _menu_saves(dlg.map_canvas, "FEM details, locator map",
                dxf=dlg.map_canvas._dxf_supported)


# --------------------------------------------------------------------------- #
# Editors: charts (transient series, materials plots), previews, drawing
# --------------------------------------------------------------------------- #
def check_editor_charts(tmp):
    from studio.editors import CATEGORY_EDITORS
    poly = _load(POLY_FILE, tmp)
    dlg = CATEGORY_EDITORS["transient"].build(poly, None)
    dlg.show()
    _settle(10)
    try:
        dlg._preview.refresh_now()
        _check_chart(dlg._preview.canvas, "Transient seepage, series preview")
        check("D (Transient seepage): the caption names no zoom or pan tool",
              not any(w in dlg._preview.caption_text().lower()
                      for w in ("zoom", "pan", "hand", "fit")),
              dlg._preview.caption_text())
        _check_refit(dlg._preview.canvas, dlg, "Transient seepage, series preview",
                     (dlg.width() + 160, dlg.height() + 80))
    finally:
        dlg.reject()
        dlg.deleteLater()

    prof = _load(PROFILE_FILE, tmp)
    dlg = CATEGORY_EDITORS["materials"].build(prof, None)
    dlg.set_view_mode("list")
    dlg.show()
    _settle(10)
    try:
        lv = dlg._list_view
        if lv.list.currentRow() < 0 and lv.list.count():
            lv.list.setCurrentRow(0)
        for name, canvas in (("Materials, strength plot", lv._strength_canvas),
                             ("Materials, kr plot", lv._kr_canvas)):
            if not canvas.isVisible():
                check(f"D ({name}): shown in the list view", False)
                continue
            _check_chart(canvas, name)
        _no_save_buttons("Transient seepage and Materials editors")
    finally:
        dlg.reject()
        dlg.deleteLater()


def _editor_builds(tmp):
    from studio.editors import CATEGORY_EDITORS as E
    from studio.network_dialog import BuildNetworkDialog
    poly = _load(POLY_FILE, tmp)
    prof = _load(PROFILE_FILE, tmp)
    nonc = _load(NONCIRC_FILE, tmp)
    rein = _load(REINF_FILE, tmp)
    prof_ll = dict(prof, line_loads=[{"x": 30.0, "y": 10.0, "P": 10.0,
                                      "angle": -90.0, "label": "a"}])
    return [("Polygons", lambda: E["polygons"].build(poly, None)),
            ("Profile lines", lambda: E["profile"].build(prof, None)),
            ("Piezometric lines", lambda: E["piezo"].build(prof, None)),
            ("Non-circular surface", lambda: E["non_circ"].build(nonc, None)),
            ("Starting circles", lambda: E["circles"].build(prof, None)),
            ("Line loads", lambda: E["line_loads"].build(prof_ll, None)),
            ("Reinforcement", lambda: E["reinforce"].build(rein, None)),
            ("Piles", lambda: E["piles"].build(rein, None)),
            ("Joints", lambda: E["joints"].build(rein, None)),
            ("Distributed loads", lambda: E["dloads"].build(rein, None)),
            ("Seep BC", lambda: E["seep_bc"].build(poly, None)),
            ("Build joint network", lambda: BuildNetworkDialog(rein, []))]


def _shown_previews(dlg):
    """The editor's preview panes on screen (a line editor has one per view)."""
    from studio.canvas import PreviewPane
    return [p for p in dlg.findChildren(PreviewPane) if p.isVisible()]


def check_editor_previews(tmp):
    """E and B on every editor preview (both views of the line editors); B's
    click-pick control on line loads."""
    for name, build in _editor_builds(tmp):
        dlg = build()
        dlg.show()
        _settle(10)
        try:
            views = [None]
            if hasattr(dlg, "set_view_mode") and hasattr(dlg, "_table_preview"):
                views = ["list", "table"]          # reinforcement, piles, joints
            for mode in views:
                if mode is not None:
                    dlg.set_view_mode(mode)
                    _settle(10)
                shown = _shown_previews(dlg)
                where = f"{name} preview" + (f", {mode} view" if mode else "")
                check(f"E ({where}): one preview on screen", len(shown) == 1,
                      str(len(shown)))
                for pane in shown:
                    c = pane.canvas
                    _check_nav_view(c, where, hand=c.hand_enabled())
                    _menu_saves(c, where, dxf=c._dxf_supported)
            pane = _shown_previews(dlg)[0]
            c = pane.canvas
            ve = getattr(dlg, "_vertex_edit", None)
            if ve is not None:
                from PySide6.QtWidgets import QToolButton
                texts = [b.text() for b in ve.bar.findChildren(QToolButton)]
                check(f"A ({name}): the vertex editing row has no Save… button",
                      not any(t.startswith("Save") for t in texts), str(texts))
            if name == "Line loads":
                clicks = []
                pane.clicked.connect(lambda *a: clicks.append(a))
                # On the load's arrow, above its point: a press on the selected
                # load's point is the vertex editor's (it selects the point).
                p = c.data_to_viewport(30.0, 12.5)
                _left_click(c, p)
                left = len(clicks)
                del clicks[:]
                with _save_dialog():
                    _right_click(c, p, choose=False)
                check("B (Line loads preview): a right-click does not click-pick "
                      "(a left click there does)", left == 1 and not clicks,
                      f"left {left}, right {len(clicks)}")
                with _trigger("release"):
                    _menu_saves(c, "Line loads preview, the menu on the release",
                                dxf=c._dxf_supported)
            if name == "Polygons":
                _no_save_buttons("an editor with the vertex tools")
        finally:
            dlg.reject()
            dlg.deleteLater()
            _settle(3)


def check_drawing_survives(tmp):
    """C. A right-click while a new polygon is being drawn."""
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import PolygonEditor
    sd = _load(POLY_FILE, tmp)
    dlg = PolygonEditor().build(sd, None)
    dlg.show()
    c = dlg._preview.canvas
    _rendered(c)
    ve = dlg._vertex_edit
    try:
        dlg.resize(1600, 1000)
        _rendered(c)
        next(b for b in dlg.findChildren(QPushButton)
             if b.text() == "Add polygon").click()
        _settle(20)
        for q in ((4.0, 18.0), (12.0, 18.0)):
            _left_click(c, c.data_to_viewport(*q))

        def snap():
            return (ve.drawing, [(r["x"], r["y"]) for r in dlg.table.result_rows()],
                    dlg.list.count(), len(dlg.result_lines()), _state(c))
        before = snap()
        check("C: the polygon is being drawn, two points placed",
              before[0] and len(before[1]) == 2, str(before[:2]))
        p = c.data_to_viewport(12.0, 24.0)
        for label, kw, trig in (("a right-click", {}, "press"),
                                ("a right-click (menu on the release)", {}, "release"),
                                ("a Ctrl-click", {"mods": Qt.MetaModifier}, "press"),
                                ("a right drag", {"drag": QPoint(-60, -40)}, "press")):
            with _trigger(trig), _save_dialog() as calls:
                menus = _right_click(c, p, choose=False, **kw)
            after = snap()
            check(f"C: {label} while drawing opens the menu and leaves the drawing "
                  f"exactly as it was", menus == [[SAVE_ITEM]] and not calls
                  and after == before, f"{menus}; {before} -> {after}")
        with _save_dialog() as calls:
            menus = _right_click(c, p, choose=True)
        check("C: choosing Save image… while drawing opens the save dialog and the "
              "drawing is kept", len(calls) == 1 and snap() == before)
        _left_click(c, p)
        after = snap()
        check("C: the next left click goes on drawing (a third point)",
              after[0] and len(after[1]) == 3 and after[1][:2] == before[1][:2],
              str(after[1]))
    finally:
        dlg.reject()
        dlg.deleteLater()
        _settle(3)


# --------------------------------------------------------------------------- #
# F, G. The Materials and Transient seepage editors on a 3440x1440 screen (a
# child process)
# --------------------------------------------------------------------------- #
BIG_SCREEN = {"name": "big", "x": 0, "y": 0, "width": 3440, "height": 1440,
              "logicalDpi": 96, "logicalBaseDpi": 96, "dpr": 1}


def _materials_sizes(ed, prof):
    out = []
    for view in ("table", "list"):
        ed._LAST_MATERIALS_VIEW = view
        dlg = ed.CATEGORY_EDITORS["materials"].build(prof, None)
        dlg.show()
        _settle(15)
        rec = {"view": view, "mode": dlg._mode, "w": dlg.width(), "h": dlg.height()}
        if view == "table":
            rec["fit_w"] = ed._dialog_width_for(dlg, dlg._table)
        out.append(rec)
        dlg.reject()
        dlg.deleteLater()
        _settle(3)
    return out


def _transient_state(dlg, label):
    """G: what the series table, the list beside it and the buttons show."""
    from PySide6.QtCore import QPoint
    t = dlg._series_table
    h = t.horizontalHeader()
    vpw = t.viewport().width()
    out_of_view = [h.model().headerData(c, h.orientation()) for c in range(t.columnCount())
                   if h.sectionViewportPosition(c) < 0
                   or h.sectionViewportPosition(c) + h.sectionSize(c) > vpw]
    st = dlg._save_table
    ys = [b.mapTo(dlg, QPoint(0, 0)).y() for b in dlg._series_buttons + dlg._save_buttons]
    return {"label": label, "w": dlg.width(), "h": dlg.height(),
            "split": dlg._split.sizes(), "cols": t.columnCount(),
            "out_of_view": out_of_view, "hmax": t.horizontalScrollBar().maximum(),
            "save_col": st.horizontalHeader().sectionSize(0),
            "save_vp": st.viewport().width(), "button_ys": ys}


def _transient_states(ed, poly):
    from PySide6.QtCore import QSettings
    states = []

    def opened(label):
        dlg = ed.CATEGORY_EDITORS["transient"].build(poly, None)
        dlg.show()
        _settle(30)
        states.append(_transient_state(dlg, label))
        return dlg

    dlg = opened("at its opening size")
    dlg._name_edits[2].setText("upstream_reservoir")
    _settle(10)
    states.append(_transient_state(dlg, "with a long series name"))
    for _ in range(9):
        dlg._add_table_row(dlg._series_table)
    _settle(10)
    states.append(_transient_state(dlg, f"with {dlg._series_table.rowCount()} rows"))
    # The user drags the block narrow and makes the window smaller; reopened at
    # that remembered size.
    sp = dlg._split
    sizes = sp.sizes()
    sp.setSizes([80, sum(sizes) - 80])
    sp.splitterMoved.emit(80, 1)
    dlg.resize(1150, 760)
    _settle(10)
    states.append(_transient_state(dlg, "dragged narrow and resized to 1150x760"))
    dlg.reject()
    dlg.deleteLater()
    _settle(5)
    opened("reopened at that remembered size").reject()
    _settle(5)
    # A size and split remembered by the old layout, the block narrower than the
    # table needs.
    key = f"{ed._EditorGeometry.KEY}/Transient seepage"
    s = QSettings("XSlope", "XSlope Studio")
    s.setValue(f"{key}/size", "1600,1000")
    s.setValue(f"{key}/split/main", "560,1014")
    s.sync()
    opened("reopened at a split the old layout remembered").reject()
    _settle(5)
    return states


def _chart_layout(canvas):
    """Everything a render decides about a chart's size: the pane, the bar, the
    viewport, the drawing and the scroll ranges."""
    v = canvas.view
    return (canvas._chart_pane(), v.verticalScrollBarPolicy().name,
            (v.viewport().width(), v.viewport().height()),
            (round(canvas._figure_rect.width(), 3), round(canvas._figure_rect.height(), 3)),
            v.horizontalScrollBar().maximum(), v.verticalScrollBar().maximum())


@contextlib.contextmanager
def _save_to(path):
    """The save dialog answers with ``path``; a PNG's DPI prompt with 100."""
    from PySide6.QtWidgets import QFileDialog, QInputDialog
    real = QFileDialog.getSaveFileName, QInputDialog.getInt
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (path, "PNG image (*.png)"))
    QInputDialog.getInt = staticmethod(lambda *a, **k: (100, True))
    try:
        yield
    finally:
        QFileDialog.getSaveFileName, QInputDialog.getInt = real


def _check_tall_chart(canvas, where, window, tmp, transient=False):
    """H on a chart taller than its pane: the bar, scrolling to its bottom, the
    wheel, no loop, Save image… of the whole chart. ``transient``: a style whose
    bar shows only while scrolling (macOS), so it is not asked to be showing."""
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QImage
    ok = _rendered(canvas)
    v = canvas.view
    vb, hb = v.verticalScrollBar(), v.horizontalScrollBar()
    pane = canvas._chart_pane()
    vp = v.viewport()
    fig_h = canvas._figure_rect.height()
    check(f"H ({where}): the chart is taller than its pane, and shows a vertical "
          f"scroll bar with that much to scroll; no sideways range",
          ok and fig_h > pane[1] and (transient or vb.isVisible())
          and hb.maximum() == 0
          and abs(vb.maximum() - (fig_h - vp.height())) <= 1,
          f"chart {fig_h:.0f} px in a {pane[0]}x{pane[1]} pane, range "
          f"{vb.maximum()}, sideways {hb.maximum()}")
    check(f"H ({where}): drawn at the width beside the bar (the pane less the "
          f"bar's own width), the viewport exactly that wide",
          vp.width() == pane[0] - canvas._chart_bar_width()
          and abs(canvas._figure_rect.width() - vp.width()) < 1.0,
          f"pane {pane[0]}, bar {canvas._chart_bar_width()}, viewport {vp.width()}, "
          f"drawn {canvas._figure_rect.width():.1f}")
    bottom = lambda: v.mapFromScene(QPointF(0.0, fig_h)).y()   # noqa: E731
    check(f"H ({where}): at the top, the chart's bottom is below the pane",
          vb.value() == 0 and bottom() > vp.height(), f"bottom at {bottom()}")
    s0 = (v.transform().m11(), hb.value())
    for _ in range(200):
        if vb.value() >= vb.maximum():
            break
        _wheel(canvas, angle=QPoint(0, -120))
    check(f"H ({where}): the mouse wheel scrolls it down to its bottom edge, up "
          f"and down only, never zooming",
          vb.value() == vb.maximum() and bottom() <= vp.height()
          and (v.transform().m11(), hb.value()) == s0,
          f"value {vb.value()} of {vb.maximum()}, bottom at {bottom()}")
    vb.setValue(vb.maximum() // 2)
    mid = vb.value()
    _wheel(canvas, pixel=QPoint(-50, -30))
    check(f"H ({where}): a trackpad scroll moves it up and down only",
          vb.value() == min(vb.maximum(), mid + 30) and hb.value() == 0
          and v.transform().m11() == 1.0, f"{mid} -> {vb.value()}, across {hb.value()}")
    s1 = _state(canvas)
    _left_drag(canvas, _middle(canvas), QPoint(-60, -80))
    check(f"H ({where}): a drag does not move it", _state(canvas) == s1,
          f"{s1} -> {_state(canvas)}")

    # No loop: forced re-renders, and a resize there and back, land on the same
    # sizes; left alone, it draws nothing more.
    first = _chart_layout(canvas)
    sizes = []
    for _ in range(3):
        canvas.fit()
        _rendered(canvas)
        sizes.append(_chart_layout(canvas))
    size0 = (window.width(), window.height())
    window.resize(size0[0] - 140, size0[1] - 60)
    _rendered(canvas)
    window.resize(*size0)
    _rendered(canvas)
    sizes.append(_chart_layout(canvas))
    draws = []
    canvas.rasterized.connect(lambda: draws.append(1))
    _settle(60)
    check(f"H ({where}): drawn again and again, and resized there and back, it "
          f"lands on the same sizes every time, and left alone draws nothing more",
          all(x == first for x in sizes) and not draws,
          f"{first} vs {[x for x in sizes if x != first]}, {len(draws)} more draws")

    # Save image…, chosen from the right-click menu while scrolled: the whole
    # chart, not the part on screen.
    vb.setValue(vb.maximum() // 3)
    path = os.path.join(tmp, f"tall_{len(os.listdir(tmp))}.png")
    with _save_to(path):
        menus = _right_click(canvas, _middle(canvas))
    img = QImage(path)
    # The whole chart: its inked extent, plus the padding a tight save adds
    # round it, at the 100 DPI answered above.
    import matplotlib
    renderer = canvas._agg.get_renderer()
    want = (canvas.figure.get_tightbbox(renderer).height
            + 2 * matplotlib.rcParams["savefig.pad_inches"]) * 100
    check(f"H ({where}): Save image… from the right-click menu while scrolled "
          f"writes the whole chart, its full height",
          menus == [[SAVE_ITEM]] and not img.isNull()
          and abs(img.height() - want) <= 3 and img.height() > vp.height(),
          f"{img.width()}x{img.height()}, chart {want:.0f} px tall, pane "
          f"{vp.height()}")


def _tall_charts(tmp, fem):
    """H, on the 3440x1440 screen: the Sensitivity tornado of 14 parameters at
    the main window's default size, the scroll position across redraws and new
    results, a short chart and a cross-section view (no bar), and a member
    profile in a short, wide details window."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QMessageBox
    from studio.main_window import MainWindow
    mw = MainWindow()
    real_info = QMessageBox.information
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    try:
        mw.show()
        path = os.path.join(tmp, "tall_" + os.path.basename(POLY_FILE))
        shutil.copy(POLY_FILE, path)
        with contextlib.redirect_stdout(io.StringIO()):
            mw.open_path(path)
        _settle(30)
        mw.doc.results["sensitivity"] = _tornado_bundle(14)
        mw._show_sensitivity()
        _show_tab(mw, mw.sens_canvas, mw.sens_canvas.canvas)
        c = mw.sens_canvas.canvas
        _rendered(c)
        _check_tall_chart(c, f"Sensitivity, 14 parameters, the window at its "
                             f"default {mw.width()}x{mw.height()}", mw, tmp)

        vb = c.view.verticalScrollBar()
        vb.setValue(vb.maximum())
        frac = vb.value() / c._figure_rect.height()
        mw.resize(mw.width(), mw.height() - 120)
        _rendered(c)
        check("H (Sensitivity): a resize keeps the same part of the chart at the "
              "top of the pane", abs(vb.value() / c._figure_rect.height() - frac) < 0.01
              or vb.value() == vb.maximum(), f"{frac:.3f} -> "
              f"{vb.value() / c._figure_rect.height():.3f}")
        mw.doc.results["sensitivity"] = _tornado_bundle(13)
        mw._show_sensitivity()
        _rendered(c)
        check("H (Sensitivity): a new result opens at the top", vb.value() == 0,
              str(vb.value()))

        mw.doc.results["sensitivity"] = _tornado_bundle(2)
        mw._show_sensitivity()
        _rendered(c)
        v = c.view
        check("H (Sensitivity, 2 parameters): a chart that fits shows no bar and "
              "has nothing to scroll",
              v.verticalScrollBarPolicy() == Qt.ScrollBarAlwaysOff
              and not v.verticalScrollBar().isVisible()
              and v.verticalScrollBar().maximum() == 0
              and v.horizontalScrollBar().maximum() == 0
              and v.viewport().width() == c._chart_pane()[0], str(_chart_layout(c)))

        mw.view_tabs.setCurrentWidget(mw.canvas)
        _rendered(mw.canvas)
        iv = mw.canvas.view
        check("H (Inputs): a cross-section view has no scroll bars",
              iv.verticalScrollBarPolicy() == Qt.ScrollBarAlwaysOff
              and iv.horizontalScrollBarPolicy() == Qt.ScrollBarAlwaysOff
              and not iv.verticalScrollBar().isVisible()
              and not iv.horizontalScrollBar().isVisible())

        from studio.fem_details_dialog import FemDetailsDialog
        dlg = FemDetailsDialog(fem[1], fem[2], fem[0])
        dlg.show()
        _settle(10)
        dlg.resize(2000, 420)
        _settle(20)
        try:
            check_profile = dlg.canvas
            _rendered(check_profile)
            if check_profile._figure_rect.height() > check_profile._chart_pane()[1]:
                _check_tall_chart(check_profile, "FEM member profile, a short, wide "
                                  f"window ({dlg.width()}x{dlg.height()})", dlg, tmp)
            else:
                check("H (FEM member profile): the short, wide window makes the "
                      "profile taller than its pane", False,
                      str(_chart_layout(check_profile)))
        finally:
            dlg.close()
            dlg.deleteLater()
    finally:
        QMessageBox.information = real_info
        mw.doc._dirty = False
        mw.close()
        mw.deleteLater()
        _settle(5)


def _transient_style(overlap):
    """Fusion with macOS's kind of scroll bar: transient (Qt shows it only while
    there is something to scroll). ``overlap``: drawn over the content (it takes
    no width, as on a Mac), else beside it (it takes its width only while there
    is something to scroll)."""
    from PySide6.QtWidgets import QProxyStyle, QScrollBar, QStyle

    class Transient(QProxyStyle):
        def styleHint(self, hint, option=None, widget=None, returnData=None):
            if hint == QStyle.SH_ScrollBar_Transient:
                return 1
            return super().styleHint(hint, option, widget, returnData)

        def pixelMetric(self, metric, option=None, widget=None):
            if (overlap and metric == QStyle.PM_ScrollView_ScrollBarOverlap
                    and isinstance(widget, QScrollBar)):
                return widget.sizeHint().width()
            return super().pixelMetric(metric, option, widget)
    return Transient("Fusion")


def _tall_charts_transient(tmp, fem):
    """H with a transient scroll bar (QProxyStyle on Fusion), both ways a style
    can place it: the tornado of 14 parameters and the member profile in a
    short, wide window each scroll up and down, with no sideways range and the
    chart exactly as wide as the viewport."""
    from PySide6.QtWidgets import QApplication, QMessageBox
    from studio.main_window import MainWindow
    from studio.fem_details_dialog import FemDetailsDialog
    real_style = QApplication.style().name()
    for overlap, kind in ((False, "a transient bar beside the chart"),
                          (True, "a transient bar drawn over the chart")):
        style = _transient_style(overlap)
        QApplication.setStyle(style)
        mw = MainWindow()
        real_info = QMessageBox.information
        QMessageBox.information = staticmethod(lambda *a, **k: None)
        try:
            mw.show()
            mw.doc.results["sensitivity"] = _tornado_bundle(14)
            mw._show_sensitivity()
            _show_tab(mw, mw.sens_canvas, mw.sens_canvas.canvas)
            c = mw.sens_canvas.canvas
            _rendered(c)
            _check_tall_chart(c, f"Sensitivity, 14 parameters, {kind}", mw, tmp,
                              transient=True)
            dlg = FemDetailsDialog(fem[1], fem[2], fem[0])
            dlg.show()
            _settle(10)
            dlg.resize(2000, 420)
            _settle(20)
            try:
                _rendered(dlg.canvas)
                _check_tall_chart(dlg.canvas, f"FEM member profile, {kind}", dlg,
                                  tmp, transient=True)
            finally:
                dlg.close()
                dlg.deleteLater()
        finally:
            QMessageBox.information = real_info
            mw.doc._dirty = False
            mw.close()
            mw.deleteLater()
            _settle(5)
            QApplication.setStyle(real_style)


def _big_screen_leg():
    from PySide6.QtWidgets import QApplication
    import studio.editors as ed
    avail = QApplication.primaryScreen().availableGeometry()
    out = {"screen": [avail.width(), avail.height()]}
    tmp = tempfile.mkdtemp()
    try:
        out["materials"] = _materials_sizes(ed, _load(PROFILE_FILE, tmp))
        out["transient"] = _transient_states(ed, _load(POLY_FILE, tmp))
        # H runs its checks here, recorded for the parent to report.
        recorded = []
        real = globals()["check"]
        globals()["check"] = lambda name, cond, detail="": recorded.append(
            (name, bool(cond), str(detail)))
        try:
            fem = _fem_solved()
            _tall_charts(tmp, fem)
            _tall_charts_transient(tmp, fem)
        except Exception as exc:
            import traceback
            traceback.print_exc()
            recorded.append(("H: the tall-chart leg ran", False, repr(exc)))
        finally:
            globals()["check"] = real
        out["checks"] = recorded
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return out


def check_big_screen():
    """F and G, in a child process on a 3440x1440 screen."""
    with tempfile.TemporaryDirectory() as tmp:
        cfg = os.path.join(tmp, "screen.json")
        with open(cfg, "w") as fh:
            json.dump({"synchronousWindowSystemEvents": False,
                       "windowFrameMargins": False, "screens": [BIG_SCREEN]}, fh)
        env = dict(os.environ, QT_QPA_PLATFORM=f"offscreen:configfile={cfg}",
                   MPLBACKEND="Agg", PYTHONPATH=_REPO)
        proc = subprocess.run([sys.executable, os.path.abspath(__file__),
                               "--big-screen-leg", os.path.join(tmp, "m.ini")],
                              env=env, capture_output=True, text=True, cwd=_REPO)
    line = next((ln for ln in proc.stdout.splitlines()
                 if ln.startswith("BIG-SCREEN-LEG ")), None)
    if line is None:
        check("F, G: the 3440x1440 leg ran", False,
              (proc.stdout[-300:] + proc.stderr[-900:]).strip())
        return
    res = json.loads(line[len("BIG-SCREEN-LEG "):])
    aw, ah = res["screen"]
    check("F, G: the leg ran on a 3440x1440 screen", [aw, ah] == [3440, 1440],
          str([aw, ah]))
    want_h = max(640, min(1000, int(0.75 * ah)))
    for d in res["materials"]:
        want_w = 1180 if d["view"] == "list" else min(1180, d["fit_w"])
        check(f"F: the Materials editor ({d['view']} view) opens {want_h} px tall "
              f"(min(1000, 75% of the screen), never under 640), its width as "
              f"before ({want_w})", d["mode"] == d["view"] and d["h"] == want_h
              and d["w"] == want_w, f"{d['w']} x {d['h']}")
    states = res["transient"]
    first = states[0]
    want = (min(1600, int(0.75 * aw)), want_h)
    check("G: the Transient seepage editor opens at the editors' size "
          f"(min(1600 x 1000, 75% of the screen)), {want[0]} x {want[1]}",
          (first["w"], first["h"]) == want, f"{first['w']} x {first['h']}")
    for st in states:
        where = st["label"]
        check(f"G ({where}): the time column and every series column show in full "
              f"(each header inside the table's view, no sideways scrolling)",
              st["cols"] == 6 and not st["out_of_view"] and st["hmax"] == 0,
              f"out of view {st['out_of_view']}, scroll range {st['hmax']}, "
              f"split {st['split']}, {st['w']} x {st['h']}")
        check(f"G ({where}): Extra save times' one column fills its list",
              st["save_col"] == st["save_vp"], f"{st['save_col']} of {st['save_vp']}")
        check(f"G ({where}): Add row / Remove selected and the save list's Add / "
              f"Remove are on one line", len(set(st["button_ys"])) == 1,
              str(st["button_ys"]))
    check("G: the plot keeps more width than the time-data block at the opening "
          "size", first["split"][1] > first["split"][0], str(first["split"]))
    for name, ok, detail in res.get("checks", []):
        check(name, ok, detail)
    check("H: the tall-chart checks ran", bool(res.get("checks")))


# --------------------------------------------------------------------------- #
def _fem_solved():
    from xslope.fem import build_fem_data, solve_fem
    from xslope.fileio import load_slope_data
    with contextlib.redirect_stdout(io.StringIO()):
        sd = load_slope_data(REINF_FILE)
        fd = build_fem_data(sd, sd.get("mesh"))
        sol = solve_fem(fd, F=1.0, debug_level=0, max_iterations=60)
    return sd, fd, sol


def _popup_guard():
    """Close any menu or modal dialog left open (one nothing here answers), so a
    stray one fails the check instead of holding the run forever. It is closed
    only once it has been seen open a second apart; a right-click's own menu is
    answered within milliseconds."""
    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QApplication
    seen = {"popup": None}

    def tick():
        m = QApplication.activePopupWidget() or QApplication.activeModalWidget()
        if m is not None and m is seen["popup"]:
            check("no menu or dialog is left open unanswered", False,
                  f"{type(m).__name__} {m.windowTitle()!r} "
                  f"{[a.text() for a in m.actions()]}")
            m.close()
            m = None
        seen["popup"] = m
    timer = QTimer()
    timer.setInterval(1000)
    timer.timeout.connect(tick)
    timer.start()
    return timer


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
    guard = _popup_guard()
    with studio_settings.redirected(path=os.path.join(tmp, "plot_tools.ini")):
        try:
            fem = _fem_solved()
            for fn, args in ((check_main_window, (tmp, fem)),
                             (check_editor_charts, (tmp,)),
                             (check_editor_previews, (tmp,)),
                             (check_drawing_survives, (tmp,)),
                             (check_big_screen, ())):
                try:
                    fn(*args)
                except Exception as exc:
                    import traceback
                    traceback.print_exc()
                    check(f"{fn.__name__} ran", False, repr(exc))
        finally:
            guard.stop()
            shutil.rmtree(tmp, ignore_errors=True)
    return list(FAILURES)


def main():
    if "--big-screen-leg" in sys.argv:
        import matplotlib
        matplotlib.use("Agg")
        _app()
        ini = sys.argv[sys.argv.index("--big-screen-leg") + 1]
        with studio_settings.redirected(path=ini):
            res = _big_screen_leg()
        print("BIG-SCREEN-LEG " + json.dumps(res))
        return
    print("Plot tools (right-click Save image…, charts) and two editor layouts:")
    run()
    if FAILURES:
        print(f"\n{len(FAILURES)} FAILURE(S):")
        for name in FAILURES:
            print(f"  - {name}")
        raise SystemExit(1)
    print("\nAll plot tools checks passed.")


if __name__ == "__main__":
    main()
