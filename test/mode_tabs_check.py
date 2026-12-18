"""Checks on Studio's views by mode (Norm 1137a).

Every view tab belongs to one mode and is named "<mode> · <view>"; only the mode in
force shows its views. Seep · Mesh (and Seep · Mesh 2 on a model with a second
boundary set) and FEM · Mesh draw the mesh with that engine's boundary conditions
from the current inputs, from Build Mesh on, before any run, and are redrawn after
every change. Side BC is a model input in Global parameters, under K0, and the Run
FEM dialog no longer carries it. The pore pressure each element is given is drawn
on FEM · Mesh, not on the solution. What is guarded:

  A. NAMES AND MODES. On a rapid-drawdown model with a mesh and both sets solved:
     LEM shows LEM · Inputs alone; Seepage shows Seep · Inputs, Seep · Mesh, Seep
     · Mesh 2, Seep · Solution and Seep · Solution 2; FEM shows FEM · Inputs and
     FEM · Mesh. Each mode's tabs are in that order.
  B. WHERE A MODE OPENS. A mode opens on its Inputs view the first time and on
     the view last chosen in it after that; a view a run draws in another mode is
     not forced into view, and is what that mode opens on when chosen.
  C. MESH VIEWS FOLLOW THE INPUTS. An edit of Side BC redraws FEM · Mesh (the
     side supports change from rollers to fixed); a geometry edit that clears the
     mesh takes both Mesh views away, and a new mesh brings them back.
  D. SIDE BC. Global parameters has a Side BC row directly under K0; opened and
     closed unchanged it returns the value the model had (blank stays blank);
     choosing Fixed returns "fixed". The Run FEM dialog has no Side BC row, and the
     FEM run reads the model's own.
  E. FEM · MESH BEFORE THE FEM INPUTS ARE COMPLETE. A model whose material names
     no FEM strength option still draws its mesh with the supports
     (build_fem_data(strict=False)), and data built that way is refused by
     solve_fem.
  F. PORE PRESSURE ON FEM · MESH. Ticking Pore pressure draws it (the title says
     so) on a model whose material takes its water from seepage; with the seepage
     solution taken out of the model, the title's second line names the material
     with no seepage solution yet. On a model where no material takes a pore
     pressure (every u none) the box and its controls are dimmed and the mesh is
     drawn in its material colors (1138a); live again when a material takes one.

Models are copies of shipped samples in a temp folder; Studio's settings store is a
scratch file for the run (tools/studio_settings).

Run directly:
  env -C <repo> PYTHONPATH=<repo> QT_QPA_PLATFORM=offscreen python3 test/mode_tabs_check.py
Exits non-zero on any failure.
"""
import contextlib
import io
import os
import shutil
import sys
import tempfile
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("XSLOPE_NO_UPDATE_CHECK", "1")

from tools import studio_settings                      # noqa: E402

RAPID = os.path.join(_REPO, "docs", "lem", "files", "xslope_earth_dam_rapid")
SEEP_FEM = os.path.join(_REPO, "docs", "fem", "files", "xslope_griffiths6_seep")

FAILURES = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    print(f"  [{status}] {name}" + (f"  — {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name + (f" ({detail})" if detail else ""))


def _app():
    from PySide6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _settle(seconds=0.6):
    app = _app()
    end = time.time() + seconds
    while time.time() < end:
        app.processEvents()
        time.sleep(0.01)


def _copy_model(stem, tmp):
    """The workbook and its companion files (mesh, seepage solutions) in ``tmp``."""
    folder, base = os.path.split(stem)
    for name in os.listdir(folder):
        if name.startswith(base) and (name == base + ".xlsx"
                                      or name.startswith(base + "_")):
            shutil.copy(os.path.join(folder, name), os.path.join(tmp, name))
    return os.path.join(tmp, base + ".xlsx")


def _window(path):
    from studio.main_window import MainWindow
    mw = MainWindow()
    mw.resize(1500, 950)
    mw.show()
    _settle()
    with contextlib.redirect_stdout(io.StringIO()):
        mw.open_path(path)
    _settle(2.0)
    return mw


def _close(mw):
    mw.doc._dirty = False
    mw.close()
    mw.deleteLater()
    _settle(0.3)


def _mode(mw, mode):
    from studio.main_window import MODES
    mw.set_mode_index([m for _l, m in MODES].index(mode))
    _settle(0.8)


def _visible(mw):
    t = mw.view_tabs
    return [t.tabText(i) for i in range(t.count()) if t.isTabVisible(i)]


def _current(mw):
    return mw.view_tabs.tabText(mw.view_tabs.currentIndex())


def _drawn(canvas):
    """Draw ``canvas`` now (it is the current view) and return its figure's axes."""
    mw = canvas.window()
    mw.view_tabs.setCurrentWidget(canvas)
    for _ in range(300):
        _settle(0.05)
        if (canvas._pixitem is not None and not canvas._render_timer.isActive()
                and canvas._rendered_vp == canvas.render_size()
                and not canvas._content_dirty):
            break
    return canvas.figure.axes


def _legend_texts(axes):
    out = []
    for ax in axes:
        leg = ax.get_legend()
        if leg is not None:
            out += [t.get_text() for t in leg.get_texts()]
    for fig_leg in (axes[0].figure.legends if axes else []):
        out += [t.get_text() for t in fig_leg.get_texts()]
    return out


# --------------------------------------------------------------------------- #
# A, B, C
# --------------------------------------------------------------------------- #
def check_rapid_model(tmp):
    mw = _window(_copy_model(RAPID, tmp))
    try:
        want = {"lem": ["LEM · Inputs"],
                "seep": ["Seep · Inputs", "Seep · Mesh", "Seep · Mesh 2",
                         "Seep · Solution", "Seep · Solution 2"],
                "fem": ["FEM · Inputs", "FEM · Mesh"]}
        for mode in ("lem", "seep", "fem"):
            _mode(mw, mode)
            check(f"A ({mode}): its own views, named for it, in order",
                  _visible(mw) == want[mode], str(_visible(mw)))
            check(f"B ({mode}): opens on its Inputs view the first time",
                  _current(mw) == want[mode][0], _current(mw))

        # B: the view last chosen in a mode is where it opens again.
        mw.view_tabs.setCurrentWidget(mw.fem_data_canvas)
        _settle(0.3)
        _mode(mw, "seep")
        mw.view_tabs.setCurrentWidget(mw.seep_solution_canvas[2])
        _settle(0.3)
        _mode(mw, "lem")
        _mode(mw, "fem")
        check("B: FEM opens on the view last chosen in it", _current(mw) == "FEM · Mesh",
              _current(mw))
        _mode(mw, "seep")
        check("B: Seepage opens on the view last chosen in it",
              _current(mw) == "Seep · Solution 2", _current(mw))
        # A view drawn in another mode (a run ending after the user moved on) is
        # not forced into view; it is where its own mode opens.
        _mode(mw, "lem")
        mw._select_view(mw.seep_data_canvas[1])
        _settle(0.3)
        check("B: a seepage view drawn while in LEM is not forced into view",
              _current(mw) == "LEM · Inputs" and mw._mode == "lem", _current(mw))
        _mode(mw, "seep")
        check("B: Seepage then opens on it", _current(mw) == "Seep · Mesh",
              _current(mw))

        # C: an edit of Side BC redraws FEM · Mesh.
        _mode(mw, "fem")
        before = _legend_texts(_drawn(mw.fem_data_canvas))
        mw.doc.begin_edit("Edit Global Parameters")
        mw.doc.slope_data["side_bc"] = "fixed"
        mw.doc.commit_edit()
        mw.invalidate_results(clear_mesh=False)
        _settle(0.3)
        after = _legend_texts(_drawn(mw.fem_data_canvas))
        rollers = [t for t in before if t.startswith("Roller")]
        check("C: FEM · Mesh draws the side rollers with Side BC unset",
              bool(rollers), str(before))
        check("C: and redraws with fixed sides after Side BC is set to Fixed",
              not any(t.startswith("Roller") for t in after) and "Fixed" in after,
              str(after))
        check("C: the Mesh views stay through an edit",
              mw.fem_data_canvas is not None and sorted(mw.seep_data_canvas) == [1, 2])

        # C: a geometry edit clears the mesh and the Mesh views with it.
        mesh = mw.doc.slope_data.get("mesh")
        mw.invalidate_results(clear_mesh=True)
        _settle(0.3)
        check("C: a cleared mesh takes the Mesh views away",
              mw.fem_data_canvas is None and not mw.seep_data_canvas
              and "FEM · Mesh" not in _visible(mw), str(_visible(mw)))
        mw.doc.slope_data["mesh"] = mesh
        mw.doc.results["mesh"] = mesh
        mw._sync_mesh_views()
        _settle(0.3)
        check("C: a new mesh brings them back",
              "FEM · Mesh" in _visible(mw) and sorted(mw.seep_data_canvas) == [1, 2],
              str(_visible(mw)))
    finally:
        _close(mw)


# --------------------------------------------------------------------------- #
# D
# --------------------------------------------------------------------------- #
def check_side_bc_dialogs():
    from PySide6.QtWidgets import QComboBox, QFormLayout, QLineEdit
    from studio.dialogs import RunFemDialog
    from studio.editors import GlobalEditor
    for stored in (None, "rollers", "fixed"):
        sd = {"gamma_water": 9.81, "tcrack_depth": 0.0, "tcrack_water": 0.0,
              "k_seismic": 0.0, "k_vertical": 0.0, "k0": None, "side_bc": stored}
        dlg = GlobalEditor().build(sd, None)
        form = dlg.findChild(QFormLayout)
        rows = []
        for r in range(form.rowCount()):
            label = form.itemAt(r, QFormLayout.LabelRole)
            field = form.itemAt(r, QFormLayout.FieldRole)
            rows.append((label.widget().text() if label and label.widget() else "",
                         field.widget() if field else None))
        names = [n for n, _w in rows]
        k0 = next((i for i, n in enumerate(names) if n.startswith("K0")), None)
        side = next((i for i, n in enumerate(names) if n.startswith("Side BC")), None)
        check(f"D ({stored}): Side BC is the row directly under K0",
              k0 is not None and side == k0 + 1
              and isinstance(rows[side][1], QComboBox), str(names))
        check(f"D ({stored}): unchanged, it returns the value the model had",
              dlg.result_values().get("side_bc") == stored,
              repr(dlg.result_values().get("side_bc")))
        combo = rows[side][1]
        combo.setCurrentIndex(combo.findData("fixed" if stored != "fixed" else "rollers"))
        got = dlg.result_values().get("side_bc")
        check(f"D ({stored}): a choice made is returned",
              got == ("fixed" if stored != "fixed" else "rollers"), repr(got))
        _ = QLineEdit
        dlg.deleteLater()
    run = RunFemDialog(None, defaults={})
    labels = []
    for form in run.findChildren(QFormLayout):
        for r in range(form.rowCount()):
            label = form.itemAt(r, QFormLayout.LabelRole)
            if label is not None and label.widget() is not None:
                labels.append(label.widget().text())
    check("D: the Run FEM dialog has no Side BC row",
          not any("Side BC" in t for t in labels) and "side_bc" not in run.options(),
          str([t for t in labels if "Side" in t]))
    run.deleteLater()


# --------------------------------------------------------------------------- #
# E, F
# --------------------------------------------------------------------------- #
def check_fem_mesh(tmp):
    import numpy as np
    mw = _window(_copy_model(SEEP_FEM, tmp))
    try:
        _mode(mw, "fem")
        canvas = mw.fem_data_canvas
        check("F: the model opens with FEM · Mesh", canvas is not None
              and "FEM · Mesh" in _visible(mw), str(_visible(mw)))
        if canvas is None:
            return
        panel = mw._display_panels[canvas]
        panel.pore_pressure.setChecked(True)
        _settle(0.2)
        axes = _drawn(canvas)
        title = axes[0].get_title() if axes else ""
        check("F: Pore pressure ticked draws it on FEM · Mesh",
              title.startswith("FEM Mesh with Pore Pressure")
              and "\n" not in title, repr(title))
        # The seepage solution taken out of the model: the material reading it
        # is named in the title's second line.
        sd = mw.doc.slope_data
        saved = sd.get("seep_u")
        sd["seep_u"] = None
        mw._rerender_fem_data()
        axes = _drawn(canvas)
        title = axes[0].get_title() if axes else ""
        name = sd["materials"][0].get("name")
        check("F: with no seepage solution, the title names the material",
              title.endswith(f"No seepage solution yet for {name}."), repr(title))
        sd["seep_u"] = saved

        # F (1138a): no material takes a pore pressure -> the box is dimmed.
        u_before = [m.get("u") for m in sd["materials"]]
        for m in sd["materials"]:
            m["u"] = "none"
        mw._rerender_fem_data()
        axes = _drawn(canvas)
        title = axes[0].get_title() if axes else ""
        check("F: no material takes a pore pressure: the box and its controls "
              "are dimmed, and the mesh is drawn in its material colors",
              not panel.pore_pressure.isEnabled() and not panel.pp_cmap.isEnabled()
              and panel.options()["pore_pressure"] is False
              and title.startswith("FEM Mesh with Material Zones"), repr(title))
        for m, u in zip(sd["materials"], u_before):
            m["u"] = u
        mw._rerender_fem_data()
        axes = _drawn(canvas)
        title = axes[0].get_title() if axes else ""
        check("F: a material taking one again: live, still ticked, drawn",
              panel.pore_pressure.isEnabled() and panel.pore_pressure.isChecked()
              and title.startswith("FEM Mesh with Pore Pressure"), repr(title))

        # E: a material with no FEM strength option still draws its supports.
        option = sd["materials"][0].get("option")
        sd["materials"][0]["option"] = ""
        panel.pore_pressure.setChecked(False)
        mw._rerender_fem_data()
        axes = _drawn(canvas)
        texts = _legend_texts(axes)
        title = axes[0].get_title() if axes else ""
        check("E: no strength option, FEM · Mesh still draws the supports",
              title.startswith("FEM Mesh with Material Zones") and "Fixed" in texts,
              f"{title!r} {texts}")
        from xslope.fem import build_fem_data, solve_fem
        with contextlib.redirect_stdout(io.StringIO()):
            try:
                build_fem_data(sd, sd["mesh"])
                strict = "built"
            except ValueError as exc:
                strict = str(exc)
            data = build_fem_data(sd, sd["mesh"], strict=False)
        check("E: a run's build still refuses that material", "strength option" in strict,
              strict[:80])
        try:
            solve_fem(data)
            refused = False
        except ValueError:
            refused = True
        check("E: and solve_fem refuses data built for drawing",
              refused and data.get("drawing_only") is True)
        sd["materials"][0]["option"] = option
        _ = np
    finally:
        _close(mw)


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
    with studio_settings.redirected(path=os.path.join(tmp, "mode_tabs.ini")):
        try:
            for fn, args in ((check_rapid_model, (tmp,)),
                             (check_side_bc_dialogs, ()),
                             (check_fem_mesh, (tmp,))):
                try:
                    fn(*args)
                except Exception as exc:
                    import traceback
                    traceback.print_exc()
                    check(f"{fn.__name__} ran", False, repr(exc))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    return list(FAILURES)


def main():
    print("Views by mode (1137a):")
    run()
    if FAILURES:
        print(f"\n{len(FAILURES)} FAILURE(S):")
        for name in FAILURES:
            print(f"  - {name}")
        raise SystemExit(1)
    print("\nAll views-by-mode checks passed.")


if __name__ == "__main__":
    main()
