"""Standing check on OK in Studio with nothing changed, where the model's own values are
not the ones an editor would write.

test/studio_results_teardown_check.py presses OK on every editor over two shipped
models. The legs here are the cases those models do not hold:

A. A new project. It leaves out most of what the editors write back as an empty list,
   an off setting or an empty line, and every editor's OK must still be no change: the
   results and the mesh stay, no undo step is added, and the file stays clean.
B. A zone or profile line whose material is not in the model. The editor shows no
   material and OK keeps the number, so the model check still names it; choosing a
   material stores that one. It used to become material 1 without a word.
C. Numbers with more digits than their field shows: a zone's Size, the 1D element size
   and the transient schedule come back as they were, and a typed one is stored.
D. A reinforcement or joint line whose Jred reads "no", which the editor writes "No".
E. The Styles dialog: OK with nothing changed leaves the file clean, and a changed
   style marks it.
F. A circle imported from a DXF, drawn whole or as an arc and its center, keeps its
   radius through OK in the Circles editor and through a save and reopen. It was
   imported with a depth elevation of 0, which either one turned into the radius.

Every window is built against a scratch settings store. Skips cleanly (exit 0) when
PySide6 is not installed.
"""
import contextlib
import io
import math
import os
import shutil
import sys
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings                      # noqa: E402

PROFILE = os.path.join(_REPO, "docs/tutorials/files/xslope_earth_dam_fs_time.xlsx")
POLYGONS = os.path.join(_REPO, "docs/tutorials/files/xslope_rock_joints.xlsx")
WALL = os.path.join(_REPO, "docs/verification/files/rocscience/vp090_fem.xlsx")


def _quiet(fn, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*args, **kwargs)


def _ok(mw, category, change=None):
    """Press OK in a category's editor, after ``change(dialog)`` where one is given.
    Returns what the OK cost: "results", "mesh", "undo" and "dirty"."""
    from studio.main_window import CATEGORY_EDITORS
    doc = mw.doc
    doc._dirty = False
    doc._clean_index = len(doc._undo)
    doc._refresh_dirty()
    keep = object()
    doc.results["lem_solution"] = keep
    n, mesh = len(doc._undo), doc.slope_data.get("mesh")
    editor = CATEGORY_EDITORS[category]
    real_build = editor.build
    if change is not None:
        def build(*args, **kwargs):
            dlg = real_build(*args, **kwargs)
            change(dlg)
            return dlg
        editor.build = build
    try:
        _quiet(mw.edit_category, category)
    finally:
        if change is not None:
            del editor.build
    cost = set()
    if doc.results.get("lem_solution") is not keep:
        cost.add("results")
    if doc.slope_data.get("mesh") is not mesh:
        cost.add("mesh")
    if len(doc._undo) != n:
        cost.add("undo")
    if doc.dirty:
        cost.add("dirty")
    doc.results.pop("lem_solution", None)
    return cost


def _open(mw, path):
    mw.doc._dirty = False
    _quiet(mw.open_path, path)
    return mw.doc.slope_data


def _set(mw, key, field, value):
    """Give the first zone or line a value, with the zones derived from it brought up
    to date, as a file that holds the value opens."""
    from studio.editors import _resync_geometry
    mw.doc.slope_data[key][0][field] = value
    _quiet(_resync_geometry, mw.doc.slope_data)


def check_new_project(mw, tmp, fails):
    from studio.main_window import CATEGORY_EDITORS
    for category in CATEGORY_EDITORS:
        mw.doc._dirty = False
        _quiet(mw.new_project)
        cost = _ok(mw, category)
        if cost:
            fails.append(f"A. OK on the unchanged {category} editor of a new project "
                         f"cost {sorted(cost)}")


def check_unknown_material(mw, tmp, fails):
    for path, category, key in ((PROFILE, "profile", "profile_lines"),
                                (POLYGONS, "polygons", "polygons")):
        for stored in (None, 99):
            sd = _open(mw, path)
            _set(mw, key, "mat_id", stored)
            last = len(sd["materials"]) - 1
            cost = _ok(mw, category)
            got = mw.doc.slope_data[key][0].get("mat_id")
            if cost or got != stored:
                fails.append(f"B. OK on the unchanged {category} editor turned material "
                             f"{stored} into {got} (cost {sorted(cost)})")
            cost = _ok(mw, category, lambda d: d.mat_combo.setCurrentIndex(last))
            got = mw.doc.slope_data[key][0].get("mat_id")
            if got != last or "undo" not in cost:
                fails.append(f"B. material {last} chosen in the {category} editor stored "
                             f"{got} (cost {sorted(cost)})")


def check_long_numbers(mw, tmp, fails):
    long = 7.0 / 3.0
    for path, category, key in ((PROFILE, "profile", "profile_lines"),
                                (POLYGONS, "polygons", "polygons")):
        _open(mw, path)
        _set(mw, key, "size", long)
        cost = _ok(mw, category)
        got = mw.doc.slope_data[key][0].get("size")
        if cost or got != long:
            fails.append(f"C. OK on the unchanged {category} editor turned Size {long!r} "
                         f"into {got!r} (cost {sorted(cost)})")
        _ok(mw, category, lambda d: d.size_edit.setText("4.5"))
        got = mw.doc.slope_data[key][0].get("size")
        if got != 4.5:
            fails.append(f"C. a Size of 4.5 typed in the {category} editor stored {got!r}")
        _ok(mw, category, lambda d: d.size_edit.setText(""))
        got = mw.doc.slope_data[key][0].get("size")
        if got is not None:
            fails.append(f"C. a Size cleared in the {category} editor stored {got!r}")

    sd = _open(mw, PROFILE)
    sd["tseep"]["duration"] = 1000.0 * long
    cost = _ok(mw, "transient")
    got = mw.doc.slope_data["tseep"]["duration"]
    if cost or got != 1000.0 * long:
        fails.append(f"C. OK on the unchanged transient editor turned a duration of "
                     f"{1000.0 * long!r} into {got!r} (cost {sorted(cost)})")

    from studio.dialogs import BuildMeshDialog
    for text, want in ((None, long), ("4.5", 4.5), ("", None)):
        dlg = BuildMeshDialog(None, {"element_size_1d": long})
        if text is not None:
            dlg.element_size_1d.setText(text)
        if dlg.size_1d() != want:
            fails.append(f"C. the Build Mesh dialog read a 1D size of {long!r} with "
                         f"{text!r} typed as {dlg.size_1d()!r}")
        dlg.deleteLater()


def check_jred_case(mw, tmp, fails):
    for path, category, key in ((WALL, "reinforce", "reinforcement_lines"),
                                (POLYGONS, "joints", "joint_lines")):
        sd = _open(mw, path)
        if not sd.get(key):
            fails.append(f"D. {os.path.basename(path)} has no {key}")
            continue
        for word in ("no", "yes"):
            for rec in mw.doc.slope_data[key]:
                rec["jred"] = word
            cost = _ok(mw, category)
            if cost:
                fails.append(f"D. OK on the unchanged {category} editor with Jred "
                             f"{word!r} cost {sorted(cost)}")


def check_styles(mw, tmp, fails):
    from studio import styles_dialog
    sd = _open(mw, PROFILE)
    assert sd
    _quiet(mw.open_styles_dialog)
    if mw.doc.dirty:
        fails.append("E. OK on the unchanged Styles dialog marked the file changed")
    real = styles_dialog.StylesDialog.result
    styles_dialog.StylesDialog.result = lambda self: {"ground_surface": {"color": "#ff0000"}}
    try:
        _quiet(mw.open_styles_dialog)
    finally:
        styles_dialog.StylesDialog.result = real
    if not mw.doc.dirty or not mw.doc.style:
        fails.append("E. a changed style did not mark the file changed")


def check_dxf_circles(mw, tmp, fails):
    try:
        import ezdxf
    except ImportError:
        return
    from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
    drawing = ezdxf.new()
    space = drawing.modelspace()
    space.add_lwpolyline([(0, 60), (100, 60), (200, 100), (300, 100)],
                         dxfattribs={"layer": "GROUND"})
    space.add_circle((130, 160), 103, dxfattribs={"layer": "WHOLE"})
    space.add_point((140, 170), dxfattribs={"layer": "ARC"})
    space.add_lwpolyline([(140 + 112 * math.cos(math.radians(a)),
                           170 + 112 * math.sin(math.radians(a)))
                          for a in range(220, 331, 2)], dxfattribs={"layer": "ARC"})
    path = os.path.join(tmp, "circles.dxf")
    drawing.saveas(path)
    layers, _notes = mw.doc.read_dxf_layers(path)
    mw.doc._dirty = False
    _quiet(mw.doc.build_from_dxf_mapping, layers, {
        "GROUND": {"target": "profile", "material": "Soil"},
        "WHOLE": {"target": "circles", "material": None},
        "ARC": {"target": "circles", "material": None}})
    want = {130.0: 103.0, 140.0: 112.0}

    def compare(sd, when):
        got = {c["Xo"]: (c["R"], c["Depth"]) for c in sd["circles"]}
        for x, r in want.items():
            y = {130.0: 160.0, 140.0: 170.0}[x]
            if x not in got or abs(got[x][0] - r) > 1e-3 or abs(got[x][1] - (y - r)) > 1e-3:
                fails.append(f"F. {when}, the circle of radius {r} centered at x = {x:g} "
                             f"has (radius, depth elevation) {got.get(x)}")

    compare(mw.doc.slope_data, "imported from a DXF")
    cost = _ok(mw, "circles")
    if cost:
        fails.append(f"F. OK on the unchanged Circles editor after a DXF import cost "
                     f"{sorted(cost)}")
    compare(mw.doc.slope_data, "after OK in the Circles editor")
    out = os.path.join(tmp, "circles.xlsx")
    _quiet(save_slope_data_to_xlsx, mw.doc.slope_data, out)
    compare(_quiet(load_slope_data, out), "after a save and reopen")


CHECKS = (check_new_project, check_unknown_material, check_long_numbers, check_jred_case,
          check_styles, check_dxf_circles)


@studio_settings.isolated
def run():
    try:
        from PySide6.QtWidgets import QApplication, QDialog
    except ImportError:
        print("  PySide6 not installed; skipped")
        return []
    QApplication.instance() or QApplication([])
    from studio.main_window import MainWindow
    fails = []
    tmp = tempfile.mkdtemp(prefix="unchanged_ok_")
    mw = MainWindow()
    real_exec = QDialog.exec
    QDialog.exec = lambda self: 1          # every dialog accepted as opened
    try:
        for check in CHECKS:
            n = len(fails)
            check(mw, tmp, fails)
            print(f"  {check.__name__[6:].replace('_', ' '):<20s} "
                  f"{'ok' if len(fails) == n else 'FAIL'}")
    finally:
        QDialog.exec = real_exec
        mw.doc._dirty = False
        mw.close()
        shutil.rmtree(tmp, ignore_errors=True)
    return fails


def main():
    fails = run()
    for f in fails:
        print("  -", f)
    print("OK with nothing changed:", "all checks pass" if not fails
          else f"{len(fails)} failure(s)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
