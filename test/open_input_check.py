"""Standing check on the Open … buttons under the model checks in the Run dialogs.

A finding about an input has a button that opens that input's editor on top of the Run
dialog, at the row and cell the finding is about. Judged on the broken models
``run_tests.PREFLIGHT_RULE_SPECS`` keeps, one or more per rule, so every rule is
covered and a new rule cannot be left out:

  A. EVERY RULE is either mapped to an editor or listed with what answers it instead,
     and a note gets no button.
  B. THE PLACE agrees with the message: the editor is the one the message names, and
     the cell is the one that was broken to make the rule speak, or one still blank or
     zero. A rule whose cell to fix is another one is in ``FIX_IS_ELSEWHERE``.
  C. THE EDITOR opens with that cell current, shown, scrolled to, and not grayed.
  D. THE RUN DIALOG: after an edit it has the user's settings and the checks of the
     edited model; Cancel leaves it as it was; an edit that ends the mesh says to
     build one; and both an edit and a fix drop the old results.

Needs PySide6; skips without it.
"""
import contextlib
import inspect
import io
import os
import re
import sys
import tempfile
import warnings

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings                      # noqa: E402

LEM = os.path.join(_REPO, "docs/inputs/slope/xslope_reliability.xlsx")
SEEP_DAM = os.path.join(_REPO, "docs/seep/files/xslope_johnson_res.xlsx")
FEM = os.path.join(_REPO, "docs/fem/files/xslope_griffiths1.xlsx")

#: The words a message ends on, and the editor they name.
NAMED = {
    "(Materials table": "materials", "(Circles": "circles",
    "(Piezometric lines": "piezo", "(Distributed loads": "dloads", "(Seep BC": "seep_bc",
    "(Piles": "piles", "(Reinforcement": "reinforce", "(Profile lines": "profile",
    "(Polygons": "polygons", "(Joints": "joints", "(Line loads": "line_loads",
    "(Global parameters": "global",
}

#: Rules whose cell to fix is not the one the broken model changed: it is another
#: line that was moved, or the choice that decides whether the changed input is read.
FIX_IS_ELSEWHERE = {
    "joint.crosses_constraint_line", "mat.u_on_phi_zero",
    "reliability.sigma_ignored_by_option", "sensitivity.ru_without_consumer",
}


def _quiet(fn, *args, **kwargs):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf), \
            warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return fn(*args, **kwargs)


def _same(a, b):
    try:
        return bool(a == b) or (a != a and b != b)
    except Exception:
        return False


_FOUND, _BASES = [], {}


def _unbroken(spec):
    """The sound models a broken one is compared with: the file it was made from, and
    the one the rule is silent on. Each is built when asked for."""
    import run_tests as rt
    from xslope.fileio import load_slope_data
    if spec["base"] not in _BASES:
        _BASES[spec["base"]] = _quiet(load_slope_data, spec["base"])
    yield _BASES[spec["base"]]
    if "control" in spec:
        yield _quiet(rt._preflight_apply, spec, spec["control"], rt.ROUNDTRIP_TEMPLATE)[0]


def _found():
    """``(spec, model, finding)`` for every broken model's findings."""
    if not _FOUND:
        import run_tests as rt
        for spec in rt.PREFLIGHT_RULE_SPECS:
            if "load_error" in spec:
                continue
            sd, err = _quiet(rt._preflight_apply, spec, spec["mutation"],
                             rt.ROUNDTRIP_TEMPLATE)
            if err:
                continue                      # run_tests.py reports it
            for finding in _quiet(rt._preflight_eval, sd, spec):
                _FOUND.append((spec, sd, finding))
    return _FOUND


# --------------------------------------------------------------- A. every rule
def test_every_rule():
    from studio.show_input import NO_TABLE, PLACES
    from xslope.preflight import rules
    fails = []
    none = {r for group in NO_TABLE.values() for r in group}
    notes = {r.id for r in rules() if r.severity == "info"}
    ids = {r.id for r in rules()}
    for what, got in (("neither mapped nor listed", ids - notes - set(PLACES) - none),
                      ("mapped and listed as having no table", set(PLACES) & none),
                      ("a note with a button", notes & (set(PLACES) | none)),
                      ("not a rule", (set(PLACES) | none) - ids)):
        if got:
            fails.append(f"{what}: {sorted(got)}")
    return fails


# --------------------------------------------------------------- B. the place
def _value(sd, place):
    from studio.show_input import _ROWS
    if place.category == "global":
        return sd.get(place.field)
    rows = sd.get({"non_circ": "non_circ"}.get(place.category)
                  or _ROWS[place.category]) or []
    n = place.select
    return rows[n].get(place.field) if n is not None and n < len(rows) else None


def _empty(value):
    return value in (None, "", 0) or value != value


def test_the_place():
    from studio.show_input import PLACES, places
    fails, elsewhere = [], set()
    shown = set()
    for spec, sd, finding in _found():
        got = places(finding, sd)
        rule = finding.rule_id
        if finding.severity == "info":
            if got:
                fails.append(f"{rule}: a note has a button")
            continue
        if got:
            shown.add(rule)
        elif rule in PLACES and "Build mesh" not in finding.message \
                and "seepage" not in finding.message:
            fails.append(f"{rule}: no button for {finding.message[:80]!r}")
        named = {cat for words, cat in NAMED.items() if words in finding.message}
        cats = {p.category for p in got}
        if got and named and not named & cats:
            fails.append(f"{rule}: the message names {sorted(named)}, the button opens "
                         f"{sorted(cats)}")
        cells = [p for p in got if p.field and p.field != "search_window" and
                 p.category in ("materials", "circles", "piles", "reinforce", "joints",
                                "line_loads", "non_circ", "global")]
        if not cells or len(cells) < len(got):
            continue
        if not any(_empty(_value(sd, p)) for p in cells) and not any(
                not _same(_value(sd, p), _value(good, p))
                for good in _unbroken(spec) for p in cells):
            elsewhere.add(rule)
            if rule not in FIX_IS_ELSEWHERE:
                fails.append(f"{rule}: opens {cells[0]}, which is not what was broken")
        m = re.match(r"(?:Material|Pile|Reinforcement line|Joint line|Line load|Circle) "
                     r"(\d+)\b", finding.message)
        if m and cells[0].select != int(m.group(1)) - 1:
            fails.append(f"{rule}: {m.group(0)} opens row {cells[0].select}")
    missing = set(PLACES) - shown
    if missing:
        fails.append(f"no broken model gives these a button: {sorted(missing)}")
    if FIX_IS_ELSEWHERE - elsewhere:
        fails.append(f"no longer exceptions: {sorted(FIX_IS_ELSEWHERE - elsewhere)}")
    return fails


# --------------------------------------------------------------- C. the editor
def _at(dlg, place):
    """What is wrong with where ``dlg`` opened, or None."""
    from PySide6.QtWidgets import QTableWidget
    w = dlg.focusWidget()
    if place.field is None:
        return None
    if w is None or not w.isVisible() or not w.isEnabled():
        return f"the cursor is on {type(w).__name__}, hidden or grayed"
    if isinstance(w, QTableWidget):
        if place.category == "transient":
            return None
        editable = getattr(dlg, "_table", None) or dlg._editable
        row, col = w.currentRow(), w.currentColumn()
        keys = [f.key for f in editable._fields]
        if row != place.select or not 0 <= col < len(keys) or keys[col] != place.field:
            return f"the current cell is row {row}, column {col}"
        index = w.model().index(row, col)
        if w.isColumnHidden(col):
            return "its column is hidden"
        if not w.viewport().rect().contains(w.visualRect(index).center()):
            return "its cell is out of sight"
        return None
    edits = getattr(getattr(dlg, "_list_view", None), "_edits", None)
    if edits is not None and edits.get(place.field) is not w:
        return "the cursor is on another field"
    return None


def _editor_fails(app, hide):
    from PySide6.QtCore import QSettings
    from studio.editors import CATEGORY_EDITORS
    from studio.show_input import places, reveal
    fails, seen = [], set()
    stored = QSettings("XSlope", "XSlope Studio")
    assert "Preferences" not in stored.fileName(), "the real preferences are in reach"
    for _spec, sd, finding in _found():
        for place in places(finding, sd):
            key = (place.category, place.field, place.select is None, place.point)
            if key in seen or (hide and place.category != "materials"):
                continue
            seen.add(key)
            editor = CATEGORY_EDITORS[place.category]
            kw = ({"select": place.select}
                  if "select" in inspect.signature(editor.build).parameters else {})
            for tag in ("lem", "fem", "seep", "rel"):
                stored.setValue(f"editor_toggles/Materials/{tag}", not hide)
            dlg = _quiet(editor.build, sd, None, **kw)
            dlg.show()
            app.processEvents()
            _quiet(reveal, dlg, place)
            app.processEvents()
            bad = _at(dlg, place)
            if bad:
                fails.append(f"{finding.rule_id}: {place}: {bad}")
            if hide and any(stored.value(f"editor_toggles/Materials/{tag}", type=bool)
                            for tag in ("lem", "fem", "seep", "rel")):
                fails.append(f"{finding.rule_id}: showing the column was remembered")
            dlg.close()
            dlg.deleteLater()
    return fails


@studio_settings.isolated
def test_the_editor():
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    return _editor_fails(app, hide=False) + _editor_fails(app, hide=True)


# --------------------------------------------------------------- D. the Run dialog
def _open_buttons(panel):
    from PySide6.QtWidgets import QPushButton
    return [b for b in panel.findChildren(QPushButton)
            if b.objectName().startswith("open_") and not b.isHidden()]


def _script(steps):
    """An ``exec`` for the dialogs: each call takes the next step, given the dialog,
    and ends with the result it returns (or the one the dialog was given)."""
    def run(dlg):
        result = []
        dlg.done = lambda r: result.append(r)
        got = steps.pop(0)(dlg)
        return result[0] if result else got
    return run


@studio_settings.isolated
def test_the_run_dialog():
    from unittest.mock import patch
    from PySide6.QtWidgets import QApplication, QDialog
    from studio.dialogs import (ReliabilityDialog, RunFemDialog, RunLemDialog,
                                RunSeepDialog, SensitivityDialog)
    from studio.main_window import MainWindow
    app = QApplication.instance() or QApplication([])
    fails = []
    w = _quiet(MainWindow)
    sd = lambda: w.doc.slope_data                      # noqa: E731

    def opened(path, change=None):
        w.doc._dirty = False
        _quiet(w.open_path, path)
        if change is not None:
            change(sd())

    def press(rule, edit, accept=True):
        """Press ``rule``'s first Open button; ``edit`` is made in the editor's place."""
        def step(dlg):
            button = next((b for b in _open_buttons(dlg.preflight)
                           if b.objectName().startswith(f"open_{rule}_")), None)
            if button is None:
                fails.append(f"{type(dlg).__name__}: no Open button for {rule}: "
                             f"{[f.rule_id for f in dlg.preflight.report.findings]}")
                return 0

            def answer(editor):
                edit(editor)
                return int(accept)
            with patch.object(QDialog, "exec", answer):
                button.click()
            return 0
        return step

    def type_in(key, text, row=0):
        def edit(editor):
            app.processEvents()
            table = editor._table
            col = next(j for j, f in enumerate(table._fields) if f.key == key)
            table.table.item(row, col).setText(text)
        return edit

    def asked(cls, run, steps):
        left = list(steps)
        with patch.object(cls, "exec", _script(left)):
            _quiet(run)
        if left:
            fails.append(f"{cls.__name__}: {len(left)} step(s) never ran: the dialog "
                         f"was not put back up")

    # Run LEM: the settings come through an edit, and the finding goes
    seen = {}

    def no_weight(model):
        model["materials"][0]["gamma"] = 0.0

    def settle(dlg):
        seen["first"] = dlg
        dlg.method.setCurrentIndex(dlg.method.findData("bishop"))
        dlg.num_slices.setValue(27)
        dlg.tension_cutoff.setChecked(not dlg.tension_cutoff.isChecked())
        seen["cutoff"] = dlg.tension_cutoff.isChecked()
        dlg.show()                              # placed as a window on the screen is
        app.processEvents()
        dlg.move(140, 90)
        app.processEvents()
        seen["at"] = dlg.geometry()
        return press("mat.gamma_nonpositive", type_in("gamma", "18.5"))(dlg)

    def look(dlg):
        got = (dlg.method.currentData(), dlg.num_slices.value(),
               dlg.tension_cutoff.isChecked())
        if got != ("bishop", 27, seen["cutoff"]):
            fails.append(f"Run LEM came back with {got}")
        dlg.show()
        app.processEvents()
        if dlg is seen["first"] or dlg.geometry() != seen["at"]:
            fails.append(f"Run LEM did not come back in the same place: "
                         f"{dlg.geometry()} after {seen['at']}")
        if "mat.gamma_nonpositive" in {f.rule_id for f in dlg.preflight.report.findings}:
            fails.append("the finding is still there after the edit")
        if not dlg._ok.isEnabled():
            fails.append("Run is still dimmed after the edit")
        return 0

    opened(LEM, no_weight)
    w.doc.results["lem_solution"] = {"app_mode": "lem"}
    asked(RunLemDialog, w.run_lem, [settle, look])
    if sd()["materials"][0]["gamma"] != 18.5:
        fails.append("the edit did not reach the model")
    if "lem_solution" in w.doc.results:
        fails.append("an edit from the Run dialog kept the old result")
    _quiet(w.doc.undo)
    if sd()["materials"][0]["gamma"] != 0.0:
        fails.append("the edit was not one undo step")

    # Cancel in the editor, and OK with nothing changed: the same dialog stays
    for accept in (False, True):
        opened(LEM, no_weight)
        depth = len(w.doc._undo)

        def stay(dlg, accept=accept):
            dlg.num_slices.setValue(31)
            press("mat.gamma_nonpositive",
                  type_in("gamma", "18.5") if not accept else (lambda e: None),
                  accept=accept)(dlg)
            seen["slices"] = dlg.num_slices.value()
            return 0
        asked(RunLemDialog, w.run_lem, [stay])
        if seen["slices"] != 31 or len(w.doc._undo) != depth:
            fails.append("an editor closed without a change left an undo step")

    # Two edits in a row: the settings made before the first survive the second
    def two(model):
        model["materials"][0]["gamma"] = 0.0
        model["materials"][0]["c"] = -4.0

    def first(dlg):
        dlg.num_slices.setValue(33)
        return press("mat.gamma_nonpositive", type_in("gamma", "18.5"))(dlg)

    def second(dlg):
        dlg.method.setCurrentIndex(dlg.method.findData("janbu"))
        return press("mat.strength_negative", type_in("c", "4"))(dlg)

    def both(dlg):
        got = dlg.num_slices.value(), dlg.method.currentData()
        if got != (33, "janbu"):
            fails.append(f"after two edits Run LEM came back with {got}")
        return 0
    opened(LEM, two)
    asked(RunLemDialog, w.run_lem, [first, second, both])

    # Parametric study and reliability, whose tables are read from the model
    def add_row(dlg):
        dlg.pct.setValue(15.0)
        dlg._on_add_clicked()
        seen["rows"] = [r["ref"] for r in dlg._rows]
        return press("mat.gamma_nonpositive", type_in("gamma", "18.5"))(dlg)

    def rows_back(dlg):
        if [r["ref"] for r in dlg._rows] != seen["rows"] or not dlg._rows:
            fails.append("the parametric study lost its table")
        return 0
    opened(LEM, no_weight)
    asked(SensitivityDialog, w.run_sensitivity, [add_row, rows_back])

    def no_sigma(model):
        for m in model["materials"]:
            for key in list(m):
                if key.startswith("sigma_"):
                    m[key] = 0.0

    def sigma(dlg):
        if dlg._ok.isEnabled():
            fails.append("reliability can run with no standard deviation")
        dlg.num_slices.setValue(25)
        return press("reliability.no_standard_deviations", type_in("sigma_c", "3"))(dlg)

    def has_sigma(dlg):
        if not dlg._ok.isEnabled() or dlg.num_slices.value() != 25:
            fails.append("reliability did not take up the standard deviation entered "
                         "from it, or lost the number of slices")
        return 0
    opened(LEM, no_sigma)
    w._mode = "lem"
    asked(ReliabilityDialog, w.run_reliability, [sigma, has_sigma])

    # FEM and seepage: an edit to a property keeps the mesh, one to the geometry ends it
    def no_modulus(model):
        model["materials"][0]["E"] = 0.0

    def trial(dlg):
        dlg.F_max.setValue(2.5)
        return press("mat.E_unusable", type_in("E", "1e5"))(dlg)

    def ready(dlg):
        if dlg.F_max.value() != 2.5 or not dlg._ok.isEnabled():
            fails.append("Run FEM did not come back ready with its settings: "
                         + "; ".join(f.rule_id for f in dlg.preflight.report.errors))
        return 0
    opened(FEM, no_modulus)
    if sd().get("mesh") is None:
        fails.append("the FEM sample has no mesh to test with")
    w._mode = "fem"
    asked(RunFemDialog, w.run_fem, [trial, ready])

    def end_mesh(dlg):
        from studio.show_input import Place
        # Any geometry edit: the editor's OK is answered by moving one point.
        editor = w.doc.slope_data
        line = (editor.get("profile_lines") or editor["polygons"])[0]
        place = Place("profile" if editor.get("profile_lines") else "polygons", 0)
        from studio.editors import CATEGORY_EDITORS

        def move(model, _dlg):
            x, y = line["coords"][0][:2]
            line["coords"][0] = (x, y + 0.5)
        with patch.object(type(CATEGORY_EDITORS[place.category]), "apply",
                          lambda self, model, d: move(model, d)), \
                patch.object(QDialog, "exec", lambda d: 1):
            dlg.preflight._open_input(place)
        return 0

    def build_one(dlg):
        ids = {f.rule_id for f in dlg.preflight.report.findings}
        if "mesh.missing" not in ids or dlg._ok.isEnabled():
            fails.append(f"{type(dlg).__name__}: the mesh is gone and the checks do not "
                         f"say so: {sorted(ids)}")
        return 0
    for path, mode, cls, run in ((FEM, "fem", RunFemDialog, w.run_fem),
                                 (SEEP_DAM, "seep", RunSeepDialog, w.run_seep)):
        opened(path)
        if sd().get("mesh") is None:
            fails.append(f"{os.path.basename(path)} has no mesh to test with")
            continue
        w._mode = mode
        asked(cls, run, [end_mesh, build_one])

    # A fix drops the old results too, and the dialog comes back without the finding
    from xslope import remedies as rm

    def reverse(model):
        model["piezo_line"] = list(reversed(model["piezo_line"]))

    def fix(dlg):
        proposal = rm.propose(sd(), "reverse_polyline", "piezo1")
        dlg.num_slices.setValue(29)
        dlg.preflight.apply_proposal(proposal)
        return 0

    def fixed(dlg):
        if dlg.num_slices.value() != 29 or "order.piezo_reversed" in {
                f.rule_id for f in dlg.preflight.report.findings}:
            fails.append("after a fix Run LEM lost its settings or kept the finding")
        return 0
    opened(os.path.join(_REPO, "docs/inputs/slope/xslope_dam.xlsx"), reverse)
    w.doc.results["lem_solution"] = {"app_mode": "lem"}
    w._mode = "lem"
    asked(RunLemDialog, w.run_lem, [fix, fixed])
    if "lem_solution" in w.doc.results:
        fails.append("a fix kept the old result")
    w.doc._dirty = False
    w.close()
    return fails


CHECKS = [
    ("every rule has a place or a reason", test_every_rule),
    ("the place is the one the message means", test_the_place),
    ("the editor opens on the cell", test_the_editor),
    ("the Run dialog after an edit", test_the_run_dialog),
]


def run(only=None):
    """Every failure, for run_tests.py; empty when all pass."""
    try:
        import PySide6                                                 # noqa: F401
    except ImportError:
        print("  (PySide6 is not installed: skipped)")
        return []
    bad = []
    for name, fn in CHECKS:
        if only and only not in name:
            continue
        fails = fn()
        print(f"  {name:<44s} {'ok' if not fails else 'FAIL'}")
        bad += [f"{name}: {f}" for f in fails]
    return bad


def main():
    bad = run(*sys.argv[1:2])         # a word of a check's name runs that one
    for b in bad:
        print("    -", b)
    print("All open-input checks passed." if not bad else f"{len(bad)} failure(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
