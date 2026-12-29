"""Standing check: the model can be looked at and not changed during a run (Norm 1223a).

Editing an input while a run was going used to leave the run's results showing for
the edited model: a search kept the factor of safety of the old inputs, and a
parametric curve took its first points from the old inputs and the rest from the new.

  A. EVERY INPUT EDITOR OPENS DURING A RUN WITH OK GRAY and a line saying why, on the
     same row, and gets OK back when the run ends with the editor still open. What was
     typed meanwhile is kept, and OK then puts it in the model.
  B. AN EDITOR THE RUN HAS GONE BEHIND (the run put an input of its own in the model)
     keeps OK gray: it would write the old value back.
  C. UNDO AND REDO are off during a run, their history menus with them, and back after.
  D. EVERY KIND OF RUN LOCKS AS IT STARTS: read off the real start of a search, and off
     every runner's start in the source.
  E. THE ASSISTANT can read the model during a run and cannot change it, by an edit, a
     replaced model, or a mesh; the run's answer is the one for its own inputs.

Skips cleanly (exit 0) when PySide6 is not installed.
"""
import contextlib
import inspect
import io
import os
import re
import shutil
import sys
import tempfile
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings

MODEL = os.path.join(_REPO, "docs", "lem", "files", "xslope_simple_embankment.xlsx")


@studio_settings.isolated
def run():
    try:
        from PySide6.QtCore import QTimer
        from PySide6.QtWidgets import QApplication, QDialogButtonBox
    except Exception:
        return []
    from studio import main_window
    from studio.ai.assistant import RUN_GOING_REFUSED
    from studio.editors import CATEGORY_EDITORS, RunLock

    fails = []

    def expect(ok, what):
        if not ok:
            fails.append(what)

    app = QApplication.instance() or QApplication([])
    folder = tempfile.mkdtemp(prefix="run_lock_")
    path = os.path.join(folder, "model.xlsx")
    shutil.copy(MODEL, path)
    win = main_window.MainWindow()

    def going(on):
        win._runner = object() if on else None
        win._update_run_actions()

    def in_editor(category, look):
        """Open ``category``'s editor and call ``look(dialog, ok, note)`` in it."""
        raised = []

        def visit():
            dlg = app.activeModalWidget()
            try:
                boxes = [b for b in dlg.findChildren(QDialogButtonBox)
                         if b.button(QDialogButtonBox.Ok) is not None]
                expect(len(boxes) == 1, f"{category}: {len(boxes)} OK buttons")
                look(dlg, boxes[0].button(QDialogButtonBox.Ok), win._editor_lock.note)
            except Exception as exc:
                raised.append(exc)
            finally:
                if dlg.isVisible():
                    dlg.reject()
        QTimer.singleShot(0, visit)
        win.edit_category(category)
        if raised:
            fails.append(f"{category}: {raised[0]!r}")

    try:
        win.open_path(path)

        # A. every editor
        for category in CATEGORY_EDITORS:
            def look(dlg, ok, note):
                expect(ok.isEnabled() and not note.isVisible(), f"A: {category} with no run")
                going(True)
                app.processEvents()
                expect(not ok.isEnabled() and note.isVisible() and note.text() == RunLock.GOING,
                       f"A: {category} during a run: OK {ok.isEnabled()}, {note.text()!r}")
                rows = [w.mapTo(dlg, w.rect().center()).y() for w in (ok, note)]
                expect(abs(rows[0] - rows[1]) <= 2, f"A: {category}: the note is not beside OK")
                going(False)
                expect(ok.isEnabled() and not note.isVisible(), f"A: {category} after the run")
            in_editor(category, look)

        def type_and_wait(dlg, ok, _note):
            going(True)
            dlg._edits["tcrack_depth"].setText("3.5")
            ok.click()
            expect(dlg.isVisible(), "A: OK closed an editor during a run")
            going(False)
            ok.click()
        in_editor("global", type_and_wait)
        expect(win.doc.slope_data["tcrack_depth"] == 3.5, "A: the value typed was lost")

        # C. undo and redo
        expect(win.act_undo.isEnabled(), "C: nothing to undo")
        going(True)
        win._render()
        expect(not win.act_undo.isEnabled() and not win.undo_btn.isEnabled(),
               "C: Undo during a run")
        going(False)
        win.act_undo.trigger()
        expect(win.act_redo.isEnabled() and not win.doc.slope_data["tcrack_depth"],
               "C: Undo after the run")
        going(True)
        expect(not win.act_redo.isEnabled() and not win.redo_btn.isEnabled(),
               "C: Redo during a run")
        going(False)
        expect(win.act_redo.isEnabled(), "C: Redo after the run")

        # B. an input of the run's own
        def outrun(dlg, ok, note):
            going(True)
            win._run_inputs = {"k0": 0.7}
            win._keep_run_inputs()
            going(False)
            expect(not ok.isEnabled() and note.text() == RunLock.CHANGED,
                   f"B: OK {ok.isEnabled()}, {note.text()!r}")
        in_editor("circles", outrun)

        # D. every start, in the source
        source = inspect.getsource(main_window)
        starts = [m.start() for m in re.finditer(r"self\.(_\w*runner)\.start\(\)", source)
                  if m.group(1) != "_update_dl_runner"]
        expect(len(starts) == 7, f"D: {len(starts)} run starts")
        for at in starts:
            expect("self._update_run_actions()" in source[at - 160:at],
                   f"D: a run starts without locking: …{source[at - 80:at + 40]}")

        # D, E. a real search
        win.doc.load(path)
        true = win.doc.slope_data
        kernel_log = io.StringIO()

        def assistant(code):
            with contextlib.redirect_stdout(kernel_log):
                return win.assistant._run_python(code)
        win._start_lem({"method": "spencer", "analysis": "auto_search", "model_inputs": {}})
        expect(win._run_going() and not win.act_reliability.isEnabled()
               and not win.act_report.isEnabled(), "D: a search started without locking")
        out, _files, error, _checks, _warn = assistant(
            "print('gamma', slope_data['materials'][0]['gamma'])")
        expect("gamma 125" in out and not error, f"E: reading gave {out!r} {error!r}")
        for code in ("slope_data['materials'][0]['gamma'] = 200.0",
                     "slope_data['materials'] = []",
                     "slope_data['mesh'] = {'nodes': [], 'elements': []}",
                     "slope_data['tcrack_surface_x'] = 1"):
            error = assistant(code)[2]
            expect(error == RUN_GOING_REFUSED, f"E: {code}: {error!r}")
        expect(win._run_going(), "E: the search was over before the snippets ran")
        expect(win.doc.slope_data is true and true["materials"][0]["gamma"] == 125.0
               and true.get("mesh") is None and not win.doc.dirty, "E: the model changed")
        until = time.time() + 60
        while win._run_going() and time.time() < until:
            app.processEvents()
            time.sleep(0.01)
        result = win.doc.results.get("lem_solution") or {}
        from xslope.fileio import load_slope_data
        from xslope.search import run_lem_analysis
        with contextlib.redirect_stdout(io.StringIO()):
            alone = run_lem_analysis(load_slope_data(path), "spencer", analysis="auto_search")
        fs, want = (result.get("results") or {}).get("FS"), alone["results"]["FS"]
        expect(fs is not None and abs(fs - want) < 1e-12, f"E: FS {fs}, alone {want}")
        error = assistant("slope_data['materials'][0]['gamma'] = 130.0")[2]
        expect(not error and win.doc.slope_data["materials"][0]["gamma"] == 130.0,
               f"E: an edit after the run: {error!r}")
    finally:
        win._runner = None
        win.stop_threads()
        win.deleteLater()
        shutil.rmtree(folder, ignore_errors=True)
    return fails


if __name__ == "__main__":
    problems = run()
    print("\n".join(problems) or "run lock: ok", file=sys.__stdout__)
    raise SystemExit(bool(problems))
