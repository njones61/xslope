"""Standing check: a run keeps the model it started on (Norm 1221a).

Opening another file while a run was going used to replace the model under it, and
the run's results then landed in the file that was open when it finished; a finite
element run wrote them over that file's saved results on disk. Now whatever would
replace the model opens in a second Studio, and the run finishes where it started.

  A. EVERY WAY OF REPLACING THE MODEL GOES TO A SECOND WINDOW DURING A RUN: Open
     (a recent file, a dropped file and a link all come through it), New, and the
     four imports, for each kind of run. The open model, its unsaved edits included,
     is left as it was, and nothing is asked.
  B. THE FILE THE RUN IS ON IS REFUSED, however its path is spelled.
     A file already sent to a second window is asked about before it goes to another.
     The message that names the second window outlives the run's next progress line.
  C. WITH NO RUN GOING, files open in the same window.
  D. A RUN'S RESULTS NEVER LAND ON ANOTHER MODEL, even where the model was replaced
     under it: nothing shown, and nothing written beside the open file.
  E. THE COMMAND: what each platform is asked to start, read back at the other end,
     and a second window that is on the screen and not exactly over the first.

Skips cleanly (exit 0) when PySide6 is not installed.
"""
import contextlib
import glob
import hashlib
import io
import os
import shutil
import sys
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings

FIRST = os.path.join(_REPO, "docs", "inputs", "slope", "xslope_dam.xlsx")
IMPORTS = {"import_dxf_dialog": "--import-dxf", "import_gsz_dialog": "--import-geostudio",
           "import_slide2_dialog": "--import-slide2", "import_rs2_dialog": "--import-rs2"}
RUNNERS = ("_runner", "_seep_runner", "_fem_runner", "_sens_runner", "_rel_runner",
           "_report_runner")


def _sums(folder):
    return {p: hashlib.md5(open(p, "rb").read()).hexdigest()
            for p in glob.glob(os.path.join(folder, "*"))}


@studio_settings.isolated
def run():
    try:
        from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox
    except Exception:
        return []
    from studio import app as studio_app
    from studio import second_window, updater
    from studio.main_window import MainWindow

    fails = []

    def expect(ok, what):
        if not ok:
            fails.append(what)

    app = QApplication.instance() or QApplication([])
    boxes, started, chosen = [], [], []
    kept = {(o, n): getattr(o, n) for o, n in (
        (QMessageBox, "information"), (QMessageBox, "warning"), (QMessageBox, "question"),
        (QMessageBox, "critical"), (QFileDialog, "getOpenFileName"),
        (second_window, "start"), (updater, "is_frozen"), (updater, "app_executable"),
        (sys, "platform"))}
    for name in ("information", "warning", "question", "critical"):
        setattr(QMessageBox, name, staticmethod(
            lambda *a, _n=name, **k: (boxes.append((_n, a[2])), QMessageBox.Cancel)[1]))
    QFileDialog.getOpenFileName = staticmethod(
        lambda *a, **k: (chosen.append(a[1]), ("", ""))[1])
    second_window.start = lambda *a: started.append(a)

    folder = tempfile.mkdtemp(prefix="second_window_")
    win = None
    try:
        one, two = os.path.join(folder, "one.xlsx"), os.path.join(folder, "two.xlsx")
        shutil.copy(FIRST, one)
        shutil.copy(FIRST, two)
        win = MainWindow()
        win.open_path(one)

        # A. during each kind of run
        win.doc.begin_edit("edit")
        win.doc.slope_data["gamma_water"] = 99.0
        win.doc.commit_edit()
        model = win.doc.slope_data
        ways = [(lambda: win.open_path(two), two), (win.new_project, "--new")]
        ways += [(getattr(win, method), flag) for method, flag in IMPORTS.items()]
        for kind in RUNNERS + ("_mesh_busy",):
            setattr(win, kind, True if kind == "_mesh_busy" else object())
            win._second_windows.clear()
            for way, asked in ways:
                started.clear()
                way()
                expect([a[0] for a in started] == [asked],
                       f"A: during {kind}, {asked} started {started}")
            setattr(win, kind, False if kind == "_mesh_busy" else None)
        expect(win.doc.slope_data is model and win.doc.path == one and win.doc.dirty,
               "A: the model with the run going was replaced")
        expect(not boxes and not chosen, f"A: something was asked: {boxes} {chosen}")

        # B. the file the run is on
        started.clear()
        win._runner = object()
        for spelled in (one, os.path.join(folder, ".", "one.xlsx")):
            boxes.clear()
            win.open_path(spelled)
            expect(not started and len(boxes) == 1 and "already open" in boxes[0][1],
                   f"B: {spelled} during its own run: started {started}, said {boxes}")
        # A file already in a second window: Cancel, the default, opens no other.
        for answer, opened in ((QMessageBox.Cancel, 1), (QMessageBox.Open, 2)):
            boxes.clear()
            started.clear()
            win._second_windows.clear()
            asking = QMessageBox.question
            QMessageBox.question = staticmethod(
                lambda *a, _r=answer, **k: (boxes.append(("question", a[2])), _r)[1])
            win.open_path(two)
            win.open_path(os.path.join(folder, ".", "two.xlsx"))
            QMessageBox.question = asking
            expect(len(started) == opened and len(boxes) == 1 and "second window" in boxes[0][1],
                   f"B: two.xlsx twice, answered {answer}: started {started}, said {boxes}")
        said = win.statusBar().currentMessage()
        win._on_run_progress(1, 10, "Trial F=1.2")
        expect("second window" in said and win.statusBar().currentMessage() == said,
               f"B: progress replaced {said!r} at once")
        win._hold_message_until = 0.0
        win._on_run_progress(2, 10, "Trial F=1.2")
        expect("Trial F=1.2" in win.statusBar().currentMessage(), "B: progress never came back")
        # A copy that cannot be started is said so.
        boxes.clear()
        win._second_windows.clear()

        def refuse(*_a):
            raise OSError("no")
        second_window.start, keep = refuse, second_window.start
        with contextlib.redirect_stderr(io.StringIO()):     # the traceback it logs
            win.open_path(two)
        expect(len(boxes) == 1 and boxes[0][0] == "warning" and win.doc.path == one,
               f"B: a second window that could not start: {boxes}")
        second_window.start = keep
        win._runner = None

        # C. no run going
        win.doc.load(one)
        started.clear()
        win.open_path(two)
        expect(win.doc.path == two and not started, "C: with no run, the file did not open here")

        # D. results of a run whose model was replaced under it
        class Runner:
            loaded_id = win._loaded_id
        win.doc.load(one)
        before = _sums(folder)
        for kind, landed in (("_runner", win._on_lem_succeeded),
                             ("_seep_runner", win._on_seep_succeeded),
                             ("_fem_runner", win._on_fem_succeeded),
                             ("_rel_runner", win._on_rel_succeeded),
                             ("_sens_runner", win._on_sens_succeeded)):
            setattr(win, kind, Runner())
            try:
                landed({"options": {}})
            except Exception as exc:
                fails.append(f"D: {kind} results were used on another model ({exc!r})")
            setattr(win, kind, None)
        mesh = win.doc.slope_data.get("mesh")
        win._mesh_busy, win._mesh_loaded_id = True, Runner.loaded_id
        from studio.runners import suspend_cycle_gc
        suspend_cycle_gc()              # what build_mesh takes and _mesh_done returns
        win._on_mesh_succeeded({"nodes": [], "elements": []})
        expect(win.doc.slope_data.get("mesh") is mesh and not win._mesh_busy,
               "D: a mesh built for another model was put on this one")
        expect(not win.doc.results, f"D: results landed: {list(win.doc.results)}")
        expect(_sums(folder) == before, "D: files beside the open model changed")

        # E. the command, both ends
        path = "/a b/my model.xlsx"
        expect(second_window.command(path, (3, -4))
               == [sys.executable, "-m", "studio.app", path, "--at=3,-4"], "E: from source")
        updater.is_frozen = lambda: True
        updater.app_executable = lambda: "/Applications/XSLOPE Studio.app/Contents/MacOS/XSLOPE Studio"
        sys.platform = "darwin"
        expect(second_window.command(path) == [
            "/usr/bin/open", "-n", "-a", "/Applications/XSLOPE Studio.app", "--args", path],
            f"E: the Mac app: {second_window.command(path)}")
        sys.platform = "win32"
        updater.app_executable = lambda: r"C:\XSLOPE Studio\XSLOPE Studio.exe"
        expect(second_window.command("--new", (1, 2))
               == [r"C:\XSLOPE Studio\XSLOPE Studio.exe", "--new", "--at=1,2"], "E: Windows")
        sys.platform = kept[(sys, "platform")]
        updater.is_frozen = kept[(updater, "is_frozen")]
        expect(second_window.read([path, "--at=3,-4"]) == ([path], (3, -4))
               and second_window.read([path, "--at=x"]) == ([path], None), "E: read back")
        for method, flag in IMPORTS.items():
            expect(second_window.ACTIONS.get(flag) == method, f"E: {flag} is not {method}")

        # the launch itself: an import opens its file chooser over a blank project
        seen = {}

        class Window(MainWindow):
            def __init__(self):
                super().__init__()
                seen["win"] = self

        class NoLoop:
            """The application, with the event loop left out."""
            def __getattr__(self, name):
                return getattr(app, name)

            def exec(self):
                app.processEvents()
                return 0

        class Apps:
            instance = staticmethod(NoLoop)
        swaps = {(studio_app, "MainWindow"): Window, (studio_app, "QApplication"): Apps}
        held = {k: getattr(*k) for k in swaps}
        quiet = os.environ.get("XSLOPE_NO_UPDATE_CHECK")
        os.environ["XSLOPE_NO_UPDATE_CHECK"] = "1"
        try:
            for (o, n), v in swaps.items():
                setattr(o, n, v)
            chosen.clear()
            studio_app.main(["studio", "--import-rs2", "--at=100000,-50"])
        finally:
            for (o, n), v in held.items():
                setattr(o, n, v)
            if quiet is None:
                del os.environ["XSLOPE_NO_UPDATE_CHECK"]
            else:
                os.environ["XSLOPE_NO_UPDATE_CHECK"] = quiet
        other = seen["win"]
        area = app.primaryScreen().availableGeometry()
        expect(chosen == ["Import RS2"], f"E: --import-rs2 asked for {chosen}")
        expect(other.doc.is_open and other.doc.path is None, "E: no blank project behind it")
        expect("second window" in other.statusBar().currentMessage(),
               f"E: the second window says {other.statusBar().currentMessage()!r}")
        expect(other.y() >= area.top() and other.x() >= area.left(),
               f"E: the second window is off the screen at {other.pos()}")
        other.stop_threads()
        other.deleteLater()
    finally:
        for (o, n), v in kept.items():
            setattr(o, n, v)
        if win is not None:
            win.stop_threads()
            win.deleteLater()
        shutil.rmtree(folder, ignore_errors=True)
    return fails


if __name__ == "__main__":
    problems = run()
    print("\n".join(problems) or "second window: ok")
    raise SystemExit(bool(problems))
