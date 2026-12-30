"""Starting a second copy of Studio.

A run belongs to the model it started on, so while one is going the open model is
not replaced: what would replace it opens in a second Studio, and the run finishes
in the first (Norm 1221a). Each Studio is a process of its own, as two launches from
the Start menu are.

The second copy gets the file to open, or one of :data:`ACTIONS`, the File menu's
other ways of replacing the model, and where to put its window: left to itself it
would land exactly on top of the first, and look like it.
"""

import os
import sys

from . import updater

#: What an argument that is not a file asks the new window to do, as the name of the
#: ``MainWindow`` method that does it. ``--new`` leaves the blank project every bare
#: launch comes up on.
ACTIONS = {
    "--new": None,
    "--import-dxf": "import_dxf_dialog",
    "--import-geostudio": "import_gsz_dialog",
    "--import-slide2": "import_slide2_dialog",
    "--import-rs2": "import_rs2_dialog",
}


_AT = "--at="


def command(argument, at=None):
    """The command that starts another Studio on ``argument``, its window's top left
    corner at ``at``, an ``(x, y)`` on the screen."""
    arguments = [str(argument)] + ([f"{_AT}{at[0]},{at[1]}"] if at else [])
    if not updater.is_frozen():
        return [sys.executable, "-m", "studio.app", *arguments]
    exe = updater.app_executable()
    if sys.platform == "darwin":
        # macOS hands a document to the copy already running; ``-n`` starts a new one.
        bundle = os.path.dirname(os.path.dirname(os.path.dirname(exe)))
        return ["/usr/bin/open", "-n", "-a", bundle, "--args", *arguments]
    return [exe, *arguments]


def read(arguments):
    """The other end of :func:`command`: a launch's arguments as ``(rest, at)``."""
    rest, at = [], None
    for arg in arguments:
        if arg.startswith(_AT):
            try:
                x, y = arg[len(_AT):].split(",")
                at = int(x), int(y)
            except ValueError:
                pass
        else:
            rest.append(arg)
    return rest, at


def beside(window):
    """A place for the second window: one title bar down and to the right of
    ``window``, so both can be seen."""
    frame = window.frameGeometry()
    step = window.geometry().top() - frame.top()
    return frame.left() + step, frame.top() + step


def place(window, at):
    """Put ``window`` at ``at``, moved back where that would run it off the screen."""
    from PySide6.QtCore import QPoint
    from PySide6.QtGui import QGuiApplication
    screen = QGuiApplication.screenAt(QPoint(*at)) or QGuiApplication.primaryScreen()
    area = screen.availableGeometry()
    window.move(max(area.left(), min(at[0], area.right() - window.width())),
                max(area.top(), min(at[1], area.bottom() - window.height())))


def environment():
    """The new copy's environment: this one's, minus what would tie it to this one."""
    env = dict(os.environ)
    if updater.is_frozen():
        # A PyInstaller app started by itself otherwise takes itself for a child.
        env["PYINSTALLER_RESET_ENVIRONMENT"] = "1"
    else:
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        env["PYTHONPATH"] = os.pathsep.join(
            [root] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p and p != root])
    return env


def start(argument, at=None):
    """Start another Studio on ``argument``: a file's path, or a key of
    :data:`ACTIONS`, with its window at ``at``. Raises ``OSError`` when it cannot be started."""
    return updater.launch_detached(command(argument, at), env=environment())
