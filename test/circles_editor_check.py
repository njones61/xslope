"""Standing checks on the Studio Circles editor -- what it shows, what it saves, and
what its Generate button does with work already in the table.

Three ways this dialog can be wrong, all of them quiet:

  A. A HIDDEN COLUMN. Seven columns beside a preview do not fit, and the one that
     falls off the right edge is R. Nothing errors: the user simply never sees a
     field, and a circle sized by an option they could not read is a circle they
     cannot check. Asserted as a property of the fitted widths -- every column's
     total fits the viewport at the size the dialog OPENS at, with no horizontal
     scroll bar -- so it holds for any font, any style and any row content rather
     than for the one screenshot someone looked at.
  B. A ROUNDED VALUE SAVED. Numbers are shown rounded for reading, which is only
     safe while the stored value survives. A circle whose Option is Intercept comes
     back from apply() with R = 41.23105625617661; if opening the editor and
     pressing OK wrote back the 41.2311 the cell displayed, every open would move
     the model a little, and nothing would report it. The check drives a real
     editor round trip on values that cannot survive six-digit rounding.
  C. A SILENT OVERWRITE. The generator replaces the table's contents. Rows already
     in it are the user's -- typed circles, a set from an earlier press -- and a
     button that discards them without asking is a button nobody can risk pressing.
     The check asserts the question is asked and that each of its three answers does
     what it says, including that Cancel leaves the table exactly as it was.

Also pins what the LEM-1 tutorial teaches word for word: the button's label, that
the generator fills an empty table without asking, and that its summary line -- the
audit the tutorial walks the reader through, dropped candidate included -- is
visible in the dialog afterwards.

Skips cleanly (exit 0) when PySide6 is not installed.
"""
import contextlib
import io
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings                      # noqa: E402

#: The LEM-1 tutorial's model: one material, one profile line, a rigid base at the
#: toe. Its geometry is what the tutorial's Studio path generates a circle from.
LEM01 = os.path.join(_REPO, "docs/lem/files/xslope_simple_embankment.xlsx")
#: A weak-seam model whose non-circular generator runs without asking which zone —
#: the other editor that carries both a preview and a Generate button, and so the
#: one that shows whether the shared generate path reaches past its own dialog.
ACADS = os.path.join(_REPO, "docs/lem/files/xslope_acads_weak_layer.xlsx")

#: A section with two faces, whose generator makes eight circles: more than the
#: table shows at the height the dialog opens at.
DAM = os.path.join(_REPO, "docs/inputs/slope/xslope_dam.xlsx")

#: The button's label, quoted verbatim by the tutorial ("press **Generate starting
#: circles…**"). A rewording here is a tutorial that no longer matches the app.
GENERATE_LABEL = "Generate starting circles…"


def _fail(cond, message):
    return [] if cond else [message]


def _load(path):
    from xslope.fileio import load_slope_data
    with contextlib.redirect_stdout(io.StringIO()):
        return load_slope_data(path)


def _bare_model():
    """The tutorial's model as its geometry steps leave it: no failure surface."""
    d = _load(LEM01)
    d["circles"] = []
    d["circular"] = False
    return d


def _many_circles(n):
    """The same model carrying ``n`` circles — a table taller than any screen, where
    the row-number gutter is wider and the two panes cannot both have what they ask
    for. Both are ways a fit measured on a one-row table stops being a fit."""
    d = _load(LEM01)
    base = dict(d["circles"][0])
    d["circles"] = [dict(base, Xo=float(i), Yo=40.0 + i * 0.123456789)
                    for i in range(n)]
    return d


def _shown(dlg):
    """Show ``dlg`` offscreen and let the layout settle, so widths and heights are
    the ones a user would meet rather than pre-layout hints."""
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance()
    dlg.show()
    for _ in range(8):
        app.processEvents()
    return dlg


def _generate(dlg, answer=None):
    """Press Generate, answering any confirmation with ``answer`` (a QMessageBox
    standard button). Returns the list of confirmations that were raised."""
    from PySide6.QtWidgets import QMessageBox

    raised, real = [], QMessageBox.exec

    def fake(box):
        raised.append((box.text(), box.informativeText(),
                       [b.text() for b in box.buttons()]))
        return QMessageBox.Cancel if answer is None else answer

    QMessageBox.exec = fake
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            dlg._run_generate()
    finally:
        QMessageBox.exec = real
    return raised


# ---------------------------------------------------------------------------
# A. Every column is visible at the size the dialog opens at
# ---------------------------------------------------------------------------

def test_all_columns_visible():
    """No column falls off the right edge of the table the dialog opens with, on
    the smallest desktop on record (the reported 1536x864, with and without a
    taskbar). Side by side with the section (Norm 1039a) the dialog needs about
    920 px across; the offscreen platform's 800x800 default is no desktop anyone
    has, so the fit is measured on the reported one."""
    out = []
    for width, height in ((1536, 864), (1536, 824)):
        out += _on_screen(width, height, "columns")
    return out


def _columns_failures():
    """The column-fit assertions, on whatever screen this process runs on."""
    from studio.editors import CATEGORY_EDITORS

    editor = CATEGORY_EDITORS["circles"]
    out = []
    for label, model in (("with a circle", _load(LEM01)),
                         ("empty", _bare_model()),
                         ("forty circles", _many_circles(40))):
        dlg = _shown(editor.build(model, None))
        table = dlg._editable.table
        header = table.horizontalHeader()
        widths = [header.sectionSize(c) for c in range(table.columnCount())]
        out += _fail(table.columnCount() == len(editor.FIELDS),
                     f"{label}: table shows {table.columnCount()} of "
                     f"{len(editor.FIELDS)} columns")
        out += _fail(sum(widths) <= table.viewport().width(),
                     f"{label}: the columns total {sum(widths)} px in a "
                     f"{table.viewport().width()} px viewport -- "
                     f"{[f.header for f in editor.FIELDS][-1]} is off the edge")
        out += _fail(not table.horizontalScrollBar().isVisible(),
                     f"{label}: the table opens with a horizontal scroll bar")
        out += _fail(all(w > 0 for w in widths),
                     f"{label}: a column opened at zero width: {widths}")
        # Every header label must be legible, not elided to an ellipsis: a section
        # narrower than its own text is a column whose name the user cannot read.
        fm = header.fontMetrics()
        for c, f in enumerate(editor.FIELDS):
            out += _fail(widths[c] >= fm.horizontalAdvance(f.header),
                         f"{label}: column {f.header!r} is narrower than its header")
        dlg.deleteLater()
    return out


def test_preview_is_beside_the_table():
    """The table, its buttons and the search window in a column on the left, the
    section beside them at the dialog's full height (Norm 1039a), with every
    circle's center in view (Norm 1038a)."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QPushButton
    from studio.editors import CATEGORY_EDITORS

    dlg = _shown(CATEGORY_EDITORS["circles"].build(_load(LEM01), None))
    out = _fail(dlg._split.orientation() == Qt.Horizontal,
                "the circles preview is not beside the table")
    col = dlg._split.widget(0).geometry()
    preview_rect = dlg._preview.geometry()
    out += _fail(preview_rect.left() >= col.right(),
                 "the preview does not start right of the table's column")
    for widget, name in ((dlg._editable, "the table"), (dlg.extra, "the search window")):
        right = widget.mapTo(dlg, widget.rect().topRight()).x()
        out += _fail(right <= dlg._preview.mapTo(dlg, dlg._preview.rect().topLeft()).x(),
                     f"{name} reaches under the preview (right edge {right} px)")
    gen = next(b for b in dlg.findChildren(QPushButton)
               if b.text() == GENERATE_LABEL)
    out += _fail(gen.mapTo(dlg, gen.rect().topRight()).x()
                 <= dlg._preview.mapTo(dlg, dlg._preview.rect().topLeft()).x(),
                 "the Generate button is not in the table's column")
    out += _fail(dlg._preview.height() >= 0.9 * dlg._split.height(),
                 f"the preview is {dlg._preview.height()} px tall in a "
                 f"{dlg._split.height()} px split: it does not take the full height")
    # The caption under the preview must be fully inside the pane; a wrapped line
    # cut off along the bottom edge is text that is present and unreadable.
    caption = dlg._preview._caption
    out += _fail(caption is not None and
                 caption.geometry().bottom() <= dlg._preview.rect().bottom(),
                 "the preview caption is clipped by the bottom of its pane")
    # Every center in the view, though centers are drawn as annotations: the
    # preview's own drawer on an axes of the same shape.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from studio.editors import _draw_circles_preview
    model = _load(LEM01)
    rows = [dict(c) for c in model["circles"]]
    fig, ax = plt.subplots(figsize=(8, 6))
    _draw_circles_preview(ax, rows, -1, model, None)
    fig.canvas.draw()
    y0, y1 = ax.get_ylim()
    x0, x1 = ax.get_xlim()
    plt.close(fig)
    centers = [(r["Xo"], r["Yo"]) for r in rows]
    out += _fail(bool(centers) and all(x0 <= x <= x1 and y0 <= y <= y1
                                       for x, y in centers),
                 f"a circle center is outside the view {x0:g}..{x1:g}, "
                 f"{y0:g}..{y1:g}: {centers}")
    dlg.deleteLater()

    # Forty circles: the table is the pane with a scroll bar; the preview beside it
    # keeps its width and its height.
    dlg = _shown(CATEGORY_EDITORS["circles"].build(_many_circles(40), None))
    given = dlg._split.sizes()[1]
    out += _fail(given >= dlg._preview.minimumWidth()
                 and dlg._preview.height() >= dlg._preview.minimumHeight(),
                 f"forty circles left the preview {given} px wide, "
                 f"{dlg._preview.height()} px tall")
    out += _fail(dlg._editable.table.verticalScrollBar().isVisible(),
                 "forty circles did not put a scroll bar on the table, so the rows "
                 "beyond the pane cannot be reached")
    dlg.deleteLater()
    return out


# ---------------------------------------------------------------------------
# A2. The dialog fits the screen it opens on
# ---------------------------------------------------------------------------

def _screen_failures():
    """The fit assertions, made against whatever screen this process is running on.

    Reported from Windows at 1920x1080 with the display at 125%, which is a 1536x864
    desktop in the pixels a layout counts in (issue #3): the dialog's own MINIMUM
    height came out taller than that, so the window could not be made to fit and
    opened hanging off the top edge. What the user met was the preview's Fit / + / −
    row, with the table and the Add row / Remove selected buttons above the screen,
    no way to drag the window shorter and no scroll bar to reach them.

    Asserted as a property of the layout, not of one screen: whatever screen this
    runs on, the dialog opens inside it, can be shrunk to it, and keeps every row of
    itself inside its own visible rect. The parent process re-runs this on a 1536x864
    screen, the reported one (:func:`test_fits_the_reported_screen`)."""
    from PySide6.QtWidgets import QApplication, QPushButton
    from studio.editors import CATEGORY_EDITORS

    avail = QApplication.primaryScreen().availableGeometry()
    editor = CATEGORY_EDITORS["circles"]
    out = []
    for label, model in (("with a circle", _load(LEM01)),
                         ("empty", _bare_model()),
                         ("forty circles", _many_circles(40))):
        where = f"{label} on a {avail.width()}x{avail.height()} screen"
        dlg = _shown(editor.build(model, None))
        out += _fail(dlg.height() <= avail.height(),
                     f"{where}: the dialog opened {dlg.height()} px tall, past the "
                     f"{avail.height()} px the screen has — its top edge is off the "
                     f"desktop and the table with it")
        out += _fail(dlg.width() <= avail.width(),
                     f"{where}: the dialog opened {dlg.width()} px wide against "
                     f"{avail.width()} px of screen")
        floor = dlg.minimumSizeHint().height()
        out += _fail(floor <= avail.height(),
                     f"{where}: the dialog cannot be resized below {floor} px on a "
                     f"{avail.height()} px screen, so the user cannot drag it into "
                     f"view")
        # Every row of the dialog inside the dialog: the table pane and the two
        # buttons under it are the ones the report says went missing.
        for widget, name in ((dlg._editable, "the table pane"),
                             (dlg._preview, "the preview")):
            top = widget.mapTo(dlg, widget.rect().topLeft())
            bottom = widget.mapTo(dlg, widget.rect().bottomRight())
            out += _fail(top.y() >= 0 and bottom.y() <= dlg.height(),
                         f"{where}: {name} runs {top.y()}..{bottom.y()} px in a "
                         f"{dlg.height()} px dialog")
        for button in dlg.findChildren(QPushButton):
            if button.text() not in ("Add circle", "Remove circle"):
                continue
            top = button.mapTo(dlg, button.rect().topLeft())
            bottom = button.mapTo(dlg, button.rect().bottomRight())
            out += _fail(top.y() >= 0 and bottom.y() <= dlg.height()
                         and button.isVisible(),
                         f"{where}: the {button.text()!r} button sits at "
                         f"{top.y()}..{bottom.y()} px in a {dlg.height()} px dialog")
        # Draggable shorter, and it really goes: a dialog pinned at one height is the
        # dialog in the report.
        dlg.resize(dlg.width(), max(floor, avail.height() - 120))
        _settle()
        out += _fail(dlg.height() <= max(floor, avail.height() - 120),
                     f"{where}: dragging the dialog shorter left it {dlg.height()} px")
        dlg.deleteLater()

    # And after Generate, which adds a summary strip to a dialog already as tall as
    # the screen lets it be. The room for it comes out of the panes; if it comes out
    # of nothing, the splitter keeps a minimum the dialog cannot pay for and its
    # preview spills over the strip below -- the caption reading through the Generate
    # button, present and unreadable.
    where = f"after Generate on a {avail.width()}x{avail.height()} screen"
    dlg = _shown(editor.build(_bare_model(), None))
    _generate(dlg)
    _settle()
    out += _fail(dlg.height() <= avail.height(),
                 f"{where}: the dialog grew to {dlg.height()} px on a "
                 f"{avail.height()} px screen")
    caption = dlg._preview._caption
    out += _fail(caption is not None
                 and caption.geometry().bottom() <= dlg._preview.rect().bottom(),
                 f"{where}: the preview caption is clipped by the bottom of its pane")
    from PySide6.QtCore import QPoint, QRect
    pane = QRect(dlg._preview.mapTo(dlg, QPoint(0, 0)), dlg._preview.size())
    for button in dlg.findChildren(QPushButton):
        if not button.text().startswith("Generate"):
            continue
        r = QRect(button.mapTo(dlg, QPoint(0, 0)), button.size())
        out += _fail(not r.intersects(pane),
                     f"{where}: the {button.text()!r} button ({r.x()},{r.y()} "
                     f"{r.width()}x{r.height()}) lies over the preview pane "
                     f"({pane.x()},{pane.y()} {pane.width()}x{pane.height()}), "
                     f"and what is underneath is the caption")
    out += _fail(dlg.generate_summary.isVisible(),
                 f"{where}: the generator's summary line is not visible")
    dlg.deleteLater()
    return out


def test_fits_the_screen():
    """The dialog fits the screen the checks are running on, frame included."""
    from PySide6.QtCore import QRect
    from PySide6.QtWidgets import QApplication
    from studio.editors import CATEGORY_EDITORS

    out = _screen_failures()

    # The title bar and borders are part of what has to fit, and the offscreen
    # platform draws none — so a Windows-sized frame is put on one dialog and the fit
    # made again. Without it the dialog is sized to the whole desktop and the frame
    # pushes it off the bottom.
    avail = QApplication.primaryScreen().availableGeometry()
    frame_h, frame_w = 31, 16
    dlg = _shown(CATEGORY_EDITORS["circles"].build(_load(LEM01), None))
    dlg.frameGeometry = lambda: QRect(0, 0, dlg.width() + frame_w,
                                      dlg.height() + frame_h)
    dlg.showEvent(_show_event())
    _settle()
    out += _fail(dlg.height() + frame_h <= avail.height(),
                 f"with a {frame_h} px title bar the window is "
                 f"{dlg.height() + frame_h} px tall on a {avail.height()} px screen")
    out += _fail(dlg.minimumSizeHint().height() + frame_h <= avail.height(),
                 f"with a {frame_h} px title bar the window cannot be dragged below "
                 f"{dlg.minimumSizeHint().height() + frame_h} px on a "
                 f"{avail.height()} px screen")
    dlg.deleteLater()
    return out


def test_fits_the_reported_screen():
    """The same fit on the reported desktop: 1920x1080 at 125%, a 1536x864 layout.

    A screen size cannot be changed inside a running Qt application, so this leg runs
    in a child process with the offscreen platform configured to that screen. If the
    platform will not take the screen size, the leg reports that rather than passing
    on a screen nobody asked for."""
    out = []
    for width, height in ((1536, 864), (1536, 824)):     # with and without a taskbar
        out += _on_screen(width, height, "fit")
    return out


def _on_screen(width, height, leg):
    """Run the ``leg`` checks (a key of :data:`_LEGS`) in a child process whose
    offscreen screen is ``width`` x ``height``, and return their failures."""
    import json
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        cfg = os.path.join(tmp, "screen.json")
        with open(cfg, "w") as fh:
            json.dump({"screens": [{"name": "reported", "x": 0, "y": 0,
                                    "width": width, "height": height,
                                    "logicalDpi": 96, "logicalBaseDpi": 96,
                                    "dpr": 1}]}, fh)
        env = dict(os.environ,
                   QT_QPA_PLATFORM=f"offscreen:configfile={cfg}",
                   MPLBACKEND="Agg")
        proc = subprocess.run([sys.executable, os.path.abspath(__file__),
                               "--screen-leg", f"{width}x{height}", leg],
                              env=env, capture_output=True, text=True)
    tag = f"{width}x{height}"
    marker = "SCREEN-LEG "
    line = next((l for l in proc.stdout.splitlines() if l.startswith(marker)), None)
    if line is None:
        return [f"the {tag} leg produced no result: "
                f"{proc.stdout[-400:]}{proc.stderr[-400:]}"]
    payload = json.loads(line[len(marker):])
    if payload.get("skipped"):
        return [f"the {tag} leg ran on a {payload['screen']} screen instead — the "
                f"offscreen platform would not take the configured size, so that "
                f"desktop went unchecked"]
    return payload["failures"]


def _show_event():
    from PySide6.QtGui import QShowEvent
    return QShowEvent()


def _settle():
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance()
    for _ in range(4):
        app.processEvents()


# ---------------------------------------------------------------------------
# B. Display rounding never reaches the stored value
# ---------------------------------------------------------------------------

def test_display_rounds_but_stores_the_truth():
    """Cells read as rounded numbers; OK writes back the full-precision ones."""
    import math

    from studio.editors import CATEGORY_EDITORS, Field

    editor = CATEGORY_EDITORS["circles"]
    cols = {f.key: j for j, f in enumerate(editor.FIELDS)}

    # (1) The display. An Intercept circle as CirclesEditor.apply leaves it: R from
    #     the intercept point, Depth from R. Neither survives six digits, and the
    #     raw repr of both is what the editor used to put on screen.
    r = math.hypot(10.0, 40.0)
    sd = _load(LEM01)
    sd["circles"] = [{"Xo": 10.0, "Yo": 40.0, "Option": "Intercept",
                      "Depth": 40.0 - r, "Xi": 0.0, "Yi": 0.0, "R": r}]
    dlg = editor.build(sd, None)
    shown_r = dlg._editable.table.item(0, cols["R"]).text()
    shown_d = dlg._editable.table.item(0, cols["Depth"]).text()
    out = _fail(shown_r == "41.2311",
                f"R is displayed as {shown_r!r}, not rounded for reading")
    out += _fail(shown_d == "-1.23106",
                 f"Depth is displayed as {shown_d!r}, not rounded for reading")
    out += _fail(len(shown_r) < len(repr(r)),
                 f"the displayed R {shown_r!r} is no shorter than repr({r})")
    dlg.deleteLater()

    # (2) The storage. Every value here is carried straight through apply() -- Xo and
    #     Yo are never recomputed, and with Option = Depth it is R that is derived
    #     from Depth rather than the other way round -- so what comes back out is
    #     what the editor decided to save, and every one of them is a number the
    #     display cannot hold.
    exact = {"Xo": 10.123456789012345, "Yo": 40.98765432109876,
             "Depth": 0.12345678901234567}
    sd = _load(LEM01)
    sd["circles"] = [dict(exact, Option="Depth", Xi=0.0, Yi=0.0,
                          R=exact["Yo"] - exact["Depth"])]
    dlg = editor.build(sd, None)
    for key, value in exact.items():
        shown = dlg._editable.table.item(0, cols[key]).text()
        out += _fail(shown != repr(value),
                     f"{key} is displayed as its full repr {shown!r}")
    editor.apply(sd, dlg)
    saved = sd["circles"][0]
    for key, value in exact.items():
        out += _fail(saved[key] == value,
                     f"OK stored {key} = {saved[key]!r}; the model held {value!r} "
                     f"and nothing in this dialog was edited")
    dlg.deleteLater()

    # (3) Notation follows magnitude, not the digit budget. A plain %g reaches for an
    #     exponent the moment a value needs more digits than it is allowed, which
    #     rewrites an engineering input as physics notation: a Young's modulus of
    #     2088500 becomes 2.0885e+06. 101 of the 312 corpus models carry at least one
    #     value that does this. Written out in full where a person would write it out,
    #     with an exponent only where a person would use one.
    from studio.editors import _display_number
    for value, want in ((2088500.0, "2088500"),        # E, the case that regressed
                        (518400000.0, "518400000"),
                        (999999999.0, "999999999"),
                        (-2088500.0, "-2088500"),
                        (0.0001, "0.0001"),
                        (125.0, "125"),
                        (62.4, "62.4"),
                        (0.0, "0"),
                        (4176000000.0, "4.176e+09"),   # past where full is readable
                        (7e-05, "7e-05")):             # and below where it is
        got = _display_number(value)
        out += _fail(got == want,
                     f"{value!r} displays as {got!r}, want {want!r}")
        out += _fail(Field("k", "K").read_text(got, value) == value,
                     f"{value!r} does not survive its own display text {got!r}")

    # (4) A real edit still wins: typing over a cell replaces the stored value.
    sd2 = _load(LEM01)
    sd2["circles"] = [{"Xo": 10.0, "Yo": 40.0, "Option": "Radius",
                       "Depth": 40.0 - r, "Xi": 0.0, "Yi": 0.0, "R": r}]
    dlg2 = editor.build(sd2, None)
    dlg2._editable.table.item(0, cols["R"]).setText("38.5")
    editor.apply(sd2, dlg2)
    out += _fail(sd2["circles"][0]["R"] == 38.5,
                 f"a typed R came back as {sd2['circles'][0]['R']!r}, not 38.5")
    dlg2.deleteLater()
    return out


# ---------------------------------------------------------------------------
# C. The Generate button
# ---------------------------------------------------------------------------

def test_generate_exists_and_is_labelled():
    """The button is there, is live on a model with geometry, and says what the
    tutorial says it says."""
    from studio.editors import CATEGORY_EDITORS

    dlg = CATEGORY_EDITORS["circles"].build(_bare_model(), None)
    button = getattr(dlg, "generate_button", None)
    if button is None:
        return ["the circles editor has no Generate button"]
    out = _fail(button.text() == GENERATE_LABEL,
                f"the button reads {button.text()!r}, not {GENERATE_LABEL!r} -- the "
                f"label the LEM-1 tutorial tells the reader to press")
    out += _fail(button.isEnabled(),
                 "the button is dimmed on a model whose geometry yields circles")
    out += _fail(bool(button.toolTip()),
                 "the live button carries no tooltip saying what it will build")
    dlg.deleteLater()
    return out


def test_generate_dims_without_geometry():
    """No geometry, no circles: the button dims and its tooltip says why."""
    from studio.editors import CATEGORY_EDITORS

    sd = _bare_model()
    sd["profile_lines"] = []
    sd["polygons"] = []
    sd["ground_surface"] = None
    dlg = CATEGORY_EDITORS["circles"].build(sd, None)
    out = _fail(not dlg.generate_button.isEnabled(),
                "the button is live on a model with no geometry at all")
    tip = dlg.generate_button.toolTip()
    out += _fail(len(tip) > 20,
                 f"the dimmed button's tooltip does not say why: {tip!r}")
    dlg.deleteLater()
    return out


def test_generate_fills_an_empty_table_without_asking():
    """The tutorial's own flow: an empty table, one press, rows and a summary.

    Nothing is at risk when the table is empty, so nothing is asked -- a confirmation
    here would be a dialog raised over a decision the user cannot get wrong. What
    the press must leave behind is the generator's summary, in the dialog: it is
    what the reader audits the row against.
    """
    from studio.editors import CATEGORY_EDITORS

    dlg = CATEGORY_EDITORS["circles"].build(_bare_model(), None)
    raised = _generate(dlg)
    out = _fail(not raised,
                f"pressing Generate on an EMPTY table asked {len(raised)} question(s)")
    rows = dlg.result_rows()
    out += _fail(bool(rows), "pressing Generate left the table empty")
    out += _fail(all(r.get("Option") == "Depth" for r in rows),
                 "a generated circle arrived without Option = Depth, so its stored "
                 "R and Depth disagree with the option that sizes it")
    out += _fail(all(isinstance(r.get("R"), float) and r["R"] > 0 for r in rows),
                 f"a generated circle has no positive radius: {rows}")

    summary = dlg.generate_summary
    out += _fail(summary.isVisibleTo(dlg), "the generator's summary is not shown")
    text = summary.text()
    out += _fail("circle" in text,
                 f"the summary does not say what was made: {text!r}")
    out += _fail("daylighting" in text,
                 f"the summary drops the candidate the generator rejected, which is "
                 f"the half of the audit that says what was NOT built: {text!r}")
    out += _fail(len(dlg._editable.result_rows()) == len(rows),
                 "the rows the summary describes are not the rows in the table")

    # What lands in the table is what the model gets on OK.
    sd = _bare_model()
    dlg2 = CATEGORY_EDITORS["circles"].build(sd, None)
    _generate(dlg2)
    proposed = dlg2.result_rows()
    CATEGORY_EDITORS["circles"].apply(sd, dlg2)
    out += _fail(len(sd["circles"]) == len(proposed) and sd["circular"],
                 "OK did not write the generated circles into the model")
    dlg.deleteLater()
    dlg2.deleteLater()
    return out


def test_generate_asks_before_touching_existing_rows():
    """With rows in the table the button asks, and each answer does what it says."""
    from PySide6.QtWidgets import QMessageBox
    from studio.editors import CATEGORY_EDITORS

    editor = CATEGORY_EDITORS["circles"]
    out = []

    # -- Cancel: the table is left exactly as it was. This is the mutation that
    #    matters -- an implementation that replaced the rows and asked nothing (or
    #    asked and ignored the answer) fails here and nowhere else.
    dlg = editor.build(_load(LEM01), None)
    before = dlg.result_rows()
    raised = _generate(dlg, QMessageBox.Cancel)
    out += _fail(len(raised) == 1,
                 f"pressing Generate over {len(before)} existing row(s) raised "
                 f"{len(raised)} confirmations; it must ask before touching them")
    if raised:
        text, informative, buttons = raised[0]
        out += _fail("Replace" in buttons,
                     f"the question offers no Replace: {buttons}")
        out += _fail("Append" in buttons,
                     f"the question offers no Append: {buttons}")
        out += _fail("Cancel" in buttons,
                     f"the question offers no way out: {buttons}")
        out += _fail(str(len(before)) in text,
                     f"the question does not say how much is at stake: {text!r}")
        out += _fail(bool(informative),
                     "the question does not say what the generator built")
    out += _fail(dlg.result_rows() == before,
                 "answering Cancel changed the table anyway")
    out += _fail(not dlg.generate_summary.isVisibleTo(dlg),
                 "a cancelled generate still reported that it did something")
    dlg.deleteLater()

    # -- Replace: the table holds the generated rows and nothing else.
    dlg = editor.build(_load(LEM01), None)
    _generate(dlg, QMessageBox.Apply)
    replaced = dlg.result_rows()
    out += _fail(len(replaced) == 1,
                 f"Replace left {len(replaced)} rows; the generator builds 1 on this "
                 f"model")
    dlg.deleteLater()

    # -- Append: the existing rows are still there, with the generated ones after.
    dlg = editor.build(_load(LEM01), None)
    before = dlg.result_rows()
    _generate(dlg, QMessageBox.Yes)
    after = dlg.result_rows()
    out += _fail(len(after) == len(before) + len(replaced),
                 f"Append left {len(after)} rows, not {len(before)} + "
                 f"{len(replaced)}")
    out += _fail(after[:len(before)] == before,
                 "Append did not keep the rows that were already in the table")
    out += _fail(dlg.generate_summary.isVisibleTo(dlg)
                 and "Added" in dlg.generate_summary.text(),
                 f"the summary does not say rows were added: "
                 f"{dlg.generate_summary.text()!r}")
    dlg.deleteLater()
    return out


def test_generate_is_the_remedys_generator():
    """The button and the Run LEM remedy call one function, so they cannot disagree.

    Not an import-path assertion: the circles the button puts in the table are
    compared against the circles the preflight remedy writes into the model, on the
    same model, field for field.
    """
    from xslope.preflight import preflight
    from studio.editors import CATEGORY_EDITORS

    sd = _bare_model()
    dlg = CATEGORY_EDITORS["circles"].build(sd, None)
    _generate(dlg)
    from_button = dlg.result_rows()

    with contextlib.redirect_stdout(io.StringIO()):
        report = preflight(_bare_model(), "lem",
                           remedies=["generate_starting_circles"])
    from_remedy = (report.model or {}).get("circles") or []
    out = _fail(bool(report.applied),
                f"the Run LEM preflight applied no circle remedy: {report.applied}")
    out += _fail(len(from_button) == len(from_remedy),
                f"the button built {len(from_button)} circle(s), the Run LEM remedy "
                f"{len(from_remedy)}")
    for i, (a, b) in enumerate(zip(from_button, from_remedy)):
        for key in ("Xo", "Yo", "Depth", "R"):
            out += _fail(abs(float(a[key]) - float(b[key])) < 1e-12,
                         f"circle {i} {key}: button {a[key]!r} vs remedy {b[key]!r}")
    dlg.deleteLater()
    return out


def _keep_size_failures():
    """Generate does not resize the window. The table pane keeps its height and the
    circles past what it shows are reached with its scroll bar; the summary's room
    comes out of the preview, whose caption stays whole."""
    from PySide6.QtWidgets import QApplication, QMessageBox
    from studio.editors import CATEGORY_EDITORS

    dlg = _shown(CATEGORY_EDITORS["circles"].build(_load(DAM), None))
    height, pane = dlg.height(), dlg._split.sizes()[0]
    avail = QApplication.primaryScreen().availableGeometry().height()
    if height >= avail - 100:
        return [f"the dialog opened {height} px tall on a {avail} px screen, with no "
                f"room to grow, so this check cannot tell whether Generate grows it"]
    _generate(dlg, QMessageBox.Apply)
    _settle()
    table = dlg._editable.table
    out = _fail(dlg.height() == height,
                f"Generate resized the window from {height} to {dlg.height()} px tall")
    out += _fail(dlg._split.sizes()[0] == pane,
                 f"Generate moved the table pane from {pane} to "
                 f"{dlg._split.sizes()[0]} px")
    # Every generated circle is reached: in view, or by the table's scroll bar.
    rows_h = table.verticalHeader().length()
    out += _fail(table.rowCount() > 2 and (rows_h <= table.viewport().height()
                                           or table.verticalScrollBar().maximum() > 0),
                 f"the {table.rowCount()} generated circles run {rows_h} px in a "
                 f"{table.viewport().height()} px table with no scroll bar")
    caption = dlg._preview._caption
    out += _fail(caption is not None
                 and caption.geometry().bottom() <= dlg._preview.rect().bottom(),
                 "after Generate the preview caption is clipped by its pane")
    out += _fail(dlg.generate_summary.isVisible(),
                 "the generator's summary line is not visible")
    dlg.deleteLater()
    return out


def test_generate_keeps_the_window_size():
    """:func:`_keep_size_failures` on a desktop tall enough for the dialog to grow,
    2560x1440, so a window that grew would be seen to."""
    return _on_screen(2560, 1440, "keep")


def test_generate_leaves_the_other_editors_alone():
    """The shared Generate path must not re-lay-out a dialog it did not size.

    The column fit is for a dialog whose whole width was measured to fit its columns.
    Applying it to a side-by-side editor takes its columns off Interactive — the user
    silently loses the ability to drag a column width — and buys nothing, because that
    dialog's width was never the columns' to claim. The non-circular editor is the
    one that passes both a preview and a generator, so it is the one that has to be
    checked, on a model whose generator really runs.
    """
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QHeaderView, QMessageBox
    from studio.editors import CATEGORY_EDITORS

    editor = CATEGORY_EDITORS["non_circ"]
    dlg = _shown(editor.build(_load(ACADS), None))
    if getattr(dlg, "generate_button", None) is None:
        return ["the non-circular editor has no Generate button to press"]
    table = dlg._editable.table
    header = table.horizontalHeader()
    before = {"mode": header.sectionResizeMode(0),
              "min": header.minimumSectionSize(),
              "sections": [header.sectionSize(c) for c in range(table.columnCount())],
              "canvas": dlg._preview.canvas.height()}
    out = _fail(before["mode"] == QHeaderView.Interactive,
                "the non-circular editor does not open with draggable columns, so "
                "this check cannot tell whether Generate took them away")
    out += _fail(dlg._split.orientation() == Qt.Horizontal,
                 "the non-circular preview is no longer beside its table")

    raised = _generate(dlg, QMessageBox.Apply)
    out += _fail(bool(raised), "the non-circular generator replaced its surface "
                               "without asking, over a table that had one")
    _shown(dlg)

    after_mode = header.sectionResizeMode(0)
    out += _fail(after_mode == QHeaderView.Interactive,
                 "pressing Generate switched the non-circular editor's columns off "
                 "Interactive; the user can no longer drag a column width")
    out += _fail(header.minimumSectionSize() == before["min"],
                 f"Generate raised the minimum section size from {before['min']} to "
                 f"{header.minimumSectionSize()} in a dialog it did not size")
    out += _fail([header.sectionSize(c) for c in range(table.columnCount())]
                 == before["sections"],
                 f"Generate resized the columns from {before['sections']} to "
                 f"{[header.sectionSize(c) for c in range(table.columnCount())]}")

    # And the summary must not take its room out of the preview: the dialog grows to
    # hold it. (Bigger is fine — the splitter gives the preview a share of the extra.)
    out += _fail(dlg._preview.canvas.height() >= before["canvas"],
                 f"the generator's summary shrank the preview canvas from "
                 f"{before['canvas']} to {dlg._preview.canvas.height()} px; the "
                 f"dialog has to grow for a strip that was not there before")
    out += _fail(dlg.generate_summary.isVisibleTo(dlg),
                 "the non-circular generator reported nothing in the dialog")
    dlg.deleteLater()
    return out


# ---------------------------------------------------------------------------
# D. The search window
#
# The circles sheet carries ten optional limits confining an automated search
# (J8:K17). Three ways editing them here can be wrong, all of them quiet:
#
#   * A LIMIT INVENTED. A blank cell means "not applied", and the loader leaves a
#     blank block with no ``search_window`` key at all. An editor that wrote ten
#     zeros — or ten Nones — would hand the search a window nobody entered.
#   * A LIMIT LOST ON SAVE. The window is written back to K8:K17 by the writer, and
#     a value the editor stores but the file cannot carry is a limit the reopened
#     model no longer has.
#   * THE MESH THROWN AWAY. A window says where a SEARCH may run; it is not
#     geometry. An edit to it must drop the solution tabs and keep the mesh, which
#     can take minutes to rebuild.
# ---------------------------------------------------------------------------

#: A model whose circles sheet fills part of the window block — the COMBO-3 dam,
#: which confines its search to the upstream face and sets a minimum slip depth.
WINDOWED = os.path.join(_REPO, "docs/tutorials/files/xslope_earth_dam_fs_time.xlsx")


def test_window_shows_and_round_trips():
    """The group opens on the file's window and OK gives it back unchanged."""
    from studio.editors import CATEGORY_EDITORS

    editor = CATEGORY_EDITORS["circles"]
    model = _load(WINDOWED)
    stored = dict(model.get("search_window") or {})
    if not stored:
        return [f"{os.path.basename(WINDOWED)} declares no search window, so this "
                f"check has nothing to read back"]
    dlg = _shown(editor.build(model, None))
    out = _fail(dlg.extra.result_values() == stored,
                f"the group opened on {dlg.extra.result_values()}, not the file's "
                f"{stored}")
    # Every filled key must be visible in a field of its own, and every blank one
    # must be blank: a limit the user cannot see is a limit they cannot check.
    for key, value in stored.items():
        out += _fail(dlg.extra._edits[key].text().strip() != "",
                     f"{key} = {value} is stored but its field is empty")
    for key in dlg.extra._edits:
        if key not in stored:
            out += _fail(dlg.extra._edits[key].text().strip() == "",
                         f"{key} is unset in the file but its field is filled")
    editor.apply(model, dlg)
    out += _fail(model.get("search_window") == stored,
                 f"OK on an untouched group changed the window to "
                 f"{model.get('search_window')}")
    dlg.deleteLater()
    return out


def test_window_writes_only_what_is_filled():
    """A typed limit is stored; an emptied group leaves no key behind."""
    from studio.editors import CATEGORY_EDITORS

    editor = CATEGORY_EDITORS["circles"]
    model = _load(LEM01)
    out = _fail("search_window" not in model,
                f"{os.path.basename(LEM01)} already carries a window, so this check "
                f"cannot tell an added one from the file's")
    dlg = _shown(editor.build(model, None))
    dlg.extra._edits["min_slip_depth"].setText("8")
    editor.apply(model, dlg)
    out += _fail(model.get("search_window") == {"min_slip_depth": 8.0},
                 f"typing one limit stored {model.get('search_window')}, not the one "
                 f"limit that was typed")
    dlg.deleteLater()

    # And back out again: clearing every field removes the key, which is the state
    # the loader produces for a blank block — not a dict of ten Nones.
    dlg = _shown(editor.build(model, None))
    for edit in dlg.extra._edits.values():
        edit.setText("")
    editor.apply(model, dlg)
    out += _fail("search_window" not in model,
                 f"clearing the group left {model.get('search_window')!r} behind")
    dlg.deleteLater()
    return out


def test_window_refuses_a_backwards_range():
    """OK on a range that runs backwards is refused, with the pair named.

    The loader rejects ``min > max`` outright, so a file saved with one does not
    open again. Caught here, the user can still see which pair they typed."""
    from PySide6.QtWidgets import QMessageBox
    from studio.editors import CATEGORY_EDITORS

    dlg = _shown(CATEGORY_EDITORS["circles"].build(_load(LEM01), None))
    dlg.extra._edits["entry_x_min"].setText("40")
    dlg.extra._edits["entry_x_max"].setText("10")
    out = _fail("entry_x_min" in dlg.extra.validate(),
                f"a backwards entry range validated as {dlg.extra.validate()!r}")

    warned, real = [], QMessageBox.warning
    QMessageBox.warning = lambda *a, **k: warned.append(a[-1] if a else "")
    try:
        dlg.accept()
    finally:
        QMessageBox.warning = real
    out += _fail(bool(warned), "OK on a backwards range said nothing")
    out += _fail(dlg.isVisible(), "OK on a backwards range closed the dialog anyway, "
                                  "saving a window the loader will not read back")
    # And the same fields, put right, close it.
    dlg.extra._edits["entry_x_max"].setText("60")
    out += _fail(dlg.extra.validate() == "",
                 f"an increasing range still fails validation: {dlg.extra.validate()!r}")
    dlg.deleteLater()
    return out


def test_window_survives_a_save():
    """A window written to a file comes back the same window."""
    import tempfile
    from xslope.fileio import save_slope_data_to_xlsx
    from studio.editors import CATEGORY_EDITORS

    editor = CATEGORY_EDITORS["circles"]
    model = _load(LEM01)
    dlg = _shown(editor.build(model, None))
    # One of each shape the block carries: both ends of a range, all four corners of
    # the center box, and the two single limits.
    typed = {"entry_x_min": 5.0, "entry_x_max": 25.5, "exit_x_min": 0.0,
             "exit_x_max": 12.0, "center_box_x_min": -5.0, "center_box_x_max": 30.0,
             "center_box_y_min": 20.0, "center_box_y_max": 55.0,
             "max_tangent_depth": -3.25, "min_slip_depth": 2.5}
    for key, value in typed.items():
        dlg.extra._edits[key].setText(repr(value))
    editor.apply(model, dlg)
    dlg.deleteLater()
    out = _fail(model.get("search_window") == typed,
                f"the editor stored {model.get('search_window')}, not {typed}")

    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "window_round_trip.xlsx")
        with contextlib.redirect_stdout(io.StringIO()):
            save_slope_data_to_xlsx(model, path)
        reloaded = _load(path)
    out += _fail(reloaded.get("search_window") == typed,
                 f"the file gave back {reloaded.get('search_window')}, not {typed}")
    return out


def test_window_edit_keeps_the_mesh():
    """A search-window edit drops the solution and keeps the mesh.

    The mesh is rebuilt from the geometry and can take minutes; a limit on where a
    search may run is not geometry, so throwing it away would cost the user a
    rebuild for an input the mesh never saw. The check drives the real edit path —
    the one that decides — rather than restating its rule."""
    from studio.editors import CATEGORY_EDITORS
    from studio.main_window import MainWindow

    out = _fail("search_window" not in MainWindow.MESH_KEYS,
                "search_window is listed as a mesh-affecting input; editing a search "
                "limit would throw away the mesh")

    window = MainWindow()
    editor = CATEGORY_EDITORS["circles"]
    real_build = editor.build
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            window.open_path(LEM01)
        before = MainWindow.mesh_signature(window.doc.slope_data)

        def build(slope_data, parent, **kwargs):
            dlg = real_build(slope_data, parent)
            dlg.extra._edits["min_slip_depth"].setText("8")
            dlg.exec = lambda: 1          # the user pressing OK
            return dlg

        editor.build = build
        cleared = []
        window.invalidate_results = lambda clear_mesh=False: cleared.append(clear_mesh)
        with contextlib.redirect_stdout(io.StringIO()):
            window.edit_category("circles")

        out += _fail(window.doc.slope_data.get("search_window")
                     == {"min_slip_depth": 8.0},
                     f"the edit stored {window.doc.slope_data.get('search_window')}")
        out += _fail(cleared == [False],
                     f"the edit invalidated results with clear_mesh={cleared}; a "
                     f"search window is not geometry and must keep the mesh")
        out += _fail(MainWindow.mesh_signature(window.doc.slope_data) == before,
                     "a search-window edit changed the mesh signature")
        out += _fail(window.doc.dirty, "a search-window edit left the file clean, so "
                                       "closing it would lose the limit")
        out += _fail(window.doc.can_undo(),
                     "a search-window edit put nothing on the undo stack")
        window.doc.undo()
        out += _fail("search_window" not in window.doc.slope_data,
                     f"undo left {window.doc.slope_data.get('search_window')!r} behind")
    finally:
        editor.build = real_build
        window.close()
        window.deleteLater()
    return out


CHECKS = [
    ("every column is visible at the opening size", test_all_columns_visible),
    ("the preview sits beside the table", test_preview_is_beside_the_table),
    ("the dialog fits the screen it opens on", test_fits_the_screen),
    ("it fits the reported 1536x864 desktop", test_fits_the_reported_screen),
    ("generate keeps the window size", test_generate_keeps_the_window_size),
    ("generate leaves other editors' layout alone",
     test_generate_leaves_the_other_editors_alone),
    ("display rounds, storage does not", test_display_rounds_but_stores_the_truth),
    ("generate button exists and is labelled", test_generate_exists_and_is_labelled),
    ("generate dims with no geometry", test_generate_dims_without_geometry),
    ("generate fills an empty table", test_generate_fills_an_empty_table_without_asking),
    ("generate asks before overwriting", test_generate_asks_before_touching_existing_rows),
    ("button and remedy share a generator", test_generate_is_the_remedys_generator),
    ("the search window opens on the file's", test_window_shows_and_round_trips),
    ("the window stores only what is filled", test_window_writes_only_what_is_filled),
    ("a backwards range is refused", test_window_refuses_a_backwards_range),
    ("a window survives a save", test_window_survives_a_save),
    ("a window edit keeps the mesh", test_window_edit_keeps_the_mesh),
]


@studio_settings.isolated
def run():
    """Every check; returns a list of failure strings (empty = pass)."""
    try:
        import PySide6                                    # noqa: F401
    except Exception:
        print("circles editor: PySide6 not installed — skipped.")
        return []
    failures = []
    for name, fn in CHECKS:
        try:
            fs = fn()
        except Exception as exc:
            import traceback
            traceback.print_exc()
            fs = [f"{name} raised: {exc!r}"]
        print(f"  {name:44s} {'ok' if not fs else f'FAIL ({len(fs)})'}")
        failures += fs
    return failures


def main():
    print("circles editor:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll circles editor checks passed.")


def _screen_leg(requested, leg="fit"):
    """Child-process entry point for :func:`_on_screen`: run the ``leg`` assertions
    here and print them on one line the parent can read back."""
    import json

    from PySide6.QtWidgets import QApplication
    geom = QApplication.primaryScreen().availableGeometry()
    got = f"{geom.width()}x{geom.height()}"
    if got != requested:
        payload = {"skipped": True, "screen": got}
    else:
        payload = {"skipped": False, "screen": got,
                   "failures": studio_settings.isolated(_LEGS[leg])()}
    print("SCREEN-LEG " + json.dumps(payload))


#: The checks :func:`_on_screen` can run on a screen of its choosing.
_LEGS = {"fit": _screen_failures, "keep": _keep_size_failures,
         "columns": _columns_failures}


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    try:
        from PySide6.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
    except Exception:
        pass
    if "--screen-leg" in sys.argv:
        _screen_leg(*sys.argv[sys.argv.index("--screen-leg") + 1:][:2])
    else:
        main()
