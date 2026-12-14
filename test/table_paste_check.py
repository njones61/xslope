"""Standing checks on the table clipboard shared by every Studio editor -- what a
pasted block fills, what it refuses to fill, and whether the tutorials' own tables
are blocks this table can actually take.

Every editable input in Studio is a table of records over the same widget, and the
numbers in those tables nearly always exist somewhere else first: a worksheet, a
report, one of the tutorial pages, whose tables are laid out column for column as
their destination and which tell the reader to copy a block and paste it rather
than retype it. That sentence is only true while the paste is, so this file checks
both halves of it.

  A. THE MECHANICS. A block anchored at the current cell fills right and down;
     rows GROW to fit it (a table that would not lengthen could only be pasted into
     after the rows had been added by hand, which is most of the typing the paste
     removes -- and all of it when the table starts empty); columns do NOT (the
     columns are the fields the input has, so a wider block is a block from
     somewhere else, and its extra columns are dropped and counted rather than
     shifted onto fields they do not name). Values land the way typed ones do,
     which is what makes a pasted rendering of a stored number keep the stored
     number. A choice column takes any spelling of one of its own entries and
     nothing else. A cell the row's own state holds read-only is left alone. Each
     of those refusals is COUNTED and said out loud, because a paste that quietly
     filled 22 of 24 cells is worse than one that filled none.
  B. THE TUTORIALS' TABLES. Every taught table named below is read out of the page
     itself, pasted into the real editor for that input, and the resulting records
     compared against the published completed model for that tutorial -- to the
     precision the page prints. A page whose table gains a column, loses a column,
     or drifts from the model it builds fails here, on the page, rather than in a
     reader's model. Where a table's headers are the editor's own column names (the
     circles, reinforcement and piles tables), the columns it must carry are read
     off the LIVE editor (``_editor_run``), never written here: a header list kept
     in this file only ever agrees with the page it was copied from. Where the page
     builds the completed model as it stands, its cells are also held to that
     model's own worksheet (``_sheet_cells``), because the loader reads a blank and
     a default the same way and so cannot see a page that prints one for the
     other.
  C. THE GRAYING. A grayed cell promises that nothing reads it. On the mat,
     circles, polygon and reinforce sheets, for every case a row can be in --
     blank switches included -- the template's conditional formatting, every
     Studio view of the same field, and the engine's own reading (probed by
     nudging the value, never looked up) must agree, but for a short list of
     deliberate exceptions (``_GRAYING_EXCEPTIONS``). Each rule must also reach
     every row its switch's dropdown does. The readings are taken in
     test/graying_probe.py.

Skips cleanly (exit 0) when PySide6 is not installed.
"""
import contextlib
import io
import itertools
import os
import re
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

# Every Studio window, editor or dialog this builds reads and writes Studio's
# machine-wide settings store; it gets a scratch one (tools/studio_settings.py).
from tools import studio_settings                      # noqa: E402

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

_TUTORIALS = os.path.join(_REPO, "docs", "tutorials")
_MODELS = os.path.join(_REPO, "docs", "lem", "files")
#: LEM-9's completed model — the tieback wall lives with the verification corpus it
#: comes from (Rocscience VP49), not in docs/lem/files.
LEM09_MODEL = os.path.join(_REPO, "docs", "verification", "files", "rocscience",
                           "vp049.xlsx")


def _fail(cond, message):
    return [] if cond else [message]


def _load(path):
    from xslope.fileio import load_slope_data
    with contextlib.redirect_stdout(io.StringIO()):
        return load_slope_data(path)


# --------------------------------------------------------------------------- #
# Driving the clipboard
# --------------------------------------------------------------------------- #
def _tsv(rows):
    return "\n".join("\t".join(str(c) for c in r) for r in rows)


def _paste(table, text, row=0, col=0):
    """Put ``text`` on the clipboard and paste it into ``table`` at (row, col) with
    a real Ctrl/Cmd+V key event -- through the key handling a user's keystroke goes
    through, not by calling the paste method."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication

    QApplication.clipboard().setText(text)
    table.table.setCurrentCell(row, col)
    QApplication.sendEvent(
        table.table,
        QKeyEvent(QEvent.KeyPress, Qt.Key_V, Qt.ControlModifier, "v"))


def _copy(table, rows):
    """Select ``rows`` and copy them with a real Ctrl/Cmd+C key event; returns the
    clipboard text."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication

    QApplication.clipboard().setText("")
    table.table.clearSelection()
    for r in rows:
        table.table.selectRow(r)
        table.table.setSelectionMode(table.table.SelectionMode.MultiSelection)
    table.table.setSelectionMode(table.table.SelectionMode.ExtendedSelection)
    QApplication.sendEvent(
        table.table,
        QKeyEvent(QEvent.KeyPress, Qt.Key_C, Qt.ControlModifier, "c"))
    return QApplication.clipboard().text()


def _summary(table):
    return table.paste_summary.text()


def _new_table(fields, rows=(), new_row=None, **kw):
    from studio.editors import _EditableTable
    if new_row is None:
        def new_row():
            return {f.key: f.default for f in fields}
    return _EditableTable(fields, [dict(r) for r in rows], new_row, **kw)


# --------------------------------------------------------------------------- #
# A. The mechanics
# --------------------------------------------------------------------------- #
def test_paste_fills_an_empty_table_and_grows_rows():
    """The taught flow: open an empty editor, paste the page's block, done. No Add
    row, no Generate — the rows arrive with the values."""
    from studio.editors import PiezoEditor

    t = _new_table(PiezoEditor.FIELDS)
    block = [(0, 80), (75, 79), (112, 76), (140, 70),
             (170, 61), (189.5, 52), (204.3, 40), (320, 40)]
    _paste(t, _tsv(block) + "\n")          # trailing newline: what a sheet copies
    rows = t.result_rows()
    out = _fail(len(rows) == 8, f"pasting 8 rows into an empty table left {len(rows)}")
    if len(rows) == 8:
        got = [(r["x"], r["y"]) for r in rows]
        out += _fail(got == [(float(x), float(y)) for x, y in block],
                     f"the pasted points came back as {got}")
    out += _fail(_summary(t) == "Pasted 8 rows × 2 columns.",
                 f"the status line read {_summary(t)!r}")
    return out


def test_paste_lands_inside_an_existing_table():
    """A block pasted at a cell partway down fills from there and grows only by what
    it needs — the rows above and the columns left of the anchor are untouched."""
    from studio.editors import PiezoEditor

    t = _new_table(PiezoEditor.FIELDS,
                   [{"x": 1.0, "y": 2.0}, {"x": 3.0, "y": 4.0}])
    _paste(t, _tsv([(9, 9), (10, 10)]), row=1, col=0)
    rows = [(r["x"], r["y"]) for r in t.result_rows()]
    return _fail(rows == [(1.0, 2.0), (9.0, 9.0), (10.0, 10.0)],
                 f"a paste at row 2 of a 2-row table gave {rows}")


def test_choice_columns_match_without_regard_to_case():
    """LEM-5's Movement column, pasted as the page prints it and as a spreadsheet
    might have lower-cased it — plus one word that is not one of the three, which
    must leave its cell alone and be counted rather than blanking the setting."""
    from studio.editors import NonCircEditor

    t = _new_table(NonCircEditor.FIELDS)
    _paste(t, _tsv([(0, 0, "Free"), (10, -5.8, "horiz"), (30, -5.8, "HORIZ"),
                    (39, 10, "sideways")]))
    got = [r["Movement"] for r in t.result_rows()]
    out = _fail(got == ["Free", "Horiz", "Horiz", "Free"],
                f"the Movement column came back as {got}")
    out += _fail("1 cell skipped (1 not a listed choice)" in _summary(t),
                 f"an unmatched choice was not reported: {_summary(t)!r}")
    # The rest of that row still landed: one bad cell is not a bad row.
    last = t.result_rows()[3]
    out += _fail((last["X"], last["Y"]) == (39.0, 10.0),
                 f"the row carrying the unmatched choice lost its numbers: {last}")
    return out


def test_extra_columns_are_dropped_and_counted():
    """A block wider than the table: the columns past the last one are dropped, and
    the status line says how many rather than letting them land on other fields."""
    from studio.editors import PiezoEditor

    t = _new_table(PiezoEditor.FIELDS)
    _paste(t, _tsv([(1, 2, 3, 4), (5, 6, 7, 8)]))
    rows = [(r["x"], r["y"]) for r in t.result_rows()]
    out = _fail(rows == [(1.0, 2.0), (5.0, 6.0)],
                f"a 4-column block into a 2-column table gave {rows}")
    out += _fail(_summary(t)
                 == "Pasted 2 rows × 2 columns; 4 cells skipped (4 past the last column).",
                 f"the status line read {_summary(t)!r}")
    return out


def test_hidden_columns_are_not_filled():
    """A column folded away by a usage toggle is not a column the block fills: the
    block belongs to the columns the user can see."""
    from studio.editors import ReinforcementEditor

    t = _new_table(ReinforcementEditor.FIELDS, new_row=_new_reinf_row)
    t.apply_usage_filter({"lem"})          # the FEM tail (Tres, E, Area) folds away
    _paste(t, _tsv([["layer 1", 0, 0, 20, 0, "geosynthetic", "tangent", "active",
                     800, 4, 4, "", "", 0, 0, 1, 77, 77, 77]]))
    row = t.result_rows()[0]
    out = _fail(row["spacing"] == 1.0, f"the last visible column took {row['spacing']}")
    # Still what a new row opens with (Tres blank, E and Area 0), not the 77s.
    fresh = _new_reinf_row()
    kept = all(row[k] == fresh[k] or (row[k] != row[k] and fresh[k] != fresh[k])
               for k in ("t_res", "E", "area"))
    out += _fail(kept, "a hidden column was filled from the block")
    out += _fail("3 cells skipped (3 past the last column)" in _summary(t),
                 f"the status line read {_summary(t)!r}")
    return out


def test_read_only_cells_are_skipped():
    """The matric-suction pair is inert on a material that reads no signed pore
    pressure, and the editor grays it out. A block pasted across it leaves those
    cells as they were and says so."""
    from studio.editors import MaterialsEditor, _mat_dim_keys

    fields = MaterialsEditor.FIELDS
    keys = [f.key for f in fields]
    row = {f.key: f.default for f in fields}
    row.update(name="clay", option="mc", u="ru", ru=None, phi_b=None, s_cap=None)
    t = _new_table(fields, [row], dim_rule=_mat_dim_keys)
    # Anchored on the live cell to their left and running across them — the only way
    # a block reaches a grayed cell, since a grayed cell cannot be made the current
    # one to anchor on.
    _paste(t, _tsv([[0.25, 15, 300]]), row=0, col=keys.index("ru"))
    got = t.result_rows()[0]
    out = _fail(got["ru"] == 0.25, f"the live cell of the block took {got['ru']!r}")
    out += _fail((got["phi_b"], got["s_cap"]) == (None, None),
                 f"a grayed cell took a pasted value: {got['phi_b']}, {got['s_cap']}")
    out += _fail("2 cells skipped (2 read-only)" in _summary(t),
                 f"the status line read {_summary(t)!r}")
    return out


def test_a_pasted_rounding_keeps_the_stored_value():
    """A pasted cell goes in the way a typed one does, which is the whole of this:
    a circle's R is stored at full precision and SHOWN rounded, so pasting back the
    number the cell shows must keep the stored value — exactly as retyping it
    does — instead of moving the model by the rounding."""
    from studio.editors import CirclesEditor

    stored = 41.23105625617661
    t = _new_table(CirclesEditor.FIELDS,
                   [{"Xo": 10.0, "Yo": 40.0, "Option": "Intercept", "Depth": 0.0,
                     "Xi": 0.0, "Yi": 0.0, "R": stored}])
    shown = t.table.item(0, 6).text()
    _paste(t, shown, row=0, col=6)
    got = t.result_rows()[0]["R"]
    return (_fail(shown == "41.2311", f"R was displayed as {shown!r}")
            + _fail(got == stored, f"pasting the displayed R stored {got!r}"))


def test_paste_notifies_once():
    """A paste is one edit: the preview redraws for the finished table, not for
    every cell of a half-filled one — and it does redraw, which is the parity with
    a hand edit that the live previews depend on."""
    from studio.editors import PiezoEditor

    fired = []
    t = _new_table(PiezoEditor.FIELDS, on_change=lambda: fired.append(1))
    _paste(t, _tsv([(1, 2), (3, 4), (5, 6)]))
    return _fail(len(fired) == 1,
                 f"a 3-row paste fired {len(fired)} change notifications, not 1")


def _press(widget, key):
    """A real key press on ``widget``, through the key handling a user's goes
    through."""
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication
    QApplication.sendEvent(widget, QKeyEvent(QEvent.KeyPress, key, Qt.NoModifier))


def test_delete_empties_the_selected_cells():
    """Delete (and a Mac keyboard's delete, Backspace) on selected cells empties
    them, as a spreadsheet does, with no double-click into the cell first. The
    emptied cells read back as erased ones, a choice cell keeps its entry, a grayed
    cell keeps its value, and the lot is one change."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QTableWidgetSelectionRange
    from studio.editors import MaterialsEditor, _mat_dim_keys

    fields = MaterialsEditor.FIELDS
    keys = [f.key for f in fields]
    row = {f.key: f.default for f in fields}
    row.update(name="clay", option="mc", gamma=120.0, c=400.0, phi=20.0,
               u="none", phi_b=None, s_cap=None)
    out = []
    for key in (Qt.Key_Delete, Qt.Key_Backspace):
        fired = []
        t = _new_table(fields, [row], dim_rule=_mat_dim_keys,
                       on_change=lambda: fired.append(1))
        t.table.clearSelection()
        lo, hi = keys.index("option"), keys.index("phi")
        t.table.setRangeSelected(QTableWidgetSelectionRange(0, lo, 0, hi), True)
        _press(t.table, key)
        got = t.result_rows()[0]
        blank = {k: fields[keys.index(k)].from_text("") for k in ("c", "phi")}
        out += _fail((got["c"], got["phi"]) == (blank["c"], blank["phi"]),
                     f"{key.name}: c and phi read {got['c']!r}, {got['phi']!r}, "
                     f"not the erased {blank['c']!r}, {blank['phi']!r}")
        out += _fail(got["option"] == "mc",
                     f"{key.name}: the Option choice became {got['option']!r}")
        out += _fail(got["gamma"] == 120.0 and got["name"] == "clay",
                     f"{key.name}: an unselected cell changed")
        out += _fail(len(fired) == 1,
                     f"{key.name}: clearing fired {len(fired)} notifications, not 1")
    return out


def test_delete_on_a_plain_grid():
    """The transient-seepage tables are plain grids with the same manners: Delete
    empties their selected cells too."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import (QTableWidget, QTableWidgetItem,
                                   QTableWidgetSelectionRange)
    from studio.editors import _spreadsheet_manners

    grid = QTableWidget(2, 2)
    _spreadsheet_manners(grid)
    for i in range(2):
        for j in range(2):
            grid.setItem(i, j, QTableWidgetItem(str(10 * i + j + 1)))
    grid.setRangeSelected(QTableWidgetSelectionRange(0, 0, 1, 0), True)
    _press(grid, Qt.Key_Delete)
    texts = [[grid.item(i, j).text() for j in range(2)] for i in range(2)]
    return _fail(texts == [["", "2"], ["", "12"]],
                 f"after Delete on the first column the grid reads {texts}")


def _shown(widget):
    """Show ``widget`` (offscreen here): Qt gives Tab to a table's own navigation
    only while the table is on screen."""
    from PySide6.QtWidgets import QApplication
    widget.show()
    QApplication.processEvents()
    return widget


def _cell_editor(table):
    """The line edit open in ``table``'s current cell."""
    from PySide6.QtWidgets import QLineEdit
    return table.viewport().findChild(QLineEdit)


def test_a_cell_editor_keeps_the_cell_alignment():
    """A cell opened for typing keeps the cell's alignment: a number stays at the
    right edge rather than jumping left as its editor opens (Qt's default editor is
    left-aligned whatever the cell says), and a cell aligned left stays left."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QTableWidgetItem
    from studio.editors import MatGeometryDialog, _TabGrowsTable, _new_pt

    t = _shown(_new_table(MatGeometryDialog.XY, [{"x": 20.0, "y": 10.0}], _new_pt))
    t.table.setCurrentCell(0, 0)
    t.table.editItem(t.table.item(0, 0))
    ed = _cell_editor(t.table)
    out = _fail(ed is not None and bool(ed.alignment() & Qt.AlignRight),
                "a number's cell editor opens aligned left")

    grid = _shown(_TabGrowsTable(1, 1))
    grid.setItem(0, 0, QTableWidgetItem("label"))
    grid.editItem(grid.item(0, 0))
    ed = _cell_editor(grid)
    out += _fail(ed is not None and not (ed.alignment() & Qt.AlignRight),
                 "a left-aligned cell's editor opens aligned right")
    return out


def test_an_empty_table_has_room_for_its_first_row():
    """A table opened with no rows sizes each column of widgets (the Materials
    color swatch, every choice column) to the widget a row puts there, so the first
    row added fits: the swatch does not spill over the name column, and each of
    those columns is as wide as it is when the table opens with that row already in
    it (within the pixel of grid line Qt adds to a measured row)."""
    from PySide6.QtWidgets import QApplication
    from studio.editors import MaterialsEditor

    model = _load(os.path.join(_MODELS, "xslope_simple_mult_layers.xlsx"))
    dlg = _shown(MaterialsEditor().build(dict(model, materials=[]), None))
    dlg.set_view_mode("table")
    dlg._table._add_row()
    QApplication.processEvents()
    tbl = dlg._table.table
    sc = tbl.horizontalHeader().logicalIndex(0)
    swatch = tbl.cellWidget(0, sc)
    out = _fail(swatch is not None and swatch.width() <= tbl.columnWidth(sc),
                f"the {swatch.width() if swatch else '?'} px color swatch sits in a "
                f"{tbl.columnWidth(sc)} px column")

    full = MaterialsEditor().build(dict(model, materials=dlg._table.result_rows()),
                                   None)
    full.set_view_mode("table")
    ft = full._table.table
    off = [(tbl.horizontalHeaderItem(c).text(), tbl.columnWidth(c), ft.columnWidth(c))
           for c in range(tbl.columnCount()) if tbl.cellWidget(0, c) is not None
           and abs(tbl.columnWidth(c) - ft.columnWidth(c)) > 1]
    out += _fail(not off, "columns opened empty are not as wide as opened with the "
                          f"row (column, empty, full): {off}")
    dlg.close()
    full.close()
    return out


def test_tab_past_the_last_cell_adds_a_row():
    """Tab from the last column of the last row adds a row and moves into its first
    cell, as Tab does at the end of a word-processor table (Qt's own Tab wraps to
    the top-left cell). With a value being typed, the value lands first and the new
    cell opens for typing. Tab anywhere else still moves along the row, and the
    Materials swatch, which is not a cell to type in, is never where Tab lands."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QAbstractItemView
    from studio.editors import CirclesEditor, MaterialsEditor, _MaterialColorState

    fields = CirclesEditor.FIELDS
    last = len(fields) - 1
    fired = []
    t = _shown(_new_table(fields, [{"Xo": 10.0, "Yo": 40.0, "Option": "Depth",
                                    "Depth": 0.0}],
                          on_change=lambda: fired.append(1)))
    tbl = t.table
    tbl.setFocus()
    tbl.setCurrentCell(0, last - 1)
    _press(tbl, Qt.Key_Tab)
    out = _fail((tbl.rowCount(), tbl.currentRow(), tbl.currentColumn())
                == (1, 0, last),
                f"Tab short of the last column went to row {tbl.currentRow()}, "
                f"column {tbl.currentColumn()} of {tbl.rowCount()} rows")
    _press(tbl, Qt.Key_Tab)
    out += _fail((tbl.rowCount(), tbl.currentRow(), tbl.currentColumn())
                 == (2, 1, 0),
                 f"Tab from the last cell left {tbl.rowCount()} rows with the "
                 f"cursor at row {tbl.currentRow()}, column {tbl.currentColumn()}")
    out += _fail(bool(fired), "the added row was never announced to the preview")
    # Mid-edit: the typed value is kept and the new row's first cell opens.
    tbl.setCurrentCell(1, last)
    tbl.editItem(tbl.item(1, last))
    _cell_editor(tbl).setText("25")
    _press(_cell_editor(tbl), Qt.Key_Tab)
    rows = t.result_rows()
    out += _fail(len(rows) == 3 and rows[1]["R"] == 25.0,
                 f"Tab while typing left {len(rows)} rows, row 2 R = "
                 f"{rows[1].get('R') if len(rows) > 1 else None!r}")
    out += _fail((tbl.currentRow(), tbl.currentColumn()) == (2, 0)
                 and tbl.state() == QAbstractItemView.EditingState,
                 f"Tab while typing moved to row {tbl.currentRow()}, column "
                 f"{tbl.currentColumn()} (editing: "
                 f"{tbl.state() == QAbstractItemView.EditingState})")
    # Materials: the swatch is shown first, but the new row starts at the name.
    mfields = MaterialsEditor.FIELDS
    m = _shown(_new_table(mfields, [{"name": "clay"}],
                          swatch_state=_MaterialColorState({})))
    m.table.setFocus()
    m.table.setCurrentCell(0, m._clipboard_columns()[-1])
    _press(m.table, Qt.Key_Tab)
    out += _fail((m.table.rowCount(), m.table.currentColumn())
                 == (2, [f.key for f in mfields].index("name")),
                 f"Tab from the last material column left {m.table.rowCount()} "
                 f"rows with the cursor in column {m.table.currentColumn()}")
    return out


def test_tab_past_the_last_cell_of_a_plain_grid():
    """The transient-seepage grids add a row on that Tab too."""
    from PySide6.QtCore import Qt
    from studio.editors import _spreadsheet_manners, _TabGrowsTable

    grid = _shown(_TabGrowsTable(2, 2))
    _spreadsheet_manners(grid)
    grid.setFocus()
    grid.setCurrentCell(1, 1)
    _press(grid, Qt.Key_Tab)
    return _fail((grid.rowCount(), grid.currentRow(), grid.currentColumn())
                 == (3, 2, 0),
                 f"Tab from the last cell left {grid.rowCount()} rows with the "
                 f"cursor at row {grid.currentRow()}, column {grid.currentColumn()}")


# --------------------------------------------------------------------------- #
# C. The graying: the template, Studio and the engine, held to one another
# --------------------------------------------------------------------------- #
# What each of the three says is read in test/graying_probe.py, from the thing
# itself: the template's conditional formatting evaluated cell by cell, Studio's
# editors read off their widgets, and the engine probed by nudging each field and
# watching what it is handed. Here they are held to one rule -- the sheet grays a
# cell, every Studio view grays it, and nothing reads it, all three together --
# for every case, blanks included.
#
# Deliberate exceptions, where the engine's reading is not what decides the
# graying. Each names the sheet, the cases (switch -> value) and the fields ("*"
# for all); there the sheet's own graying stands, and every Studio view must still
# show the same. An entry that also names a Studio view excuses that view alone
# from showing the same there; the sheet and the other views are still held to
# each other. Keep this short: an exception added here is a decision, and it
# should show up as a diff.
_MAT_OPTION_FIELDS = {"c", "phi", "cp", "r_elev", "pow_a", "pow_b", "pow_c", "pow_d",
                      "hb_sci", "hb_gsi", "hb_mi", "hb_d",
                      "sigma_c", "sigma_phi", "sigma_cp"}
_GRAYING_EXCEPTIONS = [
    # (a) A blank strength option is a row still being filled in. The FEM and the
    #     LEM refuse it, so nothing reads its fields, but the sheet leaves them
    #     live so it can be finished. A blank circle Option is the same kind of
    #     row: the loader keeps the circle with no size, and the checks refuse it
    #     until an Option is picked.
    ("mat", {"option": ""}, "*"),
    # The list view is a form showing the chosen option's fields: with none chosen
    # it shows none (the table cannot hide per row, so it stays held to the sheet).
    ("mat", {"option": ""}, _MAT_OPTION_FIELDS, "list view"),
    ("circles", {"Option": ""}, "*"),
    # (b) s(d) and s(psi) need no entry. Only a rapid drawdown reliability run
    #     reads them, on an mc row; the probe's reading is every analysis's
    #     together, rapid reliability included, so they read where d and psi do
    #     and gray with them elsewhere, as the sheet and Studio have them.
    # (c) u on an elastic row needs no entry any more: an elastic material reads
    #     its own u, and its ru when u = ru (Norm, 533a), so Studio leaves both live
    #     and the template's elastic rule stops graying them (O11:R52 becomes
    #     Q11:R52). Until that template edit lands, this check reports the sheet.
]
# (d) Rows the template's formatting leaves out by Norm's decision (532a):
#     (sheet, switch column, first row left out). Circles rows 43-52 take an
#     Option from the dropdown but are not grayed. The piles sheet carries no
#     graying rule at all, so its rows 13 onward have nothing to flag.
_GRAYING_STRUCTURE_EXCEPTIONS = [("circles", "D", 43)]


def _gp():
    if _HERE not in sys.path:
        sys.path.insert(0, _HERE)
    import graying_probe
    return graying_probe


def _excepted(row):
    """(whether the sheet's graying stands for this row, the Studio views excused
    from it)."""
    stands, views = False, set()
    for sheet, match, fields, *view in _GRAYING_EXCEPTIONS:
        if row["sheet"] != sheet or (fields != "*" and row["field"] not in fields):
            continue
        if all(row["case"].get(k) == v for k, v in match.items()):
            if view:
                views |= {v for v in row["studio"] if v.startswith(view[0])}
            else:
                stands = True
    return stands, views


def _graying_failures(rows):
    """Every case where the sheet, a Studio view and the engine's reading do not
    agree, one line per set of fields that disagree the same way in the same
    cases."""
    gp = _gp()
    by_field = {}
    for r in rows:
        exc, excused = _excepted(r)
        want = r["sheet_gray"] if exc else gp.expect_gray(r["verdict"])
        studio = {v: g for v, g in r["studio"].items() if v not in excused}
        if all(s is want for s in [r["sheet_gray"]] + list(studio.values())):
            continue
        key = (r["sheet"], r["label"], r["sheet_gray"],
               tuple(studio.items()), r["verdict"], tuple(r["who"]), want, exc)
        by_field.setdefault(key, []).append(
            tuple(sorted(r["case"].items(), key=lambda kv: list(r["case"]).index(kv[0]))))
    groups = {}
    for (sheet, label, *rest), cases in by_field.items():
        groups.setdefault((sheet, tuple(rest), tuple(cases)), []).append(label)

    def says(g):
        return "grays it" if g is True else ("leaves it live" if g is False else g)

    reasons = {gp.READ: "the engine reads it", gp.REFUSES: "a check refuses a run "
               "over its value", gp.NOTES: "only a note mentions it",
               gp.UNREAD: "nothing reads it"}
    out = []
    for (sheet, (sg, studio, verdict, who, want, by_exc), cases), labels in \
            groups.items():
        sides = [f"the sheet {says(sg)}"] + [f"the {v} {says(g)}" for v, g in studio]
        if by_exc:
            why = (f"an exception lets the sheet's graying stand, and Studio must "
                   f"show it {'gray' if want else 'live'} too")
        else:
            why = reasons[verdict] + (f" ({', '.join(who)})" if who else "")
        eg = " | ".join(", ".join(f"{k}={v or '(blank)'}" for k, v in c)
                        for c in cases[:3])
        more = f" | and {len(cases) - 3} more" if len(cases) > 3 else ""
        out.append(f"{sheet} {', '.join(labels)} [{len(cases)} case(s): {eg}{more}]: "
                   f"{', '.join(sides)}, but {why}")
    return out


def test_mat_graying_agrees():
    """The mat sheet over every strength option, pore-pressure model and
    unsaturated model, blank included as a case of its own (140 cases), on a named
    row: the sheet's graying, the Materials table's and the list view's (grayed or
    hidden), and the engine's reading agree field by field. A blank u and unsat,
    which Studio cannot hold, are shown as the loader reads them and grayed as the
    sheet grays that reading."""
    gp = _gp()
    return _graying_failures(gp.mat_rows()) + gp.mat_shown_blank_failures()


def test_circles_graying_agrees():
    """The circles sheet for each Option, blank included: the sheet, the Circles
    table and the loader agree on which of Depth, Xi, Yi and R the circle is
    sized by."""
    gp = _gp()
    return _graying_failures(gp.circle_rows()) + gp.circle_shown_blank_failures()


def test_polygon_graying_agrees():
    """The polygon sheet for each Type, blank included: every block's own rule
    (its $B$5-style reference read at its own Type cell), the Polygons editor's
    Material and Size, and what reaches the mesher and the slicer agree."""
    gp = _gp()
    return _graying_failures(gp.polygon_rows()) + gp.polygon_shown_blank_failures()


def test_reinforce_graying_agrees():
    """The reinforce sheet for Joint {blank, Yes, No} x the pullout pair {neither,
    Adhesion only, Delta only, both} x Type {blank and the four}: the sheet, the
    Reinforcement table and list view, and the engine's reading agree."""
    gp = _gp()
    return _graying_failures(gp.reinforce_rows())


def test_graying_rules_cover_their_dropdowns():
    """Each graying rule reaches every row its switch's dropdown offers a choice
    on, and every polygon block's Type cell has a rule reading it."""
    return _gp().structural_failures(allow=_GRAYING_STRUCTURE_EXCEPTIONS)


def test_a_pasted_option_defines_the_row():
    """A block that sets a row's strength option lands whole, though the row's old
    option grayed some of its cells: a cp material pasted over an mc row keeps its
    c/p and r-elev. The row is then grayed for cp. A block that leaves the option
    alone still skips the cells the row's option grays."""
    from studio.editors import MaterialsEditor, _mat_dim_keys

    fields = MaterialsEditor.FIELDS
    keys = [f.key for f in fields]
    row = {f.key: f.default for f in fields}
    row.update(name="clay", option="mc", c=10.0, phi=30.0, cp=0.0, r_elev=0.0,
               u="none")
    t = _new_table(fields, [row], dim_rule=_mat_dim_keys)
    _paste(t, _tsv([["cp", 15, 0, 3.75, 4]]), row=0, col=keys.index("option"))
    got = t.result_rows()[0]
    out = _fail((got["option"], got["c"], got["cp"], got["r_elev"])
                == ("cp", 15.0, 3.75, 4.0),
                f"the pasted cp row read option={got['option']!r}, c={got['c']!r}, "
                f"c/p={got['cp']!r}, r-elev={got['r_elev']!r}")
    out += _fail(_summary(t) == "Pasted 1 row × 5 columns.",
                 f"the status line read {_summary(t)!r}")
    phi_item = t.table.item(0, keys.index("phi"))
    cp_item = t.table.item(0, keys.index("cp"))
    from PySide6.QtCore import Qt
    out += _fail(not (phi_item.flags() & Qt.ItemIsEditable)
                 and bool(cp_item.flags() & Qt.ItemIsEditable),
                 "after the paste the row is not grayed for cp (φ live or c/p gray)")

    # Anchored on the live c to the left of the grayed pair: a grayed cell cannot
    # be made the current one.
    t2 = _new_table(fields, [row], dim_rule=_mat_dim_keys)
    _paste(t2, _tsv([[12, 32, 3.75, 4]]), row=0, col=keys.index("c"))
    got2 = t2.result_rows()[0]
    out += _fail((got2["c"], got2["phi"]) == (12.0, 32.0),
                 f"the live c and φ took {got2['c']!r}, {got2['phi']!r}")
    out += _fail((got2["cp"], got2["r_elev"]) == (0.0, 0.0),
                 f"c/p and r-elev on an mc row took {got2['cp']!r}, "
                 f"{got2['r_elev']!r} from a block that left the option alone")
    out += _fail("2 cells skipped (2 read-only)" in _summary(t2),
                 f"the status line read {_summary(t2)!r}")
    return out


def test_the_material_form_grays_d_and_psi():
    """The list view's form grays d and ψ, with their σ fields, for every option
    but mc, the one whose Kc = 1 envelope they are; and switching the option back
    to mc makes them live again."""
    from studio.editors import MaterialsEditor, _MaterialListView, _new_material

    out = []
    for opt in ("mc", "cp", "ratio", "pow", "hb", "elastic"):
        lv = _MaterialListView(MaterialsEditor.FIELDS,
                               [dict(_new_material(), name="clay", option=opt)],
                               _new_material, False)
        lv._load(0)
        live = [k for k in ("d", "psi", "sigma_d", "sigma_psi")
                if lv._edits[k].isEnabled()]
        want = ["d", "psi", "sigma_d", "sigma_psi"] if opt == "mc" else []
        out += _fail(live == want, f"option={opt}: live d/ψ fields {live}, "
                                   f"expected {want}")
        if opt == "ratio":
            lv._opt_combo.setCurrentText("mc")
            out += _fail(lv._edits["d"].isEnabled() and lv._edits["psi"].isEnabled(),
                         "switching a ratio material to mc left d/ψ grayed")
    return out


def test_the_material_form_waits_for_a_material():
    """With no materials, the list view's form has nothing to edit: it is dimmed
    until Add makes one, and dimmed again when the last one is removed. Add itself
    stays live."""
    from studio.editors import MaterialsEditor, _MaterialListView, _new_material

    lv = _MaterialListView(MaterialsEditor.FIELDS, [], _new_material, False)
    out = _fail(not lv._edits["name"].isEnabled() and not lv._edits["c"].isEnabled(),
                "with no materials the Name and c fields take typing")
    out += _fail(lv.isEnabled() and lv.list.isEnabled(),
                 "with no materials the list pane (and Add) is dimmed too")
    lv._add()
    out += _fail(lv._edits["name"].isEnabled(),
                 "after Add the new material's Name field is still dimmed")
    lv._remove()
    out += _fail(not lv._edits["name"].isEnabled(),
                 "after removing the last material its form still takes typing")
    return out


def test_the_polygon_window_matches_the_profile_window():
    """The Polygons editor is laid out as the Profile lines editor is: the same
    window and the same middle pane width, with the polygon's Type, Material and
    Size each on a row of its own, one above the next (Norm: Size under Material,
    so the pane is only as wide as the coordinates need). With no item yet, either
    editor's middle pane still shows an empty table, dimmed until Add makes one.

    The list pane is not compared: it is as wide as its two buttons need, and
    'Remove polygon' is a longer label than 'Remove line'."""
    from studio.editors import PolygonEditor, ProfileEditor

    poly = _shown(PolygonEditor().build(
        _load(os.path.join(_MODELS, "xslope_sloping_bottom.xlsx")), None))
    prof = _shown(ProfileEditor().build(
        _load(os.path.join(_MODELS, "xslope_simple_mult_layers.xlsx")), None))
    panes = [d._item_pane.parentWidget().sizes() for d in (poly, prof)]
    out = _fail(poly.size() == prof.size() and panes[0][1] == panes[1][1],
                f"the Polygons window is {poly.width()} x {poly.height()} with a "
                f"{panes[0][1]} px middle pane; the Profile lines window is "
                f"{prof.width()} x {prof.height()} with {panes[1][1]} px")
    t, m, z = (w.geometry() for w in (poly.type_combo, poly.mat_combo, poly.size_edit))
    out += _fail(t.bottom() < m.top() and m.bottom() < z.top(),
                 f"Type, Material, and Size are not one above the next: "
                 f"tops at {t.top()}, {m.top()}, {z.top()}")
    poly.close()
    prof.close()

    out += _empty_geometry_pane(
        "Polygons", PolygonEditor(),
        dict(_load(os.path.join(_MODELS, "xslope_sloping_bottom.xlsx")),
             polygons=[], ssr_zones=[], refine_zones=[], joint_zones=[]))
    out += _empty_geometry_pane(
        "Profile lines", ProfileEditor(),
        dict(_load(os.path.join(_MODELS, "xslope_simple_mult_layers.xlsx")),
             profile_lines=[]))
    return out


def _empty_geometry_pane(name, editor, blank):
    """With no item yet, the geometry editor's middle pane shows an empty vertex
    table, dimmed until Add makes an item and dimmed again once the last one is
    removed."""
    dlg = editor.build(blank, None)
    out = _fail(dlg.table is not None and dlg.table.table.rowCount() == 0,
                f"{name}: with no items the middle pane has no vertex table")
    out += _fail(not dlg._item_pane.isEnabled() and dlg.list.isEnabled(),
                 f"{name}: with no items the middle pane is not dimmed (or the "
                 f"list is)")
    dlg._add_line()
    out += _fail(dlg._item_pane.isEnabled(),
                 f"{name}: after Add the new item's pane is still dimmed")
    dlg._remove_line()
    out += _fail(not dlg._item_pane.isEnabled() and dlg.table is not None,
                 f"{name}: after removing the last item the pane is live or blank")
    return out


def test_copy_round_trips():
    """Copy is the natural other half: a selection out as the same tab-separated
    block, which this table's own paste reads back into identical rows."""
    from studio.editors import NonCircEditor

    t = _new_table(NonCircEditor.FIELDS,
                   [{"X": 0.0, "Y": 0.0, "Movement": "Free"},
                    {"X": 10.5, "Y": -5.8, "Movement": "Horiz"}])
    before = t.result_rows()
    text = _copy(t, [0, 1])
    out = _fail(text == "0\t0\tFree\n10.5\t-5.8\tHoriz",
                f"the copied block was {text!r}")
    # Anchored on the last row: the block runs from there and the table grows under
    # it, which is how a copied block is appended to a table already holding rows.
    _paste(t, text, row=1, col=0)
    rows = t.result_rows()
    out += _fail(len(rows) == 3, f"pasting a copied 2-row block gave {len(rows)} rows")
    if len(rows) == 3:
        out += _fail(rows[1:] == before,
                     f"the round trip changed the rows: {rows}")
    return out


def test_cancel_discards_a_paste():
    """The dialog's own OK/Cancel boundary governs a paste like any other edit: the
    document is written by the editor's apply(), and Studio runs apply() only when
    the dialog was accepted."""
    from studio.editors import CirclesEditor

    model = _load(os.path.join(_MODELS, "xslope_simple_mult_layers.xlsx"))
    before = [dict(c) for c in model["circles"]]
    editor = CirclesEditor()
    dlg = editor.build(model, None)
    _paste(dlg._editable, _tsv([(99, 99, "Depth", 9)]))
    dlg.reject()
    out = _fail(model["circles"] == before,
                "a cancelled dialog left the paste in the model")
    # ...and the same paste, accepted, does land — or the check above proves nothing.
    dlg2 = editor.build(model, None)
    _paste(dlg2._editable, _tsv([(99, 99, "Depth", 9)]))
    dlg2.accept()
    editor.apply(model, dlg2)
    out += _fail(model["circles"][0]["Xo"] == 99.0,
                 "an accepted paste did not reach the model")
    return out


def _new_reinf_row():
    """A reinforcement line as a new row opens, placed: a row whose end points are
    blank is no line, and is not saved."""
    from studio.editors import _new_reinf
    return dict(_new_reinf(), x1=0.0, y1=10.0, x2=20.0, y2=10.0)


def test_the_reinforcement_two_block_paste():
    """LEM-8's reinforcement table goes in as TWO blocks, because the sheet's Dir and
    Appl sit between them and are filled from Type. The first block starts at Label —
    the editor's first column, as it is the sheet's — and the capacity values anchor
    at Tmax; the capacity block only lands contiguously while the editor's columns
    stay in the worksheet's order."""
    from studio.editors import ReinforcementEditor

    t = _new_table(ReinforcementEditor.FIELDS, new_row=_new_reinf_row)
    ends = [("layer 1", 0, 0, 20, 0), ("layer 2", 5, 4, 25, 4),
            ("layer 3", 10, 8, 30, 8), ("layer 4", 15, 12, 35, 12),
            ("layer 5", 20, 16, 40, 16), ("layer 6", 25, 20, 45, 20)]
    _paste(t, _tsv(ends))
    keys = [f.key for f in ReinforcementEditor.FIELDS]
    _paste(t, _tsv([(800, 4, 4, "", "", 0, 0, 1)] * 6), row=0,
           col=keys.index("t_max"))
    rows = t.result_rows()
    out = _fail(len(rows) == 6, f"the two-block paste left {len(rows)} lines")
    out += _fail(_summary(t) == "Pasted 6 rows × 8 columns.",
                 f"the second block reported {_summary(t)!r}")
    for i, r in enumerate(rows[:6]):
        out += _fail(r["label"] == ends[i][0],
                     f"line {i + 1} label came back as {r['label']!r}")
        got = (r["x1"], r["y1"], r["x2"], r["y2"])
        out += _fail(got == tuple(float(v) for v in ends[i][1:]),
                     f"line {i + 1} endpoints came back as {got}")
        cap = (r["t_max"], r["lp1"], r["lp2"], r["tend1"], r["tend2"], r["spacing"])
        out += _fail(cap == (800.0, 4.0, 4.0, 0.0, 0.0, 1.0),
                     f"line {i + 1} capacities came back as {cap}")
    return out


def test_the_support_editors_columns_are_the_worksheets():
    """The reinforcement and piles editors' columns, in order, against the sheets
    they mirror — read out of the template rather than restated here.

    This is what makes every block on this page's tutorials land: the tables are
    printed in the worksheet's column order and pasted into the editor, so the two
    orders are one fact. A column added, dropped or moved on either side shifts a
    reader's values one field to the left with nothing on screen saying so.

    Only ``#`` (the sheet's row number) is dropped. Nothing else is excused: a
    column the editor derives rather than takes (the pile force angle, computed
    from the pile's axis) has no place on the sheet either, so a sheet that carried
    one would be a sheet a page's block could not paste across in one piece."""
    import openpyxl

    from studio.editors import PilesEditor, ReinforcementEditor

    template = os.path.join(_REPO, "docs", "inputs", "input_template.xlsx")
    wb = openpyxl.load_workbook(template, read_only=True)
    out = []
    for sheet, editor in (("reinforce", ReinforcementEditor),
                          ("piles", PilesEditor)):
        ws = wb[sheet]
        # The header run from column A, stopping at the first empty cell: both sheets
        # keep their drop-down source lists in the same row, far off to the right.
        headers = [str(c.value).strip() for c in itertools.takewhile(
            lambda c: c.value is not None,
            next(ws.iter_rows(min_row=2, max_row=2)))]
        want = [h for h in headers if h != "#"]
        got = [f.header for f in editor.FIELDS]
        out += _fail(got == want,
                     f"the {editor.label} editor's columns are {got}, the {sheet!r} "
                     f"sheet's are {want}")
    wb.close()
    return out


# --------------------------------------------------------------------------- #
# A2. The Type preset — the sheet's Dir/Appl formulas, in the editor
#
# reinforce!H and !I are VLOOKUPs on the Type column, so on the worksheet a support
# type is one pick that answers both. The editor has to do the same thing, or the
# Type a reader picks in Studio is a label with no physics behind it: an Anchor
# whose Dir stayed 'tangent' is solved as a geosynthetic, at a different force
# direction, with nothing on screen saying so.
# --------------------------------------------------------------------------- #
def _preset_combos(t):
    """The (type, dir, appl) combo widgets of a reinforcement table's first row."""
    from studio.editors import ReinforcementEditor
    keys = [f.key for f in ReinforcementEditor.FIELDS]
    return tuple(t.table.cellWidget(0, keys.index(k))
                 for k in ("type", "dir", "appl"))


def test_type_preset_fills_dir_and_appl():
    """Picking a Type fills Dir and Appl from the preset table; changing either
    afterwards is an override that STAYS (nothing rewrites it); picking the same Type
    again re-asserts the preset over that override, which is what the sheet's formula
    does to a cell that has not been overtyped."""
    from studio.editors import ReinforcementEditor

    t = _new_table(ReinforcementEditor.FIELDS, new_row=_new_reinf_row,
                   preset_spec=ReinforcementEditor.PRESET_SPEC)
    t._add_row()
    typ, direction, appl = _preset_combos(t)
    typ.setCurrentText("anchor")
    out = _fail((direction.currentText(), appl.currentText()) == ("axial", "active"),
                f"picking anchor left Dir/Appl at "
                f"({direction.currentText()!r}, {appl.currentText()!r})")
    # Every preset is active, and only the direction tells them apart, so both columns
    # are first set where no preset puts them: a fill that only ever wrote one of them
    # cannot pass the next check.
    direction.setCurrentText("tangent")
    appl.setCurrentText("passive")
    typ.setCurrentText("nail")
    out += _fail((direction.currentText(), appl.currentText()) == ("axial", "active"),
                 f"picking nail left Dir/Appl at "
                 f"({direction.currentText()!r}, {appl.currentText()!r})")
    # An override survives: the user's own answer is not overwritten while the Type
    # stands.
    appl.setCurrentText("passive")
    row = t.result_rows()[0]
    out += _fail((row["dir"], row["appl"]) == ("axial", "passive"),
                 f"an overridden Appl came back as {row['dir']!r}/{row['appl']!r}")
    # ...until the Type is picked again. Emitting `activated` is what a user's pick of
    # the entry already showing does; it changes no index, so only that signal carries
    # it.
    typ.activated.emit(typ.currentIndex())
    row = t.result_rows()[0]
    out += _fail((row["dir"], row["appl"]) == ("axial", "active"),
                 f"re-picking nail left Dir/Appl at {row['dir']!r}/{row['appl']!r}")
    # A blank Type fills nothing — the sheet leaves those cells empty for a generic
    # line, and the values standing in them are the loader's defaults for one. Appl is
    # overridden first so that a blank Type that refilled the generic default
    # (tangent, active) would show in both columns.
    appl.setCurrentText("passive")
    typ.setCurrentText("")
    row = t.result_rows()[0]
    out += _fail((row["dir"], row["appl"]) == ("axial", "passive"),
                 f"a blank Type rewrote Dir/Appl to {row['dir']!r}/{row['appl']!r}")
    return out


def test_a_pasted_type_fills_dir_and_appl():
    """A pasted Type fills exactly as a picked one does — the paths a reader actually
    uses are the drop-down and the block, and the tutorials teach the block. A block
    that carries Dir or Appl itself still wins, because those columns are written
    after the Type that filled them."""
    from studio.editors import ReinforcementEditor

    keys = [f.key for f in ReinforcementEditor.FIELDS]
    # Two lines already entered (the endpoints block is what puts them there), then
    # the Type column pasted down them -- LEM-8's and LEM-9's Studio flow.
    t = _new_table(ReinforcementEditor.FIELDS,
                   [_new_reinf_row(), _new_reinf_row()], new_row=_new_reinf_row,
                   preset_spec=ReinforcementEditor.PRESET_SPEC)
    _paste(t, _tsv([["Anchor"], ["Nail"]]), row=0, col=keys.index("type"))
    rows = t.result_rows()
    out = _fail(len(rows) == 2, f"a 2-row Type block left {len(rows)} rows")
    out += _fail([(r["type"], r["dir"], r["appl"]) for r in rows]
                 == [("anchor", "axial", "active"), ("nail", "axial", "active")],
                 f"the pasted Types came back as "
                 f"{[(r['type'], r['dir'], r['appl']) for r in rows]}")
    # Pasting the SAME type over a row that already holds it re-asserts the preset:
    # the combo's index does not change, so this only works if the paste fills
    # explicitly rather than riding the index-changed signal.
    t.table.cellWidget(0, keys.index("dir")).setCurrentText("tangent")
    _paste(t, _tsv([["Anchor"]]), row=0, col=keys.index("type"))
    out += _fail(t.result_rows()[0]["dir"] == "axial",
                 f"re-pasting the same Type left Dir at "
                 f"{t.result_rows()[0]['dir']!r}")
    # A block spanning Type, Dir and Appl: the block's own values are the answer.
    t2 = _new_table(ReinforcementEditor.FIELDS, [_new_reinf_row()],
                    new_row=_new_reinf_row,
                    preset_spec=ReinforcementEditor.PRESET_SPEC)
    _paste(t2, _tsv([["Anchor", "Tangent", "Passive"]]), row=0, col=keys.index("type"))
    got = t2.result_rows()[0]
    out += _fail((got["dir"], got["appl"]) == ("tangent", "passive"),
                 f"a block carrying Dir/Appl came back as "
                 f"{got['dir']!r}/{got['appl']!r} — the preset overwrote it")
    return out


def test_the_list_view_fills_dir_and_appl_too():
    """The same fill in the list view, where a reader entering one anchor at a time
    meets it: the two views edit the same rows, so a Type picked in either has to mean
    the same thing."""
    from studio.editors import ReinforcementEditor

    model = _load(os.path.join(_MODELS, "xslope_reinforce.xlsx"))
    editor = ReinforcementEditor()
    dlg = editor.build(dict(model, reinforcement_lines=[_new_reinf_row()]), None)
    dlg.set_view_mode("list")
    edits = dlg._list_view._edits
    edits["type"].setCurrentText("anchor")
    out = _fail((edits["dir"].currentText(), edits["appl"].currentText())
                == ("axial", "active"),
                f"picking anchor in the list view left Dir/Appl at "
                f"({edits['dir'].currentText()!r}, {edits['appl'].currentText()!r})")
    landed = dict(model, reinforcement_lines=[])
    dlg.accept()
    editor.apply(landed, dlg)
    row = landed["reinforcement_lines"][0]
    out += _fail((row["type"], row["dir"], row["appl"])
                 == ("anchor", "axial", "active"),
                 f"the list view's Anchor reached the model as "
                 f"{(row['type'], row['dir'], row['appl'])}")
    # A line loaded with an override is NOT re-filled by being looked at: selecting it
    # must not rewrite what the file says.
    over = dict(_new_reinf_row(), type="anchor", dir="tangent", appl="passive")
    dlg2 = editor.build(dict(model, reinforcement_lines=[over]), None)
    dlg2.set_view_mode("list")
    landed2 = dict(model, reinforcement_lines=[])
    dlg2.accept()
    editor.apply(landed2, dlg2)
    got = landed2["reinforcement_lines"][0]
    out += _fail((got["dir"], got["appl"]) == ("tangent", "passive"),
                 f"opening the editor on an overridden line rewrote it to "
                 f"{got['dir']!r}/{got['appl']!r}")
    return out


# --------------------------------------------------------------------------- #
# B. The tutorials' own tables
# --------------------------------------------------------------------------- #
_RULE = re.compile(r":?-{2,}:?")


def _page_tables(page):
    """Every markdown table on a tutorial page, as lists of rows of cell strings —
    the first row being the headers.

    Cells are read as the RENDERED page hands them to the clipboard: a reader copies
    from the page, not from its source, so ```none``` arrives as ``none``
    and ``**1.247**`` as ``1.247``."""
    out, cur = [], None
    with open(os.path.join(_TUTORIALS, page), encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("|") and s.endswith("|"):
                cells = [c.strip().strip("`").replace("**", "")
                         for c in s.strip("|").split("|")]
                if all(_RULE.fullmatch(c) for c in cells):
                    continue                       # the |---|---| separator row
                cur = (cur or []) + [cells]
            else:
                if cur:
                    out.append(cur)
                cur = None
    if cur:
        out.append(cur)
    return out


def _taught(page, headers, occurrence=0):
    """The ``occurrence``-th table on ``page`` whose headers are exactly ``headers``,
    as (rows, headers). Raises when the page no longer carries it — a page that
    renamed or reshaped a taught table is the failure, not a skip."""
    found = [t for t in _page_tables(page) if t[0] == list(headers)]
    if len(found) <= occurrence:
        raise AssertionError(
            f"{page}: no table #{occurrence + 1} with headers {list(headers)} "
            f"(found {len(found)})")
    return found[occurrence][1:]


def _matches(pasted, printed, published):
    """A pasted number against the published model's own value.

    The page prints what a reader can reasonably type; the model file may carry more
    digits than that (a generated vertex at 10.682271139 is taught as 10.6823). So
    the tolerance is half a unit in the last place the PAGE prints — a page that
    drops a digit or names the wrong column fails, a page that rounds does not."""
    if isinstance(published, str) or isinstance(pasted, str):
        return str(pasted).lower() == str(published).lower()
    dec = len(printed.split(".")[1]) if "." in printed else 0
    return abs(float(pasted) - float(published)) <= 0.5 * 10 ** (-dec) + 1e-9


def _blank(v):
    """An empty cell however a reader of it spells one: None, '', or NaN."""
    return v is None or (isinstance(v, str) and v.strip() == "") or (
        isinstance(v, float) and v != v)


def _same(a, b):
    """Two stored values that mean the same input: both blank, the same word in any
    case, or the same number."""
    if _blank(a) or _blank(b):
        return _blank(a) and _blank(b)
    if isinstance(a, str) or isinstance(b, str):
        return str(a).strip().lower() == str(b).strip().lower()
    return abs(float(a) - float(b)) <= 1e-9


def _pasted(rows, cols):
    """The status line a clean paste of a rows × cols block leaves."""
    return "Pasted %d %s × %d %s." % (rows, "row" if rows == 1 else "rows",
                                      cols, "column" if cols == 1 else "columns")


def _compare(label, pasted_rows, printed_rows, published_rows, keys):
    """Field for field: what the page's block produced against the model the page
    ships, on the keys the block carries.

    A key the loaded model does not carry (a circle's Option, which the loader
    consumes into R rather than storing) is compared against the page's own cell —
    the block still has to have landed in that column. A blank cell must come back
    as whatever the model holds there, read the same way (both blank, or both the
    default the blank stands for)."""
    out = _fail(len(pasted_rows) == len(published_rows),
                f"{label}: the page's table built {len(pasted_rows)} records, "
                f"the completed model has {len(published_rows)}")
    for i, (got, printed, want) in enumerate(
            zip(pasted_rows, printed_rows, published_rows)):
        for k, cell in zip(keys, printed):
            ref = want[k] if k in want else cell
            ok = _same(got[k], ref) if cell == "" else _matches(got[k], cell, ref)
            out += _fail(ok, f"{label}: row {i + 1} {k} pasted as {got[k]!r} from "
                             f"{cell!r}; expected {ref!r}")
    return out


def _editor_run(label, page, editor, first, last, occurrence=0):
    """The taught table on ``page`` that runs from column ``first`` to column
    ``last``, checked against the LIVE editor's columns rather than against a
    header list written in this file.

    The columns a block pasted at ``first`` lands in are the editor's own, from
    ``first`` through ``last`` in the editor's order, and that run is read off
    ``editor.FIELDS`` every time this runs. The page's table is found by its first
    and last headers alone and then compared column for column, so a page still
    printing a column the editor no longer has — or missing one it has gained —
    fails here with both header rows in the message, instead of being sliced
    around the difference by a list that was copied from the page.

    Returns ``(headers, rows, keys, col, failures)``: the page's own header row and
    data rows, the editor field keys of the run, and the editor column the block
    anchors at."""
    columns = [f.header for f in editor.FIELDS]
    for h in (first, last):
        if h not in columns:
            raise AssertionError(f"{label}: the {editor.label} editor has no {h!r} "
                                 f"column; its columns are {columns}")
    i, j = columns.index(first), columns.index(last)
    want = columns[i:j + 1]
    found = [t for t in _page_tables(page) if t[0][0] == first and t[0][-1] == last]
    if len(found) <= occurrence:
        raise AssertionError(f"{page}: no table #{occurrence + 1} running from "
                             f"{first!r} to {last!r} (found {len(found)})")
    table = found[occurrence]
    out = _fail(table[0] == want,
                f"{label}: the page's table has the columns {table[0]}; the live "
                f"{editor.label} editor's columns from {first} to {last} are {want}")
    return table[0], table[1:], [f.key for f in editor.FIELDS][i:j + 1], i, out


def _sheet_cells(label, headers, printed, model_path, sheet):
    """The page's printed cells against the completed model's own worksheet, cell
    for cell.

    The paste legs measure what the editor makes of a block against what the loader
    makes of the file, and both of them normalize: an empty Appl and an ``Active``
    one load the same, so a page printing the one where the file holds the other
    passes them. This reads the destination sheet itself — headers in row 2, one
    record per row from row 3 until ``x1`` is empty — and holds each printed cell to
    the cell under the same header: a blank to a blank, a word to the same word in
    any case, a number to the file's value at the precision the page prints. A
    column the page prints and the sheet does not have fails on its own."""
    import openpyxl
    from openpyxl.utils import get_column_letter

    name = os.path.basename(model_path)
    wb = openpyxl.load_workbook(model_path, read_only=True)
    try:
        ws = wb[sheet]
        # The header run from column A to the first empty cell, as in the template
        # check above: the drop-down source lists further right share the row.
        head = [str(v).strip() for v in itertools.takewhile(
            lambda v: v is not None,
            next(ws.iter_rows(min_row=2, max_row=2, values_only=True)))]
        cols = {h: n for n, h in enumerate(head)}
        data = []
        for r in ws.iter_rows(min_row=3, values_only=True):
            if len(r) <= cols["x1"] or r[cols["x1"]] is None:
                break
            data.append(r)
    finally:
        wb.close()
    out = []
    for h in headers:
        out += _fail(h in cols, f"{label}: the page prints a {h!r} column; the "
                                f"{sheet!r} sheet of {name} has none (its columns "
                                f"are {head[1:]})")
    out += _fail(len(data) == len(printed),
                 f"{label}: the page prints {len(printed)} rows; the {sheet!r} sheet "
                 f"of {name} holds {len(data)}")
    for n, (cells, r) in enumerate(zip(printed, data)):
        for h, cell in zip(headers, cells):
            if h not in cols:
                continue
            v = r[cols[h]] if cols[h] < len(r) else None
            if cell == "" or _blank(v):
                ok = cell == "" and _blank(v)
            elif isinstance(v, str):
                ok = cell.lower() == v.strip().lower()
            else:
                try:
                    ok = _matches(float(cell), cell, v)
                except ValueError:
                    ok = False
            out += _fail(ok, f"{label}: row {n + 1} {h} is printed {cell!r}; "
                             f"{name} holds {v!r} in "
                             f"{sheet}!{get_column_letter(cols[h] + 1)}{n + 3}")
    return out


def _xy_lines(dlg, blocks):
    """Paste one x/y block per line/polygon into a MatGeometryDialog, adding an item
    for each — the profile-line and polygon editors' own flow."""
    for rows in blocks:
        dlg._add_line()
        _paste(dlg.table, _tsv(rows))
    return dlg.result_lines()


def test_lem03_profile_lines_and_circles():
    """LEM-3's two profile lines and its two starting circles."""
    from studio.editors import CirclesEditor, ProfileEditor

    page = "lem03_layered_slope.md"
    model = _load(os.path.join(_MODELS, "xslope_simple_mult_layers.xlsx"))
    line1 = _taught(page, ["x (ft)", "y (ft)"], 0)
    line2 = _taught(page, ["x (ft)", "y (ft)"], 1)

    blank = dict(model, profile_lines=[])
    dlg = ProfileEditor().build(blank, None)
    lines = _xy_lines(dlg, [line1, line2])
    out = _fail(len(lines) == 2, f"LEM-3 profile lines: pasted {len(lines)} lines")
    for n, (got, printed, want) in enumerate(
            zip(lines, [line1, line2], model["profile_lines"])):
        # A new line starts on the material of its own number, as the workbook's
        # profile sheet does, so the reader pastes and never has to pick one.
        out += _fail(got["mat_id"] == want["mat_id"],
                     f"LEM-3 line {n + 1}: a new line starts on mat "
                     f"{got['mat_id'] + 1}; the completed model has mat "
                     f"{want['mat_id'] + 1}")
        out += _fail(len(got["coords"]) == len(want["coords"]),
                     f"LEM-3 line {n + 1}: {len(got['coords'])} vertices pasted, "
                     f"{len(want['coords'])} in the completed model")
        for (gx, gy), cell, (wx, wy) in zip(got["coords"], printed, want["coords"]):
            out += _fail(_matches(gx, cell[0], wx) and _matches(gy, cell[1], wy),
                         f"LEM-3 line {n + 1}: pasted ({gx}, {gy}) against "
                         f"({wx}, {wy})")

    _, circles, keys, col, bad = _editor_run("LEM-3 circles", page, CirclesEditor,
                                             "Xo", "Depth")
    if bad:
        return out + bad
    editor = CirclesEditor()
    cdlg = editor.build(dict(model, circles=[]), None)
    _paste(cdlg._editable, _tsv(circles), row=0, col=col)
    landed = dict(model, circles=[])
    cdlg.accept()
    editor.apply(landed, cdlg)
    out += _compare("LEM-3 circles", landed["circles"], circles, model["circles"],
                    keys)
    # Option is not a stored key — what it does is set R, which is what the model
    # carries. A block that pasted "Depth" into the wrong column would not.
    for i, (got, want) in enumerate(zip(landed["circles"], model["circles"])):
        out += _fail(abs(got["R"] - want["R"]) < 1e-6,
                     f"LEM-3 circle {i + 1}: R came out {got['R']}, "
                     f"the model has {want['R']}")
    return out


def test_lem04_piezometric_line():
    """LEM-4's eight-point piezometric line — the page's own "the one most worth
    pasting" — into the piezo editor's first tab."""
    from studio.editors import PiezoEditor

    page = "lem04_water_in_the_slope.md"
    model = _load(os.path.join(_MODELS, "xslope_method_slices_problem.xlsx"))
    pts = _taught(page, ["x (ft)", "y (ft)"], 3)      # after the three profile lines
    editor = PiezoEditor()
    dlg = editor.build(dict(model, piezo_line=[], piezo_line2=[]), None)
    _paste(dlg._editables[0], _tsv(pts))
    landed = dict(model, piezo_line=[], piezo_line2=[])
    editor.apply(landed, dlg)
    got = landed["piezo_line"]
    want = model["piezo_line"]
    out = _fail(len(got) == len(want) == 8,
                f"LEM-4 piezo: {len(got)} points pasted, {len(want)} in the model")
    for i, ((gx, gy), cell, (wx, wy)) in enumerate(zip(got, pts, want)):
        out += _fail(_matches(gx, cell[0], wx) and _matches(gy, cell[1], wy),
                     f"LEM-4 piezo point {i + 1}: pasted ({gx}, {gy}) against "
                     f"({wx}, {wy})")
    return out


def test_lem05_noncircular_surface():
    """LEM-5's four-point surface, Movement column live: the taught block carries a
    choice column, and the two seam points are Horiz."""
    from studio.editors import NonCircEditor

    page = "lem05_weak_layer_noncircular.md"
    model = _load(os.path.join(_MODELS, "xslope_noncircular.xlsx"))
    pts = _taught(page, ["X (ft)", "Y (ft)", "Movement"])
    editor = NonCircEditor()
    dlg = editor.build(dict(model, non_circ=[]), None)
    _paste(dlg._editable, _tsv(pts))
    landed = dict(model, non_circ=[])
    editor.apply(landed, dlg)
    out = _compare("LEM-5 non-circular surface", landed["non_circ"], pts,
                   model["non_circ"], ["X", "Y", "Movement"])
    out += _fail(_summary(dlg._editable) == "Pasted 4 rows × 3 columns.",
                 f"LEM-5's block reported {_summary(dlg._editable)!r}")
    return out


def test_lem06_polygon_rings():
    """LEM-6's two polygon rings — the vertices listed once each, the ring closed by
    the editor."""
    from studio.editors import PolygonEditor

    page = "lem06_polygon_geometry.md"
    model = _load(os.path.join(_MODELS, "xslope_sloping_bottom.xlsx"))
    rings = [_taught(page, ["x (ft)", "y (ft)"], 0),
             _taught(page, ["x (ft)", "y (ft)"], 1)]
    editor = PolygonEditor()
    dlg = editor.build(dict(model, polygons=[], ssr_zones=[], refine_zones=[]), None)
    lines = _xy_lines(dlg, rings)
    out = _fail(len(lines) == 2, f"LEM-6: pasted {len(lines)} polygons")
    for n, (got, printed, want) in enumerate(zip(lines, rings, model["polygons"])):
        coords = list(want["polygon"].exterior.coords)[:-1]     # drop the closing dup
        out += _fail(len(got["coords"]) == len(coords),
                     f"LEM-6 polygon {n + 1}: {len(got['coords'])} vertices pasted, "
                     f"{len(coords)} in the completed model")
        for (gx, gy), cell, (wx, wy) in zip(got["coords"], printed, coords):
            out += _fail(_matches(gx, cell[0], wx) and _matches(gy, cell[1], wy),
                         f"LEM-6 polygon {n + 1}: pasted ({gx}, {gy}) against "
                         f"({wx}, {wy})")
    return out


#: The header row every tutorial's materials table carries — the 'mat' worksheet's
#: own, from the first column a reader fills through the last one any of these pages
#: teaches. The sheet's leading 'mat' column is not in it: that column is prefilled
#: with the row number in the template, and the materials editor's first data column
#: is 'name', so a block starting one column earlier lands every value one field to
#: the right (the same reason the circles tables start at Xo rather than at #).
_MAT_HEADERS = ["name", "γ", "γsat", "option", "c", "φ", "c/p", "r-elev", "d",
                "psi", "t_cut", "E", "ν", "u"]
#: The editor field each of those columns is, in the same order.
_MAT_KEYS = ["name", "gamma", "gamma_sat", "option", "c", "phi", "cp", "r_elev",
             "d", "psi", "t_cut", "E", "nu", "u"]
#: The prefix a page with no pore pressures prints — the table ends at φ because
#: everything to its right is either blank or the editor's own defaults, and the
#: default the truncation leans on (u = 'none' on a new row) is asserted below.
_MAT_HEADERS_DRY = _MAT_HEADERS[:6]


def _materials_leg(label, page, model_path, occurrence=0, headers=None):
    """One page's materials table, pasted into the real materials editor.

    The table is written as a contiguous run of the destination's columns, blanks
    included, because that is the only shape a single rectangular copy can have:
    ``u`` is eight columns right of ``f``, so a table that listed only the values it
    teaches would land its pore-pressure option in ``c/p``. Both halves are checked
    here — a filled cell against the completed model's own value, and a blank cell
    against the editor, which must come back holding nothing.

    A blank is NOT checked against the model, because a tutorial teaches the LEM
    inputs and some of these models also carry FEM ones (``E`` and ``nu`` on LEM-5's
    soils). The claim under test is the page's: paste this block and the material
    rows the page teaches are the rows you get. What a blank IS checked against is a
    cell nobody touched, read out of the same editor — an untouched numeric field
    comes back as None or 0.0 depending on whether its zero is meaningful, and the
    distinction belongs to the editor rather than to this file.
    """
    from studio.editors import MaterialsEditor, _mat_dim_keys, _new_material

    headers = headers or _MAT_HEADERS
    printed = _taught(page, headers, occurrence)
    model = _load(model_path)
    editor = MaterialsEditor()
    dlg = editor.build(dict(model, materials=[]), None)
    # Pin the usage toggles to the app default (all shown): the paste maps by
    # visible column position, so the machine's remembered toggle state would
    # otherwise decide whether a 14-column block lands straight.
    for cb in (getattr(dlg, "_toggles", None) or {}).values():
        cb.setChecked(True)
    _paste(dlg._table, _tsv(printed))
    landed = dict(model, materials=[])
    editor.apply(landed, dlg)
    rows = landed["materials"]

    # The same-width block with only its first cell filled: every other field then
    # holds what this editor reads a PASTED blank back as, which is what the page's
    # empty cells are. It is not the same as an untouched cell — a blank clears the
    # field — and the value differs by field type, None where a zero would have
    # meant something and 0.0 where it would not.
    probe = _new_table(MaterialsEditor.FIELDS, new_row=_new_material,
                       dim_rule=_mat_dim_keys)
    _paste(probe, _tsv([["blank"] + [""] * (len(headers) - 1)]))
    untouched = probe.result_rows()[0]

    n = len(printed)
    out = _fail(_summary(dlg._table)
                == "Pasted %d %s × %d columns." % (n, "row" if n == 1 else "rows",
                                                   len(headers)),
                f"{label}: the status line read {_summary(dlg._table)!r}")
    out += _fail(len(rows) == len(model["materials"]),
                 f"{label}: the page's table built {len(rows)} materials, "
                 f"the completed model has {len(model['materials'])}")
    for i, (got, cells, want) in enumerate(zip(rows, printed, model["materials"])):
        for key, cell in zip(_MAT_KEYS, cells):
            if cell == "":
                out += _fail(got[key] == untouched[key],
                             f"{label}: row {i + 1} {key} came back {got[key]!r} "
                             f"from a blank cell, not {untouched[key]!r}")
            else:
                out += _fail(_matches(got[key], cell, want[key]),
                             f"{label}: row {i + 1} {key} pasted as {got[key]!r} "
                             f"from {cell!r}; the model has {want[key]!r}")
        if len(headers) < len(_MAT_HEADERS):
            # A truncated table is sound only because nothing right of φ needed
            # entering — which for the pore-pressure option means the new-row
            # default is doing the work the page says it does.
            out += _fail(got["u"] == "none",
                         f"{label}: row {i + 1} u came back {got['u']!r} on a "
                         f"page whose table ends at φ; the truncation is only "
                         f"honest if the editor's default is 'none'")
    return out


def test_lem01_materials():
    return _materials_leg("LEM-1 materials", "lem01_simple_embankment.md",
                          os.path.join(_MODELS, "xslope_simple_embankment.xlsx"),
                          headers=_MAT_HEADERS_DRY)


def test_lem03_materials():
    return _materials_leg("LEM-3 materials", "lem03_layered_slope.md",
                          os.path.join(_MODELS, "xslope_simple_mult_layers.xlsx"),
                          headers=_MAT_HEADERS_DRY)


def test_lem04_materials():
    """LEM-4's three soils — the first page whose rows fill BOTH unit-weight columns
    and set ``u`` to ``piezo``, which is what makes the columns between ``φ`` and
    ``u`` load-bearing rather than decorative."""
    return _materials_leg("LEM-4 materials", "lem04_water_in_the_slope.md",
                          os.path.join(_MODELS, "xslope_method_slices_problem.xlsx"))


def test_w02_materials():
    """W-2's three soils — the only taught materials table whose model came in
    through an importer rather than being typed. A DXF carries no properties at
    all, so this block is the whole of what the reader supplies, and the page is
    the only place the three rows exist."""
    return _materials_leg("W-2 materials", "w02_import.md",
                          os.path.join(_REPO, "docs", "tutorials", "files",
                                       "w02_section_imported.xlsx"))


def test_lem05_materials():
    return _materials_leg("LEM-5 materials", "lem05_weak_layer_noncircular.md",
                          os.path.join(_MODELS, "xslope_noncircular.xlsx"))


def test_lem06_materials():
    return _materials_leg("LEM-6 materials", "lem06_polygon_geometry.md",
                          os.path.join(_MODELS, "xslope_sloping_bottom.xlsx"),
                          headers=_MAT_HEADERS_DRY)


def test_lem08_materials():
    return _materials_leg("LEM-8 materials", "lem08_reinforced_slope.md",
                          os.path.join(_MODELS, "xslope_reinforce.xlsx"),
                          headers=_MAT_HEADERS_DRY)


def test_lem09_materials():
    return _materials_leg("LEM-9 materials", "lem09_tieback_wall.md", LEM09_MODEL,
                          headers=_MAT_HEADERS_DRY)


#: LEM-7 teaches a strength-option EDIT rather than a material build: the block is
#: the three adjacent mat columns option/c/φ, pasted onto a row the file already
#: carries. The header run is contiguous, so a rectangular copy still lands.
_MAT_HEADERS_STRENGTH = ["option", "c", "φ"]
#: Part C's ratio edit runs one column further, to c/p, which sits right of φ in the
#: Table view and the sheet: a block printed without its φ column puts the ratio
#: into φ.
_MAT_HEADERS_RATIO = ["option", "c", "φ", "c/p"]
#: The material key behind each printed strength header.
_STRENGTH_KEYS = {"option": "option", "c": "c", "φ": "phi", "c/p": "cp"}

#: How close a pasted model's answer must come to the number the page prints.
#: It is the tutorial test tags' line: a page number is re-recorded when the
#: solver moves it by 0.005 or more, and left as printed when it moves less. A
#: block that lands in the wrong column, drops a digit, or names the wrong
#: option moves the answer far more than that.
_PAGE_TOL = 0.005


def _strength_edit_leg(label, page, model_path, row, was, method, num_slices,
                       expected_fs, occurrence=0, headers=_MAT_HEADERS_STRENGTH,
                       also=()):
    """One of LEM-7's strength-option edits, pasted onto the real material row.

    The page ships the model in its PRE-edit state, so — unlike every other
    materials leg — there is no completed file to compare the pasted values
    against, and comparing them to themselves would check nothing. Three claims
    are checked instead, and each of them can fail:

    * The row's option in the shipped file is still ``was``. A page teaching a
      change from `pow` to `mc` stops being true the moment the file it ships
      already holds `mc`.
    * The block lands in its own columns (option, c and φ, and c/p for a ratio)
      and nowhere else — every other field on the row comes back exactly as the
      file had it, which is what makes a slice of the row safe to print.

    ``also`` names further ``(row, was)`` pairs the same block is pasted onto, for
    a page that makes one edit on two materials.
    * The pasted model reproduces ``expected_fs``, the factor of safety the page
      prints beside the figure for the edited state, within ``_PAGE_TOL``.
      That is the oracle: a block that lands in the wrong columns, drops
      a digit or names the wrong option moves the answer.
    """
    from studio.editors import MaterialsEditor
    from xslope.search import circular_search

    printed = _taught(page, headers, occurrence)
    block = [_STRENGTH_KEYS[h] for h in headers]
    model = _load(model_path)
    targets = [(row, was)] + list(also)
    befores = {r: dict(model["materials"][r]) for r, _w in targets}
    out = []
    for r, w in targets:
        out += _fail(str(befores[r]["option"]).lower() == w,
                     f"{label}: the shipped file's row {r + 1} carries option "
                     f"{befores[r]['option']!r}, but the page teaches an edit "
                     f"from {w!r}")
    out += _fail(len(printed) == 1,
                 f"{label}: the page prints {len(printed)} rows; the edit is one")

    editor = MaterialsEditor()
    dlg = editor.build(model, None)
    for cb in (getattr(dlg, "_toggles", None) or {}).values():
        cb.setChecked(True)
    keys = [f.key for f in MaterialsEditor.FIELDS]
    for r, _w in targets:
        _paste(dlg._table, _tsv(printed), row=r, col=keys.index("option"))
        out += _fail(_summary(dlg._table) == f"Pasted 1 row × {len(headers)} columns.",
                     f"{label}: the status line read {_summary(dlg._table)!r}")

    landed = dict(model)
    editor.apply(landed, dlg)
    for r, _w in targets:
        got, before = landed["materials"][r], befores[r]
        for key, cell in zip(block, printed[0]):
            want = cell if key == "option" else float(cell)
            out += _fail(_matches(got[key], cell, want),
                         f"{label}: row {r + 1}'s {key} came back {got[key]!r} "
                         f"from {cell!r}")
        # Nothing outside the block moved.
        for key in keys:
            if key in block:
                continue
            out += _fail(got[key] == before[key],
                         f"{label}: the block also changed row {r + 1}'s {key}, "
                         f"{before[key]!r} -> {got[key]!r}")

    with contextlib.redirect_stdout(io.StringIO()):
        fs_cache, _, _, _ = circular_search(landed, method,
                                            num_slices=num_slices,
                                            diagnostic=False)
    fs = fs_cache[0]["FS"] if fs_cache else float("nan")
    out += _fail(abs(fs - expected_fs) < _PAGE_TOL,
                 f"{label}: the pasted block searches to {fs:.6f}, not the "
                 f"{expected_fs:.3f} the page prints for it")
    return out


def test_lem07_power_to_mohr_coulomb():
    """Part A's edit: the power-curve clay's row swapped to the fitted Mohr-Coulomb
    envelope, pasted onto the one material the file carries."""
    return _strength_edit_leg(
        "LEM-7 power -> Mohr-Coulomb", "lem07_strength_envelopes.md",
        os.path.join(_MODELS, "xslope_baker_clay.xlsx"), row=0, was="pow",
        method="spencer", num_slices=40, expected_fs=1.518)


def test_lem07_profile_to_constant():
    """Part B's edit: the depth-varying lower clay flattened to one undrained
    strength — the third material row, and the second such block on the page."""
    return _strength_edit_leg(
        "LEM-7 c/p -> constant", "lem07_strength_envelopes.md",
        os.path.join(_MODELS, "xslope_low_clay.xlsx"), row=2, was="cp",
        method="bishop", num_slices=50, expected_fs=1.084, occurrence=1)


def test_lem07_both_clays_to_ratio():
    """Part C's edit: both clays entered as strength ratios, the one block pasted
    onto the lower clay (a `cp` profile in the shipped file) and the middle clay (a
    constant `mc` strength)."""
    return _strength_edit_leg(
        "LEM-7 both clays -> ratio", "lem07_strength_envelopes.md",
        os.path.join(_MODELS, "xslope_low_clay.xlsx"), row=2, was="cp",
        method="bishop", num_slices=50, expected_fs=1.613,
        headers=_MAT_HEADERS_RATIO, also=((1, "mc"),))


def test_lem10_seed_circle():
    """LEM-10 Part A's edit: the file's deep circle replaced by the embankment
    seed. Same shape as LEM-7's legs — the page ships the pre-edit model, so the
    searched factor of safety is the oracle: the page prints 1.299 for the moved
    seed, and a wrong cell or a dropped digit moves it."""
    from studio.editors import CirclesEditor
    from xslope.search import circular_search, file_search_window

    page = "lem10_global_minimum.md"
    _, printed, keys, col, out = _editor_run("LEM-10 seed", page, CirclesEditor,
                                             "Xo", "Depth")
    if out:
        return out
    model = _load(os.path.join(_MODELS, "xslope_mult_min_KEY.xlsx"))
    out = _fail(len(printed) == 1,
                f"LEM-10 seed: the page prints {len(printed)} rows; the edit is one")
    before = model["circles"][0]
    out += _fail(abs(float(before["Xo"]) - float(printed[0][0])) > 1e-9,
                 "LEM-10 seed: the shipped circle already sits at the page's "
                 "seed — the page teaches a change")

    editor = CirclesEditor()
    dlg = editor.build(model, None)
    _paste(dlg._editable, _tsv(printed), row=0, col=col)
    out += _fail(_summary(dlg._editable) == _pasted(1, len(keys)),
                 f"LEM-10 seed: the status line read {_summary(dlg._editable)!r}")
    landed = dict(model)
    editor.apply(landed, dlg)
    with contextlib.redirect_stdout(io.StringIO()):
        fs_cache, _, _, _ = circular_search(landed, "spencer", num_slices=40,
                                            diagnostic=False,
                                            **file_search_window(landed))
    fs = fs_cache[0]["FS"] if fs_cache else float("nan")
    out += _fail(abs(fs - 1.299) < _PAGE_TOL,
                 f"LEM-10 seed: the pasted seed searches to {fs:.6f}, not the "
                 f"1.299 the page prints for it")
    return out


def _reinforcement_leg(label, page, model_path, type_word):
    """One page's two reinforcement blocks pasted into the real editor's table view,
    the way the pages' Studio steps teach it: the Label..y2 table whole at the
    editor's first column, the Type set per line, then the capacity table at Tmax.

    Both tables are found and checked by ``_editor_run``, so each block's columns
    are the live editor's run between its first and last header, and its anchor
    column is wherever the editor has its first header now. Both are also held to
    the completed model's reinforce sheet, cell for cell. Then every field the two
    blocks carry is measured against the loaded model, blanks included, and Type,
    Dir and Appl against the model's own — the reader types none but the Type."""
    from studio.editors import ReinforcementEditor

    model = _load(model_path)
    e_head, ends, e_keys, e_col, out = _editor_run(
        f"{label} endpoints", page, ReinforcementEditor, "Label", "y2")
    c_head, caps, c_keys, c_col, bad = _editor_run(
        f"{label} capacities", page, ReinforcementEditor, "Tmax", "Spacing")
    out += bad
    out += _sheet_cells(f"{label} endpoints", e_head, ends, model_path, "reinforce")
    out += _sheet_cells(f"{label} capacities", c_head, caps, model_path, "reinforce")
    if out:
        return out
    editor = ReinforcementEditor()
    dlg = editor.build(dict(model, reinforcement_lines=[]), None)
    dlg.set_view_mode("table")
    dlg._table.apply_usage_filter({"lem", "fem"})
    keys = [f.key for f in ReinforcementEditor.FIELDS]
    _paste(dlg._table, _tsv(ends), row=0, col=e_col)
    out += _fail(_summary(dlg._table) == _pasted(len(ends), len(e_keys)),
                 f"{label}'s endpoint block reported {_summary(dlg._table)!r}")
    _paste(dlg._table, _tsv([[type_word]] * len(ends)), row=0,
           col=keys.index("type"))
    _paste(dlg._table, _tsv(caps), row=0, col=c_col)
    out += _fail(_summary(dlg._table) == _pasted(len(caps), len(c_keys)),
                 f"{label}'s capacity block reported {_summary(dlg._table)!r}")
    landed = dict(model, reinforcement_lines=[])
    dlg.accept()
    editor.apply(landed, dlg)
    rows = landed["reinforcement_lines"]
    want = model["reinforcement_lines"]
    out += _compare(f"{label} labels and endpoints", rows, ends, want, e_keys)
    out += _compare(f"{label} capacities", rows, caps, want, c_keys)
    for i, (got, w) in enumerate(zip(rows, want)):
        for k in ("type", "dir", "appl"):
            out += _fail(str(got[k]).lower() == str(w[k]).lower(),
                         f"{label} line {i + 1} {k}: pasted {got[k]!r}, the model "
                         f"has {w[k]!r} — neither Dir nor Appl is typed by the reader")
    return out


def test_lem08_reinforcement_blocks():
    """LEM-8's six geogrid layers."""
    return _reinforcement_leg("LEM-8", "lem08_reinforced_slope.md",
                              os.path.join(_MODELS, "xslope_reinforce.xlsx"),
                              "Geosynthetic")


def test_lem09_tieback_blocks():
    """LEM-9's two tiebacks. This is the leg the preset is FOR: the page says picking
    Tieback answers Dir and Appl, vp049 carries dir='axial', appl='active' on both
    lines, and a reader who never types either has to land on exactly that, or the
    page teaches a model different from the one it publishes results for."""
    return _reinforcement_leg("LEM-9", "lem09_tieback_wall.md", LEM09_MODEL,
                              "Tieback")


def test_lem09_pile_row():
    """LEM-9's soldier pile: one table, pasted whole into the live piles editor at
    its first column, and held three ways, none of them to a list kept here.

    * Its columns are the editor's own run from Label to S (``_editor_run``). A
      column the page prints that the editor does not have — the pile force angle,
      which the editor derives from the pile's axis — fails here rather than being
      stepped over.
    * Its cells are vp049's piles sheet, cell for cell (``_sheet_cells``): the file
      holds ``Active`` under Appl, and a page printing that cell empty describes a
      different file even though the loader reads both as active.
    * Every field of the pile the block builds is the completed model's — the
      columns the table carries to the precision it prints them, and every column
      past S, which the table leaves to the editor, at the value the model has, so
      stopping the table at S is only right while the editor's defaults are what
      the model holds. The derived force angle is included."""
    from studio.editors import PilesEditor

    page = "lem09_tieback_wall.md"
    head, rows, keys, col, out = _editor_run("LEM-9 pile", page, PilesEditor,
                                             "Label", "S")
    out += _sheet_cells("LEM-9 pile", head, rows, LEM09_MODEL, "piles")
    if out:
        return out
    model = _load(LEM09_MODEL)
    editor = PilesEditor()
    dlg = editor.build(dict(model, pile_lines=[]), None)
    dlg.set_view_mode("table")
    dlg._table.apply_usage_filter({"lem", "fem"})
    _paste(dlg._table, _tsv(rows), row=0, col=col)
    out += _fail(_summary(dlg._table) == _pasted(len(rows), len(keys)),
                 f"LEM-9's pile row reported {_summary(dlg._table)!r}")
    landed = dict(model, pile_lines=[])
    dlg.accept()
    editor.apply(landed, dlg)
    out += _compare("LEM-9 pile", landed["pile_lines"], rows, model["pile_lines"],
                    keys)
    rest = [f.key for f in PilesEditor.FIELDS if f.key not in keys] + ["theta_p"]
    for i, (got, want) in enumerate(zip(landed["pile_lines"], model["pile_lines"])):
        for k in rest:
            out += _fail(_same(got.get(k), want.get(k)),
                         f"LEM-9 pile: row {i + 1} {k} came back {got.get(k)!r} "
                         f"from the page's row; the completed model has "
                         f"{want.get(k)!r}")
    return out


def test_lem12_pile_rows():
    """LEM-12's two pile rows: the full table the page reads the shipped file by,
    pasted whole into the live piles editor at its first column.

    * Its columns are the editor's own run from Label to Mcap (``_editor_run``),
      which is every column a limit equilibrium run reads; the page names the five
      past Mcap as the finite element ones its LEM view hides.
    * Its cells are xslope_piles.xlsx's piles sheet, cell for cell
      (``_sheet_cells``): a blank H where the file has a blank H (the blank is
      what selects the Ito & Matsui force), and the file's Appl word.
    * Every pile the block builds is the completed model's on the columns the
      table carries, to the precision it prints them, and on the force angle the
      editor derives from the axis. The finite element columns past Mcap are not
      compared: the table stops at the LEM view by design, and the file's E is
      there for Tutorial FEM-4."""
    from studio.editors import PilesEditor

    page = "lem12_piles.md"
    model_path = os.path.join(_MODELS, "xslope_piles.xlsx")
    head, rows, keys, col, out = _editor_run("LEM-12 piles", page, PilesEditor,
                                             "Label", "Mcap")
    out += _sheet_cells("LEM-12 piles", head, rows, model_path, "piles")
    if out:
        return out
    model = _load(model_path)
    editor = PilesEditor()
    dlg = editor.build(dict(model, pile_lines=[]), None)
    dlg.set_view_mode("table")
    dlg._table.apply_usage_filter({"lem", "fem"})
    _paste(dlg._table, _tsv(rows), row=0, col=col)
    out += _fail(_summary(dlg._table) == _pasted(len(rows), len(keys)),
                 f"LEM-12's pile rows reported {_summary(dlg._table)!r}")
    landed = dict(model, pile_lines=[])
    dlg.accept()
    editor.apply(landed, dlg)
    out += _compare("LEM-12 piles", landed["pile_lines"], rows, model["pile_lines"],
                    keys)
    for i, (got, want) in enumerate(zip(landed["pile_lines"], model["pile_lines"])):
        out += _fail(_same(got.get("theta_p"), want.get("theta_p")),
                     f"LEM-12 piles: row {i + 1} theta_p came back "
                     f"{got.get('theta_p')!r} from the page's row; the completed "
                     f"model has {want.get('theta_p')!r}")
    return out


def test_lem12_stated_pile_force():
    """LEM-12's edit: the pile force stated instead of computed, pasted into the
    piles editor's H column.

    Same shape as LEM-7's strength legs and LEM-11's σ block — the page ships the
    model in its PRE-edit state (H blank on both rows, which is what selects the
    Ito & Matsui calculation), so the pasted cells have nothing in the file to be
    compared against and the oracle has to be an OUTPUT the edit moves. Two are
    checked, because the page's whole argument is that they differ:

    * On the auto search's own critical circle, one solve and no search, the
      stated force reproduces the computed one — the page prints 1.842 for both,
      and a block landing one column over would not.
    * Searched, the stated force settles somewhere else — the page prints 1.752,
      which is the number a frozen force produces and the computed force does
      not.
    """
    from studio.editors import PilesEditor
    from xslope.search import circular_search
    from xslope.slice import generate_slices
    from xslope.solve import solve_selected

    page = "lem12_piles.md"
    _, printed, _, _, out = _editor_run("LEM-12 stated H", page, PilesEditor,
                                        "H", "H")
    if out:
        return out
    model = _load(os.path.join(_MODELS, "xslope_piles.xlsx"))
    before = [dict(p) for p in model["pile_lines"]]
    out = _fail(len(printed) == len(before),
                f"LEM-12 stated H: the page prints {len(printed)} rows; the file "
                f"carries {len(before)} piles")
    out += _fail(all(p["H"] is None for p in before),
                 "LEM-12 stated H: the shipped file already states a pile force — "
                 "the page teaches a change from blank")

    editor = PilesEditor()
    dlg = editor.build(model, None)
    dlg.set_view_mode("table")
    dlg._table.apply_usage_filter({"lem", "fem"})
    keys = [f.key for f in PilesEditor.FIELDS]
    _paste(dlg._table, _tsv(printed), row=0, col=keys.index("H"))
    out += _fail(_summary(dlg._table) == "Pasted 2 rows × 1 column.",
                 f"LEM-12 stated H: the status line read {_summary(dlg._table)!r}")

    landed = dict(model)
    dlg.accept()
    editor.apply(landed, dlg)
    for i, (got, cell) in enumerate(zip(landed["pile_lines"], printed)):
        out += _fail(got["H"] is not None
                     and _matches(got["H"], cell[0], float(cell[0])),
                     f"LEM-12 stated H: pile {i + 1} came back H = {got['H']!r} "
                     f"from {cell[0]!r}")
        for key in ("x1", "y1", "x2", "y2", "D_pile", "S", "V_cap", "M_cap"):
            out += _fail(got[key] == before[i][key],
                         f"LEM-12 stated H: the block also changed pile {i + 1}'s "
                         f"{key}, {before[i][key]!r} -> {got[key]!r}")
    if out:
        # A block that did not land where the page says it does is reported as
        # that, rather than as whatever the solver makes of the wrong model.
        return out

    # The circle the page's held comparison is made on: the auto search's own
    # critical surface, found here rather than hard-coded so the leg fails if the
    # search moves rather than quietly comparing against a stale circle.
    with contextlib.redirect_stdout(io.StringIO()):
        fs_cache, _, _, _ = circular_search(_load(os.path.join(
            _MODELS, "xslope_piles.xlsx")), "spencer", num_slices=40,
            diagnostic=False)
    crit = fs_cache[0] if fs_cache else None
    out += _fail(crit is not None and abs(crit["FS"] - 1.842) < _PAGE_TOL,
                 f"LEM-12 stated H: the computed-force search gives "
                 f"{crit['FS'] if crit else float('nan'):.6f}, not the 1.842 the "
                 f"page prints")
    circle = {"Xo": crit["Xo"], "Yo": crit["Yo"], "Depth": crit["Depth"],
              "R": crit["Yo"] - crit["Depth"]}
    with contextlib.redirect_stdout(io.StringIO()):
        ok, res = generate_slices(landed, circle=circle, num_slices=40)
        held = solve_selected("spencer", res[0]) if ok else res
    out += _fail(ok and not isinstance(held, str)
                 and abs(held["FS"] - 1.842) < _PAGE_TOL,
                 f"LEM-12 stated H: on the search's own circle the stated force "
                 f"gives {held['FS'] if ok and not isinstance(held, str) else held}, "
                 f"not the 1.842 the page prints for both ways of entering it")

    with contextlib.redirect_stdout(io.StringIO()):
        fs_stated, _, _, _ = circular_search(landed, "spencer", num_slices=40,
                                             diagnostic=False)
    fs = fs_stated[0]["FS"] if fs_stated else float("nan")
    out += _fail(abs(fs - 1.752) < _PAGE_TOL,
                 f"LEM-12 stated H: the stated-force search gives {fs:.6f}, not "
                 f"the 1.752 the page prints for it")
    return out


def test_lem11_sigma_block():
    """LEM-11's edit: the mat sheet's two-column Standard Deviations block, with
    the cohesion's σ halved.

    Same shape as LEM-7's strength legs — the page ships the model in its PRE-edit
    state, so the pasted values have nothing in the file to be compared against and
    the oracle has to be an OUTPUT the edit moves. Here that is the reliability
    index: the page prints β = 1.545 for the edited model, and a block that lands
    one column over, drops a digit, or never lands at all moves it.

    Never landing at all is the failure worth naming, because it is silent.
    The σ(γ) and σ(c) block's ``usage="rel"`` columns are hidden until the materials
    editor's **Reliability** toggle is ticked, and a paste does not fill a hidden
    column (``test_hidden_columns_are_not_filled``) — so a reader who skips the
    page's first step pastes the block, is told it pasted, and gets the pre-edit
    0.949. The toggle is ticked here the way the page tells the reader to tick it,
    and it is β rather than the status line that would notice if it were not.
    """
    from studio.editors import MaterialsEditor
    from xslope.reliability import reliability_taylor

    page = "lem11_reliability.md"
    printed = _taught(page, ["σ(γ)", "σ(c)"])
    model = _load(os.path.join(_MODELS, "xslope_reliability.xlsx"))
    before = model["materials"][0]
    out = _fail(len(printed) == 1,
                f"LEM-11 σ block: the page prints {len(printed)} rows; the edit "
                f"is one")
    out += _fail(abs(float(before["sigma_c"]) - float(printed[0][1])) > 1e-9,
                 "LEM-11 σ block: the shipped file already carries the page's "
                 "σ(c) — the page teaches a change")

    editor = MaterialsEditor()
    dlg = editor.build(model, None)
    for tag, cb in (getattr(dlg, "_toggles", None) or {}).items():
        cb.setChecked(tag in ("lem", "rel"))
    keys = [f.key for f in MaterialsEditor.FIELDS]
    _paste(dlg._table, _tsv(printed), row=0, col=keys.index("sigma_gamma"))
    out += _fail(_summary(dlg._table) == "Pasted 1 row × 2 columns.",
                 f"LEM-11 σ block: the status line read {_summary(dlg._table)!r}")

    landed = dict(model)
    editor.apply(landed, dlg)
    got = landed["materials"][0]
    for key, cell in zip(("sigma_gamma", "sigma_c"), printed[0]):
        out += _fail(_matches(got[key], cell, float(cell)),
                     f"LEM-11 σ block: {key} came back {got[key]!r} from {cell!r}")
    for key in keys:                       # nothing outside the two-column block
        if key in ("sigma_gamma", "sigma_c"):
            continue
        out += _fail(got[key] == before[key],
                     f"LEM-11 σ block: the block also changed {key}, "
                     f"{before[key]!r} -> {got[key]!r}")

    with contextlib.redirect_stdout(io.StringIO()):
        ok, res = reliability_taylor(landed, "spencer", debug_level=-1)
    beta = res["beta_ln"] if ok else float("nan")
    out += _fail(ok and abs(beta - 1.545) < _PAGE_TOL,
                 f"LEM-11 σ block: the pasted block gives β = {beta:.6f}, not the "
                 f"1.545 the page prints for it")
    out += _fail(ok and abs(res["F_MLV"] - 1.359) < _PAGE_TOL,
                 f"LEM-11 σ block: the pasted block moved the factor of safety to "
                 f"{res.get('F_MLV', float('nan')):.6f}; the page's whole point is "
                 f"that a σ edit leaves it at 1.359")
    return out


CHECKS = [
    ("a block fills an empty table, growing rows",
     test_paste_fills_an_empty_table_and_grows_rows),
    ("a block lands at the anchor cell", test_paste_lands_inside_an_existing_table),
    ("choice columns match case-insensitively",
     test_choice_columns_match_without_regard_to_case),
    ("extra columns are dropped and counted",
     test_extra_columns_are_dropped_and_counted),
    ("hidden columns are not filled", test_hidden_columns_are_not_filled),
    ("read-only cells are skipped", test_read_only_cells_are_skipped),
    ("a pasted option defines its row", test_a_pasted_option_defines_the_row),
    ("mat graying: sheet = Studio = engine", test_mat_graying_agrees),
    ("circles graying: sheet = Studio = engine", test_circles_graying_agrees),
    ("polygon graying: sheet = Studio = engine", test_polygon_graying_agrees),
    ("reinforce graying: sheet = Studio = engine", test_reinforce_graying_agrees),
    ("graying rules cover their dropdowns", test_graying_rules_cover_their_dropdowns),
    ("the form grays d and ψ but for mc", test_the_material_form_grays_d_and_psi),
    ("a pasted rounding keeps the stored value",
     test_a_pasted_rounding_keeps_the_stored_value),
    ("a paste is one edit", test_paste_notifies_once),
    ("copy round-trips through paste", test_copy_round_trips),
    ("Delete empties the selected cells", test_delete_empties_the_selected_cells),
    ("Delete on a plain grid", test_delete_on_a_plain_grid),
    ("a cell editor keeps the cell's alignment",
     test_a_cell_editor_keeps_the_cell_alignment),
    ("an empty table has room for its first row",
     test_an_empty_table_has_room_for_its_first_row),
    ("Tab past the last cell adds a row", test_tab_past_the_last_cell_adds_a_row),
    ("Tab past the last cell of a plain grid",
     test_tab_past_the_last_cell_of_a_plain_grid),
    ("the material form waits for a material",
     test_the_material_form_waits_for_a_material),
    ("the Polygons window matches the Profile lines window",
     test_the_polygon_window_matches_the_profile_window),
    ("cancel discards a paste", test_cancel_discards_a_paste),
    ("the reinforcement two-block paste", test_the_reinforcement_two_block_paste),
    ("the support editors' columns are the sheets'",
     test_the_support_editors_columns_are_the_worksheets),
    ("a picked Type fills Dir and Appl", test_type_preset_fills_dir_and_appl),
    ("a pasted Type fills Dir and Appl", test_a_pasted_type_fills_dir_and_appl),
    ("the list view fills Dir and Appl too",
     test_the_list_view_fills_dir_and_appl_too),
    ("LEM-1 materials", test_lem01_materials),
    ("LEM-3 materials", test_lem03_materials),
    ("LEM-4 materials", test_lem04_materials),
    ("LEM-5 materials", test_lem05_materials),
    ("W-2 materials", test_w02_materials),
    ("LEM-6 materials", test_lem06_materials),
    ("LEM-7 power -> Mohr-Coulomb", test_lem07_power_to_mohr_coulomb),
    ("LEM-7 c/p -> constant", test_lem07_profile_to_constant),
    ("LEM-7 both clays -> ratio", test_lem07_both_clays_to_ratio),
    ("LEM-10 seed circle", test_lem10_seed_circle),
    ("LEM-11 σ block", test_lem11_sigma_block),
    ("LEM-12 pile rows", test_lem12_pile_rows),
    ("LEM-12 stated pile force", test_lem12_stated_pile_force),
    ("LEM-8 materials", test_lem08_materials),
    ("LEM-9 materials", test_lem09_materials),
    ("LEM-3 profile lines and circles", test_lem03_profile_lines_and_circles),
    ("LEM-4 piezometric line", test_lem04_piezometric_line),
    ("LEM-5 non-circular surface", test_lem05_noncircular_surface),
    ("LEM-6 polygon rings", test_lem06_polygon_rings),
    ("LEM-8 reinforcement blocks", test_lem08_reinforcement_blocks),
    ("LEM-9 tieback blocks", test_lem09_tieback_blocks),
    ("LEM-9 pile row", test_lem09_pile_row),
]


@studio_settings.isolated
def run():
    """Every check; returns a list of failure strings (empty = pass)."""
    try:
        import PySide6                                    # noqa: F401
    except Exception:
        print("table paste: PySide6 not installed — skipped.")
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
    if "graying_probe" in sys.modules:
        sys.modules["graying_probe"].cleanup()       # its scratch workbooks
    return failures


def main():
    print("table paste:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll table paste checks passed.")


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    try:
        from PySide6.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
    except Exception:
        pass
    main()
