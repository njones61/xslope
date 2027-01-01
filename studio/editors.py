"""Input editors — modal dialogs launched from the Inputs tree (Phase 2).

Each editable ``slope_data`` category has a small ``CategoryEditor`` that builds a
dialog from the current data and writes the edited values back. Most categories
reuse the generic ``TableEditorDialog`` (a column spec + add/remove rows);
scalars use ``FormEditorDialog``. Editors only expose the commonly-edited fields
of each record and **preserve any unshown keys** (e.g. material reliability
sigmas), so a round-trip through an editor never drops data.
"""

from __future__ import annotations

import copy
import math
import sys

from PySide6.QtCore import QEvent, QObject, Qt, QTimer
from PySide6.QtGui import QColor, QIcon, QKeySequence, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QButtonGroup, QCheckBox, QComboBox, QDialog,
    QDialogButtonBox, QFormLayout, QFrame, QGridLayout, QGroupBox, QHBoxLayout, QHeaderView,
    QLabel, QLineEdit, QListWidget, QListWidgetItem, QMessageBox, QPushButton,
    QScrollArea, QSplitter, QSplitterHandle, QStackedWidget, QStyle, QStyledItemDelegate,
    QStyleOptionGroupBox, QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget,
)

# Point-to-polyline distance shared with the Inputs-canvas hit-tester — reused by the
# preview-pane pick resolvers so a click resolves against the same geometry.
from .picking import _line_dist
# The polygon-overlay vocabulary lives with the loader; the Studio imports it rather
# than restating it, so the Type words, the sentinel codes and their display strings
# can never drift. Same for the reinforcement support-type presets: the table the
# Type column fills Dir/Appl from is the loader's, which is the sheet's.
from xslope.fileio import (POLYGON_TYPE_WORDS, REINFORCE_TYPE_PRESETS,
                           SEARCH_WINDOW_KEYS, SSR_ZONE_LABELS, SSR_ZONE_SENTINELS)
# Which joint rows belong to one generated set — the joints editor's Remove set
# groups by the library's own rule, so it can never disagree with sets_in or with
# the network dialog's refusal of a name already in use.
from xslope.joints import set_name
# The exit face as pieces, and back: the seep bc editor lists one row per piece.
from xslope.seep import exit_faces, exit_face_value

# Header colors: which analysis reads a column, in the input template's own colors,
# so a column is the same color on the sheet and in the editor. Black (no tag) is
# identity and geometry; green is LEM only, red is read by LEM and FEM both, blue
# is FEM only. Seepage takes the mat sheet's dark purple. Reliability stays gold:
# the sheet's gray for its standard deviations reads as a disabled control on a
# toggle. See Field.color_tag for how a field gets its class.
USAGE_COLOR = {"lem": "#3b7d23", "both": "#c00000", "fem": "#0432ff",
               "seep": "#78206e", "rel": "#9a7d0a"}
USAGE_NAME = {"lem": "LEM only", "both": "LEM & FEM", "fem": "FEM only",
              "seep": "Seepage only", "rel": "Reliability"}
# Short labels for the show/hide toggles at the top of an editor.
USAGE_TOGGLE_LABEL = {"lem": "LEM", "fem": "FEM", "seep": "Seepage", "rel": "Reliability"}


# --------------------------------------------------------------------------- #
# Numeric display
#
# Significant digits an editor shows a stored number to. Inputs are typed, computed
# from typed geometry (a circle's R from its intercept point) or generated, and the
# computed ones arrive as full-precision floats: 41.23105625617661 is the radius from
# (10, 40) to (0, 0), and printing it that way is how a coordinate table turns into a
# wall of noise. Six digits is more than any of these inputs carries physically, and
# the stored value is never touched — Field.read_text hands back the number the cell
# was FILLED from whenever the text is still the rendering of it, so a rounding can
# only ever be seen, never saved.
#
# (The transient dialog's own _tseep_fmt shows as many digits as the number takes. It
# edits its values in place with no stored original to fall back on, so its display has
# to be lossless; here the original is kept, which is what buys the shorter one.)
#
# The digits are capped; the NOTATION is chosen by magnitude. A plain %g switches to
# an exponent as soon as a value needs more than the significant digits it is allowed
# -- which turns a Young's modulus of 2088500 into 2.0885e+06, an engineering input
# rewritten as physics notation. 101 of the 312 corpus models carry at least one such
# value. Inside the window below, the value is written out in full; outside it -- a
# hydraulic conductivity of 7e-05, a modulus in the billions -- an exponent is what
# anyone would write by hand anyway.
# --------------------------------------------------------------------------- #
_DISPLAY_SIG_DIGITS = 6
#: Magnitudes written in full rather than with an exponent. The lower bound is where
#: leading zeros start to outnumber digits; the upper is where a written-out integer
#: stops being readable at a glance.
_DISPLAY_FIXED_RANGE = (1e-4, 1e9)


def _display_number(v):
    """A stored value rendered for a numeric editor widget.

    ``None`` and NaN (the templates' two spellings of "unset") render blank; ints
    render whole; floats render at :data:`_DISPLAY_SIG_DIGITS` significant digits with
    no trailing zeros (``40.0`` -> ``"40"``), written out in full over
    :data:`_DISPLAY_FIXED_RANGE` (``2088500.0`` -> ``"2088500"``, never
    ``"2.0885e+06"``) and with an exponent outside it. A non-number is left to
    ``str``."""
    if v is None:
        return ""
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return str(v)
    if isinstance(v, float) and v != v:            # NaN = unset, never the text "nan"
        return ""
    if isinstance(v, int):
        return str(v)
    if v == 0:
        return "0"
    low, high = _DISPLAY_FIXED_RANGE
    if not low <= abs(v) < high:
        return f"{v:.{_DISPLAY_SIG_DIGITS}g}"
    # Significant digits, spelled out: the decimals left over once the digits before
    # the point have taken their share (none left over for a value in the millions,
    # which is exactly the case a %g would have put an exponent on).
    decimals = max(0, _DISPLAY_SIG_DIGITS - 1 - math.floor(math.log10(abs(v))))
    text = f"{v:.{decimals}f}"
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    return text or "0"


def _unedited(text, stored):
    """True when ``text`` is still exactly what :func:`_display_number` rendered for
    ``stored`` — the widget is showing a display rounding nobody has typed over, so
    the stored value is what must be kept.

    :meth:`Field.read_text` is this rule for a field in a table or a form; this is
    the same rule for the handful of scalar edits that have no Field behind them (the
    max-depth elevation, a seepage BC's head and flux)."""
    return (isinstance(stored, (int, float)) and not isinstance(stored, bool)
            and text == _display_number(stored))


# --------------------------------------------------------------------------- #
# Field spec + dialogs
# --------------------------------------------------------------------------- #
class Field:
    """One editable column/field. kind ∈ {'float','optfloat','int','str','choice','bool'}.

    'optfloat' is an optional float: a blank cell reads back as None (not 0.0), so
    optional fields like a pile's H or capacities stay unset instead of becoming
    zero (which preflight would refuse).

    'bool' is a YES/blank flag, edited through the same combo widget as 'choice' but
    stored as a real Python bool — matching what the loader produces for a YES/blank
    worksheet column. Writing the literal strings back would make the loader reject
    the saved file, so the conversion happens at BOTH ends here.

    ``blank`` overrides the value a blank (or unreadable) numeric cell reads back as,
    for a column whose loader fills a blank with something other than the kind's own
    blank: the Mualem exponent l, which a blank workbook cell loads as 0.5. It is
    also the field's ``default`` unless one is given.

    ``as_typed`` (choice kind only) is for a column whose cell the engine reads
    word by word, blank included, where a cell matching none of the choices must not
    be shown — or saved — as one of them. A blank cell stays blank: the combo selects
    nothing and shows ``blank_text`` (a string, or ``(row, n_rows) -> str`` for a
    blank whose meaning depends on where the row stands) as its grayed placeholder.
    Any other word is shown as typed, as an extra entry of that cell's own combo.
    Either one, left alone, saves the value the row came with."""

    _BLANK = {"float": 0.0, "optfloat": None, "int": 0, "str": "", "choice": "",
              "bool": False}
    # Kinds edited through a QComboBox rather than a line edit.
    COMBO_KINDS = ("choice", "bool")
    # Kinds whose value is a number, and so is display-rounded on the way out and
    # preserved on the way back in (see to_text / read_text).
    NUMERIC_KINDS = ("float", "optfloat", "int")
    _BOOL_CHOICES = ["", "YES"]

    def __init__(self, key, header, kind="float", choices=None, default=None,
                 usage=None, applies=None, tooltip=None, unit=None, blank=None,
                 as_typed=False, blank_text=None):
        self.key = key
        self.header = header
        self.kind = kind
        self.as_typed = bool(as_typed)
        self.blank_text = blank_text
        self.blank = self._BLANK.get(kind) if blank is None else blank
        if default is None and blank is not None:
            default = blank
        # Optional units-plan (phase 4) tag: the name of a ``xslope.units.labels()``
        # dict key (e.g. "stress", "unit_weight", "k"). When the project declares a
        # unit system the form builder appends the corresponding label to the header
        # (" (kPa)"); None leaves the field unlabeled. Purely display — the stored key
        # and the parsed value are untouched.
        self.unit = unit
        # Optional hover help — shown on the table column header and on the list-view
        # cell label/edit. None (the default) leaves the field un-annotated.
        self.tooltip = tooltip
        if kind == "bool" and not choices:
            choices = self._BOOL_CHOICES
        self.choices = [str(c) for c in (choices or [])]
        # `applies`: the set of analyses this field is used in — drives the
        # show/hide column toggles; None = universal (geometry/identity, always
        # shown). `usage`: the single analysis a field is *specific* to — only set
        # when the field belongs to exactly one analysis (shared fields like c/φ
        # have none, and still hide when neither of their analyses is toggled on).
        # The header color comes from `color_tag`, below.
        if applies is None and usage is not None:
            applies = {usage}
        self.applies = frozenset(applies) if applies is not None else None
        self.usage = usage if usage is not None else (
            next(iter(self.applies)) if (self.applies and len(self.applies) == 1) else None)
        # The header-color class (a USAGE_COLOR key): the one analysis the field is
        # specific to, "both" for a field LEM and FEM both read (the template's red
        # columns), or None for identity and geometry (black).
        self.color_tag = self.usage or (
            "both" if self.applies == frozenset({"lem", "fem"}) else None)
        if default is None:
            default = (self.choices[0] if kind == "choice" and self.choices
                       else self._BLANK[kind])
        self.default = default

    def to_text(self, val):
        """``val`` rendered for this field's editor widget (the inverse of
        :meth:`from_text` for the combo kinds).

        Numeric kinds are rendered at :data:`_DISPLAY_SIG_DIGITS` significant digits
        rather than through ``str``, which prints a float's full repr: a radius the
        editor itself computed from an intercept point is stored as
        41.23105625617661 and has no business being *shown* that way. The stored
        value is untouched — :meth:`read_text` is the other half of that promise."""
        if self.kind == "bool":
            return "YES" if val else ""
        if self.kind in self.NUMERIC_KINDS:
            return _display_number(val)
        return "" if val is None else str(val)

    def read_text(self, text, stored):
        """``text`` parsed back to a value — unless it is still exactly what
        :meth:`to_text` rendered for ``stored``, in which case ``stored`` comes back
        untouched.

        This is what makes a display rounding a *display* rounding. A cell showing
        41.2311 for a stored 41.23105625617661 must save the stored number, not the
        rounding; only text the user actually changed may replace the value. Every
        editor reads its widgets back through here, so no editor can round a value
        into the model by being opened and OK'd."""
        if self.kind in self.NUMERIC_KINDS and _unedited(text, stored):
            return stored
        return self.from_text(text)

    def from_text(self, text):
        text = (text or "").strip()
        if self.kind == "bool":
            return text.lower() in ("yes", "true", "1")
        if self.kind in ("float", "optfloat"):
            if text == "" or text.lower() == "none":
                return self.blank
            try:
                return float(text)
            except ValueError:
                return self.blank
        if self.kind == "int":
            try:
                return int(float(text))
            except ValueError:
                return 0
        return text

    def display_header(self, unit_labels=None):
        """The column/field header, with a unit suffix when this field declares a
        ``unit`` and ``unit_labels`` supplies a non-empty label for it.

        ``unit_labels`` is a ``xslope.units.labels()`` dict, or ``None`` for a project
        that declares no unit system. When it is ``None``, or the field has no ``unit``,
        or the label string is empty (e.g. a time-bearing unit with no declared time
        base), the bare header is returned unchanged -- so an undeclared project renders
        byte-identically to today."""
        return _with_unit(self.header, self, unit_labels)


def _with_unit(base, field, unit_labels):
    """``"<base> (<label>)"`` when ``field`` declares a ``unit`` and ``unit_labels`` has
    a non-empty label for it; ``base`` unchanged otherwise (the undeclared/legacy path,
    kept byte-identical to today)."""
    if field is not None and getattr(field, "unit", None) and unit_labels:
        suffix = unit_labels.get(field.unit)
        if suffix:
            return f"{base} ({suffix})"
    return base


def _unit_labels_for(slope_data):
    """The ``xslope.units.labels()`` dict for a project's declared unit system, or
    ``None`` when it declares none.

    Returning ``None`` (rather than the all-empty labels dict) lets every dialog's
    ``unit_labels=None`` default mean "no suffixes" with a single truthiness check, and
    keeps an undeclared project's forms byte-identical to today. When a system is
    declared but no time unit is, the time-bearing labels (k, flowrate) come back empty
    and simply produce no suffix -- the time unit is never guessed."""
    from xslope.units import labels, normalize_unit_system
    system = normalize_unit_system((slope_data or {}).get("unit_system"))
    if system is None:
        return None
    return labels(system, (slope_data or {}).get("time_unit"))


def _length_unit(unit_labels):
    """The length unit ("m", "ft") of a ``_unit_labels_for`` dict, or None."""
    return (unit_labels or {}).get("length") or None


# --------------------------------------------------------------------------- #
# Per-element vs per-unit-width labeling for the reinforcement / pile editors.
#
# The loader divides every reinforcement/pile capacity term (and Area) by the row's
# out-of-plane Spacing (S), so everything internal and every reported output is per
# unit width of slope. The AMBIGUITY is input-side only: a discrete support (a nail
# or anchor, Spacing set) is entered per element and divided by Spacing; a
# geosynthetic (Spacing blank or 1) is entered already per unit width. The list-view
# form makes that explicit per row — the force/capacity/area labels re-word from
# "per element" to "per unit width" as the row's Spacing/S goes set -> blank, and a
# unit string joins the wording only when the project declares a unit system.
# --------------------------------------------------------------------------- #
def _spacing_is_per_element(text):
    """True when a Spacing/S entry means the row's capacities are entered PER ELEMENT.

    Blank (or an explicit ``1``) is the geosynthetic case — the entries are already
    per unit width, so no division happens and the label reads "per unit width".
    Any other positive value is a discrete-support spacing the loader divides by, so
    the entries are per element."""
    t = (text or "").strip()
    if t == "" or t.lower() == "none":
        return False
    try:
        v = float(t)
    except ValueError:
        return False
    return v > 0 and v != 1.0


def _reinf_capacity_unit(unit_labels, quantity, per_element):
    """Unit string for a spacing-scaled reinforcement/pile quantity, or ``""`` when the
    project declares no unit system.

    ``quantity`` is ``"force"`` ([F] / [F/L]), ``"moment"`` ([F·L] / [F·L/L]), or
    ``"area"`` ([L²] / [L²/L]); ``per_element`` picks the per-element vs per-unit-width
    form. Derived from ``xslope.units.labels()``'s ``force_per_len`` (e.g. "kN/m") and
    ``length`` (e.g. "m"), since ``labels()`` carries no bare force/area/moment key --
    a per-unit-width force IS ``force_per_len``, and its numerator is the per-element
    force. The per-unit-width forms keep the ``/L`` explicit (``"m²/m"``, ``"kN·m/m"``)
    rather than dimensionally simplifying, so the label announces the convention."""
    if not unit_labels:
        return ""
    fpl = unit_labels.get("force_per_len", "")      # "kN/m" / "lb/ft"
    length = unit_labels.get("length", "")           # "m" / "ft"
    force = fpl.split("/")[0] if fpl else ""          # "kN" / "lb"
    if quantity == "force":
        return force if per_element else fpl
    if quantity == "moment":
        if not (force and length):
            return ""
        moment = f"{force}·{length}"             # "kN·m"
        return moment if per_element else f"{moment}/{length}"
    if quantity == "area":
        if not length:
            return ""
        return f"{length}²" if per_element else f"{length}²/{length}"
    return ""


def _dynamic_capacity_label(base_header, quantity, unit_labels, per_element):
    """``"<header> (per element[, <unit>])"`` / ``"<header> (per unit width[, <unit>])"``.

    The convention wording always shows; the unit string joins it only when a unit
    system is declared (``unit_labels`` truthy). This is the live label the list-view
    form shows for a spacing-scaled field, rebuilt whenever the row's Spacing changes."""
    convention = "per element" if per_element else "per unit width"
    unit = _reinf_capacity_unit(unit_labels, quantity, per_element)
    inner = f"{convention}, {unit}" if unit else convention
    return f"{base_header} ({inner})"


class FormEditorDialog(QDialog):
    """Simple key/value form for scalar parameters."""

    def __init__(self, title, fields, values, parent=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self._fields = fields
        self._edits = {}
        layout = QVBoxLayout(self)
        form = QFormLayout()
        self._values = dict(values)
        for f in fields:
            edit = QLineEdit(f.to_text(values.get(f.key, f.default)))
            if f.kind in Field.NUMERIC_KINDS:
                edit.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._edits[f.key] = edit
            form.addRow(f.header, edit)
        layout.addLayout(form)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        layout.addWidget(bb)

    def result_values(self):
        return {f.key: f.read_text(self._edits[f.key].text(),
                                   self._values.get(f.key, f.default))
                for f in self._fields}


# --------------------------------------------------------------------------- #
# Table clipboard — a block of cells in, a block of cells out
#
# The inputs of a slope model are tables of numbers, and they nearly always exist
# somewhere else first: a worksheet, a page of coordinates, a set of vertices out
# of a report. Retyping such a block is where a model gains a digit it was never
# given, so every editor table takes a block from the clipboard and fills itself
# from it — the same block a spreadsheet copies, tabs between columns and newlines
# between rows.
#
# Tabs and newlines ONLY: that is what Excel puts on the clipboard and what a table
# copied out of a browser carries, and runs of spaces are what a column of typed
# numbers is padded with, not what separates them.
# --------------------------------------------------------------------------- #
def _parse_clipboard_block(text):
    """Clipboard ``text`` as a list of rows of cell strings, or ``[]`` for nothing
    pastable.

    Tabs separate columns, newlines separate rows (all three line endings), and
    trailing newlines — which every spreadsheet appends to a copied block — are
    dropped rather than read as an empty last row. Rows are left RAGGED: a row with
    fewer cells than its neighbours fills fewer columns rather than blanking the
    rest, so a block whose last column is empty on some rows leaves those cells
    alone.

    The typographic minus (U+2212) that a table copied out of a web page carries is
    read as a hyphen-minus, since ``float`` refuses it and the cell would otherwise
    save as 0 or blank."""
    if not text:
        return []
    body = text.replace("−", "-")
    body = body.replace("\r\n", "\n").replace("\r", "\n").rstrip("\n")
    if body == "":
        return []
    return [line.split("\t") for line in body.split("\n")]


#: Why a cell in a pasted block was not written, in the order the status line lists
#: them. Each is a thing the block asked for that the table will not do.
_PASTE_SKIP_REASONS = ("past the last column", "not a listed choice", "read-only")


def _paste_skip_phrase(counts):
    """"2 past the last column, 1 read-only" — the skipped cells named by reason,
    or "" when nothing was skipped."""
    parts = [f"{counts[r]} {r}" for r in _PASTE_SKIP_REASONS if counts.get(r)]
    return ", ".join(parts)


def _plural(n, noun):
    return f"{n} {noun}" if n == 1 else f"{n} {noun}s"


def _spreadsheet_manners(table):
    """Cell-level selection and type-to-edit on a QTableWidget: typing into the
    current cell starts the edit, a second click opens it, Tab moves along the
    row, and Delete empties the selected cells. Single click never opens an
    editor, so block paste stays on the grid. (Tab past the last cell adds a row
    on a :class:`_TabGrowsTable`.)"""
    table.setSelectionBehavior(QAbstractItemView.SelectItems)
    table.setEditTriggers(
        QAbstractItemView.AnyKeyPressed | QAbstractItemView.EditKeyPressed
        | QAbstractItemView.DoubleClicked | QAbstractItemView.SelectedClicked)
    table.installEventFilter(_ClearKeyFilter(table))


def _is_clear_key(event):
    """Delete, or the delete key of a Mac keyboard (Backspace), pressed alone."""
    return (event.key() in (Qt.Key_Delete, Qt.Key_Backspace)
            and event.modifiers() in (Qt.NoModifier, Qt.KeypadModifier))


def _blank_selected_cells(table):
    """Empty every selected cell that takes typing, as Delete does in a
    spreadsheet, and return how many were emptied. The cell reads afterwards as
    one erased by hand would. A choice cell keeps its entry (a blank is not one of
    its choices), and a read-only or hidden cell keeps its value."""
    n = 0
    for ix in table.selectedIndexes():
        i, j = ix.row(), ix.column()
        if table.isColumnHidden(j) or table.cellWidget(i, j) is not None:
            continue
        it = table.item(i, j)
        if it is None or not (it.flags() & Qt.ItemIsEditable) or not it.text():
            continue
        it.setText("")
        n += 1
    return n


class _ClearKeyFilter(QObject):
    """Delete on a plain grid (one with no owner to tell): its own itemChanged
    handlers hear each emptied cell. Key events reach an open cell editor first,
    so Delete inside a cell being typed in still deletes characters."""

    def eventFilter(self, obj, event):
        if (event.type() == QEvent.KeyPress and _is_clear_key(event)
                and isinstance(obj, QTableWidget)):
            _blank_selected_cells(obj)
            return True
        return super().eventFilter(obj, event)


class _ListDeleteKey(QObject):
    """Delete or Backspace on an editor's list of items removes the selected item,
    as its Remove button does: an item selected in the list is deleted by the key
    as one selected on the preview is (Norm 1027a)."""

    def __init__(self, remove, parent):
        super().__init__(parent)
        self._remove = remove

    def eventFilter(self, obj, event):
        if event.type() == QEvent.KeyPress and _is_clear_key(event):
            self._remove()
            return True
        return super().eventFilter(obj, event)


def _delete_key_removes(lst, remove):
    """Give list ``lst`` the Delete key: ``remove`` takes its selected item."""
    lst.installEventFilter(_ListDeleteKey(remove, lst))


class _AlignedEditDelegate(QStyledItemDelegate):
    """Opens a cell's editor with the cell's own alignment. Qt's default editor is
    a line edit aligned left whatever the cell says, so a right-aligned number
    jumped to the left edge when its cell was opened and back when it closed."""

    def createEditor(self, parent, option, index):
        editor = super().createEditor(parent, option, index)
        align = index.data(Qt.TextAlignmentRole)
        if isinstance(editor, QLineEdit) and align is not None:
            editor.setAlignment(align if isinstance(align, Qt.AlignmentFlag)
                                else Qt.AlignmentFlag(align))
        return editor


class _TabGrowsTable(QTableWidget):
    """A grid where Tab from the last column of the last row adds a row and moves
    into its first cell, as Tab does at the end of a word-processor table. Qt's own
    Tab wraps back to the top-left cell instead. A cell opened for typing keeps its
    alignment (_AlignedEditDelegate).

    Done in moveCursor because both Tabs end there: the table's own (a cell
    selected) and the cell editor's (a value being typed, which the delegate
    commits before asking the view for the next cell). In the second case the new
    cell opens for typing, as any cell Tab reaches mid-edit does."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.setItemDelegate(_AlignedEditDelegate(self))

    def moveCursor(self, action, modifiers):
        if action == QAbstractItemView.MoveNext:
            cols = self._tab_columns()
            if (cols and self.currentRow() == self.rowCount() - 1
                    and self.currentColumn() == cols[-1]):
                self._append_row()
                return self.model().index(self.rowCount() - 1, cols[0])
        return super().moveCursor(action, modifiers)

    def _tab_columns(self):
        """The columns Tab walks, left to right as shown; hidden ones are skipped."""
        header = self.horizontalHeader()
        return sorted((j for j in range(self.columnCount())
                       if not self.isColumnHidden(j)), key=header.visualIndex)

    def _append_row(self):
        self.insertRow(self.rowCount())


class _ClipboardTable(_TabGrowsTable):
    """The editors' table widget, with Copy and Paste over a block of cells.

    Subclassed rather than wired to a QShortcut on purpose: a key event reaches the
    focused widget first, so while a cell is open for editing its line edit keeps
    its own Ctrl/Cmd+V (pasting text into the cell being typed in) and this handler
    runs only when the TABLE itself has the keystroke. A shortcut would take the
    keystroke off the line edit and paste a block over the cell instead.

    ``QKeySequence.Paste`` rather than a literal Ctrl+V so the platform's own
    binding is what works — Cmd+V on macOS, Ctrl+V elsewhere."""

    def __init__(self, rows, cols, owner):
        super().__init__(rows, cols)
        self._owner = owner

    def keyPressEvent(self, event):
        if event.matches(QKeySequence.Copy):
            self._owner.copy_selection()
            event.accept()
            return
        if event.matches(QKeySequence.Paste):
            self._owner.paste_clipboard()
            event.accept()
            return
        if _is_clear_key(event):
            self._owner.clear_selection()
            event.accept()
            return
        super().keyPressEvent(event)

    def commitData(self, editor):
        # A cell's editor committing is the user's own typing; the table's other
        # writes (Add row, a paste, a point placed on a preview) never pass here.
        super().commitData(editor)
        self._owner._user_typed()

    def _tab_columns(self):
        # The data columns only: the Materials swatch is a display color, not a
        # cell to type in.
        return self._owner._clipboard_columns()

    def _append_row(self):
        # The editor's own Add row: the new record's defaults, swatch, graying,
        # and change notice, exactly as the button makes it.
        self._owner._add_row()


def _same_width(*buttons):
    """A row of buttons at one width, the widest one's, so Add point and Remove
    point read as a pair rather than two buttons sized to their words (Norm
    1043a)."""
    buttons = [b for b in buttons if b is not None]
    if not buttons:
        return
    w = max(b.sizeHint().width() for b in buttons)
    for b in buttons:
        b.setMinimumWidth(w)


def _add_action_buttons(bar, actions):
    """Put whole-list actions on a row-editing button bar, and return them.

    An ``action`` is ``(text, tooltip, run, applies)``: ``run()`` does it and
    ``applies()`` — optional — says whether it can be done to what is selected
    right now, which is what grays "Remove set" on a hand-entered line. Both are
    already bound to the editor they act on, so a bar can carry them without
    knowing what they do.

    Returns the ``(button, applies)`` pairs for :func:`_sync_action_buttons`.
    """
    out = []
    for text, tip, run, applies in (actions or []):
        b = QPushButton(text)
        if tip:
            b.setToolTip(tip)
        b.clicked.connect(lambda _checked=False, f=run: f())
        bar.addWidget(b)
        out.append((b, applies))
    return tuple(out)


def _sync_action_buttons(pairs):
    """Enable each action that applies to the current selection, disable the rest.

    A rule that raises is read as "does not apply": these are asked while a view
    is being rebuilt, when the selection is briefly nothing at all, and a button
    bar is not a place to surface an exception from."""
    for button, applies in pairs or ():
        if applies is None:
            continue
        try:
            button.setEnabled(bool(applies()))
        except Exception:
            button.setEnabled(False)


#: Item data marking the extra combo entry an ``as_typed`` cell shows a word
#: matching none of its choices under (see Field.as_typed).
_AS_TYPED_ROLE = Qt.UserRole + 7


def _is_blank_value(val):
    """None, NaN, or text that is empty once trimmed: an empty worksheet cell, in
    any of the forms one reaches the editor in."""
    if val is None:
        return True
    if isinstance(val, float):
        return val != val
    return isinstance(val, str) and not val.strip()


def _seat_as_typed(combo, field, val):
    """Show ``val`` in an ``as_typed`` choice cell without changing what it says: a
    choice matched case-blind is selected; a blank selects nothing, so the cell
    shows its placeholder; any other word is added to this cell's combo as typed
    and selected there, marked so that saving it hands back the original value."""
    if _is_blank_value(val):
        combo.setCurrentIndex(-1)
        return
    text = str(val).strip()
    hit = next((k for k, c in enumerate(field.choices)
                if c.lower() == text.lower()), None)
    if hit is not None:
        combo.setCurrentIndex(hit)
        return
    combo.addItem(str(val))
    combo.setItemData(combo.count() - 1, True, _AS_TYPED_ROLE)
    combo.setCurrentIndex(combo.count() - 1)


def _as_typed_value(combo, field, original):
    """What an ``as_typed`` choice cell saves. Untouched, the value the row came
    with — a blank stays the same blank, an unlisted word the same word, a choice
    the same spelling. A cell emptied by a paste saves a blank (None), and a
    different choice picked saves that choice."""
    k = combo.currentIndex()
    if k < 0:
        return original if _is_blank_value(original) else None
    if combo.itemData(k, _AS_TYPED_ROLE):
        return original
    picked = field.from_text(combo.itemText(k))
    if (not _is_blank_value(original)
            and str(original).strip().lower() == str(picked).lower()):
        return original
    return picked


class _EditableTable(QWidget):
    """A table over a list of dict records with Add/Remove rows. Unshown keys are
    preserved. Reused standalone (TableEditorDialog) and per-tab (TabbedTableEditorDialog)."""

    def __init__(self, fields, rows, new_row, parent=None, swatch_state=None,
                 on_change=None, on_select=None, dim_rule=None, unit_labels=None,
                 preset_spec=None, dim_on_edit=False, extra_actions=None,
                 on_typed=None, on_add=None, noun="row"):
        # noun: what a row is (point, circle, load, material, ...), named on the Add
        #   and Remove buttons (Norm 1042a).
        super().__init__(parent)
        self._fields = fields
        self._new_row = new_row
        # Optional hook for the Add row button, given the new row's index: a
        # preview whose rows are items (a reinforcement line, a line load) starts
        # drawing the new one.
        self._on_add = on_add
        # Optional preset rule: one choice column FILLS others (reinforcement's Type
        # -> Dir/Appl). See _apply_preset_row for what picking one does.
        self._preset = preset_spec or None
        # Units-plan (phase 4) label dict, or None when the project declares no unit
        # system. Only affects the displayed column headers (see below); None keeps
        # them byte-identical to today.
        self._unit_labels = unit_labels
        # Optional live-edit hooks (used by the editor previews): on_change fires on
        # any data edit (cell text, combo, add/remove); on_select on a row-selection
        # change. Suppressed while the table populates so construction is silent.
        self._on_change = on_change
        self._on_select = on_select
        # Optional hook for a cell typed or a block pasted by the user (never a
        # write made through the table's own methods): a preview's drawing ends
        # then, as the points now come from the table.
        self._on_typed = on_typed
        # Optional per-row disable rule: row_dict -> set of field keys to gray out
        # (kept read-only, value retained). The Materials editor uses it to mirror
        # the mat-sheet conditional formatting (the cells a row's choices leave unread).
        self._dim_rule = dim_rule
        self._pasting = False      # a paste re-grays once, at its end
        # Whether a TYPED cell can change which cells apply. The materials rule is
        # driven by combos, which re-derive on their own; the reinforcement rule is
        # driven by whether Adhesion and Delta carry values, so it has to re-derive
        # when one is typed or cleared.
        self._dim_on_edit = bool(dim_on_edit)
        self._suppress_notify = True
        self._bases = [dict(r) for r in rows]  # keep originals to preserve extra keys
        # Optional leading display-color swatch column (Materials editor). It is a
        # *display* column, not a data field: kept as the appended LOGICAL column
        # (len(fields)) so every field/column index elsewhere — result_rows,
        # apply_usage_filter, callers indexing by field position — is unchanged, then
        # moved to VISUAL position 0 so it reads as a leading swatch. Slot-keyed via
        # the shared _MaterialColorState; committed to the style delta on OK.
        self._swatch = swatch_state
        ncols = len(fields) + (1 if swatch_state is not None else 0)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.table = _ClipboardTable(len(rows), ncols, self)
        self.table.setHorizontalHeaderLabels(
            [f.display_header(self._unit_labels) for f in fields])
        # Spreadsheet manners: click selects the CELL (not the row — a row-header
        # click still selects whole rows for Remove), typing into the current cell
        # starts the edit, a second click on the current cell opens it, and Tab
        # commits and moves along the row (past the last cell, into a new row —
        # _TabGrowsTable). Block paste stays on the table itself:
        # a single click never opens an editor, so Ctrl+V lands on the grid.
        self.table.setSelectionBehavior(QAbstractItemView.SelectItems)
        self.table.setEditTriggers(
            QAbstractItemView.AnyKeyPressed | QAbstractItemView.EditKeyPressed
            | QAbstractItemView.DoubleClicked | QAbstractItemView.SelectedClicked)
        for j, f in enumerate(fields):  # header colors as on the sheet (see USAGE_COLOR)
            hi = self.table.horizontalHeaderItem(j)
            if hi is None:
                continue
            if f.color_tag:
                hi.setForeground(QColor(USAGE_COLOR[f.color_tag]))
                fnt = hi.font()
                fnt.setBold(True)
                hi.setFont(fnt)
            if f.tooltip:
                hi.setToolTip(f.tooltip)
        if swatch_state is not None:
            col = len(fields)
            hdr = QTableWidgetItem("\U0001F3A8")   # palette glyph — no data header text
            hdr.setToolTip("Display color on the Inputs plot — not a 'mat' worksheet "
                           "column. Click a swatch to change it; pick “Default” "
                           "to reset to the palette color.")
            self.table.setHorizontalHeaderItem(col, hdr)
            self.table.horizontalHeader().moveSection(col, 0)   # -> leading (visual)
        layout.addWidget(self.table)
        for i, row in enumerate(rows):
            self._set_row(i, row)
        if swatch_state is not None:
            self._rebuild_swatches()
        self._apply_dim_all()      # gray inapplicable cells (e.g. an elastic row)
        # Notifications are wired only AFTER the initial population, and item edits
        # go through a suppress flag, so building the table fires nothing.
        self.table.itemChanged.connect(self._on_item_changed)
        self.table.itemSelectionChanged.connect(self._emit_select)
        self._suppress_notify = False

        bar = QHBoxLayout()
        add = QPushButton(f"Add {noun}")
        add.clicked.connect(self._add_row)
        rem = QPushButton(f"Remove {noun}")
        rem.clicked.connect(self._remove_rows)
        bar.addWidget(add)
        bar.addWidget(rem)
        # Removals that act on MORE than the selected row (the joints editor's
        # Remove set / Remove all), beside the ones that act on it. Empty for
        # every other table, whose bar is the two buttons it always was.
        self._extra_actions = _add_action_buttons(bar, extra_actions)
        _same_width(add, rem, *(b for b, _a in self._extra_actions))
        bar.addStretch(1)
        layout.addLayout(bar)
        self.sync_extra_actions()
        # What the last paste did, written into the pane under the buttons rather
        # than into a box to dismiss: a paste that filled fewer cells than the block
        # held is something to READ against the rows it landed in. Hidden until
        # there is one, so a dialog that has not been pasted into measures and lays
        # out exactly as it did before.
        self.paste_summary = QLabel()
        self.paste_summary.setObjectName("paste_summary")
        self.paste_summary.setWordWrap(True)
        self.paste_summary.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.paste_summary.setVisible(False)
        layout.addWidget(self.paste_summary)
        # Every table is fitted to its own content the moment it is populated, so no
        # editor opens on Qt's default section width — which is the same number for
        # an x-coordinate and a support-type combo, and therefore both too wide for
        # one and too narrow for the other.
        self.fit_columns()

    # ---------------------------------------------------------------- #
    # Column fit
    # ---------------------------------------------------------------- #
    def fit_columns(self):
        """Size every column to its own widest content; returns the width the
        VISIBLE columns need in the table's viewport.

        The field kinds are what tell a numeric column (floored at the widest
        ordinary number, so an empty table is as wide as a full one) from a text
        column (floored at its header). A column of widgets floors on the widget
        (:meth:`_sample_widgets`), for the same reason as a numeric one."""
        numeric = {j for j, f in enumerate(self._fields)
                   if f.kind in Field.NUMERIC_KINDS}
        return _fit_columns(self.table, numeric, self._sample_widgets())

    def _sample_widgets(self):
        """A sample of the widget each widget column puts in a row: a choice box
        holding the field's choices, and the Materials swatch's button. Built here
        rather than read off a row, so a table opened with no rows has room for the
        first one added."""
        out = {}
        for j, f in enumerate(self._fields):
            if f.kind in Field.COMBO_KINDS:
                out[j] = QComboBox()
                out[j].addItems(f.choices)
                if f.as_typed and f.blank_text:
                    # A blank cell shows its placeholder in the box: the widest
                    # wording it can take (an end point's or an interior one's).
                    bt = f.blank_text
                    words = ({bt(i, 3) for i in range(3)} if callable(bt)
                             else {str(bt)})
                    fm = out[j].fontMetrics()
                    out[j].setPlaceholderText(max(words, key=fm.horizontalAdvance))
        if self._swatch is not None:
            from .styles_dialog import ColorButton
            out[len(self._fields)] = ColorButton(self._swatch.default_hex(0))
        return out

    def columns_width(self):
        """The width this pane needs to show every visible column: the fitted
        columns plus everything they sit inside — the row-number gutter, the frame,
        and the scroll bar the table reserves.

        Measured from the widgets' metrics rather than read off the current
        geometry, so it is the same answer before the pane is ever shown as after.
        sizeHint(), not width(), for the gutter: it is only as wide as the row count
        needs, and before layout its width() has not caught up with the rows in it —
        a 40-row table's gutter is wider than a 1-row table's, and measuring the
        stale one puts a column back over the edge."""
        from PySide6.QtWidgets import QStyle

        return (self.fit_columns()
                + self.table.verticalHeader().sizeHint().width()
                + 2 * self.table.frameWidth()
                + self.style().pixelMetric(QStyle.PM_ScrollBarExtent))

    # ---------------------------------------------------------------- #
    # Clipboard
    # ---------------------------------------------------------------- #
    def _clipboard_columns(self):
        """The data columns a copy or paste walks, left to right AS THE TABLE SHOWS
        THEM.

        Hidden columns are not walked: a usage toggle is the user saying which
        parameters they are working with, and a block pasted over a table with the
        FEM columns folded away belongs to the columns in front of them. The
        Materials swatch is skipped for a different reason — it is a display color,
        not a field, so it is not a column a block can carry. Visual order, because
        that swatch is moved to the front of the table and "rightward" means what
        the eye means by it."""
        header = self.table.horizontalHeader()
        return sorted((j for j in range(len(self._fields))
                       if not self.table.isColumnHidden(j)),
                      key=header.visualIndex)

    def _cell_text(self, i, j):
        """The text column ``j`` of row ``i`` currently shows."""
        w = self.table.cellWidget(i, j)
        if isinstance(w, QComboBox):
            return w.currentText()
        it = self.table.item(i, j)
        return it.text() if it is not None else ""

    def copy_selection(self):
        """The selected block onto the clipboard as tab-separated text — the shape
        this table's own paste reads back, and the shape a spreadsheet takes.

        These tables select whole rows (the selection drives the preview's
        emphasis), so a selection is a run of rows across every column on show; with
        no selection at all, the current cell alone is copied."""
        cols = self._clipboard_columns()
        if not cols:
            return
        chosen = {(ix.row(), ix.column()) for ix in self.table.selectedIndexes()}
        if chosen:
            rows = sorted({r for r, _ in chosen})
            cols = [c for c in cols if any((r, c) in chosen for r in rows)]
        else:
            r, c = self.table.currentRow(), self.table.currentColumn()
            if r < 0 or c not in cols:
                return
            rows, cols = [r], [c]
        block = "\n".join("\t".join(self._cell_text(r, c) for c in cols) for r in rows)
        QApplication.clipboard().setText(block)

    def paste_clipboard(self):
        """Fill the table from a tab-separated block on the clipboard, starting at
        the current cell and running right and down.

        ROWS GROW to fit the block; COLUMNS DO NOT. A block is a set of records, and
        a table that would not lengthen for one could only ever be pasted into after
        the rows had been added by hand — which is most of the typing the paste is
        there to avoid, and the whole of it when the table starts empty. Columns are
        the opposite case: the columns are the fields this input HAS, and a block
        wider than they are is a block that came from somewhere else. Its extra
        columns are dropped and counted rather than shifted onto fields they do not
        name.

        Every value goes in the way a typed one does — the cell's text for a number
        (so the field's own parser reads it, and a pasted rendering of the stored
        value is kept the way an untouched cell is), the matching entry for a choice
        column, matched without regard to case. Text that names no choice, and a
        column held read-only by the row's own state, leave their cells as they
        were and are counted — unless the block also sets one of that row's choices,
        which defines the row: then every cell lands and the graying follows the
        block's choices. One change notification for the whole block, so a
        preview redraws for the finished table rather than for every cell of a
        half-filled one."""
        block = _parse_clipboard_block(QApplication.clipboard().text())
        cols = self._clipboard_columns()
        if not block or not cols:
            return
        anchor_col = self.table.currentColumn()
        start = cols.index(anchor_col) if anchor_col in cols else 0
        start_row = max(0, self.table.currentRow())
        skipped = {r: 0 for r in _PASTE_SKIP_REASONS}
        width = 0

        prev = self._suppress_notify
        self._suppress_notify = True
        self._pasting = True
        try:
            grow = start_row + len(block) - self.table.rowCount()
            for _ in range(max(0, grow)):
                i = self.table.rowCount()
                self.table.insertRow(i)
                base = self._new_row()
                self._bases.append(base)
                self._set_row(i, base)
            for dr, cells in enumerate(block):
                # A block that sets one of the row's live choices (a material's
                # option, u or unsat) defines the row, as a row of the file does: the
                # graying its OLD choices imposed does not hold its cells back. They
                # all land, and the row is grayed afresh at the end for what the
                # block chose.
                if self._dim_rule is not None and any(
                        isinstance(w, QComboBox) and w.isEnabled()
                        for w in (self.table.cellWidget(start_row + dr, cols[start + dc])
                                  for dc in range(len(cells))
                                  if start + dc < len(cols))):
                    self._apply_dim_row(start_row + dr, dim=frozenset())
                for dc, text in enumerate(cells):
                    if start + dc >= len(cols):
                        skipped["past the last column"] += 1
                        continue
                    width = max(width, dc + 1)
                    reason = self._set_cell_text(start_row + dr, cols[start + dc], text)
                    if reason:
                        skipped[reason] += 1
            self._rebuild_swatches()
            self._pasting = False
            self._apply_dim_all()
        finally:
            self._pasting = False
            self._suppress_notify = prev
        self._show_paste_summary(len(block), width, skipped)
        self._emit_change()
        if self._on_typed is not None:
            self._on_typed()

    def clear_selection(self):
        """Delete on the grid: empty the selected cells (``_blank_selected_cells``),
        re-derive the rows' graying, and announce one change for the lot, as a
        paste does."""
        prev = self._suppress_notify
        self._suppress_notify = True
        try:
            n = _blank_selected_cells(self.table)
            if n:
                self._apply_dim_all()
        finally:
            self._suppress_notify = prev
        if n:
            self._emit_change()

    def _set_cell_text(self, i, j, text):
        """Write one pasted cell. Returns "" when it landed, else the reason it did
        not — the wording the status line counts under."""
        f = self._fields[j]
        text = (text or "").strip()
        w = self.table.cellWidget(i, j)
        if isinstance(w, QComboBox):
            if not w.isEnabled():
                return "read-only"
            if f.as_typed and not text:
                w.setCurrentIndex(-1)        # a pasted blank is a blank (Field.as_typed)
                return ""
            for k in range(w.count()):
                if w.itemText(k).strip().lower() == text.lower():
                    w.setCurrentIndex(k)
                    # A pasted Type fills Dir/Appl exactly as a picked one does —
                    # called rather than left to the index-changed signal, which does
                    # not fire when the block names the type the cell already holds.
                    # (Idempotent when it did fire.) A block that also carries Dir or
                    # Appl still wins: those columns come after this one, so they are
                    # written over the fill.
                    if self._preset is not None and f.key == self._preset["driver"]:
                        self._apply_preset_row(w)
                    return ""
            return "not a listed choice"
        it = self.table.item(i, j)
        if it is None:
            it = QTableWidgetItem("")
            if f.kind in Field.NUMERIC_KINDS:
                it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.table.setItem(i, j, it)
        if not (it.flags() & Qt.ItemIsEditable):
            return "read-only"
        it.setText(text)
        return ""

    def _show_paste_summary(self, rows, cols, skipped):
        """"Pasted 6 rows × 4 columns" — plus what the block asked for that the
        table did not do, and why."""
        text = f"Pasted {_plural(rows, 'row')} × {_plural(cols, 'column')}"
        phrase = _paste_skip_phrase(skipped)
        if phrase:
            text += f"; {_plural(sum(skipped.values()), 'cell')} skipped ({phrase})"
        self.paste_summary.setText(text + ".")
        self.paste_summary.setVisible(True)

    def _emit_change(self):
        if not self._suppress_notify and self._on_change is not None:
            self._on_change()

    def _emit_select(self):
        self.sync_extra_actions()
        if not self._suppress_notify and self._on_select is not None:
            self._on_select()

    def sync_extra_actions(self):
        """Re-ask each whole-list action whether it applies to the selection."""
        _sync_action_buttons(getattr(self, "_extra_actions", ()))

    def selected_row(self):
        """Index of the currently selected row, or -1 if none."""
        return self.table.currentRow()

    def select_row(self, i):
        """Programmatically select row ``i`` (used by the preview-pane pick). Fires
        the normal selection-changed path, so the preview re-renders with the new
        emphasis — the visual acknowledgement of the pick."""
        if 0 <= i < self.table.rowCount():
            self.table.selectRow(i)

    def start_typing(self, row=0):
        """The cursor on row ``row``'s first cell and the keyboard on the table: a
        new item's blank row, ready to type into or paste at."""
        if not (0 <= row < self.table.rowCount()):
            return
        col = next((j for j in range(self.table.columnCount())
                    if not self.table.isColumnHidden(j)), 0)
        self.table.setCurrentCell(row, col)
        self.table.setFocus(Qt.OtherFocusReason)

    def clear_row(self):
        """Select no row (a click in a vertex editor's preview away from every
        point). The current-cell change takes the preview's selection marker
        away."""
        self.table.clearSelection()
        self.table.setCurrentCell(-1, -1)

    def column_at(self, widget):
        """Logical column index for a focused ``widget``: the current column when
        the table itself holds focus, else the column of the cell widget that owns
        ``widget`` (a combo, or the swatch button), else the current column. Lets
        the help strip name the field under focus in the table view."""
        tbl = self.table
        if widget is tbl:
            return tbl.currentColumn()
        w = widget
        while w is not None and w is not tbl:
            for r in range(tbl.rowCount()):
                for c in range(tbl.columnCount()):
                    if tbl.cellWidget(r, c) is w:
                        return c
            w = w.parentWidget()
        return tbl.currentColumn()

    def apply_usage_filter(self, enabled):
        """Show only columns whose ``applies`` set intersects ``enabled`` (a set of
        analysis tags). Universal columns (applies=None) are always shown. Hidden
        columns keep their data, so toggling never drops values on save."""
        for j, f in enumerate(self._fields):
            visible = f.applies is None or bool(f.applies & enabled)
            self.table.setColumnHidden(j, not visible)

    def _set_row(self, i, row):
        for j, f in enumerate(self._fields):
            val = row.get(f.key, f.default)
            if f.kind in Field.COMBO_KINDS:
                combo = QComboBox()
                combo.addItems(f.choices)
                if f.as_typed:
                    _seat_as_typed(combo, f, val)
                else:
                    _txt = f.to_text(val)
                    # The loader lower-cases a free-text option cell ('Yes'
                    # reaches here as 'yes'), so the match is case-blind: a Joint
                    # or Jred that reads yes on the sheet shows Yes in the cell
                    # rather than a blank combo that would write a blank back on
                    # save.
                    _hit = next((c for c in f.choices
                                 if c.lower() == str(_txt).lower()), None)
                    if _hit is not None:
                        combo.setCurrentText(_hit)
                # A preset driver fills its dependent columns BEFORE the general
                # notify, so one edit is one redraw of the finished row. Connected
                # here (after the initial setCurrentText above) so populating a table
                # from a file never re-fills a Dir/Appl the file overrode; `activated`
                # as well as `currentIndexChanged` because re-picking the SAME Type is
                # the user re-asserting the preset over an override, and that fires no
                # index change.
                if self._preset is not None and f.key == self._preset["driver"]:
                    combo.activated.connect(
                        lambda *_, w=combo: self._apply_preset_row(w))
                    combo.currentIndexChanged.connect(
                        lambda *_, w=combo: self._apply_preset_row(w))
                # A combo edit (e.g. the strength 'option') can change which cells are
                # applicable, so re-evaluate the disable rule for every row, then
                # notify. Re-dimming all rows keeps this correct across add/remove
                # without capturing a stale row index.
                combo.currentIndexChanged.connect(lambda *_: self._on_combo_changed())
                self.table.setCellWidget(i, j, combo)
            else:
                it = QTableWidgetItem(f.to_text(val))
                if f.kind in Field.NUMERIC_KINDS:
                    # Numbers right-align, text left — the spreadsheet
                    # convention, so magnitudes line up down a column.
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(i, j, it)

    def replace_rows(self, rows):
        """Swap the whole table for ``rows``, as one undoable edit of the dialog.

        Used by a generator button, which does not add a row to what is there --
        it *replaces* the surface with one derived from the model. Notifications
        are suppressed while the table repopulates and fired once at the end, so
        the preview redraws for the finished set rather than for every row of a
        half-built one."""
        self._suppress_notify = True
        try:
            self.table.setRowCount(0)
            self._bases = [dict(r) for r in rows]
            self.table.setRowCount(len(rows))
            for i, row in enumerate(rows):
                self._set_row(i, row)
            self._rebuild_swatches()
            self._apply_dim_all()
        finally:
            self._suppress_notify = False
        self._emit_change()

    def _rebuild_swatches(self):
        """(Re)build the leading display-color swatch button for every row, bound to
        the row's CURRENT index. Rebuilt after any add/remove so each button targets
        its live slot — colors are slot-keyed (they follow the row position, matching
        the canvas), so after a removal the remaining rows show their slot's color."""
        if self._swatch is None:
            return
        from .styles_dialog import ColorButton, MATERIAL_PALETTE
        col = len(self._fields)
        for i in range(self.table.rowCount()):
            btn = ColorButton(self._swatch.resolved_hex(i),
                              default_hex=self._swatch.default_hex(i),
                              palette=MATERIAL_PALETTE)
            btn.colorChanged.connect(lambda h, idx=i: self._swatch.set(idx, h))
            self.table.setCellWidget(i, col, btn)

    def _apply_preset_row(self, combo):
        """Fill this row's dependent columns from the preset the driver combo now
        names — the reinforcement sheet's ``Dir``/``Appl`` formulas, in the table.

        Picking a Type SETS Dir and Appl; typing over either afterwards keeps what
        was typed, because nothing rewrites them until the Type is picked again. A
        driver value with no preset (a blank Type — a generic tensile line) fills
        nothing: the sheet's formula leaves those cells empty for it, and the values
        already in them are the loader's defaults for exactly that line.

        Row is resolved from the widget rather than captured, so a row inserted or
        removed above this one cannot make an old index fill the wrong line."""
        if self._preset is None:
            return
        driver_col = self._key_column(self._preset["driver"])
        i = next((r for r in range(self.table.rowCount())
                  if self.table.cellWidget(r, driver_col) is combo), -1)
        if i < 0:
            return
        preset = self._preset["presets"].get(combo.currentText().strip().lower())
        if preset is None:
            return
        for key, value in zip(self._preset["fills"], preset):
            col = self._key_column(key)
            if col is not None:
                self._set_cell_text(i, col, value)

    def _key_column(self, key):
        return next((j for j, f in enumerate(self._fields) if f.key == key), None)

    def _on_combo_changed(self):
        if self._pasting:
            return                 # the paste re-grays and announces once, at its end
        self._apply_dim_all()
        self._emit_change()

    def _row_values(self, i):
        """Current widget values for row ``i`` as a dict — enough for the dim rule to
        read the row's ``option`` (and any other driver) at signal time."""
        vals = {}
        for j, f in enumerate(self._fields):
            w = self.table.cellWidget(i, j)
            if isinstance(w, QComboBox):
                vals[f.key] = w.currentText()
            else:
                it = self.table.item(i, j)
                vals[f.key] = it.text() if it is not None else ""
        return vals

    def _on_item_changed(self, item):
        """A typed cell may change which cells apply — the reinforcement pullout
        law is chosen by whether Adhesion and Delta carry values, not by a combo
        — so the row's graying is re-derived from the edit before the change is
        announced. (The materials rule is combo-driven and re-derives there.)"""
        if (self._dim_rule is not None and self._dim_on_edit
                and not self._suppress_notify):
            prev = self._suppress_notify
            self._suppress_notify = True
            try:
                self._apply_dim_row(item.row())
            finally:
                self._suppress_notify = prev
        self._emit_change()

    def _user_typed(self):
        """A cell's editor committed what the user typed (``_ClipboardTable``)."""
        if self._on_typed is not None:
            self._on_typed()

    def _refresh_blank_text(self):
        """Re-word each blank ``as_typed`` cell's placeholder for where its row now
        stands. Run with the graying, which is re-derived whenever a row is added,
        removed, pasted or re-chosen — the same moments a row can move to or from
        the ends of the table."""
        n = self.table.rowCount()
        for j, f in enumerate(self._fields):
            if not (f.as_typed and f.blank_text):
                continue
            for i in range(n):
                w = self.table.cellWidget(i, j)
                if isinstance(w, QComboBox):
                    w.setPlaceholderText(f.blank_text(i, n) if callable(f.blank_text)
                                         else str(f.blank_text))

    def _apply_dim_all(self):
        self._refresh_blank_text()
        if self._dim_rule is None:
            return
        prev = self._suppress_notify
        self._suppress_notify = True     # flag edits from setFlags fire nothing
        try:
            for i in range(self.table.rowCount()):
                self._apply_dim_row(i)
        finally:
            self._suppress_notify = prev

    def _apply_dim_row(self, i, dim=None):
        """Gray (disable, keep value) the fields the dim rule marks inapplicable for
        this row; restore the rest to normal editable/enabled state. ``dim`` given
        overrides the rule (an empty set makes the whole row live)."""
        if dim is None:
            dim = self._dim_rule(self._row_values(i))
        for j, f in enumerate(self._fields):
            dimmed = f.key in dim
            w = self.table.cellWidget(i, j)
            if isinstance(w, QComboBox):
                w.setEnabled(not dimmed)
            else:
                it = self.table.item(i, j)
                if it is None:
                    continue
                if dimmed:
                    it.setFlags(Qt.ItemIsSelectable)
                else:
                    it.setFlags(Qt.ItemIsSelectable | Qt.ItemIsEnabled
                                | Qt.ItemIsEditable)

    def _add_row(self):
        i = self.table.rowCount()
        # One change for the finished row, as insert_row does: a cell filled on
        # the way (an item set fires itemChanged) announced a half-built row,
        # which made Add row two steps of an editor's undo history.
        prev = self._suppress_notify
        self._suppress_notify = True
        try:
            self.table.insertRow(i)
            base = self._new_row()
            self._bases.append(base)
            self._set_row(i, base)
            self._rebuild_swatches()
            self._apply_dim_all()
        finally:
            self._suppress_notify = prev
        self._emit_change()
        if self._on_add is not None:
            self._on_add(i)

    def highlight_point(self, i, keys):
        """Show which point of row ``i`` a preview has selected: its two cells
        (``keys``: the x and y field keys) selected, the x one current. None
        leaves the table as it is."""
        if keys is None or not (0 <= i < self.table.rowCount()):
            return
        cols = [self._key_column(k) for k in keys]
        if any(c is None for c in cols):
            return
        from PySide6.QtWidgets import QTableWidgetSelectionRange
        self.table.setCurrentCell(i, cols[0])
        self.table.clearSelection()
        lo, hi = min(cols), max(cols)
        self.table.setRangeSelected(QTableWidgetSelectionRange(i, lo, i, hi), True)

    def _remove_rows(self):
        for r in sorted({idx.row() for idx in self.table.selectedIndexes()}, reverse=True):
            self.table.removeRow(r)
            if r < len(self._bases):
                self._bases.pop(r)
        self._rebuild_swatches()
        self._apply_dim_all()
        self._emit_change()

    def _pad_bases(self):
        """Keep one stored record per row, so a row placed by index has its own."""
        while len(self._bases) < self.table.rowCount():
            self._bases.append(self._new_row())

    def set_row_values(self, i, values):
        """Write ``values`` (field key -> number) into row ``i`` as one edit.

        Exact, where a typed cell is only as exact as its text: the row's stored
        record takes the values themselves and each cell shows their display
        rendering, so :meth:`Field.read_text` hands the stored numbers back rather
        than the six digits on screen. A vertex dropped onto another input's vertex
        must keep that vertex's coordinates to the last digit, or the two points
        are near each other instead of the same point."""
        if not (0 <= i < self.table.rowCount()):
            return
        self._pad_bases()
        prev = self._suppress_notify
        self._suppress_notify = True
        chose = False
        try:
            for key, val in values.items():
                j = self._key_column(key)
                if j is None:
                    continue
                f = self._fields[j]
                self._bases[i][key] = val
                combo = self.table.cellWidget(i, j)
                if isinstance(combo, QComboBox):
                    # A choice cell (a circle's Option, set by where a drawn
                    # circle's first click landed): shown as the sheet would.
                    combo.blockSignals(True)
                    try:
                        if f.as_typed:
                            _seat_as_typed(combo, f, val)
                        else:
                            hit = next((c for c in f.choices
                                        if c.lower() == str(f.to_text(val)).lower()), None)
                            if hit is not None:
                                combo.setCurrentText(hit)
                    finally:
                        combo.blockSignals(False)
                    chose = True
                    continue
                it = self.table.item(i, j)
                if it is None:
                    it = QTableWidgetItem("")
                    if f.kind in Field.NUMERIC_KINDS:
                        it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                    self.table.setItem(i, j, it)
                it.setText(f.to_text(val))
            if chose and self._dim_rule is not None:
                self._apply_dim_row(i)       # the cells the new choice leaves unread
        finally:
            self._suppress_notify = prev
        self._emit_change()

    def insert_row(self, i, values):
        """Insert a record at row ``i`` (0 to the row count) as one edit: the Add row
        button's new record, with ``values`` written over its defaults exactly as
        :meth:`set_row_values` writes them, placed rather than appended."""
        i = max(0, min(int(i), self.table.rowCount()))
        self._pad_bases()
        prev = self._suppress_notify
        self._suppress_notify = True
        try:
            base = self._new_row()
            base.update(values)
            self.table.insertRow(i)
            self._bases.insert(i, base)
            self._set_row(i, base)
            self._rebuild_swatches()
            self._apply_dim_all()
        finally:
            self._suppress_notify = prev
        self._emit_change()

    def remove_row(self, i):
        """Remove row ``i`` as one edit (the vertex editor's Delete)."""
        if not (0 <= i < self.table.rowCount()):
            return
        self.table.removeRow(i)
        if i < len(self._bases):
            self._bases.pop(i)
        self._rebuild_swatches()
        self._apply_dim_all()
        self._emit_change()

    def point_rows(self):
        """The rows as :meth:`result_rows` reads them (the vertex editor's view of
        a table whose rows are items)."""
        return self.result_rows()

    def result_rows(self):
        out = []
        for i in range(self.table.rowCount()):
            base = dict(self._bases[i]) if i < len(self._bases) else self._new_row()
            for j, f in enumerate(self._fields):
                widget = self.table.cellWidget(i, j)
                if isinstance(widget, QComboBox) and f.as_typed:
                    base[f.key] = _as_typed_value(widget, f, base.get(f.key))
                elif isinstance(widget, QComboBox):
                    base[f.key] = f.from_text(widget.currentText())
                else:
                    item = self.table.item(i, j)
                    # read_text, not from_text: an untouched cell hands back the value
                    # the row was built from, so the display rounding never lands in
                    # the record (see Field.read_text).
                    base[f.key] = f.read_text(item.text() if item else "",
                                              base.get(f.key))
            out.append(base)
        return out


def _help_label(text):
    lbl = QLabel(text)
    lbl.setWordWrap(True)
    return lbl


# --------------------------------------------------------------------------- #
# Context-sensitive help strip — a persistent, focus-driven one/two-line pane at
# the bottom of an editor dialog that shows the currently-focused field's help
# text. Built as a reusable widget (_HelpStrip) + a wiring helper (attach_help)
# so any editor can adopt it by supplying a field->text mapping and a resolver
# that names the field for a focused widget; the Materials editor is the pilot.
# --------------------------------------------------------------------------- #
class _HelpStrip(QFrame):
    """A subtle, fixed-height (~2 line) strip of dim help text with a top border.

    Empty by default; ``set_help`` swaps in a field's help string (or clears it
    when focus is nowhere useful). Word-wrapped so a longer string flows onto the
    second line rather than being cut; kept concise so two lines always suffice."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFrameShape(QFrame.NoFrame)
        # Separation from the editing area: a single top hairline. Strong blue
        # text (Norm: make it pop) — distinct from the red/blue header-legend
        # colors, readable on light and dark palettes.
        self.setStyleSheet(
            "_HelpStrip { border-top: 1px solid palette(mid); }"
            "_HelpStrip QLabel { color: #1a56b0; }")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 4, 8, 4)
        lay.setSpacing(0)
        self._label = QLabel("")
        self._label.setWordWrap(True)
        self._label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        f = self._label.font()
        if f.pointSizeF() > 0:
            f.setPointSizeF(f.pointSizeF() * 0.9)   # a touch smaller than body text
        self._label.setFont(f)
        lay.addWidget(self._label, 1)
        # Fix the height at two text lines (+ the layout margins) so the strip is
        # always present and never reflows the dialog as text changes length.
        fm = self._label.fontMetrics()
        self.setFixedHeight(fm.lineSpacing() * 2 + 8 + 2)

    def set_help(self, text):
        self._label.setText(text or "")


def attach_help(dialog, mapping, resolver):
    """Wire a context-sensitive :class:`_HelpStrip` into ``dialog``.

    ``mapping`` is the field-key -> help-text dict (the single source of truth for
    the dialog's help). ``resolver`` is ``focused_widget -> key | None``: it names
    the field a focused widget belongs to (or returns None when focus is on
    something without help). The strip is inserted at the bottom of the dialog's
    layout — just above the button box if the last item is one — and updated on
    every ``QApplication.focusChanged`` whose new focus lands inside the dialog.

    Returns the created strip; also stored on ``dialog._help_strip`` so callers can
    push updates from signals a focus change doesn't cover (e.g. a table's
    ``currentCellChanged`` when arrow keys move the current cell without moving
    keyboard focus off the table). Reusable by any editor without refactoring:
    supply a mapping and a resolver for that editor's widgets."""
    strip = _HelpStrip(dialog)
    lay = dialog.layout()
    idx = lay.count()
    # Sit above a trailing button box (the conventional last row) if present.
    last = lay.itemAt(idx - 1) if idx else None
    if last is not None and isinstance(last.widget(), QDialogButtonBox):
        idx -= 1
    lay.insertWidget(idx, strip)
    dialog._help_strip = strip

    def _update(widget):
        if widget is None:
            return
        # Only react to focus inside this dialog; leave the strip as-is otherwise
        # (e.g. focus moving to another window shouldn't blank the help).
        w = widget
        while w is not None:
            if w is dialog:
                break
            w = w.parentWidget()
        if w is None:
            return
        key = resolver(widget)
        strip.set_help(mapping.get(key, "") if key else "")

    app = QApplication.instance()
    if app is not None:
        slot = lambda _old, now: _update(now)
        app.focusChanged.connect(slot)
        # Drop the global connection when the dialog dies so the slot can't fire
        # against a deleted dialog.
        dialog.destroyed.connect(lambda *_: app.focusChanged.disconnect(slot))
    return strip


def _table_help_resolver(get_table, get_fields):
    """Build an ``attach_help`` resolver for a table-based dialog: derive the
    logical column from the focused widget (via ``_EditableTable.column_at``) and
    map it to that column's field key. ``get_table``/``get_fields`` are callables
    (not the values themselves) so the resolver keeps working when the active
    table is rebuilt or swapped — e.g. a tabbed dialog whose "current" table
    changes with the active tab."""
    def resolver(widget):
        table = get_table()
        if table is None:
            return None
        fields = get_fields()
        col = table.column_at(widget)
        if col is None or not (0 <= col < len(fields)):
            return None
        return fields[col].key
    return resolver


def _wire_cell_help(strip, table, fields, mapping):
    """Push ``table``'s current-cell help into ``strip`` on every
    ``currentCellChanged``. Arrow-key navigation moves the table's current cell
    without moving keyboard focus off the table, so the ``focusChanged``-driven
    strip (``attach_help``) alone would miss it — this covers that gap, mirroring
    the Materials table's ``currentCellChanged`` wiring. No-op if either
    ``strip`` or ``table`` is None (e.g. help wasn't requested for this dialog)."""
    if strip is None or table is None:
        return

    def _push(cr, cc, pr, pc):
        key = fields[cc].key if 0 <= cc < len(fields) else None
        strip.set_help(mapping.get(key, "") if key else "")

    table.table.currentCellChanged.connect(_push)


def _usage_legend(fields, enabled=None):
    """A key to the LEM/FEM header colors these fields carry, or None if they carry
    none. Like the key on the sheets it names the three LEM/FEM colors only; the
    seepage and reliability columns are named by their own toggles. ``enabled`` is
    the set of ticked analyses (None: all); see :func:`_set_usage_legend`."""
    if not any(getattr(f, "color_tag", None) in ("lem", "both", "fem") for f in fields):
        return None
    lbl = QLabel()
    lbl.setTextFormat(Qt.RichText)
    _set_usage_legend(lbl, fields, enabled)
    return lbl


def _set_usage_legend(lbl, fields, enabled):
    """Key only the colors of the columns in view. A toggle hides its analysis's
    columns, and the red "LEM & FEM" ones hide only when LEM and FEM are both off,
    so a seepage-only view carries no LEM/FEM key at all."""
    if lbl is None:
        return

    def in_view(u):
        if enabled is None:
            return True
        return bool(set(enabled) & {"lem", "fem"}) if u == "both" else u in enabled
    present = [u for u in ("lem", "both", "fem")
               if in_view(u) and any(getattr(f, "color_tag", None) == u for f in fields)]
    spans = [f'<b><span style="color:{USAGE_COLOR[u]}">&#9632; {USAGE_NAME[u]}</span></b>'
             for u in present]
    lbl.setText("Header colors:&nbsp;&nbsp; " + "&nbsp;&nbsp;&nbsp; ".join(spans))
    if not present:
        lbl.hide()
    elif lbl.parent() is not None:      # show() on a label not yet in a layout would
        lbl.show()                      # open it as a window of its own


class RunLock:
    """An open input editor while a run is going (Norm 1223a): everything in it can be
    looked at, and OK waits, with a line beside it saying why. The run solves the model
    it started on, so a change made under it would leave its results on inputs they
    were not solved from."""

    GOING = "The inputs can't be changed during a run."
    CHANGED = ("The run changed one of the inputs. To make changes, close this editor "
               "and open it again.")

    def __init__(self, dialog):
        self.stale = False              # the run put an input of its own in the model
        self._boxes = [bb for bb in dialog.findChildren(QDialogButtonBox)
                       if bb.button(QDialogButtonBox.Ok) is not None]
        self.note = QLabel()
        self.note.setWordWrap(True)
        self.note.hide()
        for bb in self._boxes[-1:]:
            layout = bb.parentWidget().layout()
            at = layout.indexOf(bb)
            layout.removeWidget(bb)
            row = QHBoxLayout()
            row.addWidget(self.note, 1)
            row.addWidget(bb)
            layout.insertLayout(at, row)

    def hold(self, going):
        """OK waits while ``going``, and for good once ``stale``: this editor would
        write back the value the run replaced."""
        held = going or self.stale
        for bb in self._boxes:
            bb.button(QDialogButtonBox.Ok).setEnabled(not held)
        self.note.setText(self.GOING if going else self.CHANGED if held else "")
        self.note.setVisible(held)


def _ok_cancel(dialog, layout):
    bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
    bb.accepted.connect(dialog.accept)
    bb.rejected.connect(dialog.reject)
    layout.addWidget(bb)


# --------------------------------------------------------------------------- #
# Editor preview drawing — the full cross-section with the object being edited
# HIGHLIGHTED, shared by the profile-line / polygon / starting-circle editors
# (Materials list-view plots generalized). One emphasis style + one dim style,
# consistent across editors: emphasis is the single deliberate color choice; "dim"
# is just reduced alpha on each feature's own (material/style-derived) color, so the
# dimmed context still reads as itself. Each drawer renders from the editor's PENDING
# rows; the debounced PreviewPane keeps the last good frame if a half-typed row makes
# a drawer raise.
# --------------------------------------------------------------------------- #
_PREVIEW_EMPH = "#ff6d00"        # emphasis color for the selected object (saturated
                                 # orange — stands out against the tab10 material
                                 # palette and the red trial surfaces alike)
_PREVIEW_EMPH_LW = 3.0           # emphasized line width
_PREVIEW_DIM_ALPHA = 0.35        # alpha applied to non-selected context geometry
# The other items of the kind an overlay editor edits (reinforcement, piles, joints,
# line loads, circles, seepage boundaries, distributed loads, piezometric lines):
# stronger than the context, so an unselected line still reads over the soil colors
# (Norm 1040a: at 0.35 a gray reinforcement line all but vanished on a fill).
_PREVIEW_OTHER_ALPHA = 0.7
# The dark edge an unselected reinforcement line is drawn with, so its gray shows
# on any zone fill (Norm 1076a).
_REINF_OUTLINE = "#333333"
_PREVIEW_BAD = "#d50000"         # a polygon ring that crosses itself (OK refuses it)
# A circle with no slip surface: gray and dotted, the whole circle, so it reads as
# no surface at all rather than as another red circle (Norm 1052a); darker when
# selected.
_PREVIEW_NO_SLIP = "#9e9e9e"
_PREVIEW_NO_SLIP_SEL = "#616161"


def _doc_style(parent):
    """The project's resolved style delta reached via the parent window's document,
    so a preview renders with the same material colors / feature styles as the Inputs
    plot. None (defaults) in headless/round-trip use where there is no document."""
    doc = getattr(parent, "doc", None)
    return getattr(doc, "style", None) if doc is not None else None


# The view the profile and polygon editors open on for a model with no geometry
# yet (Norm 1072a): about the size of the shipped models, whose median runs 130 to
# 240 ft wide and 35 to 70 ft high, nearly all from x = 0 and y = 0. The same
# physical size in both systems.
_EMPTY_VIEW = {"imperial": ((0.0, 200.0), (0.0, 100.0)),
               "si": ((0.0, 60.0), (0.0, 30.0))}


class _StartView:
    """The view of a profile or polygon editor with nothing to draw (Norm 1072a).

    ``box`` is ((x0, x1), (y0, y1)) or None. Once set it stays inside the
    preview's frame for as long as the dialog is open, so drawing the first lines
    never jumps the view to fit a point or two; points placed outside it widen
    the frame. It is set when the preview has no point to draw: on a model with
    no geometry, the default box for its units; after every item is deleted, the
    extent of what was there, so the view does not jump. While there is no point,
    the wheel (or a pinch, or the zoom buttons) changes this range about the
    pointer rather than magnifying the empty picture: a way to set the scale
    before any data goes in."""

    def __init__(self, default, box=None):
        self.default = default
        self.box = box
        self.empty = box is not None     # no item has a point (set by each draw)
        # The box was typed (View…, Norm 1105a): drawn exactly, with no margin,
        # while every point drawn is inside it.
        self.exact = False
        self._last = None                # the extent of the points last drawn
        self._anchor = None              # a scroll burst's pointer, in data

    @classmethod
    def for_model(cls, slope_data):
        """The view for an editor over ``slope_data``: the default box at once for
        a model with no profile lines and no polygons, else none until the
        preview has nothing to draw."""
        sd = slope_data or {}
        from xslope.units import normalize_unit_system
        unit = normalize_unit_system(sd.get("unit_system")) or "imperial"
        default = _EMPTY_VIEW.get(unit, _EMPTY_VIEW["imperial"])
        if any(_finite_coords(ln.get("coords")) for ln in (sd.get("profile_lines") or [])):
            return cls(default)
        if sd.get("polygons"):
            return cls(default)
        return cls(default, default)

    def drawn(self, lines):
        """Note the points being drawn: with none, the range is the box (set
        from the last picture's extent, or the default); the wheel changes it
        only while there are none."""
        self.empty = not any(_finite_coords(ln.get("coords")) for ln in lines)
        if self.empty and self.box is None:
            self.box = self._last or self.default
        self._anchor = None              # the new picture is the one on screen

    def framed(self, ax):
        """Note the extent of everything a picture with points drew (the items,
        the domain base, the max-depth line): the range kept when the last item
        is deleted, so the view stays as it was."""
        if self.empty:
            return
        (x0, y0), (x1, y1) = ax.dataLim.get_points()
        if all(math.isfinite(v) for v in (x0, x1, y0, y1)) and (x1 > x0 or y1 > y0):
            self._last = ((x0, x1), (y0, y1))

    def zoom(self, canvas, factor, vp_point, schedule):
        """The wheel or a pinch on the empty preview: the range shrinks by
        ``factor`` (> 1 zooms in) about the data point under the pointer, then the
        preview redraws. False, leaving the canvas to zoom as usual, once there
        is data. Ticks of one scroll, before the redraw lands, keep the first
        tick's point: the picture they would map through is not drawn yet."""
        if not self.empty or self.box is None or not factor > 0:
            return False
        self.exact = False
        if self._anchor is None:
            p = canvas._viewport_to_data(vp_point, clip=False)
            if p is None:
                return False
            self._anchor = p
        anchor = self._anchor
        if not canvas._at_fit():
            # A view zoomed or panned before the items were deleted: what it
            # shows becomes the range, so the first step starts from the picture
            # on screen, not the whole old extent. Fitted to that range the frame
            # adds its margins and the axis labels' room, so the range is drawn
            # once and shrunk by what that added.
            from PySide6.QtCore import QPoint
            vp = canvas.view.viewport()

            def shown():
                a = canvas._viewport_to_data(QPoint(0, vp.height()), clip=False)
                b = canvas._viewport_to_data(QPoint(vp.width(), 0), clip=False)
                return None if a is None or b is None else (a, b)

            was = shown()
            if was is not None:
                (ax0, ay0), (bx0, by0) = was
                cx, cy = (ax0 + bx0) / 2, (ay0 + by0) / 2
                hx, hy = abs(bx0 - ax0) / 2, abs(by0 - ay0) / 2
                self.box = ((cx - hx, cx + hx), (cy - hy, cy + hy))
            canvas.fit()                 # else the redraw keeps that zoom and undoes
                                         # the change (the draw clears the anchor)
            now = shown()
            if was is not None and now is not None and now[1][0] > now[0][0]:
                k = (bx0 - ax0) / (now[1][0] - now[0][0])
                self.box = ((cx - hx * k, cx + hx * k), (cy - hy * k, cy + hy * k))
        self._anchor = anchor
        px, py = anchor
        (x0, x1), (y0, y1) = self.box
        s = 1.0 / factor
        self.box = ((px + (x0 - px) * s, px + (x1 - px) * s),
                    (py + (y0 - py) * s, py + (y1 - py) * s))
        schedule()
        return True


def _finish_preview_axes(ax, start_view=None):
    """Match plot_inputs' final touches so the preview frames the section the same
    way: equal aspect (data-lim adjustable, so circles read round), no grid, a touch
    of headroom. Titles/legends are omitted — the preview is a focused thumbnail.
    ``start_view`` (a :class:`_StartView`) keeps its box inside the frame."""
    if start_view is not None:
        start_view.framed(ax)
    exact = False
    if start_view is not None and start_view.box is not None:
        (x0, x1), (y0, y1) = start_view.box
        if start_view.exact:
            (dx0, dy0), (dx1, dy1) = ax.dataLim.get_points()
            exact = start_view.empty or (x0 <= dx0 and dx1 <= x1
                                         and y0 <= dy0 and dy1 <= y1)
        if exact:
            # A typed range (View…) is shown as typed, and stays put while the
            # points drawn stay inside it: x as typed, y from its bottom, the top
            # from the plot's shape as drawn now (the same scale in x and y).
            bb = ax.get_window_extent()
            if bb.width > 0 and bb.height > 0:
                y1 = y0 + (x1 - x0) * bb.height / bb.width
            ax.set_xlim(x0, x1)
            ax.set_ylim(y0, y1)
        else:
            ax.update_datalim([(x0, y0), (x1, y1)])
            ax.autoscale_view()
    if exact:
        # The limits already draw x and y at one scale; asking for it again
        # makes matplotlib adjust them (and say so).
        ax.set_aspect("auto")
    else:
        ax.set_aspect("equal", adjustable="datalim")
    ax.grid(False)
    y0, y1 = ax.get_ylim()
    if y1 > y0 and not exact:
        pad = 0.05 * (y1 - y0)
        ax.set_ybound(y0, y1 + pad)     # as plot_inputs: a bound, not a fixed limit


# v21 polygon Type vocabulary for the polygon editor's Type combo: the template's
# own words (the polygon sheet's row-5 validation list) paired with the loader's
# internal kinds. Both halves are imported rather than restated, so the words the
# Studio offers and the kinds it stores can never drift from the file's.
POLYGON_TYPE_ITEMS = list(POLYGON_TYPE_WORDS.items())   # [(word, kind), ...]
# Display wording for a non-material kind, used in the item list and the preview.
# 'refine' has no SSR label — it is a meshing overlay, not an analysis one.
POLYGON_KIND_LABELS = dict(SSR_ZONE_LABELS, refine="Refine",
                           joints="Joint region")
# kind -> the plot feature whose color the preview borrows, so a zone previews in
# the same hue plot_inputs draws it in.
_ZONE_PREVIEW_FEATURE = {"reduce": "ssr_zone_reduce", "hold": "ssr_zone_hold",
                         "hold_elastic": "ssr_zone_elastic"}
# A refine region has no material and no analysis meaning, so it borrows no feature
# color: a muted neutral keeps it legible without reading as a soil zone.
_REFINE_PREVIEW_COLOR = "#8d6e63"


def _material_color(style, mat_id, fallback_idx, kind="material"):
    """Preview color for one polygon: an overlay's feature color when ``kind`` names
    one, otherwise the material palette entry for ``mat_id``."""
    from xslope.style import feature_style, material_style
    if kind == "refine":
        return _REFINE_PREVIEW_COLOR
    if kind == "joints":
        # The joint traces' own color, which is what plot_inputs outlines the
        # region in: the region and the lines inside it read as one thing.
        from xslope.plot import JOINT_COLOR
        return JOINT_COLOR
    if kind in _ZONE_PREVIEW_FEATURE:
        return feature_style(style, _ZONE_PREVIEW_FEATURE[kind]).get("color", "black")
    idx = mat_id if mat_id is not None else fallback_idx
    return material_style(style, idx)["color"]


def _draw_profile_preview(ax, lines, selected, max_depth, slope_data, style,
                          start_view=None):
    """Preview for the profile-line editor: ONLY the PENDING profile lines plus the
    max-depth base line — nothing else. The selected line is bold (emphasis color)
    with vertex markers; the others keep their material color, thin and dimmed. The
    max-depth base stays because this same dialog edits max_depth. The other input
    overlays (piezo / loads / reinforcement / piles) are deliberately NOT drawn here:
    Norm asked this preview stay a clean profile-lines-only view — they cluttered the
    picture and aren't what's being edited. Zone fills are NOT re-derived either
    (rebuilding them from a half-edited line is fragile), so this is a line preview
    (see the caption)."""
    from xslope.plot import plot_max_depth
    from xslope.style import resolve_style
    rstyle = resolve_style(style)
    # Blank (untyped) rows are no points: they are left out of the picture.
    lines = [dict(ln, coords=_finite_coords(ln.get("coords"))) for ln in lines]
    if max_depth is not None:
        drawable = [{"coords": ln["coords"]} for ln in lines if ln.get("coords")]
        if drawable:
            try:
                plot_max_depth(ax, drawable, max_depth, style=rstyle)
            except Exception:
                pass
    for i, ln in enumerate(lines):
        coords = ln.get("coords") or []
        if not coords:
            continue
        xs = [c[0] for c in coords]
        ys = [c[1] for c in coords]
        color = _material_color(rstyle, ln.get("mat_id"), i)
        if i == selected:
            ax.plot(xs, ys, color=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW,
                    marker="o", markersize=5, markerfacecolor=_PREVIEW_EMPH,
                    markeredgecolor="white", zorder=20)
        else:
            ax.plot(xs, ys, color=color, linewidth=1.2, alpha=_PREVIEW_DIM_ALPHA,
                    zorder=6)
    _finish_preview_axes(ax, start_view)


def _draw_polygon_preview(ax, polys, selected, slope_data, style, section=False,
                          start_view=None):
    """Preview for the polygon editor: the PENDING material zones. The selected zone
    is filled (its material color, higher opacity + hatch) with a bold emphasis edge
    and vertex markers; the others are dimmed fills. The domain base gives context
    (uncluttered, per the preview rule). Rings are closed for display."""
    from xslope.plot import plot_domain_base
    from xslope.style import resolve_style
    from .vertex_edit import ring_crossing
    rstyle = resolve_style(style)
    try:
        if section:
            # A profile-line model's overlays: drawn over the section they sit in
            # (its profile lines and max-depth line), which they snap to.
            from xslope.plot import plot_base_geometry
            plot_base_geometry(ax, slope_data, labels=False, style=rstyle)
        elif any(len(_finite_coords(pg.get("coords"))) >= 3 for pg in polys):
            # The model's base, while there is a zone to sit on it: with every
            # polygon deleted it would be the outline of a section no longer
            # there, holding the view to it.
            plot_domain_base(ax, slope_data.get("domain_polygon"), style=rstyle)
    except Exception:
        pass
    for i, pg in enumerate(polys):
        coords = _finite_coords(pg.get("coords"))    # blank rows are no points
        if len(coords) < 2:
            continue
        xs = [c[0] for c in coords] + [coords[0][0]]   # close the ring for display
        ys = [c[1] for c in coords] + [coords[0][1]]
        # A ring that crosses itself is drawn red, whether it is selected or not,
        # with an x where it crosses: OK refuses it, and the picture says why.
        hit = ring_crossing(coords)
        if hit is not None:
            ax.plot(xs, ys, color=_PREVIEW_BAD, linewidth=_PREVIEW_EMPH_LW, zorder=22,
                    gid="self_crossing")
            ax.plot([hit[0]], [hit[1]], marker="x", markersize=10, color=_PREVIEW_BAD,
                    markeredgewidth=2.5, zorder=23)
        color = _material_color(rstyle, pg.get("mat_id"), i,
                                pg.get("kind") or "material")
        if i == selected:
            ax.fill(xs, ys, facecolor=color, alpha=0.55, hatch="//",
                    edgecolor=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW, zorder=20)
            ax.plot(xs, ys, color=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW,
                    marker="o", markersize=4, markerfacecolor=_PREVIEW_EMPH,
                    markeredgecolor="white", zorder=21)
        else:
            ax.fill(xs, ys, facecolor=color, alpha=0.12, zorder=4)
            ax.plot(xs, ys, color=color, linewidth=1.0, alpha=_PREVIEW_DIM_ALPHA,
                    zorder=5)
    _finish_preview_axes(ax, start_view)


def _cell_number(v):
    """A typed cell as a number, NaN when it is blank or not a number."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return v


def _circle_radius_depth(c):
    """(Xo, Yo, R, Depth) from a pending circle row, resolving R/Depth from the row's
    Option EXACTLY as CirclesEditor.apply does — so the preview tracks the option live
    (a Radius/Intercept row previews from R, a Depth row from Depth). A blank Option,
    or a word that is none of the three, states no size: R and Depth are NaN, and the
    circle is not drawn."""
    def f(key):
        # Blank is NaN, never 0: a circle with a blank center or size is not drawn.
        return _cell_number(c.get(key))
    Xo, Yo = f("Xo"), f("Yo")
    opt = str(c.get("Option", "Depth") or "").strip().lower()
    if opt == "radius":
        R = f("R"); depth = Yo - R
    elif opt == "intercept":
        R = ((f("Xi") - Xo) ** 2 + (f("Yi") - Yo) ** 2) ** 0.5
        depth = Yo - R
    elif opt == "depth":
        depth = f("Depth"); R = Yo - depth
    else:
        R = depth = float("nan")
    return Xo, Yo, R, depth


def _circle_arc(slope_data, Xo, Yo, R, depth):
    """The clipped failure-surface arc for a circle, as a list of (x, y), or None —
    exactly what the engine draws for it. Shared by the circles drawer and its pick
    resolver so both hit-test the same geometry. Guarded: returns None on any error."""
    ground_surface = slope_data.get("ground_surface")
    if ground_surface is None or getattr(ground_surface, "is_empty", False):
        return None
    try:
        from shapely.geometry import LineString
        from xslope.slice import generate_failure_surface
        from xslope.tension_cutoff import standing_water
        crack = slope_data.get("tcrack_depth", 0)
        ok, res = generate_failure_surface(
            ground_surface, circular=True,
            circle={"Xo": Xo, "Yo": Yo, "Depth": depth, "R": R},
            tcrack_depth=crack, pools=standing_water(slope_data) if crack else None)
        if not ok:
            return None
        clipped = res[4]
        if not isinstance(clipped, LineString):
            clipped = LineString(clipped)
        return list(clipped.coords)
    except Exception:
        return None


#: Color for the search-window overlay in the circles preview — a limit on WHERE a
#: search may run is neither a trial surface (red) nor the selected circle (orange),
#: so it gets its own hue rather than borrowing one of theirs.
_WINDOW_COLOR = "#00838f"


def _ground_band(slope_data, x_lo, x_hi, n=48):
    """The ground surface between ``x_lo`` and ``x_hi`` as (xs, ys), clipped to the
    section's own x range, or None when the range falls outside it entirely."""
    import numpy as np
    gs = slope_data.get("ground_surface")
    if gs is None or getattr(gs, "is_empty", False):
        return None
    coords = list(gs.coords)
    gx = [p[0] for p in coords]
    gy = [p[1] for p in coords]
    if gx[0] > gx[-1]:
        gx, gy = gx[::-1], gy[::-1]
    lo = max(min(x_lo, x_hi), min(gx))
    hi = min(max(x_lo, x_hi), max(gx))
    if not hi > lo:
        return None
    xs = np.linspace(lo, hi, n)
    return xs, np.interp(xs, gx, gy)


def _draw_search_window(ax, slope_data, window, annot_line):
    """The search window over the section: the entry and exit ranges as bars lying on
    the ground surface, the center box as a dashed rectangle.

    Only a limit the search will actually apply is drawn — a range with one end filled
    is not a window and the engine ignores it, so drawing it would show a constraint
    that is not there. The center box is an annotation artist (like the circle centers
    it confines) because it usually sits well above the section and must not inflate
    the framed view."""
    for lo, hi, label in (("entry_x_min", "entry_x_max", "entry"),
                          ("exit_x_min", "exit_x_max", "exit")):
        if window.get(lo) is None or window.get(hi) is None:
            continue
        band = _ground_band(slope_data, window[lo], window[hi])
        if band is None:
            continue
        xs, ys = band
        ax.plot(xs, ys, color=_WINDOW_COLOR, linewidth=4.0, alpha=0.75,
                solid_capstyle="butt", zorder=8)
        text = ax.annotate(label, (xs[len(xs) // 2], ys[len(ys) // 2]),
                           textcoords="offset points", xytext=(0, 6), ha="center",
                           fontsize=7, color=_WINDOW_COLOR, zorder=9)
        text.set_in_layout(False)
    box = ("center_box_x_min", "center_box_x_max",
           "center_box_y_min", "center_box_y_max")
    if all(window.get(k) is not None for k in box):
        x0, x1, y0, y1 = (window[k] for k in box)
        annot_line([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0],
                   color=_WINDOW_COLOR, linewidth=1.2, linestyle="--")


def _draw_circles_preview(ax, circles, selected, slope_data, style, window=None):
    """Preview for the starting-circles editor: the full cross-section (base geometry
    + overlays) with the PENDING circles over it. Each circle's clipped failure arc is
    drawn as the engine does; the selected one is bold (emphasis color) with a center
    marker, a radius line to the middle of its slip surface and, for an Intercept
    circle, the point it passes through; the others faint. The center/radius are
    annotation-layer artists (in_layout=False, clipped), as in plot_circles; the
    view takes in the centers and the room above the slope for new ones
    (:func:`_frame_circle_centers`), so a center can be seen, dragged and placed.

    ``window`` is the pending search window (the editor's group, live as it is typed),
    drawn under the circles: the entry/exit ranges as bars on the ground surface, the
    center box dashed."""
    from matplotlib.lines import Line2D
    from xslope.plot import plot_base_geometry
    from xslope.style import resolve_style
    rstyle = resolve_style(style)
    plot_base_geometry(ax, slope_data, labels=False, style=rstyle)

    def _annot_line(xs, ys, **kw):
        ln = Line2D(xs, ys, **kw)
        ln.set_in_layout(False)          # keep an off-section center out of the
        ln.set_clip_box(ax.bbox)         # tight-bbox layout + view autoscale
        ln.set_clip_on(True)
        ax.add_artist(ln)

    if window:
        _draw_search_window(ax, slope_data, window, _annot_line)

    for i, c in enumerate(circles):
        Xo, Yo, R, depth = _circle_radius_depth(c)
        if not R > 0:                  # unsized (NaN) or degenerate: nothing to draw
            continue
        emph = (i == selected)
        arc = _circle_arc(slope_data, Xo, Yo, R, depth)
        if arc:
            ax_ = [p[0] for p in arc]; ay_ = [p[1] for p in arc]
            if emph:
                ax.plot(ax_, ay_, color=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW,
                        zorder=20)
            else:
                ax.plot(ax_, ay_, color="red", linestyle="--", linewidth=1.0,
                        alpha=_PREVIEW_OTHER_ALPHA, zorder=6)
        else:
            # No slip surface (it leaves through the model's side, or never cuts
            # the ground twice): the whole circle, gray and dotted (Norm 1052a), so
            # it can be seen and fixed rather than drawing nothing.
            import numpy as _np
            t = _np.linspace(0.0, 2.0 * _np.pi, 241)
            _annot_line(Xo + R * _np.cos(t), Yo + R * _np.sin(t),
                        color=_PREVIEW_NO_SLIP_SEL if emph else _PREVIEW_NO_SLIP,
                        linestyle=":", linewidth=2.2 if emph else 1.4)
        if emph:
            # Center +, radius line and depth line, all as annotation artists so
            # they never blow up the framed section. The radius points at the middle
            # of the slip surface, as the main plot's arrow does (Norm).
            _annot_line([Xo], [Yo], marker="+", color=_PREVIEW_EMPH, linestyle="None",
                        markersize=12, markeredgewidth=2)
            if arc:
                mx, my = arc[len(arc) // 2]
                _annot_line([Xo, mx], [Yo, my], color=_PREVIEW_EMPH, linewidth=1.2)
            # The point an Intercept circle passes through (Norm 1060a). A Depth
            # circle gets no mark: the profile line it touches is drawn already,
            # and a depth line or a dot on it only got in the way (1061, 1062a).
            opt = str(c.get("Option") or "").strip().lower()
            mark = None
            if opt == "intercept":
                mark = (_cell_number(c.get("Xi")), _cell_number(c.get("Yi")))
            if mark is not None and all(math.isfinite(v) for v in mark):
                _annot_line([mark[0]], [mark[1]], marker="o", linestyle="None",
                            color=_PREVIEW_EMPH, markersize=8,
                            markeredgecolor="white", markeredgewidth=1.5)
    _frame_circle_centers(ax, circles, slope_data)
    _finish_preview_axes(ax)


def _section_bottom(slope_data):
    """The model's bottom elevation: the max-depth line of a profile model, else
    the bottom of the domain. None when the model has neither."""
    md = slope_data.get("max_depth")
    try:
        if md is not None and math.isfinite(float(md)):
            return float(md)
    except (TypeError, ValueError):
        pass
    dom = slope_data.get("domain_polygon")
    try:
        return float(dom.bounds[1])
    except Exception:
        return None


def _frame_circle_centers(ax, circles, slope_data):
    """Take every circle's center into the view, and the room above the slope a new
    center is clicked in: the slope's height again above its crest, where the
    generator puts its centers (Norm 1038a). The centers are drawn as annotations,
    which the framing leaves out, so they are added to the data limits here."""
    pts = []
    for c in circles:
        Xo, Yo = _cell_number(c.get("Xo")), _cell_number(c.get("Yo"))
        if math.isfinite(Xo) and math.isfinite(Yo):
            pts.append((Xo, Yo))
    gs = slope_data.get("ground_surface")
    try:
        xs, ys = zip(*gs.coords)
        lo, hi = min(ys), max(ys)
        pts.append(((min(xs) + max(xs)) / 2.0, hi + (hi - lo)))
    except Exception:
        pass
    if pts:
        ax.update_datalim(pts)
        ax.autoscale_view()


# --------------------------------------------------------------------------- #
# Overlay-feature previews (reinforcement / piles / line loads / non-circular /
# distributed loads / piezometric lines). These edit features that layer OVER the
# base geometry, so each preview draws the FULL cross-section as backdrop — the base
# geometry plus every other overlay — and then draws the feature being edited itself,
# the selected object emphasized and the rest dimmed. Same emphasis/dim vocabulary as
# the geometry previews above.
# --------------------------------------------------------------------------- #
def _draw_section_context(ax, slope_data, style, include=()):
    """Backdrop for a feature preview — Norm's rule: keep it uncluttered, just
    enough to confirm placement. Draws the base geometry (profile/polygon layers
    + max-depth/domain base) and ONLY the overlay features named in ``include``.
    The one standing inclusion: the dloads editor passes ('piezo',), since a
    distributed load often represents a water load and reads against the water
    line. Guarded so a half-edited model can never blank the backdrop."""
    from xslope import plot as _p
    try:
        _p.plot_base_geometry(ax, slope_data, labels=False, style=style)
    except Exception:
        pass
    extras = {
        "piezo": lambda: _p.plot_piezo_line(ax, slope_data, style=style),
        "dloads": lambda: _p.plot_dloads(ax, slope_data, style=style),
    }
    for name in include:
        fn = extras.get(name)
        if fn is not None:
            try:
                fn()
            except Exception:
                pass


def _new_vertex():
    """A new row of an x/y point table (profile lines, polygons, piezometric
    lines, seepage boundaries): blank, not (0, 0). A row added to type into is not a point until it is typed; read as
    (0, 0) it put a vertex at the origin — in the preview, under the drawing's
    rubber band, and in the model on OK."""
    return {"x": float("nan"), "y": float("nan")}


def _finite_coords(coords):
    """``coords`` without the blank (non-numeric) points a table's untyped rows
    give: what is saved, and what the checks on OK read."""
    out = []
    for c in coords or []:
        try:
            x, y = float(c[0]), float(c[1])
        except (TypeError, ValueError, IndexError):
            continue
        if math.isfinite(x) and math.isfinite(y):
            out.append((x, y))
    return out


def _coord_field(key, header=None, **kw):
    """A coordinate column of a point table (every x/y, end point and center in
    Studio's editors): a blank cell reads back blank (NaN), not 0.0, so a cleared
    or untyped cell is no point rather than a point at the origin. Marked
    ``coord``, which is what :func:`_point_rows` reads."""
    f = Field(key, key if header is None else header, blank=float("nan"), **kw)
    f.coord = True
    return f


def _is_number(v):
    """True for a finite number (a typed coordinate), False for a blank."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return False
    return math.isfinite(v)


def _point_rows(rows, fields):
    """``rows`` less the ones that are not points yet: a row whose coordinate cells
    (the ``coord`` fields) are not all numbers — one added to type into and left
    blank, or half typed — is not drawn, not picked and not saved. The other cells
    of such a row go with it; a typed coordinate is what makes a row a point (or a
    line, for the two-end-point tables)."""
    keys = [f.key for f in fields if getattr(f, "coord", False)]
    return [r for r in rows if all(_is_number(r.get(k)) for k in keys)]


def _xy(row, kx, ky):
    """(x, y) floats from a pending row, or None if either is blank/half-typed.

    A blank is None, NaN or empty text, and it is not zero: read as 0 it drew (and
    picked) a point at the origin that nobody had entered."""
    try:
        x, y = float(row.get(kx)), float(row.get(ky))
    except (TypeError, ValueError):
        return None
    return (x, y) if math.isfinite(x) and math.isfinite(y) else None


def _draw_reinforcement_preview(ax, rows, selected, slope_data, style):
    """Preview for the reinforcement editor: the base geometry ONLY (profile/polygon
    layers + domain base — no loads, surfaces, or other overlays; Norm: they get in
    the way here) with each pending line from (x1,y1)→(x2,y2). The selected line is
    bold (emphasis color) with endpoint markers; the others keep the reinforcement
    color, thin and dimmed. Pullout-length positions — lp1 measured from end 1 and
    lp2 from end 2, where the available tension reaches t_max — are dotted on every
    line, mirroring the standard reinforcement plot's tension breakpoints: they are
    part of the geometry being edited."""
    import math as _math
    from xslope.plot import plot_base_geometry
    from xslope.style import resolve_style, feature_style
    rstyle = resolve_style(style)
    try:
        plot_base_geometry(ax, slope_data, labels=False, style=rstyle)
    except Exception:
        pass
    base = feature_style(rstyle, "reinforcement").get("color", "darkgray")
    for i, r in enumerate(rows):
        p1, p2 = _xy(r, "x1", "y1"), _xy(r, "x2", "y2")
        if p1 is None or p2 is None:
            continue
        xs, ys = [p1[0], p2[0]], [p1[1], p2[1]]
        emph = i == selected
        if emph:
            ax.plot(xs, ys, color=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW,
                    marker="o", markersize=6, markerfacecolor=_PREVIEW_EMPH,
                    markeredgecolor="white", zorder=20)
        else:
            # Full strength with a thin dark outline (Norm 1076a): the plot's gray,
            # faded, all but vanished on a zone's fill.
            from matplotlib import patheffects
            ax.plot(xs, ys, color=base, linewidth=2.0, zorder=6,
                    path_effects=[patheffects.Stroke(linewidth=3.4,
                                                     foreground=_REINF_OUTLINE),
                                  patheffects.Normal()])
        # Pullout-length breakpoints along the line (only when 0 < lp < length).
        dx, dy = p2[0] - p1[0], p2[1] - p1[1]
        length = _math.hypot(dx, dy)
        if length <= 0:
            continue
        ux, uy = dx / length, dy / length
        for lp_key, (ox, oy), sgn in (("lp1", p1, +1), ("lp2", p2, -1)):
            try:
                lp = float(r.get(lp_key, 0) or 0)
            except (TypeError, ValueError):
                continue
            if 0 < lp < length:
                px, py = ox + sgn * ux * lp, oy + sgn * uy * lp
                if emph:
                    ax.plot([px], [py], marker="o", markersize=7,
                            markerfacecolor="white", markeredgecolor=_PREVIEW_EMPH,
                            markeredgewidth=1.8, zorder=21)
                else:
                    ax.plot([px], [py], marker="o", markersize=4, color=base,
                            alpha=_PREVIEW_OTHER_ALPHA, zorder=7)
    _finish_preview_axes(ax)


def _draw_joints_preview(ax, rows, selected, slope_data, style):
    """Preview for the joints editor: the base geometry with each pending joint
    line from (x1,y1)→(x2,y2), drawn the way the inputs plot draws one — a dark
    dashed line with short ticks on both sides, the section-drawing mark for a
    surface the two sides can slide on. The selected line is bold with endpoint
    markers; the others are dimmed.

    Past the count the inputs plot stops ticking at, the unselected lines lose
    the ticks and go solid the same way — on a generated network the ticks are
    all a reader sees. The SELECTED line keeps the full mark whatever the count,
    because finding the row you are editing is what this preview is for."""
    from xslope.plot import (plot_base_geometry, draw_joint_ticks, JOINT_COLOR,
                             joint_linestyle, joint_ticks_wanted)
    from xslope.style import resolve_style
    rstyle = resolve_style(style)
    try:
        plot_base_geometry(ax, slope_data, labels=False, style=rstyle)
    except Exception:
        pass
    span = _preview_span(ax, slope_data)
    ticks = joint_ticks_wanted(len(rows))
    dash = joint_linestyle(len(rows))
    for i, r in enumerate(rows):
        p1, p2 = _xy(r, "x1", "y1"), _xy(r, "x2", "y2")
        if p1 is None or p2 is None:
            continue
        xs, ys = [p1[0], p2[0]], [p1[1], p2[1]]
        emph = i == selected
        color = _PREVIEW_EMPH if emph else JOINT_COLOR
        if emph:
            ax.plot(xs, ys, color=color, linewidth=_PREVIEW_EMPH_LW,
                    linestyle="--", marker="o", markersize=6,
                    markerfacecolor=color, markeredgecolor="white", zorder=20)
            draw_joint_ticks(ax, xs, ys, span, color, alpha=0.95, zorder=20)
        else:
            ax.plot(xs, ys, color=color, linewidth=2.0, linestyle=dash,
                    alpha=_PREVIEW_OTHER_ALPHA, zorder=6)
            if ticks:
                draw_joint_ticks(ax, xs, ys, span, color,
                                 alpha=_PREVIEW_OTHER_ALPHA, zorder=6)
    _finish_preview_axes(ax)


def _preview_span(ax, slope_data):
    """The width of the section a preview is drawn on, for the tick length."""
    dom = slope_data.get("domain_polygon")
    try:
        x0, y0, x1, y1 = dom.bounds
        return max(x1 - x0, y1 - y0, 1.0)
    except Exception:
        return 1.0


def _draw_piles_preview(ax, rows, selected, slope_data, style):
    """Preview for the piles editor: each pending pile from (x1,y1)→(x2,y2) over the
    full section. The selected pile is bold (emphasis color) with a square cap marker
    at its upper end and a downward-triangle tip marker at its lower end; the others
    keep the pile color, thinner and dimmed."""
    from xslope.style import resolve_style, feature_style
    rstyle = resolve_style(style)
    _draw_section_context(ax, slope_data, rstyle)
    base = feature_style(rstyle, "piles").get("color", "green")
    for i, p in enumerate(rows):
        p1, p2 = _xy(p, "x1", "y1"), _xy(p, "x2", "y2")
        if p1 is None or p2 is None:
            continue
        xs, ys = [p1[0], p2[0]], [p1[1], p2[1]]
        if i == selected:
            ax.plot(xs, ys, color=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW + 1.0,
                    solid_capstyle="butt", zorder=20)
            cap, tip = (p1, p2) if p1[1] >= p2[1] else (p2, p1)  # cap = upper end
            ax.plot([cap[0]], [cap[1]], marker="s", markersize=9, color=_PREVIEW_EMPH,
                    markeredgecolor="white", markeredgewidth=1.2, zorder=21)
            ax.plot([tip[0]], [tip[1]], marker="v", markersize=10, color=_PREVIEW_EMPH,
                    markeredgecolor="white", markeredgewidth=1.2, zorder=21)
        else:
            ax.plot(xs, ys, color=base, linewidth=3.0, alpha=_PREVIEW_OTHER_ALPHA,
                    solid_capstyle="butt", zorder=6)
    _finish_preview_axes(ax)


def _lload_angle(ll):
    """A line load's direction in degrees; a blank one is straight down (-90), as
    the loader and :meth:`LineLoadsEditor.apply` read it."""
    a = ll.get("angle")
    return -90.0 if a is None else float(a)


def _draw_line_loads_preview(ax, rows, selected, slope_data, style):
    """Preview for the line-loads editor: each pending load as an arrow pointing IN
    the force direction, its head on the point of application (mirrors plot_line_loads
    exactly, but with the selected load emphasized and the others dimmed). Arrow-tail
    length is 6% of the model span, so the glyph stays in view. No label: the table
    names each load, and the selected one is the orange arrow (Norm 1077a: close
    loads' labels ran into each other)."""
    import numpy as np
    from xslope.style import resolve_style
    rstyle = resolve_style(style)
    # Trial surfaces don't inform load placement (and a far circle center can inflate
    # the frame), so the section + other overlays are context enough here.
    _draw_section_context(ax, slope_data, rstyle)
    gs = slope_data.get("ground_surface")
    if gs is not None and not getattr(gs, "is_empty", False):
        xs = [p[0] for p in gs.coords]
        span = max(xs) - min(xs)
    else:
        span = 100.0
    alen = 0.06 * span
    for i, ll in enumerate(rows):
        pt = _xy(ll, "x", "y")
        if pt is None:
            continue
        try:
            ang = np.radians(_lload_angle(ll))
            P = float(ll.get("P", 0) or 0)
        except (TypeError, ValueError):
            continue
        x, y = pt
        tx, ty = x - np.cos(ang) * alen, y - np.sin(ang) * alen
        emph = (i == selected)
        color = _PREVIEW_EMPH if emph else "purple"
        lw = _PREVIEW_EMPH_LW if emph else 2.0
        alpha = 1.0 if emph else _PREVIEW_OTHER_ALPHA
        ax.annotate("", xy=(x, y), xytext=(tx, ty), annotation_clip=False,
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, alpha=alpha))
        # The point the load acts at, on the ground surface (Norm).
        ax.plot([x], [y], linestyle="None", marker="o", markersize=7 if emph else 5,
                color=color, markeredgecolor="white", markeredgewidth=1.2,
                alpha=alpha, zorder=21 if emph else 7)
        ax.plot([tx], [ty], linestyle="None")   # keep the arrow framed
    _finish_preview_axes(ax)


def _draw_seep_bc_preview(ax, entries, selected, slope_data, style, set_no=1):
    """Preview for the seep BC editor: the base geometry with every boundary in the
    set drawn as its polyline — the selected entry bold (emphasis color) with point
    markers, the others dimmed in the same hue families the main canvas uses (set-1
    head navy / reservoir azure / flux green / exit face red; set 2 rose / seagreen /
    orangered). ``entries`` mirrors the widget's list order (heads … fluxes … exit
    face) as dicts with 'kind' and 'coords'."""
    from xslope.plot import _SEEP_BC_RESERVOIR, _SEEP_BC_SET2_HEAD
    from xslope.style import resolve_style, feature_style
    rstyle = resolve_style(style)
    _draw_section_context(ax, slope_data, rstyle)
    if int(set_no) == 1:
        colors = {"head": feature_style(rstyle, "seep_bc").get("color", "darkblue"),
                  "reservoir": _SEEP_BC_RESERVOIR[0],
                  "flux": feature_style(rstyle, "seep_flux").get("color", "darkgreen"),
                  "exit": feature_style(rstyle, "seep_exit_face").get("color", "red")}
    else:
        colors = {"head": _SEEP_BC_SET2_HEAD[0], "reservoir": _SEEP_BC_SET2_HEAD[0],
                  "flux": "seagreen", "exit": "orangered"}
    styles = {"head": "--", "reservoir": "--", "flux": "-.", "exit": "--"}
    for i, e in enumerate(entries):
        coords = [c for c in (e.get("coords") or []) if c is not None]
        if not coords:
            continue
        xs = [c[0] for c in coords]
        ys = [c[1] for c in coords]
        kind = str(e.get("kind") or "head").strip().lower()
        if i == selected:
            ax.plot(xs, ys, color=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW,
                    marker="o", markersize=5, markerfacecolor=_PREVIEW_EMPH,
                    markeredgecolor="white", zorder=20)
        else:
            # A boundary given as one point (a head, or an exit face one node long)
            # has no line to draw: a dot marks it, as plot.py draws it on the canvas
            # (marker 'o', 2.5 x the line width).
            dot = len(coords) == 1
            # Dimmed, as context; wide enough that the dashes read over the zones.
            lw = 3.0
            ax.plot(xs, ys, color=colors.get(kind, "darkblue"),
                    linestyle=styles.get(kind, "--"), linewidth=lw,
                    marker="o" if dot else None, markersize=2.5 * lw,
                    alpha=_PREVIEW_OTHER_ALPHA, zorder=6)
    _finish_preview_axes(ax)


_NCPT_MARKER = {"Fixed": "s", "Horiz": "D", "Free": "o"}   # per movement type


def _noncirc_point_movement(value, i, n):
    """The Movement the non-circular search gives point ``i`` of ``n`` (in table
    order): Free, Horiz or Fixed matched in any case, and a blank Free (Norm
    1069a). ``None`` for a word that is none of these, which the model checks
    refuse."""
    from xslope.fileio import noncirc_movement
    word = noncirc_movement(value)
    if word is None:
        return "Free"
    return word if word in _NCPT_MARKER else None


def _noncirc_blank_text(i, n):
    """A blank Movement cell's placeholder: what the search does with the point."""
    return f"{_noncirc_point_movement(None, i, n)} (blank)"


def _noncirc_slip_note(slope_data, pts):
    """Why a non-circular surface through ``pts`` makes no slip surface, or None
    when it makes one (Norm 1066a): the engine's own test, said in words."""
    pts = [p for p in pts if p is not None and all(math.isfinite(v) for v in p)]
    gs = slope_data.get("ground_surface")
    if len(pts) < 2 or gs is None or getattr(gs, "is_empty", False):
        return None
    try:
        from xslope.slice import generate_failure_surface
        ok, res = generate_failure_surface(
            gs, circular=False,
            non_circ=[{"X": float(x), "Y": float(y), "Movement": "Free"} for x, y in pts],
            tcrack_depth=slope_data.get("tcrack_depth", 0))
    except Exception as exc:
        ok, res = False, str(exc)
    if ok:
        return None
    text = str(res)
    rule = "both ends must reach it or lie above it"
    if "intersection points" in text and "got 1" in text:
        return f"The surface crosses the ground surface only once; {rule}."
    if "intersection points" in text and "got 0" in text:
        return f"The surface doesn't cross the ground surface; {rule}."
    return f"The surface has no slip surface: {text}"


def _draw_noncirc_preview(ax, rows, selected, slope_data, style):
    """Preview for the non-circular editor: the base geometry ONLY (profile/polygon
    layers + max-depth base — no piezo or other overlays; Norm's declutter) with the
    pending polyline (all rows) drawn bold, each vertex marked with a per-movement
    glyph — □ Fixed, ◇ Horiz-only, ○ Free — and the selected vertex enlarged and
    filled. Horiz vertices also carry a small ↔ direction glyph. A blank Movement is
    drawn as the search reads it (Free), and a word that is
    no Movement as ×. Points are ordered left→right as entered."""
    import numpy as np
    from xslope.plot import plot_base_geometry
    from xslope.style import resolve_style
    rstyle = resolve_style(style)
    try:
        plot_base_geometry(ax, slope_data, labels=False, style=rstyle)
    except Exception:
        pass
    pts = []
    for k, r in enumerate(rows):
        pt = _xy(r, "X", "Y")
        if pt is not None:
            pts.append((pt[0], pt[1],
                        _noncirc_point_movement(r.get("Movement"), k, len(rows))))
    # No slip surface: gray dots, as a circle with none is (Norm 1066a).
    bad = _noncirc_slip_note(slope_data, [(p[0], p[1]) for p in pts]) is not None
    line_color = _PREVIEW_NO_SLIP_SEL if bad else _PREVIEW_EMPH
    if len(pts) >= 2:
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=line_color,
                linewidth=2.2 if bad else _PREVIEW_EMPH_LW,
                linestyle=":" if bad else "-", zorder=18)
    xs = [p[0] for p in pts]
    glyph = ((max(xs) - min(xs)) * 0.035) if len(xs) >= 2 and max(xs) > min(xs) else 1.0
    for i, (x, y, mv) in enumerate(pts):
        emph = (i == selected)
        # Horiz vertices carry a ↔ direction glyph UNDER the marker, so an open
        # (non-selected) marker shows it through and the caption legend explains it.
        if mv == "Horiz":
            ax.annotate("", xy=(x + glyph, y), xytext=(x - glyph, y), zorder=19,
                        annotation_clip=False,
                        arrowprops=dict(arrowstyle="<->", color=_PREVIEW_EMPH, lw=1.5))
        ax.plot([x], [y], marker=_NCPT_MARKER.get(mv, "X"),
                markersize=11 if emph else 7, color=line_color,
                markerfacecolor=line_color if emph else "white",
                markeredgecolor=line_color, markeredgewidth=1.6, zorder=20)
    _finish_preview_axes(ax)


def _draw_dload_block(ax, block, color, gamma_w, emph, vertical=False):
    """Draw one distributed-load block: its surface polyline, the load-profile line
    (surface offset by Normal/γ_w, i.e. the equivalent water depth) and pressure
    arrows sampled along it. Emphasized blocks use the emphasis color, full opacity
    and a heavier weight; the rest dim to context. Raises nothing the caller doesn't
    guard — a half-typed point skips the whole block.

    ``vertical`` is the v21 Direction: a vertical block is DRAWN vertical — arrows
    straight up off the loaded surface rather than leaning with it — matching
    plot_dloads, so the preview shows the direction the user just picked."""
    import numpy as np
    pts = []
    for p in block:
        try:
            pts.append((float(p["X"]), float(p["Y"]), float(p["Normal"])))
        except (TypeError, ValueError, KeyError):
            return
    if len(pts) < 2 or gamma_w <= 0:
        return
    ec = _PREVIEW_EMPH if emph else color
    lw = _PREVIEW_EMPH_LW if emph else 1.6
    alpha = 0.95 if emph else _PREVIEW_OTHER_ALPHA
    z = 20 if emph else 6
    xs = [p[0] for p in pts]
    ax.plot(xs, [p[1] for p in pts], color=ec, linewidth=lw, alpha=alpha, zorder=z)
    total_dx = max(xs) - min(xs)
    step = (total_dx / 14) if total_dx > 0 else 1.0   # ~14 arrows across the block
    top_xs, top_ys = [], []
    for i in range(len(pts) - 1):
        x1, y1, n1 = pts[i]
        x2, y2, n2 = pts[i + 1]
        dx, dy = x2 - x1, y2 - y1
        seg = np.hypot(dx, dy)
        if seg == 0:
            continue
        if vertical:
            perp_x, perp_y = 0.0, 1.0          # gravity surcharge: straight up
        else:
            perp_x, perp_y = -dy / seg, dx / seg  # segment dir +90° (away from soil)
        n = max(1, int(round(abs(dx) / step))) if step else 1
        for t in np.linspace(0, 1, n + 1):
            x, y = x1 + t * dx, y1 + t * dy
            h = (n1 + t * (n2 - n1)) / gamma_w
            ax_, ay_ = x + perp_x * h, y + perp_y * h
            top_xs.append(ax_)
            top_ys.append(ay_)
            if h > 1e-6:
                ax.annotate("", xy=(x, y), xytext=(ax_, ay_), annotation_clip=False,
                            arrowprops=dict(arrowstyle="-|>", color=ec, alpha=alpha,
                                            lw=lw * 0.6, shrinkA=0, shrinkB=0))
    if top_xs:
        ax.plot(top_xs, top_ys, color=ec, linewidth=lw, alpha=alpha, zorder=z)


def _draw_dloads_preview(ax, set1_blocks, set2_blocks, active_set, selected_block,
                         slope_data, style, set_dirs=None):
    """Preview for the distributed-loads editor: both sets on the section (set 1 and
    set 2 in their distinct feature colors, so a rapid-drawdown pair reads apart), the
    selected block of the ACTIVE tab emphasized and everything else dimmed. Follows the
    active set tab and the selected load within it."""
    from xslope.style import resolve_style, feature_style
    from xslope.units import require_gamma_water
    rstyle = resolve_style(style)
    _draw_section_context(ax, slope_data, rstyle, include=("piezo",))
    # A Studio project always carries gamma_water (seeded on new/loaded projects), so
    # read it loudly here rather than masking a missing value with a hardcoded default
    # that could preview arrows at the wrong scale for the model's unit system.
    gamma_w = require_gamma_water(slope_data, "distributed-load preview")
    c1 = feature_style(rstyle, "dloads").get("color", "purple")
    c2 = feature_style(rstyle, "dloads2").get("color", "orange")
    dirs = set_dirs or ([], [])
    for si, (blocks, color) in enumerate(((set1_blocks, c1), (set2_blocks, c2))):
        sd = dirs[si] if si < len(dirs) else []
        for bi, block in enumerate(blocks or []):
            emph = (si == active_set and bi == selected_block)
            vert = str(sd[bi] if bi < len(sd) else "normal").lower() == "vertical"
            try:
                _draw_dload_block(ax, block, color, gamma_w, emph, vertical=vert)
            except Exception:
                pass
    _finish_preview_axes(ax)


def _draw_piezo_preview(ax, rows_per_tab, active_tab, slope_data, style):
    """Preview for the piezometric-lines editor: BOTH piezo lines on the section, the
    one whose tab is active bold (emphasis color) with vertex markers, the other in
    its own color, thin and dimmed. Line 2 is the rapid-drawdown / second table."""
    from xslope.style import resolve_style, feature_style
    rstyle = resolve_style(style)
    _draw_section_context(ax, slope_data, rstyle)
    colors = [feature_style(rstyle, "piezo_line").get("color", "b"),
              feature_style(rstyle, "piezo_line2").get("color", "skyblue")]
    for ti, rows in enumerate(rows_per_tab):
        pts = [p for p in (_xy(r, "x", "y") for r in rows) if p is not None]
        if not pts:
            continue
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        if ti == active_tab:
            ax.plot(xs, ys, color=_PREVIEW_EMPH, linewidth=_PREVIEW_EMPH_LW,
                    marker="o", markersize=5, markerfacecolor=_PREVIEW_EMPH,
                    markeredgecolor="white", zorder=20)
        else:
            ax.plot(xs, ys, color=colors[ti] if ti < len(colors) else "gray",
                    linewidth=1.6, marker="o", markersize=3,
                    alpha=_PREVIEW_OTHER_ALPHA, zorder=6)
    _finish_preview_axes(ax)


# --------------------------------------------------------------------------- #
# Preview-pane PICK resolvers — the inverse of the drawers above. Each maps a
# clicked (x, y) + a data-unit tolerance (both from the canvas, tol already scaled
# from ~8 screen px through the current zoom) to a selection target, hit-testing
# the SAME pending geometry its drawer renders. They return None for a click beyond
# tolerance (empty space), so the wiring leaves the selection untouched. Point-to-
# segment/polyline distance is the shared `_line_dist`; a two-point list is a
# single segment, so vertex/segment/polyline picks all go through it.
# --------------------------------------------------------------------------- #
from shapely.geometry import Point as _Point, Polygon as _Polygon


def _pick_circles(rows, x, y, tol, slope_data):
    """Nearest starting-circle row to the click — by its clipped failure arc (or the
    full circle if the arc can't be built) or its center marker. Row index or None."""
    pt = _Point(x, y)
    best_i, best_d = None, float("inf")
    for i, c in enumerate(rows):
        Xo, Yo, R, depth = _circle_radius_depth(c)
        if not R > 0:                  # unsized (NaN) or degenerate: nothing to pick
            continue
        d = pt.distance(_Point(Xo, Yo))                         # center marker
        arc = _circle_arc(slope_data, Xo, Yo, R, depth)
        if arc:
            d = min(d, _line_dist(pt, arc))                     # the drawn arc
        else:
            d = min(d, abs(((x - Xo) ** 2 + (y - Yo) ** 2) ** 0.5 - R))
        if d < best_d:
            best_i, best_d = i, d
    return best_i if best_d <= tol else None


def _pick_line_rows(rows, x, y, tol):
    """Nearest 2-endpoint line row (reinforcement / piles): the segment or either
    endpoint (all select the same row). Row index within tol, else None."""
    pt = _Point(x, y)
    best_i, best_d = None, float("inf")
    for i, r in enumerate(rows):
        p1, p2 = _xy(r, "x1", "y1"), _xy(r, "x2", "y2")
        if p1 is None or p2 is None:
            continue
        d = _line_dist(pt, [p1, p2])
        if d < best_d:
            best_i, best_d = i, d
    return best_i if best_d <= tol else None


def _pick_line_loads(rows, x, y, tol, slope_data):
    """Nearest line-load row — its arrow (tail→application point). Mirrors the arrow
    geometry the drawer builds (tail length = 6% of the model span). Row or None."""
    import numpy as np
    pt = _Point(x, y)
    gs = slope_data.get("ground_surface")
    if gs is not None and not getattr(gs, "is_empty", False):
        xs = [p[0] for p in gs.coords]
        span = max(xs) - min(xs)
    else:
        span = 100.0
    alen = 0.06 * span
    best_i, best_d = None, float("inf")
    for i, ll in enumerate(rows):
        p = _xy(ll, "x", "y")
        if p is None:
            continue
        try:
            ang = np.radians(_lload_angle(ll))
        except (TypeError, ValueError):
            continue
        px, py = p
        tx, ty = px - np.cos(ang) * alen, py - np.sin(ang) * alen
        d = _line_dist(pt, [(tx, ty), (px, py)])
        if d < best_d:
            best_i, best_d = i, d
    return best_i if best_d <= tol else None


def _pick_noncirc(rows, x, y, tol):
    """Non-circular surface: nearest vertex row, or (failing that) the nearest
    segment's start-vertex row. Row index within tol, else None."""
    pt = _Point(x, y)
    pts, idx = [], []
    for i, r in enumerate(rows):
        p = _xy(r, "X", "Y")
        if p is not None:
            pts.append(p); idx.append(i)
    vbest_i, vbest_d = None, float("inf")
    for k, p in enumerate(pts):
        d = pt.distance(_Point(p))
        if d < vbest_d:
            vbest_i, vbest_d = idx[k], d
    if vbest_d <= tol:
        return vbest_i
    sbest_i, sbest_d = None, float("inf")
    for k in range(len(pts) - 1):
        d = _line_dist(pt, [pts[k], pts[k + 1]])
        if d < sbest_d:
            sbest_i, sbest_d = idx[k], d
    return sbest_i if sbest_d <= tol else None


def _pick_matgeom_lines(lines, x, y, tol, closed):
    """Profile lines / polygons. Returns ``(feature, row|None)``: a vertex within tol
    → (that line, that vertex row); else a segment/edge within tol → (that line,
    None); else, for polygons (``closed``), a click inside a zone → (that zone,
    None). None when nothing is within tolerance. Vertices win over edges/interior,
    mirroring the emphasis the drawer gives them."""
    pt = _Point(x, y)
    vfeat, vrow, vd = None, None, float("inf")
    efeat, ed = None, float("inf")
    for fi, ln in enumerate(lines):
        coords = ln.get("coords") or []
        if not coords:
            continue
        for ri, c in enumerate(coords):
            d = pt.distance(_Point(c[0], c[1]))
            if d < vd:
                vfeat, vrow, vd = fi, ri, d
        ring = list(coords) + ([coords[0]] if closed and len(coords) >= 2 else [])
        if len(ring) >= 2:
            d = _line_dist(pt, ring)
            if d < ed:
                efeat, ed = fi, d
    if vfeat is not None and vd <= tol:
        return (vfeat, vrow)
    if efeat is not None and ed <= tol:
        return (efeat, None)
    if closed:                              # interior: the smallest containing zone
        cfeat, carea = None, float("inf")
        for fi, ln in enumerate(lines):
            coords = ln.get("coords") or []
            if len(coords) < 3:
                continue
            try:
                poly = _Polygon(coords)
                if poly.contains(pt) and poly.area < carea:
                    cfeat, carea = fi, poly.area
            except Exception:
                pass
        if cfeat is not None:
            return (cfeat, None)
    return None


def _pick_piezo(rows_per_tab, x, y, tol):
    """Piezometric lines. Returns ``(tab, row|None)``: the tab of the nearest line and
    the nearest vertex row on it (or None for a bare segment hit). None beyond tol.
    A hit on the OTHER tab's line switches the active tab (its line 'becomes active')."""
    pt = _Point(x, y)
    vtab, vrow, vd = None, None, float("inf")
    stab, srow, sd = None, None, float("inf")
    for ti, rows in enumerate(rows_per_tab):
        pts, ridx = [], []
        for i, r in enumerate(rows):
            p = _xy(r, "x", "y")
            if p is not None:
                pts.append(p); ridx.append(i)
        for k, p in enumerate(pts):
            d = pt.distance(_Point(p))
            if d < vd:
                vtab, vrow, vd = ti, ridx[k], d
        for k in range(len(pts) - 1):
            d = _line_dist(pt, [pts[k], pts[k + 1]])
            if d < sd:
                stab, srow, sd = ti, ridx[k], d
    if vtab is not None and vd <= tol:
        return (vtab, vrow)
    if stab is not None and sd <= tol:
        return (stab, srow)
    return None


def _pick_dloads(set_blocks, x, y, tol):
    """Distributed loads. ``set_blocks = (blocks_set1, blocks_set2)``. Returns
    ``(set, block)`` for the nearest block outline (its surface polyline) within tol,
    else None. A hit in the other set switches the active tab to it."""
    pt = _Point(x, y)
    best = (None, None, float("inf"))
    for si, blocks in enumerate(set_blocks):
        for bi, block in enumerate(blocks or []):
            coords = []
            ok = True
            for p in block:
                try:
                    coords.append((float(p["X"]), float(p["Y"])))
                except (TypeError, ValueError, KeyError):
                    ok = False
                    break
            if not ok or len(coords) < 2:
                continue
            d = _line_dist(pt, coords)
            if d < best[2]:
                best = (si, bi, d)
    return (best[0], best[1]) if best[2] <= tol else None


# --------------------------------------------------------------------------- #
# Fitting a table to its own content
#
# A table dialog that opens with a column past its right edge is a table dialog with
# a hidden input, and one that gives every column the width of its widest is a dialog
# most of whose width is blank: an x-coordinate does not need the room a
# "geosynthetic" combo does, and seventeen columns sized for that combo is a
# seventeen-hundred pixel dialog. So each column is measured on ITS OWN widest thing
# — header text, cell text, and the cell WIDGETS a combo column is made of, whose
# width no item hint knows about — and given that, plus a cushion.
#
# A numeric column is floored at the widest ordinary number instead of at its header,
# so a table opened EMPTY is as wide as the same table opened full and typing the
# first row never moves a column; a text column floors on its header, which is the
# widest thing it is guaranteed to hold.
#
# Everything is measured in the widget's own font, so the fit follows the font, the
# display and the platform instead of a pixel guess made on one of them.
# --------------------------------------------------------------------------- #

#: Rows of empty table to leave visible below the last one, so a short table still
#: looks like something you can add to.
_TABLE_SPARE_ROWS = 3
#: Preview-pane depth, in lines of the dialog's own text. Deep enough to read a
#: cross-section in; it scales with the font rather than fixing a pixel height.
_PREVIEW_MIN_LINES = 16
#: The depth the preview will not go below even on a screen too short for the rest:
#: a picture this deep plus its caption is still a picture. Below this the pane would
#: be a strip, and a dialog that will not fit on the screen at all is worse than a
#: shallow one -- it opens with its top edge above the desktop, where the table and
#: the Add row / Remove selected buttons cannot be reached (issue #3).
_PREVIEW_FLOOR_LINES = 6
#: Empty rows the table pane keeps below its last one when the screen is too short
#: for the full :data:`_TABLE_SPARE_ROWS` -- still a table you can see yourself
#: adding to, and the pane has a scroll bar for the rows past it.
_TABLE_FLOOR_SPARE_ROWS = 1
#: A negative number written to the display precision — the widest ordinary thing a
#: numeric cell holds. It floors a NUMERIC column's width, so a table opened EMPTY is
#: as wide as the same table opened full, and typing the first row does not need a
#: resize.
_NUMBER_SAMPLE = "-" + "0" * _DISPLAY_SIG_DIGITS + "."
#: A free-text column's floor — room for a name a little longer than "Line 10".
_TEXT_SAMPLE = "0" * 12


def _combo_need(combo):
    """The width choice box ``combo`` needs to show its longest choice, or its
    placeholder (a blank cell's grayed wording, such as "Fixed (blank)"), in full:
    that text's width inside the style's own frame and arrow (sizeFromContents),
    so macOS's rounded box with its up/down arrows gets the room it draws.
    Measuring the choices alone cut a blank Movement off at "Fixed (" ."""
    from PySide6.QtCore import QSize
    from PySide6.QtWidgets import QStyle, QStyleOptionComboBox
    fm = combo.fontMetrics()
    texts = [combo.itemText(i) for i in range(combo.count())]
    texts.append(combo.placeholderText())
    longest = max((fm.horizontalAdvance(t) for t in texts if t), default=0)
    opt = QStyleOptionComboBox()
    opt.initFrom(combo)
    opt.editable = combo.isEditable()
    return combo.style().sizeFromContents(
        QStyle.CT_ComboBox, opt, QSize(longest, fm.height()), combo).width()


def _column_widths(table, numeric, widgets=None):
    """The width each column needs to show its own widest content, header included.

    ``numeric`` is the set of column indexes holding numbers; those are the ones
    floored at :data:`_NUMBER_SAMPLE`. ``widgets`` maps a column whose cells are
    widgets to a sample of that widget, measured as a row's own widget would be
    (Qt's column hint reads a cell widget's sizeHint held within its minimum and
    maximum width). It floors the column the same way: with no rows there is no
    widget to measure, and a column sized to its header alone is overrun by the
    first row added."""
    from PySide6.QtWidgets import QComboBox, QStyle

    widgets = widgets or {}
    header = table.horizontalHeader()
    fm = table.fontMetrics()
    cushion = fm.horizontalAdvance("00")                    # one em-ish, both sides
    number = fm.horizontalAdvance(_NUMBER_SAMPLE) + cushion
    # A free-text column (a label, a name) floors on a sample wider than its
    # header so a short entry does not leave it cramped.
    text_floor = fm.horizontalAdvance(_TEXT_SAMPLE) + cushion
    widths = []
    for c in range(table.columnCount()):
        sample = widgets.get(c)
        combo = isinstance(sample, QComboBox)
        w = max(table.sizeHintForColumn(c), header.sectionSizeHint(c),
                0 if sample is None else
                _combo_need(sample) + cushion if combo else
                min(max(sample.sizeHint().width(), sample.minimumWidth()),
                    sample.maximumWidth()))
        free_text = False
        for r in range(table.rowCount()):
            cell = table.cellWidget(r, c)
            if isinstance(cell, QComboBox):
                # Just wide enough for the longest choice it offers, or its
                # placeholder, in the style's box: a combo's own sizeHint pads
                # well beyond that.
                w = max(w, _combo_need(cell) + cushion)
                combo = True
            elif cell is not None:
                w = max(w, cell.sizeHint().width())
            else:
                # Measured row by row rather than left to sizeHintForColumn, which
                # only looks at the rows currently in the viewport: the longest
                # label in a forty-row table is usually not one of the first
                # twenty, and a fit that had not seen it would cut it off.
                item = table.item(r, c)
                if item is not None and item.text():
                    w = max(w, fm.horizontalAdvance(item.text()))
                    if c not in numeric:
                        free_text = True
        if not combo:                # a combo column's cushion is already in
            w += cushion
        if c in numeric:
            w = max(w, number)
        elif free_text:
            w = max(w, text_floor)
        widths.append(max(w, header.minimumSectionSize()))
    return widths


def _fit_columns(table, numeric, widgets=None):
    """Size each column to its own content (:func:`_column_widths`). Returns the
    viewport width the VISIBLE columns need.

    The sections stay Interactive at the fitted width rather than stretching to fill
    the viewport: a fitted column is already as wide as the widest thing in it, so
    sharing out spare width only pads it, and a dialog dragged narrower would take
    that width back out of every column at once. Left alone, the fit survives a
    resize in both directions — the spare width is blank space on the right, and a
    dialog dragged narrower than its columns scrolls, which is the one direction a
    table has a scroll bar for. The user keeps the column drag Interactive means."""
    header = table.horizontalHeader()
    # Forget the previous fit before measuring: a minimum section size left standing
    # is reported back as the sections' own hint, so re-fitting would ratchet the
    # columns wider every time it ran.
    header.setMinimumSectionSize(-1)
    header.setSectionResizeMode(QHeaderView.Interactive)
    header.setStretchLastSection(False)
    widths = _column_widths(table, numeric, widgets)
    for c, w in enumerate(widths):
        header.resizeSection(c, w)
    return sum(w for c, w in enumerate(widths) if not table.isColumnHidden(c))


def _dialog_width_for(dialog, editable):
    """The width ``dialog`` needs to show every visible column of the table pane
    ``editable``: the pane's fitted width plus the dialog's own margins, and never
    narrower than the rest of the dialog already needs — the view toggle and usage
    checkboxes above the table, the buttons below it. A four-column table does not
    get to fold the toggle bar."""
    margins = dialog.layout().contentsMargins()
    return max(editable.columns_width() + margins.left() + margins.right(),
               dialog.layout().minimumSize().width())


def _set_dialog_width(dialog, want, cap=None, grow_only=False):
    """Take ``dialog`` to ``want`` pixels wide, never past ``cap`` or the screen.

    ``grow_only`` for a dialog already on screen: showing a hidden column (a usage
    toggle ticked back on) or switching to a wider view must not leave a column past
    the right edge, but neither may it take back width the user gave the dialog
    themselves. It is applied after the caps, so a dialog someone has already made
    wider than the screen (a headless capture does exactly that) is left alone."""
    if cap is not None:
        want = min(want, cap)
    screen = dialog.screen() or QApplication.primaryScreen()
    if screen is not None:
        want = min(want, screen.availableGeometry().width())
    if grow_only:
        want = max(want, dialog.width())
    if want != dialog.width():
        dialog.resize(want, dialog.height())


def _fit_dialog_to_columns(dialog, editable, cap=None, grow_only=False):
    """Set ``dialog``'s width to what the fitted columns of ``editable`` need."""
    _set_dialog_width(dialog, _dialog_width_for(dialog, editable),
                      cap=cap, grow_only=grow_only)


def _grow_dialog_to(dialog, want):
    """Widen ``dialog`` to ``want`` if it is narrower than that; never shrink it."""
    _set_dialog_width(dialog, want, grow_only=True)


#: The largest size an input editor with a preview opens at (logical pixels), and
#: the share of the screen's usable width and height it takes when that is less:
#: large enough that the preview is a working picture, small enough that the main
#: window still shows around it.
_EDITOR_OPEN_MAX = (1600, 1000)
_EDITOR_OPEN_SHARE = 0.75


def _editor_screen(dialog, parent=None):
    """The screen an editor opens on: its parent window's, else its own."""
    win = parent.window() if parent is not None else None
    return ((win.screen() if win is not None else None) or dialog.screen()
            or QApplication.primaryScreen())


def _editor_available(dialog, parent=None):
    """The usable size of that screen less the window frame, which lies outside
    the size a resize sets. Before the dialog is shown its own frame is unknown,
    so the parent window's frame stands in for it (the same window manager draws
    both). None without a screen."""
    screen = _editor_screen(dialog, parent)
    if screen is None:
        return None
    avail = screen.availableGeometry()
    win = parent.window() if parent is not None else None
    fw = fh = 0
    if win is not None:
        fw = max(0, win.frameGeometry().width() - win.geometry().width())
        fh = max(0, win.frameGeometry().height() - win.geometry().height())
    return avail.width() - fw, avail.height() - fh


def _editor_open_size(dialog, parent=None):
    """min(:data:`_EDITOR_OPEN_MAX`, :data:`_EDITOR_OPEN_SHARE` of the screen)."""
    avail = _editor_available(dialog, parent)
    if avail is None:
        return _EDITOR_OPEN_MAX
    return (min(_EDITOR_OPEN_MAX[0], int(_EDITOR_OPEN_SHARE * avail[0])),
            min(_EDITOR_OPEN_MAX[1], int(_EDITOR_OPEN_SHARE * avail[1])))


def _ints(text):
    """"1200,800" -> [1200, 800]; None for anything else."""
    try:
        out = [int(v) for v in str(text).split(",")]
    except (TypeError, ValueError):
        return None
    return out if out and all(v >= 0 for v in out) else None


class _EditorGeometry(QObject):
    """An input editor's opening size, and the size and splitter positions the user
    leaves it at, remembered per editor in Studio's settings.

    It opens at :func:`_editor_open_size`, never smaller than the size it opened at
    before (``old``), with the splitters laid out by the dialog's own
    ``layout(width)`` so the preview takes the extra width. A size the user has left
    it at replaces that, held inside the screen it opens on. ``reserve`` keeps that
    many pixels of the screen's height free under a remembered size: a dialog with
    a generator grows when the generator's summary line appears, and a window
    already at the bottom of the screen would take the line's room out of the
    preview instead.

    Saved when the dialog closes (OK or Cancel), and only when its size changed
    after it was shown or a splitter was dragged, so a dialog opened and closed
    untouched leaves nothing behind."""

    KEY = "editor_geometry"

    def __init__(self, dialog, key, splitters, reserve=0, fit_height=False):
        super().__init__(dialog)
        self.dialog = dialog
        self.key = key
        # Open at the height the dialog's content asks for, not the editors'
        # height: an editor whose table rarely holds more than a few rows
        # (Starting circles, Line loads; Norm) would only give the spare height to
        # an empty table. True, or a callable giving a height not to open under.
        self._fit_height = fit_height
        self._splitters = splitters          # () -> {name: QSplitter}
        self._reserve = int(reserve)
        self._baseline = None
        self._moved = False
        self._watched = []
        dialog.installEventFilter(self)
        dialog.finished.connect(self.save)
        self._watch()

    def _settings(self):
        from PySide6.QtCore import QSettings
        return QSettings("XSlope", "XSlope Studio")

    def _watch(self):
        for sp in self._splitters().values():
            if not any(sp is w for w in self._watched):
                self._watched.append(sp)
                sp.splitterMoved.connect(self._on_moved)

    def _on_moved(self, *_):
        self._moved = True

    def open(self, parent, old, layout=None):
        """Size the dialog for opening (see the class docstring)."""
        w, h = _editor_open_size(self.dialog, parent)
        if self._fit_height:
            self.dialog.ensurePolished()
            lay = self.dialog.layout()
            if lay is not None:
                lay.activate()
            want = max(self.dialog.sizeHint().height(),
                       self.dialog.minimumSizeHint().height())
            if callable(self._fit_height):
                want = max(want, int(self._fit_height()))
            self.dialog.resize(max(w, old[0]), min(h, want))
        else:
            self.dialog.resize(max(w, old[0]), max(h, old[1]))
        if layout is not None:
            layout(self.dialog.width())
        s = self._settings()
        size = _ints(s.value(f"{self.KEY}/{self.key}/size", ""))
        if size and len(size) == 2:
            avail = _editor_available(self.dialog, parent)
            if avail is not None:
                size = [min(size[0], avail[0]),
                        min(size[1], max(1, avail[1] - self._reserve))]
            self.dialog.resize(*size)
        for name, sp in self._splitters().items():
            self.restore_splitter(name, sp, settings=s)

    def restore_splitter(self, name, splitter, settings=None):
        """Put a splitter where the user left it (also for one a dialog builds
        later, as the line editors' table view does on every switch)."""
        s = settings or self._settings()
        sizes = _ints(s.value(f"{self.KEY}/{self.key}/split/{name}", ""))
        if sizes and len(sizes) == splitter.count():
            splitter.setSizes(sizes)
        self._watch()

    def eventFilter(self, obj, event):
        if obj is self.dialog and event.type() == QEvent.Show and self._baseline is None:
            # Taken once the show has settled: the size the dialog is on screen at,
            # against which a change by the user is told.
            QTimer.singleShot(0, self._take_baseline)
        return False

    def _take_baseline(self):
        try:
            self._baseline = (self.dialog.width(), self.dialog.height())
        except RuntimeError:
            pass

    def save(self, *_):
        if self._baseline is None:
            return
        size = (self.dialog.width(), self.dialog.height())
        if size == self._baseline and not self._moved:
            return
        s = self._settings()
        s.setValue(f"{self.KEY}/{self.key}/size", f"{size[0]},{size[1]}")
        for name, sp in self._splitters().items():
            s.setValue(f"{self.KEY}/{self.key}/split/{name}",
                       ",".join(str(v) for v in sp.sizes()))


class _GripHandle(QSplitterHandle):
    """A splitter handle that shows where to grab it: a short rounded bar in its
    middle. The platform's own handle is a few pixels with nothing drawn on it,
    so the line editors' table/preview split could not be found (Norm)."""

    BAR = (44, 4)                        # length, thickness (px)
    COLOR = "#9e9e9e"

    def paintEvent(self, event):
        from PySide6.QtGui import QColor, QPainter
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.setPen(Qt.NoPen)
        p.setBrush(QColor(self.COLOR))
        ln, th = self.BAR
        r = self.rect()
        if self.orientation() == Qt.Vertical:      # a horizontal bar
            p.drawRoundedRect((r.width() - ln) / 2, (r.height() - th) / 2, ln, th,
                              th / 2, th / 2)
        else:
            p.drawRoundedRect((r.width() - th) / 2, (r.height() - ln) / 2, th, ln,
                              th / 2, th / 2)
        p.end()


class _GripSplitter(QSplitter):
    """A QSplitter whose handle carries a visible grip (:class:`_GripHandle`) and
    whose panes cannot be dragged shut: a table dragged to nothing left no sign of
    how to get it back."""

    HANDLE = 10                          # px

    def __init__(self, orientation, parent=None):
        super().__init__(orientation, parent)
        self.setHandleWidth(self.HANDLE)
        self.setChildrenCollapsible(False)

    def createHandle(self):
        return _GripHandle(self.orientation(), self)


def _split_rest(splitter, fixed, width, margins=None):
    """Give the splitter's panes their ``fixed`` widths and the last pane (the
    preview) whatever is left of ``width``."""
    m = margins or (0, 0)
    inner = width - m[0] - m[1] - (len(fixed)) * splitter.handleWidth()
    splitter.setSizes(list(fixed) + [max(0, inner - sum(fixed))])


class _TableVertexHost:
    """The vertex editor's view of point tables (studio/vertex_edit.py): item ``i``
    is table ``i``'s rows read as (x, y) under ``keys``. Every write goes through
    the table, as a typed edit does, and one gesture is one step of the history."""

    def __init__(self, tables, current, keys, new_values, history, schedule):
        self._tables = tables              # () -> [_EditableTable]
        self._current = current            # () -> active table index
        self._kx, self._ky = keys
        # A new point's other columns: a dict, or (at, n) -> dict for values that
        # depend on where the point goes in a table of n rows (the non-circular
        # surface's Movement, Norm 1067b).
        self._new = new_values if callable(new_values) else dict(new_values or {})
        self._history = history            # () -> EditHistory | None
        self._schedule = schedule

    def vertex_edit_items(self):
        return [[(r.get(self._kx), r.get(self._ky)) for r in t.result_rows()]
                for t in self._tables()]

    def vertex_edit_current(self):
        return self._current()

    def _table(self):
        tables = self._tables()
        i = self._current()
        return tables[i] if 0 <= i < len(tables) else None

    def vertex_edit_selected_row(self):
        t = self._table()
        return t.selected_row() if t is not None else -1

    def vertex_edit_select_row(self, row):
        """Select row ``row`` of the selected item's table; None selects none."""
        t = self._table()
        if t is not None:
            if row is None:
                t.clear_row()
            else:
                t.select_row(row)

    def vertex_edit_apply(self, ops, select=None, merge=None):
        import contextlib
        history = self._history()
        tables = self._tables()
        with (history.batch(merge) if history is not None else contextlib.nullcontext()):
            for op in ops:
                t = tables[op[1]]
                if op[0] == "move":
                    t.set_row_values(op[2], {self._kx: op[3], self._ky: op[4]})
                elif op[0] == "insert":
                    new = (self._new(op[2], t.table.rowCount()) if callable(self._new)
                           else dict(self._new))
                    t.insert_row(op[2], dict(new, **{self._kx: op[3],
                                                     self._ky: op[4]}))
                elif op[0] == "delete":
                    t.remove_row(op[2])
        t = self._table()
        if select is not None and t is not None:
            t.select_row(select)
        self._schedule()


class _RowsVertexHost:
    """The vertex editor's view of a table whose rows are the items
    (studio/vertex_edit.py): item ``i`` is row ``i``'s points, one for each (x key,
    y key) pair of ``ends`` that is filled in, in order — a reinforcement line's,
    pile's or joint's two ends, a line load's one point. The row selected is the
    item. Which of its points is selected is kept here and shown in the view by
    selecting that point's cells (``view.highlight_point``). Every write goes
    through the view, as a typed edit does, and one gesture is one step of the
    history.

    ``view()`` is the table (``_EditableTable``) or the list view
    (``_LineListView``), which both offer ``point_rows``, ``selected_row``,
    ``set_row_values``, ``remove_row`` and ``highlight_point``."""

    def __init__(self, view, ends, history, schedule):
        self._view = view                  # () -> the view
        self._ends = [tuple(e) for e in ends]
        self._history = history            # () -> EditHistory | None
        self._schedule = schedule
        self._point = None                 # (row, end) of the selected point

    def _rows(self):
        v = self._view()
        return v.point_rows() if v is not None else []

    def _filled(self, row):
        """The ends of ``row`` that are filled in, as indices into ``ends``."""
        return [k for k, (kx, ky) in enumerate(self._ends) if _xy(row, kx, ky) is not None]

    def vertex_edit_items(self):
        return [[_xy(r, *self._ends[k]) for k in self._filled(r)] for r in self._rows()]

    def vertex_edit_current(self):
        v = self._view()
        return v.selected_row() if v is not None else -1

    def vertex_edit_selected_row(self):
        cur = self.vertex_edit_current()
        if self._point is None or self._point[0] != cur:
            return None
        rows = self._rows()
        if not (0 <= cur < len(rows)):
            return None
        filled = self._filled(rows[cur])
        return filled.index(self._point[1]) if self._point[1] in filled else None

    def vertex_edit_select_row(self, row):
        """Select point ``row`` of the selected item (an index into its filled
        points); None selects no point and leaves the item selected."""
        v = self._view()
        cur = self.vertex_edit_current()
        self._point = None
        if row is not None and v is not None:
            rows = self._rows()
            filled = self._filled(rows[cur]) if 0 <= cur < len(rows) else []
            if 0 <= row < len(filled):
                self._point = (cur, filled[row])
        if v is not None and self._point is not None:
            v.highlight_point(cur, self._ends[self._point[1]])

    def cell_selected(self, row, key):
        """The view's current cell moved to field ``key`` of row ``row``: a point's
        x or y cell selects that point, any other cell none."""
        self._point = None
        for k, pair in enumerate(self._ends):
            if key in pair:
                self._point = (row, k)

    def vertex_edit_apply(self, ops, select=None, merge=None):
        import contextlib
        v = self._view()
        if v is None:
            return
        history = self._history()
        nan = float("nan")
        with (history.batch(merge) if history is not None else contextlib.nullcontext()):
            for op in ops:
                i = op[1]
                rows = self._rows()
                if not (0 <= i < len(rows)):
                    continue
                filled = self._filled(rows[i])
                if op[0] == "move" and 0 <= op[2] < len(filled):
                    kx, ky = self._ends[filled[op[2]]]
                    v.set_row_values(i, {kx: op[3], ky: op[4]})
                elif op[0] == "insert":
                    # A point placed while drawing goes into the first blank end.
                    blank = [k for k in range(len(self._ends)) if k not in filled]
                    if blank:
                        kx, ky = self._ends[blank[0]]
                        v.set_row_values(i, {kx: op[3], ky: op[4]})
                elif op[0] == "delete" and 0 <= op[2] < len(filled):
                    kx, ky = self._ends[filled[op[2]]]
                    v.set_row_values(i, {kx: nan, ky: nan})
        if select is not None:
            self.vertex_edit_select_row(select)
        self._schedule()

    def vertex_edit_remove_item(self):
        """Esc while a new item is drawn, or Delete on the preview with the item
        selected and none of its points: its row goes."""
        v = self._view()
        cur = self.vertex_edit_current()
        if v is not None and cur >= 0:
            self._point = None
            v.remove_row(cur)
            self._schedule()


class _CircleVertexHost(_RowsVertexHost):
    """The vertex editor's view of the starting circles (studio/vertex_edit.py, kind
    "circle"): row ``i`` is a circle whose points are the point it passes through
    (an Intercept circle's) and its center. Drawing places the center first, then
    writes the second click as the size it calls for (Norm 1045a): Intercept
    through a point, Depth tangent to a horizontal line, else Radius."""

    def __init__(self, view, history, schedule):
        super().__init__(view, [("Xi", "Yi"), ("Xo", "Yo")], history, schedule)

    @staticmethod
    def _option(row):
        return str(row.get("Option") or "").strip().lower()

    def _filled(self, row):
        center = _xy(row, "Xo", "Yo") is not None
        out = []
        if _xy(row, "Xi", "Yi") is not None and (self._option(row) == "intercept"
                                                 or not center):
            out.append(0)
        if center:
            out.append(1)
        return out

    def vertex_edit_selected_row(self):
        """The center, whenever a circle is selected, whatever table cell is
        current (Norm 1054a): one mark, always in the same place, and the arrow
        keys move the center."""
        cur = self.vertex_edit_current()
        rows = self._rows()
        if not (0 <= cur < len(rows)):
            return None
        filled = self._filled(rows[cur])
        return filled.index(1) if 1 in filled else None

    def vertex_edit_circle(self, i):
        """Circle ``i`` as the vertex editor draws it: its Option (lower case), its
        center and the point it passes through ((x, y) or None), and its Depth and
        R (None when blank)."""
        rows = self._rows()
        if not (0 <= i < len(rows)):
            return {}
        row = rows[i]

        def num(key):
            v = _cell_number(row.get(key))
            return v if math.isfinite(v) else None
        return {"option": self._option(row), "center": _xy(row, "Xo", "Yo"),
                "edge": _xy(row, "Xi", "Yi"), "depth": num("Depth"), "r": num("R")}

    def vertex_edit_apply(self, ops, select=None, merge=None):
        import contextlib
        v = self._view()
        if v is None:
            return
        history = self._history()
        nan = float("nan")
        with (history.batch(merge) if history is not None else contextlib.nullcontext()):
            for op in ops:
                i = op[1]
                rows = self._rows()
                if not (0 <= i < len(rows)):
                    continue
                row = rows[i]
                if op[0] == "circle_size":           # the second click
                    mode, a, b = op[2], op[3], op[4]
                    if mode == "intercept":
                        vals = {"Option": "Intercept", "Xi": a, "Yi": b}
                    elif mode == "depth":
                        vals = {"Option": "Depth", "Depth": a, "Xi": nan, "Yi": nan}
                    else:
                        vals = {"Option": "Radius", "R": a, "Xi": nan, "Yi": nan}
                    v.set_row_values(i, vals)
                elif op[0] == "insert":              # the center: the first click
                    v.set_row_values(i, {"Xo": op[3], "Yo": op[4]})
                elif op[0] in ("move", "delete"):
                    filled = self._filled(row)
                    if not (0 <= op[2] < len(filled)):
                        continue
                    end = filled[op[2]]
                    kx, ky = self._ends[end]
                    if op[0] == "move":
                        v.set_row_values(i, {kx: op[3], ky: op[4]})
                    else:
                        vals = {kx: nan, ky: nan}
                        if end == 0 and self._option(row) == "depth":
                            vals["Depth"] = nan
                        v.set_row_values(i, vals)
        if select is not None:
            self.vertex_edit_select_row(select)
        self._schedule()


class TableEditorDialog(QDialog):
    """Editable table over a list of dict records.

    ``usage_toggles`` (a list of analysis tags, e.g. ``["lem", "fem"]``) adds a row
    of checkboxes that show/hide the columns specific to each analysis, so the user
    sees only the inputs relevant to what they're doing. The toggle state persists
    per dialog. When omitted, a static color legend is shown instead.

    ``preview_draw`` (a hook ``draw(ax, rows, selected_index)``) attaches a live
    preview pane on the right behind a splitter — the highlight follows the selected
    table row. This keeps a pure-table editor a table (no list-view rewrite); only the
    editors that pass a hook (currently starting circles) grow a preview.

    ``preview_below`` stacks that preview UNDER the table instead of beside it, and
    sizes the dialog from the table's measured content (see :func:`_fit_columns`). A
    wide table and a preview cannot both have the width they need side by side, and
    the table is the half that loses columns off its right edge when they compete —
    so a table with more columns than a pane's width can hold takes the full width
    and the section, which is wide and short anyway, takes the space below it.

    ``side_column`` (with the preview beside the table) puts the generator's bar and
    ``extra_widget`` under the table in a column of their own, the preview taking
    the dialog's full height beside it (the circles editor, Norm 1039a).

    ``extra_widget`` is a widget of settings that belong to the table as a whole
    rather than to any row of it (the circles editor's search window), placed under
    the table and above the buttons. It is reached back as ``dlg.extra``. Two optional
    hooks on it are honoured: ``set_on_change(cb)`` wires it to the live preview, and
    ``validate() -> message`` refuses OK with that message rather than letting the
    dialog save something a run would refuse.

    ``generate`` (a hook ``propose() -> (rows, message, reason)``) adds a button that
    derives the whole table from the model. It follows the same contract as a
    preflight remedy: a button that cannot run is DIMMED with the reason in its
    tooltip rather than live and failing when pressed, and what it will do is stated
    before it does it. The proposed rows land in the table, not in the document, so
    the preview shows them and Cancel still discards them."""

    def __init__(self, title, fields, rows, new_row, parent=None, help_text=None,
                 usage_toggles=None, preview_draw=None, preview_caption=None,
                 pick_resolve=None, field_help=None, unit_labels=None,
                 generate=None, preview_below=False, extra_widget=None,
                 dim_rule=None, vertex_edit=None, length_unit=None,
                 side_column=False, noun="row", row_actions=None, fit_height=False):
        # vertex_edit: the vertex editor's spec for a table of points (the
        #   non-circular surface): {"keys": (x key, y key), "order": None |
        #   "ascending" | "monotone", "new_values": {...} for an inserted point's
        #   other columns, "model": (points, segments) to snap to, "item_label"}.
        #   With it the preview gets the vertex tools, and the dialog an undo history.
        #   With "kind": "point" (or "segment") each ROW is an item instead (a line
        #   load), with "ends": [(x key, y key), ...] its points and "along" (a
        #   callable giving a polyline) the line its points are kept on; Add row
        #   then draws the new item. With "kind": "circle" (the starting
        #   circles), "host" is the rows' host class (_CircleVertexHost) and
        #   "circle_arc" (xo, yo, r) -> the failure arc the circle makes.
        super().__init__(parent)
        self.setWindowTitle(title)
        self._title = title
        self._fields = fields
        self._vertex_edit = None
        self._history = None
        self._unit_labels = unit_labels
        self._preview_draw = preview_draw
        self._preview = None
        # ``pick_resolve(x, y, tol, rows) -> row_index | None`` maps a preview click
        # to the table row to select (None = beyond tolerance, leave selection).
        self._pick_resolve = pick_resolve
        # Optional field-key -> help-text mapping for the context-sensitive help
        # strip (see attach_help). None (the default) leaves the dialog without one.
        self._field_help = field_help
        self.resize(min(1200, 160 + 110 * len(fields)), 460)
        layout = QVBoxLayout(self)
        if help_text:
            layout.addWidget(_help_label(help_text))
        on_change = self._on_table_edit if preview_draw is not None else None
        on_select = self._schedule_preview if preview_draw is not None else None
        # ``dim_rule`` (row dict -> keys to gray) grays the cells a row's own
        # choices leave unread, as the worksheet does (the circles' Option).
        self._ve_kind = (vertex_edit or {}).get("kind", "line")
        rows_are_items = vertex_edit is not None and self._ve_kind != "line"
        if vertex_edit is not None and not rows_are_items and not rows:
            # An empty line (the non-circular surface) opens with one blank row,
            # to type or paste into, which the first click on the preview fills.
            rows = [new_row()]
        # row_actions: whole-table actions beside Add / Remove, as the line
        #   editors' (text, tooltip, run(dialog), applies(dialog) or None): the
        #   circles' Remove all (Norm).
        bound = [(text, tip, (lambda cb=run: cb(self)),
                  None if applies is None else (lambda rule=applies: rule(self)))
                 for text, tip, run, applies in (row_actions or [])]
        self._editable = _EditableTable(fields, rows, new_row, noun=noun,
                                        extra_actions=bound,
                                        on_change=on_change, on_select=on_select,
                                        unit_labels=self._unit_labels,
                                        dim_rule=dim_rule,
                                        on_typed=self._typed_into_table,
                                        on_add=self._added_row if rows_are_items else None)
        if usage_toggles:
            layout.addLayout(self._build_toggle_bar(usage_toggles, fields))
        else:
            legend = _usage_legend(fields)
            if legend:
                layout.addWidget(legend)
        if preview_draw is not None:
            from .canvas import PreviewPane
            self._preview = PreviewPane(
                lambda ax: self._preview_draw(ax, self._editable.result_rows(),
                                              self._editable.selected_row()),
                caption=preview_caption)
            # The axes' unit: ``length_unit`` from an editor whose table headers
            # carry none, else the length of ``unit_labels``.
            self._preview.set_length_unit(length_unit or _length_unit(self._unit_labels))
            if self._pick_resolve is not None:
                self._preview.clicked.connect(self._on_preview_click)
            if vertex_edit is not None:
                from .vertex_edit import EditHistory, VertexEditController
                self._history = EditHistory(self._capture, self._restore, self)
                if rows_are_items and vertex_edit.get("host") is not None:
                    # A host of the editor's own (the circles').
                    self._ve_host = vertex_edit["host"](
                        lambda: self._editable, lambda: self._history,
                        self._schedule_preview)
                elif rows_are_items:
                    self._ve_host = _RowsVertexHost(
                        lambda: self._editable, vertex_edit["ends"],
                        lambda: self._history, self._schedule_preview)
                else:
                    self._ve_host = _TableVertexHost(
                        lambda: [self._editable], lambda: 0, vertex_edit["keys"],
                        vertex_edit.get("new_values"), lambda: self._history,
                        self._schedule_preview)
                self._vertex_edit = VertexEditController(
                    self._preview, self._ve_host, order=vertex_edit.get("order"),
                    model=vertex_edit.get("model") or ((), ()),
                    item_label=vertex_edit.get("item_label", "item"),
                    history=self._history, draw_empty=True, kind=self._ve_kind,
                    along=vertex_edit.get("along"),
                    along_label=vertex_edit.get("along_label", "ground surface"),
                    circle_arc=vertex_edit.get("circle_arc"),
                    circle_floor=vertex_edit.get("circle_floor"),
                    note=vertex_edit.get("note"))
                if rows_are_items:
                    self._editable.table.currentCellChanged.connect(
                        self._rows_cell_changed)
                else:
                    self._editable.table.currentCellChanged.connect(
                        self._vertex_edit.refresh_selection)
            split = QSplitter(Qt.Vertical if preview_below else Qt.Horizontal)
            self._side_layout = None
            if side_column and not preview_below:
                col = QWidget()
                cl = QVBoxLayout(col)
                cl.setContentsMargins(0, 0, 0, 0)
                cl.addWidget(self._editable, 1)
                self._side_col, self._side_layout = col, cl
                split.addWidget(col)
            else:
                split.addWidget(self._editable)
            split.addWidget(self._preview)
            self._split = split
            layout.addWidget(split, 1)
            # The table keeps the room its rows (below) or fitted columns (beside)
            # ask for and the preview takes the rest, so dragging the dialog bigger
            # grows the picture.
            split.setStretchFactor(0, 0)
            split.setStretchFactor(1, 1)
            if not preview_below:
                self.resize(min(1280, 620 + 110 * len(fields)), 520)
        else:
            layout.addWidget(self._editable)
        below = getattr(self, "_side_layout", None) or layout
        if generate is not None:
            below.addLayout(self._build_generate_bar(generate))
        self.extra = extra_widget
        if extra_widget is not None:
            below.addWidget(extra_widget)
            if self._preview is not None and hasattr(extra_widget, "set_on_change"):
                extra_widget.set_on_change(self._schedule_preview)
        _ok_cancel(self, layout)
        if usage_toggles:
            self._apply_toggles()      # set initial column visibility
        if self._preview is not None:
            self._preview.refresh_now()
        if self._field_help is not None:
            attach_help(self, self._field_help,
                       _table_help_resolver(lambda: self._editable, lambda: self._fields))
            _wire_cell_help(self._help_strip, self._editable, self._fields, self._field_help)
        # Sized from its own table where the table IS the dialog's width — the
        # preview stacked below it. A preview BESIDE the table splits the width with
        # it, so there the table's fit is not the dialog's width and the opening
        # size stays the split one.
        self._content_sized = bool(preview_below)
        if preview_below:
            # Last, so the measurement sees every strip the dialog ended up with.
            self._size_to_content()
        if self._preview is not None:
            # Opened larger than the content needs, up to the editors' size (and
            # as the user last left it), the preview taking the extra. A dialog with
            # a generator keeps the room under it the generator's summary line
            # grows the window into.
            # The side-column splitter is saved under its own name: the stacked
            # layout's saved heights would be read as widths.
            split_name = "side" if self._side_layout is not None else "main"
            self._geometry = _EditorGeometry(
                self, title, lambda: {split_name: self._split},
                reserve=self._summary_reserve() if generate is not None else 0,
                fit_height=fit_height)

            def _layout(width):
                if preview_below:
                    return       # the splitter's stretch gives the picture the height
                m = self.layout().contentsMargins()
                table_w = max(self._editable.columns_width(),
                              self._editable.minimumSizeHint().width())
                if self._side_layout is not None:
                    table_w = max(table_w, self._side_col.minimumSizeHint().width())
                _split_rest(self._split, [table_w], width, (m.left(), m.right()))

            self._geometry.open(parent, (self.width(), self.height()), _layout)
        if self._history is not None:
            self._history.start()
            from .vertex_edit import install_undo_shortcuts
            install_undo_shortcuts(self, self._history)
            self._vertex_edit.item_changed()    # an empty surface opens drawing

    def _summary_reserve(self):
        """The height a generator's summary line takes when it appears: three
        wrapped lines and the layout's spacing, in the dialog's own font."""
        return 3 * self.fontMetrics().lineSpacing() + max(0, self.layout().spacing())

    # --- vertex editing and undo (the non-circular surface) --------------------
    def _on_table_edit(self, *_):
        self._schedule_preview()
        if self._history is not None:
            self._history.record()
        if self._vertex_edit is not None:
            self._vertex_edit.refresh_selection()

    def _typed_into_table(self):
        """A cell typed or a block pasted into the table: the points come from the
        table now, so a drawing in progress ends (Norm 1023a), and a later click
        on the preview adds no point and Esc takes nothing away."""
        ve = getattr(self, "_vertex_edit", None)
        if ve is not None:
            ve.stop_drawing(select_none=False)

    def _added_row(self, index):
        """Add row on a table whose rows are items (the line loads): the new item
        is drawn — a click places it — and Esc takes it away again."""
        ve = getattr(self, "_vertex_edit", None)
        if ve is None:
            return
        self._editable.select_row(index)
        ve.start_drawing(new=True)

    def _rows_cell_changed(self, row, col, prev_row, _prev_col):
        """The table's current cell moved (rows are items): a point's x or y cell
        selects that point; another row is another item."""
        key = self._fields[col].key if 0 <= col < len(self._fields) else None
        self._ve_host.cell_selected(row, key)
        if row != prev_row:
            self._vertex_edit.item_changed()
        else:
            self._vertex_edit.refresh_selection()

    def _capture(self):
        rows = self._editable.result_rows()
        return (tuple(tuple(sorted(r.items())) for r in rows),
                self._editable.selected_row())

    def _restore(self, data, sel, fallback=None):
        self._editable.replace_rows([dict(r) for r in data])
        if sel is not None and 0 <= sel < len(data):
            self._editable.select_row(sel)
        if self._vertex_edit is not None:
            self._vertex_edit.item_changed()
        self._schedule_preview()

    def accept(self):
        """OK, unless the extra widget says what it holds cannot be saved — a window
        the loader would refuse to read back is stopped here, with the pair named,
        rather than at the next open of the file."""
        extra = getattr(self, "extra", None)
        problem = extra.validate() if hasattr(extra, "validate") else ""
        if problem:
            QMessageBox.warning(self, self._title, problem)
            return
        super().accept()

    def _table_pane_height(self, rows_shown=None, spare_rows=_TABLE_SPARE_ROWS):
        """The height the table half needs for ``rows_shown`` rows (its own row count
        by default), plus ``spare_rows`` empty ones, its header and the Add/Remove
        bar."""
        table = self._editable.table
        vh = table.verticalHeader()
        if rows_shown is None:
            rows = sum(table.rowHeight(r) for r in range(table.rowCount()))
        else:
            rows = rows_shown * vh.defaultSectionSize()
        spare = spare_rows * vh.defaultSectionSize()
        chrome = 2 * table.frameWidth()
        # The Add/Remove bar is whatever the pane's own hint holds beyond the table's.
        bar = max(0, self._editable.sizeHint().height() - table.sizeHint().height())
        return table.horizontalHeader().height() + rows + spare + chrome + bar

    def _content_width(self):
        """Dialog width that fits every column: the table pane's own fitted width
        (:meth:`_EditableTable.columns_width`) plus the dialog's margins, and never
        narrower than the rows above and below the table — the toggle bar, the
        buttons — already need."""
        return _dialog_width_for(self, self._editable)

    def _size_to_content(self):
        """Open at the size the content asks for, capped by the screen.

        Width comes from the table (every column fitted, plus the scroll bar and
        frame it lives inside); height from the table's own rows plus a preview deep
        enough to read a section in and whatever strips the dialog carries. Nothing
        here is a remembered pixel count -- change the font, the columns or the row
        count and the dialog opens to match.

        Each pane also gets a MINIMUM, which is what keeps it honest afterwards: the
        dialog cannot be dragged small enough to squeeze the preview into a strip, and
        anything that appears later (the generator's summary line) grows the layout's
        own minimum, so the dialog grows with it rather than taking the room out of
        the picture. Where the two cannot both be satisfied -- a table of forty
        circles is taller than any screen -- the preview keeps its minimum and the
        table scrolls, which is the pane that has a scroll bar for the purpose.

        Those minimums are themselves trimmed to the SCREEN
        (:meth:`_fit_minimums_to_screen`): a minimum taller than the desktop is a
        window the user cannot shrink, so it opens with its top edge off the screen
        and the table above the fold, out of reach."""
        width = self._content_width()
        avail_w, avail_h = self._available_size()
        if avail_w is not None:
            width = min(width, avail_w)
        pane = self._table_pane_height()
        # The caption wraps at the width it is GIVEN, which is the dialog's width less
        # the layout margins -- reserving at the full width buys one line too few and
        # cuts the last line off along the bottom edge.
        margins = self.layout().contentsMargins()
        caption_width = width - margins.left() - margins.right()
        self._caption_reserve = self._preview.reserve_caption(caption_width)
        preview = self._fit_minimums_to_screen(width)
        # Everything that is not the splitter: help text, legend, generate bar,
        # buttons, help strip. sizeHint() knows them all; the splitter's own hint is
        # replaced by the two pane heights measured above.
        chrome = self.sizeHint().height() - self._split.sizeHint().height()
        height = chrome + pane + preview
        if avail_h is not None:
            height = min(height, avail_h)
        self.resize(width, height)
        # A resize to the size the dialog already has is a no-op, and a no-op leaves
        # the rows where the PREVIOUS minimums put them -- with a splitter that has
        # since grown to a new minimum sitting on top of the strip below it. Laying
        # the dialog out again is what puts every row back in its own space.
        self.layout().activate()
        split_height = max(0, height - chrome)
        pane = max(0, min(pane, split_height - preview))
        self._split.setSizes([pane, split_height - pane])

    def _available_size(self):
        """The size a window can have and still sit wholly on the screen: the usable
        desktop less this window's own title bar and borders.

        The frame is only real once the window manager has drawn it, so before the
        first show this is the usable desktop itself -- which is why the fit is made
        again from :meth:`showEvent`, when the title bar has a height."""
        screen = self.screen() or QApplication.primaryScreen()
        if screen is None:
            return None, None
        avail = screen.availableGeometry()
        frame, geom = self.frameGeometry(), self.geometry()
        return (avail.width() - max(0, frame.width() - geom.width()),
                avail.height() - max(0, frame.height() - geom.height()))

    def _chrome_minimum(self, width=None):
        """The height every row of the dialog OTHER than the splitter insists on at
        ``width`` -- margins, spacing, the help text, the generate bar, the search
        window, the help strip and the buttons.

        Measured at a width, because the rows that dominate it are wrapped paragraphs
        whose height is a function of one. ``layout.minimumSize()`` is no substitute:
        it leaves the wrapping out, and budgeting the panes against a chrome that
        reads fifteen pixels short is a splitter handed less than the minimum it was
        promised -- it keeps that minimum anyway and its panes spill over the strip
        below, which is the caption disappearing under the Generate button.

        The nested bars are invalidated first: each caches its own minimum, and the
        strip that just appeared inside one (the generator's summary) is not in that
        cache yet."""
        layout = self.layout()
        margins = layout.contentsMargins()
        if width is None:
            width = self.width()
        inner = width - margins.left() - margins.right()
        want = (margins.top() + margins.bottom()
                + layout.spacing() * max(0, layout.count() - 1))
        for i in range(layout.count()):
            item = layout.itemAt(i)
            widget = item.widget()
            if widget is self._split:
                continue
            if widget is None:
                item.invalidate()
            if item.hasHeightForWidth():
                want += item.heightForWidth(inner)
            elif widget is None:
                want += item.minimumSize().height()
            else:
                # What the LAYOUT will honour: a widget given an explicit minimum (the
                # help strip reserves its wrapped height) holds the larger of the two.
                want += max(widget.minimumSizeHint().height(), widget.minimumHeight())
        return want

    def _fit_minimums_to_screen(self, width=None, height=None):
        """Give the two panes minimum heights that leave the dialog shrinkable to the
        screen, and return the preview's. With ``height``, the budget is that window
        height instead (never more than the screen's): how a strip that appears later
        finds its room inside the window as it stands (:meth:`_keep_size`).

        A minimum is a promise the layout keeps at the user's expense: a dialog whose
        minimum is taller than the desktop cannot be resized to fit it, so the window
        manager opens it hanging off the top and the rows above the fold -- the table,
        Add row, Remove selected -- are unreachable, with no scroll bar anywhere to
        bring them back (issue #3: the circles editor at 1920x1080 with Windows at
        125%, where a wrapped help paragraph, a ten-field search window and a
        16-line preview together asked for more height than the screen had).

        So the panes are budgeted against what is left of the screen once the strips
        outside the splitter have taken their own minimums. The preview gives way
        first, down to a floor that is still a readable picture plus its caption; the
        table gives way after it, down to its header and a spare row, because the
        table is the pane with a scroll bar. On a screen too short even for those --
        1080p at 200%, an old netbook -- the preview goes below its floor and, in the
        limit, to a strip the splitter handle can drag back open: a squeezed picture
        the user can trade for is worth more than a table they cannot reach."""
        preview = (_PREVIEW_MIN_LINES * self.fontMetrics().height()
                   + self._caption_reserve)
        table = self._table_pane_height(rows_shown=0)
        avail = self._available_size()[1]
        if height is not None:
            avail = height if avail is None else min(avail, height)
        if avail is not None:
            budget = (avail - self._chrome_minimum(width)
                      - self._split.handleWidth())
            if table + preview > budget:
                floor = (_PREVIEW_FLOOR_LINES * self.fontMetrics().height()
                         + self._caption_reserve)
                preview = max(floor, min(preview, budget - table))
            if table + preview > budget:
                floor = self._table_pane_height(
                    rows_shown=0, spare_rows=_TABLE_FLOOR_SPARE_ROWS)
                table = max(floor, min(table, budget - preview))
            if table + preview > budget:
                preview = max(0, budget - table)
        self._preview.setMinimumHeight(preview)
        self._editable.setMinimumHeight(table)
        # A QSplitter does not carry its children's minimums into its own, so a strip
        # that appears later (the generator's summary) is free to squeeze the split
        # past them -- and what gets cut is the bottom of the preview's caption.
        # Stating the minimum here puts the panes into the layout's own minimum, so
        # the strip's room comes out of what the panes can spare (:meth:`_keep_size`)
        # and the dialog grows only for what they cannot.
        self._split.setMinimumHeight(table + preview + self._split.handleWidth())
        # A resize is clamped by the layout's minimum as the layout last computed it,
        # so the relaxed minimums have to reach it before anyone resizes to them --
        # otherwise the dialog is held at a height the screen does not have.
        self.layout().activate()
        return preview

    def _refit_columns(self):
        """Re-fit the columns to content that arrived after the dialog opened (a
        generated set of rows), widening the dialog if the new content needs it.

        Only ever wider: a dialog that shrank itself while the user was working in it
        would be taking room away from them to save room they did not ask to save.

        Only for a dialog that was sized from its content in the first place. The
        fit resets the columns to the new content's widths, which discards any width
        the user dragged a column to; in a dialog whose whole width was measured to
        fit its columns that is the fit doing its job, while in one sized some other
        way it would only be overwriting the user's own arrangement."""
        if not getattr(self, "_content_sized", False):
            return
        needed = self._content_width()
        if needed > self.width():
            self._grow(needed)
        self._grow_to_fit_columns()

    def _grow_to_layout_minimum(self):
        """Grow tall enough for everything the layout now holds, measured at the
        width the dialog actually has.

        A wrapped strip measured before the window had its real width — the help
        paragraph, the search window's caption — can need a line more than the dialog
        was sized for, and what pays for it is the bottom of the preview's caption.
        ``minimumSizeHint`` is no help: it measures every
        wrapped label at the dialog's own MINIMUM width, where the same text takes
        more lines than it does at the width on screen, so it answers a question
        nobody asked. Summing the rows at the real width is the measurement that
        matches what is drawn.

        Never past the screen, though: the room a late strip needs comes out of the
        panes, which have minimums trimmed to fit (:meth:`_fit_minimums_to_screen`),
        rather than out of the desktop."""
        layout = self.layout()
        margins = layout.contentsMargins()
        width = self.width() - margins.left() - margins.right()
        want = margins.top() + margins.bottom()
        want += layout.spacing() * max(0, layout.count() - 1)
        for i in range(layout.count()):
            item = layout.itemAt(i)
            if item.hasHeightForWidth():
                want += item.heightForWidth(width)
                continue
            widget = item.widget()
            want += (max(widget.sizeHint().height(), widget.minimumHeight())
                     if widget is not None else item.sizeHint().height())
        avail = self._available_size()[1]
        if avail is not None:
            want = min(want, avail)
        if want > self.height():
            self.resize(self.width(), want)

    def _grow(self, width):
        """Widen to ``width``, never past the screen."""
        avail = self._available_size()[0]
        self.resize(min(width, avail) if avail is not None else width, self.height())

    def showEvent(self, event):
        super().showEvent(event)
        if getattr(self, "_side_layout", None) is not None:
            # Side by side (the circles): inside the screen it opens on, and the
            # table's column as wide as its columns now that the row-number
            # gutter has its real width (it widens with the row count).
            self._shrink_to_screen()
            from PySide6.QtCore import QTimer
            QTimer.singleShot(0, self._widen_side_column)
        if getattr(self, "_content_sized", False):
            # The title bar and borders only have a height once the window is up, and
            # they are part of what has to fit on the screen -- so the pane minimums
            # are budgeted again here, against the frame the user will actually drag.
            self._fit_minimums_to_screen()
            self._shrink_to_screen()
            self._grow_to_layout_minimum()
            self._grow_to_fit_columns()

    def _shrink_to_screen(self):
        """Pull the window back inside the desktop it opened on, in case the screen
        it landed on is smaller than the one it was sized against (a laptop docked to
        a second display, a dialog opened on the short screen of the pair)."""
        avail_w, avail_h = self._available_size()
        if avail_w is None:
            return
        if self.width() > avail_w or self.height() > avail_h:
            self.resize(min(self.width(), avail_w), min(self.height(), avail_h))

    def _widen_side_column(self):
        """Side by side: give the table's column what its columns need, out of the
        preview's width (the splitter keeps the total)."""
        try:
            table = self._editable.table
            deficit = table.horizontalHeader().length() - table.viewport().width()
        except RuntimeError:
            return
        if deficit > 0:
            sizes = self._split.sizes()
            if len(sizes) == 2 and sizes[1] > deficit:
                self._split.setSizes([sizes[0] + deficit, sizes[1] - deficit])

    def _grow_to_fit_columns(self):
        """Close any gap between what the columns need and what the viewport gives
        them, now that the widgets have been laid out.

        The estimate made before the first layout is close but not exact: the
        row-number gutter widens with the row count, and a style adds its own header
        margins only when it lays the header out. Both are small and both are in the
        direction that hides a column, so the last word on the fit belongs to the
        widgets once they have real geometry."""
        table = self._editable.table
        deficit = table.horizontalHeader().length() - table.viewport().width()
        if deficit > 0:
            self._grow(self.width() + deficit)

    def _build_generate_bar(self, spec):
        """The generator button, dimmed with its own reason when it cannot run.

        Same contract as a preflight remedy: a button that cannot succeed is dimmed
        with the reason in its tooltip rather than live and failing when pressed.
        ``spec`` carries ``label``, ``available``, ``reason``, ``tooltip``,
        ``propose(parent) -> (rows, message, reason)``, the noun for what it makes
        (``unit``, e.g. "circle"), and ``append`` — whether adding the generated rows
        to the ones already there is a sensible thing to offer. It is for a table of
        independent records (trial circles) and not for one that IS a single object
        (the points of one non-circular surface).

        The bar carries the generator's summary line under the button, because the
        summary is the audit: it names which face each circle came from, how it was
        sized, and what it threw away — the things a reader checks the generated rows
        against. It has to stay readable while they do that, so it is written into
        the dialog rather than into a box they have to dismiss first."""
        self._generate = spec
        bar = QVBoxLayout()
        row = QHBoxLayout()
        btn = QPushButton(spec.get("label") or "Generate…")
        btn.setObjectName("generate_button")
        available = bool(spec.get("available", True))
        btn.setEnabled(available)
        btn.setToolTip(spec.get("reason") if not available
                       else (spec.get("tooltip") or ""))
        btn.clicked.connect(self._run_generate)
        self.generate_button = btn
        row.addWidget(btn)
        row.addStretch(1)
        bar.addLayout(row)
        self.generate_summary = QLabel()
        self.generate_summary.setObjectName("generate_summary")
        self.generate_summary.setWordWrap(True)
        self.generate_summary.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.generate_summary.setVisible(False)
        bar.addWidget(self.generate_summary)
        return bar

    def _generate_unit(self, n):
        """"3 circles" / "1 point" — the generator says what it makes."""
        noun = self._generate.get("unit") or "point"
        return f"{n} {noun}" if n == 1 else f"{n} {noun}s"

    def _ask_generate_disposition(self, existing, proposed, message):
        """What to do with rows already in the table: ``"replace"``, ``"append"`` or
        ``None`` for cancel.

        Asked only when there ARE rows, and never answered for the user: work that is
        already in the table is the user's, and a generator that quietly threw it away
        would be a generator nobody could risk pressing."""
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Question)
        box.setWindowTitle("Replace what is already here?")
        box.setText(f"This table already holds {self._generate_unit(existing)}. "
                    f"The generator built {self._generate_unit(proposed)}.")
        box.setInformativeText(message)
        buttons = QMessageBox.Apply | QMessageBox.Cancel
        if self._generate.get("append"):
            buttons |= QMessageBox.Yes
        box.setStandardButtons(buttons)
        box.button(QMessageBox.Apply).setText("Replace")
        if self._generate.get("append"):
            box.button(QMessageBox.Yes).setText("Append")
        box.setDefaultButton(QMessageBox.Apply)
        answer = box.exec()
        if answer == QMessageBox.Apply:
            return "replace"
        if answer == QMessageBox.Yes and self._generate.get("append"):
            return "append"
        return None

    def _run_generate(self):
        """Ask the generator for rows, ask the user what to do with the ones already
        in the table, then do it and show what was done.

        The generated rows land in the TABLE, not in the document: the preview
        redraws on them, the user can still edit them, and Cancel discards them the
        way it discards any other edit made in this dialog."""
        rows, message, reason = self._generate["propose"](self)
        if not rows:
            if reason:
                QMessageBox.information(self, "Nothing was generated", reason)
            return
        # A blank row (an empty surface opens with one, to type into) is no point:
        # nothing to lose, nothing to ask about, and not kept by an append.
        existing = _point_rows(self._editable.result_rows(), self._fields)
        how = "replace"
        if existing:                       # nothing to lose = nothing to ask about
            how = self._ask_generate_disposition(len(existing), len(rows), message)
            if how is None:
                return
        self._editable.replace_rows(existing + rows if how == "append" else rows)
        if self._vertex_edit is not None:
            # The surface is the generator's now: a drawing under way (an empty
            # surface opens drawing) ends, keeping the rows, rather than going on
            # to add the next click after them.
            self._vertex_edit.stop_drawing()
        self._refit_columns()          # generated numbers may be wider than typed ones
        self._show_generate_summary(message, len(rows), how if existing else "fill")
        self._schedule_preview()

    def _show_generate_summary(self, message, n, how):
        """Write the generator's own summary into the dialog, under the button.

        The summary is a strip that was not there a moment ago, so it has to find its
        room somewhere. In a dialog sized from its content (the circles editor) the
        window keeps its size and the room comes out of the preview
        (:meth:`_keep_size`). Anywhere else the dialog grows by exactly what the
        layout says it now needs more of -- measured as the difference in the
        layout's own total hint across the label appearing, which counts the label's
        wrapped height and the spacing around it and needs no pixel figure of its
        own -- and the preview keeps the area it had."""
        lead = {"append": "Added", "replace": "Replaced the table with"}.get(how,
                                                                            "Generated")
        label = self.generate_summary
        layout = self.layout()
        before = layout.totalSizeHint().height()
        height = self.height()
        pane = self._split.sizes()[0] if self._preview is not None else 0
        label.setText(f"{lead} {self._generate_unit(n)}: {message}".rstrip(". ") + ".")
        label.setVisible(True)
        # A wrapped label's height is only knowable once its width is: reserve it, or
        # the layout budgets one line for a summary that takes two and the difference
        # is taken out of the preview below it.
        margins = layout.contentsMargins()
        wrapped = label.heightForWidth(self.width() - margins.left() - margins.right())
        if wrapped > 0:
            label.setMinimumHeight(wrapped)
        layout.invalidate()
        grown = layout.totalSizeHint().height() - before
        if getattr(self, "_content_sized", False):
            self._keep_size(height, pane)
        elif grown > 0:
            screen = self.screen() or QApplication.primaryScreen()
            avail = (screen.availableGeometry().height() if screen is not None
                     else self.height() + grown)
            self.resize(self.width(), min(self.height() + grown, avail))

    def _keep_size(self, height, pane):
        """Make room for a strip that just appeared without resizing the window.

        The pane minimums are budgeted again against ``height``, the height the
        window had before the strip (:meth:`_fit_minimums_to_screen`), and the
        window is held at it: the layout may already have grown it to the old
        minimums the moment the strip appeared, before anything was painted. The
        strip's room comes out of the preview, down to its floor: the table pane
        keeps the height it had, ``pane``, and generated rows past what it shows are
        reached with its scroll bar. Only a preview already at its floor hands the
        rest over to the table. A window that resized itself while being worked in
        would undo whatever size the user had given it."""
        self._fit_minimums_to_screen(height=height)
        if self.height() != height:
            self.resize(self.width(), height)
            self.layout().activate()
        total = sum(self._split.sizes())
        floor = (_PREVIEW_FLOOR_LINES * self.fontMetrics().height()
                 + self._caption_reserve)
        preview = max(min(floor, total - self._editable.minimumHeight()),
                      total - pane)
        if self._preview.minimumHeight() > preview:
            self._preview.setMinimumHeight(preview)
            self._split.setMinimumHeight(self._editable.minimumHeight() + preview
                                         + self._split.handleWidth())
        self._split.setSizes([total - preview, preview])

    def _schedule_preview(self, *_):
        if self._preview is not None:
            self._preview.schedule()

    def select_row(self, i):
        """Select row ``i``: the item a double-click on the main canvas picked.
        Anything but a row index in range (None, a tuple) selects nothing."""
        if isinstance(i, int):
            self._editable.select_row(i)

    def _on_preview_click(self, x, y, tol):
        """A click in the preview: resolve it to a table row and select that row
        (the selection-changed path then re-renders the preview with the new
        emphasis). Beyond tolerance the resolver returns None → no-op, except in a
        vertex editor, where a click away from the surface selects no point. While
        the surface is being drawn a click places its next point instead (the
        vertex editor's)."""
        if self._vertex_edit is not None and (self._vertex_edit.drawing
                                              or self._vertex_edit.click_used()):
            return
        row = self._pick_resolve(x, y, tol, self._editable.result_rows())
        if self._vertex_edit is not None and self._ve_kind != "line":
            # Rows are items: a pick selects the item, never one of its points,
            # and a click away from every item leaves the item selected.
            if row is not None:
                self._editable.select_row(row)
            self._ve_host.vertex_edit_select_row(None)
            self._vertex_edit.refresh_selection()
            return
        if row is not None:
            self._editable.select_row(row)
        elif self._vertex_edit is not None:
            self._editable.clear_row()

    def _build_toggle_bar(self, tags, fields):
        from PySide6.QtWidgets import QCheckBox
        from PySide6.QtCore import QSettings
        s = QSettings("XSlope", "XSlope Studio")
        bar = QHBoxLayout()
        bar.addWidget(QLabel("Show parameters for:"))
        self._toggles = {}
        for t in tags:
            cb = QCheckBox(USAGE_TOGGLE_LABEL[t])
            default = (t != "rel")     # reliability σ columns hidden by default (niche)
            cb.setChecked(bool(s.value(f"editor_toggles/{self._title}/{t}",
                                       default, type=bool)))
            cb.setStyleSheet(f"color:{USAGE_COLOR[t]}; font-weight:bold;")
            cb.toggled.connect(self._apply_toggles)
            self._toggles[t] = cb
            bar.addWidget(cb)
        bar.addStretch(1)
        # The toggles name the analyses; this keys the header colors, red included.
        self._legend = _usage_legend(fields, {t for t, cb in self._toggles.items()
                                              if cb.isChecked()})
        self._legend_fields = fields
        if self._legend:
            bar.addWidget(self._legend)
        return bar

    def _apply_toggles(self):
        from PySide6.QtCore import QSettings
        enabled = {t for t, cb in self._toggles.items() if cb.isChecked()}
        self._editable.apply_usage_filter(enabled)
        _set_usage_legend(self._legend, self._legend_fields, enabled)
        s = QSettings("XSlope", "XSlope Studio")
        for t, cb in self._toggles.items():
            s.setValue(f"editor_toggles/{self._title}/{t}", cb.isChecked())

    def result_rows(self):
        return self._editable.result_rows()


class TabbedTableEditorDialog(QDialog):
    """A tabbed dialog, one editable table per tab (e.g. the two piezo lines).

    ``preview_draw`` (a hook ``draw(ax, rows_per_tab, active_tab)`` where
    ``rows_per_tab`` is each tab's live rows) attaches a live preview pane on the
    right behind a splitter; the highlight follows the ACTIVE tab. Each tab's table
    drives the preview via its ``on_change`` hook, and a tab switch reschedules it."""

    def __init__(self, title, tabs, parent=None, help_text=None,
                 preview_draw=None, preview_caption=None, pick_resolve=None,
                 field_help=None, unit_labels=None, tab_props=None, vertex_edit=None,
                 length_unit=None):
        # vertex_edit: as TableEditorDialog's, for the ACTIVE tab's line (the
        #   piezometric lines); every tab's line is an edited item, so a vertex two
        #   lines share moves in both.
        # tabs: list of (tab_title, fields, rows, new_row)
        # tab_props: None, or one entry per tab, each None or a per-TAB property edited
        # by a combo above that tab's table: {"label", "items": [(display, value), ...],
        # "value": the current value, "help": the combo's tooltip}. Read back with
        # tab_prop(i). The piezometric lines carry their Type this way.
        super().__init__(parent)
        self.setWindowTitle(title)
        self._unit_labels = unit_labels
        self._preview_draw = preview_draw
        self._preview = None
        # ``pick_resolve(x, y, tol, rows_per_tab) -> (tab, row|None) | None`` maps a
        # preview click to the tab + points-table row to select.
        self._pick_resolve = pick_resolve
        # Optional field-key -> help-text mapping for the context-sensitive help
        # strip; each tab keeps its OWN fields list (usually identical across tabs,
        # e.g. piezo's x/y), so the resolver looks up the ACTIVE tab's fields.
        self._field_help = field_help
        self._tab_fields = [fields for _, fields, _, _ in tabs]
        self._vertex_edit = None
        self._history = None
        max_cols = max(len(fields) for _, fields, _, _ in tabs)
        self.resize(min(1200, 200 + 110 * max_cols), 480)
        layout = QVBoxLayout(self)
        if help_text:
            layout.addWidget(_help_label(help_text))
        self._tabs = QTabWidget()
        self._editables = []
        on_change = self._on_table_edit if preview_draw is not None else None
        self._tab_combos = []
        for i, (tab_title, fields, rows, new_row) in enumerate(tabs):
            if vertex_edit is not None and not rows:
                # An empty line opens with one blank row, to type or paste into,
                # which the first click on the preview fills.
                rows = [new_row()]
            et = _EditableTable(fields, rows, new_row, on_change=on_change,
                                noun="point", unit_labels=self._unit_labels,
                                on_typed=self._typed_into_table)
            prop = tab_props[i] if tab_props else None
            if prop is None:
                self._tabs.addTab(et, tab_title)
                self._tab_combos.append(None)
            else:
                page = QWidget()
                col = QVBoxLayout(page)
                col.setContentsMargins(0, 0, 0, 0)
                row = QHBoxLayout()
                row.addWidget(QLabel(prop["label"]))
                combo = QComboBox()
                values = [val for _, val in prop["items"]]
                for display, _val in prop["items"]:
                    combo.addItem(display)
                combo.setCurrentIndex(values.index(prop["value"])
                                      if prop["value"] in values else 0)
                if prop.get("help"):
                    combo.setToolTip(prop["help"])
                combo.currentIndexChanged.connect(self._on_table_edit)
                row.addWidget(combo)
                row.addStretch(1)
                col.addLayout(row)
                col.addWidget(et, 1)
                self._tabs.addTab(page, tab_title)
                self._tab_combos.append((combo, values))
            self._editables.append(et)
        if preview_draw is not None:
            from .canvas import PreviewPane
            self._tabs.currentChanged.connect(self._schedule_preview)
            self._preview = PreviewPane(
                lambda ax: self._preview_draw(
                    ax, [et.result_rows() for et in self._editables],
                    self._tabs.currentIndex()),
                caption=preview_caption)
            # The axes' unit: ``length_unit`` from an editor whose table headers
            # carry none, else the length of ``unit_labels``.
            self._preview.set_length_unit(length_unit or _length_unit(self._unit_labels))
            if self._pick_resolve is not None:
                self._preview.clicked.connect(self._on_preview_click)
            if vertex_edit is not None:
                from .vertex_edit import EditHistory, VertexEditController
                self._history = EditHistory(self._capture, self._restore, self)
                self._ve_host = _TableVertexHost(
                    lambda: self._editables, self._tabs.currentIndex,
                    vertex_edit["keys"], vertex_edit.get("new_values"),
                    lambda: self._history, self._schedule_preview)
                self._vertex_edit = VertexEditController(
                    self._preview, self._ve_host, order=vertex_edit.get("order"),
                    model=vertex_edit.get("model") or ((), ()),
                    item_label=vertex_edit.get("item_label", "item"),
                    history=self._history, draw_empty=True)
                self._tabs.currentChanged.connect(
                    lambda *_: self._vertex_edit.item_changed())
                for et in self._editables:
                    et.table.currentCellChanged.connect(
                        self._vertex_edit.refresh_selection)
            split = QSplitter(Qt.Horizontal)
            split.addWidget(self._tabs)
            split.addWidget(self._preview)
            # The tables keep their fitted width and the preview takes the rest, so
            # dragging the dialog wider grows the picture.
            split.setStretchFactor(0, 0)
            split.setStretchFactor(1, 1)
            layout.addWidget(split, 1)
            self._split = split
            self.resize(min(1280, 620 + 110 * max_cols), 520)
        else:
            layout.addWidget(self._tabs)
        _ok_cancel(self, layout)
        if self._preview is not None:
            from PySide6.QtWidgets import QStyle

            frame = 2 * self._tabs.style().pixelMetric(QStyle.PM_DefaultFrameWidth)
            # Every tab's label in full ("Line 2 (rapid drawdown)" too), never the
            # tab bar's scroll arrows: the pane is at least as wide as its tab bar,
            # at the opening size and at a remembered one.
            self._tabs.setMinimumWidth(self._tabs.tabBar().sizeHint().width() + frame)

            def _layout(width):
                tabs_w = max([self._tabs.minimumSizeHint().width(),
                              self._tabs.minimumWidth()]
                             + [et.columns_width() + frame for et in self._editables])
                m = self.layout().contentsMargins()
                _split_rest(split, [tabs_w], width, (m.left(), m.right()))

            self._geometry = _EditorGeometry(self, title, lambda: {"main": split})
            self._geometry.open(parent, (self.width(), self.height()), _layout)
            self._preview.refresh_now()
        if self._field_help is not None:
            attach_help(self, self._field_help,
                       _table_help_resolver(self._active_table, self._active_fields))
            for et, flds in zip(self._editables, self._tab_fields):
                _wire_cell_help(self._help_strip, et, flds, self._field_help)
            self._tabs.currentChanged.connect(self._push_active_col_help)
        if self._history is not None:
            self._history.start()
            from .vertex_edit import install_undo_shortcuts
            install_undo_shortcuts(self, self._history)
            self._vertex_edit.item_changed()    # an empty line opens drawing

    # --- vertex editing and undo (the piezometric lines) -----------------------
    def _on_table_edit(self, *_):
        self._schedule_preview()
        if self._history is not None:
            self._history.record()
        if self._vertex_edit is not None:
            self._vertex_edit.refresh_selection()

    def _typed_into_table(self):
        """A cell typed or a block pasted into the table: the points come from the
        table now, so a drawing in progress ends (Norm 1023a), and a later click
        on the preview adds no point and Esc takes nothing away."""
        ve = getattr(self, "_vertex_edit", None)
        if ve is not None:
            ve.stop_drawing(select_none=False)

    def _capture(self):
        data = (tuple(tuple(tuple(sorted(r.items())) for r in et.result_rows())
                      for et in self._editables),
                tuple(c[0].currentIndex() if c is not None else -1
                      for c in self._tab_combos))
        tab = self._tabs.currentIndex()
        row = self._editables[tab].selected_row() if 0 <= tab < len(self._editables) else -1
        return data, (tab, row)

    def _restore(self, data, sel, fallback=None):
        rows_per_tab, combos = data
        for et, rows in zip(self._editables, rows_per_tab):
            et.replace_rows([dict(r) for r in rows])
        for c, k in zip(self._tab_combos, combos):
            if c is not None and k >= 0:
                c[0].blockSignals(True)
                c[0].setCurrentIndex(k)
                c[0].blockSignals(False)
        tab, row = sel
        if 0 <= tab < self._tabs.count():
            self._tabs.setCurrentIndex(tab)
            if 0 <= row < len(rows_per_tab[tab]):
                self._editables[tab].select_row(row)
        if self._vertex_edit is not None:
            self._vertex_edit.item_changed()
        self._schedule_preview()

    def _active_table(self):
        i = self._tabs.currentIndex()
        return self._editables[i] if 0 <= i < len(self._editables) else None

    def _active_fields(self):
        i = self._tabs.currentIndex()
        return self._tab_fields[i] if 0 <= i < len(self._tab_fields) else []

    def _push_active_col_help(self, *_):
        """On a tab switch, refresh the strip for the newly-active tab's current
        cell — a tab change doesn't itself move keyboard focus, so focusChanged
        wouldn't otherwise fire."""
        strip = getattr(self, "_help_strip", None)
        if strip is None:
            return
        table = self._active_table()
        fields = self._active_fields()
        col = table.table.currentColumn() if table is not None else -1
        key = fields[col].key if 0 <= col < len(fields) else None
        strip.set_help(self._field_help.get(key, "") if key else "")

    def _schedule_preview(self, *_):
        if self._preview is not None:
            self._preview.schedule()

    def _on_preview_click(self, x, y, tol):
        """A click in the preview: resolve to (tab, row), switch to that tab (its
        line 'becomes active') and select the row. The tab-change / selection paths
        re-render the preview. Beyond tolerance the resolver returns None → no-op,
        except in a vertex editor, where a click away from every line selects no
        point. While a line is being drawn a click places its next point instead
        (the vertex editor's)."""
        if self._vertex_edit is not None and (self._vertex_edit.drawing
                                              or self._vertex_edit.click_used()):
            return
        hit = self._pick_resolve(x, y, tol,
                                 [et.result_rows() for et in self._editables])
        if hit is None:
            i = self._tabs.currentIndex()
            if self._vertex_edit is not None and 0 <= i < len(self._editables):
                self._editables[i].clear_row()
            return
        tab, row = hit
        if 0 <= tab < self._tabs.count():
            self._tabs.setCurrentIndex(tab)
            if row is not None:
                self._editables[tab].select_row(row)

    def result_rows(self, index):
        return self._editables[index].result_rows()

    def tab_prop(self, index):
        """The value chosen in tab ``index``'s property combo, or None for a tab
        without one."""
        entry = self._tab_combos[index]
        if entry is None:
            return None
        combo, values = entry
        return values[combo.currentIndex()]


class _BlockListWidget(QWidget):
    """Master/detail over a list of blocks, where each block is a list of dict
    rows: a list of blocks (left) + the selected block's row table (right).
    Used for distributed loads (and reusable for other block-structured inputs).

    A block may also carry ONE per-block property (``prop_spec``) edited by a combo
    above the row table — the distributed loads' v21 Direction. The property is held
    ON the block record, not in a parallel list keyed by position: a parallel list is
    what silently shifts every direction onto the wrong load the moment a block is
    deleted or reordered, and the record makes that structurally impossible."""

    def __init__(self, blocks, fields, new_row, block_label="Load", parent=None,
                 on_change=None, unit_labels=None, prop_spec=None, values=None):
        # prop_spec: {"label", "items": [(display, value), ...], "help_key"} for the
        #   per-block combo, or None for no per-block property.
        # values: the per-block property values, positional, as they arrive from the
        #   model (which stores them as a parallel list). They are zipped onto the
        #   block records HERE, once, and travel with them from then on.
        super().__init__(parent)
        self._fields = fields
        self._new_row = new_row
        self._unit_labels = unit_labels
        self._block_label = block_label
        # Optional live-edit hook (used by the dloads preview): fires on any point
        # edit (via the inner table), block add/remove, or block selection change.
        self._on_change = on_change
        self._prop_spec = prop_spec
        self._prop_default = (prop_spec["items"][0][1] if prop_spec else None)
        _vals = list(values or [])
        self._blocks = [{"rows": [dict(r) for r in blk],
                         "prop": (_vals[i] if i < len(_vals) else self._prop_default)}
                        for i, blk in enumerate(blocks or [])]
        self._cur = -1
        self.table = None
        self._empty = None               # the grayed table shown with no block
        # The vertex tools on the owning dialog's preview (studio/vertex_edit.py), set
        # by it after construction: the controller, the dialog's undo history, the
        # block's point keys, what Add does next (draw the new block), and how a
        # point the tools insert fills its other columns (fill_inserted(rows,
        # inserted) -> {row: values}).
        self._ve = None
        self._history = None
        self._xy_keys = ("X", "Y")
        self._on_added = None
        self._fill_inserted = None
        # Context-sensitive help: set by the owning dialog AFTER construction (it
        # needs the dialog's layout/button box built first — see attach_help), then
        # applied retroactively via _wire_help() to whichever table exists then and
        # to every one built afterward (_load rebuilds the table per block).
        self._help_strip = None
        self._field_help = None

        body = QHBoxLayout(self)
        body.setContentsMargins(0, 0, 0, 0)
        left = QVBoxLayout()
        body.addLayout(left)
        self.list = QListWidget()
        self.list.currentRowChanged.connect(self._on_select)
        _delete_key_removes(self.list, lambda: self._remove_block())
        left.addWidget(self.list)
        lb = QHBoxLayout()
        b_add = QPushButton(f"Add {block_label.lower()}")
        b_add.clicked.connect(self._add_block)
        b_rem = QPushButton(f"Remove {block_label.lower()}")
        b_rem.clicked.connect(self._remove_block)
        _same_width(b_add, b_rem)
        lb.addWidget(b_add)
        lb.addWidget(b_rem)
        lb.addStretch(1)                 # left-aligned at their own width (1043a)
        left.addLayout(lb)
        right = QVBoxLayout()
        body.addLayout(right, 1)

        self.prop_combo = None
        if prop_spec is not None:
            prow = QHBoxLayout()
            self.prop_label = QLabel(prop_spec["label"])
            prow.addWidget(self.prop_label)
            self.prop_combo = QComboBox()
            for display, _val in prop_spec["items"]:
                self.prop_combo.addItem(display)
            self.prop_combo.currentIndexChanged.connect(self._on_prop_changed)
            prow.addWidget(self.prop_combo)
            prow.addStretch(1)
            right.addLayout(prow)

        self._holder = QVBoxLayout()
        right.addLayout(self._holder, 1)

        self._refresh_list()
        if self._blocks:
            self.list.setCurrentRow(0)
        else:
            self._load(-1)

    # --- per-block property -------------------------------------------------
    def _prop_value_at(self, index):
        items = self._prop_spec["items"] if self._prop_spec else []
        return items[index][1] if 0 <= index < len(items) else self._prop_default

    def _prop_index(self, value):
        items = self._prop_spec["items"] if self._prop_spec else []
        for i, (_d, v) in enumerate(items):
            if v == value:
                return i
        return 0

    def _label(self, i):
        base = f"{self._block_label} {i + 1}"
        if self._prop_spec is None:
            return base
        # The property is shown in the LIST, not just in the detail pane, so a load's
        # direction is readable while deleting or re-picking blocks — the operation
        # that used to shift directions onto the wrong load. The list shows the
        # file's own word; the combo carries the longer explanatory wording.
        return f"{base}  ({self._blocks[i]['prop']})"

    def _on_prop_changed(self, idx):
        if 0 <= self._cur < len(self._blocks):
            self._blocks[self._cur]["prop"] = self._prop_value_at(idx)
            item = self.list.item(self._cur)
            if item:
                item.setText(self._label(self._cur))
        self._notify()

    def _refresh_list(self):
        self.list.blockSignals(True)
        self.list.clear()
        for i in range(len(self._blocks)):
            self.list.addItem(self._label(i))
        self.list.blockSignals(False)

    def _commit_current(self):
        if 0 <= self._cur < len(self._blocks) and self.table is not None:
            self._blocks[self._cur]["rows"] = self.table.result_rows()
            if self.prop_combo is not None:
                self._blocks[self._cur]["prop"] = self._prop_value_at(
                    self.prop_combo.currentIndex())

    def _load(self, idx):
        if self.table is not None:
            self.table.setParent(None)
            self.table = None
        if self._empty is not None:
            self._empty.setParent(None)
            self._empty = None
        has = 0 <= idx < len(self._blocks)
        if self.prop_combo is not None:
            self.prop_label.setEnabled(has)
            self.prop_combo.setEnabled(has)
        if not has:
            # No block: the column as a block shows it, its table empty and
            # everything grayed, rather than a lone Direction box floating in an
            # empty column (Norm).
            self._empty = _EditableTable(self._fields, [], self._new_row,
                                         noun="point", unit_labels=self._unit_labels)
            self._empty.setEnabled(False)
            self._holder.addWidget(self._empty)
            if self._ve is not None:
                self._ve.item_changed()
            return
        self.table = _EditableTable(self._fields, self._blocks[idx]["rows"],
                                    self._new_row, on_change=self._notify, noun="point",
                                    unit_labels=self._unit_labels,
                                    on_typed=self._typed_into_table)
        self._holder.addWidget(self.table)
        self._wire_help()
        if self.prop_combo is not None:
            self.prop_combo.blockSignals(True)
            self.prop_combo.setCurrentIndex(self._prop_index(self._blocks[idx]["prop"]))
            self.prop_combo.blockSignals(False)
        self.wire_vertex_edit()

    def wire_vertex_edit(self):
        """The preview's selection marker follows the block table's current row,
        and the vertex tools let go of whatever belonged to the block before."""
        if self._ve is None:
            return
        if self.table is not None:
            self.table.table.currentCellChanged.connect(self._ve.refresh_selection)
        self._ve.item_changed()

    def _typed_into_table(self):
        """A cell typed or a block pasted: the points come from the table now, so a
        drawing in progress ends (Norm 1023a)."""
        if self._ve is not None:
            self._ve.stop_drawing(select_none=False)

    def help_key_for_widget(self, widget):
        """The field key ``widget`` edits — the per-block property combo's key, or
        the current block table's column key, or None."""
        if self.prop_combo is not None and widget is self.prop_combo:
            return self._prop_spec.get("help_key")
        if self.table is None:
            return None
        col = self.table.column_at(widget)
        return self._fields[col].key if 0 <= col < len(self._fields) else None

    def _wire_help(self):
        _wire_cell_help(self._help_strip, self.table, self._fields, self._field_help or {})

    def _notify(self):
        if self._on_change is not None:
            self._on_change()

    def _on_select(self, idx):
        self._commit_current()
        self._cur = idx
        self._load(idx)
        self._notify()

    def _add_block(self):
        self._commit_current()
        # One blank row, the cursor in it: ready to type or paste into, and (with
        # the vertex tools) the row the first click on the preview fills.
        self._blocks.append({"rows": [self._new_row()], "prop": self._prop_default})
        self._refresh_list()
        self.list.setCurrentRow(len(self._blocks) - 1)
        self._notify()
        if self._on_added is not None:
            self._on_added()        # the new block is drawn on the preview
        if self.table is not None:
            self.table.start_typing(0)

    def _remove_block(self):
        idx = self.list.currentRow()
        if idx < 0:
            return
        # One pop removes the block AND its property together — the whole reason the
        # property lives on the record.
        self._blocks.pop(idx)
        self._cur = -1
        self._refresh_list()
        if self._blocks:
            self.list.setCurrentRow(min(idx, len(self._blocks) - 1))
        else:
            self._load(-1)
        self._notify()

    def selected_block(self):
        """Index of the currently selected block, or -1 if none."""
        return self.list.currentRow()

    def pending_blocks(self):
        """A snapshot of every block's ROWS with the in-progress table's LIVE rows
        folded in, without mutating internal state — the preview's view of the
        current edit."""
        out = [list(b["rows"]) for b in self._blocks]
        if 0 <= self._cur < len(out) and self.table is not None:
            out[self._cur] = self.table.result_rows()
        # A blank (untyped) row is no point: not drawn, not picked.
        return [_point_rows(rows, self._fields) for rows in out]

    def pending_values(self):
        """The per-block property values with the in-progress combo folded in — the
        preview's counterpart to :meth:`pending_blocks`, same length, same order, so
        the two can be zipped by the drawing code."""
        if self._prop_spec is None:
            return []
        out = [b["prop"] for b in self._blocks]
        if 0 <= self._cur < len(out) and self.prop_combo is not None:
            out[self._cur] = self._prop_value_at(self.prop_combo.currentIndex())
        return out

    def result_blocks(self):
        """Every block's points; a blank row (one added and left untyped, or half
        typed) is no point and is not saved."""
        self._commit_current()
        return [_point_rows(b["rows"], self._fields) for b in self._blocks]

    def result_values(self):
        """The per-block property values, positional — the parallel list the model
        stores. Built from the same records ``result_blocks`` returns and in the same
        order, so the two can never disagree about which value belongs to which
        block. Empty when the widget has no per-block property."""
        self._commit_current()
        if self._prop_spec is None:
            return []
        return [b["prop"] for b in self._blocks]

    # --- undo history (the owning dialog's) ------------------------------------
    def history_state(self):
        """Every block's rows and property as plain values, the selected block's
        live from its table and combo."""
        out = []
        for i, b in enumerate(self._blocks):
            rows, prop = b["rows"], b["prop"]
            if i == self._cur and self.table is not None:
                rows = self.table.result_rows()
                if self.prop_combo is not None:
                    prop = self._prop_value_at(self.prop_combo.currentIndex())
            out.append((tuple(tuple(sorted(r.items())) for r in rows), prop))
        return tuple(out)

    def history_selection(self):
        return (self._cur, self.table.selected_row() if self.table is not None else -1)

    def restore_state(self, data, sel):
        self._blocks = [{"rows": [dict(r) for r in rows], "prop": prop}
                        for rows, prop in data]
        cur, row = sel
        if not (0 <= cur < len(self._blocks)):
            cur = len(self._blocks) - 1
        self._cur = -1                     # nothing to commit: the table is stale
        self._refresh_list()
        self.list.blockSignals(True)
        self.list.setCurrentRow(cur)
        self.list.blockSignals(False)
        self._cur = cur
        self._load(cur)
        if self.table is not None and 0 <= row < self.table.table.rowCount():
            self.table.select_row(row)
        self._notify()

    # --- vertex editing in the preview (studio/vertex_edit.py) ------------------
    # The selected block's points are written through its table, as typed ones
    # are; all of it pending until OK.
    def vertex_edit_items(self):
        kx, ky = self._xy_keys
        blocks = [list(b["rows"]) for b in self._blocks]
        if 0 <= self._cur < len(blocks) and self.table is not None:
            blocks[self._cur] = self.table.result_rows()
        return [[(r.get(kx), r.get(ky)) for r in rows] for rows in blocks]

    def vertex_edit_current(self):
        if self.table is None or not (0 <= self._cur < len(self._blocks)):
            return -1
        return self._cur

    def vertex_edit_selected_row(self):
        return self.table.selected_row() if self.table is not None else -1

    def vertex_edit_select_row(self, row):
        if self.table is not None:
            if row is None:
                self.table.clear_row()
            else:
                self.table.select_row(row)

    def vertex_edit_apply(self, ops, select=None, merge=None):
        """Apply the vertex editor's ``ops`` to the selected block's table as one
        step of the history; a point inserted has its other columns filled by
        ``fill_inserted`` (a load's stress), else the new row's defaults."""
        import contextlib
        if self.table is None:
            return
        kx, ky = self._xy_keys
        batch = (self._history.batch(merge) if self._history is not None
                 else contextlib.nullcontext())
        inserted = []
        with batch:
            for op in ops:
                if op[1] != self._cur:
                    continue
                if op[0] == "move":
                    self.table.set_row_values(op[2], {kx: op[3], ky: op[4]})
                elif op[0] == "insert":
                    self.table.insert_row(op[2], {kx: op[3], ky: op[4]})
                    inserted = [k + 1 if k >= op[2] else k for k in inserted] + [op[2]]
                elif op[0] == "delete":
                    self.table.remove_row(op[2])
                    inserted = [k - 1 if k > op[2] else k for k in inserted
                                if k != op[2]]
            if inserted and self._fill_inserted is not None:
                fills = self._fill_inserted(self.table.result_rows(), sorted(inserted))
                for k, values in (fills or {}).items():
                    self.table.set_row_values(k, values)
        if select is not None and 0 <= select < self.table.table.rowCount():
            self.table.select_row(select)
        self._notify()

    def vertex_edit_remove_item(self):
        """Esc while a new block is drawn, or Delete on the preview with the block
        selected and none of its points: it goes."""
        self._remove_block()


class _ActiveHost:
    """The vertex editor's host for a preview shared by tabs (the two distributed-
    load sets): every call goes to the active tab's widget."""

    def __init__(self, active):
        self._active = active

    def __getattr__(self, name):
        return getattr(self._active(), name)


# --------------------------------------------------------------------------- #
# Per-category editors
# --------------------------------------------------------------------------- #
class CategoryEditor:
    label = ""

    def build(self, slope_data, parent):
        raise NotImplementedError

    def apply(self, slope_data, dlg):
        raise NotImplementedError


# main-sheet Units selector (v18): combo label <-> canonical slope_data value.
# Blank label = undeclared (None) -> gamma_w is inferred from magnitude on load and
# time-bearing quantities stay unlabeled. Item order matches the combo, so a combo
# index maps straight into this list.
_UNIT_SYSTEM_ITEMS = [("", None), ("SI", "si"), ("Imperial", "imperial")]

# Time selector legend tokens, verbatim from the v18 template list $D$54:$D$57
# ("sec", not "s"). Blank = time unit undeclared.
_TIME_UNIT_ITEMS = ["", "sec", "min", "hr", "day", "yr"]
# main!D24. 'rollers' first: it is the template's shipped value, what every file
# that declares nothing means, and the historical behavior.
SIDE_BC_ITEMS = [("rollers", "Rollers (vertical movement free)"),
                 ("fixed", "Fixed (both components clamped)")]
SIDE_BC_HELP = (
    "What holds the left and right edges of the finite element model.\n\n"
    "Rollers (the default, and every file that declares nothing) fixes the "
    "horizontal component and leaves the vertical free, so the truncated ground "
    "can still settle under its own weight.\n\n"
    "Fixed clamps both components, which is what RS2 does on its side boundaries. "
    "Fixing the sides adds shear restraint the real ground does not have, and "
    "stiffens a domain truncated close to the slope.")

WATER_LOADS_HELP = (
    "Who supplies the weight of water standing on the slope. auto derives the "
    "ponded-water load at solve time from the model's own water definition (the "
    "seepage boundary conditions, otherwise the piezometric line); manual leaves "
    "it to the dloads sheets. Switching a model that already draws its reservoir "
    "as load blocks to auto counts the water twice -- the Model checks warn when "
    "that happens.")


class GlobalParamsDialog(QDialog):
    """Global-parameters form with the v18 Units and Time selectors.

    The two dropdowns sit above the numeric fields; picking a Units system autofills
    the unit-weight-of-water field with that system's canonical value (9.81 SI /
    62.4 Imperial) — typeable-over, so a seawater/brine override still stands. A
    blank Units selection leaves the entered value untouched. The numeric rows'
    unit suffixes ("Unit weight of water (pcf)") follow the selectors while the
    dialog is open, so a row never names one system beside a value in the other.
    """

    def __init__(self, numeric_fields, values, parent=None):
        from xslope.units import normalize_unit_system
        super().__init__(parent)
        self.setWindowTitle("Global parameters")
        self._numeric_fields = numeric_fields
        self._values = dict(values)
        self._edits = {}
        layout = QVBoxLayout(self)
        form = QFormLayout()
        self._form = form

        # Units selector — canonical si/imperial/None <-> SI/Imperial/blank label.
        self._units = QComboBox()
        for lbl, _val in _UNIT_SYSTEM_ITEMS:
            self._units.addItem(lbl)
        cur_sys = normalize_unit_system(values.get("unit_system"))
        self._units.setCurrentIndex(
            next(i for i, (_l, v) in enumerate(_UNIT_SYSTEM_ITEMS) if v == cur_sys))
        form.addRow("Units", self._units)

        # Time selector — legend tokens verbatim; an unexpected stored token is
        # preserved as an extra entry rather than silently dropped.
        self._time = QComboBox()
        self._time.addItems(_TIME_UNIT_ITEMS)
        cur_time = values.get("time_unit")
        cur_time = str(cur_time) if cur_time else ""
        if cur_time and cur_time not in _TIME_UNIT_ITEMS:
            self._time.addItem(cur_time)
        self._time.setCurrentText(cur_time)
        form.addRow("Time", self._time)

        # Water loads (main!D24; D23 before v25) -- auto derives the ponded-water
        # load from the model's own water definition; manual leaves it on the
        # dloads sheets. The loader always resolves the mode to one of the two,
        # so the combo carries no blank entry.
        self._water_loads = QComboBox()
        self._water_loads.addItems(["auto", "manual"])
        _cur_wl = str(values.get("water_loads") or "auto").strip().lower()
        if _cur_wl not in ("auto", "manual"):
            _cur_wl = "auto"
        self._water_loads.setCurrentText(_cur_wl)
        self._water_loads.setToolTip(WATER_LOADS_HELP)
        form.addRow("Water loads", self._water_loads)

        # Numeric fields (gamma_water first — the Units autofill targets it). The
        # header carries a unit suffix ("Unit weight of water (pcf)") when the project
        # declares a system; unlabeled otherwise. It opens on the STORED declaration
        # and follows the selectors from then on (_relabel_units).
        unit_labels = _unit_labels_for(values)
        for f in numeric_fields:
            _v = values.get(f.key, f.default)
            edit = QLineEdit(f.to_text(_v))
            edit.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            if f.tooltip:
                edit.setToolTip(f.tooltip)
            self._edits[f.key] = edit
            form.addRow(f.display_header(unit_labels), edit)

        # Side BC (main!D24), last: how the finite element model's left and right
        # edges are held. A file that declares nothing reads as rollers, and is
        # saved back as it came unless the choice is changed. K0 and Tension SRF,
        # the other finite element inputs on the main sheet, are set in the Run
        # FEM dialog (Norm 1144a), which writes them back to the model.
        self._side_bc = QComboBox()
        for key, label in SIDE_BC_ITEMS:
            self._side_bc.addItem(label, key)
        self._side_bc_stored = values.get("side_bc")
        i = self._side_bc.findData(str(self._side_bc_stored or "rollers").lower())
        self._side_bc.setCurrentIndex(i if i >= 0 else 0)
        self._side_bc_shown = self._side_bc.currentData()
        self._side_bc.setToolTip(SIDE_BC_HELP)
        form.addRow("Side BC (FEM)", self._side_bc)

        layout.addLayout(form)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        layout.addWidget(bb)

        # Wire the autofill only AFTER the initial combo state is set, so opening the
        # dialog on an existing project never clobbers its stored gamma_w override.
        self._units.currentIndexChanged.connect(self._autofill_gamma)
        self._units.currentIndexChanged.connect(self._relabel_units)
        self._time.currentTextChanged.connect(self._relabel_units)

    def _relabel_units(self, *_):
        """Re-suffix the numeric rows for the system (and time unit) the selectors
        now show — the same headers the dialog would open on had the file declared
        them."""
        i = self._units.currentIndex()
        system = _UNIT_SYSTEM_ITEMS[i][1] if 0 <= i < len(_UNIT_SYSTEM_ITEMS) else None
        unit_labels = _unit_labels_for(
            {"unit_system": system,
             "time_unit": self._time.currentText().strip() or None})
        for f in self._numeric_fields:
            label = self._form.labelForField(self._edits.get(f.key))
            if label is not None:
                label.setText(f.display_header(unit_labels))

    def _autofill_gamma(self, index):
        from xslope.units import GAMMA_W
        system = (_UNIT_SYSTEM_ITEMS[index][1]
                  if 0 <= index < len(_UNIT_SYSTEM_ITEMS) else None)
        edit = self._edits.get("gamma_water")
        if system is not None and edit is not None:
            edit.setText(_display_number(GAMMA_W[system]))

    def result_values(self):
        out = {f.key: f.read_text(self._edits[f.key].text(),
                                  self._values.get(f.key, f.default))
               for f in self._numeric_fields}
        out["unit_system"] = _UNIT_SYSTEM_ITEMS[self._units.currentIndex()][1]
        t = self._time.currentText().strip()
        out["time_unit"] = t or None
        out["water_loads"] = self._water_loads.currentText()
        side = self._side_bc.currentData()
        out["side_bc"] = (self._side_bc_stored if side == self._side_bc_shown
                          else side)
        return out


class GlobalEditor(CategoryEditor):
    label = "Global parameters"
    FIELDS = [
        Field("gamma_water", "Unit weight of water", unit="unit_weight"),
        Field("tcrack_depth", "Tension crack depth"),
        Field("tcrack_water", "Water in crack"),
        Field("k_seismic", "Horizontal seismic coefficient k_h"),
        # v28: signed, positive downward, in the LEM and the FEM alike.
        Field("k_vertical", "Vertical seismic coefficient k_v (+ down)"),
    ]

    def build(self, slope_data, parent):
        return GlobalParamsDialog(self.FIELDS, slope_data, parent)

    def apply(self, slope_data, dlg):
        slope_data.update(dlg.result_values())
        # Rebuild the derived tension-crack line (loader does the same from depth).
        from shapely.geometry import LineString
        td = slope_data.get("tcrack_depth", 0)
        gs = slope_data.get("ground_surface")
        if td and td > 0 and gs is not None and not gs.is_empty:
            slope_data["tcrack_surface"] = LineString([(x, y - td) for x, y in gs.coords])
        else:
            slope_data["tcrack_surface"] = None


def _new_material():
    # Same key set load_slope_data produces (gsat blank -> None; the rest zeroed).
    return {"name": "", "gamma": 0.0, "gamma_sat": None, "option": "mc",
            "c": 0.0, "phi": 0.0, "cp": 0.0, "r_elev": 0.0, "d": 0.0, "psi": 0.0,
            "pow_a": 0.0, "pow_b": 0.0, "pow_c": 0.0, "pow_d": 0.0,
            "hb_sci": 0.0, "hb_gsi": 0.0, "hb_mi": 0.0, "hb_d": 0.0,
            "u": "none", "ru": 0.0,
            "sigma_gamma": 0.0, "sigma_c": 0.0, "sigma_phi": 0.0, "sigma_cp": 0.0,
            "sigma_d": 0.0, "sigma_psi": 0.0, "k1": 0.0, "k2": 0.0, "alpha": 0.0,
            "unsat": "lf", "kr0": 0.0, "h0": 0.0, "vg_a": 0.0, "vg_n": 0.0,
            "vg_l": 0.5,
            "Ss": None, "Sy": None,
            # t_cut starts at 0 (Rankine cutoff ON, no-tension soil) rather than
            # blank: blank leaves the material the tension its own envelope admits
            # — c/tan(phi) on Mohr-Coulomb, unbounded at phi = 0 — which on a
            # cohesive soil is real tensile strength the user may not intend, and
            # is the trap the mat.tensile_cap_missing preflight rule warns about.
            # A user who wants the plain-M-C convention clears the cell and gets
            # that warning — the alarm fires on turning the cutoff OFF, not on
            # every new material. (Norm's ruling, 2026-09-01.)
            "t_cut": 0.0, "phi_b": None, "s_cap": None,
            "E": 0.0, "nu": 0.0}


# --------------------------------------------------------------------------- #
# Materials editor — Table view (the Excel-mirroring table) + List view (a
# per-material form with strength/kr confirmation plots). Both bind to the SAME
# underlying rows, so switching mid-edit is lossless.
# --------------------------------------------------------------------------- #

# Remembered within the session (module-global); first open defaults to Table.
_LAST_MATERIALS_VIEW = "table"

# Base fields that carry a paired sigma_* (shown beside the value under Reliability).
_MAT_SIGMA = {"gamma": "sigma_gamma", "c": "sigma_c", "phi": "sigma_phi",
              "cp": "sigma_cp", "d": "sigma_d", "psi": "sigma_psi"}
# Strength option -> the option-specific fields shown in the list-view form (only
# the selected option's are visible; blank shows none, per bc0999d).
_MAT_OPTION_FIELDS = {"mc": ["c", "phi"], "cp": ["c", "cp", "r_elev"], "ratio": ["c", "cp"],
                      "pow": ["pow_a", "pow_b", "pow_c", "pow_d"],
                      "hb": ["hb_sci", "hb_gsi", "hb_mi", "hb_d"],
                      "elastic": [], "": []}
_MAT_ALL_OPTION_FIELDS = ["c", "phi", "cp", "r_elev", "pow_a", "pow_b", "pow_c",
                          "pow_d", "hb_sci", "hb_gsi", "hb_mi", "hb_d"]

# v17: the matric-suction pair phi_b/s_cap (red "LEM & FEM" block, cols Q:R right of
# ru) is read only for an effective-stress strength option (mc/pow/hb, or a blank
# one) paired with a signed-u pore-pressure model (piezo or seep). Neither solver
# credits suction to cp, ratio or elastic (cp and ratio state an undrained strength
# that already embodies it; elastic has no strength), and u = none/ru/blank delivers
# no signed pressure (ru is a positive ratio by construction; a blank u reads as
# none). Inert there, so grayed. In the FEM/SSRM the suction term is reduced by F
# alongside tan φ'.
_MAT_SUCTION_DIM = frozenset(["phi_b", "s_cap"])

# v16: an option=elastic material cannot fail — the mat sheet grays every strength
# column, t_cut, the rapid-drawdown pair d/ψ, the matric-suction pair and the strength
# standard deviations for such a row (CF ranges F..L, Q..R, AA..AF on $E="elastic").
# s(γ) goes with them: reliability refuses a σ on an elastic row's unit weight.
# g/gsat, E/ν, u and the seepage block stay live: an elastic material reads its own
# u (Norm, 533a) — a sealed wall is u = none, so the water presses on its face; a
# permeable wall or rock is seep or piezo — and its ru when u = ru, so ru grays on
# an elastic row only as on any other. The editor mirrors that: these keys
# read-only/gray on both views when the row's option is elastic.
_MAT_ELASTIC_DIM = frozenset(
    _MAT_ALL_OPTION_FIELDS + ["d", "psi", "phi_b", "s_cap", "t_cut",
                              "sigma_gamma", "sigma_c", "sigma_phi", "sigma_cp",
                              "sigma_d", "sigma_psi"])


# The fields each strength option leaves unread, as the mat sheet grays them (its
# conditional formatting on cols F:K and AA:AF). The Kc = 1 pair d/psi is read only
# for mc: an undrained option (cp, ratio) is the stage-2 strength itself, and pow/hb
# are refused by rapid drawdown and the two-stage seismic analysis. pow and hb also
# gray s(γ): reliability refuses a model with either envelope in it.
_MAT_DPSI_DIM = frozenset(["d", "psi", "sigma_d", "sigma_psi"])
_MAT_OPTION_DIM = {
    "mc": frozenset(["cp", "r_elev", "sigma_cp"]),
    "cp": frozenset(["phi", "sigma_phi"]) | _MAT_DPSI_DIM | _MAT_SUCTION_DIM,
    "ratio": (frozenset(["phi", "r_elev", "sigma_phi"]) | _MAT_DPSI_DIM
              | _MAT_SUCTION_DIM),
    "pow": (frozenset(["c", "phi", "cp", "r_elev", "sigma_gamma", "sigma_c",
                       "sigma_phi", "sigma_cp"])
            | _MAT_DPSI_DIM),
}
_MAT_OPTION_DIM["hb"] = _MAT_OPTION_DIM["pow"]
_MAT_POW_FIELDS = frozenset(["pow_a", "pow_b", "pow_c", "pow_d"])
_MAT_HB_FIELDS = frozenset(["hb_sci", "hb_gsi", "hb_mi", "hb_d"])


def _mat_dim_keys(row):
    """Field keys to gray for a material row: the fields its choices leave unread.

    Mirrors the mat sheet's conditional formatting, so the table, the form and the
    workbook gray the same cells, and the sheet grays what the engines do not read.
    An elastic row grays its whole inert strength set (``_MAT_ELASTIC_DIM``), the
    suction pair included, but not u: an elastic material reads its own u. Otherwise:
    the fields the strength option does not read (``_MAT_OPTION_DIM``) and the other
    options' curve parameters, and the matric-suction pair unless u delivers a signed
    pressure (piezo or seep). On every row ru is grayed unless u = ru. A blank u
    reads as none, as the loader reads it, so it grays ru and the suction pair too.
    A blank option grays nothing on its own account.

    On every row, elastic included, the unsaturated-model parameters the chosen
    model does not read are grayed, a blank unsat reading as lf (the loader's
    reading): lf reads kr0 and h0; vg reads a, n and l; gard reads a and n, and h0
    as well, which transient seepage takes for its drainage band — so gard grays kr0
    and l, and vg grays kr0 and h0."""
    opt = str(row.get("option", "") or "").strip().lower()
    if opt == "elastic":
        dim = set(_MAT_ELASTIC_DIM)
    else:
        dim = set(_MAT_OPTION_DIM.get(opt, ()))
        if opt and opt != "pow":
            dim |= _MAT_POW_FIELDS
        if opt and opt != "hb":
            dim |= _MAT_HB_FIELDS
    u = str(row.get("u", "") or "").strip().lower() or "none"
    if u != "ru":
        dim.add("ru")
    if u not in ("piezo", "seep"):
        dim |= _MAT_SUCTION_DIM
    um = str(row.get("unsat", "") or "").strip().lower() or "lf"
    if um in _MAT_UNSAT_FIELDS:
        dim.update(k for k in _MAT_ALL_UNSAT_FIELDS
                   if k not in _MAT_UNSAT_FIELDS[um])
    return frozenset(dim)


# Unsaturated model -> the parameters the seepage solvers read for it. gard reuses
# vg's a/n columns (fileio.py), but not its Mualem exponent l, which belongs to the
# van Genuchten conductivity integral alone. gard also reads h0: a transient run
# takes Gardner's drainage band from it.
_MAT_UNSAT_FIELDS = {"lf": ["kr0", "h0"], "vg": ["vg_a", "vg_n", "vg_l"],
                     "gard": ["h0", "vg_a", "vg_n"]}
_MAT_ALL_UNSAT_FIELDS = ["kr0", "h0", "vg_a", "vg_n", "vg_l"]


class _MaterialColorState:
    """Working per-material display-color overrides for the Materials editor, shared
    by both views and committed to the document's style delta on OK.

    Seeded from the incoming sparse style delta's material *color* entries; stays
    sparse — an index only appears when its color differs from the tab10 palette
    default (so "reset to default" simply drops the key). Keyed by material INDEX
    (slot), exactly as ``xslope.style`` / the canvas resolve material color
    (``str(mat_id)`` == index), so an override stays with the *slot*, not the
    material, when materials are added/removed/reordered — matching the Styles
    dialog and the Inputs plot. Hatch/alpha (owned by the Styles dialog) are not
    touched here; the OK merge carries them through untouched."""

    def __init__(self, style):
        from matplotlib.colors import to_hex
        self._over = {}          # idx -> hex string
        for k, ov in ((style or {}).get("materials") or {}).items():
            if isinstance(ov, dict) and ov.get("color"):
                try:
                    self._over[int(k)] = to_hex(ov["color"])
                except (ValueError, TypeError):
                    pass

    def default_hex(self, idx):
        from matplotlib.colors import to_hex
        from xslope.plot import get_material_color
        return to_hex(get_material_color(idx))

    def resolved_hex(self, idx):
        return self._over.get(idx) or self.default_hex(idx)

    def has_override(self, idx):
        return idx in self._over

    def set(self, idx, hex_color):
        """Record a color for ``idx``, staying sparse: a value equal to the palette
        default drops the override (that's how "Default" in the picker resets)."""
        if not hex_color or hex_color.lower() == self.default_hex(idx).lower():
            self._over.pop(idx, None)
        else:
            self._over[idx] = hex_color

    def reset(self, idx):
        self._over.pop(idx, None)


def _material_swatch(idx, color=None):
    """A color swatch QIcon for material ``idx``. When ``color`` (a hex / mpl color)
    is given it is drawn directly — the editor passes the pending override or the
    resolved default so a list entry tracks in-dialog color edits. Otherwise it falls
    back to the SAME palette the canvas zones use (``xslope.style.material_style`` ->
    tab10 fallback), so a list entry reads as the same color as its zone on the
    Inputs plot."""
    from matplotlib.colors import to_rgba
    if color is None:
        from xslope.style import material_style, resolve_style
        color = material_style(resolve_style(None), idx)["color"]
    r, g, b, a = to_rgba(color)
    pm = QPixmap(16, 16)
    pm.fill(Qt.transparent)
    from PySide6.QtGui import QPainter, QPen
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing, True)
    p.setBrush(QColor.fromRgbF(r, g, b, a))
    p.setPen(QPen(QColor("#666666")))
    p.drawRoundedRect(1, 1, 13, 13, 3, 3)
    p.end()
    return QIcon(pm)


class _MaterialListView(QWidget):
    """List view for the materials editor: three splitter panes —
    [materials list | property form | confirmation plots]. Binds to a list of
    material dicts; edits write through to those dicts immediately, so
    ``result_rows`` (and a view switch) never lose an in-progress edit. All 36
    loader keys have a widget (hidden ones keep their value), so a round-trip
    preserves every field exactly as the table view does.

    Two independent rules decide what the form shows, combined in
    :meth:`_apply_visibility`: the MODEL rules (only the selected strength option's
    fields, ru only for u='ru', only the selected unsat model's curve parameters)
    and the USAGE toggles (a field whose ``applies`` set names no ticked analysis is
    not part of the problem being edited). The usage half mirrors the table's column
    filter field for field — same ``Field.applies`` tags, so the two views hide the
    same parameters — and a group whose every field hides, hides whole."""

    def __init__(self, fields, rows, new_row, reliability_on, parent=None,
                 color_state=None, unit_labels=None, enabled_usage=None):
        super().__init__(parent)
        self._field_by_key = {f.key: f for f in fields}
        self._unit_labels = unit_labels
        self._new_row = new_row
        self._rows = [dict(r) for r in rows]
        self._reliability_on = bool(reliability_on)
        # Ticked analyses (the toggle bar's set). None = built without a filter:
        # everything the analyses cover is shown, σ per the reliability flag.
        self._usage = (set(enabled_usage) if enabled_usage is not None
                       else {"lem", "fem", "seep"} | ({"rel"} if reliability_on else set()))
        self._color = color_state if color_state is not None else _MaterialColorState({})
        self._loading = False     # suppress color write-through while populating a row
        self._cur = -1
        self._edits = {}          # key -> QLineEdit / QComboBox
        self._edit_keys = {}      # focusable widget -> key (help-strip resolver)
        self._cell_widgets = {}   # key -> the labeled cell QWidget (for show/hide)
        self._cell_keys = {}      # the cell QWidget -> key (pair bookkeeping)
        self._model_hidden = set()   # keys the model rules hide (option/u/unsat)
        self._pairs = []          # (side-by-side wrapper, [keys]) — hides when empty
        self._group_boxes = []    # (QGroupBox, [keys]) — hides when every field hides
        self._sigma_widgets = {}  # base key -> (sigma label, sigma edit)

        self._plot_timer = QTimer(self)
        self._plot_timer.setSingleShot(True)
        self._plot_timer.setInterval(160)     # debounce so plots don't lag typing
        self._plot_timer.timeout.connect(self._refresh_plots)

        splitter = QSplitter(Qt.Horizontal)
        splitter.addWidget(self._build_list_pane())
        self._form_pane = self._build_form_pane()
        splitter.addWidget(self._form_pane)
        splitter.addWidget(self._build_plots_pane())
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setStretchFactor(2, 1)
        splitter.setSizes([200, 470, 530])

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(splitter)

        self._refresh_list()
        self._update_sigma_visibility()
        self._apply_visibility()
        self._apply_plot_visibility()
        if self._rows:
            self.list.setCurrentRow(0)
        else:
            self._load(-1)

    # --- panes -----------------------------------------------------------
    def _build_list_pane(self):
        w = QWidget()
        v = QVBoxLayout(w)
        v.setContentsMargins(0, 0, 0, 0)
        self.list = QListWidget()
        self.list.currentRowChanged.connect(self._on_select)
        v.addWidget(self.list, 1)
        bar = QHBoxLayout()
        add = QPushButton("Add material")
        add.clicked.connect(self._add)
        rem = QPushButton("Remove material")
        rem.clicked.connect(self._remove)
        _same_width(add, rem)
        bar.addWidget(add)
        bar.addWidget(rem)
        bar.addStretch(1)                # left-aligned at their own width (1043a)
        v.addLayout(bar)
        return w

    def _make_edit(self, key):
        f = self._field_by_key[key]
        if f.kind in Field.COMBO_KINDS:
            w = QComboBox()
            w.addItems(f.choices)
        else:
            w = QLineEdit()
            if f.kind in Field.NUMERIC_KINDS:
                w.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            w.editingFinished.connect(self._on_edit)
        self._edits[key] = w
        self._edit_keys[w] = key      # reverse lookup for the help strip
        return w

    def help_key_for_widget(self, widget):
        """The material field key the focused ``widget`` edits, or None. Climbs a
        few parent levels so a combo/color-button focus proxy still resolves."""
        w = widget
        for _ in range(4):
            if w is None:
                break
            key = self._edit_keys.get(w)
            if key is not None:
                return key
            w = w.parentWidget()
        return None

    def _cell(self, label, key, sigma=False, label_w=80):
        """A [label | value | (± σ | sigma value)] cell as a QWidget, registered by
        key for show/hide + load/commit. Widths are kept tight so even the widest
        row (a d|ψ pair, both carrying σ) fits the form pane without a horizontal
        scrollbar."""
        cell = QWidget()
        h = QHBoxLayout(cell)
        h.setContentsMargins(0, 2, 0, 2)
        h.setSpacing(4)
        lab = QLabel(label)
        lab.setMinimumWidth(label_w)
        h.addWidget(lab)
        edit = self._make_edit(key)
        edit.setMinimumWidth(44)
        h.addWidget(edit, 1)
        f = self._field_by_key.get(key)
        tip = getattr(f, "tooltip", None) if f is not None else None
        if tip:
            lab.setToolTip(tip)
            edit.setToolTip(tip)
        if sigma and key in _MAT_SIGMA:
            skey = _MAT_SIGMA[key]
            slab = QLabel("± σ")
            slab.setStyleSheet(f"color:{USAGE_COLOR['rel']};")
            sedit = self._make_edit(skey)
            sedit.setFixedWidth(48)
            h.addWidget(slab)
            h.addWidget(sedit)
            self._sigma_widgets[key] = (slab, sedit)
        self._register_cell(key, cell)
        return cell

    def _register_cell(self, key, cell):
        """Record a form cell under ``key`` for the show/hide rules (both
        directions: the pair/group bookkeeping asks a widget for its key)."""
        self._cell_widgets[key] = cell
        self._cell_keys[cell] = key
        return cell

    def _pair(self, cell_a, cell_b):
        """Two cells side by side, tracked so the row itself hides when both of its
        cells do — an empty half-height wrapper is still a gap in the form."""
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        h.addWidget(cell_a, 1)
        h.addWidget(cell_b, 1)
        self._pairs.append((w, [self._cell_keys.get(cell_a),
                                self._cell_keys.get(cell_b)]))
        return w

    def _build_color_row(self):
        """The Identity display-color control: a swatch button (same picker as the
        Styles dialog, seeded with the resolved override-or-default) beside a small
        Reset button that drops the override so the palette default shows through."""
        from .styles_dialog import ColorButton, MATERIAL_PALETTE
        cell = QWidget()
        h = QHBoxLayout(cell)
        h.setContentsMargins(0, 2, 0, 2)
        h.setSpacing(4)
        lab = QLabel("Display color")
        lab.setMinimumWidth(80)
        lab.setToolTip("Color of this material's zone on the Inputs plot. Stored as a "
                       "style override. It is not a 'mat' property.")
        h.addWidget(lab)
        self._color_btn = ColorButton("#000000", palette=MATERIAL_PALETTE)
        self._edit_keys[self._color_btn] = "_swatch"    # help-strip resolver
        self._color_btn.colorChanged.connect(self._on_color_changed)
        h.addWidget(self._color_btn)
        reset = QPushButton("Reset")
        reset.setToolTip("Remove the override — show the default palette color.")
        reset.clicked.connect(self._on_color_reset)
        h.addWidget(reset)
        h.addStretch(1)
        # Registered under the help strip's swatch key: it carries no field, so it
        # has no usage tags and is always shown (like the material's name).
        return self._register_cell("_swatch", cell)

    def _on_color_changed(self, hexc):
        if self._loading or not (0 <= self._cur < len(self._rows)):
            return
        self._color.set(self._cur, hexc)
        self._refresh_list_item(self._cur)   # track the change in the list swatch

    def _on_color_reset(self):
        if not (0 <= self._cur < len(self._rows)):
            return
        self._color.reset(self._cur)
        self._loading = True
        self._color_btn.blockSignals(True)
        self._color_btn.set_hex(self._color.default_hex(self._cur))
        self._color_btn.blockSignals(False)
        self._loading = False
        self._refresh_list_item(self._cur)

    def _build_form_pane(self):
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        body = QWidget()
        v = QVBoxLayout(body)

        # Identity — name plus the display color (swatch button + reset), the same
        # override the Styles dialog edits and the Inputs plot resolves.
        g = QGroupBox("Identity")
        gv = QVBoxLayout(g)
        gv.addWidget(self._cell("Name", "name"))
        gv.addWidget(self._build_color_row())
        self._group_boxes.append((g, ["name", "_swatch"]))
        v.addWidget(g)

        # Unit weights (γ | γsat side by side; γ carries its σ)
        g = QGroupBox("Unit weights")
        gv = QVBoxLayout(g)
        gv.addWidget(self._pair(self._cell("γ", "gamma", sigma=True, label_w=28),
                                self._cell("γ_sat", "gamma_sat", label_w=44)))
        self._group_boxes.append((g, ["gamma", "gamma_sat"]))
        v.addWidget(g)

        # Strength: option combo, then only the selected option's fields, then
        # rapid-drawdown d/ψ and elastic E/ν.
        g = QGroupBox("Strength")
        gv = QVBoxLayout(g)
        opt_cell = QWidget()
        oh = QHBoxLayout(opt_cell)
        oh.setContentsMargins(0, 2, 0, 2)
        olab = QLabel("Model (option)")
        olab.setMinimumWidth(96)
        oh.addWidget(olab)
        self._opt_combo = self._make_edit("option")
        self._opt_combo.currentIndexChanged.connect(self._on_option_changed)
        oh.addWidget(self._opt_combo, 1)
        gv.addWidget(self._register_cell("option", opt_cell))
        for key in _MAT_ALL_OPTION_FIELDS:
            gv.addWidget(self._cell(self._label_for(key), key,
                                    sigma=key in _MAT_SIGMA))
        gv.addSpacing(4)
        gv.addWidget(self._pair(self._cell("d", "d", sigma=True, label_w=52),
                                self._cell("ψ", "psi", sigma=True, label_w=18)))
        # v16: tensile cutoff (file order t_cut, E, nu), then the elastic E/ν pair.
        gv.addWidget(self._cell("t_cut", "t_cut", label_w=52))
        gv.addWidget(self._pair(self._cell("E", "E", label_w=18),
                                self._cell("ν", "nu", label_w=18)))
        # Mixed-band group: the option fields, d/ψ and t_cut are LEM(+FEM), E/ν FEM,
        # so per-field hiding decides the group rather than one tag.
        self._group_boxes.append((g, ["option"] + _MAT_ALL_OPTION_FIELDS
                                  + ["d", "psi", "t_cut", "E", "nu"]))
        v.addWidget(g)

        # Pore pressure (ru only when u = 'ru')
        g = QGroupBox("Pore pressure")
        gv = QVBoxLayout(g)
        u_cell = QWidget()
        uh = QHBoxLayout(u_cell)
        uh.setContentsMargins(0, 2, 0, 2)
        ulab = QLabel("Model (u)")
        ulab.setMinimumWidth(96)
        uh.addWidget(ulab)
        self._u_combo = self._make_edit("u")
        self._u_combo.currentIndexChanged.connect(self._on_u_changed)
        uh.addWidget(self._u_combo, 1)
        self._u_cell = u_cell            # live on every row: elastic reads u too
        gv.addWidget(self._register_cell("u", u_cell))
        gv.addWidget(self._cell("ru", "ru"))
        # v17: matric-suction pair (file order phi_b, s_cap; right of ru — LEM & FEM).
        # Placed here to mirror the template, where the pair moved right of ru and is
        # coupled to the pore-pressure model (matric suction = negative pore pressure).
        # Always shown, grayed when inert (cp/ratio/elastic, or u not signed) by
        # _update_dim.
        gv.addWidget(self._pair(self._cell("φ_b", "phi_b", label_w=52),
                                self._cell("s_cap", "s_cap", label_w=44)))
        self._group_boxes.append((g, ["u", "ru", "phi_b", "s_cap"]))
        v.addWidget(g)

        # Conductivity: k1/k2/alpha, then unsat model + its curve params.
        g = QGroupBox("Conductivity")
        gv = QVBoxLayout(g)
        gv.addWidget(self._pair(self._cell("k1", "k1", label_w=22),
                                self._cell("k2", "k2", label_w=22)))
        gv.addWidget(self._cell("alpha", "alpha"))
        us_cell = QWidget()
        ush = QHBoxLayout(us_cell)
        ush.setContentsMargins(0, 2, 0, 2)
        uslab = QLabel("Unsat model")
        uslab.setMinimumWidth(96)
        ush.addWidget(uslab)
        self._unsat_combo = self._make_edit("unsat")
        self._unsat_combo.currentIndexChanged.connect(self._on_unsat_changed)
        ush.addWidget(self._unsat_combo, 1)
        gv.addWidget(self._register_cell("unsat", us_cell))
        for key in _MAT_ALL_UNSAT_FIELDS:
            gv.addWidget(self._cell(self._label_for(key), key))
        self._group_boxes.append((g, ["k1", "k2", "alpha", "unsat"]
                                  + _MAT_ALL_UNSAT_FIELDS))
        v.addWidget(g)

        v.addStretch(1)
        scroll.setWidget(body)
        return scroll

    def _build_plots_pane(self):
        from .canvas import MplCanvas
        pane = QSplitter(Qt.Vertical)
        # Charts (nav=False): no toolbar, zoom or pan.
        self._strength_canvas = MplCanvas(nav=False)
        self._kr_canvas = MplCanvas(nav=False)
        pane.addWidget(self._strength_canvas)
        pane.addWidget(self._kr_canvas)
        pane.setSizes([320, 320])
        self._plots_pane = pane
        return pane

    # List view shows friendly symbols where the table mirrors the terse 'mat'
    # sheet headers (Norm: "use φ in the list view"). Only display labels — the
    # underlying keys/headers are untouched.
    _FRIENDLY = {"f": "φ", "psi": "ψ", "s(f)": "σ(φ)", "s(g)": "σ(γ)",
                 "s(c)": "σ(c)", "s(c/p)": "σ(c/p)", "s(d)": "σ(d)",
                 "s(psi)": "σ(ψ)",
                 # The Hoek-Brown four, in the notation the criterion is published
                 # in: σci, GSI, mi, D. The hb_ prefix disambiguates the sheet
                 # columns from the power-curve ones; on a labeled field it only
                 # gets in the way of recognizing the parameter.
                 "hb_sci": "σci", "hb_gsi": "GSI", "hb_mi": "mi", "hb_d": "D"}

    def _label_for(self, key):
        f = self._field_by_key.get(key)
        header = f.header if f is not None else key
        # Friendly symbol first (φ/ψ/σ), then the unit suffix. No field is both
        # friendly-mapped AND unit-bearing, so order is immaterial; a declared unit
        # yields e.g. "g (pcf)", undeclared leaves the bare symbol unchanged.
        base = self._FRIENDLY.get(header, header)
        return _with_unit(base, f, self._unit_labels)

    # --- list ------------------------------------------------------------
    def _item_text(self, i):
        name = self._rows[i].get("name") or ""
        return f"{i + 1}.  {name}" if name else f"{i + 1}."

    def _refresh_list(self):
        self.list.blockSignals(True)
        self.list.clear()
        for i in range(len(self._rows)):
            item = QListWidgetItem(_material_swatch(i, self._color.resolved_hex(i)),
                                   self._item_text(i))
            self.list.addItem(item)
        self.list.blockSignals(False)

    def _refresh_list_item(self, i):
        if 0 <= i < self.list.count():
            it = self.list.item(i)
            it.setText(self._item_text(i))
            it.setIcon(_material_swatch(i, self._color.resolved_hex(i)))

    # --- load / commit ---------------------------------------------------
    def _load(self, idx):
        self._cur = -1                       # suppress write-through while populating
        for key, w in self._edits.items():
            val = self._rows[idx].get(key) if (0 <= idx < len(self._rows)) else None
            if isinstance(w, QComboBox):
                w.blockSignals(True)
                txt = self._field_by_key[key].to_text(val)
                # Case-blind: the loader lower-cases option cells ('Yes' arrives
                # as 'yes'), and a miss here would show a blank and commit a
                # blank back over the file's value.
                j = w.findText(txt, Qt.MatchFixedString)
                w.setCurrentIndex(j if j >= 0 else 0)
                w.blockSignals(False)
            else:
                w.blockSignals(True)
                # NaN is "unset" throughout the templates (e.g. t_res, E, area on
                # lines that don't carry them) — render blank, never the string "nan"
                # (to_text does that, and rounds the rest for display).
                w.setText(self._field_by_key[key].to_text(val))
                w.blockSignals(False)
        ok = 0 <= idx < len(self._rows)
        # With no material selected (an empty list) the form has nothing to edit:
        # it is dimmed until Add makes one. The list pane, Add with it, stays live.
        self._form_pane.setEnabled(ok)
        self._loading = True
        self._color_btn.blockSignals(True)
        if ok:
            self._color_btn.set_default(self._color.default_hex(idx))
            self._color_btn.set_hex(self._color.resolved_hex(idx))
        self._color_btn.setEnabled(ok)
        self._color_btn.blockSignals(False)
        self._loading = False
        if ok:
            self._cur = idx
            self._update_option_visibility()
            self._update_u_visibility()
            self._update_unsat_visibility()
            self._update_sigma_visibility()
            self._update_dim()
            self._refresh_plots()
        else:
            self._clear_plots()

    def _commit(self):
        if not (0 <= self._cur < len(self._rows)):
            return
        row = self._rows[self._cur]
        for key, w in self._edits.items():
            f = self._field_by_key[key]
            if isinstance(w, QComboBox):
                row[key] = f.from_text(w.currentText())
            else:
                # read_text: an untouched field re-commits the value it was loaded
                # with, so the display rounding is never written back (Field.read_text).
                row[key] = f.read_text(w.text(), row.get(key))

    # --- visibility ------------------------------------------------------
    def _usage_visible(self, key):
        """Is ``key`` part of a ticked analysis? Universal cells (the name, the color
        swatch — no ``applies`` tags) are always part of the problem; every other
        field answers with the same tags the table filters its columns by."""
        f = self._field_by_key.get(key)
        if f is None or f.applies is None:
            return True
        return bool(f.applies & self._usage)

    def _set_model_hidden(self, key, hidden):
        """Record the MODEL rules' verdict on ``key`` (the selected strength option /
        pore-pressure model / unsaturated model). Kept apart from the usage verdict so
        neither rule can un-hide what the other hid."""
        if hidden:
            self._model_hidden.add(key)
        else:
            self._model_hidden.discard(key)

    def _apply_visibility(self):
        """Show a cell only where both rules agree, then fold away the side-by-side
        rows and the groups left with nothing in them.

        isHidden, not isVisible: this runs on a form that has not been shown yet
        (the list view is built before the stack switches to it), where isVisible()
        is False for every cell and would collapse the whole form."""
        for key, cell in self._cell_widgets.items():
            cell.setVisible(key not in self._model_hidden
                            and self._usage_visible(key))
        for w, keys in self._pairs:
            w.setVisible(any(not self._cell_widgets[k].isHidden()
                             for k in keys if k in self._cell_widgets))
        for g, keys in self._group_boxes:
            g.setVisible(any(not self._cell_widgets[k].isHidden()
                             for k in keys if k in self._cell_widgets))

    def _apply_plot_visibility(self):
        """Gate the two confirmation plots on the bands they confirm: the strength
        envelope on LEM/FEM, the kr curve on Seepage. With neither band ticked the
        whole pane goes — a splitter drops a hidden pane's width rather than leaving
        a blank half-dialog."""
        strength = bool(self._usage & {"lem", "fem"})
        kr = "seep" in self._usage
        self._strength_canvas.setVisible(strength)
        self._kr_canvas.setVisible(kr)
        self._plots_pane.setVisible(strength or kr)

    def _update_option_visibility(self):
        opt = self._opt_combo.currentText().strip().lower()
        shown = set(_MAT_OPTION_FIELDS.get(opt, []))
        for key in _MAT_ALL_OPTION_FIELDS:
            self._set_model_hidden(key, key not in shown)
        self._apply_visibility()

    def _update_dim(self):
        """Gray the cells the row's choices leave unread, by the table view's own
        rule (``_mat_dim_keys``), so the two views and the mat sheet agree: d/ψ for
        any option but mc, t_cut for elastic, the suction pair unless u is piezo or
        seep (and always for cp, ratio and elastic), and so on. A cell the option
        already hides is grayed as well, which shows only if it comes back.
        Disabling a cell grays its σ readout with it, as the sheet grays s(d)/s(ψ)
        with d/ψ; a σ the rule grays on its own (s(γ) for elastic, pow and hb) is
        grayed by itself, its value cell staying live. Depends on the option, u and
        unsat combos, so it is re-run whenever one changes as well as on load."""
        dim = _mat_dim_keys({"option": self._opt_combo.currentText(),
                             "u": self._u_combo.currentText(),
                             "unsat": self._unsat_combo.currentText()})
        for key, w in self._cell_widgets.items():
            if key != "option":
                w.setEnabled(key not in dim)
        for base, (slab, sedit) in self._sigma_widgets.items():
            live = _MAT_SIGMA[base] not in dim
            slab.setEnabled(live)
            sedit.setEnabled(live)

    def _update_u_visibility(self):
        self._set_model_hidden(
            "ru", self._u_combo.currentText().strip().lower() != "ru")
        self._apply_visibility()

    def _update_unsat_visibility(self):
        # Blank reads as lf, as the loader reads it (the combo offers no blank).
        um = self._unsat_combo.currentText().strip().lower() or "lf"
        shown = set(_MAT_UNSAT_FIELDS.get(um, []))
        for key in _MAT_ALL_UNSAT_FIELDS:
            self._set_model_hidden(key, key not in shown)
        self._apply_visibility()

    def _update_sigma_visibility(self):
        for _key, (slab, sedit) in self._sigma_widgets.items():
            slab.setVisible(self._reliability_on)
            sedit.setVisible(self._reliability_on)

    def apply_usage_filter(self, enabled):
        """Show only the fields, groups and plots the ticked analyses use — the
        list-view half of the toggle bar's contract, mirroring the table's column
        filter. Hidden cells keep their widgets and their values, so toggling never
        drops data on save. Reliability rides along as it always has: its σ readouts
        follow the 'rel' tag."""
        self._usage = set(enabled)
        self._reliability_on = "rel" in self._usage
        self._update_sigma_visibility()
        self._apply_visibility()
        self._apply_plot_visibility()
        self._refresh_plots()

    # --- events ----------------------------------------------------------
    def _on_select(self, idx):
        self._commit()
        self._load(idx)

    def _on_edit(self):
        self._commit()
        self._refresh_list_item(self._cur)   # name edits update the list label
        self._plot_timer.start()

    def _on_option_changed(self):
        self._commit()
        self._update_option_visibility()
        self._update_dim()                   # the option gates d/ψ, suction, ...
        self._plot_timer.start()

    def _on_u_changed(self):
        self._commit()
        self._update_u_visibility()          # u affects neither plot; no refresh
        self._update_dim()                   # u gates ru and the suction pair

    def _on_unsat_changed(self):
        self._commit()
        self._update_unsat_visibility()
        self._update_dim()
        self._plot_timer.start()             # kr plot depends on the unsat model

    def _add(self):
        self._commit()
        self._rows.append(self._new_row())
        self._cur = -1
        self._refresh_list()
        self.list.setCurrentRow(len(self._rows) - 1)

    def _remove(self):
        idx = self.list.currentRow()
        if not (0 <= idx < len(self._rows)):
            return
        self._rows.pop(idx)
        self._cur = -1
        self._refresh_list()
        if self._rows:
            self.list.setCurrentRow(min(idx, len(self._rows) - 1))
        else:
            self._load(-1)

    # --- plots -----------------------------------------------------------
    def _refresh_plots(self):
        from xslope.plot import plot_material_strength, plot_material_kr
        if not (0 <= self._cur < len(self._rows)):
            self._clear_plots()
            return
        mat = dict(self._rows[self._cur])    # snapshot for the deferred draw
        self._strength_canvas.render_axes(lambda ax: plot_material_strength(ax, mat))
        self._kr_canvas.render_axes(lambda ax: plot_material_kr(ax, mat))

    def _clear_plots(self):
        self._strength_canvas.clear()
        self._kr_canvas.clear()

    # --- external API (used by MaterialsDialog on view switch) -----------
    def set_rows(self, rows, reliability_on):
        self._reliability_on = bool(reliability_on)
        self._rows = [dict(r) for r in rows]
        self._cur = -1
        self._refresh_list()
        if self._rows:
            self.list.setCurrentRow(0)
        else:
            self._load(-1)

    def result_rows(self):
        self._commit()
        return [dict(r) for r in self._rows]


# Single source of truth for the Materials editor's field help — one short,
# semantics-first line per field, wording aligned with the v16 'mat' worksheet
# legend (docs/usage/input_template.md) and the existing t_cut tooltip. Shown in
# the context-sensitive help strip (both views) and reused as the t_cut hover
# tooltip. Keyed by the material field keys plus '_swatch' for the display-color
# control. Kept concise so the two-line strip never clips.
MATERIALS_HELP = {
    "name": "Material name — identity only; also labels this material's zone on the Inputs plot.",
    "gamma": "Moist/total unit weight (above the water table). LEM & FEM.",
    "gamma_sat": ("Saturated unit weight (below the water table — the seepage "
                  "surface, else the piezo line; blank = use γ). LEM & FEM."),
    "option": "Strength model — determines which strength columns apply.",
    "c": ("Cohesion intercept (mc: Mohr-Coulomb c; cp: undrained strength at r-elev; "
          "ratio: the minimum undrained strength)."),
    "phi": "Friction angle φ, degrees (mc option).",
    "cp": ("cp option: rate of undrained-strength increase per unit elevation below "
           "r-elev. ratio option: the strength ratio s_u/σ′v (about 0.05 to 0.3)."),
    "r_elev": "Reference elevation; at or above it the strength equals c (cp option).",
    "d": ("Intercept d of the Kc = 1 envelope (τff against σ′fc), for a material "
          "that does not drain: LEM rapid drawdown and two-stage seismic only."),
    "psi": ("Slope ψ of the Kc = 1 envelope (τff against σ′fc), degrees, for a "
            "material that does not drain: LEM rapid drawdown and two-stage seismic "
            "only."),
    "phi_b": ("Fredlund unsaturated friction angle φ_b, degrees — credits matric-"
              "suction strength above the water line (mc/pow/hb; LEM & FEM — in the "
              "FEM/SSRM the suction term is reduced by F alongside tan φ'). Blank = no "
              "suction strength (the default). Caution: with u=piezo hydrostatic "
              "suction is unbounded — set s_cap; with u=seep the FE field self-bounds."),
    "s_cap": ("Cap on credited matric suction, stress units; blank = uncapped. "
              "Essential with u=piezo (suction grows unbounded above the line); a "
              "backstop with u=seep, where the FE field self-bounds. LEM & FEM. "
              "Paired with phi_b."),
    # 393 chars — MEASURED to wrap in exactly two lines at the dialog's natural width
    # (the strip is fixed at two lines and clips beyond). Keep any edit at or under
    # this length.
    "t_cut": ("Tensile strength. FEM: a Rankine cap, reduced with F when Tension SRF is on; "
              "blank leaves Mohr-Coulomb's own c/tanφ (28 kPa at c=20, φ=35°), enough to "
              "inflate an SSRM FS. LEM, with Tension cutoff on: a slice base in more tension "
              "than t_cut cracks, and the slip surface ends at a vertical dry crack; blank "
              "carries tension as before. 0 = no tension at all."),
    "E": "FEM elastic (Young's) modulus — with ν, the only stiffness property read for an elastic material.",
    "nu": "FEM Poisson's ratio — with E, the only stiffness property read for an elastic material.",
    "u": ("Pore-pressure model: none, piezo (piezometric line), seep (seepage solution), "
          "or ru. Read for an elastic material too: none for a sealed wall (the water "
          "presses on its face), seep or piezo for a permeable one."),
    "ru": "Pore-pressure ratio; u = ru·σv on the soil column only (u = ru option).",
    "pow_a": "Power-curve envelope coefficient a in τ = a·(σ'n + d)^b + c (pow option).",
    "pow_b": "Power-curve exponent b; b = 1 collapses to Mohr-Coulomb (pow option).",
    "pow_c": "Power-curve additive strength term c (pow option).",
    "pow_d": "Power-curve normal-stress offset d (pow option).",
    "hb_sci": "σci — uniaxial compressive strength of the intact rock, in the model's "
              "stress units: 30 MPa is 30,000 kPa (hb option).",
    "hb_gsi": "GSI — Geological Strength Index, (0, 100] (hb option).",
    "hb_mi": "mi — intact Hoek-Brown constant, a rock-type property (hb option).",
    "hb_d": "D — disturbance factor, 0 (undisturbed) to 1 (blast-damaged) (hb option).",
    "sigma_gamma": ("Reliability: standard deviation of g. Not read for an elastic, "
                    "pow or hb material."),
    "sigma_c": "Reliability: standard deviation of c.",
    "sigma_phi": "Reliability: standard deviation of φ.",
    "sigma_cp": "Reliability: standard deviation of cp.",
    "sigma_d": "Reliability: standard deviation of d.",
    "sigma_psi": "Reliability: standard deviation of ψ.",
    "k1": "Seepage: major hydraulic conductivity (k1 = kx when alpha = 0).",
    "k2": "Seepage: minor hydraulic conductivity (k2 = ky when alpha = 0).",
    "alpha": "Seepage: orientation angle of the permeability tensor (degrees).",
    "unsat": "Seepage: unsaturated relative-permeability model — lf, vg, or gard.",
    "kr0": "Relative conductivity kr0 at suction head h0 (linear-front, unsat = lf).",
    "h0": ("Suction head at which k = kr0 (linear-front, unsat = lf). With gard, a "
           "transient seepage run takes its storage band from h0."),
    "vg_a": "Curve parameter a (vg: α in 1/length; gard: power-form a).",
    "vg_n": "Curve parameter n (van Genuchten / Gardner, unsat = vg or gard).",
    "vg_l": "Mualem pore-connectivity exponent, 0.5 unless fitted.",
    "Ss": "Specific storage — water released per unit volume of saturated soil per "
          "unit head drop (1/length). Read by a transient seepage run only; "
          "required on every material then, blank otherwise.",
    "Sy": "Specific yield — the drainable porosity: the volume fraction released "
          "as the water table falls (dimensionless). Read by a transient seepage "
          "run only; required on every material then, blank otherwise.",
    "_swatch": "Display color on the Inputs plot — a style override. It is not a 'mat' property.",
}


def _select_in_view(dlg, i):
    """Select item ``i`` in whichever view a Table/List dialog is showing: the item
    a double-click on the main canvas picked. Anything but an index in range (None,
    a tuple) selects nothing."""
    if not isinstance(i, int):
        return
    if dlg._mode == "table" and dlg._table is not None:
        dlg._table.select_row(i)
    elif dlg._mode == "list" and dlg._list_view is not None:
        if 0 <= i < dlg._list_view.list.count():
            dlg._list_view.list.setCurrentRow(i)


class MaterialsDialog(QDialog):
    """The materials editor dialog: a segmented Table/List view toggle over a
    QStackedWidget. Both views bind to ``self._rows`` (the single source of truth):
    switching harvests the active view's edits into it and rebuilds the target, so
    a switch mid-edit is lossless. The Reliability toggle drives σ columns (table)
    and σ fields (list) in both views."""

    def __init__(self, title, fields, rows, new_row, parent=None, help_text=None,
                 usage_toggles=None, style=None, doc=None, unit_labels=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self._title = title
        self._fields = fields
        self._new_row = new_row
        self._unit_labels = unit_labels
        self._rows = [dict(r) for r in rows]
        self._mode = None
        self._table = None
        self._list_view = None
        # Display-color overrides live in the project style delta (NOT the material
        # dicts). Seed a working state from the incoming delta, shared by both views;
        # result_style() folds it back into the delta on OK. doc is the document to
        # commit to (None in headless/round-trip use — colors just aren't committed).
        self._doc = doc
        self._orig_style = copy.deepcopy(style or {})
        self._color = _MaterialColorState(self._orig_style)
        # The width the LIST view was laid out for. The table view sizes itself
        # from its own fitted columns instead (see _fit_table_width), which on a
        # filtered material sheet is narrower. Both views open at the height the
        # other input editors open at (_editor_open_size), never under 640.
        self._designed_width = 1180
        self.resize(self._designed_width,
                    max(640, _editor_open_size(self, parent)[1]))

        layout = QVBoxLayout(self)
        if help_text:
            layout.addWidget(_help_label(help_text))

        top = QHBoxLayout()
        seg_group = QButtonGroup(self)
        seg_group.setExclusive(True)
        self._seg = {}
        for mode, lbl in (("table", "Table view"), ("list", "List view")):
            b = QPushButton(lbl)
            b.setCheckable(True)
            b.clicked.connect(lambda _checked=False, m=mode: self._set_mode(m))
            seg_group.addButton(b)
            self._seg[mode] = b
            top.addWidget(b)
        top.addSpacing(24)
        top.addWidget(QLabel("Show parameters for:"))
        from PySide6.QtCore import QSettings
        s = QSettings("XSlope", "XSlope Studio")
        self._toggles = {}
        for t in (usage_toggles or []):
            cb = QCheckBox(USAGE_TOGGLE_LABEL[t])
            default = (t != "rel")
            cb.setChecked(bool(s.value(f"editor_toggles/{self._title}/{t}",
                                       default, type=bool)))
            cb.setStyleSheet(f"color:{USAGE_COLOR[t]}; font-weight:bold;")
            if t == "rel":
                cb.setToolTip("Reliability rides on the LEM/FEM parameters — "
                              "tick LEM or FEM to show each value's σ.")
            cb.toggled.connect(self._on_toggle)
            self._toggles[t] = cb
            top.addWidget(cb)
        top.addStretch(1)
        self._legend = _usage_legend(fields, self._enabled_usage())
        if self._legend:
            top.addWidget(self._legend)
        layout.addLayout(top)
        self._sync_rel_enabled()

        self._stack = QStackedWidget()
        self._table_holder = QWidget()
        self._table_lay = QVBoxLayout(self._table_holder)
        self._table_lay.setContentsMargins(0, 0, 0, 0)
        self._list_holder = QWidget()
        self._list_lay = QVBoxLayout(self._list_holder)
        self._list_lay.setContentsMargins(0, 0, 0, 0)
        self._stack.addWidget(self._table_holder)     # index 0
        self._stack.addWidget(self._list_holder)      # index 1
        layout.addWidget(self._stack, 1)

        _ok_cancel(self, layout)

        # Context-sensitive help strip: one source-of-truth mapping, one resolver
        # that names the field under focus in whichever view is active. Attached
        # before the first _set_mode so _build_table can wire its cell-tracking.
        attach_help(self, MATERIALS_HELP, self._help_key_for)

        initial = _LAST_MATERIALS_VIEW if _LAST_MATERIALS_VIEW in ("table", "list") else "table"
        self._set_mode(initial)

    # --- context-sensitive help ------------------------------------------
    def _help_key_for(self, widget):
        """The material field key the focused ``widget`` belongs to, or None.

        Table view: derive the column from the focused cell/cell-widget (falling
        back to the current column) and map it to its field. List view: defer to
        the list view's own widget->key lookup."""
        if self._mode == "table" and self._table is not None:
            col = self._table.column_at(widget)
            return self._help_key_for_col(col)
        if self._mode == "list" and self._list_view is not None:
            return self._list_view.help_key_for_widget(widget)
        return None

    def _help_key_for_col(self, col):
        """Field key for a logical table column, or '_swatch' for the trailing
        display-color column, or None for no/invalid column."""
        if col is None or col < 0:
            return None
        if 0 <= col < len(self._fields):
            return self._fields[col].key
        return "_swatch"        # the appended (logical-last) swatch column

    def _help_from_col(self, col):
        """Push the help for a table column into the strip (for currentCellChanged,
        which fires as arrow keys move the current cell without changing focus)."""
        strip = getattr(self, "_help_strip", None)
        if strip is not None:
            key = self._help_key_for_col(col)
            strip.set_help(MATERIALS_HELP.get(key, "") if key else "")

    # --- toggles ---------------------------------------------------------
    def _rel_applies(self):
        """Does Reliability have anything to qualify? A σ is the scatter of an
        LEM/FEM parameter (γ, c, φ, c/p, d, ψ), so with neither of those analyses
        ticked there is nothing for it to apply to."""
        return any(self._toggles[t].isChecked()
                   for t in ("lem", "fem") if t in self._toggles)

    def _sync_rel_enabled(self):
        """Gray the Reliability toggle while it has nothing to qualify. Its checked
        state is left alone — untouched in the widget and in QSettings — so ticking
        LEM or FEM back on restores the σ readouts exactly as they were."""
        cb = self._toggles.get("rel")
        if cb is not None:
            cb.setEnabled(self._rel_applies())

    def _reliability_on(self):
        cb = self._toggles.get("rel")
        return bool(cb is not None and cb.isChecked() and self._rel_applies())

    def _enabled_usage(self):
        on = {t for t, cb in self._toggles.items() if cb.isChecked()}
        if not self._rel_applies():
            on.discard("rel")
        return on

    def _on_toggle(self):
        from PySide6.QtCore import QSettings
        s = QSettings("XSlope", "XSlope Studio")
        for t, cb in self._toggles.items():
            s.setValue(f"editor_toggles/{self._title}/{t}", cb.isChecked())
        self.show_ticked()

    def show_ticked(self):
        """Show the columns and fields the boxes say, without remembering them."""
        self._sync_rel_enabled()
        _set_usage_legend(self._legend, self._fields, self._enabled_usage())
        if self._mode == "table" and self._table is not None:
            self._table.apply_usage_filter(self._enabled_usage())
            # Columns that were just shown belong on the dialog, not past its right
            # edge — so the width follows the filter (wider only).
            self._fit_table_width()
        if self._mode == "list" and self._list_view is not None:
            self._list_view.apply_usage_filter(self._enabled_usage())

    # --- view switching --------------------------------------------------
    def _harvest(self):
        if self._mode == "table" and self._table is not None:
            self._rows = self._table.result_rows()
        elif self._mode == "list" and self._list_view is not None:
            self._rows = self._list_view.result_rows()

    def _build_table(self):
        if self._table is not None:
            self._table.setParent(None)
            self._table.deleteLater()
        self._table = _EditableTable(self._fields, self._rows, self._new_row,
                                     noun="material",
                                     swatch_state=self._color, dim_rule=_mat_dim_keys,
                                     unit_labels=self._unit_labels)
        self._table_lay.addWidget(self._table)
        self._table.apply_usage_filter(self._enabled_usage())
        # Track the current cell so the help strip follows keyboard navigation
        # across columns (focus stays on the table, so focusChanged won't fire).
        if getattr(self, "_help_strip", None) is not None:
            self._table.table.currentCellChanged.connect(
                lambda cr, cc, pr, pc: self._help_from_col(cc))

    def _ensure_list(self):
        if self._list_view is None:
            self._list_view = _MaterialListView(self._fields, self._rows,
                                                self._new_row, self._reliability_on(),
                                                color_state=self._color,
                                                unit_labels=self._unit_labels,
                                                enabled_usage=self._enabled_usage())
            self._list_lay.addWidget(self._list_view)
        else:
            # Filter first: set_rows loads a material, and the load re-runs the
            # form's show/hide against whatever the toggles say now.
            self._list_view.apply_usage_filter(self._enabled_usage())
            self._list_view.set_rows(self._rows, self._reliability_on())

    def _set_mode(self, mode):
        if mode not in ("table", "list"):
            return
        if mode == self._mode:
            self._seg[mode].setChecked(True)
            return
        self._harvest()                      # pull current edits into self._rows
        strip = getattr(self, "_help_strip", None)
        if strip is not None:
            strip.set_help("")               # drop the other view's stale help text
        if mode == "table":
            self._build_table()
            self._stack.setCurrentIndex(0)
            self._fit_table_width()
        else:
            self._ensure_list()
            self._stack.setCurrentIndex(1)
            if self.isVisible():
                _grow_dialog_to(self, self._designed_width)
        self._mode = mode
        self._seg[mode].setChecked(True)
        global _LAST_MATERIALS_VIEW
        _LAST_MATERIALS_VIEW = mode

    def _fit_table_width(self):
        """Take the dialog to the width the table view's fitted columns need, up to
        the width the list view was laid out for — the two views share one dialog,
        and the material sheet has more columns than any screen has room for, so the
        table view's fit is a floor to open at rather than a width to insist on.
        Only ever wider once the dialog is on screen (see _fit_dialog_to_columns)."""
        if self._table is None:
            return
        _fit_dialog_to_columns(self, self._table, cap=self._designed_width,
                               grow_only=self.isVisible())

    def set_view_mode(self, mode):
        """Programmatic view switch (used by the round-trip guard)."""
        self._set_mode(mode)

    def select_row(self, i):
        _select_in_view(self, i)

    def result_rows(self):
        self._harvest()
        return self._rows

    def result_style(self):
        """The project style delta with material *display colors* reconciled from the
        editor's working overrides. Sparse: an override is written only where the
        color differs from the palette default; hatch/alpha (owned by the Styles
        dialog) are carried through untouched. Slot-keyed by material index, so
        entries for slots past the current material count are dropped. Applying with
        no color change returns a delta equal to the one passed in."""
        from matplotlib.colors import to_hex
        n = len(self.result_rows())
        out = copy.deepcopy(self._orig_style)
        mats = dict(out.get("materials") or {})
        new_mats = {}
        for idx in range(n):
            key = str(idx)
            entry = dict(mats.get(key) or {})
            if self._color.has_override(idx):
                new_hex = self._color.resolved_hex(idx)
                old = entry.get("color")
                # Keep the original color string when it's the same color (avoids
                # churning e.g. "red" -> "#ff0000" on an untouched override).
                if old is None or to_hex(old).lower() != new_hex.lower():
                    entry["color"] = new_hex
            else:
                entry.pop("color", None)
            if entry:
                new_mats[key] = entry
        if new_mats:
            out["materials"] = new_mats
        else:
            out.pop("materials", None)
        return out


class MaterialsEditor(CategoryEditor):
    label = "Materials"
    # Columns mirror the v17 'mat' worksheet IN FILE ORDER: name, g, gsat, option,
    # c, f, c/p, r-elev, d, psi, t_cut, E, nu, u, ru, phi_b, s_cap, pow_a..pow_d,
    # hb_sci/hb_gsi/hb_mi/hb_d, s(g), s(c), s(f), s(c/p), s(d), s(psi), k1, k2,
    # alpha, unsat, kr0, h0, a(vg_a), n(vg_n), l(vg_l).  v16 inserted t_cut and moved E/nu up
    # beside the strength values, with u/ru following; v17's matric-suction pair
    # phi_b/s_cap now sits at cols Q/R, right of ru (relocated there when the feature
    # landed in the FEM too — the red "LEM & FEM" block, same class as c/φ).
    # `applies` tags mirror the template's analysis usage (input_template.md):
    # the strength block (g, gsat, option, c, f, c/p, r-elev, the pow_* power-curve
    # and hb_* Hoek-Brown envelope parameters, u, ru, phi_b/s_cap) is shared by LEM+FEM;
    # d/psi are the Kc = 1 envelope (LEM rapid drawdown and two-stage seismic); s(...)
    # reliability; k1..vg_n seepage; t_cut/E/nu FEM.
    # gsat is optional (blank -> fall back to g), so it reads back as None when
    # left empty rather than 0.0. The alternate-envelope columns (pow_*/hb_*) are
    # always shown; option-driven show/hide grouping is a later UX pass.
    #
    # A blank cell reads back as what the LOADER gives the same blank cell in the
    # mat sheet (fileio.load_slope_data), so a model edited in Studio is the model
    # its saved file reopens as. Most columns load a blank as 0 -- gamma, c, phi, d,
    # psi, E, nu, ru, k1 among them -- and are plain 'float's; the Mualem exponent l
    # loads as 0.5 (its own `blank`). The columns whose blank means "not set" load as
    # None and are 'optfloat's: gsat (falls back to g), t_cut (no stated cutoff),
    # phi_b and s_cap (no suction strength, uncapped), Ss and Sy (required only with
    # a tseep sheet).
    #
    # These columns were once 'optfloat's too, so a cleared cell would stay None and
    # the model checks could word it as blank. Nothing downstream reads a None there:
    # a ratio or cp material with c cleared raised a TypeError in the slicer, an mc
    # one left every trial surface unsolved, and a None d read as a Kc = 1 envelope
    # (advanced.validate_rapid_drawdown tests d != 0). The checks already refuse the
    # zeros that matter -- a unit weight or E of 0, a Poisson's ratio of 0 (which
    # mat.nu_unusable names as what a blank cell reads as), u = ru with r_u = 0 -- so
    # the loader's value costs them nothing. The writer still blanks the cell for a
    # None (from a script or the assistant), and the loader reads it back as above.
    LF = {"lem", "fem"}
    FIELDS = [
        Field("name", "name", "str"),
        Field("gamma", "γ", applies=LF, unit="unit_weight"),
        Field("gamma_sat", "γsat", "optfloat", applies=LF, unit="unit_weight"),
        # A BLANK option is valid for seep-only material rows (the loader keeps ''
        # via _choice; document._blank_material produces it for DXF imports). Offer
        # it as an empty combo entry so the editor round-trips it instead of
        # normalizing blank -> 'mc'. 'elastic' (v16): infinite strength — the row's
        # strength/t_cut/u cells gray out. Kept last so the default stays 'mc'.
        Field("option", "option", "choice", choices=["mc", "cp", "ratio", "pow", "hb", "elastic", ""], applies=LF),
        Field("c", "c", applies=LF, unit="stress"),
        Field("phi", "φ", applies=LF),
        Field("cp", "c/p", applies=LF), Field("r_elev", "r-elev", applies=LF),
        Field("d", "d", usage="lem"),
        Field("psi", "psi", usage="lem"),
        # v16: tensile-strength cutoff, read by the FEM and (v30, with the Tension
        # cutoff run option on) by the LEM. optfloat so a blank cell stays None (no
        # cutoff), never 0.0 (which would mean "no tension").
        Field("t_cut", "t_cut", "optfloat", applies=LF, tooltip=MATERIALS_HELP["t_cut"]),
        Field("E", "E", usage="fem", unit="stress"),
        Field("nu", "ν", usage="fem"),
        Field("u", "u", "choice", choices=["none", "piezo", "seep", "ru"], applies=LF),
        Field("ru", "ru", applies=LF),
        # v17: matric-suction pair (file order phi_b, s_cap; right of ru — the red
        # "LEM & FEM" block, mirroring c/φ, since both solvers now read it). optfloat
        # so a blank cell stays None — phi_b None = no suction strength (the default,
        # exactly the pre-v17 behavior); s_cap None = uncapped suction. In the
        # FEM/SSRM the suction term is reduced by F alongside tan φ'.
        Field("phi_b", "phi_b", "optfloat", applies=LF, tooltip=MATERIALS_HELP["phi_b"]),
        Field("s_cap", "s_cap", "optfloat", applies=LF, tooltip=MATERIALS_HELP["s_cap"],
              unit="stress"),
        Field("pow_a", "pow_a", applies=LF), Field("pow_b", "pow_b", applies=LF),
        Field("pow_c", "pow_c", applies=LF), Field("pow_d", "pow_d", applies=LF),
        Field("hb_sci", "hb_sci", applies=LF), Field("hb_gsi", "hb_gsi", applies=LF),
        Field("hb_mi", "hb_mi", applies=LF), Field("hb_d", "hb_d", applies=LF),
        Field("sigma_gamma", "s(g)", usage="rel"), Field("sigma_c", "s(c)", usage="rel"),
        Field("sigma_phi", "s(f)", usage="rel"), Field("sigma_cp", "s(c/p)", usage="rel"),
        Field("sigma_d", "s(d)", usage="rel"), Field("sigma_psi", "s(psi)", usage="rel"),
        Field("k1", "k1", usage="seep", unit="k"),
        Field("k2", "k2", usage="seep", unit="k"),
        Field("alpha", "alpha", usage="seep"),
        # Unsaturated model: lf (linear front -> kr0/h0), vg (van Genuchten) or gard
        # (Gardner); vg/gard share the vg_a/vg_n curve pair, and vg alone carries
        # the Mualem exponent l.
        Field("unsat", "unsat", "choice", choices=["lf", "vg", "gard"], usage="seep"),
        Field("kr0", "kr0", usage="seep"), Field("h0", "h0", usage="seep", unit="length"),
        Field("vg_a", "vg_a", usage="seep"), Field("vg_n", "vg_n", usage="seep"),
        # v26: the Mualem pore-connectivity exponent of the van Genuchten
        # conductivity curve. A blank cell is Mualem's 0.5, as the loader reads it --
        # the value a 0.0 would NOT mean.
        Field("vg_l", "l", usage="seep", tooltip=MATERIALS_HELP["vg_l"], blank=0.5),
        # v18: transient storage (mat sheet seepage block, after the unsat curve
        # pair). optfloat so a blank stays None — the loader never defaults these
        # to 0 (a silent zero would drop the storage term), and preflight demands
        # them only when a tseep sheet is in use.
        Field("Ss", "Ss", "optfloat", usage="seep", unit="inv_length",
              tooltip=MATERIALS_HELP["Ss"]),
        Field("Sy", "Sy", "optfloat", usage="seep", tooltip=MATERIALS_HELP["Sy"]),
    ]

    def build(self, slope_data, parent, select=None):
        # The display-color swatch edits the project's style delta, which lives on the
        # document (reached via the parent window); headless/round-trip callers pass a
        # bare parent, so both are optional and colors simply aren't committed then.
        doc = getattr(parent, "doc", None)
        style = getattr(doc, "style", None) if doc is not None else None
        dlg = MaterialsDialog(
            "Materials", self.FIELDS, slope_data.get("materials", []), _new_material, parent,
            unit_labels=_unit_labels_for(slope_data),
            help_text="Table view mirrors the 'mat' worksheet (row order = Mat ID "
                      "order). List view edits one material at a time as a form with "
                      "strength- and conductivity-model plots that confirm the "
                      "selected options. Both views edit the same rows, so switching "
                      "is lossless. The toggles hide the parameters an analysis does "
                      "not use — table columns, and list-view fields and plots; "
                      "'Reliability' adds each value's σ. The color "
                      "swatch sets the material's display color on the Inputs plot.",
            usage_toggles=["lem", "seep", "fem", "rel"], style=style, doc=doc)
        dlg.select_row(select)    # the item a canvas double-click picked
        return dlg

    def apply(self, slope_data, dlg):
        slope_data["materials"] = dlg.result_rows()
        # Display colors are style deltas, not material data — commit them via the
        # document's style store (same path as the Styles dialog), only when changed,
        # so the sparse delta stays sparse and an unchanged apply is a no-op.
        doc = getattr(dlg, "_doc", None)
        if doc is not None:
            new_style = dlg.result_style()
            if new_style != doc.style:
                doc.set_style(new_style)


# --------------------------------------------------------------------------- #
# Line editors — Table view (the bulk-entry table) + List view (a per-line
# grouped form beside the live section preview). Shared by the reinforcement and
# pile editors: both edit a list of 2-endpoint line records. Both views bind to
# the SAME rows, so switching mid-edit is lossless (mirrors MaterialsDialog).
# --------------------------------------------------------------------------- #

# Last-used view per line editor, remembered within the session. Unlike materials
# (which mirrors the wide 'mat' sheet and opens on the table), these open on the
# LIST view: piles are almost always 1-3 rows, and a tiered wall's reinforcement is
# edited one line at a time — the table stays the bulk-entry path for the 15-20
# lines of a big wall, but the list is the primary editing surface.
_LAST_LINE_VIEW = {"reinforce": "list", "piles": "list", "joints": "list"}


def _last_line_view(key):
    return _LAST_LINE_VIEW.get(key, "list")


def _set_last_line_view(key, mode):
    _LAST_LINE_VIEW[key] = mode


#: A list view's x and y fields for the point its preview has selected: the light
#: blue of a selected table cell, so the point reads as selected in both views.
_POINT_FIELD_CSS = "QLineEdit { background: #d6e4fa; }"


class _LineListView(QWidget):
    """List view for the 2-endpoint line editors (reinforcement / piles): three
    splitter panes — [items list | grouped property form | section preview]. Binds
    to a list of row dicts; edits write through immediately, so ``result_rows`` (and
    a view switch) never lose an in-progress edit. Every table field has a widget
    (grouped, all shown), and unshown keys (e.g. a pile's derived θ) ride along
    untouched, so a round-trip preserves every field exactly as the table view does.
    The preview is the SAME debounced ``PreviewPane`` the table view uses; a click in
    it selects the corresponding list item (the emphasis follows)."""

    def __init__(self, fields, rows, new_row, groups, item_label,
                 preview_draw, pick_resolve, preview_caption=None, parent=None,
                 unit_labels=None, dynamic_spec=None, preset_spec=None,
                 readout_spec=None, dim_rule=None, extra_actions=None,
                 on_add=None, on_change=None, on_typed=None, noun="line"):
        super().__init__(parent)
        self._noun = noun            # what an item is, named on Add / Remove
        # Optional hooks for a dialog with vertex editing (_LineEditorDialog):
        # on_add(index) after Add, on_change() after any edit of the rows (its undo
        # history), on_typed() after a field is typed into (a drawing ends).
        self._on_add = on_add
        self._on_change = on_change
        self._on_typed = on_typed
        # () -> True while a click on the preview belongs to the vertex editor (a
        # point placed, a drawing ended), which is then no pick of a line.
        self.click_guard = None
        # The field keys of the point the preview has selected, shown by tinting
        # their fields (highlight_point); None for none.
        self._highlight = None
        # Removals that act on more than the selected row, beside Add / Remove
        # (see _add_action_buttons). Empty for the editors that offer none.
        self._extra_actions_spec = list(extra_actions or [])
        self._field_by_key = {f.key: f for f in fields}
        # Optional per-line read-out inside one group naming which of two laws the
        # row's own values put in force (reinforcement's Pullout: development length
        # OR overburden). It reads the row and sets nothing, so nothing new reaches
        # the file and no value is ever moved or cleared. See _build_readout.
        self._readout = readout_spec or None
        self._readout_label = None
        # Per-row graying rule (row dict -> keys to gray), the one the table view
        # grays by, so the two views gray the same cells. None grays nothing.
        self._dim_rule = dim_rule
        # Same preset rule the table view carries (reinforcement's Type -> Dir/Appl),
        # so the two views fill identically — see _apply_preset.
        self._preset = preset_spec or None
        self._unit_labels = unit_labels
        self._new_row = new_row
        self._rows = [dict(r) for r in rows]
        self._groups = groups
        self._item_label = item_label
        self._preview_draw = preview_draw
        self._pick_resolve = pick_resolve
        self._cur = -1
        self._edits = {}          # key -> QLineEdit / QComboBox
        self._edit_keys = {}      # focusable widget -> key (help-strip resolver)
        # Per-element/per-unit-width labeling (reinforcement/pile): the field that
        # drives the wording (Spacing / S), the map of scaled-field key -> quantity
        # ('force'/'moment'/'area'), and the QLabels to re-word live. Empty for the
        # editors that don't scale by spacing.
        spec = dynamic_spec or {}
        self._dyn_driver = spec.get("driver")
        self._dyn_fields = dict(spec.get("fields", {}))
        self._dyn_labels = {}     # key -> (QLabel, quantity)

        from .canvas import PreviewPane
        list_pane = self._build_list_pane()
        form_pane = self._build_form_pane()
        self._preview = PreviewPane(
            lambda ax: self._preview_draw(ax, self._rows, self._cur),
            caption=preview_caption)
        self._preview.set_length_unit(_length_unit(self._unit_labels))
        self._preview.clicked.connect(self._on_preview_click)

        splitter = QSplitter(Qt.Horizontal)
        splitter.addWidget(list_pane)
        splitter.addWidget(form_pane)
        splitter.addWidget(self._preview)
        # The list and the form keep their widths and the preview takes the rest,
        # so dragging the dialog wider grows the picture.
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 0)
        splitter.setStretchFactor(2, 1)
        splitter.setSizes([200, 380, 470])
        self.splitter = splitter
        self.form_pane = form_pane

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(splitter)

        self._refresh_list()
        if self._rows:
            self.list.setCurrentRow(0)
        else:
            self._load(-1)
        self._preview.refresh_now()

    # --- panes -----------------------------------------------------------
    def _build_list_pane(self):
        w = QWidget()
        v = QVBoxLayout(w)
        v.setContentsMargins(0, 0, 0, 0)
        self.list = QListWidget()
        self.list.currentRowChanged.connect(self._on_select)
        _delete_key_removes(self.list, lambda: self._remove())
        v.addWidget(self.list, 1)
        bar = QHBoxLayout()
        add = QPushButton(f"Add {self._noun}")
        add.clicked.connect(self._add)
        rem = QPushButton(f"Remove {self._noun}")
        rem.clicked.connect(self._remove)
        bar.addWidget(add)
        bar.addWidget(rem)
        bar.addStretch(1)                # left-aligned at their own width (1043a)
        v.addLayout(bar)
        # Whole-list actions (the joints' Remove set / Remove all) on a row of their
        # own: four buttons in one row made the list column twice as wide as its
        # names (Norm 1041a).
        more = QHBoxLayout()
        self._extra_actions = _add_action_buttons(more, self._extra_actions_spec)
        _same_width(add, rem, *(b for b, _a in self._extra_actions))
        if self._extra_actions:
            more.addStretch(1)
            v.addLayout(more)
        self.sync_extra_actions()
        return w

    def sync_extra_actions(self):
        """Re-ask each whole-list action whether it applies to the selection."""
        _sync_action_buttons(getattr(self, "_extra_actions", ()))

    def _make_edit(self, key):
        f = self._field_by_key[key]
        if f.kind in Field.COMBO_KINDS:
            w = QComboBox()
            w.addItems(f.choices)               # blank-tolerant: a "" choice is a real
            if self._preset is not None and key == self._preset["driver"]:
                # Fill the dependent combos FIRST, so the commit below writes the row
                # with them already set. `activated` too: re-picking the same Type is
                # the user re-asserting the preset, and fires no index change.
                w.activated.connect(self._apply_preset)
                w.currentIndexChanged.connect(self._apply_preset)
            w.currentIndexChanged.connect(self._on_edit)   # (empty) entry, as in the table
        else:
            w = QLineEdit()
            if f.kind in Field.NUMERIC_KINDS:
                w.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            w.editingFinished.connect(self._on_edit)
        self._edits[key] = w
        self._edit_keys[w] = key      # reverse lookup for the help strip
        return w

    def help_key_for_widget(self, widget):
        """The field key ``widget`` edits, or None. Climbs a few parent levels so a
        combo's internal focus proxy still resolves (mirrors _MaterialListView)."""
        w = widget
        for _ in range(4):
            if w is None:
                break
            key = self._edit_keys.get(w)
            if key is not None:
                return key
            w = w.parentWidget()
        return None

    def _cell(self, key, label_w=58):
        f = self._field_by_key[key]
        cell = QWidget()
        h = QHBoxLayout(cell)
        h.setContentsMargins(0, 2, 0, 2)
        h.setSpacing(4)
        quantity = self._dyn_fields.get(key)
        if quantity is not None:
            # Spacing-scaled field: a live per-element/per-unit-width label, seeded to
            # the per-unit-width wording and re-worded by _relabel_dynamic once a row
            # (with its Spacing) is loaded.
            lab = QLabel(_dynamic_capacity_label(f.header, quantity,
                                                 self._unit_labels, False))
            self._dyn_labels[key] = (lab, quantity)
        else:
            lab = QLabel(f.display_header(self._unit_labels))
        lab.setMinimumWidth(label_w)
        if f.color_tag:                         # mirror the table's header coloring
            lab.setStyleSheet(f"color:{USAGE_COLOR[f.color_tag]};")
        tip = getattr(f, "tooltip", None)
        if tip:
            lab.setToolTip(tip)
        h.addWidget(lab)
        edit = self._make_edit(key)
        edit.setMinimumWidth(56)
        if tip:
            edit.setToolTip(tip)
        h.addWidget(edit, 1)
        self._cells[key] = cell
        return cell

    @staticmethod
    def _pair(cell_a, cell_b):
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        h.addWidget(cell_a, 1)
        h.addWidget(cell_b, 1)
        return w

    def _build_form_pane(self):
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        body = QWidget()
        v = QVBoxLayout(body)
        self._cells = {}
        self._group_boxes = []
        for title, group_rows in self._groups:
            g = QGroupBox(title)
            gv = QVBoxLayout(g)
            if self._readout is not None and title == self._readout.get("group"):
                gv.addWidget(self._build_readout())
            for keys in group_rows:
                # A spacing-scaled field carries a long "per element / per unit width"
                # label, so a pair containing one is broken onto full-width single rows
                # (its label would otherwise be clipped by the half-width cell).
                if len(keys) == 2 and not any(k in self._dyn_fields for k in keys):
                    gv.addWidget(self._pair(self._cell(keys[0]), self._cell(keys[1])))
                else:
                    for k in keys:
                        gv.addWidget(self._cell(k))
            self._group_boxes.append((g, [k for row in group_rows for k in row]))
            v.addWidget(g)
        v.addStretch(1)
        scroll.setWidget(body)
        self._form_scroll = scroll
        # Re-word the spacing-scaled labels live as the Spacing/S field is typed (its
        # editingFinished already commits the value; textChanged is the immediate one).
        driver = self._edits.get(self._dyn_driver) if self._dyn_driver else None
        if driver is not None and hasattr(driver, "textChanged"):
            driver.textChanged.connect(lambda *_: self._relabel_dynamic())
        return scroll

    # --- law read-out and graying ----------------------------------------
    def _build_readout(self):
        """The group's law read-out: which option the row's own values put in force.

        It is a label, not a selector. The row says which law is in force — for
        reinforcement, a filled Adhesion/Delta pair IS the overburden law — so
        the read-out follows the values as they are typed, and the way to change
        the law is to fill or clear those values. A selector would have to clear
        them to move a line off the overburden law, and on a jointed line the
        finite element interface reads them whatever the pullout law is.
        """
        spec = self._readout
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 2, 0, 2)
        h.setSpacing(4)
        lab = QLabel(spec.get("label", "Mode"))
        lab.setMinimumWidth(58)
        val = QLabel("")
        val.setObjectName("readout")
        tip = spec.get("tooltip")
        if tip:
            lab.setToolTip(tip)
            val.setToolTip(tip)
        h.addWidget(lab)
        h.addWidget(val, 1)
        self._readout_label = val
        return w

    def _form_values(self):
        """The shown row as the form holds it right now, typed text included —
        what the read-out and the graying rule read, so both follow an edit before
        it is committed."""
        vals = {}
        for key, w in self._edits.items():
            vals[key] = w.currentText() if isinstance(w, QComboBox) else w.text()
        return vals

    def _sync_row_state(self):
        """Re-derive what the shown row's values decide: the law read-out's text,
        and the cells the dim rule grays — labels and edits alike, so a dimmed
        field reads as inactive rather than merely unfocused. The table view grays
        by the same rule, so the two views agree cell for cell."""
        ok = 0 <= self._cur < len(self._rows)
        vals = self._form_values() if ok else {}
        if self._readout_label is not None:
            text = ""
            if ok:
                want = self._readout["resolve"](vals)
                text = next((opt[1] for opt in self._readout["options"]
                             if opt[0] == want), "")
            self._readout_label.setText(text)
        if self._dim_rule is not None:
            dim = self._dim_rule(vals) if ok else frozenset()
            for key, cell in self._cells.items():
                cell.setEnabled(key not in dim)

    def apply_usage_filter(self, enabled):
        """Hide the form cells of fields whose usage tag is not enabled — the
        list-view half of the toggle bar's contract, mirroring the table's
        column filter. A group whose every field hides, hides whole."""
        for key, cell in getattr(self, "_cells", {}).items():
            f = self._field_by_key[key]
            cell.setVisible((not f.usage) or (f.usage in enabled))
        for g, keys in getattr(self, "_group_boxes", []):
            # isHidden, not isVisible: the filter runs on a lazily built list view
            # before it is shown, where isVisible() is False for every cell and
            # would hide every group.
            g.setVisible(any(not self._cells[k].isHidden() for k in keys
                             if k in self._cells))

    def _relabel_dynamic(self):
        """Re-word every spacing-scaled label from the current Spacing/S entry: set ->
        'per element', blank/1 -> 'per unit width' (with the declared unit string
        joined when a system is set). A no-op for editors without scaled fields."""
        if not self._dyn_labels:
            return
        driver = self._edits.get(self._dyn_driver)
        text = driver.text() if driver is not None else ""
        per_element = _spacing_is_per_element(text)
        for key, (lab, quantity) in self._dyn_labels.items():
            f = self._field_by_key[key]
            lab.setText(_dynamic_capacity_label(f.header, quantity,
                                                self._unit_labels, per_element))

    # --- list ------------------------------------------------------------
    def _refresh_list(self):
        self.list.blockSignals(True)
        self.list.clear()
        for i in range(len(self._rows)):
            self.list.addItem(QListWidgetItem(self._item_label(i, self._rows[i])))
        self.list.blockSignals(False)

    def _refresh_list_item(self, i):
        if 0 <= i < self.list.count():
            self.list.item(i).setText(self._item_label(i, self._rows[i]))

    # --- load / commit ---------------------------------------------------
    def _load(self, idx):
        self._cur = -1                       # suppress write-through while populating
        self._highlight = None               # a point of the row shown before
        self._apply_highlight()
        ok = 0 <= idx < len(self._rows)
        for key, w in self._edits.items():
            val = self._rows[idx].get(key) if ok else None
            w.blockSignals(True)
            if isinstance(w, QComboBox):
                txt = self._field_by_key[key].to_text(val)
                # Case-blind: the loader lower-cases option cells ('Yes' arrives
                # as 'yes'), and a miss here would show a blank and commit a
                # blank back over the file's value.
                j = w.findText(txt, Qt.MatchFixedString)
                w.setCurrentIndex(j if j >= 0 else 0)
            else:
                # NaN is "unset" throughout the templates (e.g. t_res, E, area on
                # lines that don't carry them) — render blank, never the string "nan"
                # (to_text does that, and rounds the rest for display).
                w.setText(self._field_by_key[key].to_text(val))
            w.blockSignals(False)
        # Loading blocks the driver's textChanged, so re-word the scaled labels from
        # the freshly-loaded Spacing/S here.
        self._relabel_dynamic()
        self._form_scroll.setEnabled(ok)
        if ok:
            self._cur = idx
        # The law read-out and the grayed cells, from the freshly-loaded row.
        self._sync_row_state()
        self._preview.schedule()

    def _commit(self):
        if not (0 <= self._cur < len(self._rows)):
            return
        row = self._rows[self._cur]
        for key, w in self._edits.items():
            f = self._field_by_key[key]
            if isinstance(w, QComboBox):
                row[key] = f.from_text(w.currentText())
            else:
                # read_text: an untouched field re-commits the value it was loaded
                # with, so the display rounding is never written back (Field.read_text).
                row[key] = f.read_text(w.text(), row.get(key))

    # --- events ----------------------------------------------------------
    def _on_select(self, idx):
        self._commit()
        self._load(idx)
        # Which row is selected decides what "Remove set" can do.
        self.sync_extra_actions()

    def _apply_preset(self, *_):
        """Fill the dependent combos from the preset the driver combo now names —
        the table view's ``_apply_preset_row``, on the one row this view shows.

        Picking a Type SETS Dir and Appl; editing either afterwards keeps what was
        entered, since nothing rewrites them until a Type is picked again. A driver
        value with no preset (blank Type) fills nothing. Silent while a row loads:
        ``_load`` blocks every widget's signals, so switching lines never re-fills a
        Dir/Appl the file overrode."""
        if self._preset is None or self._cur < 0:
            return
        driver = self._edits.get(self._preset["driver"])
        if driver is None:
            return
        preset = self._preset["presets"].get(driver.currentText().strip().lower())
        if preset is None:
            return
        for key, value in zip(self._preset["fills"], preset):
            w = self._edits.get(key)
            if isinstance(w, QComboBox):
                j = w.findText(value, Qt.MatchFixedString)
                if j >= 0:
                    w.setCurrentIndex(j)     # its own edit signal commits the row

    def _on_edit(self, *_):
        self._commit()
        self._refresh_list_item(self._cur)   # label/type edits update the list line
        self._sync_row_state()               # a typed value may change the law
        self._preview.schedule()
        if self._cur >= 0 and self._on_typed is not None:
            self._on_typed()
        self._changed()

    def _changed(self):
        if self._on_change is not None:
            self._on_change()

    def _add(self):
        self._commit()
        self._rows.append(self._new_row())
        self._cur = -1
        self._refresh_list()
        self.list.setCurrentRow(len(self._rows) - 1)
        self._changed()
        if self._on_add is not None:
            self._on_add(len(self._rows) - 1)

    def _remove(self):
        idx = self.list.currentRow()
        if not (0 <= idx < len(self._rows)):
            return
        self.remove_row(idx)

    def _on_preview_click(self, x, y, tol):
        """A click in the preview: resolve it to a row and select that list item (the
        selection path then re-renders the preview with the new emphasis)."""
        if self.click_guard is not None and self.click_guard():
            return
        row = self._pick_resolve(x, y, tol, self._rows)
        if row is not None and 0 <= row < self.list.count():
            self.list.setCurrentRow(row)

    # --- the vertex editor's view (_RowsVertexHost) ----------------------
    def point_rows(self):
        """The rows, read-only, for the vertex editor (no copy: it reads them on
        every pointer move)."""
        return self._rows

    def selected_row(self):
        r = self.list.currentRow()
        return r if 0 <= r < len(self._rows) else -1

    def select_row(self, i):
        if 0 <= i < self.list.count():
            self.list.setCurrentRow(i)

    def set_row_values(self, i, values):
        """Write ``values`` (field key -> number) into row ``i`` as one edit, the
        shown row's fields following."""
        if not (0 <= i < len(self._rows)):
            return
        if i == self._cur:
            self._commit()                   # the form's other typed values first
        self._rows[i].update(values)
        if i == self._cur:
            for key, val in values.items():
                w = self._edits.get(key)
                if isinstance(w, QLineEdit):
                    w.blockSignals(True)
                    w.setText(self._field_by_key[key].to_text(val))
                    w.blockSignals(False)
            self._sync_row_state()
        self._refresh_list_item(i)
        self._preview.schedule()
        self._changed()

    def remove_row(self, i):
        """Remove row ``i`` as one edit, selecting the one now in its place."""
        if not (0 <= i < len(self._rows)):
            return
        self._rows.pop(i)
        self._cur = -1
        self._refresh_list()
        if self._rows:
            self.list.setCurrentRow(min(i, len(self._rows) - 1))
        else:
            self._load(-1)
        self._preview.schedule()
        self._changed()

    def highlight_point(self, i, keys):
        """Tint the fields of the point of row ``i`` the preview has selected
        (``keys``: its x and y keys); None tints none."""
        self._highlight = tuple(keys) if keys is not None and i == self._cur else None
        self._apply_highlight()

    def _apply_highlight(self):
        for key, w in self._edits.items():
            if isinstance(w, QLineEdit):
                on = self._highlight is not None and key in self._highlight
                w.setStyleSheet(_POINT_FIELD_CSS if on else "")

    # --- external API (used by _LineEditorDialog on view switch) ---------
    def set_rows(self, rows, select=None):
        self._rows = [dict(r) for r in rows]
        self._cur = -1
        self._refresh_list()
        if self._rows:
            pick = select if select is not None and 0 <= select < len(self._rows) else 0
            self.list.setCurrentRow(pick)
        else:
            self._load(-1)
        self._preview.refresh_now()

    def result_rows(self):
        self._commit()
        return [dict(r) for r in self._rows]


class _LineEditorDialog(QDialog):
    """Table/List view toggle for the 2-endpoint line editors (reinforcement, piles),
    mirroring ``MaterialsDialog``. Both views bind to ``self._rows`` (the single source
    of truth): switching harvests the active view's edits into it and rebuilds the
    target, so a switch mid-edit is lossless. Each view carries the SAME kind of
    cross-section ``PreviewPane`` (right of the table; third pane of the list view)
    with click-to-select. The usage toggles show/hide table columns; the list view
    always shows every field, so they don't affect it (as in materials).

    These default to the LIST view (materials keeps its table default), remembering the
    last-used view for the session — see ``_LAST_LINE_VIEW``."""

    def __init__(self, title, fields, rows, new_row, groups, item_label,
                 preview_draw, pick_resolve, view_state, parent=None,
                 help_text=None, usage_toggles=None, preview_caption=None,
                 field_help=None, unit_labels=None, dynamic_spec=None,
                 preset_spec=None, dim_rule=None, readout_spec=None,
                 extra_buttons=None, row_actions=None, vertex_edit=None,
                 noun="line"):
        # vertex_edit: the vertex editor's spec for rows that are items (a
        #   reinforcement line, a pile, a joint): {"kind": "segment", "ends": [(x
        #   key, y key), ...], "item_label", "model": (points, segments) to snap
        #   to}. With it both views' previews get the vertex tools, Add draws the
        #   new item, and the dialog an undo history.
        super().__init__(parent)
        self.setWindowTitle(title)
        self._title = title
        self._noun = noun            # line / pile / joint, on Add and Remove (1042a)
        self._ve_spec = vertex_edit
        self._ve = {}                 # view mode -> (host, controller)
        self._history = None
        if vertex_edit is not None:
            from .vertex_edit import EditHistory
            self._history = EditHistory(self._capture, self._restore, self)
        self._fields = fields
        self._unit_labels = unit_labels
        # Per-element/per-unit-width labeling spec for the list view (see
        # _LineListView); None for editors whose fields aren't scaled by spacing.
        self._dynamic_spec = dynamic_spec
        # Preset rule handed to BOTH views, so a Type picked in either fills the same
        # two columns from the same table (reinforcement; None elsewhere).
        self._preset_spec = preset_spec
        # Per-row graying rule (row dict -> keys to gray), handed to BOTH views so
        # the table's grayed cells and the list's dimmed ones always agree, and the
        # list view's read-out of which law the row's values put in force.
        self._dim_rule = dim_rule
        self._readout_spec = readout_spec
        self._new_row = new_row
        self._groups = groups
        self._item_label = item_label
        self._preview_draw = preview_draw
        self._pick_resolve = pick_resolve
        self._preview_caption = preview_caption
        self._view_state = view_state
        # Field-key -> help-text mapping for the context-sensitive help strip
        # (see attach_help); shared by both the table and list views.
        self._field_help = field_help
        self._rows = [dict(r) for r in rows]
        self._mode = None
        self._table = None
        self._table_split = None
        self._table_preview = None
        self._list_view = None
        # The width the LIST view was laid out for, and the height both views open
        # at. The table view sizes itself from its own fitted columns instead (see
        # _set_mode) — narrower here, since a line's fields are a dozen numbers —
        # but never wider than the view it shares the dialog with.
        self._designed_width = 1200
        self.resize(self._designed_width, 620)

        layout = QVBoxLayout(self)
        if help_text:
            layout.addWidget(_help_label(help_text))

        top = QHBoxLayout()
        seg_group = QButtonGroup(self)
        seg_group.setExclusive(True)
        self._seg = {}
        for mode, lbl in (("table", "Table view"), ("list", "List view")):
            b = QPushButton(lbl)
            b.setCheckable(True)
            b.clicked.connect(lambda _checked=False, m=mode: self._set_mode(m))
            seg_group.addButton(b)
            self._seg[mode] = b
            top.addWidget(b)
        top.addSpacing(24)
        # Actions on the whole list rather than on one row of it (the joints
        # editor's "Build network…"), right after the view buttons, so they sit just
        # above the line's properties in either view (Norm 1086a).
        for _text, _tip, _callback in (extra_buttons or []):
            b = QPushButton(_text)
            if _tip:
                b.setToolTip(_tip)
            b.clicked.connect(lambda _checked=False, cb=_callback: cb(self))
            top.addWidget(b)
        from PySide6.QtCore import QSettings
        s = QSettings("XSlope", "XSlope Studio")
        # Which engines this sheet's columns are split between. A sheet whose
        # every column belongs to ONE engine has nothing to toggle — the joints
        # sheet is FEM only, and a checkbox that must never be cleared (clearing
        # it empties the table) is not a control, it is a trap — so no bar is
        # built and the filter stands permanently at that one engine.
        self._usage_tags = [t for t in (usage_toggles or [])]
        self._toggles = {}
        if len(self._usage_tags) > 1:
            top.addWidget(QLabel("Show parameters for:"))
        for t in (self._usage_tags if len(self._usage_tags) > 1 else []):
            cb = QCheckBox(USAGE_TOGGLE_LABEL[t])
            cb.setChecked(bool(s.value(f"editor_toggles/{self._title}/{t}",
                                       True, type=bool)))
            cb.setStyleSheet(f"color:{USAGE_COLOR[t]}; font-weight:bold;")
            cb.toggled.connect(self._on_toggle)
            self._toggles[t] = cb
            top.addWidget(cb)
        # Removals that act on more than the selected row (the joints editor's
        # Remove set / Remove all). They go on BOTH views' own row-editing bars,
        # beside Add and Remove, because that is where a removal is looked for —
        # and both bars act on this dialog's rows, so the two views stay in step.
        self._row_actions = list(row_actions or [])
        top.addStretch(1)
        self._legend = _usage_legend(fields, self._enabled_usage())
        self._legend_fields = fields
        if self._legend:
            top.addWidget(self._legend)
        layout.addLayout(top)

        self._stack = QStackedWidget()
        self._table_holder = QWidget()
        self._table_lay = QVBoxLayout(self._table_holder)
        self._table_lay.setContentsMargins(0, 0, 0, 0)
        self._list_holder = QWidget()
        self._list_lay = QVBoxLayout(self._list_holder)
        self._list_lay.setContentsMargins(0, 0, 0, 0)
        self._stack.addWidget(self._table_holder)     # index 0
        self._stack.addWidget(self._list_holder)      # index 1
        layout.addWidget(self._stack, 1)

        _ok_cancel(self, layout)

        # Attached before the first _set_mode so _build_table can wire its
        # cell-tracking (mirrors MaterialsDialog).
        if self._field_help is not None:
            attach_help(self, self._field_help, self._help_key_for)

        last = _last_line_view(self._view_state)
        self._set_mode(last if last in ("table", "list") else "list")

        def _layout(width):
            if self._list_view is not None:
                m = layout.contentsMargins()
                # The form at the width its labels and fields need (a long
                # label such as Tend1's per-width unit), never under 380.
                form_w = max(380, self._list_view.form_pane.sizeHint().width())
                _split_rest(self._list_view.splitter, [200, form_w], width,
                            (m.left(), m.right()))

        self._geometry = _EditorGeometry(self, title, self._geometry_splitters)
        self._geometry.open(parent, (self.width(), self.height()), _layout)
        # Neither view takes width back from the size the dialog opened at.
        self._designed_width = max(self._designed_width, self.width())
        if self._history is not None:
            self._history.start()
            from .vertex_edit import install_undo_shortcuts
            install_undo_shortcuts(self, self._history)
            ve = self._ve.get(self._mode)
            if ve is not None:
                ve[1].item_changed()

    # --- vertex editing and undo -------------------------------------------
    def _attach_vertex_edit(self, mode, preview, view):
        """Give ``preview`` (the view ``mode``'s) the vertex tools over ``view()``'s
        rows. The table view is rebuilt on every switch to it, so its tools are
        made again each time, the old ones let go of the history first."""
        from .vertex_edit import VertexEditController
        spec = self._ve_spec
        old = self._ve.pop(mode, None)
        if old is not None:
            try:
                self._history.changed.disconnect(old[1]._sync_history_buttons)
            except (RuntimeError, TypeError):
                pass
        host = _RowsVertexHost(view, spec["ends"], lambda: self._history,
                               preview.schedule)
        ctrl = VertexEditController(
            preview, host, model=spec.get("model") or ((), ()),
            item_label=spec.get("item_label", "item"), history=self._history,
            draw_empty=True, kind=spec.get("kind", "segment"))
        self._ve[mode] = (host, ctrl)
        return host, ctrl

    def _active_ve(self):
        return self._ve.get(self._mode, (None, None))

    def _ve_click_used(self):
        _host, ctrl = self._active_ve()
        return ctrl is not None and (ctrl.drawing or ctrl.click_used())

    def _rows_changed(self):
        """An edit of the rows in either view: one step of the undo history."""
        if self._history is not None:
            self._history.record()
        _host, ctrl = self._active_ve()
        if ctrl is not None:
            ctrl.refresh_selection()

    def _typed(self):
        """A value typed or pasted in: the rows come from the table or form now, so
        a drawing in progress ends (Norm 1023a)."""
        _host, ctrl = self._active_ve()
        if ctrl is not None:
            ctrl.stop_drawing(select_none=False)

    def _added(self, index):
        """Add: the new item is drawn — two clicks place its ends — and Esc takes
        it away again."""
        host, ctrl = self._active_ve()
        if ctrl is None:
            return
        if self._mode == "table":
            self._table.select_row(index)
        ctrl.start_drawing(new=True)

    def _table_cell_changed(self, row, col, prev_row, _prev_col):
        host, ctrl = self._ve.get("table", (None, None))
        if host is None:
            return
        host.cell_selected(row, self._help_key_for_col(col))
        if row != prev_row:
            ctrl.item_changed()
        else:
            ctrl.refresh_selection()

    def _list_row_changed(self, _row):
        _host, ctrl = self._ve.get("list", (None, None))
        if ctrl is not None:
            ctrl.item_changed()

    def _capture(self):
        rows = self.result_rows()
        return (tuple(tuple(sorted(r.items())) for r in rows), self.selected_row())

    def _restore(self, data, sel, fallback=None):
        rows = [dict(r) for r in data]
        pick = sel if sel is not None and 0 <= sel < len(rows) else fallback
        self._rows = rows
        if self._mode == "table" and self._table is not None:
            self._table.replace_rows([dict(r) for r in rows])
            if pick is not None and 0 <= pick < len(rows):
                self._table.select_row(pick)
        elif self._list_view is not None:
            self._list_view.set_rows(rows, select=pick)
        _host, ctrl = self._active_ve()
        if ctrl is not None:
            ctrl.item_changed()
        self._sync_row_actions()

    def _geometry_splitters(self):
        out = {}
        if self._list_view is not None:
            out["list"] = self._list_view.splitter
        if self._table_split is not None:
            out["table"] = self._table_split
        return out

    # --- context-sensitive help ------------------------------------------
    def _help_key_for(self, widget):
        """The field key the focused ``widget`` belongs to, or None.

        Table view: derive the column from the focused cell (falling back to the
        current column) and map it to its field. List view: defer to the list
        view's own widget->key lookup (the widget-map pattern)."""
        if self._mode == "table" and self._table is not None:
            col = self._table.column_at(widget)
            return self._help_key_for_col(col)
        if self._mode == "list" and self._list_view is not None:
            return self._list_view.help_key_for_widget(widget)
        return None

    def _help_key_for_col(self, col):
        if col is None or col < 0 or col >= len(self._fields):
            return None
        return self._fields[col].key

    def _help_from_col(self, col):
        """Push the help for a table column into the strip (for currentCellChanged,
        which fires as arrow keys move the current cell without changing focus)."""
        strip = getattr(self, "_help_strip", None)
        if strip is not None:
            key = self._help_key_for_col(col)
            strip.set_help((self._field_help or {}).get(key, "") if key else "")

    # --- toggles ---------------------------------------------------------
    def _enabled_usage(self):
        """The engine tags whose columns are shown.

        With a toggle bar, whatever it says. With none — one engine, nothing to
        toggle — that engine, always: the filter still runs, and it still shows
        the universal columns and this sheet's own."""
        if not self._toggles:
            return set(self._usage_tags)
        return {t for t, cb in self._toggles.items() if cb.isChecked()}

    def _on_toggle(self):
        from PySide6.QtCore import QSettings
        s = QSettings("XSlope", "XSlope Studio")
        for t, cb in self._toggles.items():
            s.setValue(f"editor_toggles/{self._title}/{t}", cb.isChecked())
        self.show_ticked()

    def show_ticked(self):
        """Show the columns and fields the boxes say, without remembering them."""
        _set_usage_legend(self._legend, self._legend_fields, self._enabled_usage())
        if self._table is not None:
            self._table.apply_usage_filter(self._enabled_usage())
            if self._mode == "table":
                # Columns that were just shown belong on the dialog, not past its
                # right edge — so the width follows the filter (wider only).
                self._fit_table_width()
        if self._list_view is not None:
            self._list_view.apply_usage_filter(self._enabled_usage())

    # --- view switching --------------------------------------------------
    def _harvest(self):
        if self._mode == "table" and self._table is not None:
            self._rows = self._table.result_rows()
        elif self._mode == "list" and self._list_view is not None:
            self._rows = self._list_view.result_rows()

    def _schedule_table_preview(self, *_):
        if self._table_preview is not None:
            self._table_preview.schedule()

    def _on_table_preview_click(self, x, y, tol):
        if self._ve_click_used():
            return
        row = self._pick_resolve(x, y, tol, self._table.result_rows())
        if row is not None:
            self._table.select_row(row)
        host, ctrl = self._ve.get("table", (None, None))
        if host is not None:
            # A pick names the line, not one of its points.
            host.vertex_edit_select_row(None)
            ctrl.refresh_selection()

    def _on_table_change(self):
        self._schedule_table_preview()
        if self._ve_spec is not None:
            self._rows_changed()

    def _build_table(self):
        from .canvas import PreviewPane
        if self._table_split is not None:      # rebuild from the shared rows
            self._table_split.setParent(None)
            self._table_split.deleteLater()
        ve = self._ve_spec is not None
        self._table = _EditableTable(self._fields, self._rows, self._new_row,
                                     noun=self._noun,
                                     on_change=self._on_table_change,
                                     on_select=self._schedule_table_preview,
                                     unit_labels=self._unit_labels,
                                     preset_spec=self._preset_spec,
                                     dim_rule=self._dim_rule,
                                     dim_on_edit=self._dim_rule is not None,
                                     extra_actions=self._bound_row_actions(),
                                     on_typed=self._typed if ve else None,
                                     on_add=self._added if ve else None)
        self._table_preview = PreviewPane(
            lambda ax: self._preview_draw(ax, self._table.result_rows(),
                                          self._table.selected_row()),
            caption=self._preview_caption)
        self._table_preview.set_length_unit(_length_unit(self._unit_labels))
        self._table_preview.clicked.connect(self._on_table_preview_click)
        if ve:
            table = self._table
            self._attach_vertex_edit("table", self._table_preview, lambda: table)
            table.table.currentCellChanged.connect(self._table_cell_changed)
        # The preview sits BELOW the table: these editors carry a dozen or more
        # columns, and a side-by-side preview forced the dialog wider than a
        # screen (owner ruling 2026-08-14). The table keeps the height its rows
        # ask for; the preview absorbs the rest, so a taller dialog grows the
        # picture — the circles editor's stacked pattern.
        split = _GripSplitter(Qt.Vertical)
        split.addWidget(self._table)
        split.addWidget(self._table_preview)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        self._table_preview.setMinimumHeight(220)
        # Open with every row visible: the table's opening share is its own
        # measured hint, not a constant, so six rows show six rows.
        split.setSizes([self._table.sizeHint().height(), 400])
        self._table_split = split
        if getattr(self, "_geometry", None) is not None:
            self._geometry.restore_splitter("table", split)
        self._table_lay.addWidget(split)
        self._table.apply_usage_filter(self._enabled_usage())
        self._table_preview.refresh_now()
        # Track the current cell so the help strip follows keyboard navigation
        # across columns (focus stays on the table, so focusChanged won't fire).
        if getattr(self, "_help_strip", None) is not None:
            self._table.table.currentCellChanged.connect(
                lambda cr, cc, pr, pc: self._help_from_col(cc))

    def _ensure_list(self):
        if self._list_view is None:
            self._list_view = _LineListView(
                self._fields, self._rows, self._new_row, self._groups,
                self._item_label, self._preview_draw, self._pick_resolve,
                noun=self._noun,
                preview_caption=self._preview_caption, unit_labels=self._unit_labels,
                dynamic_spec=self._dynamic_spec, preset_spec=self._preset_spec,
                readout_spec=self._readout_spec, dim_rule=self._dim_rule,
                extra_actions=self._bound_row_actions(),
                **({"on_add": self._added, "on_change": self._rows_changed,
                    "on_typed": self._typed} if self._ve_spec is not None else {}))
            self._list_lay.addWidget(self._list_view)
            if self._ve_spec is not None:
                lv = self._list_view
                self._attach_vertex_edit("list", lv._preview, lambda: lv)
                lv.click_guard = self._ve_click_used
                lv.list.currentRowChanged.connect(self._list_row_changed)
            if getattr(self, "_geometry", None) is not None:
                self._geometry.restore_splitter("list", self._list_view.splitter)
            # A lazily built list view starts under whatever the toggle bar
            # already says — the same filter the table is showing.
            if getattr(self, "_toggles", None):
                self._on_toggle()
            elif getattr(self, "_usage_tags", None):
                # No bar to read: the sheet's one engine, which is every column
                # of it (see _enabled_usage).
                self._list_view.apply_usage_filter(self._enabled_usage())
        else:
            self._list_view.set_rows(self._rows)

    def _set_mode(self, mode):
        if mode not in ("table", "list"):
            return
        if mode == self._mode:
            self._seg[mode].setChecked(True)
            return
        self._harvest()                      # pull current edits into self._rows
        strip = getattr(self, "_help_strip", None)
        if strip is not None:
            strip.set_help("")               # drop the other view's stale help text
        if mode == "table":
            self._build_table()
            self._stack.setCurrentIndex(0)
            self._fit_table_width()
        else:
            self._ensure_list()
            self._stack.setCurrentIndex(1)
            if self.isVisible():
                _grow_dialog_to(self, self._designed_width)
        self._mode = mode
        self._seg[mode].setChecked(True)
        # The mode is what selected_row() reads, so the row actions are asked
        # again only once it is set.
        self._sync_row_actions()
        _set_last_line_view(self._view_state, mode)

    def _fit_table_width(self):
        """Take the dialog to the width the table view's fitted columns need.

        Bounded above by the width the list view was laid out for: the two views
        share one dialog, and a table that wanted more than that would be sizing the
        other view's form off the screen. Bounded below by nothing but the dialog's
        own controls — a table of a dozen number columns is a narrow dialog, and it
        should open as one.

        Only ever wider once the dialog is on screen: a switch back to the table is
        not a reason to take back width the user gave it."""
        if self._table is None:
            return
        _fit_dialog_to_columns(self, self._table, cap=self._designed_width,
                               grow_only=self.isVisible())

    def set_view_mode(self, mode):
        """Programmatic view switch (used by the round-trip guard)."""
        self._set_mode(mode)

    def selected_row(self):
        """The row index the active view has selected, or -1."""
        if self._mode == "table" and self._table is not None:
            row = self._table.selected_row()
        elif self._mode == "list" and self._list_view is not None:
            row = self._list_view.list.currentRow()
        else:
            return -1
        return row if row is not None and row >= 0 else -1

    def select_row(self, i):
        _select_in_view(self, i)

    def replace_rows(self, rows, select=None):
        """Rewrite the whole list — what an action that writes many rows at once
        does (the joints editor's network builder).

        The active view is rebuilt from the new rows and the other one rebuilds
        itself on the next switch, which is what it already does: both views bind
        to ``self._rows``, the single source of truth."""
        self._rows = [dict(r) for r in rows]
        if self._mode == "table":
            self._build_table()
            if select is not None:
                self._table.select_row(select)
        else:
            self._ensure_list()
            if select is not None and 0 <= select < self._list_view.list.count():
                self._list_view.list.setCurrentRow(select)
        self._sync_row_actions()
        if self._history is not None:
            self._history.record()

    def _bound_row_actions(self):
        """This dialog's row actions, bound to it, for a view's button bar.

        A view's bar knows nothing about what the buttons do: each action is
        handed over as a pair of no-argument callables closed over the DIALOG, so
        both views run the same one on the same rows (``result_rows`` harvests
        whichever view is showing) and a removal made in one is what the other
        opens on."""
        return [(text, tip,
                 (lambda cb=run: cb(self)),
                 None if applies is None else (lambda rule=applies: rule(self)))
                for text, tip, run, applies in self._row_actions]

    def _sync_row_actions(self):
        """Re-ask both views' row actions whether they apply to the selection."""
        for view in (self._table, self._list_view):
            if view is not None:
                view.sync_extra_actions()

    def result_rows(self):
        self._harvest()
        return self._rows


def _new_circle():
    # Blank, not 0: a center and a size nobody typed are no circle (a row with no
    # center is not saved; one with a center and no size is kept unsized, as the
    # sheet keeps it). Option starts at Depth, as the sheet's does.
    nan = float("nan")
    return {"Xo": nan, "Yo": nan, "Option": "Depth", "Depth": nan,
            "Xi": nan, "Yi": nan, "R": nan}


CIRCLES_HELP = {
    "Xo": "X-coordinate of the circle center.",
    "Yo": "Y-coordinate of the circle center.",
    "Option": "How the circle's size is defined — Depth, Radius, or Intercept; "
              "only the matching field below is used.",
    "Depth": "Elevation of the circle's lowest point (R = Yo − Depth). Option = Depth.",
    "Xi": "X-coordinate of a point the circle passes through. Option = Intercept.",
    "Yi": "Y-coordinate of a point the circle passes through. Option = Intercept.",
    "R": "Circle radius, specified directly. Option = Radius.",
}


SEARCH_WINDOW_HELP = {
    "entry_x_min": "X range the failure surface's crest-side (higher-ground) endpoint "
                   "must fall in. A trial surface breaking outside it is rejected.",
    "exit_x_min": "X range the toe-side (lower-ground) endpoint must fall in. A trial "
                  "surface daylighting outside it is rejected.",
    "center_box_x_min": "Rectangle the circle centers are confined to. The refining "
                        "grid stays inside it, so the search cannot walk out. Applies "
                        "only when all four cells are filled.",
    "center_box_y_min": "Rectangle the circle centers are confined to. The refining "
                        "grid stays inside it, so the search cannot walk out. Applies "
                        "only when all four cells are filled.",
    "max_tangent_depth": "The lowest ELEVATION the circle's bottom (its tangent point) "
                         "may reach. A deeper trial surface is rejected.",
    "min_slip_depth": "Minimum depth below the ground surface a surface must reach. "
                      "Rejects shallow surficial “skin” mechanisms, whose factor "
                      "of safety is depth-independent on a cohesionless face and would "
                      "otherwise win.",
}
# Each grid row of the group: (label, key or None, key or None). The four ranges pair
# their two ends on one row; the two single limits fill the min column alone.
_SEARCH_WINDOW_ROWS = (
    ("Entry x", "entry_x_min", "entry_x_max"),
    ("Exit x", "exit_x_min", "exit_x_max"),
    ("Center box x", "center_box_x_min", "center_box_x_max"),
    ("Center box y", "center_box_y_min", "center_box_y_max"),
    ("Max tangent depth", "max_tangent_depth", None),
    ("Min slip depth", "min_slip_depth", None),
)
#: The four ranges, as (low key, high key) — what has to be increasing, and what has
#: to be filled at both ends to apply at all.
_SEARCH_WINDOW_PAIRS = tuple((lo, hi) for _lbl, lo, hi in _SEARCH_WINDOW_ROWS
                             if hi is not None)


class _SearchWindowGroup(QGroupBox):
    """The circles sheet's optional search window (J8:K17), edited as a group.

    Ten independent limits confining an automated circular search, every one of them
    optional: a blank field is a limit that is not applied, and an all-blank group is
    the unconstrained search. That is exactly what the loader produces for a blank
    block — no ``search_window`` key at all — so :meth:`result_values` returns only
    the filled keys and an empty dict for a group nobody filled in, and the editor
    drops the key rather than storing ten Nones.

    Each field is an ``optfloat`` :class:`Field`, so a value shown rounded for reading
    is written back at full precision unless it was actually typed over."""

    CAPTION = ("Optional limits confining an automated circular search. A blank field "
               "is a limit that is not applied; a range applies only when BOTH of its "
               "ends are filled.")

    def __init__(self, window, unit_labels=None, parent=None):
        super().__init__("Search window", parent)
        self._stored = dict(window or {})
        self._on_change = None
        self._fields, self._edits = {}, {}
        outer = QVBoxLayout(self)
        outer.addWidget(_help_label(self.CAPTION))
        grid = QGridLayout()
        grid.addWidget(QLabel("min"), 0, 1)
        grid.addWidget(QLabel("max"), 0, 2)
        for r, (label, lo, hi) in enumerate(_SEARCH_WINDOW_ROWS, start=1):
            tip = SEARCH_WINDOW_HELP[lo]
            name = QLabel(_with_unit(label, Field(lo, label, unit="length"), unit_labels))
            name.setToolTip(tip)
            grid.addWidget(name, r, 0)
            for col, key in ((1, lo), (2, hi)):
                if key is None:
                    continue
                field = Field(key, label, "optfloat", unit="length", tooltip=tip)
                edit = QLineEdit(field.to_text(self._stored.get(key)))
                edit.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
                edit.setToolTip(tip)
                edit.textChanged.connect(self._changed)
                self._fields[key] = field
                self._edits[key] = edit
                grid.addWidget(edit, r, col)
        grid.setColumnStretch(3, 1)
        outer.addLayout(grid)

    def set_on_change(self, callback):
        """Call ``callback`` whenever a field is typed in — how the dialog's live
        preview follows the window being edited."""
        self._on_change = callback

    def _changed(self, _text=None):
        if self._on_change is not None:
            self._on_change()

    def result_values(self):
        """The window as the loader would produce it: only the filled keys, in sheet
        order, each a float."""
        out = {}
        for key in SEARCH_WINDOW_KEYS:
            field = self._fields[key]
            value = field.read_text(self._edits[key].text(), self._stored.get(key))
            if value is not None:
                out[key] = float(value)
        return out

    def validate(self):
        """The message to refuse OK with, or "" when the window is savable.

        A range that runs backwards leaves a search nowhere to look (preflight's
        surface.search_window_reversed) — so it is caught here, where the user can
        still see which pair they typed."""
        window = self.result_values()
        for lo, hi in _SEARCH_WINDOW_PAIRS:
            if lo in window and hi in window and window[lo] > window[hi]:
                return (f"The search window has {lo} = {window[lo]:g} greater than "
                        f"{hi} = {window[hi]:g}. Every range must be increasing "
                        f"(min ≤ max).")
        return ""


def _remove_all_circles(dlg):
    """"Remove all" in the Circles editor: every starting circle, asked for first,
    as the joints editor's is (Norm). One step of the editor's Undo, and nothing
    reaches the model until OK."""
    from PySide6.QtWidgets import QMessageBox
    rows = dlg.result_rows()
    if not rows:
        return
    n = len(rows)
    if QMessageBox.question(
            dlg, "Remove all circles",
            f"Remove all {n} starting circle{'' if n == 1 else 's'}?\n\n"
            f"Undo puts them back, and the Circles editor's Cancel discards the "
            f"removal.",
            QMessageBox.Yes | QMessageBox.Cancel,
            QMessageBox.Cancel) != QMessageBox.Yes:
        return
    dlg._editable.replace_rows([])
    if dlg._vertex_edit is not None:
        dlg._vertex_edit.item_changed()


def _remove_all_noncirc(dlg):
    """"Remove all" in the Non-circular editor: every point of the surface, asked
    for first, as the circles' and joints' are (Norm). One step of Undo; the
    surface is left with its one blank row, ready to draw or type into."""
    from PySide6.QtWidgets import QMessageBox
    rows = [r for r in dlg.result_rows()
            if _is_number(r.get("X")) and _is_number(r.get("Y"))]
    if not rows:
        return
    n = len(rows)
    if QMessageBox.question(
            dlg, "Remove all points",
            f"Remove all {n} point{'' if n == 1 else 's'} of the non-circular "
            f"surface?\n\nUndo puts them back, and the editor's Cancel discards the "
            f"removal.",
            QMessageBox.Yes | QMessageBox.Cancel,
            QMessageBox.Cancel) != QMessageBox.Yes:
        return
    dlg._editable.replace_rows([_new_ncpt()])
    if dlg._vertex_edit is not None:
        dlg._vertex_edit.item_changed()


def _circles_generate_spec(slope_data):
    """The Generate button's state and behaviour for the starting-circles editor.

    The generator is ``xslope.search.generate_starting_circles`` — the same function
    the Run LEM preflight offers as its ``generate_starting_circles`` remedy, so the
    button and the remedy cannot propose different circles. Whether it CAN run is
    settled before the dialog is drawn, from the model's own geometry: a section with
    no room for a circle to daylight leaves a dimmed button carrying that reason
    rather than a live one that fails when pressed."""
    from xslope.search import generate_starting_circles

    spec = {"label": "Generate starting circles…",
            "unit": "circle",
            # Each circle is its own trial surface, so adding to the ones already in
            # the table is a real thing to want: a generated set alongside a circle
            # the user typed is a wider search, not a contradiction.
            "append": True,
            "tooltip": "Derive a starting set from the slope's own geometry: for each "
                       "significant face, a circle through the toe and one at the base "
                       "of each layer, centered above the middle of the face at twice "
                       "the slope height."}
    probe = generate_starting_circles(slope_data, report=True)
    if not probe["circles"]:
        spec["available"] = False
        spec["reason"] = (f"No starting circle can be derived from this model: "
                          f"{probe['reason']}.")
        return spec
    spec["available"] = True

    def propose(parent):
        # Re-run against the model as it stands rather than reusing the probe above.
        result = generate_starting_circles(slope_data, report=True)
        if not result["circles"]:
            return [], "", result["reason"]
        rows = []
        for circle in result["circles"]:
            row = _new_circle()
            row.update(circle)
            # The generator names each circle's Option: Intercept through the toe
            # for a toe circle, Depth (the elevation of its lowest point) for the
            # others (Norm).
            row["Option"] = circle.get("Option", "Depth")
            rows.append(row)
        return rows, result["summary"], ""

    spec["propose"] = propose
    return spec


_CIRCLES_EDITOR_HEIGHT = []


def _circles_editor_height():
    """The height the Starting circles editor opens at: its content's, set by the
    column of the table, its buttons and the Search window. Line loads opens no
    shorter (Norm 1108a): its own content is a short table, which leaves its plot
    a strip. Measured once, on an empty model, and kept."""
    if not _CIRCLES_EDITOR_HEIGHT:
        from .document import new_slope_data
        dlg = CirclesEditor().build(new_slope_data(), None)
        try:
            dlg.ensurePolished()
            if dlg.layout() is not None:
                dlg.layout().activate()
            _CIRCLES_EDITOR_HEIGHT.append(max(dlg.sizeHint().height(),
                                              dlg.minimumSizeHint().height()))
        finally:
            dlg.deleteLater()
    return _CIRCLES_EDITOR_HEIGHT[0]


class CirclesEditor(CategoryEditor):
    label = "Circles"
    # Mirror the 'circles' worksheet: Xo, Yo, Option, Depth, Xi, Yi, R.
    FIELDS = [
        _coord_field("Xo"), _coord_field("Yo"),
        # A blank Option, or a word that is none of the three, is a circle the loader
        # keeps with no size (surface.circle_size_missing refuses the runs that read
        # it). Shown as it is and saved as it was unless an Option is picked
        # (Field.as_typed); it grays nothing, as the sheet grays nothing for it.
        Field("Option", "Option", "choice", choices=["Depth", "Radius", "Intercept"],
              as_typed=True, blank_text="blank"),
        # The size cells read blank as blank (NaN), as the sheet does: a cleared
        # size is a circle with no size (kept, and named by the model checks), not
        # a size of 0. They do not make a row a circle; its center does.
        Field("Depth", "Depth", blank=float("nan")),
        Field("Xi", "Xi", blank=float("nan")), Field("Yi", "Yi", blank=float("nan")),
        Field("R", "R", blank=float("nan")),
    ]

    # The size fields each Option leaves unread, as the circles sheet grays them:
    # Depth reads Depth, Radius reads R, Intercept reads Xi and Yi. The fields it
    # does not read are derived on OK (apply) or ignored, so they gray, values kept.
    _OPTION_DIM = {"depth": frozenset(("Xi", "Yi", "R")),
                   "radius": frozenset(("Depth", "Xi", "Yi")),
                   "intercept": frozenset(("Depth", "R"))}

    @classmethod
    def dim_keys(cls, row):
        """Field keys to gray for a circle row: the size fields its Option does not
        read. Case-blind; an Option that is none of the three grays nothing."""
        opt = str(row.get("Option", "") or "").strip().lower()
        return cls._OPTION_DIM.get(opt, frozenset())

    # The size cells a circle whose Option names no size keeps as entered (the
    # loader's 'size_cells'), in the table's own columns.
    _SIZE_CELLS = ("Depth", "Xi", "Yi", "R")

    @classmethod
    def _shown_row(cls, c):
        """A model circle as its table row. An unsized circle (its Option blank or
        unknown, or the cell its Option names blank) carries its typed size cells
        apart from its undefined R and Depth; the row shows those cells, so what
        was typed is what the table shows, and a cell nobody typed in shows blank
        rather than a 0 nobody entered."""
        cells = c.get("size_cells") if isinstance(c.get("size_cells"), dict) else None
        opt = str(c.get("Option", "Depth") or "").strip().lower()
        if cells is None and opt in ("depth", "radius", "intercept"):
            return c
        cells = cells or {}
        row = dict(c)
        row.update({k: cells.get(k, c.get(k, float("nan"))) for k in cls._SIZE_CELLS})
        return row

    def build(self, slope_data, parent, select=None):
        style = _doc_style(parent)
        window = _SearchWindowGroup(slope_data.get("search_window"),
                                    _unit_labels_for(slope_data))

        def preview(ax, rows, selected):
            _draw_circles_preview(ax, rows, selected, slope_data, style,
                                  window=window.result_values())

        dlg = TableEditorDialog(
            "Circles", self.FIELDS,
            [self._shown_row(c) for c in slope_data.get("circles", [])],
            _new_circle, parent, noun="circle", fit_height=True,
            row_actions=[("Remove all", "Remove every starting circle. Undo puts "
                          "them back; nothing is committed until OK.",
                          _remove_all_circles, None)],
            help_text="Each row is one starting circle. Click a field to see what it "
                      "means in the help line at the bottom.",
            preview_draw=preview,
            preview_caption="Click a circle's slip surface to select it. Drag its center (+), "
                            "or press the arrow keys to nudge it one grid step. Search-window "
                            "limits show as bars on the ground and a dashed box.",
            pick_resolve=lambda x, y, tol, rows: _pick_circles(rows, x, y, tol, slope_data),
            field_help=CIRCLES_HELP,
            length_unit=_length_unit(_unit_labels_for(slope_data)),
            generate=_circles_generate_spec(slope_data),
            dim_rule=self.dim_keys,
            # The table, its buttons and the search window in a column, the section
            # beside them at the dialog's full height, room for the centers above
            # the slope (Norm 1039a). The column is as wide as the seven columns.
            side_column=True,
            # The search window limits where a SEARCH may run, so it belongs to the
            # circle table as a whole rather than to any one starting circle.
            extra_widget=window,
            # Drawn in the preview: a point it passes through, then its center
            # (Norm's sketch; the Option from the first click, Norm 1025).
            vertex_edit={"kind": "circle", "host": _CircleVertexHost,
                         "ends": [("Xi", "Yi"), ("Xo", "Yo")], "item_label": "circle",
                         "model": _section_snap_model(slope_data),
                         "circle_arc": lambda xo, yo, r: _circle_arc(
                             slope_data, xo, yo, r, yo - r),
                         "circle_floor": _section_bottom(slope_data)})
        dlg.select_row(select)    # the item a canvas double-click picked
        return dlg

    def apply(self, slope_data, dlg):
        # A row with no center (added and left blank, or half typed) is no circle.
        rows = _point_rows(dlg.result_rows(), self.FIELDS)
        for c in rows:
            # The size cells as typed, before the sizing below writes Depth or R.
            typed = {k: c.get(k) for k in self._SIZE_CELLS}
            opt = str(c.get("Option", "Depth") or "").strip().lower()
            if opt == "radius":
                c["Depth"] = c["Yo"] - c["R"]
            elif opt == "intercept":
                c["R"] = ((c["Xi"] - c["Xo"]) ** 2 + (c["Yi"] - c["Yo"]) ** 2) ** 0.5
                c["Depth"] = c["Yo"] - c["R"]
            elif opt == "depth":
                c["R"] = c["Yo"] - c["Depth"]
            sized = (opt in ("radius", "intercept", "depth")
                     and not math.isnan(_cell_number(c.get("R")))
                     and not math.isnan(_cell_number(c.get("Depth"))))
            if sized:
                c.pop("size_cells", None)            # sized now, from the cell named
                # A blank intercept cell is one the loader leaves out of a sized
                # circle: drop it, so OK on an untouched circle changes nothing.
                for k in ("Xi", "Yi"):
                    if math.isnan(_cell_number(c.get(k))):
                        c.pop(k, None)
            else:
                # Unsized — a blank or unrecognized Option, or the cell a picked
                # Option names left blank — as the loader reads it: R and Depth
                # undefined. The Option stays as it is, and what was typed into the
                # size cells is kept as entered, under 'size_cells', as the loader
                # keeps it, so it is saved back and is there when the cell is filled
                # or an Option picked; the model Studio leaves is the one the saved
                # file reopens as.
                c["size_cells"] = {k: _cell_number(typed.get(k)) for k in self._SIZE_CELLS}
                c.pop("Xi", None)
                c.pop("Yi", None)
                c["R"] = c["Depth"] = float("nan")
        slope_data["circles"] = rows
        slope_data["circular"] = len(rows) > 0
        # Only the filled limits are stored, and a window nobody filled in leaves no
        # key behind at all — the state the loader produces for a blank J8:K17 block,
        # so an untouched model round-trips through this editor unchanged.
        window = dlg.extra.result_values()
        if window:
            slope_data["search_window"] = window
        else:
            slope_data.pop("search_window", None)





def _new_ncpt():
    # A new row's point is blank, not (0, 0): a row added to type into is not a
    # point until it is typed (see _new_vertex).
    return {"X": float("nan"), "Y": float("nan"), "Movement": "Free"}


NONCIRC_HELP = {
    "X": "X-coordinate of a point on the failure surface, listed left→right.",
    "Y": "Y-coordinate of a point on the failure surface.",
    "Movement": "Movement constraint used by the automated search — Free "
               "(unrestricted), Horiz (horizontal only), or Fixed (does not move). An "
               "end point under Free or Horiz slides along the ground surface. Blank: "
               "Free.",
}


class WeakZoneDialog(QDialog):
    """Choose the material zone a generated non-circular surface should track.

    One dialog for two situations, which is the point of it. When no zone is
    clearly the weakest the generator has nothing to pre-select and this is how the
    question gets asked; when one *is*, this is how the user overrides it. The list
    is identical either way — every zone with its material colour, its computed
    mobilizable strength and its extent — so there is one thing to learn and one
    thing to build. Only the pre-selection and the wording above the list differ.
    """

    def __init__(self, zones, parent=None, headline="", preselect=0):
        super().__init__(parent)
        self.setWindowTitle("Choose the weak zone")
        self.resize(680, 340)
        layout = QVBoxLayout(self)
        layout.addWidget(_help_label(
            headline or "Choose the material zone the starting surface should track. "
                        "Strength is the shear strength each zone can mobilize at the "
                        "stress it actually carries, which is what makes zones of "
                        "different material models comparable."))

        self.table = QTableWidget(len(zones), 4, self)
        self.table.setHorizontalHeaderLabels(
            ["Zone", "Strength model", "Mobilizable strength", "Extent"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.setSelectionMode(QTableWidget.SingleSelection)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(0, QHeaderView.Stretch)
        for col in (1, 2, 3):
            head.setSectionResizeMode(col, QHeaderView.ResizeToContents)

        self._indices = []
        for row, zone in enumerate(zones):
            self._indices.append(zone.index)
            name = QTableWidgetItem(zone.name)
            name.setIcon(_material_swatch(zone.mat_id))
            self.table.setItem(row, 0, name)
            self.table.setItem(row, 1, QTableWidgetItem(str(zone.option or "mc")))
            self.table.setItem(row, 2, QTableWidgetItem(f"{zone.tau:.4g}"))
            self.table.setItem(row, 3, QTableWidgetItem(
                f"x {zone.x_range[0]:g} to {zone.x_range[1]:g}, "
                f"y {zone.y_range[0]:g} to {zone.y_range[1]:g}"))
        if zones:
            self.table.selectRow(max(0, min(preselect, len(zones) - 1)))
        layout.addWidget(self.table, 1)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.table.doubleClicked.connect(self.accept)

    def chosen_zone(self):
        """The polygon index of the chosen zone."""
        row = self.table.currentRow()
        return self._indices[row if row >= 0 else 0]


def _noncirc_generate_spec(slope_data):
    """The Generate button's state and behaviour for the non-circular editor.

    Computed before anything is drawn, so a model the generator cannot serve
    produces a dimmed button carrying the reason rather than a live one that
    fails when pressed."""
    from xslope.generators import generate_noncircular_surface, rank_weak_zones

    zones = rank_weak_zones(slope_data)
    spec = {"label": "Generate from the weak zone…",
            "tooltip": "Build a starting surface that tracks the base of the "
                       "weakest material zone and ramps up to the ground at each "
                       "end — the shape a circular search cannot find."}
    if not zones:
        spec["available"] = False
        spec["reason"] = ("This model defines no material zones, so there is no "
                          "weak layer for a surface to track. Add the geometry on "
                          "the profile or polygon sheet first.")
        return spec
    if len(zones) == 1:
        spec["available"] = False
        spec["reason"] = (
            f"This model has one material zone ('{zones[0].name}'), so it has no "
            f"weak layer for a surface to track. A non-circular surface is for a "
            f"slope whose mechanism follows a weak zone; with one material the "
            f"mechanism follows the slope's own geometry, which is what a circular "
            f"search finds.")
        return spec
    spec["available"] = True

    def propose(parent):
        result = generate_noncircular_surface(slope_data, report=True)
        if result["surface"]:
            return result["surface"], result["summary"], ""
        if not result["candidates"] or len(result["candidates"]) < 2:
            return [], "", result["reason"]
        dlg = WeakZoneDialog(result["candidates"], parent,
                             headline=result["reason"] + ".")
        if not dlg.exec():
            return [], "", ""
        chosen = generate_noncircular_surface(slope_data, zone=dlg.chosen_zone(),
                                              report=True)
        if not chosen["surface"]:
            return [], "", chosen["reason"]
        return chosen["surface"], chosen["summary"], ""

    spec["propose"] = propose
    return spec


class NonCircEditor(CategoryEditor):
    label = "Non-circular surface"
    # Movement is shown as the search reads it and saved as it was unless changed
    # (Field.as_typed): a blank stays blank, its placeholder saying what the search
    # does with that point, and a word that is none of the three stays as typed for
    # the model checks to name, rather than turning into Free on OK.
    FIELDS = [_coord_field("X"), _coord_field("Y"),
              Field("Movement", "Movement", "choice", choices=["Free", "Horiz", "Fixed"],
                    as_typed=True, blank_text=_noncirc_blank_text)]

    def build(self, slope_data, parent):
        style = _doc_style(parent)

        def preview(ax, rows, selected):
            _draw_noncirc_preview(ax, rows, selected, slope_data, style)

        return TableEditorDialog(
            "Non-circular surface", self.FIELDS, slope_data.get("non_circ", []), _new_ncpt, parent,
            noun="point",
            row_actions=[("Remove all", "Remove every point of the surface. Undo puts "
                          "them back; nothing is committed until OK.",
                          _remove_all_noncirc, None)],
            help_text="Points ordered left→right. A blank Movement is Free; the first "
                      "and last points slide along the ground surface, and Fixed pins "
                      "a point.",
            preview_draw=preview,
            preview_caption="Point marks show each point's Movement: ○ Free, ◇ Horiz-only, "
                            "□ Fixed, × not a Movement. Click a point to select it. Drag it, "
                            "or press the arrow keys to nudge it one grid step. Click or drag "
                            "the + on the surface to add a point; Delete removes the selected "
                            f"point; {_EXTEND_CLICK} past an end extends the surface.",
            pick_resolve=lambda x, y, tol, rows: _pick_noncirc(rows, x, y, tol),
            field_help=NONCIRC_HELP,
            length_unit=_length_unit(_unit_labels_for(slope_data)),
            generate=_noncirc_generate_spec(slope_data),
            # The search reads the surface left to right (a right-to-left list is
            # reversed: search.noncirc_left_to_right) and moves each point only
            # between its neighbors' x, so a point is held there. A new point gets
            # its Movement written in when it is made, however it is added (Norm
            # 1067b): Free, ends and between alike (Norm: Free is the default).
            vertex_edit={"note": lambda pts: _noncirc_slip_note(slope_data, pts),
                         "keys": ("X", "Y"), "order": "monotone",
                         "new_values": {"Movement": "Free"},
                         "item_label": "surface",
                         "model": _section_snap_model(slope_data)})

    def apply(self, slope_data, dlg):
        # A row left blank is no point (see _new_ncpt), so it is not saved.
        slope_data["non_circ"] = [r for r in dlg.result_rows()
                                  if _xy(r, "X", "Y") is not None]


def _new_pt():
    return {"x": 0.0, "y": 0.0}



PIEZO_HELP = {
    "x": "X-coordinate of a point on this piezometric line, listed left→right.",
    "y": "Y-coordinate (elevation) of a point on this piezometric line.",
}

#: Each line's Type, the piezo sheet's Type cell (B3 for line 1, E3 for line 2):
#: what the line represents, and so how the pore pressure under it is computed.
PIEZO_TYPES = [("piezo (u = γw·Δz)", False), ("phreatic (u = γw·Δz·cos²θ)", True)]
PIEZO_TYPE_HELP = ("What this line represents, which sets the pore pressure under it. "
                   "piezo (the default): a piezometric line, and u is the full static "
                   "head, γw times the depth Δz below the line. phreatic: the water table "
                   "in a slope with seepage along it, and the static head is reduced by "
                   "cos²θ, with θ the slope of the line directly above the point. The "
                   "piezo sheet's Type cell.")


class PiezoEditor(CategoryEditor):
    label = "Piezometric lines"
    FIELDS = [_coord_field("x"), _coord_field("y")]

    def _rows(self, slope_data, key):
        return [{"x": x, "y": y} for (x, y) in (slope_data.get(key) or [])]

    def build(self, slope_data, parent):
        style = _doc_style(parent)

        def preview(ax, rows_per_tab, active_tab):
            _draw_piezo_preview(ax, rows_per_tab, active_tab, slope_data, style)

        return TabbedTableEditorDialog(
            "Piezometric lines",
            [("Line 1", self.FIELDS, self._rows(slope_data, "piezo_line"), _new_vertex),
             ("Line 2 (rapid drawdown)", self.FIELDS, self._rows(slope_data, "piezo_line2"),
              _new_vertex)],
            parent,
            help_text="Points ordered left→right. Line 2 is only used for rapid-drawdown "
                      "analysis (the drawdown / second water table).",
            preview_draw=preview,
            preview_caption="Click a line to switch to its tab. Click a point to select it. "
                            "Drag it, or press the arrow keys to nudge it one grid step. "
                            "Click or drag the + on the active line to add a point; Delete "
                            f"removes the selected point; {_EXTEND_CLICK} past an end extends the line.",
            pick_resolve=lambda x, y, tol, rpt: _pick_piezo(rpt, x, y, tol),
            field_help=PIEZO_HELP,
            length_unit=_length_unit(_unit_labels_for(slope_data)),
            tab_props=[{"label": "Type", "items": PIEZO_TYPES,
                        "value": bool(slope_data.get(key)), "help": PIEZO_TYPE_HELP}
                       for key in ("piezo_phreatic", "piezo_phreatic2")],
            # The active tab's line is edited in the preview; both lines are the
            # dialog's own, and a line must run in one x direction (the model
            # checks' order.piezo_nonmonotonic), so a point is held between its
            # neighbors' x.
            vertex_edit={"keys": ("x", "y"), "order": "monotone",
                         "item_label": "line",
                         "model": _section_snap_model(slope_data)})

    def apply(self, slope_data, dlg):
        slope_data["piezo_line"] = _finite_coords(
            (r["x"], r["y"]) for r in dlg.result_rows(0))
        slope_data["piezo_line2"] = _finite_coords(
            (r["x"], r["y"]) for r in dlg.result_rows(1))
        slope_data["piezo_phreatic"] = bool(dlg.tab_prop(0))
        slope_data["piezo_phreatic2"] = bool(dlg.tab_prop(1))


# --- distributed loads (two sets; each a list of point blocks) -------------- #
DLOAD_FIELDS = [_coord_field("X"), _coord_field("Y"),
                Field("Normal", "Normal", unit="stress")]


def _new_dload_pt():
    # The point blank, not (0, 0); the stress starts at 0 (a value, the sheet's
    # own blank stress).
    return {"X": float("nan"), "Y": float("nan"), "Normal": 0.0}


def _apply_set_selection(widgets, tabs, select):
    """Activate the tab and list row encoded in ``select = (set_idx, row)`` — shared
    by the dload and seep-BC editors (both two-set tabbed master/detail dialogs), so
    a canvas double-click jumps straight to the picked item. No-op for other
    `select` shapes (e.g. None, or a plain index)."""
    if not (isinstance(select, tuple) and len(select) == 2):
        return
    s, row = select
    if s not in (0, 1):
        return
    tabs.setCurrentIndex(s)
    w = widgets[s]
    if row is not None and 0 <= row < w.list.count():
        w.list.setCurrentRow(row)


DLOADS_HELP = {
    "X": "X-coordinate of a point on the load's distribution line, listed left→right.",
    "Y": "Y-coordinate of a point on the load's distribution line.",
    "Normal": "Stress (force per unit area) at this point, applied in the load's "
              "Direction.",
    "dir": ("Which way this load pushes. Normal (blank in the file, and every load "
            "before template v21) applies it perpendicular to its own line — a "
            "pressure. Vertical applies it straight down whatever the line's slope, "
            "which is what a dead-weight surcharge does; on an inclined crest the two "
            "differ by a horizontal thrust the surcharge never has."),
}

# v21 distributed-load Direction: the template's two words, the wording the run
# dialogs use, and 'normal' first so it is the default a new load takes.
DLOAD_DIR_SPEC = {
    "label": "Direction:",
    "items": [("Normal (perpendicular to the line)", "normal"),
              ("Vertical (gravity surcharge)", "vertical")],
    "help_key": "dir",
}


class DloadsEditor(CategoryEditor):
    label = "Distributed loads"

    def build(self, slope_data, parent, select=None):
        dlg = QDialog(parent)
        dlg.setWindowTitle("Distributed loads")
        dlg.resize(640, 520)
        dlg._preview = None            # so the on_change closure is safe pre-build
        style = _doc_style(parent)
        layout = QVBoxLayout(dlg)
        layout.addWidget(_help_label(
            "Each load is a left→right series of points (≥2) plus a Direction — normal "
            "(a pressure perpendicular to its own line) or vertical (a gravity "
            "surcharge). Select a load to edit it. Set 2 is the second rapid-drawdown "
            "stage."))

        def schedule():
            if dlg._preview is not None:
                dlg._preview.schedule()

        tabs = QTabWidget()
        _ul = _unit_labels_for(slope_data)
        w1 = _BlockListWidget(slope_data.get("dloads"), DLOAD_FIELDS, _new_dload_pt,
                              "Load", on_change=schedule, unit_labels=_ul,
                              prop_spec=DLOAD_DIR_SPEC,
                              values=slope_data.get("dload_dirs"))
        w2 = _BlockListWidget(slope_data.get("dloads2"), DLOAD_FIELDS, _new_dload_pt,
                              "Load", on_change=schedule, unit_labels=_ul,
                              prop_spec=DLOAD_DIR_SPEC,
                              values=slope_data.get("dload2_dirs"))
        tabs.addTab(w1, "Set 1")
        tabs.addTab(w2, "Set 2 (rapid drawdown)")
        tabs.currentChanged.connect(lambda *_: schedule())

        def preview(ax):
            active = tabs.currentIndex()
            w = (w1, w2)[active] if active in (0, 1) else w1
            _draw_dloads_preview(ax, w1.pending_blocks(), w2.pending_blocks(),
                                 active, w.selected_block(), slope_data, style,
                                 set_dirs=(w1.pending_values(), w2.pending_values()))

        from .canvas import PreviewPane
        dlg._preview = PreviewPane(
            preview,
            caption="Set 1 and set 2 loads are drawn in their own colors. Click a load "
                    "to select it; its tab opens if it is in the other set. Drag an end "
                    "to slide it along the ground.")
        dlg._preview.set_length_unit(_length_unit(_unit_labels_for(slope_data)))

        # The vertex tools: a load is drawn by clicking along the ground surface,
        # which adds the surface's corners between clicks; one undo history for
        # the dialog, both sets.
        from .vertex_edit import EditHistory, VertexEditController, install_undo_shortcuts

        def active_set():
            i = tabs.currentIndex()
            return (w1, w2)[i] if i in (0, 1) else w1

        def capture():
            return ((w1.history_state(), w2.history_state()),
                    (tabs.currentIndex(), w1.history_selection(), w2.history_selection()))

        def restore(data, sel, fallback=None):
            for k, (w, state) in enumerate(zip((w1, w2), data)):
                pick = sel[k + 1]
                if fallback is not None and (len(state) != len(w._blocks)
                                             or not (0 <= pick[0] < len(state))):
                    pick = fallback[k + 1]
                w.restore_state(state, pick)
            if 0 <= sel[0] < tabs.count():
                tabs.setCurrentIndex(sel[0])

        history = EditHistory(capture, restore, dlg)
        ground = _ground_coords(slope_data)
        ve = VertexEditController(
            dlg._preview, _ActiveHost(active_set), model=_dload_snap_model(slope_data),
            item_label="load", history=history, draw_empty=True, kind="path",
            along=(lambda: ground) if len(ground) >= 2 else None,
            along_label="ground surface")
        dlg._vertex_edit = ve

        def edited():
            schedule()
            history.record()
            ve.refresh_selection()

        for w in (w1, w2):
            w._on_change = edited
            w._history = history
            w._ve = ve
            w._on_added = lambda: ve.start_drawing(new=True)
            w._fill_inserted = _dload_fill_inserted
            w.wire_vertex_edit()
        tabs.currentChanged.connect(lambda *_: ve.item_changed())

        def on_pick(x, y, tol):
            if ve.drawing or ve.click_used():
                return                  # the click placed a point of the load drawn
            hit = _pick_dloads((w1.pending_blocks(), w2.pending_blocks()), x, y, tol)
            if hit is None:
                w = active_set()
                if w.table is not None:
                    w.table.clear_row()
                return
            si, bi = hit
            tabs.setCurrentIndex(si)                 # -> the block's set becomes active
            w = (w1, w2)[si]
            if 0 <= bi < w.list.count():
                w.list.setCurrentRow(bi)
            if w.table is not None:
                pts = [(r.get("X"), r.get("Y")) for r in w.table.result_rows()]
                k = _nearest_point_row(pts, x, y, tol)
                if k is not None:
                    w.table.select_row(k)

        dlg._preview.clicked.connect(on_pick)
        split = QSplitter(Qt.Horizontal)
        split.addWidget(tabs)
        split.addWidget(dlg._preview)
        # The load lists keep their width and the preview takes the rest.
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        layout.addWidget(split, 1)
        _ok_cancel(dlg, layout)

        def _help_key_for(widget):
            active = tabs.currentIndex()
            w = (w1, w2)[active] if active in (0, 1) else w1
            return w.help_key_for_widget(widget)

        strip = attach_help(dlg, DLOADS_HELP, _help_key_for)
        for w in (w1, w2):
            w._help_strip = strip
            w._field_help = DLOADS_HELP
            w._wire_help()          # the block table built during __init__ needs it too

        dlg._sets = (w1, w2)
        _apply_set_selection((w1, w2), tabs, select)
        dlg.resize(1160, 560)

        def _layout(width):
            m = layout.contentsMargins()
            _split_rest(split, [560], width, (m.left(), m.right()))

        dlg._geometry = _EditorGeometry(dlg, dlg.windowTitle(), lambda: {"main": split})
        dlg._geometry.open(parent, (dlg.width(), dlg.height()), _layout)
        dlg._preview.refresh_now()
        history.start()
        install_undo_shortcuts(dlg, history)
        dlg._history = history
        ve.item_changed()               # an empty load opens drawing
        return dlg

    def apply(self, slope_data, dlg):
        # Blocks and directions are written together, from the same records and in
        # the same order. Writing the blocks alone (which is what this did before the
        # Direction column existed) left dload_dirs at its pre-edit length and
        # positions, so deleting or reordering a load silently moved every later
        # direction onto the wrong load.
        w1, w2 = dlg._sets
        slope_data["dloads"] = w1.result_blocks()
        slope_data["dload_dirs"] = w1.result_values()
        slope_data["dloads2"] = w2.result_blocks()
        slope_data["dload2_dirs"] = w2.result_values()


# --- seep BC (two sets; each: a list of specified-head BCs + an exit face) --- #
XY_FIELDS = [_coord_field("x"), _coord_field("y")]


def _bc_blank(stored):
    """What a seepage boundary's emptied value field saves: blank. A value that was
    already blank keeps the form it came in (None from the loader, NaN from a
    script); anything else becomes None, which the writer saves as an empty cell.
    Never 0 — a head of 0 is a real head, and a blank one is a value not yet
    entered, which the model checks name (seep.bc_value_missing)."""
    return stored if _is_blank_value(stored) else None


def _bc_value_label(v):
    """A boundary's value as its list row names it: the number, a series name, or
    'blank' for a value not yet entered."""
    return _display_number(v) if not _is_blank_value(v) else "blank"


# A boundary's type, as the seep bc sheet's type cell names it, and the order the
# sheet is written in: heads and reservoirs, then fluxes, then exit faces.
_SEEP_BC_GROUP = {"head": 0, "reservoir": 0, "flux": 1, "exit face": 2}
_SEEP_BC_NAME = {"head": "Head", "reservoir": "Reservoir", "flux": "Flux",
                 "exit face": "Exit face"}
_SEEP_BC_TYPE_TIPS = {
    "head": "held at the value or series at every node, at all times",
    "reservoir": "a free-water level: draw the full face the water can reach; nodes "
                 "are held while submerged, no-flow until the water reaches them, and "
                 "seepage faces once it falls back below them",
    "flux": "a normal Darcy velocity across the boundary, positive into the model",
    "exit face": "where water may leave at atmospheric pressure; no value. Optional, "
                 "and a set may have several; one may be a single point",
}


class _SeepBcSetWidget(QWidget):
    """One seepage boundary set as a single list, as the seep bc sheet is: each
    boundary is a head, a reservoir, a flux or an exit face, chosen by its **Type**,
    with a value (none for an exit face) and its points. **Add boundary** and
    **Remove boundary** are the only list buttons; a set holds as many boundaries as
    the sheet has tables.

    The list is kept in the order the sheet is written in: heads and reservoirs, then
    fluxes, then exit faces. A boundary whose Type changes moves to its group, so a
    row's place is its table's place once saved, and picking.py's (set, row) index
    for a canvas double-click stays right.

    With ``slope_data`` the right side is a live section preview (the shared
    ``PreviewPane``) with the selected boundary emphasized; a click on a boundary in
    it selects the corresponding list row. The value/points column keeps a fixed
    narrow width — the points table is only x/y — and the preview absorbs the rest."""

    def __init__(self, bc, parent=None, unit_labels=None, constant_only=False,
                 slope_data=None, style=None, set_no=1, history=None, outline=None,
                 snap_model=None):
        # history: the owning dialog's EditHistory, which gives the preview the
        #   vertex tools (studio/vertex_edit.py): a boundary is drawn by clicking
        #   along ``outline`` (the model's outline, a ring of (x, y)), which adds
        #   the outline's corners between clicks. snap_model: what else a point
        #   snaps to (the section the preview draws).
        super().__init__(parent)
        self._history = history
        self._ve = None
        from xslope.fileio import _SEEP_BC_TABLES
        bc = bc or {}
        self._unit_labels = unit_labels
        self._max = _SEEP_BC_TABLES
        # Set 2 is the constant-steady rapid-drawdown boundary set: it can carry
        # neither a reservoir (level-history, time-varying) type nor a time-series
        # value (preflight refuses both before a run — there is one transient
        # timeline and it belongs to set 1). Its Type list has no reservoir, and a
        # non-numeric value entered here is coerced to 0.
        self._constant_only = bool(constant_only)
        # The seep bc sheet's dropdown, in its order.
        self._types = (["head", "flux", "exit face"] if self._constant_only
                       else ["head", "flux", "reservoir", "exit face"])
        self._bcs = []
        for h in bc.get("specified_heads") or []:
            kind = str(h.get("kind", "head")).strip().lower()
            self._bcs.append({
                "type": ("reservoir" if kind == "reservoir" and not self._constant_only
                         else "head"),
                "value": h.get("head", 0.0),
                "coords": [tuple(c) for c in h.get("coords", [])]})
        for f in bc.get("specified_fluxes") or []:
            self._bcs.append({"type": "flux", "value": f.get("flux", 0.0),
                              "coords": [tuple(c) for c in f.get("coords", [])]})
        for face in exit_faces(bc):
            self._bcs.append({"type": "exit face", "value": None, "coords": list(face)})
        self._cur = -1
        self.table = None
        self._empty = None               # the grayed table shown with no boundary
        # Context-sensitive help: set by the owning dialog AFTER construction (it
        # needs the dialog's layout/button box built first — see attach_help), then
        # applied retroactively via _wire_help() to whichever table exists then and
        # to every one built afterward (_load rebuilds the table per selection).
        self._help_strip = None
        self._field_help = None

        left_pane = QWidget()
        left = QVBoxLayout(left_pane)
        left.setContentsMargins(0, 0, 0, 0)
        self.list = QListWidget()
        self.list.currentRowChanged.connect(self._on_select)
        _delete_key_removes(self.list, lambda: self._remove_boundary())
        left.addWidget(self.list)
        lb = QHBoxLayout()
        self._b_add = QPushButton("Add boundary")
        self._b_add.clicked.connect(self._add_boundary)
        b_rem = QPushButton("Remove boundary")
        b_rem.clicked.connect(self._remove_boundary)
        _same_width(self._b_add, b_rem)
        lb.addWidget(self._b_add)
        lb.addWidget(b_rem)
        lb.addStretch(1)                 # left-aligned at their own width (1043a)
        left.addLayout(lb)

        # Head is a length; specified flux is a Darcy velocity (length/time), i.e. the
        # same dimension as k. Append the declared unit to the value label; undeclared
        # leaves the exact "Head value:" / "Flux value:" strings.
        self._head_text = "Head value:"
        self._flux_text = "Flux value:"
        if unit_labels:
            if unit_labels.get("length"):
                self._head_text = f"Head value ({unit_labels['length']}):"
            if unit_labels.get("k"):
                self._flux_text = f"Flux value ({unit_labels['k']}):"

        mid_pane = QWidget()
        right = QVBoxLayout(mid_pane)
        right.setContentsMargins(0, 0, 0, 0)
        trow = QHBoxLayout()
        self.type_label = QLabel("Type:")
        trow.addWidget(self.type_label)
        self.type_combo = QComboBox()
        for i, t in enumerate(self._types):
            self.type_combo.addItem(t)
            self.type_combo.setItemData(i, _SEEP_BC_TYPE_TIPS[t], Qt.ToolTipRole)
        self.type_combo.currentTextChanged.connect(self._on_type_changed)
        trow.addWidget(self.type_combo, 1)
        right.addLayout(trow)
        vrow = QHBoxLayout()
        self.value_label = QLabel(self._head_text)
        vrow.addWidget(self.value_label)
        self.value_edit = QLineEdit()
        self.value_edit.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        if self._constant_only:
            self.value_edit.setToolTip(
                "Set 2 is the constant, steady rapid-drawdown boundary set — enter a "
                "number. Time-varying (tseep series) values and reservoir boundaries "
                "belong on Set 1.")
        vrow.addWidget(self.value_edit, 1)
        self.value_edit.textChanged.connect(self._relabel_current)
        self.value_edit.textChanged.connect(
            lambda *_: self._record(merge=("value", self._cur)))
        right.addLayout(vrow)
        self._holder = QVBoxLayout()
        right.addLayout(self._holder, 1)

        body = QHBoxLayout(self)
        body.setContentsMargins(0, 0, 0, 0)
        self._preview = None
        if slope_data is not None:
            from .canvas import PreviewPane
            self._preview = PreviewPane(
                lambda ax: _draw_seep_bc_preview(
                    ax, self._pending_entries(), self.list.currentRow(),
                    slope_data, style, set_no),
                caption="Click a boundary to select it. Drag an end to slide it along the "
                        "outline.")
            self._preview.set_length_unit(_length_unit(_unit_labels_for(slope_data)))
            self._preview.clicked.connect(self._on_preview_click)
            if history is not None:
                from .vertex_edit import VertexEditController
                ring = list(outline or [])
                self._ve = VertexEditController(
                    self._preview, self, model=snap_model or ((), ()),
                    item_label="boundary", history=history, draw_empty=True,
                    kind="path", along=(lambda: ring) if len(ring) >= 3 else None,
                    along_label="model's outline", along_closed=True)
            splitter = QSplitter(Qt.Horizontal)
            splitter.addWidget(left_pane)
            splitter.addWidget(mid_pane)
            splitter.addWidget(self._preview)
            # The value/points column is just a value field over an x/y table, so it
            # keeps a fixed narrow share; dragging the dialog wider grows the preview.
            splitter.setStretchFactor(0, 0)
            splitter.setStretchFactor(1, 0)
            splitter.setStretchFactor(2, 1)
            splitter.setSizes([190, 260, 560])
            body.addWidget(splitter)
            self._splitter = splitter
        else:
            body.addWidget(left_pane)
            body.addWidget(mid_pane, 1)

        self._refresh()
        self.list.setCurrentRow(0)
        if self.list.count() == 0:
            self._load(-1)
        if self._preview is not None:
            self._preview.refresh_now()

    # --- the list ---------------------------------------------------------
    _STORED = object()

    def _label(self, i, value=_STORED):
        """Row ``i``'s name: its type and its number among that type, with its
        value for a head, reservoir or flux (``value`` stands in for the stored
        one while it is being typed; blank is a value too)."""
        b = self._bcs[i]
        t = b["type"]
        n = sum(1 for c in self._bcs[:i + 1] if c["type"] == t)
        name = f"{_SEEP_BC_NAME[t]} {n}"
        v = b["value"] if value is self._STORED else value
        if t == "flux":
            return f"{name}  (q = {_bc_value_label(v)})"
        if t == "exit face":
            return name
        return f"{name}  (h = {_bc_value_label(v)})"

    def _refresh(self):
        self.list.blockSignals(True)
        self.list.clear()
        for i in range(len(self._bcs)):
            self.list.addItem(self._label(i))
        self.list.blockSignals(False)
        full = len(self._bcs) >= self._max
        self._b_add.setEnabled(not full)
        self._b_add.setToolTip(
            f"The seep bc sheet holds {self._max} boundaries per set; remove one "
            f"first." if full else
            "A new boundary, a head to start with; pick its Type, then its value "
            "and points.")

    def _place(self, b):
        """Put boundary ``b`` last in its type's group, the rest in the sheet's
        order as they were (heads and reservoirs, fluxes, exit faces), and return
        its row: a boundary added, or given another type, joins the end of its
        group, so boundaries entered one after another list in that order."""
        group = lambda c: _SEEP_BC_GROUP[c["type"]]
        rest = sorted((c for c in self._bcs if c is not b), key=group)
        row = sum(1 for c in rest if group(c) <= group(b))
        self._bcs = rest[:row] + [b] + rest[row:]
        return row

    def _value_for_text(self, text, stored):
        """The value a value field's text stands for, exactly as OK stores it:
        blank is blank (never 0), a number left as it was displayed keeps the stored
        value, a typed number is that number, and any other text is a tseep series
        name (time-varying BC) -- allowed on set 1 only; set 2 is constant, so it is
        coerced to 0."""
        txt = (text or "").strip()
        if not txt:
            return _bc_blank(stored)
        if _unedited(txt, stored):             # untouched keeps the stored value
            return stored
        try:
            return float(txt)
        except ValueError:
            return 0.0 if self._constant_only else txt

    def _relabel_current(self, *_):
        """Keep the selected boundary's list row naming the value in its field as
        it is typed, as the row reads once the editor is reopened."""
        idx = self._cur
        item = self.list.item(idx) if idx >= 0 else None
        if item is None or self._bcs[idx]["type"] == "exit face":
            return
        stored = self._bcs[idx].get("value")
        item.setText(self._label(
            idx, self._value_for_text(self.value_edit.text(), stored)))

    def _commit(self):
        if not 0 <= self._cur < len(self._bcs):
            return
        b = self._bcs[self._cur]
        b["coords"] = ([(r["x"], r["y"]) for r in self.table.result_rows()]
                       if self.table else [])
        if b["type"] != "exit face":
            b["value"] = self._value_for_text(self.value_edit.text(), b.get("value"))

    def _load(self, idx):
        if self.table is not None:
            self.table.setParent(None)
            self.table = None
        if self._empty is not None:
            self._empty.setParent(None)
            self._empty = None
        has = 0 <= idx < len(self._bcs)
        for w in (self.type_label, self.type_combo, self.value_label, self.value_edit):
            w.setEnabled(has)
        if not has:
            # No boundary: the column as a new head boundary shows it, its table
            # empty and everything grayed, rather than a blank column (Norm).
            self.type_combo.blockSignals(True)
            self.type_combo.setCurrentIndex(0)
            self.type_combo.blockSignals(False)
            self.value_label.setVisible(True)
            self.value_edit.setVisible(True)
            self.value_label.setText(self._head_text)
            self.value_edit.blockSignals(True)
            self.value_edit.setText("")
            self.value_edit.blockSignals(False)
            self._empty = _EditableTable(XY_FIELDS, [], _new_vertex, noun="point")
            self._empty.setEnabled(False)
            self._holder.addWidget(self._empty)
            if self._ve is not None:
                self._ve.item_changed()
            return
        b = self._bcs[idx]
        t = b["type"]
        self.type_combo.blockSignals(True)
        self.type_combo.setCurrentText(t)
        self.type_combo.blockSignals(False)
        valued = t != "exit face"
        self.value_label.setVisible(valued)
        self.value_edit.setVisible(valued)
        self.value_label.setText(self._flux_text if t == "flux" else self._head_text)
        self.value_edit.blockSignals(True)
        self.value_edit.setText(_display_number(b["value"]) if valued else "")
        self.value_edit.blockSignals(False)
        rows = [{"x": x, "y": y} for (x, y) in b["coords"]]
        self.table = _EditableTable(XY_FIELDS, rows, _new_vertex, noun="point",
                                    on_change=self._on_table_edit,
                                    on_typed=self._typed_into_table)
        self._holder.addWidget(self.table)
        self._wire_help()
        if self._ve is not None:
            # The preview's selection marker follows the table's current row.
            self.table.table.currentCellChanged.connect(self._ve.refresh_selection)
            self._ve.item_changed()

    def _on_table_edit(self, *_):
        self._schedule_preview()
        self._record()
        if self._ve is not None:
            self._ve.refresh_selection()

    def _typed_into_table(self):
        """A cell typed or a block pasted: the points come from the table now, so a
        drawing in progress ends (Norm 1023a)."""
        if self._ve is not None:
            self._ve.stop_drawing(select_none=False)

    def _record(self, merge=None):
        """The change just made, as one step of the dialog's undo history."""
        if self._history is not None:
            self._history.record(merge)

    def _on_type_changed(self, new):
        """A boundary given another type: a head and a reservoir keep the value
        (both are a total head), and its place in the list; a flux's value is a
        velocity, not a head, so a change to or from flux leaves it blank to be
        entered; an exit face has none. A boundary given a type of another group
        moves to the end of that group. It stays selected."""
        idx = self._cur
        if not 0 <= idx < len(self._bcs):
            return
        self._commit()
        b = self._bcs[idx]
        old = b["type"]
        if new == old or new not in _SEEP_BC_GROUP:
            return
        heads = ("head", "reservoir")
        if new == "exit face":
            b["value"] = None
        elif not (old in heads and new in heads):
            b["value"] = None
        b["type"] = new
        # Head and reservoir are one group: the boundary keeps its place.
        row = (idx if _SEEP_BC_GROUP[new] == _SEEP_BC_GROUP[old]
               else self._place(b))
        self._cur = -1                     # rows moved; avoid a stale commit
        self._refresh()
        if self.list.currentRow() == row:
            self._on_select(row)
        else:
            self.list.setCurrentRow(row)
        self._record()

    def help_key_for_widget(self, widget):
        """The field key ``widget`` edits: 'type', 'head' or 'flux' (the value
        field, by the selected boundary's type), else the point table's column key
        (x/y), or None."""
        if widget is self.type_combo:
            return "type"
        if widget is self.value_edit:
            t = self._bcs[self._cur]["type"] if 0 <= self._cur < len(self._bcs) else ""
            return "flux" if t == "flux" else "head"
        if self.table is not None:
            col = self.table.column_at(widget)
            if 0 <= col < len(XY_FIELDS):
                return XY_FIELDS[col].key
        return None

    def _wire_help(self):
        _wire_cell_help(self._help_strip, self.table, XY_FIELDS, self._field_help or {})

    def _on_select(self, idx):
        self._commit()
        self._cur = idx
        self._load(idx)
        self._schedule_preview()

    # --- live preview -----------------------------------------------------
    def _schedule_preview(self, *_):
        if self._preview is not None:
            self._preview.schedule()

    def _pending_entries(self):
        """The set's boundaries in list order with the current selection's pending
        edits committed — what the preview draws."""
        self._commit()
        # A blank (untyped) row is no point: not drawn, not picked.
        return [{"kind": "exit" if b["type"] == "exit face" else b["type"],
                 "coords": _finite_coords(b["coords"])} for b in self._bcs]

    def _on_preview_click(self, x, y, tol):
        """Select the boundary nearest the preview click (within tolerance), and
        its point there when the click is on one. A click away from every boundary
        selects no point. While a boundary is drawn a click places its next point
        instead (the vertex tools')."""
        if self._ve is not None and (self._ve.drawing or self._ve.click_used()):
            return
        from shapely.geometry import LineString, Point
        pt = Point(x, y)
        best, best_d = None, float("inf")
        # Distances equal but for rounding (a point two boundaries share) are a
        # tie, and a tie goes to the first boundary in the list, every time.
        eps = 1e-9 * max(1.0, tol)
        for i, e in enumerate(self._pending_entries()):
            coords = [c for c in (e["coords"] or []) if c is not None]
            try:
                d = (LineString(coords).distance(pt) if len(coords) >= 2
                     else Point(coords[0]).distance(pt) if coords
                     else float("inf"))
            except Exception:
                continue
            if d < best_d - eps:
                best, best_d = i, d
        if best is None or best_d > tol:
            if self._ve is not None and self.table is not None:
                self.table.clear_row()
            return
        self.list.setCurrentRow(best)
        if self.table is not None:
            pts = [(r["x"], r["y"]) for r in self.table.result_rows()]
            k = _nearest_point_row(pts, x, y, tol)
            if k is not None:
                self.table.select_row(k)

    # --- add / remove -------------------------------------------------------
    def _add_boundary(self):
        if len(self._bcs) >= self._max:
            return
        self._commit()
        # A head to start with, as the sheet's type cell is preset. Blank, not 0: a
        # head of 0 is a real head, and one nobody entered is what the model checks
        # (seep.bc_value_missing) ask for before a run.
        # One blank point row, the cursor in it: ready to type or paste into, and
        # the row the first click on the preview fills.
        b = {"type": "head", "value": None, "coords": [(float("nan"), float("nan"))]}
        row = self._place(b)
        self._cur = -1                     # rows below shifted; avoid a stale commit
        self._refresh()
        if self.list.currentRow() == row:
            self._on_select(row)
        else:
            self.list.setCurrentRow(row)
        self._record()
        # A new boundary has no points yet, and the next thing to do is place them:
        # each click along the outline adds one, until Enter (Esc takes it away).
        if self._ve is not None:
            self._ve.start_drawing(new=True)
        if self.table is not None:
            self.table.start_typing(0)

    def _remove_boundary(self):
        idx = self.list.currentRow()
        if not 0 <= idx < len(self._bcs):
            return
        self._bcs.pop(idx)
        self._cur = -1
        self._refresh()
        row = min(idx, self.list.count() - 1)
        if row < 0:
            self._load(-1)
            self._schedule_preview()
        elif self.list.currentRow() == row:
            self._on_select(row)
        else:
            self.list.setCurrentRow(row)
        self._record()

    # --- undo history (the owning dialog's) ------------------------------------
    def history_state(self):
        """Every boundary's type, value and points as plain values, the selected
        one's live from its fields and table."""
        self._commit()
        return tuple((b["type"], b["value"], tuple(tuple(c) for c in b["coords"]))
                     for b in self._bcs)

    def history_selection(self):
        return (self._cur, self.table.selected_row() if self.table is not None else -1)

    def restore_state(self, data, sel):
        self._bcs = [{"type": t, "value": v, "coords": [tuple(c) for c in coords]}
                     for t, v, coords in data]
        cur, row = sel
        if not (0 <= cur < len(self._bcs)):
            cur = len(self._bcs) - 1
        self._cur = -1                     # nothing to commit: the table is stale
        self._refresh()
        self.list.blockSignals(True)
        self.list.setCurrentRow(cur)
        self.list.blockSignals(False)
        self._cur = cur
        self._load(cur)
        if self.table is not None and 0 <= row < self.table.table.rowCount():
            self.table.select_row(row)
        self._schedule_preview()

    # --- vertex editing in the preview (studio/vertex_edit.py) ------------------
    # The selected boundary's points are written through its table, as typed ones
    # are; all of it pending until OK.
    def vertex_edit_items(self):
        self._commit()
        return [list(b["coords"]) for b in self._bcs]

    def vertex_edit_current(self):
        if self.table is None or not (0 <= self._cur < len(self._bcs)):
            return -1
        return self._cur

    def vertex_edit_selected_row(self):
        return self.table.selected_row() if self.table is not None else -1

    def vertex_edit_select_row(self, row):
        if self.table is not None:
            if row is None:
                self.table.clear_row()
            else:
                self.table.select_row(row)

    def vertex_edit_apply(self, ops, select=None, merge=None):
        """Apply the vertex editor's ``ops`` to the selected boundary's table as one
        step of the dialog's history."""
        import contextlib
        if self.table is None:
            return
        batch = (self._history.batch(merge) if self._history is not None
                 else contextlib.nullcontext())
        with batch:
            for op in ops:
                if op[1] != self._cur:
                    continue
                if op[0] == "move":
                    self.table.set_row_values(op[2], {"x": op[3], "y": op[4]})
                elif op[0] == "insert":
                    self.table.insert_row(op[2], {"x": op[3], "y": op[4]})
                elif op[0] == "delete":
                    self.table.remove_row(op[2])
        if select is not None and 0 <= select < self.table.table.rowCount():
            self.table.select_row(select)
        self._schedule_preview()

    def vertex_edit_remove_item(self):
        """Esc while a new boundary is drawn, or Delete on the preview with the
        boundary selected and none of its points: it goes."""
        self._remove_boundary()

    def result(self):
        # A blank (untyped) row is no point and is not saved (_finite_coords).
        self._commit()
        return {"specified_heads": [{"head": b["value"], "kind": b["type"],
                                     "coords": _finite_coords(b["coords"])}
                                    for b in self._bcs
                                    if b["type"] in ("head", "reservoir")],
                "specified_fluxes": [{"flux": b["value"],
                                      "coords": _finite_coords(b["coords"])}
                                     for b in self._bcs if b["type"] == "flux"],
                "exit_face": exit_face_value([_finite_coords(b["coords"])
                                              for b in self._bcs
                                              if b["type"] == "exit face"])}


SEEPBC_HELP = {
    "type": "What this boundary is: a head (a total head held at every node, at all "
            "times), a reservoir (a free-water level: held where the water stands, a "
            "seepage face once it falls away), a flux (a normal Darcy velocity) or an "
            "exit face (where water may leave; no value). Set 2 has no reservoir.",
    "head": "Total head at this boundary — the height of water above the datum "
           "(length units).",
    "flux": "Specified flux — the normal Darcy velocity across the boundary "
           "(length/time); positive = inflow (infiltration/recharge).",
    "x": "X-coordinate of a point on this boundary.",
    "y": "Y-coordinate of a point on this boundary.",
}


class SeepBcEditor(CategoryEditor):
    label = "Seep BC"

    def build(self, slope_data, parent, select=None):
        dlg = QDialog(parent)
        dlg.setWindowTitle("Seep BC")
        dlg.resize(1080, 560)
        layout = QVBoxLayout(dlg)
        layout.addWidget(_help_label(
            "Seepage boundary conditions. Each boundary is a head, a reservoir, a flux "
            "or an exit face (its Type), with a value (none for an exit face) and its "
            "points; an exit face is optional and may be a single point. A set holds up "
            "to ten, one per table on the seep bc sheet. Set 2 is the constant, steady "
            "rapid-drawdown set (the second seepage solution): reservoir and "
            "time-varying (tseep series) boundaries belong on Set 1."))
        tabs = QTabWidget()
        _ul = _unit_labels_for(slope_data)
        _style = _doc_style(parent)
        # One undo history for the dialog: both sets, each boundary's type, value
        # and points. Each set's preview has its own vertex tools on it.
        from .vertex_edit import EditHistory, install_undo_shortcuts
        sets = []

        def capture():
            return (tuple(w.history_state() for w in sets),
                    (tabs.currentIndex(),) + tuple(w.history_selection() for w in sets))

        def restore(data, sel, fallback=None):
            for k, (w, state) in enumerate(zip(sets, data)):
                pick = sel[k + 1]
                # A step that added, removed or retyped a boundary moved the rows
                # (a Type change moves it to its group): the step's own row may be
                # another boundary now, so the restored state's selection is shown.
                moved = [s[0] for s in state] != [b["type"] for b in w._bcs]
                if fallback is not None and (moved or not (0 <= pick[0] < len(state))):
                    pick = fallback[k + 1]
                w.restore_state(state, pick)
            if 0 <= sel[0] < tabs.count():
                tabs.setCurrentIndex(sel[0])

        history = EditHistory(capture, restore, dlg)
        outline = _domain_outline(slope_data)
        model = _section_snap_model(slope_data)
        w1 = _SeepBcSetWidget(slope_data.get("seepage_bc"), unit_labels=_ul,
                              slope_data=slope_data, style=_style, set_no=1,
                              history=history, outline=outline, snap_model=model)
        w2 = _SeepBcSetWidget(slope_data.get("seepage_bc2"), unit_labels=_ul,
                              constant_only=True,
                              slope_data=slope_data, style=_style, set_no=2,
                              history=history, outline=outline, snap_model=model)
        sets.extend((w1, w2))
        tabs.addTab(w1, "Set 1")
        tabs.addTab(w2, "Set 2 (rapid drawdown)")
        # A tab shown for the first time renders its preview at the real viewport
        # size (the hidden tab's first paint happened at zero size).
        tabs.currentChanged.connect(
            lambda i: (w1, w2)[i]._schedule_preview() if i in (0, 1) else None)
        layout.addWidget(tabs)
        _ok_cancel(dlg, layout)

        def _help_key_for(widget):
            active = tabs.currentIndex()
            w = (w1, w2)[active] if active in (0, 1) else w1
            return w.help_key_for_widget(widget)

        strip = attach_help(dlg, SEEPBC_HELP, _help_key_for)
        for w in (w1, w2):
            w._help_strip = strip
            w._field_help = SEEPBC_HELP
            w._wire_help()          # the point table built during __init__ needs it too

        dlg._sets = (w1, w2)
        _apply_set_selection((w1, w2), tabs, select)

        def _splitters():
            return {name: w._splitter for name, w in (("set1", w1), ("set2", w2))
                    if getattr(w, "_splitter", None) is not None}

        def _layout(width):
            # Each set's boundary list and value/points column keep their widths
            # and its preview takes the rest (inside the tab's own frame).
            m = layout.contentsMargins()
            for sp in _splitters().values():
                _split_rest(sp, [190, 260], width, (m.left() + 8, m.right() + 8))

        dlg._geometry = _EditorGeometry(dlg, dlg.windowTitle(), _splitters)
        dlg._geometry.open(parent, (dlg.width(), dlg.height()), _layout)
        history.start()
        install_undo_shortcuts(dlg, history)
        dlg._history = history
        return dlg

    def apply(self, slope_data, dlg):
        w1, w2 = dlg._sets
        slope_data["seepage_bc"] = w1.result()
        slope_data["seepage_bc2"] = w2.result()
        bc2 = slope_data["seepage_bc2"]
        slope_data["has_seepage_bc2"] = bool(bc2.get("specified_heads") or bc2.get("exit_face"))


# --- piles ------------------------------------------------------------------ #
def _new_pile():
    # The end points blank, not (0, 0)-(0, 0): a row nobody has placed is no pile.
    nan = float("nan")
    return {"label": "Pile", "x1": nan, "y1": nan, "x2": nan, "y2": nan, "H": None,
            "theta_p": 0.0, "D_pile": None, "S": None, "E": None, "I": None,
            "area": None, "V_cap": None, "M_cap": None, "head_fixity": "free",
            "tip_fixity": "free", "appl": "active"}


# List-view form layout for a pile: every PilesEditor.FIELDS key grouped (Identity /
# Geometry / Capacity / Behavior). theta_p is NOT a field — it's derived from the axis
# on apply — so it has no widget and rides along as an unshown key.
_PILE_FORM_GROUPS = [
    ("Identity", [["label"]]),
    ("Geometry", [["x1", "y1"], ["x2", "y2"]]),
    ("Capacity / design", [["H"], ["D_pile", "S"], ["V_cap", "M_cap"],
                           ["E", "I"], ["area"]]),
    ("Behavior", [["appl"], ["head_fixity", "tip_fixity"]]),
]


def _end_x_text(row, *keys):
    """The end points' x values for a list label ("12" or "12→30"), or "" while
    any is blank (a row not yet placed is labeled by its name alone)."""
    vals = [row.get(k) for k in keys]
    if not all(_is_number(v) for v in vals):
        return ""
    return "→".join(f"{float(v):g}" for v in vals)


def _pile_item_label(i, row):
    name = str(row.get("label") or "Pile")
    x = _end_x_text(row, "x1")
    return f"{i + 1}. {name} @ x={x}" if x else f"{i + 1}. {name}"


# Wording mirrors the 'piles' worksheet section of input_template.md. Where a field
# is genuinely single-analysis (matching its column's usage tag / header color) the
# text says so explicitly; D and S feed both engines — the LEM force auto-computation
# AND the FEM section and its per-unit-width smear — so neither is tagged "LEM only"
# and each tooltip names both readers.
PILES_HELP = {
    "label": "Name used in error messages, summaries, and plots (optional).",
    "x1": "X-coordinate of the first end. The ends may be entered in either order; "
          "the higher end is the head and the lower end the tip.",
    "y1": "Y-coordinate of the first end (the higher end is the head).",
    "x2": "X-coordinate of the second end. The ends may be entered in either order; "
          "the higher end is the head and the lower end the tip.",
    "y2": "Y-coordinate of the second end (the higher end is the head).",
    "H": "Pile force per unit width of slope (force/length). Blank = auto-computed "
        "via Ito & Matsui from D and S (vertical piles only). LEM only; the FEM "
        "never reads a stated pile force.",
    "D_pile": "Pile diameter. Read by both engines: LEM needs it for the Ito & "
             "Matsui auto-computation of H, and FEM derives the section from it "
             "when I and Area are blank — I = pi·D^4/64 and Area = pi·D^2/4 for a "
             "solid circular pile.",
    "S": "Center-to-center pile spacing. In the LEM, spacing is physics: it sets "
        "the arching between piles (Ito & Matsui) and makes Vcap/Mcap per-pile. "
        "In the FEM, S converts per-pile properties to per-unit-width (EA/S, "
        "EI/S) — the correct plane-strain stiffness of the smeared row; what it "
        "cannot model is the soil arching between piles.",
    "E": "Young's modulus of the pile material; with I and Area gives the flexural "
        "(EI) and axial (EA) stiffness, each divided by S for the per-unit-width "
        "2D beam. FEM only.",
    "I": "Moment of inertia of a single pile (÷ S for per unit width). FEM only; "
        "auto-computed from D for a solid circular section when left blank.",
    "area": "Cross-sectional area of a single pile (÷ S for per unit width). FEM "
           "only; auto-computed from D for a solid circular section when left blank.",
    "V_cap": "Shear capacity of a single pile (force units); requires S. Read by "
            "both engines: the LEM checks the per-pile shear against it; the FEM "
            "clips the beam shear at Vcap ÷ S per unit width.",
    "M_cap": "Moment capacity of a single pile (force×length); requires S. Read by "
            "both engines: the LEM checks the per-pile moment against it; the FEM "
            "releases a plastic hinge where the beam moment reaches Mcap ÷ S per "
            "unit width.",
    "appl": "Force application — Active: H is an allowable force and is not divided by "
           "FS (default). Passive: H is an ultimate capacity divided by FS. LEM only.",
    "head_fixity": "Restraint at the top of the pile: free (default; no connection "
                   "at the head), pinned (translation held, rotation free — tie-rods "
                   "or anchors), unrotated (rotation held, translation free — a cap "
                   "beam tying the heads), or fixed (both held — cap beam and "
                   "anchors). FEM only.",
    "tip_fixity": "Restraint at the bottom of the pile: free (default; the tip "
                  "moves with the soil around it, or sits on the model boundary), "
                  "pinned (translation held, rotation free — bearing on a hard "
                  "stratum inside the mesh), unrotated (rotation held, translation "
                  "free), or fixed (both held — socketed into rock). FEM only.",
}


class PilesEditor(CategoryEditor):
    label = "Piles"
    # tooltip=PILES_HELP[key] gives the table-header hover and the list-view
    # label/edit hover; the same dict feeds the context-sensitive help strip.
    # Field order mirrors the piles sheet's columns (Label, the endpoints, H, Appl,
    # D, S, Vcap, Mcap, then the FEM tail E, I, Area, Head, Tip) so a block copied from
    # the sheet or the docs' tables pastes straight in as one piece. Neither the
    # sheet nor this editor has a force-angle column: apply() derives θ from the
    # pile axis on save, as the loader does.
    LF = {"lem", "fem"}
    FIELDS = [
        Field("label", "Label", "str", tooltip=PILES_HELP["label"]),
        _coord_field("x1", tooltip=PILES_HELP["x1"]), _coord_field("y1", tooltip=PILES_HELP["y1"]),
        _coord_field("x2", tooltip=PILES_HELP["x2"]), _coord_field("y2", tooltip=PILES_HELP["y2"]),
        Field("H", "H", "optfloat", usage="lem", tooltip=PILES_HELP["H"]),
        # Force application (v12, LEM only): active = allowable force applied as-is;
        # passive = ultimate capacity divided by FS (loader default 'active').
        Field("appl", "Appl", "choice", choices=["active", "passive"], usage="lem",
              tooltip=PILES_HELP["appl"]),
        # D and S are applies=LF, like the reinforcement editor's Spacing: the FEM
        # beam assembly derives I and Area from D when they are blank and divides
        # EA and EI by S, so neither usage toggle may hide them and neither header
        # is colored for a single engine.
        Field("D_pile", "D", "optfloat", applies=LF, tooltip=PILES_HELP["D_pile"]),
        Field("S", "S", "optfloat", applies=LF, tooltip=PILES_HELP["S"]),
        Field("V_cap", "Vcap", "optfloat", applies=LF, tooltip=PILES_HELP["V_cap"]),
        Field("M_cap", "Mcap", "optfloat", applies=LF, tooltip=PILES_HELP["M_cap"]),
        Field("E", "E", "optfloat", usage="fem", tooltip=PILES_HELP["E"]),
        Field("I", "I", "optfloat", usage="fem", tooltip=PILES_HELP["I"]),
        Field("area", "Area", "optfloat", usage="fem", tooltip=PILES_HELP["area"]),
        Field("head_fixity", "Head", "choice", choices=["free", "pinned", "unrotated", "fixed"], usage="fem",
              tooltip=PILES_HELP["head_fixity"]),
        Field("tip_fixity", "Tip", "choice", choices=["free", "pinned", "unrotated", "fixed"], usage="fem",
              tooltip=PILES_HELP["tip_fixity"]),
    ]

    def build(self, slope_data, parent, select=None):
        style = _doc_style(parent)

        def preview(ax, rows, selected):
            _draw_piles_preview(ax, rows, selected, slope_data, style)

        dlg = _LineEditorDialog(
            "Piles", self.FIELDS, slope_data.get("pile_lines", []), _new_pile,
            _PILE_FORM_GROUPS, _pile_item_label, preview,
            lambda x, y, tol, rows: _pick_line_rows(rows, x, y, tol), noun="pile",
            view_state="piles", parent=parent, unit_labels=_unit_labels_for(slope_data),
            dynamic_spec={"driver": "S",
                          "fields": {"V_cap": "force", "M_cap": "moment",
                                     "area": "area"}},
            help_text="Each row is one pile. List view edits one pile at a time; Table "
                      "view shows them all, for entering many at once. Click a field "
                      "to see what it means in the help line at the bottom.",
            usage_toggles=["lem", "fem"],
            preview_caption="Click a pile to select it, and an end to select that end. Drag "
                            "the end (Shift keeps its direction at 15° steps), or press the "
                            "arrow keys to nudge it one grid step. Drag the middle to move the "
                            "pile whole.",
            field_help=PILES_HELP,
            vertex_edit=_segment_vertex_edit(slope_data, "pile"))
        dlg.select_row(select)    # the item a canvas double-click picked
        return dlg

    def apply(self, slope_data, dlg):
        from xslope.slice import pile_force_angle
        # A row whose end points are not both typed is no pile, and is not saved.
        rows = _point_rows(dlg.result_rows(), self.FIELDS)
        # θ is derived from the end points by the loader's own rule: 0 for a
        # vertical pile, and None for a battered one, whose angle depends on
        # the slope's facing and is resolved per failure surface.
        for p in rows:
            p["theta_p"] = pile_force_angle(p["x1"], p["y1"], p["x2"], p["y2"])
        slope_data["pile_lines"] = rows


# --- joints ----------------------------------------------------------------- #
def _new_joint():
    # A frictional contact with no cohesion and no tension — what a dry joint IS.
    # phi has no default in the sheet either, so a new row starts at zero and the
    # preflight rule that refuses a strengthless joint is what asks for a value.
    # The end points blank, not (0, 0)-(0, 0): a row nobody has placed is no joint.
    nan = float("nan")
    return {"label": "", "x1": nan, "y1": nan, "x2": nan, "y2": nan,
            "c": 0.0, "phi": 0.0,
            # Blank, not zero: a blank residual means the joint keeps its peak
            # strength after slipping, where a residual of zero would mean it
            # keeps none, and a blank dilation means it does not ride up.
            "c_res": float("nan"), "phi_res": float("nan"),
            "dil": float("nan"), "t_cut": 0.0,
            # Blank, not zero: a blank stiffness is derived from the adjacent
            # soil, and a zero one would be a joint with no stiffness at all.
            "kn": float("nan"), "ks": float("nan"), "jred": ""}


# List-view form layout for a joint line: every JointsEditor.FIELDS key grouped
# (Identity / Geometry / Strength / Stiffness).
_JOINT_FORM_GROUPS = [
    ("Identity", [["label"]]),
    ("Geometry", [["x1", "y1"], ["x2", "y2"]]),
    ("Strength", [["c", "phi"], ["c_res", "phi_res"], ["dil", "t_cut"]]),
    ("Stiffness", [["kn", "ks"], ["jred"]]),
]


def _joint_item_label(i, row):
    name = str(row.get("label") or "joint")
    x = _end_x_text(row, "x1", "x2")
    return f"{i + 1}. {name} (x={x})" if x else f"{i + 1}. {name}"


# Wording is the 'joints' worksheet's own legend, one entry per column.
JOINTS_HELP = {
    "label": "Name used in error messages, summaries, and plots (optional).",
    "x1": "Start point X-coordinate of the joint line.",
    "y1": "Start point Y-coordinate of the joint line.",
    "x2": "End point X-coordinate of the joint line.",
    "y2": "End point Y-coordinate of the joint line.",
    "c": "Joint cohesion (blank = 0). With phi it is the interface's "
         "Mohr-Coulomb strength, which is what the two faces slide on.",
    "phi": "Joint friction angle, degrees. Required: c alone defaults to zero, so "
           "a blank phi would be a frictionless interface.",
    "c_res": "Residual joint cohesion (blank = same as c). The strength the "
             "joint keeps once it has slipped; the drop is permanent.",
    "phi_res": "Residual joint friction angle, degrees (blank = same as phi). "
               "The strength the joint keeps once it has slipped.",
    "dil": "Joint dilation angle, degrees (blank = 0). A rough joint rides up "
           "over the bumps on its surface as it slides: the opening is the "
           "slip times tan(dil).",
    "t_cut": "Tension cutoff (blank = 0). The joint opens when the normal "
             "stress on it passes into tension beyond this value, and closes "
             "again when the faces meet.",
    "kn": "Joint normal stiffness (blank = from soil E and size).",
    "ks": "Joint shear stiffness (blank = from soil G and size).",
    "jred": "Reduce joint strength in SSRM (blank = Yes). No keeps a "
            "construction-detail joint at full strength while the soil is reduced.",
}


class JointsEditor(CategoryEditor):
    label = "Joints"
    # A joint line is FEM only: the mesh splits along it and interface elements
    # carry the two faces. The limit-equilibrium engines never see one, so every
    # property is tagged fem. The label and the two ends stay untagged (black), as
    # on the sheet, where identity and geometry are black on every line sheet.
    FIELDS = [
        Field("label", "Label", "str", tooltip=JOINTS_HELP["label"]),
        _coord_field("x1", tooltip=JOINTS_HELP["x1"]),
        _coord_field("y1", tooltip=JOINTS_HELP["y1"]),
        _coord_field("x2", tooltip=JOINTS_HELP["x2"]),
        _coord_field("y2", tooltip=JOINTS_HELP["y2"]),
        Field("c", "c", "optfloat", usage="fem", unit="stress",
              tooltip=JOINTS_HELP["c"]),
        Field("phi", "phi", "optfloat", usage="fem", tooltip=JOINTS_HELP["phi"]),
        Field("c_res", "c_res", "optfloat", usage="fem", unit="stress",
              tooltip=JOINTS_HELP["c_res"]),
        Field("phi_res", "phi_res", "optfloat", usage="fem",
              tooltip=JOINTS_HELP["phi_res"]),
        Field("dil", "dil", "optfloat", usage="fem", tooltip=JOINTS_HELP["dil"]),
        Field("t_cut", "t_cut", "optfloat", usage="fem", unit="stress",
              tooltip=JOINTS_HELP["t_cut"]),
        Field("kn", "kn", "optfloat", usage="fem", tooltip=JOINTS_HELP["kn"]),
        Field("ks", "ks", "optfloat", usage="fem", tooltip=JOINTS_HELP["ks"]),
        Field("jred", "Jred", "choice", choices=["", "Yes", "No"], usage="fem",
              tooltip=JOINTS_HELP["jred"]),
    ]

    def build(self, slope_data, parent, select=None):
        style = _doc_style(parent)

        def preview(ax, rows, selected):
            _draw_joints_preview(ax, rows, selected, slope_data, style)

        dlg = _LineEditorDialog(
            "Joints", self.FIELDS, slope_data.get("joint_lines", []),
            _new_joint, _JOINT_FORM_GROUPS, _joint_item_label, preview,
            lambda x, y, tol, rows: _pick_line_rows(rows, x, y, tol), noun="joint",
            view_state="joints", parent=parent,
            unit_labels=_unit_labels_for(slope_data),
            help_text="Each row is one joint line: a rock joint, a bedding plane or a "
                      "contact the finite element mesh splits along (FEM only). List "
                      "view edits one line at a time; Table view shows them all. Click "
                      "a field to see what it means in the help line at the bottom.",
            usage_toggles=["fem"],
            preview_caption="Click a joint to select it, and an end to select that end. Drag "
                            "the end (Shift keeps its direction at 15° steps), or press the "
                            "arrow keys to nudge it one grid step. Drag the middle to move the "
                            "joint whole.",
            field_help=JOINTS_HELP,
            vertex_edit=_segment_vertex_edit(slope_data, "joint"),
            extra_buttons=[(
                "Build network…",
                "Generate a whole set of joint lines at once — a dip and a "
                "spacing, two sets crossing, or a blocky mass — clipped to "
                "where the set exists. The rows are added to the list; to "
                "change a set, remove it and build another.",
                lambda dlg: _build_joint_network(slope_data, dlg))],
            row_actions=[
                ("Remove set",
                 "Remove every line of the set the selected row belongs to — a "
                 "network is removed as one thing, the way it was built. "
                 "Available on a generated row (bed-01, bed-02, …); a line you "
                 "entered yourself belongs to no set.",
                 _remove_joint_set, _joint_set_selected),
                ("Remove all",
                 "Remove every joint line in the model, generated and "
                 "hand-entered alike. Nothing is committed until OK.",
                 _remove_all_joints, None)])
        dlg.select_row(select)    # the item a canvas double-click picked
        return dlg

    def apply(self, slope_data, dlg):
        # A row whose end points are not both typed is no joint, and is not saved.
        slope_data["joint_lines"] = _point_rows(dlg.result_rows(), self.FIELDS)


def _selected_joint_set(dlg):
    """The set the editor's selected row belongs to, or ``''``."""
    rows = dlg.result_rows()
    i = dlg.selected_row()
    return set_name(rows[i].get("label")) if 0 <= i < len(rows) else ""


def _joint_set_selected(dlg):
    """Whether "Remove set" has a set to remove."""
    return bool(_selected_joint_set(dlg))


def _remove_joint_set(dlg):
    """"Remove set": every row named for the selected row's set.

    The grouping is ``xslope.joints.set_name`` — the same one ``sets_in`` uses
    and the same one the network dialog refuses a duplicate name against — so
    what goes is exactly one network, and a hand-entered line, which belongs to
    no set, is never caught in it.
    """
    name = _selected_joint_set(dlg)
    if not name:
        return
    rows = dlg.result_rows()
    at = min(i for i, r in enumerate(rows) if set_name(r.get("label")) == name)
    kept = [r for r in rows if set_name(r.get("label")) != name]
    dlg.replace_rows(kept, select=min(at, len(kept) - 1) if kept else None)


def _remove_all_joints(dlg):
    """"Remove all": the whole joints list, asked for first.

    Every other removal in these editors takes one row, which is why none of them
    asks; this one takes work the user may have spent a while on, so it asks the
    way the generators ask before replacing a table they did not fill in. Nothing
    reaches the model until the editor's own OK, so Cancel still undoes it.
    """
    from PySide6.QtWidgets import QMessageBox
    rows = dlg.result_rows()
    if not rows:
        return
    n = len(rows)
    if QMessageBox.question(
            dlg, "Remove all joint lines",
            f"Remove all {n} joint line{'' if n == 1 else 's'} from this model?\n\n"
            f"Generated sets and hand-entered lines alike. The joints editor's "
            f"Cancel still discards the removal.",
            QMessageBox.Yes | QMessageBox.Cancel,
            QMessageBox.Cancel) != QMessageBox.Yes:
        return
    dlg.replace_rows([])


def _build_joint_network(slope_data, dlg):
    """The joints editor's "Build network…" button.

    Opens the network dialog and appends the rows it returns, selecting the first
    of them. A set is not an object the model keeps — the rows are the input — so
    nothing here reopens one: changing a network means removing it (Remove set)
    and building another.

    Nothing reaches ``slope_data`` here: the editor's OK is still what commits,
    so Cancel on the editor discards a generated network like any other edit.
    """
    from .network_dialog import BuildNetworkDialog

    rows = dlg.result_rows()
    nd = BuildNetworkDialog(slope_data, rows, parent=dlg)
    if nd.exec() != QDialog.Accepted:
        return
    fresh = nd.result_rows()
    at = len(rows)
    dlg.replace_rows(rows + fresh, select=at if fresh else None)


# --- geometry: profile lines & polygons (master/detail) --------------------- #
def _set_derived_geometry(slope_data, polys):
    """Store material-zone polygons and rebuild the geometry derived from them
    (ground surface, domain polygon, tension-crack line) — the resync the loader
    performs after parsing. ``polys`` is the [{'polygon': Polygon, 'mat_id': int}]
    list both the profile and polygon editors converge on."""
    from shapely.geometry import LineString
    from xslope.fileio import build_ground_surface_from_polygons

    slope_data["polygons"] = polys
    gs, dom = (build_ground_surface_from_polygons(polys) if polys else (None, None))
    slope_data["ground_surface"] = gs
    slope_data["domain_polygon"] = dom
    td = slope_data.get("tcrack_depth", 0)
    if td and td > 0 and gs is not None and not gs.is_empty:
        slope_data["tcrack_surface"] = LineString([(x, y - td) for x, y in gs.coords])
    else:
        slope_data["tcrack_surface"] = None


def _parse_opt_size(text):
    """Parse an optional local-mesh-Size field. Returns ``(ok, value)``: a blank
    field is ``(True, None)`` — the global target size — a positive number is
    ``(True, float)``, and anything else is ``(False, None)``. Mirrors the loader's
    ``_opt_size_cell``, which rejects a non-numeric or non-positive Size rather than
    ignoring it, so the Studio and the file agree on what a valid Size is."""
    s = (text or "").strip()
    if not s:
        return True, None
    try:
        v = float(s)
    except (TypeError, ValueError):
        return False, None
    return (True, v) if v > 0 else (False, None)


def _normalize_polygon(p):
    """Coerce a polygon entry to the canonical {'polygon': Polygon, 'mat_id': int}.
    Accepts entries that carry a shapely 'polygon', a 'coords' list, or a bare
    shapely Polygon — so a model that built polygons with only 'coords' still
    resyncs."""
    from shapely.geometry import Polygon
    if isinstance(p, dict):
        poly = p.get("polygon")
        if poly is None and p.get("coords"):
            poly = Polygon(p["coords"])
        return {"polygon": poly, "mat_id": p.get("mat_id"), "size": p.get("size")}
    return {"polygon": p, "mat_id": None, "size": None}


def _resync_geometry(slope_data):
    """Rebuild polygons (and the geometry derived from them: ground surface,
    domain polygon, t-crack line) from the edited source — the resync the loader/
    design driver also do. Two source paths: profile_lines (build zone polygons
    from them), or polygons set directly (e.g. a zoned dam built without
    profile_lines), which are normalized and used as-is."""
    from shapely.geometry import Polygon
    from xslope.mesh import build_polygons

    profile_lines = slope_data.get("profile_lines") or []
    if profile_lines:
        # As the loader builds them: no zones until the model has a bottom
        # elevation and a line with two points to bound one (a model part way
        # through being drawn opens, and saves, without them; the model checks say
        # what is missing before a run).
        md = slope_data.get("max_depth")
        has_bottom = isinstance(md, (int, float)) and not isinstance(md, bool) and md == md
        if not (has_bottom and any(len(p.get("coords") or []) >= 2
                                   for p in profile_lines)):
            from shapely.geometry import LineString
            _set_derived_geometry(slope_data, [])
            slope_data["ground_surface"] = LineString([])   # the loader's empty ground
            return
        polys = [{"polygon": Polygon(p["coords"]), "mat_id": p["mat_id"],
                  "size": p.get("size")}
                 for p in build_polygons(slope_data={"profile_lines": profile_lines,
                                                      "max_depth": md})]
        _set_derived_geometry(slope_data, polys)
        return
    raw = slope_data.get("polygons") or []
    if raw:
        _set_derived_geometry(slope_data, [_normalize_polygon(p) for p in raw])


#: The click that adds a point after the selected one, by the name the keyboard in
#: front of the user prints on its modifier.
_EXTEND_CLICK = "Cmd-click" if sys.platform == "darwin" else "Ctrl-click"


def _section_snap_model(slope_data):
    """The cross-section an editor's preview draws under its own items (the
    profile lines and max-depth line, or the material zones), as the (points,
    segments) its vertex tools snap to: see studio.vertex_edit.section_geometry.
    An input the preview leaves out (a piezometric line in the non-circular
    editor, a load, a seepage boundary) is no target: a snap to something not
    drawn moves the point for no reason the picture shows."""
    from .vertex_edit import section_geometry, snap_model
    return snap_model(section_geometry(slope_data))


def _segment_vertex_edit(slope_data, item_label):
    """The vertex editor's spec for a two-point line editor (reinforcement, piles,
    joints): each row an item whose two ends are (x1, y1) and (x2, y2), snapping
    to the cross-section its preview draws."""
    return {"kind": "segment", "ends": [("x1", "y1"), ("x2", "y2")],
            "item_label": item_label, "model": _section_snap_model(slope_data)}


def _ground_coords(slope_data):
    """The ground surface's points, left to right (a line load's line), or []."""
    gs = (slope_data or {}).get("ground_surface")
    if gs is None or getattr(gs, "is_empty", True):
        return []
    return [(float(x), float(y)) for x, y in gs.coords]


def _domain_outline(slope_data):
    """The model's outline (the domain polygon's exterior, the largest piece's for
    a model in pieces), as a ring of (x, y) without the repeated first point: the
    line a seepage boundary is drawn along. [] without geometry."""
    dom = (slope_data or {}).get("domain_polygon")
    if dom is None or getattr(dom, "is_empty", True):
        return []
    parts = getattr(dom, "geoms", None)
    if parts is not None:
        parts = [p for p in parts if hasattr(p, "exterior")]
        if not parts:
            return []
        dom = max(parts, key=lambda p: p.area)
    if not hasattr(dom, "exterior"):
        return []
    ring = [(float(x), float(y)) for x, y in dom.exterior.coords]
    if len(ring) > 1 and ring[0] == ring[-1]:
        ring = ring[:-1]
    return ring


def _dload_snap_model(slope_data):
    """What a distributed load's point snaps to besides the ground surface it is
    kept on: the section, and the piezometric line(s) the dloads preview draws
    with it (a load standing for ponded water ends where the water meets the
    ground)."""
    from .vertex_edit import section_geometry, snap_model, _coords
    lines = list(section_geometry(slope_data))
    for key in ("piezo_line", "piezo_line2"):
        c = _coords((slope_data or {}).get(key))
        if len(c) >= 2:
            lines.append((c, False))
    return snap_model(lines)


def _nearest_point_row(pts, x, y, tol):
    """The row of ``pts`` ((x, y) per table row, blanks as None or NaN) nearest
    (x, y) within ``tol``, or None."""
    best, best_d = None, tol
    for k, p in enumerate(pts):
        try:
            px, py = float(p[0]), float(p[1])
        except (TypeError, ValueError):
            continue
        if not (math.isfinite(px) and math.isfinite(py)):
            continue
        d = math.hypot(px - x, py - y)
        if d <= best_d:
            best, best_d = k, d
    return best


def _dload_fill_inserted(rows, inserted):
    """The stress of each load point the vertex tools inserted (rows ``inserted``
    of ``rows``): between two points that were already there, interpolated by
    distance along the load, so a uniform load stays uniform and a sloping one
    straight; past an end, that end's. A load being drawn has no points of its
    own yet, and its new rows keep the 0 they start with."""
    new = set(inserted)

    def xy(r):
        try:
            x, y = float(r.get("X")), float(r.get("Y"))
        except (TypeError, ValueError):
            return None
        return (x, y) if math.isfinite(x) and math.isfinite(y) else None

    def stress(r):
        try:
            v = float(r.get("Normal"))
        except (TypeError, ValueError):
            return None
        return v if math.isfinite(v) else None

    along, s, prev = [], 0.0, None
    for r in rows:
        p = xy(r)
        if p is not None and prev is not None:
            s += math.hypot(p[0] - prev[0], p[1] - prev[1])
        if p is not None:
            prev = p
        along.append(s)
    keep = [k for k, r in enumerate(rows)
            if k not in new and xy(r) is not None and stress(r) is not None]
    out = {}
    for k in inserted:
        before = [j for j in keep if j < k]
        after = [j for j in keep if j > k]
        if before and after:
            a, b = before[-1], after[0]
            span = along[b] - along[a]
            t = (along[k] - along[a]) / span if span > 0 else 0.0
            va, vb = stress(rows[a]), stress(rows[b])
            out[k] = {"Normal": va + t * (vb - va)}
        elif before or after:
            out[k] = {"Normal": stress(rows[before[-1] if before else after[0]])}
    return out


class MatGeometryDialog(QDialog):
    """Master/detail editor over a list of material-tagged coordinate sequences:
    the items list (left) + the selected item's material and vertex table (right).
    Shared by the profile-line editor (open polylines) and the polygon editor
    (closed rings); the two differ only in labels, help text, and how coords are
    extracted/rebuilt by the owning CategoryEditor."""

    XY = [_coord_field("x"), _coord_field("y")]

    def __init__(self, title, help_text, item_label, items, materials, parent=None,
                 select=None, max_depth=None, preview_draw=None, preview_caption=None,
                 slope_data=None, style=None, pick_resolve=None, field_help=None,
                 poly_types=False, max_depth_field=False, left_to_right=False,
                 closed=False, snap_model=None, overlay_only=False, start_view=None):
        # items: list of {"mat_id": int|None, "coords": [(x, y), ...],
        #                 "kind": str, "size": float|None}
        # poly_types: show the v21 Type combo (polygon sheet only — a profile line is
        #   always a material boundary, so the profile sheet has no Type cell).
        # select: row to pre-highlight (e.g. the double-clicked line); else first.
        # max_depth_field: show a "Max depth" field (profile sheet only — it has no
        #   meaning for polygon input), holding ``max_depth``: the bottom boundary
        #   elevation used when building zone polygons from the profile lines. A
        #   model with no bottom yet (None) shows it blank and keeps it blank.
        #   (A max_depth given without the flag shows the field too, as it did
        #   before the flag existed.)
        # left_to_right: refuse OK on an item whose x values turn back (profile
        #   lines; a polygon ring runs either way round).
        # preview_draw: draw(ax, lines, selected_index, max_depth) — a per-editor
        #   hook that renders the full section with the selected item highlighted.
        #   When given, a live preview pane is added on the right behind a splitter,
        #   with the vertex editor's tools over it (studio/vertex_edit.py).
        # closed: the items are closed rings (polygons), so the last-to-first edge is
        #   an edge the vertex editor can insert a point on, and OK refuses a ring
        #   that crosses itself.
        # snap_model: (points, segments) of what the preview draws besides the
        #   items, which a point placed or dragged there snaps to; None for nothing
        #   else (vertex_edit.section_geometry).
        # overlay_only: the Type combo offers no 'material' (a profile-line model's
        #   polygon sheet, whose material zones are the profile lines': only the
        #   overlays, SSR zones, refine and joint regions, may be drawn there), and
        #   a new item starts as the first of those.
        super().__init__(parent)
        self.setWindowTitle(title)
        self._item_label = item_label
        self._materials = materials
        # One record per item: material, v21 Type kind, v21 local mesh Size, vertices.
        # Every field the record carries is edited here, so nothing has to survive as
        # a pass-through — but the copy is still explicit, because a rebuild-from-
        # fields apply() is exactly what silently deletes a key nobody listed.
        # 'label' and 'stray_mat_id' are keys a joint-network region carries: its
        # name, which lives in the polygon sheet's block header and is edited in the
        # Name field (shown for that Type only), and the Mat ID preflight reports on
        # a polygon that has no material, which is a pass-through. Neither may be
        # lost by the rebuild result_lines() does.
        self._lines = [{"mat_id": it.get("mat_id"), "size": it.get("size"),
                        "kind": it.get("kind") or "material",
                        "label": it.get("label"),
                        "stray_mat_id": it.get("stray_mat_id"),
                        "coords": [tuple(c) for c in it.get("coords", [])]}
                       for it in (items or [])]
        self._cur = -1
        self.table = None
        self._preview_draw = preview_draw
        self._preview = None
        # ``pick_resolve(x, y, tol, lines) -> (feature, row|None) | None`` maps a
        # preview click to the item (list row) and, for a vertex hit, its vertex row.
        self._pick_resolve = pick_resolve
        # Optional field-key -> help-text mapping ("x"/"y"/"mat_id"/"size", + "type"
        # on the polygon sheet and "max_depth" on the profile sheet) for the
        # context-sensitive help strip.
        self._field_help = field_help
        # Combo index -> mat_id, identity over the materials list. The mapping stays
        # explicit (rather than "index == mat_id") so the combo can never be read as
        # a material index it isn't.
        self._mat_ids = list(range(len(self._materials)))
        self._poly_types = bool(poly_types)
        self._overlay_only = bool(overlay_only)
        self._type_items = [it for it in POLYGON_TYPE_ITEMS
                            if not (self._overlay_only and it[1] == "material")]
        self._left_to_right = bool(left_to_right)
        self._closed = bool(closed)
        self._vertex_edit = None
        self._history = None

        main = QVBoxLayout(self)
        main.addWidget(_help_label(help_text))

        self._max_depth_edit = None
        self._max_depth = max_depth
        if max_depth_field or max_depth is not None:
            mdrow = QHBoxLayout()
            mdrow.addWidget(QLabel("Max depth (bottom boundary elevation):"))
            self._max_depth_edit = QLineEdit(_display_number(max_depth))
            self._max_depth_edit.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._max_depth_edit.setToolTip(
                "Elevation of the model's bottom boundary, used to build the zone "
                "polygons from the profile lines.")
            self._max_depth_edit.setMaximumWidth(90)
            self._max_depth_edit.textChanged.connect(self._on_max_depth_text)
            mdrow.addWidget(self._max_depth_edit)
            mdrow.addStretch(1)
            main.addLayout(mdrow)

        # Master/detail (list | material+vertex table), plus an optional preview pane
        # on the right behind a splitter — the materials list-view layout pattern.
        left_w = QWidget()
        left = QVBoxLayout(left_w)
        left.setContentsMargins(0, 0, 0, 0)
        self.list = QListWidget()
        self.list.currentRowChanged.connect(self._on_select)
        _delete_key_removes(self.list, lambda: self._remove_line())
        left.addWidget(self.list)
        lbtns = QHBoxLayout()
        b_add = QPushButton(f"Add {item_label.lower()}")
        b_add.clicked.connect(self._add_line)
        b_rem = QPushButton(f"Remove {item_label.lower()}")
        b_rem.clicked.connect(self._remove_line)
        _same_width(b_add, b_rem)
        lbtns.addWidget(b_add)
        lbtns.addWidget(b_rem)
        lbtns.addStretch(1)              # left-aligned at their own width (1043a)
        left.addLayout(lbtns)

        right_w = QWidget()
        self._item_pane = right_w
        right = QVBoxLayout(right_w)
        right.setContentsMargins(0, 0, 0, 0)
        # Type (polygon sheet), Material and Size each take a row, one column of
        # fields over the point table, so the middle pane is only as wide as the
        # coordinates need and the preview has the width (Norm).
        fields = QGridLayout()
        fields.setContentsMargins(0, 0, 0, 0)
        mat_row = 0

        # v21 Type (polygon sheet only). The words are the template's, and picking a
        # non-material one greys the Mat ID + material name exactly as the sheet's
        # row-7 echo formula does — an overlay has no material.
        self.type_combo = None
        if self._poly_types:
            self.type_combo = QComboBox()
            for word, _kind in self._type_items:
                self.type_combo.addItem(word)
            _type_help = (self._field_help or {}).get("type", "")
            if _type_help:
                self.type_combo.setToolTip(_type_help)
            self.type_combo.currentIndexChanged.connect(self._on_type_changed)
            fields.addWidget(QLabel("Type:"), 0, 0)
            fields.addWidget(self.type_combo, 0, 1)
            mat_row = 1

        self._mat_label = QLabel("Material:")
        fields.addWidget(self._mat_label, mat_row, 0)
        self.mat_combo = QComboBox()
        for mid in self._mat_ids:
            m = materials[mid] if mid < len(materials) else {}
            self.mat_combo.addItem(f"{mid + 1}: {m.get('name', '')}")
        self.mat_combo.setPlaceholderText("Choose a material")
        self.mat_combo.currentIndexChanged.connect(self._on_mat_changed)
        fields.addWidget(self.mat_combo, mat_row, 1)
        fields.setColumnStretch(1, 1)

        # v21 local mesh Size. Optional on every item; blank = the global target size.
        _size_help = (self._field_help or {}).get("size", "")
        fields.addWidget(QLabel("Size:"), mat_row + 1, 0)
        self.size_edit = QLineEdit()
        self.size_edit.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        self.size_edit.setPlaceholderText("global")
        self._size_given, self._size_shown = None, ""    # the item's Size, and as shown
        # Fixed, not just capped: the material combo takes the row's stretch, and a
        # merely-capped Size edit collapses under it and scrolls its own value out of
        # sight — a declared refinement has to stay readable.
        self.size_edit.setFixedWidth(76)
        if _size_help:
            self.size_edit.setToolTip(_size_help)
        self.size_edit.textChanged.connect(self._on_size_changed)
        fields.addWidget(self.size_edit, mat_row + 1, 1, Qt.AlignLeft)
        right.addLayout(fields)

        # A joint-network region's name (polygon sheet only, and only for that Type):
        # the network builder's Within list offers the region by it, and the file
        # keeps it as the block header. No other Type has a name to give.
        self.name_edit = None
        self._name_row = None
        if self._poly_types:
            self._name_row = QWidget()
            namerow = QHBoxLayout(self._name_row)
            namerow.setContentsMargins(0, 0, 0, 0)
            namerow.addWidget(QLabel("Name:"))
            self.name_edit = QLineEdit()
            self.name_edit.setPlaceholderText("unnamed (listed by its number)")
            _name_help = (self._field_help or {}).get("name", "")
            if _name_help:
                self.name_edit.setToolTip(_name_help)
            self.name_edit.textChanged.connect(self._on_name_changed)
            namerow.addWidget(self.name_edit, 1)
            right.addWidget(self._name_row)
        self._holder = QVBoxLayout()
        right.addLayout(self._holder, 1)

        splitter = QSplitter(Qt.Horizontal)
        splitter.addWidget(left_w)
        splitter.addWidget(right_w)
        if preview_draw is not None:
            from .canvas import PreviewPane
            self._preview = PreviewPane(
                lambda ax: self._preview_draw(ax, self._pending_lines(), self._cur,
                                              self.result_max_depth()),
                caption=preview_caption)
            self._preview.set_length_unit(_length_unit(_unit_labels_for(slope_data)))
            if start_view is not None:
                # A model with no geometry yet: the wheel sets the range until the
                # first point goes in (Norm 1072a).
                pane = self._preview
                pane.start_view = start_view          # the range View… sets
                pane.canvas.range_zoom = (
                    lambda factor, vp: start_view.zoom(pane.canvas, factor, vp,
                                                       pane.schedule))
            if self._pick_resolve is not None:
                self._preview.clicked.connect(self._on_preview_click)
            from .vertex_edit import EditHistory, VertexEditController
            self._history = EditHistory(self._capture, self._restore, self)
            self._vertex_edit = VertexEditController(
                self._preview, self, closed=closed,
                order="ascending" if left_to_right else None,
                model=snap_model or ((), ()), item_label=item_label,
                history=self._history)
            splitter.addWidget(self._preview)
            splitter.setStretchFactor(0, 0)
            splitter.setStretchFactor(1, 0)
            splitter.setStretchFactor(2, 1)
            self._splitter = splitter
            self.resize(1060, 560)
        else:
            splitter.setStretchFactor(0, 0)
            splitter.setStretchFactor(1, 1)
            self.resize(680, 540)
        main.addWidget(splitter, 1)

        _ok_cancel(self, main)

        if self._field_help is not None:
            # Attached before the first _load (below), so the initial vertex table
            # picks up cell-tracking help immediately, exactly as the later ones do.
            attach_help(self, self._field_help, self._help_key_for)

        if self._preview is not None:
            # The list at the width it has always had, the fields and point table
            # at what they need (Norm: the coordinates need little width), and the
            # preview, where points are placed and dragged, taking the rest.
            def _layout(width):
                m = main.contentsMargins()
                mid = self._item_pane.sizeHint().width()
                _split_rest(splitter, [190, mid], width, (m.left(), m.right()))

            self._geometry = _EditorGeometry(self, title, lambda: {"main": splitter})
            self._geometry.open(parent, (self.width(), self.height()), _layout)

        self._refresh_list()
        if self._lines:
            row = select if (select is not None and 0 <= select < len(self._lines)) else 0
            self.list.setCurrentRow(row)
        else:
            self._load(-1)                 # the empty, dimmed table
            self._sync_type_enabled()      # empty list: still show a coherent form
        if self._preview is not None:
            self._preview.refresh_now()
        if self._history is not None:
            self._history.start()
            from .vertex_edit import install_undo_shortcuts
            install_undo_shortcuts(self, self._history)

    def _help_key_for(self, widget):
        """The field key ``widget`` edits: 'mat_id' for the material combo, 'type'
        for the Type combo (polygon only), 'size' for the Size edit, 'max_depth' for
        that edit (profile only), else the vertex table's column key (x/y), or None."""
        if widget is self.mat_combo:
            return "mat_id"
        if self.type_combo is not None and widget is self.type_combo:
            return "type"
        if widget is self.size_edit:
            return "size"
        if self.name_edit is not None and widget is self.name_edit:
            return "name"
        if self._max_depth_edit is not None and widget is self._max_depth_edit:
            return "max_depth"
        if self.table is not None:
            col = self.table.column_at(widget)
            if 0 <= col < len(self.XY):
                return self.XY[col].key
        return None

    def _wire_help(self):
        _wire_cell_help(getattr(self, "_help_strip", None), self.table, self.XY,
                        self._field_help or {})

    def _schedule_preview(self, *_):
        if self._preview is not None:
            self._preview.schedule()

    def _on_preview_click(self, x, y, tol):
        """A click in the preview: resolve to (feature, row). Select that item in the
        list (switching feature loads its vertex table via _on_select); if the hit was
        on a vertex, also select that vertex row. Selection re-renders the preview.
        A click that is not on a point (empty space, an edge, a zone's inside)
        leaves no point selected.

        While a new item is being drawn a click places its next point instead (the
        vertex editor handles it), so it does not switch items here."""
        if self._vertex_edit is not None and (self._vertex_edit.drawing
                                              or self._vertex_edit.click_used()):
            return
        hit = self._pick_resolve(x, y, tol, self._pending_lines())
        feature, row = hit if hit is not None else (self._cur, None)
        if not (0 <= feature < len(self._lines)):
            return
        if feature != self._cur:
            self.list.setCurrentRow(feature)     # -> _on_select rebuilds self.table
        if self.table is not None:
            if row is not None:
                self.table.select_row(row)
            else:
                self.table.clear_row()

    def _pending_lines(self):
        """The current items with the SELECTED one's coords/material taken live from
        the vertex table + material combo (they aren't committed to self._lines until
        a selection change / OK), so the preview reflects the in-progress edit."""
        lines = [{"mat_id": ln["mat_id"], "kind": ln.get("kind") or "material",
                  "coords": list(ln["coords"])}
                 for ln in self._lines]
        if 0 <= self._cur < len(lines) and self.table is not None:
            coords = [(r["x"], r["y"]) for r in self.table.result_rows()]
            mid = self._mat_id_at(self.mat_combo.currentIndex())
            lines[self._cur] = {"mat_id": mid if mid is not None else lines[self._cur]["mat_id"],
                                "kind": self._kind_at(),
                                "coords": coords}
        return lines

    def _kind_at(self):
        """The Type combo's current kind ('material' when there is no Type combo —
        a profile line is always a material boundary)."""
        if self.type_combo is None:
            return "material"
        i = self.type_combo.currentIndex()
        return (self._type_items[i][1] if 0 <= i < len(self._type_items)
                else self._type_items[0][1])

    def _type_index(self, kind):
        """Combo row for a kind, defaulting to the first offered ('material', or
        in an overlay-only dialog the first overlay) for anything unrecognized."""
        for i, (_word, k) in enumerate(self._type_items):
            if k == kind:
                return i
        return 0

    def _combo_index(self, mat_id, kind="material"):
        """Combo row for an item's mat_id. A zone whose material is unset or not in
        the model shows no material (-1) and keeps what it has until one is chosen;
        an overlay, which has none, rests on the first."""
        try:
            return self._mat_ids.index(mat_id)
        except ValueError:
            return -1 if (kind or "material") == "material" else 0

    def _entered_size(self):
        """The Size field as ``(ok, value)`` (:func:`_parse_opt_size`): the item's own
        number while the field still shows it, since it is shown to six digits."""
        if self.size_edit.text() == self._size_shown:
            return True, self._size_given
        return _parse_opt_size(self.size_edit.text())

    def _mat_id_at(self, index):
        """mat_id for a combo row, or None when the row is out of range."""
        if 0 <= index < len(self._mat_ids):
            return self._mat_ids[index]
        return None

    def _label(self, i):
        ln = self._lines[i]
        kind = ln.get("kind") or "material"
        size = ln.get("size")
        # A declared Size is shown in the list so a refinement is visible without
        # clicking through every item (and a refine region, which is NOTHING but its
        # size, always reads as something).
        tail = f", size {size:g}" if isinstance(size, (int, float)) else ""
        if kind != "material":
            name = (str(ln.get("label") or "").strip() if kind == "joints" else "")
            return (f"{self._item_label} {i + 1}  "
                    f"({POLYGON_KIND_LABELS.get(kind, kind)}"
                    f"{': ' + name if name else ''}{tail})")
        mid = ln["mat_id"]
        if mid is not None and 0 <= mid < len(self._materials):
            return (f"{self._item_label} {i + 1}  (mat {mid + 1}: "
                    f"{self._materials[mid].get('name', '')}{tail})")
        return f"{self._item_label} {i + 1}  (mat ?{tail})"

    def _refresh_list(self):
        self.list.blockSignals(True)
        self.list.clear()
        for i in range(len(self._lines)):
            self.list.addItem(self._label(i))
        self.list.blockSignals(False)

    def _commit_current(self):
        if 0 <= self._cur < len(self._lines) and self.table is not None:
            self._lines[self._cur]["coords"] = [(r["x"], r["y"]) for r in self.table.result_rows()]
            mid = self._mat_id_at(self.mat_combo.currentIndex())
            if mid is not None:
                self._lines[self._cur]["mat_id"] = mid
            self._lines[self._cur]["kind"] = self._kind_at()
            ok, size = self._entered_size()
            if ok:
                self._lines[self._cur]["size"] = size
            if self.name_edit is not None and self._kind_at() == "joints":
                self._lines[self._cur]["label"] = self.name_edit.text().strip() or None

    def _load(self, idx):
        if self.table is not None:
            self.table.setParent(None)
            self.table = None
        valid = 0 <= idx < len(self._lines)
        # With no item the pane still holds a table, empty, and is dimmed until Add
        # makes one, as the Materials list view's form is: never a blank pane that
        # looks as if the dialog failed to draw.
        self._item_pane.setEnabled(valid)
        ln = self._lines[idx] if valid else {"coords": []}
        rows = [{"x": x, "y": y} for (x, y) in ln["coords"]]
        self.table = _EditableTable(self.XY, rows, _new_vertex, noun="point",
                                    on_change=self._on_table_edit,
                                    on_typed=self._typed_into_table)
        self._holder.addWidget(self.table)
        self._wire_help()
        if self._vertex_edit is not None:
            # The preview's selection marker follows the table's current row,
            # whether it moved by a click in the preview or in the table.
            self.table.table.currentCellChanged.connect(
                self._vertex_edit.refresh_selection)
            self._vertex_edit.item_changed()
        if not valid:
            return
        self.mat_combo.blockSignals(True)
        self.mat_combo.setCurrentIndex(self._combo_index(ln["mat_id"], ln.get("kind")))
        self.mat_combo.blockSignals(False)
        if self.type_combo is not None:
            self.type_combo.blockSignals(True)
            self.type_combo.setCurrentIndex(self._type_index(ln.get("kind")))
            self.type_combo.blockSignals(False)
        self.size_edit.blockSignals(True)
        self._size_given = ln.get("size")
        self._size_shown = ("" if self._size_given is None
                            else f"{float(self._size_given):g}")
        self.size_edit.setText(self._size_shown)
        self.size_edit.blockSignals(False)
        if self.name_edit is not None:
            self.name_edit.blockSignals(True)
            self.name_edit.setText(str(ln.get("label") or ""))
            self.name_edit.blockSignals(False)
        self._sync_type_enabled()

    def _sync_type_enabled(self):
        """Grey the Mat ID + material name for any Type other than 'material',
        mirroring the polygon sheet (its row-7 name echo blanks on the same test):
        an overlay is not a soil zone, so it has no material."""
        is_mat = self._kind_at() == "material"
        self.mat_combo.setEnabled(is_mat)
        self._mat_label.setEnabled(is_mat)
        if self._name_row is not None:
            self._name_row.setVisible(self._kind_at() == "joints"
                                      and 0 <= self._cur < len(self._lines))

    def _on_select(self, new_idx):
        self._commit_current()
        self._cur = new_idx
        self._load(new_idx)
        self._schedule_preview()

    def _on_mat_changed(self, idx):
        mid = self._mat_id_at(idx)
        if 0 <= self._cur < len(self._lines) and mid is not None:
            self._lines[self._cur]["mat_id"] = mid
            item = self.list.item(self._cur)
            if item:
                item.setText(self._label(self._cur))
        self._schedule_preview()
        self._record()

    def _on_type_changed(self, _idx):
        self._sync_type_enabled()
        if 0 <= self._cur < len(self._lines):
            self._lines[self._cur]["kind"] = self._kind_at()
            item = self.list.item(self._cur)
            if item:
                item.setText(self._label(self._cur))
        self._schedule_preview()
        self._record()

    def _on_size_changed(self, _text):
        ok, size = self._entered_size()
        if ok and 0 <= self._cur < len(self._lines):
            self._lines[self._cur]["size"] = size
            item = self.list.item(self._cur)
            if item:
                item.setText(self._label(self._cur))
        self._record(merge=("size", self._cur))

    def _on_name_changed(self, text):
        if 0 <= self._cur < len(self._lines) and self._kind_at() == "joints":
            self._lines[self._cur]["label"] = text.strip() or None
            item = self.list.item(self._cur)
            if item:
                item.setText(self._label(self._cur))
        self._record(merge=("name", self._cur))

    def _on_max_depth_text(self, *_):
        self._schedule_preview()
        self._record(merge="max_depth")

    def _typed_into_table(self):
        """A cell typed or a block pasted into the table: the points come from the
        table now, so a drawing in progress ends (Norm 1023a), and a later click
        on the preview adds no point and Esc takes nothing away."""
        ve = getattr(self, "_vertex_edit", None)
        if ve is not None:
            ve.stop_drawing(select_none=False)

    def _on_table_edit(self, *_):
        self._schedule_preview()
        self._record()
        if self._vertex_edit is not None:
            self._vertex_edit.refresh_selection()     # a typed value moves it

    def _record(self, merge=None):
        """Add the change just made to the dialog's undo history (keystrokes in one
        field, ``merge``, are one step)."""
        if self._history is not None:
            self._history.record(merge)

    # --- undo history ---------------------------------------------------------
    def _capture(self):
        """Everything this dialog edits, as plain values: each item's material,
        Type, Size, name, pass-through Mat ID and vertices (the selected item's
        live from the table), and the Max depth text. The selection rides along
        so an undo can show where the change was."""
        items = []
        for i, ln in enumerate(self._lines):
            coords = ln.get("coords") or []
            if i == self._cur and self.table is not None:
                coords = [(r["x"], r["y"]) for r in self.table.result_rows()]
            items.append((ln.get("mat_id"), ln.get("kind") or "material", ln.get("size"),
                          ln.get("label"), ln.get("stray_mat_id"),
                          tuple((float(c[0]), float(c[1])) for c in coords)))
        md = self._max_depth_edit.text() if self._max_depth_edit is not None else None
        row = self.table.selected_row() if self.table is not None else -1
        return (tuple(items), md), (self._cur, row)

    def _restore(self, data, sel, fallback=None):
        items, md = data
        # An undo that adds or removes an item shows the restored state's own
        # selection (the item that came back, or the one selected before it was
        # added); otherwise the step's, so the vertex that moved back is selected.
        if fallback is not None and (len(items) != len(self._lines)
                                     or not (0 <= sel[0] < len(items))):
            sel = fallback
        self._lines = [{"mat_id": m, "kind": k, "size": z, "label": lab,
                        "stray_mat_id": st, "coords": [tuple(c) for c in coords]}
                       for (m, k, z, lab, st, coords) in items]
        if self._max_depth_edit is not None and md is not None:
            self._max_depth_edit.blockSignals(True)
            self._max_depth_edit.setText(md)
            self._max_depth_edit.blockSignals(False)
        cur, row = sel
        if not (0 <= cur < len(self._lines)):
            cur = len(self._lines) - 1
        self._cur = -1                     # nothing to commit: the table is stale
        self._refresh_list()
        self.list.blockSignals(True)
        self.list.setCurrentRow(cur)
        self.list.blockSignals(False)
        self._cur = cur
        self._load(cur)
        if cur < 0:
            self._sync_type_enabled()
        if self.table is not None and 0 <= row < self.table.table.rowCount():
            self.table.select_row(row)
        self._schedule_preview()

    def _add_line(self):
        self._commit_current()
        # As the workbook's profile and polygon sheets are laid out: item N starts on
        # material N (the last material once N runs past them). Its vertex table
        # starts with one BLANK row, the cursor in it: ready to type a point into
        # or paste a block at (a pasted block grows the table to its own length),
        # and the row the first click on the preview fills. Blank, never (0, 0): a
        # blank row is no point, where a starting (0, 0) row was a vertex nobody
        # typed, and turned the line back to the origin.
        n = len(self._lines)
        mat_id = min(n, len(self._materials) - 1) if self._materials else 0
        # An overlay-only dialog has no material zones to add: a new polygon is
        # the first overlay Type, and carries no material.
        kind = self._type_items[0][1] if self._overlay_only else "material"
        nan = float("nan")
        self._lines.append({"mat_id": mat_id if kind == "material" else None,
                            "coords": [(nan, nan)], "kind": kind, "size": None,
                            "label": None, "stray_mat_id": None})
        self._refresh_list()
        self.list.setCurrentRow(len(self._lines) - 1)
        self._schedule_preview()
        self._record()
        # A new item has no points yet, and the next thing to do is place them:
        # each click in the preview now adds one, until Enter (Esc takes it away).
        if self._vertex_edit is not None:
            self._vertex_edit.start_drawing(new=True)
        if self.table is not None:
            self.table.start_typing(0)

    def vertex_edit_remove_item(self):
        """Esc while drawing a new item, or Delete on the preview with the item
        selected and none of its points: remove it (one undoable change)."""
        self._remove_line()

    # --- vertex editing in the preview (studio/vertex_edit.py) ------------------
    # The selected item's writes go through its vertex table, as a typed edit does,
    # and the other items' (a shared vertex moved with it) through their records;
    # all of it is pending until OK, and Cancel discards it.
    def vertex_edit_items(self):
        """Every item's pending vertices, the selected one's live from the table."""
        return [ln["coords"] for ln in self._pending_lines()]

    def vertex_edit_snap_lines(self):
        """The max-depth base as the preview draws it (plot_max_depth: across the
        pending lines' x range, at the depth in the field), so a point snaps to it
        as it does to another profile line. None without a Max depth field or a
        number in it."""
        if self._max_depth_edit is None:
            return []
        try:
            md = float(self.result_max_depth())
        except (TypeError, ValueError):
            return []
        if not math.isfinite(md):
            return []
        xs = [c[0] for ln in self._pending_lines()
              for c in _finite_coords(ln.get("coords"))]
        return [[(min(xs), md), (max(xs), md)]] if xs else []

    def vertex_edit_current(self):
        """The selected item, or -1 when there is none to edit."""
        if self.table is None or not (0 <= self._cur < len(self._lines)):
            return -1
        return self._cur

    def vertex_edit_selected_row(self):
        return self.table.selected_row() if self.table is not None else -1

    def vertex_edit_select_row(self, row):
        """Select row ``row`` of the selected item's table; None selects none."""
        if self.table is not None:
            if row is None:
                self.table.clear_row()
            else:
                self.table.select_row(row)

    def vertex_edit_apply(self, ops, select=None, merge=None):
        """Apply the vertex editor's ``ops`` (see VertexEditController) as one step
        of the history, then select row ``select`` of the selected item."""
        import contextlib
        if self.table is None:
            return
        batch = (self._history.batch(merge) if self._history is not None
                 else contextlib.nullcontext())
        with batch:
            for op in ops:
                kind, item = op[0], op[1]
                if item == self._cur:
                    if kind == "move":
                        self.table.set_row_values(op[2], {"x": op[3], "y": op[4]})
                    elif kind == "insert":
                        self.table.insert_row(op[2], {"x": op[3], "y": op[4]})
                    elif kind == "delete":
                        self.table.remove_row(op[2])
                elif 0 <= item < len(self._lines):
                    coords = list(self._lines[item]["coords"])
                    if kind == "move":
                        coords[op[2]] = (op[3], op[4])
                    elif kind == "insert":
                        coords.insert(op[2], (op[3], op[4]))
                    elif kind == "delete":
                        coords.pop(op[2])
                    self._lines[item]["coords"] = coords
        if select is not None and 0 <= select < self.table.table.rowCount():
            self.table.select_row(select)
        self._schedule_preview()

    def _remove_line(self):
        idx = self.list.currentRow()
        if idx < 0:
            return
        self._lines.pop(idx)
        self._cur = -1  # invalidate so the next select doesn't write to a stale index
        self._refresh_list()
        if self._lines:
            self.list.setCurrentRow(min(idx, len(self._lines) - 1))
        else:
            self._load(-1)
            self._sync_type_enabled()      # no item left: no name to edit either
        self._schedule_preview()
        self._record()

    def result_lines(self):
        self._commit_current()
        # 'size' is emitted only when it is declared, so a blank Size stays absent
        # from the record rather than becoming an explicit None the writer would have
        # to special-case. 'kind' travels only on the polygon sheet, where the owning
        # editor splits the list back apart by it; a profile line has no Type, so
        # adding the key there would invent a field the record never had.
        out = []
        for ln in self._lines:
            # A row left blank is no point (see _new_vertex): it is not saved.
            item = {"coords": _finite_coords(ln["coords"]), "mat_id": ln["mat_id"]}
            if self._poly_types:
                item["kind"] = ln.get("kind") or "material"
            if ln.get("size") is not None:
                item["size"] = ln["size"]
            for _k in ("label", "stray_mat_id"):
                if ln.get(_k) is not None:
                    item[_k] = ln[_k]
            out.append(item)
        return out

    def result_max_depth(self):
        """The edited max-depth value: the stored value while the field still shows
        it untouched (a blank stays exactly the blank it was), a float for a typed
        number, and None for a field left blank or one that isn't shown. A blank
        is how a model with no bottom elevation yet reads and saves (profile sheet
        B2 empty); writing 0 for it was an elevation nobody entered."""
        if self._max_depth_edit is None:
            return None
        text = self._max_depth_edit.text()
        if _unedited(text, self._max_depth):     # untouched: keep the stored value
            return self._max_depth
        if not text.strip() and _is_blank_value(self._max_depth):
            return self._max_depth               # blank, and blank it stays
        try:
            return float(text)
        except (TypeError, ValueError):
            return None

    def _max_depth_text_ok(self):
        """True when the Max depth field is absent, blank, or a number."""
        if self._max_depth_edit is None:
            return True
        text = self._max_depth_edit.text().strip()
        if not text or _unedited(self._max_depth_edit.text(), self._max_depth):
            return True
        try:
            float(text)
            return True
        except ValueError:
            return False

    def accept(self):
        """Validate the two Size rules before closing: a Size must be a positive
        number, and a 'refine' polygon must have one. Both are load-time errors in
        the engine — catching them here means the user fixes the item they are
        already looking at instead of meeting a traceback on the next Open.

        On the profile sheet (``left_to_right``) a line whose x values turn back is
        refused too, naming the line and the point: the zones are built from the
        lines left to right, so a stray last row back at (0, 0) silently builds a
        different section (the model checks' geometry.profile_line_turns_back,
        through the same test)."""
        from PySide6.QtWidgets import QMessageBox
        self._commit_current()
        title = self.windowTitle()
        if not self._max_depth_text_ok():
            QMessageBox.warning(
                self, title,
                "Max depth must be a number (the elevation of the model's bottom "
                "boundary), or blank while the model has no bottom yet.")
            self._max_depth_edit.setFocus()
            return
        if self._left_to_right:
            from xslope.preflight import profile_line_turn_back
            for i, ln in enumerate(self._lines):
                # Blank rows are no points (they are not saved): the test runs on
                # the points that are, and names them by their table rows.
                pts = ln.get("coords") or []
                rows = [r for r, c in enumerate(pts) if _finite_coords([c])]
                k = profile_line_turn_back([pts[r] for r in rows])
                if k is None:
                    continue
                (x0, y0), (x1, y1) = pts[rows[k - 1]], pts[rows[k]]
                self.list.setCurrentRow(i)
                if self.table is not None:
                    self.table.select_row(rows[k])
                QMessageBox.warning(
                    self, title,
                    f"{self._item_label} {i + 1} turns back: point {rows[k] + 1} "
                    f"({_display_number(x1)}, {_display_number(y1)}) lies to the "
                    f"left of point {rows[k - 1] + 1} ({_display_number(x0)}, "
                    f"{_display_number(y0)}). A profile line is drawn left to "
                    f"right, each point at or to the right of the one before. "
                    f"Delete the point or put the points in order.")
                return
        if self._closed:
            from .vertex_edit import ring_crossing
            for i, ln in enumerate(self._lines):
                hit = ring_crossing(_finite_coords(ln.get("coords")))
                if hit is None:
                    continue
                self.list.setCurrentRow(i)
                QMessageBox.warning(
                    self, title,
                    f"{self._item_label} {i + 1} crosses itself near "
                    f"({_display_number(round(hit[0], 6))}, "
                    f"{_display_number(round(hit[1], 6))}). A polygon's outline must "
                    f"not cross itself. Move or delete a point so the outline closes "
                    f"without crossing (Undo takes back the last change). Nothing has "
                    f"been lost: the dialog is still open.")
                return
        for i, ln in enumerate(self._lines):
            name = f"{self._item_label} {i + 1}"
            if i == self._cur:
                ok, _ = self._entered_size()
                if not ok:
                    QMessageBox.warning(
                        self, title,
                        f"{name}: Size must be a positive number, or blank for the "
                        "global target element size.")
                    return
            if (ln.get("kind") == "refine") and ln.get("size") is None:
                QMessageBox.warning(
                    self, title,
                    f"{name} has Type 'refine' but no Size. A refine region carries "
                    "no material and no analysis meaning — its only effect is the "
                    "local element size, so the Size is required.")
                self.list.setCurrentRow(i)
                return
        super().accept()


PROFILE_HELP = {
    "x": "X-coordinate of a point on this profile line, listed left→right.",
    "y": "Y-coordinate (elevation) of a point on this profile line.",
    "mat_id": "Material assigned to the layer below this line and above the next "
             "profile line down.",
    "max_depth": "Elevation of the model's bottom boundary (bedrock). Profile "
                "lines and the failure surface cannot go below it.",
    "size": "Optional target finite-element size along this line, used only when a "
           "mesh is generated. Blank = the global target size. A Size only ever "
           "refines: a value at or above the global size cannot coarsen the mesh.",
}


class ProfileEditor(CategoryEditor):
    label = "Profile lines"

    def build(self, slope_data, parent, select=None):
        style = _doc_style(parent)

        start = _StartView.for_model(slope_data)

        def preview(ax, lines, selected, max_depth):
            if start is not None:
                start.drawn(lines)
            _draw_profile_preview(ax, lines, selected, max_depth, slope_data, style,
                                  start_view=start)

        return MatGeometryDialog(
            "Profile lines",
            "Each profile line is the top of a material layer, drawn left→right and "
            "ordered shallowest first. Select a line to edit its material and vertices.",
            "Line",
            slope_data.get("profile_lines") or [],
            slope_data.get("materials") or [], parent,
            select=select, max_depth=slope_data.get("max_depth"),
            max_depth_field=True, left_to_right=True,
            preview_draw=preview,
            preview_caption="The material zones are filled in again when you save. Click a "
                            "line, or one of its points, to select it. Drag a point, or press "
                            "the arrow keys to nudge it one grid step. Click or drag the + on "
                            "the selected line to add a point; Delete removes the selected "
                            f"point; {_EXTEND_CLICK} past an end extends the line.",
            slope_data=slope_data, style=style,
            pick_resolve=lambda x, y, tol, lines: _pick_matgeom_lines(
                lines, x, y, tol, closed=False),
            field_help=PROFILE_HELP,
            # The preview draws the pending lines and the max-depth line only, so
            # those are all a point snaps to (the max-depth line through
            # vertex_edit_snap_lines): no other input is drawn here.
            snap_model=None, start_view=start)

    def apply(self, slope_data, dlg):
        slope_data["profile_lines"] = dlg.result_lines()
        # The field is always shown here, so what it holds is the model's bottom:
        # a number, or blank (None) while the model has none, as the loader reads
        # an empty profile!B2.
        slope_data["max_depth"] = dlg.result_max_depth()
        _resync_geometry(slope_data)  # rebuild polygons / ground surface / t-crack


POLYGON_HELP = {
    "x": "X-coordinate of a polygon vertex (CW or CCW order; the ring closes "
        "automatically — don't repeat the start point).",
    "y": "Y-coordinate of a polygon vertex.",
    # Each entry is <= the t_cut budget (393 chars — MEASURED to wrap in exactly two
    # lines at the dialog's natural width; the strip is fixed at two lines and clips
    # beyond).
    "mat_id": ("Material assigned to this closed zone. Grayed out for any Type other than 'material': an overlay is not a soil zone, so it has no material — the same rule the polygon sheet applies when it blanks the material-name echo."),
    "type": ("What kind of region this polygon is. 'material' (the default) is a soil zone. The three SSR types are FEM analysis OVERLAYS — never meshed, never sliced: 'ssr reduce' reduces only inside, 'ssr hold' holds full strength inside, 'ssr elastic' cannot yield inside. 'refine' is a pure meshing region and needs a Size. 'joints' marks where a joint network is built."),
    "size": ("Optional target finite-element size inside this polygon, used only when a mesh is generated. Blank = the global target size. Independent of Type: a material zone, an SSR overlay or a joints region may carry one, and a 'refine' polygon is nothing but one. A Size only ever refines — a value at or above the global size cannot coarsen the mesh."),
    "name": ("Name of this joint-network region (Type 'joints' only). The joints editor's Build network dialog offers the region under Within by this name, and the polygon sheet stores it as the block's header. Blank leaves the region named by its number."),
}


class PolygonEditor(CategoryEditor):
    """Geometry editor for polygon-based files (no profile sheet). Each polygon is
    a closed material zone; the loader closes the ring implicitly, so the editor
    shows/stores only the distinct exterior vertices.

    The same list also carries the polygon sheet's OVERLAY rows — the SSR zones and
    the v21 refine regions — distinguished by the v21 Type. They live on
    ``slope_data['ssr_zones']`` / ``['refine_zones']``, not in ``polygons``: an SSR
    zone is an analysis overlay and a refine region is a meshing overlay, and neither
    may reach the mesher as geometry. build() merges the three lists for editing (in
    that order, which picking.py mirrors) and apply() splits them apart again."""

    label = "Polygons"

    @staticmethod
    def overlay_only(slope_data):
        """True for a profile-line model: its material zones are built from the
        profile lines, so its polygon sheet holds only overlays (SSR zones, refine
        and joint regions), and this editor offers only those."""
        return bool((slope_data or {}).get("profile_lines"))

    def build(self, slope_data, parent, select=None):
        overlay = self.overlay_only(slope_data)
        items = []
        # A profile-line model's 'polygons' are the zones built from its profile
        # lines, edited there: they are not rows of this sheet.
        for p in ([] if overlay else (slope_data.get("polygons") or [])):
            coords = list(p["polygon"].exterior.coords)
            if len(coords) >= 2 and coords[0] == coords[-1]:
                coords = coords[:-1]                       # drop the closing duplicate
            # A negative Mat ID is the v20 sentinel encoding of an SSR overlay. The
            # loader splits those out for itself, so this only fires for a record
            # built by some other path; reading it as a kind keeps such a record from
            # being edited as "material -1".
            mid = p.get("mat_id")
            kind = SSR_ZONE_SENTINELS.get(mid, "material") if mid is not None else "material"
            items.append({"mat_id": None if kind != "material" else mid,
                          "kind": kind, "coords": coords, "size": p.get("size")})
        for z in (slope_data.get("ssr_zones") or []):
            kind = str(z.get("kind", "")).strip()
            if kind not in SSR_ZONE_LABELS:
                continue
            items.append({"mat_id": None, "kind": kind, "size": z.get("size"),
                          "coords": [tuple(c) for c in (z.get("polygon") or [])]})
        for r in (slope_data.get("refine_zones") or []):
            items.append({"mat_id": None, "kind": "refine", "size": r.get("size"),
                          "coords": [tuple(c) for c in (r.get("polygon") or [])]})
        for r in (slope_data.get("joint_zones") or []):
            # The name is the polygon sheet's block header, edited in the dialog's
            # Name field; the stray Mat ID rides through untouched, because it is
            # what preflight reports. Dropping either here would silently rewrite
            # the file on the next OK.
            items.append({"mat_id": None, "kind": "joints", "size": r.get("size"),
                          "label": r.get("label"), "stray_mat_id": r.get("mat_id"),
                          "coords": [tuple(c) for c in (r.get("polygon") or [])]})
        style = _doc_style(parent)

        start = None if overlay else _StartView.for_model(slope_data)

        def preview(ax, polys, selected, _max_depth):
            if start is not None:
                start.drawn(polys)
            _draw_polygon_preview(ax, polys, selected, slope_data, style,
                                  section=overlay, start_view=start)

        if overlay:
            title = "Polygons (overlay)"
            help_text = ("This model's material zones come from its profile lines, so "
                         "a polygon here is an overlay — an SSR analysis zone, a mesh "
                         "refinement region, or a joint-network region, set by its "
                         "Type. The ring closes automatically, so list each vertex "
                         "once. Select a polygon to edit it.")
        else:
            title = "Polygons"
            help_text = ("Each polygon is a closed region (the ring closes "
                         "automatically, so list each vertex once) — a material zone, "
                         "an SSR analysis overlay, a mesh refinement region, or a "
                         "joint-network region, set by its Type. Select a polygon to "
                         "edit it.")
        return MatGeometryDialog(
            title, help_text,
            "Polygon", items, slope_data.get("materials") or [], parent, select=select,
            preview_draw=preview,
            preview_caption="Click a zone, or one of its points, to select it. Drag a point, "
                            "or press the arrow keys to nudge it one grid step. Click or drag "
                            "the + on an edge to add a point; Delete removes the selected "
                            f"point. {_EXTEND_CLICK} adds a point after the selected one.",
            slope_data=slope_data, style=style,
            pick_resolve=lambda x, y, tol, lines: _pick_matgeom_lines(
                lines, x, y, tol, closed=True),
            field_help=POLYGON_HELP, poly_types=True, closed=True,
            # Every polygon-sheet row is in this dialog's list, pending, and the
            # preview draws those and the domain base (their own lower edges) only:
            # no other input is a snap target here. A profile-line model's overlays
            # are drawn over its section, and snap to it.
            snap_model=_section_snap_model(slope_data) if overlay else None,
            overlay_only=overlay, start_view=start)

    def apply(self, slope_data, dlg):
        from shapely.geometry import Polygon
        polys, zones, refines, joint_regions = [], [], [], []
        for it in dlg.result_lines():
            coords = it["coords"]
            if len(coords) < 3:
                continue                                   # not a valid ring; skip
            kind = it.get("kind") or "material"
            if kind == "refine":
                # A refine region with no Size is refused by accept(), so one cannot
                # reach here from the dialog; drop it defensively rather than write a
                # region that does nothing.
                if it.get("size") is None:
                    continue
                refines.append({"polygon": [tuple(c) for c in coords],
                                "size": it["size"]})
            elif kind == "joints":
                joint_regions.append({"polygon": [tuple(c) for c in coords],
                                      "label": it.get("label") or "",
                                      "size": it.get("size"),
                                      "mat_id": it.get("stray_mat_id")})
            elif kind in SSR_ZONE_LABELS:
                zones.append({"kind": kind, "polygon": [tuple(c) for c in coords],
                              "label": SSR_ZONE_LABELS[kind],
                              "size": it.get("size")})
            else:
                polys.append({"polygon": Polygon(coords), "mat_id": it["mat_id"],
                              "size": it.get("size")})
        slope_data["ssr_zones"] = zones
        slope_data["refine_zones"] = refines
        slope_data["joint_zones"] = joint_regions
        if getattr(dlg, "_overlay_only", False):
            # Overlays only: the material zones are the profile lines', untouched.
            return
        _set_derived_geometry(slope_data, polys)


# --- reinforcement ---------------------------------------------------------- #
def _new_reinf():
    # A generic tensile line (blank type -> tangent/active via the loader presets,
    # spacing 1 -> no per-width division); mirrors the pre-v12 default row.
    # Tres blank, not zero: a blank Tres is a line that holds its capacity once it
    # yields, and a zero one ruptures brittly — the loader reads a blank cell the
    # same way. Lp1/Lp2 blank, not zero, for the same kind of reason: 0 is a fully
    # anchored end, which passes every check and overstates the line, while a blank
    # development length is one the model checks ask for before a run.
    # The end points blank, not (0, 0)-(0, 0): a row nobody has placed is no line.
    nan = float("nan")
    return {"label": "", "x1": nan, "y1": nan, "x2": nan, "y2": nan,
            "t_max": 0.0, "t_res": float("nan"),
            "lp1": float("nan"), "lp2": float("nan"), "E": 0.0, "area": 0.0,
            "type": "", "dir": "tangent", "appl": "active",
            "tend1": 0.0, "tend2": 0.0, "spacing": 1.0,
            # Blank, not zero: a new line uses the development-length law, and a
            # zero Adhesion with a zero Delta would be a real (and useless)
            # overburden law rather than the absence of one.
            "adhesion": float("nan"), "delta": float("nan"),
            "joint": "", "kn": float("nan"), "ks": float("nan"), "jred": ""}


# List-view form layout for a reinforcement line: every ReinforcementEditor.FIELDS
# key grouped (Identity / Geometry / Capacity / Anchorage / Type). The Type combos
# are blank-tolerant exactly as the table enums are (a "" type is a real, selectable
# entry).
_REINF_FORM_GROUPS = [
    ("Identity", [["label"]]),
    ("Geometry", [["x1", "y1"], ["x2", "y2"]]),
    ("Capacity", [["t_max", "t_res"], ["E", "area"]]),
    ("Anchorage", [["lp1", "lp2"], ["adhesion", "delta"],
                   ["tend1", "tend2"], ["spacing"]]),
    ("Type", [["type"], ["dir", "appl"]]),
    ("Joint", [["joint", "jred"], ["kn", "ks"]]),
]


def _reinf_item_label(i, row):
    typ = str(row.get("type") or "line")
    x = _end_x_text(row, "x1", "x2")
    return f"{i + 1}. {typ} (x={x})" if x else f"{i + 1}. {typ}"


# Wording mirrors the 'reinforce' worksheet section of input_template.md. Tmax,
# Lp1/Lp2, Adhesion/Delta, Tend1/Tend2 and Spacing form the capacity envelope used
# by BOTH LEM and FEM (fem.py caps the truss yield force at the same envelope), so
# they are tagged applies=LF and take the sheet's red "LEM & FEM" header color.
# Lp1/Lp2 and Adhesion/Delta are two ways to state ONE thing, the pullout law: a
# filled Adhesion/Delta pair takes over and Lp1/Lp2 stop being read, which is what
# the list view's Pullout read-out and the grayed Lp pair in either view say. Type/Dir/
# Appl are truly LEM only (FEM ignores them); Tres/E/Area are truly FEM only.
REINFORCE_HELP = {
    "label": "Name used in error messages, summaries, and plots (optional).",
    "x1": "Start point X-coordinate.",
    "y1": "Start point Y-coordinate.",
    "x2": "End point X-coordinate.",
    "y2": "End point Y-coordinate.",
    "type": "Support-type preset — fills Dir and Appl automatically (Geosynthetic, "
           "Nail, Tieback, Anchor); blank = generic line. LEM only.",
    "dir": "Force direction at the slip surface — Tangent (flexible, e.g. "
          "geosynthetics; the default) or Axial (rigid, e.g. nails/tiebacks — the "
          "UTEXAS/UTEXASED convention). LEM only.",
    "appl": "Force application — Active: allowable force on the driving side and "
           "not divided by FS (default). Passive: ultimate capacity on the resisting "
           "side, divided by FS. LEM only.",
    "t_max": "Maximum tensile force the line can mobilize, per unit width (discrete "
            "supports: enter the per-element capacity with Spacing). Caps both the "
            "LEM force and the FEM yield force.",
    "joint": "Model the line as a joint (slip) element: the finite element mesh splits along it "
             "and the soil can slide on it, with the interface strength from Adhesion and Delta. "
             "FEM only; LEM is unchanged.",
    "kn": "Joint normal stiffness. Blank derives it from the adjacent soil's E and the 1D "
          "element size.",
    "ks": "Joint shear stiffness. Blank derives it from the adjacent soil's G and the 1D "
          "element size.",
    "jred": "Reduce the joint's strength with the soil during strength reduction (blank = Yes). "
            "No keeps a construction-detail joint at full strength.",
    "t_res": "Residual tensile force the line retains after it ruptures (post-peak), "
            "per unit width (÷ Spacing for discrete supports). Capped by the pullout "
            "envelope: bond slip is perfectly plastic, so an element keeps carrying "
            "whatever its embedment develops. FEM only; blank = elastic-perfectly-"
            "plastic (holds capacity), 0 = brittle rupture (carries nothing).",
    "tend1": "End anchorage/connection capacity at end 1, per unit width (0 = "
            "friction only; ÷ Spacing for discrete supports).",
    "tend2": "End anchorage/connection capacity at end 2, per unit width (0 = "
            "friction only; ÷ Spacing for discrete supports).",
    "lp1": ("Pullout bond length at end 1 — tapers the mobilized force toward that end "
            "(0 = fully anchored). Not read when Adhesion and Delta are both filled."),
    "lp2": ("Pullout bond length at end 2 — tapers the mobilized force toward that end "
            "(0 = fully anchored). Not read when Adhesion and Delta are both filled."),
    "adhesion": "Adhesion = soil-reinforcement interface adhesion (blank = use Lp).",
    "delta": "Delta = soil-reinforcement interface friction angle (blank = use Lp).",
    "spacing": "Out-of-plane spacing for discrete supports (nails, tiebacks); leave "
              "blank or 1 for geosynthetics (already per unit width). All capacity "
              "terms and Area are divided by it, once, for both engines.",
    "E": "Elastic modulus of the reinforcement; with Area gives the axial stiffness "
        "EA (Area carries the ÷ Spacing). FEM only (models the line as a 1D truss).",
    "area": "Cross-sectional area of the reinforcement, per unit width (÷ Spacing). "
           "FEM only.",
}


class ReinforcementEditor(CategoryEditor):
    label = "Reinforcement"
    LF = {"lem", "fem"}
    # Support-type columns (v12). `type` choices are REINFORCE_TYPE_PRESETS' keys
    # (the loader's, which are the sheet's) plus a blank entry — a blank type is a
    # generic line whose Dir/Appl default via the presets; offering '' as an empty
    # combo entry lets a blank type round-trip unchanged (same treatment as the
    # materials blank option). Dir/Appl mirror the loader's accepted values.
    # tooltip=REINFORCE_HELP[key] gives the table-header hover and the list-view
    # label/edit hover; the same dict feeds the context-sensitive help strip.
    # Column order is the reinforce sheet's, Label first, so a block copied from the
    # sheet or the docs' tables pastes straight in.
    FIELDS = [
        Field("label", "Label", "str", tooltip=REINFORCE_HELP["label"]),
        _coord_field("x1", tooltip=REINFORCE_HELP["x1"]),
        _coord_field("y1", tooltip=REINFORCE_HELP["y1"]),
        _coord_field("x2", tooltip=REINFORCE_HELP["x2"]),
        _coord_field("y2", tooltip=REINFORCE_HELP["y2"]),
        # usage="lem": the support preset and the force direction and
        # application it fills are read by the limit equilibrium methods
        # alone — the finite element bar acts along its own axis and carries
        # what its stiffness and capacity give it — so the FEM toggle hides
        # them, as the template's own column coloring says.
        Field("type", "Type", "choice",
              choices=[""] + list(REINFORCE_TYPE_PRESETS), usage="lem",
              tooltip=REINFORCE_HELP["type"]),
        Field("dir", "Dir", "choice", choices=["tangent", "axial"], usage="lem",
              tooltip=REINFORCE_HELP["dir"]),
        Field("appl", "Appl", "choice", choices=["active", "passive"], usage="lem",
              tooltip=REINFORCE_HELP["appl"]),
        # Field order past Type/Dir/Appl mirrors the reinforce sheet's columns
        # (Tmax, Lp1, Lp2, Tend1, Tend2, Spacing, then the FEM-only tail) so a
        # block copied from the sheet or the docs' tables pastes straight in.
        # applies=LF: the finite element bar reads Tmax as its capacity and the
        # development lengths and end capacities for its pullout, exactly as the
        # limit equilibrium methods do, so neither usage toggle may hide them.
        # kind="optfloat" for every field whose blank cell means something other
        # than zero (BLANK_AS): a cleared cell must come back blank, as an empty
        # cell in the workbook does. A blank Lp is a missing development length,
        # which preflight names; read as 0.0 it would be a fully anchored end.
        Field("t_max", "Tmax", "optfloat", applies=LF, tooltip=REINFORCE_HELP["t_max"]),
        Field("lp1", "Lp1", "optfloat", applies=LF, tooltip=REINFORCE_HELP["lp1"]),
        Field("lp2", "Lp2", "optfloat", applies=LF, tooltip=REINFORCE_HELP["lp2"]),
        # The overburden pullout law. applies=LF, like Spacing: both engines read
        # it, so neither usage toggle may hide it. The sheet colors the whole
        # envelope block one red; the editor leaves the both-engines members of
        # that block uncolored, as it already does for Spacing.
        # kind="optfloat", not "float": a cleared cell must come back BLANK, and a
        # blank pair is what selects the development-length law. A plain float
        # would read a cleared cell as 0.0 — a real, and refused, overburden law.
        Field("adhesion", "Adhesion", "optfloat", applies=LF, unit="stress",
              tooltip=REINFORCE_HELP["adhesion"]),
        Field("delta", "Delta", "optfloat", applies=LF,
              tooltip=REINFORCE_HELP["delta"]),
        Field("tend1", "Tend1", applies=LF, tooltip=REINFORCE_HELP["tend1"]),
        Field("tend2", "Tend2", applies=LF, tooltip=REINFORCE_HELP["tend2"]),
        # A blank Spacing is a continuous sheet (1); a blank Tres is no residual,
        # the elastic-perfectly-plastic line — read as 0.0 it would rupture brittly.
        Field("spacing", "Spacing", "optfloat", applies=LF,
              tooltip=REINFORCE_HELP["spacing"]),
        Field("t_res", "Tres", "optfloat", usage="fem", tooltip=REINFORCE_HELP["t_res"]),
        # E is a Young's modulus (stress). Area (a cross-section, length²) has no
        # xslope.units.labels() key -- the labels() contract is length/stress/
        # unit_weight/force_per_len/k/flowrate/time -- so it is deliberately left
        # unlabeled by the static header; the list view labels it dynamically as
        # per-element (L²) / per-unit-width (L²/L) instead.
        Field("E", "E", "optfloat", usage="fem", unit="stress",
              tooltip=REINFORCE_HELP["E"]),
        Field("area", "Area", "optfloat", usage="fem", tooltip=REINFORCE_HELP["area"]),
        # v27 joint (slip) option: the mesh splits along the line (FEM only).
        Field("joint", "Joint", "choice", choices=["", "Yes", "No"], usage="fem",
              tooltip=REINFORCE_HELP["joint"]),
        Field("kn", "kn", "optfloat", usage="fem", tooltip=REINFORCE_HELP["kn"]),
        Field("ks", "ks", "optfloat", usage="fem", tooltip=REINFORCE_HELP["ks"]),
        Field("jred", "Jred", "choice", choices=["", "Yes", "No"], usage="fem",
              tooltip=REINFORCE_HELP["jred"]),
    ]
    # What a blank (cleared) cell of each optfloat field above is stored as: the
    # value the loader reads an empty cell of that column as, so a model edited in
    # Studio and one read from the workbook say the same thing. Adhesion, Delta, kn
    # and ks stay None, which every reader of them already takes as blank.
    BLANK_AS = {"t_max": float("nan"), "lp1": float("nan"), "lp2": float("nan"),
                "t_res": float("nan"), "E": float("nan"), "area": float("nan"),
                "spacing": 1.0}

    # The terms the loader divides by Spacing (fileio.reinforce_spacing_divisor).
    # The model holds them per unit width; the editor shows and takes them per
    # element, as the reinforce sheet does and as the list view's labels say, so
    # build() multiplies by the row's divisor and apply() divides by it again.
    # Without that, a Tmax typed per element was analyzed per unit width and a
    # changed Spacing divided nothing (issue #5).
    PER_ELEMENT = ("t_max", "t_res", "tend1", "tend2", "area")

    @classmethod
    def _per_element(cls, row, inverse=False):
        """``row`` with its PER_ELEMENT terms multiplied by its Spacing divisor, or
        divided by it when ``inverse``. Blank (None/NaN) terms stay blank."""
        from xslope.fileio import reinforce_spacing_divisor
        div = reinforce_spacing_divisor(row.get("spacing"))
        out = dict(row)
        for key in cls.PER_ELEMENT:
            v = out.get(key)
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                out[key] = v / div if inverse else v * div
        return out

    # Which pullout law a line uses is not a stored field — the row says it. A
    # filled Adhesion/Delta pair IS the overburden law, and the development lengths
    # stop being read; anything else is the development-length law, with Adhesion
    # and Delta free to be typed. One function answers that question for the
    # graying in both views, the list view's read-out, and the preflight note, so
    # they cannot disagree.
    @staticmethod
    def pullout_mode(row):
        """'overburden' when this row carries both Adhesion and Delta, else 'lp'."""
        def _filled(v):
            if v is None or (isinstance(v, str) and not v.strip()):
                return False
            try:
                return float(v) == float(v)          # NaN is blank
            except (TypeError, ValueError):
                return False
        return ("overburden" if _filled(row.get("adhesion")) and _filled(row.get("delta"))
                else "lp")

    @classmethod
    def dim_keys(cls, row):
        """Field keys to gray for a reinforcement row: the ones no engine reads.

        Lp1 and Lp2 gray exactly when Adhesion and Delta are both filled, whatever
        the Joint column says: the pair is then the pullout law, and neither engine
        reads the development lengths. Adhesion and Delta are never grayed. A line
        on the development-length law leaves them live, because graying an empty
        cell is graying out the only way to fill it, and one filled alone stays live
        so the other can be filled beside it. On a jointed line the finite element
        interface reads them whatever the pullout law.

        kn, ks and Jred gray unless Joint is Yes (a blank Joint is No): they are read
        only on a jointed line. Case-blind, as the loader and the engines read it.
        """
        from xslope.mesh import line_is_jointed
        dim = set()
        if cls.pullout_mode(row) == "overburden":
            dim |= {"lp1", "lp2"}
        if not line_is_jointed(row):
            dim |= {"kn", "ks", "jred"}
        return frozenset(dim)

    # The list view's Pullout read-out: which law the row's own values put in force.
    # (id, label) per law; ``resolve`` names the id for a row. A read-out, not a
    # selector: the law is changed by filling or clearing Adhesion and Delta, and
    # nothing in the editor ever clears them for the user.
    PULLOUT_READOUT = {
        "group": "Anchorage",
        "label": "Pullout",
        "options": [("lp", "Development length (Lp1, Lp2)"),
                    ("overburden", "Overburden (Adhesion, Delta)")],
        "resolve": lambda row: ReinforcementEditor.pullout_mode(row),
        "tooltip": "The pullout law this line uses, read from its values: "
                   "Overburden when Adhesion and Delta are both filled, Development "
                   "length otherwise. Development length develops the full capacity "
                   "over Lp1/Lp2. Overburden develops it at "
                   "2·(Adhesion + σ′v·tan Delta) per unit "
                   "length, from the effective overburden at each point of the "
                   "line.",
    }

    # The sheet's Dir/Appl formulas, in the editor: picking a Type fills both from
    # the loader's own table; typing over either keeps it until a Type is picked
    # again. Handed to BOTH views (and used by a pasted Type), so the three ways a
    # reader can set a support type mean one thing.
    PRESET_SPEC = {"driver": "type", "fills": ("dir", "appl"),
                   "presets": REINFORCE_TYPE_PRESETS}

    def build(self, slope_data, parent, select=None):
        style = _doc_style(parent)

        def preview(ax, rows, selected):
            _draw_reinforcement_preview(ax, rows, selected, slope_data, style)

        dlg = _LineEditorDialog(
            "Reinforcement", self.FIELDS,
            [self._per_element(r) for r in slope_data.get("reinforcement_lines", [])],
            _new_reinf, _REINF_FORM_GROUPS, _reinf_item_label, preview,
            lambda x, y, tol, rows: _pick_line_rows(rows, x, y, tol), noun="line",
            view_state="reinforce", parent=parent, unit_labels=_unit_labels_for(slope_data),
            dynamic_spec={"driver": "spacing",
                          "fields": {"t_max": "force", "t_res": "force",
                                     "tend1": "force", "tend2": "force",
                                     "area": "area"}},
            preset_spec=self.PRESET_SPEC,
            dim_rule=self.dim_keys,
            readout_spec=self.PULLOUT_READOUT,
            help_text="Each row is one reinforcement line. List view edits one line at "
                      "a time; Table view shows them all, for entering many at once. "
                      "Click a field to see what it means in the help line at the "
                      "bottom.",
            usage_toggles=["lem", "fem"],
            preview_caption="Dots on a line mark its pullout lengths. Click a line to select "
                            "it, and an end to select that end. Drag the end (Shift keeps its "
                            "direction at 15° steps), or press the arrow keys to nudge it one "
                            "grid step. Drag the middle to move the line whole.",
            field_help=REINFORCE_HELP,
            vertex_edit=_segment_vertex_edit(slope_data, "line"))
        dlg.select_row(select)    # the item a canvas double-click picked
        return dlg

    def apply(self, slope_data, dlg):
        from xslope.fileio import build_reinforce_lines, attach_reinforce_pullout
        # A row whose end points are not both typed is no line, and is not saved.
        rows = _point_rows(dlg.result_rows(), self.FIELDS)
        for row in rows:
            for key, blank in self.BLANK_AS.items():
                if row.get(key) is None:
                    row[key] = blank
        rows = [self._per_element(row, inverse=True) for row in rows]
        slope_data["reinforcement_lines"] = rows
        # Rebuild the LEM display/analysis format so the canvas reflects the edit.
        slope_data["reinforce_lines"] = build_reinforce_lines(rows)
        # An edited Adhesion/Delta changes the envelope's shape, not just its
        # numbers, so the pullout profiles are rebuilt here rather than waiting
        # for a solve — the canvas draws the curve the analysis will use.
        attach_reinforce_pullout(slope_data)


# --- line loads ------------------------------------------------------------- #
def _new_lload():
    # Same key set load_slope_data produces (fileio.py:1325-1330). Angle defaults
    # to -90° (straight down), mirroring the loader's blank-angle fallback.
    # The point blank, not (0, 0); P starts at 0 and the label at "Load", the
    # values a new load has always had.
    return {"x": float("nan"), "y": float("nan"), "P": 0.0, "angle": -90.0,
            "label": "Load"}


LLOADS_HELP = {
    "label": "Name used in error messages, summaries, and plots (optional).",
    "x": "X-coordinate of the point of application — must lie on the ground "
        "surface (snapped on save).",
    "y": "Y-coordinate of the point of application — must lie on the ground "
        "surface (snapped on save).",
    "P": "Force magnitude, per unit width of slope (force/length).",
    "angle": "Direction of the force from horizontal, degrees (−90 = straight "
            "down, the default).",
}


class LineLoadsEditor(CategoryEditor):
    label = "Line loads"
    # Loader keys (fileio.py:1325-1330): x, y, P (magnitude), angle, label. A line
    # load is a concentrated force per unit width acting at a point on the ground
    # surface; used by both LEM (slice.py) and FEM (fem.py), so no usage tags.
    FIELDS = [
        Field("label", "Label", "str"),
        _coord_field("x"), _coord_field("y"),
        Field("P", "P"),
        # optfloat: a cleared Angle is blank, which the loader reads as straight
        # down (-90) — read as 0.0 it would turn the load horizontal.
        Field("angle", "Angle", "optfloat", default=-90.0),
    ]

    def build(self, slope_data, parent, select=None):
        style = _doc_style(parent)

        def preview(ax, rows, selected):
            _draw_line_loads_preview(ax, rows, selected, slope_data, style)

        dlg = TableEditorDialog(
            "Line loads", self.FIELDS, slope_data.get("line_loads", []),
            _new_lload, parent, noun="load", fit_height=_circles_editor_height,
            help_text="A concentrated line load (force per unit width) acting at a "
                      "point on the ground surface — e.g. the weight of a facing "
                      "plate. P is the magnitude (positive); Angle is the direction "
                      "in degrees (−90 = straight down). Each load is snapped onto "
                      "the ground surface on save, since a line load acts on the "
                      "ground surface.",
            preview_draw=preview,
            preview_caption="The arrow points in the force direction, its head on the point "
                            "of application. Click a load's arrow to select it. Drag its "
                            "point along the ground surface, or press the left and right "
                            "arrow keys to nudge it one grid step.",
            pick_resolve=lambda x, y, tol, rows: _pick_line_loads(rows, x, y, tol, slope_data),
            field_help=LLOADS_HELP,
            length_unit=_length_unit(_unit_labels_for(slope_data)),
            vertex_edit={"kind": "point", "ends": [("x", "y")], "item_label": "load",
                         "model": _section_snap_model(slope_data),
                         "along": lambda: _ground_coords(slope_data),
                         "along_label": "ground surface"})
        dlg.select_row(select)    # the item a canvas double-click picked
        return dlg

    def apply(self, slope_data, dlg):
        # A row whose point is not typed is no load, and is not saved.
        rows = _point_rows(dlg.result_rows(), self.FIELDS)
        for ll in rows:
            if ll.get("angle") is None:
                ll["angle"] = -90.0          # a blank Angle, as the loader reads one
        # Mirror the loader (fileio.py:1315-1324), which requires a line load to act
        # ON the ground surface: snap each point onto the nearest surface location so
        # Studio can never author a load the loader would refuse. (The loader also
        # rejects points beyond a tolerance; snapping is the forgiving inverse — the
        # saved point always lands exactly on the surface.)
        gs = slope_data.get("ground_surface")
        if gs is not None and not gs.is_empty:
            from shapely.geometry import Point
            for ll in rows:
                try:
                    snapped = gs.interpolate(gs.project(Point(ll["x"], ll["y"])))
                    ll["x"], ll["y"] = float(snapped.x), float(snapped.y)
                except Exception:
                    pass
        slope_data["line_loads"] = rows


# --- transient seepage (the v18 'tseep' sheet) ----------------------------- #
# Five series columns (C..G), matching the v18 tseep sheet geometry and the parser/
# writer in fileio (_parse_tseep_sheet / save_slope_data_to_xlsx).
_TSEEP_N_SERIES = 5

# A series no seep BC names yet is read as a flux on the series plot when every
# value is under this fraction of the model's height: a head is an elevation,
# within the model's height or above it, and a flux is orders of magnitude
# smaller (1e-8 m/s, or 0.5 ft/day against a 50 ft section, both well under).
_TSEEP_FLUX_GUESS_FRACTION = 0.1


def _tseep_optf(text):
    """Blank / 'none' -> None; otherwise the float. Mirrors the optfloat field so an
    unset control (duration, a series breakpoint) round-trips as None, not 0.0."""
    text = (text or "").strip()
    if text == "" or text.lower() == "none":
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _tseep_fmt(v):
    """A stored float as text that reads back as the same number: ten digits where
    they do (100.0 -> '100'), and every digit where they do not. Blank for None."""
    if v is None:
        return ""
    text = f"{v:.10g}"
    return text if float(text) == v else repr(float(v))


TSEEP_HELP = {
    "duration": "Total simulated time of the run, in the model's declared Time unit. "
                "The run ends here — scheduled times beyond the duration are never "
                "reached.",
    "save_interval": "Spacing of the regularly-saved frames (one every interval, up to "
                     "the duration). The saved set is the UNION of this grid, the extra "
                     "save times, the stage times, and every series' own breakpoints.",
    "stage_1": "Rapid-drawdown STAGE 1 time: the saved frame whose pore pressures seed "
               "the first drawdown stage of an LEM/FEM run (u = seep). Leave BOTH "
               "stages blank for a plain transient run with no drawdown coupling.",
    "stage_2": "Rapid-drawdown STAGE 2 time — must be later than Stage 1. Set BOTH "
               "stage times, or neither.",
    "stability_time": "Which instant an LEM or FEM run with u = seep reads its pore "
                      "pressures from. It selects a frame out of the transient solution; it "
                      "does not change it. Leave it blank and a run reads the LAST "
                      "saved frame. The Run LEM and Run FEM dialogs set it too — this "
                      "is the same value.",
    "time": "The shared time axis for every series (ascending, in the Time unit). A "
            "REPEATED time is an instantaneous step: the series jumps to the new value "
            "at that instant (right-continuous), drawn as a vertical segment on the plot.",
    "series": "This series' value at the row's time. Blank = no breakpoint here; the "
              "series is linearly interpolated between its own defined points. Each "
              "named series drives any seep BC head/flux VALUE cell that contains its "
              "name (a time-varying boundary condition).",
    "series_name": "Name of this time series. A seep BC value cell holding this exact "
                   "name is driven by the series (a time-varying BC). A blank name "
                   "column is unused.",
    "save_times": "Extra explicit times to save a frame at, beyond the save-interval "
                  "grid — e.g. a specific instant of interest.",
}


class TransientDialog(QDialog):
    """Editor for the transient-seepage (``tseep``) inputs: run controls (duration,
    save interval, rapid-drawdown stage times, the stability time), the
    extra-save-times list, and the
    time-series table (a shared time axis plus up to five named series whose values
    drive the seep BC value cells that name them). A live plot beside the table draws
    every defined series versus time — markers at the breakpoints, linear between,
    stage times as reference lines — and updates as the tables are edited.

    There is no enable toggle: blank fields already mean "no transient data" — the
    writer emits a blank tseep sheet and the file loads steady, round-tripping
    untouched — and the steady-vs-transient RUN choice lives on the Run Seepage
    dialog. :meth:`result_tseep` therefore returns ``None`` for an all-blank editor,
    matching the fileio parser exactly (series aligned to the time axis with ``None``
    gaps; an all-blank sheet collapses to ``None``).

    Layout: the LEFT column is one time-data block — series names on top, then the
    series table and the extra-save-times list side by side, the block as wide as
    the table needs to show its time column and every series column in full. The
    RIGHT column stacks the five run-control fields (duration, save interval, stage
    times, stability time) at the top with the series plot below them."""

    def __init__(self, tseep, slope_data, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Transient seepage")
        self.resize(1080, 620)
        self._unit_labels = _unit_labels_for(slope_data)
        # Which series drive which kind of boundary, read off the seep BC set: a
        # series named in a head value is a length, one named in a flux value is a
        # Darcy velocity. The plot reads each against its own y-axis — a schedule of
        # rain is not measured in meters (see _draw_plot).
        self._series_kinds = {}
        for _key, _kind in (("specified_heads", "length"),
                            ("specified_fluxes", "k")):
            for _b in ((slope_data or {}).get("seepage_bc") or {}).get(_key, []) or []:
                _v = _b.get("head" if _kind == "length" else "flux")
                if isinstance(_v, str) and _v.strip():
                    self._series_kinds.setdefault(_v.strip(), set()).add(_kind)
        # The model's height, which a series no BC names yet is sized against
        # (_series_is_flux); 0 with no geometry to measure.
        from .vertex_edit import model_vertices
        _ys = [p[1] for p in model_vertices(slope_data)]
        self._model_height = (max(_ys) - min(_ys)) if _ys else 0.0
        self._preview = None            # so an early schedule() is safe
        self._populating = True
        tseep = tseep or {}

        layout = QVBoxLayout(self)
        layout.addWidget(_help_label(
            "Transient (time-dependent) seepage. Define the run duration and save "
            "schedule, the optional rapid-drawdown stage times, and one or more named "
            "time series (a shared time axis with a value per series). A seep BC value "
            "cell that names a series is driven by it — a time-varying boundary "
            "condition. With no times or values entered the model stays steady. The "
            "plot previews the series as you edit."))

        # --- run controls (built here; placed at the TOP of the right column) ---
        controls_widget = QWidget()
        controls = QFormLayout(controls_widget)
        controls.setContentsMargins(0, 0, 0, 0)
        # At the left of their column, labels flush left (the macOS style would
        # center the form and right-align its labels), and the fields at their own
        # width on every platform (other styles would stretch them across the plot).
        controls.setFormAlignment(Qt.AlignLeft | Qt.AlignTop)
        controls.setLabelAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        controls.setFieldGrowthPolicy(QFormLayout.FieldsStayAtSizeHint)
        self._duration = QLineEdit(_tseep_fmt(tseep.get("duration")))
        self._duration.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        self._save_interval = QLineEdit(_tseep_fmt(tseep.get("save_interval")))
        self._save_interval.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        self._stage_1 = QLineEdit(_tseep_fmt(tseep.get("stage_1")))
        self._stage_1.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        self._stage_2 = QLineEdit(_tseep_fmt(tseep.get("stage_2")))
        self._stage_2.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        self._stability_time = QLineEdit(_tseep_fmt(tseep.get("stability_time")))
        tlab = f" ({self._unit_labels['time']})" if (self._unit_labels
                                                     and self._unit_labels.get("time")) else ""
        for lbl, w, key in (("Duration" + tlab, self._duration, "duration"),
                            ("Save interval" + tlab, self._save_interval, "save_interval"),
                            ("Stage 1 time" + tlab, self._stage_1, "stage_1"),
                            ("Stage 2 time" + tlab, self._stage_2, "stage_2"),
                            ("Stability time" + tlab, self._stability_time,
                             "stability_time")):
            w.setToolTip(TSEEP_HELP[key])
            controls.addRow(lbl, w)

        # --- main split: time-data block (left) | controls + plot (right) ---
        split = QSplitter(Qt.Horizontal)

        # LEFT — one time-data block: series names on top, then the series table and
        # the extra-save-times list side by side (save times to the right of the last
        # series column), so the whole left column reads as one time-data unit.
        series_group = QGroupBox("Time series")
        sgl = QVBoxLayout(series_group)
        names_row = QHBoxLayout()
        names_row.addWidget(QLabel("Series names:"))
        self._name_edits = []
        existing = list((tseep.get("series") or {}).keys())
        for i in range(_TSEEP_N_SERIES):
            if i < len(existing):
                name = existing[i]
            else:
                # Empty slots carry the input template's default header names
                # (tseep sheet row 2: t1..t5); a default that collides with a
                # loaded series name stays blank instead.
                default = f"t{i + 1}"
                name = default if default not in existing else ""
            e = QLineEdit(name)
            e.setToolTip(TSEEP_HELP["series_name"])
            e.setPlaceholderText(f"t{i + 1}")
            self._name_edits.append(e)
            names_row.addWidget(e)
        sgl.addLayout(names_row)

        tables_row = QHBoxLayout()

        series_col = QVBoxLayout()
        times = list(tseep.get("times") or [])
        series_vals = tseep.get("series") or {}
        n_rows = max(len(times) + 2, 8)
        self._series_table = _TabGrowsTable(n_rows, 1 + _TSEEP_N_SERIES)
        _spreadsheet_manners(self._series_table)
        self._series_table.setMinimumHeight(220)   # show several breakpoints at once
        self._sync_series_headers()
        for r, t in enumerate(times):
            self._series_table.setItem(r, 0, QTableWidgetItem(_tseep_fmt(t)))
            for c, name in enumerate(existing):
                vals = series_vals.get(name) or []
                v = vals[r] if r < len(vals) else None
                if v is not None:
                    self._series_table.setItem(r, c + 1, QTableWidgetItem(_tseep_fmt(v)))
        series_col.addWidget(self._series_table, 1)
        srow = QHBoxLayout()
        add_s = QPushButton("Add time")
        add_s.clicked.connect(lambda: self._add_table_row(self._series_table))
        rem_s = QPushButton("Remove time")
        rem_s.clicked.connect(lambda: self._remove_table_rows(self._series_table))
        _same_width(add_s, rem_s)
        srow.addWidget(add_s)
        srow.addWidget(rem_s)
        srow.addStretch(1)
        series_col.addLayout(srow)
        tables_row.addLayout(series_col, 1)
        self._series_buttons = (add_s, rem_s)

        # Extra save times — a TALL vertical list immediately to the right of the
        # series table (no longer a short bottom strip), so more rows are visible.
        save_group = QGroupBox("Extra save times")
        save_group.setMaximumWidth(170)
        svl = QVBoxLayout(save_group)
        save_times = list(tseep.get("save_times") or [])
        self._save_table = _TabGrowsTable(max(len(save_times) + 1, 8), 1)
        _spreadsheet_manners(self._save_table)
        # Its one column fills the list's width (no empty strip beside it).
        self._save_table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.Stretch)
        self._save_table.setHorizontalHeaderLabels(["save time"])
        self._save_table.horizontalHeaderItem(0).setToolTip(TSEEP_HELP["save_times"])
        for r, v in enumerate(save_times):
            self._save_table.setItem(r, 0, QTableWidgetItem(_tseep_fmt(v)))
        svl.addWidget(self._save_table, 1)
        vrow = QHBoxLayout()
        add_v = QPushButton("Add time")
        add_v.clicked.connect(lambda: self._add_table_row(self._save_table))
        rem_v = QPushButton("Remove time")
        rem_v.clicked.connect(lambda: self._remove_table_rows(self._save_table))
        _same_width(add_v, rem_v)
        vrow.addWidget(add_v)
        vrow.addWidget(rem_v)
        vrow.addStretch(1)               # left-aligned at their own width (1043a)
        # Add / Remove sit under the box, as Add row / Remove selected sit under
        # the series table: the two columns end together, so the two rows of
        # buttons are one line (inside the box they sat higher by its frame and
        # margin).
        save_col = QVBoxLayout()
        save_col.addWidget(save_group, 1)
        save_col.addLayout(vrow)
        tables_row.addLayout(save_col)
        self._save_buttons = (add_v, rem_v)
        # The box keeps the width it asks for (up to its cap), so the series table
        # beside it is the one that sets the block's width.
        save_group.ensurePolished()
        save_group.setMinimumWidth(min(save_group.sizeHint().width(),
                                       save_group.maximumWidth()))

        sgl.addLayout(tables_row, 1)
        split.addWidget(series_group)

        # RIGHT — run controls stacked at the top, series plot beneath them.
        right = QWidget()
        rv = QVBoxLayout(right)
        # The controls start level with the Time series box's frame, below its
        # title: the frame's top as the style draws it.
        series_group.ensurePolished()
        gb_opt = QStyleOptionGroupBox()
        series_group.initStyleOption(gb_opt)
        frame_top = series_group.style().subControlRect(
            QStyle.CC_GroupBox, gb_opt, QStyle.SC_GroupBoxFrame, series_group).top()
        rv.setContentsMargins(0, frame_top, 0, 0)
        rv.addWidget(controls_widget)
        from .canvas import PreviewPane
        # A time series, not a section: no model coordinates to show, and a chart
        # (nav=False): no toolbar, zoom or pan.
        self._preview = PreviewPane(self._draw_plot, dxf=False, coords=False, hand=False,
                                    nav=False,
                                    caption="Series value vs time. Markers are the "
                                            "defined breakpoints; dotted lines hold "
                                            "the first and last values to the start "
                                            "and end of the run; stage times show as "
                                            "dashed reference lines.")
        rv.addWidget(self._preview, 1)
        split.addWidget(right)
        # The time-data block keeps its width and the controls-and-plot column
        # takes the rest, so dragging the dialog wider grows the plot.
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setCollapsible(0, False)
        layout.addWidget(split, 1)
        self._split = split
        self._series_group = series_group
        self._fit_series_table()

        _ok_cancel(self, layout)
        attach_help(self, TSEEP_HELP, self._help_resolver)
        self._series_table.currentCellChanged.connect(self._on_series_cell)

        # Wire live updates AFTER the initial population so building fires nothing.
        self._populating = False
        for w in (self._duration, self._save_interval, self._stage_1, self._stage_2):
            w.textChanged.connect(self._schedule)
        for i, e in enumerate(self._name_edits):
            e.textChanged.connect(self._sync_series_headers)
            e.textChanged.connect(self._schedule)
        self._series_table.itemChanged.connect(self._schedule)
        self._save_table.itemChanged.connect(self._schedule)
        # A longer name or number, or a row number with one more digit, widens the
        # table, and the block with it.
        self._series_table.itemChanged.connect(self._fit_series_table)
        # (After the row headers have taken the new row count: the next pass.)
        for sig in (self._series_table.model().rowsInserted,
                    self._series_table.model().rowsRemoved):
            sig.connect(lambda *_: QTimer.singleShot(0, self, self._fit_series_table))

        def _layout(width):
            # The time-data block at the width it needs (the series table in full,
            # Extra save times beside it); the plot takes the rest.
            m = layout.contentsMargins()
            _split_rest(split, [series_group.minimumSizeHint().width()], width,
                        (m.left(), m.right()))

        self._geometry = _EditorGeometry(self, self.windowTitle(),
                                         lambda: {"main": split})
        self._geometry.open(parent, (self.width(), self.height()), _layout)
        self._preview.refresh_now()

    # --- helpers ------------------------------------------------------
    @staticmethod
    def _cell_text(table, r, c):
        it = table.item(r, c)
        return it.text() if it is not None else ""

    def _sync_series_headers(self, *_):
        labels = ["time"]
        for i, e in enumerate(self._name_edits):
            nm = e.text().strip()
            labels.append(nm if nm else f"(t{i + 1})")
        self._series_table.setHorizontalHeaderLabels(labels)
        h0 = self._series_table.horizontalHeaderItem(0)
        if h0 is not None:
            h0.setToolTip(TSEEP_HELP["time"])
        for c in range(1, 1 + _TSEEP_N_SERIES):
            hi = self._series_table.horizontalHeaderItem(c)
            if hi is not None:
                hi.setToolTip(TSEEP_HELP["series_name"])
        if getattr(self, "_series_group", None) is not None:
            self._fit_series_table()

    def _fit_series_table(self, *_):
        """Fit the series table's columns to their headers and numbers
        (:func:`_fit_columns`), and hold the table at least as wide as all of them
        plus the row-number gutter, the frame and the scroll bar it reserves, so
        the time column and every series column show in full with no sideways
        scrolling. The time-data block's minimum follows (the table, Extra save
        times beside it, the margins), and the splitter never gives it less, at
        the opening size or a remembered one."""
        t = self._series_table
        cols = _fit_columns(t, set(range(t.columnCount())))
        # The scroll bar as the table lays it out (its own size hint), reserved
        # whether or not the rows need it yet, so adding rows never takes it out of
        # the columns.
        t.setMinimumWidth(cols + t.verticalHeader().sizeHint().width()
                          + 2 * t.frameWidth()
                          + t.verticalScrollBar().sizeHint().width())

    def _add_table_row(self, table):
        table.insertRow(table.rowCount())
        self._schedule()

    def _remove_table_rows(self, table):
        rows = sorted({ix.row() for ix in table.selectedIndexes()}, reverse=True)
        for r in rows:
            table.removeRow(r)
        self._schedule()

    def _schedule(self, *_):
        if not self._populating and self._preview is not None:
            self._preview.schedule()

    # --- help strip ----------------------------------------------------
    def _help_resolver(self, widget):
        direct = {self._duration: "duration",
                  self._save_interval: "save_interval", self._stage_1: "stage_1",
                  self._stage_2: "stage_2"}
        if widget in direct:
            return direct[widget]
        if widget in self._name_edits:
            return "series_name"
        w = widget
        while w is not None:
            if w is self._series_table:
                return "time" if self._series_table.currentColumn() == 0 else "series"
            if w is self._save_table:
                return "save_times"
            w = w.parentWidget()
        return None

    def _on_series_cell(self, row, col, *_):
        # Arrow-key nav moves the current cell without a focus change; push the help.
        if getattr(self, "_help_strip", None) is not None:
            key = "time" if col == 0 else "series"
            self._help_strip.set_help(TSEEP_HELP.get(key, ""))

    # --- live plot -----------------------------------------------------
    def _pending_rows(self):
        rows = []
        for r in range(self._series_table.rowCount()):
            t = _tseep_optf(self._cell_text(self._series_table, r, 0))
            if t is None:
                continue
            vals = [_tseep_optf(self._cell_text(self._series_table, r, c + 1))
                    for c in range(_TSEEP_N_SERIES)]
            rows.append((t, vals))
        return rows

    def _series_is_flux(self, name, values):
        """True for a series read against the flux axis (a Darcy velocity, in the k
        unit). A series a seep BC names is what the BCs make it: a flux when every
        BC naming it is a flux, else a head (a length: a head or reservoir BC, or
        named both ways). A series no BC names yet is guessed from its size against
        the model's height (_TSEEP_FLUX_GUESS_FRACTION); with no geometry to measure,
        a head."""
        kinds = self._series_kinds.get(name)
        if kinds:
            return kinds == {"k"}
        return (self._model_height > 0 and max(abs(v) for v in values)
                < _TSEEP_FLUX_GUESS_FRACTION * self._model_height)

    def _draw_plot(self, ax):
        """Every named series with values, against time. Heads and fluxes do not
        share a dimension, so they do not share a y-axis: with both present, the
        head series are read on the left axis in the length unit and the flux
        series on a right axis in the k unit. With one kind only, it has the left
        axis to itself. A series no BC names yet takes the axis its size suggests
        (_series_is_flux) and is marked "(no BC)" in the legend. Each series keeps
        its column's color, and one legend covers both axes.

        The run holds a series' first value before its first breakpoint and its
        last after its last (xslope.seep._eval_series), so each series goes on, as
        a dotted line, from the run's start (time 0) to its first breakpoint and
        from its last to the run's end: the Duration, or with none the latest time
        entered. Dotted, so the held parts read apart from the entered ones and
        from the dashed stage-time lines."""
        ul = self._unit_labels or {}
        t_unit = f" ({ul['time']})" if ul.get("time") else ""
        ax.set_xlabel(f"Time{t_unit}")
        ax.grid(True, alpha=0.3)
        rows = self._pending_rows()
        names = [e.text().strip() for e in self._name_edits]
        drawn = []                  # (column, name, times, values, is_flux)
        for c in range(_TSEEP_N_SERIES):
            nm = names[c]
            if not nm:
                continue
            pts = [(t, vals[c]) for t, vals in rows if vals[c] is not None]
            if pts:
                ys = [p[1] for p in pts]
                drawn.append((c, nm, [p[0] for p in pts], ys,
                              self._series_is_flux(nm, ys)))

        def unit(key):
            return f" ({ul[key]})" if ul.get(key) else ""

        heads = [d for d in drawn if not d[4]]
        fluxes = [d for d in drawn if d[4]]
        flux_ax = ax.twinx() if (heads and fluxes) else ax
        if heads:
            ax.set_ylabel("Head" + unit("length"))
        elif not fluxes:
            ax.set_ylabel("Series value")
        if fluxes:
            flux_ax.set_ylabel("Flux" + unit("k"))
        run_end = _tseep_optf(self._duration.text())
        if run_end is None or run_end <= 0:
            run_end = max((t for t, _ in rows), default=None)
        lines = []
        for c, nm, xs, ys, is_flux in drawn:
            label = nm if self._series_kinds.get(nm) else f"{nm} (no BC)"
            target = flux_ax if is_flux else ax
            line, = target.plot(xs, ys, marker="o", ms=4, lw=1.5, color=f"C{c}",
                                label=label)
            lines.append(line)
            if xs[0] > 0:
                target.plot([0, xs[0]], [ys[0], ys[0]], ls=":", lw=1.5,
                            color=f"C{c}")
            if run_end is not None and run_end > xs[-1]:
                target.plot([xs[-1], run_end], [ys[-1], ys[-1]], ls=":", lw=1.5,
                            color=f"C{c}")
        any_series = bool(lines)
        # Rapid-drawdown stage times as dashed reference lines. Two stages close
        # together on a long run (a 50-day drawdown in a 1000-day run) would print
        # their labels over each other, so the second then goes a line lower.
        stages = []
        for key, lbl in (("_stage_1", "Stage 1"), ("_stage_2", "Stage 2")):
            v = _tseep_optf(getattr(self, key).text())
            if v is not None:
                ax.axvline(v, color="crimson", ls="--", lw=1.0)
                stages.append((v, lbl))
        x0, x1 = ax.get_xlim()
        span = abs(x1 - x0) or 1.0
        for i, (v, lbl) in enumerate(stages):
            close = i > 0 and abs(v - stages[i - 1][0]) / span < 0.12
            ax.annotate(lbl, xy=(v, 1.0), xycoords=("data", "axes fraction"),
                        xytext=(3, -14 if close else -3), textcoords="offset points",
                        ha="left", va="top", fontsize=8, color="crimson")
        if any_series:
            # On the top axes (the right one when there are two), so it draws over
            # every line, listing them in column order. Its "best" spot is chosen
            # from the lines of its own axes only, so with two axes the left one's
            # lines (heads, their held parts, the stage times) are added to the
            # right one as hidden copies, in their own coordinates: the legend then
            # keeps off them too.
            if flux_ax is not ax:
                from matplotlib.lines import Line2D
                for ln in list(ax.lines):
                    flux_ax.add_artist(Line2D(ln.get_xdata(), ln.get_ydata(),
                                              transform=ln.get_transform(),
                                              visible=False))
            flux_ax.legend(lines, [ln.get_label() for ln in lines], fontsize=8,
                           loc="best")
        else:
            ax.text(0.5, 0.5, "Enter time/value rows under a named series to plot it",
                    transform=ax.transAxes, ha="center", va="center", color="gray")

    # --- result --------------------------------------------------------
    def result_tseep(self):
        """Reconstruct the tseep dict (or ``None`` for an all-blank editor), matching
        the fileio parser: series aligned to the time axis with ``None`` gaps; a series
        registered only when it has a non-blank name AND at least one value."""
        rows = self._pending_rows()
        times = [t for t, _ in rows]
        names = [e.text().strip() for e in self._name_edits]
        series = {}
        for c in range(_TSEEP_N_SERIES):
            nm = names[c]
            col_vals = [vals[c] for _, vals in rows]
            if nm and any(v is not None for v in col_vals):
                series[nm] = col_vals
        save_times = []
        for r in range(self._save_table.rowCount()):
            v = _tseep_optf(self._cell_text(self._save_table, r, 0))
            if v is not None:
                save_times.append(v)
        duration = _tseep_optf(self._duration.text())
        save_interval = _tseep_optf(self._save_interval.text())
        stage_1 = _tseep_optf(self._stage_1.text())
        stage_2 = _tseep_optf(self._stage_2.text())
        stability_time = _tseep_optf(self._stability_time.text())
        # Mirror the parser's "present but all-blank -> None (steady)".
        if not (times or series or save_times
                or any(v is not None for v in (duration, save_interval, stage_1,
                                               stage_2, stability_time))):
            return None
        return {"times": times, "series": series, "duration": duration,
                "save_interval": save_interval, "save_times": save_times,
                "stage_1": stage_1, "stage_2": stage_2,
                "stability_time": stability_time}

    def accept(self):
        from PySide6.QtWidgets import QMessageBox
        ts = self.result_tseep()
        if ts is not None:
            times = ts["times"]
            if any(b < a for a, b in zip(times, times[1:])):
                QMessageBox.warning(self, "Transient seepage",
                                    "Times must be in ascending order (equal "
                                    "consecutive times are allowed — they define an "
                                    "instantaneous step).")
                return
            names = [e.text().strip() for e in self._name_edits if e.text().strip()]
            if len(names) != len(set(names)):
                QMessageBox.warning(self, "Transient seepage",
                                    "Series names must be unique.")
                return
            s1, s2 = ts["stage_1"], ts["stage_2"]
            if (s1 is None) != (s2 is None):
                QMessageBox.warning(self, "Transient seepage",
                                    "Set BOTH rapid-drawdown stage times, or neither.")
                return
            if s1 is not None and s2 is not None and s1 >= s2:
                QMessageBox.warning(self, "Transient seepage",
                                    "Stage 1 time must be less than Stage 2 time.")
                return
            st, dur = ts["stability_time"], ts["duration"]
            if st is not None and dur is not None and not (0 < st <= dur):
                QMessageBox.warning(
                    self, "Transient seepage",
                    "The stability time must be greater than 0 and no later than the "
                    "run duration — the run never reaches an instant outside it.")
                return
        super().accept()


class TransientEditor(CategoryEditor):
    label = "Transient"

    def build(self, slope_data, parent):
        return TransientDialog(slope_data.get("tseep"), slope_data, parent)

    def apply(self, slope_data, dlg):
        ts = dlg.result_tseep()
        if ts is None:
            slope_data.pop("tseep", None)
        else:
            slope_data["tseep"] = ts


CATEGORY_EDITORS = {
    "global": GlobalEditor(),
    "materials": MaterialsEditor(),
    "circles": CirclesEditor(),
    "non_circ": NonCircEditor(),
    "piezo": PiezoEditor(),
    "dloads": DloadsEditor(),
    "seep_bc": SeepBcEditor(),
    "piles": PilesEditor(),
    "reinforce": ReinforcementEditor(),
    "joints": JointsEditor(),
    "line_loads": LineLoadsEditor(),
    "profile": ProfileEditor(),
    "polygons": PolygonEditor(),
    "transient": TransientEditor(),
}
