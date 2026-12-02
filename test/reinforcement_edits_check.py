"""What happens to a model when its reinforcement is EDITED.

Three ways an edit to the reinforce sheet used to be absorbed instead of applied,
each of them silent:

* A ``Dir`` or ``Appl`` outside the vocabulary. The slicer tested these with
  ``== "tangent"`` and ``== "active"`` and took the other branch for everything
  else, so ``Dir = 0.0`` was applied AXIALLY and a nonsense ``Appl`` as PASSIVE
  capacity -- a different force at a different inclination, reported as if it
  were the model that had been asked for.

* Clearing the lines. ``reinforce_lines`` is DERIVED from
  ``reinforcement_lines``; the slicer fell back to the derived list whenever the
  source was empty, so deleting every reinforcement row left the analysis
  reinforced by the point lists built before the deletion.

* Saving the file. ``Dir`` and ``Appl`` are filled in the sheet by a VLOOKUP on
  ``Type``, and the two columns are one shared-formula group each -- the formula
  itself lives on the master cell at H3/I3 and every row below holds a
  back-reference. Writing a literal into the master deleted the only copy, and
  Dir rows 9-22 read back as a bare ``'='``.

* Clearing a cell in Studio's reinforcement editor. Tres, Lp1/Lp2, Spacing, Tmax,
  E and Area were plain numbers there, so a cleared cell came back 0.0 where an
  empty workbook cell reads blank: "clear the Tres column" (Tutorial FEM-2) made
  every layer rupture brittly instead of holding its capacity, a cleared Lp made a
  fully anchored end out of a missing length, and a cleared Spacing was refused
  as zero where a blank means a continuous sheet.

* Spacing in Studio's reinforcement editor (issue #5). The editor showed the per
  unit width capacities the loader had made, under per-element labels, and
  divided nothing on OK, so a changed Spacing had no effect and a Tmax typed per
  nail was analyzed per unit width.

Each leg asserts the fix AND the behavior it must not have disturbed: a blank
still takes the documented default, a model that carries no source key at all
still runs the legacy point-list path, and a row whose Dir/Appl are exactly what
its Type derives is saved as the Type alone with the formula left in place.
"""

import os
import sys
import tempfile
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# Every Studio window, editor or dialog this builds reads and writes Studio's
# machine-wide settings store; it gets a scratch one (tools/studio_settings.py).
from tools import studio_settings                      # noqa: E402

REINF_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          'docs', 'lem', 'files', 'xslope_reinforce.xlsx')
TEMPLATE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        'docs', 'inputs', 'input_template.xlsx')
#: Tutorial FEM-2's completed model: six geogrid layers with E, Area, Lp1/Lp2 and
#: Tres = 600 filled, which is what the page's "clear the Tres column" starts from.
FEM02_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          'docs', 'tutorials', 'files', 'xslope_reinforced_slope.xlsx')

#: Soil nails entered per nail with Spacing 1.15: the model the Spacing leg edits.
NAIL_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                         'docs', 'inputs', 'slope', 'xslope_nail_axial.xlsx')

#: The reinforce sheet's terms entered per element and divided by Spacing at load.
PER_ELEMENT = ('t_max', 't_res', 'tend1', 'tend2', 'area')

#: The Dir column's shared-formula group spans H3:H22 (Appl's spans I3:I22), so
#: rows 9-22 are the ones no reinforcement row of the test file reaches: they are
#: only ever formulas, and are where an orphaned group shows up.
UNTOUCHED_ROWS = (9, 15, 22)


def _model():
    from xslope.fileio import load_slope_data
    return load_slope_data(REINF_FILE)


def _slices(slope_data):
    """The slice table on the model's first circle.

    ``check_inputs=False`` is deliberate: the preflight refuses a bad vocabulary
    before the engine sees it, and this check is about what the ENGINE does when
    it is handed one anyway (an importer, a sweep, a model assembled in memory).
    """
    from xslope.slice import generate_slices
    _, (df, _fs) = generate_slices(slope_data, circle=slope_data['circles'][0],
                                   num_slices=40, check_inputs=False, debug=False)
    return df


def _reinforcement_force(slope_data):
    """Total active reinforcement pull the slices carry, in one number: the slice
    table's p_active, every active line's force in any direction. (Since a tangent
    force acts along the slip surface at its crossing, the slicer carries it in the
    pa_ component sums and leaves the old tangent column p at zero.)"""
    return float(_slices(slope_data)['p_active'].sum())


def _reinforcement_direction(slope_data):
    """The active pull's x and y components summed over the slices, which tell a
    tangent force from an axial one."""
    df = _slices(slope_data)
    return float(df['pa_cx'].sum()), float(df['pa_cy'].sum())


def _vocabulary_leg():
    """A Dir or Appl that is not a word from the vocabulary must stop the run."""
    failures = []
    for key, value, expect in (('dir', 0.0, 'Dir'), ('dir', 'sideways', 'Dir'),
                               ('appl', 0.0, 'Appl'), ('appl', 'later', 'Appl')):
        sd = _model()
        for r in sd['reinforcement_lines']:
            r[key] = value
        try:
            _reinforcement_force(sd)
        except ValueError as exc:
            text = str(exc)
            if expect not in text or repr(value) not in text:
                failures.append(f"{key}={value!r}: refused, but the message names "
                                f"neither the field nor the value: {text[:90]!r}")
            if "'Line 1'" not in text:
                failures.append(f"{key}={value!r}: refused without naming the row: "
                                f"{text[:90]!r}")
        else:
            failures.append(f"{key}={value!r} was accepted and applied silently")

    # A blank still means "take the documented default" -- the vocabulary guard
    # must not have turned an empty cell into an error.
    sd = _model()
    reference = _reinforcement_force(_model())
    for r in sd['reinforcement_lines']:
        r['dir'] = None
        r['appl'] = ''
    try:
        blank = _reinforcement_force(sd)
    except ValueError as exc:
        failures.append(f"a blank Dir/Appl was refused: {str(exc)[:90]!r}")
    else:
        if abs(blank - reference) > 1e-9:
            failures.append(f"a blank Dir/Appl no longer defaults to tangent/active: "
                            f"{blank} vs {reference}")
        got, want = _reinforcement_direction(sd), _reinforcement_direction(_model())
        if max(abs(g - w) for g, w in zip(got, want)) > 1e-9:
            failures.append(f"a blank Dir no longer defaults to tangent: active pull "
                            f"components {got} vs {want}")
    return failures


def _cleared_lines_leg():
    """An explicit empty reinforcement list must mean NO reinforcement."""
    failures = []
    reference = _reinforcement_force(_model())
    if reference <= 0.0:
        return [f"the fixture carries no reinforcement force to remove ({reference})"]

    # The source is emptied and the DERIVED list is deliberately left in place:
    # that is exactly the state an edit produces, and the state the slicer used
    # to fall back into.
    sd = _model()
    sd['reinforcement_lines'] = []
    if not sd.get('reinforce_lines'):
        failures.append("the fixture's derived reinforce_lines were already empty, "
                        "so this leg proves nothing")
    cleared = _reinforcement_force(sd)
    if cleared != 0.0:
        failures.append(f"clearing reinforcement_lines left {cleared} of "
                        f"reinforcement force in the slices (was {reference})")

    # ensure_reinforce_pullout is where a model on its way into an engine is
    # brought up to date; it must clear the derived list too, since the canvas
    # and the report read that one.
    from xslope.fileio import ensure_reinforce_pullout
    sd = _model()
    sd['reinforcement_lines'] = []
    ensure_reinforce_pullout(sd)
    if sd.get('reinforce_lines'):
        failures.append(f"{len(sd['reinforce_lines'])} derived reinforce_lines "
                        f"survived an emptied source list")

    # The legacy point-list path is for models that carry no source key at all,
    # and must still work.
    sd = _model()
    del sd['reinforcement_lines']
    legacy = _reinforcement_force(sd)
    if legacy <= 0.0:
        failures.append(f"a hand-built model carrying only reinforce_lines lost its "
                        f"reinforcement ({legacy})")
    return failures


def _formula_cells(path):
    """{cell: formula or value} for the reinforce sheet's Dir and Appl columns."""
    import openpyxl
    wb = openpyxl.load_workbook(path)
    ws = wb['reinforce']
    out = {}
    for col in ('G', 'H', 'I'):
        for row in range(3, 23):
            out[f'{col}{row}'] = ws[f'{col}{row}'].value
    wb.close()
    return out


def _round_trip(slope_data):
    from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
    tmp = tempfile.NamedTemporaryFile(suffix='.xlsx', delete=False).name
    try:
        save_slope_data_to_xlsx(slope_data, tmp, template=TEMPLATE)
        return load_slope_data(tmp), _formula_cells(tmp)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def _saved_file_leg():
    """A saved file with reinforcement rows must reload, and keep its formulas."""
    failures = []
    fields = ('x1', 'y1', 'x2', 'y2', 't_max', 'lp1', 'lp2', 'type', 'dir', 'appl')

    def _compare(before, after, tag):
        if len(before) != len(after):
            failures.append(f"{tag}: {len(before)} line(s) saved, {len(after)} reloaded")
            return
        for i, (b, a) in enumerate(zip(before, after)):
            for f in fields:
                if isinstance(b[f], float):
                    same = abs(b[f] - a[f]) <= 1e-9
                else:
                    same = b[f] == a[f]
                if not same:
                    failures.append(f"{tag}: line {i + 1} {f} {b[f]!r} -> {a[f]!r}")

    def _formulas_intact(cells, tag, skip_rows=()):
        for cell, value in cells.items():
            row = int(cell[1:])
            if cell[0] == 'G' or row in skip_rows:
                continue
            if not isinstance(value, str) or not value.startswith('='):
                failures.append(f"{tag}: {cell} is no longer a formula ({value!r})")
            elif 'VLOOKUP' not in value:
                failures.append(f"{tag}: {cell} lost its formula body ({value!r}) -- "
                                f"the shared group was orphaned")

    # 1. Dir/Appl exactly as the Type derives them: written as the Type alone,
    #    with every derived cell in both columns left to the formula.
    sd = _model()
    reloaded, cells = _round_trip(sd)
    _compare(sd['reinforcement_lines'], reloaded['reinforcement_lines'], 'preset')
    _formulas_intact(cells, 'preset')

    # 2. Dir/Appl OVERRIDDEN. The two override cells become literals -- that is
    #    what an override is -- and every row the override does not occupy keeps
    #    a working formula rather than a back-reference to a deleted master.
    sd = _model()
    n = len(sd['reinforcement_lines'])
    for r in sd['reinforcement_lines']:
        r['dir'] = 'axial'
        r['appl'] = 'passive'
    reloaded, cells = _round_trip(sd)
    _compare(sd['reinforcement_lines'], reloaded['reinforcement_lines'], 'override')
    _formulas_intact(cells, 'override', skip_rows=tuple(range(3, 3 + n)))
    for row in UNTOUCHED_ROWS:
        for col in ('H', 'I'):
            value = cells[f'{col}{row}']
            if value == '=':
                failures.append(f"override: {col}{row} reads back as a bare '=' -- "
                                f"the shared-formula master was deleted")
    for row in range(3, 3 + n):
        if cells[f'H{row}'] != 'Axial' or cells[f'I{row}'] != 'Passive':
            failures.append(f"override: row {row} did not record the override "
                            f"({cells[f'H{row}']!r}, {cells[f'I{row}']!r})")
    return failures


def _unset_fields_leg():
    """Unset numeric fields (None where a number was never given -- an assistant
    edit does this) round-trip as blank cells and slice as zero end tension;
    and a save that fails partway leaves NO file under the model's name."""
    import glob
    from xslope import fileio as F
    failures = []
    sd = _model()
    for r in sd['reinforcement_lines']:
        r['tend1'] = None
        r['tend2'] = None
        r['E'] = None
        r['area'] = None
    try:
        reloaded, _ = _round_trip(sd)
    except Exception as e:                                    # noqa: BLE001
        return [f"unset: the save/load raised {e.__class__.__name__}: {e}"]
    if len(reloaded['reinforcement_lines']) != len(sd['reinforcement_lines']):
        failures.append("unset: reinforcement rows were lost in the round trip")
    try:
        _reinforcement_force(sd)
    except Exception as e:                                    # noqa: BLE001
        failures.append(f"unset: slicing with None end tension raised "
                        f"{e.__class__.__name__}: {e}")

    tmp = tempfile.NamedTemporaryFile(suffix='.xlsx', delete=False).name
    os.unlink(tmp)
    real = F.write_cells_to_xlsx

    def _boom(*a, **k):
        raise RuntimeError("simulated failure mid-write")
    F.write_cells_to_xlsx = _boom
    try:
        try:
            F.save_slope_data_to_xlsx(sd, tmp, template=TEMPLATE)
            failures.append("failed save: the simulated failure did not propagate")
        except RuntimeError:
            pass
    finally:
        F.write_cells_to_xlsx = real
    if os.path.exists(tmp):
        failures.append("failed save: a file was left under the model's name")
        os.unlink(tmp)
    leftovers = glob.glob(tmp + '.writing-*.xlsx')
    if leftovers:
        failures.append(f"failed save: temp file(s) left behind: {leftovers}")
        for f in leftovers:
            os.unlink(f)
    return failures


def _cleared_cells_leg():
    """A cell cleared in Studio's reinforcement editor is stored blank, as an empty
    workbook cell is read, not as 0.0 -- through the editor's apply and a save and
    reload. Driven in the table view, the way FEM-2 clears its Tres column."""
    os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    try:
        from PySide6.QtWidgets import QApplication
    except Exception:                                         # noqa: BLE001
        return []
    QApplication.instance() or QApplication([])
    import contextlib
    import io
    import math
    from xslope.fileio import load_slope_data
    from studio.editors import ReinforcementEditor, _new_reinf

    def blank(v):
        return v is not None and isinstance(v, float) and math.isnan(v)

    failures = []
    with contextlib.redirect_stdout(io.StringIO()):
        sd = load_slope_data(FEM02_FILE)
    rows = sd['reinforcement_lines']
    if not all(float(r['t_res']) > 0 for r in rows):
        return [f"cleared: FEM-2's model no longer carries a Tres on every line "
                f"({[r['t_res'] for r in rows]})"]
    dlg = ReinforcementEditor().build(sd, None)
    dlg.set_view_mode('table')
    col = {f.key: j for j, f in enumerate(ReinforcementEditor.FIELDS)}
    for i in range(len(rows)):
        dlg._table._set_cell_text(i, col['t_res'], '')
    for key in ('lp1', 'spacing', 'E'):
        dlg._table._set_cell_text(0, col[key], '')
    ReinforcementEditor().apply(sd, dlg)
    dlg.deleteLater()

    def _read(model, tag):
        got = model['reinforcement_lines']
        tres = [r.get('t_res') for r in got]
        if not all(blank(v) for v in tres):
            failures.append(f"cleared ({tag}): the cleared Tres column reads {tres}, "
                            f"not blank -- 0 is brittle rupture, blank holds the "
                            f"capacity")
        first = got[0]
        for key, want in (('lp1', 'blank'), ('E', 'blank'), ('spacing', 1.0)):
            v = first.get(key)
            ok = blank(v) if want == 'blank' else (v == want)
            if not ok:
                failures.append(f"cleared ({tag}): a cleared {key} reads {v!r}, "
                                f"not {want!r} as an empty cell does")
        if not all(float(r['t_max']) > 0 for r in got):
            failures.append(f"cleared ({tag}): Tmax was disturbed")

    _read(sd, "in the model")
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            reloaded, _ = _round_trip(sd)
    except Exception as e:                                    # noqa: BLE001
        return failures + [f"cleared: the save/load raised "
                           f"{e.__class__.__name__}: {e}"]
    _read(reloaded, "saved and reopened")
    if not blank(_new_reinf().get('t_res')):
        failures.append(f"cleared: a new line opens with Tres = "
                        f"{_new_reinf().get('t_res')!r}, which is brittle rupture")
    return failures


def _spacing_leg():
    """Studio's reinforcement editor shows and takes the capacities per element,
    as the reinforce sheet does, and divides them by Spacing on OK (issue #5).
    Before, it showed the per-unit-width values the loader had made, labeled per
    element, and stored what was typed as per unit width: a Tmax of 15 per nail at
    Spacing 2 was analyzed as 15 per unit width, not 7.5, and saved as 30.

    The same edit made in Studio and made in the workbook must give the same
    model; an untouched row must come back as it went in."""
    os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    try:
        from PySide6.QtWidgets import QApplication
    except Exception:                                         # noqa: BLE001
        return []
    QApplication.instance() or QApplication([])
    import contextlib
    import io
    import shutil
    import openpyxl
    from xslope.fileio import cell_ref, load_slope_data, write_cells_to_xlsx
    from studio.editors import ReinforcementEditor

    failures = []
    with contextlib.redirect_stdout(io.StringIO()):
        sd = load_slope_data(NAIL_FILE)
    before = [dict(r) for r in sd['reinforcement_lines']]
    if not before or before[0].get('spacing') in (None, 1.0):
        return [f"spacing: {NAIL_FILE} no longer has a Spacing on its first nail"]

    dlg = ReinforcementEditor().build(sd, None)
    dlg.set_view_mode('table')
    col = {f.key: j for j, f in enumerate(ReinforcementEditor.FIELDS)}
    shown = dlg._table._cell_text(0, col['t_max'])
    want = before[0]['t_max'] * before[0]['spacing']
    if abs(float(shown) - want) > 1e-9 * want:
        failures.append(f"spacing: the editor shows Tmax {shown} for a nail the sheet "
                        f"gives {want:g} per element at Spacing {before[0]['spacing']:g}")
    typed = {'t_max': 20.0, 't_res': 6.0, 'tend1': 4.0, 'tend2': 3.0, 'area': 0.002,
             'spacing': 2.0}
    for key, v in typed.items():
        dlg._table._set_cell_text(0, col[key], repr(v))
    ReinforcementEditor().apply(sd, dlg)
    dlg.deleteLater()
    in_studio = sd['reinforcement_lines']

    for key in PER_ELEMENT:
        got, want = in_studio[0][key], typed[key] / typed['spacing']
        if abs(got - want) > 1e-12 * abs(want):
            failures.append(f"spacing: {key} typed as {typed[key]:g} per element at "
                            f"Spacing 2 reads {got!r} in the model, not {want:g}")
    for key in ('t_max', 'spacing'):
        if in_studio[1][key] != before[1][key]:
            failures.append(f"spacing: the untouched second nail's {key} moved from "
                            f"{before[1][key]!r} to {in_studio[1][key]!r}")

    # The same edit, made in the workbook.
    tmp = tempfile.NamedTemporaryFile(suffix='.xlsx', delete=False).name
    try:
        shutil.copyfile(NAIL_FILE, tmp)
        wb = openpyxl.load_workbook(tmp, read_only=True)
        hdr = {str(c.value).strip().lower(): c.column
               for c in next(wb['reinforce'].iter_rows(min_row=2, max_row=2)) if c.value}
        wb.close()
        sheet_key = {'t_max': 'tmax', 't_res': 'tres', 'tend1': 'tend1',
                     'tend2': 'tend2', 'area': 'area', 'spacing': 'spacing'}
        write_cells_to_xlsx(tmp, {'reinforce': {cell_ref(3, hdr[sheet_key[k]]): v
                                                for k, v in typed.items()}})
        with contextlib.redirect_stdout(io.StringIO()):
            in_excel = load_slope_data(tmp)['reinforcement_lines']
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
    for key in PER_ELEMENT + ('spacing',):
        a, b = in_studio[0][key], in_excel[0][key]
        if abs(a - b) > 1e-12 * max(abs(a), abs(b)):
            failures.append(f"spacing: {key} is {a!r} after the Studio edit and {b!r} "
                            f"after the same edit in the workbook")

    # Saved and reopened, the Studio edit is still the same model.
    with contextlib.redirect_stdout(io.StringIO()):
        reloaded, _ = _round_trip(sd)
    got = reloaded['reinforcement_lines'][0]['t_max']
    if abs(got - in_studio[0]['t_max']) > 1e-12 * got:
        failures.append(f"spacing: saved and reopened, Tmax reads {got!r}, "
                        f"not {in_studio[0]['t_max']!r}")
    return failures


def _report_units_leg():
    """The report prints reinforcement Area per unit width, as it holds it (the
    loader divided it by Spacing): m²/m, not a bar's own m². A pile's Area is the
    pile's own section and keeps m²."""
    import contextlib
    import io
    from xslope.fileio import load_slope_data
    from xslope.report import _pile_fields, _reinforcement_fields
    with contextlib.redirect_stdout(io.StringIO()):
        sd = load_slope_data(NAIL_FILE)
    failures = []
    for system, length in (('si', 'm'), ('imperial', 'ft')):
        model = dict(sd, unit_system=system)
        got = _reinforcement_fields(model)['area'][1]
        if got != f"Area ({length}²/{length})":
            failures.append(f"report: reinforcement Area is headed {got!r} in {system}, "
                            f"not 'Area ({length}²/{length})'")
        got = _pile_fields(model)['area'][1]
        if got != f"Area ({length}²)":
            failures.append(f"report: pile Area is headed {got!r} in {system}, "
                            f"not 'Area ({length}²)'")
    return failures


@studio_settings.isolated
def run():
    warnings.simplefilter('ignore')
    if not os.path.exists(REINF_FILE):
        return [f"missing fixture {REINF_FILE}"]
    failures = []
    failures += _vocabulary_leg()
    failures += _cleared_lines_leg()
    failures += _saved_file_leg()
    failures += _unset_fields_leg()
    failures += _cleared_cells_leg()
    failures += _spacing_leg()
    failures += _report_units_leg()
    return failures


if __name__ == '__main__':
    problems = run()
    for p in problems:
        print('FAIL:', p)
    print('OK' if not problems else f'{len(problems)} failure(s)')
    sys.exit(1 if problems else 0)
