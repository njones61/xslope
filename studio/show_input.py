"""Open the input a model check is about: which editor, which row, which cell.

A check's message names its input in words ("Material 2 ('core') has no unit weight
... (Materials table; mat sheet)"). :func:`places` turns a finding into the same
place as the editors know it, for the **Open Materials…** button the checks panel
puts under the message, and :func:`reveal` puts the cursor there once the editor is
open.

:data:`PLACES` says, rule by rule, which editor holds the input and which of its
fields the rule is about. The row is the one the message names: every message that is
about one item leads with that item's label and number, so the two cannot disagree.
Rules with no input to open are in :data:`NO_TABLE`, each under what does answer it.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from typing import Optional


@dataclass(frozen=True)
class Place:
    """One input: ``category`` is a key of ``editors.CATEGORY_EDITORS``, ``select``
    the item in the form that editor's ``build`` takes, ``field`` a field of it and
    ``point`` a row of the item's point table."""

    category: str
    select: object = None
    field: Optional[str] = None
    point: Optional[int] = None


class _P:
    """One editor a rule's input may be in.

    ``fields``: the field the rule is about, or several, of which the message names
    one. ``blank``: of several, the one that is blank or not positive comes first.
    ``named``: this editor only when the message names an item of it. ``stage``: the
    set (0 or 1) or piezometric line, where the rule fixes it."""

    def __init__(self, category, *fields, blank=False, named=False, stage=None):
        self.category = category
        self.fields = fields
        self.blank = blank
        self.named = named
        self.stage = stage


#: "geometry": the editor the model's material zones are entered in, profile lines or
#: polygons.
_GEOMETRY = "geometry"


def _mat(*fields, **kw):
    return (_P("materials", *fields, **kw),)


def _pile(*fields, **kw):
    return (_P("piles", *fields, **kw),)


def _reinf(*fields, **kw):
    return (_P("reinforce", *fields, **kw),)


def _joint(*fields, **kw):
    return (_P("joints", *fields, **kw),)


def _glob(field):
    return (_P("global", field),)


#: A line that is a joint can be on either sheet: the one the message names.
_EITHER_JOINT = (_P("reinforce", "x1", named=True), _P("joints", "x1", named=True))

PLACES = {
    "geometry.none_defined": (_P("profile"), _P("polygons")),
    "geometry.material_missing": (_P(_GEOMETRY, "mat"),),
    "geometry.bottom_elevation_missing": (_P("profile", "max_depth"),),
    "geometry.profile_line_too_short": (_P("profile"),),
    "geometry.profile_line_turns_back": (_P("profile", "point"),),
    "geometry.zones_overlap": (_P(_GEOMETRY),),
    "domain.degenerate_ring": (_P(_GEOMETRY),),

    "water.gamma_water_missing": _glob("gamma_water"),
    "water.ponded_no_dload": (_P("dloads", stage=0),),
    "water.auto_dload_double_count": (_P("dloads"),),
    "water.pool_cut_short": (_P("global", "water_loads"), _P("dloads", stage=0)),
    "water.auto_derivation_empty": (_P("piezo", stage=0), _P("global", "water_loads")),
    "water.seep_pressure_on_free_surface": (_P("seep_bc", stage=0),),
    "water.sources_disagree": (_P("seep_bc", stage=0), _P("piezo", stage=0)),
    "piezo.line_missing": (_P("piezo", stage=0), _P("materials", "u")),
    "piezo.extent_short": (_P("piezo", stage=0),),
    "piezo.no_consumer": (_P("materials", "u"), _P("piezo", stage=0)),
    "piezo.line_too_short": (_P("piezo"),),
    "order.piezo_reversed": (_P("piezo"),),
    "order.piezo_nonmonotonic": (_P("piezo"),),
    "order.dload_reversed": (_P("dloads"),),
    "order.dload_nonmonotonic": (_P("dloads"),),
    "dload.line_too_short": (_P("dloads"),),
    "dload.off_ground_surface": (_P("dloads"),),
    "dload.off_ground_surface_fem": (_P("dloads"),),
    "lload.incomplete": (_P("line_loads", "x", "y", "P"),),
    "lload.magnitude_nonpositive": (_P("line_loads", "P"),),
    "lload.off_ground_surface": (_P("line_loads", "y"),),

    "mat.none_defined": _mat(),
    "mat.u_vocabulary": _mat("u"),
    "mat.unsat_vocabulary": _mat("unsat"),
    "mat.option_vocabulary": _mat("option"),
    "mat.option_missing": _mat("option"),
    "mat.unknown_field": _mat(),
    "mat.gamma_nonpositive": _mat("gamma"),
    "mat.no_shear_strength": _mat("c"),
    "mat.u_on_phi_zero": _mat("u"),
    "mat.cp_zero_strength": _mat("cp"),
    "mat.ratio_zero_strength": _mat("cp"),
    "mat.ratio_above_one": _mat("cp"),
    "mat.ratio_negative": _mat("cp"),
    "mat.ru_zero": _mat("ru"),
    "mat.E_unusable": _mat("E"),
    "mat.E_off_soil_type_band": _mat("E"),
    "mat.nu_unusable": _mat("nu"),
    "mat.nu_implausible": _mat("nu"),
    "mat.tensile_cap_missing": _mat("t_cut"),
    "mat.hb_sci_units": _mat("hb_sci"),
    "mat.hb_params_invalid": _mat("hb_sci", "hb_gsi", "hb_mi", "hb_d"),
    "mat.pow_params_nonpositive": _mat("pow_a", "pow_b", blank=True),
    "mat.strength_negative": _mat("c", "phi"),
    "mat.phi_out_of_range": _mat("phi"),
    "mat.gamma_sat_below_gamma": _mat("gamma_sat"),
    "units.gamma_water_off_band": _glob("gamma_water"),
    "units.material_gamma_off_band": (_P("materials", "gamma"),
                                      _P("global", "unit_system")),
    "units.signals_disagree": (_P("global", "unit_system"), _P("materials", "gamma")),
    "units.time_unit_unknown": _glob("time_unit"),

    "main.seismic_missing": _glob("k_seismic"),
    "main.seismic_magnitude": _glob("k_seismic"),
    "main.seismic_vertical_invalid": _glob("k_vertical"),
    "main.seismic_vertical_magnitude": _glob("k_vertical"),
    "main.crack_water_deeper_than_crack": _glob("tcrack_water"),
    "crack.deeper_than_slope": _glob("tcrack_depth"),
    "crack.under_water": _glob("tcrack_depth"),
    "crack.water_with_tension_cutoff": _glob("tcrack_water"),
    "crack.no_surface_intersection": _glob("tcrack_depth"),
    "crack.ignored_by_fem": _glob("tcrack_depth"),
    "seismic2.no_seismic_coefficient": _glob("k_seismic"),

    "surface.none_defined": (_P("circles"), _P("non_circ")),
    "surface.circle_below_domain_floor": (_P("circles", "Depth"),),
    "surface.circle_daylights_above_center": (_P("circles", "Yo"),),
    "surface.circle_size_missing": (_P("circles", "Option"),),
    "surface.circle_cannot_be_sliced": (_P("circles"),),
    "surface.search_window_reversed": (_P("circles", "search_window"),),
    "surface.movement_vocabulary": (_P("non_circ", "Movement"),),

    "seep_field.no_consumer": _mat("u"),
    "seep_field.mixed_with_piezo": _mat("u"),
    "seep.k1_nonpositive": _mat("k1"),
    "seep.k2_nonpositive": _mat("k2"),
    "seep.k2_greater_than_k1": _mat("k2"),
    "seep.unsat_params_missing": _mat("kr0", "h0", "vg_a", "vg_n"),
    "seep.vg_l_unusual": _mat("vg_l"),
    "seep.no_boundary_conditions": (_P("seep_bc", stage=0),),
    "seep.no_dirichlet": (_P("seep_bc", stage=0),),
    "seep.exit_face_without_head": (_P("seep_bc", stage=0),),
    "seep.no_gradient": (_P("seep_bc", "value", stage=0),),
    "seep.bc_polyline_too_short": (_P("seep_bc"),),
    "seep.bc_value_missing": (_P("seep_bc", "value"),),
    "seep.bc_line_off_boundary": (_P("seep_bc"),),
    "seep.head_line_above_water": (_P("seep_bc"),),
    "seep.set2_reservoir": (_P("seep_bc", "type", stage=1),),
    "seep.set2_time_series": (_P("seep_bc", "value", stage=1),),
    "seep.series_undefined": (_P("seep_bc", "value", stage=0),
                              _P("transient", "series")),
    "tseep.time_unit_missing": _glob("time_unit"),
    "tseep.storage_nonpositive": _mat("Ss", "Sy"),
    "tseep.retention_band_substituted": _mat("h0"),
    "tseep.retention_band_sign": _mat("h0"),
    "tseep.duration_invalid": (_P("transient", "duration"),),
    "tseep.stage_times": (_P("transient", "stage_1", "stage_2"),),
    "tseep.save_times_beyond_duration": (_P("transient", "save_times"),),
    "tseep.reservoir_level_above_line": (_P("seep_bc"),),

    "rapid.stage2_water_missing": (_P("piezo", stage=1),),
    "rapid.stage2_bc_ignored": (_P("seep_bc", stage=1),),
    "rapid.pool_static_between_stages": (_P("seep_bc", "value", stage=0),
                                         _P("transient", "series")),
    "rapid.ru_has_no_stage2": _mat("u"),
    "rapid.dloads2_missing": (_P("dloads", stage=1),),
    "rapid.d_psi_incomplete": _mat("d", "psi", blank=True),
    "rapid.no_low_k_material": _mat("d"),
    "rapid.free_draining_materials": _mat("d"),
    "rapid.curved_envelope_unsupported": _mat("option"),
    "rapid.pool_rises": (_P("piezo", stage=1),),
    "rapid.stage2_water_without_load": (_P("dloads", stage=1),),
    "rapid.stage2_load_repeats_stage1": (_P("dloads", stage=1),),
    "seismic2.no_low_k_material": _mat("d"),
    "seismic2.d_psi_incomplete": _mat("d", "psi", blank=True),
    "seismic2.curved_envelope_unsupported": _mat("option"),

    "ssr.zone_contains_no_elements": (_P("polygons"),),
    "mesh.zone_size_not_finer": (_P(_GEOMETRY, "size"),),
    "mesh.thin_zone_unresolved": (_P(_GEOMETRY, "size"),),
    "mesh.size_nonpositive": (_P(_GEOMETRY, "size", named=True),),
    "mesh.refine_zone_no_size": (_P("polygons", "size"),),
    "joint_region.material_assigned": (_P("polygons", "type"),),

    "pile.spacing_invalid": _pile("S"),
    "pile.capacity_nonpositive": _pile("H", "V_cap", "M_cap"),
    "pile.no_force": _pile("H"),
    "pile.spacing_not_greater_than_diameter": _pile("S"),
    "pile.sd_ratio_outside_band": _pile("S"),
    "pile.fem_incomplete": _pile("E", "D_pile", blank=True),
    "pile.no_surface_engagement": _pile(),
    "reinforce.dir_vocabulary": _reinf("type", "dir", "appl"),
    "reinforce.tmax_nonpositive": _reinf("t_max"),
    "reinforce.fem_incomplete": _reinf("E", "area", blank=True),
    "reinforce.type_blank": _reinf("type"),
    "reinforce.pullout_negative": _reinf("lp1", "lp2"),
    "reinforce.pullout_length_missing": _reinf("lp1", "lp2"),
    "reinforce.pullout_law_incomplete": _reinf("adhesion", "delta", blank=True),
    "reinforce.pullout_delta_range": _reinf("delta"),
    "reinforce.envelope_inconsistent": _reinf("t_res", "lp1", "lp2"),
    "reinforce.spacing_nonpositive": _reinf("spacing"),
    "reinforce.end_capacity_negative": _reinf("tend1", "tend2"),
    "reinforce.no_surface_engagement": _reinf(),
    "structural.modulus_off_band": (_P("reinforce", "E", named=True),
                                    _P("piles", "E", named=True)),

    "joint.no_interface_strength": _reinf("adhesion", "delta", blank=True),
    "joint.phi_missing": _joint("phi"),
    "joint.no_strength": _joint("c"),
    "joint.residual_above_peak": _joint("c_res", "phi_res"),
    "joint.residual_negative": _joint("c_res", "phi_res"),
    "joint.dilation_out_of_range": _joint("dil"),
    "joint.strength_out_of_range": _joint("c", "phi", "t_cut"),
    "joint.yes_no_vocabulary": (_P("reinforce", "joint", "jred", named=True),
                                _P("joints", "jred", named=True)),
    "joint.stiffness_nonpositive": (_P("reinforce", "kn", "ks", named=True),
                                    _P("joints", "kn", "ks", named=True)),
    "joint.endpoints_incomplete": _joint("x1", "y1", "x2", "y2"),
    "joint.outside_domain": _joint("x1"),
    "joint.on_domain_boundary": _EITHER_JOINT,
    "joint.lines_meet": _EITHER_JOINT,
    "joint.crosses_constraint_line": (_P("reinforce", "x1", named=True),
                                      _P("piles", "x1", named=True)),
    "joint.line_load_on_line": (_P("line_loads", "x"),),
    "joint.likely_on_material_boundary": _reinf("joint"),
    "joint.likely_flat_sheet": _reinf("joint"),
    "joint.likely_smooth_interface": _reinf("joint"),
    "joint.likely_wall": _reinf("joint"),

    "sensitivity.ru_without_consumer": _mat("u"),
    "reliability.no_standard_deviations": _mat("sigma_c"),
    "reliability.elastic_carries_sigma": _mat("sigma_gamma", "sigma_c", "sigma_phi",
                                              "sigma_cp", "sigma_d", "sigma_psi"),
    "reliability.option_unsupported": _mat("option"),
    "reliability.sigma_ignored_by_option": _mat("sigma_gamma", "sigma_c", "sigma_phi",
                                                "sigma_cp"),
    "reliability.dead_sigma_columns": _mat("sigma_d", "sigma_psi"),
    "reliability.sigma_exceeds_mean": _mat("sigma_gamma", "sigma_c", "sigma_phi",
                                           "sigma_cp", "sigma_d", "sigma_psi"),
}

#: The rules with no input table to open, by what answers them instead.
NO_TABLE = {
    "the Run dialog's own settings": frozenset((
        "main.lem_method_unknown", "main.num_slices_too_few",
        "surface.method_requires_circle", "surface.family_ambiguous",
        "mat.hb_method_convergence", "fem.k0_nonpositive",
        "fem.k0_without_zone_geometry", "ssrm.bracket_reversed",
        "joint.iteration_budget_low", "sensitivity.rapid_only_field",
        "sensitivity.range_crosses_zero", "sensitivity.seismic_sign_discarded",
        "reliability.mc_samples_too_few")),
    "a new mesh or a seepage run": frozenset((
        "mesh.missing", "mesh.element_type_unsupported", "mesh.element_type_linear",
        "mesh.material_id_out_of_range", "seep_field.node_count_mismatch",
        "seep_field.missing", "reliability.fem_mesh_generated")),
}

#: How each editor's items are named in the messages; the first group is the number.
_ITEM = {
    "materials": r"\bmaterial (\d+)\b",
    "piles": r"\bpile (?:line )?(\d+)\b",
    "reinforce": r"\breinforcement line (\d+)\b",
    "joints": r"\bjoint line (\d+)\b",
    "line_loads": r"\bline load (\d+)\b",
    "circles": r"\bcircle (\d+)\b",
    "non_circ": r"\bpoint (\d+)\b",
    "piezo": r"\bpiezometric line (\d)\b",
    "dloads": r"\bdistributed load #(\d+)",
    "profile": r"\bprofile line (\d+)\b",
}

#: The words a message uses for a field, where they are not the field's key.
_WORDS = {
    "gamma": ("g",), "gamma_sat": ("gsat",), "phi": ("phi", "f", "φ"),
    "cp": ("c/p",), "hb_sci": ("hb_sci", "σci"), "vg_a": ("needs a",), "vg_n": ("n",),
    "sigma_gamma": ("sigma_gamma", "s(g)", "gamma"),
    "sigma_c": ("sigma_c", "s(c)", "c"), "sigma_phi": ("sigma_phi", "s(f)", "phi"),
    "sigma_cp": ("sigma_cp", "s(c/p)", "cp"), "sigma_d": ("sigma_d", "s(d)", "d"),
    "sigma_psi": ("sigma_psi", "s(psi)", "psi"),
    "D_pile": ("D",), "V_cap": ("Vcap",), "M_cap": ("Mcap",), "area": ("Area",),
    "t_max": ("Tmax",), "t_res": ("Tres",), "lp1": ("Lp1",), "lp2": ("Lp2",),
    "adhesion": ("Adhesion",), "delta": ("Delta",), "tend1": ("Tend1",),
    "tend2": ("Tend2",), "spacing": ("Spacing",), "type": ("Type",), "dir": ("Dir",),
    "appl": ("Appl",), "joint": ("Joint",), "jred": ("Jred",),
    "stage_1": ("Stage 1 time",), "stage_2": ("Stage 2 time",),
}

_ROWS = {"materials": "materials", "circles": "circles", "piles": "pile_lines",
         "reinforce": "reinforcement_lines", "joints": "joint_lines",
         "line_loads": "line_loads"}


def places(finding, slope_data):
    """The inputs to open for ``finding``, most likely first; empty when there is
    none (a note, or a rule the Run dialog or a new mesh answers)."""
    if finding.severity == "info":
        return ()
    out = []
    for spec in PLACES.get(finding.rule_id, ()):
        place = _resolve(spec, finding, slope_data or {})
        if place is not None and place.category not in {p.category for p in out}:
            out.append(place)
            if spec.named:
                break                          # the item the message is about
    return tuple(out)


def _resolve(spec, finding, sd):
    message = finding.message
    category = spec.category
    if finding.rule_id == "rapid.stage2_water_missing" and \
            "Piezometric Line 2" not in message:
        return None                            # it needs a seepage run
    if category in (_GEOMETRY, "profile", "polygons"):
        return _geometry_place(spec, message, sd)
    if category == "seep_bc":
        return Place(category, _seep_bc_item(message, sd, spec.stage), _field(spec, message))
    n = _number(category, message)
    if n is None and spec.named:
        return None
    if category == "dloads":
        stage = spec.stage if spec.stage is not None else int("stage-2" in message.lower())
        return Place(category, (stage, n))
    if category == "piezo":
        return Place(category, spec.stage if spec.stage is not None else n)
    if category == "materials" and n is None:
        n = _material_by_name(message, sd)
    rows = sd.get(_ROWS.get(category)) or []
    row = rows[n] if n is not None and 0 <= n < len(rows) else None
    field = _field(spec, message, row)
    if field is not None and rows:
        if n is None:             # the whole column: the first cell that is not grayed
            n = next((i for i, r in enumerate(rows)
                      if _open_to_edit(category, r, field) == field), 0)
        if 0 <= n < len(rows):
            field = _open_to_edit(category, rows[n], field)
    return Place(category, n, field)


def _open_to_edit(category, row, field):
    """``field``, or where the editor grays it for this row, the field that sets it:
    a material's strength model decides which of its strengths are read, and a
    circle's Option which of its sizes."""
    if category == "materials":
        from .editors import _mat_dim_keys
        return "option" if field in _mat_dim_keys(row) else field
    if category == "circles" and field == "Depth":
        option = str(row.get("Option") or "").strip().lower()
        return {"radius": "R", "intercept": "Yi"}.get(option, field)
    return field


def _number(category, message):
    m = re.search(_ITEM.get(category, r"(?!)"), message, re.I)
    return int(m.group(1)) - 1 if m else None


def _material_by_name(message, sd):
    """The material a message names without its number: "material 'Core'", or its name
    as the first words."""
    m = re.search(r"\bmaterial '(.+?)'(?=[:.\s])", message)
    for i, mat in enumerate(sd.get("materials") or []):
        name = str(mat.get("name") or "").strip()
        if m and m.group(1) == (name or f"Material_{i + 1}"):
            return i
        if not m and name and re.match(rf"{re.escape(name)}(?= |, )", message):
            return i
    return None


def _field(spec, message, row=None):
    """The field of ``spec`` the message is about."""
    if len(spec.fields) < 2:
        return spec.fields[0] if spec.fields else None
    if spec.blank and row is not None:
        for key in spec.fields:
            if not _positive(row.get(key)):
                return key
    text = re.sub(r"\('.*?'\)", "", message)       # an item's own name says nothing
    found = []
    for key in spec.fields:
        for word in _WORDS.get(key, (key,)):
            m = re.search(rf"(?<![\w/(]){re.escape(word)}(?![\w/)])", text)
            if m:
                found.append((m.start(), key))
    return min(found)[1] if found else spec.fields[0]


def _positive(value):
    try:
        return float(value) > 0 and math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def _geometry_place(spec, message, sd):
    """A profile line, or a row of the polygon editor: its material zones, then the
    SSR zones, refine regions and joint regions (``PolygonEditor.build``)."""
    lines = bool(sd.get("profile_lines"))
    field = spec.fields[0] if spec.fields else None
    zones = [] if lines else (sd.get("polygons") or [])
    ahead = len(zones)
    for pattern, key in ((r"\bSSR .*?zone #(\d+)|\bzone #(\d+) contains", "ssr_zones"),
                         (r"\bRefine (?:zone|region) #?(\d+)", "refine_zones"),
                         (r"\bJoint region #?(\d+)", "joint_zones")):
        m = re.search(pattern, message)
        if m:
            return Place("polygons", ahead + int(next(g for g in m.groups() if g)) - 1,
                         field)
        ahead += len(sd.get(key) or [])
    m = re.search(_ITEM["profile"], message, re.I)
    if m:
        at = re.search(r"\bpoint (\d+)\b", message) if field == "point" else None
        return Place("profile", int(m.group(1)) - 1, None if field == "point" else field,
                     int(at.group(1)) - 1 if at else None)
    m = re.search(r"\b(?:Polygon|Material zone) #?(\d+)\b", message)
    if m is None and spec.named:
        return None
    n = int(m.group(1)) - 1 if m else None
    if spec.category != _GEOMETRY:
        return Place(spec.category, n, field)
    if not lines:
        return Place("polygons", n, field)
    return Place("profile", _line_of_zone(sd, n), field)


def _line_of_zone(sd, n):
    """The profile line that material zone ``n`` of a profile-line model was built
    from, or None when more than one could be."""
    zones = sd.get("polygons") or []
    if n is None or not 0 <= n < len(zones):
        return None
    mat = zones[n].get("mat_id")
    of = [i for i, line in enumerate(sd["profile_lines"]) if line.get("mat_id") == mat]
    return of[0] if len(of) == 1 else None


def _seep_bc_item(message, sd, stage):
    """``(set, row)``: the editor lists a set's heads, then its fluxes, then its exit
    faces."""
    if stage is None:
        stage = int(bool(re.search(r"\bset 2\b|\bSet 2\b|seep bc \(2\)", message)))
    bc = sd.get("seepage_bc2" if stage else "seepage_bc") or {}
    heads = len(bc.get("specified_heads") or [])
    fluxes = len(bc.get("specified_fluxes") or [])
    for pattern, ahead in ((r"\b(?:Specified head|head boundary) #(\d+)", 0),
                           (r"\bSpecified flux #(\d+)", heads),
                           (r"\bExit face #(\d+)", heads + fluxes)):
        m = re.search(pattern, message)
        if m:
            return stage, ahead + int(m.group(1)) - 1
    return stage, heads + fluxes if re.search(r"\b[Tt]he exit face\b", message) else None


# --- once the editor is open -------------------------------------------------- #

def reveal(dlg, place):
    """Put the cursor of an open editor on ``place``: its row, and its cell in view.

    Its editor has already selected the item when it takes a ``select``; the ones that
    do not are brought to it here."""
    shown = _REVEAL.get(place.category)
    if shown is not None:
        shown(dlg, place)


def _focus(widget):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QLineEdit
    if widget is None:
        return
    widget.setFocus(Qt.OtherFocusReason)
    if isinstance(widget, QLineEdit):
        widget.selectAll()


def _cell(editable, row, key):
    """The cell of an ``editors._EditableTable``, scrolled to."""
    table = editable.table
    col = next((j for j, f in enumerate(editable._fields) if f.key == key), None)
    if col is None or row is None or not 0 <= row < table.rowCount():
        return
    table.doItemsLayout()             # a column just shown has not been measured yet
    index = table.model().index(row, col)
    in_view = table.viewport().rect().contains(table.visualRect(index))
    table.setCurrentCell(row, col)
    if not in_view:
        table.scrollTo(index, table.ScrollHint.PositionAtCenter)
    _focus(table)


def _show_column(dlg, key):
    """Tick the "Show parameters for" box that shows ``key``'s column, for this
    editor alone: the remembered choice changes only when the user changes it."""
    toggles = getattr(dlg, "_toggles", None)
    field = next((f for f in dlg._fields if f.key == key), None)
    if not toggles or field is None or field.applies is None:
        return
    need = set(field.applies)
    if need & {t for t, cb in toggles.items() if cb.isChecked() and cb.isEnabled()}:
        return
    want = [t for t in toggles if t in need][:1]
    if want == ["rel"] and not any(toggles[t].isChecked() for t in ("lem", "fem")):
        want = ["lem", "rel"]                  # the deviations ride on LEM or FEM
    for t in want:
        toggles[t].blockSignals(True)
        toggles[t].setChecked(True)
        toggles[t].blockSignals(False)
    dlg.show_ticked()


def _rows_dialog(dlg, place):
    """Materials, piles, reinforcement and joints: a table view and a list view."""
    if place.field is None:
        return
    _show_column(dlg, place.field)
    if dlg._mode == "table":
        _cell(dlg._table, place.select, place.field)
    elif dlg._list_view is not None:
        _focus(dlg._list_view._edits.get(place.field))


def _table_dialog(dlg, place):
    """Circles, line loads and the non-circular surface."""
    dlg.select_row(place.select)
    if place.field == "search_window":
        box = getattr(dlg, "extra", None)
        edits = box.findChildren(_line_edit()) if box is not None else []
        _focus(edits[0] if edits else None)
    elif place.field is not None:
        _cell(dlg._editable, place.select, place.field)


def _line_edit():
    from PySide6.QtWidgets import QLineEdit
    return QLineEdit


def _global(dlg, place):
    _focus({"unit_system": dlg._units, "time_unit": dlg._time,
            "water_loads": dlg._water_loads}.get(place.field)
           or dlg._edits.get(place.field))


def _piezo(dlg, place):
    if place.select in (0, 1):
        dlg._tabs.setCurrentIndex(place.select)


def _seep_bc(dlg, place):
    w = dlg._sets[place.select[0]]
    _focus({"value": w.value_edit, "type": w.type_combo}.get(place.field))


def _geometry(dlg, place):
    _focus({"mat": dlg.mat_combo, "size": dlg.size_edit, "type": dlg.type_combo,
            "max_depth": dlg._max_depth_edit}.get(place.field))
    if place.point is not None and dlg.table is not None:
        dlg.table.select_row(place.point)


def _transient(dlg, place):
    _focus({"duration": dlg._duration, "stage_1": dlg._stage_1, "stage_2": dlg._stage_2,
            "save_times": dlg._save_table,
            "series": dlg._name_edits[0]}.get(place.field))


_REVEAL = {
    "materials": _rows_dialog, "piles": _rows_dialog, "reinforce": _rows_dialog,
    "joints": _rows_dialog, "circles": _table_dialog, "line_loads": _table_dialog,
    "non_circ": _table_dialog, "global": _global, "piezo": _piezo,
    "seep_bc": _seep_bc, "profile": _geometry, "polygons": _geometry,
    "transient": _transient,
}
