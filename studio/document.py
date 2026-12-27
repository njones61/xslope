"""ProjectDocument — the single source of truth for an open project.

Holds the in-memory ``slope_data`` dict, the source file path, a dirty flag, and
a snapshot-based undo/redo stack (the dicts are small, so a deep copy per edit is
cheap and gives full undo cheaply — see plan §4/§12). The GUI mutates
``slope_data`` through this object and listens to its signals to re-render.
"""

from __future__ import annotations

import copy

from PySide6.QtCore import QObject, Signal

from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
from xslope.units import GAMMA_W


def new_slope_data():
    """Build an empty but structurally complete in-memory ``slope_data`` for a new
    project — every category present but empty, no geometry yet. The canvas stays
    blank until the user adds inputs through the editors (start with a material and
    a profile line; the profile editor rebuilds the ground surface). Save As writes
    it back through the template.
    """
    return {
        "template_version": None,
        "gamma_water": GAMMA_W["imperial"], "unit_system": "imperial", "time_unit": None,
        "tcrack_depth": 0.0, "tcrack_water": 0.0,
        "k_seismic": 0.0, "k_vertical": 0.0, "max_depth": 0.0,
        "profile_lines": [], "polygons": [],
        "domain_polygon": None, "ground_surface": None,
        "tcrack_surface": None, "materials": [],
        "piezo_line": [], "piezo_line2": [],
        "circular": False, "circles": [], "non_circ": [],
        # Which surface family the model means when it defines both (main!D25).
        # None is the normal state — a new project defines neither surface yet, and
        # nothing should answer a question it has not been asked.
        "surface_family": None,
        "dloads": [], "dloads2": [],
        "reinforce_lines": [], "reinforcement_lines": [], "pile_lines": [],
        "line_loads": [],
        "seepage_bc": {"specified_heads": [], "exit_face": []},
        "seepage_bc2": {"specified_heads": [], "exit_face": []},
        "has_seepage_bc2": False, "mesh": None,
        # A new project takes its water loads automatically (main!D24), the same as
        # the template it will be saved into. The version-dependent default is a
        # correctness requirement for FILES — a v21 file carries hand-entered water
        # loads and deriving under them would count the reservoir twice — but a new
        # document carries nothing to double-count, so it starts on the current
        # idiom rather than inheriting the compatibility default.
        "water_loads": "auto",
    }


def _blank_material(name):
    """A placeholder material carrying only a name, every property zeroed — the
    same key set ``load_slope_data`` produces. Used by DXF import, which yields
    layer names (→ material names) but no properties for the user to fill in."""
    return {
        "name": str(name), "gamma": 0.0, "gamma_sat": None, "option": "",
        "c": 0.0, "phi": 0.0, "cp": 0.0, "r_elev": 0.0, "d": 0, "psi": 0,
        "pow_a": 0.0, "pow_b": 0.0, "pow_c": 0.0, "pow_d": 0.0,
        "hb_sci": 0.0, "hb_gsi": 0.0, "hb_mi": 0.0, "hb_d": 0.0,
        "u": "none", "ru": 0.0,
        "sigma_gamma": 0.0, "sigma_c": 0.0, "sigma_phi": 0.0, "sigma_cp": 0.0,
        "sigma_d": 0.0, "sigma_psi": 0.0, "k1": 0.0, "k2": 0.0, "alpha": 0.0,
        "unsat": "lf", "kr0": 0.0, "h0": 0.0, "vg_a": 0.0, "vg_n": 0.0,
        "vg_l": 0.5,
        "E": 0.0, "nu": 0.0,
    }



#: Keys a record may leave out, with the value everything that reads the record
#: takes for them (``c.get("Option", "Depth")``). The loader leaves a Depth circle's
#: Option and intercept point out; the Circles editor writes them back explicitly.
_RECORD_DEFAULTS = {"circles": {"Option": "Depth", "Xi": 0.0, "Yi": 0.0}}

#: Record keys holding a word the loader reads whatever its case, which an editor
#: writes back in its own spelling (the file's "yes" comes back from the
#: Reinforcement editor as "Yes"). Only these are compared without case: a label
#: or a name is the user's text, and a change to it must still count.
_RECORD_WORDS = {"reinforcement_lines": ("joint", "jred"), "joint_lines": ("jred",),
                 "circles": ("Option",)}

#: On/off settings, where off and left out are the same.
_OFF_WHEN_ABSENT = ("piezo_phreatic", "piezo_phreatic2", "has_seepage_bc2")

#: The direction of each load; left out, every load is normal to the ground.
_LOAD_DIRECTIONS = ("dload_dirs", "dload2_dirs")


def _is_unset(key, value):
    """Whether a model value says nothing, so that leaving its key out is the same
    model: None, an empty list or dict, an empty geometry, a setting that is off, or
    load directions that are all normal. A new project leaves out most of what the
    editors write back as one of these."""
    if value is None or (key in _OFF_WHEN_ABSENT and value is False):
        return True
    if isinstance(value, (list, tuple, dict)):
        return len(value) == 0 or (key in _LOAD_DIRECTIONS
                                   and all(d == "normal" for d in value))
    return getattr(value, "is_empty", False) is True


def _as_read(key, value):
    """A top-level model value in the form it is read in, so two spellings of one
    model compare equal: in a list of records, a key holding None is the same as a
    key left out (``rec.get(k)`` is None either way: the Profile lines editor drops
    an empty Size the loader wrote), a key with a documented default is the same
    as that default (``_RECORD_DEFAULTS``), and a key starting with an underscore
    is left out: it is derived from the record's own fields (a reinforcement
    line's ``_pullout_profile``), so it changes only when they do, and the object
    it holds has no equality of its own, so a snapshot's copy never equals it. In a
    dict, an entry that says nothing (``_is_unset``) is the same as one left out."""
    if isinstance(value, dict):
        return {k: v for k, v in value.items() if not _is_unset(k, v)}
    if not isinstance(value, list) or not all(isinstance(r, dict) for r in value):
        return value
    defaults = _RECORD_DEFAULTS.get(key, {})
    words = _RECORD_WORDS.get(key, ())
    out = []
    for rec in value:
        r = {k: v for k, v in rec.items()
             if v is not None and not (isinstance(k, str) and k.startswith("_"))}
        for k, v in defaults.items():
            r.setdefault(k, v)
        for k in words:
            if isinstance(r.get(k), str):
                r[k] = r[k].strip().lower()
        out.append(r)
    return out


def _model_as_read(slope_data):
    """The whole model as it is read (``_as_read``), without the mesh and without
    the keys that say nothing (``_is_unset``)."""
    read = {k: _as_read(k, v) for k, v in slope_data.items() if k != "mesh"}
    return {k: v for k, v in read.items() if not _is_unset(k, v)}


def _same_value(a, b):
    """Exact equality of two model values as an editor writes them back: dicts by
    key, lists and tuples item by item, arrays and frames by their own equality
    (NaN equal to NaN), floats with NaN equal to NaN. A pair it cannot compare is
    unequal, which errs toward treating an edit as a change."""
    import math
    if a is b:
        return True
    try:
        import numpy as np
        import pandas as pd
    except ImportError:                      # pragma: no cover - Studio needs both
        np = pd = None
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same_value(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return (type(a) is type(b) and len(a) == len(b)
                and all(_same_value(x, y) for x, y in zip(a, b)))
    if pd is not None and isinstance(a, (pd.DataFrame, pd.Series)):
        return type(a) is type(b) and a.equals(b)
    if np is not None and (isinstance(a, np.ndarray) or isinstance(b, np.ndarray)):
        if not (isinstance(a, np.ndarray) and isinstance(b, np.ndarray)):
            return False
        if a.shape != b.shape or a.dtype != b.dtype:
            return False
        try:
            return bool(np.array_equal(a, b, equal_nan=a.dtype.kind in "fc"))
        except Exception:
            return all(_same_value(x, y) for x, y in zip(a.ravel(), b.ravel()))
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    if type(a) is not type(b) and not (isinstance(a, (int, float)) and isinstance(b, (int, float))
                                       and not isinstance(a, bool) and not isinstance(b, bool)):
        return False
    try:
        return bool(a == b)
    except Exception:
        return False

class ProjectDocument(QObject):
    loaded = Signal()             # a project was loaded/created (full reset)
    changed = Signal()            # slope_data mutated (re-render)
    dirty_changed = Signal(bool)  # unsaved-changes flag toggled

    def __init__(self, parent=None):
        super().__init__(parent)
        self.slope_data = None
        self.path = None          # source .xlsx path (None until first save)
        self.results = {}         # cached analysis results (e.g. 'lem_solution')
        self.style = {}           # sparse feature-style deltas (see xslope.style; §8a)
        self._dirty = False
        # Undo/redo stacks of (label, slope_data snapshot) records. The label is a
        # short human tag for the edit ("Edit Materials", "Assistant: dloads"),
        # surfaced in the toolbar history dropdown (plan §Phase 2 undo hardening).
        self._undo = []
        self._redo = []
        self._pre_edit = None          # what the last begin_edit cleared
        # Saved-state marker: the undo position (== len(self._undo)) the document
        # was last saved at, so undo/redo back to that point clears the dirty flag
        # (Office-style). None = the saved state is unreachable (never saved, or its
        # branch was discarded by a later edit). `style` lives outside the undo
        # stack, so its dirtiness is tracked separately and OR-ed in.
        self._clean_index = 0
        self._style_dirty = False

    # --- state -----------------------------------------------------------
    @property
    def is_open(self) -> bool:
        return self.slope_data is not None

    @property
    def dirty(self) -> bool:
        return self._dirty

    def _set_dirty(self, value: bool):
        if value != self._dirty:
            self._dirty = value
            self.dirty_changed.emit(value)

    def _refresh_dirty(self):
        """Recompute dirty from the undo position vs the saved marker (plus the
        out-of-band style flag). Call after any settled history transition."""
        position_dirty = self._clean_index is None or len(self._undo) != self._clean_index
        self._set_dirty(self._style_dirty or position_dirty)

    def _snapshot(self):
        """A snapshot of ``slope_data`` for the undo stack. Everything is deep-copied
        **except** ``mesh``, whose (potentially large) object is shared by reference:
        the mesh is only ever replaced wholesale (Build Mesh / clear), never mutated
        in place, so sharing is safe and keeps snapshots cheap once a mesh exists.
        The saved water table stays out of the snapshot: it holds its own reference
        to the mesh, and the next run reads it again."""
        sd = self.slope_data
        mesh = sd.get("mesh")
        profile = sd.pop("_water_table_profile", None)
        if mesh is not None:
            sd["mesh"] = None
        try:
            snap = copy.deepcopy(sd)
        finally:
            if mesh is not None:
                sd["mesh"] = mesh
            if profile is not None:
                sd["_water_table_profile"] = profile
        if mesh is not None:
            snap["mesh"] = mesh
        return snap

    # --- load ------------------------------------------------------------
    def load(self, path):
        """Load a project from an Excel file. Raises ValueError only on a workbook
        that cannot be read as a template (a structural fault).

        Anything Studio can save reopens: a model with no geometry, no materials or
        a parameter still blank loads as it was saved, and the Run dialogs' preflight
        says what the chosen analysis still needs."""
        self.slope_data = load_slope_data(str(path))
        self.path = str(path)
        self.results.clear()
        self.style = self._read_styles_sidecar(self.path)
        self._undo.clear()
        self._redo.clear()
        self._clean_index = 0
        self._style_dirty = False
        self._dirty = False
        self.loaded.emit()
        self.dirty_changed.emit(False)

    # --- styles (per-project sidecar; §8a) -------------------------------
    @staticmethod
    def _styles_sidecar_path(xlsx_path):
        import os
        stem = os.path.splitext(str(xlsx_path))[0]
        return stem + "_styles.json"

    def _read_styles_sidecar(self, xlsx_path):
        """Read `{stem}_styles.json` (sparse style deltas) next to the xlsx, or {}."""
        import json
        path = self._styles_sidecar_path(xlsx_path)
        try:
            with open(path) as fh:
                data = json.load(fh)
            return data if isinstance(data, dict) else {}
        except (FileNotFoundError, ValueError):
            return {}

    def _write_styles_sidecar(self, xlsx_path):
        """Write the project's style deltas to `{stem}_styles.json`; remove the file
        when there are no deltas, so unstyled projects don't litter sidecars."""
        import json
        import os
        path = self._styles_sidecar_path(xlsx_path)
        if self.style:
            with open(path, "w") as fh:
                json.dump(self.style, fh, indent=2)
        elif os.path.exists(path):
            os.remove(path)

    def set_style(self, style):
        """Replace the project's style deltas (sparse, see xslope.style), mark dirty,
        and trigger a re-render. Styles live outside the undo stack, so their
        dirtiness is tracked on its own flag (cleared on save)."""
        self.style = style or {}
        self._style_dirty = True
        self._refresh_dirty()
        self.changed.emit()

    def new(self):
        """Start a fresh, unsaved project from a minimal in-memory skeleton.

        An untouched empty project is NOT dirty — there's nothing to lose, so
        quitting/opening shouldn't prompt to save. It becomes dirty on the first
        edit (commit_edit). DXF import, which actually populates content, marks
        itself dirty.
        """
        self.slope_data = new_slope_data()
        self.path = None          # no source file until first Save As
        self.results.clear()
        self.style = {}
        self._undo.clear()
        self._redo.clear()
        self._clean_index = 0
        self._style_dirty = False
        self._dirty = False
        self.loaded.emit()
        self.dirty_changed.emit(False)

    def read_dxf_layers(self, dxf_path):
        """Read ALL geometry from a DXF, grouped/classified by layer, without
        mutating the project (the engine's ``read_dxf_layers``). The feature-aware
        import wizard uses this to show each layer, collect a target mapping, then
        call ``build_from_dxf_mapping``."""
        from xslope.cad import read_dxf_layers
        layers, warnings = read_dxf_layers(str(dxf_path))
        if not layers:
            raise ValueError("No geometry found in the DXF.")
        return layers, warnings

    def build_from_dxf_mapping(self, layers, mapping):
        """Build a fresh project from classified DXF layers under a per-layer
        mapping. ``layers`` is ``read_dxf_layers`` output; ``mapping`` maps each
        layer name to ``{'target': one of cad.DXF_TARGETS, 'material': name|None}``.

        Each layer's geometry is routed to the chosen input feature; non-geometric
        properties (load magnitudes, reinforcement strengths, material properties)
        come in as editable placeholders. Profile-based if any layer
        maps to a profile line, else polygon-based. REPLACES the current project
        (callers confirm discard); result is unsaved. Returns caveat strings."""
        from xslope.cad import fit_circle, _stitch_lines, chain_segments
        from xslope.fileio import build_reinforce_lines
        from studio.editors import _resync_geometry

        notes = []
        sd = new_slope_data()

        names = []                        # materials used by zone/profile mappings
        for m in mapping.values():
            if m.get("target") in ("material_zone", "profile") and m.get("material"):
                if m["material"] not in names:
                    names.append(m["material"])
        name_to_idx = {n: i for i, n in enumerate(names)}
        sd["materials"] = [_blank_material(n) for n in names]

        profile_lines, polygons, piezo_polylines = [], [], []
        reinforcement_lines, dload_blocks, circles = [], [], []
        placeholder = False

        for lyr, geom in layers.items():
            t = (mapping.get(lyr) or {}).get("target", "ignore")
            if t == "ignore":
                continue
            mid = name_to_idx.get((mapping.get(lyr) or {}).get("material"), 0)
            if t == "material_zone":
                for coords in geom["closed"] + geom["open"]:   # open rings force-close
                    if len(coords) >= 3:
                        polygons.append({"coords": list(coords), "mat_id": mid})
                rings, _ = _stitch_lines(geom["lines"]) if geom["lines"] else ([], 0)
                polygons += [{"coords": r, "mat_id": mid} for r in rings if len(r) >= 3]
            elif t == "profile":
                for coords in geom["open"] + geom["closed"]:
                    if len(coords) >= 2:
                        profile_lines.append({"coords": list(coords), "mat_id": mid})
            elif t == "piezo":
                piezo_polylines += [c for c in geom["open"] + geom["closed"] if len(c) >= 2]
            elif t == "dload":
                for coords in geom["open"] + geom["closed"]:
                    if len(coords) >= 2:
                        dload_blocks.append([{"X": x, "Y": y, "Normal": 0.0} for x, y in coords])
                        placeholder = True
            elif t == "reinforce":
                # Reconnect loose LINE segments into chains (export split each line
                # into per-point segments); each chain / open polyline → one
                # reinforcement line, defined by its two extreme endpoints.
                chains = [c for c in geom["open"] if len(c) >= 2]
                chains += chain_segments(geom["lines"]) if geom["lines"] else []
                # Lp1/Lp2 and Tres blank, as the editor's new line has them
                # (editors._new_reinf): a 0 development length is a fully anchored
                # end that passes every check, and a 0 Tres is brittle rupture.
                nan = float("nan")
                for chain in chains:
                    a, b = chain[0], chain[-1]
                    reinforcement_lines.append(
                        {"x1": a[0], "y1": a[1], "x2": b[0], "y2": b[1], "t_max": 0.0,
                         "t_res": nan, "lp1": nan, "lp2": nan, "E": 0.0, "area": 0.0})
                placeholder = placeholder or bool(chains)
            elif t == "circles":
                for cx, cy, r in geom["circles"]:
                    circles.append({"Xo": cx, "Yo": cy, "R": r, "Depth": cy - r})
                for pt in geom["points"]:
                    r = fit_circle(pt, geom["open"])
                    if r:
                        circles.append({"Xo": pt[0], "Yo": pt[1], "R": r,
                                        "Depth": pt[1] - r})
                    else:
                        notes.append(f"circle center on layer '{lyr}' had no arc to "
                                     "size its radius — skipped")

        if not (profile_lines or polygons or piezo_polylines or dload_blocks
                or reinforcement_lines or circles):
            raise ValueError("Nothing selected to import (all layers set to Ignore).")

        if profile_lines:
            sd["profile_lines"] = profile_lines
            if polygons:
                notes.append("both profile lines and material zones were mapped; used "
                             "the profile lines (zones are derived from them)")
        elif polygons:
            sd["polygons"] = polygons          # coords form; _resync normalizes
        if piezo_polylines:
            sd["piezo_line"] = [tuple(p) for p in piezo_polylines[0]]
            if len(piezo_polylines) > 1:
                sd["piezo_line2"] = [tuple(p) for p in piezo_polylines[1]]
            if len(piezo_polylines) > 2:
                notes.append(f"{len(piezo_polylines) - 2} extra piezo polyline(s) ignored (max 2)")
        if dload_blocks:
            sd["dloads"] = dload_blocks
        if reinforcement_lines:
            sd["reinforcement_lines"] = reinforcement_lines
            sd["reinforce_lines"] = build_reinforce_lines(reinforcement_lines)
        if circles:
            sd["circles"] = circles
            sd["circular"] = True
        if placeholder:
            notes.append("distributed-load magnitudes and reinforcement strengths "
                         "imported as 0 — set them in the editors")

        _resync_geometry(sd)               # ground surface / domain / t-crack

        # --- water loads (main sheet, Water loads) ------------------------------
        # A DXF is the only import that round-trips xslope's own data, and it reads
        # a DLOADS layer and a PIEZO layer out of the same file. Which mode the model
        # arrives in therefore depends on what the file actually carries, and the
        # answer is decided by geometry rather than assumed: a load block lying along
        # the stretch of ground the piezo line covers IS the reservoir, drawn by hand,
        # so the model is manual and the block is what carries the water. A file whose
        # only statement of the water is the piezo line imports automatic, and the
        # engine measures the reservoir itself. Getting this wrong in the permissive
        # direction would count the pool twice the moment the user prices the block.
        from xslope.cad import water_like_dloads
        # The cell is the current template's, which the model is saved into, so the
        # notes name the row the reader will find (D23 before template v25).
        from xslope.fileio import main_sheet_cell
        cell = f"Water loads cell ({main_sheet_cell('water_loads')})"
        found = water_like_dloads(sd)
        if found["indices"]:
            sd["water_loads"] = "manual"
            notes.append(
                f"distributed load(s) {', '.join(str(i + 1) for i in found['indices'])} "
                f"lie along the ground the piezo line covers, so this file draws its "
                f"ponded water by hand: water loads were set to MANUAL (the main "
                f"sheet's {cell}) and those blocks carry the reservoir once you give "
                f"them their pressures. Switching Water loads to auto without deleting "
                f"them would count the water twice")
        else:
            sd["water_loads"] = "auto"
            if found["derived"]["blocks"]:
                notes.append(
                    f"the piezo line stands above the ground surface, and no load "
                    f"block traces it — water loads are automatic (the main sheet's "
                    f"{cell} = auto), so the engine derives the reservoir "
                    f"({len(found['derived']['blocks'])} load(s), up to "
                    f"{found['derived']['peak']:.1f} pressure) from the piezo line "
                    f"itself. Do not draw it as a distributed load as well")

        self.slope_data = sd
        self.path = None
        self.results.clear()
        self.style = {}
        self._undo.clear()
        self._redo.clear()
        self._clean_index = None      # freshly imported, never saved -> dirty
        self._style_dirty = False
        self._dirty = True
        self.loaded.emit()
        self.dirty_changed.emit(True)
        return notes

    def read_gsz_analyses(self, gsz_path):
        """Open a GeoStudio .gsz and list the analyses it holds, without mutating
        the project (the engine's ``read_gsz``). A .gsz routinely bundles several
        analyses over one geometry, and they can differ in materials as well as in
        slip surface — so the import dialog shows them and the user picks one, then
        calls ``build_from_gsz``.

        Returns ``(gsz, analyses)``; the opaque ``gsz`` is passed straight back."""
        from xslope.geostudio import read_gsz, list_analyses
        gsz = read_gsz(str(gsz_path))
        analyses = list_analyses(gsz)
        if not analyses:
            raise ValueError("This GeoStudio file defines no analyses.")
        return gsz, analyses

    def build_from_gsz(self, gsz, analysis_id):
        """Build a fresh project from one analysis of a parsed GeoStudio .gsz.

        Unlike DXF, a .gsz is semantically complete — material zones, strengths and
        water conditions arrive already identified, so there is nothing to map. What
        SLOPE/W models and xslope cannot is returned as caveats rather than dropped
        in silence. REPLACES the current project (callers confirm discard); result is
        unsaved. Returns caveat strings."""
        from xslope.geostudio import gsz_to_slope_data, gsz_style
        from studio.editors import _resync_geometry

        sd, caveats = gsz_to_slope_data(gsz, analysis_id)
        _resync_geometry(sd)               # ground surface / domain / t-crack

        self.slope_data = sd
        self.path = None
        self.results.clear()
        self.style = gsz_style(gsz, analysis_id)   # keep the user's own material colours
        self._undo.clear()
        self._redo.clear()
        self._clean_index = None      # freshly imported, never saved -> dirty
        self._style_dirty = bool(self.style)   # so the colours reach the sidecar on save
        self._dirty = True
        self.loaded.emit()
        self.dirty_changed.emit(True)
        return caveats

    def read_slide2_scenarios(self, slide2_path):
        """Open a Rocscience Slide2 model (.sli/.slim/.slmd) and list the scenarios
        it holds, without mutating the project (the engine's ``read_slide2``). A
        ``.slmd`` routinely bundles several scenarios over one geometry (a base case
        plus variants), the way a GeoStudio ``.gsz`` bundles several analyses — so
        the import dialog shows them and the user picks one, then calls
        ``build_from_slide2``. A ``.sli``/``.slim`` has exactly one.

        Returns ``(d, scenarios)``; the opaque ``d`` is passed straight back."""
        from xslope.slide2 import read_slide2, list_scenarios
        d = read_slide2(str(slide2_path))
        scenarios = list_scenarios(d)
        if not scenarios:
            raise ValueError("This Slide2 file defines no scenarios.")
        return d, scenarios

    def build_from_slide2(self, d, scenario):
        """Build a fresh project from one scenario of a parsed Slide2 model.

        Like a .gsz, a Slide2 file is semantically complete — material zones,
        strengths and water conditions arrive already identified, so there is
        nothing to map. What Slide2 models and xslope cannot is returned as
        caveats rather than dropped in silence. Most Slide2 tutorial models define
        a SEARCH rather than a specified surface, so the import routinely arrives
        with no failure circle — the document still opens for editing (the caveat
        says so) and the user defines circles afterward, same as an unsolved .gsz.
        REPLACES the current project (callers confirm discard); result is unsaved.
        Returns caveat strings."""
        from xslope.slide2 import slide2_to_slope_data, slide2_style
        from studio.editors import _resync_geometry

        sd, caveats = slide2_to_slope_data(d, scenario)
        _resync_geometry(sd)               # ground surface / domain / t-crack

        self.slope_data = sd
        self.path = None
        self.results.clear()
        self.style = slide2_style(d, scenario)   # keep the user's own material colours
        self._undo.clear()
        self._redo.clear()
        self._clean_index = None      # freshly imported, never saved -> dirty
        self._style_dirty = bool(self.style)   # so the colours reach the sidecar on save
        self._dirty = True
        self.loaded.emit()
        self.dirty_changed.emit(True)
        return caveats

    def build_from_fez(self, fez_path):
        """Build a fresh project from a Rocscience RS2 model (.fez).

        Unlike a .gsz or a Slide2 file, a .fez holds exactly one model — RS2 has no
        concept of bundling scenarios/analyses in one file — so there is no picker
        step: read and convert happen in one call (the engine's ``read_fez`` +
        ``fez_to_slope_data``). Material zones, strengths and water conditions arrive
        already identified, so there is nothing to map; what the import does not
        bring across is named in the caveats rather than dropped in silence, and the
        materials keep RS2's own colours. RS2's slope-stability answer is a
        finite-element SSR field, not a limit-equilibrium surface, so the import
        NEVER carries a failure surface — the document still opens for editing (the
        caveat says so) and the user defines circles afterward, same as an unsolved
        .gsz or a search-only Slide2 scenario. REPLACES the current project (callers
        confirm discard); result is unsaved. Returns caveat strings."""
        from xslope.rs2 import read_fez, fez_to_slope_data, rs2_style
        from studio.editors import _resync_geometry

        d = read_fez(str(fez_path))
        sd, caveats = fez_to_slope_data(d)
        _resync_geometry(sd)               # ground surface / domain / t-crack

        self.slope_data = sd
        self.path = None
        self.results.clear()
        self.style = rs2_style(d)          # keep the user's own material colours
        self._undo.clear()
        self._redo.clear()
        self._clean_index = None      # freshly imported, never saved -> dirty
        self._style_dirty = bool(self.style)   # so the colours reach the sidecar on save
        self._dirty = True
        self.loaded.emit()
        self.dirty_changed.emit(True)
        return caveats

    # --- editing / snapshot undo ----------------------------------------
    # Cap on the undo/redo depth: each snapshot deep-copies slope_data (the mesh is
    # shared, not copied — see _snapshot), so an unbounded stack would still grow on
    # a long session.
    MAX_HISTORY = 100

    def begin_edit(self, label="Edit"):
        """Snapshot the current state before a mutation so it can be undone. ``label``
        is a short tag describing the edit, shown in the history dropdown."""
        if self.slope_data is None:
            return
        # What this begin takes away, so drop_noop_edit can give it back.
        self._pre_edit = (self._clean_index, list(self._redo), None)
        # A new edit discards the redo branch. If the saved (clean) state lived on
        # that branch, it's now unreachable -> mark it lost so we stay dirty.
        if self._clean_index is not None and self._clean_index > len(self._undo):
            self._clean_index = None
        self._undo.append((label, self._snapshot()))
        if len(self._undo) > self.MAX_HISTORY:
            oldest = self._undo.pop(0)    # drop oldest; positions shift down by 1
            self._pre_edit = self._pre_edit[:2] + (oldest,)
            if self._clean_index is not None:
                self._clean_index -= 1
                if self._clean_index < 0:
                    self._clean_index = None   # saved state scrolled off the stack
        self._redo.clear()

    def edit_changed_nothing(self):
        """True when the mutation since ``begin_edit`` left ``slope_data`` exactly
        as the snapshot holds it: an editor closed with OK and nothing changed.

        Equal means equal in every value, read the way the snapshot was taken (the
        mesh is shared, so it must be the same object; the saved water table is not
        in the snapshot). Anything this cannot compare counts as a change, which
        keeps the old behavior for it."""
        if not self._undo or self.slope_data is None:
            return False
        snap = self._undo[-1][1]
        cur = {k: v for k, v in self.slope_data.items()
               if k != "_water_table_profile"}
        if cur.get("mesh") is not snap.get("mesh"):
            return False
        return _same_value(_model_as_read(cur), _model_as_read(snap))

    def drop_noop_edit(self):
        """Take back a ``begin_edit`` whose edit changed nothing: drop its snapshot
        and restore the redo branch and saved marker it cleared, so OK on an editor
        that changed nothing leaves the history, and the dirty flag, as they were."""
        if not self._undo:
            return
        self._undo.pop()
        pre = getattr(self, "_pre_edit", None)
        if pre is not None:
            clean, redo, oldest = pre
            if oldest is not None:
                self._undo.insert(0, oldest)
            self._clean_index = clean
            self._redo[:] = redo
            self._pre_edit = None
        self._refresh_dirty()

    def commit_edit(self):
        """Signal that an in-place mutation of slope_data is complete."""
        self._refresh_dirty()
        self.changed.emit()

    def rollback_edit(self):
        """Discard the in-place mutation made since ``begin_edit`` by restoring the
        snapshot. Used when an assistant ``run_python`` edit raised, so a partial
        (and possibly repeated) mutation from a failed snippet doesn't stick."""
        if self._undo:
            _, snap = self._undo.pop()
            self.slope_data = snap
            self._refresh_dirty()
            self.changed.emit()

    def cancel_edit(self):
        """Drop the ``begin_edit`` snapshot without committing — for a code run that
        turned out not to change anything (e.g. a read-only query), so it isn't
        recorded as an edit or marked dirty."""
        if self._undo:
            self._undo.pop()

    def relabel_last_edit(self, label):
        """Rename the most recent undo step — used by the assistant to tag a step
        with what it changed once that's known (after the snippet ran)."""
        if self._undo:
            _, snap = self._undo[-1]
            self._undo[-1] = (label, snap)

    def can_undo(self) -> bool:
        return bool(self._undo)

    def can_redo(self) -> bool:
        return bool(self._redo)

    def undo_labels(self):
        """Edit labels on the undo stack, most-recent first (for the history menu)."""
        return [label for label, _ in reversed(self._undo)]

    def redo_labels(self):
        """Edit labels on the redo stack, next-to-redo first (for the history menu)."""
        return [label for label, _ in reversed(self._redo)]

    def _undo_one(self):
        label, snap = self._undo.pop()
        self._redo.append((label, self._snapshot()))
        self.slope_data = snap

    def _redo_one(self):
        label, snap = self._redo.pop()
        self._undo.append((label, self._snapshot()))
        self.slope_data = snap

    def undo(self):
        """Undo a single step. No-arg so it can wire directly to a QAction."""
        self.undo_steps(1)

    def redo(self):
        """Redo a single step. No-arg so it can wire directly to a QAction."""
        self.redo_steps(1)

    def undo_steps(self, n):
        """Undo ``n`` steps at once (history-dropdown 'undo to here'), emitting one
        change. Clamped to the available depth."""
        n = min(int(n), len(self._undo))
        if n <= 0:
            return
        for _ in range(n):
            self._undo_one()
        self._refresh_dirty()
        self.changed.emit()

    def redo_steps(self, n):
        """Redo ``n`` steps at once, emitting one change. Clamped to the available depth."""
        n = min(int(n), len(self._redo))
        if n <= 0:
            return
        for _ in range(n):
            self._redo_one()
        self._refresh_dirty()
        self.changed.emit()

    # --- save (scaffolded; wired into the UI in Phase 2) -----------------
    def save(self, path=None, template=None):
        target = str(path) if path else self.path
        if target is None:
            raise ValueError("No path to save to (use Save As).")
        save_slope_data_to_xlsx(self.slope_data, target, template=template)
        self.path = target
        self._write_styles_sidecar(target)      # {stem}_styles.json (or remove if none)
        self._clean_index = len(self._undo)     # this undo position is now saved
        self._style_dirty = False
        self._set_dirty(False)
