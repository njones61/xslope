# Copyright 2025 Norman L. Jones
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Rocscience RS2 (.fez) import.

RS2 is a 2D finite-element program; its slope-stability answer comes from a
Shear-Strength-Reduction (SSR) analysis, not a limit-equilibrium search. A
``.fez`` is a ZIP holding one sectioned ``key: value`` ASCII model file
(``.fea``) plus binary sidecars (``.p2m`` / ``.p2mrv`` / ``.config``). The
``.fea`` grammar is the same family as Slide2's ``.sli`` (see slide2.py), with
two dialect differences: it uses nested ``start:``/``end:`` blocks for geometry,
and a few keys carry their value on the FOLLOWING line (``version:\\n11.028``).

This module reads that text and builds an xslope ``slope_data``:

  - read_fez(path): parse the model into its raw entities.
  - fez_to_slope_data(d): build slope_data for the model, plus a list of caveats
    for anything that did not map cleanly.
  - import_fez(path, template, out_path): the script route — parse and write an
    xslope .xlsx input file.

Only what RS2 and xslope have in common is imported; everything else in the file is
named in a caveat rather than silently dropped. What crosses besides the geometry,
materials and water: the horizontal and vertical seismic coefficients, a gravity
field stress with K = 1 (as ``k0``), whether the SSR also reduces the tensile
strength (``tension_srf``), a model in MPa (converted to kPa), the last stage of a
staged model, line loads whose direction the file's solved force deck confirms, and
distributed loads: RS2's explicit ponded-water loads (tied to a piezometric line or
given as a total head), normal and vertical loads are priced into xslope distributed
loads (see ``_distributed_loads_to_dloads``) — a ``normal`` load perpendicular to
the surface, a ``vertical`` one straight down (the dloads sheet's Direction). So does
a ``global angle`` load aimed a quarter turn, which is also straight down, once the
file's OWN solved traction deck confirms which way it points (see
``_parse_traction_deck``). Loads at any other angle are reported-not-imported.

Reported, not imported: the SSR search settings (xslope's analog is the FEM
``solve_ssrm`` path), SSR search and exclusion areas, strength models other than
Mohr-Coulomb (xslope has Hoek-Brown and the power curve, but this import does not
read their parameters), dilation, the brittle drop in tensile strength,
finite-element pore-pressure fields and transient seepage, joints (networks and
joints drawn as boundaries), structural support (liners, geotextiles, bolts),
staged loads and axisymmetric models.

Material ELASTIC constants cross too: RS2 states a linear-elastic ``nu``/``E`` pair
for every material and solves its published SSR with it, so the pair is an input and
transcribes verbatim. Where a file states none, the soil-type table at
https://xslope.org/en/latest/fem/overview/#typical-elastic-parameters fills the gap
(:func:`xslope.units.classify_elastic`) and the
substitution is named in the caveats — never a silent zero, which is a singular
stiffness matrix waiting for the first FEM run.

Water is chosen PER MATERIAL in RS2 (``iStaticWaterMode`` — see the
``_WATER_MODE_*`` constants), so one model can mix sources. The two xslope has
an analog for cross material by material: a piezometric line and an ru
pore-pressure ratio. The two it does not — a pore-pressure/total-head grid and a
finite-element/transient groundwater field — import as zero pore pressure and say
so loudly, because a dropped u drives the factor of safety non-conservatively high.

RS2 defines NO limit-equilibrium slip surface (its SSR result is a field), so an
imported model arrives without a failure surface and must be given circles or a
non-circular surface before it will solve — the same as a search-only Slide2
model.

Format learned from the public RS2 verification model files (Rocscience help
site); version 11.028 seen.
"""

import os
import re
import zipfile
from math import cos, radians, sin

from shapely.geometry import LineString, Point, Polygon
from shapely.ops import polygonize, split, unary_union

from .fileio import build_ground_surface_from_polygons, main_sheet_cell
from .units import GAMMA_W, classify_elastic, units_check, normalize_unit_system
from .water import _y_on


# Unit weight of water, used to price pore pressure and to name the unit system.
_GAMMA_W_METRIC = GAMMA_W["si"]        # kN/m3   (RFCunits "Metric kPa")
_GAMMA_W_IMPERIAL = GAMMA_W["imperial"]  # lb/ft3  (RFCunits "Imperial psf")

# RS2 plasticity model that maps 1:1 onto xslope's Mohr-Coulomb. "Non" (no failure
# criterion) maps 1:1 onto xslope's v16 'elastic' option and is handled separately;
# every other model is imported with whatever c/phi it carries and flagged, the same
# discipline geostudio.py and slide2.py use.
_MC_MODEL = "MohrCoulomb"
_ELASTIC_MODEL = "Non"
_MODEL_NAMES = {
    "GeneralizedHoekBrown": "generalized Hoek-Brown",
    "DruckerPrager": "Drucker-Prager",
    "PowerCurve": "power-curve (nonlinear) strength",
}
# What xslope offers for each model the import does not map, so the caveat says what
# to do rather than claiming a model xslope has is missing.
_MODEL_XSLOPE = {
    "GeneralizedHoekBrown": ("XSLOPE's hb option is the same model, but this import "
                             "does not read RS2's Hoek-Brown parameters. Enter sigma_ci, "
                             "GSI, mi and D on the mat sheet with option hb"),
    "PowerCurve": ("XSLOPE's pow option is the same curve, but this import does not read "
                   "RS2's power-curve parameters. Enter them on the mat sheet with option "
                   "pow"),
    "DruckerPrager": "XSLOPE has no Drucker-Prager strength",
}

# The SSR (Shear-Strength-Reduction) settings we surface as metadata. RS2 reduces
# c and tan(phi) by a factor and searches for the factor at which the FE model
# stops converging — its "critical SRF" is the factor of safety. xslope's analog
# is the FEM solve_ssrm path; the LEM importer records these numbers so the user
# can reproduce the run, and never invents an LEM search to stand in for them.
_SRF_KEYS = ("strength_reduction_analysis", "auto_SRF", "initial_SRF", "final_SRF",
             "change_in_SRF", "delta_FS", "maxiter_SRF", "tolerance_SRF",
             "tensilestrength_SRF")

# RS2's per-material pore-pressure source, ``iStaticWaterMode`` in the material's
# ``newmaterialsprop N`` block. RS2 does not label the codes; these were decoded
# against 298 public verification models by cross-checking each candidate against
# the vendor's OWN solved nodal pore-pressure field in the same file:
#
#   0  no static source — pore pressure comes from RS2's finite-element (or
#      transient) groundwater solve. Occurs only when gw_type is "Finite Element
#      Analysis" or "Transient" (113 material slots, no exception), and every such
#      file has no solved 'pore pressure:' block at all.
#   2  ru pore-pressure ratio, value = ``material properties:`` row token 68.
#      The 9 mode-2 files with a non-zero solved pore-pressure field are exactly
#      the 9 with a non-zero token 68, and the vendor's own u_max equals
#      ru*gamma*H exactly on each. ru = 0 (the default) therefore means dry.
#   3  piezometric line, id in ``piezo_to_use`` (equal to the ``material piezos:``
#      column in all 298 files). mode 3 <=> piezo_to_use > 0 in all 138 slots.
#   4  pore-pressure / total-head grid (the ``gwgrids:`` section). The 5 mode-4
#      files are exactly the 5 with a non-empty gwgrids block.
#
# RS2 also offers constant-PWP and Hu sources whose codes this corpus never
# exercises; an unrecognised code is reported loudly, never treated as dry.
_WATER_MODE_FE = 0
_WATER_MODE_RU = 2
_WATER_MODE_PIEZO = 3
_WATER_MODE_GRID = 4

# Token positions in a ``material properties:`` numeric row (0-based). Unit weight
# is token 1 (verified against known ACADS values: 20, 19.5). ru is token 68 —
# see the _WATER_MODE_RU note above for how it was verified. All 676 rows across
# the 298 verification models are 94 tokens; shorter rows (older dialects) are
# read defensively with a length guard.
_GAMMA_TOKEN = 1
_RU_TOKEN = 68
# Token 67 is RS2's Hu-type pore-pressure reduction for a piezometric-line material:
# 1 reduces the pressure by cos^2 of the line's slope (xslope's 'phreatic' line), 0
# leaves it gamma_w times the vertical depth ('piezo'). Decoded against RS2's own
# solved nodal pore pressure under sloping parts of the line: it separates the two
# readings in all 34 files where they differ (31 plain, 3 reduced).
_HU_TOKEN = 67

# A model in "Metric MPa" states stresses and moduli in MPa and unit weights in
# MN/m3. xslope's metric system is kPa and kN/m3, so those values are multiplied by
# 1000 (the convention of the RS2 joint verification builder); lengths are meters
# either way.
_MPA_TO_KPA = 1000.0


# --------------------------------------------------------------------------------------
# Text grammar
# --------------------------------------------------------------------------------------

def _find(lines, header, start=0):
    """Index of the first line whose stripped text equals ``header``, or -1."""
    for i in range(start, len(lines)):
        if lines[i].strip() == header:
            return i
    return -1


def _block(lines, header):
    """The [start, end] line indices of a ``<name> start:`` / ``<name> end:`` block.

    ``header`` is the start line (e.g. ``'v6 geometry start:'``); the matching end
    swaps 'start' for 'end'. Returns (-1, -1) if the block is absent.
    """
    s = _find(lines, header)
    if s < 0:
        return -1, -1
    end_header = header.replace("start:", "end:")
    e = _find(lines, end_header, s + 1)
    return s, e


def _model_description(lines):
    """Parse the ``model description:`` section into a flat ``{key: value}`` dict.

    Handles the .fea dialect where a key's value can sit on the following line
    (``version:`` then ``11.028``): a ``key:`` with an empty value takes the next
    body line as its value when that line is itself not a ``key: value`` pair.
    """
    s = _find(lines, "model description:")
    if s < 0:
        return {}
    # The section runs to the first blank line (every entry is a key line, and the
    # dialect where a value sits on its own line — ``version:`` then ``11.028`` —
    # rules out breaking on "a line that ends in ':'", since ``version:`` does).
    body = []
    for i in range(s + 1, len(lines)):
        if lines[i].strip() == "":
            break
        body.append(lines[i])
    md = {}
    for i, ln in enumerate(body):
        m = re.match(r"\s*([\w ]+?):\s*(.*)$", ln)
        if not m:
            continue
        key, val = m.group(1).strip(), m.group(2).strip()
        if val == "" and i + 1 < len(body):
            nxt = body[i + 1]
            if nxt.strip() and ":" not in nxt:
                val = nxt.strip()
        md[key] = val
    return md


def _fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _read_dpoint_array(lines, i):
    """Read a ``dpoint array start:`` block beginning at/after line ``i``.

    Returns (list of (x, y), index just past the array end). The array is
    ``num points: N`` followed by ``k: x, y`` lines.
    """
    while i < len(lines) and "dpoint array start:" not in lines[i]:
        i += 1
    n = 0
    j = i + 1
    while j < len(lines):
        s = lines[j].strip()
        if s.startswith("num points:"):
            n = int(s.split(":", 1)[1])
            j += 1
            break
        j += 1
    pts = []
    for k in range(j, j + n):
        after = lines[k].split(":", 1)[1]
        x, y = after.split(",")
        pts.append((float(x), float(y)))
    return pts, j + n


def _parse_boundaries(lines):
    """The v6-geometry boundaries: ``[{'type': str, 'pts': [(x, y), ...]}, ...]``.

    Each boundary carries only its defining vertices (its discretization — the FE
    meshing subdivision — is skipped). ``type`` is 'external', 'material',
    'excavation', 'joint' or 'pile_geotextile'. ``closed`` is True when RS2 writes one
    discretized segment per vertex, so the last vertex joins the first (Joint #021's
    42-vertex excavation; every material boundary in the public set is open).
    """
    s, e = _block(lines, "v6 geometry start:")
    if s < 0:
        return []
    boundaries = []
    i = s
    while i < e:
        m = re.match(r'\s*type:\s*"([^"]+)"', lines[i])
        if m:
            cur = {"type": m.group(1), "pts": [], "segments": 0}
            boundaries.append(cur)
            i += 1
            continue
        if lines[i].strip() == "vertices start:":
            pts, i = _read_dpoint_array(lines, i)
            if boundaries:
                boundaries[-1]["pts"] = pts
            continue
        if boundaries and re.match(r"\s*disc on segment \d+ start:", lines[i]):
            boundaries[-1]["segments"] += 1
        i += 1
    for b in boundaries:
        b["closed"] = len(b["pts"]) >= 3 and b.pop("segments") == len(b["pts"])
    return boundaries


def _parse_material_mesh_seeds(lines):
    """The coarse material-mesh triangles: ``[(Polygon, material_number), ...]``.

    RS2 tags material zones with a sparse seed triangulation — not a full tiling,
    so it cannot build the zones by itself (unlike Slide2's cells), but each
    triangle lies inside exactly one zone and names its material. That is enough to
    label the polygons the boundaries polygonize into.

    A staged model gives each triangle a material per stage (``stage 1: 1`` /
    ``stage 2: 0``, where 0 is no material: an excavated region). The import takes the
    LAST stage, so ``seeds`` carries each triangle's last-stage material. Returns
    ``(seeds, n_stages, n_changed)``: the number of stages, and how many seed
    triangles change material between the first stage and the last.
    """
    s, e = _block(lines, "materials mesh start:")
    if s < 0:
        return [], 1, 0
    n_stages = 1
    for k in range(s, min(s + 4, e)):
        m = re.match(r"\s*num valid stages:\s*(\d+)", lines[k])
        if m:
            n_stages = max(1, int(m.group(1)))
    seeds, changed = [], 0
    i = s
    while i < e:
        if lines[i].strip().startswith("P1:"):
            def pt(k):
                x, y = lines[k].split(":", 1)[1].split(",")
                return (float(x), float(y))
            tri = Polygon([pt(i), pt(i + 1), pt(i + 2)])
            stages = {}
            k = i + 3
            while k < e and not re.match(r"\s*element \d+ end:", lines[k]):
                m = re.match(r"\s*stage (\d+):\s*(-?\d+)", lines[k])
                if m:
                    stages[int(m.group(1))] = int(m.group(2))
                k += 1
            if stages and tri.is_valid and tri.area > 0:
                last = stages.get(n_stages, stages[max(stages)])
                first = stages.get(1, last)
                seeds.append((tri, last))
                changed += first != last
            i = k
            continue
        i += 1
    return seeds, n_stages, changed


def _parse_material_types(lines):
    """The defined materials, 1-based order. Each entry is a dict with the strength
    model and the fields off its ``Plasticity Specifications`` line.

    Read from the labelled ``material types:`` section (``material N: name`` /
    ``Elastic Properties: MODEL`` / ``nu: n E: e`` / ``Plasticity Specifications:
    MODEL`` / ``C: c phi: p dil: d T: t ... Phi_b: pb Air_Entry: ae UseUnsaturated:
    uu``). Unit weight is NOT here — it is filled in from ``material properties:`` by
    the caller. Beyond c/phi we also carry:

      ``E``, ``nu``  the linear-elastic pair off the ``Elastic Properties`` line, in
                  the model's own stress unit — the constants RS2 solved the file's
                  own SSR with. ``None`` when the file states none. This block, NOT
                  the positional ``material properties:`` row, is the solver's input
                  deck: the two disagree on 14 of the 636 materials in the public
                  verification archive, always on a material RS2 left elastic, where
                  the row still holds a stale GUI default.
      ``t_cut``   RS2's per-material tensile strength ``T`` (a Rankine cap on the
                  major principal stress), which is exactly xslope's t_cut; ``None``
                  when the line has no ``T`` (e.g. an elastic 'Non' material).
      ``tr``      the RESIDUAL tensile strength ``Tr`` (brittle/post-peak drop). xslope
                  has no brittle-failure model, so the caller reports it rather than
                  mapping it.
      ``phi_b``, ``air_entry``, ``use_unsat`` — the unsaturated (Fredlund) fields.
                  ``use_unsat`` (RS2's ``UseUnsaturated`` flag) is what makes ``phi_b``
                  active; without it RS2 ignores the angle, so the caller only maps
                  ``phi_b`` when the flag is on.
    """
    s = _find(lines, "material types:")
    if s < 0:
        return []
    # Section ends at the next column-0 header.
    e = s + 1
    while e < len(lines) and not (lines[e] and not lines[e][0].isspace()
                                  and lines[e].rstrip().endswith(":")):
        e += 1
    mats = []
    cur = None
    for i in range(s + 1, e):
        ln = lines[i]
        m = re.match(r"material\s+(\d+):\s*(.*)$", ln.strip())
        if m:
            cur = {"num": int(m.group(1)), "name": m.group(2).strip() or f"material {m.group(1)}",
                   "model": "", "c": 0.0, "phi": 0.0, "t_cut": None, "tr": None,
                   "phi_b": None, "air_entry": None, "use_unsat": None,
                   "elastic_model": "", "E": None, "nu": None, "dil": 0.0,
                   "gamma_w": None}
            mats.append(cur)
            continue
        if cur is None:
            continue
        # The 'solid properties' line carries the pore fluid's density and gravity
        # ('rhoS: 3.08 rhoF: 1.00034 ... Gravity: 9.80665'); their product is the
        # model's unit weight of water (9.81 kN/m3, 62.4 pcf, 0.00981 MN/m3 in the
        # verification files, and 1 or 10 in a few groundwater ones).
        if "rhoF:" in ln and "Gravity:" in ln:
            sp = dict(re.findall(r"(\w+):\s*(-?[\d.eE+]+)", ln))
            if "rhoF" in sp and "Gravity" in sp:
                cur["gamma_w"] = _fnum(sp["rhoF"]) * _fnum(sp["Gravity"])
            continue
        m = re.match(r"Plasticity Specifications:\s*(\S+)", ln.strip())
        if m:
            cur["model"] = m.group(1)
            continue
        m = re.match(r"Elastic Properties:\s*(\S+)", ln.strip())
        if m:
            cur["elastic_model"] = m.group(1)
            continue
        # The elastic-constant line that follows ``Elastic Properties``. Every one of
        # the 636 materials in the public archive is ``LinearElastic`` and writes
        # exactly ``nu: <nu> E: <E>``; a richer elastic model would write other keys,
        # which fall through here and leave E/nu unset for the caller to report.
        m = re.match(r"nu:\s*(-?[\d.eE+]+)\s+E:\s*(-?[\d.eE+]+)", ln.strip())
        if m:
            cur["nu"] = _fnum(m.group(1))
            cur["E"] = _fnum(m.group(2))
            continue
        # The strength-parameter line (only present for a failure-criterion model —
        # a 'Non'/elastic material has none). It is a flat run of ``Key: value``
        # tokens; parse them all so T, Tr and the unsaturated fields come across too.
        stripped = ln.strip()
        if stripped.startswith("C:"):
            params = {k: v for k, v in re.findall(r"(\w+):\s*(-?[\d.eE+]+)", stripped)}
            cur["c"] = _fnum(params.get("C"))
            cur["phi"] = _fnum(params.get("phi"))
            if "T" in params:
                cur["t_cut"] = _fnum(params["T"])
            if "Tr" in params:
                cur["tr"] = _fnum(params["Tr"])
            if "Phi_b" in params:
                cur["phi_b"] = _fnum(params["Phi_b"])
            if "Air_Entry" in params:
                cur["air_entry"] = _fnum(params["Air_Entry"])
            if "UseUnsaturated" in params:
                cur["use_unsat"] = _fnum(params["UseUnsaturated"])
            cur["dil"] = _fnum(params.get("dil"), 0.0)
            continue
        # A Mohr-Coulomb cohesion that changes with depth below a datum (RS2's "datum
        # dependent" cohesion), on the line after the strength line:
        #   Ctype: 0 CChange: 9.8 Cdatum: -20 ResCchange: 9.8 CchangeFlag: 1
        #   CcutoffFlag: 0 Ccutoff: 0 ResCcutFlag: 0 ResCcutoff: 0
        # CchangeFlag switches it on; C is then the cohesion at elevation Cdatum and
        # CChange its rate of increase per unit depth below it. Ccutoff, when
        # CcutoffFlag is on, is a maximum (a minimum if the rate is negative). Ctype
        # is RS2's datum type: every file seen writes 0 with a datum elevation, the
        # vertical "Depth" type; the other, "Radial", measures from a center point.
        if stripped.startswith("Ctype:"):
            params = {k: v for k, v in re.findall(r"(\w+):\s*(-?[\d.eE+]+)", stripped)}
            cur["c_datum"] = {
                "type": int(_fnum(params.get("Ctype"))),
                "on": bool(_fnum(params.get("CchangeFlag"))),
                "rate": _fnum(params.get("CChange")),
                "datum": _fnum(params.get("Cdatum")),
                "cutoff": (_fnum(params.get("Ccutoff"))
                           if _fnum(params.get("CcutoffFlag")) else None),
            }
    return mats


def _parse_material_property_rows(lines):
    """The ``material properties:`` numeric rows: ``{material_number: [tokens]}``.

    The section is name/numeric-row pairs in material-number order. The row is a
    flat run of whitespace-separated numbers whose meaning is positional; the two
    positions this importer reads are ``_GAMMA_TOKEN`` (unit weight) and
    ``_RU_TOKEN`` (the ru pore-pressure ratio). Rows are returned whole so the
    caller can length-guard each position it wants.
    """
    s = _find(lines, "material properties:")
    if s < 0:
        return {}
    e = s + 1
    while e < len(lines) and not (lines[e] and not lines[e][0].isspace()
                                  and lines[e].rstrip().endswith(":")):
        e += 1
    rows = {}
    num = 0
    i = s + 1
    while i < e:
        row = lines[i].strip()
        # A numeric row starts with a number; a name row does not.
        if row and re.match(r"^-?\d", row):
            fields = row.split()
            if len(fields) >= 2:
                num += 1
                rows[num] = fields
        i += 1
    return rows


def _row_token(row, index, default=0.0):
    """Token ``index`` of a ``material properties:`` row as a float, length-guarded."""
    if row is None or len(row) <= index:
        return default
    return _fnum(row[index], default)


def _parse_static_water_modes(lines):
    """Per-material static pore-pressure source, from the ``newmaterialsprop`` blocks.

    Each material slot has a ``newmaterialsprop N start:``..``end:`` block (N is the
    1-based material number) carrying ``iStaticWaterMode`` — which of RS2's water
    sources that material draws from — and ``piezo_to_use``, the piezometric-line id
    the mode-3 source reads. Returns ``{material_number: {"mode": int, "piezo": int}}``;
    an absent section (an older dialect) returns ``{}`` and the caller falls back to
    the ``material piezos:`` column.

    See the ``_WATER_MODE_*`` constants for the decoded meaning of each mode.
    """
    start = re.compile(r"^\s*newmaterialsprop\s+(\d+)\s+start:\s*$")
    end = re.compile(r"^\s*newmaterialsprop\s+(\d+)\s+end:\s*$")
    out = {}
    cur = None
    for ln in lines:
        m = start.match(ln)
        if m:
            cur = out.setdefault(int(m.group(1)), {"mode": None, "piezo": 0})
            continue
        if end.match(ln):
            cur = None
            continue
        if cur is None:
            continue
        s = ln.strip()
        if cur["mode"] is None and s.startswith("iStaticWaterMode:"):
            cur["mode"] = int(_fnum(s.split(":", 1)[1], -1))
        elif s.startswith("piezo_to_use:"):
            cur["piezo"] = int(_fnum(s.split(":", 1)[1], 0))
    return {n: v for n, v in out.items() if v["mode"] is not None}


def _parse_gwgrid_points(lines):
    """Number of points in RS2's pore-pressure / total-head grid (0 = none).

    The ``gwgrids:`` section is: grid count, then the point count, then the grid.
    xslope has no grid water source, so only the count is read — it is what makes
    the "imported as zero" caveat fire.
    """
    s = _find(lines, "gwgrids:")
    if s < 0 or s + 2 >= len(lines):
        return 0
    try:
        return int(_fnum(lines[s + 2].strip(), 0))
    except (ValueError, IndexError):
        return 0


def _parse_piezos(lines):
    """The piezometric lines: ``{line_id: [(x, y), ...]}``.

    The ``piezos:`` section is: line count, then per line an id, a point count, and
    that many ``x y`` rows. Absent section (a dry model) -> empty dict.
    """
    s = _find(lines, "piezos:")
    if s < 0:
        return {}
    i = s + 1
    if i >= len(lines):
        return {}
    try:
        nlines = int(lines[i].strip())
    except (ValueError, IndexError):
        return {}
    i += 1
    out = {}
    for _ in range(nlines):
        if i + 1 >= len(lines):
            break
        pid = int(lines[i].strip())
        npts = int(lines[i + 1].strip())
        i += 2
        pts = []
        for k in range(i, i + npts):
            parts = lines[k].strip().split()
            if len(parts) >= 2:
                pts.append((float(parts[0]), float(parts[1])))
        out[pid] = pts
        i += npts
    return out


def _parse_material_piezos(lines):
    """Per-material piezo-line id (0 = none): ``{material_number: piezo_id}``."""
    s = _find(lines, "material piezos:")
    if s < 0:
        return {}
    out = {}
    num = 0
    for i in range(s + 1, len(lines)):
        row = lines[i].strip()
        if not row or not re.match(r"^-?\d", row):
            break
        num += 1
        out[num] = int(_fnum(row))
    return out


def _kv_in(lines, start, end, key):
    """First ``key: value`` value in [start, end), stripped, or None.

    The colon anchors the key, so ``angle`` never matches ``angle_to_bound`` and
    ``magnitude1`` never matches ``magnitude2``.
    """
    pat = re.compile(rf"\s*{re.escape(key)}:\s*(.*)$")
    for k in range(start, end):
        m = pat.match(lines[k])
        if m:
            return m.group(1).strip()
    return None


def _parse_one_distributed_load(lines, start, end):
    """Parse one ``distributed load K start:``..``end:`` sub-block into a dict.

    Carries the applied vertices (the polyline the load sits on), the load name, and
    the ``Dist Load Settings`` that decide how to price it: whether it is a
    piezo-driven groundwater (ponded-water) load, its referenced piezo, its type and
    angle (only a perpendicular ``normal`` maps onto xslope), and its magnitudes.
    """
    verts = []
    for k in range(start, end):
        if lines[k].strip() == "vertices start:":
            verts, _ = _read_dpoint_array(lines, k)
            break

    def g(key):
        return _kv_in(lines, start, end, key)

    def gbool(key):
        return (g(key) or "").strip().strip('"').lower() in ("yes", "true", "1", "on")

    return {
        "name": (g("strLoadName") or "").strip().strip('"'),
        "vertices": verts,
        "type": (g("type") or "normal").strip().strip('"').lower(),
        "triangular": gbool("triangular"),
        "angle": _fnum(g("angle")),
        "angle_to_bound": _fnum(g("angle_to_bound")),
        "flip_angle": gbool("flip angle"),
        "magnitude1": _fnum(g("magnitude1"), 1.0),
        "magnitude2": _fnum(g("magnitude2"), 1.0),
        "is_groundwater": gbool("is_groundwater"),
        "use_calculated_pwp": gbool("use_calculated_pwp"),
        "total_head": _fnum(g("totalhead1"), None),
        "is_staged": gbool("is staged"),
        "uses_piezos": gbool("usesPiezos"),
        "uses_grids": gbool("usesGrids"),
        "piezo_id": int(_fnum(g("piezoID"), 0)),
        "grid_id": int(_fnum(g("gridID"), 0)),
    }


def _parse_distributed_loads(lines):
    """The ``new distributed loads`` block as a list of load dicts (empty if absent).

    Mirrors ``_parse_piezos``: the block is a count then one ``distributed load K
    start:``/``end:`` sub-block each. RS2 stores ponded water HERE, as explicit
    normal loads flagged ``is_groundwater``+``usesPiezos`` whose intensity is the
    water pressure on the boundary they name — so unlike Slide2/SLOPE/W the water is
    NOT synthesized from ground-vs-piezo; RS2's own load objects are authoritative
    (its piezo convention is a whole-domain surface, which the generic synthesis
    reads wrong). The pricing is done in ``fez_to_slope_data``; this only reads.
    """
    s, e = _block(lines, "new distributed loads start:")
    if s < 0:
        return []
    loads = []
    i = s + 1
    while i < e:
        m = re.match(r"\s*distributed load (\d+) start:", lines[i])
        if not m:
            i += 1
            continue
        end_tag = f"distributed load {m.group(1)} end:"
        j = i + 1
        while j < e and lines[j].strip() != end_tag:
            j += 1
        loads.append(_parse_one_distributed_load(lines, i, j))
        i = j + 1
    return loads


def _parse_line_loads(lines):
    """The ``new line loads`` block as a list of load dicts (empty if absent).

    The block closes with ``new lineloads end:`` (no space), and each load is a
    ``Line load K start:``/``end:`` sub-block with ``the_point: x, y`` and the same
    ``... Settings`` keys a distributed load has.
    """
    s = _find(lines, "new line loads start:")
    if s < 0:
        return []
    e = s + 1
    while e < len(lines) and not re.match(r"\s*new line ?loads end:", lines[e]):
        e += 1
    loads = []
    i = s + 1
    while i < e:
        m = re.match(r"\s*Line load (\d+) start:", lines[i], re.I)
        if not m:
            i += 1
            continue
        j = i + 1
        while j < e and not re.match(rf"\s*Line load {m.group(1)} end:", lines[j], re.I):
            j += 1

        def g(key):
            return _kv_in(lines, i, j, key)

        pt = (g("the_point") or "").split(",")
        loads.append({
            "name": (g("strLoadName") or "").strip().strip('"'),
            "point": ((_fnum(pt[0]), _fnum(pt[1])) if len(pt) == 2 else None),
            "type": (g("type") or "").strip().strip('"').lower(),
            "angle": _fnum(g("angle")),
            "flip_angle": (g("flip angle") or "").strip().lower() == "yes",
            "magnitude": _fnum(g("magnitude1"), 0.0),
            "is_staged": (g("is staged") or "").strip().lower() == "yes",
        })
        i = j + 1
    return loads


def _parse_force_deck(lines):
    """The solved ``forces:`` deck: ``[(x, y, fx, fy), ...]`` at mesh nodes, in the
    model's own units. ``[]`` when the file was never solved or has no nodal force."""
    s = _find(lines, "forces:")
    if s < 0:
        return []
    rows = []
    for i in range(s + 1, len(lines)):
        m = re.match(r"\s*n:\s*(\d+)\s+fx:\s*(\S+)\s+fy:\s*(\S+)", lines[i])
        if not m:
            break
        rows.append((int(m.group(1)), _fnum(m.group(2)), _fnum(m.group(3))))
    if not rows:
        return []
    n_start = next((i for i, ln in enumerate(lines) if ln.startswith("nodes:")), -1)
    if n_start < 0:
        return []
    nodes = _parse_mesh_nodes(lines, n_start)
    return [(nodes[n][0], nodes[n][1], fx, fy) for n, fx, fy in rows if n in nodes]


def _line_loads_to_lloads(loads, force_deck, scale=1.0):
    """RS2 line loads -> xslope lloads rows, or a reason each one was left out.

    A ``global angle`` line load with no flip pushes along its stored angle,
    measured from +x, which is the lloads sheet's Angle. That reading is taken only
    when the file's own solved ``forces:`` deck confirms it: a nodal force at the
    load's point equal to magnitude x (cos a, sin a). The four line loads in the
    public verification files (joint #001 a-d, angle 0) are confirmed this way: RS2
    solved each as fx = +magnitude, fy = 0. Any other load type, a flipped one, or a
    file with no deck to check against is reported, not guessed at.
    Returns ``(lloads, notes)``.
    """
    out, notes = [], []
    for ld in loads:
        name = ld.get("name") or "unnamed line load"
        pt = ld.get("point")
        if ld.get("type") != "global angle" or ld.get("flip_angle") or pt is None:
            notes.append(f"'{name}' was not imported: its direction setting "
                         f"('{ld.get('type')}'"
                         + (", flipped" if ld.get("flip_angle") else "")
                         + ") has not been checked against a solved RS2 file")
            continue
        m, a = ld["magnitude"], ld["angle"]
        want = (m * cos(radians(a)), m * sin(radians(a)))
        tol = 1e-6 * max(abs(m), 1e-12)
        hit = [f for f in force_deck
               if abs(f[0] - pt[0]) <= 1e-6 * max(1.0, abs(pt[0]))
               and abs(f[1] - pt[1]) <= 1e-6 * max(1.0, abs(pt[1]))]
        if not hit or any(abs(f[2] - want[0]) > tol or abs(f[3] - want[1]) > tol
                          for f in hit):
            notes.append(
                f"'{name}' was not imported: "
                + ("the file carries no solved nodal force at its point"
                   if not hit else "RS2's own solved force at its point "
                   f"({hit[0][2]:g}, {hit[0][3]:g}) does not match magnitude {m:g} at "
                   f"{a:g} degrees")
                + ", so its direction could not be confirmed")
            continue
        out.append({"x": float(pt[0]), "y": float(pt[1]), "P": float(m * scale),
                    "angle": float(a), "label": name})
    return out, notes


# --------------------------------------------------------------------------------------
# The solved traction deck — RS2's own answer for what each load does
# --------------------------------------------------------------------------------------
#
# A solved .fez carries a ``tractions:`` deck: one row per loaded ELEMENT SIDE, giving
# the assembled edge traction vector (qx, qy) at each of that side's mesh nodes, in
# GLOBAL coordinates and in the model's own stress unit::
#
#     e: 1404 side: 1 qx1: 0 qy1: -23.333 qx2: 0 qy2: -21.667 qx3: 0 qy3: -20 flag_water: 0
#
# It is the vendor's own answer to "what does this load actually do", independent of
# the load object's flags, and it is what an importer must score itself against when
# a flag's meaning is ambiguous. RS2's ``global angle`` loads are exactly that case:
# #006 stores 270 degrees with ``flip angle: yes`` and its Slide2-import twin #009
# stores -90 with no flip, and BOTH decks push straight down at the same magnitude, so
# no reading of the stored angle and flip pair explains both. The deck does.
#
# Reading a side needs the mesh: ``nodes:`` (id -> x, y), ``elements:`` (id -> type and
# node list) and the ``element types:`` table that says whether a type is linear (2
# nodes per side) or quadratic (3). An UNSOLVED file has no deck, which is not a
# licence to guess — see _distributed_loads_to_dloads.

_NODE_ROW = re.compile(r"\s*(\d+)\s+x:\s*(-?[\d.eE+-]+)\s+y:\s*(-?[\d.eE+-]+)\s*$")
_ELEM_ROW = re.compile(r"\s*(\d+)\s+type:\s*(\S+)\s+nodes:\s*\[([^\]]*)\]")
_ELEM_TYPE_ROW = re.compile(r"\s*(\w+)\s*=\s*type:\s*\S+\s+order:\s*(\S+)")
_TRACTION_ROW = re.compile(r"\s*e:\s*(\d+)\s+side:\s*(\d+)\s+(.*)$")


def _parse_element_orders(lines):
    """``{element type name: 'linear'|'quadratic'}`` from the ``element types:`` table."""
    s = _find(lines, "element types:")
    if s < 0:
        return {}
    orders = {}
    for i in range(s + 1, len(lines)):
        if not lines[i].strip():
            break
        m = _ELEM_TYPE_ROW.match(lines[i])
        if m:
            orders[m.group(1)] = m.group(2).strip().lower()
    return orders


def _parse_mesh_nodes(lines, start):
    """``{node id: (x, y)}`` from the ``nodes:`` rows beginning after ``start``."""
    nodes = {}
    for i in range(start + 1, len(lines)):
        m = _NODE_ROW.match(lines[i])
        if not m:
            break
        nodes[int(m.group(1))] = (_fnum(m.group(2)), _fnum(m.group(3)))
    return nodes


def _parse_mesh_elements(lines, start):
    """``{element id: (type, [node ids])}`` from the ``elements:`` rows after ``start``."""
    elems = {}
    for i in range(start + 1, len(lines)):
        m = _ELEM_ROW.match(lines[i])
        if not m:
            break
        elems[int(m.group(1))] = (m.group(2),
                                  [int(t) for t in m.group(3).split(",") if t.strip()])
    return elems


def _side_indices(n_nodes, quadratic, side):
    """Node positions within an element's node list for its 1-based ``side``.

    RS2 stores a quadratic element corner-first and alternating (``[c1, m1, c2, m2,
    ...]``), so side k spans positions 2(k-1), 2(k-1)+1, 2(k-1)+2; a linear element
    spans k-1, k. Both wrap on the last side.
    """
    step = 2 if quadratic else 1
    i0 = step * (side - 1)
    return [(i0 + k) % n_nodes for k in range(step + 1)]


def _parse_traction_deck(lines):
    """The solved ``tractions:`` deck as a list of loaded element SIDES.

    Each side is ``[(x, y, qx, qy), ...]`` at its own mesh nodes, in the model's own
    coordinates and stress unit. Returns ``[]`` when the file carries no solved deck
    (an unsolved model), which callers must treat as "no oracle", never as "no load".
    """
    s = _find(lines, "tractions:")
    if s < 0:
        return []
    rows = []
    for i in range(s + 1, len(lines)):
        m = _TRACTION_ROW.match(lines[i])
        if not m:
            break
        rows.append((int(m.group(1)), int(m.group(2)),
                     dict(re.findall(r"(\w+):\s*(-?[\d.eE+-]+)", m.group(3)))))
    if not rows:
        return []

    n_start = next((i for i, ln in enumerate(lines) if ln.startswith("nodes:")), -1)
    e_start = next((i for i, ln in enumerate(lines) if ln.startswith("elements:")), -1)
    if n_start < 0 or e_start < 0:
        return []
    nodes = _parse_mesh_nodes(lines, n_start)
    elems = _parse_mesh_elements(lines, e_start)
    orders = _parse_element_orders(lines)

    deck = []
    for eid, side, kv in rows:
        ent = elems.get(eid)
        if ent is None:
            continue
        etype, nl = ent
        if not nl or side < 1:
            continue
        quadratic = orders.get(etype, "quadratic") == "quadratic"
        pts = []
        for k, ix in enumerate(_side_indices(len(nl), quadratic, side), start=1):
            xy = nodes.get(nl[ix])
            if xy is None or f"qx{k}" not in kv:
                pts = []
                break
            pts.append((xy[0], xy[1], _fnum(kv[f"qx{k}"]), _fnum(kv[f"qy{k}"])))
        if pts:
            deck.append(pts)
    return deck


# RS2 load ``type`` -> xslope distributed-load Direction (the dloads sheet's v21
# Direction cell). ``normal`` is a pressure perpendicular to the loaded boundary;
# ``vertical`` is a gravity surcharge, the same resultant straight down with no
# horizontal component. A ``global angle`` load can ALSO be vertical (see
# ``_global_angle_is_vertical``); every other RS2 type (shear/parallel, an angle that
# is not a quarter turn) has no xslope equivalent and is reported-not-imported.
_LOAD_TYPE_DIRECTION = {"normal": "normal", "vertical": "vertical"}

#: Degrees of slack allowed when calling a stored load angle a quarter turn. RS2
#: writes these as exact integers, so this only absorbs float noise.
_ANGLE_TOL = 1e-6


def _global_angle_is_vertical(load):
    """True when a ``global angle`` load points straight up or straight down.

    RS2's ``global angle`` type aims a load at a fixed angle in GLOBAL coordinates
    rather than relative to the boundary. When that angle is a quarter turn (the
    archive writes -90 and 270) the load has no horizontal component at all, which is
    exactly xslope's Direction='vertical'; at any other angle it has one, and xslope's
    distributed load cannot express it. Which way a quarter turn points is NOT decided
    here — see ``_deck_confirms_vertical``.
    """
    if str(load.get("type", "")).strip().lower() != "global angle":
        return False
    if abs(load.get("angle_to_bound", 0.0)) > _ANGLE_TOL:
        return False
    return abs(abs(load.get("angle", 0.0)) % 180.0 - 90.0) <= _ANGLE_TOL


def _block_magnitude_at(block, dist):
    """The block's ``Normal`` interpolated at arc length ``dist`` along its polyline."""
    run = 0.0
    for a, b in zip(block, block[1:]):
        seg = ((b["X"] - a["X"]) ** 2 + (b["Y"] - a["Y"]) ** 2) ** 0.5
        if seg <= 0.0:
            continue
        if dist <= run + seg:
            t = min(1.0, max(0.0, (dist - run) / seg))
            return a["Normal"] + (b["Normal"] - a["Normal"]) * t
        run += seg
    return block[-1]["Normal"]


def _deck_confirms_vertical(block, deck):
    """Score a candidate DOWNWARD vertical dload against the model's solved deck.

    Returns ``(ok, reason)``. ``ok`` only when the deck has element sides on this
    load's own polyline and every one of their nodes carries the traction the mapping
    predicts: no horizontal component, and a downward magnitude equal to the block's
    ``Normal`` interpolated at that node. Anything else — an empty deck, a load the
    deck does not cover, an upward or inclined traction, a magnitude that disagrees —
    returns False with the reason, and the caller reports rather than guesses.

    Sides are matched to a load by their MIDPOINT, which is interior to exactly one
    load even where two collinear loads share an end vertex (RS2 #060-slope7 does).
    """
    if not deck:
        return False, "the file carries no solved traction deck to check it against"
    line = LineString([(p["X"], p["Y"]) for p in block])
    length = line.length
    if length <= 0.0:
        return False, "its loaded polyline has zero length"
    peak = max(abs(p["Normal"]) for p in block)
    tol_geom = 1e-6 * max(length, 1.0)
    tol_q = 1e-6 * max(peak, 1.0)

    hits = []
    for side in deck:
        mx = sum(p[0] for p in side) / len(side)
        my = sum(p[1] for p in side) / len(side)
        if line.distance(Point(mx, my)) > tol_geom:
            continue
        for x, y, qx, qy in side:
            dist = line.project(Point(x, y))
            want = _block_magnitude_at(block, dist)
            if abs(qx) > tol_q:
                return False, (f"RS2's own solved traction there is not vertical "
                               f"(qx = {qx:g})")
            if abs(qy + want) > tol_q:
                return False, (f"RS2's own solved traction there is {abs(qy):g} "
                               f"{'downward' if qy < 0 else 'upward'} where the mapping "
                               f"predicts {want:g} downward")
            hits.append(dist)
    if not hits:
        return False, "the solved traction deck covers none of its loaded boundary"
    if (max(hits) - min(hits)) < 0.5 * length:
        return False, ("the solved traction deck covers less than half of its loaded "
                       "boundary, too little to confirm the mapping")
    return True, ""


def _distributed_loads_to_dloads(loads, piezos, gamma_water, deck=(), stress_scale=1.0):
    """Convert parsed RS2 distributed loads into xslope dload blocks.

    Returns ``(dloads, dirs, report)``: each dload block is a list of
    ``{'X','Y','Normal'}`` along the loaded polyline, ``dirs`` is the parallel list of
    Direction words for the dloads sheet, and ``report`` counts what happened.

    * A **ponded-water load** (``is_groundwater``+``usesPiezos``) is priced at its OWN
      vertices as the water pressure ``gamma_w * max(0, piezo_head(x) - y)`` via the
      referenced piezo. This is deliberately NOT the ground-vs-piezo synthesis the
      .gsz/Slide2 importers use: RS2's piezo is a whole-domain surface, so that
      synthesis would invent a spurious plateau — RS2's own load object is authoritative.
    * A **ponded-water load given as a total head** (``is_groundwater`` with neither a
      piezo nor a grid, ``totalhead1: H``) is priced as ``gamma_w * max(0, H - y)``, with
      a vertex added where a segment crosses y = H so the pressure is zero above the
      water. Scored against the solved traction decks of the 52 such loads in the
      public verification files, with each file's own gamma_w: 51 agree at every deck
      node; the 52nd differs at one node just above the water line (0.014 kPa), where
      RS2 integrates over an element side that straddles it. A ponded load that takes
      its pressure from RS2's computed pore pressure (``use_calculated_pwp``) needs the
      finite-element groundwater solution and is reported.
    * A **plain numeric load** imports directly. ``type: "normal"`` becomes a
      Direction='normal' dload (perpendicular to the surface, xslope's historical
      behaviour); ``type: "vertical"`` becomes a Direction='vertical' one — dead weight,
      no horizontal component. Applying a vertical surcharge perpendicular instead adds
      a spurious thrust of tan(surface slope) times the load, which is worth several
      percent on an inclined crest.
    * A **``global angle`` load at a quarter turn** (-90 or 270 in the archive) has no
      horizontal component either, so it maps onto Direction='vertical' too — but only
      after the model's OWN solved traction deck confirms it, per file. The stored
      angle/flip pair cannot be read: #006 writes 270 with ``flip angle: yes`` and its
      twin #009 writes -90 with no flip, and both decks push straight DOWN at the same
      magnitude. So the deck decides, and a file whose deck disagrees with the mapping
      (or that was never solved, and so has no deck) is reported, not guessed at.
    * **Magnitudes.** ``magnitude1`` sits at the FIRST stored vertex and ``magnitude2``
      at the last, but only when ``triangular: yes``; a uniform load carries
      ``magnitude1`` everywhere and leaves ``magnitude2`` unread (RS2 writes a stale
      value there — often 0 — which read as a ramp would silently halve the load). Both
      rules are pinned against the vendor's own solved ``tractions:`` decks, which give
      the assembled edge traction at each mesh node of the loaded boundary.
    * Anything with **no xslope equivalent** — a shear/parallel ``type``, an angle that
      is not a quarter turn, a reversed (``flip angle``) non-angled load, or a
      groundwater load priced from a pore-pressure grid or the computed pore pressure —
      is skipped and counted.

    ``deck`` is the model's solved traction deck (:func:`_parse_traction_deck`); an
    empty one simply means no ``global angle`` load can be confirmed. ``stress_scale``
    multiplies a plain load's magnitude (1000 for a model in MPa); a water load is
    priced from ``gamma_water``, which the caller has already scaled.
    """
    dloads, dirs = [], []
    report = {"water": 0, "water_head": 0, "plain": 0, "vertical": 0,
              "global_vertical": 0, "skipped": 0, "peak": 0.0, "notes": []}
    if stress_scale != 1.0 and deck:
        # The deck is in the file's own stress unit; the blocks are scaled.
        deck = [[(x, y, qx * stress_scale, qy * stress_scale) for x, y, qx, qy in side]
                for side in deck]

    def _skip(load, why):
        report["skipped"] += 1
        name = str(load.get("name") or "").strip()
        report["notes"].append(f"'{name or 'unnamed load'}' was not imported: {why}")

    for load in loads:
        verts = load.get("vertices") or []
        direction = _LOAD_TYPE_DIRECTION.get(load.get("type", "normal"))
        # A quarter-turn ``global angle`` load is vertical; the deck confirms it below.
        from_global_angle = direction is None and _global_angle_is_vertical(load)
        if from_global_angle:
            direction = "vertical"
        angled = (abs(load.get("angle", 0.0)) > 1e-9
                  or abs(load.get("angle_to_bound", 0.0)) > 1e-9)
        if len(verts) < 2 or direction is None or (angled and not from_global_angle):
            _skip(load, "its direction has no xslope equivalent (a distributed load "
                        "acts either perpendicular to the surface or straight down)")
            continue
        if load.get("flip_angle") and not from_global_angle:
            # ``flip angle: yes`` reverses the load: RS2's own traction deck for the one
            # flipped non-angled load in the public verification set writes it pulling
            # AWAY from the boundary. One sample is not a convention, and importing an
            # uplift as a surcharge would be a silent sign error, so it is reported.
            # (A ``global angle`` load carries the flag too, and there the deck settles
            # it — which is why that path ignores this check.)
            _skip(load, "RS2 reverses it ('flip angle'), which aims it away from the "
                        "boundary")
            continue

        pts = pl = None
        head_h = None
        if load.get("is_groundwater"):
            if load.get("use_calculated_pwp"):
                _skip(load, "it is a ponded-water load priced from RS2's computed pore "
                            "pressure, which needs the finite-element groundwater "
                            "solution this import does not carry")
                continue
            if load.get("uses_grids"):
                _skip(load, "it is a ponded-water load priced from RS2's pore-pressure "
                            "grid, which this import does not read")
                continue
            if not load.get("uses_piezos"):
                head_h = load.get("total_head")
                if head_h is None:
                    _skip(load, "it is a ponded-water load that names no piezometric "
                                "line, grid or total head to price it from")
                    continue
            else:
                pts = piezos.get(load.get("piezo_id", 0))
                if not pts or len(pts) < 2:
                    _skip(load, "the piezometric line it names is missing or degenerate")
                    continue
                pl = LineString(pts)

        m1 = load.get("magnitude1", 1.0)
        m2 = load.get("magnitude2", 1.0) if load.get("triangular") else m1
        n = len(verts)
        block = []
        if head_h is not None:
            # Total head: gamma_w * max(0, H - y), linear along each segment below the
            # water, so a vertex where a segment crosses y = H keeps it exact.
            for idx, (x, y) in enumerate(verts):
                if idx:
                    x0, y0 = verts[idx - 1]
                    if (y0 - head_h) * (y - head_h) < 0:
                        t = (head_h - y0) / (y - y0)
                        block.append({"X": float(x0 + t * (x - x0)), "Y": float(head_h),
                                      "Normal": 0.0})
                block.append({"X": float(x), "Y": float(y),
                              "Normal": float(gamma_water * max(0.0, head_h - y))})
        for idx, (x, y) in enumerate(verts if head_h is None else []):
            mag = m1 + (m2 - m1) * (idx / (n - 1) if n > 1 else 0.0)
            if pl is not None:
                head = _y_on(pl, x)
                if head is None:                  # x past the piezo's span: clamp to its end
                    head = pts[0][1] if x < pts[0][0] else pts[-1][1]
                normal = mag * gamma_water * max(0.0, head - y)
            else:
                normal = mag * stress_scale
            block.append({"X": float(x), "Y": float(y), "Normal": float(normal)})

        if not any(abs(p["Normal"]) > 1e-9 for p in block):
            _skip(load, "it prices out to zero everywhere (e.g. a boundary that turns "
                        "out to be dry)")
            continue

        if from_global_angle:
            ok, why = _deck_confirms_vertical(block, deck)
            if not ok:
                _skip(load, f"it is an RS2 'global angle' load, and {why} — the stored "
                            f"angle and 'flip angle' flag do not agree across the "
                            f"archive, so the file's own solved answer is the only "
                            f"evidence and it did not confirm a downward surcharge")
                continue

        dloads.append(block)
        dirs.append(direction)
        report["peak"] = max(report["peak"], max(abs(p["Normal"]) for p in block))
        if pl is not None:
            report["water"] += 1
        elif head_h is not None:
            report["water_head"] += 1
        elif direction == "normal":
            report["plain"] += 1
        elif from_global_angle:
            report["global_vertical"] += 1
        else:
            report["vertical"] += 1
    return dloads, dirs, report


# --------------------------------------------------------------------------------------
# Reader
# --------------------------------------------------------------------------------------

def read_fez(path):
    """Parse an RS2 ``.fez`` (or a raw ``.fea``) into its raw entities.

    Returns a dict with the model's version, its ``model description`` settings and
    the SSR settings pulled from them, the defined materials (name/model/c/phi/gamma),
    the geometry boundaries, the material-mesh seed triangles, the water sources
    (the per-material ``iStaticWaterMode``/``piezo_to_use`` selectors in
    ``static_water``, the piezometric lines, the per-material ru, and the grid point
    count), the distributed and line loads (and the solved force deck that confirms a
    line load's direction), the seismic coefficients, the field stress, the number of
    stages, and counts of the features that will be reported but not imported (joint
    networks, bolts).

    Coordinates are as-authored; no unit conversion is applied here.

    Raises ValueError if the file is not a readable RS2 model.
    """
    if zipfile.is_zipfile(path):
        zf = zipfile.ZipFile(path)
        fea = next((n for n in zf.namelist() if n.lower().endswith(".fea")), None)
        if fea is None:
            raise ValueError(f"{os.path.basename(path)} is not an RS2 .fez "
                             f"(no .fea model inside).")
        text = zf.read(fea).decode("latin-1")
    else:
        with open(path, "rb") as fh:
            text = fh.read().decode("latin-1")
    if "model description:" not in text:
        raise ValueError(f"{os.path.basename(path)} is not an RS2 model "
                         f"(no 'model description:' section).")
    lines = text.splitlines()

    md = _model_description(lines)
    srf = {k: md[k] for k in _SRF_KEYS if k in md}

    # gw_type lives in the (indented) 'groundwater setup:' section, not the model
    # description — e.g. 'Static Analysis' | 'Finite Element Analysis' | 'Transient'.
    gw_type = ""
    for ln in lines:
        m = re.match(r'\s*gw_type:\s*"([^"]+)"', ln)
        if m:
            gw_type = m.group(1)
            break

    mats = _parse_material_types(lines)
    prop_rows = _parse_material_property_rows(lines)
    material_ru = {}
    for m in mats:
        row = prop_rows.get(m["num"])
        m["gamma"] = _row_token(row, _GAMMA_TOKEN)
        m["ru"] = _row_token(row, _RU_TOKEN)
        m["hu"] = int(_row_token(row, _HU_TOKEN))
        material_ru[m["num"]] = m["ru"]

    # The solved traction deck is only ever consulted to settle a ``global angle``
    # load's direction, and reading it walks the whole mesh, so it is parsed only when
    # such a load is present — every other model pays nothing for it. The same for the
    # nodal force deck and line loads.
    dist_loads = _parse_distributed_loads(lines)
    deck = (_parse_traction_deck(lines)
            if any(_global_angle_is_vertical(ld) for ld in dist_loads) else [])
    line_loads = _parse_line_loads(lines)
    force_deck = _parse_force_deck(lines) if line_loads else []
    seeds, n_stages, stage_changes = _parse_material_mesh_seeds(lines)

    def _first_row(header):
        """Tokens of the first line after a column-0 ``header`` (``seismic:``)."""
        k = _find(lines, header)
        return lines[k + 1].split() if 0 <= k < len(lines) - 1 else []

    def _header_count(block_header, count_key):
        """The ``num ...: N`` count a block states in its own header."""
        k = _find(lines, block_header)
        if k < 0:
            return 0
        for j in range(k + 1, min(k + 4, len(lines))):
            m = re.match(rf"\s*{re.escape(count_key)}:\s*(\d+)", lines[j], re.I)
            if m:
                return int(m.group(1))
        return 0

    # Pseudo-static seismic, in its own 'seismic:' section: 'kh kv f1 f2 f3'.
    seis = _first_row("seismic:")
    # Initial stress, 'field stress:': token 0 is the type (1 = gravity, 0 =
    # constant) and tokens 7 and 8 the horizontal-to-vertical stress ratios (in and
    # out of plane). Every slope model in the public set is gravity with 1 and 1.
    fs = _first_row("field stress:")

    return {
        "path": str(path),
        "version": md.get("version", ""),
        "title": md.get("title", ""),
        "model_description": md,
        "srf": srf,
        "units": md.get("RFCunits", ""),
        "materials": mats,                                   # 1-based order
        "boundaries": _parse_boundaries(lines),
        "seeds": seeds,                         # last-stage material per seed triangle
        "num_stages": n_stages,
        "stage_changes": stage_changes,
        "seismic": [_fnum(t) for t in seis[:2]],
        "field_stress": ({"type": int(_fnum(fs[0], -1)),
                          "k": (_fnum(fs[7]), _fnum(fs[8])) if len(fs) > 8 else None}
                         if fs else None),
        "axisymmetric": md.get("option", "").strip().lower() == "axisymmetric",
        "line_loads": line_loads,
        "force_deck": force_deck,
        "piezos": _parse_piezos(lines),
        "material_piezos": _parse_material_piezos(lines),
        "static_water": _parse_static_water_modes(lines),   # {num: {mode, piezo}}
        "material_ru": material_ru,                         # {num: ru} (row token 68)
        "gw_grid_points": _parse_gwgrid_points(lines),
        "gw_type": gw_type,
        "distributed_loads": dist_loads,
        "traction_deck": deck,               # solved edge tractions; [] when unsolved
        # Each block states its own count in its header ('num bolts: 5'); counting
        # child lines counted a bolt's start and end lines, a network's every segment,
        # and missed line loads entirely (their block closes 'new lineloads end:').
        "counts": {
            "distributed_loads": _header_count("new distributed loads start:",
                                               "num distributed loads"),
            "line_loads": _header_count("new line loads start:", "num Line loads"),
            "bolts": _header_count("bolts start:", "num bolts"),
            "joint_networks": _header_count("joint networks start:",
                                            "num joint networks"),
        },
    }


# --------------------------------------------------------------------------------------
# slope_data construction
# --------------------------------------------------------------------------------------

def _blank_material(name):
    """A material with xslope's full key set, everything zeroed but the name —
    the same shape ``load_slope_data`` produces (mirrors slide2.py/geostudio.py)."""
    return {
        "name": str(name), "gamma": 0.0, "gamma_sat": None, "option": "", "c": 0.0,
        "phi": 0.0, "cp": 0.0, "r_elev": 0.0, "d": 0, "psi": 0, "u": "none", "ru": 0.0,
        # v16 tensile cutoff and v17 matric-suction strength (None = unset, the pre-
        # v16/v17 default), mirroring load_slope_data's material shape.
        "t_cut": None, "phi_b": None, "s_cap": None,
        "sigma_gamma": 0.0, "sigma_c": 0.0, "sigma_phi": 0.0, "sigma_cp": 0.0,
        "sigma_d": 0.0, "sigma_psi": 0.0, "k1": 0.0, "k2": 0.0, "alpha": 0.0,
        "unsat": "lf", "kr0": 0.0, "h0": 0.0, "vg_a": 0.0, "vg_n": 0.0,
        "vg_l": 0.5,
        "E": 0.0, "nu": 0.0,
    }


def _detect_units(rfcunits):
    """(unit_system, gamma_water) from the RFCunits string. Fail loudly on the rest."""
    u = (rfcunits or "").lower()
    if "metric" in u:
        return "metric", _GAMMA_W_METRIC
    if "imperial" in u:
        return "imperial", _GAMMA_W_IMPERIAL
    # No explicit unit tag: default to metric but say so.
    return "unknown", _GAMMA_W_METRIC


def _polygonize_zones(boundaries, seeds, caveats, names=None):
    """Build ``polygons`` (each ``{'polygon', 'mat_id'}``) from the RS2 geometry.

    RS2 stores an external boundary polygon plus internal *material* and *excavation*
    boundaries — open or closed polylines that cut the domain into zones. Node them
    together and polygonize to recover the zone faces, then label each face with the
    material of the seed triangles inside it (their last-stage material; see
    :func:`_parse_material_mesh_seeds`). A face whose seeds are all material 0 — RS2's
    code for no material, an excavated or empty region — is left out, and a face left
    with a hole where such a region was is split into hole-free parts, since an xslope
    zone has no holes. Joint boundaries are not cut along, so a face can hold seeds of
    several materials; it takes the first and the caveat says so. ``names`` maps RS2
    material numbers to names for that caveat. Returns (polygons, used_material_numbers).
    """
    ext = next((b for b in boundaries if b["type"] == "external"), None)
    if ext is None or len(ext["pts"]) < 3:
        raise ValueError("This model has no external boundary to import.")
    cut_bounds = [b for b in boundaries if b["type"] in ("material", "excavation")]

    edges = [LineString(ext["pts"] + [ext["pts"][0]])]
    for b in cut_bounds:
        if len(b["pts"]) >= 2:
            # An excavation outlines a region, so it is closed even where the file
            # does not say so.
            closed = b.get("closed") or (b["type"] == "excavation" and len(b["pts"]) >= 3)
            edges.append(LineString(b["pts"] + ([b["pts"][0]] if closed else [])))
    faces = list(polygonize(unary_union(edges)))
    if not faces:
        raise ValueError("This model's boundaries did not enclose any zone.")

    names = names or {}
    labelled, used = [], []
    unlabelled = excavated = 0
    for f in faces:
        nums = []
        for tri, num in seeds:
            rp = tri.representative_point()
            if (f.contains(rp) or f.touches(rp)) and num not in nums:
                nums.append(num)
        if not nums:
            unlabelled += 1
            continue
        if all(n == 0 for n in nums):
            excavated += 1
            continue
        mat_num = nums[0]
        if len(nums) > 1:
            n_joint = sum(1 for b in boundaries if b["type"] == "joint")
            listed = ", ".join(
                (f"{n} ('{names[n]}')" if n in names else
                 f"{n} (no material)" if n == 0 else f"{n}") for n in nums)
            caveats.append(
                f"a zone of area {f.area:.4g} holds RS2 seeds of materials {listed}. "
                f"RS2 divides that region"
                + (f" along its {n_joint} joint boundaries, which this import does not "
                   f"cut along," if n_joint else " along boundaries this import does not "
                   "cut along,")
                + f" so it came across as one zone of material {mat_num}"
                + (f" ('{names[mat_num]}')" if mat_num in names else "")
                + ". Its zoning is not RS2's; redraw the zones before solving")
        labelled.append((f, mat_num))

    # Split a face around any hole no other zone fills (an excavation), with a
    # vertical cut through each hole, until no part has a hole.
    polygons = []
    for f, mat_num in labelled:
        parts = [f]
        if f.interiors:
            others = [g for g, _ in labelled if g is not f]
            for ring in f.interiors:
                hole = Polygon(ring)
                if any(g.contains(hole.representative_point()) for g in others):
                    continue
                xc = hole.representative_point().x
                ymin, ymax = f.bounds[1] - 1.0, f.bounds[3] + 1.0
                nxt = []
                for part in parts:
                    if part.interiors:
                        nxt.extend(split(part, LineString([(xc, ymin), (xc, ymax)])).geoms)
                    else:
                        nxt.append(part)
                parts = nxt
        for part in parts:
            if part.area > 0:
                polygons.append({"polygon": Polygon(part.exterior.coords),
                                 "_mat_num": mat_num})
        if mat_num not in used:
            used.append(mat_num)
    if unlabelled:
        caveats.append(
            f"{unlabelled} geometry zone(s) had no RS2 material seed inside them and "
            f"were dropped — check the imported geometry is complete")
    if excavated:
        caveats.append(
            f"{excavated} region(s) hold no material in the stage imported (RS2's "
            f"material 0: excavated or empty) and were left out of the model")
    if not polygons:
        raise ValueError("No geometry zone could be matched to a material.")

    used.sort()
    remap = {num: i for i, num in enumerate(used)}
    for p in polygons:
        p["mat_id"] = remap[p.pop("_mat_num")]
    return polygons, used


def _datum_cohesion(mat, cd, polygons, mat_id):
    """Map RS2's datum-dependent cohesion onto ``cp``; return the caveats.

    RS2: c = C + CChange x (Cdatum - y) below the datum, optionally capped at Ccutoff.
    XSLOPE's ``cp``: c + cp x max(0, r_elev - y), with phi = 0 and no cap. The two are
    the same strength wherever the material lies below the datum and the cap is not
    reached. Both are checked on the material's own zones, so a cap that is never
    reached, or a datum at or above the material's top, costs nothing and says nothing.
    """
    name, C, phi = mat["name"], mat["c"], mat["phi"]
    rate, datum, cutoff = cd["rate"], cd["datum"], cd["cutoff"]
    if cd["type"] != 0:
        return [f"material '{name}' has a cohesion that changes with distance from a "
                f"datum (RS2 datum type {cd['type']}), which XSLOPE does not read. It "
                f"was imported with a constant c = {C:g}. Check it before solving."]
    if phi:
        return [f"material '{name}' has a cohesion that changes by {rate:g} per unit "
                f"depth below y = {datum:g}, and phi = {phi:g}. XSLOPE's depth-varying "
                f"option (cp) has no friction, so it was imported as Mohr-Coulomb with a "
                f"constant c = {C:g}. Below the datum its strength differs from RS2's."]
    mat.update(option="cp", phi=0.0, cp=rate, r_elev=datum)
    notes = [f"material '{name}' has a cohesion that changes with depth in RS2 — "
             f"imported as option cp with c = {C:g} at r_elev = {datum:g} and c/p = "
             f"{rate:g} per unit depth"]
    ys = [v for p in polygons if p["mat_id"] == mat_id
          for v in (p["polygon"].bounds[1], p["polygon"].bounds[3])]
    if not ys or not rate:
        return notes
    y_lo, y_hi = min(ys), max(ys)
    tol = 1e-6 * max(1.0, abs(y_lo), abs(y_hi))
    if y_hi > datum + tol:
        notes.append(
            f"part of material '{name}' lies above its datum, up to y = {y_hi:g}. "
            f"XSLOPE holds the strength at c = {C:g} there. RS2's help does not say "
            f"what RS2 uses above the datum, so check those strengths.")
    if cutoff is not None and y_lo < datum:
        s_low = C + rate * (datum - y_lo)
        y_cut = datum - (cutoff - C) / rate
        if rate > 0 and s_low > cutoff + tol * max(1.0, abs(cutoff)):
            notes.append(
                f"RS2 caps the strength of material '{name}' at {cutoff:g}, reached at "
                f"y = {min(y_cut, datum):g}. XSLOPE has no cap, and its strength keeps "
                f"rising below that, to {s_low:g} at the bottom of the material, so it "
                f"is higher than RS2's there.")
        elif rate < 0 and s_low < cutoff - tol * max(1.0, abs(cutoff)):
            notes.append(
                f"RS2 holds the strength of material '{name}' at a minimum of "
                f"{cutoff:g}, reached at y = {min(y_cut, datum):g}. XSLOPE has no "
                f"minimum, and its strength keeps falling below that, to {s_low:g} at "
                f"the bottom of the material, so it is lower than RS2's there.")
    return notes


def fez_to_slope_data(d):
    """Build an xslope ``slope_data`` from a parsed RS2 model.

    Parameters
    ----------
    d : dict
        Output of :func:`read_fez`.

    Returns
    -------
    (slope_data, caveats) : (dict, list of str)
        ``caveats`` names everything RS2 defined that xslope could not take
        faithfully. It is never silently empty when something was dropped.

    Notes
    -----
    RS2's slope-stability result is a finite-element SSR field, not a limit-
    equilibrium surface, so NO failure surface is imported: the model arrives with
    geometry, materials and water, and you must define circles or a non-circular
    surface before a limit equilibrium solve (it reloads without one). The SSR
    settings are recorded as a caveat, because xslope's analog is the separate FEM
    ``solve_ssrm`` path and inventing an LEM search would answer a different question
    than the file asks; the Tension SRF and K0 settings it needs do come across.
    """
    caveats = []
    unit_system, gamma_water = _detect_units(d.get("units"))
    if unit_system == "unknown":
        caveats.append(
            f"this RS2 model declares no unit system (RFCunits={d.get('units')!r}); "
            f"imported assuming metric with unit weight of water {gamma_water:g} — "
            f"check it before solving")
    # A model in MPa: stresses, moduli and unit weights x 1000 into kPa and kN/m3.
    scale = _MPA_TO_KPA if "mpa" in (d.get("units") or "").lower() else 1.0
    # The model's own unit weight of water (rhoF x Gravity on its materials), when the
    # file states one; the unit system's standard value otherwise.
    gw_file = next((m["gamma_w"] for m in d["materials"] if m.get("gamma_w")), None)
    if gw_file:
        gamma_water = gw_file * scale
    if scale != 1.0:
        caveats.append(
            f"this RS2 model is in MPa ('{d.get('units')}'). XSLOPE's metric system is "
            f"kPa, so its stresses, moduli and unit weights were multiplied by 1000 (the "
            f"unit weight of water is {gamma_water:.4g} kN/m3); lengths are meters either "
            f"way")
    std_gw = _GAMMA_W_IMPERIAL if unit_system == "imperial" else _GAMMA_W_METRIC
    if gw_file and abs(gamma_water - std_gw) > 0.02 * std_gw:
        caveats.append(
            f"this RS2 model sets the unit weight of water to {gamma_water:.4g}, not the "
            f"usual {std_gw:g}; it was imported as set")

    names = {m["num"]: m["name"] for m in d["materials"]}
    polygons, used = _polygonize_zones(d["boundaries"], d["seeds"], caveats, names)
    if int(d.get("num_stages") or 1) > 1:
        caveats.append(
            f"this RS2 model has {d['num_stages']} stages; the import takes the zones "
            f"and materials of the last one"
            + (f" ({d['stage_changes']} material seed(s) change between the first stage "
               f"and the last, as where a region is excavated)"
               if d.get("stage_changes") else "")
            + ". Earlier stages are not imported")

    # Materials, in the order the zones use them, renumbered 0-based to match mat_id.
    by_num = {m["num"]: m for m in d["materials"]}
    materials = []
    e_fallback = []           # materials whose E/nu the file did not state
    for num in used:
        src = by_num.get(num)
        name = src["name"] if src else f"material {num}"
        mat = _blank_material(name)
        if src is None:
            caveats.append(
                f"a zone is assigned RS2 material {num}, which the file does not define"
                + (" (0 is RS2's code for no material)" if num == 0 else "")
                + " — imported with no strength; set it before solving")
            mat["option"] = "mc"
            materials.append(mat)
            continue
        if scale != 1.0:
            src = dict(src)
            for k in ("c", "t_cut", "tr", "gamma", "E", "air_entry"):
                if src.get(k) is not None:
                    src[k] = src[k] * scale
            if src.get("c_datum"):
                cd0 = dict(src["c_datum"])
                cd0["rate"] = cd0["rate"] * scale
                if cd0.get("cutoff") is not None:
                    cd0["cutoff"] = cd0["cutoff"] * scale
                src["c_datum"] = cd0
        model = src.get("model") or ""
        c, phi, gamma = src["c"], src["phi"], src["gamma"]

        # Elastic constants. RS2 states a linear-elastic pair for EVERY material and
        # solves the model's published SSR with it, so it is an input and transcribes
        # verbatim (the same doctrine as the tensile cap T). Leaving E at 0 is not a
        # neutral default: it is a singular stiffness matrix, and the preflight audit
        # traced 16 silently-deleted elements to exactly one blank modulus.
        if src.get("E"):
            mat["E"], mat["nu"] = float(src["E"]), float(src.get("nu") or 0.0)
        else:
            soil, e_fb, nu_fb = classify_elastic(
                {"option": "elastic" if model == _ELASTIC_MODEL else "mc",
                 "c": c, "phi": phi},
                declared_system=normalize_unit_system(unit_system))
            mat["E"], mat["nu"] = float(e_fb), float(nu_fb)
            e_fallback.append((name, soil, e_fb, nu_fb, src.get("elastic_model") or ""))

        # 'Non' is RS2's elastic material: no failure criterion at all. xslope's v16
        # 'elastic' option is the exact analog — an impenetrable zone the LEM cannot
        # cut and the FEM holds out of plasticity. Map it straight across rather than
        # forcing a Mohr-Coulomb with c = phi = 0 (which would be a liquid, not a rock).
        is_elastic = (model == _ELASTIC_MODEL)
        if is_elastic:
            mat.update(option="elastic", gamma=gamma)
            materials.append(mat)
            if not gamma:
                caveats.append(f"material '{name}' has no unit weight in the file — set "
                               f"gamma before solving")
            caveats.append(
                f"material '{name}' is RS2's 'Non' (no failure criterion) — imported as "
                f"an elastic (impenetrable) material: it cannot fail and a slip surface "
                f"cannot cut through it")
            continue

        if model and model != _MC_MODEL:
            label = _MODEL_NAMES.get(model, f"the {model} model")
            offer = _MODEL_XSLOPE.get(model, "XSLOPE does not read this strength model")
            caveats.append(
                f"material '{name}' uses RS2's {label}. {offer}. It was imported as "
                f"Mohr-Coulomb with c = {c:g}, phi = {phi:g}, which is NOT the same "
                f"strength; check it before solving")
        if (src.get("dil") or 0.0) > 0.0:
            caveats.append(
                f"material '{name}' has a dilation angle of {src['dil']:g} in RS2. XSLOPE's "
                f"finite element analysis holds dilation at zero (plastic flow with no "
                f"change of volume), so it was not imported, and XSLOPE's strength "
                f"reduction factor can differ from RS2's")
        mat.update(option="mc", gamma=gamma, c=c, phi=phi)
        cd = src.get("c_datum")
        if model == _MC_MODEL and cd and cd["on"]:
            caveats.extend(_datum_cohesion(mat, cd, polygons, len(materials)))

        # v16 tensile cutoff: RS2's per-material T is a Rankine cap on the major
        # principal stress — the same quantity as xslope's t_cut. Carry it (FEM only;
        # the LEM ignores it, the same as a natively authored t_cut).
        if src.get("t_cut") is not None:
            mat["t_cut"] = src["t_cut"]

        # v17 matric-suction strength: RS2's Phi_b is credited ONLY when its
        # UseUnsaturated flag is on; without the flag RS2 ignores the angle, so mapping
        # it would invent suction strength the RS2 run never used. When the flag is on
        # the mapping is unambiguous (phi_b -> phi_b). RS2's Air_Entry parameterises a
        # different (SWCC threshold) envelope than xslope's s_cap, so it is reported,
        # not silently mapped, and s_cap is left unset.
        if src.get("use_unsat"):
            if src.get("phi_b"):
                mat["phi_b"] = src["phi_b"]
            ae = src.get("air_entry")
            caveats.append(
                f"material '{name}' has RS2 unsaturated shear strength on "
                f"(phi_b = {src.get('phi_b') or 0:g}"
                + (f", Air_Entry = {ae:g}" if ae else "")
                + f"): phi_b was imported, but RS2's air-entry value has no xslope analog "
                f"(xslope caps credited suction with s_cap instead) — s_cap left unset, "
                f"set it if the suction needs a ceiling")

        materials.append(mat)
        if not gamma:
            caveats.append(f"material '{name}' has no unit weight in the file — set "
                           f"gamma before solving")
        if not mat["c"] and not mat["phi"] and not (mat["option"] == "cp"
                                                    and mat["cp"]):
            caveats.append(
                f"material '{name}' came across with NO STRENGTH (c = 0, phi = 0) — set "
                f"its strength before solving or the factor of safety is meaningless")

        # Brittle failure: a residual tensile strength Tr BELOW the peak T is a drop
        # after the peak that xslope does not model (Tr equal to T is no drop at all).
        t_pk, t_res = src.get("t_cut"), src.get("tr")
        if t_pk is not None and t_res is not None and t_res < t_pk:
            caveats.append(
                f"material '{name}' has an RS2 residual tensile strength Tr = {t_res:g} "
                f"below its peak T = {t_pk:g}: after it cracks in tension, RS2 drops its "
                f"tensile strength to Tr. XSLOPE keeps the peak (t_cut = {t_pk:g}) "
                f"throughout, so where tension governs, its finite element factor of "
                f"safety will be higher than RS2's")

    if e_fallback:
        # Name each substitution, and name the elastic model that produced no readable
        # nu/E pair when there is one — the importer reads RS2's LinearElastic pair, so
        # any other elastic model is the reason a file lands here.
        _named = "; ".join(
            f"'{n}'"
            + (f" (RS2's {model} elastic model)" if model and model != "LinearElastic"
               else "")
            + f" -> {soil} (E = {e:g}, nu = {nu:g})"
            for n, soil, e, nu, model in e_fallback)
        caveats.append(
            f"{len(e_fallback)} material(s) state no elastic constants in the RS2 file, "
            f"so E and nu were filled from the soil-type table at "
            f"https://xslope.org/en/latest/fem/overview/#typical-elastic-parameters "
            f"by strength: {_named}. These are ASSUMPTIONS. The "
            f"LEM never reads them, but every FEM displacement does; set them before "
            f"running the FEM")

    ground_surface, domain_polygon = build_ground_surface_from_polygons(polygons)

    # --- water -------------------------------------------------------------------
    # RS2 picks a pore-pressure source PER MATERIAL (iStaticWaterMode), so one model
    # can mix a piezo line, an ru ratio and a dry material. Each used material is
    # routed on its own decoded mode and every group is reported independently — a
    # chained if/elif would let a piezo line hide an unimported grid in the same file.
    piezo_line = []
    mat_piezos = d.get("material_piezos", {})
    piezos = d.get("piezos", {})
    gw_type = d.get("gw_type", "")
    static_water = d.get("static_water", {})
    material_ru = d.get("material_ru", {})
    grid_points = int(_fnum(d.get("gw_grid_points", 0)))

    def water_source(num):
        """(mode, piezo_id) for material ``num``.

        Falls back to the ``material piezos:`` column when the file has no
        ``newmaterialsprop`` blocks (an older dialect): a referenced line is a
        piezo source, anything else is the ru source, which is dry at ru = 0.
        """
        ent = static_water.get(num)
        pid = int(_fnum(mat_piezos.get(num, 0)))
        if ent is not None:
            return int(ent["mode"]), int(ent.get("piezo") or 0) or pid
        return (_WATER_MODE_PIEZO if pid else _WATER_MODE_RU), pid

    sources = {num: water_source(num) for num in used}

    # xslope carries ONE piezometric line: take the first referenced line that has
    # points (a referenced-but-empty id must not become a silent zero).
    used_piezo_ids = sorted({pid for num, (mode, pid) in sources.items()
                             if mode == _WATER_MODE_PIEZO and pid})
    pid_used = next((p for p in used_piezo_ids if piezos.get(p)), None)
    if pid_used is not None:
        piezo_line = list(piezos[pid_used])

    dry_names, ru_names, bad_ru = [], [], []
    grid_names, fe_names, unknown, no_piezo = [], [], [], []
    for num, mat in zip(used, materials):
        mode, pid = sources[num]
        if mode == _WATER_MODE_PIEZO:
            if piezo_line:
                mat["u"] = "piezo"
            else:
                no_piezo.append((mat["name"], pid))
        elif mode == _WATER_MODE_RU:
            ru = float(_fnum(material_ru.get(num, 0.0)))
            if ru == 0.0:
                dry_names.append(mat["name"])          # RS2's default: no water
            elif 0.0 < ru < 1.0:
                mat.update(u="ru", ru=ru)
                ru_names.append((mat["name"], ru))
            else:
                bad_ru.append((mat["name"], ru))       # out of range: left dry, loudly
        elif mode == _WATER_MODE_GRID:
            grid_names.append(mat["name"])
        elif mode == _WATER_MODE_FE:
            fe_names.append(mat["name"])
        else:
            unknown.append((mat["name"], mode))

    if ru_names:
        caveats.append(
            "material(s) " + ", ".join(f"{n!r} (ru = {v:g})" for n, v in ru_names)
            + " draw pore pressure from RS2's ru pore-pressure ratio — imported as "
              "xslope's ru option. xslope prices u = ru * (total vertical stress at "
              "the slice base), which is RS2's definition; check it if the RS2 model "
              "meant ru of the overburden only")
    if bad_ru:
        caveats.append(
            "THE FACTOR OF SAFETY WILL BE WRONG: material(s) "
            + ", ".join(f"{n!r} (ru = {v:g})" for n, v in bad_ru)
            + " carry an RS2 ru pore-pressure ratio outside the valid range 0 <= ru < 1 "
              "— NOT imported, pore pressure left at zero. Set the water source before "
              "solving")
    if grid_names or grid_points > 0:
        who = ("material(s) " + ", ".join(repr(n) for n in grid_names)
               if grid_names else "the model")
        caveats.append(
            f"THE FACTOR OF SAFETY WILL BE WRONG: {who} take pore pressure from an RS2 "
            f"pore-pressure / total-head GRID"
            + (f" ({grid_points} points)" if grid_points else "")
            + ", which xslope cannot read from this file — imported as ZERO. Re-solve "
              "the seepage in xslope (material u = 'seep'), or fit a piezometric line "
              "to the grid, before solving")
    if fe_names or (gw_type and gw_type != "Static Analysis"):
        caveats.append(
            f"THE FACTOR OF SAFETY WILL BE WRONG: pore pressure comes from RS2's "
            f"'{gw_type or 'finite-element'}' finite-element groundwater analysis. The "
            f"file holds RS2's boundary conditions and permeabilities but not its solved "
            f"pore pressures, and the import does not set up the seepage, so pore "
            f"pressure was imported as zero. Run the seepage analysis in xslope, or set "
            f"a piezo line, before solving")
    if unknown:
        caveats.append(
            "THE FACTOR OF SAFETY WILL BE WRONG: material(s) "
            + ", ".join(f"{n!r} (iStaticWaterMode = {v})" for n, v in unknown)
            + " use an RS2 pore-pressure source this importer does not recognize — "
              "imported as ZERO, which is NOT the same as dry unless you check it. Set "
              "the water source before solving")
    if no_piezo:
        caveats.append(
            "THE FACTOR OF SAFETY WILL BE WRONG: material(s) "
            + ", ".join(f"{n!r} (piezo line {p})" for n, p in no_piezo)
            + " reference an RS2 piezometric line the file does not define (or that has "
              "no points) — imported with NO pore pressure. Set a piezo line before "
              "solving")
    if dry_names and any(m["u"] != "none" for m in materials):
        caveats.append(
            f"material(s) {', '.join(repr(n) for n in dry_names)} are not connected to a "
            f"water table in RS2 — imported with no pore pressure")
    if len(used_piezo_ids) > 1:
        caveats.append(
            f"the model uses {len(used_piezo_ids)} piezometric lines; xslope takes "
            f"one, so the first was imported")

    # The line's Type: RS2 sets its Hu-type reduction per material (material-property
    # token 67), xslope one rule per line. 'phreatic' (cos^2 of the line's slope) only
    # when every material on the line uses the reduction; 'piezo' (gamma_w times the
    # vertical depth, RS2's default) otherwise.
    by_num_all = {m["num"]: m for m in d["materials"]}
    on_line = [num for num, mat in zip(used, materials) if mat["u"] == "piezo"]
    reduced = [num for num in on_line if int((by_num_all.get(num) or {}).get("hu", 0)) == 1]
    piezo_phreatic = bool(on_line) and len(reduced) == len(on_line)
    if reduced and not piezo_phreatic:
        caveats.append(
            f"material(s) {', '.join(repr(names.get(n, n)) for n in reduced)} reduce "
            f"the pore pressure below the piezometric line by cos^2 of the line's slope "
            f"in RS2, while the other materials on the line take the full pressure. "
            f"XSLOPE applies one rule to the whole line, so it was imported as Type "
            f"piezo, and those materials get the full pressure, gamma_w times the "
            f"vertical depth. Where the line slopes, their pore pressure is higher than "
            f"RS2's and the factor of safety lower")

    # --- SSR settings (metadata, not fabricated) ---------------------------------
    srf = d.get("srf", {})
    if (srf.get("strength_reduction_analysis") or "").upper() == "ON":
        parts = []
        for k in ("initial_SRF", "final_SRF", "change_in_SRF", "tolerance_SRF"):
            if k in srf:
                parts.append(f"{k}={srf[k]}")
        caveats.append(
            "this is an RS2 Shear-Strength-Reduction (SSR) finite-element analysis"
            + (" (" + ", ".join(parts) + ")" if parts else "")
            + ". Its critical SRF is the factor of safety, found by an FE run — not a "
            "limit-equilibrium search. xslope's analog is the FEM solve_ssrm path; "
            "these settings are recorded but no LEM search was created from them")
    # tensilestrength_SRF is a run option: whether RS2's SSR also reduces the tensile
    # strength by the trial factor. It is xslope's Tension SRF setting, so it is
    # carried whenever the file states it (the engine's default, blank, reduces it).
    tension_srf = None
    if "tensilestrength_SRF" in srf:
        tension_srf = bool(_fnum(srf.get("tensilestrength_SRF"), 0.0))
        if (srf.get("strength_reduction_analysis") or "").upper() == "ON":
            caveats.append(
                f"RS2's strength reduction {'also reduces' if tension_srf else 'holds'} "
                f"the tensile strength (tensilestrength_SRF = "
                f"{int(tension_srf)}); the main sheet's Tension SRF was set to "
                f"{'YES' if tension_srf else 'NO'} to match")

    # --- distributed loads -> dloads ---------------------------------------------
    # RS2 stores ponded water as explicit "Ponded Water Load" objects in this block,
    # and previous imports counted them but dropped them (the silent-drop this fix
    # closes). Convert them — and any plain numeric normal load — to xslope dloads;
    # RS2's own load objects are authoritative (its piezo convention makes the generic
    # ground-vs-piezo synthesis wrong here). See _distributed_loads_to_dloads.
    dloads, dload_dirs, dl_report = _distributed_loads_to_dloads(
        d.get("distributed_loads", []), piezos, gamma_water,
        deck=d.get("traction_deck") or [], stress_scale=scale)
    n_water = dl_report["water"] + dl_report["water_head"]
    if n_water:
        caveats.append(
            f"{n_water} RS2 ponded-water load(s) were imported as distributed loads (the "
            f"water pressure gamma_w*depth on the submerged boundary, up to "
            f"{dl_report['peak']:.1f} at the deepest point"
            + (f"; {dl_report['water_head']} of them given in RS2 as a total head, "
               f"priced as gamma_w x (head - y)" if dl_report["water_head"] else "")
            + ") — RS2 stores these explicitly, so they are carried")
    staged = [ld.get("name") or "unnamed load" for ld in d.get("distributed_loads", [])
              if ld.get("is_staged")]
    if staged:
        caveats.append(
            f"load(s) {', '.join(repr(n) for n in staged)} are staged in RS2 (their "
            f"magnitude changes from stage to stage). XSLOPE has no load stages; the "
            f"import took each one's first magnitude, which may not be the magnitude in "
            f"the stage RS2's factor of safety comes from")
    if dl_report["plain"]:
        caveats.append(
            f"{dl_report['plain']} distributed load(s) were imported directly from RS2 "
            f"as normal pressure on the named boundary")
    if dl_report["vertical"] or dl_report["global_vertical"]:
        caveats.append(
            f"{dl_report['vertical'] + dl_report['global_vertical']} RS2 vertical "
            f"distributed load(s) were imported as distributed loads with "
            f"Direction='vertical' — dead weight applied straight down. On an "
            f"inclined surface it differs from a load normal to the surface "
            f"by a horizontal thrust of tan(slope) times the load")
    if dl_report["global_vertical"]:
        caveats.append(
            f"{dl_report['global_vertical']} of them are RS2 'global angle' loads aimed "
            f"a quarter turn (straight down). RS2's stored angle and 'flip angle' flag "
            f"do not agree on how to write that, so each one was checked against THIS "
            f"file's own solved traction deck — the edge traction RS2 assembled at every "
            f"mesh node of the loaded boundary — and imported only because the deck "
            f"reproduces it in magnitude and sign")
    if dl_report["skipped"]:
        _notes = ("; ".join(dl_report["notes"]) if dl_report["notes"] else "")
        caveats.append(
            f"{dl_report['skipped']} distributed load(s) were NOT imported"
            + (f" — {_notes}" if _notes else "")
            + ". Add them by hand if needed; the factor of safety may differ")

    # --- things reported but not imported ----------------------------------------
    counts = d.get("counts", {})
    n_joint_bnd = sum(1 for b in d["boundaries"] if b["type"] == "joint")
    if counts.get("joint_networks") or n_joint_bnd:
        what = " and ".join(
            w for w in (
                f"{counts['joint_networks']} joint network(s)"
                if counts.get("joint_networks") else "",
                f"{n_joint_bnd} joint(s) drawn as boundaries" if n_joint_bnd else "")
            if w)
        caveats.append(
            f"{what} are defined in RS2 but were NOT imported. XSLOPE's joints sheet "
            f"carries joints (strength, stiffness and the joint generators); enter them "
            f"there. Without them the joints' slip and block mechanisms are missing, and "
            f"XSLOPE's factor of safety will usually be higher than RS2's")
    n_pile = sum(1 for b in d["boundaries"] if b["type"] == "pile_geotextile")
    if n_pile or counts.get("bolts"):
        caveats.append(
            f"{n_pile + counts.get('bolts', 0)} reinforcement element(s) (bolts / "
            f"piles / geotextiles) are defined in RS2 but were NOT imported. XSLOPE's "
            f"reinforce sheet can represent RS2's geotextiles and their interface joints "
            f"(strength, residual strength, axial stiffness, interface stiffness and "
            f"strength) and bolts; enter them there. Without them the factor of safety "
            f"will be lower than RS2's")

    # Line loads: imported where the solved force deck confirms the direction.
    line_loads, ll_notes = _line_loads_to_lloads(
        d.get("line_loads", []), d.get("force_deck") or [], scale)
    if line_loads:
        caveats.append(
            f"{len(line_loads)} RS2 line load(s) were imported on the lloads sheet "
            f"(magnitude and angle from +x as RS2 stores them, confirmed against the "
            f"file's own solved nodal forces). A line load must sit on the ground "
            f"surface; check that its point does")
    if ll_notes:
        caveats.append(
            f"{len(ll_notes)} RS2 line load(s) were NOT imported — " + "; ".join(ll_notes)
            + ". Add them on the lloads sheet by hand; the factor of safety will differ")
    if any(ld.get("is_staged") for ld in d.get("line_loads", [])):
        caveats.append(
            "a line load is staged in RS2 (its magnitude changes from stage to stage); "
            "the import took its first magnitude")
    if d.get("axisymmetric"):
        caveats.append(
            "this RS2 model is axisymmetric. XSLOPE analyzes plane strain only, so the "
            "model came across as a plane section and its results will not match RS2's")

    # Pseudo-static seismic, from RS2's own 'seismic:' section ('kh kv f1 f2 f3').
    # The horizontal coefficient is signed in RS2 as in xslope's finite element
    # analysis, + toward +x: all 15 seismic files in the public verification set point
    # it toward their toe (-0.1 to -0.432 on the 9 slopes that face -x, +0.03 on the 6
    # that face +x), and the corpus build of #004 carries RS2's -0.15. RS2's vertical
    # coefficient is positive UPWARD (its help, Seismic Loading), xslope's positive
    # downward, so it is imported with its sign flipped.
    k_seismic = 0.0
    k_vertical = 0.0
    _seis = d.get("seismic") or []
    kh = _seis[0] if _seis else 0.0
    kv = _seis[1] if len(_seis) > 1 else 0.0
    if kh:
        k_seismic = kh
        caveats.append(
            f"a horizontal seismic coefficient of {kh:g} was imported as k = {kh:g}. "
            f"XSLOPE's limit equilibrium applies its size toward the toe; its finite "
            f"element analysis reads the sign as the direction, the same as RS2 "
            f"({'-x' if kh < 0 else '+x'} here)")
    if kv:
        k_vertical = -kv
        caveats.append(
            f"a vertical seismic coefficient ({kv:g}, positive upward in RS2) "
            f"was imported as k_v = {k_vertical:g}, positive downward in xslope")

    # Initial stress: a gravity field stress with horizontal-to-vertical ratio K
    # is xslope's K0 (main sheet), when K is the same in and out of plane.
    k0 = None
    fs = d.get("field_stress")
    if fs and fs.get("type") == 1 and fs.get("k") and abs(fs["k"][0] - fs["k"][1]) < 1e-9:
        k0 = fs["k"][0]
    elif fs and fs.get("type") == 1 and fs.get("k"):
        caveats.append(
            f"RS2's gravity field stress uses different horizontal-to-vertical ratios "
            f"in and out of plane ({fs['k'][0]:g}, {fs['k'][1]:g}); XSLOPE's K0 is one "
            f"value, so it was left blank. Set K0 on the main sheet before a finite "
            f"element run")
    elif fs and fs.get("type") == 0:
        caveats.append(
            "RS2's initial stress is a constant field stress, which XSLOPE does not "
            "have; K0 was left blank, so XSLOPE's finite element analysis starts from "
            "gravity. This matters only for a finite element run")

    caveats.append(
        "no failure surface was imported — an RS2 slope-stability model defines an SSR "
        "finite-element analysis, which has no xslope slip surface to take. Define "
        "circles or a non-circular surface before a limit equilibrium solve")

    caveats.append(
        f"this model is in {unit_system} units — xslope is unit-agnostic and imports "
        f"the numbers as they are"
        + (" (after the MPa to kPa conversion above)" if scale != 1.0 else "")
        + ", so results come back in the same system")

    slope_data = {
        "template_version": None,
        # Persist RS2's declared unit system. _detect_units returns "metric"/"imperial"/
        # "unknown"; the normalizer folds "metric" -> "si" and "unknown" -> None (an
        # RFCunits string with no tag stays unlabeled, matching the caveat already added
        # above). time_unit stays None: RS2's TimeUnit governs staging, and its
        # permeability is pinned separately to m/s or ft/s -- but xslope imports SOLVED
        # results here, not raw conductivity, so no time-bearing quantity we ingest
        # carries a declared time base (units plan phase 2, sec 2d).
        "unit_system": normalize_unit_system(unit_system),
        "time_unit": None,
        "gamma_water": gamma_water,
        "tcrack_depth": 0.0,
        "tcrack_water": 0.0,
        "k_seismic": k_seismic,
        "k_vertical": k_vertical,
        "max_depth": None,
        "profile_lines": [],
        "polygons": polygons,
        "domain_polygon": domain_polygon,
        "ground_surface": ground_surface,
        "tcrack_surface": None,
        "materials": materials,
        "piezo_line": piezo_line,
        "piezo_line2": [],
        # The line's Type from the connected materials' token 67 (see the water pass).
        "piezo_phreatic": piezo_phreatic,
        "piezo_phreatic2": False,
        "k0": k0,
        "tension_srf": tension_srf,
        "circular": False,
        "circles": [],
        "non_circ": [],
        "dloads": dloads,
        "dload_dirs": dload_dirs,
        "dloads2": [],
        "dload2_dirs": [],
        "reinforce_lines": [],
        "reinforcement_lines": [],
        "pile_lines": [],
        "line_loads": line_loads,
        "seepage_bc": {"specified_heads": [], "specified_fluxes": [], "exit_face": []},
        "seepage_bc2": {"specified_heads": [], "specified_fluxes": [], "exit_face": []},
        "has_seepage_bc2": False,
        "mesh": None,
        # MANUAL, and deliberately -- see the caveat below. This is the one importer
        # that must not hand its water to the derivation.
        "water_loads": "manual",
    }
    # RS2 is the opposite case to SLOPE/W and Slide2, and the reason is in its data
    # model rather than in ours. Those two store no ponded-water object, so xslope's
    # automatic mode reproduces what their solvers imply. RS2 DOES store one -- a
    # "Ponded Water Load" object, imported above -- and its piezometric surface is a
    # WHOLE-DOMAIN surface rather than a water table drawn on the ground, so measuring
    # ground against piezo would invent a plateau of water the model never had. Auto
    # mode would therefore be wrong here, not merely redundant: the vendor's own load
    # object is authoritative, and the import keeps it, with Water loads = manual.
    cell = main_sheet_cell("water_loads")
    if n_water:
        caveats.append(
            f"the main sheet's water-load mode ({cell}) was set to MANUAL, and the RS2 "
            "ponded-water load(s) above are what carries the water's weight. xslope's "
            "automatic mode measures the ground surface against the piezometric line, "
            "and RS2's piezo is a whole-domain surface rather than a water table drawn "
            "on the ground — deriving from it would invent a plateau this model does "
            f"not have. Leave {cell} on manual unless you rebuild the water "
            "definition")
    else:
        caveats.append(
            f"the main sheet's water-load mode ({cell}) was set to MANUAL: RS2 stores "
            "ponded water as explicit load objects (none was imported from this model"
            + (", and the ones it defines are listed above as not imported"
               if any(ld.get("is_groundwater") for ld in d.get("distributed_loads", []))
               else "")
            + "), and its piezometric surface is a whole-domain surface, so xslope's "
              "automatic ground-against-piezo derivation does not describe an RS2 model")
    # Unit sanity cross-checks as caveats -- warnings, never errors (units plan phase 2).
    caveats.extend(units_check(slope_data))
    return slope_data, caveats


def import_fez(path, template, out_path):
    """Read an RS2 ``.fez`` and write it to an xslope .xlsx input file.

    The script-level route, mirroring :func:`xslope.slide2.import_slmd`: parse the
    RS2 model, convert it to ``slope_data``, and write it through a copy of an input
    template; ``template=None`` uses the current one. Unlike the SLOPE/W and Slide2
    imports, an RS2 model is written with its water loads on **manual** — RS2 stores
    ponded water as explicit load objects, and its whole-domain piezometric surface
    is not something xslope's automatic mode can measure a reservoir off.

    Returns the caveat list from :func:`fez_to_slope_data`. Read it — a clean return
    does not mean a complete model: an RS2 import never carries a failure surface,
    because an SSR analysis has none.
    """
    from .fileio import save_slope_data_to_xlsx

    d = read_fez(path)
    slope_data, caveats = fez_to_slope_data(d)
    save_slope_data_to_xlsx(slope_data, out_path, template=template)
    return caveats
