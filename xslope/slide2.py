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

"""Rocscience Slide2 (.sli / .slim / .slmd) import.

Slide2 stores a model as sectioned ``key: value`` ASCII text. Three containers
wrap that same grammar:

  - ``.sli``  — a single, uncompressed model (all sections inline).
  - ``.slim`` — a ZIP of one ``.sli`` plus view/theme sidecars.
  - ``.slmd`` — a ZIP of a shared model (``.slsp``, carrying the material
    strengths) and one scenario file (``.slsc``) per scenario, the way a
    GeoStudio ``.gsz`` holds several analyses. A ``.slmm`` index names them.

This module reads that text and builds an xslope ``slope_data``:

  - read_sli(path) / read_slim(path) / read_slmd(path): parse a file into its
    raw sections (and, for a ``.slmd``, its list of scenarios).
  - list_scenarios(d): the scenarios a file contains, for the caller to pick.
  - slide2_to_slope_data(d, scenario): build slope_data for ONE scenario, plus
    a list of caveats for anything that did not map cleanly.
  - slide2_style(d, scenario): that scenario's material colors, for Studio.
  - import_slmd(path, template, out_path, scenario): the script route — parse
    and write an xslope .xlsx input file.

What comes across: the material zones with Slide2's material names (and, through
:func:`slide2_style`, their colors), unit weights (and the weight below the water
table), Mohr-Coulomb, Undrained (constant, or growing with depth below the top of its
layer, as ``cp``) and generalized Hoek-Brown strengths, a Shear/Normal function as a
fitted power curve, SHANSEP as the undrained strength ratio, the tensile strength,
the unsaturated phi_b, the water table (plain or Hu Auto) and ru, a finite element
groundwater analysis (steady or transient) as XSLOPE's own seepage model, a rapid
drawdown's drawdown line and undrained envelopes, the horizontal and vertical seismic
coefficients, tiebacks, soil nails, geosynthetics and end-anchored supports, RSPile
piles (in part), distributed loads, weak layers as thin zones, a specified circle or
non-circular surface, a search's slope limits and slip-center grid as the search
window, the methods to run, a tension crack and its water, the number of slices, and
the standard deviations of Normal random variables. Everything else in the file is
named in a caveat rather than silently dropped, among them anisotropic strengths,
water grids, the search itself (Slide2 defines a search,
not a surface), other supports and loads, B-bar excess pore pressure, Sarma's method,
design-standard partial factors, and the rest of the probabilistic, sensitivity and
spatial-variability settings.

Format learned from the Slide2 tutorial files (public downloads, Rocscience
help site); two format generations are handled — v7.010 (.slim) and v9.027
(.slmd).
"""

import math
import os
import re
import zipfile

from shapely.geometry import LineString, Point, Polygon
from shapely.ops import split, unary_union

from .fileio import (build_ground_surface_from_polygons, cp_from_layer_top,
                     main_sheet_cell)
from .units import GAMMA_W, units_check, normalize_unit_system
from . import seep_import as _seep_import
from .water import derive_water_loads


# Slide2 material "type" codes and whether xslope can represent them. Mohr-Coulomb
# (0), Undrained (1) and generalized Hoek-Brown (8) map; a Shear/Normal function (5) is
# fitted with xslope's power curve and SHANSEP (18) is the undrained strength ratio;
# every other type is imported with whatever c/phi it carries and flagged, the
# same discipline geostudio.py uses. Correlated with the tutorials that use each: 5 =
# Shear/Normal function (Tutorial 39: "a Shale with a Shear/Normal Function strength
# type", and the shared 'strength functions' records are type 5 too), 8 = generalized
# Hoek-Brown (Damage Regions), 15/16 = anisotropic (Generalized Anisotropic, Sarma),
# 18 = SHANSEP (Staged Embankment).
_MC_TYPE = 0
# Type 1 is Slide2's Undrained material (phi = 0, strength in c). Its lines carry no
# phi and carry a cohesion type, 'ctype': 0 = Constant; 1 = F(Depth from Top of Layer),
# with 'dc' the rate of increase per unit depth. Tutorial 29 (Tensile Strength) pins 1:
# its Lower Soil (ctype 1, c 15, dc 3.75) spans y = 0 to 4, so a depth from the top of
# the layer gives 15 to 30, where a datum at y = 0 would give a strength falling to
# zero at the top. A Mohr-Coulomb material's tensile strength is a key on a type-0
# line ('mat_tensile'), not a type of its own.
_UNDRAINED_TYPE = 1
_UNDRAINED_CONSTANT, _UNDRAINED_FROM_TOP = 0, 1
# Every key a type-1 line was seen to carry, and the per-scenario flags merged onto it.
# Anything else is reported by name: Slide2's undrained Cutoff (a maximum strength) has
# a key no available file writes.
_UNDRAINED_KEYS = {
    "type", "ctype", "c", "dc", "uw", "wtable", "water", "withru", "hutype", "name",
    "SK", "STYPE", "alternate_mat_index", "bbar", "correlation_length_x",
    "correlation_length_y", "gw_aev", "gw_k_angle", "gw_k_ratio", "gw_ks", "gw_mode",
    "gw_mv", "gw_phi_b", "gw_use_wc_for_phib", "gw_usemv", "gw_user_index", "gw_wc",
    "gw_wcr", "mesh_size", "rd_cr", "rd_phir", "rd_type", "rd_undrained",
    "spatially_variable_material", "stg2", "use_alternate_strength",
}
# Type 5 is Slide2's Shear/Normal function: the strength is a table of (normal stress,
# shear strength) points in the shared 'strength functions' section, and the material
# line names its function in a last 'name:' key (a name may hold spaces). xslope has no
# tabulated envelope, so the table is fitted with the power curve 'pow' and reported.
_SHEAR_NORMAL_TYPE = 5
_TYPE_NAMES = {
    15: "anisotropic (c/phi with a second orientation)",
    16: "generalized anisotropic (function-based)",
}
# What xslope offers for the types it does not import, so the caveat says what to do
# rather than claiming a model xslope has is missing.
_TYPE_XSLOPE = {
    15: "XSLOPE has no anisotropic strength",
    16: "XSLOPE has no anisotropic strength",
}
# Slide2's unsaturated friction angle phi^b, a per-material key (Tutorials 07 and 19
# write 'gw_phi_b: 15', 'gw_phi_b: 35'). Zero means no suction strength.
_PHI_B_KEY = "gw_phi_b"
# Slide2's unit weight below the water table, written on materials that use one
# (Tutorial 11: 'uw: 18 uwbwt: 19'). It is xslope's gamma_sat.
_GAMMA_SAT_KEY = "uwbwt"
# Hu pore-pressure types on a material connected to the water table: 0 = a custom Hu
# whose value is the 'water' key (Slide2's default, Hu = 1: u = gamma_w times the
# vertical depth below the table); 1 = Hu Auto, the cos^2 reduction for the table's
# slope, which is xslope's 'phreatic' line type. Hand Calculation 2 pins the default:
# its u column is gamma_w times the vertical depth, and xslope's Bishop wet/dry
# ratio on its circle (7 slices) is 0.7329 with the plain line against Slide2's
# 0.7354, and 0.7807 with the cos^2 line.
_HU_CUSTOM, _HU_AUTO = 0, 1

# Slide2 water-pressure method (model description "water:"). Only 'hu' — a
# hydrostatic pressure below a water table — maps onto xslope's piezometric line.
_WATER_HU = "hu"

# Slide2 LEM method bitmask (model description "methods:"). Bits we recognise, each
# with the XSLOPE method that sets the main sheet's LEM method cell (None: XSLOPE has
# no such method). 512 is Sarma (Tutorial 26's three scenarios: 648 = Spencer + GLE +
# Sarma, 512 alone). Slide2's Janbu simplified is XSLOPE's janbu, which reports the
# simplified value as FS_base beside its corrected FS.
_METHOD_BITS = [
    (1, "Ordinary/Fellenius"), (2, "Bishop simplified"), (4, "Janbu simplified"),
    (8, "Spencer"), (128, "GLE/Morgenstern-Price"), (512, "Sarma"),
]
_METHOD_XSLOPE = {1: "oms", 2: "bishop", 4: "janbu", 8: "spencer", 128: "mprice",
                  512: None}
_SARMA_BIT = 512

# Slide2's slip surface settings (model description). 'mode' is the surface type, 0
# circular and 1 non-circular (Tutorial 06 and 37 run a non-circular Cuckoo Search
# with mode 1, Tutorial 01 a circular grid search with mode 0). 'circularsearch' is
# the circular search method: 0 Grid Search (Tutorial 01), 1 Slope Search (Tutorial
# 11), 2 Auto Refine Search (Tutorial 04's "Auto Refine" scenario). Only the grid
# search reads the slip-center grid.
_MODE_CIRCULAR = 0
_CIRC_GRID, _CIRC_SLOPE, _CIRC_AUTO = 0, 1, 2
_CIRC_SEARCH_NAMES = {_CIRC_GRID: "grid search", _CIRC_SLOPE: "slope search",
                      _CIRC_AUTO: "auto refine search"}

# Slide2 support types ('anchor types' type), decoded from the files that use them and
# from each type's own key prefix: 1 End Anchored ('ea_' keys), 2 Grouted Tieback
# ('gt_' keys, Tutorial 06), 3 Soil Nail ('sn_' keys, a user's model), 4 Geosynthetic
# (Tutorial 37), 7 RSPile pile (Tutorial 30), 9 User Defined (the 'user defined
# support' records). No file we hold carries a micro-pile or any other type, so their
# codes are not pinned.
_SUP_END_ANCHORED, _SUP_TIEBACK, _SUP_SOIL_NAIL, _SUP_GEOSYNTHETIC = 1, 2, 3, 4
_SUP_RSPILE, _SUP_USER = 7, 9
_SUPPORT_NAMES = {_SUP_END_ANCHORED: "end anchored", _SUP_TIEBACK: "grouted tieback",
                  _SUP_SOIL_NAIL: "soil nail", _SUP_GEOSYNTHETIC: "geosynthetic",
                  _SUP_RSPILE: "RSPile pile", _SUP_USER: "user-defined"}
# 'fa', the force application: 0 Active (Method A; Tutorial 30 and Tutorial 06's
# default for a tieback), 1 Passive (Method B; Tutorial 37).
_FA_ACTIVE, _FA_PASSIVE = 0, 1
# Geosynthetic 'fo_flag' 1 is Parallel to Reinforcement and 'anch' 2 is Slope Face
# anchorage (Tutorial 37 sets both). Tieback 'bt' 1 measures the bonded length 'bl' as
# a percent of the support's length, from its far end (Tutorial 06: 50 %).
_FO_PARALLEL = 1
_ANCH_SLOPE_FACE = 2
_BOND_PERCENT = 1

# Distributed load orientation ('dist load group' orient): 0 normal to the boundary
# (Tutorial 02), 4 vertical (Tutorial 12). Its distribution 'type' 0 is constant.
_LOAD_ORIENT = {0: "normal", 4: "vertical"}
_LOAD_CONSTANT = 0
_FORCE_DISTRIBUTED = 0

# Rapid drawdown (model description advanced_options_type 2): the method
# (advanced_options_rdd_method) and the material's undrained envelope. Tutorial 17's
# four models pin the methods: 0 Duncan, Wright and Wong, 2 Lowe and Karafiath, 1 Army
# Corps of Engineers; Tutorial 13 is 3, B-bar. rd_type 0 is the total stress R
# envelope (c_R = rd_cr, phi_R = rd_phir), which Slide2 converts to the Kc = 1 envelope
# by the tangent-circle pair of Duncan, Wright and Brandon's Eqs. 9.6 and 9.7: Tutorial
# 17's own exercise says d = 64 and psi = 24.4 give the same results as its c_R = 60,
# phi_R = 23 on phi' = 45. rdd_interpolation_method 1 is VandenBerge and Wright's
# (2016) interpolation, Slide2's default (Tutorial 17).
_ADV_RAPID = "2"
_RDD_DWW, _RDD_CORPS, _RDD_LK, _RDD_BBAR = 0, 1, 2, 3
_RDD_NAMES = {_RDD_DWW: "Duncan, Wright and Wong", _RDD_CORPS: "Army Corps of Engineers",
              _RDD_LK: "Lowe and Karafiath", _RDD_BBAR: "B-bar"}
_RD_R_ENVELOPE = 0
_RDD_VANDENBERGE = "1"

# Generalized Hoek-Brown (type 8): 'material gen. hoek-brown' holds GSI, mi and the
# disturbance D per material ('num' is the material number) with use_gsi_mi_d 1, and
# the material line holds sigma_ci ('sigc') and the mb, s, a Slide2 derived from them.
# The 'material ghb ... depth' records make D, GSI or mi vary in the model: 'Dv', 'vd'
# and 'miv' are 0 when they do not.
_HB_TYPE = 8
# SHANSEP (type 18): tau = A + S x sigma'_v x OCR^m. 'shansepmd' 1 turns on the
# material-dependent vertical stress factors of Tutorial 31's short and mid-term files.
_SHANSEP_TYPE = 18

# Probabilistic inputs ('material random vars'): one row per variable, "material
# (0-based), property, distribution, standard deviation, relative minimum, relative
# maximum, mean". Tutorial 08 pins the codes (its three Normal variables are cohesion
# 5 +/- 1, phi 30 +/- 3 and unit weight 19 +/- 0.5), and the means match the material
# in every file: property 0 cohesion, 1 phi, 2 unit weight; distribution 2 Normal.
_RV_PROPERTY = {0: ("sigma_c", "cohesion", "c"), 1: ("sigma_phi", "friction angle", "phi"),
                2: ("sigma_gamma", "unit weight", "gamma")}
_RV_NORMAL = 2
# Properties 4 and 5 are an anisotropic material's second-orientation cohesion and
# friction angle (their means match c2 and phi2 in Tutorial 27).
_RV_OTHER = {4: "second-orientation cohesion", 5: "second-orientation friction angle"}

_GAMMA_W_METRIC = GAMMA_W["si"]
_FT_M = 0.3048


# --------------------------------------------------------------------------------------
# Text grammar
# --------------------------------------------------------------------------------------

def _parse_sections(text):
    """Split a Slide2 payload into ``{section header: [body lines]}``.

    A section header is a line at column 0 whose (right-stripped) text ends in ':'.
    Everything indented under it, up to the next header, is its body. This is the
    whole grammar — every entity below is pulled out of one section's body.
    """
    out, cur = {}, None
    for line in text.splitlines():
        if line and not line[0].isspace() and line.rstrip().endswith(":"):
            cur = line.rstrip()[:-1]
            out.setdefault(cur, [])
        elif cur is not None:
            out[cur].append(line.rstrip())
    return out


def _kv(s):
    """Parse a run of ``key: value`` tokens into a dict.

    Values may be a bracketed vertex list ``[1,2,3]``, a GUID ``{...}``, or a bare
    token; a trailing comma (Slide2 writes ``wtable: 0,``) is stripped. A key can be
    written with no value (Tutorial 39's ``aniso_guid:  gw_mode: 0``); it reads as an
    empty string, and the next key keeps its own value.
    """
    d = {}
    for m in re.finditer(r"(\w+):\s*(\[[^\]]*\]|\{[^}]*\}|(?!\w+:)[^\s]+)?", s):
        val = (m.group(2) or "").rstrip(",")
        d[m.group(1)] = val
    return d


def _material_display_names(body):
    """``material properties`` body -> display names in material order.

    Each line starts with the name Slide2 shows (``Shale    red: 242  green: 206 ...``),
    in the order soil1, soil2, ...; support colours follow the materials, so the caller
    takes only as many names as there are materials.
    """
    names = []
    for ln in body:
        m = re.match(r"\s*(.*?)\s+red:", ln)
        if m:
            names.append(m.group(1).strip())
    return names


def _parse_strength_functions(body):
    """``strength functions`` body -> ``{name: (type, [(normal, shear), ...])}``.

    A record is ``N  type: T  num: K  name: NAME`` followed by K ``n: x s: y`` rows.
    """
    out, cur = {}, None
    for ln in body:
        m = re.match(r"\s*\d+\s+type:\s*(\d+)\s+num:\s*\d+.*?name:\s*(.*)$", ln)
        if m:
            cur = []
            out[m.group(2).strip()] = (int(m.group(1)), cur)
            continue
        m = re.match(r"\s*n:\s*(\S+)\s+s:\s*(\S+)", ln)
        if m and cur is not None:
            cur.append((_fnum(m.group(1)), _fnum(m.group(2))))
    return out


def _fit_power_curve(points):
    """Least-squares fit of ``tau = a * sigma**b + c`` (xslope's pow with d = 0).

    For each exponent b on a grid, a and c are linear least squares (c held at zero
    when it would go negative, a kept positive); the best b is then refined by golden
    section. Points at a negative normal stress are left out (pow_d stays 0, which
    fits the tabulated curves in the tutorials better at low stress than shifting the
    curve to the table's tensile end). Returns ``(a, b, c, rms, worst, sigma_at_worst,
    tau_at_worst)`` or None when there are too few points to fit.
    """
    pts = sorted((s, t) for s, t in points if s >= 0.0)
    if len(pts) < 2 or max(s for s, _ in pts) <= 0.0:
        return None

    def solve(b):
        xs = [s ** b for s, _ in pts]
        ts = [t for _, t in pts]
        n = len(xs)
        mx, mt = sum(xs) / n, sum(ts) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        a = (sum((x - mx) * (t - mt) for x, t in zip(xs, ts)) / sxx) if sxx > 0 else 0.0
        c = mt - a * mx
        if c < 0.0 or a <= 0.0:
            c = 0.0
            sxx0 = sum(x * x for x in xs)
            a = max(0.0, sum(x * t for x, t in zip(xs, ts)) / sxx0) if sxx0 > 0 else 0.0
        res = [t - (a * x + c) for x, t in zip(xs, ts)]
        return sum(r * r for r in res), a, c, res

    grid = [0.05 * k for k in range(1, 31)]                       # b in (0, 1.5]
    best = min(grid, key=lambda b: solve(b)[0])
    lo, hi = max(1e-3, best - 0.05), best + 0.05
    g = (5 ** 0.5 - 1) / 2
    for _ in range(60):
        b1, b2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if solve(b1)[0] <= solve(b2)[0]:
            hi = b2
        else:
            lo = b1
    b = 0.5 * (lo + hi)
    sse, a, c, res = solve(b)
    k = max(range(len(res)), key=lambda i: abs(res[i]))
    return a, b, c, (sse / len(res)) ** 0.5, abs(res[k]), pts[k][0], pts[k][1]


def _fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default




def _parse_materials(body):
    """``material types`` body -> ``{soil name: {prop: value}}``, order preserved.

    Works for both generations: a ``.sli`` / ``.slsp`` line carries the strengths
    inline (``c``, ``phi``, ``uw``, ``type``); a ``.slsc`` line carries only the
    per-scenario flags (``water``, ``wtable``). The caller merges the two.
    """
    mats = {}
    for ln in body:
        m = re.match(r"\s*(soil\d+)\s*=\s*(.*)", ln)
        if m:
            props = _kv(m.group(2))
            # A 'name:' value (the Shear/Normal function a type-5 line uses) may hold
            # spaces; it runs to the next key or the end of the line.
            nm = re.search(r"\bname:\s*(.*?)(?=\s+\w+:|\s*$)", m.group(2))
            if nm:
                props["name"] = nm.group(1).strip()
            mats[m.group(1)] = props
    return mats


def _parse_anchor_types(body):
    types = {}
    for ln in body:
        m = re.match(r"\s*(anchor\d+)\s*=\s*(.*)", ln)
        if m:
            types[m.group(1)] = _kv(m.group(2))
            # An RSPile support ends with the path of its RSPile model, which can hold
            # spaces and a drive letter, so it is read to the end of the line.
            f = re.search(r"\brspile_filename:\s*(.*?)\s*$", m.group(2))
            if f:
                types[m.group(1)]["rspile_filename"] = f.group(1)
    return types


def _parse_anchors(body):
    """``anchors`` body -> ``[{'p1', 'p2', 'material'}, ...]`` in file order.

    A line is ``N x1: .. y1: .. x2: .. y2: ..  material: anchorK ...``; (x1, y1) is the
    point Slide2 placed on the boundary (a support pattern starts there), and a
    tieback's bonded length is measured from the other end.
    """
    out = []
    for ln in body:
        m = re.match(r"\s*\d+\s+(x1:.*)", ln)
        if not m:
            continue
        kv = _kv(m.group(1))
        try:
            x1, y1, x2, y2 = (float(kv[k]) for k in ("x1", "y1", "x2", "y2"))
        except (KeyError, ValueError):
            continue
        out.append({"p1": (x1, y1), "p2": (x2, y2), "material": kv.get("material", "")})
    return out


def _parse_pullout_strengths(body):
    """``pullout strengths`` -> ``{anchorK: {soilN: (adhesion, friction angle)}}``.

    A geosynthetic with material-dependent pullout lists, under its own name, one
    ``soilN = adhesion friction`` line per material it names (Tutorial 37).
    """
    out, cur = {}, None
    for ln in body:
        m = re.match(r"\s*(anchor\d+):\s*$", ln)
        if m:
            cur = out.setdefault(m.group(1), {})
            continue
        m = re.match(r"\s*(soil\d+)\s*=\s*(\S+)\s+(\S+)", ln)
        if m and cur is not None:
            cur[m.group(1)] = (_fnum(m.group(2)), _fnum(m.group(3)))
    return out


def _parse_forces(body):
    """``forces`` body -> one dict per load, in file order (its index is the one the
    ``dist load group`` ranges refer to)."""
    out = []
    for ln in body:
        m = re.match(r"\s*\d+\s+(type:.*)", ln)
        if m:
            out.append(_kv(m.group(1)))
    return out


def _parse_dist_load_groups(body):
    """``dist load group`` body -> ``[{'begin','end','orient','flip','dist','params'}]``.

    Each group gives the orientation and distribution of the loads ``begin`` to ``end``
    (0-based indices into ``forces``): ``orient`` 0 normal to the boundary, 4 vertical;
    ``type`` 0 constant, followed by its ``params`` values one per line.
    """
    groups, cur = [], None
    for ln in body:
        s = ln.strip()
        if not s or s.startswith("num:"):
            continue
        m = re.match(r"begin:\s*(-?\d+)\s+end:\s*(-?\d+)", s)
        if m:
            cur = {"begin": int(m.group(1)), "end": int(m.group(2)), "params": []}
            groups.append(cur)
            continue
        if cur is None:
            continue
        if s.startswith("orient:"):
            kv = _kv(s)
            cur["orient"] = int(_fnum(kv.get("orient"), -1))
            cur["flip"] = int(_fnum(kv.get("flip"), 0))
        elif s.startswith("type:"):
            cur["dist"] = int(_fnum(_kv(s).get("type"), -1))
        else:
            cur["params"].append(_fnum(s, float("nan")))
    return groups


def _material_rgb(body):
    """``material properties`` body -> ``[(r, g, b) or None, ...]`` in line order."""
    out = []
    for ln in body:
        if not re.match(r"\s*(.*?)\s+red:", ln):
            continue
        kv = _kv(ln[ln.index("red:"):])
        try:
            out.append(tuple(min(255, max(0, int(float(kv[k]))))
                             for k in ("red", "green", "blue")))
        except (KeyError, ValueError):
            out.append(None)
    return out


def _numbered_records(body):
    """Records such as ``num: 1  gsi: 50  mi: 10 ...`` -> ``{num: {key: value}}``."""
    out = {}
    for ln in body:
        kv = _kv(ln)
        if "num" in kv:
            out[int(_fnum(kv["num"], 0))] = kv
    return out


# --------------------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------------------

def _model_from_text(text, name):
    """One parsed scenario: its sections plus the entities pulled from them."""
    sections = _parse_sections(text)

    md = {}
    for ln in sections.get("model description", []):
        m = re.match(r"\s*([\w ]+):\s*(.*)", ln)
        if m:
            md[m.group(1).strip()] = m.group(2).strip()

    verts = {}
    for ln in sections.get("vertices", []):
        m = re.match(r"\s*(\d+)\s+x:\s*(\S+)\s+y:\s*(\S+)", ln)
        if m:
            verts[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))

    cells = []
    for ln in sections.get("cells", []):
        m = re.match(r"\s*(\d+)\s+vertices:\s*\[([^\]]*)\]\s*material:\s*(\S+)", ln)
        if m:
            ids = [int(x) for x in m.group(2).split(",") if x.strip()]
            cells.append((ids, m.group(3)))

    return {
        "name": name,
        "sections": sections,
        "model_description": md,
        "vertices": verts,
        "cells": cells,
        "materials": _parse_materials(sections.get("material types", [])),
    }


def _is_slw_deck(text):
    """Whether a ``.slw`` is a groundwater solver deck: it lists the mesh nodes."""
    return any(ln.startswith("nodes:") for ln in (text or "").splitlines())


def read_sli(path):
    """Parse a Slide2 ``.sli`` (or the ``.sli`` text) into its raw sections.

    Returns a dict with a single scenario. Material strengths are inline in this
    generation, so the scenario's own materials are also the shared ones. A
    finite element groundwater analysis's solver deck saved beside the file, by the
    same name (``.slw``), is attached as the scenario's ``slw``.

    Raises ValueError if the file is not readable Slide2 text.
    """
    with open(path, "rb") as fh:
        text = fh.read().decode("latin-1")
    d = _from_sli_text(text, os.path.splitext(os.path.basename(path))[0], str(path))
    stem = os.path.splitext(str(path))[0]
    for ext in (".slw", ".SLW"):
        if os.path.isfile(stem + ext):
            with open(stem + ext, "rb") as fh:
                deck = fh.read().decode("latin-1")
            if _is_slw_deck(deck):
                d["scenarios"][0]["slw"] = deck
            break
    return d


def _from_sli_text(text, name, path):
    if "material types:" not in text:
        raise ValueError(f"{os.path.basename(path)} is not a Slide2 model "
                         f"(no 'material types:' section).")
    scen = _model_from_text(text, name)
    return {
        "path": path, "kind": "sli",
        "version": scen["model_description"].get("version", ""),
        "shared_materials": scen["materials"],
        "shared_sections": scen["sections"],
        "anchor_types": _parse_anchor_types(
            _parse_sections(text).get("anchor types", [])),
        "scenarios": [scen],
    }


def read_slim(path):
    """Parse a Slide2 ``.slim`` — a ZIP wrapping one ``.sli`` — into its sections.

    Same shape as :func:`read_sli`; the ZIP's view/theme sidecars are ignored, and
    a finite element groundwater analysis's solver deck in it (``.slw``, by the
    model's name) is attached as the scenario's ``slw``.
    """
    if not zipfile.is_zipfile(path):
        raise ValueError(f"{os.path.basename(path)} is not a Slide2 .slim "
                         f"(expected a ZIP archive).")
    zf = zipfile.ZipFile(path)
    sli = next((n for n in zf.namelist() if n.lower().endswith(".sli")), None)
    if sli is None:
        raise ValueError(f"{os.path.basename(path)} contains no .sli model.")
    text = zf.read(sli).decode("latin-1")
    d = _from_sli_text(text, os.path.splitext(os.path.basename(path))[0], str(path))
    d["kind"] = "slim"
    # A finite element groundwater analysis's solver deck, by the model's name.
    slw = sli[:-len(".sli")] + ".slw"
    hit = next((n for n in zf.namelist() if n.lower() == slw.lower()), None)
    if hit is not None:
        deck = zf.read(hit).decode("latin-1")
        if _is_slw_deck(deck):
            d["scenarios"][0]["slw"] = deck
    return d


def read_slmd(path):
    """Parse a Slide2 ``.slmd`` — a multi-scenario ZIP — into its scenarios.

    The shared model (``.slsp``) carries the material strengths; each scenario
    (``.slsc``) carries its own geometry and settings and references those
    materials by name. The ``.slmm`` index names the scenarios and gives their
    order; the reader merges each scenario's material flags over the shared
    strengths so downstream code sees one complete material set per scenario. A
    scenario with a finite element groundwater analysis also carries its solver deck
    (``.slw``, the mesh nodes and boundary conditions) as ``slw``.

    Returns a dict with a ``scenarios`` list. Raises ValueError if the archive is
    not a readable Slide2 multi-scenario file.
    """
    if not zipfile.is_zipfile(path):
        raise ValueError(f"{os.path.basename(path)} is not a Slide2 .slmd "
                         f"(expected a ZIP archive).")
    zf = zipfile.ZipFile(path)
    names = zf.namelist()

    slsp = next((n for n in names if n.lower().endswith(".slsp")), None)
    shared_materials, anchor_types, version, ssec = {}, {}, "", {}
    if slsp is not None:
        stext = zf.read(slsp).decode("latin-1")
        ssec = _parse_sections(stext)
        shared_materials = _parse_materials(ssec.get("material types", []))
        anchor_types = _parse_anchor_types(ssec.get("anchor types", []))
        for ln in ssec.get("shared model description", []):
            m = re.match(r"\s*version:\s*(\S+)", ln)
            if m:
                version = m.group(1)

    # The .slmm index gives each scenario a human name and an order, and names the
    # Slide2 model (a "group" in older files) each scenario belongs to: one .slmd can
    # hold several models, each with its own "Master Scenario" (Tutorial 17 holds
    # four). Map the scenario file (a GUID .slsc) to its name and model; fall back to
    # the file stem.
    slmm = next((n for n in names if n.lower().endswith(".slmm")), None)
    order, sc_names, sc_models = [], {}, {}
    if slmm is not None:
        mtext = zf.read(slmm).decode("latin-1")
        cur_file = cur_name = cur_model = None
        for ln in mtext.splitlines():
            s = ln.strip()
            m = re.match(r'model_name:\s*"([^"]*)"', s)
            if m:
                cur_model = m.group(1)
            m = re.match(r'sc_filename:\s*"([^"]+)"', s)
            if m:
                cur_file = os.path.basename(m.group(1))
            m = re.match(r'sc_name:\s*"([^"]*)"', s)
            if m:
                cur_name = m.group(1)
            if cur_file and cur_name is not None:
                sc_names[cur_file] = cur_name
                sc_models[cur_file] = cur_model
                order.append(cur_file)
                cur_file = cur_name = None

    slsc_files = [n for n in names if n.lower().endswith(".slsc")]
    # Honour the .slmm order, then append any scenario the index did not list.
    ordered = [f for f in order if any(n.endswith(f) for n in slsc_files)]
    ordered += [os.path.basename(n) for n in slsc_files
                if os.path.basename(n) not in ordered]

    scenarios = []
    for base in ordered:
        full = next((n for n in slsc_files if os.path.basename(n) == base), None)
        if full is None:
            continue
        text = zf.read(full).decode("latin-1")
        scen = _model_from_text(text, sc_names.get(base, os.path.splitext(base)[0]))
        scen["file"] = base
        scen["model"] = sc_models.get(base)
        # A finite element groundwater analysis keeps its solver deck beside the
        # scenario, by the same name: the mesh nodes and boundary conditions.
        slw = full[:-len(".slsc")] + ".slw"
        if slw in names:
            deck = zf.read(slw).decode("latin-1")
            if _is_slw_deck(deck):
                scen["slw"] = deck
        scenarios.append(scen)

    if not scenarios:
        raise ValueError(f"{os.path.basename(path)} defines no scenarios (.slsc).")

    return {
        "path": str(path), "kind": "slmd", "version": version,
        "shared_materials": shared_materials, "shared_sections": ssec,
        "anchor_types": anchor_types, "scenarios": scenarios,
    }


def read_slide2(path):
    """Read any Slide2 model file, dispatching on its extension."""
    ext = os.path.splitext(path)[1].lower()
    if ext == ".slmd":
        return read_slmd(path)
    if ext == ".slim":
        return read_slim(path)
    if ext == ".sli":
        return read_sli(path)
    raise ValueError(f"{os.path.basename(path)} is not a Slide2 model "
                     f"(.sli/.slim/.slmd).")


def _scenario_label(d, scen):
    """The name a scenario is listed under: ``'Model: Scenario'`` when the file holds
    more than one Slide2 model (each has its own Master Scenario), else the scenario's
    own name."""
    models = {s.get("model") for s in d["scenarios"]}
    if len(models) > 1 and scen.get("model"):
        return f"{scen['model']}: {scen['name']}"
    return scen["name"]


def list_scenarios(d):
    """The scenarios in a parsed Slide2 file:
    ``[{'index', 'name', 'scenario', 'model'}, ...]``.

    A ``.slmd`` bundles several (a base case plus variants); a ``.sli``/``.slim``
    has exactly one. A ``.slmd`` can also hold several Slide2 models, each with its
    own scenarios and often its own "Master Scenario"; then ``name`` is
    ``'Model: Scenario'``, so no two rows of a chooser read the same. ``scenario`` and
    ``model`` are the two parts (``model`` is None in a file with no model index). The
    caller passes the chosen index, or the ``name``, to :func:`slide2_to_slope_data`.
    """
    return [{"index": i, "name": _scenario_label(d, s), "scenario": s["name"],
             "model": s.get("model")}
            for i, s in enumerate(d["scenarios"])]


# --------------------------------------------------------------------------------------
# slope_data construction
# --------------------------------------------------------------------------------------

def _blank_material(name):
    """A material with xslope's full key set, everything zeroed but the name —
    the same shape ``load_slope_data`` produces (mirrors geostudio.py)."""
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


def _merge_material(shared, scen):
    """Shared strengths (from the .slsp) overlaid with per-scenario flags (.slsc).

    The scenario line carries only ``water``/``wtable``/``withru`` and never the
    strengths, so updating shared with the scenario dict fills in the flags without
    clobbering c/phi/uw. For a .sli both are the same inline line, so the merge is
    a no-op.
    """
    out = dict(shared or {})
    out.update(scen or {})
    return out


def _hb_invert(mb, s, a):
    """``(GSI, mi, D)`` that reproduce Hoek-Brown constants ``(mb, s, a)`` through
    :func:`xslope.hoekbrown.hb_constants`, or None when no GSI in [0, 100] and D in
    [0, 1] does. a fixes GSI, then s fixes D and mb fixes mi."""
    def a_of(g):
        return 0.5 + (math.exp(-g / 15.0) - math.exp(-20.0 / 3.0)) / 6.0
    if not (a_of(100.0) - 1e-12 <= a <= a_of(0.0) + 1e-12) or s <= 0 or mb <= 0:
        return None
    lo, hi = 0.0, 100.0
    for _ in range(200):                                     # a falls as GSI rises
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if a_of(mid) > a else (lo, mid)
    gsi = 0.5 * (lo + hi)
    ln_s = math.log(s)
    if abs(ln_s) < 1e-12:
        d = 0.0 if gsi > 100.0 - 1e-6 else None
    else:
        d = (9.0 - (gsi - 100.0) / ln_s) / 3.0
    if d is None or not (-1e-9 <= d <= 1.0 + 1e-9):
        return None
    d = min(1.0, max(0.0, d))
    mi = mb / math.exp((gsi - 100.0) / (28.0 - 14.0 * d))
    return gsi, mi, d


def _hoek_brown(name, props, rec):
    """``(fields, notes)`` for Slide2's generalized Hoek-Brown (type 8).

    ``rec`` is ``(general, D, GSI, mi)``: this material's records from the
    ``material gen. hoek-brown`` and ``material ghb ... depth`` sections (empty dicts
    where the file has none). With use_gsi_mi_d = 1 the strength is GSI, mi and D on
    sigma_ci, XSLOPE's ``hb`` option exactly; the mb, s, a on the material line are
    Slide2's own derivation from them and are checked against XSLOPE's. Otherwise mb,
    s and a are inverted to the GSI, mi and D that give them.
    """
    from .hoekbrown import hb_constants
    gen, rec_d, rec_gsi, rec_mi = rec
    sci = _fnum(props.get("sigc"), 0.0)
    mb, s, a = (_fnum(props.get(k), float("nan")) for k in ("mb", "s", "a"))
    if sci <= 0:
        return {"option": "mc", "c": 0.0, "phi": 0.0}, [
            f"material '{name}' uses Slide2's generalized Hoek-Brown model, but the "
            f"file gives no uniaxial compressive strength for it, so it was imported "
            f"with no strength. Enter sigma_ci, GSI, mi and D on the mat sheet with "
            f"option hb"]
    notes = []
    if gen and int(_fnum(gen.get("use_gsi_mi_d"), 1)) == 1:
        gsi, mi = _fnum(gen.get("gsi")), _fnum(gen.get("mi"))
        d = _fnum(gen.get("disturbance"), 0.0)
    else:
        inv = _hb_invert(mb, s, a) if all(v == v for v in (mb, s, a)) else None
        if inv is None:
            return {"option": "mc", "c": 0.0, "phi": 0.0}, [
                f"material '{name}' uses Slide2's Hoek-Brown model with mb = {mb:g}, "
                f"s = {s:g} and a = {a:g} given directly. XSLOPE's hb option takes "
                f"sigma_ci, GSI, mi and D, and no GSI, mi and D give those constants, "
                f"so the material was imported with no strength. Set its strength "
                f"before solving"]
        gsi, mi, d = inv
        notes.append(
            f"material '{name}' gives Slide2's Hoek-Brown constants mb = {mb:g}, "
            f"s = {s:g} and a = {a:g} directly; it was imported as option hb with the "
            f"GSI = {gsi:.4g}, mi = {mi:.4g} and D = {d:.4g} that give the same "
            f"constants")
    if all(v == v for v in (mb, s, a)):
        xm = [float(v) for v in hb_constants(gsi, mi, d)]
        worst = max(abs(x - f) / max(abs(f), 1e-12) for x, f in zip(xm, (mb, s, a)))
        if worst > 1e-6:
            notes.append(
                f"material '{name}': the Hoek-Brown constants Slide2 stores (mb = "
                f"{mb:g}, s = {s:g}, a = {a:g}) differ from the ones XSLOPE derives "
                f"from its GSI = {gsi:g}, mi = {mi:g} and D = {d:g} (mb = {xm[0]:g}, "
                f"s = {xm[1]:g}, a = {xm[2]:g}). XSLOPE uses its own; check the "
                f"material")
    varying = []
    if rec_d and int(_fnum(rec_d.get("Dv"), 0)) != 0:
        poly = int(_fnum(rec_d.get("d0poly"), -1)) >= 0
        varying.append(
            f"D (Slide2's D setting {int(_fnum(rec_d.get('Dv')))}"
            + (f", which grows D toward a damage polyline, D = "
               f"{_fnum(rec_d.get('d_top')):g} at the polyline" if poly else "") + ")")
    if rec_gsi and int(_fnum(rec_gsi.get("vd"), 0)) != 0:
        varying.append(f"GSI (Slide2's GSI setting {int(_fnum(rec_gsi.get('vd')))}, "
                       f"GSI = {_fnum(rec_gsi.get('gsi')):g} in that record)")
    if rec_mi and int(_fnum(rec_mi.get("miv"), 0)) != 0:
        varying.append(f"mi (Slide2's mi setting {int(_fnum(rec_mi.get('miv')))})")
    if varying:
        notes.append(
            f"material '{name}' is Slide2's generalized Hoek-Brown rock mass, imported "
            f"as option hb with sigma_ci = {sci:g}, GSI = {gsi:g}, mi = {mi:g} and "
            f"D = {d:g} throughout. Slide2 also varies its "
            + " and ".join(varying) + " with position in the model, which XSLOPE's "
            "hb option does not. Where Slide2's rock mass is more disturbed or of lower "
            "GSI, XSLOPE's strength is higher and its factor of safety higher. To "
            "follow it, split the zone and give each part its own D or GSI")
    return {"option": "hb", "c": 0.0, "phi": 0.0, "hb_sci": sci, "hb_gsi": gsi,
            "hb_mi": mi, "hb_d": d}, notes


def _shansep(name, props, ocr):
    """``(fields, notes)`` for Slide2's SHANSEP (type 18): tau = A + S sigma'_v OCR^m.

    XSLOPE's ``ratio`` option is SHANSEP at an overconsolidation ratio of 1, S_u =
    max(c, ratio x sigma'_v), so A and S import as c and the ratio, and the stress
    history and m are left out, with a note. ``ocr`` is the (min, max) of this
    material's stress-history function, or None. The material-dependent vertical
    stress factors (Tutorial 31's short and mid-term files) make sigma'_v depend on
    which lift lies above, which no XSLOPE option expresses: such a material imports
    with no strength.
    """
    A, S, m = (_fnum(props.get(k), 0.0) for k in ("shansepA", "shansepS", "shansepm"))
    if int(_fnum(props.get("shansepmd"), 0)) == 1:
        return {"option": "mc", "c": 0.0, "phi": 0.0}, [
            f"material '{name}' uses Slide2's SHANSEP model (A = {A:g}, S = {S:g}, "
            f"m = {m:g}) with material-dependent vertical stress factors: Slide2 counts "
            f"only part of the weight of each overlying material toward this "
            f"material's vertical effective stress, as excess pore pressure under a "
            f"new lift does. XSLOPE's undrained strength ratio (option ratio) counts "
            f"the full effective stress and cannot weight it by material, so the "
            f"material was imported with no strength. Set its strength before solving"]
    hist = (f" (this file's stress-history function runs from {ocr[0]:g} to "
            f"{ocr[1]:g})" if ocr else "")
    note = (f"material '{name}' uses Slide2's SHANSEP model, tau = A + S x sigma'_v x "
            f"OCR^m with A = {A:g}, S = {S:g} and m = {m:g}. It was imported as "
            f"XSLOPE's undrained strength ratio (option ratio), S_u = max(c, ratio x "
            f"sigma'_v), with ratio = S = {S:g} and c = A = {A:g}: SHANSEP at an "
            f"overconsolidation ratio of 1. Slide2's overconsolidation ratio{hist} and "
            f"exponent m were not read, so where the clay is overconsolidated XSLOPE's "
            f"strength is lower than Slide2's and its factor of safety lower")
    if A > 0:
        note += (". XSLOPE also takes the larger of A and S x sigma'_v where Slide2 "
                 "adds them, which lowers its strength further")
    return {"option": "ratio", "c": A, "phi": 0.0, "cp": S}, [note]


def _strength(name, props, functions=None, hb=None, ocr=None):
    """``(fields, gamma, type_code, notes, from_top)`` for one Slide2 material.

    ``fields`` updates the xslope material (option, c, phi, cp, pow_*, hb_*);
    ``from_top`` is True when r_elev is the top of the material's own layer, set by
    the caller once the zones are built. ``functions`` is the parsed ``strength
    functions`` section; ``hb`` this material's Hoek-Brown records and ``ocr`` its
    SHANSEP stress-history range (see :func:`_hoek_brown` and :func:`_shansep`).

    Mohr-Coulomb (type 0) maps 1:1, and so does Undrained (type 1) with a constant
    cohesion or one that grows with depth below the top of its layer, and generalized
    Hoek-Brown (type 8) with a constant D. A Shear/Normal function (type 5) is fitted
    with xslope's power curve and SHANSEP (type 18) is the undrained strength ratio,
    each reported. Any other type is imported with whatever c/phi it lists and
    flagged — the same behaviour geostudio.py gives an unknown SLOPE/W strength
    model: never silently a zero-strength soil, never silently the wrong strength.
    """
    tcode = int(_fnum(props.get("type", 0)))
    c = _fnum(props.get("c", 0.0))
    phi = _fnum(props.get("phi", 0.0))
    gamma = _fnum(props.get("uw", 0.0))
    if tcode == _HB_TYPE:
        fields, notes = _hoek_brown(name, props, hb or ({}, {}, {}, {}))
        return fields, gamma, tcode, notes, False
    if tcode == _SHANSEP_TYPE:
        fields, notes = _shansep(name, props, ocr)
        return fields, gamma, tcode, notes, False
    if tcode == _SHEAR_NORMAL_TYPE:
        fname = props.get("name", "")
        rec = (functions or {}).get(fname)
        pts = rec[1] if rec else []
        # The power curve tau = a (sigma + d)^b + c, fitted over the points at zero or
        # positive normal stress with d free (geostudio._power_curve_fit, which starts
        # from the d = 0 fit and keeps whichever lies closer). With d held at 0 the
        # curve is infinitely steep at zero normal stress, which drives the solvers off
        # it; on Tutorial 39's table the free fit is also 7 times closer (root mean
        # square 1.25 against 8.87).
        from .geostudio import _power_curve_fit
        pos = [(s_, t_) for s_, t_ in pts if s_ >= 0.0]
        fit = _power_curve_fit(pos) if len(pos) >= 3 else None
        if fit is None:
            fit0 = _fit_power_curve(pts)
            fit = None if fit0 is None else (fit0[0], fit0[1], fit0[2], 0.0) + fit0[3:]
        if fit is None:
            return {"option": "mc", "c": c, "phi": phi}, gamma, tcode, [
                f"material '{name}' uses Slide2's Shear/Normal function "
                f"'{fname}', which is not in the file with enough points to fit. It "
                f"was imported as Mohr-Coulomb with c = {c:g}, phi = {phi:g}, which is "
                f"NOT the same strength; check it before solving"], False
        a, b, cc, dd, rms, worst, at, tau_at = fit
        lo, hi = min(s for s, _ in pts), max(s for s, _ in pts)
        return ({"option": "pow", "c": 0.0, "phi": 0.0, "pow_a": a, "pow_b": b,
                 "pow_c": cc, "pow_d": dd}, gamma, tcode, [
            f"material '{name}' uses Slide2's Shear/Normal function '{fname}', a table "
            f"of {len(pts)} points from a normal stress of {lo:g} to {hi:g}. XSLOPE has "
            f"no tabulated strength, so it was imported as the power curve (option pow) "
            f"fitted to those points by least squares: tau = {a:.5g} x (sigma + "
            f"{dd:.5g})^{b:.5g} + {cc:.5g}, over the points at zero or positive normal "
            f"stress. The fit differs from the table by {rms:.3g} root mean square and "
            f"by {worst:.3g} at most, at a normal stress of {at:g}, where the table "
            f"gives {tau_at:.4g}. Check the curve against the function, especially at "
            f"low normal stress and beyond the table's last point"], False)
    if tcode == _MC_TYPE:
        fields = {"option": "mc", "c": c, "phi": phi}
        if "mat_tensile" not in props:
            return fields, gamma, tcode, [], False
        # Slide2's Tensile Strength option: the key is written only when the box is
        # checked, with the strength as its value (0 by default). It is XSLOPE's t_cut,
        # which the FEM applies as a tensile cap and the limit equilibrium applies with
        # the tension cutoff on (xslope.tension_cutoff), which the import turns on for
        # the model. Slide2's limit equilibrium (Tutorial 29, "Tensile Strength
        # Option") adjusts a slice whose base would carry more tension than the cap so
        # its effective normal stress is zero, which forms a tension crack on its own:
        # the tutorial's slope drops from 1.9 to 0.73, the same as a dry tension crack
        # drawn by hand. XSLOPE's cutoff removes those slices, which ends the surface
        # at a vertical dry crack, and its Spencer search on the tutorial gives 0.740.
        t = _fnum(props.get("mat_tensile"), 0.0)
        fields["t_cut"] = t
        return fields, gamma, tcode, [
            f"material '{name}' has Slide2's tensile strength option on, with a tensile "
            f"strength of {t:g}. It was imported as t_cut = {t:g}, and the model's "
            f"tension cutoff (main {main_sheet_cell('tension_cutoff')}) was turned on, "
            f"so the limit equilibrium methods crack a slice base in this material "
            f"where it is in more tension than that and end the slip surface at a "
            f"vertical dry crack, as Slide2's option forms a tension crack. The finite "
            f"element analysis applies t_cut as a tensile cap."], False
    if tcode == _UNDRAINED_TYPE:
        ctype = int(_fnum(props.get("ctype", 0)))
        # aniso_surface is a per-scenario flag; -1 means no anisotropic surface.
        extra = sorted(k for k in set(props) - _UNDRAINED_KEYS
                       if not (k == "aniso_surface" and _fnum(props[k]) == -1))
        notes = [f"material '{name}' also sets Slide2 key(s) {', '.join(extra)}, which "
                 f"XSLOPE does not read. Check whether they change its strength."
                 ] if extra else []
        if ctype == _UNDRAINED_CONSTANT:
            return {"option": "mc", "c": c, "phi": 0.0}, gamma, tcode, [
                f"material '{name}' is Slide2's undrained (phi = 0) material — imported "
                f"as Mohr-Coulomb with c = Su = {c:g} and phi = 0"] + notes, False
        if ctype == _UNDRAINED_FROM_TOP:
            rate = _fnum(props.get("dc", 0.0))
            return ({"option": "cp", "c": c, "phi": 0.0, "cp": rate}, gamma, tcode,
                    notes, True)
        return {"option": "mc", "c": c, "phi": 0.0}, gamma, tcode, [
            f"material '{name}' is Slide2's undrained material with cohesion type "
            f"{ctype}, which XSLOPE does not read from the file. It was imported with a "
            f"constant c = {c:g} and phi = 0. Check it before solving."] + notes, False
    label = _TYPE_NAMES.get(tcode, f"strength type {tcode}")
    offer = _TYPE_XSLOPE.get(tcode, "XSLOPE does not read this strength type")
    return {"option": "mc", "c": c, "phi": phi}, gamma, tcode, [
        f"material '{name}' uses Slide2's {label} model. {offer}. It was imported as "
        f"Mohr-Coulomb with c = {c:g}, phi = {phi:g}, which is NOT the same strength; "
        f"check it before solving"], False


def _support_row(p1, p2, label, kind, direction, appl, t_max, spacing, lp1=0.0,
                 lp2=0.0, tend1=0.0, tend2=0.0, adhesion=float("nan"),
                 delta=float("nan")):
    """One ``reinforcement_lines`` entry, capacities per unit width (the loader's
    form: the writer multiplies them back by ``spacing``)."""
    sp = spacing if spacing and spacing > 0 else 1.0
    return {"x1": p1[0], "y1": p1[1], "x2": p2[0], "y2": p2[1],
            "t_max": t_max / sp, "t_res": float("nan"), "lp1": lp1, "lp2": lp2,
            "E": float("nan"), "area": float("nan"), "label": label, "type": kind,
            "dir": direction, "appl": appl, "tend1": tend1 / sp, "tend2": tend2 / sp,
            "spacing": sp, "adhesion": adhesion, "delta": delta}


def _supports(d, sections, ground_surface, support_names, has_loads):
    """``(reinforcement_lines, pile_lines, notes)`` from a scenario's supports.

    Slide2's support force diagram is the smallest, at each point, of the support's
    failure modes; XSLOPE's capacity envelope is the smallest of Tmax and what each end
    develops (Tend plus bond over Lp, or the overburden law from Adhesion and Delta).
    Each type maps term for term:

    * End anchored (1): the tensile capacity, held from end to end: Tmax = cap,
      Lp1 = Lp2 = 0, along the bar.
    * Grouted tieback (2): bonded over the last ``bl`` percent of its length, from its
      far end. Pullout is the bond strength ``bs`` times the bonded length behind the
      crossing, and stripping is the plate ``pc`` plus the bond in front of it, so in
      the free length the force is min(cap, pc, bs Lb) and in the bonded length
      min(cap, pc + bs (s - Lf), bs (L - s)). With pc at least min(cap, bs Lb), every
      tieback in the files, that is exactly Tmax = min(cap, bs Lb), Lp1 = 0 and
      Lp2 = Tmax / bs. A weaker plate caps Tmax at pc, which is exact in the free
      length and low in the bonded length, with a note.
    * Soil nail (3): bonded over its whole length. Pullout is ``bs`` times the length
      behind the crossing and stripping is the plate ``pc`` at the face plus ``bs``
      times the length in front of it, so the force is min(cap, pc + bs d1, bs d2),
      with d1 measured from the end at the face. That is exactly Tmax = cap,
      Lp1 = Lp2 = cap / bs and Tend = pc at the face end, as in Slide's verification
      problem 47.
    * Geosynthetic (4): the long-term strength ``ts`` per unit width, the connection
      strength at the slope face, and pullout from the overburden on both faces,
      2 (a + sigma'_v tan(phi)) times the coverage, which is XSLOPE's Adhesion and
      Delta with the coverage folded in.
    * RSPile pile (7): an XSLOPE pile at the same place and spacing. Its resistance is
      in the separate RSPile model, so H is left for the user, with a note.

    Capacities are per support, with Slide2's out-of-plane spacing ``sp`` as the
    reinforce sheet's Spacing.
    """
    anchors = _parse_anchors(sections.get("anchors", []))
    if not anchors:
        return [], [], []
    types = d.get("anchor_types", {}) or {}
    shared = d.get("shared_sections", {}) or {}
    pullout = _parse_pullout_strengths(sections.get("pullout strengths", [])
                                       or shared.get("pullout strengths", []))
    rows, piles, notes = [], [], []
    groups = {}
    for a in anchors:
        groups.setdefault(a["material"], []).append(a)

    def end_nearest_ground(a):
        """True when end 1 is the end at the ground surface (the face)."""
        if ground_surface is None or ground_surface.is_empty:
            return True
        return (ground_surface.distance(Point(*a["p1"]))
                <= ground_surface.distance(Point(*a["p2"])))

    for mat, items in groups.items():
        t = types.get(mat)
        label = support_names.get(mat, mat)
        n = len(items)
        if t is None:
            notes.append(f"{n} support(s) of type '{mat}' were NOT imported: the file "
                         f"does not define that support type. Without them XSLOPE's "
                         f"factor of safety will be lower than Slide2's")
            continue
        code = int(_fnum(t.get("type"), -1))
        kind = _SUPPORT_NAMES.get(code, f"type {code}")
        fa = int(_fnum(t.get("fa"), _FA_ACTIVE))
        appl = "passive" if fa == _FA_PASSIVE else "active"
        extra = []
        if fa not in (_FA_ACTIVE, _FA_PASSIVE):
            extra.append(f"its force application code {fa} is not one this import "
                         f"reads, so it was imported Active")
        if int(_fnum(t.get("factor_flag"), 0)):
            extra.append("Slide2 applies design factors to its capacities, which "
                         "XSLOPE does not")
        sp = _fnum(t.get("sp"), 1.0) or 1.0

        if code == _SUP_END_ANCHORED:
            cap = _fnum(t.get("cap"), 0.0)
            for a in items:
                rows.append(_support_row(a["p1"], a["p2"], label, "anchor", "axial",
                                         appl, cap, sp))
            notes.append(
                f"{n} end anchored support(s) '{label}' imported on the reinforce sheet "
                f"as Type anchor: Tmax = {cap:g} per support at a spacing of {sp:g}, "
                f"held from end to end (Lp1 = Lp2 = 0), {appl}, along the bar"
                + ("; " + "; ".join(extra) if extra else ""))
            continue

        if code == _SUP_TIEBACK:
            cap, bs = _fnum(t.get("cap"), 0.0), _fnum(t.get("bs"), 0.0)
            pc = _fnum(t.get("pc"), cap)
            bt, bl = int(_fnum(t.get("bt"), -1)), _fnum(t.get("bl"), 0.0)
            if bt != _BOND_PERCENT or bs <= 0:
                why = (f"its bonded length is given as Slide2 type {bt}, which this "
                       f"import does not read" if bt != _BOND_PERCENT else
                       "it has no bond strength, so Slide2 gives it no pullout capacity")
                notes.append(
                    f"{n} grouted tieback(s) '{label}' were NOT imported: {why}. "
                    f"Enter them on the reinforce sheet; without them XSLOPE's factor "
                    f"of safety will be lower than Slide2's")
                continue
            plate_low = []
            for a in items:
                L = math.dist(a["p1"], a["p2"])
                lb = bl / 100.0 * L
                t_max = min(cap, bs * lb)
                if pc < t_max:
                    plate_low.append(a)
                    t_max = pc
                rows.append(_support_row(a["p1"], a["p2"], label, "tieback", "axial",
                                         appl, t_max, sp, lp1=0.0, lp2=t_max / bs))
            if int(_fnum(t.get("shear_cap_flag"), 0)) or int(_fnum(t.get("comp_cap_flag"), 0)):
                extra.append("Slide2 also gives it a shear or compressive capacity, "
                             "which was not imported, so XSLOPE's factor of safety is "
                             "lower there")
            if int(_fnum(t.get("bst"), 0)):
                extra.append(f"its bond strength type ({int(_fnum(t.get('bst')))}) was "
                             f"read as a constant bond strength of {bs:g}")
            if plate_low:
                extra.append(
                    f"the plate capacity {pc:g} is below what the bond can develop, so "
                    f"Tmax is the plate capacity: exact in the free length, and below "
                    f"Slide2's force in the bonded length, where Slide2 adds the bond "
                    f"in front of the crossing to the plate")
            notes.append(
                f"{n} grouted tieback(s) '{label}' imported on the reinforce sheet as "
                f"Type tieback, {appl}, along the bar, at a spacing of {sp:g}: tensile "
                f"capacity {cap:g}, plate {pc:g}, bond strength {bs:g} per unit length "
                f"over the last {bl:g}% of each tieback. Tmax is the smaller of the "
                f"tensile capacity and the bond over the bonded length, the head end is "
                f"fully anchored (Lp1 = 0), and Lp2 = Tmax / bond strength from the far "
                f"end, which is Slide2's force diagram"
                + ("; " + "; ".join(extra) if extra else ""))
            continue

        if code == _SUP_SOIL_NAIL:
            cap, bs = _fnum(t.get("cap"), 0.0), _fnum(t.get("bs"), 0.0)
            pc = _fnum(t.get("pc"), cap)
            if bs <= 0:
                notes.append(
                    f"{n} soil nail(s) '{label}' were NOT imported: it has no bond "
                    f"strength, so Slide2 gives it no pullout capacity. Enter them on "
                    f"the reinforce sheet; without them XSLOPE's factor of safety will "
                    f"be lower than Slide2's")
                continue
            fo = int(_fnum(t.get("fo_flag"), _FO_PARALLEL))
            direction = "axial" if fo == _FO_PARALLEL else "tangent"
            if fo != _FO_PARALLEL:
                extra.append(f"Slide2's force orientation is code {fo}, not Parallel to "
                             f"Reinforcement; it was given XSLOPE's tangent direction, "
                             f"so check its Dir")
            if int(_fnum(t.get("shear_cap_flag"), 0)) or int(_fnum(t.get("comp_cap_flag"), 0)):
                extra.append("Slide2 also gives it a shear or compressive capacity, "
                             "which was not imported, so XSLOPE's factor of safety is "
                             "lower there")
            if int(_fnum(t.get("bst"), 0)):
                extra.append(f"its bond strength type ({int(_fnum(t.get('bst')))}) was "
                             f"read as a constant bond strength of {bs:g}")
            lp = cap / bs
            for a in items:
                face1 = end_nearest_ground(a)
                rows.append(_support_row(a["p1"], a["p2"], label, "nail", direction,
                                         appl, cap, sp, lp1=lp, lp2=lp,
                                         tend1=pc if face1 else 0.0,
                                         tend2=0.0 if face1 else pc))
            notes.append(
                f"{n} soil nail(s) '{label}' imported on the reinforce sheet as Type "
                f"nail, {appl}, "
                f"{'along the bar' if direction == 'axial' else 'tangent to the slip surface'}"
                f", at a spacing of {sp:g}: Tmax = the tensile capacity {cap:g}, Tend = "
                f"the plate capacity {pc:g} at the end at the slope face, and Lp1 = Lp2 "
                f"= {lp:.4g}, the length over which the bond strength {bs:g} per unit "
                f"length develops Tmax, which is Slide2's force diagram"
                + ("; " + "; ".join(extra) if extra else ""))
            continue

        if code == _SUP_GEOSYNTHETIC:
            ts = _fnum(t.get("ts"), 0.0)
            fo = int(_fnum(t.get("fo_flag"), _FO_PARALLEL))
            anch = int(_fnum(t.get("anch"), -1))
            conn = _fnum(t.get("conn_strength"), 0.0)
            cov = _fnum(t.get("cov_perc"), 100.0) / 100.0
            adh, fric = _fnum(t.get("po_adh"), 0.0), _fnum(t.get("po_fric"), 0.0)
            adhesion = cov * adh
            delta = math.degrees(math.atan(cov * math.tan(math.radians(fric))))
            direction = "axial" if fo == _FO_PARALLEL else "tangent"
            if fo != _FO_PARALLEL:
                extra.append(f"Slide2's force orientation is code {fo}, not Parallel to "
                             f"Reinforcement; it was given XSLOPE's tangent direction, "
                             f"so check its Dir")
            if anch != _ANCH_SLOPE_FACE:
                extra.append(f"Slide2's anchorage is code {anch}, not Slope Face; it "
                             f"was imported with no connection at either end, so check "
                             f"its Tend")
            if int(_fnum(t.get("conn_strength_depth_dep"), 0)):
                extra.append(f"Slide2 varies its connection strength with depth; the "
                             f"constant {conn:g} was used")
            if int(_fnum(t.get("ss_mod"), 1)) != 1:
                extra.append("Slide2's pullout strength model is not the linear "
                             "(adhesion and friction) one; the linear one was used")
            mdep = {s: v for s, v in (pullout.get(mat) or {}).items()
                    if abs(v[0] - adh) > 1e-9 or abs(v[1] - fric) > 1e-9}
            if mdep:
                extra.append(
                    "Slide2 gives it a different pullout strength in material(s) "
                    + ", ".join(f"{s} (adhesion {v[0]:g}, friction {v[1]:g})"
                                for s, v in sorted(mdep.items()))
                    + ", which XSLOPE cannot vary along a layer; the default was used")
            if int(_fnum(t.get("gg_ue"), 0)) and has_loads:
                extra.append("Slide2 adds the external loads to the overburden for its "
                             "pullout, and XSLOPE's overburden is the soil's weight "
                             "only, so its pullout is lower under a load")
            for a in items:
                face1 = end_nearest_ground(a)
                tend = conn if anch == _ANCH_SLOPE_FACE else 0.0
                rows.append(_support_row(a["p1"], a["p2"], label, "geosynthetic",
                                         direction, appl, ts, 1.0,
                                         lp1=float("nan"), lp2=float("nan"),
                                         tend1=tend if face1 else 0.0,
                                         tend2=0.0 if face1 else tend,
                                         adhesion=adhesion, delta=delta))
            notes.append(
                f"{n} geosynthetic layer(s) '{label}' imported on the reinforce sheet "
                f"as Type geosynthetic, {appl}, {'along the layer (Dir axial)' if direction == 'axial' else 'tangent to the slip surface'}: "
                f"Tmax = the long-term strength {ts:g} per unit width, Tend = the "
                f"connection strength {conn if anch == _ANCH_SLOPE_FACE else 0.0:g} "
                f"at the end at the slope face, and pullout from the overburden with "
                f"Adhesion = {adhesion:g} and Delta = {delta:.4g} (Slide2's adhesion "
                f"{adh:g} and friction angle {fric:g} at {cov * 100:g}% coverage)"
                + ("; " + "; ".join(extra) if extra else ""))
            continue

        if code == _SUP_RSPILE:
            from .slice import pile_force_angle
            rspile = re.split(r"[/\\]", str(t.get("rspile_filename", "")))[-1]
            for a in items:
                (x1, y1), (x2, y2) = a["p1"], a["p2"]
                piles.append({
                    "x1": x1, "y1": y1, "x2": x2, "y2": y2, "H": None,
                    "theta_p": pile_force_angle(x1, y1, x2, y2), "D_pile": None,
                    "S": sp, "E": None, "I": None, "area": None, "V_cap": None,
                    "M_cap": None, "head_fixity": "free", "tip_fixity": "free",
                    "appl": appl, "label": label})
            notes.append(
                f"{n} RSPile pile(s) '{label}' imported on the piles sheet "
                f"APPROXIMATELY: their position, the spacing {sp:g} and the {appl} "
                f"force application come across, but Slide2 takes each pile's "
                f"resistance from a separate RSPile model"
                + (f" ('{rspile}')" if rspile else "") +
                ", which this file does not hold. H, the force each pile row exerts per "
                f"unit width, is left blank: enter it (or the pile diameter, to have "
                f"XSLOPE compute it by Ito and Matsui's method) before solving. Until "
                f"then the model checks stop a limit equilibrium run"
                + ("; " + "; ".join(extra) if extra else ""))
            continue

        notes.append(
            f"{n} Slide2 {kind} support(s) '{label}' were NOT imported: this import "
            f"does not read that support type. XSLOPE's reinforce sheet holds soil "
            f"nails, tiebacks, geosynthetics and end-anchored bars, and its piles sheet "
            f"piles and micro-piles; enter them there. Without them XSLOPE's factor of "
            f"safety will be lower than Slide2's")
    return rows, piles, notes


def _distributed_loads(sections, ground_surface):
    """``(blocks, directions, notes)`` for a scenario's distributed loads.

    Each Slide2 distributed load runs along the boundary between two points with a
    magnitude at each, in a group that sets its orientation and distribution. A
    constant load normal to the boundary or vertical is a dloads block with the same
    Direction, following the ground surface between the two points.
    """
    forces = _parse_forces(sections.get("forces", []))
    if not forces:
        return [], [], []
    groups = _parse_dist_load_groups(sections.get("dist load group", []))
    blocks, dirs, notes, skipped, excess = [], [], [], [], 0
    gs = ground_surface
    size = 1.0
    if gs is not None and not gs.is_empty:
        xs = [c[0] for c in gs.coords]
        ys = [c[1] for c in gs.coords]
        size = max(max(xs) - min(xs), max(ys) - min(ys), 1.0)
    tol = 1e-6 * size
    for k, f in enumerate(forces):
        ftype = int(_fnum(f.get("type"), -1))
        if ftype != _FORCE_DISTRIBUTED:
            skipped.append(f"load {k + 1} (Slide2 load type {ftype})")
            continue
        g = next((g for g in groups if g["begin"] <= k <= g["end"]), None)
        orient = g.get("orient") if g else None
        if g is None or orient not in _LOAD_ORIENT or g.get("flip") or \
                g.get("dist") != _LOAD_CONSTANT:
            why = ("no orientation in the file" if g is None else
                   "pulling away from the boundary" if g.get("flip") else
                   f"orientation code {orient}" if orient not in _LOAD_ORIENT else
                   f"distribution code {g.get('dist')}, not constant")
            skipped.append(f"load {k + 1} ({why})")
            continue
        try:
            p1 = (float(f["x1"]), float(f["y1"]))
            p2 = (float(f["x2"]), float(f["y2"]))
        except (KeyError, ValueError):
            skipped.append(f"load {k + 1} (no end points)")
            continue
        q1, q2 = _fnum(f.get("load"), 0.0), _fnum(f.get("load2"), _fnum(f.get("load"), 0.0))
        if gs is None or gs.is_empty or gs.distance(Point(p1)) > tol or \
                gs.distance(Point(p2)) > tol:
            skipped.append(f"load {k + 1} (not on the ground surface)")
            continue
        s1, s2 = gs.project(Point(p1)), gs.project(Point(p2))
        if s1 > s2:
            s1, s2, q1, q2 = s2, s1, q2, q1
        pts = [(s1, gs.interpolate(s1))]
        for c in gs.coords:
            sc = gs.project(Point(c))
            if s1 + tol < sc < s2 - tol:
                pts.append((sc, Point(c)))
        pts.append((s2, gs.interpolate(s2)))
        span = (s2 - s1) or 1.0
        block = [{"X": float(pt.x), "Y": float(pt.y),
                  "Normal": q1 + (q2 - q1) * (s - s1) / span} for s, pt in pts]
        if block[0]["X"] > block[-1]["X"]:
            block.reverse()
        blocks.append(block)
        dirs.append(_LOAD_ORIENT[orient])
        if int(_fnum(f.get("stage2"), 0)):
            excess += 1
    if blocks:
        desc = ", ".join(
            f"{b[0]['Normal']:g}" + (f" to {b[-1]['Normal']:g}"
                                     if abs(b[-1]['Normal'] - b[0]['Normal']) > 1e-12 else "")
            + f" {dr} from x = {b[0]['X']:g} to {b[-1]['X']:g}"
            for b, dr in zip(blocks, dirs))
        notes.append(
            f"{len(blocks)} Slide2 distributed load(s) imported on the dloads sheet "
            f"with the same Direction: {desc}"
            + (f". {excess} of them Slide2 marks as causing excess pore pressure under "
               f"materials with a B-bar, which XSLOPE does not model; the load itself "
               f"is applied" if excess else ""))
    if skipped:
        notes.append(
            f"{len(skipped)} Slide2 load(s) were NOT imported: " + "; ".join(skipped)
            + ". Add them on the dloads or lloads sheet; the factor of safety will "
              "differ")
    return blocks, dirs, notes


def _r_to_kc1(c_r, phi_r, phi):
    """The Kc = 1 envelope (d, psi) of a total stress R envelope drawn tangent to the
    circles, Duncan, Wright and Brandon (2014) Eqs. 9.6 and 9.7."""
    sr, cr = math.sin(math.radians(phi_r)), math.cos(math.radians(phi_r))
    cp = math.cos(math.radians(phi))
    d = c_r * cr * cp / (1.0 - sr)
    psi = math.degrees(math.atan(sr * cp / (1.0 - sr)))
    return d, psi


def _ordered_line(ids, verts):
    """A polyline from vertex ids, left to right."""
    pts = [verts[i] for i in ids if i in verts]
    if len(pts) >= 2 and pts[0][0] > pts[-1][0]:
        pts.reverse()
    return pts


def _rapid_drawdown(md, sections, verts, materials):
    """``(piezo_line2, notes)`` for a Slide2 rapid drawdown scenario, setting d and psi
    on the materials Slide2 treats as undrained.

    Duncan, Wright and Wong's method is XSLOPE's rapid drawdown analysis: line 1 is the
    water table (the full pool), line 2 the drawdown line, and each undrained
    material's R envelope becomes its Kc = 1 envelope (d, psi). Lowe and Karafiath's
    method and the Corps method take the same inputs, so they import the same way,
    with a note on what XSLOPE runs instead. The B-bar method has none of them.
    """
    if str(md.get("advanced_options_type", "0")) != _ADV_RAPID:
        return [], []
    method = int(_fnum(md.get("advanced_options_rdd_method"), _RDD_DWW))
    mname = _RDD_NAMES.get(method, f"code {method}")
    dd_ids = []
    for ln in sections.get("drawdown line", []):
        m = re.search(r"vertices:\s*\[([^\]]*)\]", ln)
        if m:
            dd_ids = [int(x) for x in m.group(1).split(",") if x.strip()]
    line2 = _ordered_line(dd_ids, verts)
    wet = [m for m in materials if m["u"] == "piezo"]
    if method not in (_RDD_DWW, _RDD_LK, _RDD_CORPS) or len(line2) < 2 or not wet:
        why = ("which uses B-bar coefficients XSLOPE does not have"
               if method == _RDD_BBAR else
               "and the scenario has no drawdown line" if len(line2) < 2 else
               "and no material reads the water table" if not wet else
               "which this import does not read")
        return [], [
            f"this scenario is a Slide2 rapid drawdown analysis ({mname} method, "
            f"{why}). It was NOT imported as one: the model came across with its "
            f"full-pool water table only, so XSLOPE solves the full-pool case, and its "
            f"factor of safety will be higher than Slide2's, usually much higher. "
            f"XSLOPE's rapid drawdown analysis is the Duncan, Wright and Wong "
            f"three-stage method; set it up with the drawdown level as piezo line 2 "
            f"and the undrained strength envelope (d, psi) on the mat sheet"]

    notes, undrained, skipped = [], [], []
    for mat in materials:
        props = mat["_props"]
        if not int(_fnum(props.get("rd_undrained"), 0)):
            continue
        rd_type = int(_fnum(props.get("rd_type"), _RD_R_ENVELOPE))
        c_r, phi_r = _fnum(props.get("rd_cr"), 0.0), _fnum(props.get("rd_phir"), 0.0)
        if mat["option"] != "mc":
            skipped.append(f"'{mat['name']}' (its strength is not Mohr-Coulomb, and "
                           f"XSLOPE reads d and psi on Mohr-Coulomb materials only)")
        elif rd_type != _RD_R_ENVELOPE:
            skipped.append(f"'{mat['name']}' (its undrained envelope is Slide2 type "
                           f"{rd_type}, which this import does not read)")
        elif c_r <= 0 and phi_r <= 0:
            skipped.append(f"'{mat['name']}' (its R envelope is zero)")
        else:
            d, psi = _r_to_kc1(c_r, phi_r, mat["phi"])
            mat["d"], mat["psi"] = d, psi
            undrained.append(f"'{mat['name']}' (c_R = {c_r:g}, phi_R = {phi_r:g}, "
                             f"phi' = {mat['phi']:g}: d = {d:.4g}, psi = {psi:.4g})")
    lead = (f"this scenario is a Slide2 rapid drawdown analysis ({mname} method). It was "
            f"imported as XSLOPE's rapid drawdown analysis, the Duncan, Wright and Wong "
            f"three-stage method: piezo line 1 is the full-pool water table and piezo "
            f"line 2 the drawdown line. ")
    if undrained:
        lead += ("The undrained materials' total stress R envelopes became their "
                 "Kc = 1 envelopes on the mat sheet by Duncan, Wright and Brandon's "
                 "Eqs. 9.6 and 9.7, as Slide2 converts them: "
                 + "; ".join(undrained) + ". ")
    else:
        lead += ("No material carries an undrained envelope XSLOPE can read, so no "
                 "material takes an undrained strength; ")
    lead += ("Run it with Rapid drawdown ticked in Run LEM: an ordinary run solves "
             "the full pool")
    notes.append(lead)
    if skipped:
        notes.append(
            "Slide2 treats " + ", ".join(skipped) + " as undrained in the drawdown, "
            "and the import gave it no d and psi, so XSLOPE keeps its drained strength "
            "in every stage. Its factor of safety will be higher than Slide2's where "
            "the slip surface crosses it")
    if method == _RDD_LK:
        notes.append(
            "Slide2's Lowe and Karafiath method is the first two stages of Duncan, "
            "Wright and Wong's; XSLOPE runs all three, and the third stage only lowers "
            "the factor of safety, so XSLOPE's can be slightly lower than Slide2's")
    elif method == _RDD_CORPS:
        notes.append(
            "Slide2's Army Corps of Engineers method is a different two-stage "
            "procedure, which XSLOPE does not have. XSLOPE's three-stage analysis of "
            "the same inputs usually gives a higher factor of safety than the Corps "
            "method")
    if str(md.get("rdd_interpolation_method", "0")) == _RDD_VANDENBERGE:
        notes.append(
            "Slide2 is set to interpolate the undrained strength by VandenBerge and "
            "Wright's (2016) scheme; XSLOPE interpolates linearly on the consolidation "
            "stress ratio, as Duncan, Wright and Wong (1990) do, so the factors of "
            "safety can differ slightly")
    return line2, notes


def _transient_tables(sections, verts, md):
    """``[(stage name, time or None, line), ...]`` for the water tables a transient
    groundwater analysis stores, one per stage in stage order.

    Each record is ``stage: k valid: 1 vertices: [...]``; stage k (0-based) is the
    model description's Stage_number{k+1} at Stage_time{k+1} (Tutorial 19: five
    stages at 2, 4, 6, 10 and 50 days). Read where the file carries no groundwater
    solver deck to set the seepage up from."""
    out = []
    for ln in sections.get("transient water tables", []):
        kv = _kv(ln)
        m = re.search(r"vertices:\s*\[([^\]]*)\]", ln)
        if not m or not int(_fnum(kv.get("valid"), 1)):
            continue
        k = int(_fnum(kv.get("stage"), len(out)))
        line = _ordered_line([int(x) for x in m.group(1).split(",") if x.strip()], verts)
        if len(line) < 2:
            continue
        t = md.get(f"Stage_time{k + 1}")
        out.append((md.get(f"Stage_number{k + 1}", f"stage {k + 1}"),
                    _fnum(t) if t not in (None, "") else None, line))
    return out


def _weak_layer_zones(sections, verts, polygons, mat_index, display):
    """``(polygons, notes)`` with each Slide2 weak layer carved in as a thin zone.

    A Slide2 weak layer is a polyline with its own material and no thickness. XSLOPE
    has no zero-thickness layer, so each one becomes a strip of the weak material
    hanging below the line, ``t`` thick (1% of the model's height, to two significant
    figures), cut out of the zones it crosses and clipped to the model. A zone the
    strip passes through is split around it, and a zone left with a hole is cut
    vertically through the hole, since an XSLOPE zone has none.
    """
    layers = []
    for ln in sections.get("weak layers", []):
        m = re.search(r"vertices:\s*\[([^\]]*)\]", ln)
        mm = re.search(r"\bmat:\s*(\S+)", ln)
        if not (m and mm):
            continue
        ids = [int(x) for x in m.group(1).split(",") if x.strip()]
        sup = re.search(r"\bsuppress:\s*(\d+)", ln)
        layers.append((ids, mm.group(1), bool(sup and int(sup.group(1)))))
    if not layers:
        return polygons, []
    domain = unary_union([p["polygon"] for p in polygons])
    ymin, ymax = domain.bounds[1], domain.bounds[3]
    h = (ymax - ymin) * 0.01
    t = float(f"{h:.2g}") if h > 0 else 0.0
    notes, carved, suppressed = [], [], []
    for ids, soil, sup in layers:
        name = display.get(soil, soil)
        if sup:
            suppressed.append(name)
            continue
        pts = [verts[i] for i in ids if i in verts]
        if len(pts) < 2 or soil not in mat_index or t <= 0:
            continue
        ring = pts + [(x, y - t) for x, y in reversed(pts)]
        strip = Polygon(ring).buffer(0).intersection(domain)
        if strip.is_empty or strip.area <= 0:
            continue
        new = []
        for p in polygons:
            rest = p["polygon"].difference(strip)
            for g in getattr(rest, "geoms", [rest]):
                if g.geom_type == "Polygon" and g.area > 1e-9 * domain.area:
                    new.append({**p, "polygon": g})
        for g in getattr(strip, "geoms", [strip]):
            if g.geom_type == "Polygon" and g.area > 1e-9 * domain.area:
                new.append({"polygon": g, "mat_id": mat_index[soil]})
        polygons = new
        carved.append(name)
    out = []
    for p in polygons:
        parts = [p["polygon"]]
        while any(q.interiors for q in parts):
            nxt = []
            for q in parts:
                if not q.interiors:
                    nxt.append(q)
                    continue
                xc = Polygon(q.interiors[0]).representative_point().x
                cut = LineString([(xc, q.bounds[1] - 1.0), (xc, q.bounds[3] + 1.0)])
                nxt.extend(g for g in split(q, cut).geoms if g.area > 0)
            parts = nxt
        for q in parts:
            out.append({**p, "polygon": Polygon(q.exterior.coords)})
    if carved:
        notes.append(
            f"{len(carved)} Slide2 weak layer(s) of material(s) "
            f"{', '.join(repr(n) for n in sorted(set(carved)))} imported "
            f"APPROXIMATELY: Slide2's weak layer is a line with no thickness, and XSLOPE "
            f"has none, so each became a zone of the weak material {t:g} thick hanging "
            f"below the line, cut out of the zones it crosses. A circular search "
            f"crosses it like any other thin zone, and a non-circular search can follow "
            f"it (Studio's Generate non-circular surface seeds one along the weakest "
            f"zone); Slide2's search snaps its surfaces onto the line. The factor of "
            f"safety can differ from Slide2's in either direction, and it depends on "
            f"the thickness: a thicker zone holds more of a non-circular surface and "
            f"lowers it")
    if suppressed:
        notes.append(f"weak layer(s) of {', '.join(repr(n) for n in suppressed)} are "
                     f"suppressed in Slide2 and were not imported")
    return out, notes


def _random_variables(sections, materials):
    """Notes, after setting the mat sheet's standard deviations from Slide2's Normal
    random variables (cohesion, friction angle, unit weight)."""
    rows = []
    for ln in sections.get("material random vars", []):
        f = [x.strip() for x in ln.split(",")]
        if len(f) >= 7:
            try:
                rows.append((int(f[0]), int(f[1]), int(f[2]), float(f[3]),
                             float(f[4]), float(f[5]), float(f[6])))
            except ValueError:
                continue
    by_soil = {m["_soil"]: m for m in materials}
    done, other, mismatch = [], [], []
    for mi, prop, dist, sd, rmin, rmax, mean in rows:
        mat = by_soil.get(f"soil{mi + 1}")
        if mat is None:
            continue
        spec = _RV_PROPERTY.get(prop)
        if spec is None or dist != _RV_NORMAL:
            what = spec[1] if spec else _RV_OTHER.get(prop, f"property code {prop}")
            other.append(f"'{mat['name']}' {what}"
                         + (f" (distribution code {dist}, not Normal)"
                            if dist != _RV_NORMAL else ""))
            continue
        if sd <= 0:
            continue
        key, label, field = spec
        value = _fnum(mat.get(field), float("nan"))
        if mat.get("option") not in ("mc", "cp", "ratio") or not (
                abs(value - mean) <= 1e-9 * max(1.0, abs(mean))):
            mismatch.append(f"'{mat['name']}' {label} (mean {mean:g})")
            continue
        mat[key] = sd
        trunc = rmin < 3 * sd or rmax < 3 * sd
        done.append(f"'{mat['name']}' {label} {mean:g} +/- {sd:g}"
                    + (f" (Slide2 truncates it at -{rmin:g}/+{rmax:g})" if trunc else ""))
    notes = []
    if done:
        notes.append(
            f"{len(done)} Slide2 Normal random variable(s) imported as standard "
            f"deviations in the mat sheet's sigma columns, for XSLOPE's reliability "
            f"analyses: " + "; ".join(done) + ". XSLOPE samples a Normal variable "
            "without Slide2's relative minimum and maximum")
    if other:
        notes.append(
            "Slide2 random variable(s) " + "; ".join(other) + " were NOT imported: "
            "XSLOPE's sigma columns hold the standard deviations of Normal variables, "
            "for cohesion, friction angle and unit weight (and c/p, d and psi)")
    if mismatch:
        notes.append(
            "Slide2 random variable(s) " + "; ".join(mismatch) + " were NOT imported: "
            "the material did not come across with that property as Slide2's mean")
    return notes


def _lem_method(methods_val):
    """``(lem_method, note)`` from Slide2's methods bitmask: one XSLOPE method when
    Slide2 runs one that XSLOPE has, 'all' when it runs several, None for none."""
    have = [(bit, name, _METHOD_XSLOPE[bit]) for bit, name in _METHOD_BITS
            if methods_val & bit and _METHOD_XSLOPE.get(bit)]
    if not have:
        return None, None
    if len(have) == 1:
        bit, name, x = have[0]
        extra = (" (XSLOPE's janbu reports the simplified value as FS_base beside its "
                 "corrected FS)" if x == "janbu" else "")
        return x, (f"the main sheet's LEM method is set to {x}{extra}, so Studio's Run "
                   f"LEM opens on it")
    return "all", (f"the main sheet's LEM method is set to all "
                   f"({', '.join(x for _, _, x in have)}). Studio's Run LEM solves one "
                   f"method at a time and opens on its own default for 'all', so pick "
                   f"the method to compare")


def _search_window(md, sections):
    """``(search_window, notes)``: Slide2's slope limits and slip-center grid as the
    circles sheet's search window.

    Slide2's slope limits bound where a slip surface may meet the ground: one pair of
    x limits for both ends, or (with its second set of limits) one pair for each end.
    The end on the toe side is XSLOPE's exit, the crest side its entry; Slide2's
    failure direction says which is which. A grid search's grid of slip centers is
    the center box. The window bounds XSLOPE's circular search only.
    """
    lim = _kv(" ".join(sections.get("slope limits", [])))
    xs = []
    for k in ("x1", "x2", "x3", "x4"):
        v = _fnum(lim.get(k), float("nan"))
        if v == v and abs(v) < 1e300:
            xs.append(v)
    sw, notes = {}, []
    right_to_left = md.get("direction", "right to left").strip().lower() == "right to left"
    desc = []
    if len(xs) == 2:
        lo, hi = min(xs), max(xs)
        sw.update(entry_x_min=lo, entry_x_max=hi, exit_x_min=lo, exit_x_max=hi)
        desc.append(f"both ends of a surface between x = {lo:g} and {hi:g} (Slide2's "
                    f"slope limits)")
    elif len(xs) == 4:
        left = (min(xs[0], xs[1]), max(xs[0], xs[1]))
        right = (min(xs[2], xs[3]), max(xs[2], xs[3]))
        toe, crest = (left, right) if right_to_left else (right, left)
        sw.update(entry_x_min=crest[0], entry_x_max=crest[1],
                  exit_x_min=toe[0], exit_x_max=toe[1])
        desc.append(f"entry between x = {crest[0]:g} and {crest[1]:g} and exit between "
                    f"x = {toe[0]:g} and {toe[1]:g} (Slide2's two sets of slope limits)")
    circular = int(_fnum(md.get("mode"), _MODE_CIRCULAR)) == _MODE_CIRCULAR
    csearch = int(_fnum(md.get("circularsearch"), -1))
    if circular and csearch == _CIRC_GRID:
        g = None
        for ln in sections.get("grids", []):
            kv = _kv(ln.split(":", 1)[1] if re.match(r"\s*\d+:", ln) else ln)
            try:
                g = tuple(float(kv[k]) for k in ("x1", "y1", "x2", "y2"))
                break
            except (KeyError, ValueError):
                continue
        if g:
            x1, x2 = sorted((g[0], g[2]))
            y1, y2 = sorted((g[1], g[3]))
            sw.update(center_box_x_min=x1, center_box_x_max=x2,
                      center_box_y_min=y1, center_box_y_max=y2)
            desc.append(f"centers in the box x = {x1:.4g} to {x2:.4g}, y = {y1:.4g} "
                        f"to {y2:.4g} (Slide2's grid of slip centers)")
    if desc:
        how = ("Slide2's " + _CIRC_SEARCH_NAMES.get(csearch, "circular search")
               if circular else "Slide2's non-circular search")
        notes.append(
            f"{how} does not come across, but its limits do, APPROXIMATELY, as the "
            f"circles sheet's search window: " + "; ".join(desc) + ". The window bounds "
            "XSLOPE's circular search, which refines its own grid rather than "
            "Slide2's; XSLOPE's non-circular search does not read it")
    return sw, notes


def slide2_style(d, scenario=None):
    """The material colors of one scenario, as an XSLOPE style sidecar.

    Slide2 gives every material a color in its ``material properties`` section, and it
    is how people recognize their own model. Returns ``{'materials': {'<mat_id>':
    {'color': '#rrggbb'}}}``, keyed the way :mod:`xslope.style` expects and in the
    order :func:`slide2_to_slope_data` numbers the materials, or ``{}`` when the file
    names no colors. Kept out of ``slide2_to_slope_data``: color is presentation, and
    ``slope_data`` is the model that gets written to the input file.
    """
    scen = _pick_scenario(d, scenario)
    shared = d.get("shared_sections", {}) or {}
    rgb = (_material_rgb(scen["sections"].get("material properties", []))
           or _material_rgb(shared.get("material properties", [])))
    colors = {}
    for i, soil in enumerate(_used_materials(scen)):
        k = _soil_num(soil) - 1
        if 0 <= k < len(rgb) and rgb[k]:
            colors[str(i)] = {"color": "#%02x%02x%02x" % rgb[k]}
    return {"materials": colors} if colors else {}


def _soil_num(name):
    m = re.search(r"(\d+)", name)
    return int(m.group(1)) if m else 0


def _used_materials(scen):
    """The Slide2 materials a scenario's zones and weak layers use, in Slide2's own
    order (soil1, soil2, ...): the order of the imported mat_id."""
    used = {mname for _, mname in scen["cells"]}
    for ln in scen["sections"].get("weak layers", []):
        m = re.search(r"\bmat:\s*(\S+)", ln)
        sup = re.search(r"\bsuppress:\s*(\d+)", ln)
        if m and re.search(r"vertices:", ln) and not (sup and int(sup.group(1))):
            used.add(m.group(1))
    return sorted(used, key=_soil_num)


# --------------------------------------------------------------------------------------
# Finite element groundwater: Slide2's own solver deck
# --------------------------------------------------------------------------------------

# Slide2's nodal boundary condition types, as its groundwater solver deck (the
# scenario's ``.slw``) writes them. "undefined" is the dialog's "Unknown (P=0 or
# Q=0)", the seepage face, which Slide2 puts on the slope surface by default; "elev
# head" is "Zero Pressure", a total head equal to the node's own elevation; "total
# head time" follows a time function, which RS2 calls "time total head". The bottom
# and sides default to zero nodal flow and write no condition.
_S2_SEEPAGE_FACE = "undefined"
_S2_ZERO_PRESSURE = "elev head"
_S2_HEAD_TIME = "total head time"
_S2_FACE_WORD = "Slide2's seepage face, 'Unknown (P=0 or Q=0)'"

# Slide2's conductivity models this import reads (a material's gw_mode), which are
# RS2's codes for the same models: 0, Simple, and 4, a user-defined table (Tutorial
# 18). The public tutorials use no other.
_S2_GW_READ = {"0": "0", "4": "4"}


def _slw_functions(lines, names):
    """``{id: {"name", "type", "elevcheck", "points"}}`` from the solver deck's ``User
    Boundary Conditions:`` block: ``id: 1 bctype: total_head elev_flag: 1``, ``nump:
    4``, then ``k time: t scale: value`` rows. ``names`` maps an id to the name the
    scenario gives the function."""
    out, cur = {}, None
    try:
        i = lines.index("User Boundary Conditions:")
    except ValueError:
        return out
    for ln in lines[i + 1:]:
        st = ln.strip()
        if not st:
            continue
        m = re.match(r"id:\s*(\d+)\s+bctype:\s*(\S+)(?:\s+elev_flag:\s*(\d+))?", st)
        if m:
            cur = int(m.group(1))
            out[cur] = {"name": names.get(cur, ""), "type": m.group(2),
                        "elevcheck": bool(int(m.group(3) or 0)), "points": []}
            continue
        m = re.match(r"\d+\s+time:\s*(\S+)\s+scale:\s*(\S+)", st)
        if m and cur is not None:
            out[cur]["points"].append((_fnum(m.group(1)), _fnum(m.group(2))))
            continue
        if st.startswith("nump:"):
            continue
        break
    return out


def _slw_user_tables(lines, uw):
    """``{index: {"name", "k", "wc"}}`` from the shared model's ``user defined water
    method:`` section, in the form RS2's tables take: ``k`` as (suction, conductivity)
    and ``wc`` as (suction, water content), suction in stress units. Slide2 writes
    each point as a pressure head (negative, in length) and the table's number from
    1; a material's gw_user_index counts from 0."""
    out, cur = {}, None
    for ln in lines:
        m = re.match(r"\s*(\d+)\s+type:\s*\S+.*?name:\s*(.*)$", ln)
        if m:
            cur = int(m.group(1)) - 1
            out[cur] = {"name": m.group(2).strip(), "k": [], "wc": []}
            continue
        if cur is None:
            continue
        m = re.match(r"\s*head:\s*(\S+)\s+permeability:\s*(\S+)", ln)
        if m:
            out[cur]["k"].append((-_fnum(m.group(1)) * uw, _fnum(m.group(2))))
            continue
        m = re.match(r"\s*head_wc:\s*(\S+)\s+permeability_wc:\s*(\S+)", ln)
        if m:
            out[cur]["wc"].append((-_fnum(m.group(1)) * uw, _fnum(m.group(2))))
    return out


def _fe_groundwater_inputs(d, scen, materials, polygons, domain_polygon, uw):
    """Slide2's finite element groundwater analysis, stated in the terms of RS2's,
    which is the same solver deck: ``(d_rs2, notes, loud)``, ``d_rs2`` the dict
    :func:`xslope.rs2._fe_groundwater` reads (``groundwater`` and ``gw_type``).

    The scenario's ``.slw`` holds the mesh nodes and the boundary conditions per
    stage; the model description holds the stage times, the time unit and the
    permeability unit; the materials' gw_ keys hold the conductivity and storage.
    Slide2 writes its seepage face as a condition on nodes ("undefined"), where RS2
    writes it on edges, so each mesh edge of the boundary with that condition at both
    its nodes becomes one, stage by stage. A zero-pressure node is held at a total
    head equal to its own elevation. A time function that checks node elevation
    already makes its boundary a reservoir, so Slide2's ``seep: yes`` on those nodes
    (the node turns into seepage face when the water drops below it) is that same
    rule, not a setting left unread.
    """
    from .rs2 import (_GW_FE_STEADY, _GW_FE_TRANSIENT, _internal_lines, _parse_gw_bcs,
                      _parse_mesh_nodes)
    from .seep_import import boundary_line, boundary_tolerance, station
    md = scen["model_description"]
    lines = scen["slw"].splitlines()
    notes, loud = [], []
    transient = md.get("transient", "no").strip().lower() == "yes"
    n_start = next((k for k, ln in enumerate(lines) if ln.startswith("nodes:")), -1)
    nodes = _parse_mesh_nodes(lines, n_start) if n_start >= 0 else {}
    nodal, _edge = _parse_gw_bcs(lines)
    names = {}
    for ln in scen["sections"].get("user defined bc", []):
        m = re.search(r"\bid:\s*(\d+).*?\bname:\s*(.*)$", ln)
        if m:
            names[int(m.group(1))] = m.group(2).strip()
    functions = _slw_functions(lines, names)

    stage_times = [0.0]
    if transient:
        if str(md.get("use_date_for_stages", "0")).strip() not in ("0", ""):
            loud.append("Slide2 states this model's stages by date, which this import "
                        "does not read; the stage times were read from Stage_time")
        k = 1
        while md.get(f"Stage_time{k}") not in (None, ""):
            stage_times.append(_fnum(md.get(f"Stage_time{k}")))
            k += 1
    n_stages = max([len(stage_times)] + list(nodal))

    # Each node's condition at every stage, carried forward as Slide2 carries it.
    cur, hist = {}, {}
    for k in range(1, n_stages + 1):
        for c in nodal.get(k, []):
            cur[c["id"]] = c
        for nid, c in cur.items():
            hist.setdefault(nid, [None] * n_stages)[k - 1] = c

    def kind(c):
        return None if c is None else c["type"]

    # The seepage face, edge by edge: neighboring boundary nodes both on it, or one on
    # it and the other held at a head. Slide2 holds its conditions at its own nodes,
    # so the boundary between a seepage-face node and a held one is part of neither
    # on its mesh; on XSLOPE's finer mesh it is seepage face, which Slide2 puts on
    # the slope surface wherever nothing else is stated, and the head takes
    # precedence at the held node. Neighbors along a zone edge inside the model (a
    # drain's top) are paired the same way; the shared builder names such an edge,
    # which one exit face on the boundary cannot hold.
    ring = boundary_line(domain_polygon)
    tol = boundary_tolerance(domain_polygon)
    on = sorted(((station(ring, *xy), nid) for nid, xy in nodes.items()
                 if ring.distance(Point(*xy)) <= tol))
    on_ring = {nid for _s, nid in on}
    pairs = [(a, b) for (_sa, a), (_sb, b) in zip(on, on[1:] + on[:1]) if a != b]
    on_inner = set()
    for ln in _internal_lines(polygons, ring, tol):
        st = sorted((ln.project(Point(*xy)), nid) for nid, xy in nodes.items()
                    if ln.distance(Point(*xy)) <= tol)
        on_inner.update(nid for _s, nid in st)
        pairs += [(a, b) for (_sa, a), (_sb, b) in zip(st, st[1:])
                  if not (a in on_ring and b in on_ring)]
    held = ("total head", _S2_HEAD_TIME, _S2_ZERO_PRESSURE)
    edge, prev = {}, set()
    lone, off = set(), set()
    for k in range(n_stages):
        def at(nid):
            return kind((hist.get(nid) or [None] * n_stages)[k])
        face = {(a, b) for a, b in pairs
                if (at(a) == _S2_SEEPAGE_FACE and at(b) in held + (_S2_SEEPAGE_FACE,))
                or (at(b) == _S2_SEEPAGE_FACE and at(a) in held)}
        changes = [{"head": a, "tail": b, "type": "unknown seepage", "val": 0.0,
                    "fn": -1, "flags": {}} for a, b in sorted(face - prev)]
        changes += [{"head": a, "tail": b, "type": "none", "val": 0.0, "fn": -1,
                     "flags": {}} for a, b in sorted(prev - face)]
        if changes:
            edge[k + 1] = changes
        prev = face
        # Seepage-face nodes no face edge takes up, in a stage the import reads (a
        # steady model is read at its last).
        if transient or k == n_stages - 1:
            faced = {n for e in face for n in e}
            for nid in hist:
                if at(nid) == _S2_SEEPAGE_FACE and nid not in faced:
                    (lone if nid in on_ring or nid in on_inner else off).add(nid)
    if lone:
        notes.append(
            f"{len(lone)} Slide2 seepage-face node(s) ('Unknown (P=0 or Q=0)') have no "
            f"neighbor along the boundary that is a seepage face or held at a head; each "
            f"came across as an exit face one point long, a seepage face at "
            f"that one node")
    if off:
        loud.append(
            f"{len(off)} Slide2 seepage-face node(s) ('Unknown (P=0 or Q=0)') lie on "
            f"neither the model's boundary nor a zone edge inside it (inside a zone, or "
            f"on a region the import leaves out) and were NOT imported")

    # The nodal conditions in RS2's words; the seepage face leaves them (a node that
    # turns into one in a later stage has its condition removed there).
    zero, rs2_nodal = [], {}
    for k in range(1, n_stages + 1):
        out = []
        for c in nodal.get(k, []):
            c = dict(c, flags=dict(c.get("flags") or {}))
            t = c["type"]
            if t == _S2_SEEPAGE_FACE:
                before = (hist.get(c["id"]) or [None] * n_stages)[k - 2] if k > 1 else None
                if before is not None and kind(before) != _S2_SEEPAGE_FACE:
                    out.append(dict(c, type="none"))
                continue
            if t == _S2_ZERO_PRESSURE:
                xy = nodes.get(c["id"])
                if xy is None:
                    continue
                c.update(type="total head", val=xy[1])
                zero.append(c["id"])
            elif t == _S2_HEAD_TIME:
                c["type"] = "time total head"
            fn = functions.get(c.get("fn"))
            if fn and fn["elevcheck"]:
                c["flags"].pop("seep", None)
            out.append(c)
        if out:
            rs2_nodal[k] = out

    # A zero-pressure stretch that is not level holds each node at its own
    # elevation, which one XSLOPE head boundary cannot state.
    zset = set(zero)
    runs, run = [], []
    for _s, nid in on:
        if nid in zset:
            run.append(nid)
        elif run:
            runs.append(run)
            run = []
    if run:
        runs.append(run)
    sloped = sum(len(r) for r in runs
                 if max(nodes[n][1] for n in r) - min(nodes[n][1] for n in r) > tol)
    if sloped:
        loud.append(
            f"{sloped} Slide2 zero-pressure node(s) lie on a stretch of boundary that "
            f"is not level. Each is held at a total head equal to its own elevation, "
            f"which one XSLOPE head boundary cannot state along a slope, so each came "
            f"across as a head at that one point, with no-flow between them")
    if zero:
        notes.append(
            f"Slide2's zero-pressure boundary (P = 0) came across as a head boundary "
            f"at its own elevation, where the pressure is zero")

    # The materials, in RS2's keys.
    rows = []
    for mat in materials:
        soil, props = mat["_soil"], mat["_props"]
        num = _soil_num(soil)
        while len(rows) < num:
            rows.append(None)
        mode = str(props.get("gw_mode", "")).strip()
        use_mv = str(props.get("gw_usemv", "")).strip() == "1"
        row = {"gw_mode": _S2_GW_READ.get(mode, "-1"),
               "SK": props.get("gw_ks", props.get("SK", "0")),
               "condy": props.get("gw_k_ratio", "1"),
               "kangle": props.get("gw_k_angle", "0"),
               "wc": props.get("gw_wc", "0"), "res_wc": props.get("gw_wcr", "0"),
               "mv": props.get("gw_mv", "0") if use_mv else "0",
               "use_mv": "3" if use_mv else None,
               "stype": props.get("STYPE") or props.get("stype"),
               "gw_user_index": props.get("gw_user_index", "-1")}
        if mode not in _S2_GW_READ:
            row["_code"] = mode or "none"
            row["_reads"] = "Simple and user-defined tables"
        if transient and not use_mv:
            loud.append(
                f"material '{mat['name']}' takes its storage from its water-content "
                f"curve in "
                f"Slide2 (m_v unchecked), which this import does not read, so its "
                f"specific storage Ss was left blank. Set it before running the "
                f"transient seepage")
        rows[num - 1] = row
    user = _slw_user_tables(d.get("shared_sections", {}).get(
        "user defined water method", []), uw)

    gw = {"setup": {"pore_fluid_uw": str(uw), "init": {}},
          "time_units": md.get("time_units", ""),
          "k_metric": md.get("permeability_units_metric", ""),
          "k_imperial": md.get("permeability_units_imperial", ""),
          "stage_times": stage_times, "nodal": rs2_nodal, "edge": edge,
          "functions": functions, "materials": rows, "user": user, "nodes": nodes,
          "exit_points": [tuple(nodes[nid]) for nid in sorted(lone)]}
    d_rs2 = {"groundwater": gw,
             "gw_type": _GW_FE_TRANSIENT if transient else _GW_FE_STEADY}
    return d_rs2, notes, loud


def slide2_to_slope_data(d, scenario=None, stage=None):
    """Build an xslope ``slope_data`` for one scenario of a parsed Slide2 file.

    Parameters
    ----------
    d : dict
        Output of :func:`read_slmd`, :func:`read_slim` or :func:`read_sli`.
    scenario : int or str, optional
        Which scenario to import — an index into :func:`list_scenarios`, or a
        scenario name. Defaults to the first. A ``.slmd``'s scenarios can differ
        in geometry, water and search, so this choice is not cosmetic.
    stage : int, optional
        For a transient finite element groundwater scenario, the stage (0-based,
        0 = Slide2's first stage after the start) whose time becomes the seepage
        model's ``stability_time``. Defaults to the last.

    Returns
    -------
    (slope_data, caveats) : (dict, list of str)
        ``caveats`` names everything Slide2 defined that xslope could not take
        faithfully. It is never silently empty when something was dropped.

    Notes
    -----
    Slide2's *search* (a grid, block, path or metaheuristic search) is not an xslope
    surface, so it is not imported; its slope limits and slip-center grid become the
    circles sheet's search window. A *specified* circle (``centers``) or a
    *specified* non-circular surface (``surfaces``) is imported, so a model built
    that way arrives complete. A search-only model arrives without a surface and must
    be given one before it will solve.
    """
    caveats = []
    scen = _pick_scenario(d, scenario)
    sections = scen["sections"]
    md = scen["model_description"]
    verts = scen["vertices"]
    cells = scen["cells"]

    if not cells:
        raise ValueError("This scenario has no material cells — there is no geometry "
                         "to import. (It may be a template/definition-only scenario.)")

    units = md.get("units", "metric")
    gamma_water = _fnum(md.get("gammaw", _GAMMA_W_METRIC), _GAMMA_W_METRIC)

    # --- materials & zones -------------------------------------------------------
    # Union the triangular cells of each material into its zone(s). Slide2 tiles the
    # domain with triangles tagged by material; xslope wants one polygon per zone.
    # Order the materials by their Slide2 index (soil1, soil2, ...) rather than by the
    # order cells happen to appear, so mat_id lines up with Slide2's own numbering. A
    # material only a weak layer uses is imported too, for the zone the layer becomes.
    used_names = _used_materials(scen)
    mat_index = {name: i for i, name in enumerate(used_names)}

    # Slide2's own material names ('embankment', 'upper clay'), from the scenario's
    # 'material properties' section or the shared model's; the soilN identifier is
    # kept when a file has none (or two materials would share a name).
    shared_sections = d.get("shared_sections", {}) or {}
    shown = (_material_display_names(sections.get("material properties", []))
             or _material_display_names(shared_sections.get("material properties", [])))
    n_types = max([_soil_num(n) for n in d.get("shared_materials", {})] + [0])
    display = {f"soil{k + 1}": nm for k, nm in enumerate(shown[:n_types]) if nm}
    taken = {}
    for nm in display.values():
        taken[nm] = taken.get(nm, 0) + 1
    display = {k: v for k, v in display.items() if taken[v] == 1}
    # The support types' names follow the materials' in the same section.
    support_names = {f"anchor{k + 1}": nm for k, nm in enumerate(shown[n_types:]) if nm}
    functions = _parse_strength_functions(shared_sections.get("strength functions", []))

    # Hoek-Brown records per material number, the scenario's own over the shared ones,
    # and each SHANSEP material's stress-history function range.
    def _records(section):
        recs = _numbered_records(shared_sections.get(section, []))
        recs.update(_numbered_records(sections.get(section, [])))
        return recs
    hb_recs = [_records(s) for s in ("material gen. hoek-brown", "material ghb D depth",
                                     "material ghb gsi depth", "material ghb mi depth")]
    ocr_fns, cur = {}, None
    for ln in shared_sections.get("shansep variable functions", []):
        m = re.match(r"\s*soil:\s*(\d+)", ln)
        if m:
            cur = ocr_fns.setdefault(int(m.group(1)), [])
            continue
        m = re.search(r"\by:\s*(\S+)", ln)
        if m and cur is not None:
            cur.append(_fnum(m.group(1)))

    materials = []
    depth_from_top = []     # undrained F(Depth from Top of Layer) materials
    for soil in used_names:
        name = display.get(soil, soil)
        props = _merge_material(d.get("shared_materials", {}).get(soil), scen["materials"].get(soil))
        num = _soil_num(soil)
        ocr = ocr_fns.get(num)
        fields, gamma, tcode, notes, from_top = _strength(
            name, props, functions, hb=tuple(r.get(num, {}) for r in hb_recs),
            ocr=(min(ocr), max(ocr)) if ocr else None)
        caveats.extend(notes)
        mat = _blank_material(name)
        mat.update(gamma=gamma, **fields)
        if from_top:
            depth_from_top.append(mat_index[soil])

        # Unit weight below the water table -> gamma_sat (xslope weighs a material
        # below the piezometric line at gamma_sat).
        g_sat = _fnum(props.get(_GAMMA_SAT_KEY), 0.0)
        if g_sat > 0:
            mat["gamma_sat"] = g_sat

        # Unsaturated shear strength: Slide2 credits phi^b against negative pore
        # pressure. s_cap is left unset: Slide2's air-entry value (gw_aev) is not
        # xslope's suction cap.
        phi_b = _fnum(props.get(_PHI_B_KEY), 0.0)
        if phi_b > 0:
            mat["phi_b"] = phi_b
            caveats.append(
                f"material '{name}' has a Slide2 unsaturated friction angle phi_b = "
                f"{phi_b:g}, imported as phi_b. XSLOPE credits suction above the water "
                f"table with no ceiling unless s_cap is set, so set s_cap if the suction "
                f"strength needs one")

        mat["_props"] = props        # kept for the water pass, dropped before return
        mat["_soil"] = soil
        materials.append(mat)
        if not gamma:
            caveats.append(f"material '{name}' has no unit weight in the file — set "
                           f"gamma before solving")
        if not mat["c"] and not mat["phi"] and not (
                mat["option"] in ("cp", "ratio") and mat["cp"]) and not (
                mat["option"] == "pow" and mat.get("pow_a")) and not (
                mat["option"] == "hb" and mat.get("hb_sci")):
            caveats.append(
                f"material '{name}' came across with NO STRENGTH (c = 0, phi = 0) — set "
                f"its strength before solving or the factor of safety is meaningless")

    polygons = []
    for name in used_names:
        tris = [Polygon([verts[i] for i in ids if i in verts])
                for ids, mname in cells if mname == name]
        tris = [t for t in tris if t.is_valid and t.area > 0]
        if not tris:
            continue
        merged = unary_union(tris)
        geoms = list(merged.geoms) if merged.geom_type == "MultiPolygon" else [merged]
        for g in geoms:
            polygons.append({"polygon": Polygon(g.exterior.coords),
                             "mat_id": mat_index[name]})
    if not polygons:
        raise ValueError("This scenario has no material zones to import.")

    # Weak layers: a thin zone of the weak material under each line.
    polygons, notes = _weak_layer_zones(sections, verts, polygons, mat_index, display)
    caveats.extend(notes)

    # Undrained F(Depth from Top of Layer) measures depth from the top of the
    # material's own layer above each slice; cp measures it from one elevation. They
    # agree when that top is level.
    for i in depth_from_top:
        caveats.extend(cp_from_layer_top(materials[i], polygons, i, "Slide2",
                                         "undrained F(Depth from Top of Layer)"))

    ground_surface, domain_polygon = build_ground_surface_from_polygons(polygons)

    # --- water -------------------------------------------------------------------
    piezo_line = []
    fe = None
    water_mode = md.get("water", "none")
    wt_ids = []
    for ln in sections.get("water table", []):
        m = re.search(r"vertices:\s*\[([^\]]*)\]", ln)
        if m:
            wt_ids = [int(x) for x in m.group(1).split(",") if x.strip()]
    piezo_phreatic = False
    if water_mode == _WATER_HU and wt_ids:
        piezo_line = [verts[i] for i in wt_ids if i in verts]
        for mat in materials:
            props = mat["_props"]
            # A material draws pore pressure from the water table only if wtable = 1
            # (Slide2's per-material switch); one left off it is dry even with a table.
            if int(_fnum(props.get("wtable", 0))):
                mat["u"] = "piezo"
        dry = [m["name"] for m in materials if m["u"] != "piezo"]
        if piezo_line and dry:
            caveats.append(
                f"material(s) {', '.join(repr(n) for n in dry)} are not connected to the "
                f"water table in Slide2 — imported with no pore pressure")

        # The line's Type. Slide2 sets the Hu pore-pressure rule per material; xslope
        # sets one rule per line: 'piezo' (Slide2's default Hu = 1, gamma_w times the
        # vertical depth) or 'phreatic' (Hu Auto, the cos^2 reduction). The line is
        # phreatic only when every material on it uses Hu Auto.
        wet = [m for m in materials if m["u"] == "piezo"]
        auto = [m["name"] for m in wet
                if int(_fnum(m["_props"].get("hutype", 0))) == _HU_AUTO]
        piezo_phreatic = bool(wet) and len(auto) == len(wet)
        if auto and not piezo_phreatic:
            caveats.append(
                f"material(s) {', '.join(repr(n) for n in auto)} use Slide2's Hu Auto, "
                f"which reduces the pore pressure by cos^2 of the water table's slope, "
                f"while the other materials on the water table use the full pressure "
                f"(Hu = 1). XSLOPE applies one rule to the whole line, so it was imported "
                f"as Type piezo, and those materials get the full pressure, gamma_w times "
                f"the vertical depth below the water table. Where the water table slopes, "
                f"their pore pressure is higher than Slide2's and the factor of safety "
                f"lower")
        custom = [(m["name"], _fnum(m["_props"].get("water", 1.0), 1.0)) for m in wet
                  if int(_fnum(m["_props"].get("hutype", 0))) == _HU_CUSTOM
                  and abs(_fnum(m["_props"].get("water", 1.0), 1.0) - 1.0) > 1e-9]
        if custom:
            caveats.append(
                "material(s) " + ", ".join(f"{n!r} (Hu = {h:g})" for n, h in custom)
                + " use a custom Hu in Slide2, which scales the pore pressure below the "
                  "water table by Hu. XSLOPE applies the full pressure (Hu = 1), gamma_w "
                  "times the vertical depth, so its pore pressure there is "
                + ("higher" if all(h < 1.0 for _, h in custom) else
                   "lower" if all(h > 1.0 for _, h in custom) else "different")
                + " than Slide2's")
    elif water_mode == "groundwater" and scen.get("slw"):
        # Slide2's own finite element groundwater analysis. The file holds its inputs
        # (the solver deck) but not its solved pore pressures, so XSLOPE's seepage
        # model is set up from them, by the same route as RS2's, and every material
        # reads the field XSLOPE solves (u = 'seep').
        from .rs2 import _GW_FE_TRANSIENT, _fe_groundwater
        d_rs2, notes, loud = _fe_groundwater_inputs(d, scen, materials, polygons,
                                                    domain_polygon, gamma_water)
        times = d_rs2["groundwater"]["stage_times"]
        stab, stab_name = None, None
        if stage is not None and d_rs2["gw_type"] == _GW_FE_TRANSIENT:
            k = int(stage)
            if not 0 <= k < len(times) - 1:
                raise ValueError(f"This scenario has no transient stage {stage} (it has "
                                 f"{len(times) - 1}).")
            stab, stab_name = k + 1, md.get(f"Stage_number{k + 1}")
        fe = _fe_groundwater(d_rs2, [_soil_num(m["_soil"]) for m in materials],
                             materials, polygons, domain_polygon,
                             _FT_M if units == "imperial" else 1.0, gamma_water,
                             prog="Slide2", face_word=_S2_FACE_WORD,
                             stability_stage=stab, stage_name=stab_name)
        for mat in materials:
            mat["u"] = "seep"
        caveats.extend(notes + fe["notes"])
        caveats.extend(f"THE FACTOR OF SAFETY MAY BE WRONG: {msg}"
                       for msg in loud + fe["loud"])
    elif water_mode == "groundwater" and _transient_tables(sections, verts, md):
        # No solver deck beside the model, but a transient analysis stores the water
        # table Slide2 computed at each stage. The chosen stage's (the last by
        # default) is the piezo line, read hydrostatically below it, for every
        # material.
        tables = _transient_tables(sections, verts, md)
        k = len(tables) - 1 if stage is None else int(stage)
        if not 0 <= k < len(tables):
            raise ValueError(f"This scenario has no transient stage {stage} (it has "
                             f"{len(tables)}).")
        name, when, piezo_line = tables[k]
        for mat in materials:
            mat["u"] = "piezo"
        units_t = md.get("time_units", "")
        caveats.append(
            f"THE FACTOR OF SAFETY MAY BE WRONG: pore pressure comes from a Slide2 "
            f"transient finite element groundwater analysis, and the file holds neither "
            f"its solved pore pressures nor its groundwater solver deck (the mesh nodes "
            f"and boundary conditions), so its seepage could not be set up. It holds "
            f"the water table Slide2 computed at each of its {len(tables)} stages, so "
            f"the import APPROXIMATES the pore pressure with the water table of {name}"
            + (f" ({when:g} {units_t})" if when is not None else "")
            + ", as piezo line 1 with every material reading it (u = gamma_w times the "
            "vertical depth below it). Slide2's own pore pressures follow the "
            "transient flow, which a water table does not carry, so the factor of "
            "safety can differ substantially from Slide2's, and stages with the same "
            "water table import the same. For the real field, set up the seepage in "
            "XSLOPE on the seep bc sheet. In Python, pass stage= to "
            "slide2_to_slope_data to import another stage")
    elif water_mode == "groundwater":
        caveats.append(
            "THE FACTOR OF SAFETY WILL BE WRONG: pore pressure comes from a Slide2 "
            "finite-element groundwater analysis, and the file holds neither its solved "
            "pore pressures nor its groundwater solver deck (the mesh nodes and "
            "boundary conditions), so pore pressure was imported as zero. Set up the "
            "seepage in XSLOPE, or set a piezo line, before solving")
    elif water_mode not in ("none", "", _WATER_HU):
        caveats.append(
            f"THE FACTOR OF SAFETY MAY BE WRONG: Slide2's water method '{water_mode}' was "
            f"not imported — pore pressure imported as zero")

    # ru: Slide2 writes the ratio itself as 'withru' (Tutorial 12's embankment
    # material: 'withru: 0.4'); 0 means no ru. It is xslope's u = 'ru'.
    for mat in materials:
        props = mat["_props"]
        ru = _fnum(props.get("withru", 0), 0.0)
        if ru <= 0.0:
            continue
        if mat["u"] == "none":
            mat["u"] = "ru"
            mat["ru"] = ru
            caveats.append(f"material '{mat['name']}' uses an ru pore-pressure ratio "
                           f"({ru:g}), imported as u = ru")
        else:
            caveats.append(
                f"material '{mat['name']}' is connected to the water table and also has "
                f"ru = {ru:g} in Slide2. XSLOPE takes one pore-pressure source per "
                f"material, so it was imported with the water table only")

    # Rapid drawdown: the drawdown line is piezo line 2, read the same way as line 1,
    # and each undrained material's envelope becomes its d and psi.
    piezo_line2, notes = _rapid_drawdown(md, sections, verts, materials)
    caveats.extend(notes)

    # A water-pressure grid (Water Pressure Grid / FE seepage tutorials) is a table of
    # (x, y, pressure) points, not a mesh xslope reads — flag it if present.
    if any(sections.get("pore pressures", [])):
        pts = [ln for ln in sections["pore pressures"] if re.search(r"\bv:", ln)]
        if pts:
            caveats.append(
                f"the model carries a Slide2 water-pressure grid ({len(pts)} points), "
                f"which xslope does not import — pore pressure from it is NOT applied; "
                f"set a piezo line or a seepage solution instead")

    # B-bar excess pore pressure (Slide2's 'excess pore pressure' advanced option): a
    # material's B-bar turns the weight above it, and any load marked as causing
    # excess pore pressure, into extra pore pressure. xslope has no B-bar.
    bbar = [m["name"] for m in materials if _fnum(m["_props"].get("bbar"), 0.0) > 0]
    if str(md.get("advanced_options_type", "0")) == "1" and bbar:
        caveats.append(
            f"material(s) {', '.join(repr(n) for n in bbar)} carry a B-bar in Slide2, "
            f"which adds excess pore pressure from the weight placed over them (and from "
            f"any load marked as causing it). XSLOPE has no B-bar excess pore pressure, "
            f"so only the initial pore pressure was imported, and XSLOPE's factor of "
            f"safety will be higher than Slide2's, possibly much higher")

    # Spatial variability: a random field over a material, for the probabilistic run.
    sv = [m["name"] for m in materials
          if int(_fnum(m["_props"].get("spatially_variable_material", 0)))]
    if sv:
        caveats.append(
            f"material(s) {', '.join(repr(n) for n in sv)} are spatially variable in "
            f"Slide2 (a random field of strength). XSLOPE does not model spatial "
            f"variability; the import carries the mean strengths, which set the "
            f"deterministic factor of safety, but not the probability of failure Slide2 "
            f"computes from the field")

    # Probabilistic inputs: Normal standard deviations go to the sigma columns.
    caveats.extend(_random_variables(sections, materials))

    for mat in materials:
        mat.pop("_props", None)
        mat.pop("_soil", None)

    # --- ponded water ------------------------------------------------------------
    # Slide2, like SLOPE/W, stores no ponded-water object: where the water table rises
    # above the ground surface it simply carries the water's weight. From template v22
    # so does xslope — Water loads = auto, and the engine derives the standing water from
    # the model's own water definition at solve time — so the import carries the water
    # table and writes NO water distributed load. The synthesis this replaces existed
    # only to reconstruct what Slide2's solver already implied from the same line; both
    # programs now hold the reservoir implicitly, and the water is stated once.
    #
    # Slide2's own external loads live in the 'forces' section. They are surcharges,
    # never the water, so the dloads sheet holds them and nothing a derived water load
    # could double-count. The water caveat below is written after slope_data is
    # assembled, from the engine's own derivation, so what the import reports and what
    # the solve applies are one calculation.
    dloads, dload_dirs, notes = _distributed_loads(sections, ground_surface)
    caveats.extend(notes)

    # --- failure surface ---------------------------------------------------------
    circles, non_circ = [], []
    for ln in sections.get("centers", []):
        m = re.match(r"\s*\d+\s+x:\s*(\S+)\s+y:\s*(\S+)\s+r:\s*(\S+)", ln)
        if m:
            xo, yo, r = float(m.group(1)), float(m.group(2)), float(m.group(3))
            circles.append({"Xo": xo, "Yo": yo, "R": r, "Depth": yo - r})
    for ln in sections.get("surfaces", []):
        m = re.search(r"vertices:\s*\[([^\]]*)\]", ln)
        if m:
            ids = [int(x) for x in m.group(1).split(",") if x.strip()]
            pts = [verts[i] for i in ids if i in verts]
            if len(pts) >= 2:
                non_circ = [{"X": x, "Y": y, "Movement": None} for x, y in pts]

    if circles:
        if len(circles) > 1:
            caveats.append(f"the file specifies {len(circles)} circles; all were "
                           f"imported as trial circles")
        caveats.append("a specified failure circle was imported; run a search to find "
                       "xslope's own critical surface")
    elif non_circ:
        caveats.append(
            "a specified non-circular surface was imported; Slide2 records no slip "
            "direction on it, so xslope infers movement from the geometry — check it")
    else:
        caveats.append(
            "no failure surface was imported — this scenario defines a SEARCH (grid, "
            "block, path or metaheuristic) and no specified circle or surface to take "
            "one from. A Slide2 search does not come across; define circles or a "
            "non-circular surface before solving (Studio's model checks offer to "
            "generate starting circles), then run XSLOPE's own search")

    # Number of slices: Slide2 sets it separately for circular and non-circular
    # surfaces ('circular analysis: slices: 50'); take the one this model's surface uses.
    def _slices(section):
        m = re.search(r"slices:\s*(\d+)", " ".join(sections.get(section, [])))
        return int(m.group(1)) if m else None
    num_slices = (_slices("noncircular analysis") if (non_circ and not circles)
                  else _slices("circular analysis"))

    # --- tension crack -----------------------------------------------------------
    # The crack's water: 'filled'/'wet' full depth, 'dry' none, and 'intersect' (Slide2's
    # "Use Water Table") the depth of the water table above the crack's base, which is
    # the deepest point taken below.
    tcrack_depth = tcrack_water = 0.0
    tc_ids = []
    for ln in sections.get("tension crack", []):
        m = re.search(r"vertices:\s*\[([^\]]*)\]", ln)
        if m:
            tc_ids = [int(x) for x in m.group(1).split(",") if x.strip()]
    if tc_ids:
        tc_props = _kv(" ".join(sections.get("tension crack properties", [])))
        tc_type = tc_props.get("type", "dry")
        deepest = None                          # (depth, x, base y)
        for i in tc_ids:
            if i in verts:
                x, y = verts[i]
                yg = _y_on(ground_surface, x)
                if yg is not None and yg - y > 0 and (deepest is None or yg - y > deepest[0]):
                    deepest = (yg - y, x, y)
        if deepest:
            tcrack_depth, x_tc, y_base = deepest
            water_note = ""
            if tc_type in ("filled", "wet"):
                tcrack_water = tcrack_depth
                water_note = ", full of water"
            elif tc_type == "intersect":
                y_wt = (_y_on(LineString(piezo_line), x_tc)
                        if len(piezo_line) >= 2 else None)
                if y_wt is None:
                    water_note = (", dry: Slide2 fills it to the water table, and this "
                                  "scenario has no water table at the crack")
                else:
                    tcrack_water = min(tcrack_depth, max(0.0, y_wt - y_base))
                    water_note = (f", with {tcrack_water:.2f} of water: Slide2 fills it "
                                  f"to the water table, at y = {y_wt:.2f} over the crack "
                                  f"base at y = {y_base:.2f}")
            elif tc_type != "dry":
                water_note = (f", dry: Slide2's crack water setting '{tc_type}' was not "
                              f"read, so check the crack's water")
            caveats.append(
                f"tension crack imported at depth {tcrack_depth:.2f}{water_note} (xslope "
                f"models a crack of constant depth; the deepest point was taken)")

    # --- seismic -----------------------------------------------------------------
    # Slide2's horizontal coefficient acts in the failure direction ('direction: right
    # to left' slides toward -x). xslope's limit equilibrium takes its size and applies
    # it toward the toe; its finite element analysis reads the sign as the direction,
    # + toward +x. So a right-to-left slope carries k = -kh.
    kh = _fnum(md.get("seismic", 0.0))
    right_to_left = md.get("direction", "right to left").strip().lower() == "right to left"
    k_seismic = -kh if right_to_left else kh
    if kh:
        caveats.append(
            f"Slide2's horizontal seismic coefficient {kh:g} was imported as k = "
            f"{k_seismic:g}. XSLOPE's limit equilibrium applies its size toward the toe; "
            f"its finite element analysis reads the sign as the direction, so k pushes "
            f"toward {'-x' if k_seismic < 0 else '+x'}, the way Slide2's failure "
            f"direction ({md.get('direction', 'right to left')}) says this slope moves")
    # Slide2's vertical coefficient is signed, positive acting downward: xslope's own
    # convention, so it carries over as entered.
    k_vertical = _fnum(md.get("seismicv", 0.0))
    if str(md.get("seismic_advanced", "0")) == "1":
        what = ("Newmark displacements" if str(md.get("seismic_advanced_method", "0")) == "1"
                else "the critical seismic coefficient")
        caveats.append(
            f"Slide2 is set to compute {what} for this scenario, an analysis setting "
            f"that was not imported. It does not change the static factor of safety; "
            f"XSLOPE computes both (xslope.seismic.yield_coefficient and "
            f"newmark_displacement, or Studio's seismic analyses)")

    # --- supports ----------------------------------------------------------------
    reinforcement_lines, pile_lines, notes = _supports(
        d, sections, ground_surface, support_names, bool(dloads))
    caveats.extend(notes)

    # --- things reported but not imported ----------------------------------------
    if str(md.get("slices_type", "0")) == "1":
        caveats.append(
            "this scenario uses Sarma's non-vertical slices, which were NOT imported: "
            "XSLOPE cuts vertical slices only and has no Sarma method, so its factor of "
            "safety on the same surface will differ from Slide2's")

    if md.get("design_selection", "0") not in ("0", ""):
        caveats.append(
            "a design standard (e.g. Eurocode 7) with partial factors is selected in "
            "Slide2 — xslope applies no partial factors, so the factor of safety is an "
            "unfactored value")

    if md.get("transient", "no") not in ("no", "", "0") and fe is None:
        caveats.append(
            "this is a transient (time-dependent) analysis in Slide2; xslope imports a "
            "single state — check the water condition")

    # Probabilistic, sensitivity and back analyses are run settings on top of the
    # deterministic model; none changes the factor of safety the import solves.
    n_rv = sum(int(_fnum(m.group(1))) for ln in sections.get("material random vars", [])
               for m in [re.match(r"\s*num:\s*(\d+)", ln)] if m)
    if str(md.get("probability_analysis", "0")) == "1" or n_rv:
        caveats.append(
            "Slide2's probabilistic analysis settings (the sampling method, the number "
            "of samples, any correlation between variables, and random seismic, water "
            "table or support variables) were NOT imported. The deterministic factor of "
            "safety is not affected; XSLOPE's reliability analyses read the standard "
            "deviations in the mat sheet's sigma columns"
            + (", which hold Slide2's Normal material variables (see the note on them)"
               if any(any(m.get(k) for k in ("sigma_c", "sigma_phi", "sigma_gamma"))
                      for m in materials) else ""))
    if md.get("sensitivity analysis", "no").strip().lower() == "yes":
        caveats.append(
            "Slide2's sensitivity (or back analysis) settings were NOT imported. The "
            "deterministic factor of safety is not affected; XSLOPE runs these from "
            "xslope.sensitivity (sensitivity, back_analysis) or Studio")

    # Methods Slide2 was set to run: one XSLOPE has sets the LEM method cell, several
    # set it to 'all'.
    methods_val = int(_fnum(md.get("methods", 0)))
    named = [name for bit, name in _METHOD_BITS if methods_val & bit]
    known = sum(bit for bit, _ in _METHOD_BITS)
    if methods_val & ~known:
        named.append(f"other method code(s) {methods_val & ~known}")
    lem_method, lem_note = _lem_method(methods_val)
    if named:
        sarma = (" XSLOPE has no Sarma method; Spencer and Morgenstern-Price are its "
                 "nearest (complete-equilibrium) methods."
                 if methods_val & _SARMA_BIT else "")
        if methods_val == _SARMA_BIT:
            caveats.append("Slide2 was set to run only Sarma's method, so the LEM "
                           "method was left blank." + sarma)
        else:
            caveats.append("Slide2 was set to run: " + ", ".join(named) + "; "
                           + (lem_note or "the LEM method was left blank") + "."
                           + sarma)

    # Slide2's search limits, as the circles sheet's search window.
    search_window, notes = _search_window(md, sections)
    caveats.extend(notes)

    caveats.append(
        f"this model is in {units} units — xslope is unit-agnostic and imports the "
        f"numbers as they are, so results come back in the same system")

    fe_heads = fe is not None and bool(fe["seepage_bc"]["specified_heads"])
    slope_data = {
        "template_version": None,
        # Persist Slide2's declared unit system (md["units"], "metric"/"imperial"); the
        # normalizer folds "metric" -> "si" and anything unrecognized -> None.
        # time_unit is set only where the import carries a time-bearing quantity: the
        # conductivities and stage times of a finite element groundwater analysis, in
        # Slide2's time unit (see _fe_groundwater_inputs). Otherwise None.
        "unit_system": normalize_unit_system(units),
        "time_unit": fe["time_unit"] if fe is not None else None,
        "gamma_water": gamma_water,
        "tcrack_depth": tcrack_depth,
        "tcrack_water": tcrack_water,
        "k_seismic": k_seismic,
        "k_vertical": k_vertical,
        "max_depth": None,
        "num_slices": num_slices,
        # Slide2's Tensile Strength option is a limit equilibrium cutoff, so a model
        # that uses it on any material turns XSLOPE's on (see _material).
        "tension_cutoff": any(m.get("t_cut") is not None for m in materials),
        "profile_lines": [],
        "polygons": polygons,
        "domain_polygon": domain_polygon,
        "ground_surface": ground_surface,
        "tcrack_surface": None,
        "materials": materials,
        "piezo_line": piezo_line,
        "piezo_line2": piezo_line2,
        # The line's Type from the connected materials' Hu (see the water pass); a
        # rapid drawdown's line 2 reads the same way.
        "piezo_phreatic": piezo_phreatic,
        "piezo_phreatic2": piezo_phreatic if piezo_line2 else False,
        "circular": bool(circles),
        "circles": circles,
        "non_circ": non_circ,
        "dloads": dloads,
        "dload_dirs": dload_dirs,
        "dloads2": [],
        "reinforce_lines": [],
        "reinforcement_lines": reinforcement_lines,
        "pile_lines": pile_lines,
        "line_loads": [],
        "lem_method": lem_method,
        "seepage_bc": (fe["seepage_bc"] if fe is not None else
                       {"specified_heads": [], "specified_fluxes": [], "exit_face": []}),
        "seepage_bc2": {"specified_heads": [], "specified_fluxes": [], "exit_face": []},
        "has_seepage_bc2": False,
        "mesh": None,
        # The water table, or the seepage head boundaries, are the water definition;
        # the engine measures the reservoir off them at solve time (see the ponded-water
        # note below). With head boundaries the mode is the shared switch, read here at
        # call time (seep_import.FE_WATER_LOADS).
        "water_loads": (_seep_import.FE_WATER_LOADS if fe_heads else "auto"),
    }
    if fe is not None and fe["tseep"] is not None:
        slope_data["tseep"] = fe["tseep"]
    if search_window:
        slope_data["search_window"] = search_window
    if reinforcement_lines:
        # The envelope of a line on the overburden law (a geosynthetic's Adhesion and
        # Delta) reads the geometry, materials and water, all in slope_data by now.
        from .fileio import attach_reinforce_pullout, build_reinforce_lines
        slope_data["reinforce_lines"] = build_reinforce_lines(reinforcement_lines)
        attach_reinforce_pullout(slope_data)

    # What the engine will derive, reported before it is run. Asking the derivation
    # itself -- rather than describing what an import once synthesised -- is what makes
    # the caveat and the solve the same calculation.
    derived = derive_water_loads(slope_data) if fe is None else {"blocks": [], "cut": []}
    if fe_heads and slope_data["water_loads"] == "auto":
        caveats.append(
            "Slide2 applies the water standing over a total-head boundary on the slope "
            "surface as ponded water, and XSLOPE derives it the same way from the "
            "imported head boundaries")
        caveats.extend(_seep_import.derived_water_notes(slope_data, "Slide2"))
    elif fe_heads:
        # Manual: Slide2 stores no ponded-water load to carry, so the water the head
        # boundaries put on the slope at the stability time is written as loads.
        ts = slope_data.get("tseep") or {}
        t = float(ts.get("stability_time") or 0.0) if ts else 0.0
        fixed = derive_water_loads(slope_data, stage=1, time=t)
        slope_data["dloads"] = list(slope_data["dloads"]) + fixed["blocks"]
        slope_data["dload_dirs"] = list(slope_data["dload_dirs"]) + fixed["dirs"]
        caveats.append(
            f"Slide2 applies the water standing over a total-head boundary on the slope "
            f"surface as ponded water. The main sheet's Water loads cell "
            f"({main_sheet_cell('water_loads')}) was set to manual, and that water, "
            f"read from the imported head boundaries"
            + (f" at t = {t:g}" if ts else "")
            + f", was written to the dloads sheet as {len(fixed['blocks'])} load(s)"
            + (f" up to {fixed['peak'] / (gamma_water or 1.0):.2f} deep"
               if fixed["blocks"] else "")
            + (". It stays as written, and does not follow the head boundaries' time "
               "series to another stability time" if ts else ""))
    elif fe is not None:
        # A deck whose nodes are all seepage face or no-flow, such as a model saved
        # before its boundary conditions were set: nothing drives the flow.
        caveats.append(
            "Slide2 holds no total head anywhere on this model's boundary, so nothing "
            "drives its groundwater flow and there is no ponded water. XSLOPE's seepage "
            "checks stop the seepage run until a head boundary is added on the seep bc "
            "sheet")
    if derived["blocks"]:
        deepest = derived["peak"] / (gamma_water or 1.0)
        caveats.append(
            f"the water table rises above the ground surface — that is ponded water, "
            f"and Slide2 carries its weight implicitly. So does xslope: water loads "
            f"derive automatically from the imported water definition (the main "
            f"sheet's Water loads cell ({main_sheet_cell('water_loads')}) is set to "
            f"auto, and the engine measures the reservoir off {derived['source']} at "
            f"solve time), which comes to "
            f"{len(derived['blocks'])} load(s) up to {deepest:.2f} deep "
            f"({derived['peak']:.1f} pressure at the deepest point). No water load was "
            f"written to the dloads sheet, and none should be added there by hand")
    for note in derived["cut"]:
        caveats.append(
            f"the derived water load stops where a boundary ends: {note}. Check it "
            f"against the Slide2 model, and if the water goes on past that point, "
            f"set the main sheet's Water loads cell "
            f"({main_sheet_cell('water_loads')}) to manual with the load typed in")

    # Unit sanity cross-checks as caveats -- warnings, never errors (units plan phase 2).
    caveats.extend(units_check(slope_data))
    return slope_data, caveats


def _pick_scenario(d, scenario):
    scens = d["scenarios"]
    if scenario is None:
        return scens[0]
    if isinstance(scenario, int):
        if not 0 <= scenario < len(scens):
            raise ValueError(f"This file has no scenario index {scenario} "
                             f"(it has {len(scens)}).")
        return scens[scenario]
    # The listed name ('Model: Scenario' in a file with several models) first, then
    # the scenario's own name, which selects the first scenario that has it.
    for s in scens:
        if _scenario_label(d, s) == scenario:
            return s
    for s in scens:
        if s["name"] == scenario:
            return s
    raise ValueError(f"This file has no scenario named {scenario!r}.")


def _y_on(line, x):
    """Elevation of a left-to-right polyline at x, or None if x is off its ends."""
    if line is None or line.is_empty:
        return None
    coords = list(line.coords)
    if not coords or x < coords[0][0] or x > coords[-1][0]:
        return None
    for (x1, y1), (x2, y2) in zip(coords, coords[1:]):
        if x1 <= x <= x2:
            if x2 == x1:
                return max(y1, y2)
            return y1 + (y2 - y1) * (x - x1) / (x2 - x1)
    return None


def import_slmd(path, template, out_path, scenario=None):
    """Read a Slide2 file and write it to an xslope .xlsx input file.

    The script-level route, mirroring :func:`xslope.geostudio.import_gsz`: parse
    the Slide2 model, convert one scenario to ``slope_data``, and write it through
    a copy of an input template. Works for ``.slmd``, ``.slim`` and ``.sli``.
    Pass ``template=None`` for the current one: a Slide2 model states its water as
    a water table, or as the head boundaries of its groundwater analysis, rather
    than as a load, so the imported model carries the mode cell that says so, and
    only a v22-or-later template has it (the writer refuses an older one rather than
    dropping the reservoir).

    Returns the caveat list from :func:`slide2_to_slope_data`. Read it — a clean
    return does not mean a complete model (a search-only scenario imports no
    failure surface).
    """
    from .fileio import save_slope_data_to_xlsx

    d = read_slide2(path)
    slope_data, caveats = slide2_to_slope_data(d, scenario)
    save_slope_data_to_xlsx(slope_data, out_path, template=template)
    return caveats
