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
  - import_slmd(path, template, out_path, scenario): the script route — parse
    and write an xslope .xlsx input file.

What comes across: the material zones with Slide2's material names, unit weights
(and the weight below the water table), Mohr-Coulomb and Undrained strengths
(constant, or growing with depth below the top of its layer, as ``cp``), a
Shear/Normal function as a fitted power curve, the tensile strength, the
unsaturated phi_b, the water table (plain or Hu Auto) and ru, the horizontal and
vertical seismic coefficients, a specified circle or non-circular surface, a tension
crack and its water, and the number of slices. Everything else in the file is named
in a caveat rather than silently dropped, among them other strength models, water
grids and finite-element seepage, search definitions (Slide2 defines a search, not a
surface), supports, distributed and line loads, weak layers, B-bar excess pore
pressure, rapid drawdown, Sarma's method, design-standard partial factors, and
probabilistic, sensitivity and spatial-variability settings.

Format learned from the Slide2 tutorial files (public downloads, Rocscience
help site); two format generations are handled — v7.010 (.slim) and v9.027
(.slmd).
"""

import os
import re
import zipfile

from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union

from .fileio import (build_ground_surface_from_polygons, cp_from_layer_top,
                     main_sheet_cell)
from .units import GAMMA_W, units_check, normalize_unit_system
from .water import derive_water_loads


# Slide2 material "type" codes and whether xslope can represent them. Mohr-Coulomb
# (0) and Undrained (1) map; a Shear/Normal function (5) is fitted with xslope's power
# curve; every other type is imported with whatever c/phi it carries and flagged, the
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
    8: "generalized Hoek-Brown",
    15: "anisotropic (c/phi with a second orientation)",
    16: "generalized anisotropic (function-based)",
    18: "SHANSEP",
}
# What xslope offers for the types it does not import, so the caveat says what to do
# rather than claiming a model xslope has is missing.
_TYPE_XSLOPE = {
    8: ("XSLOPE's hb option is the same model, but this import does not read Slide2's "
        "Hoek-Brown parameters. Enter sigma_ci, GSI, mi and D on the mat sheet with "
        "option hb"),
    15: "XSLOPE has no anisotropic strength",
    16: "XSLOPE has no anisotropic strength",
    18: ("XSLOPE's ratio option is SHANSEP at an overconsolidation ratio of 1 (Su = "
         "ratio x vertical effective stress), but this import does not read Slide2's "
         "SHANSEP parameters. Enter them on the mat sheet with option ratio"),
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

# Slide2 LEM method bitmask (model description "methods:"). Bits we recognise; the
# value is informational only — xslope solves with its own solvers regardless. 512 is
# Sarma (Tutorial 26's three scenarios: 648 = Spencer + GLE + Sarma, 512 alone), which
# xslope does not have.
_METHOD_BITS = [
    (1, "Ordinary/Fellenius"), (2, "Bishop simplified"), (4, "Janbu simplified"),
    (8, "Spencer"), (128, "GLE/Morgenstern-Price"), (512, "Sarma"),
]
_SARMA_BIT = 512

_GAMMA_W_METRIC = GAMMA_W["si"]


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
    return types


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


def read_sli(path):
    """Parse a Slide2 ``.sli`` (or the ``.sli`` text) into its raw sections.

    Returns a dict with a single scenario. Material strengths are inline in this
    generation, so the scenario's own materials are also the shared ones.

    Raises ValueError if the file is not readable Slide2 text.
    """
    with open(path, "rb") as fh:
        text = fh.read().decode("latin-1")
    return _from_sli_text(text, os.path.splitext(os.path.basename(path))[0], str(path))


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

    Same shape as :func:`read_sli`; the ZIP's view/theme sidecars are ignored.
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
    return d


def read_slmd(path):
    """Parse a Slide2 ``.slmd`` — a multi-scenario ZIP — into its scenarios.

    The shared model (``.slsp``) carries the material strengths; each scenario
    (``.slsc``) carries its own geometry and settings and references those
    materials by name. The ``.slmm`` index names the scenarios and gives their
    order; the reader merges each scenario's material flags over the shared
    strengths so downstream code sees one complete material set per scenario.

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

    # The .slmm index gives each scenario a human name and an order. Map the
    # scenario file (a GUID .slsc) to its name; fall back to the file stem.
    slmm = next((n for n in names if n.lower().endswith(".slmm")), None)
    order, sc_names = [], {}
    if slmm is not None:
        mtext = zf.read(slmm).decode("latin-1")
        cur_file = cur_name = None
        for ln in mtext.splitlines():
            s = ln.strip()
            m = re.match(r'sc_filename:\s*"([^"]+)"', s)
            if m:
                cur_file = os.path.basename(m.group(1))
            m = re.match(r'sc_name:\s*"([^"]*)"', s)
            if m:
                cur_name = m.group(1)
            if cur_file and cur_name is not None:
                sc_names[cur_file] = cur_name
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


def list_scenarios(d):
    """The scenarios in a parsed Slide2 file: ``[{'index','name'}, ...]``.

    A ``.slmd`` bundles several (a base case plus variants); a ``.sli``/``.slim``
    has exactly one. The caller passes the chosen index to
    :func:`slide2_to_slope_data`.
    """
    return [{"index": i, "name": s["name"]} for i, s in enumerate(d["scenarios"])]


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


def _strength(name, props, functions=None):
    """``(fields, gamma, type_code, notes, from_top)`` for one Slide2 material.

    ``fields`` updates the xslope material (option, c, phi, cp, pow_*); ``from_top``
    is True when r_elev is the top of the material's own layer, set by the caller once
    the zones are built. ``functions`` is the parsed ``strength functions`` section.

    Mohr-Coulomb (type 0) maps 1:1, and so does Undrained (type 1) with a constant
    cohesion or one that grows with depth below the top of its layer. A Shear/Normal
    function (type 5) is fitted with xslope's power curve and reported. Any other type
    is imported with whatever c/phi it lists and flagged — the same behaviour
    geostudio.py gives an unknown SLOPE/W strength model: never silently a
    zero-strength soil, never silently the wrong strength.
    """
    tcode = int(_fnum(props.get("type", 0)))
    c = _fnum(props.get("c", 0.0))
    phi = _fnum(props.get("phi", 0.0))
    gamma = _fnum(props.get("uw", 0.0))
    if tcode == _SHEAR_NORMAL_TYPE:
        fname = props.get("name", "")
        rec = (functions or {}).get(fname)
        pts = rec[1] if rec else []
        fit = _fit_power_curve(pts)
        if fit is None:
            return {"option": "mc", "c": c, "phi": phi}, gamma, tcode, [
                f"material '{name}' uses Slide2's Shear/Normal function "
                f"'{fname}', which is not in the file with enough points to fit. It "
                f"was imported as Mohr-Coulomb with c = {c:g}, phi = {phi:g}, which is "
                f"NOT the same strength; check it before solving"], False
        a, b, cc, rms, worst, at, tau_at = fit
        lo, hi = min(s for s, _ in pts), max(s for s, _ in pts)
        return ({"option": "pow", "c": 0.0, "phi": 0.0, "pow_a": a, "pow_b": b,
                 "pow_c": cc, "pow_d": 0.0}, gamma, tcode, [
            f"material '{name}' uses Slide2's Shear/Normal function '{fname}', a table "
            f"of {len(pts)} points from a normal stress of {lo:g} to {hi:g}. XSLOPE has "
            f"no tabulated strength, so it was imported as the power curve (option pow) "
            f"fitted to those points by least squares: tau = {a:.5g} x sigma^{b:.5g}"
            f" + {cc:.5g}, with pow_d = 0, over the points at zero or positive normal "
            f"stress. The fit differs from the table by {rms:.3g} root mean square and "
            f"by {worst:.3g} at most, at a normal stress of {at:g}, where the table "
            f"gives {tau_at:.4g}. Check the curve against the function, especially at "
            f"low normal stress and beyond the table's last point"], False)
    if tcode == _MC_TYPE:
        fields = {"option": "mc", "c": c, "phi": phi}
        if "mat_tensile" not in props:
            return fields, gamma, tcode, [], False
        # Slide2's Tensile Strength option: the key is written only when the box is
        # checked, with the strength as its value (0 by default). It is the same cap as
        # XSLOPE's t_cut, which the FEM applies. Slide2's limit equilibrium uses it too
        # (Tutorial 29, "Tensile Strength Option"): where a slice base would carry more
        # tension than the cap, Slide2 adjusts that slice so its effective normal stress
        # is zero, which forms a tension crack on its own -- the tutorial's slope drops
        # from 1.9 to 0.73, the same as a dry tension crack drawn by hand. XSLOPE's limit
        # equilibrium does not read t_cut.
        t = _fnum(props.get("mat_tensile"), 0.0)
        fields["t_cut"] = t
        return fields, gamma, tcode, [
            f"material '{name}' has Slide2's tensile strength option on, with a tensile "
            f"strength of {t:g}. It was imported as t_cut = {t:g}, which XSLOPE's finite "
            f"element analysis applies. Slide2's limit equilibrium also uses it: where a "
            f"slice base would be in tension, Slide2 sets that base's effective normal "
            f"stress to zero, which acts as a tension crack. XSLOPE's limit equilibrium "
            f"methods do not use t_cut, so where the slip surface puts this material in "
            f"tension, XSLOPE's factor of safety will be higher than Slide2's. Add a "
            f"tension crack to model it in the limit equilibrium analysis."], False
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


def slide2_to_slope_data(d, scenario=None):
    """Build an xslope ``slope_data`` for one scenario of a parsed Slide2 file.

    Parameters
    ----------
    d : dict
        Output of :func:`read_slmd`, :func:`read_slim` or :func:`read_sli`.
    scenario : int or str, optional
        Which scenario to import — an index into :func:`list_scenarios`, or a
        scenario name. Defaults to the first. A ``.slmd``'s scenarios can differ
        in geometry, water and search, so this choice is not cosmetic.

    Returns
    -------
    (slope_data, caveats) : (dict, list of str)
        ``caveats`` names everything Slide2 defined that xslope could not take
        faithfully. It is never silently empty when something was dropped.

    Notes
    -----
    Slide2's *search* definition (a grid, block, path or metaheuristic search) is
    never imported: none is an xslope surface, and a wrong search is worse than
    none. A *specified* circle (``centers``) or a *specified* non-circular surface
    (``surfaces``) is imported, so a model built that way arrives complete. A
    search-only model arrives without a surface and must be given one before it
    will solve.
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
    # order cells happen to appear, so mat_id lines up with Slide2's own numbering.
    def _soil_num(name):
        m = re.search(r"(\d+)", name)
        return int(m.group(1)) if m else 0
    used_names = sorted({mname for _, mname in cells}, key=_soil_num)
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
    functions = _parse_strength_functions(shared_sections.get("strength functions", []))

    materials = []
    depth_from_top = []     # undrained F(Depth from Top of Layer) materials
    for soil in used_names:
        name = display.get(soil, soil)
        props = _merge_material(d.get("shared_materials", {}).get(soil), scen["materials"].get(soil))
        fields, gamma, tcode, notes, from_top = _strength(name, props, functions)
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
                mat["option"] == "cp" and mat["cp"]) and not (
                mat["option"] == "pow" and mat.get("pow_a")):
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

    # Undrained F(Depth from Top of Layer) measures depth from the top of the
    # material's own layer above each slice; cp measures it from one elevation. They
    # agree when that top is level.
    for i in depth_from_top:
        caveats.extend(cp_from_layer_top(materials[i], polygons, i, "Slide2",
                                         "undrained F(Depth from Top of Layer)"))

    ground_surface, domain_polygon = build_ground_surface_from_polygons(polygons)

    # --- water -------------------------------------------------------------------
    piezo_line = []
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
    elif water_mode == "groundwater":
        caveats.append(
            "THE FACTOR OF SAFETY WILL BE WRONG: pore pressure comes from a Slide2 "
            "finite-element groundwater analysis. The file holds Slide2's boundary "
            "conditions but not its solved pore pressures, and the import does not set "
            "up the seepage, so pore pressure was imported as zero. Run the seepage "
            "analysis in xslope, or set a piezo line, before solving")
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
    # Slide2's own external loads live in the 'forces' section and are NOT imported
    # (reported separately as a caveat), so the dloads sheet arrives empty and there is
    # nothing here for a derived load to double-count. The caveat below is written after
    # slope_data is assembled, from the engine's own derivation, so what the import
    # reports and what the solve applies are one calculation.
    dloads = []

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
            "non-circular surface before solving, then run XSLOPE's own search "
            "(the circles sheet can bound a circular search with a center box and "
            "entry and exit ranges)")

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

    # --- things reported but not imported ----------------------------------------
    n_anchors = sum(1 for ln in sections.get("anchors", []) if re.match(r"\s*\d+\s+x1:", ln))
    if n_anchors:
        caveats.append(
            f"{n_anchors} support(s) are defined in Slide2 but were NOT imported. "
            f"XSLOPE's reinforce sheet can represent Slide2's tiebacks, soil nails and "
            f"geosynthetics (capacity, bond, plate and orientation); enter them there. "
            f"Without them THE FACTOR OF SAFETY WILL BE LOWER than Slide2's")

    n_forces = sum(1 for ln in sections.get("forces", []) if re.search(r"\bload:", ln))
    if n_forces:
        caveats.append(
            f"{n_forces} external load(s) (distributed/line loads) are defined in Slide2 "
            f"but were NOT imported — add them on the dloads or lloads sheet; the factor "
            f"of safety will differ")

    # Weak layers: a zero-thickness line with its own material, which Slide2's slip
    # surfaces can follow. Neither the line nor (unless a zone also uses it) its
    # material comes across.
    weak = []
    for ln in sections.get("weak layers", []):
        m = re.search(r"\bmat:\s*(\S+)", ln)
        if m and re.search(r"vertices:", ln):
            weak.append(display.get(m.group(1), m.group(1)))
    if weak:
        caveats.append(
            f"{len(weak)} weak layer(s) of material(s) "
            f"{', '.join(repr(n) for n in sorted(set(weak)))} are drawn in Slide2 as "
            f"zero-thickness lines. They were NOT imported, and a material used only by a "
            f"weak layer was not imported either. A weak layer usually controls the "
            f"critical surface, so XSLOPE's factor of safety will be higher than "
            f"Slide2's, possibly much higher. Model each one as a thin polygon of the "
            f"weak material")

    if str(md.get("advanced_options_type", "0")) == "2":
        method = {"0": "Duncan, Wright and Wong", "1": "Army Corps of Engineers",
                  "2": "Lowe and Karafiath", "3": "B-bar"}.get(
            str(md.get("advanced_options_rdd_method", "0")), "an unrecognized")
        has_dd = any(re.search(r"vertices:", ln) for ln in sections.get("drawdown line", []))
        caveats.append(
            f"this scenario is a Slide2 rapid drawdown analysis ({method} method"
            + (", with a drawdown line" if has_dd else "") + "). It was NOT imported: "
            "the model came across with its full-pool water table only, so XSLOPE solves "
            "the full-pool case, and its factor of safety will be higher than Slide2's, "
            "usually much higher. XSLOPE's rapid drawdown analysis is the Duncan, Wright "
            "and Wong three-stage method; set it up with the drawdown level as piezo "
            "line 2 and the undrained strength envelope (d, psi) on the mat sheet")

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

    if md.get("transient", "no") not in ("no", "", "0"):
        caveats.append(
            "this is a transient (time-dependent) analysis in Slide2; xslope imports a "
            "single state — check the water condition")

    # Probabilistic, sensitivity and back analyses are run settings on top of the
    # deterministic model; none changes the factor of safety the import solves.
    n_rv = sum(int(_fnum(m.group(1))) for ln in sections.get("material random vars", [])
               for m in [re.match(r"\s*num:\s*(\d+)", ln)] if m)
    if str(md.get("probability_analysis", "0")) == "1" or n_rv:
        caveats.append(
            "Slide2's probabilistic analysis settings"
            + (f" ({n_rv} material random variable(s))" if n_rv else "")
            + " were NOT imported. The deterministic factor of safety is not affected; "
              "for XSLOPE's reliability analyses, enter standard deviations in the mat "
              "sheet's sigma columns")
    if md.get("sensitivity analysis", "no").strip().lower() == "yes":
        caveats.append(
            "Slide2's sensitivity (or back analysis) settings were NOT imported. The "
            "deterministic factor of safety is not affected; XSLOPE runs these from "
            "xslope.sensitivity (sensitivity, back_analysis) or Studio")

    # Methods Slide2 was set to run (informational; xslope solves with its own).
    methods_val = int(_fnum(md.get("methods", 0)))
    named = [name for bit, name in _METHOD_BITS if methods_val & bit]
    known = sum(bit for bit, _ in _METHOD_BITS)
    if methods_val & ~known:
        named.append(f"other method code(s) {methods_val & ~known}")
    if named:
        sarma = (" XSLOPE has no Sarma method; Spencer and Morgenstern-Price are its "
                 "nearest (complete-equilibrium) methods."
                 if methods_val & _SARMA_BIT else "")
        if methods_val == _SARMA_BIT:
            caveats.append("Slide2 was set to run only Sarma's method." + sarma)
        else:
            caveats.append("Slide2 was set to run: " + ", ".join(named)
                           + " — solve with the matching xslope method for comparison."
                           + sarma)

    caveats.append(
        f"this model is in {units} units — xslope is unit-agnostic and imports the "
        f"numbers as they are, so results come back in the same system")

    slope_data = {
        "template_version": None,
        # Persist Slide2's declared unit system (md["units"], "metric"/"imperial"); the
        # normalizer folds "metric" -> "si" and anything unrecognized -> None.
        # time_unit stays None: Slide2 declares time_units and separate permeability
        # unit strings, but xslope imports SOLVED results here (a piezometric line / water
        # loads), not raw conductivity, so no time-bearing quantity we ingest carries a
        # declared time base (units plan phase 2, sec 2d).
        "unit_system": normalize_unit_system(units),
        "time_unit": None,
        "gamma_water": gamma_water,
        "tcrack_depth": tcrack_depth,
        "tcrack_water": tcrack_water,
        "k_seismic": k_seismic,
        "k_vertical": k_vertical,
        "max_depth": None,
        "num_slices": num_slices,
        "profile_lines": [],
        "polygons": polygons,
        "domain_polygon": domain_polygon,
        "ground_surface": ground_surface,
        "tcrack_surface": None,
        "materials": materials,
        "piezo_line": piezo_line,
        "piezo_line2": [],
        # The line's Type from the connected materials' Hu (see the water pass);
        # there is no second line.
        "piezo_phreatic": piezo_phreatic,
        "piezo_phreatic2": False,
        "circular": bool(circles),
        "circles": circles,
        "non_circ": non_circ,
        "dloads": dloads,
        "dloads2": [],
        "reinforce_lines": [],
        "reinforcement_lines": [],
        "pile_lines": [],
        "line_loads": [],
        "seepage_bc": {"specified_heads": [], "specified_fluxes": [], "exit_face": []},
        "seepage_bc2": {"specified_heads": [], "specified_fluxes": [], "exit_face": []},
        "has_seepage_bc2": False,
        "mesh": None,
        # The water table is the water definition; the engine measures the reservoir
        # off it at solve time (see the ponded-water note above).
        "water_loads": "auto",
    }

    # What the engine will derive, reported before it is run. Asking the derivation
    # itself -- rather than describing what an import once synthesised -- is what makes
    # the caveat and the solve the same calculation.
    derived = derive_water_loads(slope_data)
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
            f"({derived['peak']:.1f} pressure at the deepest point). Nothing was "
            f"written to the dloads sheet, and nothing should be added there by hand")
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
    a water table rather than as a load, so the imported model carries the mode
    cell that says so, and only a v22-or-later template has it (the writer refuses
    an older one rather than dropping the reservoir).

    Returns the caveat list from :func:`slide2_to_slope_data`. Read it — a clean
    return does not mean a complete model (a search-only scenario imports no
    failure surface).
    """
    from .fileio import save_slope_data_to_xlsx

    d = read_slide2(path)
    slope_data, caveats = slide2_to_slope_data(d, scenario)
    save_slope_data_to_xlsx(slope_data, out_path, template=template)
    return caveats
