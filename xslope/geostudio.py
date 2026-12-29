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

"""GeoStudio SLOPE/W (.gsz) import.

A .gsz is a ZIP holding the model as a single XML document (``GSIData`` root),
plus a mesh and — if the file was saved after solving — SLOPE/W's own results.
This module reads that XML and builds an xslope ``slope_data``:

  - read_gsz(path): parse the file into its raw entities (all analyses).
  - list_analyses(gsz): the analyses it contains, for the caller to choose from.
  - gsz_to_slope_data(gsz, analysis_id): build slope_data for ONE analysis,
    plus a list of caveats for anything that did not map cleanly.
  - import_gsz(path, template, out_path): the script route — parse and write an
    xslope .xlsx input file.
  - read_gsz_results(gsz, analysis_name): SLOPE/W's solved trial surfaces, when
    the file carries them. Not part of the model; used to compare answers.
  - read_gsz_seep(gsz, analysis_name): the pore-pressure field a parent SEEP/W
    analysis computed, as an xslope mesh + nodal u.

Unlike DXF, a .gsz is *semantically complete* — regions, materials and water
conditions already know what they are, so no layer-mapping wizard is needed. The
one thing the caller must choose is which analysis to import, because a single
.gsz commonly holds several (and they can differ in materials as well as in
slip-surface definition — see ``gsz_to_slope_data``).

Only what SLOPE/W and xslope have in common is imported -- regions, materials
(Mohr-Coulomb and undrained; SHANSEP as ``ratio``; S=f(depth) as ``cp``; Hoek-Brown as
``hb``; a shear-normal curve as ``hb`` where it is a Hoek-Brown envelope and as a fitted
``pow`` otherwise; bedrock and high strength as ``elastic``; the unsaturated friction
angle as ``phi_b``, with the suction cap as ``s_cap``), the piezometric surface (with
SLOPE/W's phreatic correction where the analysis applies it), Ru, water above ground, a
solved SEEP/W field, a spatial pore-pressure function (as a seepage field on the
function's points), a staged rapid drawdown (both piezometric surfaces and the drawdown
strengths), a separate unit weight above the water table, surcharges (vertical or
normal) and line loads, reinforcement and piles, the tension crack line, both seismic
coefficients, the analysis method and number of slices, SLOPE/W's search limits (as the
search window), and the solved critical surface: its circle (cut at SLOPE/W's entry and
exit points where the circle runs on past them), or, where the critical surface is not
a circle XSLOPE can build, the slip surface itself from SLOPE/W's saved slices.
Everything else is reported as a caveat rather than silently dropped: unsupported
strength models, unsupported pore-pressure options (B-bar), pore-air pressure and
suction strength from a water-content function, partial factors, the parts of a search
the window cannot hold, weak surfaces, a tension crack defined by an angle, a crack
line of varying depth, a staged pseudo-static analysis, sensitivity settings and the
finite element stress methods.
"""

import csv
import datetime
import io
import math
import os
import re
import struct
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
from shapely.geometry import LineString, MultiLineString, Point, Polygon
from shapely.ops import unary_union

from .fileio import (build_ground_surface_from_polygons, cp_from_layer_top,
                     main_sheet_cell)
from .mesh import ensure_ccw_elements, interpolate_at_point
from .units import GAMMA_W, require_gamma_water, units_check, normalize_unit_system
# Water geometry lives in a neutral module. material_above_ground_dload is used here
# for GeoStudio's SURCHARGE (a wedge of fill, priced the same way); derive_water_loads
# is what the import reports before the engine applies it. ponded_water_dload is no
# longer called from this module -- the reservoir is derived rather than synthesised --
# and is re-exported so `from xslope.geostudio import ponded_water_dload` keeps working.
from .water import (_y_on, derive_water_loads, material_above_ground_dload,
                    ponded_water_dload)


# Strength models SLOPE/W offers that xslope can represent (see _strength). Anything
# else is imported as a placeholder and flagged.
_SUPPORTED_MODELS = {"MohrCoulomb", "UndrainedPhiZero", "Bedrock", "SHANSEP", "SFnDepth"}

# Unit weight of water, used to infer the file's unit system (see _detect_units) and
# as the value assigned when a Metric GeoStudio file omits <UnitWaterWeight>.
# NOTE: GeoStudio's canonical metric gamma_w is 9.807, NOT xslope's SI 9.81
# (GAMMA_W["si"]). This vendor-specific value is kept deliberately so importing a
# GeoStudio file reproduces its own number bit-for-bit; only the Imperial value
# (62.4) coincides with xslope's canonical and is sourced from the single-source-of-
# truth. Detection tolerates the 0.003 gap either way (bands are +/- 0.15).
_GAMMA_W_METRIC = 9.807                   # kN/m3 -- GeoStudio vendor canonical
_GAMMA_W_IMPERIAL = GAMMA_W["imperial"]   # lb/ft3


def _water_loads_cell():
    """How a message names the Water loads cell: by its label, and by its address on
    the current template, which is the one an import is written into."""
    return f"Water loads cell ({main_sheet_cell('water_loads')})"


def _detect_units(gamma_water, declared=None):
    """The file's unit system.

    GeoStudio states it outright, in ``<Coordinates><EngCoords UnitSystem="...">``,
    so use that when it is there. Fall back to inferring it from the unit weight of
    water — the one quantity whose value is fixed by physics — for files that omit
    the attribute, and refuse to guess on anything else: silently assuming the wrong
    system would rescale an entire model.
    """
    if declared:
        d = declared.strip().lower()
        if d == "metric":
            return "metric"                   # kN/m3, m, kPa
        if d == "imperial":
            return "imperial"                 # lb/ft3, ft, psf
        raise ValueError(f"Unrecognized GeoStudio unit system {declared!r}.")
    if abs(gamma_water - _GAMMA_W_METRIC) < 0.15:
        return "metric"
    if abs(gamma_water - _GAMMA_W_IMPERIAL) < 1.0:
        return "imperial"
    raise ValueError(
        f"Cannot determine the unit system of this file: it declares none, and gives "
        f"the unit weight of water as {gamma_water:g}, which is neither "
        f"{_GAMMA_W_METRIC:g} (kN/m3) nor {_GAMMA_W_IMPERIAL:g} (lb/ft3)."
    )


def _text(node, tag, default=None):
    """Child element's text, treating GeoStudio's ``Missing="true"`` as absent."""
    if node is None:
        return default
    el = node.find(tag)
    if el is None or el.get("Missing") == "true" or el.text is None:
        return default
    return el.text.strip()


def _num(node, tag, default=None):
    v = _text(node, tag)
    if v is None or v == "":
        return default
    try:
        return float(v)
    except ValueError:
        return default


#: A probabilistic modifier's key, e.g. ``Materials[3].Applied.EffectiveCohesion``.
#: The bracketed number is the material's <ID>, not its position in the file.
_PROB_KEY_RE = re.compile(r"^\s*Materials\[(\d+)\]\.(.+?)\s*$")

#: A distribution expression, e.g. ``Normal(Mean=0,SD=1150,Min=-2000,Max=2000)``.
_PROB_FN_RE = re.compile(r"^\s*([A-Za-z]\w*)\s*\((.*)\)\s*$")


def _parse_prob_function(expr):
    """``("Normal", {"Mean": 0.0, "SD": 1150.0, ...})`` from a distribution expression.

    Returns ``(None, {})`` for anything that is not a ``Name(k=v,...)`` expression.
    Values that are not numbers are kept as their raw text, so an unrecognised
    distribution can still be NAMED in a caveat rather than silently dropped.
    """
    m = _PROB_FN_RE.match(expr or "")
    if not m:
        return None, {}
    params = {}
    for part in m.group(2).split(","):
        if "=" not in part:
            continue
        k, _, v = part.partition("=")
        v = v.strip()
        try:
            params[k.strip()] = float(v)
        except ValueError:
            params[k.strip()] = v
    return m.group(1), params


def _prob_modifiers(ss_node):
    """The <ProbabilisticModifiers> of one <SampleSettings>, parsed but uninterpreted.

    Each entry is ``{"key", "mat_id", "prop", "dist", "params", "corr_tag", "corr"}``.
    ``mat_id``/``prop`` are None for a key that does not name a material parameter (the
    schema also modifies loads and reinforcement), so the caller can report those rather
    than mistake them for a material's sigma.
    """
    out = []
    if ss_node is None:
        return out
    for mod in ss_node.findall("./ProbabilisticModifiers/Modifier"):
        key = _text(mod, "Key")
        entry = mod.find("Entry")
        if key is None or entry is None:
            continue
        dist, params = _parse_prob_function(entry.get("Function"))
        km = _PROB_KEY_RE.match(key)
        try:
            corr = float(entry.get("CorrelationCoefficient"))
        except (TypeError, ValueError):
            corr = None
        out.append({
            "key": key,
            "mat_id": int(km.group(1)) if km else None,
            "prop": km.group(2) if km else None,
            "dist": dist,
            "params": params,
            "corr_tag": entry.get("CorrelationTag"),
            "corr": corr,
        })
    return out


def read_gsz(path):
    """Parse a .gsz into its raw entities, without interpreting them.

    Returns a dict with the file's points, regions, materials, per-analysis
    material assignments, water conditions, piezometric surfaces and analyses.
    Coordinates are as-authored; no unit conversion is applied here.

    Raises ValueError if the file is not a readable GeoStudio project.
    """
    if not zipfile.is_zipfile(path):
        raise ValueError(f"{os.path.basename(path)} is not a GeoStudio .gsz "
                         f"(expected a ZIP archive).")
    zf = zipfile.ZipFile(path)
    names = zf.namelist()
    # The model lives in the one XML at the archive root; the per-analysis copies
    # in subfolders are snapshots written alongside results.
    root_xml = next((n for n in names if "/" not in n and n.lower().endswith(".xml")), None)
    if root_xml is None:
        raise ValueError(f"{os.path.basename(path)} contains no GeoStudio model XML.")
    try:
        root = ET.fromstring(zf.read(root_xml))
    except ET.ParseError as exc:
        raise ValueError(f"Could not parse the model XML in "
                         f"{os.path.basename(path)}: {exc}") from exc
    if root.tag != "GSIData":
        raise ValueError(f"{os.path.basename(path)} is not a GeoStudio project "
                         f"(XML root is <{root.tag}>, expected <GSIData>).")

    analyses = []
    for a in root.findall("./Analyses/Analysis"):
        aid = _text(a, "ID")
        if aid is None:
            continue
        parent = _text(a, "ParentID")
        # A transient analysis saves a result set per time step. Its SLOPE/W child
        # solves the slope at every one of them, so an imported model has to say WHICH.
        # Step 0 is the initial condition (inherited, t = 0); the listed steps follow it.
        times = [0.0]
        # Every time step by its number, saved or not: a result folder is named by
        # the step's number (003, 006, ... where only every third is saved), and so
        # is the step a SLOPE/W analysis on a transient run reads. Step 0 is the
        # start. A transient analysis that carries on from a transient parent starts
        # at <Start>, and its times (and its boundary functions) are on the clock of
        # the whole chain of analyses.
        start = _num(a.find("TimeIncrements"), "Start", None) or 0.0
        step_times = {0: start}
        for k, ts in enumerate(a.findall("./TimeIncrements/TimeSteps/TimeStep"), 1):
            if ts.get("ElapsedTime"):
                step_times[k] = float(ts.get("ElapsedTime"))
            if ts.get("Save") == "true" and ts.get("ElapsedTime"):
                times.append(float(ts.get("ElapsedTime")))
        # A transient run's length (seconds, GeoStudio's own time unit), which a
        # SEEP/W analysis brought across as XSLOPE's seepage model runs for.
        duration = _num(a.find("TimeIncrements"), "Duration", None)
        # An analysis names its geometry by <GeometryId>. GeoStudio puts no <ID> on the
        # <Geometry> element itself — the reference is POSITIONAL, 1-based, in document
        # order. A single-geometry file (the vast majority) always says GeometryId 1.
        gid = _text(a, "GeometryId")
        # Probabilistic sampling. SLOPE/W keeps the uncertainty on the ANALYSIS, not on
        # the material: <SampleSettings> names the sampling type and holds one <Modifier>
        # per uncertain parameter. The same material can therefore be deterministic in one
        # analysis of a file and probabilistic in another, which is why this is parsed here
        # and not alongside <Materials>.
        ss_node = a.find("SampleSettings")
        analyses.append({
            "id": int(aid),
            "name": _text(a, "Name", f"Analysis {aid}"),
            "kind": _text(a, "Kind", ""),
            "method": _text(a, "Method", ""),
            "parent": int(parent) if parent else None,
            "geometry_id": int(gid) if gid else None,
            "times": times,
            "duration": duration,
            "start": start,
            "step_times": step_times,
            "has_time_increments": a.find("TimeIncrements") is not None,
            # What a SEEP/W analysis solves for: WaterTransfer, and HeatTransfer or
            # AirTransfer where the run is coupled.
            "physics": dict(a.find("ComputedPhysics").attrib)
                       if a.find("ComputedPhysics") is not None else {},
            "sampling": _text(ss_node, "Type", "") or "",
            "trials": _num(ss_node, "NumMonteCarloTrials", None),
            "modifiers": _prob_modifiers(ss_node),
            # A sensitivity analysis's parameters: (key, range expression) pairs.
            "sensitivity": [(_text(m, "Key", ""), (m.find("Entry").get("Function") or "")
                             if m.find("Entry") is not None else "")
                            for m in (ss_node.findall("./SensitivityModifiers/Modifier")
                                      if ss_node is not None else [])],
        })

    # <Geometries> holds one <Geometry> PER geometry, in document order, keyed 1-based to
    # match the analyses' <GeometryId>. They must be kept SEPARATE, not merged: a file with
    # two geometries (e.g. the same embankment at two heights) reuses point and region IDs
    # across them — both number from 1 — so a single merged table lets the last geometry
    # parsed silently overwrite the first, and every analysis then resolves to whichever
    # geometry came last. gsz_to_slope_data picks the analysis's own geometry.
    geometries = {}
    for gidx, g in enumerate(root.findall("./Geometries/Geometry"), start=1):
        gpoints, gregions, gglines = {}, {}, {}
        for p in g.findall("./Points/Point"):
            # A deleted point keeps its ID slot but loses its coordinates
            # (<Point ID="4" /> — seen in the staged rapid-drawdown examples).
            # Skip it: nothing may reference it, and if something does, the
            # plain dict lookup downstream raises KeyError on the real culprit
            # instead of this parse dying on every orphaned slot.
            if p.get("X") is None or p.get("Y") is None:
                continue
            gpoints[int(p.get("ID"))] = (float(p.get("X")), float(p.get("Y")))
        gfloating = {}
        for r in g.findall("./Regions/Region"):
            ids = _text(r, "PointIDs")
            if ids:
                gregions[int(_text(r, "ID"))] = [int(i) for i in ids.split(",")]
                # A floating region lies inside another region, which is not cut
                # around it: a lens, or a circular opening drawn by its center and
                # one point on the circle.
                if (_text(r, "IsFloating", "") or "").lower() == "true":
                    gfloating[int(_text(r, "ID"))] = _text(r, "Kind", "") or "Floating"
        gthick = {}
        for ln in g.findall("./Lines/Line"):
            p1, p2 = _text(ln, "PointID1"), _text(ln, "PointID2")
            if p1 and p2:
                gglines[int(_text(ln, "ID"))] = (int(p1), int(p2))
                # The thickness SEEP/W meshes an interface on each side of the line
                # (<CWSide MeshThickness>, <CCWSide ...>), where it meshes one.
                sides = []
                for tag in ("CWSide", "CCWSide"):
                    el = ln.find(tag)
                    try:
                        sides.append(float(el.get("MeshThickness"))
                                     if el is not None else None)
                    except (TypeError, ValueError):
                        sides.append(None)
                if any(t is not None for t in sides):
                    gthick[int(_text(ln, "ID"))] = tuple(sides)
        # <Settings><Kind> is '3D' (or Axisymmetric, Plan, ...) for anything but the
        # plane-strain section a 2D analysis uses, which writes no Kind.
        geometries[gidx] = {"points": gpoints, "regions": gregions, "lines": gglines,
                            "floating": gfloating, "line_thickness": gthick,
                            "kind": _text(g, "Settings/Kind", "") or ""}

    # Flat, merged views for any caller that reads gsz["points"]/["regions"]/["lines"]
    # directly. For a single-geometry file these are the whole model; for a multi-geometry
    # one they are last-geometry-wins, which is exactly why gsz_to_slope_data does NOT use
    # them — it goes through gsz["geometries"] keyed by the analysis's GeometryId instead.
    points, regions, glines = {}, {}, {}
    for geom in geometries.values():
        points.update(geom["points"])
        regions.update(geom["regions"])
        glines.update(geom["lines"])

    materials = {}
    for m in root.findall("./Materials/Material"):
        ss = m.find("StressStrain")
        hyd = m.find("Hydraulic")
        # Keep the whole StressStrain block. WHICH field holds the strength depends on
        # the model: a MohrCoulomb material uses CohesionPrime/PhiPrime, but an
        # UndrainedPhiZero one puts its undrained shear strength in <Cohesion> and has
        # no PhiPrime at all. Reading only the drained fields silently yields a
        # zero-strength soil. The model-specific mapping happens in gsz_to_slope_data.
        strength = {c.tag: c.text for c in (ss if ss is not None else [])
                    if c.get("Missing") != "true" and c.text}
        materials[int(_text(m, "ID"))] = {
            "name": _text(m, "Name", "material"),
            "model": _text(m, "SlopeModel", ""),
            "color": _text(m, "Color", ""),
            "gamma": _num(ss, "UnitWeight", 0.0),
            "strength": strength,
            # SEEP/W side. The hydraulic model is a reference into <Functions>, not
            # inline: <Hydraulic KFnNum="1" VolWCFnNum="1"/>.
            "seep_model": _text(m, "SeepModel", ""),
            "kfn": int(hyd.get("KFnNum")) if (hyd is not None and hyd.get("KFnNum"))
                   else None,
            # Every attribute of <Hydraulic> as written: KSat, VolWC and Beta (m_v) on
            # a saturated-only material, KFnNum and VolWCFnNum on a saturated-
            # unsaturated one, KYXRatio and DipAngle/DipDirection for anisotropy,
            # InitPWP/UseInitPWP for an initial pore-water pressure.
            "hydraulic": dict(hyd.attrib) if hyd is not None else {},
        }

    # Conductivity functions: a shared library keyed by ID, each a table of
    # (matric suction, k) points. See _fit_vg for how they become xslope's model.
    kfns = {}
    for kfn in root.findall("./Functions/Material/Hydraulic/KFns/KFn"):
        kid = _text(kfn, "ID")
        if kid is None:
            continue
        pts = [(float(p.get("X")), float(p.get("Y")))
               for p in kfn.findall("./Points/Point")]
        if pts or _text(kfn, "Function"):
            kfns[int(kid)] = {"name": _text(kfn, "Name", ""), "points": pts,
                              "function": _text(kfn, "Function", "") or "",
                              "estimate": _text(kfn, "Estimate", "") or ""}

    # Water-content functions, the same way: (matric suction, volumetric water
    # content) points, or a closed form (Van_Genuchten, Fredlund_Xing) whose
    # parameters are in <Function>. Either carries Beta, the soil's compressibility
    # m_v, in its <Function> string.
    vwcfns = {}
    for fn in root.findall("./Functions/Material/Hydraulic/VolWCFns/VolWCFn"):
        fid = _text(fn, "ID")
        if fid is None:
            continue
        vwcfns[int(fid)] = {
            "name": _text(fn, "Name", ""), "function": _text(fn, "Function", "") or "",
            "estimate": _text(fn, "Estimate", "") or "",
            "points": [(float(p.get("X")), float(p.get("Y")))
                       for p in fn.findall("./Points/Point")]}

    # Hydraulic boundary functions: a total head, pressure head or flux against time
    # (seconds), as Spline(...) or Step(...) through (time, value) points. A boundary
    # condition names one by number (HydHeadvsTimeFnNum=1, HydUnitFluxFnNum=2, ...).
    boundfns = {}
    for fn in root.findall("./Functions/Boundary/Hydraulic/BoundFns/BoundFn"):
        fid = _text(fn, "ID")
        if fid is None:
            continue
        boundfns[int(fid)] = {
            "name": _text(fn, "Name", ""), "function": _text(fn, "Function", "") or "",
            "points": [(float(p.get("X")), float(p.get("Y")))
                       for p in fn.findall("./Points/Point")]}

    # Material functions: a shared library of (x, y) tables keyed by ID, which a
    # material names by number -- SHANSEP's OCR against elevation (OCRFnNum) and its
    # undrained strength against vertical effective stress (ShearVerticalFnNum).
    # <Function> holds the fit and its input/output, e.g. Spline(OutputParam=
    # OverconsolidationRatio,InputParam=Y,...).
    mfns = {}
    for fn in root.findall("./Functions/Material/Fn2Ds/Fn2D"):
        fid = _text(fn, "ID")
        if fid is None:
            continue
        pts = [(float(p.get("X")), float(p.get("Y")))
               for p in fn.findall("./Points/Point")]
        mfns[int(fid)] = {"name": _text(fn, "Name", ""),
                          "function": _text(fn, "Function", ""), "points": pts}

    # Spatial Mohr-Coulomb's functions. A material whose <SlopeCohesionModel> (or Phi,
    # or Weight) is "Function" names one of these curves by <CohesionFnNum>: the value
    # against one coordinate, InputParam=X or Y. "Spatial Function" names a Fn3D by
    # <CohesionSpatialFnNum>: the value over (x, y), its points stored as X, Y, Z.
    # A ShearNormalFn material's curve is a StrengthFn: shear strength against normal
    # stress, named by <StrengthFnNum>.
    sfns = {}
    for kind in ("CohesionFn", "PhiFn", "WeightFn", "StrengthFn"):
        for fn in root.findall(f"./Functions/Material/StressStrain/{kind}s/{kind}"):
            fid = _text(fn, "ID")
            if fid is None:
                continue
            expr = _text(fn, "Function", "") or ""
            inp = re.search(r"InputParam=(\w+)", expr)
            sfns[(kind, int(fid))] = {
                "name": _text(fn, "Name", ""), "function": expr,
                "input": inp.group(1) if inp else None,
                "points": [(float(p.get("X")), float(p.get("Y")))
                           for p in fn.findall("./Points/Point")]}
    fn3ds = {}
    for fn in root.findall("./Functions/Func3Ds/Fn3D"):
        fid = _text(fn, "ID")
        if fid is None:
            continue
        # SLOPE/W also stores the mesh it interpolates a function on: <Nodes> (the
        # first slot empty, so the 1-based element IDs index the list directly) and
        # <Elements>, quadrilaterals and triangles through the points. Not every file
        # writes it.
        fn3ds[int(fid)] = {
            "name": _text(fn, "Name", ""), "output": _text(fn, "OutputType", ""),
            "model": _text(fn, "Model", ""),
            "points": [(float(p.get("X")), float(p.get("Y")), float(p.get("Z")))
                       for p in fn.findall("./Points/Points_")],
            "nodes": [(float(n.get("X")), float(n.get("Y")))
                      if n.get("X") is not None and n.get("Y") is not None else None
                      for n in fn.findall("./Nodes/Nodes_")],
            "elements": [[int(i) for i in e.get("ID").split(",") if i.strip()]
                         if e.get("ID") else None
                         for e in fn.findall("./Elements/Elements_")]}

    # Boundary-condition library. The hydraulic ones encode their type in an
    # expression string, e.g. HydHeadvsTime(Variability=Constant,Value=8) or
    # HydTotalFlux(Variability=Constant,Value=0,Review=true).
    bcs = {}
    for bc in root.findall("./BCs/BC"):
        expr = bc.get("Hydraulic")
        if not expr:
            continue                       # displacement/air/contaminant BC — not ours
        bcs[int(bc.get("ID"))] = {"name": bc.get("Name", ""), "expr": expr}

    # Region -> material is defined PER ANALYSIS, in <Contexts>, not on the region.
    # The same geometry can therefore carry different soils in different analyses.
    # Hydraulic BCs are attached the same way, keyed by geometry item.
    contexts, hyd_bcs, context_tags, line_sides, barriers = {}, {}, {}, {}, {}
    for c in root.findall("./Contexts/Context"):
        aid = int(_text(c, "AnalysisID"))
        # What else the analysis hangs on its geometry, by tag, with how many items:
        # impervious barriers (GeometryUsesWaterIBs), interface materials on a line's
        # sides (CW/CCWLineSideUsesMaterials), thermal and gas boundaries.
        context_tags[aid] = {ch.tag: len(list(ch)) for ch in c
                             if ch.tag not in ("AnalysisID", "IsDefined")}
        assign = {}
        for gum in c.findall("./GeometryUsesMaterials/GeometryUsesMaterial"):
            m = re.match(r"Regions-(\d+)$", gum.get("ID", ""))
            if m and gum.get("Entry"):
                assign[int(m.group(1))] = int(gum.get("Entry"))
        contexts[aid] = assign
        # The material SEEP/W puts on each side of a line, as an interface: line ID ->
        # material ID, for its clockwise side (the right-hand side going from the
        # line's first point to its second) and its counterclockwise side.
        line_sides[aid] = {
            side: {int(e.get("ID")): int(e.get("UsesID"))
                   for e in c.findall(f"./{tag}s/{tag}")
                   if (e.get("ID") or "").isdigit() and (e.get("UsesID") or "").isdigit()}
            for side, tag in (("cw", "CWLineSideUsesMaterial"),
                              ("ccw", "CCWLineSideUsesMaterial"))}
        # The lines that hold an impervious barrier.
        barriers[aid] = sorted(
            int(m.group(1)) for e in c.findall("./GeometryUsesWaterIBs/GeometryUsesWaterIB")
            for m in [re.match(r"Lines-(\d+)$", e.get("ID", ""))] if m)
        applied = []
        for g in c.findall("./GeometryUsesHydraulicBCs/GeometryUsesHydraulicBC"):
            gid, entry = g.get("ID", ""), g.get("Entry")
            if entry:
                applied.append((gid, int(entry)))
        hyd_bcs[aid] = applied

    water = {}
    for w in root.findall("./WaterItems/WaterItem"):
        entry = w.find("Entry")
        rinfo, iinfo = entry.find("ResultInputInfo"), entry.find("InitialInputInfo")
        path_el = rinfo.find("Path") if rinfo is not None else None
        ipath_el = iinfo.find("Path") if iinfo is not None else None
        water[int(_text(w, "AnalysisID"))] = {
            "gamma_water": _num(entry, "UnitWaterWeight", _GAMMA_W_METRIC),
            "option": _text(rinfo, "Option", "None"),
            # The function a 3DFunction option reads, e.g. "3DFns-1" for Fn3D ID 1.
            "data": _text(rinfo, "DataGGID", ""),
            # Which of the parent's saved steps a Parent option reads: the path's
            # last field, a step number, '(last)' or '(all)'.
            "path": path_el.get("path", "") if path_el is not None else "",
            # A transient SEEP/W analysis's initial condition: 'Parent' (its parent's
            # result), 'InitialPiezoSurface' (a water table), or none.
            "initial": _text(iinfo, "Option", "") or "",
            "initial_path": ipath_el.get("path", "") if ipath_el is not None else "",
            "initial_piezo": [[(float(p.get("X")), float(p.get("Y")))
                               for p in ps.findall("./Points/Pt")
                               if p.get("X") is not None and p.get("Y") is not None]
                              for ps in entry.findall(
                                  "./InitialPiezometricSurfaces/InitialPiezometricSurface")],
            # The suction cap above each starting water table (<CapSuction>true and
            # <MaxSuction>), or None where suction rises hydrostatically.
            "initial_caps": [(_num(ps, "MaxSuction", None)
                              if (_text(ps, "CapSuction", "") or "").lower() == "true"
                              else None)
                             for ps in entry.findall(
                                 "./InitialPiezometricSurfaces/InitialPiezometricSurface")],
        }

    # Reinforcement product library (top level, shared across analyses).
    reinforcements = {}
    for rf in root.findall("./Reinforcements/Reinforcement"):
        rid = _text(rf, "ID")
        if rid is None:
            continue
        # The tensile capacity is <Tensile> in GeoStudio 2025.2 files, which write the
        # plate capacity beside it as <PlateCapacity>. An earlier 2025 build wrote one
        # <TensileCapacity> and no plate capacity: SLOPE/W's own Tie-Back Wall example
        # comes both ways, and its 2025.2 copy carries <Tensile> and <PlateCapacity>
        # both equal to the older file's <TensileCapacity>, with the same solved factor
        # of safety. So the older tag is the same capacity, and stands for the plate
        # capacity too when the file gives none.
        tensile = _num(rf, "Tensile", None)
        old_tag = tensile is None and _num(rf, "TensileCapacity", None) is not None
        if old_tag:
            tensile = _num(rf, "TensileCapacity", 0.0)
        plate = _num(rf, "PlateCapacity", None)
        plate_from_tensile = old_tag and plate is None
        reinforcements[int(rid)] = {
            "name": _text(rf, "Name", ""),
            "type": _text(rf, "Type", ""),                 # Nail | Geosynthetic | Anchor | ...
            "tensile": tensile or 0.0,
            "plate": (tensile if plate_from_tensile else plate) or 0.0,
            "capacity_tag": "TensileCapacity" if old_tag else "Tensile",
            "plate_from_tensile": plate_from_tensile,
            "pullout": _num(rf, "PulloutResistance", 0.0),
            "spacing": _num(rf, "Spacing", None),          # out-of-plane, None = per metre
            # GeoStudio writes a field only when it differs from the default, and
            # these four defaults are measured from SLOPE/W's own files: no <Type> is
            # an Anchor ("Reinforcement with Anchors" has no <Type> on any of its four
            # products, which carry the anchor-only BondLength and BondDiameter); no
            # <ForceDistribution> is Distributed (that file's "Distributed load"
            # analysis uses the product with no tag, its "Concentrated load" analysis
            # the one tagged Concentrated); no <FofSDependent> is No.
            "distribution": _text(rf, "ForceDistribution", "") or "Distributed",
            "fofs_dependent": (_text(rf, "FofSDependent", "") or "").strip().lower()
                              == "true",
            # A geosynthetic's load orientation: 0 (the default) along the bar, 1
            # along the slice base, anything between, in between (Slope Stability
            # Modeling, section 7.2.1).
            "orientation": _num(rf, "ForceOrientation", None),
            # An anchor's, nail's or pile's shear force. GeoStudio 2025.2 files write
            # it as <Shear>; earlier versions (GSIData Version 11.08 and before) write
            # the same value as <ShearForce>, as they write the tensile capacity under
            # its older name above.
            "shear": _num(rf, "Shear", _num(rf, "ShearForce", None)),
            "shear_option": _text(rf, "ShearOption", ""),
            # The ALTERNATIVE pullout law, and xslope's Adhesion/Delta columns:
            # bond from soil adhesion + friction on the interface, growing with the
            # effective overburden. GeoStudio states the interface strength per unit
            # AREA, tau = a + sigma'v*tan(delta) (Slope Stability Modeling, Eq. 67),
            # and multiplies it by a length measure xi to get force per unit length
            # (Eq. 65): for a geosynthetic xi = SurfaceAreaFactor (default 2, both
            # faces), for an anchor or nail xi = pi*BondDiameter (Eq. 69). Which law
            # is in force is CalculatedPulloutResistance -- a product may carry both
            # a constant PulloutResistance and the interface pair.
            "adhesion": _num(rf, "InterfaceAdhesion", None),
            "shear_angle": _num(rf, "InterfaceShearAngle", None),
            "calculated_pullout": (_text(rf, "CalculatedPulloutResistance", "")
                                   or "").strip().lower() == "true",
            "surface_area_factor": _num(rf, "SurfaceAreaFactor", None),
            "bond_diameter": _num(rf, "BondDiameter", None),
            "bond_length": _num(rf, "BondLength", None),
        }

    stability = {}
    for s in root.findall("./StabilityItems/StabilityItem"):
        entry = s.find("Entry")
        if entry is None:
            continue
        seis = entry.find("Seismic")
        kh = seis.get("Horizontal") if seis is not None else ""
        kv = seis.get("Vertical") if seis is not None else ""
        uses = {}
        for mu in entry.findall("./MaterialUsesPiezs/MaterialUsesPiez"):
            if mu.get("ID") and mu.get("UsesID"):
                uses[int(mu.get("ID"))] = int(mu.get("UsesID"))

        # Entry/DataPoints is a LOCAL point list for this analysis, numbered from 1.
        # The tension crack, surcharges and reinforcement lines all index into it —
        # NOT into the geometry's point table.
        local = {}
        for d in entry.findall("./DataPoints/DataPoint"):
            if d.get("Number") and d.get("X") is not None:
                local[int(d.get("Number"))] = (float(d.get("X")), float(d.get("Y")))

        # Piezometric surfaces. They index this analysis's LOCAL DataPoints -- the same
        # list the tension crack, surcharges and reinforcement index -- NOT the shared
        # geometry <Points> table. Reading them against the geometry is silent nonsense:
        # in one verification model it produced a water table that doubled back on
        # itself, and pore pressures low enough to lift the factor of safety by 10%.
        # Each surface also says how much of the suction above it counts toward a
        # material's unsaturated strength: with <CapSuction>true, at most <MaxSuction>.
        # That is xslope's s_cap, on every material that reads the surface; the friction
        # angle the suction acts through is the material's own <UnsatPhiB> (phi_b).
        piezo = {}
        suction_caps = {}
        for ps in entry.findall("./PiezometricSurfaces/PiezometricSurface"):
            pid = _text(ps, "ID")
            if pid is None:
                continue
            ids = [int(dp.text) for dp in ps.findall("./DataPoints/DataPoint") if dp.text]
            piezo[int(pid)] = [local[i] for i in ids if i in local]
            if (_text(ps, "CapSuction", "") or "").lower() == "true":
                suction_caps[int(pid)] = _num(ps, "MaxSuction", None)   # None: not given

        tc = entry.find("TensionCrack")
        tcrack = None
        if tc is not None:
            ids = [int(d.text) for d in tc.findall("./DataPoints/DataPoint") if d.text]
            # A bare <TensionCrack><UnitWaterWeight/> is not a crack. A crack defined
            # by an angle has an option and no points.
            if ids or _text(tc, "TensionOption"):
                tcrack = {
                    "option": _text(tc, "TensionOption", ""),
                    "pct_water": _num(tc, "PctFilledWithWater", 0.0),
                    "angle": _num(tc, "Angle", None),
                    "coords": [local[i] for i in ids if i in local],
                }

        surcharges = []
        for sc in entry.findall("./Surcharges/Surcharge"):
            ids = [int(d.text) for d in sc.findall("./DataPoints/DataPoint") if d.text]
            coords = [local[i] for i in ids if i in local]
            if len(coords) >= 2:
                # <Direction>Normal</Direction> loads normal to the ground; without
                # it, GeoStudio's default, the load is vertical.
                surcharges.append({"pressure": _num(sc, "Pressure", 0.0),
                                   "coords": coords,
                                   "direction": _text(sc, "Direction", "") or ""})

        # Line loads. The point is the local DataPoint with the same ID; the direction is
        # a trend/plunge pair — plunge is the angle BELOW horizontal, trend picks which
        # way along x. xslope wants an angle measured counter-clockwise from +x, so a
        # plunge of 90 (straight down) becomes -90, which is xslope's own default.
        line_loads = []
        for lp_ in entry.findall("./LineLoadPoints/LineLoadPoint"):
            pid = _text(lp_, "ID")
            ll = lp_.find("LineLoad")
            if pid is None or ll is None or int(pid) not in local:
                continue
            value = _num(ll, "Value", 0.0)
            d = ll.find("Direction")
            plunge = float(d.get("Plunge")) if (d is not None and d.get("Plunge")) else 90.0
            trend = float(d.get("Trend")) if (d is not None and d.get("Trend")) else 0.0
            angle = -plunge if abs(trend) < 90 else -(180.0 - plunge)
            x, y = local[int(pid)]
            # A value of zero or less is kept, and named by gsz_to_slope_data.
            line_loads.append({"x": x, "y": y, "P": value, "angle": angle,
                               "label": f"Line load {pid}"})

        reinf_lines = []
        for rl in entry.findall("./ReinforcementLines/ReinforcementLine"):
            p1, p2 = rl.get("Point1Id"), rl.get("Point2Id")
            if not (p1 and p2):
                continue
            a, b = local.get(int(p1)), local.get(int(p2))
            if a and b:
                reinf_lines.append({"reinforcement": int(rl.get("Reinforcement") or 0),
                                    "p1": a, "p2": b,
                                    "on_ground": rl.get("OnGroundSurface") == "true"})

        # Analysis switches, e.g. <IsPiezPhreatic> (SLOPE/W's phreatic correction on
        # the piezometric surfaces) and <IsRapidDrawdown> (its staged rapid drawdown).
        # GeoStudio writes a switch only when it is on. <SideFunction> (the interslice
        # function) carries its setting in attributes, kept whole.
        control = {c.tag: (c.text or "").strip() for c in entry.findall("./Control/*")}
        side_fn = entry.find("./Control/SideFunction")

        # Ru and B-bar, per material ID. Each is read by SLOPE/W only under its own
        # water option (Ru; PiezoSurfaceBbar or Bbar), and GeoStudio keeps the table
        # on analyses that use neither -- often with empty values. B-bar's 'IsIncluded'
        # marks a material whose weight drives the excess pressure ("Add weight").
        ru = {}
        for p in entry.findall("./MaterialUsesRuParams/MaterialUsesRuParam"):
            pid, e = _text(p, "ID"), p.find("Entry")
            if pid and e is not None:
                ru[int(pid)] = (e.get("Function") or "").strip()
        bbar = {}
        for p in entry.findall("./MaterialUsesBBarParams/MaterialUsesBBarParam"):
            pid, e = _text(p, "ID"), p.find("Entry")
            if pid and e is not None:
                bbar[int(pid)] = {"bbar": (e.get("Function") or "").strip(),
                                  "add_weight": e.get("IsIncluded") == "true"}

        stability[int(_text(s, "AnalysisID"))] = {
            "k_seismic": float(kh) if kh else 0.0,
            "k_seismic_v": float(kv) if kv else 0.0,
            "material_piezo": uses,          # material ID -> piezometric surface ID
            "piezo": piezo,                  # piezometric surface ID -> [(x, y), ...]
            "suction_caps": suction_caps,    # surface ID -> MaxSuction, where CapSuction
            "points": local,
            "tcrack": tcrack,
            "surcharges": surcharges,
            "reinf_lines": reinf_lines,
            "line_loads": line_loads,
            "control": control,              # analysis switches: tag -> text
            "side_function": dict(side_fn.attrib) if side_fn is not None else None,
            # Weak surfaces: lines a slip surface follows where it reaches them,
            # with the strength of the material each names.
            "weak_surfaces": [
                {"material": int(_num(ws, "MaterialId", -1)),
                 "points": [(float(p.get("X")), float(p.get("Y")))
                            for p in ws.findall("./Points/Pt")
                            if p.get("X") is not None and p.get("Y") is not None]}
                for ws in entry.findall("./WeakSurfaces/WeakSurface")],
            "reinf_sets": len(entry.findall("./ReinforcementSets/*")),
            # SLOPE/W's slice count, written only when it is not the default, 30
            "slices": _num(entry.find("SlipSurface"), "NumberOfSlicesPerSlip", None),
            "phreatic": control.get("IsPiezPhreatic", "").lower() == "true",
            "rapid_drawdown": control.get("IsRapidDrawdown", "").lower() == "true",
            "ru": ru,                        # material ID -> Ru (as written)
            "bbar": bbar,                    # material ID -> {'bbar', 'add_weight'}
            # Everything GeoStudio put on this analysis, so gsz_to_slope_data can
            # report anything it does not import instead of dropping it in silence.
            "elements": [c.tag for c in entry],
        }

    # GeoStudio declares its unit system rather than leaving it to be inferred.
    eng = root.find("./Coordinates/EngCoords")
    unit_system = eng.get("UnitSystem") if eng is not None else None

    # Partial factor sets (Eurocode 7 design approaches), shared by the analyses, which
    # name the one they apply by <Control><DesignFactorID>. Each factor is a key and a
    # favorable and an unfavorable value, either of which may be blank.
    design_factors = {}
    for ds in root.findall("./DesignFactors/DesignFactors_"):
        did = _text(ds, "ID")
        if did is None:
            continue
        factors = []
        for f in ds.findall("./Factors/Factors_"):
            e = f.find("Entry")
            factors.append((_text(f, "Key", ""),
                            (e.get("Favorable") or "").strip() if e is not None else "",
                            (e.get("Unfavorable") or "").strip() if e is not None else ""))
        design_factors[int(did)] = {"name": _text(ds, "Name", f"design factors {did}"),
                                    "factors": factors}

    return {
        "path": str(path), "zip": zf, "analyses": analyses, "points": points,
        "regions": regions, "lines": glines, "geometries": geometries,
        "materials": materials,
        "contexts": contexts, "water": water,
        "stability": stability, "kfns": kfns, "mfns": mfns, "sfns": sfns,
        "fn3ds": fn3ds, "bcs": bcs, "vwcfns": vwcfns, "boundfns": boundfns,
        "hyd_bcs": hyd_bcs, "context_tags": context_tags,
        "line_sides": line_sides, "barriers": barriers,
        "reinforcements": reinforcements,
        "unit_system": unit_system, "design_factors": design_factors,
    }


# Every element GeoStudio can hang on a stability analysis that the import knows. Each
# is imported, carries nothing xslope needs (a solver setting, or a list the other
# entries index into), or is named in a caveat of its own by gsz_to_slope_data. THE
# POINT of the table is that it is exhaustive: an element that is not in it at all is
# reported as unrecognized rather than ignored, so a GeoStudio feature we have never
# seen can never silently change someone's answer.
_ENTRY_ELEMENTS = {
    # --- imported ---
    "Seismic": None,
    "PiezometricSurfaces": None,
    "MaterialUsesPiezs": None,
    "TensionCrack": None,
    "Surcharges": None,
    # --- carries nothing xslope needs ---
    "DataPoints": None,            # the local point list the others index into
    "LambdaSettings": None,        # solver setting
    "IterationControls": None,
    "UnderRelaxationCriteria": None,
    "Convergence": None,
    "InitialInputInfo": None,
    "ResultInputInfo": None,
    "SlipSurface": None,           # the search: imported as the search window
    "ReinforcementLines": None,
    "LineLoadPoints": None,
    "Control": None,               # switches; each is checked against _CONTROL_HANDLED
    "MaterialUsesRuParams": None,  # read with the water option that uses them
    "MaterialUsesBBarParams": None,
    # A reinforcement set lays out reinforcement lines (a start and end point, a
    # direction, a length, a count and a spacing). Every line it generates is in
    # <ReinforcementLines> too, and imports from there; the set is named on its own.
    "ReinforcementSets": None,
    # --- load-bearing, NOT imported, and named on their own ---
    "WeakSurfaces": None,
}

# The <Control> switches gsz_to_slope_data acts on: the phreatic correction and a
# staged rapid drawdown are both imported; a set of partial factors, the interslice
# function and a staged pseudo-static analysis are each named in a caveat. Any other
# switch is reported as unrecognized, the same as an unknown element.
_CONTROL_HANDLED = {"IsPiezPhreatic", "IsRapidDrawdown", "DesignFactorID",
                    "SideFunction", "StagedPseudoStaticAnalysis"}

# SLOPE/W's <Method> -> xslope's LEM method, the main sheet's LEM method cell. Each is
# the same method by name and formulation. SLOPE/W's Morgenstern-Price uses a half-sine
# interslice function unless the analysis sets another (<SideFunction>), as xslope's
# mprice does. Its Corps of Engineers #2 inclines the interslice force with the ground
# surface, as xslope's corps does; the verification manual reports Zhu's four-layer
# slope, whose analysis says CorpsOfEng2, as "Corp#2".
_LEM_METHOD = {
    "Morgenstern-Price": "mprice", "Spencer": "spencer", "Bishop": "bishop",
    "Janbu": "janbu", "Ordinary": "oms", "CorpsOfEng2": "corps",
    "Lowe-Karafiath": "lowe",
}
# SLOPE/W's finite element stress methods: the factor of safety from a parent SIGMA/W
# or QUAKE/W analysis's stresses, not from limit equilibrium.
_FE_METHODS = {"FE_Sigma": "SIGMA/W", "FE_QuakeStatic": "QUAKE/W",
               "FE_QuakeDynamic": "QUAKE/W"}
# The number of slices SLOPE/W divides a slip surface into when <SlipSurface> has no
# <NumberOfSlicesPerSlip>: on the files without one, the critical slips SLOPE/W saved
# have 30 columns (median 31, where a column boundary falls at a geometry break).
_SLOPEW_SLICES = 30

# How GeoStudio says the tension crack is defined. 'Surface' means "by the line whose
# points follow", which is the form xslope can convert; 'Line' is the same crack line
# under its older name (the corpus copy of Zhu and Lee's slope says 'Line' where the
# 2025.2 copy of the same model says 'Surface'). 'Angle' (a crack wherever a column's
# base is steeper than the angle) has no xslope equivalent and is named. A crack that
# is switched OFF has NO <TensionOption> at all -- but GeoStudio keeps its geometry, so
# the presence of a crack line means nothing on its own. Anything else is reported.
_TCRACK_OPTIONS = {"Surface", "Line"}

# SLOPE/W's SlipOrigSearchMethod, in the solved results: the search that produced each
# trial surface. Read off SLOPE/W's own verification files by pairing each analysis's
# <SlipSurface><Option> with the codes in its slip_surface.csv. Every analysis carries
# a single code on all its rows, and each option always the same code:
#
#   1  GridAndRadius     4  Block                      7  Automatic (auto-locate)
#   2  FullySpecified    5  entry and exit, the        6  FromOther: the parent
#                           default (no <Option>)         analysis's surface
#
# 1 and 5 search circles. 2 and 4 are not circles at all -- though SLOPE/W still writes
# a center and radius for them, a circle FITTED to the surface, which is the trap. 7 is
# not taken either. 6 inherits the parent's surface, so it is whatever the parent's
# search was: read_gsz_results looks the parent up (_search_option) rather than count
# a 6 as a circle -- Tandjiria's reinforced block analyses are 6s with a Block parent.
_SEARCH_KIND = {"1": "circle", "5": "circle", "2": "specified", "4": "block",
                "7": "automatic"}

# The same, by the analysis's <SlipSurface><Option>, for a 6 (by its parent's) and for
# older files (AppVersion 11.4 in the vendor's set), which write no SlipOrigSearchMethod
# column at all and name the radius column SlipRadius rather than SlipRadiusX. None is
# the default entry-and-exit search, which GeoStudio writes as no <Option>.
_OPTION_KIND = {"GridAndRadius": "circle", None: "circle", "FullySpecified": "specified",
                "Block": "block", "Automatic": "automatic"}

# How a caveat names a surface that is not a circle, by its kind. 'optimized' is the
# surface SLOPE/W's optimization makes out of the critical one (see read_gsz_results).
_SURFACE_WORDS = {
    "block": "a block surface",
    "specified": "a fully specified surface",
    "automatic": "a surface from SLOPE/W's automatic search",
    "optimized": "an optimized surface",
    "axis": "a surface of a search about a moment axis, whose saved slices are not "
            "one circle",
    "unknown": "a surface from a search XSLOPE does not recognize",
}


def list_analyses(gsz):
    """The analyses in a parsed .gsz: ``[{'id','name','kind','method'}, ...]``.

    A .gsz routinely bundles several (a base case plus variants). They can differ
    in materials, not just in slip surface, so the caller must pick one.
    """
    return list(gsz["analyses"])


# StressStrain fields that belong to SIGMA/W's stress-strain models (stiffness, Cam
# clay, Hoek-Brown inputs GeoStudio writes as placeholders) rather than to a SLOPE/W
# strength. Every material carries some of them whatever its SlopeModel.
_STRESS_STRAIN_FIELDS = {
    "UnitWeight", "ResponseType", "Rf", "OCRatio", "ConsolLambda", "OCKappa",
    "InitVoidRatio", "YieldSurfaceShape", "LimitOfAnisotropy",
    "RateOfAnisotropyEvolution", "YoungsPrimeModulus", "EffectivePoissonsRatio",
    "EPrimeModulusXPrime", "EffectivePoissonsRatioXPrime", "EPrimeModulusYPrime",
    "EffectivePoissonsRatioYPrime", "ShearModulusXYPrime", "JointEffectiveCohesion",
    "IntactRockParam", "GeologicalStrengthIndex", "DisturbanceFactor",
    "MaxConfiningStress", "UseTensileStrength",
    # Unsaturated strength and pore-air pressure: each imported or reported on its
    # own in gsz_to_slope_data, for every model.
    "SlopeSuctionModel", "UnsatPhiB", "PoreAirPressure",
    "ShearAnisoFnNum",          # reported on its own, for every model
    "DryWeight", "SlopeUseUnitWeightAboveWT",   # the unit weight above the water table
}

# The fields each mapped strength model reads, plus the ones GeoStudio leaves behind
# from a material's earlier model (a SHANSEP material keeps its old CohesionPrime and
# PhiPrime; its manual and its results show they play no part). Anything else on one
# of these materials is reported by name rather than ignored -- SLOPE/W's S=f(depth)
# has an optional maximum strength, and no file we have seen writes it.
_MODEL_FIELDS = {
    "SHANSEP": {"TauSigmaRatio", "SlopeUndrainedStrengthModel",
                "NCUndrainedStrengthRatio", "SHANSEPExponent", "OCRFnNum",
                "ShearVerticalFnNum", "CohesionPrime", "PhiPrime", "Cohesion"},
    "SFnDepth": {"CTopOfLayer", "CRateOfIncrease", "CohesionPrime", "PhiPrime"},
    # TauSigmaRatio is SHANSEP's, left behind on a material switched to Spatial
    # Mohr-Coulomb: SLOPE/W's own example carries it and its results ignore it.
    # SLOPE/W's Hoek-Brown reads the rock fields the other models leave as SIGMA/W
    # placeholders; HoekBrownMB and HoekBrownS are its original (a = 0.5) form.
    "HoekBrown": {"UniaxialCompressiveStrength", "IsHoekBrownDerivedCalc",
                  "HoekBrownMB", "HoekBrownS"},
    # A shear-normal material keeps the c' and phi' of its earlier model; the curve
    # alone gives its strength (the power-curve fit to the curve alone reproduces
    # SLOPE/W's answers on its Material Model Shear Normal example).
    "ShearNormalFn": {"StrengthFnNum", "CohesionPrime", "PhiPrime"},
    "MohrCoulombSpatial": {"TauSigmaRatio", "CohesionPrime", "PhiPrime",
                           "SlopeCohesionModel",
                           "SlopePhiModel", "SlopeWeightModel", "CohesionFnNum",
                           "PhiFnNum", "WeightFnNum", "CohesionSpatialFnNum",
                           "PhiSpatialFnNum", "WeightSpatialFnNum"},
}


def _strength(src, mfns=None, sfns=None, fn3ds=None):
    """``(fields, notes, from_top)`` for one GeoStudio material, by its SlopeModel.

    ``fields`` updates the xslope material (option, c, phi, cp); ``notes`` are its
    caveats; ``from_top`` is True when r_elev is the top of the material's own layer,
    which the caller sets once the zones are built.

    Which field holds the strength depends on the model, and getting this wrong is
    silent: a MohrCoulomb material carries CohesionPrime/PhiPrime, but an
    UndrainedPhiZero one carries its undrained shear strength in <Cohesion> and has no
    PhiPrime at all. Reading the drained fields regardless hands back c = 0, phi = 0 —
    a soil with no strength, and a factor of safety near zero, with nothing to say so.

    Two SLOPE/W models map onto XSLOPE's undrained options (SLOPE/W's Slope Stability
    Modeling book, sections 4.9 and 4.14):

    - SHANSEP with a constant ratio, s_u = (tau/sigma) x sigma'_v, is ``ratio`` with
      c/p = the ratio and no minimum (c = 0). Its older name is S=f(overburden).
      SLOPE/W's sigma'_v is the overburden, surcharges and ponded water included,
      point loads not, less the pore pressure: the same as XSLOPE's.
    - S=f(depth), s_u = CTopOfLayer + CRateOfIncrease x (depth below the top of the
      layer), is ``cp`` measured from that top.
    """
    s = src["strength"]
    model = src["model"] or ""
    name = src["name"]
    mfns = mfns or {}

    def f(key, default=0.0):
        try:
            return float(s[key])
        except (KeyError, TypeError, ValueError):
            return default

    def unread():
        extra = sorted(set(s) - _STRESS_STRAIN_FIELDS - _MODEL_FIELDS.get(model, set()))
        if not extra:
            return []
        return [f"material '{name}' also sets GeoStudio field(s) {', '.join(extra)}, "
                f"which XSLOPE does not read. Check whether they change its strength."]

    if model == "MohrCoulomb":
        return {"option": "mc", "c": f("CohesionPrime"), "phi": f("PhiPrime")}, [], False

    if model == "UndrainedPhiZero":
        # phi = 0 by definition; Su lives in Cohesion (CohesionPrime is sometimes
        # written alongside it, but Cohesion is the authoritative one).
        su = f("Cohesion", f("CohesionPrime"))
        return {"option": "mc", "c": su, "phi": 0.0}, [
            f"material '{name}' is undrained (phi = 0) in GeoStudio — imported "
            f"as Mohr-Coulomb with c = Su = {su:g} and phi = 0"], False

    if model == "Bedrock":
        # Handled by excluding the region from the domain (see gsz_to_slope_data) —
        # xslope's impenetrable boundary is geometric, not a material property.
        return {"option": "mc", "c": f("CohesionPrime"), "phi": f("PhiPrime")}, [], False

    if model == "SHANSEP":
        how = s.get("SlopeUndrainedStrengthModel") or ""
        if not how:
            # The constant ratio (GeoStudio writes no <SlopeUndrainedStrengthModel>).
            r = f("TauSigmaRatio")
            return {"option": "ratio", "c": 0.0, "phi": 0.0, "cp": r}, [
                f"material '{name}' uses SLOPE/W's SHANSEP model with a constant "
                f"ratio — imported as option ratio with c/p = {r:g} and no minimum "
                f"strength (c = 0)"] + unread(), False
        if how == "Custom":
            # s_u = sigma'_v x S x OCR^m, OCR a function of elevation.
            S, m = f("NCUndrainedStrengthRatio"), f("SHANSEPExponent")
            fn = mfns.get(int(f("OCRFnNum", -1)))
            ocrs = [y for _, y in fn["points"]] if fn and fn["points"] else []
            if not ocrs:
                return {"option": "ratio", "c": 0.0, "phi": 0.0, "cp": S}, [
                    f"material '{name}' uses SLOPE/W's SHANSEP model with the ratio "
                    f"S x OCR^m (S = {S:g}, m = {m:g}), but the file gives no OCR "
                    f"function XSLOPE can read. It was imported as option ratio with "
                    f"c/p = S = {S:g}, as if OCR = 1. Check it before solving."
                ] + unread(), False
            rs = sorted(S * max(o, 0.0) ** m for o in (min(ocrs), max(ocrs)))
            r_lo, r_hi = rs
            if r_hi - r_lo <= 1e-12 * max(1.0, r_hi):
                return {"option": "ratio", "c": 0.0, "phi": 0.0, "cp": r_lo}, [
                    f"material '{name}' uses SLOPE/W's SHANSEP model with the ratio "
                    f"S x OCR^m and a constant OCR of {ocrs[0]:g} — imported as option "
                    f"ratio with c/p = {r_lo:g} and no minimum strength (c = 0)"
                ] + unread(), False
            fname = fn["name"] or f"function {int(f('OCRFnNum'))}"
            return {"option": "ratio", "c": 0.0, "phi": 0.0, "cp": r_lo}, [
                f"material '{name}' uses SLOPE/W's SHANSEP model with the ratio "
                f"S x OCR^m (S = {S:g}, m = {m:g}), and OCR varies with elevation "
                f"('{fname}': {min(ocrs):g} to {max(ocrs):g} at its points). XSLOPE has "
                f"one ratio per material, so it was imported as option ratio with the "
                f"lowest, c/p = {r_lo:g}. Where OCR is higher, XSLOPE's strength is "
                f"lower than SLOPE/W's, by up to a factor of {r_hi / r_lo:.3g}."
                if r_lo > 0 else
                f"material '{name}' uses SLOPE/W's SHANSEP model with the ratio "
                f"S x OCR^m (S = {S:g}, m = {m:g}), and OCR varies with elevation "
                f"('{fname}': {min(ocrs):g} to {max(ocrs):g} at its points). XSLOPE has "
                f"one ratio per material, so it was imported as option ratio with the "
                f"lowest, c/p = {r_lo:g}, which leaves it no strength. Set its strength "
                f"before solving."] + unread(), False
        # 'Function': s_u read off a curve against sigma'_v. No single ratio is that
        # curve, so the material is refused rather than given a made-up one.
        if how == "Function":
            fn = mfns.get(int(f("ShearVerticalFnNum", -1)))
            what = f"'{fn['name']}'" if fn and fn.get("name") else "a function"
            why = (f"with its strength read from a curve of vertical effective stress "
                   f"({what}). XSLOPE cannot represent that curve")
        else:
            why = (f"with the option '{how}', which XSLOPE does not know. It cannot "
                   f"tell what strength SLOPE/W gives it")
        return {"option": "mc", "c": 0.0, "phi": 0.0}, [
            f"material '{name}' uses SLOPE/W's SHANSEP model {why}, so the material "
            f"was imported with no strength. Set its strength before solving."
        ] + unread(), False

    if model == "SFnDepth":
        c_top, rate = f("CTopOfLayer"), f("CRateOfIncrease")
        return {"option": "cp", "c": c_top, "phi": 0.0, "cp": rate}, unread(), True

    if model == "MohrCoulombSpatial":
        fields, notes = _spatial_mc(name, s, f, sfns or {}, fn3ds or {})
        return fields, notes + unread(), False

    if model == "HoekBrown":
        fields, notes = _hoek_brown(name, s, f)
        return fields, notes + unread(), False

    if model == "ShearNormalFn":
        fn = (sfns or {}).get(("StrengthFn", int(f("StrengthFnNum", -1))))
        fit = _hoek_brown_fit(fn) if fn else None
        if fit is not None:
            sci, gsi, mi, err = fit
            fname = fn["name"] or f"function {int(f('StrengthFnNum'))}"
            return {"option": "hb", "c": 0.0, "phi": 0.0, "hb_sci": sci,
                    "hb_gsi": gsi, "hb_mi": mi, "hb_d": 0.0}, [
                f"material '{name}' uses SLOPE/W's shear-normal strength function "
                f"'{fname}', whose {len(fn['points'])} points lie on a Generalized "
                f"Hoek-Brown envelope (to within {err:.1g} of its peak strength). It "
                f"was imported as option hb with GSI = {gsi:.6g}, m_i = {mi:.6g}, "
                f"sigma_ci = {sci:.6g} and D = 0. The points cannot separate sigma_ci, "
                f"m_i and D: other combinations give the same envelope, so D was set "
                f"to 0"], False
        # Any other curve: XSLOPE's power curve, fitted by least squares
        # (_power_curve_fit). On SLOPE/W's Material Model Shear Normal example the fit
        # moves XSLOPE from 10% above SLOPE/W to within 0.1% on its 12 most critical
        # circles; its Rock Joint example's "Power curve" and "Barton and Choubey"
        # curves fit to within 0.05% of their peak strength.
        pts = (fn or {}).get("points") or []
        expr = (fn or {}).get("function") or ""
        fit = (_power_curve_fit(pts) if "OutputParam=ShearStress" in expr
               and "InputParam=NormalStress" in expr else None)
        if fit is not None:
            a, b, cc, d, rms, worst, at, tau_at = fit
            fname = fn["name"] or f"function {int(f('StrengthFnNum'))}"
            lo, hi = min(p[0] for p in pts), max(p[0] for p in pts)
            peak = max(p[1] for p in pts)
            return {"option": "pow", "c": 0.0, "phi": 0.0, "pow_a": a, "pow_b": b,
                    "pow_c": cc, "pow_d": d}, [
                f"material '{name}' uses SLOPE/W's shear-normal strength function "
                f"'{fname}', a curve through {len(pts)} points from a normal stress of "
                f"{lo:g} to {hi:g}. XSLOPE has no tabulated strength, so it was imported "
                f"as the power curve (option pow) fitted to those points by least "
                f"squares: tau = {a:.5g} x (sigma + {d:.5g})^{b:.5g} + {cc:.5g}. The fit "
                f"differs from the points by {rms:.3g} root mean square and by "
                f"{worst:.3g} at most ({100 * worst / peak:.2g}% of the curve's peak "
                f"strength), at a normal stress of {at:g}, where the curve gives "
                f"{tau_at:.4g}. Between its points SLOPE/W follows a spline through "
                f"them, and beyond its last point XSLOPE's curve keeps rising"
                ] + unread(), False
        # A curve that cannot be fitted: the fallback below, as for a model XSLOPE
        # does not have.

    # Three SLOPE/W models whose strength depends on the slice base's inclination, which
    # xslope has no form of. Each is named for what it is.
    if model == "AnisotropicFn":
        c, phi = f("CohesionPrime"), f("PhiPrime")
        return {"option": "mc", "c": c, "phi": phi}, [
            f"material '{name}' uses SLOPE/W's anisotropic function model: its c′ = "
            f"{c:g} and φ′ = {phi:g} are scaled by a function of the slice base's "
            f"inclination. XSLOPE has no such scaling, so it was imported as "
            f"Mohr-Coulomb with the unscaled c′ and φ′. Its strength differs from "
            f"SLOPE/W's wherever the function is not 1: on SLOPE/W's Rock Joint "
            f"example XSLOPE's factor of safety comes out 44% lower. Check it before "
            f"solving"], False
    if model == "AnisotropicStrength":
        return {"option": "mc", "c": 0.0, "phi": 0.0}, [
            f"material '{name}' uses SLOPE/W's anisotropic strength model: its c and φ "
            f"vary with the slice base's inclination, from c = {f('CHorz'):g}, φ = "
            f"{f('PhiHorz'):g} on a horizontal base to c = {f('CVert'):g}, φ = "
            f"{f('PhiVert'):g} on a vertical one. XSLOPE has one c and φ per "
            f"material, so it was imported with no strength. Set the strength that "
            f"suits the slip surface there before solving"], False
    if model == "CompoundStrength":
        return {"option": "mc", "c": 0.0, "phi": 0.0}, [
            f"material '{name}' uses SLOPE/W's compound strength model, a rock mass "
            f"whose strength on a slice base is its base material's, or a joint set's "
            f"material's where the base lies within that set's range of dip. XSLOPE "
            f"has one strength per material, so it was imported with no strength. Set "
            f"the strength that suits the slip surface there before solving"], False

    # An unknown model. Take whatever strength fields exist, and say so plainly.
    c = f("CohesionPrime", f("Cohesion"))
    phi = f("PhiPrime")
    return {"option": "mc", "c": c, "phi": phi}, [
        f"material '{name}' uses GeoStudio's {model or 'unnamed'} strength model, "
        f"which xslope does not have — imported as Mohr-Coulomb with c = {c:g}, "
        f"phi = {phi:g}, which is NOT the same strength; check it before solving"], False


def _ground_above(ground_surface, x, y):
    """The ground elevation straight above the point (x, y): the lowest point of the
    ground on the vertical through x that is at or above y, or None if there is none.

    _y_on alone gives one elevation per x, which on a vertical face is whichever end
    of the face its walk meets first: at the foot of a wall, the toe. A tension crack
    point a little below the crest on the wall face then reads as above the ground and
    is dropped, so a crack that rises toward the face looks like one of constant depth.
    """
    pts = [(x1, y1, x2, y2) for (x1, y1), (x2, y2) in
           zip(ground_surface.coords, list(ground_surface.coords)[1:])
           if min(x1, x2) <= x <= max(x1, x2)]
    ys = []
    for x1, y1, x2, y2 in pts:
        if x1 == x2:
            ys += [y1, y2]
        else:
            ys.append(y1 + (y2 - y1) * (x - x1) / (x2 - x1))
    tol = 1e-9 * max(1.0, abs(y))
    above = [yg for yg in ys if yg >= y - tol]
    if not above:
        return None
    # On a vertical face the ground spans from its foot to its top; a point inside
    # that span has the face's top above it.
    for x1, y1, x2, y2 in pts:
        if x1 == x2 and min(y1, y2) <= y <= max(y1, y2):
            return max(y1, y2)
    return min(above)


#: The m_i SLOPE/W uses when a Hoek-Brown material leaves it blank (see _hoek_brown).
_HB_DEFAULT_MI = 10.0


def _hoek_brown(name, s, f):
    """``(fields, notes)`` for a material on SLOPE/W's Hoek-Brown model.

    SLOPE/W's generalized form (Slope Stability Modeling, section 4.10) takes
    sigma_ci (UniaxialCompressiveStrength), m_i (IntactRockParam), GSI and D, and
    derives m_b, s and a from them exactly as XSLOPE's ``hb`` option does, so those
    four import as they are. Its original form gives m_b and s directly with a =
    0.5; XSLOPE's ``hb`` takes only sigma_ci, GSI, m_i and D, which cannot express
    an arbitrary m_b and s, so that material is imported with no strength and a note.
    """
    sci = f("UniaxialCompressiveStrength", None)
    gsi = f("GeologicalStrengthIndex", None)
    mi = f("IntactRockParam", None)
    d = f("DisturbanceFactor", 0.0)
    derived = str(s.get("IsHoekBrownDerivedCalc", "")).strip().lower() == "true"
    if not derived and ("HoekBrownMB" in s or "HoekBrownS" in s):
        return {"option": "mc", "c": 0.0, "phi": 0.0}, [
            f"material '{name}' uses SLOPE/W's original Hoek-Brown form, with "
            f"m_b = {f('HoekBrownMB'):g}, s = {f('HoekBrownS'):g} and a = 0.5 given "
            f"directly. XSLOPE's Hoek-Brown option takes sigma_ci, GSI, m_i and D, "
            f"which cannot express those constants, so the material was imported "
            f"with no strength. Set its strength before solving."]
    missing = [label for label, v in (("sigma_ci", sci), ("GSI", gsi)) if v is None]
    if missing:
        return {"option": "mc", "c": 0.0, "phi": 0.0}, [
            f"material '{name}' uses SLOPE/W's Hoek-Brown model, but the file does "
            f"not give its {', '.join(missing)}, so the material was imported with "
            f"no strength. Set its strength before solving."]
    notes = []
    if mi is None:
        # SLOPE/W's own "Material Model Hoek Brown" example leaves m_i blank and
        # solves: its saved factors of safety are m_i = 10's (critical circle 1.178
        # against 1.175 here; the median of its 46 circles -0.07%; m_i = 7 or 15
        # misses by 13 to 15%), the value of the manual's own Hoek-Brown figure.
        mi = _HB_DEFAULT_MI
        notes.append(
            f"material '{name}' uses SLOPE/W's Hoek-Brown model with m_i left blank. "
            f"SLOPE/W then uses m_i = {_HB_DEFAULT_MI:g}, and so does the import.")
    return {"option": "hb", "c": 0.0, "phi": 0.0, "hb_sci": sci, "hb_gsi": gsi,
            "hb_mi": mi, "hb_d": d}, notes


def _linear_in_y(points):
    """``(c_top, rate, y_top, y_low, c_low)`` when a curve of value against elevation
    is one straight line falling with elevation (so rising with depth), else None.

    SLOPE/W's own Spatial Mohr-Coulomb example (in its SHANSEP example file) is one:
    c' = 27.52 at y = 0 and 5.4 at y = 9, and its saved column strengths are that line
    exactly, held at the end values beyond the two points. Above its top that is
    XSLOPE's ``cp`` (c, c/p and r_elev), which holds c above r_elev too.
    """
    pts = sorted(points, key=lambda p: p[0])
    if len(pts) < 2 or pts[-1][0] - pts[0][0] <= 0:
        return None
    (y0, c0), (y1, c1) = pts[0], pts[-1]
    rate = (c0 - c1) / (y1 - y0)                 # strength gained per unit depth
    if rate <= 0:
        return None
    tol = 1e-6 * max(1.0, abs(c0), abs(c1))
    if any(abs(c - (c1 + rate * (y1 - y))) > tol for y, c in pts):
        return None
    return c1, rate, y1, y0, c0


#: How close a shear-normal curve's points must lie to a Generalized Hoek-Brown
#: envelope, as a fraction of the curve's peak strength, to import as option hb.
_HB_FIT_TOL = 1e-6


def _hb_tau(sigma_n, sci, mb, s, a, iters=80):
    """Hoek-Brown shear strength at normal stresses ``sigma_n`` (numpy array), by
    Balmer's transformation inverted by bisection on sigma3. Zero at and below the
    tensile apex. Unlike ``hoekbrown.hb_tangent`` it does not clamp sigma_n at zero,
    because a SLOPE/W curve starts at the apex, in tension."""
    import numpy as np
    from .hoekbrown import _balmer
    sigma_n = np.asarray(sigma_n, dtype=float)
    st = -s * sci / mb
    lo = np.full(sigma_n.shape, st)
    hi = np.maximum(sigma_n, st) + 1.0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        sn, _tau, _d = _balmer(mid, sci, mb, s, a)
        high = sn > sigma_n
        hi = np.where(high, mid, hi)
        lo = np.where(high, lo, mid)
    with np.errstate(divide="ignore", invalid="ignore"):
        _sn, tau, _d = _balmer(0.5 * (lo + hi), sci, mb, s, a)
    return np.where(sigma_n <= st, 0.0, np.nan_to_num(tau))


def _hoek_brown_fit(fn):
    """``(sigma_ci, GSI, m_i, error)`` when a SLOPE/W shear-normal curve is a
    Generalized Hoek-Brown envelope, else None.

    SLOPE/W writes a Hoek-Brown strength into a file as a shear-normal function: its
    "Eurocode design Case 2" limestone is a 20-point curve named Hoek-Brown with the
    rock parameters left blank. Those points are an exact Hoek-Brown envelope (GSI
    60), and XSLOPE's option hb on it reproduces SLOPE/W's saved slice strengths to
    0.01%. So a curve whose points all lie on an envelope, to within ``_HB_FIT_TOL``
    of its peak strength, is that envelope. Near a = 0.5 the envelope depends on
    sigma_ci, m_i and D only through two combinations, so the points cannot separate
    them; D is held at 0 and sigma_ci, GSI and m_i are fitted. ``error`` is the
    largest misfit as a fraction of the peak strength. Any other curve is None: the
    two other shear-normal curves among SLOPE/W's examples miss by 3% to 9%."""
    import numpy as np
    from scipy.optimize import least_squares
    from .hoekbrown import hb_constants
    expr = fn.get("function") or ""
    if "OutputParam=ShearStress" not in expr or "InputParam=NormalStress" not in expr:
        return None
    pts = sorted(fn.get("points") or [])
    if len(pts) < 4:
        return None
    sn = np.array([p[0] for p in pts])
    tau = np.array([p[1] for p in pts])
    peak = float(tau.max())
    if peak <= 0 or np.any(np.diff(tau) < 0):
        return None

    def misfit(q):
        sci, gsi, mi = np.exp(q[0]), q[1], np.exp(q[2])
        mb, s, a = hb_constants(gsi, mi, 0.0)
        return (_hb_tau(sn, sci, float(mb), float(s), float(a)) - tau) / peak

    key = (expr, tuple(pts))
    if key in _HB_FIT_CACHE:                 # every analysis of a file re-imports it
        return _HB_FIT_CACHE[key]
    found = None
    for sci0, gsi0 in ((2.0, 60.0), (2.0, 30.0), (2.0, 90.0), (10.0, 60.0),
                       (0.5, 60.0), (10.0, 30.0)):
        r = least_squares(misfit, [np.log(sci0 * peak), gsi0, np.log(10.0)],
                          bounds=([np.log(1e-6 * peak), 1.0, np.log(0.1)],
                                  [np.log(1e6 * peak), 100.0, np.log(100.0)]),
                          xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
        err = float(np.abs(misfit(r.x)).max())
        if err <= _HB_FIT_TOL:
            found = (float(np.exp(r.x[0])), float(r.x[1]), float(np.exp(r.x[2])), err)
            break
    _HB_FIT_CACHE[key] = found
    return found


_HB_FIT_CACHE = {}


def _power_curve_fit(points):
    """XSLOPE's power curve, tau = a (sigma + d)^b + c, fitted by least squares to the
    points of a SLOPE/W shear-normal curve: ``(a, b, c, d, rms, worst,
    sigma_at_worst, tau_at_worst)``, or None when there are too few points to fit.

    It starts from the Slide2 import's fit (``slide2._fit_power_curve``: d = 0, the
    points at zero or positive normal stress) and frees d. The shift matters for a
    curve that starts at the origin. With d = 0 the curve's slope grows without limit
    toward zero normal stress, and XSLOPE's solvers, which take each slice's strength
    as the curve's tangent at its normal stress, are driven off it: on SLOPE/W's
    Material Model Shear Normal example the d = 0 fit puts XSLOPE 18% below SLOPE/W
    on its circles (34% on the critical one; Bishop's m_alpha reaches -19 at three
    slices), where the shifted fit is within 0.1% (1.5% on the critical one). The fit
    kept is whichever of the two lies closer to the points."""
    from scipy.optimize import least_squares
    from .slide2 import _fit_power_curve
    pts = sorted((float(s), float(t)) for s, t in points)
    if len(pts) < 3:
        return None
    sn = np.array([p[0] for p in pts])
    tau = np.array([p[1] for p in pts])
    d_lo = max(0.0, -float(sn.min()))
    scale = max(1.0, float(sn.max() - sn.min()))

    def resid(q):
        a, b, c, d = np.exp(q[0]), q[1], q[2], q[3]
        return a * np.maximum(sn + d, 0.0) ** b + c - tau

    cands = []
    seed = _fit_power_curve(pts)
    if seed is not None and d_lo == 0.0:
        a0, b0, c0 = seed[0], seed[1], seed[2]
        if a0 > 0:
            cands.append((np.log(a0), b0, c0, 0.0))
    starts = list(cands) + [(np.log(max(float(tau.max()), 1e-6)), 0.5, 0.0,
                             d_lo + k * scale) for k in (0.01, 0.1, 1.0)]
    lb = [-50.0, 0.05, -np.inf, d_lo]
    ub = [50.0, 1.5, np.inf, d_lo + 100.0 * scale]
    for x0 in starts:
        x0 = [min(max(v, lo), hi) for v, lo, hi in zip(x0, lb, ub)]
        try:
            r = least_squares(resid, x0, bounds=(lb, ub), max_nfev=4000)
            cands.append(tuple(r.x))
        except Exception:                                  # noqa: BLE001
            continue
    if not cands:
        return None
    best = min(cands, key=lambda q: float(np.sum(resid(q) ** 2)))
    res = resid(best)
    k = int(np.argmax(np.abs(res)))
    return (float(np.exp(best[0])), float(best[1]), float(best[2]), float(best[3]),
            float(np.sqrt(np.mean(res ** 2))), float(abs(res[k])), float(sn[k]),
            float(tau[k]))


def _spatial_mc(name, s, f, sfns, fn3ds):
    """``(fields, notes)`` for SLOPE/W's Spatial Mohr-Coulomb material.

    Its cohesion, friction angle and unit weight can each be a constant, a curve
    against x or y ("Function", <CohesionFnNum>), or a value over (x, y) ("Spatial
    Function", <CohesionSpatialFnNum>). A cohesion that is a straight line rising
    with depth, on a friction angle of zero, is XSLOPE's ``cp`` and imports as it.
    Every other function is replaced by one value -- the lowest of a strength
    function, the average of a unit weight function -- and the notes name the
    material, the function, its range and the value used.
    """
    fields, notes = {}, []

    def curve(prop, tag):
        """(label, values, fn) for the property's function, or None if constant."""
        how = s.get(f"Slope{prop}Model") or ""
        if how == "Function":
            fn = sfns.get((f"{prop}Fn", int(f(f"{prop}FnNum", -1))))
            if fn is None or not fn["points"]:
                return (f"a {tag} function the file does not define", [], None)
            label = (f"'{fn['name']}', {tag} against {fn['input'] or 'a coordinate'}"
                     if fn["name"] else f"a {tag} function")
            return label, [v for _, v in fn["points"]], fn
        if how == "Spatial Function":
            fn = fn3ds.get(int(f(f"{prop}SpatialFnNum", -1)))
            if fn is None or not fn["points"]:
                return (f"a spatial {tag} function the file does not define", [], None)
            label = (f"'{fn['name']}', {tag} over x and y" if fn["name"]
                     else f"a spatial {tag} function over x and y")
            return label, [z for _, _, z in fn["points"]], fn
        return None

    c_fn, phi_fn, w_fn = (curve("Cohesion", "cohesion"), curve("Phi", "friction angle"),
                          curve("Weight", "unit weight"))
    c, phi = f("CohesionPrime"), f("PhiPrime")

    if phi_fn is not None:
        label, vals, _ = phi_fn
        if vals:
            phi = min(vals)
            notes.append(
                f"material '{name}' takes its friction angle from {label}, from "
                f"{min(vals):g} to {max(vals):g} degrees at its points. XSLOPE has one "
                f"friction angle per material, so it was imported with the lowest, "
                f"phi = {phi:g}. Where SLOPE/W's is higher, XSLOPE's strength is lower.")
        else:
            notes.append(f"material '{name}' takes its friction angle from {label}; "
                         f"it was imported with phi = {phi:g}. Check it before solving.")

    if c_fn is not None:
        label, vals, fn = c_fn
        # XSLOPE's cp is an undrained strength: it takes no friction angle. So only a
        # cohesion line on phi = 0 is cp exactly; with friction it falls to the
        # substitution below.
        line = (_linear_in_y(fn["points"])
                if fn is not None and fn.get("input") == "Y" and phi == 0
                and phi_fn is None else None)
        if line is not None:
            c_top, rate, y_top, y_low, c_low = line
            fields.update(option="cp", c=c_top, cp=rate, r_elev=y_top,
                          _cp_floor=(y_low, c_low))
            notes.append(
                f"material '{name}' takes its cohesion from {label}, a straight line "
                f"rising from {c_top:g} at y = {y_top:g} to {c_low:g} at y = {y_low:g}. "
                f"That is XSLOPE's cp option: c = {c_top:g}, c/p = {rate:g} per unit of "
                f"depth below r_elev = {y_top:g}.")
        elif vals:
            c = min(vals)
            notes.append(
                f"material '{name}' takes its cohesion from {label}, from {min(vals):g} "
                f"to {max(vals):g} at its points. XSLOPE cannot represent that function, "
                f"so the material was imported as Mohr-Coulomb with the lowest, c = "
                f"{c:g}. Where SLOPE/W's is higher, XSLOPE's strength is lower"
                + (f", by up to a factor of {max(vals) / c:.3g}" if c > 0 else "")
                + ". Check it before solving.")
        else:
            notes.append(f"material '{name}' takes its cohesion from {label}; it was "
                         f"imported with c = {c:g}. Check it before solving.")
    if "option" not in fields:
        fields.update(option="mc", c=c)
    fields["phi"] = phi

    if w_fn is not None:
        label, vals, _ = w_fn
        if vals:
            fields["gamma"] = sum(vals) / len(vals)
            notes.append(
                f"material '{name}' takes its unit weight from {label}, from "
                f"{min(vals):g} to {max(vals):g} at its points. XSLOPE has one unit "
                f"weight per material, so it was imported with the average of those "
                f"points, {fields['gamma']:.4g}. Check it before solving.")
        else:
            notes.append(f"material '{name}' takes its unit weight from {label}. "
                         f"Set gamma before solving.")
    return fields, notes


def _circle_usable(slope_data, circle):
    """Can xslope actually build a slip surface from this circle on this model?

    SLOPE/W reports the circle it searched, but the surface it *scored* may have been
    truncated against an impenetrable boundary (a composite surface). That circle does
    not fit a domain whose floor is the bedrock, and importing it would hand the user a
    model that will not solve. Ask xslope's own slice generator rather than re-deriving
    the geometry here — it is the authority on what it will accept, and hand-rolling the
    check is how you end up rejecting circles that were fine.
    """
    from .slice import generate_slices          # local: slice imports fileio, we import both

    probe = dict(slope_data)
    if isinstance(circle, list):                # a non-circular surface
        probe["non_circ"], probe["circles"], probe["circular"] = circle, [], False
        kw = {"non_circ": circle}
    else:
        probe["circles"], probe["circular"] = [circle], True
        kw = {"circle": circle}
    try:
        # check_inputs=False: this is an internal viability probe on a partial dict
        # built during import, not a user's run.
        ok, _ = generate_slices(probe, num_slices=12, debug=False, check_inputs=False,
                                **kw)
        return bool(ok)
    except Exception:
        return False


def _entry_exit_arc(ground_surface, xo, yo, r, ranges):
    """SLOPE/W's slip surface for a circle of an entry-and-exit search, when it is not
    the whole circle: ``(points, (x_entry, x_exit), (x_lo, x_hi))``, or None when the
    circle meets the ground only inside the two ranges (the circle is then the
    surface), or False when it cannot be cut there.

    SLOPE/W makes each trial surface the arc of a circle between an entry point in one
    range and an exit point in the other. A circle can run on below the ground past
    one of them: through an exit given as a point at the toe of a slope, with level
    ground beyond, it carries on under the ground and comes up further out. XSLOPE's
    slicer takes a circle from its first ground crossing to its last, so it would
    slide a different, heavier mass; on SLOPE/W's Tension cracks example the full
    circle weighs 11% more than SLOPE/W's and its factor of safety is 44% higher. The
    arc between the two points is the surface SLOPE/W solved.

    ``points`` is that arc as a polyline at equal angles, no more than one degree
    apart and at least 30 chords, with a short vertical stub above each end so that
    the slicer finds the ground there (each end lies on the ground). ``(x_lo, x_hi)``
    are the full circle's outermost ground crossings, for the caveat."""
    from .slice import circle_polyline_intersections, generate_failure_surface

    # Where XSLOPE's slicer would take the circle: from its first ground crossing to
    # its last, less any pair it prunes past the toe. Inside the ranges, nothing to cut.
    span_lo = min(lo for lo, _ in ranges)
    span_hi = max(hi for _, hi in ranges)
    xtol = 1e-6 * max(1.0, span_hi - span_lo)
    try:
        ok, got = generate_failure_surface(
            ground_surface, True, circle={"Xo": xo, "Yo": yo, "R": r, "Depth": yo - r})
    except Exception:
        ok = False
    if not ok:
        return None
    x_lo, x_hi = got[0], got[1]
    if x_lo >= span_lo - xtol and x_hi <= span_hi + xtol:
        return None

    tol = 1e-6 * max(1.0, r)
    pts = [(p.x, p.y) for p in circle_polyline_intersections(xo, yo, r, ground_surface)]
    # A circle drawn through a vertex of the ground, with the ground on both sides
    # above it (an exit given as a point at the toe), touches rather than crosses.
    pts += [(x, y) for x, y in ground_surface.coords
            if y < yo and abs(math.hypot(x - xo, y - yo) - r) <= tol]
    ends = []
    for lo, hi in ranges:
        inside = sorted({(round(x, 9), round(y, 9)) for x, y in pts
                         if lo - xtol <= x <= hi + xtol})
        if len(inside) != 1:
            return False                # no point in that range, or no single one
        ends.append(inside[0])
    (xa, ya), (xb, yb) = sorted(ends)
    if xb - xa <= xtol:
        return False
    ta = math.atan2(ya - yo, xa - xo)
    tb = math.atan2(yb - yo, xb - xo)
    if ta > 0 or tb > 0:                # an end above the center: not a lower arc
        return False
    n = max(30, int(math.ceil(abs(math.degrees(tb - ta)))))
    arc = [(xo + r * math.cos(ta + (tb - ta) * k / n),
            yo + r * math.sin(ta + (tb - ta) * k / n)) for k in range(n + 1)]
    arc[0], arc[-1] = (xa, ya), (xb, yb)
    stub = 0.05 * math.hypot(xb - xa, yb - ya)
    arc = [(xa, ya + stub)] + arc + [(xb, yb + stub)]
    entry, exit_ = (xa, xb) if ya >= yb else (xb, xa)
    return arc, (entry, exit_), (x_lo, x_hi)


def _column_bases(cols):
    """The base of a saved slip, left to right, from the rows of its column file:
    ``(points, (top_left, top_right))``, or None when the columns do not join up.

    SLOPE/W saves the slices of the slips it reports in ``column_<SlipNum>.csv``. A
    GeoStudio 2025 file gives each column's base corners (XLeft, YBackBotLeft,
    XRight, YBackBotRight) and its top corners; an older one gives the base's center
    (X, Y), the column width and the base inclination BotAlphaX, the angle whose
    tangent is the base's dy/dx (on SLOPE/W's Block Specified example the two forms
    agree to the last digit). Consecutive columns share a corner, so the corners are
    the slip surface SLOPE/W solved, vertex for vertex. Points that lie on the line
    through their neighbors (to 1e-7 of the surface's span) are dropped, which leaves
    a block surface as its few straight legs and an optimized one as its vertices.
    The top corners at the two ends say whether an end lies on the ground or below
    it (at the bottom of a tension crack)."""
    rows = []
    try:
        if cols and "XLeft" in cols[0]:
            for c in cols:
                rows.append((float(c["XLeft"]), float(c["YBackBotLeft"]),
                             float(c["XRight"]), float(c["YBackBotRight"]),
                             float(c["YBackTopLeft"]), float(c["YBackTopRight"])))
        else:
            for c in cols:
                x, y, w = float(c["X"]), float(c["Y"]), float(c["ColumnWidth"])
                tb, tt = math.tan(float(c["BotAlphaX"])), math.tan(float(c["TopAlphaX"]))
                g = float(c["GroundSurfaceY"])
                rows.append((x - w / 2, y - w / 2 * tb, x + w / 2, y + w / 2 * tb,
                             g - w / 2 * tt, g + w / 2 * tt))
    except (KeyError, TypeError, ValueError):
        return None
    if not rows:
        return None
    rows.sort(key=lambda r: r[0])
    span = max(1.0, rows[-1][2] - rows[0][0])
    if any(math.hypot(a[2] - b[0], a[3] - b[1]) > 1e-6 * span
           for a, b in zip(rows, rows[1:])):
        return None
    pts = [(r[0], r[1]) for r in rows] + [(rows[-1][2], rows[-1][3])]
    keep = [pts[0]]
    for i in range(1, len(pts) - 1):
        (x0, y0), (x1, y1), (x2, y2) = keep[-1], pts[i], pts[i + 1]
        dx, dy = x2 - x0, y2 - y0
        d = math.hypot(dx, dy)
        if d <= 0 or abs((x1 - x0) * dy - (y1 - y0) * dx) / d > 1e-7 * span:
            keep.append(pts[i])
    keep.append(pts[-1])
    return keep, (rows[0][4], rows[-1][5])


def _slip_ends(pts, ground_surface, domain_polygon):
    """``pts``, a saved slip surface, with each end extended so that XSLOPE's slicer
    finds where it meets the ground, or None when an end cannot be.

    An end on the ground is continued a thousandth of the surface's span along its
    last segment, which carries it just out of the soil, so the crossing is a clean
    one rather than a touch at the very end (left as it is, 3 of SLOPE/W's 50 saved
    non-circular slips did not slice). Where that segment would run back into the
    soil, as at the foot of a wall, a short stub leans out of it instead. An end below
    the ground, at the bottom of a tension crack, is carried up past the ground:
    XSLOPE's own crack then cuts the surface at the crack's depth. Each extension
    reaches past the end in x, so the slicer, which keeps the surface between its two
    crossings, drops it."""
    span = math.hypot(pts[-1][0] - pts[0][0], pts[-1][1] - pts[0][1])
    if span <= 0:
        return None
    stub = 0.05 * span
    tol = 1e-6 * max(1.0, span)
    out = list(pts)
    for end in (0, -1):
        ex, ey = pts[end]
        nx, ny = pts[1] if end == 0 else pts[-2]
        away = -1.0 if nx > ex else 1.0
        yg = _ground_above(ground_surface, ex, ey - tol)
        ext = None
        if yg is not None and yg - ey > tol:
            h = yg - ey + stub
            ext = (ex + away * 0.1 * h, ey + h)
        else:
            seg_len = math.hypot(ex - nx, ey - ny)
            tries = ([((ex - nx) / seg_len, (ey - ny) / seg_len, 1e-3 * span)]
                     if seg_len > 0 else [])
            for dx, dy in ((0.1, 1.0), (1.0, 1.0), (1.0, 0.1)):
                d = math.hypot(dx, dy)
                tries.append((away * dx / d, dy / d, stub))
            for ux, uy, d in tries:
                if ux * away <= 1e-9:
                    continue                   # does not reach past the end in x
                p = (ex + d * ux, ey + d * uy)
                seg = LineString([(ex + 1e-3 * d * ux, ey + 1e-3 * d * uy), p])
                if seg.intersection(domain_polygon).length <= 1e-9 * d:
                    ext = p
                    break
        if ext is None:
            return None
        out = [ext] + out if end == 0 else out + [ext]
    return out


def _saved_slip(gsz, analysis_name, step, num, slope_data):
    """SLOPE/W's own slip surface ``num`` of an analysis, read from its saved columns,
    as XSLOPE's non-circular surface: ``(non_circ, info)``, where ``info`` is
    ``{'points': the number of the surface's own points, 'crack_end': True when an end
    lies below the ground}``, or ``(None, reason)`` when it cannot be imported. The
    surface is checked against XSLOPE's slicer on ``slope_data``."""
    zf = gsz["zip"]
    csv_name = _slip_csv_name(gsz, analysis_name, step)
    if csv_name is None or not num:
        return None, "the file holds no saved slices for it"
    sub = csv_name.rsplit("/", 1)[0].lower() + "/"
    names = {n.lower(): n for n in zf.namelist()}
    name = names.get(f"{sub}column_{num}.csv")
    if name is None:
        return None, "the file holds no saved slices for it"
    try:
        cols = list(csv.DictReader(io.StringIO(zf.read(name).decode("utf-8-sig"))))
    except (KeyError, UnicodeDecodeError, csv.Error):
        cols = []
    got = _column_bases(cols)
    if got is None:
        return None, "its saved slices do not join up into one surface"
    pts, _tops = got
    ground, domain = slope_data["ground_surface"], slope_data["domain_polygon"]
    full = _slip_ends(pts, ground, domain)
    if full is None:
        return None, "XSLOPE cannot find where its ends meet the ground"
    nc = [{"X": x, "Y": y, "Movement": None} for x, y in full]
    from .slice import generate_slices          # local: slice imports fileio, we import both
    probe = dict(slope_data, non_circ=nc, circles=[], circular=False)
    try:
        ok, res = generate_slices(probe, non_circ=nc, num_slices=12, debug=False,
                                  check_inputs=False)
    except Exception as exc:                     # noqa: BLE001
        ok, res = False, str(exc)
    if not ok:
        return None, (f"XSLOPE's slicer refuses it on this model "
                      f"(\"{str(res).strip().rstrip('.')}\")")
    tol = 1e-6 * max(1.0, math.hypot(pts[-1][0] - pts[0][0], pts[-1][1] - pts[0][1]))
    below = [(_ground_above(ground, x, y - tol), y) for x, y in (pts[0], pts[-1])]
    return nc, {"points": len(pts),
                "crack_end": any(yg is not None and yg - y > tol for yg, y in below)}


# GeoStudio reinforcement Type -> xslope (type, dir, appl). Deliberately NOT
# fileio.REINFORCE_TYPE_PRESETS: these are GeoStudio's conventions for the same four
# words, and they differ (a GeoStudio geosynthetic acts axially, an xslope one
# tangentially). 'axial' acts along the bar, 'tangent' reorients to the slip surface;
# 'passive' means the force is divided by the factor of safety (an ultimate capacity),
# 'active' means it is not.
#
# A nail, anchor or tieback records no direction: GeoStudio applies its force along
# the bar. A geosynthetic records a load orientation, <ForceOrientation>, from 0 (along
# the bar, the default) to 1 (along the slice base), which _reinforcement reads. Each
# row is measured against SLOPE/W's own factor of safety rather than reasoned about --
# see tools/gsz_corpus.py. The F-of-S dependence is recorded, as
# <FofSDependent>true</FofSDependent> (absent = No), and a dependent product imports
# as 'passive' whatever its Type.
_REINF_TYPE = {
    "Nail":         ("nail",         "axial",   "active"),
    "Geosynthetic": ("geosynthetic", "axial",   "active"),
    "Anchor":       ("anchor",       "axial",   "active"),
    "Tieback":      ("tieback",      "axial",   "active"),
}
# A product with no <Type> is GeoStudio's default type, the Anchor: GeoStudio writes a
# field only when it differs from the default. Every untyped product in SLOPE/W's own
# files is an anchor (they carry the anchor-only BondLength and BondDiameter, and the
# example "Reinforcement with Anchors" types none of its four), and on the Tie-Back
# Wall example an untyped product read as an anchor matches SLOPE/W's factor of safety.
_REINF_DEFAULT_TYPE = "Anchor"
# GeoStudio's pile carries a shear force and nothing else: no tensile capacity, no
# pullout. It imports as that shear force alone (_reinforcement_shear).
_PILE_TYPE = "Pile"


def _reinforcement(product, line, ground_surface):
    """One GeoStudio reinforcement line -> one xslope ``reinforcement_lines`` entry.

    The two models line up more closely than they first appear. xslope's capacity at a
    point is ``cap_i = min(t_max, tend_i + t_max * d_i / lp_i)`` from each end i, taking
    the smaller — i.e. the force available at the end itself, plus bond resistance earned
    over the length d_i back to that end. ``t_max / lp_i`` IS a pullout rate, so:

        lp = t_max / (pullout resistance per unit length)

    reproduces GeoStudio's "pullout resistance x embedded length" exactly, and the plate
    (facing) capacity is the end capacity ``tend`` at whichever end is at the face.

    Everything is stored PER UNIT WIDTH: GeoStudio quotes per-element values with an
    out-of-plane Spacing, and xslope's ``reinforcement_lines`` are already divided by it.
    """
    spacing = product.get("spacing") or 1.0
    t_max = (product.get("tensile") or 0.0) / spacing
    plate = (product.get("plate") or 0.0) / spacing
    rate = _pullout_rate(product) / spacing                # force per unit length

    # An anchor develops its pullout only over its bond length, the grouted stretch at
    # the buried end; the free length in front of it carries no bond. SLOPE/W's anchor
    # force where a slip surface crosses is the smallest of the tensile capacity, the
    # bond behind the crossing (rate x the bonded length behind it, at most rate x
    # BondLength) and, at the face, the plate capacity plus any bond in front. Capping
    # the member at rate x BondLength and ramping from the buried end over Lp =
    # capacity / rate reproduces the first two exactly; on SLOPE/W's Reinforcement with
    # Anchors example its column forces are 300 kN at both anchors, rate x BondLength.
    # The face end is exact while the plate capacity is at least that capacity (every
    # anchor in SLOPE/W's files); a smaller plate also earns bond over the free length
    # here. (Nails are bonded over their whole length: their BondLength plays no part.)
    gtype = product.get("type") or _REINF_DEFAULT_TYPE
    p1, p2 = line["p1"], line["p2"]
    if gtype == "Anchor" and _bond_limited(product, line):
        t_max = min(t_max, rate * product["bond_length"])
    lp = (t_max / rate) if rate > 0 else 0.0              # 0 => that end is fully anchored

    # The plate/facing sits at the end that is AT the face — the endpoint on (or nearest)
    # the ground surface. The other end is buried and develops force only by bond.
    if ground_surface is not None and not ground_surface.is_empty:
        from shapely.geometry import Point
        d1 = ground_surface.distance(Point(*p1))
        d2 = ground_surface.distance(Point(*p2))
        face_is_1 = d1 <= d2
    else:
        face_is_1 = True

    xtype, xdir, xappl = _REINF_TYPE.get(gtype, ("", "tangent", "active"))
    if product.get("fofs_dependent"):
        xappl = "passive"
    # A geosynthetic with a load orientation of 1 pulls along the slice base:
    # xslope's tangent direction. Between 0 and 1 it stays axial and is named.
    if gtype == "Geosynthetic" and (product.get("orientation") or 0.0) >= 1.0:
        xdir = "tangent"
    adhesion, delta = _interface_pullout(product, spacing)
    return {
        "x1": p1[0], "y1": p1[1], "x2": p2[0], "y2": p2[1],
        "t_max": t_max,
        "t_res": float("nan"),          # GeoStudio has no post-peak drop: hold capacity
        "lp1": lp, "lp2": lp,
        "tend1": plate if face_is_1 else 0.0,
        "tend2": 0.0 if face_is_1 else plate,
        "E": float("nan"), "area": float("nan"),
        "spacing": 1.0,                 # already per unit width — never divide twice
        "label": product.get("name") or "reinforcement",
        "type": xtype, "dir": xdir, "appl": xappl,
        "adhesion": adhesion, "delta": delta,
    }


def _bonded_perimeter(product):
    """The bonded perimeter pi x BondDiameter of an anchor or nail that states one,
    else None.

    An anchor or nail with a <BondDiameter> states its pullout resistance as a shear
    strength on the grout-soil interface, per unit AREA, and SLOPE/W multiplies it by
    the bonded perimeter to reach force per unit length of bar (Slope Stability
    Modeling, Equations 65 and 69). Its "Eurocode design Case 2" example says so in
    numbers: 120 kPa on a 0.15 m bond over 7 m at a 3 m spacing is the 131.947 kN its
    anchor develops, and its saved slice results carry exactly that force. The
    examples that give a pullout per unit length set the diameter to 1/pi, which
    makes the perimeter 1. A product with no <BondDiameter> (older files, and the
    Tie-Back Wall and Pockoski and Duncan models) states force per unit length:
    SLOPE/W's saved forces on them are the pullout resistance times the bonded
    length, with no factor."""
    dia = product.get("bond_diameter")
    gtype = product.get("type") or _REINF_DEFAULT_TYPE
    if gtype not in ("Anchor", "Nail") or not dia or dia <= 0:
        return None
    return math.pi * float(dia)


def _pullout_rate(product):
    """The product's specified pullout resistance as force per unit length of bar
    (before the out-of-plane spacing divides it)."""
    rate = product.get("pullout") or 0.0
    perimeter = _bonded_perimeter(product)
    return rate * perimeter if perimeter is not None else rate


def _reinforcement_shear(product, rline):
    """The shear force of an anchor, nail or pile as an xslope line, or None.

    SLOPE/W's anchor and nail carry an optional <Shear>, a force applied where the
    slip surface crosses the bar, parallel to the slip surface unless <ShearOption>
    says Perpendicular (Slope Stability Modeling, section 7.2.2). xslope's reinforcement
    line with Dir = tangent is that force: it acts along the failure surface where the
    surface crosses the line. With no development length at either end and no end
    capacity it is the full force at every crossing, as SLOPE/W's is, so it lies on
    the bar as a line of its own beside the axial one, with the bar's F of S
    dependence. On SLOPE/W's "Reinforcement with Anchors" example this lifts XSLOPE's
    factor of safety on analysis 4's critical circle from 1.205 to 1.272 (SLOPE/W:
    1.275), and the residual is the same as analysis 1's, which has no shear.

    A pile's <Shear> is applied the same way, and it is the only force a GeoStudio
    pile carries, so the caller imports a pile as this line alone. On SLOPE/W's
    Yamagami stabilizing-pile example this takes XSLOPE's factor of safety on
    analysis 2's critical circle from 1.108 to 1.213 (SLOPE/W: 1.215).

    ``rline`` is the axial line already built from the same product and geometry. A
    shear perpendicular to the bar returns None: a pile's imports as an xslope pile
    line (_pile_line), and a bar's is reported."""
    shear = product.get("shear") or 0.0
    gtype = product.get("type") or _REINF_DEFAULT_TYPE
    if shear <= 0 or gtype not in ("Anchor", "Nail", _PILE_TYPE):
        return None
    if (product.get("shear_option") or "").strip().lower() == "perpendicular":
        return None
    spacing = product.get("spacing") or 1.0
    line = {k: v for k, v in rline.items() if not k.startswith("_")}
    line.update({
        "t_max": shear / spacing,
        "lp1": 0.0, "lp2": 0.0,             # the whole force wherever the bar is crossed
        "tend1": 0.0, "tend2": 0.0,
        "label": f"{rline['label']} (shear)",
        "dir": "tangent",
        "adhesion": float("nan"), "delta": float("nan"),
    })
    return line


def _perpendicular_shear(product):
    """Does the product carry a shear force set to act perpendicular to it?"""
    return ((product.get("shear") or 0.0) > 0
            and (product.get("shear_option") or "").strip().lower() == "perpendicular")


def _pile_line(product, line):
    """A GeoStudio pile whose shear acts perpendicular to it -> an xslope pile line.

    SLOPE/W applies the pile's <Shear> where the slip surface crosses the pile,
    perpendicular to the pile when <ShearOption> says so: on its Snailz example the
    saved column force at the vertical micropile is (-5900, 0), horizontal, where the
    slice base is inclined 42 degrees. An xslope pile line applies its H (force per
    unit width) at the crossing, perpendicular to the pile, so H is the shear divided
    by the out-of-plane spacing. The angle comes from the end points, as the piles
    sheet derives it."""
    from .slice import pile_force_angle
    spacing = product.get("spacing")
    (x1, y1), (x2, y2) = line["p1"], line["p2"]
    return {
        "x1": x1, "y1": y1, "x2": x2, "y2": y2,
        "H": product["shear"] / (spacing or 1.0),
        "theta_p": pile_force_angle(x1, y1, x2, y2),
        "D_pile": None, "S": spacing, "E": None, "I": None, "area": None,
        "V_cap": None, "M_cap": None, "head_fixity": "free", "tip_fixity": "free",
        "appl": "passive" if product.get("fofs_dependent") else "active",
        "label": product.get("name") or "pile",
    }


def _bond_limited(product, line):
    """Does this anchor's bond length stop short of the bar, so that its pullout
    develops over the bond length only? (The test ``_reinforcement`` applies.)"""
    bond = product.get("bond_length")
    p1, p2 = line["p1"], line["p2"]
    return bool(bond and (product.get("pullout") or 0.0) > 0
                and bond < math.hypot(p2[0] - p1[0], p2[1] - p1[1]))


def _interface_pullout(product, spacing):
    """GeoStudio's calculated pullout law -> xslope's (Adhesion, Delta), or (NaN, NaN).

    GeoStudio states the interface strength per unit AREA and multiplies it by a
    length measure xi to reach force per unit length of bar::

        r = xi * (a + sigma'v * tan(delta_gs))

    with xi = SurfaceAreaFactor for a geosynthetic (default 2.0 — soil bearing on
    both faces) and xi = pi * BondDiameter for an anchor or nail. xslope writes the
    two-faced planar case into the law itself::

        r = 2 * (Adhesion + sigma'v * tan(Delta))

    so the two agree exactly when the entered pair carries the factor xi/2::

        Adhesion  = a * xi / 2
        Delta     = atan( tan(delta_gs) * xi / 2 )

    For the SLOPE/W default (a geosynthetic at SAF = 2) that factor is 1 and the
    numbers transfer unchanged; a product that sets SAF = 1, or an anchor whose
    xi = pi*D is anything but 2, is scaled here rather than silently mismatched.
    The out-of-plane Spacing divides it for the same reason it divides every other
    capacity term: xslope stores reinforcement per unit width of slope.
    """
    if not product.get("calculated_pullout"):
        return float("nan"), float("nan")
    a = product.get("adhesion")
    d = product.get("shear_angle")
    if a is None and d is None:
        return float("nan"), float("nan")
    a = float(a or 0.0)
    d = float(d or 0.0)
    if not (0.0 < d < 90.0):
        # An interface with no friction angle is pure adhesion, which xslope's law
        # cannot state on its own: Delta has to be an angle strictly inside (0, 90).
        # Left unmapped, and reported.
        return float("nan"), float("nan")
    gtype = (product.get("type") or "").strip()
    if gtype == "Geosynthetic":
        xi = product.get("surface_area_factor")
        xi = 2.0 if xi is None else float(xi)
    else:                                    # anchor / nail: the bonded perimeter
        dia = product.get("bond_diameter")
        xi = math.pi * float(dia) if dia else 2.0
    factor = xi / (2.0 * (spacing or 1.0))
    delta = math.degrees(math.atan(math.tan(math.radians(d)) * factor))
    return a * factor, delta


_REINF_TYPE_OUT = {x: g for g, (x, _, _) in _REINF_TYPE.items()}   # xslope type -> GeoStudio
# GeoStudio has no tieback type: SLOPE/W's reinforcement types are the anchor, nail,
# geosynthetic, pile, user-defined and manufacturer products (Slope Stability Modeling,
# section 7.2), and no file of its own carries <Type>Tieback. An XSLOPE tieback goes
# out as GeoStudio's anchor, bonded over its bond length at the buried end.
_REINF_TYPE_OUT["tieback"] = "Anchor"

# An anchor's bond diameter that makes its bonded perimeter pi x D equal to 2, the
# factor XSLOPE's interface law carries (r = 2 x (Adhesion + sigma'v tan Delta)): with
# it SLOPE/W's calculated pullout (Equations 65, 67 and 69) is XSLOPE's law unchanged.
_ANCHOR_UNIT_DIAMETER = 2.0 / math.pi


def _reinforcement_out(r, gamma_water, shear=None, ground_surface=None):
    """One xslope reinforcement line -> a GeoStudio product, as the inverse of the import.

    xslope stores everything PER UNIT WIDTH already, so the product is written with
    ``Spacing`` 1 and the values unscaled. The bond length runs the other way:
    ``lp = t_max / rate`` on the way in, so ``rate = t_max / lp`` on the way out. An
    ``lp`` of zero means "fully anchored at once", which GeoStudio expresses as a pullout
    resistance so large it is never the limit.

    An anchor also gets its <BondLength>: ``lp`` when it is shorter than the bar (the
    import reads such an anchor back to the same Tmax and Lp), else the whole bar.
    Appl = passive is <FofSDependent>true. ``shear`` is the Tmax of the bar's
    '(shear)' companion line (see ``_shear_companions``), written as its <Shear>.

    Every product is written with <ForceDistribution>Concentrated: XSLOPE applies a
    line's force where the slip surface crosses it, which is SLOPE/W's Concentrated
    option. A product without the tag is GeoStudio's default, Distributed, which
    spreads the force over the columns between the bar's end and the crossing (Slope
    Stability Modeling, section 7.1.3). A geosynthetic that pulls along the failure
    surface (Dir = tangent) is SLOPE/W's load orientation 1, along the slice base
    (section 7.2.1). The interface pullout law (Adhesion, Delta) goes out as SLOPE/W's
    calculated pullout on a geosynthetic (surface area factor 2) or an anchor (bond
    diameter 2/pi), on which SLOPE/W's law is XSLOPE's.

    Returns (product_dict, [caveat, ...]) -- the caveats being everything the GeoStudio
    model cannot hold.
    """
    notes = []
    label = r.get('label') or ''
    t_max = float(r.get("t_max") or 0.0)
    lp1, lp2 = float(r.get("lp1") or 0.0), float(r.get("lp2") or 0.0)
    tend1, tend2 = float(r.get("tend1") or 0.0), float(r.get("tend2") or 0.0)

    lp = max(lp1, lp2)
    if lp1 > 0 and lp2 > 0 and abs(lp1 - lp2) > 1e-9 * max(lp1, lp2):
        notes.append(
            f"reinforcement {label!r} has a different bond length at each "
            f"end ({lp1:g} and {lp2:g}); GeoStudio has ONE pullout resistance per product, "
            f"so the longer was written — its capacity develops more slowly than xslope's")
    rate = (t_max / lp) if lp > 0 else t_max * 1.0e6      # 0 => never the limit

    plate = max(tend1, tend2)
    if tend1 > 0 and tend2 > 0:
        notes.append(
            f"reinforcement {label!r} has an end capacity at BOTH ends "
            f"({tend1:g} and {tend2:g}); GeoStudio has one plate capacity, so the larger "
            f"was written")
    # An end with no development length holds the whole Tmax at once. At the face (the
    # end nearer the ground, where the import puts the plate) that is a plate capacity
    # of Tmax; at the buried end GeoStudio has nothing to hold it with.
    if t_max > 0 and (lp1 == 0.0) != (lp2 == 0.0):
        face_is_1 = True
        if ground_surface is not None and not ground_surface.is_empty:
            from shapely.geometry import Point
            face_is_1 = (ground_surface.distance(Point(float(r["x1"]), float(r["y1"])))
                         <= ground_surface.distance(Point(float(r["x2"]),
                                                          float(r["y2"]))))
        if (lp1 == 0.0) == face_is_1:
            plate = max(plate, t_max)
        else:
            notes.append(
                f"reinforcement {label!r} holds its whole Tmax at its buried end (Lp = "
                f"0 there). GeoStudio develops a bar's force from its buried end by "
                f"pullout alone, so it was written developing over Lp = {lp:g} from "
                f"there, and its capacity near that end is lower than XSLOPE's")

    xtype = (r.get("type") or "").lower()
    gtype = _REINF_TYPE_OUT.get(xtype)
    if gtype is None:
        gtype = "Nail"
        notes.append(
            f"reinforcement {label!r} has type {r.get('type')!r}, which "
            f"GeoStudio does not have — written as a Nail, which is axial and unfactored; "
            f"check the force it develops")
    elif xtype == "tieback":
        notes.append(("tieback", label, gtype))      # named once, by the caller

    # GeoStudio stores the F-of-S dependence (<FofSDependent>true, absent = No), which
    # is xslope's Appl = passive. A nail or an anchor acts along the bar; a geosynthetic
    # acts along the bar or, with a load orientation of 1, along the slice base, which
    # is xslope's tangent direction.
    want_dir = _REINF_TYPE.get(gtype, (None, "axial", "active"))[1]
    have_dir = (r.get("dir") or want_dir).lower()
    from .fileio import _reinf_word
    fofs = _reinf_word(r.get("appl"), "active") == "passive"
    orientation = None
    if gtype == "Geosynthetic" and have_dir == "tangent":
        orientation = 1.0
    elif have_dir != want_dir:
        # Named once for all such lines, by the caller (_tangent_note).
        notes.append(("tangent", label, gtype))

    # The overburden pullout law. GeoStudio states the same law per unit AREA and
    # multiplies it by a length measure -- SurfaceAreaFactor for a geosynthetic,
    # pi*BondDiameter for an anchor (Equations 65, 68 and 69); its nail has no
    # calculated pullout (section 7.2.2). SAF = 2, or a bond diameter of 2/pi, makes
    # GeoStudio's rate 2*(a + sigma'v*tan delta), which is xslope's, so the pair
    # transfers unchanged.
    adhesion, delta = r.get("adhesion"), r.get("delta")
    has_law = (adhesion is not None and delta is not None
               and float(adhesion) == float(adhesion) and float(delta) == float(delta))
    interface = bond_diameter = None
    if has_law:
        if gtype in ("Geosynthetic", "Anchor"):
            interface = (float(adhesion), float(delta))
        else:
            notes.append(
                f"reinforcement {label!r} develops its pullout from the effective "
                f"overburden (Adhesion/Delta). SLOPE/W calculates the pullout from the "
                f"interface only for an anchor or a geosynthetic, so this "
                f"{gtype.lower()} was written with its constant pullout rate, and the "
                f"developed force will differ")

    # An anchor develops its pullout over its bond length at the buried end. The
    # import turns a bond shorter than the bar into Lp, so Lp goes back out as the
    # bond length; an Lp of zero, or one as long as the bar, is a bar bonded
    # throughout. GeoStudio's anchor has no bond along its free length, so near the
    # face its capacity is the plate capacity alone, where xslope's also builds up
    # from that end over Lp: the same wherever the plate holds the full Tmax. An
    # anchor on the interface law is bonded throughout, as xslope's law is.
    bond = None
    if gtype == "Anchor":
        length = math.hypot(float(r["x2"]) - float(r["x1"]),
                            float(r["y2"]) - float(r["y1"]))
        if interface is not None:
            bond = length
            bond_diameter = _ANCHOR_UNIT_DIAMETER
            # The constant rate is not in force, but it is written so that the bond
            # length the import derives from it (Lp = Tmax / rate) comes back.
            rate = rate / (math.pi * bond_diameter)
        else:
            bond = lp if 0.0 < lp < length else length
            if 0.0 < lp < length and plate < t_max:
                notes.append(
                    f"anchor {label!r} was written with a bond length of "
                    f"{lp:g} (its Lp) and a plate capacity of {plate:g}, below its Tmax "
                    f"of {t_max:g}. GeoStudio's anchor has no bond along its free "
                    f"length, so where a slip surface crosses that stretch GeoStudio "
                    f"holds it at the plate capacity, where xslope also counts the bond "
                    f"built up from the face end")

    return {"type": gtype, "name": str(r.get("label") or gtype), "spacing": 1.0,
            "tensile": t_max, "plate": plate, "pullout": rate,
            "interface": interface, "fofs": fofs, "bond_length": bond,
            "bond_diameter": bond_diameter, "orientation": orientation,
            "shear": shear}, notes


def _tangent_note(lines):
    """One caveat for the ``(label, GeoStudio type)`` pairs of the lines that act along
    the failure surface but were written as a type SLOPE/W applies along the bar."""
    labels = ", ".join(repr(label) for label, _ in lines)
    kinds = " or ".join(sorted({g.lower() for _, g in lines}))
    return (f"reinforcement {labels} {'acts' if len(lines) == 1 else 'act'} along the "
            f"failure surface (Dir = tangent) in XSLOPE. SLOPE/W applies a {kinds}'s "
            f"force along the bar; only its geosynthetic can pull along the slice base (a "
            f"load orientation of 1). {'It was' if len(lines) == 1 else 'They were'} "
            f"written as {'a ' + kinds if len(lines) == 1 else kinds + 's'}, so GeoStudio "
            f"applies the force along the bar and the factor of safety will differ")


def _pile_out(p, right_facing):
    """One XSLOPE pile line -> ``(product or None, [caveat, ...])``.

    SLOPE/W's pile carries one force, its shear, applied where the slip surface crosses
    the pile, perpendicular to the pile when <ShearOption> says so (Slope Stability
    Modeling, section 7.2.3; its Snailz example's saved column force at the vertical
    micropile is horizontal). An XSLOPE pile with a stated H applies H, per unit width,
    at the crossing, perpendicular to the pile: the same force, written with no
    out-of-plane spacing (SLOPE/W's own piles state none, and then quote the force per
    unit width). The import reads it back as the same pile."""
    from .slice import pile_force_angle
    label = p.get("label") or "pile"
    H = p.get("H")
    try:
        H = None if H is None or float(H) != float(H) else float(H)
    except (TypeError, ValueError):
        H = None
    if H is None:
        if p.get("D_pile") is not None and p.get("S") is not None:
            why = ("XSLOPE computes its force by Ito and Matsui from D and S, which "
                   "SLOPE/W's pile does not")
        else:
            why = "it has no force (H is blank)"
        return None, [f"pile {label!r} was not written: {why}. SLOPE/W's pile takes a "
                      f"stated shear force; enter it in GeoStudio"]
    if H <= 0:
        return None, [f"pile {label!r} was not written: its H is {H:g}, and SLOPE/W's "
                      f"pile adds no force without a positive shear"]
    notes = []
    x1, y1, x2, y2 = (float(p[k]) for k in ("x1", "y1", "x2", "y2"))
    tp = p.get("theta_p")
    if tp is not None and tp == tp:
        perp = pile_force_angle(x1, y1, x2, y2, right_facing)
        if perp is None or abs(float(tp) - float(perp)) > 1e-6:
            notes.append(
                f"pile {label!r} applies its force at a stated angle of {float(tp):g} "
                f"degrees in XSLOPE. SLOPE/W applies a pile's shear perpendicular to the "
                f"pile (or along the slip surface), so it was written perpendicular to "
                f"the pile")
    if (p.get("V_cap") is not None or p.get("M_cap") is not None) and p.get("S"):
        notes.append(
            f"pile {label!r} has a structural capacity (V_cap or M_cap) that XSLOPE caps "
            f"its force with. SLOPE/W's pile has none, so its shear was written as H = "
            f"{H:g}, uncapped")
    from .fileio import _reinf_word
    if _reinf_word(p.get("appl"), "active") == "passive":
        notes.append(
            f"pile {label!r} is passive in XSLOPE (its force is divided by the factor "
            f"of safety). SLOPE/W's pile has no F of S dependence (Slope Stability "
            f"Modeling, Table 10), so GeoStudio applies the whole force")
    return {"type": _PILE_TYPE, "name": str(label), "shear": H,
            "shear_option": "Perpendicular"}, notes


def _shear_companions(lines):
    """``{index of a shear line: index of the bar it belongs to}`` over xslope's
    reinforcement lines.

    The import brings an anchor's or nail's GeoStudio <Shear> in as a second line on
    the same bar: Dir = tangent, no development length and no end capacity at either
    end, so it is the whole force wherever a slip surface crosses the bar. Such a line
    lying on an axial anchor or nail of the same type and Appl is that bar's shear,
    and goes back out as the bar's <Shear> rather than as a product of its own."""
    def ends(r):
        return {(round(float(r["x1"]), 9), round(float(r["y1"]), 9)),
                (round(float(r["x2"]), 9), round(float(r["y2"]), 9))}

    from .fileio import _reinf_word

    def word(r, key, default):
        return _reinf_word(r.get(key), default)

    out = {}
    for i, s in enumerate(lines):
        if word(s, "dir", "tangent") != "tangent" or \
                word(s, "type", "") not in ("anchor", "nail"):
            continue
        if any(float(s.get(k) or 0.0) != 0.0 for k in ("lp1", "lp2", "tend1", "tend2")):
            continue
        for j, b in enumerate(lines):
            if j == i or j in out or j in out.values():
                continue
            if word(b, "dir", "axial") == "axial" and \
                    word(b, "type", "") == word(s, "type", "") and \
                    word(b, "appl", "active") == word(s, "appl", "active") and \
                    ends(b) == ends(s):
                out[i] = j
                break
    return out


def _line_load_out(ll):
    """xslope line-load angle (CCW from +x) -> GeoStudio trend/plunge.

    Plunge is the angle BELOW horizontal; trend picks which way along x. The inverse of
    what the reader does, and anchored to a real file: the Amherst wall's facing load is
    Trend=0 / Plunge=90, i.e. straight down, which is xslope's -90.
    """
    ang = math.radians(float(ll.get("angle", -90.0)))
    dx, dy = math.cos(ang), math.sin(ang)
    plunge = math.degrees(math.atan2(-dy, abs(dx)))     # >0 is downward
    trend = 0.0 if dx >= 0 else 180.0
    return trend, plunge


def _dload_pressure_at(blocks, x):
    """The pressure a set of dload blocks applies at x (0 outside them)."""
    for b in blocks:
        xs = [p["X"] for p in b]
        if not xs or x < min(xs) - 1e-9 or x > max(xs) + 1e-9:
            continue
        for p, q in zip(b, b[1:]):
            lo, hi = sorted((p["X"], q["X"]))
            if lo - 1e-9 <= x <= hi + 1e-9:
                if abs(q["X"] - p["X"]) < 1e-12:
                    return max(p["Normal"], q["Normal"])
                t = (x - p["X"]) / (q["X"] - p["X"])
                return p["Normal"] + t * (q["Normal"] - p["Normal"])
    return 0.0


def _line_side(a, b, x_range=None):
    """Where polyline ``b`` lies relative to polyline ``a`` over the x-range they
    share (within ``x_range``, if given): 'above', 'below', or None when they cross,
    touch or do not overlap."""
    if len(a) < 2 or len(b) < 2:
        return None
    lo = max(min(x for x, _ in a), min(x for x, _ in b))
    hi = min(max(x for x, _ in a), max(x for x, _ in b))
    if x_range is not None:
        lo, hi = max(lo, x_range[0]), min(hi, x_range[1])
    if hi <= lo:
        return None
    xs = sorted({x for x, _ in a + b if lo <= x <= hi} | {lo, hi})
    d = [yb - ya for ya, yb in ((_y_along(a, x), _y_along(b, x)) for x in xs)
         if ya is not None and yb is not None]
    if not d:
        return None
    if all(v > 1e-9 for v in d):
        return "above"
    if all(v < -1e-9 for v in d):
        return "below"
    return None


def _per_unit_width(blocks):
    """Vertical surcharge blocks with each pressure scaled by cos(beta), the ground's
    inclination under it, so that xslope's vertical load (pressure x the length of the
    slice top) is SLOPE/W's (unit weight x depth x the column's width). A block whose
    ground bends is split at the bend, since the pressure steps there. On level
    ground the blocks are returned unchanged."""
    out = []
    for block in blocks:
        run, prev = [], None
        for p, q in zip(block, block[1:]):
            length = math.hypot(q["X"] - p["X"], q["Y"] - p["Y"])
            c = abs(q["X"] - p["X"]) / length if length > 0 else 1.0
            if prev is None or abs(c - prev) > 1e-12:
                if len(run) >= 2:
                    out.append(run)
                run = [dict(p, Normal=p["Normal"] * c)]
                prev = c
            run.append(dict(q, Normal=q["Normal"] * c))
        if len(run) >= 2:
            out.append(run)
    return out


def _blank_material(name):
    """A material with xslope's full key set, everything zeroed but the name —
    the same shape ``load_slope_data`` produces."""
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


#: GeoStudio's probabilistic parameter names -> the xslope material sigma they are.
#: The Total* names belong to a total-stress material (the undrained one keeps its
#: strength in <Cohesion>), which _strength imports into the SAME c/phi slots, so its
#: standard deviation belongs in the same sigma slot.
_PROB_SIGMA = {
    "Applied.UnitWeight": "sigma_gamma",
    "Applied.EffectiveCohesion": "sigma_c",
    "Applied.TotalCohesion": "sigma_c",
    "Applied.EffectivePhi": "sigma_phi",
    "Applied.TotalPhi": "sigma_phi",
}


def _apply_prob_modifiers(analysis, mat_index, materials, bedrock, caveats):
    """Import a probabilistic analysis's standard deviations onto the materials.

    SLOPE/W states uncertainty as a distribution of the DEVIATION from the applied
    value -- ``Normal(Mean=0,SD=1150,...)`` -- so its SD is exactly xslope's sigma for
    that parameter, in the file's own units, and needs no conversion. Dropping these
    was silent and total: a probabilistic model arrived with every sigma zero, so
    ``reliability()`` refused it for having no standard deviations at all.

    Everything SLOPE/W can vary that xslope's sigma set has no slot for (Ru, load and
    reinforcement modifiers), and every distribution that is not normal, is reported
    rather than approximated.
    """
    if (analysis.get("sampling") or "") == "Sensitivity":
        # SLOPE/W solves the slope at a range of values of each parameter, about the
        # value the file states. The stated values are its base case.
        what = []
        for key, fn in analysis.get("sensitivity") or []:
            km = _PROB_KEY_RE.match(key or "")
            if km and int(km.group(1)) in mat_index:
                what.append(f"'{materials[mat_index[int(km.group(1))]]['name']}' "
                            f"{km.group(2)} ({fn})")
            else:
                what.append(f"{key} ({fn})")
        caveats.append(
            "this is a SLOPE/W sensitivity analysis: SLOPE/W solves the slope over a "
            "range of values of "
            + (", ".join(what) if what else "its sensitivity parameters")
            + ", about the values the file states. The import takes the stated "
              "values, SLOPE/W's base case, so a deterministic XSLOPE solve compares "
              "with that case. XSLOPE's own sweep (Run → Parametric… in Studio, "
              "sensitivity() in Python) is a run option the import does not set up")
        return
    if (analysis.get("sampling") or "") != "Probabilistic":
        return
    mods = analysis.get("modifiers") or []
    imported, dropped, truncated, correlated = [], [], [], []

    for mod in mods:
        mat_id, prop = mod.get("mat_id"), mod.get("prop")
        if mat_id is None:
            dropped.append(f"{mod['key']} (not a material parameter)")
            continue
        if mat_id not in mat_index:
            continue                       # a material this analysis does not use
        mat = materials[mat_index[mat_id]]
        name = mat["name"]
        field = _PROB_SIGMA.get(prop)
        if field is None:
            dropped.append(f"'{name}' {prop} (no xslope equivalent)")
            continue
        if mat_id in bedrock and field != "sigma_gamma":
            # A Bedrock material's c/phi are not imported at all -- it cannot fail --
            # so a standard deviation on them has nothing to attach to.
            dropped.append(f"'{name}' {prop} (impenetrable Bedrock has no strength)")
            continue
        if mod.get("dist") != "Normal":
            dropped.append(f"'{name}' {prop} ({mod.get('dist') or 'unreadable'} "
                           f"distribution; xslope's reliability is normal/lognormal "
                           f"about the mean)")
            continue
        sd = mod["params"].get("SD")
        if not isinstance(sd, float) or not sd > 0:
            dropped.append(f"'{name}' {prop} (no usable standard deviation)")
            continue
        mean = mod["params"].get("Mean", 0.0)
        if isinstance(mean, float) and mean != 0.0:
            dropped.append(f"'{name}' {prop} mean shift of {mean:g} (xslope varies "
                           f"about the entered value)")
        mat[field] = sd
        imported.append(f"'{name}' {prop} -> {field} = {sd:g}")
        if any(k in mod["params"] for k in ("Min", "Max")):
            truncated.append(f"'{name}' {prop}")
        if mod.get("corr_tag") and mod.get("corr"):
            correlated.append(f"'{name}' {prop} with {mod['corr_tag']} "
                              f"(r = {mod['corr']:g})")

    trials = analysis.get("trials")
    if imported:
        caveats.append(
            f"this is a PROBABILISTIC SLOPE/W analysis"
            + (f" ({int(trials)} Monte Carlo trials)" if trials else "")
            + f" — {len(imported)} standard deviation(s) were imported into the mat "
              f"sheet: {', '.join(imported)}. Run reliability() (or reliability_mc) "
              f"to use them; a deterministic solve ignores them")
    elif mods:
        caveats.append(
            "this is a PROBABILISTIC SLOPE/W analysis, but none of its standard "
            "deviations could be imported (see below) — the model arrives "
            "deterministic")
    if truncated:
        caveats.append(
            f"SLOPE/W truncates the sampled range for {', '.join(truncated)} (a Min/Max "
            f"on the distribution) — xslope has no truncation, so its sampled tails are "
            f"wider than SLOPE/W's")
    if correlated:
        caveats.append(
            f"correlated parameters {', '.join(correlated)} — xslope's reliability "
            f"treats material parameters as independent, so the correlation is not "
            f"reproduced")
    if dropped:
        caveats.append(
            f"probabilistic parameter(s) not imported: {', '.join(dropped)}")


def _import_seep(gsz, analysis, step, caveats, polygons, own=False):
    """Pick a time step and read its SEEP/W field. Returns (mesh, u, step) or None.

    ``own`` reads a SEEP/W analysis's own result folder (an import of the SEEP/W
    analysis itself), where the default step is the last one saved: there is no
    factor of safety to pick a governing step by."""
    name = analysis["name"]
    steps = gsz_seep_steps(gsz, name)
    if not steps:
        return None
    if own:
        got = read_gsz_seep(gsz, name, step, polygons)
        if got is None:
            return None
        mesh, u, chosen = got
        t = next((s["time"] for s in steps if s["step"] == chosen), None)
        transient = (analysis.get("method") or "") == "Transient"
        caveats.append(
            f"SEEP/W's own solved pore pressures came across as a finite element field "
            f"({len(mesh['nodes'])} nodes"
            + (f", step {chosen}, t = {t:g} sec" if transient and t is not None else "")
            + "), on the mesh SEEP/W solved on, with every material set to the 'seep' "
              "option"
            + (f". It is the last of the {len(steps) - 1} steps SEEP/W saved; re-import "
               f"with step='NNN' for another" if transient and step is None else ""))
        return mesh, u, chosen

    if step is None and len(steps) > 1:
        # An xslope model is ONE state in time; SLOPE/W solved every step, and the
        # factor of safety differs at each. Default to the step SLOPE/W itself found
        # most critical -- the condition a drawdown analysis exists to find. Picking
        # first or last instead would be arbitrary, and would quietly answer a
        # different question than the one the file was built to ask.
        scored = []
        for s in steps:
            trials = read_gsz_results(gsz, name, s["step"])
            if trials:
                scored.append((min(t["fs"] for t in trials), s))
        if scored:
            worst_fs, worst = min(scored, key=lambda p: p[0])
            step = worst["step"]
            table = ", ".join(f"{s['step']}={fs:.3f}" for fs, s in scored)
            caveats.append(
                f"this analysis is transient: SLOPE/W solved it at {len(steps)} saved "
                f"time steps, with factors of safety {table}. An xslope model is one "
                f"state in time, so step {step} was imported — the GOVERNING one, where "
                f"SLOPE/W's own factor of safety is lowest ({worst_fs:.3f}) at t = "
                f"{worst['time']:g}. Re-import with step='NNN' for any of the others")

    got = read_gsz_seep(gsz, name, step, polygons)
    if got is None:
        return None
    mesh, u, chosen = got
    caveats.append(
        f"pore pressure came from the parent SEEP/W analysis as a finite element field "
        f"({len(mesh['nodes'])} nodes, step {chosen}) — imported onto the mesh SEEP/W "
        f"solved on, with every material set to the 'seep' option. It is SLOPE/W's own "
        f"pore pressure. xslope did not run the seepage analysis")
    return mesh, u, chosen


def _spatial_pore_pressure(gsz, data_ref, gamma_water, polygons):
    """SLOPE/W's spatial pore-pressure function (its water option '3DFunction') as an
    XSLOPE pore-pressure field: ``(mesh, u, info)``, or ``(None, None, reason)``.

    The function is a set of points, each with a pressure head, which SLOPE/W
    interpolates between. Where the file also holds the mesh SLOPE/W interpolates on
    (the function's <Nodes> and <Elements>, quadrilaterals and triangles through the
    points), the field is that mesh, with u = gamma_w x the head at each node: XSLOPE's
    interpolation within its elements then gives SLOPE/W's own pore pressure (to
    0.001 kPa at every slice base of the critical slip surface on both of SLOPE/W's
    examples, Lanester's embankment and its Spatial Function example). Without that
    mesh the points are triangulated (Delaunay), which differs from SLOPE/W's mesh
    between the points: by up to 1.8 kPa on Lanester's critical slip surface.
    ``info`` is ``{'name', 'points', 'elements', 'own_mesh', 'model'}``."""
    fns = gsz.get("fn3ds") or {}
    m = re.match(r"\s*3DFns-(\d+)\s*$", data_ref or "")
    fn = fns.get(int(m.group(1))) if m else None
    if fn is None:
        return None, None, "the file does not hold the spatial function it names"
    name = fn.get("name") or "spatial function"
    if (fn.get("output") or "") != "PressureHead":
        return None, None, (f"its spatial function '{name}' gives "
                            f"{fn.get('output') or 'an unstated quantity'}, not the "
                            f"pressure head XSLOPE can read")
    pts = fn.get("points") or []
    if len(pts) < 3:
        return None, None, f"its spatial function '{name}' has fewer than three points"
    span = max(1.0, max(p[0] for p in pts) - min(p[0] for p in pts),
               max(p[1] for p in pts) - min(p[1] for p in pts))
    key = lambda x, y: (round(x / span, 9), round(y / span, 9))   # noqa: E731
    head = {key(x, y): z for x, y, z in pts}

    nodes = elements = None
    own_mesh = False
    own = fn.get("nodes") or []
    els = [e for e in (fn.get("elements") or []) if e]
    if own and own[0] is None and len(own) > 1 and all(own[1:]) and els and all(
            len(e) in (3, 4) and all(1 <= i < len(own) for i in e) for e in els) \
            and all(key(*n) in head for n in own[1:]):
        nodes = np.array(own[1:], dtype=float)
        heads = [head[key(x, y)] for x, y in own[1:]]
        elements = [[i - 1 for i in e] for e in els]
        own_mesh = True
    if nodes is None:
        from scipy.spatial import Delaunay
        try:
            tri = Delaunay(np.array([(x, y) for x, y, _ in pts], dtype=float))
        except Exception:                                  # noqa: BLE001
            return None, None, (f"the points of its spatial function '{name}' cannot "
                                f"be triangulated (they lie on one line)")
        nodes = np.array([(x, y) for x, y, _ in pts], dtype=float)
        heads = [z for _, _, z in pts]
        elements = [[int(i) for i in t] for t in tri.simplices]
    types = np.array([len(e) for e in elements], dtype=int)
    el = np.array([e + [0] * (8 - len(e)) for e in elements], dtype=int)
    ensure_ccw_elements(nodes, el, types)
    u = gamma_water * np.array(heads, dtype=float)
    mesh = {"nodes": nodes, "elements": el, "element_types": types,
            "element_materials": _element_materials(nodes, el, types, polygons)}
    return mesh, u, {"name": name, "points": len(pts), "elements": len(el),
                     "own_mesh": own_mesh, "model": fn.get("model") or ""}


def _piezo_short_ends(line, ground_surface, domain_polygon, which="piezometric surface",
                      solved=True):
    """The import note for a piezometric line that stops short of the model's edges,
    or None when it spans them. The line itself is imported as drawn.

    SLOPE/W applies no pore pressure outside a line's x-range (not documented; its
    saved slice results read exactly zero there). XSLOPE has no such rule: its slicer
    refuses a slice past a line's end, and the preflight warns (piezo.extent_short).
    The import does not invent the missing water. The note says what SLOPE/W did and,
    for each short end, what the end's position suggests the user do: an end on the
    ground surface is a water table coming out on the ground; one above the ground at
    the model's edge is a pool, which continues level; one below the ground goes on
    as the water does, which only the user knows.
    """
    if len(line) < 2 or domain_polygon is None or domain_polygon.is_empty:
        return None
    x0m, y0m, x1m, y1m = domain_polygon.bounds
    pts = sorted(line)
    tol_x = 1e-6 * max(1.0, x1m - x0m)
    # "On the ground": within 0.1% of the model's size. Walter Bouldin's line ends
    # 0.08 ft above the ground on a model 216 ft wide; the other short ends in
    # SLOPE/W's files are tens of feet off it.
    tol_y = 1e-3 * max(1.0, x1m - x0m, y1m - y0m)
    ends = []
    for side, (x, y), edge in (("left", pts[0], x0m), ("right", pts[-1], x1m)):
        if (side == "left" and x <= edge + tol_x) or (side == "right" and x >= edge - tol_x):
            continue
        past = f"{side} of x = {x:g}"
        yg = _y_on(ground_surface, x)
        if yg is not None and abs(y - yg) <= tol_y:
            advice = (f"At its {side} end the line is on the ground surface: the water "
                      f"table comes out on the ground there. If the water continues, "
                      f"extend the line along the ground surface to x = {edge:g}")
        elif yg is not None and y > yg:
            advice = (f"At its {side} end the line is {y - yg:.3g} above the ground: a "
                      f"pool. Extend the line level to x = {edge:g}")
        else:
            below = "" if yg is None else f"{yg - y:.3g} "
            advice = (f"At its {side} end the line is {below}below the ground. Extend "
                      f"it to x = {edge:g} as the water continues")
        ends.append((past, advice))
    if not ends:
        return None
    pasts = " and ".join(p for p, _ in ends)
    return (
        f"the {which} stops short of the model: it runs from x = {pts[0][0]:g} to "
        f"{pts[-1][0]:g}, and the model from x = {x0m:g} to {x1m:g}. SLOPE/W applies "
        f"no pore pressure outside a line's x-range; XSLOPE refuses a slice there "
        f"instead. "
        + (f"This file's SLOPE/W results were computed with no water {pasts}. "
           if solved else f"SLOPE/W would compute this file with no water {pasts}. ")
        + ". ".join(a for _, a in ends))


def _circle_past_line(trial, lines, domain_polygon):
    """Does the sliding mass of SLOPE/W's trial circle ``trial`` (xo, yo, r) reach
    past either end of any of ``lines``, where XSLOPE's slicer refuses a slice?"""
    if not lines or domain_polygon is None or domain_polygon.is_empty:
        return False
    from shapely.geometry import Point
    mass = Point(trial["xo"], trial["yo"]).buffer(trial["r"], 256).intersection(
        domain_polygon)
    if mass.is_empty:
        return False
    x0, _, x1, _ = mass.bounds
    tol = 1e-6 * max(1.0, x1 - x0)
    return any(x0 < min(p[0] for p in ln) - tol or x1 > max(p[0] for p in ln) + tol
               for ln in lines if len(ln) >= 2)


def _line_on_ground(line, ground_surface, n=20):
    """The x ranges, as ``[(x0, x1), ...]``, where a SLOPING stretch of a piezometric
    line runs along the ground surface -- where SLOPE/W's phreatic correction leaves
    the head alone and an XSLOPE 'phreatic' line does not (Greco's weak-layer slope,
    the one verification file with the correction on). A level stretch is skipped:
    cos^2 of a zero slope is 1, so the two agree there anyway. No file shows what
    SLOPE/W does where a sloping line is above the ground, so that is not claimed."""
    if ground_surface is None or ground_surface.is_empty or len(line) < 2:
        return []
    gx0, _, gx1, _ = ground_surface.bounds
    tol = 1e-6 * max(1.0, gx1 - gx0)
    spans = []
    for (xa, ya), (xb, yb) in zip(line, line[1:]):
        if abs(xb - xa) < 1e-12 or abs(yb - ya) < 1e-12:
            continue
        on = []
        for k in range(n + 1):
            x = xa + (xb - xa) * k / n
            yg = _y_on(ground_surface, x)
            if yg is not None and abs(ya + (yb - ya) * k / n - yg) <= tol:
                on.append(x)
        if on:
            lo, hi = min(on), max(on)
            if spans and lo <= spans[-1][1] + tol:
                spans[-1] = (spans[-1][0], max(spans[-1][1], hi))
            else:
                spans.append((lo, hi))
    return [(a, b) for a, b in spans if b - a > tol]


def _kc1_envelope(c_r, phi_r, phi):
    """XSLOPE's K_c = 1 envelope ``(d, psi)`` from SLOPE/W's drawdown strengths.

    A SLOPE/W material's <DrawdownCohesion> and <DrawdownPhi> are c_R and phi_R, the
    intercept and slope of the R (total stress) envelope drawn tangent to the Mohr
    circles. SLOPE/W turns them into the isotropic-consolidation envelope by its
    Eqs. 77-78 (Slope Stability Modeling, sec. 9.3), the same as Duncan, Wright and
    Brandon's (2014) Eqs. 9.6-9.7:

        d   = c_R cos(phi_R) cos(phi') / (1 - sin(phi_R))
        psi = atan( sin(phi_R) cos(phi') / (1 - sin(phi_R)) )

    That envelope is XSLOPE's d and psi. On SLOPE/W's four rapid drawdown examples,
    scored on SLOPE/W's own critical circles, the converted pair lands within 1.9% of
    SLOPE/W's factor of safety; c_R and phi_R taken as d and psi unchanged land 4-10%
    low. ``None`` when phi_R or phi' is 90 degrees or more, where the equations fail.
    """
    if not (phi_r < 90.0 and phi < 90.0):
        return None
    sr, cr = math.sin(math.radians(phi_r)), math.cos(math.radians(phi_r))
    cp = math.cos(math.radians(phi))
    return (c_r * cr * cp / (1.0 - sr),
            math.degrees(math.atan(sr * cp / (1.0 - sr))))


def _r_envelope(d, psi, phi):
    """The inverse of :func:`_kc1_envelope`: the ``(c_R, phi_R)`` that SLOPE/W converts
    back to exactly this ``(d, psi)``. With t = tan(psi) / cos(phi'), Eq. 78 gives
    sin(phi_R) = t / (1 + t), and Eq. 77 then gives c_R. ``None`` when phi' is 90
    degrees or more, or psi is negative."""
    if not (0.0 <= psi < 90.0 and phi < 90.0):
        return None
    cp = math.cos(math.radians(phi))
    t = math.tan(math.radians(psi)) / cp
    sr = t / (1.0 + t)
    phi_r = math.degrees(math.asin(sr))
    return d * (1.0 - sr) / (math.cos(math.radians(phi_r)) * cp), phi_r


def _y_along(line, x):
    """The elevation of a polyline at ``x``, or None outside its x-extent."""
    for (xa, ya), (xb, yb) in zip(line, line[1:]):
        lo, hi = min(xa, xb), max(xa, xb)
        if lo <= x <= hi:
            return ya if xb == xa else ya + (yb - ya) * (x - xa) / (xb - xa)
    return None


def _before_after(a, b):
    """Which of two piezometric surfaces is the water before drawdown.

    Returns ``(high, low, crossing)``: ``high`` stands at or above ``low`` wherever
    both are defined unless ``crossing`` is the x of a point where the order flips, in
    which case ``high`` is the one that is higher on average over their common
    extent."""
    xs = sorted({x for x, _ in a} | {x for x, _ in b})
    diffs = []
    for x in xs:
        ya, yb = _y_along(a, x), _y_along(b, x)
        if ya is not None and yb is not None:
            diffs.append((x, ya - yb))
    if not diffs:                       # no common extent: compare their averages
        ma = sum(y for _, y in a) / len(a)
        mb = sum(y for _, y in b) / len(b)
        return (a, b, None) if ma >= mb else (b, a, None)
    ys = [y for _, y in a + b]
    tol = 1e-9 * max(1.0, max(ys) - min(ys))
    signs = [(x, 1 if dy > tol else -1) for x, dy in diffs if abs(dy) > tol]
    if all(s > 0 for _, s in signs):
        return a, b, None
    if all(s < 0 for _, s in signs):
        return b, a, None
    flip = next(x for (x, s), (_, s0) in zip(signs[1:], signs) if s != s0)
    mean = sum(dy for _, dy in diffs) / len(diffs)
    return (a, b, flip) if mean >= 0 else (b, a, flip)


def _rapid_drawdown(gsz, used, materials, bedrock, stab, option, piezo_line):
    """Map a SLOPE/W staged rapid drawdown onto XSLOPE's own.

    SLOPE/W (after Duncan, Wright and Wong 1990) reads two piezometric surfaces, the
    higher as the water before drawdown and the lower as the water after it, and an R
    envelope (c_R, phi_R) on each soil that does not drain; a free-draining soil has
    neither. XSLOPE's rapid drawdown takes the same three things: piezo line 1, piezo
    line 2, and the K_c = 1 envelope (d, psi) on each Mohr-Coulomb material that does
    not drain, converted from c_R and phi_R by SLOPE/W's own equations
    (:func:`_kc1_envelope`).

    Sets ``d`` and ``psi`` on ``materials`` in place and returns ``(line1, line2,
    caveats)``. Anything that is not simply two surfaces, one above the other, with
    drawdown strengths on Mohr-Coulomb soils, is reported.
    """
    caveats, soils, free = [], [], []
    for mid, mat in zip(used, materials):
        src = gsz["materials"][mid]
        s = src["strength"]
        try:
            c_r = float(s.get("DrawdownCohesion") or 0.0)
            phi_r = float(s.get("DrawdownPhi") or 0.0)
        except ValueError:
            caveats.append(
                f"material '{src['name']}' has drawdown strengths XSLOPE cannot read "
                f"(c_R = {s.get('DrawdownCohesion')!r}, phi_R = "
                f"{s.get('DrawdownPhi')!r}), so it was imported as free-draining. Set "
                f"its d and psi by hand")
            continue
        if mid in bedrock:
            continue
        if not (c_r or phi_r):
            free.append(repr(src["name"]))
            continue
        if src["model"] != "MohrCoulomb":
            caveats.append(
                f"material '{src['name']}' carries drawdown strengths (c_R = {c_r:g}, "
                f"phi_R = {phi_r:g}), but SLOPE/W's staged rapid drawdown reads them only "
                f"on a Mohr-Coulomb soil, and this one is {src['model'] or 'unnamed'}. "
                f"They were not imported")
            continue
        env = _kc1_envelope(c_r, phi_r, mat["phi"])
        if env is None:
            caveats.append(
                f"material '{src['name']}' has drawdown strengths c_R = {c_r:g}, "
                f"phi_R = {phi_r:g} with phi' = {mat['phi']:g}, which SLOPE/W's "
                f"conversion cannot take, so it was imported as free-draining. Set its "
                f"d and psi by hand")
            continue
        mat["d"], mat["psi"] = env
        soils.append(f"'{src['name']}' c_R = {c_r:g}, phi_R = {phi_r:g} -> "
                     f"d = {env[0]:.4g}, psi = {env[1]:.3g}")
        if (env[0] == 0.0) != (env[1] == 0.0):
            caveats.append(
                f"material '{src['name']}' has c_R = {c_r:g} and phi_R = {phi_r:g}, so "
                f"one of its d and psi is zero. XSLOPE reads a zero there as a blank "
                f"and refuses a rapid drawdown on a material with only one of the "
                f"two, so this model will not run as one until that is resolved")

    # The water before and after drawdown.
    line1, line2, how = list(piezo_line), [], None
    surfaces = stab.get("piezo", {})
    lines = [(sid, list(pts)) for sid, pts in surfaces.items() if len(pts) >= 2]
    if option not in ("PiezoSurface", "PiezoSurfaceBbar"):
        caveats.append(
            f"SLOPE/W's staged rapid drawdown here takes its pore pressure from its "
            f"'{option}' option. XSLOPE's takes the water before and after drawdown "
            f"as piezo lines 1 and 2, and this file states neither, so set both before "
            f"running XSLOPE's rapid drawdown")
    elif len(lines) < 2:
        caveats.append(
            f"SLOPE/W's staged rapid drawdown reads two piezometric surfaces, the water "
            f"before and after drawdown, and this analysis has {len(lines)}. "
            + ("It was imported as piezo line 1. " if lines else "")
            + "Draw piezo line 2, the water after drawdown, before running XSLOPE's "
              "rapid drawdown")
    else:
        if len(lines) > 2:
            mean = {sid: sum(y for _, y in pts) / len(pts) for sid, pts in lines}
            hi_id = max(mean, key=mean.get)
            lo_id = min(mean, key=mean.get)
            caveats.append(
                f"SLOPE/W's staged rapid drawdown reads two piezometric surfaces, and "
                f"this analysis has {len(lines)}. XSLOPE took the highest (ID {hi_id}) "
                f"as the water before drawdown and the lowest (ID {lo_id}) as the water "
                f"after it; the others were not imported")
            lines = [(sid, pts) for sid, pts in lines if sid in (hi_id, lo_id)]
        (ida, a), (idb, b) = lines
        high, low, crossing = _before_after(a, b)
        hi_id, lo_id = (ida, idb) if high is a else (idb, ida)
        line1, line2 = high, low
        if crossing is not None:
            caveats.append(
                f"SLOPE/W's two piezometric surfaces cross near x = {crossing:g}, so "
                f"neither is the water before drawdown everywhere. XSLOPE took surface "
                f"{hi_id}, the higher on average, as piezo line 1 (before drawdown) and "
                f"surface {lo_id} as piezo line 2. Check them against the GeoStudio "
                f"model")
        uses = stab.get("material_piezo", {})
        lowered = [repr(gsz["materials"][mid]["name"]) for mid in used
                   if uses.get(mid) == lo_id and mid not in bedrock]
        if lowered:
            caveats.append(
                f"SLOPE/W assigns {', '.join(lowered)} to the lowered piezometric "
                f"surface. In XSLOPE's rapid drawdown every material that takes its "
                f"pore pressure from a line reads line 1 before drawdown and line 2 "
                f"after it, so check that material's water against the GeoStudio model")
        how = ("the full-pool piezometric surface as piezo line 1, the lowered one "
               + (f"({', '.join(f'({x:g}, {y:g})' for x, y in low)}) "
                  if len(low) <= 12 else "")
               + "as piezo line 2")

    caveats.insert(0, (
        "SLOPE/W solved this analysis as a staged rapid drawdown (Duncan, Wright and "
        "Wong 1990), and it was imported as XSLOPE's rapid drawdown"
        + (f": {how}" if how else "")
        + (f"{', and' if how else ':'} the drawdown strengths as d and psi, converted "
           f"from SLOPE/W's R envelope by its own equations ({'; '.join(soils)})"
           if soils else
           ". No soil carries drawdown strengths, so every soil drains and XSLOPE's "
           "rapid drawdown refuses the model until one is given d and psi")
        + (f". {', '.join(free)} carr{'ies' if len(free) == 1 else 'y'} none and "
           f"drain{'s' if len(free) == 1 else ''} freely" if free and soils else "")
        + ". An XSLOPE file does not record which analysis to run, so run it as a rapid "
          "drawdown (in Studio, Run LEM with Rapid drawdown ticked; in a script, "
          "rapid=True). Run as an ordinary analysis it is the slope before drawdown, "
          "and its factor of safety is not SLOPE/W's"))
    return line1, line2, caveats


# SLOPE/W's partial factor keys, in words.
_FACTOR_WORDS = {
    "PermanentLoads": "permanent loads", "VariableLoads": "variable loads",
    "SoilWeight": "soil weight", "EffectiveCohesion": "c'",
    "EffectiveTanPhi": "tan phi'", "UndrainedStrength": "undrained strength",
    "ShearStrengthOther": "other shear strengths",
    "PulloutResistance": "pullout resistance",
    "StructuralCapacities": "structural capacities",
    "CompressiveStrength": "compressive strength",
    "SeismicCoefficients": "seismic coefficients", "EarthResistance": "earth resistance",
}


def _design_factor_caveat(gsz, dfid):
    """The caveat for an analysis SLOPE/W solves with a set of partial factors.

    A set (<DesignFactors>, named by the analysis's <Control><DesignFactorID>) gives
    each factor a favorable and an unfavorable value: the strengths are divided by
    theirs, the loads multiplied. The caveat names every factor that is not 1."""
    try:
        ds = gsz.get("design_factors", {}).get(int(dfid))
    except (TypeError, ValueError):
        ds = None
    if ds is None:
        return (f"SLOPE/W applies partial factor set {dfid} to this analysis, which the "
                f"file does not define. XSLOPE applies no partial factors, so its factor "
                f"of safety is not SLOPE/W's factored one")
    parts = []
    for key, fav, unfav in ds["factors"]:
        vals = []
        for v, side in ((fav, "favorable"), (unfav, "unfavorable")):
            try:
                x = float(v)
            except ValueError:
                continue
            if abs(x - 1.0) > 1e-12:
                vals.append((x, side))
        if not vals:
            continue
        word = _FACTOR_WORDS.get(key, key)
        if len(vals) == 1 and vals[0][1] == "favorable":
            parts.append(f"{word} {vals[0][0]:g}")
        else:
            parts.append(f"{word} " + " and ".join(f"{x:g} ({s})" for x, s in vals))
    if not parts:
        return (f"SLOPE/W applies the partial factor set '{ds['name']}' to this "
                f"analysis, and every factor in it is 1, so the model is unchanged by it")
    return (f"SLOPE/W applies the partial factors of '{ds['name']}' to this analysis: "
            f"{', '.join(parts)}. XSLOPE applies no partial factors, so the strengths "
            f"and loads were imported as the file states them, and XSLOPE's factor of "
            f"safety is not SLOPE/W's factored one. To compare the two, divide each "
            f"strength by its factor and scale each load by its own before solving")


def _unit_weight_above_wt(gsz, used, materials):
    """Apply SLOPE/W's unit weight above the water table to ``materials``; the caveats.

    A SLOPE/W material weighs <UnitWeight> everywhere unless its
    <SlopeUseUnitWeightAboveWT> switch says otherwise; a <DryWeight> without the
    switch is a value SLOPE/W keeps but does not use (its own pumped-storage rapid
    drawdown example weighs its rockfill at <UnitWeight> 142 in every saved column,
    its <DryWeight> 128 notwithstanding). The switch has two settings:

    - ``ConstantValue``: <DryWeight> above the water table and <UnitWeight> below it,
      which is XSLOPE's gamma and gamma_sat. On SLOPE/W's own Unit Weight Definition
      example (Case 2, 16 above and 20 below), the split puts XSLOPE's weight within
      0.07% of SLOPE/W's over the critical slip surface, column by column within 0.2%
      wherever up to 46% of a column is below the water table.
    - ``CalculateFromVolFn``: the weight above the water table from the soil's
      volumetric water content. XSLOPE has no such weight, so the material keeps
      <UnitWeight> throughout and is reported.
    """
    caveats, split = [], []
    for mid, mat in zip(used, materials):
        s = gsz["materials"][mid]["strength"]
        how = (s.get("SlopeUseUnitWeightAboveWT") or "").strip()
        if not how:
            continue
        if how == "ConstantValue":
            try:
                dry = float(s.get("DryWeight"))
            except (TypeError, ValueError):
                caveats.append(
                    f"material '{mat['name']}' takes a separate unit weight above the "
                    f"water table, but the file gives none XSLOPE can read, so it "
                    f"weighs {mat['gamma']:g} throughout")
                continue
            if abs(dry - mat["gamma"]) > 1e-12:
                mat["gamma_sat"], mat["gamma"] = mat["gamma"], dry
                split.append(f"'{mat['name']}' {dry:g} above and {mat['gamma_sat']:g} below")
        elif how == "CalculateFromVolFn":
            caveats.append(
                f"material '{mat['name']}': SLOPE/W computes its unit weight above the "
                f"water table from its volumetric water content. XSLOPE has one unit "
                f"weight above the water table, so the material weighs {mat['gamma']:g}, "
                f"its saturated unit weight, throughout, and XSLOPE's slices above the "
                f"water table are heavier than SLOPE/W's")
        else:
            caveats.append(
                f"material '{mat['name']}' sets its unit weight above the water table "
                f"by '{how}', which XSLOPE does not know, so it weighs "
                f"{mat['gamma']:g} throughout")
    if split:
        caveats.insert(0, (
            f"SLOPE/W gives {'this material' if len(split) == 1 else 'these materials'} "
            f"a separate unit weight above the water table: {'; '.join(split)}. It was "
            f"imported as gamma above the water table and gamma_sat below it, split where "
            f"XSLOPE finds the water table"))
    return caveats


def _method_and_slices(analysis, stab):
    """``(lem_method, num_slices, notes)``: SLOPE/W's method and slice count as the
    main sheet's LEM method and Number of slices, with notes on what is not the same.

    A Studio run takes both as its defaults (and an input file saved from the import
    keeps them), so the two programs are compared on the same method unless the user
    picks another."""
    notes = []
    method = (analysis.get("method") or "").strip()
    lem = _LEM_METHOD.get(method)
    slices = stab.get("slices")
    num_slices = int(slices) if slices else _SLOPEW_SLICES
    if method in _FE_METHODS:
        notes.append(
            f"SLOPE/W solves this analysis by its finite element stress method "
            f"('{method}'): the stresses along the slip surface come from a parent "
            f"{_FE_METHODS[method]} analysis rather than from limit equilibrium. XSLOPE "
            f"has no stress-based method, so the LEM method was left blank. An XSLOPE "
            f"solve of the imported model is a limit equilibrium answer, which cannot "
            f"be compared with SLOPE/W's")
    elif lem is None and method:
        notes.append(
            f"SLOPE/W solves this analysis by its '{method}' method, which XSLOPE does "
            f"not have, so the LEM method was left blank. Choose one before comparing "
            f"the two programs")

    side = stab.get("side_function") or {}
    if side:
        kind = side.get("SideFnType")
        what = (f"a {kind} interslice function" if kind else
                "the interslice settings "
                + ", ".join(f"{k} = {v}" for k, v in sorted(side.items())))
        if method == "Morgenstern-Price" and kind:
            notes.append(
                f"SLOPE/W's Morgenstern-Price here uses {what} "
                f"({', '.join(f'{k} = {v}' for k, v in sorted(side.items()) if k != 'SideFnType')}). "
                f"XSLOPE's Morgenstern-Price takes a constant or a half-sine function, "
                f"and the LEM method cell runs the half-sine, so the factor of safety "
                f"can differ from SLOPE/W's")
        elif method == "Morgenstern-Price" or not method:
            notes.append(
                f"this analysis also stores {what}, which XSLOPE does not read. If "
                f"SLOPE/W's interslice function uses them, the factor of safety can "
                f"differ from SLOPE/W's")
        else:
            notes.append(
                f"this analysis also stores {what}, which its {method} method does not "
                f"use: nothing was imported for it")
    return lem, num_slices, notes


def _unsaturated_strength(gsz, stab, option, used, materials, suction_fn_mats,
                          pore_air, suction_options):
    """Set s_cap on the phi_b materials, and the notes on unsaturated strength.

    SLOPE/W's cap on the suction that counts toward strength is a setting of the
    piezometric surface (<CapSuction>, <MaxSuction>), so a material takes the cap of
    the surface it reads. The cap means nothing without suction strength, so a cap on
    a model with none is not reported."""
    notes = []
    wet_options = ("PiezoSurface", "PiezoSurfaceBbar", "Parent")
    caps = stab.get("suction_caps") or {}
    uses = stab.get("material_piezo") or {}
    surfaces = stab.get("piezo") or {}
    first_id = next(iter(surfaces), None)
    capped, no_max = [], []
    if option in ("PiezoSurface", "PiezoSurfaceBbar") and surfaces:
        for mid, mat in zip(used, materials):
            if mat.get("phi_b") is None:
                continue
            # A material missing from <MaterialUsesPiezs> reads no surface (it is
            # dry); with no table at all, every material reads the first.
            sid = uses.get(mid) if uses else first_id
            if sid is None or sid not in caps:
                continue
            if caps[sid] is None:
                no_max.append(repr(mat["name"]))
            else:
                mat["s_cap"] = caps[sid]
                capped.append(f"{mat['name']!r} at {caps[sid]:g}")

    with_phib = [f"{m['name']!r} (phi_b = {m['phi_b']:g})" for m in materials
                 if m.get("phi_b") is not None]
    if with_phib:
        notes.append(
            f"material(s) {', '.join(with_phib)} take unsaturated strength in GeoStudio: "
            f"suction adds (u_a - u_w) tan(phi_b) to the strength above the water "
            f"table. Imported as XSLOPE's phi_b, the same term with the pore-air "
            f"pressure u_a = 0"
            + (f". SLOPE/W caps the suction that counts on the piezometric surface, so "
               f"each was given that cap as s_cap: {', '.join(capped)}" if capped else "")
            + (f". SLOPE/W caps the suction for {', '.join(no_max)} but the file gives "
               f"no maximum, so s_cap was left blank (no cap): set it before solving"
               if no_max else ""))
        if option not in wet_options:
            notes[-1] += (". This analysis has no water table or seepage field, so there "
                          "is no suction and phi_b adds nothing")

    # Suction strength read from the water-content function. Its term is
    # S_e (u_a - u_w) tan(phi'), so a material with no friction angle gets none.
    fn = [materials[i] for i, _ in suction_fn_mats]
    fn = [m for m in fn if m["option"] in suction_options
          and (m["option"] != "mc" or (m.get("phi") or 0) > 0) and m.get("u") != "none"]
    if fn and option in wet_options:
        notes.append(
            f"material(s) {', '.join(repr(m['name']) for m in fn)} take their suction "
            f"strength from the volumetric water content function in GeoStudio "
            f"(SLOPE/W's suction model 'Function', Vanapalli's form). XSLOPE has a "
            f"constant phi_b only, so no suction strength was imported. Above the water "
            f"table XSLOPE's strength is lower than SLOPE/W's, so its factor of safety is "
            f"likely lower: on SLOPE/W's own examples, by up to 50%. A constant phi_b "
            f"that matches the function over the suction range of the slip surface can "
            f"be entered by hand")

    if pore_air and option in wet_options:
        notes.append(
            f"material(s) {', '.join(f'{n!r} (u_a = {u:g})' for n, u in pore_air)} have "
            f"a pore-air pressure in GeoStudio, which SLOPE/W subtracts from the normal "
            f"stress and adds to the suction. XSLOPE takes the pore-air pressure as zero, "
            f"so its strength there differs from SLOPE/W's. On SLOPE/W's own pore-air "
            f"example XSLOPE's factor of safety is higher than SLOPE/W's: by 8% on a "
            f"material without suction strength and by 2% on one with it")
    return notes


def gsz_to_slope_data(gsz, analysis_id=None, critical_surface=True, step=None):
    """Build an xslope ``slope_data`` for one analysis of a parsed .gsz.

    Parameters
    ----------
    gsz : dict
        Output of :func:`read_gsz`.
    analysis_id : int, optional
        Which analysis to import. Defaults to the first one. A .gsz's analyses
        can differ in *materials* as well as in slip surface, so this choice is
        not cosmetic — see :func:`list_analyses`.
    critical_surface : bool
        If the file was saved *solved*, import SLOPE/W's critical surface (default):
        its critical circle as the single trial circle, or, where SLOPE/W's entry and
        exit points cut the circle short, the arc between them as a non-circular
        surface; where the critical surface is not a circle XSLOPE can build (a block,
        fully specified, optimized or composite surface), the surface itself, from
        SLOPE/W's saved slices, as a non-circular surface. This is SLOPE/W's answer,
        not a search definition — it is imported because it makes the model complete
        and lets the two programs be compared on identical geometry. Set False to
        import no surface and define your own.
    step : str, optional
        For an analysis whose water comes from a *transient* SEEP/W run: which
        saved time step to import ('000', '001', …). An xslope model is one state
        in time, but SLOPE/W solves the slope at every step and the factor of
        safety differs at each — in a drawdown problem, by a lot. The default is
        the **governing step**, the one where SLOPE/W's own factor of safety is
        lowest, which is the condition the analysis exists to find. The choice is
        always reported. See :func:`gsz_seep_steps` for what is on offer.

    Returns
    -------
    (slope_data, caveats) : (dict, list of str)
        ``caveats`` names everything SLOPE/W defined that xslope could not take
        faithfully. It is never silently empty when something was dropped.

    Notes
    -----
    SLOPE/W's *search* (its entry and exit ranges, grid and radius lines, slip surface
    limits and minimum depth) is imported as the circles sheet's search window, which
    an XSLOPE search keeps to; see :func:`_search_window` for what is exact. If the
    file carries no results and ``critical_surface`` finds nothing, the model arrives
    without a failure surface and you must define one before it will solve — or
    reload, since an input file with no surface does not validate.
    """
    caveats = []

    if not gsz["analyses"]:
        raise ValueError("This .gsz defines no analyses.")
    if analysis_id is None:
        analysis_id = gsz["analyses"][0]["id"]
    analysis = next((a for a in gsz["analyses"] if a["id"] == analysis_id), None)
    if analysis is None:
        raise ValueError(f"This .gsz has no analysis with ID {analysis_id}.")

    # Resolve THIS analysis's geometry. A multi-geometry .gsz (e.g. the same embankment
    # imported at two heights) stores one <Geometry> per analysis and the analysis names
    # its own by GeometryId; because the geometries reuse point and region IDs, only the
    # analysis's own geometry carries the right coordinates. Fall back to the sole/last
    # geometry for an older file that names none.
    geom = gsz["geometries"].get(analysis.get("geometry_id"))
    if geom is None:
        # No GeometryId named (older single-geometry files): fall back to the flat
        # merged tables, which are exactly what the importer used before it became
        # geometry-aware — so a single-geometry import is byte-for-byte unchanged.
        geom = {"points": gsz["points"], "regions": gsz["regions"]}
    pts = geom["points"]

    # A three-dimensional analysis has no cross-section to import: its geometry is a
    # set of volumes, with no 2D regions, which used to surface as "no material
    # regions", sending the reader to the regions rather than to the dimension.
    kind = (geom.get("kind") or "").strip()
    if kind and kind.upper() != "2D":
        what = "three-dimensional (3D)" if kind.upper() == "3D" else f"'{kind}'"
        raise ValueError(
            f"'{analysis['name']}' is a {what} {analysis.get('kind') or 'SLOPE/W'} "
            f"analysis. XSLOPE is two-dimensional, so it cannot import it; choose a 2D "
            f"analysis of the file instead.")

    # The SEEP/W analysis whose seepage model comes across: this analysis itself
    # when it is one, or the one a stability analysis takes its water from.
    direct_seep = (analysis.get("kind") or "") == "SEEP/W"
    seepw = seepw_source(gsz, analysis)

    assign = gsz["contexts"].get(analysis_id, {})
    if not assign:
        raise ValueError(
            "This analysis assigns no materials to its regions — there is no "
            "model to import. (It may be a parent/definition-only analysis; try "
            "one of the others in the file.)")

    water = gsz["water"].get(analysis_id, {})
    stab = gsz["stability"].get(analysis_id, {})
    gamma_water = water.get("gamma_water", _GAMMA_W_METRIC)
    units = _detect_units(gamma_water, gsz.get("unit_system"))

    # GeoStudio's Bedrock is IMPENETRABLE: slip surfaces cannot enter it. xslope's v16
    # 'elastic' option is the exact analog — an impenetrable zone the LEM cannot cut and
    # the FEM holds out of plasticity — so a Bedrock material is imported as elastic and
    # its region KEPT (earlier imports dropped the region and floored the domain at the
    # bedrock top; keeping it as elastic reproduces SLOPE/W just as faithfully and lets
    # the material round-trip). Importing it as ordinary soil would let trial surfaces
    # cut straight through the bedrock.
    bedrock = {mid for mid, m in gsz["materials"].items() if m["model"] == "Bedrock"}
    # SLOPE/W's High Strength material is not meant to fail: SLOPE/W discards every
    # trial surface that enters it (Slope Stability Modeling, Table 4 and section 4.12).
    # xslope's elastic material does the same -- the slicer refuses a surface that
    # cuts into one, and a search drops it -- and keeps the weight. Imported as Mohr-
    # Coulomb with its c and phi, it was a strong soil a surface could cut through.
    high = {mid for mid, m in gsz["materials"].items() if m["model"] == "HighStrength"}

    # Import only the materials this analysis actually uses, renumbered 0-based.
    from .slice import SUCTION_OPTIONS     # local: slice imports fileio, as we do

    used = sorted(set(assign.values()))
    mat_index = {mid: i for i, mid in enumerate(used)}
    materials = []
    depth_from_top = []     # S=f(depth) materials, whose r_elev is their layer's top
    spatial_cp = []         # (index, (y, c)): a cp cohesion SLOPE/W holds below y
    suction_fn_mats = []    # (index, model): suction strength from a water-content fn
    pore_air = []           # (name, u_a): a material with a pore-air pressure
    no_strength = []        # a SEEP/W analysis's materials that have no strength model
    for mid in used:
        src = gsz["materials"].get(mid)
        if src is None:
            raise ValueError(f"This analysis references material {mid}, which the "
                             f"file does not define.")
        mat = _blank_material(src["name"])
        if mid in bedrock:
            # Impenetrable Bedrock -> elastic. Keep the unit weight (an elastic zone
            # still has weight); its c/phi are meaningless because it cannot fail.
            mat.update(option="elastic", gamma=src["gamma"])
            caveats.append(
                f"material '{src['name']}' is GeoStudio's impenetrable Bedrock — "
                f"imported as an elastic material: it cannot fail and a slip surface "
                f"cannot cut through it, which matches SLOPE/W")
            materials.append(mat)
            if not mat["gamma"]:
                caveats.append(f"material '{src['name']}' has no unit weight in the "
                               f"file — set gamma before solving")
            continue
        if mid in high:
            mat.update(option="elastic", gamma=src["gamma"])
            caveats.append(
                f"material '{src['name']}' is GeoStudio's High Strength material, which "
                f"SLOPE/W keeps every trial slip surface out of. It was imported as an "
                f"elastic material, which XSLOPE treats the same way: it keeps its unit "
                f"weight, cannot fail, and a slip surface that cuts into it is refused "
                f"(a search drops it)")
            materials.append(mat)
            if not mat["gamma"]:
                caveats.append(f"material '{src['name']}' has no unit weight in the "
                               f"file — set gamma before solving")
            continue
        fields, notes, from_top = _strength(src, gsz.get("mfns"), gsz.get("sfns"),
                                           gsz.get("fn3ds"))
        # A SEEP/W analysis's material often has no strength model at all: it is a
        # seepage material, and one note says so for all of them.
        seep_only = direct_seep and (src.get("model") or "None") == "None"
        if seep_only:
            no_strength.append(src["name"])
            notes = []
        caveats.extend(notes)
        cp_floor = fields.pop("_cp_floor", None)
        mat.update(gamma=src["gamma"])
        mat.update(fields)
        if cp_floor is not None:
            spatial_cp.append((mat_index[mid], cp_floor))
        if from_top:
            depth_from_top.append(mat_index[mid])
        # SLOPE/W can scale any strength by a function of the base inclination (its
        # anisotropic modifier). XSLOPE has no such scaling.
        aniso = src["strength"].get("ShearAnisoFnNum")
        if aniso is not None:
            caveats.append(
                f"material '{src['name']}' scales its strength with the slope of the "
                f"slice base (SLOPE/W anisotropy function {aniso}). XSLOPE does not, "
                f"so its strength is the unscaled one.")

        # Unsaturated strength (Slope Stability Modeling, section 4.16). SLOPE/W adds
        # (u_a - u_w) tan(phi_b) to the strength of a material with an <UnsatPhiB>:
        # xslope's phi_b, the same term with u_a = 0. The suction cap rides on the
        # piezometric surface and is set once the water is known (below). A material
        # whose <SlopeSuctionModel> is "Function" takes its suction strength from its
        # water-content function instead (Vanapalli's form, Equation 53), which xslope
        # does not have; its <UnsatPhiB>, if any, is then not used by SLOPE/W either.
        ss = src["strength"]
        suction_fn = (ss.get("SlopeSuctionModel") or "").strip()
        try:
            phib = float(ss.get("UnsatPhiB")) if ss.get("UnsatPhiB") else 0.0
        except ValueError:
            phib = 0.0
        if suction_fn:
            suction_fn_mats.append((mat_index[mid], suction_fn))
        elif phib > 0:
            if mat["option"] in SUCTION_OPTIONS:
                mat["phi_b"] = phib
            else:
                caveats.append(
                    f"material '{src['name']}' has an unsaturated friction angle in "
                    f"GeoStudio (phi_b = {phib:g}), but it imported as option "
                    f"{mat['option']}, which takes no suction strength in XSLOPE. Where "
                    f"the material is above the water table, XSLOPE's strength is "
                    f"lower than SLOPE/W's")
        try:
            u_air = float(ss.get("PoreAirPressure")) if ss.get("PoreAirPressure") else 0.0
        except ValueError:
            u_air = 0.0
        if u_air:
            pore_air.append((src["name"], u_air))

        if not mat["gamma"] and not seep_only:
            caveats.append(f"material '{src['name']}' has no unit weight in the "
                           f"file — set gamma before solving")
        # A ratio or cp material with c = 0 still has strength through c/p.
        if not seep_only and not mat["c"] and not mat["phi"] and not (
                mat["option"] in ("cp", "ratio") and mat["cp"]):
            caveats.append(
                f"material '{src['name']}' came across with NO STRENGTH (c = 0, "
                f"phi = 0) — it will behave as a liquid; set its strength before "
                f"solving or the factor of safety will be meaningless")
        materials.append(mat)

    if no_strength:
        weightless = [m["name"] for m in materials
                      if m["name"] in no_strength and not m.get("gamma")]
        caveats.append(
            f"'{analysis['name']}' is a SEEP/W analysis, and its material(s) "
            f"{', '.join(repr(n) for n in no_strength)} have no strength model in "
            f"GeoStudio. They came across with c = 0 and phi = 0"
            + ((", and " + ("with no unit weight" if len(weightless) == len(no_strength)
                            else f"{', '.join(repr(n) for n in weightless)} with no unit "
                                 f"weight"))
               if weightless else "")
            + ", which is all the seepage needs; set their strength"
            + (" and unit weight" if weightless else "")
            + " before a stability analysis")

    # Standard deviations, if this analysis is probabilistic. Applied after the loop
    # because a modifier names its material by ID, not by position in `used`.
    _apply_prob_modifiers(analysis, mat_index, materials, bedrock | high, caveats)

    if used and all(mid in bedrock for mid in used):
        caveats.append(
            "every material in this analysis is impenetrable Bedrock (imported as "
            "elastic) — none can fail, so give the model at least one ordinary soil "
            "before solving or no slip surface is possible")

    polygons = []
    floats = _floating_polygons(geom)
    for region_id, mid in sorted(assign.items()):
        ring = geom["regions"].get(region_id)
        if not ring:
            continue
        if region_id in floats:
            poly = floats[region_id]
        else:
            poly = Polygon([pts[i] for i in ring])
            # A floating region is not cut out of the region it lies in; GeoStudio
            # gives the overlap to the floating one, and leaves it empty (an opening)
            # where the analysis puts no material there.
            for fp in floats.values():
                if poly.intersection(fp).area > 1e-9 * poly.area:
                    poly = poly.difference(fp)
        from .rs2 import _hole_free_parts
        for part in _hole_free_parts(poly):
            polygons.append({"polygon": Polygon(part.exterior.coords),
                             "mat_id": mat_index[mid]})
    if not polygons:
        raise ValueError("This analysis has no material regions to import.")
    # SEEP/W's impervious barriers and interface materials, as thin zones of their
    # own seepage properties in the soil they cross (Norm 898b). Cut here, before
    # anything reads the zones, so SEEP/W's own mesh and XSLOPE's both see them.
    thin_notes = []
    if seepw is not None:
        thin_notes = _seepw_thin_zones(gsz, seepw, geom, polygons, materials)
        caveats.extend(thin_notes)

    # S=f(depth) measures depth from the top of the material's own layer, column by
    # column; cp measures it from one elevation. They agree when that top is level.
    for i in depth_from_top:
        caveats.extend(cp_from_layer_top(materials[i], polygons, i,
                                         "SLOPE/W", "S=f(depth)"))
    # A Spatial Mohr-Coulomb cohesion line imported as cp: SLOPE/W holds the strength
    # at the line's lowest point below it, and cp keeps rising.
    for i, (y_low, c_low) in spatial_cp:
        bottom = min((p["polygon"].bounds[1] for p in polygons if p["mat_id"] == i),
                     default=None)
        if bottom is not None and bottom < y_low - 1e-9:
            m = materials[i]
            c_bot = m["c"] + m["cp"] * (m["r_elev"] - bottom)
            caveats.append(
                f"material '{m['name']}' reaches y = {bottom:g}, below its cohesion "
                f"function's lowest point (y = {y_low:g}). SLOPE/W holds the cohesion "
                f"at {c_low:g} below that point; XSLOPE's cp keeps rising, to "
                f"{c_bot:g} at y = {bottom:g}, so XSLOPE's strength is higher there")

    # Pore pressure. SLOPE/W names the option on the analysis; only a piezometric
    # surface maps onto xslope's piezo line. <MaterialUsesPiezs> says WHICH materials
    # draw from it — a material not listed there is dry even when a surface exists.
    piezo_line = []
    seep = None
    seep_source = "parent"          # where a seepage field came from: SEEP/W or a function
    option = water.get("option") or "None"
    uses = stab.get("material_piezo", {})
    surfaces = stab.get("piezo", {})
    rapid = bool(stab.get("rapid_drawdown"))
    # PiezoSurfaceBbar is a piezometric surface plus B-bar's excess pressure. The
    # surface part is plain head, the same as PiezoSurface (SLOPE/W's own B-bar
    # example: its per-column pressure is the head plus B-bar x the added load), so
    # it is imported; the B-bar part is reported below.
    if option in ("PiezoSurface", "PiezoSurfaceBbar"):
        if surfaces:
            first_id = next(iter(surfaces))
            piezo_line = list(surfaces[first_id])
            # SLOPE/W can give each material its own piezometric surface; XSLOPE has
            # one line per stage, so every connected material reads the first one.
            # Say which, and which materials SLOPE/W gave another surface.
            other = [gsz["materials"][m]["name"] for m in used
                     if uses.get(m) not in (None, first_id) and uses.get(m) in surfaces]
            if other and not rapid:
                sides = []
                for m in used:
                    sid = uses.get(m)
                    if sid in (None, first_id) or sid not in surfaces:
                        continue
                    # Over the material's own zones: that is where it reads the water.
                    zx = [p["polygon"].bounds for p in polygons
                          if p["mat_id"] == mat_index[m]]
                    side = _line_side(surfaces[first_id], surfaces[sid],
                                      (min(b[0] for b in zx), max(b[2] for b in zx))
                                      if zx else None)
                    sides.append(
                        f"{gsz['materials'][m]['name']!r} reads surface {sid}"
                        + {"above": f", which lies above surface {first_id}, so "
                                    f"XSLOPE's pore pressure there is lower than "
                                    f"SLOPE/W's and its factor of safety likely higher",
                           "below": f", which lies below surface {first_id}, so "
                                    f"XSLOPE's pore pressure there is higher than "
                                    f"SLOPE/W's and its factor of safety likely lower",
                           }.get(side, f", which crosses surface {first_id} there, so "
                                       f"XSLOPE's pore pressure there is higher than "
                                       f"SLOPE/W's in places and lower in others"))
                caveats.append(
                    f"GeoStudio gives material(s) {', '.join(repr(o) for o in other)} "
                    f"a piezometric surface of their own, different from the rest. "
                    f"XSLOPE has one piezometric line (a second is a rapid drawdown's "
                    f"lowered water), so every material was imported reading "
                    f"piezometric surface {first_id}: " + "; ".join(sides)
                    + ". On SLOPE/W's own levee example this made XSLOPE's factor of "
                      "safety 90% higher. Check the water in those materials")
            for mid, mat in zip(used, materials):
                # No MaterialUsesPiezs at all -> the surface applies to everything.
                if not uses or mid in uses:
                    mat["u"] = "piezo"
            dry = [gsz["materials"][m]["name"] for m in used if uses and m not in uses]
            if dry:
                caveats.append(
                    f"material(s) {', '.join(repr(d) for d in dry)} are not connected "
                    f"to the piezometric surface in GeoStudio — imported with no pore "
                    f"pressure")
            if len(surfaces) > 1 and not rapid and not other:
                # (A staged rapid drawdown has two by design, the water before and
                # after drawdown; _rapid_drawdown imports both. When materials use
                # different surfaces, the note above already says which was taken.)
                caveats.append(
                    f"the file defines {len(surfaces)} piezometric surfaces; "
                    f"xslope takes one, so the first was imported")
        else:
            caveats.append("the analysis asks for a piezometric surface but the file "
                           "defines none — pore pressure imported as zero")
    if option in ("PiezoSurfaceBbar", "Bbar"):
        bb = stab.get("bbar") or {}
        coef = [f"{gsz['materials'][m]['name']!r} {bb[m]['bbar']}" for m in used
                if bb.get(m, {}).get("bbar")]
        added = [repr(gsz["materials"][m]["name"]) for m in used
                 if bb.get(m, {}).get("add_weight")]
        caveats.append(
            "THE FACTOR OF SAFETY WILL BE TOO HIGH: SLOPE/W adds excess pore pressure "
            "from B-bar"
            + (f" ({', '.join(coef)})" if coef else "")
            + (f", driven by the weight of {', '.join(added)}" if added else "")
            + ". XSLOPE has no B-bar, so that pressure was not imported. "
            + ("Only the piezometric line was. " if option == "PiezoSurfaceBbar"
               else "Pore pressure was imported as zero. ")
            + "Add the excess pressure by hand before you trust the result")
        # A ratio material's strength follows sigma'_v, which the missing pressure
        # also lowers. Leaving it out raises the strength as well as cutting u.
        ratio_bb = [repr(m["name"]) for m, mid in zip(materials, used)
                    if m["option"] == "ratio" and bb.get(mid, {}).get("bbar")]
        if ratio_bb:
            caveats.append(
                f"material(s) {', '.join(ratio_bb)} take their strength from the "
                f"vertical effective stress. In SLOPE/W, B-bar's excess pore pressure "
                f"keeps that stress, and so the strength, as it was before the added "
                f"weight. XSLOPE counts the added weight in full, so its strength there "
                f"is higher than SLOPE/W's")
    elif option == "Ru":
        # SLOPE/W's Ru: u = Ru x the weight of the soil column over the base, per
        # material (<MaterialUsesRuParams>). On SLOPE/W's own Ru files every column's
        # pressure is exactly Ru x its weight / width. XSLOPE's u = 'ru' is the same
        # definition, so the value carries over unchanged.
        ru, set_ru, bad = stab.get("ru") or {}, [], []
        for mid, mat in zip(used, materials):
            text = ru.get(mid) or ""
            if mid in bedrock or not text:
                continue
            try:
                value = float(text)
            except ValueError:
                bad.append(f"{mat['name']!r} ({text})")
                continue
            if value:
                mat["u"], mat["ru"] = "ru", value
                set_ru.append(f"{mat['name']!r} ru = {value:g}")
        if set_ru:
            caveats.append(
                f"pore pressure is SLOPE/W's Ru, imported as XSLOPE's ru with the same "
                f"value for each material: {', '.join(set_ru)}. Both programs take "
                f"u = ru times the weight of the soil above the slice base")
        elif not bad:
            caveats.append("pore pressure is SLOPE/W's Ru, but no material has a Ru "
                           "value, so the model is dry")
        if bad:
            caveats.append(
                f"THE FACTOR OF SAFETY WILL BE WRONG: SLOPE/W's Ru for "
                f"{', '.join(bad)} is not a number XSLOPE can read, so that material "
                f"was imported dry. Set its ru by hand")
        if set_ru and stab.get("surcharges"):
            caveats.append(
                "SLOPE/W counts the surcharge in the weight that Ru multiplies. "
                "XSLOPE's ru uses the soil weight alone, so its pore pressure under "
                "the surcharge is lower than SLOPE/W's")
    elif option == "Parent":
        # The water condition is a whole head field computed by a parent SEEP/W run.
        # SLOPE/W writes the TRANSFERRED field into this analysis's own result folder,
        # so the parent never has to be traversed or re-solved — the pore pressure
        # xslope needs is already in the file, on the mesh SEEP/W solved it on.
        #
        # It is not just pore pressure, either: SLOPE/W also raises the water standing
        # against the slope from that same field, and in a drawdown problem that load is
        # the bigger half of the answer. seep_ponded_dload recovers it. Dropping both
        # cost 13% of the factor of safety on GeoStudio's own rapid-drawdown example.
        seep = _import_seep(gsz, analysis, step, caveats, polygons)
        if seep:
            for mat in materials:
                mat["u"] = "seep"
        elif seepw is not None:
            # Unsolved, but the SEEP/W analysis it takes its water from comes across
            # as XSLOPE's seepage model (below): XSLOPE solves the pore pressure.
            for mat in materials:
                mat["u"] = "seep"
        else:
            caveats.append(
                "THE FACTOR OF SAFETY WILL BE WRONG: this analysis takes its water from "
                "a parent SEEP/W analysis, but the file was saved UNSOLVED, so it holds "
                "no pore-pressure field to import — and xslope cannot re-solve the "
                "seepage problem from a .gsz. The soil and geometry are right; the water "
                "is simply absent. Solve the file in GeoStudio and re-import, or set a "
                "piezo line, before you trust any number this model produces")
    elif option == "3DFunction":
        # Pressure heads at points, which SLOPE/W interpolates between: XSLOPE's
        # seepage field on a mesh through the points (_spatial_pore_pressure). SLOPE/W
        # loads the ground with the water the function puts above it, as it does for
        # a SEEP/W field: on its Spatial Function example its saved column surcharge
        # forces at the toe (4.1 kPa at the deepest) are what seep_ponded_dload
        # recovers from the function at the ground (4.1 kPa), and recovering it takes
        # XSLOPE on SLOPE/W's 12 most critical circles from 2.8% low to 0.2% low
        # (median). So the reservoir is recovered below, as for a SEEP/W field.
        fmesh, fu, finfo = _spatial_pore_pressure(gsz, water.get("data"), gamma_water,
                                                   polygons)
        if fmesh is None:
            caveats.append(
                f"THE FACTOR OF SAFETY WILL BE WRONG: pore pressure comes from SLOPE/W's "
                f"spatial function ('3DFunction': pressure heads at points, which "
                f"SLOPE/W interpolates between), but {finfo}, so pore pressure was "
                f"imported as zero. Set a piezo line, ru or a seepage solution before "
                f"solving")
        else:
            seep = (fmesh, fu, None)
            seep_source = "function"
            for mat in materials:
                mat["u"] = "seep"
            caveats.append(
                f"pore pressure comes from SLOPE/W's spatial function '{finfo['name']}' "
                f"(its '3DFunction' option): pressure heads at {finfo['points']} points, "
                f"which SLOPE/W interpolates between"
                + (f" ({finfo['model']})" if finfo["model"] else "")
                + ". It was imported as XSLOPE's seepage field, with every material set "
                  "to the 'seep' option and u = the unit weight of water x the pressure "
                  "head at each point, "
                + (f"on SLOPE/W's own interpolation mesh through the points "
                   f"({finfo['elements']} elements), so XSLOPE's pore pressure between "
                   f"them is SLOPE/W's"
                   if finfo["own_mesh"] else
                   f"on a triangulation of the points ({finfo['elements']} triangles); "
                   f"the file does not hold SLOPE/W's own interpolation mesh, so between "
                   f"the points XSLOPE's pore pressure can differ from SLOPE/W's")
                + (". SLOPE/W's interpolation is "
                   f"'{finfo['model']}', not linear, so it differs more"
                   if finfo["model"] and finfo["model"] != "LinearInterpolation" else ""))
    elif direct_seep:
        # A SEEP/W analysis imported for itself: its own solved field, where the
        # file holds one, alongside the model (below) that XSLOPE can re-solve.
        seep = _import_seep(gsz, analysis, step, caveats, polygons, own=True)
        if seep:
            for mat in materials:
                mat["u"] = "seep"
    elif option not in ("None", "", None, "PiezoSurface"):
        caveats.append(
            f"THE FACTOR OF SAFETY WILL BE WRONG: pore pressure comes from SLOPE/W's "
            f"'{option}' option, which the import does not read — imported as zero. "
            f"Set a piezo line, ru, or a seepage solution before solving")

    # A staged rapid drawdown (Duncan, Wright and Wong 1990). SLOPE/W reads two
    # piezometric surfaces -- the higher one before drawdown, the lower one after -- and
    # drawdown strengths (c_R, phi_R) for the soils that do not drain. XSLOPE's rapid
    # drawdown takes the same three things: piezo lines 1 and 2, and d and psi.
    piezo_line2 = []
    if rapid:
        piezo_line, piezo_line2, notes = _rapid_drawdown(
            gsz, used, materials, bedrock, stab, option, piezo_line)
        caveats.extend(notes)
    caveats.extend(_unit_weight_above_wt(gsz, used, materials))

    # Partial factors. SLOPE/W divides the strengths and multiplies the loads by the set
    # the analysis names before it solves; XSLOPE has no partial factors, so the set is
    # named rather than dropped in silence.
    dfid = (stab.get("control") or {}).get("DesignFactorID")
    if dfid:
        caveats.append(_design_factor_caveat(gsz, dfid))

    caveats.extend(_unsaturated_strength(gsz, stab, option, used, materials,
                                         suction_fn_mats, pore_air, SUCTION_OPTIONS))

    ground_surface, domain_polygon = build_ground_surface_from_polygons(polygons)

    # A line that stops short of the model's edges is imported as drawn, with a note
    # (see _piezo_short_ends): SLOPE/W has no water past its ends, XSLOPE refuses a
    # slice there.
    solved = bool(read_gsz_results(gsz, analysis["name"], step))
    short_lines = []
    for line, which in (
            (piezo_line, "piezometric surface" if not piezo_line2 else
             "piezometric surface before drawdown (line 1)"),
            (piezo_line2, "piezometric surface after drawdown (line 2)")):
        note = _piezo_short_ends(line or [], ground_surface, domain_polygon, which,
                                 solved)
        if note:
            caveats.append(note)
            short_lines.append(line)

    phreatic = bool(stab.get("phreatic"))
    if piezo_line and phreatic:
        # SLOPE/W's correction is head x cos^2 of the line's slope, the same as an
        # XSLOPE 'phreatic' line, but SLOPE/W skips it where the line runs along the
        # ground: on Greco's weak-layer slope its pressure there is the plain head,
        # while every column under the buried part of the line is corrected.
        spans = _line_on_ground(piezo_line, ground_surface)
        caveats.append(
            "SLOPE/W applies its phreatic correction to this analysis's piezometric "
            "line, so the line was imported as a 'phreatic' line: the head under it "
            "is reduced by cos² of the line's slope"
            + ("" if not spans else
               ". SLOPE/W leaves the head uncorrected where the line runs along the "
               "ground surface ("
               + ", ".join(f"x = {a:g} to {b:g}" for a, b in spans)
               + "), and XSLOPE corrects it there too, so XSLOPE's pore pressure is "
                 "lower than SLOPE/W's there"))

    slope_data = {
        "template_version": None,
        # Persist the unit system SLOPE/W declared (or that _detect_units inferred from
        # the unit weight of water). _detect_units returns GeoStudio's own "metric"; the
        # normalizer folds that to "si". It never returns "unknown" (it raises on an
        # ambiguous file), so this is always "si"/"imperial" for a file that imported.
        # time_unit stays None: SLOPE/W's Units Time= is a display preference only, and
        # xslope imports SOLVED pore pressures, not raw conductivity, so no time-bearing
        # quantity we ingest carries a declared time base (units plan phase 2, sec 2d).
        "unit_system": normalize_unit_system(units),
        "time_unit": None,
        "gamma_water": gamma_water,
        "tcrack_depth": 0.0,
        "tcrack_water": 0.0,
        "k_seismic": gsz["stability"].get(analysis_id, {}).get("k_seismic", 0.0),
        # SLOPE/W's vertical coefficient is signed, positive acting downward (it adds
        # to each slice's weight): xslope's own convention.
        "k_vertical": gsz["stability"].get(analysis_id, {}).get("k_seismic_v", 0.0),
        "max_depth": None,
        "profile_lines": [],
        "polygons": polygons,
        "domain_polygon": domain_polygon,
        "ground_surface": ground_surface,
        "tcrack_surface": None,
        "materials": materials,
        "piezo_line": piezo_line,
        "piezo_line2": piezo_line2,
        # SLOPE/W's phreatic correction is a per-analysis switch, <Control>
        # <IsPiezPhreatic>, written only when it is on. Without it SLOPE/W's pore
        # pressure is the plain head under the line: on every such analysis in
        # SLOPE/W's verification files with per-column output, its pressure is
        # gamma_w x head exactly. Importing the line as 'phreatic' regardless cut
        # the pressure by cos^2 of the line's slope (Zhu & Lee wet: 41.7 for
        # SLOPE/W's 52.2) and raised the factor of safety 3-4%.
        "piezo_phreatic": phreatic,
        "piezo_phreatic2": phreatic,
        "circular": False,
        "circles": [],
        "non_circ": [],
        "dloads": [],
        "dloads2": [],
        "reinforce_lines": [],
        "reinforcement_lines": [],
        "pile_lines": [],
        "line_loads": [],
        "seepage_bc": {"specified_heads": [], "specified_fluxes": [], "exit_face": []},
        "seepage_bc2": {"specified_heads": [], "specified_fluxes": [], "exit_face": []},
        "has_seepage_bc2": False,
        "mesh": None,
    }
    lem_method, num_slices, notes = _method_and_slices(analysis, stab)
    slope_data["lem_method"] = lem_method
    slope_data["num_slices"] = num_slices
    if not direct_seep:             # a seepage analysis has no LEM method to report
        caveats.extend(notes)

    # The SEEP/W head field, and the reservoir it implies. Both need the ground surface,
    # so they land here rather than up in the pore-pressure section.
    if seep:
        mesh, seep_u, seep_step = seep
        slope_data["mesh"] = mesh
        slope_data["seep_u"] = seep_u
        if seep_source == "parent":
            step = seep_step

        mx0, my0, mx1, my1 = (mesh["nodes"][:, 0].min(), mesh["nodes"][:, 1].min(),
                              mesh["nodes"][:, 0].max(), mesh["nodes"][:, 1].max())
        dx0, dy0, dx1, dy1 = domain_polygon.bounds
        if mx0 > dx0 + 1e-6 or mx1 < dx1 - 1e-6 or my0 > dy0 + 1e-6 or my1 < dy1 - 1e-6:
            what = ("SEEP/W mesh" if seep_source == "parent" else
                    "mesh through the spatial function's points")
            caveats.append(
                f"the {what} ({mx0:g}..{mx1:g}, {my0:g}..{my1:g}) does not cover "
                f"the whole slope model ({dx0:g}..{dx1:g}, {dy0:g}..{dy1:g}) — a slice "
                f"base outside the mesh gets NO pore pressure, which is not the same as "
                f"zero pore pressure being correct there. Check the uncovered ground")

    # SEEP/W's seepage model, for XSLOPE to solve. Where the file holds SEEP/W's
    # solved field (imported above), that stays the pore pressure the stability
    # analysis reads until the seepage is run, which replaces it with XSLOPE's own.
    # Where it does not, the model is what makes the import runnable: XSLOPE solves
    # the pore pressure. Either way the reservoir derives from the model's head
    # boundaries (Water loads = auto, below).
    seepw_built = None
    if seepw is not None:
        seepw_built, seepw_attach = _seepw_import(
            gsz, analysis, seepw, geom, assign, mat_index, materials, domain_polygon,
            gamma_water, seep, step, caveats, thin_zones=bool(thin_notes))
        if seepw_attach is not None:
            seepw_attach(slope_data)

    # Failure surface. A solved file records every trial surface SLOPE/W evaluated,
    # with its factor of safety: take the critical one, so the model arrives complete
    # and directly comparable.
    trials = read_gsz_results(gsz, analysis["name"], step) if critical_surface else []
    search = _search_option(gsz, analysis["name"])
    # Circles are taken from their center and radius. SLOPE/W writes a center and
    # radius for block and fully specified surfaces too, but they describe a circle
    # FITTED to the surface, not the surface it solved -- importing one would silently
    # swap the mechanism. Those surfaces come from SLOPE/W's saved slices instead
    # (_saved_slip, below).
    circular = [t for t in trials if t["circular"]]
    # An optimized search's final surface is not a circle (see read_gsz_results); the
    # circles it searched first are, each with SLOPE/W's own FS.
    optimized = [t for t in trials if t["kind"] == "optimized"]
    crit = min(trials, key=lambda t: t["fs"]) if trials else None

    # Does SLOPE/W's critical circle actually fit this model? It may not: with an
    # impenetrable bedrock SLOPE/W truncates the circle ALONG the bedrock and scores
    # that COMPOSITE surface, and the circle itself then cuts below our domain floor. So
    # walk its trials from the most critical up and take the first that does build.
    # An entry-and-exit search's surface is the arc between its entry and exit points,
    # which is not the whole circle where the circle runs on below the ground past one
    # of them (_entry_exit_arc). Such a trial imports as that arc.
    ranges = search.get("entry_exit_ranges") if circular else None
    chosen = rejected = chosen_arc = None
    for t in sorted(circular, key=lambda t: t["fs"]):
        trial = {"Xo": t["xo"], "Yo": t["yo"], "R": t["r"], "Depth": t["yo"] - t["r"]}
        arc = (_entry_exit_arc(ground_surface, t["xo"], t["yo"], t["r"], ranges)
               if ranges else None)
        if arc is None and _circle_usable(slope_data, trial):
            chosen = t
            break
        if arc and _circle_usable(slope_data, [{"X": x, "Y": y, "Movement": None}
                                               for x, y in arc[0]]):
            chosen, chosen_arc = t, arc
            break
        if rejected is None:
            rejected = t

    # SLOPE/W's critical slip, exactly, from its saved slices: where the critical
    # surface is not a circle (a block, fully specified, optimized or automatic
    # surface), and where it is a circle XSLOPE cannot build (a composite surface).
    # SLOPE/W saves the slices of its critical slip; their base corners are the
    # surface it solved, and XSLOPE's non-circular surface takes them as they are. On
    # 40 such analyses of SLOPE/W's examples the sliding mass weighs what SLOPE/W's
    # does to 0.001%.
    slip, slip_why = None, None
    if crit is not None and (not crit["circular"] or (rejected is crit and chosen is not crit)):
        # SLOPE/W saves the slices of the slip it reports as critical. Where rows tie
        # on the lowest FS (the same surface solved twice), that is the one whose
        # slices are in the file.
        ties = [t for t in trials if t["fs"] - crit["fs"] <= 1e-12 * crit["fs"]]
        for t in sorted(ties, key=lambda t: t is not crit):
            slip, slip_why = _saved_slip(gsz, analysis["name"], step, t.get("num"),
                                         slope_data)
            if slip is not None or slip_why != "the file holds no saved slices for it":
                break
    method_words = f"{'rapid drawdown ' if rapid else ''}FS = "
    by = f"by {analysis['method'] or 'its method'}"
    if slip is not None:
        slope_data["non_circ"] = slip
        slope_data["circular"] = False
        crit_words = (_SURFACE_WORDS.get(crit["kind"], _SURFACE_WORDS["unknown"])
                      if not crit["circular"] else
                      f"the circle centered at ({crit['xo']:.4g}, {crit['yo']:.4g}) with "
                      f"radius {crit['r']:.4g}, which XSLOPE cannot build as a circle on "
                      f"this model"
                      + (" (most likely SLOPE/W truncated it along the impenetrable "
                         "bedrock, a COMPOSITE surface)"
                         if any(m["option"] == "elastic" for m in materials) else ""))
        note = (
            f"the failure surface is SLOPE/W's own critical slip surface ({crit_words}"
            f"{', taken from its parent analysis' if crit.get('inherited') else ''}; "
            f"its {method_words}{crit['fs']:.3f} {by}), not a search. It was imported "
            f"exactly, as a non-circular surface through the base corners of the slices "
            f"SLOPE/W saved for it ({slip_why['points']} points"
            + (", with its upper end at the bottom of the tension crack"
               if slip_why["crack_end"] else "")
            + "), so the two programs can be compared on the same surface; run a search "
              "to find XSLOPE's own critical surface")
        if slope_data.get("lem_method") in ("bishop", "oms"):
            # SLOPE/W solves Bishop and the Ordinary method on any surface, about an
            # axis; XSLOPE's take moments about a circle's center and refuse one that
            # is not a circle.
            note += (f". XSLOPE's {'Bishop' if slope_data['lem_method'] == 'bishop' else 'Ordinary'} "
                     f"method takes moments about a circle's center, so it cannot solve "
                     f"this surface; Spencer, Morgenstern-Price, Janbu, Corps of "
                     f"Engineers and Lowe-Karafiath can")
        if chosen is not None and chosen_arc is None:
            # Kept as the starting circle of a circular search, which the imported
            # search window (below) confines to where SLOPE/W looked.
            slope_data["circles"] = [{"Xo": chosen["xo"], "Yo": chosen["yo"],
                                      "R": chosen["r"],
                                      "Depth": chosen["yo"] - chosen["r"]}]
            slope_data["surface_family"] = "noncircular"
            note += (f". The circles sheet also holds the most critical of SLOPE/W's "
                     f"circles{' before the optimization' if optimized else ''} that "
                     f"XSLOPE can build (its FS = {chosen['fs']:.3f}), as a starting "
                     f"circle for a circular search, and the main sheet's Surface family "
                     f"is set to non-circular, so a run solves the slip surface")
        caveats.append(note)
    elif chosen is not None and chosen_arc is not None:
        pts, (x_in, x_out), (x_lo, x_hi) = chosen_arc
        slope_data["non_circ"] = [{"X": x, "Y": y, "Movement": None} for x, y in pts]
        slope_data["circular"] = False
        past = [f"x = {x:g}" for x in (x_lo, x_hi)
                if x < min(x_in, x_out) - 1e-9 or x > max(x_in, x_out) + 1e-9]
        caveats.append(
            f"the failure surface is a trial surface of SLOPE/W's own (its "
            f"{method_words}{chosen['fs']:.3f} {by}), not a search. SLOPE/W's entry and "
            f"exit search makes it the arc of the circle centered at "
            f"({chosen['xo']:.4g}, {chosen['yo']:.4g}) with radius {chosen['r']:.4g} "
            f"between its entry point at x = {x_in:.4g} and its exit point at "
            f"x = {x_out:.4g}. The full circle runs on below the ground to "
            f"{' and '.join(past)}, past SLOPE/W's entry and exit ranges, and would "
            f"slide a different mass, so the arc alone was imported, as a non-circular "
            f"surface of {len(pts)} points. It is imported so the model is complete and "
            f"the two programs can be compared on the same surface; run a search to "
            f"find XSLOPE's own critical surface")
    elif chosen is not None:
        slope_data["circles"] = [{"Xo": chosen["xo"], "Yo": chosen["yo"], "R": chosen["r"],
                                  "Depth": chosen["yo"] - chosen["r"]}]
        slope_data["circular"] = True
        caveats.append(
            f"the failure surface is a trial circle of SLOPE/W's own (its "
            f"{method_words}{chosen['fs']:.3f} {by}), not a search "
            f"— it is imported so the model is complete and the two programs can be "
            f"compared on the same circle; run a search to find xslope's own critical "
            f"surface")

    if crit is not None and not crit["circular"] and slip is None and not circular:
        caveats.append(
            f"SLOPE/W's critical surface here is non-circular "
            f"({_SURFACE_WORDS.get(crit['kind'], _SURFACE_WORDS['unknown'])}"
            f"{', taken from its parent analysis' if crit.get('inherited') else ''}; its "
            f"{method_words}{crit['fs']:.3f}). XSLOPE's non-circular surface could hold "
            f"it, but {slip_why}, so no failure surface was imported; define one, or "
            f"run a search")
    if slip is None and chosen is not None and rejected is not None:
        # The bedrock explanation is offered only where there is bedrock: on the
        # verification files without any, the circle that will not build runs out of
        # the model, or past the end of the piezometric line, instead.
        bedrock_note = any(m["option"] == "elastic" for m in materials)
        caveats.append(
            f"note that the MOST critical of SLOPE/W's circles"
            f"{' before the optimization' if optimized else ''} (its FS = "
            f"{rejected['fs']:.3f}) is one xslope can't build on this model"
            + (" — most likely a COMPOSITE surface, truncated along the "
               "impenetrable bedrock" if bedrock_note else
               " — it reaches past the end of the piezometric line"
               if _circle_past_line(rejected, short_lines, domain_polygon)
               else "")
            + (f", and its saved slices could not be imported either, because "
               f"{slip_why}" if slip_why and rejected is crit else "")
            + f". The {'circle' if chosen_arc is None else 'surface'} imported "
              f"above is the most critical one that does build, so its FS is "
              f"higher than SLOPE/W's")
    elif slip is None and chosen is None and circular:
        caveats.append(
            f"none of SLOPE/W's {len(circular)} trial circles can be built on this "
            f"model (its critical FS = {rejected['fs']:.3f}), so NO failure surface was "
            f"imported — define one, or run a search. "
            + ("They reach past the end of the piezometric line"
               if all(_circle_past_line(t, short_lines, domain_polygon)
                      for t in circular) else
               "Usually this means SLOPE/W scored COMPOSITE surfaces, truncated along "
               "an impenetrable boundary")
            + (f". The critical one's saved slices could not be imported either, "
               f"because {slip_why}" if slip_why and rejected is crit else ""))
    elif not trials and direct_seep:
        caveats.append(
            "no failure surface was imported, since a SEEP/W analysis has none; define "
            "circles or a non-circular surface before a stability analysis")
    elif not trials:
        caveats.append(
            "no failure surface was imported — this file carries no solved surfaces to "
            "take one from; define circles or a non-circular surface before solving "
            "(an input file with no surface will not re-load)")
    if optimized and circular and slip is None:
        opt = min(optimized, key=lambda t: t["fs"])
        caveats.append(
            f"SLOPE/W optimized its critical circle into a non-circular surface (its "
            f"FS = {opt['fs']:.3f}). XSLOPE's non-circular surface could hold it, but "
            f"{slip_why or 'it was not imported'}. "
            + ("The circle imported is the most critical one SLOPE/W scored before "
               "the optimization, so its FS is higher than SLOPE/W's final answer"
               if chosen is not None else
               "None of the circles SLOPE/W scored before the optimization could be "
               "imported either"))

    # SLOPE/W's search limits, as the circles sheet's search window: an XSLOPE search
    # then looks where SLOPE/W looked.
    window, window_note = _search_window(search, ground_surface)
    if window:
        slope_data["search_window"] = window
    if window_note:
        caveats.append(window_note)

    # --- distributed loads -------------------------------------------------------
    # A GeoStudio surcharge is NOT a uniform pressure, despite its <Pressure> tag: it is
    # a body of fill between the line you draw and the ground, and <Pressure> is that
    # fill's UNIT WEIGHT. So the load grows with the depth of the fill, and importing it
    # as a constant pressure is wrong everywhere the wedge is not exactly 1 deep. A
    # vertical face under the line carries none of it: SLOPE/W loads each column from
    # the ground across its top, and a vertical face is the top of no column.
    #
    # A surcharge acts vertically unless it says Normal. SLOPE/W's force on a column is
    # the fill's unit weight x its depth x the column's width, vertically (Slope
    # Stability Modeling, section 5.2); xslope's vertical load acts over the length of
    # the slice top, so on sloping ground each pressure is scaled by cos(beta). SLOPE/W's
    # Normal surcharge is the unit weight x depth x the length of the column top, normal
    # to it (its saved column forces on the Mohr-Coulomb example's pond, on a 26.6
    # degree slope: 9.807 per unit depth per unit length of slope), which is xslope's
    # normal load as it stands.
    dloads, dload_dirs = [], []
    n_sc = 0
    sloped = False
    for sc in stab.get("surcharges", []):
        blocks = material_above_ground_dload(ground_surface, sc["coords"], sc["pressure"],
                                             vertical_faces=False)
        if (sc.get("direction") or "").strip().lower() == "normal":
            dirs = ["normal"] * len(blocks)
        else:
            per_width = _per_unit_width(blocks)
            # Named where the scaling moves a pressure by more than 1% (ground
            # steeper than about 8 degrees); on nearly level ground it is exact
            # and not worth a note.
            sloped = sloped or any(
                abs(p["Normal"]) < 0.99 * abs(q["Normal"])
                for a in per_width for p in a for b in blocks for q in b
                if p["X"] == q["X"] and p["Y"] == q["Y"])
            blocks = per_width
            dirs = ["vertical"] * len(blocks)
        dloads.extend(blocks)
        dload_dirs.extend(dirs)
        n_sc += bool(blocks)
        if not blocks:
            caveats.append(
                f"a surcharge of unit weight {sc['pressure']:g} does not sit above the "
                f"ground surface anywhere, so it carries no load — NOT imported")
    if n_sc:
        caveats.append(f"{n_sc} surcharge load(s) imported as distributed loads — "
                       f"GeoStudio's surcharge is a wedge of fill above the ground, so "
                       f"the load varies with its depth"
                       + (". A vertical surcharge over sloping ground is applied per "
                          "unit width in SLOPE/W, so its pressures were scaled by the "
                          "cosine of the ground's inclination, since XSLOPE's vertical "
                          "load acts along the ground" if sloped else ""))

    # --- ponded water ------------------------------------------------------------
    # GeoStudio stores no ponded-water object at all: where the water rises above the
    # ground, SLOPE/W simply carries its weight. From template v22 xslope models the
    # reservoir the same way — Water loads = auto, and the engine derives the standing
    # water from the model's own water definition at solve time. So where the file
    # states a water SURFACE, the import carries that definition and writes NO water
    # distributed load: the two programs now share one implicit model, and the import
    # is simpler and more faithful at the same time. What used to be synthesised here
    # was only ever a reconstruction of what SLOPE/W's solver already implied.
    #
    # A SEEP/W-coupled analysis records no water surface anywhere, only a solved head
    # field. Where SEEP/W's seepage model comes along with its head boundaries, the
    # reservoir derives from them (Norm 894b), as for RS2 and Slide2 (871a), read at
    # the instant SLOPE/W reads, and the loads then follow the model when it is
    # changed and solved again. On SLOPE/W's levee example that lands within 0.11% of
    # SLOPE/W, where the reservoir recovered from the field read the pore pressure on
    # the landside seepage face and in the ditch as water standing there (+5.9% and
    # +1.1%). Where no model comes along (SEEP/W's analysis on another geometry), or
    # it has no head boundary, the field is all there is: seep_ponded_dload recovers
    # the surface from it, and the import is MANUAL, because a load nothing
    # downstream can re-derive has to be carried explicitly or it is lost.
    water_mode = "auto"
    # A transient seepage model's water is read at the instant the stability analysis
    # reads (the end of the run when no instant is set).
    _ts = slope_data.get("tseep") or {}
    _when = _ts.get("stability_time") if _ts.get("stability_time") is not None else \
        _ts.get("duration")
    derived = derive_water_loads(slope_data, time=_when)
    if derived["blocks"]:
        deepest = derived["peak"] / (gamma_water or 1.0)
        caveats.append(
            f"water stands above the ground surface — that is ponded water, and "
            f"GeoStudio carries its weight implicitly. So does xslope: water loads "
            f"derive automatically from the imported water definition (the main "
            f"sheet's {_water_loads_cell()} is set to auto, and the engine measures "
            f"the reservoir off {derived['source']} at solve time), which comes to "
            f"{len(derived['blocks'])} load(s) up to {deepest:.2f} deep "
            f"({derived['peak']:.1f} pressure at the deepest point)"
            + (f". In a rapid drawdown's later stages it measures the lowered pool off "
               f"{derive_water_loads(slope_data, stage=2)['source']} the same way"
               if piezo_line2 else "")
            + ". Nothing was written to the dloads sheet, and nothing should be added "
              "there by hand")
        for note in derived["cut"]:
            caveats.append(
                f"the derived water load stops where a boundary ends: {note}. Check "
                f"it against the GeoStudio model, and if the water goes on past that "
                f"point, set the main sheet's {_water_loads_cell()} to manual with "
                f"the load typed in")
    elif seep and not (seepw_built is not None
                       and (slope_data.get("seepage_bc") or {}).get("specified_heads")):
        # Read a millionth of the ground's width below the ground: a thousandth reads
        # the field 1.09 m down on the levee, where the upward gradient under the
        # landside face stands for water that is not there.
        ponded = seep_ponded_dload(ground_surface, seep[0], seep[1], gamma_water,
                                   offset=1e-6)
        if ponded:
            deepest = max(p["Normal"] for b in ponded for p in b) / (gamma_water or 1.0)
            dloads.extend(ponded)
            dload_dirs.extend(["normal"] * len(ponded))
            water_mode = "manual"
            caveats.append(
                f"water stands against the slope in the "
                f"{'SEEP/W field' if seep_source == 'parent' else 'spatial function'} — "
                f"SLOPE/W stores no water surface here at all, and derives the reservoir "
                f"from the pore pressure itself. xslope's automatic water loads read a "
                f"piezometric line or seepage head boundaries, and an imported pore-"
                f"pressure field is neither, so this reservoir was recovered from the "
                f"field and written "
                f"as {len(ponded)} distributed load(s), up to {deepest:.2f} deep "
                f"({gamma_water * deepest:.1f} pressure at the deepest point), with "
                f"the main sheet's {_water_loads_cell()} set to manual. Do not "
                f"re-create it by hand")
    slope_data["dloads"] = dloads
    slope_data["dload_dirs"] = dload_dirs
    slope_data["water_loads"] = water_mode

    # --- tension crack -----------------------------------------------------------
    # GeoStudio's crack is an arbitrary polyline; xslope's is a uniform depth below the
    # ground surface. Convert by depth, and say so when the two cannot agree.
    tc = stab.get("tcrack")
    opt = (tc.get("option") or "") if tc else ""
    if tc and not opt:
        # A crack that is switched OFF still keeps its geometry: GeoStudio drops the
        # <TensionOption> element and leaves the DataPoints behind. Applying that
        # leftover line as a real crack is silently wrong -- in a c'=0 soil a
        # water-filled crack is pure driving force.
        tc = None
    elif tc and opt == "Angle":
        ang = tc.get("angle")
        caveats.append(
            f"GeoStudio defines the tension crack by an angle"
            + (f" ({ang:g} degrees)" if ang is not None else "")
            + (f", {100 * tc['pct_water']:.0f}% full of water" if tc.get("pct_water")
               else "")
            + ": SLOPE/W discards the columns at the top of a slip surface whose base "
              "is steeper than that, and the crack is where they end. XSLOPE's crack "
              "is a depth below the ground, which an angle does not give, so no crack "
              "was imported. XSLOPE's factor of safety is likely higher than SLOPE/W's "
              "(by 2.6% on SLOPE/W's own example); set a crack depth by hand to match")
        tc = None
    elif tc and opt not in _TCRACK_OPTIONS:
        caveats.append(f"GeoStudio defines the tension crack by '{opt}', which xslope "
                       f"does not recognize — the crack was NOT imported, so the factor "
                       f"of safety will be too high")
        tc = None

    if tc and tc.get("coords"):
        depths = []
        for x, y in tc["coords"]:
            yg = _ground_above(ground_surface, x, y)
            if yg is not None and yg - y > 0:
                depths.append(yg - y)
        if depths:
            depth = max(depths)
            slope_data["tcrack_depth"] = depth
            slope_data["tcrack_water"] = (tc.get("pct_water") or 0.0) * depth
            if max(depths) - min(depths) > 0.05 * max(depths):
                caveats.append(
                    f"GeoStudio's tension crack is a line at varying depth "
                    f"({min(depths):.2f} to {max(depths):.2f} below ground); xslope "
                    f"models a crack of constant depth, so the deepest was taken "
                    f"({depth:.2f}). That is not the same crack, so the factor of "
                    f"safety will differ from SLOPE/W's")
            else:
                caveats.append(f"tension crack imported at depth {depth:.2f}"
                               + (f", {100*(tc.get('pct_water') or 0):.0f}% full of water"
                                  if tc.get("pct_water") else ""))
        else:
            caveats.append("GeoStudio defines a tension crack, but it does not sit "
                           "below the ground surface — it was NOT imported")

    # --- reinforcement -----------------------------------------------------------
    from .fileio import build_reinforce_lines

    rlines = []
    shear_lines = []        # an anchor's, nail's or pile's shear force, as a tangent line
    pile_lines = []         # a pile's shear force perpendicular to it, as an xslope pile
    bonded = set()          # anchors whose pullout develops over their bond length only
    for rl in stab.get("reinf_lines", []):
        product = gsz["reinforcements"].get(rl["reinforcement"])
        if product is None:
            caveats.append("a reinforcement line references a product the file does not "
                           "define — skipped")
            continue
        bar = _reinforcement(product, rl, ground_surface)
        shear_line = _reinforcement_shear(product, bar)
        if shear_line is not None:
            shear_lines.append(shear_line)
        if product.get("type") == _PILE_TYPE:
            # No axial capacity: the pile is its shear force alone, a tangent line
            # when it acts along the slip surface, an xslope pile when it acts
            # perpendicular to the pile.
            if shear_line is None and _perpendicular_shear(product):
                pile_lines.append(_pile_line(product, rl))
            continue
        rlines.append(bar)
        if bar["type"] == "anchor" and _bond_limited(product, rl):
            bonded.add(bar["label"])
    n_axial = len(rlines)
    rlines += shear_lines
    if rlines:
        from .fileio import attach_reinforce_pullout
        slope_data["reinforcement_lines"] = rlines
        slope_data["reinforce_lines"] = build_reinforce_lines(rlines)
        # A line imported onto the overburden law needs its profile before the
        # envelope means anything — the geometry, materials and water are all in
        # slope_data by now.
        attach_reinforce_pullout(slope_data)
    if pile_lines:
        slope_data["pile_lines"] = pile_lines

    # The notes follow the products the analysis uses, not the lines imported: a pile
    # with no shear imports nothing and must still be named.
    used = [gsz["reinforcements"][rl["reinforcement"]]
            for rl in stab.get("reinf_lines", [])
            if rl["reinforcement"] in gsz["reinforcements"]]
    piles = [p for p in used if p.get("type") == _PILE_TYPE]
    bars = [p for p in used if p.get("type") != _PILE_TYPE]
    if used:
        if n_axial:
            kinds = sorted({r["type"] or "generic" for r in rlines[:n_axial]})
            caveats.append(
                f"{n_axial} reinforcement line(s) imported ({', '.join(kinds)}), acting "
                f"along the bar as a known load — the convention that reproduces "
                f"SLOPE/W's own factor of safety. GeoStudio's pullout resistance became "
                f"xslope's bond length (Lp = Tmax / pullout rate), and its plate capacity "
                f"the end capacity at the face")
        # A geosynthetic's load orientation: 1 is along the slice base (imported as
        # tangent), anything between 0 and 1 between the two (imported along the bar).
        along_base = sorted({p["name"] for p in bars if p.get("type") == "Geosynthetic"
                             and (p.get("orientation") or 0.0) >= 1.0})
        if along_base:
            caveats.append(
                f"geosynthetic {', '.join(repr(n) for n in along_base)} has a load "
                f"orientation of 1 in GeoStudio, which applies its force parallel to "
                f"the slice base, so it was imported with Dir = tangent (along the "
                f"failure surface) rather than along the bar")
        between = sorted({f"{p['name']!r} ({p['orientation']:g})" for p in bars
                          if p.get("type") == "Geosynthetic"
                          and 0.0 < (p.get("orientation") or 0.0) < 1.0})
        if between:
            caveats.append(
                f"geosynthetic {', '.join(between)} has a load orientation between 0 and "
                f"1 in GeoStudio, which applies its force at an angle between the bar "
                f"and the slice base. XSLOPE applies a force along one or the other, so "
                f"it was imported along the bar (axial), and the factor of safety can "
                f"differ from SLOPE/W's")

        # The interface pullout law. xslope has the same law, so a product using it
        # arrives as Adhesion/Delta rather than as an approximation -- but the length
        # measure GeoStudio multiplies it by is type-dependent, and a product whose
        # interface pair could not be expressed still has to say so.
        older = sorted({p["name"] for p in bars if p.get("plate_from_tensile")})
        if older:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in older)} states its capacity "
                f"as <TensileCapacity>, the tag an earlier GeoStudio 2025 build wrote, "
                f"with no plate capacity. GeoStudio 2025.2 writes the same model with a "
                f"tensile and a plate capacity both equal to it, so the plate capacity "
                f"was taken as the tensile capacity")
        mapped = sorted({r["label"] for r in rlines
                         if r.get("delta") == r.get("delta")})
        if mapped:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in mapped)} takes its pullout "
                f"from the soil interface (adhesion + friction on the effective "
                f"overburden); xslope reads the same law, so it was imported as the "
                f"Adhesion and Delta columns and the bond length is not used there")
        unmapped = sorted({p["name"] for p in bars
                           if p.get("calculated_pullout")
                           and (p.get("adhesion") or p.get("shear_angle"))
                           and not any(r["label"] == p["name"]
                                       and r.get("delta") == r.get("delta")
                                       for r in rlines)})
        if unmapped:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in unmapped)} states its "
                f"interface pullout with no friction angle (pure adhesion), which "
                f"xslope's law cannot express -- it needs an interface friction angle "
                f"strictly between 0 and 90. The constant bond rate was imported "
                f"instead; check the developed forces against GeoStudio")
        # (Not a pile: SLOPE/W puts a pile's whole shear on the one column the pile
        # crosses, though the file carries no <ForceDistribution> for it.)
        spread = sorted({p["name"] for p in bars
                         if (p.get("distribution") or "Concentrated") != "Concentrated"})
        if spread:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in spread)} spreads its force "
                f"over the bar in GeoStudio (its Distributed option, GeoStudio's default) "
                f"rather than applying it at the slip surface; xslope applies it where "
                f"the bar crosses the surface")

        untyped = sorted({p["name"] for p in bars if not p.get("type")})
        if untyped:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in untyped)} has no type in the "
                f"file, which is GeoStudio's default type, an anchor. It was imported as "
                f"an anchor: axial, along the bar")
        if bonded:
            caveats.append(
                f"anchor {', '.join(repr(n) for n in sorted(bonded))} develops its pullout only "
                f"over its bond length at the buried end, so its capacity was set to "
                f"the smaller of the tensile capacity and the pullout resistance times "
                f"the bond length, reached over that length from the buried end, as in "
                f"SLOPE/W")
        passive = sorted({p["name"] for p in used if p.get("fofs_dependent")
                          and (p.get("type") != _PILE_TYPE
                               or _reinforcement_shear(p, {"label": p["name"]})
                               is not None)})
        if passive:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in passive)} is F of S "
                f"dependent in GeoStudio, so it was imported with Appl = passive: its "
                f"force is divided by the factor of safety, as in SLOPE/W")
        perimeter = sorted({(p["name"], _bonded_perimeter(p)) for p in used
                            if (p.get("pullout") or 0.0) > 0
                            and _bonded_perimeter(p) is not None
                            and abs(_bonded_perimeter(p) - 1.0) > 1e-4})
        if perimeter:
            caveats.append(
                f"reinforcement "
                f"{', '.join(f'{n!r} (pi x D = {x:.4g})' for n, x in perimeter)} "
                f"states a bond diameter, so its pullout resistance is a shear strength "
                f"on the bonded perimeter: it was multiplied by pi x the bond diameter "
                f"to give the pullout per unit length of bar, as in SLOPE/W")
        with_shear = sorted({p["name"] for p in bars
                             if _reinforcement_shear(p, {"label": p["name"]})
                             is not None})
        if with_shear:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in with_shear)} "
                f"also carries a shear force in GeoStudio, applied parallel to the slip "
                f"surface where it crosses the bar. Each bar's shear was imported as a "
                f"second line on the same bar, labeled '(shear)', with Dir = tangent "
                f"(along the failure surface), its shear force as Tmax and no "
                f"development length. It is a limit-equilibrium load: delete the "
                f"'(shear)' lines before a finite element run, which would model them as "
                f"bars")
        sheared = sorted({p["name"] for p in bars
                          if (p.get("shear") or 0.0) > 0
                          and (p.get("type") or _REINF_DEFAULT_TYPE) in ("Anchor", "Nail")
                          and _reinforcement_shear(p, {"label": p["name"]}) is None})
        if sheared:
            caveats.append(
                f"reinforcement {', '.join(repr(n) for n in sheared)} also carries a "
                f"shear force in GeoStudio applied perpendicular to the bar. A "
                f"reinforcement line applies no such force, so it was not imported, and "
                f"XSLOPE's factor of safety will be lower than SLOPE/W's. An XSLOPE pile "
                f"along the bar, with H = the shear divided by the spacing, applies a "
                f"force perpendicular to it where a slip surface crosses it, and can be "
                f"added by hand")

        # A pile is its shear force and nothing else.
        pile_shear = sorted({p["name"] for p in piles
                             if _reinforcement_shear(p, {"label": p["name"]})
                             is not None})
        if pile_shear:
            caveats.append(
                f"pile {', '.join(repr(n) for n in pile_shear)} carries only a shear "
                f"force in GeoStudio, which SLOPE/W applies along the slip surface "
                f"where the surface crosses the pile. It was imported as that force "
                f"alone: a line on the pile labeled '(shear)', with Dir = tangent "
                f"(along the failure surface), its shear force (divided by the "
                f"spacing) as Tmax and no development length, so the full force acts "
                f"wherever a slip surface crosses the pile. It is a limit-equilibrium "
                f"load: delete the '(shear)' lines before a finite element run, which "
                f"would model them as bars")
        pile_perp = sorted({p["name"] for p in piles if _perpendicular_shear(p)})
        if pile_perp:
            caveats.append(
                f"pile {', '.join(repr(n) for n in pile_perp)} carries only a shear "
                f"force in GeoStudio, applied perpendicular to the pile where a slip "
                f"surface crosses it. It was imported as an XSLOPE pile (the piles "
                f"sheet) with H = that force divided by the spacing, which XSLOPE "
                f"applies the same way, with no Ito and Matsui force and no structural "
                f"capacity")
        pile_none = sorted({p["name"] for p in piles if (p.get("shear") or 0.0) <= 0})
        if pile_none:
            caveats.append(
                f"pile {', '.join(repr(n) for n in pile_none)} has no shear force in "
                f"GeoStudio, the only force a GeoStudio pile carries, so it adds no "
                f"force there and was not imported")

        # User-defined (a pullout force that is a function of distance along the
        # bar) and manufacturer add-in products: XSLOPE has neither law.
        user = sorted({repr(p["name"]) for p in used if p.get("type") == "UserDefined"})
        if user:
            caveats.append(
                f"reinforcement {', '.join(user)} is GeoStudio's user-defined type, "
                f"whose pullout force is a function of distance along the bar. XSLOPE "
                f"has no such function, so it was imported as a line with the "
                f"capacities the file gives, which may be none, and XSLOPE's factor of "
                f"safety is likely lower than SLOPE/W's (by 4% to 12% on SLOPE/W's own "
                f"example). Re-create it by hand before solving")
        addin = sorted({repr(p["name"]) for p in used if p.get("type") == "AddIn"})
        if addin:
            caveats.append(
                f"reinforcement {', '.join(addin)} is a manufacturer's add-in product, "
                f"whose strength comes from the manufacturer's own calculation, which "
                f"the file does not hold. It was imported as a line with the capacities "
                f"the file gives, which may be none, and XSLOPE's factor of safety is "
                f"likely lower than SLOPE/W's (by 1.5% to 26% on SLOPE/W's own Maccaferri "
                f"example). Re-create it by hand before solving")
        other = sorted({f"{p['name']!r} ({p['type']})" for p in used
                        if p.get("type") and p["type"] not in _REINF_TYPE
                        and p["type"] not in (_PILE_TYPE, "UserDefined", "AddIn")})
        if other:
            caveats.append(
                f"reinforcement {', '.join(other)} is a GeoStudio type XSLOPE does not "
                f"map. It was imported as a tensile line with the capacities the file "
                f"gives, which may be none; re-create it by hand before solving")

    # --- line loads --------------------------------------------------------------
    lloads, zero, negative = [], [], []
    for ll in stab.get("line_loads", []):
        if ll["P"] > 0:
            lloads.append({"x": ll["x"], "y": ll["y"], "P": ll["P"],
                           "angle": ll["angle"], "label": ll["label"]})
        elif ll["P"] < 0:
            negative.append(f"{ll['label']} ({ll['P']:g} at x = {ll['x']:g})")
        else:
            zero.append(ll["label"])
    if lloads:
        slope_data["line_loads"] = lloads
        caveats.append(f"{len(lloads)} line load(s) imported")
    if zero:
        caveats.append(f"{', '.join(zero)} has a value of zero in GeoStudio and carries "
                       f"no load, so it was not imported")
    if negative:
        caveats.append(
            f"line load(s) {', '.join(negative)} have a negative value in GeoStudio. "
            f"XSLOPE takes a line load's magnitude as positive, with its direction "
            f"giving the sense, so they were NOT imported. Enter each by hand acting "
            f"the way SLOPE/W applies it, or the factor of safety will differ from "
            f"SLOPE/W's")

    # Anything GeoStudio attached to this analysis that we did NOT take. Driven off the
    # exhaustive _ENTRY_ELEMENTS table, so an element we have never seen is reported as
    # unrecognized rather than passed over — silence here means a wrong factor of safety
    # with nothing to warn the user.
    for tag in stab.get("elements", []):
        unknown_switches = sorted(set(stab.get("control") or {}) - _CONTROL_HANDLED)
        if tag == "Control" and unknown_switches:
            # A switch this import neither applies nor reports on its own.
            caveats.append(
                f"this analysis has GeoStudio 'Control' setting(s) "
                f"{', '.join(repr(s) for s in unknown_switches)} that XSLOPE does not "
                f"recognize and did NOT import — if they affect the model, the imported "
                f"factor of safety will be wrong")
        elif tag not in _ENTRY_ELEMENTS:
            caveats.append(
                f"this analysis has a GeoStudio '{tag}' that xslope does not recognize "
                f"and did NOT import — if it affects the model, the imported factor of "
                f"safety will be wrong")

    staged = (stab.get("control") or {}).get("StagedPseudoStaticAnalysis")
    if staged:
        caveats.append(
            f"SLOPE/W solves this analysis as a staged pseudo-static analysis "
            f"('{staged}'"
            + (": it first solves the slope without the seismic load, then holds each "
               "column's strength at that stage's value, as an undrained strength, "
               "while the seismic load is applied" if staged == "EffectiveStrength"
               else "")
            + "). That staging is not imported: XSLOPE solves the imported model in one "
              "stage, where the seismic load also changes the strength through the "
              "normal stress. On SLOPE/W's own example XSLOPE's factor of safety is "
              "lower than SLOPE/W's, by 1% at k_h = 0.05 to 4% at k_h = 0.15. XSLOPE's "
              "own two-stage seismic analysis (seismic2) is Duncan, Wright and Wong's "
              "undrained method, a run option that the import does not set")

    weak = stab.get("weak_surfaces") or []
    if weak:
        names = sorted({repr(gsz["materials"][w["material"]]["name"]) for w in weak
                        if w["material"] in gsz["materials"]})
        caveats.append(
            f"this analysis has {len(weak)} SLOPE/W weak surface(s), line(s) that a "
            f"trial slip surface follows once it reaches them, with the strength of "
            f"{', '.join(names) or 'the material each names'}. XSLOPE has no weak "
            f"surface, so none was imported: XSLOPE solves a circle that reaches one "
            f"with the strengths of the zones the circle itself crosses, so its factor "
            f"of safety is likely higher than SLOPE/W's (by 6% to 68% on SLOPE/W's "
            f"circles in its own example). A thin zone of that material along the "
            f"line is the nearest XSLOPE model")

    if stab.get("reinf_sets"):
        caveats.append(
            "this analysis has GeoStudio reinforcement set(s), which lay out a row of "
            "reinforcement lines from a start point, a direction, a length, a count and "
            "a spacing. GeoStudio stores every line a set lays out with the other "
            "reinforcement lines, and those were imported; there is nothing more to "
            "enter. Adding the set's lines by hand would count them twice")


    # A statement of fact, not a warning. There is nothing to convert and nothing to
    # confirm: xslope never converts numbers (unit_system, set above, only names the
    # system), and an import builds a whole new model whose geometry, strengths and
    # unit weight of water all come out of this one file. They are consistent with
    # each other by construction. All the user needs to know is which system the
    # numbers they are about to look at are in.
    caveats.append(
        f"this model is in {units} units "
        f"({'kN/m3, m, kPa' if units == 'metric' else 'lb/ft3, ft, psf'}) — xslope is "
        f"unit-agnostic and imports them as they are, so results come back in the same "
        f"system")
    # Unit sanity cross-checks (gamma_water vs the declared system, material gammas,
    # E magnitude) as caveats -- warnings, never errors (units plan phase 2, sec 2e).
    caveats.extend(units_check(slope_data))
    for m in materials:
        m.pop("_thin", None)
    return slope_data, caveats


def gsz_style(gsz, analysis_id=None):
    """The material colors from a .gsz, as an xslope style sidecar.

    GeoStudio gives every material a colour, and it is how people recognize their own
    model at a glance -- so a model that comes back in xslope's default palette looks
    like someone else's. Returns ``{'materials': {'<mat_id>': {'color': '#rrggbb'}}}``,
    keyed the way :mod:`xslope.style` expects, or ``{}`` if the file names no colours.

    Kept out of ``gsz_to_slope_data`` on purpose: colour is presentation, and
    ``slope_data`` is the model that gets written to the input file.
    """
    if analysis_id is None:
        analysis_id = gsz["analyses"][0]["id"] if gsz["analyses"] else None
    assign = gsz["contexts"].get(analysis_id, {})

    # Same ordering rule gsz_to_slope_data uses, so mat_id lines up with the polygons.
    # Bedrock is now KEPT (imported as an elastic material), so it is included here too;
    # excluding it would shift every later material's colour by one.
    used = sorted(set(assign.values()))
    colors = {}
    for i, mid in enumerate(used):
        rgb = _parse_rgb(gsz["materials"][mid].get("color"))
        if rgb:
            colors[str(i)] = {"color": "#%02x%02x%02x" % rgb}
    return {"materials": colors} if colors else {}


def _parse_rgb(text):
    """GeoStudio writes colour as the string ``RGB=(211,201,137)``."""
    m = re.search(r"RGB=\((\d+),\s*(\d+),\s*(\d+)\)", text or "")
    if not m:
        return None
    r, g, b = (min(255, max(0, int(v))) for v in m.groups())
    return r, g, b


def read_gsz_results(gsz, analysis_name, step=None):
    """SLOPE/W's own solved trial slip surfaces for an analysis, if the file has them.

    Returns ``[{'fs','xo','yo','r','weight','circular','kind','inherited','num'}, ...]``
    — one entry per trial surface SLOPE/W evaluated, with the factor of safety it
    computed. Empty if the file was saved unsolved. ``num`` is the row's SlipNum, which
    names the file of its saved slices where SLOPE/W wrote them.

    ``step`` names a saved time step ('000', '001', …) for a transient analysis, which
    has a whole result set — and a different factor of safety on every surface — at each
    one. The default is the first. See :func:`gsz_seep_steps`.

    ``weight`` is SLOPE/W's own weight of the sliding mass, which is worth as much as the
    factor of safety: it checks the imported geometry and unit weights on their own,
    without the solver in the way.

    ``kind`` says what the surface is: 'circle', 'block', 'specified', 'automatic',
    'optimized', 'axis' (a circle of a search with a moment axis, whose center the
    file does not hold) or 'unknown', and ``circular`` is ``kind == 'circle'``. Every row
    carries a center and a radius, but for anything but a circle they describe a
    *fitted* circle, not the surface that was solved -- rebuilding them as circles
    silently scores the wrong geometry. Each row's SlipOrigSearchMethod decides it
    (``_SEARCH_KIND``); a 6, and every row of an older file with no such column, is
    decided by the search option of the analysis that made the surface
    (``_OPTION_KIND``, through :func:`_search_option`). ``inherited`` marks a surface
    taken from a parent analysis.

    An optimized search (``<IsOptimizationOn>``) saves its search rows as usual, then
    ONE more row, the last, for the surface the optimization made out of the critical
    one: no longer a circle, though it is written with the search's own code and a
    fitted circle, and it has the lowest factor of safety. That row is 'optimized'.
    An analysis that inherits an optimized parent's surface solves both of the
    parent's critical surfaces, and the file does not say which row is which, so none
    of its rows is taken as a circle.

    This is not part of the model. It exists so the same surfaces can be re-solved
    in xslope and the two programs' answers compared directly, with no difference
    in search to explain away.
    """
    zf = gsz["zip"]
    name = _slip_csv_name(gsz, analysis_name, step)
    if name is None:
        return []

    out = []
    text = zf.read(name).decode("utf-8-sig")
    reader = csv.DictReader(io.StringIO(text))
    fields = reader.fieldnames or []
    rows = list(reader)
    # An older file names the radius SlipRadius and records no search code per row.
    radius_col = "SlipRadiusX" if "SlipRadiusX" in fields else "SlipRadius"
    coded = "SlipOrigSearchMethod" in fields
    search = _search_option(gsz, analysis_name)
    by_option = (_OPTION_KIND.get(search["option"], "unknown") if search["found"]
                 else "unknown")
    # A search with a moment axis (<Axis>) writes the AXIS as every row's SlipCenter,
    # not the circle's center: on SLOPE/W's "Reinforcement with Anchors" every row
    # gives (19, 18), and the critical circle's column bases lie on a circle centred
    # at (187.64, 119.34) with the row's radius. Rebuilt from the row, the circle is
    # a different surface (a sliding mass of 2.6 times SLOPE/W's weight). The one
    # surface whose columns are saved gets its center back from them; the others are
    # 'axis' rows, not rebuildable.
    axis_fit = (_axis_circle_from_columns(zf, name.rsplit("/", 1)[0].lower() + "/", rows)
                if search.get("axis") else {})
    for i, row in enumerate(rows):
        try:
            fs = float(row["SlipFOS"])
            xo, yo = float(row["SlipCenterX"]), float(row["SlipCenterY"])
            radius = float(row[radius_col])
        except (KeyError, TypeError, ValueError):
            continue                     # a trial SLOPE/W could not evaluate
        if not 0.0 < fs < 100.0:
            continue                     # SLOPE/W writes a sentinel FOS for failed trials
        try:
            weight = float(row.get("SlipWeight") or 0.0)
        except ValueError:
            weight = 0.0
        code = (row.get("SlipOrigSearchMethod") or "").strip() if coded else None
        kind = by_option if (code is None or code == "6") else \
            _SEARCH_KIND.get(code, "unknown")
        if search["optimized"]:
            if search["inherited"]:
                if kind == "circle":
                    kind = "optimized"
            elif i == len(rows) - 1:
                kind = "optimized"
        if search.get("axis") and kind == "circle":
            fit = axis_fit.get((row.get("SlipNum") or "").strip())
            if fit is not None and abs(fit[2] - radius) <= 1e-3 * radius:
                xo, yo = fit[0], fit[1]
            else:
                kind = "axis"
        out.append({"fs": fs, "xo": xo, "yo": yo, "r": radius, "weight": weight,
                    "circular": kind == "circle", "kind": kind,
                    "inherited": search["inherited"],
                    "num": (row.get("SlipNum") or "").strip()})
    return out


def _slip_csv_name(gsz, analysis_name, step=None):
    """The archive name of an analysis's saved trial surfaces (``slip_surface.csv``)
    at ``step``, or None when the file has none. The columns of the slips SLOPE/W
    reports in full sit beside it, as ``column_<SlipNum>.csv``."""
    folder = _result_folder(gsz, analysis_name)
    if folder is None:
        return None
    prefix = folder.lower() + "/"
    if step is not None:
        prefix += step.lower() + "/"
    return next((n for n in sorted(gsz["zip"].namelist())
                 if n.lower().startswith(prefix) and n.endswith("slip_surface.csv")),
                None)


def _axis_circle_from_columns(zf, prefix, rows):
    """``{SlipNum: (xc, yc, R)}`` for each saved slip whose column file
    (``column_<SlipNum>.csv``) holds column bases lying on one circle.

    A least-squares circle through the columns' base corners (XLeft, YBackBotLeft)
    and (XRight, YBackBotRight), which lie on the slip surface itself, kept only when
    every corner is within 1e-4 x R of it: a surface cut short by bedrock, or
    optimized away from a circle, is not one circle and is left out.
    """
    names = {n.lower(): n for n in zf.namelist()}
    out = {}
    for row in rows:
        num = (row.get("SlipNum") or "").strip()
        name = names.get(f"{prefix}column_{num}.csv".lower())
        if not num or name is None:
            continue
        try:
            cols = list(csv.DictReader(io.StringIO(zf.read(name).decode("utf-8-sig"))))
            x = np.array([float(c[k]) for c in cols for k in ("XLeft", "XRight")])
            y = np.array([float(c[k]) for c in cols
                          for k in ("YBackBotLeft", "YBackBotRight")])
        except (KeyError, TypeError, ValueError):
            continue
        if len(x) < 3:
            continue
        a = np.c_[2.0 * x, 2.0 * y, np.ones_like(x)]
        (xc, yc, k), *_ = np.linalg.lstsq(a, x * x + y * y, rcond=None)
        r2 = k + xc * xc + yc * yc
        if r2 <= 0:
            continue
        r = math.sqrt(r2)
        if np.abs(np.hypot(x - xc, y - yc) - r).max() <= 1e-4 * r:
            out[num] = (float(xc), float(yc), float(r))
    return out


def _search_option(gsz, analysis_name):
    """How an analysis's slip surfaces were made, for classifying its saved trial rows.

    Returns ``{'found', 'option', 'optimized', 'inherited', 'axis', 'entry_exit_x',
    'entry_exit_ranges', 'slip', 'points'}``. ``slip`` is that search's
    ``<SlipSurface>`` element and ``points`` its analysis's DataPoints by position, for
    :func:`_search_window`. ``axis`` is True when the search names a moment axis
    (``<Axis>``). ``entry_exit_x`` is ``(x_min, x_max)`` for an entry-and-exit search:
    the x-span of its two ranges together (a range given as a single point counts as
    that point). SLOPE/W's slip surface is the arc between a point in each range, so no
    part of it lies outside that span, even where the full circle runs on below the
    ground past it. ``entry_exit_ranges`` is the two ranges themselves, ``((left_lo,
    left_hi), (right_lo, right_hi))``. Both are None for any other search. ``option`` is the
    ``<SlipSurface><Option>`` of the search that made the surfaces: None for the default
    entry-and-exit search, which GeoStudio writes as no ``<Option>`` at all. A
    ``FromOther`` analysis solved its parent's surface, so it answers with the parent's
    search (walking up a chain of them) and ``inherited`` is True. ``optimized`` is that
    search's ``<IsOptimizationOn>``. ``found`` is False when the analysis or its
    stability entry cannot be located; the caller then treats its rows as not circular
    rather than guess.

    The XML saved in the analysis's own result folder is read first: it is the model
    SLOPE/W solved, where the root XML may have been edited since.
    """
    none = {"found": False, "option": None, "optimized": False, "inherited": False,
            "axis": False, "entry_exit_x": None, "entry_exit_ranges": None,
            "slip": None, "points": {}}
    zf = gsz["zip"]
    names = zf.namelist()
    folder = _result_folder(gsz, analysis_name)
    xml = None
    if folder is not None:
        prefix = folder.lower() + "/"
        xml = next((n for n in sorted(names) if n.lower().startswith(prefix)
                    and "/" not in n[len(prefix):] and n.lower().endswith(".xml")), None)
    if xml is None:
        xml = next((n for n in names if "/" not in n and n.lower().endswith(".xml")), None)
    if xml is None:
        return none
    try:
        root = ET.fromstring(zf.read(xml))
    except ET.ParseError:
        return none

    ids, parents = {}, {}
    for a in root.findall("./Analyses/Analysis"):
        aid = _text(a, "ID")
        ids[(_text(a, "Name") or "").lower()] = aid
        parents[aid] = _text(a, "ParentID")
    entries = {_text(s, "AnalysisID"): s.find("Entry")
               for s in root.findall("./StabilityItems/StabilityItem")}

    aid = ids.get(analysis_name.lower())
    inherited = False
    for _ in range(len(parents) + 1):       # bounds the walk up a FromOther chain
        entry = entries.get(aid)
        if entry is None:
            return none
        slip = entry.find("SlipSurface")
        option = _text(slip, "Option")
        if option != "FromOther":
            optimized = (_text(slip, "IsOptimizationOn", "") or "").lower() == "true"
            axis = slip is not None and slip.find("Axis") is not None
            span = ranges = None
            ee = slip.find("EntryExit") if slip is not None else None
            if option is None and ee is not None:
                def _xs(tags):
                    return [float(p.get("X")) for p in (ee.find(t) for t in tags)
                            if p is not None and p.get("X") is not None]
                xl = _xs(("LeftSideLeftPt", "LeftSideRightPt"))
                xr = _xs(("RightSideLeftPt", "RightSideRightPt"))
                if xl and xr:
                    span = (min(xl + xr), max(xl + xr))
                    ranges = ((min(xl), max(xl)), (min(xr), max(xr)))
            # The search's own points: Grid and Radius name them by number in this
            # analysis's DataPoints. GeoStudio writes that list in order, and the
            # order is what the numbers mean: where points coincide (radius lines
            # collapsed to a point) it can repeat a Number attribute and skip the
            # next, and only the position gives SLOPE/W's own "Toe failure" example
            # four radius points at its toe.
            pos = {i + 1: (float(d.get("X")), float(d.get("Y")))
                   for i, d in enumerate(entry.findall("./DataPoints/DataPoint"))
                   if d.get("X") is not None and d.get("Y") is not None}
            return {"found": True, "option": option, "optimized": optimized,
                    "inherited": inherited, "axis": axis, "entry_exit_x": span,
                    "entry_exit_ranges": ranges, "slip": slip, "points": pos}
        inherited = True
        aid = parents.get(aid)
    return none


# SLOPE/W's searches that XSLOPE's circular search window has no part of, by option.
# (A fully specified analysis searches nothing: its surfaces are the ones given.)
_SEARCH_NAMES = {"Block": "block search", "Automatic": "automatic search"}


def _search_window(search, ground_surface):
    """SLOPE/W's search limits as XSLOPE's search window: ``(window, note)``.

    ``search`` is :func:`_search_option`'s answer for the analysis (for one that takes
    its parent's surfaces, the parent's search). ``window`` holds the circles sheet's
    search-window keys that the search fixes (``fileio.SEARCH_WINDOW_KEYS``), or is
    empty; ``note`` says what was imported, what is approximate and what has no
    counterpart, or is None when the analysis has no search to speak of.

    - **Entry and exit.** Each range is drawn along the ground, so its x-extent is the
      range exactly. XSLOPE's entry is the surface's higher end and its exit the lower,
      so the range over the higher ground is the entry range. A range given as a single
      point cannot be a window (no continuous search lands exactly on it).
    - **Grid and radius.** The grid of centers becomes the center box, its bounding box,
      which is the grid itself when its sides are horizontal and vertical. XSLOPE
      searches the whole box rather than SLOPE/W's grid points.
    - **Radius (tangent) lines**, in a grid-and-radius search or an entry-and-exit
      search that uses them: a circle is tangent to one of the lines, so its lowest
      point is no deeper than the lowest line. That line's elevation is the maximum
      tangent depth, exact for a level line; for an inclined one it is the line's
      lowest point across the search, a bound that keeps every SLOPE/W circle. The
      highest line is not carried: XSLOPE's tangent depth has no upper limit. Lines
      collapsed to a point (every circle through that point) have no counterpart.
    - **Slip surface limits** of a grid-and-radius search: SLOPE/W discards a surface
      that enters or exits outside them (its message 998), which is an entry range and
      an exit range both equal to the limits. Imported only where they are narrower
      than the ground.
    - **Minimum depth** becomes the minimum slip depth. XSLOPE measures the depth
      vertically, at the deepest slice; SLOPE/W's manual does not say how it measures
      its own.
    """
    slip = search.get("slip")
    if slip is None:
        return {}, None
    pts = search.get("points") or {}
    option = search.get("option")
    xs_g = [x for x, _ in ground_surface.coords]
    gx0, gx1 = min(xs_g), max(xs_g)
    tol = 1e-6 * max(1.0, gx1 - gx0)
    window, done, approx, left_out = {}, [], [], []

    def fmt(v):
        return f"{v:.4g}"

    def ground_y(x):
        return _y_on(ground_surface, min(max(x, gx0), gx1))

    def point(attr_owner, attr):
        num = attr_owner.get(attr) if attr_owner is not None else None
        try:
            return pts.get(int(num)) if num else None
        except ValueError:
            return None

    if option is None and slip.find("EntryExit") is not None:
        ee = slip.find("EntryExit")
        sides = []
        for side in ("Left", "Right"):
            xs = [float(p.get("X")) for p in (ee.find(f"{side}Side{t}Pt")
                                              for t in ("Left", "Right"))
                  if p is not None and p.get("X") is not None]
            single = (_text(ee, f"{side}Option", "") or "") == "Point"
            if single or len(xs) == 1 or (xs and max(xs) - min(xs) <= tol):
                xs = xs[:1]
            sides.append(xs)
        if all(sides):
            # The range over the higher ground is the entry.
            hi = [sum(ground_y(x) or 0.0 for x in xs) / len(xs) for xs in sides]
            order = (0, 1) if hi[0] >= hi[1] else (1, 0)
            for key, xs in zip(("entry", "exit"), (sides[order[0]], sides[order[1]])):
                if len(xs) == 2:
                    window[f"{key}_x_min"], window[f"{key}_x_max"] = min(xs), max(xs)
                    done.append(f"{key} x = {fmt(min(xs))} to {fmt(max(xs))}")
                else:
                    left_out.append(
                        f"the {key} is the single point x = {fmt(xs[0])}, which XSLOPE's "
                        f"window cannot hold (no search lands exactly on a point); a "
                        f"short {key} range around it can be entered by hand")
    elif option == "GridAndRadius":
        grid = slip.find("Grid")
        ul, ll, lr = (point(grid, k) for k in ("PointUL", "PointLL", "PointLR"))
        if ul and ll and lr:
            ur = (ul[0] + lr[0] - ll[0], ul[1] + lr[1] - ll[1])
            xs = [p[0] for p in (ul, ll, lr, ur)]
            ys = [p[1] for p in (ul, ll, lr, ur)]
            window.update(center_box_x_min=min(xs), center_box_x_max=max(xs),
                          center_box_y_min=min(ys), center_box_y_max=max(ys))
            if max(xs) - min(xs) <= tol and max(ys) - min(ys) <= tol:
                done.append(f"its grid is the single center ({fmt(ul[0])}, "
                            f"{fmt(ul[1])}), a center box of no size")
            else:
                done.append(f"its grid of centers as the center box x = {fmt(min(xs))} "
                            f"to {fmt(max(xs))}, y = {fmt(min(ys))} to {fmt(max(ys))}")
                if abs(ul[0] - ll[0]) > tol or abs(ll[1] - lr[1]) > tol:
                    approx.append("the grid is a slanted parallelogram, so the center "
                                  "box, its bounding box, is larger than the grid")
        lim = slip.find("Limit")
        if lim is not None and lim.get("XRight") is not None:
            try:
                xl, xr = float(lim.get("XLeft") or 0.0), float(lim.get("XRight"))
            except ValueError:
                xl = xr = None
            if xl is not None and xr > xl and (xl > gx0 + tol or xr < gx1 - tol):
                window.update(entry_x_min=xl, entry_x_max=xr, exit_x_min=xl,
                              exit_x_max=xr)
                done.append(f"its slip surface limits x = {fmt(xl)} to {fmt(xr)} as both "
                            f"the entry and the exit range")

    radius = slip.find("Radius")
    if radius is not None and (option == "GridAndRadius" or (
            option is None and (radius.get("UsePoints") or "").lower() == "true")):
        corners = [point(radius, k) for k in ("PointUL", "PointUR", "PointLL", "PointLR")]
        if all(corners):
            lines = [(corners[0], corners[1]), (corners[2], corners[3])]
            lines.sort(key=lambda ln: ln[0][1] + ln[1][1])
            (a, b), (c, d) = lines
            if math.hypot(b[0] - a[0], b[1] - a[1]) <= tol:
                left_out.append(
                    f"its radius lines meet at the point ({fmt(a[0])}, {fmt(a[1])}), "
                    f"which every SLOPE/W circle passes through; XSLOPE's window has no "
                    f"such limit")
            else:
                if abs(b[1] - a[1]) <= tol:
                    floor = a[1]
                    done.append(f"its lowest radius line as the maximum tangent depth, "
                                f"y = {fmt(floor)}")
                else:
                    # A circle tangent to the line sits above the line's lowest point
                    # across the search; the line runs on to the model's edges.
                    xs = ([window["center_box_x_min"], window["center_box_x_max"]]
                          if "center_box_x_min" in window else [gx0, gx1])
                    slope = (b[1] - a[1]) / (b[0] - a[0]) if b[0] != a[0] else 0.0
                    floor = min(a[1] + slope * (x - a[0]) for x in xs)
                    done.append(f"its lowest radius line as the maximum tangent depth, "
                                f"y = {fmt(floor)}")
                    approx.append("that line is inclined, so the depth is its lowest "
                                  "point across the search, which lets XSLOPE's circles "
                                  "go deeper than SLOPE/W's in places")
                window["max_tangent_depth"] = floor
                top = max(c[1], d[1])
                if top - floor > tol:
                    approx.append(f"the highest radius line (up to y = {fmt(top)}) is "
                                  f"not carried, so XSLOPE also tries circles shallower "
                                  f"than SLOPE/W's")

    min_depth = _num(slip, "MinimumDepth", None)
    if min_depth is not None and min_depth > 0:
        window["min_slip_depth"] = min_depth
        done.append(f"its minimum depth, {fmt(min_depth)}, as the minimum slip depth")
        approx.append("XSLOPE measures that depth vertically, at the deepest slice, and "
                      "SLOPE/W's manual does not say how it measures its own")

    if option in _SEARCH_NAMES and not window:
        return {}, (f"SLOPE/W's {_SEARCH_NAMES[option]} has no counterpart in XSLOPE's "
                    f"search window, so no search window was imported")
    if not window and not left_out:
        return {}, None
    what = ("SLOPE/W's entry and exit search" if option is None else
            "SLOPE/W's grid and radius search" if option == "GridAndRadius" else
            f"SLOPE/W's {_SEARCH_NAMES.get(option, 'search')}")
    note = (f"{what} was imported as the search window on the circles sheet, which "
            f"XSLOPE's own search keeps to: " + "; ".join(done)
            if done else f"{what} could not be imported as a search window")
    if approx:
        note += ". Approximate: " + "; ".join(approx)
    if left_out:
        note += ". Not imported: " + "; ".join(left_out)
    if done:
        note += (". A search finds XSLOPE's own critical circle within that window, "
                 "which need not be SLOPE/W's")
    return window, note


# GeoStudio saves an analysis's results in a folder named after the analysis. A
# character a folder name cannot hold is written as '&' and a code instead. Read off
# GeoStudio's own files: '/' is '&3' ("SLOPE/W Analysis" is saved as "SLOPE&3W
# Analysis"), ':' is '&4' ("Case 1: fixed-end anchor"), and a final '.' is '&-'
# ("... Suction St." is saved as "... Suction St&-"; Windows drops a trailing period).
# The other characters Windows refuses (\ * ? " < > |) and '&' itself must have codes
# too, but none appears in any file we have, so _result_folder lets an unknown code
# stand for any of them rather than guess which.
_FOLDER_ESCAPES = {"/": "&3", ":": "&4"}
_FOLDER_UNESCAPES = {code[1]: ch for ch, code in _FOLDER_ESCAPES.items()}
_FOLDER_RESERVED = set('\\/:*?"<>|&')


def _folder_key(text, is_folder):
    """``text`` lower-cased, in a form an analysis name and its folder name share.

    In a folder name each known code is decoded ('&3' -> '/', '&4' -> ':', a final
    '&-' -> '.') and any other '&' code becomes a placeholder. In an analysis name a
    character GeoStudio must escape but whose code is unknown becomes the same
    placeholder. A known code is therefore matched exactly, so "SLOPE:W" never takes
    the folder of "SLOPE/W"."""
    out, i, n = [], 0, len(text)
    while i < n:
        ch = text[i]
        if is_folder and ch == "&" and i + 1 < n:
            code = text[i + 1]
            if code in _FOLDER_UNESCAPES:
                out.append(_FOLDER_UNESCAPES[code])
            elif code == "-" and i + 2 == n:
                out.append(".")
            else:
                out.append("\0")
            i += 2
            continue
        unknown = (not is_folder and ch in _FOLDER_RESERVED
                   and ch not in _FOLDER_ESCAPES)
        out.append("\0" if unknown else ch)
        i += 1
    return "".join(out).lower()


def _result_folder(gsz, analysis_name):
    """The folder in the .gsz that holds an analysis's results, or None if it has none.

    Every reader of an analysis's results goes through this -- its trial surfaces, its
    saved model, its mesh and its SEEP/W field. Taking the analysis name as the folder
    name found nothing for an analysis named "SLOPE/W Analysis", whose folder is
    "SLOPE&3W Analysis" (see ``_FOLDER_ESCAPES``), so six of SLOPE/W's verification
    files imported no surface at all. The name is tried as it is, then against every
    escaped folder name (``_folder_key``); that match must be unique, or no folder is
    returned rather than another analysis's.
    """
    folders = {}
    for n in gsz["zip"].namelist():
        if "/" in n:
            f = n.split("/", 1)[0]
            folders.setdefault(f.lower(), f)
    name = analysis_name or ""
    if name.lower() in folders:
        return folders[name.lower()]
    key = _folder_key(name, is_folder=False)
    hits = [f for f in folders.values()
            if "&" in f and _folder_key(f, is_folder=True) == key]
    return hits[0] if len(hits) == 1 else None


# --------------------------------------------------------------------------------------
# SEEP/W: the seepage model itself, which XSLOPE solves.
#
# A SEEP/W analysis is a finite element groundwater problem: hydraulic boundary
# conditions hung on the geometry's points, lines and regions, a conductivity and a
# water-content function per material, and, for a transient run, time functions and
# a time schedule. XSLOPE's seepage model holds the same problem: head and flux
# polylines and one exit face on the seep bc sheet, k1, k2, alpha, an unsaturated
# law, Ss and Sy on the mat sheet, and time series on the tseep sheet. GeoStudio
# keeps time in seconds and conductivity in length per second, so the model's Time
# unit is 'sec' and nothing is converted.
# --------------------------------------------------------------------------------------

#: The Time unit of an imported SEEP/W model: GeoStudio stores every time in seconds
#: and every conductivity in length per second, whatever its display units.
SEEPW_TIME_UNIT = "sec"

#: The tseep sheet's named series run across columns C to H; column I holds the
#: controls' labels and column J their values: six at most.
_TSEEP_MAX_SERIES = 6

_HYD_EXPR = re.compile(r"^\s*(\w+)\s*\((.*)\)\s*$", re.S)


def _hyd_expr(expr):
    """A GeoStudio boundary expression split into its kind and parameters:
    ``HydHeadvsTime(Variability=Constant,Value=8,Review=false)`` gives
    ``('HydHeadvsTime', {'Variability': 'Constant', 'Value': '8', 'Review': 'false'})``."""
    m = _HYD_EXPR.match(expr or "")
    if not m:
        return (expr or "").strip(), {}
    params = {}
    for part in m.group(2).split(","):
        if "=" in part:
            k, v = part.split("=", 1)
            params[k.strip()] = v.strip()
    return m.group(1), params


def seepw_source(gsz, analysis):
    """The SEEP/W analysis whose seepage model an import of ``analysis`` brings
    across, or None.

    That is the analysis itself when it is a SEEP/W analysis, and, for a stability
    analysis whose water option is Parent, the SEEP/W analysis it takes its pore
    pressure from: up its chain of parents, through any stability analysis that
    takes its water from its own parent in turn."""
    by_id = {a["id"]: a for a in gsz["analyses"]}
    a, seen = analysis, set()
    while a is not None and a["id"] not in seen:
        seen.add(a["id"])
        if (a.get("kind") or "") == "SEEP/W":
            return a
        if (gsz["water"].get(a["id"], {}).get("option") or "") != "Parent":
            return None
        a = by_id.get(a.get("parent"))
    return None


def _floating_polygons(geom):
    """The floating regions of a geometry as polygons: ``{region ID: Polygon}``. A
    floating circular opening is two points, its center and a point on the circle,
    and becomes a 72-sided polygon on that circle."""
    pts = geom.get("points") or {}
    out = {}
    for rid, kind in (geom.get("floating") or {}).items():
        ring = geom["regions"].get(rid) or []
        if not all(i in pts for i in ring):
            continue
        if "circular" in kind.lower() and len(ring) == 2:
            out[rid] = Polygon(_circle_ring(pts[ring[0]], pts[ring[1]])[:-1])
        elif len(ring) >= 3:
            out[rid] = Polygon([pts[i] for i in ring])
    return out


def _circle_ring(center, on, n=72):
    """A closed ring of ``n`` sides on the circle about ``center`` through ``on``,
    starting at ``on``."""
    (cx, cy), (px, py) = center, on
    r = math.hypot(px - cx, py - cy)
    a0 = math.atan2(py - cy, px - cx)
    ring = [(cx + r * math.cos(a0 + 2 * math.pi * k / n),
             cy + r * math.sin(a0 + 2 * math.pi * k / n)) for k in range(n)]
    return ring + [ring[0]]


def _seepw_geometry(gsz, geom, gid):
    """``(shape, coords)`` of the geometry item a boundary hangs on ('Points-6',
    'Lines-8', 'Regions-4'): a point, a two-point line, or a region's closed ring.
    ``coords`` is None for an item the section does not hold (a 3D face)."""
    kind, _, num = (gid or "").partition("-")
    try:
        num = int(num)
    except ValueError:
        return kind, None
    pts = geom["points"]
    if kind == "Points":
        return "point", ([pts[num]] if num in pts else None)
    if kind == "Lines":
        ln = (geom.get("lines") or gsz.get("lines") or {}).get(num)
        if ln and ln[0] in pts and ln[1] in pts:
            # A line from a circular opening's center to its circle stands for the
            # opening's edge, which is where SEEP/W applies the boundary.
            for rid, kd in (geom.get("floating") or {}).items():
                ring = geom["regions"].get(rid) or []
                if "circular" in kd.lower() and sorted(ring) == sorted(ln):
                    return "opening", _circle_ring(pts[ring[0]], pts[ring[1]])
            return "line", [pts[ln[0]], pts[ln[1]]]
        return "line", None
    if kind == "Regions":
        ring = geom["regions"].get(num)
        if ring and all(i in pts for i in ring):
            coords = [pts[i] for i in ring]
            return "region", coords + [coords[0]]
        return "region", None
    return kind, None


def _seepw_where(shape, coords, gid):
    """Where a boundary is, in words a reader can find on the GeoStudio model."""
    if not coords:
        return gid
    if shape == "point":
        return f"the point ({coords[0][0]:.4g}, {coords[0][1]:.4g})"
    if shape == "line":
        (x1, y1), (x2, y2) = coords
        return f"the line ({x1:.4g}, {y1:.4g}) to ({x2:.4g}, {y2:.4g})"
    if shape == "opening":
        xs, ys = [x for x, _ in coords[:-1]], [y for _, y in coords[:-1]]
        return (f"the edge of the circular opening at "
                f"({sum(xs) / len(xs):.4g}, {sum(ys) / len(ys):.4g})")
    return f"region {gid.partition('-')[2]}"


def _seepw_series(fn, offset=0.0):
    """A SEEP/W boundary function as ``(anchors, approximate)``: the (time, value)
    anchors the tseep sheet holds, which XSLOPE reads straight between, and whether
    that departs from SEEP/W's own curve.

    A Step function holds each point's value up to the next point (SEEP/W, chapter 7
    of its manual), which the sheet states with each time listed twice: the value
    before the step, then the value from it on. A Spline through two points is the
    straight line between them; through more it is SEEP/W's smoothed curve, which
    the straight pieces between its points approximate. ``offset`` is added to
    every value (a pressure head held at one elevation is a total head)."""
    pts = sorted(fn.get("points") or [], key=lambda p: p[0])
    if not pts:
        return None, False
    form = (fn.get("function") or "").split("(")[0].strip()
    if form == "Step":
        anchors = []
        for i, (t, v) in enumerate(pts):
            if i:
                anchors.append((t, pts[i - 1][1] + offset))
            anchors.append((t, v + offset))
        return anchors, False
    return [(t, v + offset) for t, v in pts], len(pts) > 2


def _seepw_condition(gsz, expr, shape, coords, tol):
    """One SEEP/W hydraulic boundary as XSLOPE states it, a dict with ``type``:

    ``head``   ``value`` (a number, or ``{'anchors', 'fn'}`` for a time function) and
               ``kind`` ('head', or 'reservoir' where SEEP/W reviews the nodes above
               the water as a potential seepage face);
    ``flux``   a unit flux (per unit length of boundary, positive in), ``value`` as
               for a head, and ``review`` where SEEP/W also lets the water out where
               it would pond;
    ``exit``   a potential seepage face (a zero total flux, reviewed);
    ``none``   no-flow, which is what the boundary is without a condition;
    ``skip``   not stated: ``why`` says what it is, and ``sloping`` marks a pressure
               head on a sloping line or a region, whose total head varies along it.

    Every one also carries ``approx`` (a function XSLOPE reads straight between its
    points where SEEP/W draws a spline)."""
    kind, prm = _hyd_expr(expr)
    var = (prm.get("Variability") or "Constant").strip()
    review = (prm.get("Review") or "").strip().lower() == "true"
    out = {"approx": None}

    def value(fn_key, offset=0.0):
        if var == "Constant":
            try:
                return float(prm.get("Value")) + offset, None
            except (TypeError, ValueError):
                return None, "has no value"
        if var == "Function":
            try:
                fid = int(prm.get(fn_key) or 0)
            except ValueError:
                fid = 0
            fn = (gsz.get("boundfns") or {}).get(fid)
            if fn is None:
                return None, "names a boundary function the file does not hold"
            anchors, approx = _seepw_series(fn, offset)
            if anchors is None:
                return None, f"follows the function '{fn.get('name')}', which has no points"
            if approx:
                out["approx"] = fn
            return {"anchors": anchors, "fn": fid, "name": fn.get("name") or f"fn {fid}"}, None
        return None, f"varies by '{var}'"

    ys = [y for _x, y in coords]
    level = shape == "point" or (shape == "line" and max(ys) - min(ys) <= tol)
    if kind == "HydHeadvsTime":
        v, why = value("HydHeadvsTimeFnNum")
        if v is None:
            return dict(out, type="skip", why=f"a total head that {why}")
        high = max(ys) > (v if isinstance(v, float) else
                          max(a[1] for a in v["anchors"])) + tol
        res = review and (not isinstance(v, float) or high)
        return dict(out, type="head", value=v, kind="reservoir" if res else "head")
    if kind == "HydPressureHead":
        if not level:
            what = ("a region" if shape == "region" else
                    "the edge of an opening" if shape == "opening" else
                    "a vertical line" if shape == "line" and
                    abs(coords[0][0] - coords[1][0]) <= tol else "a sloping line")
            return dict(out, type="skip", sloping=True,
                        why=f"a pressure head held on {what}, so its total head "
                            f"changes with elevation along it")
        v, why = value("HydPressureHeadFnNum", offset=ys[0])
        if v is None:
            return dict(out, type="skip", why=f"a pressure head that {why}")
        return dict(out, type="head", value=v, kind="reservoir" if review else "head")
    if kind == "HydTotalFlux":
        try:
            q = float(prm.get("Value")) if var == "Constant" else None
        except (TypeError, ValueError):
            q = None
        if q == 0.0 and review:
            return dict(out, type="exit")
        if q == 0.0:
            return dict(out, type="none")
        return dict(out, type="skip",
                    why=(f"a total flux (a flow rate at the nodes) of "
                         f"{prm.get('Value')}" if q is not None else
                         f"a total flux that varies by '{var}'"))
    if kind == "HydUnitFlux":
        if shape != "line":
            return dict(out, type="skip",
                        why=f"a unit flux on a {shape}, where XSLOPE's flux boundary "
                            f"is a line")
        v, why = value("HydUnitFluxFnNum")
        if v is None:
            return dict(out, type="skip", why=f"a unit flux that {why}")
        return dict(out, type="flux", value=v, review=review)
    words = {"HydUnitGradient": "a unit-gradient (free drainage) boundary",
             "HydHeadvsVolume": "a head that follows the volume of water stored",
             "LandClimateInteraction": "a land-climate boundary (rainfall, "
                                       "evaporation and transpiration from weather)"}
    return dict(out, type="skip", why=words.get(kind, f"a '{kind}' boundary"))


def _value_at_zero(v):
    """A head or flux at t = 0: the number, or a series read where XSLOPE's starting
    steady solve reads it (the value before a step at t = 0)."""
    if isinstance(v, float):
        return v
    a = v["anchors"]
    return float(np.interp(0.0, [t for t, _ in a], [x for _, x in a]))


def _seepw_after_parent(before, after):
    """A head or flux that is ``before`` (the parent's steady value) until t = 0 and
    follows ``after`` from then on, as tseep anchors with a step at t = 0."""
    if isinstance(after, float):
        rest = [(0.0, after)]
    else:
        a = after["anchors"]
        rest = [(0.0, _value_at_zero(after))] + [(t, x) for t, x in a if t > 0.0]
    return {"anchors": [(0.0, before)] + rest, "fn": None, "name": None}


def _seepw_shift(v, start):
    """A head or flux on the clock of a chain of transient analyses, counted instead
    from ``start``, where this analysis begins: XSLOPE's run starts at t = 0. A
    series is cut at ``start`` (its value there, read straight between its points,
    begins it), and a number is left as it is."""
    if isinstance(v, float) or not start:
        return v
    a = v["anchors"]
    before = [(t, x) for t, x in a if t < start]
    after = [(t - start, x) for t, x in a if t >= start]
    if not after:
        head = [(0.0, a[-1][1])]
    elif after[0][0] > 0.0:
        head = [(0.0, float(np.interp(start, [before[-1][0], after[0][0] + start],
                                      [before[-1][1], after[0][1]])))
                if before else (0.0, after[0][1])]
    else:
        head = []
    return dict(v, anchors=head + after)


def _seepw_covers(cover, coords, tol):
    """Whether every point of ``coords`` lies on the polyline (or point) ``cover``."""
    if not cover:
        return False
    geom = Point(cover[0]) if len(cover) == 1 else LineString(cover)
    return all(geom.distance(Point(c)) <= tol for c in coords)


def _loglog_table(psi, kr, per=20):
    """A (suction, kr) table filled in between its points along straight lines in
    log suction and log kr. GeoStudio splines a conductivity function in log-log
    space (``LogInput=true,LogOutput=true`` on the function), so a table of a few
    points falls between them as a power law, not linearly in suction; the fill gives
    the fit that shape. Points at zero suction are kept as they are."""
    P, K = [], []
    for (p0, k0), (p1, k1) in zip(zip(psi, kr), list(zip(psi, kr))[1:]):
        P.append(p0)
        K.append(k0)
        if p0 > 0 and p1 > p0 and k0 > 0 and k1 > 0:
            for f in np.linspace(0.0, 1.0, per + 1)[1:-1]:
                P.append(10 ** (math.log10(p0) + f * (math.log10(p1) - math.log10(p0))))
                K.append(10 ** (math.log10(k0) + f * (math.log10(k1) - math.log10(k0))))
    P.append(psi[-1])
    K.append(kr[-1])
    return P, K


def _seepw_hydraulics(src, gsz, gamma_w, height, prog="SEEP/W"):
    """One material's seepage properties from its SEEP/W hydraulics:
    ``(fields, how, notes)``, or None for a material with none (an interface
    material, say).

    A saturated-only material is a conductivity and a compressibility. A
    saturated-unsaturated one names a conductivity function, (suction, k) points,
    whose first point (the smallest suction) is the saturated conductivity and
    which is read between its points in log-log space, as GeoStudio splines it,
    and fitted to one of XSLOPE's unsaturated laws
    (:func:`xslope.seep_import.fit_kr_table`) up to the model's height, the largest
    suction head a steady field in it reaches; and a water-content function, whose
    Beta is the compressibility m_v (Ss = gamma_w x m_v) and whose fall from
    saturated to residual water content is the specific yield Sy. ``notes`` are
    ``(text, affects_field)`` pairs."""
    from .seep_import import fit_kr_table
    h = src.get("hydraulic") or {}
    model = (src.get("seep_model") or "").strip()
    if not h and not model:
        return None

    def num(key, default=None):
        try:
            return float(h[key]) if h.get(key) not in (None, "") else default
        except ValueError:
            return default

    notes = []
    ratio = num("KYXRatio", 1.0)
    dip = num("DipAngle", 0.0)
    # GeoStudio states anisotropy as a dip and a dip direction: 90, the default, dips
    # toward +x, so the major axis turns clockwise from x (a negative angle in
    # XSLOPE's counterclockwise alpha); 270 dips toward -x, a positive angle.
    ddir = num("DipDirection", 90.0)
    alpha = -dip * math.sin(math.radians(ddir)) if dip else 0.0
    fields = {"alpha": alpha}
    vwc = (gsz.get("vwcfns") or {}).get(int(h["VolWCFnNum"])) if h.get("VolWCFnNum") \
        else None
    beta = num("Beta")
    if vwc is not None:
        m = re.search(r"Beta=([-+0-9.eE]+)", vwc.get("function") or "")
        if m:
            beta = float(m.group(1))
    fields["Ss"] = gamma_w * beta if beta and beta > 0 else None

    if model == "SatOnly" or (not model and h.get("KSat")):
        ks = num("KSat")
        if not ks or ks <= 0:
            notes.append((f"material '{src['name']}' has no saturated conductivity in "
                          f"{prog}, so it has none here. Set k1 before running the "
                          f"seepage", True))
            ks = None
        fields.update(k1=ks, k2=(ks * ratio if ks else None), unsat=None, Sy=None)
        how = "saturated only"
        return fields, how, notes

    kfn = (gsz.get("kfns") or {}).get(int(h["KFnNum"])) if h.get("KFnNum") else None
    pts = sorted(p for p in (kfn or {}).get("points") or [] if p[1] > 0)
    if not pts:
        what = ("names no conductivity function" if kfn is None else
                f"has a conductivity function '{kfn.get('name')}' with no points "
                f"(an add-in or closed-form function this import does not read)")
        notes.append((f"material '{src['name']}' {what}, so it has no conductivity "
                      f"here. Set k1 and its unsaturated law before running the "
                      f"seepage", True))
        fields.update(k1=None, k2=None)
        return fields, "no conductivity", notes
    ks = pts[0][1]
    psi = [x / gamma_w for x, _k in pts]
    kr = [k / ks for _x, k in pts]
    if "LogInput=false" not in ((kfn or {}).get("function") or ""):
        psi, kr = _loglog_table(psi, kr)
    top = psi[-1] if not height else min(psi[-1], height)
    fit = fit_kr_table(psi, kr, psi_max=top if top > 0 else None)
    fields.update(k1=ks, k2=ks * ratio, unsat=fit["unsat"], vg_a=fit["vg_a"],
                  vg_n=fit["vg_n"], kr0=fit["kr0"], h0=fit["h0"])
    law = {"vg": "van Genuchten", "gard": "Gardner", "lf": "linear front"}[fit["unsat"]]
    params = (f"kr0 = {fit['kr0']:.3g}, h0 = {fit['h0']:.3g}" if fit["unsat"] == "lf"
              else f"a = {fit['vg_a']:.4g}, n = {fit['vg_n']:.4g}")
    how = (f"k = {ks:.4g}; its conductivity function '{kfn.get('name') or 'K'}', fitted "
           f"as {law} ({params}) to {fit['rms']:.2f} decades rms over suction heads up "
           f"to {fit['psi_max']:.3g}")

    # Specific yield: saturated less residual water content.
    sy, band = None, None
    if vwc is not None:
        f = vwc.get("function") or ""
        sat = re.search(r"SatWC=([-+0-9.eE]+)", f)
        res = re.search(r"ResWC=([-+0-9.eE]+)", f)
        wpts = sorted(vwc.get("points") or [])
        if wpts:
            ws = [w for _x, w in wpts]
            theta_s = wpts[0][1]
            # The residual the conductivity function was estimated with, where it was
            # estimated from this water-content function; else the table's lowest.
            est = (kfn or {}).get("estimate") or ""
            r_est = re.search(r"ResWC=([-+0-9.eE]+)", est)
            v_est = re.search(r"VolWCFnNum=(\d+)", est)
            theta_r = (float(r_est.group(1))
                       if r_est and v_est and int(v_est.group(1)) == int(h["VolWCFnNum"])
                       else min(ws))
            sy = theta_s - theta_r
            low = min(ws)
            band = next(x for x, w in wpts if w == low) / gamma_w
        elif sat:
            sy = float(sat.group(1)) - (float(res.group(1)) if res else 0.0)
    fields["Sy"] = sy if sy and sy > 0 else None
    if fit["unsat"] == "gard":
        if band and band > 0:
            fields["h0"] = -band
            how += f"; its drainage band h0 = {-band:.3g}, where its water content stops falling"
        else:
            from .rs2 import _gardner_band, _GARDNER_BAND_KR
            b = _gardner_band(fields.get("vg_a"), fields.get("vg_n"))
            if b:
                fields["h0"] = -b
                how += (f"; its drainage band h0 = {-b:.3g}, a STAND-IN: the suction "
                        f"where the curve falls to kr = {_GARDNER_BAND_KR:g}")
    return fields, how, notes


def _seepw_half_drained(src, gsz, gamma_w, fields):
    """The suction heads at which a material has given up half its specific yield,
    ``(XSLOPE's, SEEP/W's)``, or None. XSLOPE's storage above the water table
    follows the unsaturated law fitted to the conductivity function (van Genuchten's
    retention curve, or a uniform band over h0) and takes only Sy from SEEP/W's
    water-content function; SEEP/W's follows that function itself, a table read
    between its points in log suction or a closed-form van Genuchten curve."""
    h = src.get("hydraulic") or {}
    sy = fields.get("Sy")
    if not h.get("VolWCFnNum") or not sy:
        return None
    vwc = (gsz.get("vwcfns") or {}).get(int(h["VolWCFnNum"]))
    if vwc is None:
        return None
    seep = None
    wpts = sorted(vwc.get("points") or [])
    if wpts:
        half = wpts[0][1] - 0.5 * sy
        for (x0, w0), (x1, w1) in zip(wpts, wpts[1:]):
            if w0 > w1 and w0 >= half >= w1:
                f = (w0 - half) / (w0 - w1)
                x = (10 ** (math.log10(x0) + f * (math.log10(x1) - math.log10(x0)))
                     if x0 > 0 and x1 > 0 else x0 + f * (x1 - x0))
                seep = x / gamma_w
                break
    else:
        fn = vwc.get("function") or ""
        a = re.search(r"\bA=([-+0-9.eE]+)", fn)
        n = re.search(r"\bN=([-+0-9.eE]+)", fn)
        if fn.startswith("Van_Genuchten") and a and n and float(n.group(1)) > 1:
            nn = float(n.group(1))
            m = 1.0 - 1.0 / nn
            seep = float(a.group(1)) * (2 ** (1 / m) - 1) ** (1 / nn) / gamma_w
    if fields.get("unsat") == "vg" and fields.get("vg_a") and (fields.get("vg_n") or 0) > 1:
        nn = fields["vg_n"]
        m = 1.0 - 1.0 / nn
        ours = (2 ** (1 / m) - 1) ** (1 / nn) / fields["vg_a"]
    elif fields.get("unsat") in ("gard", "lf") and fields.get("h0"):
        ours = 0.5 * abs(fields["h0"])
    else:
        return None
    return (ours, seep) if seep else None


def _seepw_prims(gsz, analysis, geom, tol):
    """Every hydraulic boundary of a SEEP/W analysis, each as
    :func:`_seepw_condition` states it, with ``gid``, ``shape``, ``coords``,
    ``name`` (the boundary's name in GeoStudio) and ``where``."""
    out = []
    for gid, entry in gsz["hyd_bcs"].get(analysis["id"], []):
        bc = (gsz.get("bcs") or {}).get(entry)
        shape, coords = _seepw_geometry(gsz, geom, gid)
        where = _seepw_where(shape, coords, gid)
        name = (bc or {}).get("name") or f"boundary {entry}"
        base = {"gid": gid, "shape": shape, "coords": coords, "name": name,
                "where": where}
        if bc is None:
            out.append(dict(base, type="skip", approx=None,
                            why="a boundary the file does not define"))
            continue
        if coords is None:
            out.append(dict(base, type="skip", approx=None,
                            why=f"a boundary on a {shape} item, which a section has not"))
            continue
        out.append(dict(base, **_seepw_condition(gsz, bc["expr"], shape, coords, tol)))
    return out


def _seepw_same(p, c):
    return (p["type"] == c["type"] and p.get("kind") == c.get("kind")
            and p.get("value") == c.get("value"))


def seepw_model(gsz, seep_analysis, geom, assign, mat_index, materials,
                domain_polygon, gamma_water, stability_time=None):
    """XSLOPE's seepage model from a SEEP/W analysis.

    ``assign`` is the importing analysis's region -> GeoStudio material map and
    ``mat_index`` its GeoStudio material -> XSLOPE material index; each XSLOPE
    material takes the hydraulics of the material SEEP/W puts on the same region.
    ``materials`` is changed in place. ``stability_time`` is the instant a stability
    analysis reads from a transient run (None: the end of it).

    Returns ``{'seepage_bc', 'tseep', 'time_unit', 'notes', 'sloping', 'summary',
    'transient'}``: ``notes`` are ``(text, affects_field)`` pairs, the second True
    where XSLOPE's solved field departs from SEEP/W's because of it; ``sloping``
    lists the pressure heads on sloping lines that were not imported; ``summary``
    is the one-line account of what came across."""
    from .seep_import import boundary_tolerance, series_table
    notes = []
    tol = boundary_tolerance(domain_polygon)
    transient = (seep_analysis.get("method") or "") == "Transient"
    name = seep_analysis["name"]
    x0, y0, x1, y1 = domain_polygon.bounds
    height = (y1 - y0) if y1 > y0 else None

    # --- the boundary conditions ------------------------------------------------
    prims = _seepw_prims(gsz, seep_analysis, geom, tol)
    # A transient analysis that carries on from another starts at <Start> on the
    # chain's clock, which its saved times and its boundary functions are read on.
    start = (seep_analysis.get("start") or 0.0) if transient else 0.0
    if start:
        for c in prims:
            if isinstance(c.get("value"), dict):
                c["value"] = _seepw_shift(c["value"], start)
    by_id = {a["id"]: a for a in gsz["analyses"]}
    parent = by_id.get(seep_analysis.get("parent")) if transient else None
    initial = (gsz["water"].get(seep_analysis["id"], {}).get("initial") or "")
    ic_words = []           # how SEEP/W's starting state departs from XSLOPE's
    if transient and parent is not None and initial in ("Parent", ""):
        if (parent.get("kind") or "") != "SEEP/W" or \
                (parent.get("method") or "") != "SteadyState":
            ic_words.append(
                f"SEEP/W starts this transient analysis from the end of its parent "
                f"'{parent['name']}' ({parent.get('method') or parent.get('kind')}), "
                f"which XSLOPE cannot start from")
            parent = None
    elif transient:
        parent = None
    if parent is not None:
        p_prims = [p for p in _seepw_prims(gsz, parent, geom, tol)
                   if p["type"] in ("head", "flux", "exit")]
        # The parent's water table where it is one level (every head the same level
        # at t = 0, where a steady analysis reads a head that follows a function; no
        # flux; no seepage face below it): its steady field is that hydrostatic one,
        # unsaturated above the level.
        p_heads = [_value_at_zero(p["value"]) for p in p_prims if p["type"] == "head"]
        parent_level = (p_heads[0] if p_heads and max(p_heads) - min(p_heads) <= tol
                        else None)
        if parent_level is not None and any(
                p["type"] == "flux" or (p["type"] == "exit" and min(
                    y for _x, y in p["coords"]) < parent_level - tol) for p in p_prims):
            parent_level = None
        p_skips = [p for p in _seepw_prims(gsz, parent, geom, tol) if p["type"] == "skip"]
        for p in p_skips:
            ic_words.append(f"the parent's '{p['name']}' on {p['where']} is not in "
                            f"XSLOPE's starting state (it is {p['why']})")
        used = set()
        for c in prims:
            if c["type"] not in ("head", "flux", "exit", "none"):
                continue
            p = next((q for q in p_prims if q["gid"] == c["gid"]), None)
            if p is None:
                # A condition on an item the parent does not use (a point at the
                # foot of a line, say) reads the parent's condition on the line or
                # point that holds it.
                fam = "flux" if c["type"] == "flux" else "head"
                p = next((q for q in p_prims if q["type"] == fam
                          and _seepw_covers(q["coords"], c["coords"], tol)), None)
            if p is not None:
                used.add(id(p))
            if c["type"] == "none":
                if p is not None and p["type"] != "flux":
                    ic_words.append(f"'{p['name']}' on {p['where']} holds the parent's "
                                    f"starting state, and this analysis takes it away")
                elif p is not None:
                    c.update(type="flux", value=_seepw_after_parent(
                        _value_at_zero(p["value"]), 0.0), review=False)
                continue
            if p is not None and _seepw_same(p, c):
                continue
            if c["type"] == "head" and p is not None and p["type"] == "head":
                if not (isinstance(c["value"], float)
                        and _value_at_zero(p["value"]) == c["value"]):
                    c["value"] = _seepw_after_parent(_value_at_zero(p["value"]),
                                                     c["value"])
            elif c["type"] == "exit" and p is not None and p["type"] == "head":
                # The water held on this line until t = 0 leaves it: a reservoir that
                # drops to the line's foot, whose nodes become a seepage face as the
                # water uncovers them -- SEEP/W's seepage face from t = 0 on.
                foot = min(y for _x, y in c["coords"])
                c.update(type="head", kind="reservoir",
                         value=_seepw_after_parent(_value_at_zero(p["value"]), foot))
            elif c["type"] == "flux" and p is not None and p["type"] != "flux":
                # The parent holds a head or a seepage face on this line, and this
                # analysis a flux from t = 0: one XSLOPE boundary is one or the other,
                # so the flux holds from the start and the start is not the parent's.
                ic_words.append(
                    f"'{c['name']}' on {c['where']} is a flux from t = 0, where the "
                    f"parent's '{p['name']}' holds "
                    + ("a head" if p["type"] == "head" else "a seepage face")
                    + " until then, which one XSLOPE boundary cannot state")
            elif c["type"] == "flux":
                before = _value_at_zero(p["value"]) if p is not None else 0.0
                if before != _value_at_zero(c["value"]) or not isinstance(c["value"], float):
                    c["value"] = _seepw_after_parent(before, c["value"])
            elif p is None and c["type"] in ("head", "exit"):
                # A head or seepage face the parent does not have: before t = 0 the
                # line was no-flow. Where the parent's water table is one level, the
                # steady solve at t = 0 is still that hydrostatic field when the line
                # holds that level at t = 0, or when it lies above the water table and
                # is no-flow until t = 0: a seepage face (no-flow while the ground is
                # unsaturated), or a head held as a reservoir below the line until
                # t = 0, which is the same head from then on if the water never falls
                # below the line's top. Otherwise said.
                foot = min(y for _x, y in c["coords"])
                top = max(y for _x, y in c["coords"])
                after = c.get("value")
                lows = ([after] if isinstance(after, float) else
                        [v for _t, v in (after or {}).get("anchors", [])])
                exact = False
                if parent_level is not None and c["type"] == "head" and \
                        abs(_value_at_zero(after) - parent_level) <= tol:
                    exact = True
                elif parent_level is not None and foot >= parent_level - tol:
                    if c["type"] == "exit":
                        exact = True
                    elif c.get("kind") != "reservoir" and lows and \
                            min(lows) >= top - tol:
                        c.update(kind="reservoir", value=_seepw_after_parent(
                            foot - max(10 * tol, 1e-3 * (height or 1.0)), after))
                        exact = True
                if not exact:
                    ic_words.append(f"'{c['name']}' on {c['where']} starts at t = 0, and "
                                    f"the parent '{parent['name']}' has no condition there")
            else:
                ic_words.append(f"'{c['name']}' on {c['where']} changes at t = 0 from the "
                                f"parent's {p['type']} condition in a way one XSLOPE "
                                f"boundary cannot state")
        for p in p_prims:
            if id(p) in used:
                continue
            if p["type"] == "flux":
                prims.append(dict(p, value=_seepw_after_parent(
                    _value_at_zero(p["value"]), 0.0), review=False))
            else:
                ic_words.append(f"the parent's '{p['name']}' on {p['where']} ends at t = 0, "
                                f"and XSLOPE's starting state does not have it")

    # A starting water table XSLOPE's starting state can be: a level one, at the head
    # every head boundary holds at t = 0, above no seepage face. With each flux held at
    # zero until t = 0, the steady solve at t = 0 is then that hydrostatic field.
    water_table = None
    if transient and parent is None and initial == "InitialPiezoSurface":
        water_table = _seepw_water_table_start(gsz, seep_analysis, prims, tol)
        if water_table is not None:
            for c in prims:
                if c["type"] == "flux" and _value_at_zero(c["value"]) != 0.0:
                    c["value"] = _seepw_after_parent(0.0, c["value"])

    # Heads, fluxes and the seepage-face pieces.
    heads, fluxes, exits = [], [], []
    series, approx, sloping = {}, {}, []
    skipped = []
    names_by_anchors = {}

    def bind(v, label):
        if isinstance(v, float):
            return v
        key = tuple(v["anchors"])
        if key in names_by_anchors:
            return names_by_anchors[key]
        base = v["name"] or label
        nm, k = base, 2
        while nm in series:
            nm, k = f"{base} ({k})", k + 1
        series[nm] = list(v["anchors"])
        names_by_anchors[key] = nm
        return nm

    for c in prims:
        if c.get("approx") is not None:
            approx[c["approx"].get("name") or "function"] = len(c["approx"]["points"])
        if c["type"] == "skip":
            if c.get("sloping"):
                sloping.append(c)
            else:
                skipped.append(c)
            continue
        if c["type"] == "head":
            heads.append({"head": bind(c["value"], c["name"]), "coords": c["coords"],
                          "kind": c["kind"], "_src": c})
        elif c["type"] == "flux":
            if len(c["coords"]) >= 2:
                fluxes.append({"flux": bind(c["value"], c["name"]),
                               "coords": c["coords"], "_src": c})
            if c.get("review"):
                exits.append(c)
        elif c["type"] == "exit":
            exits.append(c)

    # The exit face: the seepage-face lines merged end to end, joined across a
    # stretch every node of which a constant head holds (a head wins over the exit
    # face at a shared node, so that changes nothing), every piece kept.
    exit_pieces = _seepw_exit_face(exits, heads, domain_polygon, tol)
    exit_coords = [pt for piece in exit_pieces for pt in piece]

    # The series, at most six on the tseep sheet.
    dropped_series = []
    if len(series) > _TSEEP_MAX_SERIES:
        keep = list(series)[:_TSEEP_MAX_SERIES]
        dropped_series = list(series)[_TSEEP_MAX_SERIES:]
        heads = [h for h in heads if not isinstance(h["head"], str) or h["head"] in keep]
        fluxes = [f for f in fluxes if not isinstance(f["flux"], str) or f["flux"] in keep]
        series = {k: series[k] for k in keep}

    for h in heads + fluxes:
        h.pop("_src", None)
    # SEEP/W states a condition line by line (often edge by edge): same-value lines
    # that meet end to end become one, the same condition in one seep bc table.
    from .seep_import import join_boundaries
    heads = join_boundaries(heads, "head", tol)
    fluxes = join_boundaries(fluxes, "flux", tol)
    from .seep import exit_face_value
    seepage_bc = {"specified_heads": heads, "specified_fluxes": fluxes,
                  "exit_face": exit_face_value(exit_pieces)}

    # --- materials ------------------------------------------------------------------
    seep_assign = gsz["contexts"].get(seep_analysis["id"], {})
    unconfined = bool(exit_coords) or any(h["kind"] == "reservoir" for h in heads)
    by_mat = {}
    for region, mid in assign.items():
        sm = seep_assign.get(region)
        if sm is None or mid not in mat_index:
            continue
        by_mat.setdefault(mat_index[mid], []).append(sm)
    # A thin zone standing for an interface takes the interface material's seepage
    # properties; one standing for a barrier, or for an interface with no seepage
    # model, those of the soil it lies in with a near-zero conductivity, set below.
    thin = {i: m["_thin"] for i, m in enumerate(materials) if m.get("_thin")}
    for i, th in thin.items():
        if th["src"] is not None:
            by_mat[i] = [th["src"]]
    curves, held, shapes = [], [], []
    for i, mat in enumerate(materials):
        if i in thin and thin[i]["src"] is None:
            continue
        sms = by_mat.get(i) or []
        if not sms:
            notes.append((f"material '{mat['name']}' lies on no region of SEEP/W's "
                          f"analysis '{name}', so it has no seepage properties. Set "
                          f"them before running the seepage", True))
            continue
        if len(set(sms)) > 1:
            names = ", ".join(f"'{gsz['materials'][m]['name']}'" for m in sorted(set(sms))
                              if m in gsz["materials"])
            notes.append((f"material '{mat['name']}' covers regions SEEP/W gives "
                          f"different seepage materials ({names}); XSLOPE gives a "
                          f"material one set of seepage properties, and it took the "
                          f"first", True))
        src = gsz["materials"].get(sms[0])
        got = _seepw_hydraulics(src, gsz, gamma_water, height) if src else None
        if got is None:
            notes.append((f"material '{mat['name']}' has no seepage properties in "
                          f"SEEP/W's analysis '{name}'. Set them before running the "
                          f"seepage", True))
            continue
        fields, how, mnotes = got
        if fields.get("unsat") is None:
            fields.pop("unsat", None)
            if unconfined and height:
                # Saturated only: k is k_sat at every suction, and the only storage
                # is the soil's compressibility. XSLOPE needs an unsaturated law on
                # every material once water can leave through a seepage face, and
                # its linear front with kr0 = 1 is k_sat throughout; over a band the
                # model's height, with Sy = Ss x that height, its storage above the
                # water table is Ss too.
                fields.update(unsat="lf", kr0=1.0, h0=-height,
                              Sy=(fields["Ss"] * height if fields.get("Ss") else None))
                held.append(f"'{mat['name']}'")
            else:
                held.append(f"'{mat['name']}'")
        else:
            curves.append(f"'{mat['name']}' ({how})")
            halves = _seepw_half_drained(src, gsz, gamma_water, fields) if transient \
                else None
            if halves:
                shapes.append((mat["name"], *halves))
        mat.update({k: v for k, v in fields.items()})
        notes.extend(mnotes)
        if transient and not fields.get("Ss"):
            notes.append((f"material '{mat['name']}' has no compressibility (m_v) in "
                          f"SEEP/W, so it has no specific storage Ss here, and a "
                          f"transient run needs one. Set Ss before running the "
                          f"seepage", True))

    ks = [k for i, m in enumerate(materials) if i not in thin
          for k in (m.get("k1"), m.get("k2")) if k is not None and k > 0]
    for i, th in thin.items():
        mat = materials[i]
        if th["src"] is None:
            base = materials[th["base"]]
            mat.update({k: base.get(k) for k in _HYD_KEYS})
            k_null = THIN_ZONE_K_FRAC * min(ks) if ks else None
            mat.update(k1=k_null, k2=k_null)
        mat.pop("_thin", None)

    # --- the time schedule ---------------------------------------------------------
    tseep = None
    if transient:
        times, cols = series_table(series)
        duration = seep_analysis.get("duration")
        saved = [t - start for t in seep_analysis.get("times") or [] if t - start > 0.0]
        if not duration:
            duration = saved[-1] if saved else None
        tseep = {"times": times, "series": cols, "duration": duration,
                 "save_interval": None,
                 "save_times": sorted({float(t) for t in saved
                                       if duration is None or t <= duration + 1e-9}),
                 "stage_1": None, "stage_2": None,
                 "stability_time": stability_time}
    elif series:
        # A steady analysis reads a function at t = 0: so does XSLOPE's steady solve.
        times, cols = series_table(series)
        tseep = None
        for h in heads:
            if isinstance(h["head"], str):
                h["head"] = _value_at_zero({"anchors": series[h["head"]]})
        for f in fluxes:
            if isinstance(f["flux"], str):
                f["flux"] = _value_at_zero({"anchors": series[f["flux"]]})

    # --- notes ------------------------------------------------------------------
    n_series = sum(isinstance(h["head"], str) for h in heads)
    n_fseries = sum(isinstance(f["flux"], str) for f in fluxes)
    what = []
    if heads:
        what.append(f"{len(heads)} head boundar{'y' if len(heads) == 1 else 'ies'}"
                    + (f" ({n_series} following a time series)" if n_series else ""))
    if fluxes:
        what.append(f"{len(fluxes)} flux boundar{'y' if len(fluxes) == 1 else 'ies'}"
                    + (f" ({n_fseries} following a time series)" if n_fseries else ""))
    if exit_coords:
        what.append((f"{len(exit_pieces)} exit faces" if len(exit_pieces) > 1
                     else "an exit face") + " (SEEP/W's potential seepage face)")
    summary = (f"SEEP/W's {'transient' if transient else 'steady-state'} analysis "
               f"'{name}' came across as an XSLOPE seepage model: "
               + (", ".join(what[:-1]) + " and " + what[-1] if len(what) > 1 else
                  (what[0] if what else "no boundary conditions"))
               + ", on the lines, points and regions SEEP/W holds them on, and each "
                 "material's conductivity"
               + (" and storage" if transient else "")
               + ". The rest of the boundary is no-flow, as in SEEP/W. Conductivity is "
                 "in length per second, as GeoStudio stores it, so the model's Time "
                 "unit is sec")
    if curves:
        notes.append((f"unsaturated curves: {'; '.join(curves)}", False))
    if shapes:
        notes.append(("XSLOPE's storage above the water table follows each material's "
                      "unsaturated curve, fitted to its conductivity function, and takes "
                      "only the specific yield Sy from SEEP/W's water-content function, "
                      "whose shape does not come across: "
                      + "; ".join(f"'{nm}' gives up half its Sy by a suction head of "
                                  f"{ours:.3g} here and {theirs:.3g} in SEEP/W's function"
                                  for nm, ours, theirs in shapes),
                      any(max(o / t, t / o) > 1.25 for _nm, o, t in shapes)))
    if held:
        notes.append((f"material(s) {', '.join(held)} are saturated-only in SEEP/W: k is "
                      f"the saturated conductivity at every suction"
                      + (", which XSLOPE states as a linear front with kr0 = 1, and the "
                         "only storage is the soil's compressibility" if unconfined else
                         ", which XSLOPE does by leaving the unsaturated cells blank")
                      , False))
    if any(h["kind"] == "reservoir" for h in heads):
        notes.append(("SEEP/W reviews the nodes above the water on a head boundary as a "
                      "potential seepage face. Such a boundary imported as a reservoir: "
                      "held where submerged, a seepage face once the water has left it, "
                      "and no-flow where the water never reached", False))
    if any(f.get("review") for f in prims if f["type"] == "flux"):
        notes.append(("SEEP/W reviews its infiltration boundary as a potential seepage "
                      "face, so water that cannot soak in runs off. That line is also "
                      "XSLOPE's exit face, which lets water out where the pressure "
                      "would rise above zero, the same review", False))
    if approx:
        notes.append(("SEEP/W draws "
                      + ", ".join(f"'{k}' ({v} points)" for k, v in approx.items())
                      + " as a smooth spline through its points; XSLOPE's tseep series "
                        "runs straight between the same points", False))
    for c in skipped:
        notes.append((f"'{c['name']}' on {c['where']} is {c['why']}. XSLOPE's seepage "
                      f"has no such boundary, so it was NOT imported and that part of "
                      f"the boundary is no-flow", True))
    for c in sloping:
        notes.append((f"'{c['name']}' on {c['where']} is {c['why']}. One XSLOPE head "
                      f"boundary holds one total head, so it was NOT imported and that "
                      f"part of the boundary is no-flow; where SEEP/W holds the water "
                      f"pressure there, XSLOPE's pore pressure is different", True))
    if dropped_series:
        notes.append((f"SEEP/W's analysis uses {len(series) + len(dropped_series)} time "
                      f"functions, and the tseep sheet holds {_TSEEP_MAX_SERIES} series; "
                      f"the boundaries following {', '.join(repr(d) for d in dropped_series)} "
                      f"were NOT imported", True))
    tags = gsz.get("context_tags", {}).get(seep_analysis["id"], {})
    if tags.get("GeometryUsesWaterIBs") and not thin:
        notes.append((f"SEEP/W's analysis has {tags['GeometryUsesWaterIBs']} impervious "
                      f"barrier(s) inside the model. XSLOPE's seepage has no internal "
                      f"barrier, so water passes there; they were NOT imported", True))
    if (tags.get("CWLineSideUsesMaterials") or tags.get("CCWLineSideUsesMaterials")) \
            and not thin:
        n = (tags.get("CWLineSideUsesMaterials", 0)
             + tags.get("CCWLineSideUsesMaterials", 0))
        notes.append((f"SEEP/W puts interface materials on {n} side(s) of lines (thin "
                      f"layers of their own conductivity along them). XSLOPE has no "
                      f"interface material in its seepage, so they were NOT imported", True))
    phys = seep_analysis.get("physics") or {}
    coupled = [k[:-len("Transfer")].lower() for k, v in phys.items()
               if k != "WaterTransfer" and str(v).lower() == "true"]
    if coupled:
        notes.append((f"SEEP/W solves this analysis coupled with {' and '.join(coupled)} "
                      f"transfer. XSLOPE's seepage is water flow alone", True))
    if transient:
        ic_words.extend(_seepw_initial_words(gsz, seep_analysis, materials_used=by_mat,
                                             gamma_water=gamma_water,
                                             water_table=water_table))
        if water_table is not None:
            notes.append((f"SEEP/W starts this transient analysis from a water table at "
                          f"elevation {water_table:g}, hydrostatic below it and above it. "
                          f"XSLOPE starts a transient run from the steady solve of its "
                          f"boundary conditions at t = 0; each flux is held at zero until "
                          f"then, so that steady state is the same water table", False))
        if parent is not None and not ic_words:
            notes.append((f"SEEP/W starts this transient analysis from its steady-state "
                          f"parent '{parent['name']}'. Each boundary that changes at "
                          f"t = 0 follows a series that holds the parent's value until "
                          f"then, so XSLOPE's starting steady solve is the parent's", False))
        elif parent is not None or ic_words:
            notes.append(("SEEP/W's starting pore pressures are not XSLOPE's: XSLOPE "
                          "starts a transient run from the steady solve of its boundary "
                          "conditions at t = 0"
                          + (f", which holds the parent '{parent['name']}' boundaries "
                             f"until then" if parent is not None else "")
                          + ", and " + "; ".join(ic_words), True))
        dur = tseep["duration"]
        chain = by_id.get(seep_analysis.get("parent"))
        if chain is not None and (chain.get("method") or "") != "Transient":
            chain = None
        notes.append(("SEEP/W's time schedule came across on the tseep sheet: the run "
                      + (f"lasts {dur:g} sec" if dur else "has no duration in the file")
                      + f" and saves a frame at each of SEEP/W's "
                        f"{len(tseep['save_times'])} saved times"
                      + (f"; the stability analysis reads t = {stability_time:g}"
                         if stability_time is not None else "")
                      + ". XSLOPE chooses its own time steps"
                      + (f". SEEP/W starts this analysis at t = {start:g} on its clock"
                         + (f", where its parent '{chain['name']}' ends"
                            if chain is not None else "")
                         + f"; XSLOPE's run starts at t = 0, so every time here, and in "
                           f"the boundary functions, is counted from {start:g}"
                         if start else ""), False))
        if stability_time is not None and dur and stability_time > dur * (1 + 1e-9):
            notes.append((f"the stability analysis reads t = {stability_time:g}, past the "
                          f"end of the run at {dur:g}, which XSLOPE's run never reaches. "
                          f"Set the tseep sheet's stability time to an instant of the run",
                          True))
    if not heads and not exit_coords:
        notes.append(("no boundary condition of SEEP/W's analysis could be stated as an "
                      "XSLOPE head or exit face, so the seepage model has no fixed head. "
                      "Add one on the seep bc sheet before running the seepage", True))
    return {"seepage_bc": seepage_bc, "tseep": tseep, "time_unit": SEEPW_TIME_UNIT,
            "notes": notes, "sloping": sloping, "summary": summary,
            "transient": transient}


def _seepw_water_table_start(gsz, seep_analysis, prims, tol):
    """The elevation of SEEP/W's starting water table where XSLOPE's steady start,
    with the fluxes held off, is the same hydrostatic field; else None. That needs one
    level water table, at least one head boundary, every head boundary holding the
    table's elevation at t = 0, and every seepage face (and reviewed infiltration
    line) at or above it, so that no water leaves before the run starts."""
    w = gsz["water"].get(seep_analysis["id"], {})
    lines = [ln for ln in w.get("initial_piezo") or [] if ln]
    if len(lines) != 1:
        return None
    ys = [y for _x, y in lines[0]]
    level = ys[0]
    if max(ys) - min(ys) > tol:
        return None
    heads = [c for c in prims if c["type"] == "head"]
    if not heads:
        return None
    for c in heads:
        v = _value_at_zero(c["value"])
        if v is None or abs(v - level) > tol:
            return None
    for c in prims:
        if c["type"] == "exit" or (c["type"] == "flux" and c.get("review")):
            if min(y for _x, y in c["coords"]) < level - tol:
                return None
    return level


def _seepw_initial_words(gsz, seep_analysis, materials_used, gamma_water,
                         water_table=None):
    """How SEEP/W sets the starting pore pressures of a transient analysis with no
    steady parent to start from, in words, where XSLOPE's starting state differs: a
    water table (with ``water_table``, the one XSLOPE starts from too, only a cap on
    the suction above it differs), or initial pressures on its materials."""
    words = []
    w = gsz["water"].get(seep_analysis["id"], {})
    caps = [c for c in w.get("initial_caps") or [] if c]
    if water_table is not None:
        if caps:
            words.append(f"SEEP/W caps the suction above its starting water table at "
                         f"{caps[0]:g}, which XSLOPE's hydrostatic start does not, so "
                         f"XSLOPE's slope starts drier wherever it is more than "
                         f"{caps[0] / gamma_water:.3g} above the water table. Water "
                         f"entering at the surface wets a drier slope more slowly, so "
                         f"while it wets XSLOPE's factor of safety can come out higher "
                         f"than SEEP/W's. A small inflow on the ground surface at "
                         f"t = 0, such as the long-term average infiltration, gives a "
                         f"wetter start, as SEEP/W's own documentation recommends")
    elif (w.get("initial") or "") == "InitialPiezoSurface":
        lines = [ln for ln in w.get("initial_piezo") or [] if ln]
        where = ("; ".join(" to ".join(f"({x:.4g}, {y:.4g})" for x, y in (ln[0], ln[-1]))
                           for ln in lines) if lines else "")
        words.append(f"SEEP/W starts it from a water table"
                     + (f" ({where})" if where else "")
                     + ", hydrostatic below it with suction above")
    mids = {m for ms in materials_used.values() for m in ms}
    init = []
    for mid in sorted(mids):
        h = (gsz["materials"].get(mid) or {}).get("hydraulic") or {}
        if (h.get("UseInitPWP") or "").lower() == "true" and h.get("InitPWP"):
            init.append(f"'{gsz['materials'][mid]['name']}' at {float(h['InitPWP']):g}")
    if init:
        words.append(f"SEEP/W starts material(s) {', '.join(init)} at a set pore-water "
                     f"pressure")
    return words


def _seepw_step_time(seepw, step):
    """Time step ``step`` (its number, as a result folder or SLOPE/W's water option
    names it) of a transient SEEP/W run, counted from the start of the run, where
    XSLOPE's run starts; None where the run has no such step."""
    st = seepw.get("step_times") or {}
    try:
        k = int(str(step).strip())
    except ValueError:
        return None
    if k not in st:
        return None
    return float(st[k] - (seepw.get("start") or 0.0))


def _seepw_stability_time(gsz, analysis, seepw, seep, caveats):
    """The instant of a transient SEEP/W run a stability analysis reads, counted from
    the start of the run.

    Solved, it is the step whose field was imported. A result folder is named by the
    number of a time step of the analysis that holds it: its own time step's elapsed
    time where it has one; else the SEEP/W step its water option names (SLOPE/W's
    'initial' factor of safety on a transient run keeps a single step with no time,
    on SEEP/W's step 0); else, for an analysis that keeps no time steps of its own,
    SEEP/W's step of that number. Unsolved, it is the step the water option names
    (its path's last field: a step number, '(last)' or '(all)')."""
    if (seepw.get("method") or "") != "Transient":
        return None
    path = gsz["water"].get(analysis["id"], {}).get("path") or ""
    last = path.rsplit(";", 1)[-1].strip()
    if seep:
        chosen = str(seep[2]).strip()
        k = int(chosen) if chosen.isdigit() else None
        own = analysis.get("step_times") or {}
        if k is not None and k > 0 and k in own and analysis.get("has_time_increments"):
            return float(own[k] - (seepw.get("start") or 0.0))
        if analysis["id"] != seepw["id"] and last.isdigit():
            return _seepw_step_time(seepw, last)
        return 0.0 if k == 0 else _seepw_step_time(seepw, k) if k is not None else None
    if analysis["id"] == seepw["id"]:
        return None
    if last.isdigit() and _seepw_step_time(seepw, last) is not None:
        return _seepw_step_time(seepw, last)
    if last == "(last)":
        st = seepw.get("step_times") or {}
        return seepw.get("duration") or (_seepw_step_time(seepw, max(st)) if st else None)
    caveats.append(
        f"SLOPE/W solves this stability analysis at every saved time of SEEP/W's "
        f"transient analysis '{seepw['name']}'. An XSLOPE stability analysis reads one "
        f"instant, the tseep sheet's stability time, which was left blank: it reads "
        f"the end of the run. Set the instant you want to compare")
    return None


#: The conductivity of a thin zone that stands for an impervious barrier, or for an
#: interface SEEP/W gives a material with no seepage model (SEEP/W leaves those
#: elements out, so no water crosses them), as a fraction of the lowest conductivity
#: in the model.
THIN_ZONE_K_FRAC = 1e-6
#: The thickness of a barrier's thin zone, which SEEP/W draws with none, as a fraction
#: of the larger dimension of the model.
THIN_ZONE_BARRIER_FRAC = 2e-3
#: An XSLOPE material's seepage fields. A thin zone takes these from its interface
#: material (or a near-zero conductivity), and every other field from the soil it lies in.
_HYD_KEYS = ("k1", "k2", "alpha", "unsat", "kr0", "h0", "vg_a", "vg_n", "vg_l", "Ss",
             "Sy")


def _seepw_null(src):
    """True for a SEEP/W material with no seepage model, whose elements SEEP/W leaves
    out of the solve, so that no water crosses them."""
    if src is None:
        return True
    model = (src.get("seep_model") or "").strip().lower()
    return model in ("", "none") and not (src.get("hydraulic") or {})


def _seepw_thin_zones(gsz, seepw, geom, polygons, materials):
    """SEEP/W's impervious barriers and interface materials as thin zones (Norm 898b).

    An interface material on a side of a line becomes a strip along that side, as
    thick as SEEP/W meshes it there (the line's MeshThickness on that side), with the
    interface material's seepage properties; one with no seepage model, whose
    elements SEEP/W leaves out, has a conductivity THIN_ZONE_K_FRAC of the lowest in
    the model. A barrier, which SEEP/W draws with no thickness, becomes a strip
    centered on its line, THIN_ZONE_BARRIER_FRAC of the model's larger dimension
    thick, of that same near-zero conductivity. A strip is cut out of each zone it
    crosses, and its part in that zone takes a material of its own: the zone's
    material, strength and unit weight unchanged, with the strip's seepage properties.
    Where an interface carries the same SEEP/W material as the region beside it, it
    changes nothing and is not cut. A strip reaching into an earlier one leaves it as
    it is.

    The SEEP/W side convention: the clockwise side of a line is on the right going
    from its first point to its second (SEEP/W's own mesh puts the elements of a
    clockwise interface there). ``polygons`` and ``materials`` are changed in place;
    each new material carries ``_thin = {'base': index, 'src': SEEP/W material ID or
    None}`` until :func:`seepw_model` gives it its seepage properties. Returns the
    notes, plain strings."""
    from .rs2 import _hole_free_parts
    aid = seepw["id"]
    sides = (gsz.get("line_sides") or {}).get(aid) or {}
    bars = (gsz.get("barriers") or {}).get(aid) or []
    if not (sides.get("cw") or sides.get("ccw") or bars):
        return []
    pts, lines = geom["points"], geom["lines"]
    thick = geom.get("line_thickness") or {}
    seep_assign = gsz["contexts"].get(aid, {})
    region_polys = {}
    for rid in seep_assign:
        ring = geom["regions"].get(rid)
        if ring and all(i in pts for i in ring):
            poly = Polygon([pts[i] for i in ring])
            region_polys[rid] = poly if poly.is_valid else poly.buffer(0)
    whole = unary_union([p["polygon"] for p in polygons])
    x0, y0, x1, y1 = whole.bounds
    t_bar = THIN_ZONE_BARRIER_FRAC * max(x1 - x0, y1 - y0)
    tiny = 1e-9 * whole.area

    def ends(lid):
        ab = lines.get(lid)
        if ab is None or ab[0] not in pts or ab[1] not in pts:
            return None
        (ax, ay), (bx, by) = pts[ab[0]], pts[ab[1]]
        length = math.hypot(bx - ax, by - ay)
        if length <= 0.0:
            return None
        # The unit normal toward the line's clockwise (right-hand) side.
        return (ax, ay), (bx, by), ((by - ay) / length, -(bx - ax) / length)

    strips = []   # (strip, seepage source or None, what, line ID, SEEP/W material, t)
    for lid in bars:
        e = ends(lid)
        if e is None:
            continue
        (ax, ay), (bx, by), (nx, ny) = e
        h = 0.5 * t_bar
        strips.append((Polygon([(ax - nx * h, ay - ny * h), (bx - nx * h, by - ny * h),
                                (bx + nx * h, by + ny * h), (ax + nx * h, ay + ny * h)]),
                       None, "barrier", lid, None, t_bar))
    for k, side in enumerate(("cw", "ccw")):
        for lid, mid in sorted((sides.get(side) or {}).items()):
            e = ends(lid)
            t = (thick.get(lid) or (None, None))[k]
            if e is None or not t or t <= 0.0:
                continue
            (ax, ay), (bx, by), (nx, ny) = e
            sgn = 1.0 if side == "cw" else -1.0
            src = gsz["materials"].get(mid)
            null = _seepw_null(src)
            strips.append((Polygon([(ax, ay), (bx, by), (bx + sgn * nx * t, by + sgn * ny * t),
                                    (ax + sgn * nx * t, ay + sgn * ny * t)]),
                           None if null else mid, "null" if null else "interface", lid,
                           mid, t))

    new_mats, made = {}, {}
    for strip, src, what, lid, mid, t in strips:
        out, hit = [], False
        for entry in polygons:
            poly = entry["polygon"]
            inter = poly.intersection(strip) if poly.intersects(strip) else None
            if inter is None or inter.area <= tiny or \
                    materials[entry["mat_id"]].get("_thin") is not None:
                out.append(entry)
                continue
            if src is not None:
                rp = inter.representative_point()
                rid = next((r for r, rpoly in region_polys.items() if rpoly.covers(rp)),
                           None)
                if rid is not None and seep_assign.get(rid) == src:
                    out.append(entry)
                    continue
            base = entry["mat_id"]
            key = (base, src, what == "barrier")
            if key not in new_mats:
                m = dict(materials[base])
                label = ("barrier" if what == "barrier" else
                         (gsz["materials"].get(mid) or {}).get("name") or "interface")
                m["name"] = f"{materials[base]['name']} ({label})"
                m["_thin"] = {"base": base, "src": src}
                materials.append(m)
                new_mats[key] = len(materials) - 1
            for part in _hole_free_parts(poly.difference(strip)):
                if part.area > tiny:
                    out.append(dict(entry, polygon=Polygon(part.exterior.coords)))
            for part in _hole_free_parts(inter):
                if part.area > tiny:
                    out.append(dict(entry, polygon=Polygon(part.exterior.coords),
                                    mat_id=new_mats[key]))
            hit = True
        polygons[:] = out
        if hit:
            entry = made.setdefault((what, mid), {"lines": set(), "sides": 0, "t": set()})
            entry["lines"].add(lid)
            entry["sides"] += 1
            entry["t"].add(float(f"{t:.6g}"))

    notes = []
    for (what, mid), e in sorted(made.items(), key=lambda kv: (kv[0][0], kv[0][1] or 0)):
        n = len(e["lines"])
        if what == "barrier":
            notes.append(
                f"SEEP/W's impervious barrier on {n} line(s) came across as a thin zone "
                f"{t_bar:.3g} thick centered on each line, with a conductivity a "
                f"millionth of the lowest in the model. Each part of it keeps the "
                f"strength and unit weight of the soil it lies in, under a material of "
                f"its own named '(barrier)'")
            continue
        name = (gsz["materials"].get(mid) or {}).get("name") or f"material {mid}"
        ts = ", ".join(f"{t:g}" for t in sorted(e["t"]))
        if what == "null":
            notes.append(
                f"SEEP/W's interface material '{name}' on {e['sides']} side(s) of {n} "
                f"line(s) has no seepage model, so SEEP/W leaves its elements out and no "
                f"water crosses them. It came across as thin zones as thick as SEEP/W "
                f"meshes it ({ts}), with a conductivity a millionth of the lowest in the "
                f"model, each keeping the strength and unit weight of the soil beside it")
        else:
            notes.append(
                f"SEEP/W's interface material '{name}' on {e['sides']} side(s) of {n} "
                f"line(s) came across as thin zones as thick as SEEP/W meshes it ({ts}), "
                f"with its own seepage properties, each keeping the strength and unit "
                f"weight of the soil beside it")
    return notes


def _seepw_import(gsz, analysis, seepw, geom, assign, mat_index, materials,
                  domain_polygon, gamma_water, seep, step, caveats, thin_zones=False):
    """SEEP/W's seepage model for an import, and what the import says about it:
    ``(model, attach)``, or ``(None, None)`` where it cannot be built.

    ``attach(slope_data)`` puts the model on (seep bc, tseep, Time unit); the
    reservoir then derives from its head boundaries, also where the file holds
    SEEP/W's solved field (``seep``), which stays the pore pressure until the
    seepage is re-run (Norm 894b). Each note
    the model raises is loud where XSLOPE's own solve is the pore pressure the
    stability analysis reads (no solved field), plain where it is not."""
    direct = analysis["id"] == seepw["id"]
    solved = bool(seep)
    if not direct and seepw.get("geometry_id") != analysis.get("geometry_id"):
        caveats.append(
            f"SEEP/W's analysis '{seepw['name']}' is drawn on another geometry than "
            f"this one, so its seepage model was not brought across")
        model = None
    else:
        st = _seepw_stability_time(gsz, analysis, seepw, seep, caveats)
        try:
            model = seepw_model(gsz, seepw, geom, assign, mat_index, materials,
                                domain_polygon, gamma_water, stability_time=st)
        except Exception as exc:          # a malformed boundary or function
            caveats.append(f"SEEP/W's seepage model could not be brought across ({exc})")
            model = None
    if model is None:
        if not solved and not direct:
            for mat in materials:
                mat["u"] = "none"
            caveats.append(
                "THE FACTOR OF SAFETY WILL BE WRONG: this analysis takes its water from "
                "a parent SEEP/W analysis, but the file was saved UNSOLVED, so it holds "
                "no pore-pressure field to import. The soil and geometry are right; the "
                "water is simply absent. Solve the file in GeoStudio and re-import, or "
                "set a piezo line, before you trust any number this model produces")
        return None, None
    if not solved:
        for mat in materials:
            mat["u"] = "seep"
    transient = model["transient"]
    if solved and not direct:
        tail = (" SLOPE/W's stability analysis reads SEEP/W's solved pore pressures, "
                "imported above, and so does XSLOPE's until you run the seepage "
                "analysis, which replaces them with XSLOPE's own solution of this model")
    elif solved:
        tail = (" SEEP/W's own solved pore pressures came across too (above); running "
                "the seepage analysis replaces them with XSLOPE's own solution")
    else:
        tail = (" The file was saved unsolved, so it holds no pore pressures: build a "
                "mesh and run the " + ("transient " if transient else "")
                + "seepage analysis, and " + ("a" if direct else "the")
                + " stability analysis reads XSLOPE's pore pressures (u = 'seep')")
    caveats.append(model["summary"] + "." + tail)
    for text, affects in model["notes"]:
        caveats.append(f"THE FACTOR OF SAFETY MAY BE WRONG: {text}"
                       if affects and not solved and not direct else text)
    tags = gsz.get("context_tags", {}).get(seepw["id"], {})
    if solved and (tags.get("GeometryUsesWaterIBs") or tags.get("CWLineSideUsesMaterials")
                   or tags.get("CCWLineSideUsesMaterials")):
        from .seep_import import boundary_tolerance
        cuts = _mesh_cuts(seep[0], domain_polygon, boundary_tolerance(domain_polygon))
        if cuts:
            caveats.append(
                f"the mesh SEEP/W solved on, which came across with its field, is cut "
                f"inside the model along {cuts} element edge(s), where SEEP/W splits it "
                f"at an impervious barrier or an interface with no material. A seepage "
                f"run on that mesh keeps those cuts"
                + ("; a mesh XSLOPE builds carries the thin zones that stand for them"
                   if thin_zones else "; a mesh XSLOPE builds does not"))

    def attach(slope_data):
        slope_data["seepage_bc"] = model["seepage_bc"]
        slope_data["time_unit"] = model["time_unit"]
        if model["tseep"]:
            slope_data["tseep"] = model["tseep"]
            # SEEP/W's field is the pore pressure at one instant of its run; the
            # water standing against the slope is read off the head boundaries at
            # that same instant, as for a frame of XSLOPE's own transient run.
            st = model["tseep"].get("stability_time")
            if solved and st is not None and slope_data.get("seep_u") is not None:
                slope_data["seep_u_time"] = float(st)

    return model, attach


def _mesh_cuts(mesh, domain_polygon, tol):
    """The number of element edges inside the model that only one element uses: a
    cut in the mesh, such as GeoStudio makes along an impervious barrier by giving
    each side its own nodes. Edges on the model's boundary (its outline, and the
    edges of any opening in it) are not counted."""
    count = {}
    for e, k in zip(mesh["elements"], mesh["element_types"]):
        corners = [int(i) for i in e[:3 if int(k) in (3, 6) else 4]]
        for a, b in zip(corners, corners[1:] + corners[:1]):
            key = (min(a, b), max(a, b))
            count[key] = count.get(key, 0) + 1
    edge = domain_polygon.boundary
    nodes = mesh["nodes"]
    n = 0
    for (a, b), c in count.items():
        if c != 1:
            continue
        mid = Point((nodes[a][0] + nodes[b][0]) / 2.0, (nodes[a][1] + nodes[b][1]) / 2.0)
        if edge.distance(mid) > tol:
            n += 1
    return n


def _seepw_exit_face(exits, heads, domain_polygon, tol):
    """SEEP/W's seepage-face lines and points as XSLOPE's exit faces.

    Lines that meet end to end are one exit face. Exit faces on the model's outer
    boundary are joined across a stretch of boundary that constant heads hold
    throughout (the head takes precedence at a shared node, so the join changes
    nothing), using :func:`xslope.seep_import.exit_faces_from_runs`. A seepage face
    at a single point (a lysimeter's outlet) is an exit face of one point. Every one
    comes across, each its own table on the seep bc sheet."""
    from shapely.ops import linemerge as _linemerge
    from .seep_import import boundary_line, edge_runs, exit_faces_from_runs
    segs = [tuple(map(tuple, c["coords"])) for c in exits
            if c.get("coords") and len(c["coords"]) >= 2]
    points = [tuple(c["coords"][0]) for c in exits
              if c.get("coords") and len(c["coords"]) == 1]
    if not segs and not points:
        return []
    ring = boundary_line(domain_polygon)
    pieces = []
    if segs and all(ring.distance(Point(p)) <= tol for s in segs for p in s):
        held = [h["coords"] for h in heads
                if not isinstance(h["head"], str) and h["kind"] == "head"
                and len(h["coords"]) >= 2]
        held_geom = (unary_union([LineString(c) for c in held]).buffer(tol)
                     if held else None)
        runs = edge_runs(ring, [(a, b, "exit") for a, b in
                                ((s[0], s[-1]) for s in segs)])

        def gap_is_held(s0, s1):
            from .seep_import import _along
            length = ring.length
            if (s1 - s0) % length <= tol:
                return True
            if held_geom is None:
                return False
            stretch = LineString(_along(ring, s0, s1))
            return held_geom.contains(stretch)

        pieces = [[tuple(p) for p in c]
                  for c in exit_faces_from_runs(ring, runs, gap_is_held)]
    elif segs:
        merged = _linemerge(MultiLineString([list(s) for s in segs]))
        pieces = [[tuple(p) for p in g.coords] for g in getattr(merged, "geoms", [merged])]
    lines = [LineString(c) for c in pieces if len(c) >= 2]
    for pt in points:
        if not any(ln.distance(Point(pt)) <= tol for ln in lines):
            pieces.append([pt])
    return sorted(pieces, key=lambda c: ring.project(Point(c[0])))


# --------------------------------------------------------------------------------------
# SEEP/W: the pore-pressure field a parent seepage analysis computed.
#
# A stability analysis whose water option is "Parent" takes its pore pressure from a
# SEEP/W run, and SLOPE/W writes the *transferred* field into the stability analysis's
# own result folder. So there is no need to traverse to the parent, and no need to
# re-solve anything: the head field xslope needs is already sitting in the file, on the
# mesh SEEP/W solved it on.
# --------------------------------------------------------------------------------------

# PLY scalar types -> struct codes. GeoStudio writes binary_little_endian.
_PLY_TYPES = {"char": "b", "uchar": "B", "short": "h", "ushort": "H", "int": "i",
              "uint": "I", "float": "f", "double": "d",
              "int8": "b", "uint8": "B", "int16": "h", "uint16": "H",
              "int32": "i", "uint32": "I", "float32": "f", "float64": "d"}

# Node counts xslope's element library knows. Anything else is reported, not guessed at.
_MESH_ELEMENT_SIZES = {3, 4, 6, 8, 9}


def _read_ply(raw):
    """Parse a binary PLY into ``{element name: [{property: value}, ...]}``.

    Generic over the header rather than hard-coded to the layout GeoStudio happens to
    write today: offsets come from the declared property types, so a reordered or
    extended element block still reads correctly instead of silently misaligning.
    """
    marker = raw.find(b"end_header")
    if marker < 0:
        raise ValueError("mesh file is not a PLY (no end_header)")
    header = raw[:marker].decode("ascii", "replace").splitlines()
    # The header ends with ONE line terminator, and the binary data starts right after
    # it. Skipping every newline byte there ate the first byte of the data whenever it
    # happened to be 0x0a: a SIGMA/W mesh's version number is 10, written as 0a 00, and
    # every value after it was read one byte off, until the parse ran past the end.
    off = marker + len("end_header")
    if raw[off:off + 2] == b"\r\n":
        off += 2
    elif raw[off:off + 1] in (b"\r", b"\n"):
        off += 1

    if not any(l.startswith("format binary_little_endian") for l in header):
        raise ValueError("only binary little-endian PLY meshes are supported; this one "
                         "declares: " + next((l for l in header if l.startswith("format")),
                                             "no format at all"))

    blocks, cur = [], None
    for line in header:
        w = line.split()
        if not w:
            continue
        if w[0] == "element":
            cur = {"name": w[1], "count": int(w[2]), "props": []}
            blocks.append(cur)
        elif w[0] == "property" and cur is not None:
            if w[1] == "list":
                cur["props"].append(("list", w[2], w[3], w[4]))
            else:
                cur["props"].append(("scalar", w[1], w[2]))

    out = {}
    try:
        for b in blocks:
            rows = []
            for _ in range(b["count"]):
                row = {}
                for p in b["props"]:
                    if p[0] == "scalar":
                        _, ty, name = p
                        fmt = _PLY_TYPES[ty]
                        row[name], = struct.unpack_from("<" + fmt, raw, off)
                        off += struct.calcsize(fmt)
                    else:
                        _, count_ty, item_ty, name = p
                        cf, itf = _PLY_TYPES[count_ty], _PLY_TYPES[item_ty]
                        n, = struct.unpack_from("<" + cf, raw, off)
                        off += struct.calcsize(cf)
                        row[name] = list(struct.unpack_from(f"<{n}{itf}", raw, off))
                        off += struct.calcsize(itf) * n
                rows.append(row)
            out[b["name"]] = rows
    except (struct.error, KeyError) as exc:
        raise ValueError(f"the mesh file does not match its own header (in its "
                         f"'{b['name']}' block: {exc}), so it cannot be read") from exc
    return out


def gsz_mesh(gsz, analysis_name, polygons=None, regions=None):
    """The finite element mesh an analysis was solved on, in xslope's mesh form.

    Returns ``{'nodes': (N,2), 'elements': (M,8), 'element_types': (M,),
    'element_materials': (M,)}`` — node indices 0-based and padded to 8 columns, exactly
    as ``xslope.mesh`` wants them — or None if the analysis carries no mesh.

    ``polygons`` are the imported material zones. They are what ``element_materials``
    comes from (by which zone each element's centroid falls in), since GeoStudio's mesh
    records the region an element belongs to, not xslope's material index. Without it the
    mesh is missing a key that ``fem.py`` and ``seep.py`` both require.

    A GeoStudio mesh block also holds the *line* and *point* entities that mark region
    edges and vertices. Those are not domain elements and are dropped; taking them for
    elements would leave degenerate zero-area cells that no point ever falls inside.

    ``regions``, where given, are the geometry's regions that hold a material in the
    analysis. Each element records the region it meshes (its PLY ``owner``), and the
    elements of a region the analysis leaves empty (a void, such as the wall of
    SEEP/W's lysimeter pan) are dropped, since they hold no soil; their nodes stay, for
    :func:`read_gsz_seep` to cut with the field.
    """
    zf = gsz["zip"]
    folder = _result_folder(gsz, analysis_name)
    if folder is None:
        return None
    want = (folder + "/Mesh.ply").lower()
    name = next((n for n in zf.namelist() if n.lower() == want), None)
    if name is None:
        return None

    try:
        ply = _read_ply(zf.read(name))
    except ValueError as exc:
        raise ValueError(f"the mesh in '{analysis_name}' could not be read: {exc}") \
            from exc
    if "node" not in ply or "element" not in ply:
        raise ValueError(f"the mesh in '{analysis_name}' has no node/element blocks")

    nodes = np.array([[r["x"], r["y"]] for r in ply["node"]], dtype=float)

    domain = [r for r in ply["element"]
              if r.get("shape_kind") not in (0, 1) and len(r.get("id") or []) >= 3]
    an = next((a for a in gsz.get("analyses") or [] if a["name"] == analysis_name), {})
    geom = (gsz.get("geometries") or {}).get(an.get("geometry_id")) or \
        {"regions": gsz.get("regions") or {}}
    known = set(geom.get("regions") or {})
    if regions is not None and known and \
            all(r.get("owner") in known for r in domain):
        domain = [r for r in domain if r.get("owner") in regions]

    rows, sizes, odd = [], [], set()
    for r in domain:
        ids = r.get("id") or []
        # shape_kind is 0 for a point, 1 for a line, 2 for a triangle and 3 for a
        # quadrilateral. A quadratic mesh's lines have three nodes, so the node count
        # alone would take them for triangles of zero area; they were left out above.
        if len(ids) not in _MESH_ELEMENT_SIZES:
            odd.add(len(ids))
            continue
        rows.append([i - 1 for i in ids] + [0] * (8 - len(ids)))   # PLY ids are 1-based
        sizes.append(len(ids))
    if odd:
        raise ValueError(
            f"the mesh in '{analysis_name}' contains element(s) with "
            f"{sorted(odd)} nodes, which xslope's element library does not have. "
            f"Importing them as anything else would fabricate pore pressures.")
    if not rows:
        return None

    elements = np.array(rows, dtype=int)
    element_types = np.array(sizes, dtype=int)
    ensure_ccw_elements(nodes, elements, element_types)

    return {"nodes": nodes, "elements": elements, "element_types": element_types,
            "element_materials": _element_materials(nodes, elements, element_types,
                                                    polygons)}


def _element_materials(nodes, elements, element_types, polygons):
    """Each element's material, 1-based, from the zone its centroid falls in.

    A centroid on a zone's edge counts as in it (``covers``, not ``contains``): the
    imported zones can share an edge where no material changes, and a centroid lying
    exactly on it belongs to the zones on both sides. On SEEP/W's layered embankment
    example, seams at x = 28.5, 35.5 and 54.5 pass through the centroids of 92 of its
    elements in its interface strips; ``contains`` left them in no zone, so they took
    clay rather than the layer material.

    element_materials is 1-based, and every element must have one: fem.py and seep.py
    index straight into it. An element whose centroid lands in no zone (the mesh edge
    rounding outside a polygon) falls back to the first material rather than 0, which
    would index the wrong soil."""
    mats = np.ones(len(elements), dtype=int)
    if polygons:
        from shapely.geometry import Point
        for i, (elem, k) in enumerate(zip(elements, element_types)):
            cx = float(np.mean(nodes[elem[:k], 0]))
            cy = float(np.mean(nodes[elem[:k], 1]))
            c = Point(cx, cy)
            for p in polygons:
                if p["polygon"].covers(c):
                    mats[i] = p["mat_id"] + 1
                    break
    return mats


def gsz_seep_steps(gsz, analysis_name):
    """The saved time steps of an analysis that carry a pore-pressure field.

    Returns ``[{'step': '000', 'time': 0.0}, ...]``, oldest first. A steady-state run
    has one; a transient one has a result set per saved step, and a stability analysis
    on top of it has a *different factor of safety at every one*. Empty if the file was
    saved unsolved — in which case there is no head field to import at all.
    """
    zf = gsz["zip"]
    folder = _result_folder(gsz, analysis_name)
    if folder is None:
        return []
    prefix = (folder + "/").lower()
    # A folder is named by its step's number, zero-padded to three digits and longer
    # past 999, so the steps are put in order by number, not by name ('1000' after
    # '995').
    steps = sorted({n[len(prefix):].split("/")[0]
                    for n in zf.namelist()
                    if n.lower().startswith(prefix) and n.lower().endswith("/node.csv")},
                   key=lambda s: (0, int(s), s) if s.isdigit() else (1, 0, s))
    an = next((a for a in gsz["analyses"] if a["name"] == analysis_name), None) or {}
    # A SLOPE/W analysis on a transient run that keeps no time steps of its own reads
    # its parent's.
    if not an.get("has_time_increments", True) and an.get("parent") is not None:
        an = next((a for a in gsz["analyses"] if a["id"] == an["parent"]), None) or an
    times = an.get("times") or []
    by_num = an.get("step_times") or {}
    out = []
    for i, s in enumerate(steps):
        t = by_num.get(int(s)) if s.isdigit() and int(s) > 0 else None
        if t is None:
            t = times[i] if i < len(times) else None
        out.append({"step": s, "time": t})
    return out


def read_gsz_seep(gsz, analysis_name, step=None, polygons=None):
    """The pore-pressure field a parent SEEP/W analysis computed, on its own mesh.

    Returns ``(mesh, u, step)`` where ``mesh`` is :func:`gsz_mesh`'s dict and ``u`` is
    the pore pressure at each node — together, exactly xslope's ``seep`` inputs. Returns
    None if the analysis has no solved field.

    ``step`` selects a saved time step by its folder name ('000', '001', ...); the
    default is the *last*. Note that SLOPE/W stores the transferred field alongside the
    stability results, so this reads the stability analysis's own folder — the parent
    SEEP/W analysis never has to be re-solved, or even looked at.
    """
    steps = gsz_seep_steps(gsz, analysis_name)
    if not steps:
        return None
    chosen = step if step is not None else steps[-1]["step"]
    if not any(s["step"] == chosen for s in steps):
        raise ValueError(f"'{analysis_name}' has no time step '{chosen}' "
                         f"(it has {', '.join(s['step'] for s in steps)})")

    an = next((a for a in gsz["analyses"] if a["name"] == analysis_name), None)
    filled = set((gsz.get("contexts") or {}).get(an["id"], {})) if an else set()
    mesh = gsz_mesh(gsz, analysis_name, polygons, regions=filled or None)
    if mesh is None:
        return None

    zf = gsz["zip"]
    want = f"{_result_folder(gsz, analysis_name)}/{chosen}/node.csv".lower()
    name = next((n for n in zf.namelist() if n.lower() == want), None)
    if name is None:
        return None

    text = zf.read(name).decode("utf-8-sig")
    rows = list(csv.DictReader(io.StringIO(text)))
    n = len(mesh["nodes"])
    if len(rows) <= n:
        mesh = _trim_to_field(mesh, rows)
        n = len(mesh["nodes"])
    renum = mesh.get("_renumber")
    n_rows = len(rows) if renum is None else sum(
        1 for row in rows if str(row.get("Node", "")).strip().isdigit()
        and int(row["Node"]) - 1 in renum)
    # Guard the count BEFORE indexing: a field on a different mesh must fail with a clear
    # message, not an IndexError from u[i] when a stray row's node number runs past n.
    if n_rows != n:
        raise ValueError(
            f"the pore-pressure field for '{analysis_name}' step {chosen} has "
            f"{len(rows)} values but the mesh has {n} nodes — they do not describe the "
            f"same problem, and interpolating one onto the other would invent pressures")
    renum = mesh.pop("_renumber", None)
    u = np.zeros(n, dtype=float)
    for row in rows:
        try:
            i = int(row["Node"]) - 1                       # 1-based, as in the mesh
            if renum is not None:
                i = renum.get(i, -1)
            if 0 <= i < n:
                u[i] = float(row["PoreWaterPressure"])
        except (KeyError, TypeError, ValueError):
            continue
    return mesh, u, chosen


def _trim_to_field(mesh, rows):
    """The mesh cut down to the elements a field covers.

    A GeoStudio file keeps one mesh over every region of its geometry, and a SEEP/W
    analysis that leaves a region out (a toe drain one of its analyses does not use,
    say) solves, and writes rows for, the nodes of the regions it uses only. Each
    element with a node the field has no row for belongs to a region the analysis
    left out, and is dropped with any node no remaining element uses (also the nodes
    inside a void, whose elements :func:`gsz_mesh` dropped). The mesh comes back with
    a ``_renumber`` map from the file's node numbers (0-based) to the cut mesh's, or
    unchanged when nothing is cut or a remaining element has a node with no row."""
    have = set()
    for row in rows:
        try:
            have.add(int(row["Node"]) - 1)
        except (KeyError, TypeError, ValueError):
            pass
    elems, types = mesh["elements"], mesh["element_types"]
    keep_e = [j for j, k in enumerate(types) if all(int(i) in have for i in elems[j, :k])]
    used = sorted({int(i) for j in keep_e for i in elems[j, :types[j]]})
    if not keep_e or not set(used) <= have or \
            (len(keep_e) == len(types) and len(used) == len(mesh["nodes"])):
        return mesh
    new_of = {old: k for k, old in enumerate(used)}
    elements = elems[keep_e].copy()
    for j, k in enumerate(types[keep_e]):
        elements[j, :k] = [new_of[int(i)] for i in elements[j, :k]]
    return {"nodes": mesh["nodes"][used], "elements": elements,
            "element_types": types[keep_e].copy(),
            "element_materials": mesh["element_materials"][keep_e].copy(),
            "_renumber": new_of}


def seep_ponded_dload(ground_surface, mesh, u, gamma_water, n=200, offset=None):
    """The water standing against the slope, derived from a seepage pore-pressure field.

    GeoStudio stores no ponded-water object *and* no water surface when the pore
    pressure comes from SEEP/W — yet SLOPE/W still puts the weight of the reservoir on
    the submerged face, and in a drawdown problem that load is the bigger half of the
    answer. It can only be coming from the head field itself, and it is: at any point on
    the ground surface, water stands to elevation ``y + u/gamma_w``.

    That one rule reproduces both cases exactly. Under a reservoir the surface is a
    specified-head boundary, so ``u = gamma_w (H - y)`` and the implied level comes out
    at the reservoir level H, to the millimetre, at every submerged point. On a drained
    or seepage face ``u = 0``, the implied level collapses onto the ground, and no load
    is produced. Measured against GeoStudio's own rapid-drawdown example, this puts
    water on the face at the full-reservoir step and none at any drawn-down step, which
    is what SLOPE/W's own per-slice surcharge forces do.

    ``offset`` is how far below the ground the field is sampled, as a fraction of the
    ground's width: 1e-3 by default, which cancels exactly where the pressure is
    hydrostatic. A spatial function's pressure need not be: where the head rises
    faster than the depth (upward flow), the default reads a pond that is not there
    (4 cm at Lanester's toe, where SLOPE/W applies none), so a function is sampled a
    millionth of the width below the ground, inside SLOPE/W's own mesh.

    Returns dload blocks in xslope's form, or [] if nothing is submerged.
    """
    x0, _, x1, _ = ground_surface.bounds
    # sample just inside the mesh; the offset cancels where the pressure is hydrostatic
    d = max(1e-6, (1e-3 if offset is None else offset) * (x1 - x0))
    tol = 1e-3 * (x1 - x0)                # below this, it is round-off, not a reservoir

    # Sample at the ground's OWN vertices as well as on an even grid. Without them the
    # two polylines have different breakpoints, and across a downward kink in the ground
    # the water line's straight chord rides above the corner -- inventing a puddle a few
    # centimetres deep at every convex bend, out of nothing but the sampling.
    xs = sorted(set(np.linspace(x0, x1, n)) |
                {x for x, _ in ground_surface.coords if x0 <= x <= x1})

    water, wet = [], False
    for x in xs:
        yg = _y_on(ground_surface, x)
        if yg is None:
            continue
        ys = yg - d
        val, found = interpolate_at_point(mesh["nodes"], mesh["elements"],
                                          mesh["element_types"], u, (x, ys),
                                          return_found=True)
        # The water surface implied here. Taking it from the SAMPLE elevation rather
        # than the ground is what makes the inward offset cancel out of the answer.
        level = ys + val / gamma_water if found else yg
        if level - yg <= tol:
            level = yg                     # dry face, or too shallow to be real water
        else:
            wet = True
        water.append((x, level))

    if not wet:
        return []
    return material_above_ground_dload(ground_surface, water, gamma_water)


def _xml_escape(text):
    return (str(text).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


# SLOPE/W's <Method> by XSLOPE's LEM method: the reverse of _LEM_METHOD.
_SLOPEW_METHOD = {x: g for g, x in _LEM_METHOD.items()}
# The number of slices XSLOPE uses when the main sheet leaves it blank: the default of
# generate_slices and of Studio's Run LEM dialog. SLOPE/W's own default is 30, so a
# blank count is written as this one.
_XSLOPE_DEFAULT_SLICES = 40
# The cohesion-function form SLOPE/W's own Spatial Mohr-Coulomb example writes. On
# that example's two points its saved column strengths are the straight line between
# them, held at the end values beyond them (see _linear_in_y).
_COHESION_FN_Y = ("Spline(OutputParam=CohesionPrime,InputParam=Y,Smooth=100,Tension=100,"
                  "SlopeBefore=0,SlopeAfter=0,LogInput=false,LogOutput=false)")


def _export_method(slope_data, method):
    """``(SLOPE/W method name, notes)`` for the analysis's <Method>.

    ``method`` may be XSLOPE's name (``spencer``) or SLOPE/W's (``Spencer``); None takes
    the model's own LEM method. A model that names none, or 'all', is written with
    SLOPE/W's default, Morgenstern-Price, and the note says so."""
    m = method if method is not None else slope_data.get("lem_method")
    m = str(m).strip() if m else ""
    if m in _LEM_METHOD:
        return m, []
    if m.lower() in _SLOPEW_METHOD:
        return _SLOPEW_METHOD[m.lower()], []
    if m and m.lower() != "all":
        raise ValueError(
            f"Unknown LEM method {m!r} for the GeoStudio export. Use one of "
            f"{', '.join(sorted(_SLOPEW_METHOD))}, or SLOPE/W's own name.")
    from .fileio import main_sheet_cell
    cell = main_sheet_cell("lem_method") or "LEM method"
    why = ("runs every method" if m else "names no LEM method")
    return "Morgenstern-Price", [
        f"the model {why} (the main sheet's LEM method, {cell}), and a SLOPE/W "
        f"analysis solves one, so it was written with SLOPE/W's default, "
        f"Morgenstern-Price"]


def _export_facing(slope_data, ground_surface):
    """Which way the model's mass slides: True to the right (SLOPE/W's default
    direction of slip, left to right), False to the left, None when it cannot be told.

    Read off the model's own surface (its first circle, or its non-circular surface):
    the crossing with the ground that is higher is the crest, as in XSLOPE's slicer.
    Failing that, the search window (the entry range is over the higher ground), and
    failing that the ends of the ground surface."""
    from .slice import generate_failure_surface
    circular = bool(slope_data.get("circular"))
    circle = (slope_data.get("circles") or [None])[0] if circular else None
    non_circ = None if circular else (slope_data.get("non_circ") or None)
    if circle or non_circ:
        try:
            ok, res = generate_failure_surface(ground_surface, circular, circle=circle,
                                               non_circ=non_circ, tcrack_depth=0)
        except Exception:
            ok = False
        if ok:
            y_left, y_right = res[2], res[3]
            if abs(y_left - y_right) > 1e-6 * max(1.0, abs(y_left)):
                return y_left > y_right
    w = slope_data.get("search_window") or {}
    keys = ("entry_x_min", "entry_x_max", "exit_x_min", "exit_x_max")
    if all(w.get(k) is not None for k in keys):
        entry = 0.5 * (float(w["entry_x_min"]) + float(w["entry_x_max"]))
        exit_ = 0.5 * (float(w["exit_x_min"]) + float(w["exit_x_max"]))
        if entry != exit_:
            return entry < exit_
    coords = list(ground_surface.coords)
    (_, ya), (_, yb) = min(coords), max(coords)
    if abs(ya - yb) > 1e-9 * max(1.0, abs(ya)):
        return ya > yb
    return None


def _crack_line_out(ground_surface, depth, right_facing):
    """The tension crack as SLOPE/W's crack line: ``(points, (x_lo, x_hi))``.

    XSLOPE's crack is a depth below the whole ground surface, and a slip surface ends
    where it first meets that offset line on its crest side. SLOPE/W's is a line drawn
    in the soil, and it discards every column above it (Slope Stability Modeling,
    section 3.10), at the toe as well as the crest. So the line is XSLOPE's offset
    under the crest only: from the crest-side end of the ground, along the ground
    lowered by the depth, to where the ground starts down the slope. SLOPE/W's own
    crack lines run under the crest too (its Rigid Blocks example: 15 below the crest,
    from the slope face to the far end). With the facing unknown, the whole offset line
    is written."""
    pts = list(ground_surface.coords)
    if right_facing is not None:
        seq = pts if right_facing else pts[::-1]
        tol = 1e-9 * max(1.0, max(abs(y) for _, y in pts))
        run = [seq[0]]
        for a, b in zip(seq, seq[1:]):
            if b[1] < a[1] - tol:
                break
            run.append(b)
        if len(run) < 2:
            run = seq[:2]
        pts = run if right_facing else run[::-1]
    line = [(x, y - depth) for x, y in pts]
    xs = [x for x, _ in line]
    return line, (min(xs), max(xs))


def _surcharges_out(blocks, dirs, ground_surface, gamma_s):
    """XSLOPE distributed loads as SLOPE/W surcharges: ``[(line points, direction)]``.

    A surcharge is a wedge of fill of unit weight ``gamma_s`` between its line and the
    ground. A ``normal`` load is <Direction>Normal: SLOPE/W's force on a column is the
    unit weight x the depth x the length of the column top, normal to it, which is
    XSLOPE's normal load, so the line sits at y_ground + p / gamma_s. A ``vertical``
    load is SLOPE/W's default direction, whose force is the unit weight x the depth x
    the column's WIDTH (Slope Stability Modeling, section 5.2), where XSLOPE's acts
    over the length of the slice top; so on ground inclined at beta the depth is
    p / (gamma_s cos beta), and a block is split where the ground bends. The import
    scales the other way (_per_unit_width)."""
    out = []
    for block, d in zip(blocks, dirs):
        normal = str(d or "normal").strip().lower() != "vertical"
        if normal:
            runs = [[(p, 1.0) for p in block]]
        else:
            runs, run, prev = [], [], None
            for p, q in zip(block, block[1:]):
                length = math.hypot(q["X"] - p["X"], q["Y"] - p["Y"])
                c = abs(q["X"] - p["X"]) / length if length > 0 else 1.0
                if prev is None or abs(c - prev) > 1e-12:
                    if len(run) >= 2:
                        runs.append(run)
                    run, prev = [(p, c)], c
                run.append((q, c))
            if len(run) >= 2:
                runs.append(run)
        for run in runs:
            line = []
            for p, c in run:
                yg = _y_on(ground_surface, p["X"])
                if yg is None or c <= 0:
                    continue
                line.append((p["X"], yg + p["Normal"] / (gamma_s * c)))
            if len(line) >= 2:
                out.append((line, "Normal" if normal else None))
    return out


def _slip_surface_out(slope_data, ground_surface, domain_polygon, right_facing,
                      num_slices, add_point):
    """The analysis's <SlipSurface>: ``(xml lines, notes)``.

    - A non-circular model goes out as SLOPE/W's fully specified slip surface, its
      points carried just past the ground at each end (_slip_ends), since SLOPE/W finds
      where a fully specified surface meets the ground from points outside it (Slope
      Stability Modeling, section 3.4).
    - A circular model with a search window goes out as SLOPE/W's search over the same
      limits: entry and exit ranges as its entry and exit search, or a center box as
      its grid of centers. A maximum tangent depth is a pair of radius (tangent) lines,
      the lower at that depth and the upper at the top of the ground, the band XSLOPE's
      search keeps to.
    - A circular model without one goes out as its first circle: a grid collapsed to
      the circle's center and radius lines collapsed to its lowest point, which is how
      SLOPE/W analyzes one slip surface (section 3.2).

    The slice count, the minimum slip depth and the direction of slip go out in every
    case."""
    notes = []
    window = slope_data.get("search_window") or {}
    circular = bool(slope_data.get("circular"))
    circles = slope_data.get("circles") or []
    non_circ = slope_data.get("non_circ") or []
    coords = list(ground_surface.coords)
    gx0, gx1 = min(x for x, _ in coords), max(x for x, _ in coords)
    y_top = max(y for _, y in coords)

    def have(*keys):
        return all(window.get(k) is not None for k in keys)

    entry_exit = have("entry_x_min", "entry_x_max", "exit_x_min", "exit_x_max")
    box = have("center_box_x_min", "center_box_x_max", "center_box_y_min",
               "center_box_y_max")
    floor = window.get("max_tangent_depth")
    option = grid = radius = ee = slip = None

    def gpt(x):
        return (float(x), _y_on(ground_surface, float(x)))

    if not circular and non_circ:
        option = "FullySpecified"
        pts = [(float(p["X"]), float(p["Y"])) for p in non_circ]
        ext = _slip_ends(pts, ground_surface, domain_polygon) if len(pts) >= 2 else None
        if ext is None:
            ext = pts
            notes.append(
                "the non-circular surface was written as SLOPE/W's fully specified slip "
                "surface through its own points; an end could not be carried clear of "
                "the ground, where SLOPE/W looks for the surface's intersection with it")
        slip = [add_point(x, y) for x, y in ext]
        dropped = [k for k in ("entry_x_min", "center_box_x_min", "max_tangent_depth")
                   if window.get(k) is not None]
        notes.append(
            f"the non-circular surface ({len(pts)} points) was written as SLOPE/W's fully "
            f"specified slip surface, each end carried just past the ground, so GeoStudio "
            f"solves the same surface"
            + (". The search window's ranges were not written: a fully specified "
               "analysis searches nothing" if dropped else ""))
    elif circular and (entry_exit or box):
        if entry_exit:
            ranges = sorted([(float(window["entry_x_min"]), float(window["entry_x_max"])),
                             (float(window["exit_x_min"]), float(window["exit_x_max"]))])
            ee = [gpt(ranges[0][0]), gpt(ranges[0][1]), gpt(ranges[1][0]),
                  gpt(ranges[1][1])]
            if any(p[1] is None for p in ee):
                ee = None
                notes.append("the search window's entry and exit ranges reach past the "
                             "ground surface, so they were not written")
            if box:
                notes.append(
                    "the search window's center box was not written: SLOPE/W's entry and "
                    "exit search, which carries the window's entry and exit ranges, has "
                    "no grid of centers")
        else:
            option = "GridAndRadius"
            x_lo, x_hi = float(window["center_box_x_min"]), float(window["center_box_x_max"])
            y_lo, y_hi = float(window["center_box_y_min"]), float(window["center_box_y_max"])
            grid = [add_point(x_lo, y_hi), add_point(x_lo, y_lo), add_point(x_hi, y_lo)]
        if floor is not None or option == "GridAndRadius":
            if floor is None:
                floor = min(p["polygon"].bounds[1] for p in slope_data["polygons"])
                notes.append(
                    f"SLOPE/W's grid and radius search needs radius (tangent) lines, and "
                    f"the search window gives no maximum tangent depth, so they were "
                    f"written at the bottom of the model (y = {floor:g}) and the top of "
                    f"the ground (y = {y_top:g})")
            radius = [add_point(gx0, y_top), add_point(gx1, y_top),
                      add_point(gx0, float(floor)), add_point(gx1, float(floor))]
        if circles:
            notes.append(
                f"SLOPE/W's search was written from the search window; the "
                f"{'circle' if len(circles) == 1 else f'{len(circles)} circles'} on the "
                f"circles sheet, XSLOPE's starting "
                f"{'circle' if len(circles) == 1 else 'circles'} for a search, "
                f"{'was' if len(circles) == 1 else 'were'} not written")
    elif circular and circles:
        option = "GridAndRadius"
        c0 = circles[0]
        xo, yo, r = float(c0["Xo"]), float(c0["Yo"]), float(c0["R"])
        grid = [add_point(xo, yo) for _ in range(3)]
        radius = [add_point(xo, yo - r) for _ in range(4)]
        notes.append(
            f"the circle centered at ({xo:g}, {yo:g}) with radius {r:g} was written as "
            f"SLOPE/W's single slip surface: a grid of one center and radius lines "
            f"collapsed to the circle's lowest point"
            + (f". The other {len(circles) - 1} circle(s) on the circles sheet were not "
               f"written: a SLOPE/W analysis holds one search" if len(circles) > 1 else ""))

    body = []
    if option:
        body.append(f"<Option>{option}</Option>")
    body.append(f"<NumberOfSlicesPerSlip>{int(num_slices)}</NumberOfSlicesPerSlip>")
    if grid:
        body.append(f'<Grid PointUL="{grid[0]}" PointLL="{grid[1]}" PointLR="{grid[2]}" />')
    if radius:
        body.append(f'<Radius PointUL="{radius[0]}" PointUR="{radius[1]}" '
                    f'PointLL="{radius[2]}" PointLR="{radius[3]}" UsePoints="true" />')
    if ee:
        (a, b, c, d) = ee
        body.append(f'<EntryExit><LeftSideLeftPt X="{a[0]:.10g}" Y="{a[1]:.10g}" />'
                    f'<LeftSideRightPt X="{b[0]:.10g}" Y="{b[1]:.10g}" />'
                    f'<RightSideLeftPt X="{c[0]:.10g}" Y="{c[1]:.10g}" />'
                    f'<RightSideRightPt X="{d[0]:.10g}" Y="{d[1]:.10g}" /></EntryExit>')
    if right_facing is False:
        body.append("<DirectionOfSlip>RightToLeft</DirectionOfSlip>")
    if slip:
        body.append(f'<FullySpecifiedSlips Len="1"><FullySpecifiedSlip><ID>1</ID>'
                    f'<DataPoints Len="{len(slip)}">'
                    + "".join(f"<DataPoint>{i}</DataPoint>" for i in slip)
                    + "</DataPoints></FullySpecifiedSlip></FullySpecifiedSlips>")
    min_depth = window.get("min_slip_depth")
    if min_depth is not None and float(min_depth) > 0:
        body.append(f"<MinimumDepth>{float(min_depth):.10g}</MinimumDepth>")
        notes.append(
            f"the minimum slip depth ({float(min_depth):g}) was written as SLOPE/W's "
            f"minimum depth. XSLOPE measures it vertically, at the deepest slice, and "
            f"SLOPE/W's manual does not say how it measures its own")
    return ["      <SlipSurface>" + "".join(body) + "</SlipSurface>"], notes


def _export_strength(m, mat_id, polygons):
    """``(SlopeModel, [(tag, value), ...], notes, cohesion function or None)`` for one
    XSLOPE material.

    The reverse of :func:`_strength`. ``ratio`` is SLOPE/W's SHANSEP with a constant
    ratio, which has no minimum strength. ``hb`` is SLOPE/W's Hoek-Brown with the same
    sigma_ci, m_i, GSI and D, from which both programs derive m_b, s and a alike (Slope
    Stability Modeling, Equations 44 to 46). ``cp`` is Spatial Mohr-Coulomb with a
    cohesion function of elevation through (r_elev, c) and the bottom of the material:
    SLOPE/W follows such a two-point function as a straight line and holds its end
    values beyond it, which is ``cp`` exactly. The power curve has no SLOPE/W model.
    """
    name = m.get("name") or f"material {mat_id + 1}"
    opt = (m.get("option") or "").strip().lower()
    c, phi = float(m.get("c") or 0.0), float(m.get("phi") or 0.0)
    rate, r_elev = float(m.get("cp") or 0.0), float(m.get("r_elev") or 0.0)
    if opt == "elastic":
        return "Bedrock", [("CohesionPrime", c), ("PhiPrime", phi)], [], None
    if opt in ("mc", ""):
        return "MohrCoulomb", [("CohesionPrime", c), ("PhiPrime", phi)], [], None
    if opt == "ratio":
        notes = []
        if c > 0:
            notes.append(
                f"material '{name}' was written as SLOPE/W's SHANSEP model with ratio "
                f"{rate:g}. Its minimum strength c = {c:g} was not written, because "
                f"SHANSEP has none. Where c/p x sigma'_v is below {c:g}, SLOPE/W's "
                f"strength is lower than XSLOPE's.")
        return "SHANSEP", [("CohesionPrime", 0.0), ("PhiPrime", 0.0),
                           ("TauSigmaRatio", rate)], notes, None
    if opt == "cp" and not rate:
        # No rise with depth: an undrained strength c throughout.
        return "MohrCoulomb", [("CohesionPrime", c), ("PhiPrime", 0.0)], [], None
    if opt == "cp":
        bottoms = [p["polygon"].bounds[1] for p in polygons if p["mat_id"] == mat_id]
        y_bot = min(bottoms) if bottoms else r_elev
        span = max(1.0, max((p["polygon"].bounds[3] for p in polygons
                             if p["mat_id"] == mat_id), default=r_elev) - y_bot)
        y_low = min(y_bot, r_elev - 0.1 * span)
        fn = {"name": f"{name} strength",
              "points": [(y_low, c + rate * (r_elev - y_low)), (r_elev, c)]}
        return "MohrCoulombSpatial", [("SlopeCohesionModel", "Function"),
                                      ("CohesionPrime", c), ("PhiPrime", 0.0)], [], fn
    if opt == "hb":
        sci, gsi = m.get("hb_sci"), m.get("hb_gsi")
        mi, d = m.get("hb_mi"), m.get("hb_d")
        if sci is not None and gsi is not None and mi is not None:
            # SLOPE/W builds its strength curve from sigma_3 at the tensile strength
            # up to its maximum confining stress, half of sigma_ci by default (section
            # 4.10); written as that default.
            return "HoekBrown", [("UniaxialCompressiveStrength", float(sci)),
                                 ("IntactRockParam", float(mi)),
                                 ("GeologicalStrengthIndex", float(gsi)),
                                 ("DisturbanceFactor", float(d or 0.0)),
                                 ("MaxConfiningStress", 0.5 * float(sci)),
                                 ("IsHoekBrownDerivedCalc", "true")], [], None
        why = ("its sigma_ci, GSI or m_i is blank, so SLOPE/W's Hoek-Brown model could "
               "not be written. It")
    else:
        why = (f"SLOPE/W has no power-curve model, and the export does not write the "
               f"curve as SLOPE/W's shear-normal function (a table of points SLOPE/W "
               f"fits a spline through, which would only approximate it). It"
               if opt == "pow" else
               f"SLOPE/W has no equivalent of strength option '{opt}'. It")
    return "MohrCoulomb", [("CohesionPrime", c), ("PhiPrime", phi)], [
        f"material '{name}': {why} was written as Mohr-Coulomb with c = {c:g} and "
        f"phi = {phi:g}, which is not the same strength."], None


def _has_split(m):
    """True when an XSLOPE material weighs differently below the water table."""
    g_sat = m.get("gamma_sat")
    try:
        return g_sat is not None and abs(float(g_sat) - float(m.get("gamma") or 0.0)) > 1e-12
    except (TypeError, ValueError):
        return False


# A material's <StressStrain> children in the order SLOPE/W's own files write them, and
# the ones it writes as Missing="true" placeholders on every material.
_SS_ORDER = ("JointEffectiveCohesion", "UniaxialCompressiveStrength", "IntactRockParam",
             "GeologicalStrengthIndex", "DisturbanceFactor", "MaxConfiningStress",
             "IsHoekBrownDerivedCalc", "UseTensileStrength", "SlopeUseUnitWeightAboveWT",
             "SlopeCohesionModel", "CohesionFnNum", "UnitWeight", "CohesionPrime",
             "PhiPrime", "DrawdownCohesion", "DrawdownPhi", "DryWeight", "UnsatPhiB",
             "CTopOfLayer", "CRateOfIncrease", "TauSigmaRatio", "TensileStrength",
             "OCRatio")
_SS_PLACEHOLDERS = {"JointEffectiveCohesion", "IntactRockParam", "GeologicalStrengthIndex",
                    "DisturbanceFactor", "MaxConfiningStress", "TensileStrength",
                    "OCRatio"}


def _stress_strain_out(m, fields):
    """A material's <StressStrain> children, as SLOPE/W writes them.

    Its <UnitWeight> is the saturated weight. A different weight above the water
    table is <DryWeight>, switched on by <SlopeUseUnitWeightAboveWT>ConstantValue, in
    the order SLOPE/W's own Unit Weight Definition example writes them. The strength
    fields fill their own slots; the rest are SLOPE/W's placeholders."""
    vals = {"UseTensileStrength": "false"}
    gamma = float(m.get("gamma") or 0.0)
    if _has_split(m):
        vals.update(SlopeUseUnitWeightAboveWT="ConstantValue",
                    UnitWeight=float(m["gamma_sat"]), DryWeight=gamma)
    else:
        vals["UnitWeight"] = gamma
    vals.update(fields)
    out = []
    for tag in _SS_ORDER:
        if tag in vals:
            v = vals[tag]
            out.append(f"<{tag}>{v if isinstance(v, str) else f'{v:.10g}'}</{tag}>")
        elif tag in _SS_PLACEHOLDERS:
            out.append(f'<{tag} Missing="true" />')
    return "".join(out)


def export_gsz(slope_data, gsz_path, analysis_name="xslope", method=None,
               num_slices=None):
    """Write a model to a GeoStudio SLOPE/W project (.gsz).

    The inverse of :func:`gsz_to_slope_data`, and the counterpart of
    :func:`xslope.cad.export_dxf`: material zones become regions, materials become
    SLOPE/W materials, and a piezo line becomes a piezometric surface. The result is a
    single-analysis GeoStudio project.

    Parameters
    ----------
    slope_data : dict
        The model to write. Must be polygon-based (material zones); profile-line
        models have no region structure to map onto and are rejected.
    gsz_path : str
        Output .gsz path.
    analysis_name : str
        Name for the single analysis written into the file.
    method : str, optional
        The LEM method of the analysis, XSLOPE's name (``"spencer"``) or SLOPE/W's
        (``"Spencer"``). Default: the model's own (its ``lem_method``); a model that
        names none is written with SLOPE/W's default, Morgenstern-Price.
    num_slices : int, optional
        The number of slices. Default: the model's own, or XSLOPE's default of 40.

    Returns
    -------
    list of str
        Caveats — what did not survive the trip. Read them: a .gsz cannot carry
        everything xslope models.

    Notes
    -----
    What is written, and what is not, is in the docs page's export section. In
    short: the strength options (``hb`` as SLOPE/W's Hoek-Brown, ``cp`` as Spatial
    Mohr-Coulomb, ``ratio`` as SHANSEP; ``pow`` has no SLOPE/W model), phi_b and the
    suction cap, the water (a piezometric line, ru, or a seepage field as a spatial
    pore-pressure function), the loads, the reinforcement and piles, the tension crack,
    the method and slice count, and the surface: a non-circular surface as a fully
    specified slip surface, a search window as SLOPE/W's search, or the first circle as
    a single slip surface. Each thing that cannot cross is reported.

    A rapid drawdown model -- piezo lines 1 and 2, and d and psi on a Mohr-Coulomb
    material -- is written as SLOPE/W's staged rapid drawdown, the way SLOPE/W's own
    examples write one: the <IsRapidDrawdown> switch under the analysis's <Control>,
    both lines as piezometric surfaces (before drawdown first), and each d and psi as
    the <DrawdownCohesion> and <DrawdownPhi> (c_R, phi_R) that SLOPE/W converts back to
    them (:func:`_r_envelope`).

    A finite-element seepage field crosses as DATA, not as a model: its nodal pressures
    are written as SLOPE/W's spatial pore-pressure function (a set of discrete points
    GeoStudio interpolates between), with no SEEP/W analysis and no fabricated solution.

    Checked two ways: every tag path and the values of the tags that name a kind
    (method, type, option) are ones GeoStudio's own files use, and an exported model
    re-imported through this module's reader solves to the same factor of safety
    (test/gsz_roundtrip_check.py). The second goes through XSLOPE's own reader, so it
    cannot see an error the reader and the writer share. GeoStudio remains the only
    authority on its own format.
    """
    caveats = []
    polygons = slope_data.get("polygons") or []
    materials = slope_data.get("materials") or []
    if not polygons:
        raise ValueError(
            "Only polygon-based models can be exported to .gsz — this model has no "
            "material zones. (A profile-line model has no regions to map onto; build "
            "the zones first.)")
    if not materials:
        raise ValueError("This model has no materials to export.")

    gamma_water = require_gamma_water(slope_data, "GeoStudio export")
    try:
        _detect_units(gamma_water)
    except ValueError:
        caveats.append(
            f"the model's unit weight of water ({gamma_water:g}) matches neither "
            f"metric nor imperial — GeoStudio may read the units wrongly")

    method_out, notes = _export_method(slope_data, method)
    caveats.extend(notes)
    n_slices = num_slices if num_slices is not None else slope_data.get("num_slices")
    n_slices = int(n_slices) if n_slices else _XSLOPE_DEFAULT_SLICES

    # One shared point table, as GeoStudio expects: zones index into it, and so does
    # the piezometric surface.
    points, point_id = {}, {}
    def _point(xy):
        key = (round(xy[0], 9), round(xy[1], 9))
        if key not in point_id:
            point_id[key] = len(point_id) + 1
            points[point_id[key]] = key
        return point_id[key]

    regions = []
    for poly in polygons:
        ring = list(poly["polygon"].exterior.coords)[:-1]      # drop the repeat
        regions.append({"ids": [_point(xy) for xy in ring],
                        "mat": int(poly["mat_id"]) + 1})       # GeoStudio is 1-based

    # The piezometric surface does NOT live in the geometry. Its points go in the
    # analysis's own <DataPoints> list -- the local, self-contained one that carries X
    # and Y and is numbered from 1 -- and the surface indexes THAT. Writing geometry
    # point IDs here instead makes GeoStudio resolve them against an empty local list,
    # and the water table silently disappears.
    piezo_line = slope_data.get("piezo_line") or []
    piezo_ids = list(range(1, len(piezo_line) + 1))
    uses_piezo = any((m.get("u") or "none") == "piezo" for m in materials)
    if piezo_line and not uses_piezo:
        caveats.append("a piezo line is defined but no material uses it — written as "
                       "a piezometric surface anyway")

    # Needed to tell ponded water (which the piezo line already carries) from a real
    # surcharge, and to sit a surcharge's fill wedge on top of the ground.
    ground_surface = slope_data.get("ground_surface")
    domain_polygon = slope_data.get("domain_polygon")
    if ground_surface is None or getattr(ground_surface, "is_empty", True) \
            or domain_polygon is None:
        ground_surface, domain_polygon = build_ground_surface_from_polygons(polygons)
    right_facing = _export_facing(slope_data, ground_surface)

    # A finite-element seepage field. The MODEL behind it (mesh, conductivity functions,
    # boundary conditions) has no place in a SLOPE/W-only .gsz, and fabricating a SEEP/W
    # parent with invented properties and a pretended solution would be a lie in a file
    # format. But the PRESSURES do have a place: SLOPE/W's own documented spatial
    # pore-pressure input is a set of discrete (x, y, value) points that it interpolates
    # between -- GeoStudio's <Fn3D> with OutputType PressureHead, selected on the
    # analysis by <ResultInputInfo><Option>3DFunction</Option>. So the field crosses as
    # DATA, on xslope's own seepage nodes, at full resolution.
    #
    # Substituting a piezometric line would still be wrong (it MEANS hydrostatic pressure
    # beneath it, which is exactly the assumption a seepage run exists to avoid) and is
    # not done.
    seep_pts = []
    field_ponds = []        # the water SLOPE/W stands on the ground from the field
    other_u = sorted({(m.get("u") or "none") for m in materials} - {"none", "piezo"})
    if "seep" in other_u:
        mesh = slope_data.get("mesh") or {}
        nodes = mesh.get("nodes") if isinstance(mesh, dict) else None
        u_field = slope_data.get("seep_u")
        n_nodes = 0 if nodes is None else len(nodes)
        if nodes is not None and u_field is not None and len(u_field) == n_nodes > 0:
            # GeoStudio's water spatial function is a PRESSURE HEAD function in every
            # vendor file that defines one, so the pressures are divided through by the
            # unit weight of water written on the same analysis.
            seep_pts = [(float(nodes[i][0]), float(nodes[i][1]),
                         float(u_field[i]) / gamma_water) for i in range(n_nodes)]
            n_suction = sum(1 for _, _, z in seep_pts if z < 0.0)
            caveats.append(
                f"this model's pore pressure is a finite-element SEEPAGE FIELD. The "
                f"PRESSURES were written, as SLOPE/W's spatial pore-pressure function: "
                f"{len(seep_pts)} discrete points, one per node of xslope's seepage mesh, "
                f"carrying pressure head (u / {gamma_water:g}) for GeoStudio to "
                f"interpolate between. What did NOT cross is the seepage MODEL — there is "
                f"no SEEP/W analysis in this file, so the field cannot be re-solved or "
                f"its boundary conditions changed on the GeoStudio side; re-create the "
                f"seepage problem in SEEP/W if you need that. GeoStudio applies a spatial "
                f"function to every material in the analysis")
            if n_suction:
                with_phib = [m.get("name") for m in materials
                             if m.get("phi_b") is not None and (m.get("u") or "") == "seep"]
                caveats.append(
                    f"{n_suction} of those {len(seep_pts)} points are NEGATIVE (suction "
                    f"above the phreatic surface) and were written as they stand. Neither "
                    f"program counts suction in the effective normal stress; both credit "
                    f"it only through phi_b, "
                    + (f"which was written for {', '.join(repr(n) for n in with_phib)}"
                       if with_phib else
                       "and no material that reads the field has one"))
            if slope_data.get("seep_u2") is not None:
                caveats.append(
                    "this model carries a SECOND seepage field (rapid drawdown); only the "
                    "first was written. A .gsz analysis holds one water condition, so the "
                    "drawdown stage would have to be a second analysis, which xslope does "
                    "not write")
            if piezo_line and uses_piezo:
                caveats.append(
                    "both a piezo line and a seepage field feed pore pressure in this "
                    "model. GeoStudio picks ONE source per analysis, and the seepage field "
                    "was chosen — the piezometric surface is still written, but it is "
                    "inert unless you switch the analysis over to it")
            # SLOPE/W stands water on the ground from a spatial function, as it does
            # from a piezometric surface: on its own Spatial Function example, whose
            # model has no surcharge, its saved columns at the toe carry a surcharge of
            # 4.1 kPa where the function's pressure at the ground is 4.1 kPa. So the
            # reservoir the field implies is what GeoStudio derives, and is not written
            # again (seep_ponded_dload is the same derivation the import makes).
            for off in (None, 1e-6):
                try:
                    pond = seep_ponded_dload(ground_surface, mesh, u_field, gamma_water,
                                             offset=off)
                except Exception:
                    pond = []
                if pond:
                    field_ponds.append(pond)
        else:
            caveats.append(
                "THE FACTOR OF SAFETY WILL DIFFER: this model's materials take their pore "
                "pressure from a seepage field, but no solved field is loaded (the mesh "
                "or the nodal pressures are missing), so there was nothing to write — "
                "GeoStudio will open the model with NO pore pressure. Load the seepage "
                "solution and export again")
    # Ru. SLOPE/W's water option is one per analysis; Ru takes it where no material
    # reads a seepage field or a piezometric line.
    ru_mats = [k for k, m in enumerate(materials) if (m.get("u") or "") == "ru"]
    write_ru = bool(ru_mats) and not seep_pts and not uses_piezo
    if ru_mats and not write_ru:
        caveats.append(
            f"the ru of {', '.join(repr(materials[k].get('name')) for k in ru_mats)} was "
            f"not written: a SLOPE/W analysis takes its pore pressure from one source, and "
            f"this one takes it from the "
            f"{'seepage field' if seep_pts else 'piezometric surface'}, so GeoStudio "
            f"opens {'that material' if len(ru_mats) == 1 else 'those materials'} dry")
    elif write_ru:
        caveats.append(
            f"pore pressure from ru was written as SLOPE/W's Ru, per material: "
            + ", ".join(f"'{materials[k].get('name')}' {float(materials[k].get('ru') or 0):g}"
                        for k in ru_mats)
            + ". Both programs take u = ru times the weight of the soil above the slice "
              "base")
        if slope_data.get("dloads"):
            caveats.append(
                "SLOPE/W counts the surcharges and ponded water in the weight that Ru "
                "multiplies (Slope Stability Modeling, section 6.3); XSLOPE's ru uses the "
                "soil weight alone, so under the distributed loads SLOPE/W's pore "
                "pressure is higher than XSLOPE's")
    other_u = [u for u in other_u if u not in ("seep", "ru")]
    if other_u:
        caveats.append(
            f"pore pressure from {', '.join(repr(u) for u in other_u)} is not written "
            f"— GeoStudio will open the model with no pore pressure from that source")

    # 'elastic' HAS a SLOPE/W equivalent — the impenetrable Bedrock model, written below
    # — so it is not among the models that have no equivalent.
    elastic_names = [m.get("name") or "?" for m in materials
                     if (m.get("option") or "") == "elastic"]
    if elastic_names:
        caveats.append(
            f"elastic material(s) {', '.join(repr(n) for n in elastic_names)} were "
            f"written as GeoStudio's impenetrable Bedrock — a slip surface cannot enter "
            f"them, which is xslope's elastic behavior")
    # Each material's SLOPE/W model and strength fields (see _export_strength); written
    # in the <Materials> block below. A cp material's cohesion function is numbered here.
    strength_out, cohesion_fns = [], []
    for k, m in enumerate(materials):
        model, fields, notes, fn = _export_strength(m, k, polygons)
        fields = list(fields)
        if fn is not None:
            cohesion_fns.append(fn)
            fields.append(("CohesionFnNum", float(len(cohesion_fns))))
        strength_out.append((model, fields))
        caveats.extend(notes)

    # Unsaturated strength (Slope Stability Modeling, section 4.16, Equation 55). A
    # material's phi_b is SLOPE/W's <UnsatPhiB>, which its own files carry on
    # Mohr-Coulomb materials; the suction cap is a setting of the piezometric surface
    # (<CapSuction>, <MaxSuction>), so it is one per surface.
    phib_out, phib_left = [], []
    for k, m in enumerate(materials):
        pb = m.get("phi_b")
        if pb is None or not float(pb) > 0:
            continue
        if strength_out[k][0] == "MohrCoulomb":
            strength_out[k][1].append(("UnsatPhiB", float(pb)))
            phib_out.append(k)
        elif (m.get("option") or "").strip().lower() in ("hb", "pow"):
            phib_left.append(m.get("name"))
    if phib_left:
        caveats.append(
            f"the phi_b of {', '.join(repr(n) for n in phib_left)} was not written: "
            f"SLOPE/W's own files carry phi_b on Mohr-Coulomb materials only, so "
            f"GeoStudio credits no suction there")
    cap_mats = [k for k in phib_out if (materials[k].get("u") or "") == "piezo"]
    caps = {materials[k].get("s_cap") for k in cap_mats}
    cap = None
    if piezo_ids and cap_mats:
        given = sorted(float(c) for c in caps if c is not None)
        if given:
            cap = given[0]
        if len(caps) > 1:
            listed = ", ".join(
                f"'{materials[k].get('name')}' "
                + ("none" if materials[k].get("s_cap") is None
                   else f"{float(materials[k].get('s_cap')):g}")
                for k in cap_mats)
            caveats.append(
                f"the materials that read the piezometric line have different suction "
                f"caps ({listed}). SLOPE/W holds one cap per piezometric surface, so the "
                f"lowest, {cap:g}, was written; where a material's cap is higher, or it "
                f"has none, SLOPE/W's strength is lower than XSLOPE's")
    left_caps = [materials[k].get("name") for k, m in enumerate(materials)
                 if m.get("s_cap") is not None and k not in cap_mats and k in phib_out]
    if left_caps:
        caveats.append(
            f"the suction cap (s_cap) of {', '.join(repr(n) for n in left_caps)} was not "
            f"written: SLOPE/W caps suction on a piezometric surface, and "
            f"{'this material does' if len(left_caps) == 1 else 'these materials do'} "
            f"not read one, so GeoStudio's suction there is uncapped")
    if phib_out:
        caveats.append(
            f"phi_b was written as SLOPE/W's unsaturated friction angle on "
            + ", ".join(f"'{materials[k].get('name')}' ({float(materials[k]['phi_b']):g})"
                        for k in phib_out)
            + (f", with the piezometric surface's suction cap at {cap:g}"
               if cap is not None else ""))

    # A rapid drawdown. XSLOPE's takes the water before and after drawdown as piezo
    # lines 1 and 2 and a K_c = 1 envelope (d, psi) on each Mohr-Coulomb material that
    # does not drain; SLOPE/W's staged rapid drawdown takes two piezometric surfaces
    # and an R envelope (c_R, phi_R), which it converts to the same (d, psi). An XSLOPE
    # file records no analysis type, so a model carrying both lines and the envelope is
    # written as a staged rapid drawdown, and the caveat says so.
    piezo_line2 = slope_data.get("piezo_line2") or []
    drawdown = [k for k, m in enumerate(materials)
                if (m.get("option") or "mc").strip().lower() == "mc"
                and (float(m.get("d") or 0.0) or float(m.get("psi") or 0.0))]
    rapid = (len(piezo_line) >= 2 and len(piezo_line2) >= 2 and bool(drawdown)
             and not seep_pts)
    drawdown_out = []
    if rapid:
        for k in drawdown:
            m = materials[k]
            name = m.get("name") or f"material {k + 1}"
            d, psi = float(m.get("d") or 0.0), float(m.get("psi") or 0.0)
            c, phi = float(m.get("c") or 0.0), float(m.get("phi") or 0.0)
            r = _r_envelope(d, psi, phi)
            if r is None:
                caveats.append(
                    f"material '{name}': d = {d:g}, psi = {psi:g} with phi' = {phi:g} "
                    f"has no R envelope SLOPE/W's conversion gives back, so its drawdown "
                    f"strengths were not written and GeoStudio will treat it as "
                    f"free-draining")
                continue
            c_r, phi_r = r
            strength_out[k][1].extend([("DrawdownCohesion", c_r), ("DrawdownPhi", phi_r)])
            drawdown_out.append(f"'{name}' d = {d:g}, psi = {psi:g} -> c_R = {c_r:.4g}, "
                                f"phi_R = {phi_r:.3g}")
            # SLOPE/W's own check on an undrained material (Slope Stability Modeling,
            # sec. 9.3): c_R above c' and phi_R below phi'.
            if not (c_r > c and phi_r < phi):
                caveats.append(
                    f"material '{name}' was written with c_R = {c_r:.4g} and phi_R = "
                    f"{phi_r:.3g}. SLOPE/W checks that a soil's c_R is above its c' "
                    f"({c:g}) and its phi_R below its phi' ({phi:g}), so GeoStudio may "
                    f"refuse to solve it. XSLOPE has no such rule")
        # SLOPE/W tells the two surfaces apart by elevation, not by order.
        p1 = list(piezo_line)
        high, _low, crossing = _before_after(p1, list(piezo_line2))
        if crossing is not None or high is not p1:
            caveats.append(
                "piezo line 2 stands above line 1"
                + (f" near x = {crossing:g}" if crossing is not None else "")
                + ". SLOPE/W takes the higher of its two piezometric surfaces as the "
                  "water before drawdown, so check the two in GeoStudio")
        caveats.append(
            "this model was written as SLOPE/W's staged rapid drawdown (Duncan, Wright "
            "and Wong 1990): piezo line 1 as the piezometric surface before drawdown, "
            "line 2 as the one after, and the d and psi of each material that does not "
            "drain as the R envelope that SLOPE/W converts back to the same d and psi"
            + (f" ({'; '.join(drawdown_out)})" if drawdown_out else "")
            + ". An XSLOPE file does not say whether a model is to be run as a rapid "
              "drawdown, so the export writes one whenever the model has both lines "
              "and a d and psi. To solve it in GeoStudio as an ordinary analysis, turn "
              "its rapid drawdown off there")
        # GeoStudio derives the lowered pool from the lower surface, as XSLOPE's
        # automatic water loads do. A stage-2 load that is anything else has no place
        # in the file: SLOPE/W applies one set of surcharges in every stage.
        ponded2 = material_above_ground_dload(ground_surface, piezo_line2, gamma_water)
        extra2 = [b for b in (slope_data.get("dloads2") or [])
                  if not all(abs(p["Normal"] - _dload_pressure_at(ponded2, p["X"]))
                             <= 1e-6 * max(1.0, abs(p["Normal"])) for p in b)]
        if extra2:
            caveats.append(
                f"{len(extra2)} distributed load(s) after drawdown (the dloads (2) "
                f"sheet) were not written: SLOPE/W's staged rapid drawdown applies the "
                f"same surcharges in every stage, so only those before drawdown were "
                f"written")
    else:
        unused = []
        if drawdown:
            unused.append(
                f"the d and psi of {', '.join(repr(materials[k].get('name')) for k in drawdown)}")
        if len(piezo_line2) >= 2:
            unused.append("piezo line 2")
        if (slope_data.get("dloads2") or []) and str(
                slope_data.get("water_loads") or "").lower() == "manual":
            unused.append("the distributed loads after drawdown (the dloads (2) sheet)")
        if unused:
            have = [n for n, ln in (("line 1", piezo_line), ("line 2", piezo_line2))
                    if len(ln) >= 2]
            if seep_pts or any((m.get("u") or "") == "seep" for m in materials):
                why = ("this model's water is a seepage field, and SLOPE/W's staged "
                       "rapid drawdown takes the water before and after drawdown as two "
                       "piezometric surfaces")
            elif len(have) < 2:
                why = ("SLOPE/W's staged rapid drawdown takes the water before and "
                       "after drawdown as piezo lines 1 and 2, and this model has "
                       + (f"only {have[0]}" if have else "neither"))
            else:
                why = (f"only a rapid drawdown reads "
                       f"{'it' if unused == ['piezo line 2'] else 'them'}, and no "
                       f"Mohr-Coulomb material in this model carries d and psi")
            caveats.append(f"{' and '.join(unused)} "
                           f"{'was' if unused == ['piezo line 2'] else 'were'} not "
                           f"written: {why}")

    # SLOPE/W's phreatic correction is one switch on the analysis, for every
    # piezometric surface in it; XSLOPE's is a Type on each piezo line.
    switches = []
    phreatic = bool(slope_data.get("piezo_phreatic"))
    if piezo_ids and phreatic:
        switches.append("IsPiezPhreatic")
        spans = _line_on_ground(piezo_line, ground_surface)
        if spans:
            caveats.append(
                "SLOPE/W's phreatic correction was switched on for the piezometric "
                "surface. SLOPE/W leaves the head uncorrected where the line runs along "
                "the ground surface ("
                + ", ".join(f"x = {a:g} to {b:g}" for a, b in spans)
                + "), where XSLOPE corrects it, so SLOPE/W's pore pressure is higher "
                  "there")
    if rapid and phreatic != bool(slope_data.get("piezo_phreatic2")):
        caveats.append(
            f"piezo line 1 is {'' if phreatic else 'not '}phreatic and line 2 is "
            f"{'' if slope_data.get('piezo_phreatic2') else 'not '}. SLOPE/W's "
            f"phreatic correction is one switch for both surfaces, so it was written "
            f"{'on' if phreatic else 'off'} for both, as line 1 has it")
    if rapid:
        switches.append("IsRapidDrawdown")

    # A unit weight below the water table. SLOPE/W's <UnitWeight> is the saturated
    # weight, and a separate one above the water table is its <DryWeight> under the
    # <SlopeUseUnitWeightAboveWT> switch: XSLOPE's gamma_sat and gamma.
    split = [f"'{m.get('name')}' {float(m['gamma']):g} above and "
             f"{float(m['gamma_sat']):g} below" for m in materials if _has_split(m)]
    if split:
        caveats.append(
            f"{'this material has' if len(split) == 1 else 'these materials have'} a "
            f"different unit weight below the water table: {'; '.join(split)}. Each was "
            f"written as SLOPE/W's unit weight (below) and its separate unit weight above "
            f"the water table, which SLOPE/W splits where the pore pressure turns "
            f"negative")

    # Not exported. A .gsz material's TensileStrength is SLOPE/W's own limit
    # equilibrium tension limit, and the export has not been checked against how
    # SLOPE/W applies it, so XSLOPE's t_cut (the FEM's tensile cap, and the limit
    # equilibrium tension cutoff's cap when that is on) is dropped and reported.
    if any(m.get("t_cut") is not None for m in materials):
        caveats.append(
            "a tensile strength (t_cut) is set on one or more materials — it was NOT "
            "written to the SLOPE/W file"
            + ("; the model's limit equilibrium tension cutoff is on, and the SLOPE/W "
               "file gives these materials no tension limit"
               if slope_data.get("tension_cutoff") else ""))

    # Distributed loads. Two very different cases hide behind one xslope key:
    #
    #  * PONDED WATER. GeoStudio has no ponded-water object -- it DERIVES the reservoir,
    #    and the load it puts on the slope, from the piezometric surface or from the
    #    spatial function's pressure at the ground. So the load is already carried by
    #    the water we wrote. Re-creating it as a surcharge would DOUBLE-COUNT the water.
    #  * A REAL SURCHARGE. GeoStudio's <Surcharge> is a wedge of fill between a drawn
    #    line and the ground, and its <Pressure> is the fill's unit weight
    #    (_surcharges_out).
    # A piezometric line's ponding is matched to round-off; one recovered from the
    # field, to a thousandth of its peak (the field is sampled a little below the
    # ground, as the import samples it).
    ponds = [(pond, 1e-6) for pond in
             ([material_above_ground_dload(ground_surface, piezo_line, gamma_water)]
              if piezo_ids and not seep_pts else []) if pond]
    ponds += [(pond, 1e-3) for pond in field_ponds]
    blocks = list(slope_data.get("dloads") or [])
    dirs = list(slope_data.get("dload_dirs") or [])
    dirs += ["normal"] * (len(blocks) - len(dirs))

    def _is_pond(block):
        for pond, frac in ponds:
            tol = frac * max(1.0, max(abs(p["Normal"]) for b in pond for p in b))
            if all(abs(p["Normal"] - _dload_pressure_at(pond, p["X"])) <= tol
                   for p in block):
                return True
        return False

    keep = [(b, d) for b, d in zip(blocks, dirs) if not _is_pond(b)]
    n_ponds = len(blocks) - len(keep)
    source = ("the spatial pore-pressure function's pressure at the ground" if seep_pts
              else "the piezometric surface")
    if n_ponds:
        caveats.append(
            f"the ponded water ({n_ponds} distributed load(s)) was NOT written as a load, "
            f"and must not be re-created: GeoStudio derives the reservoir and its "
            f"pressure on the slope from {source}, which was written. Adding it by hand "
            f"would count the water twice")
    elif ponds and str(slope_data.get("water_loads") or "").lower() == "auto":
        caveats.append(
            f"this model takes its water loads automatically (Water loads = auto on the "
            f"main sheet), so the reservoir was never a distributed load to write: "
            f"GeoStudio derives the water's weight from {source}, the same way xslope "
            f"does. Do not add it as a surcharge")

    # Edges. GeoStudio draws a region from its <Lines>, not from its point list, so a
    # file without them opens with nothing visible. Each region ring contributes its
    # consecutive pairs; an edge shared by two regions is written once.
    edges, edge_id = {}, {}
    for r in regions:
        ring = r["ids"]
        for a, b in zip(ring, ring[1:] + ring[:1]):
            key = (min(a, b), max(a, b))
            if key not in edge_id:
                edge_id[key] = len(edge_id) + 1
                edges[edge_id[key]] = (a, b)

    xs = [p[0] for p in points.values()]
    ys = [p[1] for p in points.values()]
    mx = max((max(xs) - min(xs)) * 0.1, 1.0)
    my = max((max(ys) - min(ys)) * 0.1, 1.0)
    x0, x1 = min(xs) - mx, max(xs) + mx
    y0, y1 = min(ys) - my, max(ys) + my
    unit_system = "Metric" if abs(gamma_water - _GAMMA_W_METRIC) < 1.0 else "Imperial"
    # The drawing scale relates model units to the printed page. GeoStudio's page is in
    # inches, so the model unit -> inch factor differs by system (m: 39.37, ft: 12).
    per_inch = 39.3701 if unit_system == "Metric" else 12.0
    # Pick a round scale that lands the model on a page about 10 inches wide.
    scale = max(1.0, round((x1 - x0) * per_inch / 10.0, -1)) if (x1 - x0) else 200.0

    # The analysis-local point list. The piezometric surfaces, surcharges, reinforcement,
    # line loads, the tension crack and the slip surface all index into it.
    local_pts = list(piezo_line)                        # numbered 1..n

    def _local(x, y):
        local_pts.append((float(x), float(y)))
        return len(local_pts)
    # A rapid drawdown's second surface, the water after drawdown, follows the first.
    piezo2_ids = []
    if rapid:
        local_pts += list(piezo_line2)
        piezo2_ids = list(range(len(piezo_line) + 1, len(local_pts) + 1))
    gamma_s = gamma_water or 1.0
    sc_out = []
    for line, direction in _surcharges_out([b for b, _ in keep], [d for _, d in keep],
                                           ground_surface, gamma_s):
        sc_out.append(([_local(x, y) for x, y in line], direction))

    # Reinforcement. The products live at the top level and are shared; the LINES live on
    # the analysis and index the local point list, like everything else under <Entry>.
    products, reinf_lines, tangent, tiebacks = [], [], [], []
    all_reinf = list(slope_data.get("reinforcement_lines") or [])
    companions = _shear_companions(all_reinf)          # shear line -> its bar
    shear_of = {bar: float(all_reinf[s].get("t_max") or 0.0)
                for s, bar in companions.items()}
    for i, r in enumerate(all_reinf):
        if i in companions:
            continue                     # written as its bar's <Shear>
        product, notes = _reinforcement_out(r, gamma_water, shear=shear_of.get(i),
                                            ground_surface=ground_surface)
        caveats.extend(n for n in notes if isinstance(n, str))
        tangent += [n[1:] for n in notes if not isinstance(n, str) and n[0] == "tangent"]
        tiebacks += [n[1] for n in notes if not isinstance(n, str) and n[0] == "tieback"]
        products.append(product)
        a = _local(r["x1"], r["y1"])
        reinf_lines.append((len(products), a, _local(r["x2"], r["y2"])))
    if tiebacks:
        caveats.append(
            f"reinforcement {', '.join(repr(t) for t in tiebacks)} "
            f"{'is a tieback' if len(tiebacks) == 1 else 'are tiebacks'}. GeoStudio has "
            f"no tieback type, so {'it was' if len(tiebacks) == 1 else 'they were'} "
            f"written as {'an anchor' if len(tiebacks) == 1 else 'anchors'}, bonded over "
            f"the bond length at the buried end, and {'it imports' if len(tiebacks) == 1 else 'they import'} "
            f"back as {'an anchor' if len(tiebacks) == 1 else 'anchors'}")
    if tangent:
        caveats.append(_tangent_note(tangent))
    if reinf_lines:
        caveats.append(
            f"{len(reinf_lines)} reinforcement line(s) written, each applying its force "
            f"where the slip surface crosses it (SLOPE/W's Concentrated force "
            f"distribution). GeoStudio quotes capacity per element with an out-of-plane "
            f"spacing; xslope's are already per unit width, so they are written with a "
            f"spacing of 1")
    n_piles = 0
    for p in (slope_data.get("pile_lines") or []):
        product, notes = _pile_out(p, right_facing)
        caveats.extend(notes)
        if product is None:
            continue
        products.append(product)
        a = _local(p["x1"], p["y1"])
        reinf_lines.append((len(products), a, _local(p["x2"], p["y2"])))
        n_piles += 1
    if n_piles:
        caveats.append(
            f"{n_piles} pile(s) written as SLOPE/W piles whose shear force, H, acts "
            f"perpendicular to the pile where the slip surface crosses it, as XSLOPE's "
            f"does")

    # Line loads. The point is a local DataPoint; the direction is a trend/plunge pair.
    load_pts = []
    for ll in (slope_data.get("line_loads") or []):
        trend, plunge = _line_load_out(ll)
        load_pts.append((_local(ll["x"], ll["y"]), float(ll.get("P") or 0.0), trend,
                         plunge))
        if plunge < 0:
            caveats.append(
                f"line load {ll.get('label') or ''!r} points UPWARD "
                f"({ll.get('angle')} degrees); GeoStudio's plunge is measured below "
                f"horizontal, so it was written as {plunge:g} — check it")
    if load_pts:
        caveats.append(f"{len(load_pts)} line load(s) written")

    # The tension crack (Slope Stability Modeling, section 3.10): SLOPE/W's crack line
    # under the crest, at the crack's depth, with the fraction of it full of water.
    crack_ids, crack_pct = [], 0.0
    depth = float(slope_data.get("tcrack_depth") or 0.0)
    if depth > 0:
        water = float(slope_data.get("tcrack_water") or 0.0)
        crack_pct = min(1.0, max(0.0, water / depth))
        line, (cx0, cx1) = _crack_line_out(ground_surface, depth, right_facing)
        crack_ids = [_local(x, y) for x, y in line]
        note = (f"the tension crack ({depth:g} deep"
                + (f", {water:g} of water" if water > 0 else "")
                + f") was written as SLOPE/W's tension crack line, {depth:g} below the "
                  f"ground under the crest (x = {cx0:g} to {cx1:g})"
                + (f", {100 * crack_pct:g}% full of water" if water > 0 else "")
                + ". SLOPE/W discards the columns above that line, which ends a slip "
                  "surface at the crack as XSLOPE does for a surface that enters behind "
                  "the crest; for one that enters on the slope face below it, SLOPE/W "
                  "has no crack and XSLOPE's crack still applies, unless it is under "
                  "standing water")
        if water > depth:
            note += (f". The crack's water ({water:g}) is deeper than the crack, so it "
                     f"was written as full")
        if right_facing is None:
            note += (". Which way the slope faces could not be told, so the line runs "
                     "under the whole ground, and SLOPE/W also discards the columns "
                     "near the toe that lie above it")
        caveats.append(note)

    # The slip surface: SLOPE/W's search or surface, the slice count and the direction.
    slip_lines, notes = _slip_surface_out(slope_data, ground_surface, domain_polygon,
                                          right_facing, n_slices, _local)
    caveats.extend(notes)
    if depth > 0 and (slope_data.get("circular") and slope_data.get("circles")
                      or not slope_data.get("circular") and slope_data.get("non_circ")):
        # Where the model's own surface meets XSLOPE's crack and where it leaves the
        # ground: SLOPE/W's crack line must hold the first and not the second.
        from .slice import AT_CRACK, _failure_surface_and_crack
        from .tension_cutoff import standing_water
        circ = slope_data["circles"][0] if slope_data.get("circular") else None
        try:
            ok, res, end = _failure_surface_and_crack(
                ground_surface, bool(circ), circle=circ,
                non_circ=None if circ else slope_data["non_circ"], tcrack_depth=depth,
                pools=standing_water(slope_data))
        except Exception:
            ok = False
        if ok and end == AT_CRACK and right_facing is not None:
            cut, far = (res[0], res[1]) if right_facing else (res[1], res[0])
            tol = 1e-6 * max(1.0, abs(cx1 - cx0))
            if not (cx0 - tol <= cut <= cx1 + tol) or (cx0 + tol < far < cx1 - tol):
                caveats.append(
                    f"on the model's own surface XSLOPE's crack is at x = {cut:g}, which "
                    f"SLOPE/W's crack line (x = {cx0:g} to {cx1:g}) does not reproduce; "
                    f"SLOPE/W's answer on it will differ")

    # Probabilistic standard deviations, the reverse of the import mapping. SLOPE/W keeps
    # them on the ANALYSIS as modifiers of the DEVIATION from the applied value, so an
    # xslope sigma is written as Normal(Mean=0,SD=sigma) against the material's ID.
    prob_mods, prob_dropped = [], []
    for i, m in enumerate(materials, start=1):
        elastic = (m.get("option") or "") == "elastic"
        undrained = (m.get("option") or "") in ("ratio", "cp")
        for field, tag in (("sigma_gamma", "Applied.UnitWeight"),
                           ("sigma_c", "Applied.EffectiveCohesion"),
                           ("sigma_phi", "Applied.EffectivePhi")):
            sigma = float(m.get(field) or 0.0)
            if sigma <= 0:
                continue
            if elastic and field != "sigma_gamma":
                # Written as Bedrock, which has no strength to vary.
                prob_dropped.append(f"'{m.get('name')}' {field} (elastic -> Bedrock)")
                continue
            if undrained and field != "sigma_gamma":
                # SHANSEP and Spatial Mohr-Coulomb have no effective c or phi to vary.
                prob_dropped.append(f"'{m.get('name')}' {field} (no SLOPE/W "
                                    f"equivalent for option {m.get('option')})")
                continue
            prob_mods.append((i, tag, sigma))
        for field in ("sigma_cp", "sigma_d", "sigma_psi"):
            if float(m.get(field) or 0.0) > 0:
                prob_dropped.append(f"'{m.get('name')}' {field} (no SLOPE/W equivalent)")
    sample_lines = []
    if prob_mods:
        from .reliability import MC_DEFAULT_SAMPLES
        sample_lines = ['      <SampleSettings>',
                        '        <Type>Probabilistic</Type>',
                        f'        <NumMonteCarloTrials>{MC_DEFAULT_SAMPLES}</NumMonteCarloTrials>',
                        f'        <ProbabilisticModifiers Len="{len(prob_mods)}">']
        for mid, tag, sigma in prob_mods:
            sample_lines += [
                '          <Modifier>',
                f'            <Key>Materials[{mid}].{tag}</Key>',
                f'            <Entry Function="Normal(Mean=0,SD={sigma:.10g})" />',
                '          </Modifier>']
        sample_lines += ['        </ProbabilisticModifiers>', '      </SampleSettings>']
        caveats.append(
            f"{len(prob_mods)} standard deviation(s) written as a PROBABILISTIC SLOPE/W "
            f"analysis ({MC_DEFAULT_SAMPLES} Monte Carlo trials). They are written "
            f"normal, uncorrelated and untruncated — xslope states no correlation or "
            f"sampling bounds, which SLOPE/W can carry")
    if prob_dropped:
        caveats.append(
            f"standard deviation(s) not written: {', '.join(prob_dropped)}")

    if slope_data.get("joint_lines"):
        caveats.append(
            "the joints were not written: they belong to XSLOPE's finite element "
            "analysis, which a SLOPE/W analysis does not run")

    now = datetime.datetime.now()

    L = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
         '<GSIData Version="11.11" AppVersion="25.2.1.4">',
         f'  <FileInfo FileVersion="11.11" AppVersion="25.2.1.4" '
         f'Title="{_xml_escape(analysis_name)}" Comments="Exported by xslope." '
         f'Author="xslope" LastAuthor="xslope" RevNumber="1" '
         f'Date="{now:%d/%m/%Y}" Time="{now:%I:%M:%S %p}" />',
         '  <Analyses Len="1">',
         '    <Analysis>',
         '      <ID>1</ID>',
         f'      <Name>{_xml_escape(analysis_name)}</Name>',
         '      <Kind>SLOPE/W</Kind>',
         f'      <Method>{_xml_escape(method_out)}</Method>',
         '      <GeometryId>1</GeometryId>',
         *sample_lines,
         # GeoStudio writes all three of these on every analysis. They are not decoration:
         # <ComputedPhysics> is how it knows this analysis SOLVES slope stability. Without
         # it the file opens, the geometry draws and the materials are named and coloured
         # -- but there is no physics attached to them, so the material Properties button
         # is greyed out and the strengths cannot be seen or edited. It looks like the
         # strengths were lost, and nothing says otherwise.
         '      <TimeIncrements>',
         '        <Duration Missing="true" />',
         '        <TimeSteps Len="1"><TimeStep Save="true" /></TimeSteps>',
         '      </TimeIncrements>',
         '      <IterationControls Len="1">',
         '        <IterationControl>',
         '          <Key>SlopeStability</Key>',
         '          <Entry MaxIterations="100" MaxReviewIterations="10" />',
         '        </IterationControl>',
         '      </IterationControls>',
         '      <ComputedPhysics SlopeStability="true" />',
         '    </Analysis>',
         '  </Analyses>',
         # The view window, in engineering coordinates, and the declared unit system.
         # Without these GeoStudio has no canvas extent to draw the model into.
         '  <Coordinates>',
         f'    <EngCoords HorzScale="{scale:.6g}" VertScale="{scale:.6g}" '
         f'XPageLeft="{x0:.6g}" XPageRight="{x1:.6g}" '
         f'YPageBottom="{y0:.6g}" YPageTop="{y1:.6g}" '
         f'XPageOrg="{-x0:.6g}" YPageOrg="{-y0:.6g}" '
         f'MaxSnapDist="20" UnitSystem="{unit_system}" LockScales="false" />',
         f'    <PageCoords Units="in" PageWidth="{(x1-x0)/scale*per_inch:.6g}" '
         f'PageHeight="{(y1-y0)/scale*per_inch:.6g}" PageXOrg="0" PageYOrg="0" />',
         '  </Coordinates>']
    # The functions: the seepage field, as GeoStudio's spatial function, and each cp
    # material's cohesion against elevation. They live at the top level beside the
    # material functions -- not on the analysis -- and the analysis points at the
    # spatial function by GGID from its WaterItem. A function's <Elements>/<Nodes>, the
    # mesh SLOPE/W interpolates on, are omitted, as in SLOPE/W's own points-only
    # functions: SLOPE/W constructs its surface through the points (Slope Stability
    # Modeling, section 6.5).
    if seep_pts or cohesion_fns:
        L.append('  <Functions>')
    if seep_pts:
        L.append('    <Func3Ds Len="1">')
        L.append('      <Fn3D>')
        L.append('        <ID>1</ID>')
        L.append('        <Name>xslope seepage field</Name>')
        L.append('        <OutputType>PressureHead</OutputType>')
        L.append('        <Model>LinearInterpolation</Model>')
        L.append(f'        <Points Len="{len(seep_pts)}">')
        for x, y, z in seep_pts:
            L.append(f'          <Points_ X="{x:.10g}" Y="{y:.10g}" Z="{z:.10g}" />')
        L.append('        </Points>')
        L.append('      </Fn3D>')
        L.append('    </Func3Ds>')
    if cohesion_fns:
        L.append('    <Material><StressStrain>')
        L.append(f'      <CohesionFns Len="{len(cohesion_fns)}">')
        for i, fn in enumerate(cohesion_fns, start=1):
            L.append(f'        <CohesionFn><ID>{i}</ID>'
                     f'<Name>{_xml_escape(fn["name"])}</Name>'
                     f'<Function>{_COHESION_FN_Y}</Function>'
                     f'<Points Len="{len(fn["points"])}">'
                     + "".join(f'<Point X="{y:.10g}" Y="{c:.10g}" />'
                               for y, c in fn["points"])
                     + '</Points></CohesionFn>')
        L.append('      </CohesionFns>')
        L.append('    </StressStrain></Material>')
    if seep_pts or cohesion_fns:
        L.append('  </Functions>')
    L += ['  <Geometries Len="1">',
         '    <Geometry><Name>2D Geometry</Name>',
         f'      <Points Len="{len(points)}">']
    for pid in sorted(points):
        x, y = points[pid]
        L.append(f'        <Point ID="{pid}" X="{x:.10g}" Y="{y:.10g}" Pinned="true" />')
    L.append('      </Points>')
    L.append(f'      <Lines Len="{len(edges)}">')
    for lid in sorted(edges):
        a, b = edges[lid]
        L.append(f'        <Line><ID>{lid}</ID><PointID1>{a}</PointID1>'
                 f'<PointID2>{b}</PointID2></Line>')
    L.append('      </Lines>')
    L.append(f'      <Regions Len="{len(regions)}">')
    for i, r in enumerate(regions, start=1):
        L.append(f'        <Region><ID>{i}</ID>'
                 f'<PointIDs>{",".join(str(j) for j in r["ids"])}</PointIDs>'
                 f'<Mesh Pattern="Unstructured Mixed Elements" /></Region>')
    L.append('      </Regions>')
    # No <Window>: Base/Zoom are GeoStudio's saved scroll position in its own screen
    # units, which we cannot compute from a model. Omitting it lets GeoStudio pick its
    # own view; writing a guess left the model off-center with the axes in shot.
    L.append('    </Geometry>')
    L.append('  </Geometries>')

    # Carry xslope's own material colours across, so the zones are visually
    # distinguishable in GeoStudio instead of all landing on its default yellow.
    from .plot import get_material_color

    L.append(f'  <Materials Len="{len(materials)}">')
    for i, m in enumerate(materials, start=1):
        try:
            rgb = get_material_color(i - 1)                 # tab10, 0-based mat_id
            r8, g8, b8 = (int(round(255 * c)) for c in rgb[:3])
        except Exception:
            r8 = g8 = b8 = 200
        # Shaped exactly like one GeoStudio writes. The Missing="true" placeholders are
        # how it records "this parameter is not set" -- they are part of a well-formed
        # StressStrain block, not noise, and it writes them on every material.
        slope_model, fields = strength_out[i - 1]
        L.append(
            f'    <Material><ID>{i}</ID><Color>RGB=({r8},{g8},{b8})</Color>'
            f'<Name>{_xml_escape(m.get("name") or f"material {i}")}</Name>'
            f'<SlopeModel>{slope_model}</SlopeModel>'
            f'<StressModel>MohrCoulomb</StressModel>'
            f'<StressStrain>' + _stress_strain_out(m, fields)
            + f'</StressStrain></Material>')
    L.append('  </Materials>')

    # The reinforcement PRODUCT library, shared across analyses (the lines that use it
    # live on the StabilityItem), in the order SLOPE/W's own files write the fields. An
    # anchor is GeoStudio's default type, which its files write with no <Type>.
    if products:
        L.append(f'  <Reinforcements Len="{len(products)}">')
        for i, p in enumerate(products, start=1):
            if p["type"] == _PILE_TYPE:
                L.append(f'    <Reinforcement><Name>{_xml_escape(p["name"])}</Name>'
                         f'<Type>{_PILE_TYPE}</Type><Color>RGB=(85,0,192)</Color>'
                         f'<ID>{i}</ID><Shear>{p["shear"]:.10g}</Shear>'
                         f'<ShearOption>{p["shear_option"]}</ShearOption>'
                         f'</Reinforcement>')
                continue
            itf = p.get("interface")
            L.append(f'    <Reinforcement><Name>{_xml_escape(p["name"])}</Name>'
                     + (f'<Type>{p["type"]}</Type>' if p["type"] != "Anchor" else '')
                     + f'<Color>RGB=(85,0,192)</Color><ID>{i}</ID>'
                     + ('<FofSDependent>true</FofSDependent>' if p.get("fofs") else '')
                     + f'<Spacing>{p["spacing"]:.10g}</Spacing>'
                     + (f'<BondLength>{p["bond_length"]:.10g}</BondLength>'
                        if p.get("bond_length") else '')
                     + ('<CalculatedPulloutResistance>true</CalculatedPulloutResistance>'
                        if itf else '')
                     + (f'<BondDiameter>{p["bond_diameter"]:.10g}</BondDiameter>'
                        if p.get("bond_diameter") else '')
                     + (f'<Shear>{p["shear"]:.10g}</Shear>' if p.get("shear") else '')
                     + (f'<InterfaceAdhesion>{itf[0]:.10g}</InterfaceAdhesion>'
                        f'<InterfaceShearAngle>{itf[1]:.10g}</InterfaceShearAngle>'
                        if itf else '')
                     + (f'<ForceOrientation>{p["orientation"]:.10g}</ForceOrientation>'
                        if p.get("orientation") else '')
                     + ('<SurfaceAreaFactor>2</SurfaceAreaFactor>'
                        if itf and p["type"] == "Geosynthetic" else '')
                     + f'<Tensile>{p["tensile"]:.10g}</Tensile>'
                     f'<PlateCapacity>{p["plate"]:.10g}</PlateCapacity>'
                     f'<PulloutResistance>{p["pullout"]:.10g}</PulloutResistance>'
                     '<ForceDistribution>Concentrated</ForceDistribution>'
                     '</Reinforcement>')
        L.append('  </Reinforcements>')

    # Region -> material, per analysis (GeoStudio keeps it here, not on the region).
    L.append('  <Contexts Len="1">')
    L.append('    <Context><AnalysisID>1</AnalysisID>')
    L.append(f'      <GeometryUsesMaterials Len="{len(regions)}">')
    for i, r in enumerate(regions, start=1):
        L.append(f'        <GeometryUsesMaterial ID="Regions-{i}" Entry="{r["mat"]}" />')
    L.append('      </GeometryUsesMaterials>')
    L.append('      <IsDefined>true</IsDefined></Context>')
    L.append('  </Contexts>')

    # GeoStudio writes the bulk modulus of water on every WaterItem. It is a constant
    # (SLOPE/W never uses it -- it is there for the coupled products), but it is quoted in
    # the file's own pressure unit, so it has to follow the unit system.
    bulk = 2.08333333e6 if unit_system == "Metric" else 4.351132120308411e7
    # Which source the analysis draws pore pressure FROM. One per analysis: a seepage
    # field written as a spatial function takes precedence over a piezometric surface
    # (reported above), because it is the more informative of the two; Ru is taken
    # where neither is read.
    if seep_pts:
        water_src = ('<ResultInputInfo><Option>3DFunction</Option>'
                     '<DataGGID>3DFns-1</DataGGID></ResultInputInfo>')
    elif write_ru:
        water_src = '<ResultInputInfo><Option>Ru</Option></ResultInputInfo>'
    elif piezo_ids:
        water_src = '<ResultInputInfo><Option>PiezoSurface</Option></ResultInputInfo>'
    else:
        water_src = ''
    L.append('  <WaterItems Len="1">')
    L.append('    <WaterItem><AnalysisID>1</AnalysisID><Entry>'
             + water_src
             + f'<UnitWaterWeight>{gamma_water:.10g}</UnitWaterWeight>'
             + f'<WaterBulkMod>{bulk:.9g}</WaterBulkMod>'
             '</Entry></WaterItem>')
    L.append('  </WaterItems>')

    # The StabilityItem: its local points, then each item in the order SLOPE/W's own
    # files write them.
    k = float(slope_data.get("k_seismic") or 0.0)

    L.append('  <StabilityItems Len="1">')
    L.append('    <StabilityItem><AnalysisID>1</AnalysisID><Entry>')
    if local_pts:
        L.append(f'      <DataPoints Len="{len(local_pts)}">')
        for i, (x, y) in enumerate(local_pts, start=1):
            L.append(f'        <DataPoint Number="{i}" X="{x:.10g}" Y="{y:.10g}" />')
        L.append('      </DataPoints>')
    L += slip_lines
    # The analysis switches: the phreatic correction (<IsPiezPhreatic>, as on Greco's
    # weak-layer slope) and the staged rapid drawdown (<IsRapidDrawdown>, as on its
    # four rapid drawdown examples).
    if switches:
        L.append('      <Control>')
        for tag in switches:
            L.append(f'        <{tag}>true</{tag}>')
        L.append('      </Control>')
    if sc_out:
        L.append(f'      <Surcharges Len="{len(sc_out)}">')
        for i, (ids, direction) in enumerate(sc_out, start=1):
            L.append(f'        <Surcharge><ID>{i}</ID>'
                     f'<DataPoints Len="{len(ids)}">'
                     + "".join(f'<DataPoint>{j}</DataPoint>' for j in ids)
                     + f'</DataPoints><Pressure>{gamma_s:.10g}</Pressure>'
                     + (f'<Direction>{direction}</Direction>' if direction else '')
                     + '</Surcharge>')
        L.append('      </Surcharges>')
        n_vert = sum(1 for _, d in sc_out if not d)
        caveats.append(
            f"{len(sc_out)} distributed load(s) written as GeoStudio surcharges — a "
            f"surcharge there is a wedge of fill, so they appear as fill of unit weight "
            f"{gamma_s:g} whose depth reproduces the pressure exactly"
            + ("" if not n_vert else
               f"; {n_vert} act vertically, which SLOPE/W applies per unit width, so "
               f"over sloping ground each depth was divided by the cosine of the "
               f"ground's inclination"))
    # SLOPE/W's vertical coefficient is positive downward, as xslope's is.
    kv = float(slope_data.get("k_vertical") or 0.0)
    L.append(f'      <Seismic Horizontal="{k:.10g}" Vertical="{kv:.10g}" />'
             if kv else
             f'      <Seismic Horizontal="{k:.10g}" Vertical="" />' if k else
             '      <Seismic Horizontal="" Vertical="" />')
    if reinf_lines:
        L.append(f'      <ReinforcementLines Len="{len(reinf_lines)}">')
        for i, (pid, a, b) in enumerate(reinf_lines, start=1):
            L.append(f'        <ReinforcementLine ID="{i}" Reinforcement="{pid}" '
                     f'Point1Id="{a}" Point2Id="{b}" />')
        L.append('      </ReinforcementLines>')
    if load_pts:
        L.append(f'      <LineLoadPoints Len="{len(load_pts)}">')
        for pid, value, trend, plunge in load_pts:
            L.append(f'        <LineLoadPoint><ID>{pid}</ID><LineLoad>'
                     f'<Value>{value:.10g}</Value>'
                     f'<Direction Trend="{trend:.10g}" Plunge="{plunge:.10g}" />'
                     f'</LineLoad></LineLoadPoint>')
        L.append('      </LineLoadPoints>')
    if crack_ids:
        L.append('      <TensionCrack><TensionOption>Surface</TensionOption>'
                 + (f'<PctFilledWithWater>{crack_pct:.10g}</PctFilledWithWater>'
                    if crack_pct > 0 else '')
                 + f'<UnitWaterWeight>{gamma_water:.10g}</UnitWaterWeight>'
                 + f'<DataPoints Len="{len(crack_ids)}">'
                 + "".join(f'<DataPoint>{j}</DataPoint>' for j in crack_ids)
                 + '</DataPoints></TensionCrack>')
    if piezo_ids:
        # A staged rapid drawdown has two: SLOPE/W reads the higher as the water before
        # drawdown and the lower as the water after it. Each material that takes pore
        # pressure from a line is assigned the first, as in SLOPE/W's own examples.
        surfaces = [piezo_ids] + ([piezo2_ids] if piezo2_ids else [])
        L.append(f'      <PiezometricSurfaces Len="{len(surfaces)}">')
        for sid, ids in enumerate(surfaces, start=1):
            L.append(f'        <PiezometricSurface><ID>{sid}</ID>'
                     f'<DataPoints Len="{len(ids)}">'
                     + "".join(f'<DataPoint>{i}</DataPoint>' for i in ids)
                     + '</DataPoints>'
                     + (f'<CapSuction>true</CapSuction><MaxSuction>{cap:.10g}</MaxSuction>'
                        if cap is not None else
                        '<CapSuction>false</CapSuction><MaxSuction>0</MaxSuction>')
                     + '</PiezometricSurface>')
        L.append('      </PiezometricSurfaces>')
        wet = [i for i, m in enumerate(materials, start=1)
               if (m.get("u") or "none") == "piezo"] or list(range(1, len(materials) + 1))
        L.append(f'      <MaterialUsesPiezs Len="{len(wet)}">')
        for i in wet:
            L.append(f'        <MaterialUsesPiez ID="{i}" UsesID="1" />')
        L.append('      </MaterialUsesPiezs>')
    if write_ru:
        L.append(f'      <MaterialUsesRuParams Len="{len(materials)}">')
        for i, m in enumerate(materials, start=1):
            v = (f'{float(m.get("ru") or 0.0):.10g}'
                 if (m.get("u") or "") == "ru" else "")
            L.append(f'        <MaterialUsesRuParam><ID>{i}</ID>'
                     f'<Entry Function="{v}" /></MaterialUsesRuParam>')
        L.append('      </MaterialUsesRuParams>')
    L.append('    </Entry></StabilityItem>')
    L.append('  </StabilityItems>')
    L.append('</GSIData>')

    stem = os.path.splitext(os.path.basename(gsz_path))[0]
    with zipfile.ZipFile(gsz_path, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(f"{stem}.xml", "\n".join(L) + "\n")
    return caveats


def import_gsz(gsz_path, template, out_path, analysis_id=None, step=None):
    """Read a .gsz and write it to an xslope .xlsx input file.

    The script-level route, mirroring :func:`xslope.cad.import_dxf`: parse the
    GeoStudio model, convert one analysis to ``slope_data``, and write it through
    a copy of an input template. Pass ``template=None`` for the current one, which
    is what an import normally wants: a GeoStudio model states its water as a
    surface rather than as a load, and only a v22-or-later template carries the
    cell that says so (the writer refuses an older one rather than dropping the
    reservoir).

    A pore-pressure FIELD (from a parent SEEP/W analysis, or SLOPE/W's spatial
    function) does not fit in a spreadsheet, so it is written beside the .xlsx as the
    two sidecar files xslope reads it from:
    ``<name>_mesh.json`` and ``<name>_seep.csv``. Without them the .xlsx would say every
    material takes its pore pressure from a seepage solution, and there would be none —
    a dry model that looks like a wet one.

    Returns the caveat list from :func:`gsz_to_slope_data`. Read it — a clean
    return does not mean a complete model: a file saved unsolved, or one whose
    critical surface cannot be built on the imported model, imports with no failure
    surface.
    """
    from .fileio import save_slope_data_to_xlsx
    from .mesh import export_mesh_to_json
    from .seep import export_seep_u

    gsz = read_gsz(gsz_path)
    slope_data, caveats = gsz_to_slope_data(gsz, analysis_id, step=step)
    save_slope_data_to_xlsx(slope_data, out_path, template=template)

    mesh, u = slope_data.get("mesh"), slope_data.get("seep_u")
    if mesh is not None and u is not None:
        base = os.path.splitext(out_path)[0]
        export_mesh_to_json(mesh, f"{base}_mesh.json")
        export_seep_u(mesh["nodes"], u, f"{base}_seep.csv",
                      require_gamma_water(slope_data, "GeoStudio seep export"))
        caveats.append(
            f"the pore-pressure field was written beside the input file as "
            f"{os.path.basename(base)}_mesh.json and {os.path.basename(base)}_seep.csv "
            f"— xslope reads a seepage solution from those, so keep all three together "
            f"or the model reverts to dry")
    return caveats
