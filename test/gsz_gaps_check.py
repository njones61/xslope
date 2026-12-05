"""Standing checks on six things the GeoStudio (.gsz) import and export used to drop.

  1. THE SATURATED UNIT WEIGHT ON EXPORT. A material whose gamma_sat differs from its
     gamma went to GeoStudio at gamma everywhere. SLOPE/W's <UnitWeight> is the
     saturated weight, and a separate one above the water table is its <DryWeight>
     under <SlopeUseUnitWeightAboveWT>ConstantValue: written so, in the order SLOPE/W's
     own Unit Weight Definition example writes them, and read back to the same model.
  2. THE UNIT WEIGHT ABOVE THE WATER TABLE ON IMPORT. With the switch on, <DryWeight>
     is XSLOPE's gamma and <UnitWeight> its gamma_sat; without it SLOPE/W stores a
     <DryWeight> and does not use it; a weight computed from the water content is
     reported. On SLOPE/W's own example the split reproduces its saved slice weights.
  3. THE TIE-BACK CAPACITY. An earlier GeoStudio 2025 build wrote a reinforcement's
     capacity as <TensileCapacity> with no plate capacity, which imported as zero.
     SLOPE/W's Tie-Back Wall example (verification manual 2.35) comes that way.
  4. THE PHREATIC SWITCH ON EXPORT. A phreatic piezo line went out as a plain one and
     came back plain. It is SLOPE/W's <Control><IsPiezPhreatic>.
  5. PARTIAL FACTORS. An analysis solved with a Eurocode 7 set of partial factors
     imported with only "an unrecognized 'Control'". The caveat now names the set and
     every factor in it that is not 1, and says XSLOPE does not apply them.
  6. THE SKILL. It said no import carries a failure surface; a solved .gsz carries
     SLOPE/W's critical circle. Its two copies must stay byte-identical.

Checks 7 to 17 hold later fixes, each described in its own docstring. Checks 18 to 25
hold batch A of the 2026-12 GeoStudio import audit: the unsaturated friction angle and
its cap, a circle cut at SLOPE/W's entry and exit points, the method and slice count,
the features dropped with no note, SIGMA/W meshes, surcharge direction and a
geosynthetic's load orientation, the older crack name, perpendicular piles, high
strength and reinforcement sets, and the notes that now name their feature. Checks 26
to 29 hold batch B: a non-circular critical surface from SLOPE/W's saved slices, the
search window, a shear-normal curve as a fitted power curve, and a spatial
pore-pressure function as a seepage field. Checks 30 to 34 hold SEEP/W's seepage
model: its boundary conditions, conductivity and storage, a transient run's times,
functions and starting state, and a re-solve on SEEP/W's own examples. Check 35 holds
GeoStudio's floating regions, and check 36 the fixes from the review of that model.

SLOPE/W's own files are Seequent's copyrighted material and are not in this
repository. The checks that read them look for local copies (``GSZ_VENDOR_CORPUS``
and the 2025.2 examples zip in ``GSZ_DOWNLOADS``) and skip cleanly when they are
absent; every item also has a check on a file built here.
"""
import contextlib
import io
import os
import statistics
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

#: Local folders of GeoStudio files (git-ignored, not redistributable).
GSZ_VENDOR_CORPUS = os.path.expanduser("~/python_projects/vendor_files/gsz_corpus")
GSZ_DOWNLOADS = os.path.expanduser("~/python_projects/vendor_files/geostudio_downloads")
SLOPEW_EXAMPLES_ZIP = "2025.2 SLOPEW Examples.zip"
UNIT_WEIGHT_EXAMPLE = "SLOPE2D/Unit Weight Definition.gsz"

SKILL = os.path.join(_REPO, "docs", "usage", "claude", "xslope.md")
SKILL_COPY = os.path.join(_REPO, "xslope", "resources", "xslope_skill.md")

ST = "./Materials/Material"


def _close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _vendor(name):
    p = os.path.join(GSZ_VENDOR_CORPUS, name)
    return p if os.path.isfile(p) else None


def _unit_weight_example(td):
    """SLOPE/W's Unit Weight Definition example, written to ``td``, or None."""
    return _slopew_example(td, UNIT_WEIGHT_EXAMPLE)


def _slopew_example(td, member):
    """One file of SLOPE/W's 2025.2 examples zip, written to ``td``, or None."""
    z = os.path.join(GSZ_DOWNLOADS, SLOPEW_EXAMPLES_ZIP)
    if not os.path.isfile(z):
        return None
    try:
        data = zipfile.ZipFile(z).read(member)
    except KeyError:
        return None
    p = os.path.join(td, os.path.basename(member).replace(" ", "_"))
    with open(p, "wb") as fh:
        fh.write(data)
    return p


def _critical_fs(g, analysis, sd, solver, n=30):
    """``(XSLOPE, SLOPE/W)`` factors of safety on SLOPE/W's critical circle of one
    analysis, or None when it has no circle or XSLOPE cannot solve it. A circle
    drawn through a vertex of the ground surface (an Entry and Exit search whose exit
    is a point) is moved off it by a micrometre."""
    from xslope.geostudio import read_gsz_results
    from xslope.slice import generate_slices
    rows = [r for r in read_gsz_results(g, analysis["name"]) if r["circular"]]
    if not rows:
        return None
    best = min(rows, key=lambda t: t["fs"])
    for eps in (0.0, -1e-6, 1e-6):
        circle = {"Xo": best["xo"], "Yo": best["yo"], "R": best["r"] * (1.0 + eps),
                  "Depth": None, "Y": None, "Option": "Depth",
                  "Movement": "Left to Right"}
        ok, res = _quiet(generate_slices, sd, circle=circle, num_slices=n,
                         debug=False, check_inputs=False)
        if ok:
            ok2, r = _quiet(solver, res[0])
            return (r["FS"], best["fs"]) if ok2 else None
    return None


def _built_model(gamma_sat=None, phreatic=False):
    """Two zones, a fill over a foundation, with a piezometric line."""
    from shapely.geometry import Polygon
    from xslope.geostudio import _blank_material
    from xslope.fileio import build_ground_surface_from_polygons
    fill = dict(_blank_material("fill"), option="mc", gamma=18.0, gamma_sat=gamma_sat,
                c=8.0, phi=30.0, u="piezo")
    found = dict(_blank_material("foundation"), option="mc", gamma=19.0, c=15.0,
                 phi=28.0, u="piezo")
    polygons = [
        {"mat_id": 1, "polygon": Polygon([(0, 0), (60, 0), (60, 8), (15, 8), (0, 8)])},
        {"mat_id": 0, "polygon": Polygon([(15, 8), (60, 8), (60, 20), (35, 20)])},
    ]
    ground, domain = build_ground_surface_from_polygons(polygons)
    return {"polygons": polygons, "materials": [fill, found], "gamma_water": 9.807,
            "unit_system": "si", "water_loads": "auto", "ground_surface": ground,
            "domain_polygon": domain,
            "piezo_line": [(0.0, 10.0), (20.0, 10.0), (60.0, 15.0)], "piezo_line2": [],
            "piezo_phreatic": phreatic, "piezo_phreatic2": phreatic, "k_seismic": 0.0,
            "k_vertical": 0.0, "tcrack_depth": 0.0, "tcrack_water": 0.0,
            "tcrack_surface": None, "max_depth": None, "profile_lines": [],
            "circular": True, "circles": [dict(CIRCLE)], "non_circ": [],
            "reinforcement_lines": [], "reinforce_lines": [], "pile_lines": [],
            "line_loads": [], "mesh": None, "dloads": [], "dloads2": []}


CIRCLE = {"Xo": 30.0, "Yo": 32.0, "R": 26.0, "Depth": 6.0}


def _export(sd, td, stem):
    from xslope.geostudio import export_gsz
    out = os.path.join(td, f"{stem}.gsz")
    cav = _quiet(export_gsz, sd, out, analysis_name=stem)
    return out, cav


def _root(path):
    zf = zipfile.ZipFile(path)
    name = next(n for n in zf.namelist() if "/" not in n and n.lower().endswith(".xml"))
    return ET.fromstring(zf.read(name)), name


def _mutate(src, dst, fn):
    """Copy the .gsz at ``src`` to ``dst`` with ``fn(root)`` applied to its model XML."""
    root, name = _root(src)
    fn(root)
    with zipfile.ZipFile(dst, "w") as zf:
        zf.writestr(name, ET.tostring(root, encoding="unicode"))
    return dst


def _import(path, aid=None, critical_surface=True):
    from xslope.geostudio import read_gsz, gsz_to_slope_data
    g = read_gsz(path)
    return g, _quiet(gsz_to_slope_data, g, aid, critical_surface=critical_surface)


def _mat(sd, name):
    return next((m for m in sd["materials"] if m["name"] == name), None)


def _weight(sd, circle, n=50):
    from xslope.slice import generate_slices
    ok, res = _quiet(generate_slices, sd, circle=circle, num_slices=n, debug=False,
                     check_inputs=False)
    return float(res[0]["w"].sum()) if ok else None


# --------------------------------------------------------------------------------
# 1. gamma_sat on export
# --------------------------------------------------------------------------------

def check_gamma_sat_export():
    fails = []
    with tempfile.TemporaryDirectory() as td:
        sd = _built_model(gamma_sat=20.0)
        out, _ = _export(sd, td, "split")
        root, _ = _root(out)
        ss = {m.findtext("Name"): m.find("StressStrain") for m in root.findall(ST)}
        f = ss["fill"]
        tags = [c.tag for c in f]
        if f.findtext("SlopeUseUnitWeightAboveWT") != "ConstantValue":
            fails.append("1: a material with gamma_sat was written without SLOPE/W's "
                         "<SlopeUseUnitWeightAboveWT>ConstantValue")
        if not (f.findtext("UnitWeight") and _close(f.findtext("UnitWeight"), 20.0)):
            fails.append(f"1: <UnitWeight> written as {f.findtext('UnitWeight')}, not "
                         f"gamma_sat 20")
        if not (f.findtext("DryWeight") and _close(f.findtext("DryWeight"), 18.0)):
            fails.append(f"1: <DryWeight> written as {f.findtext('DryWeight')}, not "
                         f"gamma 18")
        if all(t in tags for t in ("SlopeUseUnitWeightAboveWT", "UnitWeight", "PhiPrime",
                                   "DryWeight")):
            if not (tags.index("SlopeUseUnitWeightAboveWT") < tags.index("UnitWeight")
                    < tags.index("PhiPrime") < tags.index("DryWeight")):
                fails.append(f"1: the unit weight elements are in the order {tags}, not "
                             f"switch, UnitWeight, strengths, DryWeight")
        fo = ss["foundation"]
        if fo.find("DryWeight") is not None or fo.find("SlopeUseUnitWeightAboveWT") is not None:
            fails.append("1: a material with no gamma_sat was given a weight above the "
                         "water table")
        _g, (back, _c) = _import(out, 1)
        b = _mat(back, "fill")
        if not (_close(b["gamma"], 18.0) and b.get("gamma_sat") is not None
                and _close(b["gamma_sat"], 20.0)):
            fails.append(f"1: round trip gave gamma {b['gamma']}, gamma_sat "
                         f"{b.get('gamma_sat')}, not 18 and 20")
        if _mat(back, "foundation").get("gamma_sat") is not None:
            fails.append("1: round trip gave the foundation a gamma_sat")
        w0, w1 = _weight(sd, CIRCLE), _weight(back, CIRCLE)
        if w0 is None or w1 is None or not _close(w0, w1, 1e-9):
            fails.append(f"1: the sliding mass weighs {w0} before the round trip and "
                         f"{w1} after")

        # SLOPE/W's own order, where its example is at hand.
        ex = _unit_weight_example(td)
        if ex is not None:
            vroot, _ = _root(ex)
            v = next(m.find("StressStrain") for m in vroot.findall(ST)
                     if m.find("StressStrain").findtext("SlopeUseUnitWeightAboveWT")
                     == "ConstantValue")
            keys = ("SlopeUseUnitWeightAboveWT", "UnitWeight", "DryWeight")
            if [t for t in [c.tag for c in v] if t in keys] != \
                    [t for t in tags if t in keys]:
                fails.append("1: the unit weight elements are not in the order SLOPE/W's "
                             "Unit Weight Definition example writes them")
    return fails


# --------------------------------------------------------------------------------
# 2. The unit weight above the water table on import
# --------------------------------------------------------------------------------

def _set_fill(root, **fields):
    for m in root.findall(ST):
        if m.findtext("Name") != "fill":
            continue
        ss = m.find("StressStrain")
        for tag, text in fields.items():
            e = ss.find(tag)
            if e is None:
                e = ET.SubElement(ss, tag)
            e.text = text


def check_unit_weight_import():
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        cases = {
            "switch": dict(SlopeUseUnitWeightAboveWT="ConstantValue", UnitWeight="20",
                           DryWeight="15"),
            "stored": dict(UnitWeight="20", DryWeight="15"),
            "water content": dict(SlopeUseUnitWeightAboveWT="CalculateFromVolFn",
                                  UnitWeight="20", DryWeight="20"),
        }
        got = {}
        for name, fields in cases.items():
            p = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, f=fields: _set_fill(r, **f))
            _g, got[name] = _import(p, 1)
        m = _mat(got["switch"][0], "fill")
        if not (_close(m["gamma"], 15.0) and m.get("gamma_sat") is not None
                and _close(m["gamma_sat"], 20.0)):
            fails.append(f"2: the switch on imported gamma {m['gamma']}, gamma_sat "
                         f"{m.get('gamma_sat')}, not 15 and 20")
        m, cav = _mat(got["stored"][0], "fill"), got["stored"][1]
        if not (_close(m["gamma"], 20.0) and m.get("gamma_sat") is None):
            fails.append(f"2: a stored <DryWeight> without the switch imported gamma "
                         f"{m['gamma']}, gamma_sat {m.get('gamma_sat')}; SLOPE/W does "
                         f"not use it")
        if any("above the water table" in c for c in cav):
            fails.append("2: a stored <DryWeight> that SLOPE/W does not use drew a caveat")
        m, cav = _mat(got["water content"][0], "fill"), got["water content"][1]
        if not _close(m["gamma"], 20.0) or \
                not any("volumetric water content" in c for c in cav):
            fails.append("2: a weight computed from the water content was not reported")

        # SLOPE/W's own example: Case 1 has no switch, Case 2 is 16 above and 20 below.
        # Its saved weight of every sliding mass XSLOPE can build is the check.
        ex = _unit_weight_example(td)
        if ex is not None:
            from xslope.geostudio import read_gsz, gsz_to_slope_data, read_gsz_results
            g = read_gsz(ex)
            for a in g["analyses"]:
                if not a["name"].startswith(("Case 1", "Case 2")):
                    continue
                sd, _c = _quiet(gsz_to_slope_data, g, a["id"], critical_surface=False)
                m = sd["materials"][0]
                want = (20.0, None) if a["name"].startswith("Case 1") else (16.0, 20.0)
                if not _close(m["gamma"], want[0]) or (
                        (m.get("gamma_sat") is None) != (want[1] is None)):
                    fails.append(f"2: {a['name']!r} imported gamma {m['gamma']}, "
                                 f"gamma_sat {m.get('gamma_sat')}, expected {want}")
                    continue
                errs = []
                for r in read_gsz_results(g, a["name"]):
                    if not r["circular"] or not r["weight"]:
                        continue
                    w = _weight(sd, {"Xo": r["xo"], "Yo": r["yo"], "R": r["r"],
                                     "Depth": r["yo"] - r["r"]})
                    if w is not None:
                        errs.append(100.0 * (w / r["weight"] - 1.0))
                if len(errs) < 3 or abs(statistics.median(errs)) > 0.2:
                    fails.append(f"2: {a['name']!r}: the sliding masses weigh "
                                 f"{statistics.median(errs) if errs else float('nan'):+.2f}% "
                                 f"against SLOPE/W's saved weights ({len(errs)} circles)")
    p = _vendor("Staged rapid drawdown - Pumped Storage Project Dam.gsz")
    if p is not None:
        _g, (sd, cav) = _import(p)
        if any(m.get("gamma_sat") is not None for m in sd["materials"]) or \
                any("above the water table" in c and "imported as gamma" in c for c in cav):
            fails.append("2: the pumped-storage dam's <DryWeight>, which SLOPE/W does not "
                         "use there, was applied")
    return fails


# --------------------------------------------------------------------------------
# 3. The tie-back capacity
# --------------------------------------------------------------------------------

def _add_reinforcement(root, product):
    """A reinforcement product and one line through the fill, from (40, 18) inward."""
    lib = root.find("Reinforcements")
    if lib is None:
        lib = ET.SubElement(root, "Reinforcements", Len="0")
    rf = ET.SubElement(lib, "Reinforcement")
    for tag, text in product.items():
        ET.SubElement(rf, tag).text = text
    lib.set("Len", str(len(lib)))
    entry = root.find("./StabilityItems/StabilityItem/Entry")
    dps = entry.find("DataPoints")
    n = max(int(d.get("Number")) for d in dps)
    for k, (x, y) in enumerate(((40.0, 18.0), (55.0, 12.0)), start=1):
        ET.SubElement(dps, "DataPoint", Number=str(n + k), X=str(x), Y=str(y))
    dps.set("Len", str(len(dps)))
    lines = ET.SubElement(entry, "ReinforcementLines", Len="1")
    ET.SubElement(lines, "ReinforcementLine", ID="1", Reinforcement=product["ID"],
                  Point1Id=str(n + 1), Point2Id=str(n + 2))


def check_tieback_capacity():
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        old = {"Name": "older anchor", "ID": "1", "Spacing": "2", "BondLength": "10",
               "TensileCapacity": "1000", "PulloutResistance": "100"}
        p = _mutate(base, os.path.join(td, "older.gsz"),
                    lambda r: _add_reinforcement(r, old))
        _g, (sd, cav) = _import(p, 1)
        rl = (sd.get("reinforcement_lines") or [{}])[0]
        if not _close(rl.get("t_max") or 0.0, 500.0):
            fails.append(f"3: a <TensileCapacity> of 1000 at spacing 2 imported as t_max "
                         f"{rl.get('t_max')}, not 500")
        if not _close(max(rl.get("tend1") or 0.0, rl.get("tend2") or 0.0), 500.0):
            fails.append("3: the plate capacity an older file leaves out was not taken as "
                         "its tensile capacity")
        if not any("TensileCapacity" in c for c in cav):
            fails.append("3: the older capacity tag was not reported")
        new = {"Name": "anchor", "ID": "1", "Spacing": "2", "Tensile": "1000",
               "PlateCapacity": "400", "PulloutResistance": "100"}
        p = _mutate(base, os.path.join(td, "newer.gsz"),
                    lambda r: _add_reinforcement(r, new))
        _g, (sd, cav) = _import(p, 1)
        rl = (sd.get("reinforcement_lines") or [{}])[0]
        if not (_close(rl.get("t_max") or 0.0, 500.0) and
                _close(max(rl.get("tend1") or 0.0, rl.get("tend2") or 0.0), 200.0)):
            fails.append("3: <Tensile> and <PlateCapacity> no longer import as written")

    path = _vendor("Pockoski and Duncan - Tie-Back Wall.gsz")
    if path is not None:
        from xslope.geostudio import read_gsz_results
        from xslope.slice import generate_slices
        from xslope.solve import spencer
        g, (sd, _cav) = _import(path)
        # <TensileCapacity> 247343.87 over <Spacing> 4 is 61836; the anchor's bond,
        # <PulloutResistance> 4000 / 4 over <BondLength> 40, is 40000 and governs (the
        # 40,000 lb/ft of wall verification manual 2.35 quotes).
        cap = min(247343.87, 4000.0 * 40.0) / 4.0
        for rl in sd.get("reinforcement_lines") or [{}]:
            if not _close(rl.get("t_max") or 0.0, cap, 1e-6):
                fails.append(f"3: the Tie-Back Wall's anchors imported at t_max "
                             f"{rl.get('t_max')}, not {cap:.1f}")
                break
        best = min(read_gsz_results(g, g["analyses"][0]["name"]), key=lambda t: t["fs"])
        ok, res = _quiet(generate_slices, sd, circle=sd["circles"][0], num_slices=30,
                         check_inputs=False)
        ok2, r = _quiet(spencer, res[0]) if ok else (False, None)
        if not ok2 or abs(r["FS"] / best["fs"] - 1.0) > 0.01:
            fails.append(f"3: the Tie-Back Wall solves to "
                         f"{r['FS'] if ok2 else r} on SLOPE/W's circle, against SLOPE/W's "
                         f"{best['fs']:.4f}")
    return fails


# --------------------------------------------------------------------------------
# 4. The phreatic switch on export
# --------------------------------------------------------------------------------

def check_phreatic_export():
    fails = []
    with tempfile.TemporaryDirectory() as td:
        for phreatic in (True, False):
            out, _ = _export(_built_model(phreatic=phreatic), td, f"ph{int(phreatic)}")
            root, _ = _root(out)
            entry = root.find("./StabilityItems/StabilityItem/Entry")
            on = entry.findtext("./Control/IsPiezPhreatic") == "true"
            if on != phreatic:
                fails.append(f"4: a {'phreatic' if phreatic else 'plain'} line was "
                             f"written with IsPiezPhreatic {'off' if phreatic else 'on'}")
            tags = [c.tag for c in entry]
            if on and tags.index("Control") > tags.index("PiezometricSurfaces"):
                fails.append("4: <Control> is written after the piezometric surfaces")
            _g, (back, _c) = _import(out, 1)
            if bool(back.get("piezo_phreatic")) != phreatic:
                fails.append(f"4: a {'phreatic' if phreatic else 'plain'} line came back "
                             f"{'plain' if phreatic else 'phreatic'}")
        path = _vendor("Greco Weak Layer Slope.gsz")
        if path is not None:
            _g, (sd, _c) = _import(path)
            out, _ = _export(sd, td, "greco")
            _g, (back, _c) = _import(out, 1)
            if not (sd.get("piezo_phreatic") and back.get("piezo_phreatic")):
                fails.append("4: Greco's weak-layer slope, which SLOPE/W solves with the "
                             "phreatic correction, lost it on the round trip")
    return fails


# --------------------------------------------------------------------------------
# 5. Partial factors
# --------------------------------------------------------------------------------

def _add_design_factors(root):
    ds = ET.SubElement(root, "DesignFactors", Len="1")
    d = ET.SubElement(ds, "DesignFactors_")
    ET.SubElement(d, "ID").text = "1"
    ET.SubElement(d, "Name").text = "Test approach"
    fs = ET.SubElement(d, "Factors", Len="4")
    for key, fav, unfav in (("PermanentLoads", "1", "1"), ("VariableLoads", None, "1.3"),
                            ("EffectiveCohesion", "1.25", ""),
                            ("EffectiveTanPhi", "1.25", "")):
        f = ET.SubElement(fs, "Factors_")
        ET.SubElement(f, "Key").text = key
        e = ET.SubElement(f, "Entry", Unfavorable=unfav)
        if fav is not None:
            e.set("Favorable", fav)
    entry = root.find("./StabilityItems/StabilityItem/Entry")
    ctl = entry.find("Control")
    if ctl is None:
        ctl = ET.SubElement(entry, "Control")
    ET.SubElement(ctl, "DesignFactorID").text = "1"


def check_partial_factors():
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        p = _mutate(base, os.path.join(td, "factored.gsz"), _add_design_factors)
        _g, (_sd, cav) = _import(p, 1)
        note = next((c for c in cav if "partial factors" in c), "")
        for want in ("'Test approach'", "c' 1.25", "tan phi' 1.25",
                     "variable loads 1.3 (unfavorable)", "applies no partial factors"):
            if want not in note:
                fails.append(f"5: the partial factor caveat does not say {want!r}")
        if "permanent loads" in note:
            fails.append("5: a factor of 1 was named")
        if any("'Control'" in c for c in cav):
            fails.append("5: the partial factors still draw the unrecognized 'Control' "
                         "caveat")
    path = _vendor("Eurocode Cutting in Clay.gsz")
    if path is not None:
        _g, (_sd, cav) = _import(path)
        note = next((c for c in cav if "partial factors" in c), "")
        if "'Eurocode 7 - DA3'" not in note or "c' 1.25" not in note:
            fails.append("5: the Eurocode cutting's DA3 factors are not named")
    return fails


# --------------------------------------------------------------------------------
# 6. The skill
# --------------------------------------------------------------------------------

def check_skill():
    fails = []
    a, b = open(SKILL, "rb").read(), open(SKILL_COPY, "rb").read()
    if a != b:
        fails.append("6: docs/usage/claude/xslope.md and xslope/resources/xslope_skill.md "
                     "differ")
    text = a.decode("utf-8")
    if "No import ever carries a failure surface" in text:
        fails.append("6: the skill still says no import carries a failure surface")
    if "SLOPE/W's critical\n  circle" not in text and "SLOPE/W's critical circle" not in text:
        fails.append("6: the skill does not say a solved .gsz brings SLOPE/W's critical "
                     "circle")
    return fails


# --------------------------------------------------------------------------------
# 7. A piezometric line that stops short of the model
# --------------------------------------------------------------------------------

def check_piezo_short_ends():
    """SLOPE/W applies no pore pressure outside a piezometric line's x-range; XSLOPE
    refuses a slice there. The import brings the line across exactly as drawn, never
    continued, and its note names SLOPE/W's rule and says what to do at each short
    end by where the end sits: on the ground surface, above it (a pool), or below
    it. The preflight warns and the slicer refuses a slice past the end. Arai and
    Tagyo's file (its line starts at x = 30, where the manual's Figure 34 draws it
    along the toe) is scored on SLOPE/W's terms by the corpus harness's rule, not by
    the importer."""
    from xslope.slice import generate_slices
    from xslope.preflight import preflight
    common = ("SLOPE/W applies no pore pressure outside a line's x-range; XSLOPE "
              "refuses a slice there instead")
    fails = []
    # The built model's ground runs (0, 8), (15, 8), (35, 20), (60, 20).
    cases = {
        "ground": ([(25.0, 14.0), (60.0, 15.0)],
                   ["no water left of x = 25", "left end the line is on the ground "
                    "surface", "the water table comes out on the ground there",
                    "extend the line along the ground surface to x = 0"]),
        "pool": ([(5.0, 10.0), (20.0, 10.0), (60.0, 15.0)],
                 ["no water left of x = 5", "left end the line is 2 above the ground: "
                  "a pool", "Extend the line level to x = 0"]),
        "below": ([(20.0, 10.0), (50.0, 15.0)],
                  ["no water left of x = 20 and right of x = 50",
                   "left end the line is 1 below the ground",
                   "Extend it to x = 0 as the water continues",
                   "right end the line is 5 below the ground",
                   "Extend it to x = 60 as the water continues"]),
    }
    with tempfile.TemporaryDirectory() as td:
        for name, (line, want) in cases.items():
            sd0 = _built_model()
            sd0["piezo_line"] = line
            path, _ = _export(sd0, td, name)
            _g, (sd, cav) = _import(path, 1, critical_surface=False)
            got = sorted(sd.get("piezo_line") or [])
            if len(got) != len(line) or not all(
                    _close(a[0], b[0]) and _close(a[1], b[1]) for a, b in zip(got, line)):
                fails.append(f"7 ({name}): the line {line} imported as {got}, not as "
                             f"drawn")
            note = next((c for c in cav if "stops short of the model" in c), "")
            missing = [w for w in [common] + want if w not in note]
            if missing:
                fails.append(f"7 ({name}): the import note lacks {missing}: {note!r}")
            # An unsolved file has no SLOPE/W results to speak of.
            if "This file's SLOPE/W results" in note or \
                    "SLOPE/W would compute this file" not in note:
                fails.append(f"7 ({name}): the note on an unsolved file claims "
                             f"results: {note!r}")
            # XSLOPE's own behavior is unchanged: a warning, and a refused slice.
            rep = preflight(sd, "lem", ids=["piezo.extent_short"])
            if not any(f.rule_id == "piezo.extent_short" for f in rep.warnings):
                fails.append(f"7 ({name}): no piezo.extent_short warning")
            if name == "below":
                try:
                    _quiet(generate_slices, sd, circle=dict(CIRCLE), num_slices=40,
                           debug=False, check_inputs=False)
                    fails.append("7: a circle reaching past the line's end sliced")
                except ValueError as exc:
                    if "outside the piezometric line's x-extent" not in str(exc):
                        raise
            # Back out: the line goes to SLOPE/W as it came in.
            back, _ = _export(sd, td, f"{name}_back")
            _g2, (sd2, _c2) = _import(back, 1, critical_surface=False)
            if sorted(sd2.get("piezo_line") or []) != got:
                fails.append(f"7 ({name}): the line exported as "
                             f"{sorted(sd2.get('piezo_line') or [])}, not {got}")
        sd0 = _built_model()
        path, _ = _export(sd0, td, "spans")
        _g, (_sd, cav) = _import(path, 1, critical_surface=False)
        if any("stops short of the model" in c for c in cav):
            fails.append("7: a line spanning the model drew a short-line note")

    path = _vendor("Arai and Tagyo - Pore water pressure slope.gsz")
    if path is not None:
        from xslope.solve import mprice
        sys.path.insert(0, os.path.join(_REPO, "tools"))
        import gsz_corpus
        g, (sd, cav) = _import(path, critical_surface=False)
        if sorted(sd["piezo_line"]) != [(30.0, 23.0), (48.0, 29.0), (66.0, 32.0)]:
            fails.append(f"7: Arai and Tagyo's line imported as {sd['piezo_line']}, not "
                         f"as SLOPE/W's file draws it")
        note = next((c for c in cav if "stops short of the model" in c), "")
        for w in (common, "This file's SLOPE/W results were computed with no water "
                  "left of x = 30", "on the ground surface",
                  "along the ground surface to x = 0"):
            if w not in note:
                fails.append(f"7: Arai and Tagyo's note lacks {w!r}: {note!r}")
        # Imported as drawn, SLOPE/W's critical circle reaches past x = 30: refused.
        try:
            _critical_fs(g, g["analyses"][0], sd,
                         lambda d: mprice(d, f_type="half_sine"))
            fails.append("7: Arai and Tagyo's critical circle sliced past the line's "
                         "start")
        except ValueError as exc:
            if "outside the piezometric line's x-extent" not in str(exc):
                raise
        _g, (_sd, cav) = _import(path)
        if not any("reaches past the end of the piezometric line" in c for c in cav):
            fails.append("7: the rejected critical circle's note does not say it "
                         "reaches past the line")
        # The harness's rule: the same circle, scored on SLOPE/W's terms.
        if "Arai and Tagyo - Pore water pressure slope" not in \
                gsz_corpus.ZERO_PAST_LINE_ENDS:
            fails.append("7: the corpus harness does not score Arai and Tagyo by "
                         "SLOPE/W's rule")
        else:
            sdz, ext = gsz_corpus._zero_past_line_ends(sd)
            got = _critical_fs(
                g, g["analyses"][0], sdz,
                lambda d: mprice(gsz_corpus._apply_zero_past_line_ends(d, ext),
                                 f_type="half_sine"))
            if got is None or abs(got[0] / got[1] - 1.0) > 0.005:
                fails.append(f"7: under the harness's rule Arai and Tagyo solves to "
                             f"{got} on SLOPE/W's critical circle (XSLOPE, SLOPE/W); "
                             f"expected within 0.5%")
    return fails


# --------------------------------------------------------------------------------
# 8. Spatial Mohr-Coulomb strengths
# --------------------------------------------------------------------------------

def _set_spatial(root, points, input_param="Y", phi=None):
    """Make the foundation a Spatial Mohr-Coulomb material whose cohesion is the
    curve ``points`` [(coordinate, c), ...] against ``input_param``."""
    for m in root.findall(ST):
        if m.findtext("Name") != "foundation":
            continue
        m.find("SlopeModel").text = "MohrCoulombSpatial"
        ss = m.find("StressStrain")
        for tag in ("CohesionPrime", "PhiPrime"):
            e = ss.find(tag)
            if e is not None:
                ss.remove(e)
        ET.SubElement(ss, "SlopeCohesionModel").text = "Function"
        ET.SubElement(ss, "CohesionFnNum").text = "1"
        if phi is not None:
            ET.SubElement(ss, "PhiPrime").text = str(phi)
    fns = root.find("Functions")
    if fns is None:
        fns = ET.SubElement(root, "Functions")
    mat = ET.SubElement(fns, "Material")
    ss = ET.SubElement(mat, "StressStrain")
    cfs = ET.SubElement(ss, "CohesionFns", Len="1")
    fn = ET.SubElement(cfs, "CohesionFn")
    ET.SubElement(fn, "ID").text = "1"
    ET.SubElement(fn, "Name").text = "strength line"
    ET.SubElement(fn, "Function").text = (
        f"Spline(OutputParam=CohesionPrime,InputParam={input_param},Smooth=100,"
        f"Tension=100,SlopeBefore=0,SlopeAfter=0,LogInput=false,LogOutput=false)")
    pts = ET.SubElement(fn, "Points", Len=str(len(points)))
    for x, y in points:
        ET.SubElement(pts, "Point", X=str(x), Y=str(y))


def check_spatial_strength():
    """A Spatial Mohr-Coulomb cohesion that is a straight line rising with depth, on
    phi = 0, is XSLOPE's cp (SLOPE/W's own SHANSEP example has one). Any other
    function is replaced by its lowest value, and the notes name the material, the
    function and the value used."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        cases = {"line": ([(0.0, 40.0), (8.0, 20.0)], "Y", None),
                 "friction": ([(0.0, 40.0), (8.0, 20.0)], "Y", 20.0),
                 "x": ([(0.0, 30.0), (30.0, 18.0), (60.0, 25.0)], "X", None)}
        got = {}
        for name, (pts, inp, phi) in cases.items():
            p = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, a=pts, b=inp, c=phi: _set_spatial(r, a, b, c))
            _g, got[name] = _import(p, 1, critical_surface=False)
        m = _mat(got["line"][0], "foundation")
        if (m["option"], m["c"], m["cp"], m["r_elev"], m["phi"]) != \
                ("cp", 20.0, 2.5, 8.0, 0.0):
            fails.append(f"8: a cohesion line 40 at y = 0 to 20 at y = 8 imported as "
                         f"{m['option']} c={m['c']} cp={m['cp']} r_elev={m['r_elev']}, "
                         f"not cp 20 / 2.5 below y = 8")
        if not any("cp option" in c for c in got["line"][1]):
            fails.append("8: the cp mapping was not stated in the import notes")
        m = _mat(got["friction"][0], "foundation")
        if (m["option"], m["c"], m["phi"]) != ("mc", 20.0, 20.0) or not any(
                "'foundation'" in c and "lowest" in c for c in got["friction"][1]):
            fails.append(f"8: a cohesion line on phi = 20 imported as {m['option']} "
                         f"c={m['c']} phi={m['phi']}, not mc with the lowest c, 20, "
                         f"and a note (XSLOPE's cp takes no friction angle)")
        m = _mat(got["x"][0], "foundation")
        if (m["option"], m["c"]) != ("mc", 18.0) or not any(
                "'foundation'" in c and "'strength line'" in c and "c = 18" in c
                for c in got["x"][1]):
            fails.append(f"8: a cohesion function of x imported as {m['option']} "
                         f"c={m['c']}, or without a note naming the material, the "
                         f"function and the value used")

        path = _slopew_example(
            td, "SLOPE2D/SHANSEP - Stress History and Normalized Soil Engineering "
                "Property.gsz")
        if path is not None:
            from xslope.solve import spencer
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            a = next(a for a in g["analyses"] if a["name"].startswith("4 "))
            _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
            got = _critical_fs(g, a, sd, spencer)
            if got is None or abs(got[0] / got[1] - 1.0) > 0.005:
                fails.append(f"8: SLOPE/W's Spatial Mohr-Coulomb example solves to "
                             f"{got} on its critical circle (XSLOPE, SLOPE/W); expected "
                             f"within 0.5%")
    return fails


# --------------------------------------------------------------------------------
# 9. Reinforcement: the untyped default, the bond length, F of S dependence, piles
# --------------------------------------------------------------------------------

def check_anchor_import():
    """A product with no <Type> is GeoStudio's default, an anchor (axial). An anchor
    develops pullout over its <BondLength> only, so its capacity is the smaller of
    the tensile capacity and pullout x bond length. <FofSDependent>true is passive.
    A shear force is named in the notes. A pile carries only its shear force, so it
    imports as one tangent '(shear)' line, or as an XSLOPE pile row when that shear
    is perpendicular to it; on SLOPE/W's Yamagami example its critical circle solves to
    within 1% of SLOPE/W's."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        products = {
            "untyped": {"Name": "bar", "ID": "1", "Spacing": "2", "BondLength": "5",
                        "Tensile": "1000", "PlateCapacity": "1000",
                        "PulloutResistance": "100"},
            "fofs": {"Name": "bar", "ID": "1", "Spacing": "2", "BondLength": "5",
                     "Tensile": "1000", "PlateCapacity": "1000",
                     "PulloutResistance": "100", "FofSDependent": "true", "Shear": "50"},
            "nail": {"Name": "bar", "ID": "1", "Type": "Nail", "Spacing": "2",
                     "BondLength": "5", "Tensile": "1000", "PlateCapacity": "1000",
                     "PulloutResistance": "100"},
            "pile": {"Name": "pile", "ID": "1", "Type": "Pile", "Shear": "50"},
            "pile_perp": {"Name": "pile", "ID": "1", "Type": "Pile", "Shear": "50",
                          "ShearOption": "Perpendicular"},
        }
        got = {}
        for name, prod in products.items():
            p = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, q=prod: _add_reinforcement(r, q))
            _g, got[name] = _import(p, 1, critical_surface=False)
        rl = got["untyped"][0]["reinforcement_lines"][0]
        # rate 100 / 2 = 50 per unit length over 5 -> 250, below 1000 / 2 = 500
        if (rl["type"], rl["dir"], rl["appl"]) != ("anchor", "axial", "active") or \
                not _close(rl["t_max"], 250.0) or not _close(max(rl["lp1"], rl["lp2"]),
                                                             5.0):
            fails.append(f"9: an untyped product with a 5 m bond imported as "
                         f"{rl['type']}/{rl['dir']}/{rl['appl']} t_max={rl['t_max']} "
                         f"lp={rl['lp1']}, not an axial anchor at 250 over 5")
        cav = got["untyped"][1]
        if not any("no type" in c and "anchor" in c for c in cav) or \
                not any("bond length" in c for c in cav):
            fails.append("9: the anchor default and the bond length were not stated")
        rl = got["fofs"][0]["reinforcement_lines"][0]
        if rl["appl"] != "passive":
            fails.append("9: an F of S dependent product did not import as passive")
        if not any("shear force" in c for c in got["fofs"][1]):
            fails.append("9: a dropped shear force was not stated")
        rl = got["nail"][0]["reinforcement_lines"][0]
        if not _close(rl["t_max"], 500.0):
            fails.append(f"9: a nail's BondLength capped it at {rl['t_max']}; nails are "
                         f"bonded over their whole length")
        # A pile carries only its shear force: one tangent '(shear)' line, the full
        # force wherever it is crossed, and no axial line.
        lines = got["pile"][0].get("reinforcement_lines") or []
        if len(lines) != 1 or lines[0]["dir"] != "tangent" or \
                not _close(lines[0]["t_max"], 50.0) or \
                (lines[0]["lp1"], lines[0]["lp2"], lines[0]["tend1"],
                 lines[0]["tend2"]) != (0.0, 0.0, 0.0, 0.0) or \
                not lines[0]["label"].endswith("(shear)"):
            fails.append(f"9: a pile with a shear force of 50 imported as "
                         f"{[(r['label'], r['dir'], r['t_max']) for r in lines]}, not "
                         f"one tangent '(shear)' line at 50 with no development length")
        cav = got["pile"][1]
        if not any("pile 'pile'" in c and "'(shear)'" in c for c in cav):
            fails.append("9: the pile's shear line was not described in the notes")
        if any("does not map" in c for c in cav):
            fails.append("9: a Pile product was still named as a type XSLOPE does not "
                         "map")
        lines = got["pile_perp"][0].get("reinforcement_lines") or []
        piles = got["pile_perp"][0].get("pile_lines") or []
        if lines or len(piles) != 1 or not _close(piles[0]["H"], 50.0) or \
                not any("pile 'pile'" in c and "perpendicular" in c
                        and "XSLOPE pile" in c for c in got["pile_perp"][1]):
            fails.append(f"9: a pile with a perpendicular shear of 50 imported "
                         f"{len(lines)} line(s) and piles {piles}; expected one "
                         f"XSLOPE pile with H = 50, named in the notes")

        from xslope.solve import janbu, spencer
        path = _vendor("Yamagami Stabilizing Piles.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            a = next(a for a in g["analyses"] if a["name"] == "2 With pile installed")
            _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
            got_fs = _critical_fs(g, a, sd, spencer)
            if got_fs is None or abs(got_fs[0] / got_fs[1] - 1.0) > 0.01:
                fails.append(f"9: Yamagami stabilizing piles, {a['name']}: {got_fs} on "
                             f"SLOPE/W's critical circle (XSLOPE, SLOPE/W); expected "
                             f"within 1%")
        path = _vendor("Pockoski and Duncan - Reinforcement.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            for a in g["analyses"]:
                solver = {"Janbu": janbu, "Spencer": spencer}.get(a["method"])
                if solver is None or "single" in a["name"]:
                    continue
                _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
                got_fs = _critical_fs(g, a, sd, solver)
                if got_fs is None or abs(got_fs[0] / got_fs[1] - 1.0) > 0.03:
                    fails.append(f"9: Pockoski and Duncan's tieback, {a['name']}: "
                                 f"{got_fs} on SLOPE/W's critical circle (XSLOPE, "
                                 f"SLOPE/W); expected within 3%")
        path = _slopew_example(td, "SLOPE2D/Reinforcement with Anchors.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            for a in g["analyses"]:
                _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
                got_fs = _critical_fs(g, a, sd, spencer)
                if got_fs is None or abs(got_fs[0] / got_fs[1] - 1.0) > 0.005:
                    fails.append(f"9: Reinforcement with Anchors, {a['name']}: "
                                 f"{got_fs} on SLOPE/W's critical circle (XSLOPE, "
                                 f"SLOPE/W); expected within 0.5%")
    return fails


# --------------------------------------------------------------------------------
# 10. Saved slip circles of a search with a moment axis
# --------------------------------------------------------------------------------

def check_axis_rows():
    """A search with a moment axis writes the axis as every saved row's center. The
    circle whose columns are saved gets its center back from them; the other rows
    are 'axis' rows and are not rebuilt as circles."""
    import math
    from xslope.geostudio import _axis_circle_from_columns
    fails = []
    xc, yc, r = 40.0, 25.0, 20.0
    angles = [math.radians(a) for a in range(230, 311, 10)]
    pts = [(xc + r * math.cos(t), yc + r * math.sin(t)) for t in angles]
    lines = ["XLeft,XRight,YBackBotLeft,YBackBotRight"]
    lines += [f"{a[0]},{b[0]},{a[1]},{b[1]}" for a, b in zip(pts, pts[1:])]
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("a/001/column_7.csv", "\n".join(lines))
        zf.writestr("a/001/column_8.csv", "\n".join(lines[:3] + ["1,2,3,9", "2,3,9,3"]))
    fit = _axis_circle_from_columns(zipfile.ZipFile(buf), "a/001/",
                                    [{"SlipNum": "7"}, {"SlipNum": "8"}])
    if "7" not in fit or max(abs(fit["7"][0] - xc), abs(fit["7"][1] - yc),
                             abs(fit["7"][2] - r)) > 1e-9:
        fails.append(f"10: a saved circle's columns gave center {fit.get('7')}, not "
                     f"({xc}, {yc}, {r})")
    if "8" in fit:
        fails.append("10: columns that are not one circle were fitted as one")

    with tempfile.TemporaryDirectory() as td:
        path = _slopew_example(td, "SLOPE2D/Reinforcement with Anchors.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz, read_gsz_results
            g = read_gsz(path)
            a = next(a for a in g["analyses"] if a["name"].startswith("2 "))
            rows = read_gsz_results(g, a["name"])
            circles = [t for t in rows if t["circular"]]
            if len(circles) != 1 or {t["kind"] for t in rows} != {"axis", "circle"}:
                fails.append(f"10: the anchors example's axis search gave "
                             f"{len(circles)} circles and kinds "
                             f"{sorted({t['kind'] for t in rows})}")
            elif abs(circles[0]["xo"] - 187.644) > 0.01 or \
                    abs(circles[0]["yo"] - 119.339) > 0.01:
                fails.append(f"10: its critical circle's center came back as "
                             f"({circles[0]['xo']:.3f}, {circles[0]['yo']:.3f}), not "
                             f"(187.644, 119.339)")
    return fails


# --------------------------------------------------------------------------------
# 11. A surcharge over a vertical face
# --------------------------------------------------------------------------------

def _wall_model(dloads):
    """One soil behind a 7 m vertical face at x = 20: crest y = 12, toe y = 5."""
    from shapely.geometry import Polygon
    from xslope.geostudio import _blank_material
    from xslope.fileio import build_ground_surface_from_polygons
    soil = dict(_blank_material("soil"), option="mc", gamma=18.0, c=10.0, phi=30.0,
                u="none")
    polygons = [{"mat_id": 0, "polygon": Polygon(
        [(0, 0), (40, 0), (40, 5), (20, 5), (20, 12), (0, 12)])}]
    ground, domain = build_ground_surface_from_polygons(polygons)
    sd = _built_model()
    sd.update(polygons=polygons, materials=[soil], ground_surface=ground,
              domain_polygon=domain, piezo_line=[], dloads=dloads,
              circles=[{"Xo": 26.0, "Yo": 16.0, "R": 12.0, "Depth": None}])
    return sd


def check_surcharge_vertical_face():
    """A SLOPE/W surcharge loads each column from the ground across its top, so a
    vertical face under the surcharge line carries none of it. It used to import as
    a pressure growing down the face, pushing the wall back into the slope."""
    import math
    from xslope.slice import generate_slices
    fails = []
    with tempfile.TemporaryDirectory() as td:
        # Exported as a GeoStudio surcharge whose line runs out to the crest edge,
        # so at x = 20 it stands over the 7 m face too.
        crest = [[{"X": 0.0, "Y": 12.0, "Normal": 10.0},
                  {"X": 20.0, "Y": 12.0, "Normal": 10.0}]]
        out, _ = _export(_wall_model(crest), td, "wall")
        _g, (sd, _cav) = _import(out, 1, critical_surface=False)
        face = [p for b in sd["dloads"] for p in b
                if abs(p["X"] - 20.0) < 1e-9 and p["Y"] < 12.0 - 1e-9]
        if face or len(sd["dloads"]) != 1:
            fails.append(f"11: a surcharge over a crest ending at a vertical face "
                         f"imported as {sd['dloads']}, loading the face")
        ok, res = _quiet(generate_slices, sd, circle=sd["circles"][0] if sd.get(
            "circles") else {"Xo": 26.0, "Yo": 16.0, "R": 12.0, "Depth": None},
            num_slices=30, debug=False, check_inputs=False)
        if ok:
            df = res[0]
            fx = float((df["dload"] * df["beta"].map(
                lambda b: math.sin(math.radians(b)))).sum())
            if abs(fx) > 1e-6:
                fails.append(f"11: the surcharge pushes {fx:.3g} sideways on a circle "
                             f"through the wall; SLOPE/W's surcharge is a weight")

        path = _slopew_example(
            td, "SLOPE2D/Stability of a Mechanically Stabilized Earth Wall.gsz")
        if path is not None:
            from xslope.solve import mprice
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            a = next(a for a in g["analyses"] if a["name"].startswith("b "))
            _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
            got = _critical_fs(g, a, sd, lambda d: mprice(d, f_type="half_sine"))
            if got is None or abs(got[0] / got[1] - 1.0) > 0.005:
                fails.append(f"11: SLOPE/W's MSE wall, analysis b, solves to {got} on "
                             f"its critical circle (XSLOPE, SLOPE/W); expected within "
                             f"0.5%")
    return fails


# --------------------------------------------------------------------------------
# 12. An anchor's pullout on its bonded perimeter
# --------------------------------------------------------------------------------

def check_bond_perimeter():
    """An anchor or nail with a <BondDiameter> states its pullout as a shear strength
    on the grout: SLOPE/W multiplies it by pi x the diameter. With no diameter it is
    a force per unit length, as before."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        products = {
            "dia": {"Name": "bar", "ID": "1", "Spacing": "2", "BondDiameter": "0.15",
                    "Tensile": "1000", "PlateCapacity": "1000",
                    "PulloutResistance": "100"},
            "nodia": {"Name": "bar", "ID": "1", "Spacing": "2", "Tensile": "1000",
                      "PlateCapacity": "1000", "PulloutResistance": "100"},
        }
        got = {}
        for name, prod in products.items():
            p = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, q=prod: _add_reinforcement(r, q))
            _g, got[name] = _import(p, 1, critical_surface=False)
        import math
        rl = got["dia"][0]["reinforcement_lines"][0]
        rate = 100.0 * math.pi * 0.15 / 2.0
        if not _close(rl["lp1"], 500.0 / rate):
            fails.append(f"12: a 100 kPa pullout on a 0.15 m bond imported with Lp = "
                         f"{rl['lp1']:.4g}, not 500 / (100 x pi x 0.15 / 2) = "
                         f"{500.0 / rate:.4g}")
        if not any("pi x the bond diameter" in c for c in got["dia"][1]):
            fails.append("12: the bonded perimeter was not stated in the notes")
        rl = got["nodia"][0]["reinforcement_lines"][0]
        if not _close(rl["lp1"], 10.0):
            fails.append(f"12: a pullout with no bond diameter imported with Lp = "
                         f"{rl['lp1']:.4g}, not 500 / 50 = 10")

        path = _slopew_example(td, "SLOPE2D/Eurocode design Case 2.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            _g, (sd, _cav) = _import(path, g["analyses"][0]["id"],
                                     critical_surface=False)
            # SLOPE/W's own number (its example's Figure 13): 131.947 kN of pullout
            # on the upper anchors, 120 kPa x pi x 0.15 m over 7 m at a 3 m spacing.
            upper = [r["t_max"] for r in sd["reinforcement_lines"]
                     if r["label"] == "New Reinforcement"]
            if not upper or any(abs(t - 131.947) > 5e-4 for t in upper):
                fails.append(f"12: Eurocode Case 2's upper anchors imported at "
                             f"{upper}, not SLOPE/W's 131.947")
    return fails


# --------------------------------------------------------------------------------
# 13. An anchor's shear force
# --------------------------------------------------------------------------------

def check_anchor_shear():
    """An anchor's or nail's <Shear> acts parallel to the slip surface where it
    crosses the bar: a tangent line on the same bar, with no development length. A
    shear perpendicular to the bar is not imported, and the notes say so."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        common = {"Name": "bar", "ID": "1", "Spacing": "2", "Tensile": "1000",
                  "PlateCapacity": "1000", "PulloutResistance": "100", "Shear": "50"}
        products = {"parallel": dict(common),
                    "fofs": dict(common, FofSDependent="true"),
                    "perp": dict(common, ShearOption="Perpendicular")}
        got = {}
        for name, prod in products.items():
            p = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, q=prod: _add_reinforcement(r, q))
            _g, got[name] = _import(p, 1, critical_surface=False)
        lines = got["parallel"][0]["reinforcement_lines"]
        shear = [r for r in lines if r["dir"] == "tangent"]
        if len(lines) != 2 or len(shear) != 1:
            fails.append(f"13: an anchor with a shear force imported as "
                         f"{[(r['label'], r['dir']) for r in lines]}, not an axial line "
                         f"and a tangent '(shear)' line")
        else:
            s, bar = shear[0], next(r for r in lines if r["dir"] == "axial")
            if (s["label"], s["type"], s["appl"], s["lp1"], s["lp2"], s["tend1"],
                    s["tend2"]) != ("bar (shear)", "anchor", "active", 0.0, 0.0, 0.0,
                                    0.0) or not _close(s["t_max"], 25.0) or \
                    (s["x1"], s["y1"], s["x2"], s["y2"]) != \
                    (bar["x1"], bar["y1"], bar["x2"], bar["y2"]):
                fails.append(f"13: the shear line came in as {s}, not 50 / 2 = 25 on "
                             f"the bar with no development length")
        if not any("'(shear)'" in c for c in got["parallel"][1]):
            fails.append("13: the shear line was not described in the notes")
        shear = [r for r in got["fofs"][0]["reinforcement_lines"]
                 if r["dir"] == "tangent"]
        if len(shear) != 1 or shear[0]["appl"] != "passive":
            fails.append("13: an F of S dependent anchor's shear line is not passive")
        if any(r["dir"] == "tangent" for r in got["perp"][0]["reinforcement_lines"]) \
                or not any("perpendicular" in c for c in got["perp"][1]):
            fails.append("13: a shear perpendicular to the bar was imported, or its "
                         "omission was not stated")

        path = _slopew_example(td, "SLOPE2D/Reinforcement with Anchors.gsz")
        if path is not None:
            from xslope.solve import spencer
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            a = next(a for a in g["analyses"] if a["name"].startswith("4 "))
            _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
            got_fs = _critical_fs(g, a, sd, spencer)
            if got_fs is None or abs(got_fs[0] / got_fs[1] - 1.0) > 0.005:
                fails.append(f"13: Reinforcement with Anchors, {a['name']}: {got_fs} "
                             f"on SLOPE/W's critical circle (XSLOPE, SLOPE/W); "
                             f"expected within 0.5%")
    return fails


# --------------------------------------------------------------------------------
# 14. Reinforcement on export: F of S dependence, bond length, shear
# --------------------------------------------------------------------------------

def check_reinforcement_export():
    """Appl = passive goes out as <FofSDependent>true, an anchor's Lp shorter than
    the bar as its <BondLength>, and a '(shear)' line as its bar's <Shear>; all three
    come back on import."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        sd = _built_model()
        bar = {"x1": 40.0, "y1": 18.0, "x2": 55.0, "y2": 12.0, "t_max": 250.0,
               "t_res": float("nan"), "lp1": 5.0, "lp2": 5.0, "tend1": 500.0,
               "tend2": 0.0, "E": float("nan"), "area": float("nan"), "spacing": 1.0,
               "label": "bar", "type": "anchor", "dir": "axial", "appl": "passive",
               "adhesion": float("nan"), "delta": float("nan")}
        shear = dict(bar, label="bar (shear)", dir="tangent", t_max=25.0, lp1=0.0,
                     lp2=0.0, tend1=0.0, tend2=0.0)
        sd["reinforcement_lines"] = [bar, shear]
        out, _cav = _export(sd, td, "reinf")
        root, _ = _root(out)
        prods = root.findall("./Reinforcements/Reinforcement")
        if len(prods) != 1:
            fails.append(f"14: a bar and its shear line were written as {len(prods)} "
                         f"products, not one")
        p = next((p for p in prods if p.findtext("Name") == "bar"), None)
        if p is None:
            fails.append("14: the bar was not written")
        else:
            if p.findtext("FofSDependent") != "true":
                fails.append("14: Appl = passive was not written as <FofSDependent>")
            if not (p.findtext("BondLength") and _close(p.findtext("BondLength"), 5.0)):
                fails.append(f"14: an anchor with Lp = 5 was written with BondLength "
                             f"{p.findtext('BondLength')}")
            if not (p.findtext("Shear") and _close(p.findtext("Shear"), 25.0)):
                fails.append(f"14: its shear line was written as Shear "
                             f"{p.findtext('Shear')}, not 25")
        _g, (back, cav) = _import(out, 1, critical_surface=False)
        key = ("label", "type", "dir", "appl", "t_max", "lp1", "lp2", "tend1", "tend2")
        want = sorted(tuple(round(r[k], 9) if isinstance(r[k], float) else r[k]
                            for k in key) for r in (bar, shear))
        have = sorted(tuple(round(r[k], 9) if isinstance(r[k], float) else r[k]
                            for k in key) for r in back.get("reinforcement_lines", []))
        if have != want:
            fails.append(f"14: the reinforcement came back as {have}, not {want}")
        if not any("bond length" in c for c in cav):
            fails.append("14: the re-imported anchor is not bonded over its bond length")
    return fails


# --------------------------------------------------------------------------------
# 15. A shear-normal strength curve that is a Hoek-Brown envelope
# --------------------------------------------------------------------------------

def _set_shear_normal(root, points):
    """Make the foundation a ShearNormalFn material on the curve ``points``
    [(normal stress, shear strength), ...]."""
    for m in root.findall(ST):
        if m.findtext("Name") != "foundation":
            continue
        m.find("SlopeModel").text = "ShearNormalFn"
        ET.SubElement(m.find("StressStrain"), "StrengthFnNum").text = "1"
    fns = root.find("Functions")
    if fns is None:
        fns = ET.SubElement(root, "Functions")
    ss = ET.SubElement(ET.SubElement(fns, "Material"), "StressStrain")
    fn = ET.SubElement(ET.SubElement(ss, "StrengthFns", Len="1"), "StrengthFn")
    ET.SubElement(fn, "ID").text = "1"
    ET.SubElement(fn, "Name").text = "rock"
    ET.SubElement(fn, "Function").text = (
        "Spline(OutputParam=ShearStress,InputParam=NormalStress,Smooth=100,"
        "Tension=100,SlopeBefore=Calc,SlopeAfter=Calc,LogInput=false,LogOutput=false)")
    pts = ET.SubElement(fn, "Points", Len=str(len(points)))
    for x, y in points:
        ET.SubElement(pts, "Point", X=repr(float(x)), Y=repr(float(y)))


def _hb_envelope(sigma_n, sci, mb, s, a):
    """Hoek-Brown shear strength at each normal stress, from Balmer's
    transformation: sigma3 by bisection, zero at the tensile apex."""
    import numpy as np
    from xslope.hoekbrown import _balmer
    st = -s * sci / mb
    out = []
    for target in np.asarray(sigma_n, dtype=float):
        if target <= st:
            out.append(0.0)
            continue
        lo, hi = st, target + 1.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if float(_balmer(mid, sci, mb, s, a)[0]) > target:
                hi = mid
            else:
                lo = mid
        out.append(float(_balmer(0.5 * (lo + hi), sci, mb, s, a)[1]))
    return np.array(out)


def check_shear_normal_hoek_brown():
    """A ShearNormalFn curve whose points lie on a Generalized Hoek-Brown envelope
    imports as option hb, with D = 0 and a note that the fit cannot separate
    sigma_ci, m_i and D. Any other curve imports as XSLOPE's power curve (option
    pow) fitted by least squares, with a note giving the misfit."""
    import numpy as np
    from xslope.hoekbrown import hb_constants
    fails = []
    mb, s, a = (float(v) for v in hb_constants(45.0, 12.0, 0.0))
    sci = 5000.0
    st = -s * sci / mb
    sn = np.concatenate(([st], st + (2000.0 - st) * np.linspace(0.02, 1.0, 15) ** 2))
    tau = _hb_envelope(sn, sci, mb, s, a)
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        bent = tau.copy()
        bent[7] *= 1.01                       # one point 1% off the envelope
        got = {}
        for name, t in (("hb", tau), ("bent", bent)):
            p = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, q=list(zip(sn, t)): _set_shear_normal(r, q))
            _g, got[name] = _import(p, 1, critical_surface=False)
        m = _mat(got["hb"][0], "foundation")
        if m["option"] != "hb" or m.get("hb_d") != 0.0:
            fails.append(f"15: a shear-normal curve on a Hoek-Brown envelope imported "
                         f"as {m['option']} (hb_d {m.get('hb_d')}), not hb with D = 0")
        else:
            mb2, s2, a2 = (float(v) for v in hb_constants(m["hb_gsi"], m["hb_mi"], 0.0))
            back = _hb_envelope(sn, m["hb_sci"], mb2, s2, a2)
            if np.abs(back - tau).max() > 1e-6 * tau.max():
                fails.append("15: the imported hb envelope is not the curve's")
        if not any("'foundation'" in c and "D was set to 0" in c and "GSI" in c
                   for c in got["hb"][1]):
            fails.append("15: the hb mapping and D = 0 were not stated in the notes")
        m = _mat(got["bent"][0], "foundation")
        if m["option"] != "pow" or not any(
                "'foundation'" in c and "shear-normal" in c and "power curve" in c
                and "root mean square" in c for c in got["bent"][1]):
            fails.append(f"15: a curve 1% off a Hoek-Brown envelope imported as "
                         f"{m['option']}, or without the power-curve note and its "
                         f"misfit")

        path = _slopew_example(td, "SLOPE2D/Eurocode design Case 2.gsz")
        if path is not None:
            from xslope.solve import mprice
            from xslope.geostudio import read_gsz
            g = read_gsz(path)
            a = g["analyses"][0]
            _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
            got_fs = _critical_fs(g, a, sd, lambda d: mprice(d, f_type="half_sine"))
            if got_fs is None or abs(got_fs[0] / got_fs[1] - 1.0) > 0.015:
                fails.append(f"15: Eurocode Case 2, {a['name']}: {got_fs} on SLOPE/W's "
                             f"critical circle (XSLOPE, SLOPE/W); expected within 1.5%")
        path = _slopew_example(td, "SLOPE2D/Material Model Shear Normal.gsz")
        if path is not None:
            _g, (sd, cav) = _import(path, 1, critical_surface=False)
            if any(m["option"] != "pow" for m in sd["materials"]) or sum(
                    "shear-normal" in c and "power curve" in c for c in cav) != 2:
                fails.append("15: SLOPE/W's Material Model Shear Normal curves, which "
                             "are not Hoek-Brown envelopes, were not fitted with the "
                             "power curve, or lost their notes")
    return fails


def _set_hoek_brown(root, fields):
    """Make the foundation a SLOPE/W HoekBrown material with StressStrain ``fields``
    {tag: text}; a tag set to None is left out."""
    for m in root.findall(ST):
        if m.findtext("Name") != "foundation":
            continue
        m.find("SlopeModel").text = "HoekBrown"
        ss = m.find("StressStrain")
        for tag in ("CohesionPrime", "PhiPrime"):
            for el in ss.findall(tag):
                ss.remove(el)
        for tag, text in fields.items():
            if text is not None:
                ET.SubElement(ss, tag).text = text


def check_hoek_brown_model():
    """16. SLOPE/W's Hoek-Brown model. The generalized form (sigma_ci, m_i, GSI, D)
    imports as option hb with those four values; with m_i left blank, as SLOPE/W's
    own example leaves it, m_i = 10, which its saved results are, with a note; the
    original form (m_b and s given, a = 0.5) has no hb equivalent and imports with no
    strength and a note. It used to import as Mohr-Coulomb with c = phi = 0 and an
    unread-fields note. On SLOPE/W's examples: Pit Slope Design within 1% on every
    analysis's critical circle (was -58%), Material Model Hoek Brown analysis 1
    within 1% (no circle solved before)."""
    fails = []
    gen = {"UniaxialCompressiveStrength": "20000", "GeologicalStrengthIndex": "35",
           "IntactRockParam": "12", "DisturbanceFactor": "0.5",
           "MaxConfiningStress": "500", "IsHoekBrownDerivedCalc": "true"}
    cases = {"gen": gen, "no_mi": dict(gen, IntactRockParam=None),
             "orig": {"UniaxialCompressiveStrength": "20000", "HoekBrownMB": "0.045",
                      "HoekBrownS": "1e-06", "MaxConfiningStress": "500"}}
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        got = {}
        for name, fields in cases.items():
            q = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, f=fields: _set_hoek_brown(r, f))
            _g, got[name] = _import(q, 1, critical_surface=False)
        want = {"gen": (20000.0, 35.0, 12.0, 0.5), "no_mi": (20000.0, 35.0, 10.0, 0.5)}
        for name, w in want.items():
            m = _mat(got[name][0], "foundation")
            have = (m.get("hb_sci"), m.get("hb_gsi"), m.get("hb_mi"), m.get("hb_d"))
            if m["option"] != "hb" or have != w:
                fails.append(f"16 {name}: imported as {m['option']} {have}, not hb {w}")
            if any("does not read" in c and "'foundation'" in c for c in got[name][1]):
                fails.append(f"16 {name}: the rock fields were reported as unread")
        if not any("'foundation'" in c and "m_i left blank" in c and "m_i = 10" in c
                   for c in got["no_mi"][1]):
            fails.append("16 no_mi: the default m_i = 10 was not stated in the notes")
        m = _mat(got["orig"][0], "foundation")
        if m["option"] != "mc" or m.get("c") or m.get("phi") or not any(
                "'foundation'" in c and "original Hoek-Brown" in c
                for c in got["orig"][1]):
            fails.append(f"16 orig: the original form imported as {m['option']} "
                         f"c {m.get('c')} phi {m.get('phi')}, or without its note")

        from xslope.solve import mprice
        from xslope.geostudio import read_gsz
        mp = (lambda d: mprice(d, f_type="half_sine"))
        for member, aids in (("SLOPE2D/Pit Slope Design with Multiple Geometries.gsz", None),
                             ("SLOPE2D/Material Model Hoek Brown.gsz", [0])):
            path = _slopew_example(td, member)
            if path is None:
                continue
            g = read_gsz(path)
            for i, a in enumerate(g["analyses"]):
                if aids is not None and i not in aids:
                    continue
                _g, (sd, _cav) = _import(path, a["id"], critical_surface=False)
                if not any(mm["option"] == "hb" for mm in sd["materials"]):
                    continue
                fs = _critical_fs(g, a, sd, mp)
                if fs is None or abs(fs[0] / fs[1] - 1.0) > 0.01:
                    fails.append(f"16: {os.path.basename(member)}, {a['name']}: {fs} on "
                                 f"SLOPE/W's critical circle (XSLOPE, SLOPE/W); expected "
                                 f"within 1%")
    return fails


# --------------------------------------------------------------------------------
# 17. A tension crack line that starts on a vertical face
# --------------------------------------------------------------------------------

def _crack_note(sd_cav):
    _sd, cav = sd_cav
    return next((c for c in cav if "crack" in c.lower()), "")


def check_crack_on_vertical_face():
    """17. A SLOPE/W tension crack line whose first point is on a vertical face. The
    depth there was read against the toe, not the crest above it, so the point was
    dropped: a crack rising toward the face imported with a plain "imported at depth"
    note and no word that XSLOPE's constant depth is not SLOPE/W's crack. Pockoski and
    Duncan's Soil Nails (2.49 deep at the wall, 12.85 behind it) scored 17% low with
    no warning."""
    from xslope.geostudio import read_gsz, gsz_to_slope_data
    fails = []
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    # _wall_model mirrored: toe on the left, so the ground line meets the foot of the
    # face (x = 20, y = 5) before its top (y = 12), as in Pockoski's wall.
    sd0 = _wall_model([])
    polygons = [{"mat_id": 0, "polygon": Polygon(
        [(0, 0), (40, 0), (40, 12), (20, 12), (20, 5), (0, 5)])}]
    ground, domain = build_ground_surface_from_polygons(polygons)
    sd0.update(polygons=polygons, ground_surface=ground, domain_polygon=domain,
               circles=[{"Xo": 14.0, "Yo": 16.0, "R": 12.0, "Depth": None}])
    with tempfile.TemporaryDirectory() as td:
        out, _ = _export(sd0, td, "crack")
        g = read_gsz(out)
        aid = next(iter(g["stability"]))
        for coords, want_depth, varying in (
                ([(20.0, 11.0), (35.0, 8.0), (40.0, 8.0)], 4.0, True),
                ([(20.0, 8.0), (40.0, 8.0)], 4.0, False)):
            g2 = dict(g, stability=dict(g["stability"]))
            g2["stability"][aid] = dict(g["stability"][aid], tcrack={
                "option": "Surface", "pct_water": 0.0, "angle": None, "coords": coords})
            sd, cav = _quiet(gsz_to_slope_data, g2, aid, critical_surface=False)
            note = _crack_note((sd, cav))
            if not _close(sd["tcrack_depth"], want_depth, 1e-9):
                fails.append(f"17: crack {coords} imported at depth "
                             f"{sd['tcrack_depth']}; expected {want_depth}")
            if varying and "varying depth (1.00 to 4.00" not in note:
                fails.append(f"17: a crack 1 deep at the wall face and 4 behind it "
                             f"imported with the note {note!r}; it must say the depth "
                             f"varies")
            if not varying and "imported at depth 4.00" not in note:
                fails.append(f"17: a level crack meeting the wall face imported with "
                             f"the note {note!r}; expected a constant depth of 4.00")

        path = _vendor("Pockoski and Duncan - Soil Nails.gsz")
        if path is not None:
            note = _crack_note(_import(path, 1, critical_surface=False)[1])
            if "varying depth (2.49 to 12.85" not in note:
                fails.append(f"17: Pockoski and Duncan's Soil Nails imported with the "
                             f"crack note {note!r}; it must say the crack varies from "
                             f"2.49 to 12.85 deep")
    return fails


# --------------------------------------------------------------------------------
# Batch A of the 2026-12 import audit (r2_geostudio_audit, rows I#), checks 18-25.
# --------------------------------------------------------------------------------

def _example(td, zip_name, member):
    """One file of one of SLOPE/W's 2025.2 example zips, written to ``td``, or None."""
    z = os.path.join(GSZ_DOWNLOADS, zip_name)
    if not os.path.isfile(z):
        return None
    try:
        data = zipfile.ZipFile(z).read(member)
    except KeyError:
        return None
    p = os.path.join(td, os.path.basename(member).replace(" ", "_"))
    with open(p, "wb") as fh:
        fh.write(data)
    return p


def _entry(root):
    return root.find("./StabilityItems/StabilityItem/Entry")


def _new_slip(root):
    """An empty <SlipSurface> on the analysis, in place of the one the export wrote.
    The export writes the model's own surface and slice count there; the checks that
    build SLOPE/W's search themselves start from an empty one."""
    entry = _entry(root)
    old = entry.find("SlipSurface")
    if old is not None:
        entry.remove(old)
    return ET.SubElement(entry, "SlipSurface")


def _control(root):
    entry = _entry(root)
    ctl = entry.find("Control")
    return ctl if ctl is not None else ET.SubElement(entry, "Control")


def _add_points(root, pts):
    """Append local DataPoints; returns their numbers."""
    dps = _entry(root).find("DataPoints")
    n = max(int(d.get("Number")) for d in dps)
    for k, (x, y) in enumerate(pts, start=1):
        ET.SubElement(dps, "DataPoint", Number=str(n + k), X=str(x), Y=str(y))
    dps.set("Len", str(len(dps)))
    return [n + k for k in range(1, len(pts) + 1)]


def _note(cav, *words):
    """The first caveat holding every one of ``words``, or ''."""
    return next((c for c in cav if all(w in c for w in words)), "")


def check_phi_b():
    """18 (I19, I20). SLOPE/W's unsaturated friction angle is <UnsatPhiB> on the
    material; the importer read <PhiB>, which no file has, and dropped it with no note.
    It imports as phi_b, and MaxSuction, where the material's piezometric surface has
    CapSuction on, as s_cap. A material whose suction strength comes from its
    water-content function (SlopeSuctionModel Function) takes no phi_b and is named."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def unsat(root, cap=True, function=False):
            _set_fill(root, UnsatPhiB="15", **({"SlopeSuctionModel": "Function"}
                                               if function else {}))
            ps = _entry(root).find("./PiezometricSurfaces/PiezometricSurface")
            ps.find("CapSuction").text = "true" if cap else "false"
            ps.find("MaxSuction").text = "20"
        got = {}
        for name, kw in (("capped", {}), ("uncapped", {"cap": False}),
                         ("function", {"function": True})):
            p = _mutate(base, os.path.join(td, f"{name}.gsz"),
                        lambda r, kw=kw: unsat(r, **kw))
            got[name] = _import(p, 1, critical_surface=False)[1]
        sd, cav = got["capped"]
        fill = _mat(sd, "fill")
        if fill.get("phi_b") != 15.0 or fill.get("s_cap") != 20.0:
            fails.append(f"18: <UnsatPhiB>15 with the suction capped at 20 imported as "
                         f"phi_b = {fill.get('phi_b')}, s_cap = {fill.get('s_cap')}")
        if not _note(cav, "'fill' (phi_b = 15)", "s_cap", "at 20"):
            fails.append("18: the phi_b note does not name the material, phi_b and cap")
        if any("threshold model" in c for c in cav):
            fails.append("18: the suction cap is still reported as not converted")
        fill = _mat(got["uncapped"][0], "fill")
        if fill.get("phi_b") != 15.0 or fill.get("s_cap") is not None:
            fails.append(f"18: an uncapped surface gave s_cap = {fill.get('s_cap')}")
        sd, cav = got["function"]
        if _mat(sd, "fill").get("phi_b") is not None or \
                not _note(cav, "'fill'", "volumetric water content function"):
            fails.append("18: a suction strength from the water-content function took "
                         "a phi_b, or was not named")

        from xslope.solve import mprice, spencer
        mp = lambda d: mprice(d, f_type="half_sine")   # noqa: E731
        zip_ = "2025.2 SLOPEW Examples.zip"
        for member, aid, solver in (("SLOPE2D/SLOPE Tutorial.gsz", 1, spencer),
                                    ("SLOPE2D/Basic Sensitivity Stability Analysis.gsz",
                                     1, spencer),
                                    ("SLOPE2D/Factors Controlling Rainfall-Induced "
                                     "Instability.gsz", 4, mp)):
            path = _example(td, zip_, member)
            if path is None:
                continue
            g, (sd, _cav) = _import(path, aid, critical_surface=False)
            a = next(a for a in g["analyses"] if a["id"] == aid)
            fs = _critical_fs(g, a, sd, solver)
            if fs is None or abs(fs[0] / fs[1] - 1.0) > 0.005:
                fails.append(f"18: {os.path.basename(member)}, {a['name']}: {fs} on "
                             f"SLOPE/W's critical circle (XSLOPE, SLOPE/W); expected "
                             f"within 0.5% (3% to 50% low without phi_b)")
    return fails


def check_entry_exit_arc():
    """19 (I54). An entry-and-exit search's surface is the arc between its entry and
    exit points. A circle through an exit at the toe runs on below the level ground
    beyond, and imported whole it slid a heavier mass: SLOPE/W's Tension cracks
    example, analyses 1 and 3, came out 44% and 47% high. The arc imports as a
    non-circular surface; a circle that stays inside the ranges is unchanged."""
    import math
    from shapely.geometry import LineString
    from xslope.geostudio import _entry_exit_arc
    fails = []
    ground = LineString([(0, 20), (20, 20), (30, 10), (50, 10)])
    # Through the toe, (30, 10), to the precision a saved file gives: a hair inside
    # the vertex, so the slicer finds no crossing there and runs on to x = 38.
    xo, yo = 34.0, 26.0
    r = math.hypot(30 - xo, 10 - yo) * (1.0 + 1e-9)
    got = _entry_exit_arc(ground, xo, yo, r, ((15.0, 22.0), (30.0, 30.0)))
    if not got:
        fails.append(f"19: a circle through the toe that runs on under the level "
                     f"ground gave {got!r}, not an arc")
    else:
        pts, (x_in, x_out), (_x_lo, x_hi) = got
        on_arc = all(abs(math.hypot(x - xo, y - yo) - r) <= 1e-6 * r
                     for x, y in pts[1:-1])
        if not on_arc or abs(x_out - 30.0) > 1e-9 or not 15.0 <= x_in <= 22.0 \
                or x_hi <= 30.0 + 1e-6 or pts[-1][0] != pts[-2][0]:
            fails.append(f"19: the arc runs {x_in:.4g} to {x_out:.4g} (full circle "
                         f"to {x_hi:.4g}); expected the arc from the crest to the toe, "
                         f"on the circle, with a stub at each end")
    inside = _entry_exit_arc(ground, 30.0, 40.0, math.hypot(30 - 30, 10 - 40) + 0.5,
                             ((0.0, 25.0), (25.0, 50.0)))
    if inside is not None:
        fails.append("19: a circle inside its ranges was cut")

    with tempfile.TemporaryDirectory() as td:
        path = _example(td, "2025.2 SLOPEW Examples.zip", "SLOPE2D/Tension cracks.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz_results
            from xslope.slice import generate_slices
            from xslope.solve import mprice
            for aid in (1, 2):
                g, (sd, cav) = _import(path, aid)
                a = next(a for a in g["analyses"] if a["id"] == aid)
                if sd.get("circles") or not sd.get("non_circ"):
                    fails.append(f"19: Tension cracks, {a['name']}: the full circle "
                                 f"was imported, not the arc")
                    continue
                ok, res = _quiet(generate_slices, sd, non_circ=sd["non_circ"],
                                 num_slices=30, debug=False, check_inputs=False)
                fs = _quiet(mprice, res[0], f_type="half_sine")[1]["FS"] if ok else None
                sw = min(t["fs"] for t in read_gsz_results(g, a["name"])
                         if t["circular"])
                if fs is None or abs(fs / sw - 1.0) > 0.005:
                    fails.append(f"19: Tension cracks, {a['name']}: the imported arc "
                                 f"solves to {fs} against SLOPE/W's {sw:.4f}; expected "
                                 f"within 0.5%")
    return fails


def check_method_and_slices():
    """20 (I61, I59). SLOPE/W's <Method> and <NumberOfSlicesPerSlip> become the main
    sheet's LEM method and Number of slices (30, SLOPE/W's default, when the tag is
    absent), and survive the written input file. A finite element stress method is
    named and leaves the method blank."""
    from xslope.geostudio import import_gsz
    from xslope.fileio import load_slope_data
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def setup(root, method, slices=None):
            root.find("./Analyses/Analysis/Method").text = method
            slip = _new_slip(root)
            if slices:
                ET.SubElement(slip, "NumberOfSlicesPerSlip").text = str(slices)
        for method, slices, want_m, want_n in (("Bishop", 50, "bishop", 50),
                                               ("Morgenstern-Price", None, "mprice", 30),
                                               ("CorpsOfEng2", None, "corps", 30),
                                               ("Lowe-Karafiath", 40, "lowe", 40),
                                               ("FE_Sigma", None, None, 30)):
            p = _mutate(base, os.path.join(td, f"m_{method}.gsz"),
                        lambda r, m=method, s=slices: setup(r, m, s))
            _g, (sd, cav) = _import(p, 1, critical_surface=False)
            if (sd.get("lem_method"), sd.get("num_slices")) != (want_m, want_n):
                fails.append(f"20: <Method>{method} with {slices} slices imported as "
                             f"{sd.get('lem_method')}, {sd.get('num_slices')}; expected "
                             f"{want_m}, {want_n}")
            if method == "FE_Sigma" and not _note(cav, "finite element stress method"):
                fails.append("20: a finite element stress method was not named")
        p = os.path.join(td, "m_Bishop.gsz")
        out = os.path.join(td, "bishop.xlsx")
        _quiet(import_gsz, p, None, out, 1)
        back = _quiet(load_slope_data, out)
        if (back.get("lem_method"), back.get("num_slices")) != ("bishop", 50):
            fails.append(f"20: the written input file reads back "
                         f"{back.get('lem_method')}, {back.get('num_slices')}")
    return fails


def check_silent_drops_named():
    """21 (I21, I22, I52, I64, I4, line loads). Each was dropped with no note, or
    refused with the wrong reason: suction strength from the water-content function
    (in 18), pore-air pressure, a tension crack by angle, a sensitivity analysis, a
    line load of zero or less, and a 3D analysis ("no material regions")."""
    from xslope.geostudio import read_gsz, gsz_to_slope_data
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def pore_air(root):
            _set_fill(root, PoreAirPressure="30")

        def angle_crack(root):
            tc = ET.SubElement(_entry(root), "TensionCrack")
            ET.SubElement(tc, "TensionOption").text = "Angle"
            ET.SubElement(tc, "Angle").text = "120"

        def sensitivity(root):
            a = root.find("./Analyses/Analysis")
            ss = ET.SubElement(a, "SampleSettings")
            ET.SubElement(ss, "Type").text = "Sensitivity"
            mods = ET.SubElement(ss, "SensitivityModifiers", Len="1")
            m = ET.SubElement(mods, "Modifier")
            ET.SubElement(m, "Key").text = "Materials[1].Applied.EffectivePhi"
            ET.SubElement(m, "Entry", Function="Range(Mean=0,Delta=1,Steps=5)")

        def line_loads(root):
            n1, n2 = _add_points(root, [(50.0, 20.0), (55.0, 20.0)])
            lps = ET.SubElement(_entry(root), "LineLoadPoints")
            for n, v in ((n1, "0"), (n2, "-40")):
                lp = ET.SubElement(lps, "LineLoadPoint")
                ET.SubElement(lp, "ID").text = str(n)
                ll = ET.SubElement(lp, "LineLoad")
                ET.SubElement(ll, "Value").text = v

        def three_d(root):
            g = root.find("./Geometries/Geometry")
            st = g.find("Settings")
            if st is None:
                st = ET.SubElement(g, "Settings")
            ET.SubElement(st, "Kind").text = "3D"

        for name, fn, words in (
                ("pore_air", pore_air, ("'fill' (u_a = 30)", "pore-air")),
                ("angle", angle_crack, ("tension crack by an angle", "120")),
                ("sensitivity", sensitivity, ("sensitivity analysis", "'fill'",
                                              "EffectivePhi")),
                ("line_loads", line_loads, ("negative value", "-40"))):
            p = _mutate(base, os.path.join(td, f"{name}.gsz"), fn)
            _g, (sd, cav) = _import(p, 1, critical_surface=False)
            if not _note(cav, *words):
                fails.append(f"21: {name} is not named in the notes ({words})")
            if name == "line_loads":
                if sd.get("line_loads") or not _note(cav, "value of zero"):
                    fails.append("21: a line load of zero or less was imported, or "
                                 "the zero one not named")
            if name == "angle" and sd["tcrack_depth"]:
                fails.append("21: a crack by angle imported a crack depth")
        p = _mutate(base, os.path.join(td, "three_d.gsz"), three_d)
        try:
            _quiet(gsz_to_slope_data, read_gsz(p), 1)
            fails.append("21: a 3D analysis imported")
        except ValueError as exc:
            if "three-dimensional" not in str(exc):
                fails.append(f"21: a 3D analysis was refused with {exc}")
    return fails


def check_ply_meshes():
    """22 (I31). A SIGMA/W mesh's version is 10, written 0a 00 straight after the
    header's newline; skipping every newline byte there read the whole file a byte
    off and crashed with a raw struct.error. A quadratic mesh's 3-node lines
    (shape_kind 1) are not elements, and a short file is a ValueError."""
    import struct
    from xslope.geostudio import _read_ply
    fails = []
    head = ("ply\nformat binary_little_endian 1.0\nelement version 1\n"
            "property ushort major\nproperty ushort minor\nelement node 3\n"
            "property double x\nproperty double y\nelement element 2\n"
            "property uchar shape_kind\nproperty list uchar uint id\nend_header\n")
    body = struct.pack("<HH", 10, 7)
    body += b"".join(struct.pack("<dd", *p) for p in ((0, 0), (1, 0), (0, 1)))
    body += struct.pack("<BB3I", 2, 3, 1, 2, 3) + struct.pack("<BB3I", 1, 3, 1, 3, 2)
    try:
        ply = _read_ply(head.encode() + body)
        if ply["version"][0] != {"major": 10, "minor": 7} or \
                ply["node"][2] != {"x": 0.0, "y": 1.0}:
            fails.append(f"22: a mesh whose data starts with 0a 00 read as "
                         f"{ply['version']}")
    except Exception as exc:
        fails.append(f"22: a mesh whose data starts with 0a 00 raised {exc!r}")
    try:
        _read_ply(head.encode() + body[:-6])
        fails.append("22: a truncated mesh read without complaint")
    except ValueError:
        pass
    except Exception as exc:
        fails.append(f"22: a truncated mesh raised {type(exc).__name__}, not ValueError")

    with tempfile.TemporaryDirectory() as td:
        path = _example(td, "2025.2 SIGMAW Examples.zip",
                        "SIGMA2D/Rapid Drawdown with Consolidation.gsz")
        if path is not None:
            from xslope.geostudio import gsz_mesh
            g = _import(path, 6, critical_surface=False)[0]
            try:
                mesh = gsz_mesh(g, "Stability using SIGMA pwp")
                kinds = sorted(set(int(k) for k in mesh["element_types"]))
                if kinds != [6, 8]:
                    fails.append(f"22: the SIGMA/W mesh read element sizes {kinds}, "
                                 f"not 6- and 8-node elements alone")
            except Exception as exc:
                fails.append(f"22: SLOPE/W's SIGMA/W-parent mesh raised {exc!r}")
    return fails


def check_loads_and_orientation():
    """23 (I34, I46). A surcharge is vertical unless it says Normal. SLOPE/W's
    vertical force on a column is the fill's unit weight x depth x the column's width,
    and xslope's vertical load acts along the slice top, so on sloping ground the
    pressure is scaled by cos(beta). A geosynthetic's load orientation 1 is along the
    slice base (tangent); between 0 and 1 it is named."""
    import math
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def surcharge(root, direction):
            # A fill 1 deep (vertically) over the 31-degree slope from x = 20 to 30.
            ids = _add_points(root, [(20.0, 12.0), (30.0, 18.0)])
            scs = ET.SubElement(_entry(root), "Surcharges", Len="1")
            sc = ET.SubElement(scs, "Surcharge")
            ET.SubElement(sc, "ID").text = "1"
            dps = ET.SubElement(sc, "DataPoints", Len="2")
            for i in ids:
                ET.SubElement(dps, "DataPoint").text = str(i)
            ET.SubElement(sc, "Pressure").text = "20"
            if direction:
                ET.SubElement(sc, "Direction").text = direction
        for direction, want in (("", "vertical"), ("Normal", "normal")):
            p = _mutate(base, os.path.join(td, f"sc_{want}.gsz"),
                        lambda r, d=direction: surcharge(r, d))
            _g, (sd, _cav) = _import(p, 1, critical_surface=False)
            if sd.get("dload_dirs") != [want] * len(sd["dloads"]) or not sd["dloads"]:
                fails.append(f"23: a surcharge with Direction {direction or '(none)'} "
                             f"imported as {sd.get('dload_dirs')}")
                continue
            # The load along the ground: sum of (q1 + q2) / 2 x segment length.
            total = sum((p1["Normal"] + p2["Normal"]) / 2.0
                        * math.hypot(p2["X"] - p1["X"], p2["Y"] - p1["Y"])
                        for b in sd["dloads"] for p1, p2 in zip(b, b[1:]))
            expect = 20.0 * 1.0 * 10.0 if want == "vertical" else \
                20.0 * 1.0 * math.hypot(10.0, 6.0)
            if abs(total - expect) > 1e-6 * expect:
                fails.append(f"23: the {want} surcharge carries {total:.4f} along the "
                             f"slope; SLOPE/W's is {expect:.4f}")

        for orient, want_dir, named in (("1", "tangent", "load orientation of 1"),
                                        ("0.5", "axial", "between 0 and 1")):
            prod = {"Name": "grid", "ID": "1", "Type": "Geosynthetic", "Tensile": "100",
                    "PlateCapacity": "100", "PulloutResistance": "10",
                    "ForceOrientation": orient}
            p = _mutate(base, os.path.join(td, f"geo_{orient}.gsz"),
                        lambda r, q=prod: _add_reinforcement(r, q))
            _g, (sd, cav) = _import(p, 1, critical_surface=False)
            rl = sd["reinforcement_lines"][0]
            if rl["dir"] != want_dir or not _note(cav, named):
                fails.append(f"23: a geosynthetic with load orientation {orient} "
                             f"imported with Dir = {rl['dir']}, or was not named")

        path = _example(td, "2025.2 SLOPEW Examples.zip",
                        "SLOPE2D/Material Model Mohr Coulomb.gsz")
        if path is not None:
            from xslope.solve import mprice
            g, (sd, _cav) = _import(path, 2, critical_surface=False)
            a = next(a for a in g["analyses"] if a["id"] == 2)
            fs = _critical_fs(g, a, sd, lambda d: mprice(d, f_type="half_sine"))
            if sd.get("dload_dirs") != ["normal"] or fs is None or \
                    abs(fs[0] / fs[1] - 1.0) > 0.005:
                fails.append(f"23: SLOPE/W's Normal surcharge on a slope imported "
                             f"{sd.get('dload_dirs')} and solves to {fs} (XSLOPE, "
                             f"SLOPE/W); expected normal, within 0.5%")
    return fails


def check_small_imports():
    """24 (I51, I45, I16, I49). The crack line under its older name 'Line' imports; a
    pile whose shear is perpendicular to it becomes an xslope pile line with H = the
    shear / spacing (SLOPE/W's Snailz example: 8% low without it); High Strength is
    elastic; a reinforcement set's lines are imported and the note says so."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def crack(root):
            ids = _add_points(root, [(40.0, 18.0), (60.0, 18.0)])
            tc = ET.SubElement(_entry(root), "TensionCrack")
            ET.SubElement(tc, "TensionOption").text = "Line"
            dps = ET.SubElement(tc, "DataPoints", Len="2")
            for i in ids:
                ET.SubElement(dps, "DataPoint").text = str(i)
        p = _mutate(base, os.path.join(td, "line.gsz"), crack)
        _g, (sd, cav) = _import(p, 1, critical_surface=False)
        if not _close(sd["tcrack_depth"], 2.0) or any("'Line'" in c for c in cav):
            fails.append(f"24: a crack line named 'Line' imported at depth "
                         f"{sd['tcrack_depth']}, not 2")

        pile = {"Name": "pile", "ID": "1", "Type": "Pile", "Shear": "60",
                "ShearOption": "Perpendicular", "Spacing": "2"}
        p = _mutate(base, os.path.join(td, "pile.gsz"),
                    lambda r: _add_reinforcement(r, pile))
        _g, (sd, cav) = _import(p, 1, critical_surface=False)
        piles = sd.get("pile_lines") or []
        if len(piles) != 1 or not _close(piles[0]["H"], 30.0) or \
                sd.get("reinforcement_lines") or not _note(cav, "XSLOPE pile"):
            fails.append(f"24: a pile with a perpendicular shear of 60 at spacing 2 "
                         f"imported as piles {piles}, lines "
                         f"{sd.get('reinforcement_lines')}")

        def high(root):
            for m in root.findall(ST):
                if m.findtext("Name") == "foundation":
                    m.find("SlopeModel").text = "HighStrength"
        p = _mutate(base, os.path.join(td, "high.gsz"), high)
        _g, (sd, cav) = _import(p, 1, critical_surface=False)
        if _mat(sd, "foundation")["option"] != "elastic" or \
                not _note(cav, "'foundation'", "High Strength"):
            fails.append("24: a High Strength material did not import as elastic, "
                         "with a note")

        def rset(root):
            _add_reinforcement(root, {"Name": "bar", "ID": "1", "Type": "Nail",
                                      "Tensile": "100", "PlateCapacity": "100",
                                      "PulloutResistance": "10"})
            sets = ET.SubElement(_entry(root), "ReinforcementSets", Len="1")
            ET.SubElement(sets, "ReinforcementSet")
        p = _mutate(base, os.path.join(td, "set.gsz"), rset)
        _g, (sd, cav) = _import(p, 1, critical_surface=False)
        if len(sd["reinforcement_lines"]) != 1 or \
                not _note(cav, "reinforcement set", "count them twice") or \
                any("NOT imported" in c and "set" in c for c in cav):
            fails.append("24: a reinforcement set's note does not say its lines were "
                         "imported")

        path = _vendor("Snailz - Reinforced Slope.gsz")
        if path is not None:
            g, (sd, _cav) = _import(path, 1, critical_surface=False)
            piles = sd.get("pile_lines") or []
            if len(piles) != 1 or not _close(piles[0]["H"], 5900.0):
                fails.append(f"24: Snailz's micropile imported as {piles}")
        path = _vendor("Zhu And Lee - Heterogeneous Slope.gsz")
        if path is not None:
            from xslope.solve import mprice
            g, (sd, _cav) = _import(path, 1, critical_surface=False)
            a = next(a for a in g["analyses"] if a["id"] == 1)
            fs = _critical_fs(g, a, sd, lambda d: mprice(d, f_type="half_sine"))
            if not sd["tcrack_depth"] or fs is None or abs(fs[0] / fs[1] - 1.0) > 0.003:
                fails.append(f"24: Zhu and Lee's crack line ('Line') imported at depth "
                             f"{sd['tcrack_depth']} and solves to {fs}; expected the "
                             f"crack, within 0.3%")
    return fails


def check_notes_name_features():
    """25 (I37, I60, I62, I26, I13-I15, I47, I48). Each used to arrive as a generic
    "not recognized" or "a model xslope does not have" note; each now names what it
    is and, where measured, which way the factor of safety moves."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def staged(root):
            ET.SubElement(_control(root), "StagedPseudoStaticAnalysis").text = \
                "EffectiveStrength"

        def side(root):
            root.find("./Analyses/Analysis/Method").text = "Morgenstern-Price"
            ET.SubElement(_control(root), "SideFunction", SideFnType="Trapezoidal",
                          Y1="1", X2="0.3")

        def weak(root):
            ws = ET.SubElement(_entry(root), "WeakSurfaces", Len="1")
            w = ET.SubElement(ws, "WeakSurface")
            pts = ET.SubElement(w, "Points", Len="2")
            ET.SubElement(pts, "Pt", X="10", Y="5")
            ET.SubElement(pts, "Pt", X="50", Y="5")
            ET.SubElement(w, "ID").text = "1"
            mid = next(m.findtext("ID") for m in root.findall(ST)
                       if m.findtext("Name") == "foundation")
            ET.SubElement(w, "MaterialId").text = mid

        def model(name, fields):
            def fn(root):
                for m in root.findall(ST):
                    if m.findtext("Name") == "fill":
                        m.find("SlopeModel").text = name
                _set_fill(root, **fields)
            return fn

        def user(root):
            _add_reinforcement(root, {"Name": "custom", "ID": "1",
                                      "Type": "UserDefined"})

        cases = (
            ("staged", staged, ("staged pseudo-static", "EffectiveStrength")),
            ("side", side, ("Trapezoidal interslice function",)),
            ("weak", weak, ("weak surface", "'foundation'")),
            ("aniso_fn", model("AnisotropicFn", {"CAnisoFnNum": "1"}),
             ("anisotropic function model",)),
            ("aniso", model("AnisotropicStrength", {"CHorz": "20", "CVert": "25"}),
             ("anisotropic strength model", "c = 20", "c = 25")),
            ("compound", model("CompoundStrength", {}), ("compound strength model",)),
            ("user", user, ("user-defined type",)),
        )
        for name, fn, words in cases:
            p = _mutate(base, os.path.join(td, f"n_{name}.gsz"), fn)
            _g, (_sd, cav) = _import(p, 1, critical_surface=False)
            if not _note(cav, *words):
                fails.append(f"25: {name} is not named in the notes ({words})")
            if any("does not recognize" in c for c in cav):
                fails.append(f"25: {name} still draws an unrecognized-element note")
    return fails



# --------------------------------------------------------------------------------
# 26 to 29. Batch B of the 2026-12 GeoStudio import audit
# --------------------------------------------------------------------------------

def _with_results(src, dst, fn, files):
    """``src`` with ``fn(root)`` applied to its model XML (or None) and the result
    files ``files`` ({archive name: text}) added, written to ``dst``."""
    root, name = _root(src)
    if fn is not None:
        fn(root)
    with zipfile.ZipFile(dst, "w") as zf:
        zf.writestr(name, ET.tostring(root, encoding="unicode"))
        for n, text in files.items():
            zf.writestr(n, text)
    return dst


def _built_ground_y(x):
    """The built model's ground: y = 8 to x = 15, up to 20 at x = 35, then level."""
    return 8.0 if x <= 15.0 else (20.0 if x >= 35.0 else 8.0 + (x - 15.0) * 0.6)


def _block_columns(vertices, n=30, old=False):
    """A column file for the slip ``vertices`` on the built model, ``n`` columns."""
    import math
    xs = [vertices[0][0] + (vertices[-1][0] - vertices[0][0]) * k / n for k in range(n + 1)]
    xs = sorted(set(xs) | {x for x, _ in vertices})

    def y_at(x):
        for (x0, y0), (x1, y1) in zip(vertices, vertices[1:]):
            if min(x0, x1) <= x <= max(x0, x1) and x1 != x0:
                return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        return vertices[-1][1]
    if old:
        rows = ["ColumnNum,X,Y,ColumnWidth,TopAlphaX,BotAlphaX,GroundSurfaceY"]
        for k, (a, b) in enumerate(zip(xs, xs[1:]), start=1):
            xc, w = 0.5 * (a + b), b - a
            yb = 0.5 * (y_at(a) + y_at(b))
            bot = math.atan2(y_at(b) - y_at(a), w)
            top = math.atan2(_built_ground_y(b) - _built_ground_y(a), w)
            rows.append(f"{k},{xc!r},{yb!r},{w!r},{top!r},{bot!r},"
                        f"{0.5 * (_built_ground_y(a) + _built_ground_y(b))!r}")
    else:
        rows = ["ColumnNum,XLeft,XRight,YBackTopLeft,YBackTopRight,YBackBotLeft,"
                "YBackBotRight"]
        for k, (a, b) in enumerate(zip(xs, xs[1:]), start=1):
            rows.append(f"{k},{a!r},{b!r},{_built_ground_y(a)!r},{_built_ground_y(b)!r},"
                        f"{y_at(a)!r},{y_at(b)!r}")
    return "\n".join(rows)


def check_noncircular_surface():
    """26 (I55). SLOPE/W's critical slip surface, where it is not a circle XSLOPE can
    build (a block, fully specified, optimized or composite surface), imports exactly
    as a non-circular surface through the base corners of the slices SLOPE/W saved
    for it, from a file of either column format; a file without the slices imports
    no surface and says why. On SLOPE/W's own block and fully specified examples it
    reproduces SLOPE/W's factor of safety and sliding weight."""
    fails = []
    block = [(45.0, 20.0), (38.0, 5.0), (18.0, 5.0), (10.0, 8.0)]
    rows = ("SlipNum,SlipFOS,SlipCenterX,SlipCenterY,SlipRadiusX,SlipWeight,"
            "SlipOrigSearchMethod\n7,1.5,28.0,30.0,25.0,100.0,4\n")
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def opt(root):
            ss = _new_slip(root)
            ET.SubElement(ss, "Option").text = "Block"
        for label, old in (("new", False), ("old", True)):
            p = _with_results(base, os.path.join(td, f"block_{label}.gsz"), opt,
                              {"base/001/slip_surface.csv": rows,
                               "base/001/column_7.csv": _block_columns(block, old=old)})
            _g, (sd, cav) = _import(p, 1)
            nc = [(p_["X"], p_["Y"]) for p_ in sd.get("non_circ") or []]
            inner = nc[1:-1]
            ok = (len(inner) == len(block) and not sd.get("circles") and
                  not sd["circular"] and
                  all(abs(a[0] - b[0]) < 1e-6 and abs(a[1] - b[1]) < 1e-6
                      for a, b in zip(sorted(inner), sorted(block))))
            if not ok or not _note(cav, "a block surface", "base corners", "4 points"):
                fails.append(f"26: a block surface saved in the {label} column format "
                             f"imported as {nc} and circles {sd.get('circles')}; "
                             f"expected its four corners and a note")
                continue
            from xslope.slice import generate_slices
            ok2, res = _quiet(generate_slices, sd, non_circ=sd["non_circ"], num_slices=30,
                              debug=False, check_inputs=False)
            if not ok2:
                fails.append(f"26: the imported block surface ({label} format) does not "
                             f"slice: {res}")
        p = _with_results(base, os.path.join(td, "block_none.gsz"), opt,
                          {"base/001/slip_surface.csv": rows})
        _g, (sd, cav) = _import(p, 1)
        if sd.get("non_circ") or sd.get("circles") or \
                not _note(cav, "non-circular", "a block surface", "no saved slices"):
            fails.append("26: a block surface with no saved slices imported a surface, "
                         "or its note does not say why none was")

    with tempfile.TemporaryDirectory() as td:
        from xslope.geostudio import read_gsz_results
        from xslope.slice import generate_slices
        from xslope.solve import mprice, spencer
        for path, aid, solver in (
                (_example(td, "2025.2 SLOPEW Examples.zip",
                          "SLOPE2D/Search Techniques Block Specified.gsz"), 1, spencer),
                (_vendor("Zhu - Four Layer Slope.gsz"), 1,
                 lambda d: mprice(d, f_type="half_sine"))):
            if path is None:
                continue
            g, (sd, cav) = _import(path, aid)
            a = next(a for a in g["analyses"] if a["id"] == aid)
            crit = min(read_gsz_results(g, a["name"]), key=lambda t: t["fs"])
            ok, res = _quiet(generate_slices, sd, non_circ=sd.get("non_circ") or None,
                             num_slices=30, debug=False, check_inputs=False) \
                if sd.get("non_circ") else (False, "no surface")
            fs = _quiet(solver, res[0])[1]["FS"] if ok else None
            w = float(res[0]["w"].sum()) if ok else None
            if fs is None or abs(fs / crit["fs"] - 1.0) > 0.002 or \
                    abs(w / crit["weight"] - 1.0) > 1e-4:
                fails.append(f"26: {os.path.basename(path)}, {a['name']}: the imported "
                             f"slip solves to {fs} (weight {w}) against SLOPE/W's "
                             f"{crit['fs']:.4f} ({crit['weight']:.1f}); expected within "
                             f"0.2% and 0.01%")
    return fails


def check_search_window():
    """27 (I56). SLOPE/W's search limits become the circles sheet's search window: the
    entry and exit ranges (the range over the higher ground is the entry), a grid of
    centers as the center box, the lowest radius line as the maximum tangent depth,
    the slip surface limits of a grid search as both ranges, and the minimum depth.
    A range given as a point is left out and named. The radius points are read by
    their position in the DataPoints, which is what GeoStudio's numbering means where
    it repeats a number (SLOPE/W's Grid and Radius example)."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")

        def entry_exit(root, point=False):
            ss = _new_slip(root)
            ee = ET.SubElement(ss, "EntryExit")
            ET.SubElement(ee, "LeftSideLeftPt", X="2", Y="8")
            if point:
                ET.SubElement(ee, "LeftOption").text = "Point"
            else:
                ET.SubElement(ee, "LeftSideRightPt", X="10", Y="8")
            ET.SubElement(ee, "RightSideLeftPt", X="40", Y="20")
            ET.SubElement(ee, "RightSideRightPt", X="55", Y="20")
        for point in (False, True):
            p = _mutate(base, os.path.join(td, f"ee{point}.gsz"),
                        lambda r, pt=point: entry_exit(r, pt))
            _g, (sd, cav) = _import(p, 1, critical_surface=False)
            sw = sd.get("search_window") or {}
            want = {"entry_x_min": 40.0, "entry_x_max": 55.0}
            if not point:
                want.update(exit_x_min=2.0, exit_x_max=10.0)
            if sw != want or not _note(cav, "search window", "entry x = 40 to 55"):
                fails.append(f"27: an entry and exit search{' with a point exit' if point else ''} "
                             f"imported the window {sw}; expected {want}, with a note")
            if point and not _note(cav, "single point x = 2"):
                fails.append("27: an exit given as a point was not named as left out")

        def grid(root):
            # Grid corners 1-3; radius corners 4-7, the lower two at one point, written
            # as GeoStudio writes coincident points: Number repeated, then skipped.
            n0 = max(int(d.get("Number")) for d in _entry(root).find("DataPoints"))
            ids = _add_points(root, [(20.0, 40.0), (20.0, 30.0), (40.0, 30.0),
                                     (10.0, 6.0), (50.0, 6.0), (10.0, 2.0), (50.0, 2.0)])
            dps = _entry(root).find("DataPoints")
            for d in dps:
                if d.get("Number") == str(ids[6]):
                    d.set("Number", str(ids[5]))      # 'repeated'; position still ids[6]
            ss = _new_slip(root)
            ET.SubElement(ss, "Option").text = "GridAndRadius"
            ET.SubElement(ss, "Grid", PointUL=str(ids[0]), PointLL=str(ids[1]),
                          PointLR=str(ids[2]), NumXInc="4", NumYInc="4")
            ET.SubElement(ss, "Radius", PointUL=str(ids[3]), PointUR=str(ids[4]),
                          PointLL=str(ids[5]), PointLR=str(ids[6]), UsePoints="true")
            ET.SubElement(ss, "Limit", XLeft="5", XRight="55")
            ET.SubElement(ss, "MinimumDepth").text = "1.5"
        p = _mutate(base, os.path.join(td, "grid.gsz"), grid)
        _g, (sd, cav) = _import(p, 1, critical_surface=False)
        sw = sd.get("search_window") or {}
        want = {"center_box_x_min": 20.0, "center_box_x_max": 40.0,
                "center_box_y_min": 30.0, "center_box_y_max": 40.0,
                "max_tangent_depth": 2.0, "entry_x_min": 5.0, "entry_x_max": 55.0,
                "exit_x_min": 5.0, "exit_x_max": 55.0, "min_slip_depth": 1.5}
        if sw != want or not _note(cav, "grid and radius", "center box",
                                   "maximum tangent depth"):
            fails.append(f"27: a grid and radius search imported the window {sw}; "
                         f"expected {want}, with a note")

    with tempfile.TemporaryDirectory() as td:
        path = _example(td, "2025.2 SLOPEW Examples.zip", "SLOPE2D/Grid and Radius.gsz")
        if path is not None:
            _g, (sd, cav) = _import(path, 1, critical_surface=False)
            want = {"center_box_x_min": 22.0, "center_box_x_max": 35.0,
                    "center_box_y_min": 24.0, "center_box_y_max": 32.0,
                    "max_tangent_depth": 7.0}
            if sd.get("search_window") != want:
                fails.append(f"27: Grid and Radius, analysis 1: window "
                             f"{sd.get('search_window')}, expected {want}")
            _g, (sd, cav) = _import(path, 3, critical_surface=False)
            if "max_tangent_depth" in (sd.get("search_window") or {}) or \
                    not _note(cav, "radius lines meet at the point (35, 10)"):
                fails.append("27: Grid and Radius, Toe failure: its radius point (35, 10) "
                             "was not read by position, or not named as left out")
    return fails


def check_shear_normal_power_curve():
    """28 (I12). A shear-normal curve that is not a Hoek-Brown envelope imports as
    XSLOPE's power curve, tau = a (sigma + d)^b + c, fitted by least squares, with a
    note giving the misfit. The shift d keeps the curve's slope finite at zero normal
    stress: SLOPE/W's Material Model Shear Normal example, two curves through the
    origin, went from 10% above SLOPE/W to within 0.1% on its 12 most critical
    circles, where the fit with d = 0 put XSLOPE 18% below it."""
    fails = []
    curve = [(0.0, 0.0), (10.0, 10.0), (30.0, 25.0), (50.0, 35.0), (60.0, 38.0),
             (100.0, 45.0)]
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        p = _mutate(base, os.path.join(td, "sn.gsz"),
                    lambda r: _set_shear_normal(r, curve))
        _g, (sd, cav) = _import(p, 1, critical_surface=False)
        m = _mat(sd, "foundation")
        if m["option"] != "pow" or not m.get("pow_d", 0) > 0:
            fails.append(f"28: a shear-normal curve through the origin imported as "
                         f"{m['option']} with pow_d {m.get('pow_d')}; expected pow, d > 0")
        else:
            fit = [m["pow_a"] * (s + m["pow_d"]) ** m["pow_b"] + m["pow_c"]
                   for s, _t in curve]
            worst = max(abs(f_ - t) for f_, (_s, t) in zip(fit, curve))
            if worst > 0.05 * 45.0 or not _note(cav, "'foundation'", "power curve",
                                                "root mean square"):
                fails.append(f"28: the fitted power curve misses the curve by {worst:.3g} "
                             f"(more than 5% of its peak), or the note gives no misfit")
        path = _slopew_example(td, "SLOPE2D/Material Model Shear Normal.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz_results
            from xslope.slice import generate_slices
            from xslope.solve import mprice
            g, (sd, _cav) = _import(path, 1, critical_surface=False)
            a = g["analyses"][0]
            rows = sorted((t for t in read_gsz_results(g, a["name"]) if t["circular"]),
                          key=lambda t: t["fs"])[:12]
            errs = []
            for t in rows:
                circle = {"Xo": t["xo"], "Yo": t["yo"], "R": t["r"], "Depth": None,
                          "Y": None, "Option": "Depth"}
                ok, res = _quiet(generate_slices, sd, circle=circle, num_slices=30,
                                 debug=False, check_inputs=False)
                if ok:
                    ok2, r = _quiet(mprice, res[0], f_type="half_sine")
                    if ok2:
                        errs.append(r["FS"] / t["fs"] - 1.0)
            med = statistics.median(errs) if errs else None
            if len(errs) != len(rows) or med is None or abs(med) > 0.005:
                fails.append(f"28: Material Model Shear Normal: {len(errs)} of "
                             f"{len(rows)} circles solved, median error {med}; expected "
                             f"all, within 0.5%")
    return fails


def _set_spatial_water(root, pts, mesh=None):
    """Make the analysis's water SLOPE/W's spatial function: pressure heads at
    ``pts`` [(x, y, head)], with its own interpolation mesh ``mesh`` ((nodes,
    elements), 1-based) or none."""
    for w in root.findall("./WaterItems/WaterItem/Entry"):
        rii = w.find("ResultInputInfo")
        if rii is None:
            rii = ET.SubElement(w, "ResultInputInfo")
        for c in list(rii):
            rii.remove(c)
        ET.SubElement(rii, "Option").text = "3DFunction"
        ET.SubElement(rii, "DataGGID").text = "3DFns-1"
    fns = root.find("Functions")
    if fns is None:
        fns = ET.SubElement(root, "Functions")
    f3 = ET.SubElement(ET.SubElement(fns, "Func3Ds", Len="1"), "Fn3D")
    ET.SubElement(f3, "ID").text = "1"
    ET.SubElement(f3, "Name").text = "heads"
    ET.SubElement(f3, "OutputType").text = "PressureHead"
    ET.SubElement(f3, "Model").text = "LinearInterpolation"
    pe = ET.SubElement(f3, "Points", Len=str(len(pts)))
    for x, y, z in pts:
        ET.SubElement(pe, "Points_", X=repr(x), Y=repr(y), Z=repr(z))
    if mesh is not None:
        nodes, elements = mesh
        ee = ET.SubElement(f3, "Elements", Len=str(len(elements)))
        for e in elements:
            ET.SubElement(ee, "Elements_", ID=",".join(str(i) for i in e))
        ne = ET.SubElement(f3, "Nodes", Len=str(len(nodes) + 1))
        ET.SubElement(ne, "Nodes_")
        for x, y in nodes:
            ET.SubElement(ne, "Nodes_", X=repr(x), Y=repr(y))


def check_spatial_pore_pressure():
    """29 (I29). SLOPE/W's spatial pore-pressure function imports as XSLOPE's seepage
    field: on SLOPE/W's own interpolation mesh where the file holds one, else on a
    triangulation of its points, with u = gamma_w x the pressure head and every
    material on 'seep'. On SLOPE/W's Spatial Function example XSLOPE goes from 40%
    above SLOPE/W (no water) to within 0.4% on its 12 most critical circles, the
    water SLOPE/W stands on the toe recovered from the function."""
    fails = []
    xs, ys = [0.0, 20.0, 40.0, 60.0], [0.0, 10.0, 20.0]
    pts = [(x, y, max(0.0, 12.0 - y)) for x in xs for y in ys]
    nodes = [(x, y) for x in xs for y in ys]
    quads = [[i * 3 + j + 1, (i + 1) * 3 + j + 1, (i + 1) * 3 + j + 2, i * 3 + j + 2]
             for i in range(3) for j in range(2)]
    with tempfile.TemporaryDirectory() as td:
        base, _ = _export(_built_model(), td, "base")
        for label, mesh, words in (("points", None, "triangulation"),
                                   ("mesh", (nodes, quads), "own interpolation mesh")):
            p = _mutate(base, os.path.join(td, f"fn_{label}.gsz"),
                        lambda r, m=mesh: _set_spatial_water(r, pts, m))
            _g, (sd, cav) = _import(p, 1, critical_surface=False)
            mesh_got = sd.get("mesh")
            ok = mesh_got is not None and sd.get("seep_u") is not None and all(
                m.get("u") == "seep" for m in sd["materials"])
            if ok:
                import numpy as np
                want = np.array([9.807 * max(0.0, 12.0 - y) for _x, y in mesh_got["nodes"]])
                ok = np.allclose(sd["seep_u"], want, atol=1e-9) and \
                    len(mesh_got["elements"]) == (6 if mesh else len(mesh_got["elements"]))
            if not ok or not _note(cav, "3DFunction", words):
                fails.append(f"29: a spatial function ({label}) imported mesh "
                             f"{None if mesh_got is None else len(mesh_got['nodes'])} "
                             f"nodes and u {sd.get('seep_u') is not None}; expected the "
                             f"field on the {words}, every material on seep, and a note")

        path = _slopew_example(td, "SLOPE2D/Pore-Water Pressures Defined Using a "
                                   "Spatial Function.gsz")
        if path is not None:
            from xslope.geostudio import read_gsz_results
            from xslope.slice import generate_slices
            from xslope.solve import mprice
            g, (sd, cav) = _import(path, 3, critical_surface=False)
            a = next(a for a in g["analyses"] if a["id"] == 3)
            rows = sorted((t for t in read_gsz_results(g, a["name"]) if t["circular"]),
                          key=lambda t: t["fs"])[:12]
            errs = []
            for t in rows:
                circle = {"Xo": t["xo"], "Yo": t["yo"], "R": t["r"], "Depth": None,
                          "Y": None, "Option": "Depth"}
                ok, res = _quiet(generate_slices, sd, circle=circle, num_slices=30,
                                 debug=False, check_inputs=False)
                if ok:
                    ok2, r = _quiet(mprice, res[0], f_type="half_sine")
                    if ok2:
                        errs.append(r["FS"] / t["fs"] - 1.0)
            worst = max(errs, key=abs) if errs else None
            if len(errs) != len(rows) or worst is None or abs(worst) > 0.01 or \
                    sd.get("water_loads") != "manual" or not sd.get("dloads"):
                fails.append(f"29: Spatial Function example: {len(errs)} of {len(rows)} "
                             f"circles solved, worst error {worst}, water loads "
                             f"{sd.get('water_loads')}; expected all within 1%, with the "
                             f"toe's water recovered")
    return fails


# --------------------------------------------------------------------------------------
# 30 to 32: SEEP/W's seepage model (phase 3 of the 2026-12 groundwater import)
# --------------------------------------------------------------------------------------

SEEPW_EXAMPLES_ZIP = "2025.2 SEEPW Examples.zip"


def _seepw_example(member, zip_name=SEEPW_EXAMPLES_ZIP):
    """One file of one of GeoStudio's 2025.2 examples zips (SEEP/W's by default),
    read in place (in memory), or None."""
    z = os.path.join(GSZ_DOWNLOADS, zip_name)
    if not os.path.isfile(z):
        return None
    try:
        return io.BytesIO(zipfile.ZipFile(z).read(member))
    except KeyError:
        return None


def _mutate_in_memory(src, fn):
    """A .gsz held in memory (``src``, a file object) with ``fn(root)`` applied to its
    model XML and every other member, its solved results among them, kept as it is."""
    zin = zipfile.ZipFile(src)
    name = next(n for n in zin.namelist() if "/" not in n and n.lower().endswith(".xml"))
    root = ET.fromstring(zin.read(name))
    fn(root)
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as zout:
        for n in zin.namelist():
            zout.writestr(n, ET.tostring(root, encoding="unicode") if n == name
                          else zin.read(n))
    out.seek(0)
    return out


def _vg_k(suction_kpa, a=0.5, n=2.0, ks=1e-6, gw=9.807):
    m = 1.0 - 1.0 / n
    se = (1.0 + (a * suction_kpa / gw) ** n) ** (-m)
    return ks * se ** 0.5 * (1.0 - (1.0 - se ** (1.0 / m)) ** m) ** 2


def _seepw_fixture(path):
    """A small earth dam with three SEEP/W analyses and a SLOPE/W one on top, every
    number hand-checkable. The fill (P1 P5 P6 P3 P4) is saturated-unsaturated, a van
    Genuchten conductivity table (a = 0.5 /m, n = 2, k_sat = 1e-6) with m_v = 1e-4,
    anisotropic (k_y/k_x = 0.5, dipping 10 degrees toward +x); the toe drain (P5 P2 P6)
    is saturated-only. Analysis 1 is steady: a reservoir at 6 on the upstream face
    (reviewed), a seepage face on the downstream face, rain on the crest (reviewed), a
    zero pressure at the toe point and along the drain's base, a zero pressure on the
    drain's sloping face (not stateable), a unit gradient at a point, and an impervious
    barrier. Analysis 2 is a transient instant drawdown from it: the upstream face
    becomes a seepage face with a zero head at its foot, and the rain stops at one
    day. Analysis 3 is a SLOPE/W analysis on analysis 2's step 2 (one day), saved
    unsolved."""
    sx = [0.01 * (1e5) ** (i / 19) for i in range(20)]
    kpts = "".join(f'<Point X="{x}" Y="{_vg_k(x)}" />' for x in sx)
    wpts = "".join(f'<Point X="{x}" Y="{0.05 + 0.35 / (1 + (0.5 * x / 9.807) ** 2) ** 0.5}" />'
                   for x in sx)
    bcs = [
        (1, "Reservoir", "HydHeadvsTime(Variability=Constant,Value=6,Review=true)"),
        (2, "Seepage face", "HydTotalFlux(Variability=Constant,Value=0,Review=true)"),
        (3, "Zero pressure", "HydPressureHead(Variability=Constant,Value=0)"),
        (4, "Rain", "HydUnitFlux(Variability=Constant,Value=1e-08,Review=true)"),
        (5, "Free drainage", "HydUnitGradient()"),
        (6, "Zero head", "HydHeadvsTime(Variability=Constant,Value=0,Review=false)"),
        (7, "Rain stops", "HydUnitFlux(Variability=Function,HydUnitFluxFnNum=1,Review=true)"),
    ]
    a1 = [("Lines-1", 1), ("Lines-2", 2), ("Points-2", 3), ("Lines-6", 3),
          ("Lines-3", 3), ("Lines-4", 4), ("Points-5", 5)]
    a2 = [("Lines-1", 2), ("Points-1", 6), ("Lines-2", 2), ("Points-2", 3),
          ("Lines-6", 3), ("Lines-4", 7)]

    def uses(rows):
        return ("<GeometryUsesHydraulicBCs>" + "".join(
            f'<GeometryUsesHydraulicBC ID="{g}" Entry="{e}" />' for g, e in rows)
            + "</GeometryUsesHydraulicBCs>")

    mats = ('<GeometryUsesMaterials><GeometryUsesMaterial ID="Regions-1" Entry="1" />'
            '<GeometryUsesMaterial ID="Regions-2" Entry="2" /></GeometryUsesMaterials>')
    steps = "".join(f'<TimeStep Step="43200" ElapsedTime="{t}" Save="true" />'
                    for t in (43200, 86400, 172800))
    xml = f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<GSIData Version="11.11" AppVersion="25.2.1.4">
  <Coordinates><EngCoords UnitSystem="Metric" /></Coordinates>
  <Analyses Len="3">
    <Analysis><ID>1</ID><Name>Steady</Name><Kind>SEEP/W</Kind>
      <Method>SteadyState</Method><GeometryId>1</GeometryId>
      <ComputedPhysics WaterTransfer="true" /></Analysis>
    <Analysis><ID>2</ID><Name>Drawdown</Name><Kind>SEEP/W</Kind><ParentID>1</ParentID>
      <Method>Transient</Method><GeometryId>1</GeometryId>
      <TimeIncrements><Duration>172800</Duration><TimeSteps Len="3">{steps}</TimeSteps>
      </TimeIncrements><ComputedPhysics WaterTransfer="true" /></Analysis>
    <Analysis><ID>3</ID><Name>Stability</Name><Kind>SLOPE/W</Kind><ParentID>2</ParentID>
      <Method>Spencer</Method><GeometryId>1</GeometryId></Analysis>
  </Analyses>
  <BCs Len="{len(bcs)}">
    {"".join(f'<BC ID="{i}" Name="{n}" Hydraulic="{e}" />' for i, n, e in bcs)}
  </BCs>
  <Functions>
    <Material><Hydraulic>
      <KFns Len="1"><KFn><ID>1</ID><Name>Fill K</Name>
        <Function>HydKFn(OutputParam=WaterConductivityX,InputParam=PoreWaterPressure)</Function>
        <Points Len="20">{kpts}</Points>
        <Estimate>FnEstHydK(HydKEstMethod=VanGenuchten,VolWCFnNum=1,HydKSat=1e-06,ResWC=0.05)</Estimate>
      </KFn></KFns>
      <VolWCFns Len="1"><VolWCFn><ID>1</ID><Name>Fill water content</Name>
        <Function>VolWCSpline(OutputParam=VolWaterContent,InputParam=PoreWaterPressure,Beta=0.0001)</Function>
        <Points Len="20">{wpts}</Points>
      </VolWCFn></VolWCFns>
    </Hydraulic></Material>
    <Boundary><Hydraulic><BoundFns Len="1"><BoundFn><ID>1</ID><Name>Rain until day 1</Name>
      <Function>Step(OutputParam=WaterFlux,InputParam=Time,SlopeAfter=0)</Function>
      <Points Len="2"><Point X="0" Y="1e-08" /><Point X="86400" Y="0" /></Points>
    </BoundFn></BoundFns></Hydraulic></Boundary>
  </Functions>
  <Geometries Len="1">
    <Geometry><Name>2D</Name>
      <Points Len="6">
        <Point ID="1" X="0" Y="0" /><Point ID="2" X="40" Y="0" />
        <Point ID="3" X="24" Y="8" /><Point ID="4" X="16" Y="8" />
        <Point ID="5" X="32" Y="0" /><Point ID="6" X="32" Y="4" />
      </Points>
      <Lines Len="7">
        <Line><ID>1</ID><PointID1>1</PointID1><PointID2>4</PointID2></Line>
        <Line><ID>2</ID><PointID1>6</PointID1><PointID2>3</PointID2></Line>
        <Line><ID>3</ID><PointID1>6</PointID1><PointID2>2</PointID2></Line>
        <Line><ID>4</ID><PointID1>3</PointID1><PointID2>4</PointID2></Line>
        <Line><ID>5</ID><PointID1>1</PointID1><PointID2>5</PointID2></Line>
        <Line><ID>6</ID><PointID1>5</PointID1><PointID2>2</PointID2></Line>
        <Line><ID>7</ID><PointID1>5</PointID1><PointID2>6</PointID2></Line>
      </Lines>
      <Regions Len="2">
        <Region><ID>1</ID><PointIDs>1,5,6,3,4</PointIDs></Region>
        <Region><ID>2</ID><PointIDs>5,2,6</PointIDs></Region>
      </Regions>
    </Geometry>
  </Geometries>
  <Materials Len="2">
    <Material><ID>1</ID><Name>Fill</Name><SeepModel>SatUnsat</SeepModel>
      <SlopeModel>MohrCoulomb</SlopeModel>
      <StressStrain><UnitWeight>20</UnitWeight><CohesionPrime>5</CohesionPrime>
        <PhiPrime>30</PhiPrime></StressStrain>
      <Hydraulic KFnNum="1" VolWCFnNum="1" KYXRatio="0.5" DipAngle="10" /></Material>
    <Material><ID>2</ID><Name>Drain</Name><SeepModel>SatOnly</SeepModel>
      <SlopeModel>MohrCoulomb</SlopeModel>
      <StressStrain><UnitWeight>21</UnitWeight><PhiPrime>38</PhiPrime></StressStrain>
      <Hydraulic KSat="0.001" VolWC="0.3" Beta="1e-05" /></Material>
  </Materials>
  <Contexts Len="3">
    <Context><AnalysisID>1</AnalysisID>{mats}{uses(a1)}
      <GeometryUsesWaterIBs Len="1"><GeometryUsesWaterIB ID="Lines-7" Entry="1" />
      </GeometryUsesWaterIBs></Context>
    <Context><AnalysisID>2</AnalysisID>{mats}{uses(a2)}</Context>
    <Context><AnalysisID>3</AnalysisID>{mats}</Context>
  </Contexts>
  <WaterItems Len="3">
    <WaterItem><AnalysisID>1</AnalysisID><Entry>
      <UnitWaterWeight>9.807</UnitWaterWeight></Entry></WaterItem>
    <WaterItem><AnalysisID>2</AnalysisID><Entry>
      <InitialInputInfo><Option>Parent</Option></InitialInputInfo>
      <UnitWaterWeight>9.807</UnitWaterWeight></Entry></WaterItem>
    <WaterItem><AnalysisID>3</AnalysisID><Entry>
      <ResultInputInfo><Option>Parent</Option><Path path=';;"Drawdown";2' />
      </ResultInputInfo><UnitWaterWeight>9.807</UnitWaterWeight></Entry></WaterItem>
  </WaterItems>
  <StabilityItems Len="1">
    <StabilityItem><AnalysisID>3</AnalysisID>
      <Entry><Seismic Horizontal="" Vertical="" /></Entry></StabilityItem>
  </StabilityItems>
</GSIData>
"""
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("seepw.xml", xml)
    return path


def _bc_rows(bc):
    """A seep bc dict as comparable rows: (type, value, coords rounded)."""
    rnd = lambda cs: tuple(sorted((round(x, 6), round(y, 6)) for x, y in cs))  # noqa: E731
    rows = [(h.get("kind", "head"), h["head"], rnd(h["coords"]))
            for h in bc.get("specified_heads") or []]
    rows += [("flux", f["flux"], rnd(f["coords"])) for f in bc.get("specified_fluxes") or []]
    return rows


def check_seepw_steady_model():
    """30. A SEEP/W analysis imports as XSLOPE's seepage model: a reviewed head as a
    reservoir, a zero pressure at a point or on a level line as a total head at its
    elevation, a seepage face and a reviewed rain line as one exit face, the rain as a
    flux; the fill's conductivity table fitted (van Genuchten a = 0.5, n = 2), its
    anisotropy, Ss = gamma_w m_v and Sy = saturated less residual water content; the
    saturated-only drain as k_sat throughout (kr0 = 1) on this unconfined model; and a
    note for each boundary that does not come across (a zero pressure on a sloping
    line, a unit gradient, an impervious barrier). Before phase 3 every SEEP/W boundary
    and conductivity function was dropped."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        p = _seepw_fixture(os.path.join(td, "seepw.gsz"))
        _g, (sd, cav) = _import(p, 1, critical_surface=False)
        bc = sd["seepage_bc"]
        rows = _bc_rows(bc)
        want = [("reservoir", 6.0, ((0.0, 0.0), (16.0, 8.0))),
                ("head", 0.0, ((40.0, 0.0),)),
                ("head", 0.0, ((32.0, 0.0), (40.0, 0.0))),
                ("flux", 1e-08, ((16.0, 8.0), (24.0, 8.0)))]
        if sorted(rows, key=str) != sorted(want, key=str):
            fails.append(f"30: boundaries {rows}; expected {want}")
        exit_pts = {(round(x, 6), round(y, 6)) for x, y in bc["exit_face"]}
        if exit_pts != {(32.0, 4.0), (24.0, 8.0), (16.0, 8.0)}:
            fails.append(f"30: exit face {bc['exit_face']}; expected the downstream face "
                         f"and the crest, (32, 4) to (24, 8) to (16, 8)")
        fill, drain = _mat(sd, "Fill"), _mat(sd, "Drain")
        ok = (fill and fill["unsat"] == "vg" and abs(fill["vg_a"] - 0.5) < 0.02
              and abs(fill["vg_n"] - 2.0) < 0.05 and _close(fill["k1"], 1e-6, 1e-3)
              and _close(fill["k2"], 0.5 * fill["k1"]) and _close(fill["alpha"], -10.0)
              and _close(fill["Ss"], 9.807e-4) and _close(fill["Sy"], 0.35, 1e-6))
        if not ok:
            fails.append(f"30: fill {fill and {k: fill.get(k) for k in ('k1', 'k2', 'alpha', 'unsat', 'vg_a', 'vg_n', 'Ss', 'Sy')}}; "
                         f"expected k1 1e-6, k2 5e-7, alpha -10, vg a 0.5 n 2, Ss 9.807e-4, Sy 0.35")
        ok = (drain and _close(drain["k1"], 1e-3) and drain["unsat"] == "lf"
              and drain["kr0"] == 1.0 and _close(drain["h0"], -8.0)
              and _close(drain["Ss"], 9.807e-5) and _close(drain["Sy"], 9.807e-5 * 8))
        if not ok:
            fails.append(f"30: drain {drain and {k: drain.get(k) for k in ('k1', 'unsat', 'kr0', 'h0', 'Ss', 'Sy')}}; "
                         f"expected k_sat 1e-3 throughout (lf, kr0 1, h0 -8), Ss 9.807e-5")
        if sd.get("time_unit") != "sec" or sd.get("tseep") is not None:
            fails.append(f"30: time unit {sd.get('time_unit')!r}, tseep "
                         f"{sd.get('tseep') is not None}; expected 'sec' and no tseep")
        for words in (("sloping line", "NOT imported"), ("unit-gradient", "NOT imported"),
                      ("impervious barrier",), ("came across as an XSLOPE seepage model",
                                                "unsolved")):
            if not _note(cav, *words):
                fails.append(f"30: no note with {words}")
    return fails


def check_seepw_transient_model():
    """31. A transient SEEP/W analysis brings its time schedule and functions, and
    starts where its steady parent left off: the upstream face, held at 6 by the parent
    and a seepage face from t = 0, is a reservoir that drops to the face's foot at
    t = 0; the head at the foot follows the same series; the rain is a Step function
    (one day, then none) held at the parent's rate until t = 0. A SLOPE/W analysis on
    it, saved unsolved, reads XSLOPE's solve: every material on 'seep', water loads
    derived from the head boundaries, its stability time the step SLOPE/W names (day 1),
    and no 'WILL BE WRONG' note. Before phase 3 it imported dry with that note."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        p = _seepw_fixture(os.path.join(td, "seepw.gsz"))
        _g, (sd, cav) = _import(p, 2, critical_surface=False)
        ts = sd.get("tseep") or {}
        bc = sd["seepage_bc"]
        heads = {(h["kind"], tuple(map(tuple, h["coords"]))): h["head"]
                 for h in bc["specified_heads"]}
        face = heads.get(("reservoir", ((0.0, 0.0), (16.0, 8.0))))
        foot = heads.get(("head", ((0.0, 0.0),)))

        def anchors(name):
            col = (ts.get("series") or {}).get(name) or []
            return [(t, v) for t, v in zip(ts.get("times") or [], col) if v is not None]

        if not (isinstance(face, str) and face == foot
                and anchors(face) == [(0.0, 6.0), (0.0, 0.0)]):
            fails.append(f"31: upstream face {face!r} {anchors(face) if isinstance(face, str) else ''}, "
                         f"foot {foot!r}; expected one series, 6 then 0 at t = 0")
        rain = next((f["flux"] for f in bc["specified_fluxes"]), None)
        if not (isinstance(rain, str) and anchors(rain) ==
                [(0.0, 1e-8), (0.0, 1e-8), (86400.0, 1e-8), (86400.0, 0.0)]):
            fails.append(f"31: rain {rain!r} {anchors(rain) if isinstance(rain, str) else ''}; "
                         f"expected 1e-8 until day 1, then 0")
        if not (ts.get("duration") == 172800 and ts.get("save_times") == [43200, 86400, 172800]
                and ts.get("stability_time") is None):
            fails.append(f"31: tseep {ts.get('duration')}, {ts.get('save_times')}, "
                         f"{ts.get('stability_time')}; expected 172800, the three saved "
                         f"times, no stability time")
        if not _note(cav, "starting pore pressures", "parent 'Steady'"):
            fails.append("31: no note that the run starts from its steady parent")

        _g, (sd3, cav3) = _import(p, 3, critical_surface=False)
        ts3 = sd3.get("tseep") or {}
        if not (all(m["u"] == "seep" for m in sd3["materials"])
                and ts3.get("stability_time") == 86400.0
                and sd3.get("water_loads") == "auto"
                and _bc_rows(sd3["seepage_bc"]) == _bc_rows(bc)
                and not _note(cav3, "WILL BE WRONG")):
            fails.append(f"31: SLOPE/W on the unsolved transient: u "
                         f"{[m['u'] for m in sd3['materials']]}, stability time "
                         f"{ts3.get('stability_time')}, water loads {sd3.get('water_loads')}, "
                         f"WILL BE WRONG {bool(_note(cav3, 'WILL BE WRONG'))}; expected seep, "
                         f"86400, auto, the same boundaries and no such note")

        # The model goes into a workbook and comes back.
        from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
        out = os.path.join(td, "seepw.xlsx")
        _quiet(save_slope_data_to_xlsx, sd3, out, template=None)
        back = _quiet(load_slope_data, out)
        tb = back.get("tseep") or {}
        if not (_bc_rows(back["seepage_bc"]) == _bc_rows(bc)
                and tb.get("series") == ts3.get("series")
                and back.get("time_unit") == "sec"
                and _close(_mat(back, "Fill")["vg_a"], _mat(sd3, "Fill")["vg_a"], 1e-6)):
            fails.append("31: the imported seepage model did not survive a save and reload")
    return fails


def check_seepw_sparse_k_table():
    """32. GeoStudio splines a conductivity function in log suction and log k
    (``LogInput=true,LogOutput=true``), so a table of a few points falls between them
    as a power law. SEEP/W's perched water table example states its conductivity in
    three points: kr = 1 and 0.8 at suctions of 0.001 and 0.01 kPa, and 0.01 at 100 kPa.
    Read that way, kr at a suction head of 1 m is 0.030; read straight between the
    points in suction it is 0.52, a soil that hardly desaturates, and the perched water
    table did not form (SEEP/W's pore pressures missed by 25% of the head drop; 9% read
    in log-log)."""
    from xslope.seep_import import _kr_law
    fails = []
    ks = 1e-6

    def sparse(root):
        kfn = root.find("./Functions/Material/Hydraulic/KFns/KFn")
        pts = kfn.find("Points")
        for p in list(pts):
            pts.remove(p)
        for x, k in ((0.001, ks), (0.01, 0.8 * ks), (100.0, 0.01 * ks)):
            ET.SubElement(pts, "Point", X=str(x), Y=str(k))
        pts.set("Len", "3")

    with tempfile.TemporaryDirectory() as td:
        p = _mutate(_seepw_fixture(os.path.join(td, "a.gsz")), os.path.join(td, "b.gsz"),
                    sparse)
        _g, (sd, _cav) = _import(p, 1, critical_surface=False)
        m = _mat(sd, "Fill")
        law = m.get("unsat")
        p1, p2 = ((m["kr0"], -m["h0"]) if law == "lf" else (m["vg_a"], m["vg_n"]))
        kr1 = float(_kr_law(law, p1, p2, 1.0))
        if not 0.015 <= kr1 <= 0.06:
            fails.append(f"32: the fitted law ({law}, {p1:.4g}, {p2:.4g}) gives kr = "
                         f"{kr1:.3g} at a suction head of 1 m; GeoStudio's log-log spline "
                         f"of the table gives 0.030")
    return fails


def check_seepw_initial_water_table():
    """33. A transient SEEP/W analysis that starts from a level water table, with
    every head boundary holding that level at t = 0 and no seepage face below it,
    starts there in XSLOPE too: XSLOPE starts a transient run from the steady solve of
    its boundary conditions at t = 0, and with the rain held off until then that is
    the same hydrostatic water table. Before, the steady solve took the rain at its
    t = 0 rate, and on SEEP/W's rainfall example it started the slope saturated, where
    SEEP/W starts it at a water table 20 m below the crest. A suction cap on the
    starting water table, which XSLOPE's start does not have, is named."""
    fails = []

    def from_water_table(cap):
        def fn(root):
            an = [a for a in root.findall("./Analyses/Analysis") if a.findtext("ID") == "2"][0]
            an.remove(an.find("ParentID"))
            item = [w for w in root.findall("./WaterItems/WaterItem")
                    if w.findtext("AnalysisID") == "2"][0]
            entry = item.find("Entry")
            entry.find("InitialInputInfo/Option").text = "InitialPiezoSurface"
            surfs = ET.SubElement(entry, "InitialPiezometricSurfaces", Len="1")
            surf = ET.SubElement(surfs, "InitialPiezometricSurface")
            ET.SubElement(surf, "ID").text = "1"
            ET.SubElement(surf, "CapSuction").text = "true" if cap else "false"
            ET.SubElement(surf, "MaxSuction").text = str(cap or 0)
            pts = ET.SubElement(surf, "Points", Len="2")
            ET.SubElement(pts, "Pt", X="0", Y="0")
            ET.SubElement(pts, "Pt", X="40", Y="0")
        return fn

    with tempfile.TemporaryDirectory() as td:
        base = _seepw_fixture(os.path.join(td, "a.gsz"))
        for cap in (None, 30.0):
            p = _mutate(base, os.path.join(td, f"b{cap}.gsz"), from_water_table(cap))
            _g, (sd, cav) = _import(p, 2, critical_surface=False)
            ts = sd.get("tseep") or {}
            rain = next((f["flux"] for f in sd["seepage_bc"]["specified_fluxes"]), None)
            col = (ts.get("series") or {}).get(rain) or []
            got = [(t, v) for t, v in zip(ts.get("times") or [], col) if v is not None]
            if got[:2] != [(0.0, 0.0), (0.0, 1e-08)]:
                fails.append(f"33: rain {rain!r} {got}; expected 0 until t = 0, then 1e-8")
            if not _note(cav, "from a water table at elevation 0", "held at zero"):
                fails.append("33: no note that the run starts from SEEP/W's water table")
            capped = _note(cav, "caps the suction", "30")
            if bool(capped) != bool(cap):
                fails.append(f"33: suction cap {cap}: note {'present' if capped else 'absent'}")
    return fails


def check_seepw_examples():
    """34. On SEEP/W's own examples (skipped where the 2025.2 examples zip is absent).
    (a) A SEEP/W analysis imports its own solved field, on the part of the mesh it
    solved (the earth dam's first analysis leaves the toe drain's 14 nodes out), and
    XSLOPE's solve of the imported model on that mesh lands within 1% of the head drop
    of SEEP/W's total heads at every node (0.34%). (b) A region an analysis leaves
    empty is a void: the lysimeter's pan wall holds no element. Before, its eight
    elements came across as sand. (c) A SLOPE/W analysis on a solved transient SEEP/W
    run keeps SEEP/W's field and carries the model, with the stability time of the step
    it imported. The field is dated to that step, so the water standing against the
    slope is read off the head boundaries at the same instant: after the drawdown, on
    SLOPE/W's trial circle, Spencer gives 0.853 against SLOPE/W's 0.855. Read at t = 0,
    the full reservoir pressed on a drawn-down slope and gave 3.10. (d) A head the
    steady parent does not have starts at t = 0: the pond filled on a clay liner over a
    level water table at 4 is held as a reservoir standing below the pond bottom until
    t = 0, so XSLOPE's run starts from the parent's hydrostatic field, with no note.
    Before, the pond held its full level from the start and the run began from the
    pond's steady seepage (below the pond at (0, 3.9), SEEP/W starts at 1 kPa;
    XSLOPE started at 30)."""
    import numpy as np
    from shapely.geometry import Point, Polygon
    fails = []
    p = _seepw_example("SEEP2D/Seepage through an earth dam.gsz")
    if p is not None:
        from xslope.seep import build_seep_data, run_seepage_analysis
        _g, (sd, _cav) = _import(p, 1, critical_surface=False)
        mesh = sd.get("mesh")
        if mesh is None or len(mesh["nodes"]) != 540 or not sd.get("seepage_bc"):
            fails.append(f"34a: mesh {None if mesh is None else len(mesh['nodes'])} "
                         f"nodes, model {bool(sd.get('seepage_bc'))}; expected 540 and a model")
        else:
            sol = _quiet(run_seepage_analysis, _quiet(build_seep_data, mesh, sd),
                         max_iter=2000)
            y = mesh["nodes"][:, 1]
            hs = y + sd["seep_u"] / sd["gamma_water"]
            err = float(np.max(np.abs(sol["head"] - hs)) / (hs.max() - hs.min()))
            if err > 0.01:
                fails.append(f"34a: XSLOPE's solve is {100 * err:.2f}% of the head drop "
                             f"from SEEP/W's at worst; expected within 1%")
    p = _seepw_example("SEEP2D/Lysimeter behavior.gsz")
    if p is not None:
        g, (sd, _cav) = _import(p, 2, critical_surface=False)
        geom = g["geometries"][1]
        wall = Polygon([geom["points"][i] for i in geom["regions"][3]])
        m = sd["mesh"]
        inside = sum(1 for e, k in zip(m["elements"], m["element_types"])
                     if wall.contains(Point(m["nodes"][list(e[:k])].mean(axis=0))))
        if inside:
            fails.append(f"34b: {inside} element(s) inside the lysimeter's pan wall, "
                         f"a region SEEP/W leaves empty; expected none")
    p = _seepw_example("SEEP2D/Rapid drawdown.gsz")
    if p is not None:
        _g, (sd, cav) = _import(p, 3)
        ts = sd.get("tseep") or {}
        if not (sd.get("seep_u") is not None and sd.get("seepage_bc")
                and ts.get("stability_time") is not None
                and ts["stability_time"] in (ts.get("save_times") or [])
                and sd.get("seep_u_time") == ts["stability_time"]):
            fails.append(f"34c: field {sd.get('seep_u') is not None}, model "
                         f"{bool(sd.get('seepage_bc'))}, stability time "
                         f"{ts.get('stability_time')}, field time {sd.get('seep_u_time')}; "
                         f"expected SEEP/W's field and the model, the stability time a "
                         f"saved step, and the field dated to it")
        else:
            from xslope.slice import generate_slices
            from xslope.solve import spencer
            ok, res = _quiet(generate_slices, sd, circle=sd["circles"][0], num_slices=30,
                             debug=False, check_inputs=False)
            fs = _quiet(spencer, res[0])[1]["FS"] if ok else None
            if fs is None or abs(fs / 0.855 - 1) > 0.01:
                fails.append(f"34c: Spencer on SLOPE/W's trial circle gives {fs}; "
                             f"expected SLOPE/W's 0.855 within 1%")
    p = _seepw_example("SEEP2D/Leakage from pond with clay liner.gsz")
    if p is not None:
        _g, (sd, cav) = _import(p, 3, critical_surface=False)
        ts = sd.get("tseep") or {}
        pond = [h for h in sd["seepage_bc"]["specified_heads"]
                if min(y for _x, y in h["coords"]) >= 10.0 - 1e-9]
        col = [(t, v) for t, v in zip(ts.get("times") or [],
                                      (ts.get("series") or {}).get(
                                          pond[0]["head"] if pond else "", []))
               if v is not None]
        # SEEP/W states the pool on the pond's bottom and its side as two lines; they
        # meet end to end with the same pool, so they come across as one boundary.
        ends = sorted([tuple(round(v, 6) for v in pond[0]["coords"][0]),
                       tuple(round(v, 6) for v in pond[0]["coords"][-1])]) if pond else []
        if not (len(pond) == 1 and pond[0]["kind"] == "reservoir"
                and ends == [(0.0, 10.0), (2.15, 10.5)]
                and len(col) == 2 and col[0][0] == col[1][0] == 0.0
                and col[0][1] < 10.0 and col[1][1] == 10.5
                and not _note(cav, "starting pore pressures")):
            fails.append(f"34d: pond {[(h['kind'], h['head'], h['coords']) for h in pond]} "
                         f"{col}, starting-state note "
                         f"{bool(_note(cav, 'starting pore pressures'))}; expected one "
                         f"reservoir line from (0, 10) to (2.15, 10.5), below the pond "
                         f"bottom until t = 0, 10.5 after, and no note")
    return fails


def check_floating_regions():
    """35. GeoStudio draws a lens or an opening as a floating region inside another
    region, which is not cut around it. The import cuts it out: a lens is a zone of
    its own material, and an opening the analysis leaves empty is a hole in the model.
    A circular opening is two points, its center and one on the circle, and a boundary
    drawn from one to the other is on the opening's edge. Before, a lens overlapped
    the zone it lay in (the seepage refused it), and a circular opening stopped the
    import with a geometry error."""
    import math
    fails = []

    def floats(root):
        g = root.find("./Geometries/Geometry")
        pts = g.find("Points")
        for pid, x, y in ((7, 10, 1), (8, 14, 1), (9, 14, 2), (10, 10, 2), (11, 20, 3),
                          (12, 20.5, 3)):
            ET.SubElement(pts, "Point", ID=str(pid), X=str(x), Y=str(y))
        regs = g.find("Regions")
        for rid, ids, kind in ((3, "7,8,9,10", "Floating Polygon"),
                               (4, "11,12", "Floating Circular Opening")):
            r = ET.SubElement(regs, "Region")
            ET.SubElement(r, "ID").text = str(rid)
            ET.SubElement(r, "PointIDs").text = ids
            ET.SubElement(r, "Kind").text = kind
            ET.SubElement(r, "IsFloating").text = "true"
        lines = g.find("Lines")
        ln = ET.SubElement(lines, "Line")
        ET.SubElement(ln, "ID").text = "8"
        ET.SubElement(ln, "PointID1").text = "11"
        ET.SubElement(ln, "PointID2").text = "12"
        ctx = [c for c in root.findall("./Contexts/Context") if c.findtext("AnalysisID") == "1"][0]
        ET.SubElement(ctx.find("GeometryUsesMaterials"), "GeometryUsesMaterial",
                      ID="Regions-3", Entry="2")

    with tempfile.TemporaryDirectory() as td:
        p = _mutate(_seepw_fixture(os.path.join(td, "a.gsz")), os.path.join(td, "b.gsz"),
                    floats)
        try:
            g, (sd, _cav) = _import(p, 1, critical_surface=False)
        except Exception as exc:
            return [f"35: the import raised {type(exc).__name__}: {exc}"]
        polys = sd["polygons"]
        total = sum(q["polygon"].area for q in polys)
        hole = 36 * 0.25 * math.sin(2 * math.pi / 72)       # the 72-sided opening's area
        model = 0.5 * (40 + 8) * 8
        drain_idx = next(i for i, m in enumerate(sd["materials"]) if m["name"] == "Drain")
        lens = sum(q["polygon"].area for q in polys if q["mat_id"] == drain_idx
                   and q["polygon"].bounds[0] < 20)
        overlap = sum(a["polygon"].intersection(b["polygon"]).area
                      for i, a in enumerate(polys) for b in polys[i + 1:])
        if abs(total - (model - hole)) > 1e-6 or abs(lens - 4.0) > 1e-6 or overlap > 1e-9:
            fails.append(f"35: zones cover {total:.4f} (lens {lens:.4f}, overlap {overlap:.2g});"
                         f" expected the model less the opening, {model - hole:.4f}, with a "
                         f"4.0 lens of the drain material and no overlap")
        from xslope.geostudio import _seepw_geometry
        shape, coords = _seepw_geometry(g, g["geometries"][1], "Lines-8")
        on_circle = coords and all(abs(math.hypot(x - 20, y - 3) - 0.5) < 1e-9 for x, y in coords)
        if shape != "opening" or not on_circle:
            fails.append(f"35: the line from the opening's center to its circle is {shape}; "
                         f"expected the opening's edge")
    return fails


SIGMAW_EXAMPLES_ZIP = "2025.2 SIGMAW Examples.zip"


def _context_bc(root, aid, gid, entry):
    """Point analysis ``aid``'s hydraulic boundary on geometry item ``gid`` at BC
    ``entry``."""
    ctx = next(c for c in root.findall("./Contexts/Context")
               if c.findtext("AnalysisID") == str(aid))
    for u in ctx.find("GeometryUsesHydraulicBCs"):
        if u.get("ID") == gid:
            u.set("Entry", str(entry))


def check_seepw_review_fixes():
    """36. The review of phase 3 (r15_review_2026-12-02). (a) A steady parent whose
    head follows a time function (SIGMA/W's Rapid Drawdown with Consolidation, where
    the reservoir follows 'Reservoir elevation vs time'): the model comes across, on
    the SEEP/W analyses and on the SLOPE/W analyses over them. Before, the parent's
    level was a set of head values, a function's dict could not go in it, and the
    model was dropped. (b) A transient analysis that runs on from a transient parent
    starts at <Start> on the chain's clock: SEEP/W's Head versus volume and time, 2b,
    drains the pond from 10 to 6 over XSLOPE's first ten days, saves its ten steps,
    and the stability time is its end, 1.296e7. Before, the saved times were all past
    the run's end and dropped, the stability time was 2.592e7, and the river held 10
    for the whole run. A stability time past the end of the run is named in a note.
    (c) A flux from t = 0 on a line where the steady parent holds a seepage face or
    a head (the fixture's downstream and upstream faces): the model comes across,
    the flux is the analysis's own, and the starting-state note names the line.
    Before, a seepage face there raised KeyError and dropped the model, and a head of
    6 became a flux of 6 until t = 0. (d) SLOPE/W's water option names a step of the
    SEEP/W run by its number, saved or not: with the fixture's first step unsaved,
    step 2 is still day 1. Before, it indexed the saved times and read day 2.
    (e) A SLOPE/W analysis that keeps no time steps of its own (Rapid drawdown, 2a,
    with its <TimeIncrements> taken out): its field's time is SEEP/W's step, 21,600 s,
    and the field is dated to it. Before, the import raised formatting the governing
    step's time (None). (f) Step folders are put in order by number: Infiltration into
    a multi-layered system, 2, ends at step 2400, not '995'. (g) SEEP/W's seepage face
    comes across whole (896c): Modeling drains, 3, brings the drain opening's ring
    beside the toe, and the lysimeter's deep pan its outlet as a piece one point
    long; each solved on SEEP/W's mesh is within 1% of SEEP/W's heads. (h) A SEEP/W material that
    carries a unit weight is not said to have none (Settlement due to Pumping, b).
    (i) The note on storage gives the water-content function's shape against XSLOPE's
    curve: the levee clay gives up half its Sy by a suction head of 233 ft in XSLOPE
    and 8.9 ft in SEEP/W's function. (j) The tseep sheet's series stop at column H:
    column I holds the controls' labels."""
    fails = []
    # (a)
    p = _seepw_example("SIGMA2D/Rapid Drawdown with Consolidation.gsz", SIGMAW_EXAMPLES_ZIP)
    if p is not None:
        data = p.getvalue()
        for aid in (4, 5, 7, 8):
            _g, (sd, cav) = _import(io.BytesIO(data), aid, critical_surface=False)
            ts = sd.get("tseep") or {}
            res = [h for h in (sd.get("seepage_bc") or {}).get("specified_heads") or []
                   if h["kind"] == "reservoir"]
            col = (ts.get("series") or {}).get(res[0]["head"]) if res else None
            if not (res and col and col[0] == 19.0 and col[-1] == 10.0
                    and not _note(cav, "could not be brought across")):
                fails.append(f"36a: Rapid Drawdown with Consolidation, analysis {aid}: "
                             f"reservoir {[h['head'] for h in res]}, series {col}, "
                             f"dropped {bool(_note(cav, 'could not be brought across'))}; "
                             f"expected the model, the reservoir falling from 19 to 10")
    # (b)
    p = _seepw_example("SEEP2D/Head versus volume and time.gsz")
    if p is not None:
        _g, (sd, cav) = _import(p, 2, critical_surface=False)
        ts = sd.get("tseep") or {}
        res = [h["head"] for h in sd["seepage_bc"]["specified_heads"]
               if isinstance(h["head"], str)]
        col = [(t, v) for t, v in zip(ts.get("times") or [],
                                      (ts.get("series") or {}).get(res[0] if res else "", []))
               if v is not None]
        st, dur, saves = ts.get("stability_time"), ts.get("duration"), ts.get("save_times") or []
        if not (col == [(0.0, 10.0), (864000.0, 6.0)] and dur == 1.296e7
                and len(saves) == 10 and max(saves) == dur and st == dur):
            fails.append(f"36b: Head versus volume 2b: river {col}, duration {dur}, "
                         f"{len(saves)} saved times up to {max(saves) if saves else None}, "
                         f"stability time {st}; expected 10 to 6 over the first 864000 s, "
                         f"1.296e7, ten saved times to the end, and the end")
    with tempfile.TemporaryDirectory() as td:
        base = _seepw_fixture(os.path.join(td, "seepw.gsz"))

        def short(root):
            a = next(a for a in root.findall("./Analyses/Analysis") if a.findtext("ID") == "2")
            a.find("./TimeIncrements/Duration").text = "43200"
        _g, (sd, cav) = _import(_mutate(base, os.path.join(td, "b.gsz"), short), 3,
                                critical_surface=False)
        if not _note(cav, "past the end of the run"):
            fails.append("36b: a stability time (86400) past the end of the run (43200) "
                         "is not named in a note")
        # (c)
        def flux_on_face(root):
            _context_bc(root, 2, "Lines-2", 4)
        try:
            _g, (sd, cav) = _import(_mutate(base, os.path.join(td, "c1.gsz"), flux_on_face),
                                    2, critical_surface=False)
            fl = [f["flux"] for f in sd["seepage_bc"]["specified_fluxes"]]
            if not (1e-8 in fl and _note(cav, "'Rain' on", "is a flux from t = 0",
                                         "'Seepage face' holds a seepage face")):
                fails.append(f"36c: a flux where the parent has a seepage face: fluxes "
                             f"{fl}; expected the analysis's own 1e-8 and a starting-state "
                             f"note naming the line")
        except Exception as exc:
            fails.append(f"36c: a flux where the parent has a seepage face: the import "
                         f"raised {type(exc).__name__}: {exc}")

        def flux_on_reservoir(root):
            _context_bc(root, 2, "Lines-1", 4)
        _g, (sd, cav) = _import(_mutate(base, os.path.join(td, "c2.gsz"), flux_on_reservoir),
                                2, critical_surface=False)
        ts = sd.get("tseep") or {}
        vals = []
        for f in sd["seepage_bc"]["specified_fluxes"]:
            vals += ([v for v in (ts.get("series") or {}).get(f["flux"], []) if v is not None]
                     if isinstance(f["flux"], str) else [f["flux"]])
        if 6.0 in vals or not _note(cav, "is a flux from t = 0", "'Reservoir' holds a head"):
            fails.append(f"36c: a flux where the parent holds a head of 6: values {vals}, "
                         f"note {bool(_note(cav, 'is a flux from t = 0'))}; expected no flux "
                         f"of 6 and a starting-state note naming the line")
        # (d)
        def first_unsaved(root):
            a = next(a for a in root.findall("./Analyses/Analysis") if a.findtext("ID") == "2")
            del a.find("./TimeIncrements/TimeSteps").findall("TimeStep")[0].attrib["Save"]
        _g, (sd, _cav) = _import(_mutate(base, os.path.join(td, "d.gsz"), first_unsaved), 3,
                                 critical_surface=False)
        st = (sd.get("tseep") or {}).get("stability_time")
        if st != 86400.0:
            fails.append(f"36d: SLOPE/W's step 2 with step 1 unsaved reads t = {st}; "
                         f"expected 86400 (day 1)")
    # (e)
    p = _seepw_example("SEEP2D/Rapid drawdown.gsz")
    if p is not None:
        def no_steps(root):
            a = next(a for a in root.findall("./Analyses/Analysis") if a.findtext("ID") == "3")
            a.remove(a.find("TimeIncrements"))
        try:
            _g, (sd, _cav) = _import(_mutate_in_memory(p, no_steps), 3, critical_surface=False)
            st = (sd.get("tseep") or {}).get("stability_time")
            if not (st == 21600.0 and sd.get("seep_u_time") == st):
                fails.append(f"36e: Rapid drawdown 2a with no time steps of its own: "
                             f"stability time {st}, field time {sd.get('seep_u_time')}; "
                             f"expected 21600 for both")
        except Exception as exc:
            fails.append(f"36e: Rapid drawdown 2a with no time steps of its own: the "
                         f"import raised {type(exc).__name__}: {exc}")
    # (f)
    p = _seepw_example("SEEP2D/Infiltration into multi-layered system.gsz")
    if p is not None:
        from xslope.geostudio import read_gsz, gsz_seep_steps
        g = read_gsz(p)
        steps = gsz_seep_steps(g, next(a["name"] for a in g["analyses"] if a["id"] == 2))
        if not steps or steps[-1] != {"step": "2400", "time": 75600.0}:
            fails.append(f"36f: the last step of Infiltration into multi-layered system 2 "
                         f"is {steps[-1] if steps else None}; expected step 2400 at 75600")
    # (g) SEEP/W's seepage face comes across whole (896c): the drain opening's ring as
    # a second piece beside the toe's, and a lysimeter pan's outlet as a piece one
    # point long. Each solved on SEEP/W's mesh lands within 1% of the head drop (0.46%
    # and 0.08%; with only the toe, or no outlet, they were 40.6% and 18.4%).
    import numpy as np
    from xslope.seep import build_seep_data, exit_faces, run_seepage_analysis
    for member, aid, want, label in (
            ("SEEP2D/Modeling drains.gsz", 3, "ring", "Modeling drains 3"),
            ("SEEP2D/Lysimeter behavior.gsz", 2, "point", "Lysimeter 4 (deep pan)")):
        p = _seepw_example(member)
        if p is None:
            continue
        _g, (sd, cav) = _import(p, aid, critical_surface=False)
        pieces = exit_faces(sd["seepage_bc"])
        if want == "ring":
            ok = (len(pieces) == 2 and any(
                len(c) > 3 and np.hypot(*np.subtract(c[0], c[-1])) < 1e-9
                and np.hypot(*(np.mean(c[:-1], axis=0) - (23.0, 8.0))) < 0.05
                for c in pieces))
        else:
            ok = any(len(c) == 1 and np.hypot(*np.subtract(c[0], (5.0, 2.05))) < 1e-6
                     for c in pieces)
        if not ok or _note(cav, "separate pieces") or _note(cav, "at a single point"):
            fails.append(f"36g: {label}: the seepage face came across as "
                         f"{[len(c) for c in pieces]} exit face(s) of that many points; "
                         f"expected the {want} among them, and no note of one left out")
            continue
        mesh = sd["mesh"]
        sol = _quiet(run_seepage_analysis, _quiet(build_seep_data, mesh, sd), max_iter=2000)
        y = np.asarray(mesh["nodes"])[:, 1]
        hs = y + np.asarray(sd["seep_u"]) / sd["gamma_water"]
        err = float(np.max(np.abs(sol["head"] - hs)) / (hs.max() - hs.min()))
        if err > 0.01:
            fails.append(f"36g: {label}: XSLOPE's solve on SEEP/W's mesh is "
                         f"{100 * err:.2f}% of the head drop from SEEP/W's at worst; "
                         f"expected within 1%")
    # (h)
    p = _seepw_example("SIGMA2D/Settlement due to Pumping.gsz", SIGMAW_EXAMPLES_ZIP)
    if p is not None:
        _g, (sd, cav) = _import(p, 3, critical_surface=False)
        note = _note(cav, "is a SEEP/W analysis", "no strength model")
        gam = (_mat(sd, "Aquifer") or {}).get("gamma")
        if not (note and gam and "unit weight" not in note):
            fails.append(f"36h: Settlement due to Pumping b: Aquifer's gamma {gam}, note "
                         f"{note[:200]!r}; expected a unit weight and a note that does not "
                         f"say there is none")
    # (i)
    p = _seepw_example("SLOPE2D/Pore-Water Pressure Definition for a Levee Stability.gsz",
                       SLOPEW_EXAMPLES_ZIP)
    if p is not None:
        _g, (_sd, cav) = _import(p, 1, critical_surface=False)
        note = _note(cav, "takes only the specific yield",
                     "'Levee - Clay' gives up half its Sy by a suction head of 233 here "
                     "and 8.91 in SEEP/W's function")
        if not note:
            fails.append("36i: no note that the levee clay's storage takes only Sy from "
                         "SEEP/W's water-content function (233 against 8.91)")
    # (j)
    import openpyxl
    from xslope.geostudio import _TSEEP_MAX_SERIES
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ws = openpyxl.load_workbook(os.path.join(here, "docs", "inputs", "input_template.xlsx"),
                                read_only=True)["tseep"]
    label_col = min(c.column for row in ws.iter_rows(min_row=3, max_row=12) for c in row
                    if isinstance(c.value, str) and c.value.strip().endswith(":"))
    if _TSEEP_MAX_SERIES > label_col - 3:
        fails.append(f"36j: the import writes up to {_TSEEP_MAX_SERIES} series from column "
                     f"C, and the template's control labels start in column {label_col}")
    return fails



def check_seepw_water_loads():
    """37 (Norm 894b). A solved file whose SEEP/W model comes along with its head
    boundaries takes its ponded water from them (Water loads = auto), as an unsolved
    one does, and no reservoir recovered from SEEP/W's field is written. On SLOPE/W's
    levee example, on SLOPE/W's own circle by Morgenstern-Price, 1c (transient, at its
    governing step, 014) lands at -0.11% of SLOPE/W and 3b at -0.01%. The reservoir
    recovered from the field gave +1.08% and +5.88%: read a thousandth of the ground's
    width (1.09 m) down, the pore pressure under the landside seepage face and in the
    ditch read as water standing there. Where no model comes along, or it has no head
    boundary, the recovery stays (29, the Spatial Function example; the synthetic
    SEEP/W file in run_tests.py's gsz row)."""
    p = _seepw_example("SLOPE2D/Pore-Water Pressure Definition for a Levee Stability.gsz",
                       SLOPEW_EXAMPLES_ZIP)
    if p is None:
        return []
    from xslope.geostudio import read_gsz, gsz_to_slope_data, read_gsz_results
    from xslope.slice import generate_slices
    from xslope.solve import mprice
    from xslope.water import derive_water_loads
    fails = []
    g = read_gsz(p)
    for aid, label in ((2, "1c"), (5, "3b")):
        a = next(a for a in g["analyses"] if a["id"] == aid)
        # SLOPE/W's factor of safety: the lowest over its saved steps (a transient
        # analysis keeps one result set per step), or its one result set.
        sw = None
        for k in range(1000):
            rows = read_gsz_results(g, a["name"], f"{k:03d}")
            if not rows:
                break
            low = min(r["fs"] for r in rows)
            sw = low if sw is None else min(sw, low)
        if sw is None:
            sw = min(r["fs"] for r in read_gsz_results(g, a["name"]))
        sd, cav = _quiet(gsz_to_slope_data, g, aid)
        ts = sd.get("tseep") or {}
        when = ts.get("stability_time") if ts.get("stability_time") is not None \
            else ts.get("duration")
        derived = derive_water_loads(sd, time=when)
        if sd.get("water_loads") != "auto" or sd.get("dloads") or not derived["blocks"] \
                or _note(cav, "recovered from the field"):
            fails.append(f"37: levee {label}: water loads {sd.get('water_loads')!r}, "
                         f"{len(sd.get('dloads') or [])} distributed load(s) written, "
                         f"{len(derived['blocks'])} derived; expected auto from the head "
                         f"boundaries, with nothing written")
            continue
        ok, res = _quiet(generate_slices, sd, circle=sd["circles"][0], num_slices=30,
                         debug=False, check_inputs=False)
        fs = None
        if ok:
            ok2, r = _quiet(mprice, res[0], f_type="half_sine")
            fs = r["FS"] if ok2 else None
        if fs is None or abs(fs / sw - 1.0) > 0.005:
            fails.append(f"37: levee {label}: XSLOPE {fs} on SLOPE/W's circle against "
                         f"SLOPE/W's {sw:.4f}; expected within 0.5%")
    return fails

def check_seepw_start_cap():
    """38 (Norm 905a). SEEP/W caps the suction above a starting water table at its
    MaxSuction; XSLOPE has no such cap and starts from the steady solve of its
    boundaries at t = 0. On SLOPE/W's rainfall example, case 1 (water table at 10, the
    crest 20 m above it, MaxSuction 73.55 kPa), the import names the cap among the
    starting-state differences, says the slope starts drier and its factor of safety
    can come out higher while it wets, and gives the remedy SEEP/W's manual gives: a
    small inflow on the ground surface at t = 0. Nothing on the tseep sheet holds a
    cap."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        path = _example(td, "2025.2 SLOPEW Examples.zip",
                        "SLOPE2D/Factors Controlling Rainfall-Induced Instability.gsz")
        if path is None:
            return []
        g, (sd, cav) = _import(path, 1, critical_surface=False)
        if "max_suction" in (sd.get("tseep") or {}):
            fails.append("38: the tseep sheet still carries a max_suction")
        note = _note(cav, "starting pore pressures are not XSLOPE's",
                     "caps the suction above its starting water table at 73.55")
        if not note:
            fails.append("38: no note naming SEEP/W's suction cap on the start")
        elif not all(w in note for w in ("starts drier", "factor of safety can come "
                                         "out higher", "small inflow on the ground "
                                         "surface at t = 0")):
            fails.append(f"38: the note does not give the cost and the remedy: {note}")
    return fails


def _thin_zone_score(g, sd, aid, size=2.0):
    """XSLOPE's steady solve of an imported SEEP/W model on a tri6 mesh of its own
    against SEEP/W's solved heads: ``(max %, rms %, flow, nodes compared)``, the
    differences at SEEP/W's nodes as percentages of SEEP/W's head drop. A node on a
    barrier line is set aside: SEEP/W's mesh is cut there and holds a head on each
    side, where XSLOPE's thin zone holds the drop across its width."""
    import numpy as np
    from shapely.geometry import LineString, Point
    from xslope.geostudio import read_gsz_seep
    from xslope.mesh import (build_mesh_from_polygons, get_material_polygons,
                             interpolate_at_point)
    from xslope.seep import build_seep_data, run_seepage_analysis
    an = next(a for a in g["analyses"] if a["id"] == aid)
    sw, u, _ = _quiet(read_gsz_seep, g, an["name"])
    xy = np.asarray(sw["nodes"], dtype=float)
    h_sw = xy[:, 1] + np.asarray(u, dtype=float) / sd["gamma_water"]
    drop = float(np.nanmax(h_sw) - np.nanmin(h_sw))
    mesh = _quiet(build_mesh_from_polygons, get_material_polygons(sd), size, "tri6")
    sol = _quiet(run_seepage_analysis, _quiet(build_seep_data, mesh, sd), tol=1e-8,
                 max_iter=2000)
    h = np.asarray(sol["head"], dtype=float)
    geo = (g["geometries"].get(an.get("geometry_id"))
           or next(iter(g["geometries"].values())))
    bars = [LineString([geo["points"][a], geo["points"][b]])
            for lid in g["barriers"].get(aid, []) for a, b in [geo["lines"][lid]]]
    d = []
    for (x, y), hs in zip(xy, h_sw):
        if not np.isfinite(hs) or any(L.distance(Point(x, y)) < 1e-6 for L in bars):
            continue
        v, found = interpolate_at_point(mesh["nodes"], mesh["elements"],
                                        mesh["element_types"], h, (x, y),
                                        return_found=True, signed=True)
        if found:
            d.append(abs(v - hs))
    d = np.asarray(d)
    return (100.0 * d.max() / drop, 100.0 * np.sqrt(np.mean(d ** 2)) / drop,
            float(sol["flowrate"]), len(d))


def check_seepw_thin_zones():
    """39 (Norm 898b). SEEP/W's impervious barriers and interface materials come
    across as thin zones: a strip as thick as SEEP/W meshes the interface, with the
    interface material's seepage properties (a conductivity a millionth of the
    model's lowest where it has none, as SEEP/W leaves those elements out), and a
    strip 0.002 of the model's size thick, centered on the line, of that same
    near-zero conductivity for a barrier. Each keeps the strength and unit weight of
    the soil it lies in. On SEEP/W's Cutoff under dam, solved on a tri6 mesh XSLOPE
    builds: (a) the cutoff as a null interface, 0.5 ft each side, lands within 1.8% of
    SEEP/W's head drop at every SEEP/W node (rms 0.33%), with 5.56e-3 ft3/s against
    the example's 5.63e-3; (b) the cutoff as a barrier, within 1.4% (rms 0.30%), with
    5.62e-3. The largest differences sit at the cutoff's tip, where SEEP/W tapers its
    interface elements to a point. Without the thin zones the cutoff was missing: 29%
    and 30% of the head drop, and 6.74e-3."""
    fails = []
    p = _seepw_example("SEEP2D/Cutoff under dam.gsz")
    if p is None:
        return []
    for aid, label, want_name, max_pct in ((1, "a", "(Interface Cutoff)", 2.0),
                                           (2, "b", "(barrier)", 1.6)):
        p.seek(0)
        g, (sd, cav) = _import(p, aid, critical_surface=False)
        thin = [m for m in sd["materials"] if m["name"].endswith(want_name)]
        if len(thin) != 1 or thin[0]["k1"] > 1e-8:
            fails.append(f"39{label}: thin-zone materials {[m['name'] for m in thin]}; "
                         f"expected one '{want_name}' of k a millionth of 0.001")
            continue
        base = next(m for m in sd["materials"] if m["name"] == "Foundation Material")
        if any(thin[0].get(k) != base.get(k) for k in ("gamma", "c", "phi", "option")):
            fails.append(f"39{label}: the thin zone's strength or unit weight is not "
                         f"the foundation's")
        if not _note(cav, "thin zone"):
            fails.append(f"39{label}: no note of the thin zones")
        if _note(cav, "NOT imported", "barrier") or _note(cav, "NOT imported",
                                                          "interface material"):
            fails.append(f"39{label}: the barrier or interface is still called "
                         f"not imported")
        mx, rms, q, n = _thin_zone_score(g, sd, aid)
        if mx > max_pct or rms > 0.5 or abs(q / 5.63e-3 - 1.0) > 0.015:
            fails.append(f"39{label}: XSLOPE's solve is {mx:.2f}% of the head drop off "
                         f"SEEP/W at worst (rms {rms:.2f}%, {n} nodes), flow {q:.4g}; "
                         f"expected within {max_pct}% (rms 0.5%) and 1.5% of 5.63e-3")
    return fails


def _seepw_strip_elements(src, g, an):
    """SEEP/W's own record of which elements of an analysis's mesh carry an interface
    material: ``{(cx, cy) rounded to 1e-6: SEEP/W material ID}``, read from its mesh
    file (each strip element's line and side, element_line_association) and the
    analysis's CW/CCW line-side materials, never from XSLOPE's zones. Which
    turn_orientation is the clockwise side is measured, not assumed: the clockwise
    side is on the right going from a line's first point to its second."""
    import re
    import numpy as np
    from xslope.geostudio import _read_ply
    src.seek(0)
    z = zipfile.ZipFile(src)
    ply = _read_ply(z.read(an["name"] + "/Mesh.ply"))
    nodes = np.array([[r["x"], r["y"]] for r in ply["node"]])
    els = ply["element"]
    xml = z.read(next(n for n in z.namelist()
                      if "/" not in n and n.lower().endswith(".xml"))).decode("utf-8")
    ctx = next(c for c in re.findall(r"<Context>.*?</Context>", xml, re.S)
               if re.search(rf"<AnalysisID>{an['id']}</AnalysisID>", c))
    side_mat = {}
    for tag, side in (("CWLineSideUsesMaterial", "CW"), ("CCWLineSideUsesMaterial", "CCW")):
        for lid, mid in re.findall(rf'<{tag} ID="(\d+)" UsesID="(\d+)"', ctx):
            side_mat[(int(lid), side)] = int(mid)
    geo = g["geometries"][an["geometry_id"]]

    def centroid(e):
        k = 4 if e["shape_kind"] == 3 else 3
        return nodes[[i - 1 for i in e["id"][:k]]].mean(axis=0)

    rows = [a for a in ply["element_line_association"]
            if els[a["id"] - 1]["shape_kind"] in (2, 3)]
    right = {1: 0, -1: 0}
    for a in rows:
        p, q = (np.array(geo["points"][i]) for i in geo["lines"][a["owner"]])
        c = centroid(els[a["id"] - 1])
        if (q - p)[0] * (c - p)[1] - (q - p)[1] * (c - p)[0] < 0:
            right[a["turn_orientation"]] += 1
    cw = max(right, key=right.get)
    out = {}
    for a in rows:
        mid = side_mat.get((a["owner"], "CW" if a["turn_orientation"] == cw else "CCW"))
        if mid is not None:
            c = centroid(els[a["id"] - 1])
            out[(round(float(c[0]), 6), round(float(c[1]), 6))] = mid
    return out


def check_seepw_mesh_seam_elements():
    """40 (Norm 909a). On SEEP/W's own mesh, each element takes the material of the
    zone its centroid falls in, a centroid on a zone's edge included. The imported
    zones of SEEP/W's layered embankment example share edges where no material
    changes (x = 28.5, 35.5 and 54.5 on analysis 3), and those edges pass through the
    centroids of elements in the interface strips. Counting only the strict interior,
    92 such elements on analysis 3 and 23 on analysis 4 took clay rather than the layer
    material, and XSLOPE's solve on that mesh missed SEEP/W's heads by 4.13% and 1.61%
    of the head drop. Here every element must carry the material SEEP/W's own record
    gives it (each strip element's line and side in its mesh file, with the analysis's
    line-side materials), and the solve on SEEP/W's mesh must land within 0.2% of
    SEEP/W's heads at every node (measured 0.05% and 0.10%)."""
    import numpy as np
    from xslope.seep import build_seep_data, run_seepage_analysis
    fails = []
    src = _seepw_example("SEEP2D/Anisotropy in embankments.gsz")
    if src is None:
        return []
    for aid in (3, 4):
        src.seek(0)
        g, (sd, cav) = _import(src, aid, critical_surface=False)
        an = next(a for a in g["analyses"] if a["id"] == aid)
        record = _seepw_strip_elements(src, g, an)
        layer_id = next(k for k, v in g["materials"].items() if v.get("name") == "Layers")
        names = [m["name"] for m in sd["materials"]]
        mesh = sd["mesh"]
        xy = np.asarray(mesh["nodes"], dtype=float)
        wrong = 0
        for e, t, mid in zip(mesh["elements"], mesh["element_types"],
                             mesh["element_materials"]):
            c = xy[list(e[:4 if t in (4, 8, 9) else 3])].mean(axis=0)
            in_layer = record.get((round(float(c[0]), 6), round(float(c[1]), 6))) == layer_id
            if in_layer != names[mid - 1].endswith("(Layers)"):
                wrong += 1
        if wrong or not record:
            fails.append(f"40 analysis {aid}: {wrong} of {len(mesh['elements'])} elements "
                         f"carry a material other than SEEP/W's record gives them "
                         f"({len(record)} strip elements in the record); expected none")
        h_sw = xy[:, 1] + np.asarray(sd["seep_u"], dtype=float) / sd["gamma_water"]
        sol = _quiet(run_seepage_analysis, _quiet(build_seep_data, mesh, sd), tol=1e-8,
                     max_iter=2000)
        ok = np.isfinite(h_sw)
        d = np.abs(np.asarray(sol["head"], dtype=float) - h_sw)[ok]
        pct = 100.0 * d.max() / float(h_sw[ok].max() - h_sw[ok].min())
        if pct > 0.2:
            fails.append(f"40 analysis {aid}: XSLOPE's solve on SEEP/W's mesh is "
                         f"{pct:.2f}% of the head drop off SEEP/W at worst; expected "
                         f"within 0.2%")
    return fails


CHECKS = [
    ("1. gamma_sat written on export", check_gamma_sat_export),
    ("2. unit weight above the water table", check_unit_weight_import),
    ("3. the older tie-back capacity tag", check_tieback_capacity),
    ("4. the phreatic switch written on export", check_phreatic_export),
    ("5. partial factors named", check_partial_factors),
    ("6. the skill on imported surfaces", check_skill),
    ("7. a piezometric line short of the model", check_piezo_short_ends),
    ("8. spatial Mohr-Coulomb strengths", check_spatial_strength),
    ("9. anchors and piles: type, bond, F of S", check_anchor_import),
    ("10. saved circles of an axis search", check_axis_rows),
    ("11. a surcharge over a vertical face", check_surcharge_vertical_face),
    ("12. pullout on the bonded perimeter", check_bond_perimeter),
    ("13. an anchor's shear force", check_anchor_shear),
    ("14. reinforcement on export", check_reinforcement_export),
    ("15. a shear-normal Hoek-Brown curve", check_shear_normal_hoek_brown),
    ("16. SLOPE/W's Hoek-Brown model", check_hoek_brown_model),
    ("17. a crack line from a vertical face", check_crack_on_vertical_face),
    ("18. phi_b and the suction cap", check_phi_b),
    ("19. a circle cut at entry and exit", check_entry_exit_arc),
    ("20. the method and slice count", check_method_and_slices),
    ("21. silent drops named", check_silent_drops_named),
    ("22. SIGMA/W and quadratic meshes", check_ply_meshes),
    ("23. surcharge direction, load orientation", check_loads_and_orientation),
    ("24. crack 'Line', piles, high strength", check_small_imports),
    ("25. notes that name their feature", check_notes_name_features),
    ("26. a non-circular critical surface", check_noncircular_surface),
    ("27. the search window", check_search_window),
    ("28. a shear-normal power curve", check_shear_normal_power_curve),
    ("29. a spatial pore-pressure function", check_spatial_pore_pressure),
    ("30. a steady SEEP/W model", check_seepw_steady_model),
    ("31. a transient SEEP/W model", check_seepw_transient_model),
    ("32. a sparse SEEP/W conductivity table", check_seepw_sparse_k_table),
    ("33. a SEEP/W run from a starting water table", check_seepw_initial_water_table),
    ("34. SEEP/W's own examples", check_seepw_examples),
    ("35. floating regions", check_floating_regions),
    ("36. the phase-3 review fixes", check_seepw_review_fixes),
    ("37. ponded water from SEEP/W's head boundaries", check_seepw_water_loads),
    ("38. SEEP/W's suction cap on the start", check_seepw_start_cap),
    ("39. barriers and interfaces as thin zones", check_seepw_thin_zones),
    ("40. SEEP/W's mesh: elements on a seam", check_seepw_mesh_seam_elements),
]


def run():
    """Every check; returns a list of failure strings (empty = pass)."""
    if not os.path.isdir(GSZ_VENDOR_CORPUS) and not os.path.isdir(GSZ_DOWNLOADS):
        print("gsz gaps: SLOPE/W's own files are not here; only the built-file checks run.")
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
    print("gsz gaps:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll gsz gap checks passed.")


if __name__ == "__main__":
    main()
