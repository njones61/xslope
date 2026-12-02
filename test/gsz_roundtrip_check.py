"""Standing check: a model exported to GeoStudio and read back solves the same.

For each case below, a shipped model (from docs/inputs/slope, docs/verification/files
and docs/tutorials/files), some with one feature set on it in memory, is

  1. exported with ``export_gsz``,
  2. read back with XSLOPE's own reader (``read_gsz`` and ``gsz_to_slope_data``),
  3. solved, both the model and its copy, on the model's own surface (its first circle,
     or its non-circular surface) with the model's own LEM method and slice count, as
     the copy carries them back from the file.

The two factors of safety must agree within 0.1%. Anything else fails, with the case,
the feature and both numbers.

Beside the factor of safety, each written file is checked against what GeoStudio's own
files use: every tag path (``run_tests.GSZ_SCHEMA_PATHS``) and the value of every tag
that names a kind of thing (``VALUES``: the method, a reinforcement's type and force
distribution, a pile's shear option, the water option, the crack option, the slip
surface option and direction, the strength models). Where SLOPE/W's own files are at
hand, ``VALUES`` is read from them again and must match.

What the reader does not read back is checked in the XML instead: a non-circular
surface written as SLOPE/W's fully specified slip surface, a single circle written as
a grid of one center and a radius point, and the Concentrated force distribution on
every reinforcement product. The search window, which the reader does read, must come
back as it went out.

This check goes through XSLOPE's own reader, so it cannot see an error that the reader
and the writer share; the tag and value checks are the ones that compare with
GeoStudio's own files.
"""
import contextlib
import io
import math
import os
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

#: The agreement the round trip must reach.
TOL = 1e-3

#: The values the export writes in the tags that name a kind of thing, each one a
#: value GeoStudio's own files give that tag (read off SLOPE/W's example and
#: verification files; facts about the format, like the tag names in
#: run_tests.GSZ_SCHEMA_PATHS). A value written outside this list fails.
VALUES = {
    "Analyses/Analysis/Method": {
        "Morgenstern-Price", "Spencer", "Bishop", "Janbu", "Ordinary", "CorpsOfEng2",
        "Lowe-Karafiath"},
    "Analyses/Analysis/Kind": {"SLOPE/W"},
    "Materials/Material/SlopeModel": {
        "MohrCoulomb", "Bedrock", "SHANSEP", "SFnDepth", "MohrCoulombSpatial",
        "HoekBrown"},
    "Materials/Material/StressStrain/SlopeCohesionModel": {"Function"},
    "Materials/Material/StressStrain/IsHoekBrownDerivedCalc": {"true"},
    "Materials/Material/StressStrain/SlopeUseUnitWeightAboveWT": {"ConstantValue"},
    "Reinforcements/Reinforcement/Type": {"Nail", "Geosynthetic", "Pile"},
    "Reinforcements/Reinforcement/ForceDistribution": {"Concentrated"},
    "Reinforcements/Reinforcement/ShearOption": {"Perpendicular"},
    "Reinforcements/Reinforcement/CalculatedPulloutResistance": {"true"},
    "Reinforcements/Reinforcement/FofSDependent": {"true"},
    "WaterItems/WaterItem/Entry/ResultInputInfo/Option": {
        "PiezoSurface", "Ru", "3DFunction"},
    "StabilityItems/StabilityItem/Entry/TensionCrack/TensionOption": {"Surface"},
    "StabilityItems/StabilityItem/Entry/SlipSurface/Option": {
        "GridAndRadius", "FullySpecified"},
    "StabilityItems/StabilityItem/Entry/SlipSurface/DirectionOfSlip": {"RightToLeft"},
    "StabilityItems/StabilityItem/Entry/SlipSurface/Radius@UsePoints": {"true"},
    "StabilityItems/StabilityItem/Entry/Surcharges/Surcharge/Direction": {"Normal"},
    "StabilityItems/StabilityItem/Entry/PiezometricSurfaces/PiezometricSurface/CapSuction":
        {"true", "false"},
    "StabilityItems/StabilityItem/Entry/Control/IsPiezPhreatic": {"true"},
    "StabilityItems/StabilityItem/Entry/Control/IsRapidDrawdown": {"true"},
    "Functions/Func3Ds/Fn3D/OutputType": {"PressureHead"},
    "Functions/Func3Ds/Fn3D/Model": {"LinearInterpolation"},
}


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _root(path):
    zf = zipfile.ZipFile(path)
    name = next(n for n in zf.namelist() if "/" not in n and n.lower().endswith(".xml"))
    return ET.fromstring(zf.read(name))


def _paths(root):
    """Every tag path and tag@attr in a document, as run_tests.GSZ_SCHEMA_PATHS has
    them."""
    out = set()

    def walk(e, p=""):
        q = f"{p}/{e.tag}"
        out.add(q)
        for a in e.attrib:
            out.add(f"{q}@{a}")
        for c in e:
            walk(c, q)
    walk(root)
    return out


def _values(root):
    """``{VALUES key: {value, ...}}`` that a document gives the tags in VALUES."""
    got = {}
    for key in VALUES:
        path, _, attr = key.partition("@")
        for el in root.findall("./" + path):
            v = el.get(attr) if attr else (el.text or "").strip()
            if v:
                got.setdefault(key, set()).add(v)
    return got


# --------------------------------------------------------------------------------
# The cases: (name, input file, feature, change made in memory or None)
# --------------------------------------------------------------------------------

def _method(method, slices=None):
    def change(sd):
        sd["lem_method"] = method
        if slices is not None:
            sd["num_slices"] = slices
    change.what = f"LEM method {method}" + (f", {slices} slices" if slices else "")
    return change


def _phi_b(phi_b, s_cap=None):
    def change(sd):
        for m in sd["materials"]:
            if m.get("option") == "mc":
                m["phi_b"] = phi_b
                m["s_cap"] = s_cap
    change.what = f"phi_b = {phi_b:g}" + (f", s_cap = {s_cap:g}" if s_cap else "")
    return change


def _window(**limits):
    def change(sd):
        sd["search_window"] = dict(limits)
    change.what = "search window " + ", ".join(sorted(limits))
    return change


def _manual_reservoir(sd):
    """The reservoir as a distributed load (Water loads = manual), as an imported
    SEEP/W model carries it."""
    from xslope.water import derive_water_loads
    derived = derive_water_loads(sd)
    sd["dloads"] = derived["blocks"]
    sd["dload_dirs"] = ["normal"] * len(derived["blocks"])
    sd["water_loads"] = "manual"
_manual_reservoir.what = "reservoir as a manual distributed load"


def _vertical_loads(sd):
    sd["dload_dirs"] = ["vertical"] * len(sd.get("dloads") or [])
_vertical_loads.what = "distributed loads acting vertically"


def _anchor_law(sd):
    """The anchors' pullout from the effective overburden (Adhesion, Delta)."""
    from xslope.fileio import attach_reinforce_pullout
    for r in sd["reinforcement_lines"]:
        r["adhesion"], r["delta"] = 100.0, 20.0
    attach_reinforce_pullout(sd)
_anchor_law.what = "anchors on the interface pullout law"


_V = "docs/verification/files"
CASES = [
    # name                file                                  feature
    ("gs2_33", f"{_V}/geostudio/gs2_33.xlsx",
     "tension crack 15 deep, 3.75 of water; non-circular surface", None),
    ("vp002", f"{_V}/rocscience/vp002.xlsx", "tension crack full of water", None),
    ("vp039a", f"{_V}/rocscience/vp039a.xlsx", "tension crack full of water", None),
    ("vp049", f"{_V}/rocscience/vp049.xlsx",
     "pile (H perpendicular), tiebacks, non-circular surface", None),
    ("rs2_68a", f"{_V}/rocscience/rs2_68a.xlsx", "ru; non-circular surface", None),
    ("vp018", f"{_V}/rocscience/vp018.xlsx", "ru", None),
    ("hammah_hb1", f"{_V}/rocscience/hammah_hb1.xlsx", "Hoek-Brown", None),
    ("xslope_rock_slope", "docs/tutorials/files/xslope_rock_slope.xlsx", "Hoek-Brown",
     None),
    ("gs2_46", f"{_V}/geostudio/gs2_46.xlsx",
     "seepage field, reservoir from automatic water loads", None),
    ("vp102b", f"{_V}/rocscience/vp102b.xlsx",
     "seepage field, reservoir over the slip surface from automatic water loads", None),
    ("vp102b manual", f"{_V}/rocscience/vp102b.xlsx",
     "seepage field, reservoir over the slip surface", _manual_reservoir),
    ("gs2_46 phi_b", f"{_V}/geostudio/gs2_46.xlsx", "seepage field", _phi_b(15.0)),
    ("xslope_dam phi_b", "docs/inputs/slope/xslope_dam.xlsx", "piezometric line",
     _phi_b(15.0, 400.0)),
    ("xslope_nail_axial", "docs/inputs/slope/xslope_nail_axial.xlsx",
     "nails, line loads, non-circular surface", None),
    ("fhwa_e1", f"{_V}/published/fhwa_e1.xlsx",
     "geosynthetics along the slip surface on the interface law; surcharges", None),
    ("vp058", f"{_V}/rocscience/vp058.xlsx", "anchors with a bond length", None),
    ("vp058 law", f"{_V}/rocscience/vp058.xlsx", "anchors", _anchor_law),
    ("vp047", f"{_V}/rocscience/vp047.xlsx", "passive nails, line load", None),
    ("gs2_18", f"{_V}/geostudio/gs2_18.xlsx", "cp; geosynthetic", None),
    ("xslope_reliability", "docs/inputs/slope/xslope_reliability.xlsx",
     "normal distributed load on a slope; standard deviations", None),
    ("xslope_reliability vertical", "docs/inputs/slope/xslope_reliability.xlsx",
     "distributed load", _vertical_loads),
    ("w1_build", "docs/tutorials/files/w1_build_from_image_after.xlsx",
     "LEM method Spencer", None),
    ("xslope_dam", "docs/inputs/slope/xslope_dam.xlsx",
     "gamma_sat, piezometric line, automatic reservoir", None),
    ("xslope_rapid", "docs/inputs/slope/xslope_rapid.xlsx", "rapid drawdown lines", None),
    ("xslope_reinf", "docs/inputs/slope/xslope_reinf.xlsx",
     "reinforcement, automatic reservoir", None),
    ("gs2_40", f"{_V}/geostudio/gs2_40.xlsx", "elastic (Bedrock)", None),
    ("dwb_t10_4_dry", f"{_V}/published/dwb_t10_4_dry.xlsx", "seismic coefficient", None),
    ("xslope_simple1", "docs/inputs/slope/xslope_simple1.xlsx", "single circle", None),
    ("xslope_simple1 window", "docs/inputs/slope/xslope_simple1.xlsx", "circle",
     _window(entry_x_min=35.0, entry_x_max=55.0, exit_x_min=0.0, exit_x_max=5.0,
             max_tangent_depth=-5.0, min_slip_depth=1.0)),
    ("xslope_simple1 box", "docs/inputs/slope/xslope_simple1.xlsx", "circle",
     _window(center_box_x_min=0.0, center_box_x_max=20.0, center_box_y_min=30.0,
             center_box_y_max=50.0, max_tangent_depth=-5.0)),
] + [(f"xslope_dam {m}", "docs/inputs/slope/xslope_dam.xlsx", "piezometric line",
      _method(m, 25 if m == "bishop" else None))
     for m in ("mprice", "spencer", "bishop", "janbu", "oms", "corps", "lowe")]


def _solve(sd, method, n):
    from xslope.search import run_lem_analysis
    surface = "circular" if sd.get("circular") else "noncircular"
    bundle = _quiet(run_lem_analysis, sd, method, analysis="single_surface",
                    surface=surface, num_slices=n, announce=False)
    res = bundle.get("results")
    return None if res is None else float(res["FS"])


def _model_method(sd):
    m = sd.get("lem_method")
    return m if m and m != "all" else "mprice"


def round_trip(name, path, change, td):
    """``(row, failures)`` for one case. The row holds the two factors of safety."""
    from xslope.fileio import load_slope_data
    from xslope.geostudio import export_gsz, read_gsz, gsz_to_slope_data
    sd = _quiet(load_slope_data, os.path.join(_REPO, path))
    if change is not None:
        change(sd)
    method, n = _model_method(sd), int(sd.get("num_slices") or 40)
    fs0 = _solve(sd, method, n)
    out = os.path.join(td, name.replace(" ", "_") + ".gsz")
    cav = _quiet(export_gsz, sd, out, analysis_name=name)
    back, _bcav = _quiet(gsz_to_slope_data, _quiet(read_gsz, out), None,
                         critical_surface=False)
    fails = []
    if (back.get("lem_method") or "mprice") != method:
        fails.append(f"{name}: the method {method} came back as {back.get('lem_method')}")
    if int(back.get("num_slices") or 0) != n:
        fails.append(f"{name}: {n} slices came back as {back.get('num_slices')}")
    # The model's own surface: the reader brings no surface back from an unsolved
    # file, so the copy is solved on the one the model carries.
    copy = dict(back)
    for k in ("circles", "circular", "non_circ"):
        copy[k] = sd.get(k)
    fs1 = _solve(copy, back.get("lem_method") or "mprice",
                 int(back.get("num_slices") or 40))
    if fs0 is None or fs1 is None:
        fails.append(f"{name}: no factor of safety ({fs0} before, {fs1} after)")
    elif abs(fs1 - fs0) > TOL * abs(fs0):
        fails.append(f"{name}: FS {fs0:.5f} before export, {fs1:.5f} after re-import "
                     f"({100 * (fs1 - fs0) / fs0:+.3f}%)")
    fails += _check_xml(name, sd, back, _root(out))
    return (name, method, n, fs0, fs1, len(cav)), fails


def _check_xml(name, sd, back, root):
    """What the reader does not bring back, read in the file itself."""
    fails = []
    entry = root.find("./StabilityItems/StabilityItem/Entry")
    pts = {int(d.get("Number")): (float(d.get("X")), float(d.get("Y")))
           for d in entry.findall("./DataPoints/DataPoint")}
    slip = entry.find("SlipSurface")
    if slip is None:
        return [f"{name}: no <SlipSurface> was written"]
    window = sd.get("search_window") or {}
    if not sd.get("circular") and sd.get("non_circ"):
        ids = [int(d.text) for d in slip.findall(
            "./FullySpecifiedSlips/FullySpecifiedSlip/DataPoints/DataPoint")]
        got = [pts[i] for i in ids]
        want = [(float(p["X"]), float(p["Y"])) for p in sd["non_circ"]]
        # Each end is carried past the ground; the points between are the model's.
        inner = got[1:-1] if len(got) == len(want) + 2 else got
        if slip.findtext("Option") != "FullySpecified" or len(inner) != len(want) or any(
                math.hypot(a[0] - b[0], a[1] - b[1]) > 1e-8 for a, b in zip(inner, want)):
            fails.append(f"{name}: the non-circular surface was not written as the fully "
                         f"specified slip surface through its points")
    elif sd.get("circular") and not window and sd.get("circles"):
        c = sd["circles"][0]
        grid, rad = slip.find("Grid"), slip.find("Radius")
        try:
            center = {pts[int(grid.get(k))] for k in ("PointUL", "PointLL", "PointLR")}
            rpt = {pts[int(rad.get(k))] for k in ("PointUL", "PointUR", "PointLL",
                                                  "PointLR")}
        except (TypeError, KeyError, AttributeError):
            center = rpt = set()
        ok = (slip.findtext("Option") == "GridAndRadius" and len(center) == 1
              and len(rpt) == 1)
        if ok:
            (xo, yo), (xr, yr) = next(iter(center)), next(iter(rpt))
            ok = (abs(xo - c["Xo"]) < 1e-8 and abs(yo - c["Yo"]) < 1e-8
                  and abs(math.hypot(xr - xo, yr - yo) - c["R"]) < 1e-8)
        if not ok:
            fails.append(f"{name}: the circle was not written as a single slip surface "
                         f"(one center, one radius point)")
    if window:
        got = back.get("search_window") or {}
        for k, v in window.items():
            if k.startswith("center_box") and "entry_x_min" in window:
                continue                  # an entry and exit search has no grid
            if got.get(k) is None or abs(float(got[k]) - float(v)) > 1e-8:
                fails.append(f"{name}: the search window's {k} = {v:g} came back as "
                             f"{got.get(k)}")
    for p in root.findall("./Reinforcements/Reinforcement"):
        if p.findtext("Type") != "Pile" and p.findtext("ForceDistribution") != "Concentrated":
            fails.append(f"{name}: reinforcement {p.findtext('Name')!r} was written "
                         f"without the Concentrated force distribution")
    return fails


def check_vocabulary(roots):
    """Every tag path and every kind-naming value the export wrote is GeoStudio's."""
    fails = []
    try:
        import run_tests
        schema = run_tests.GSZ_SCHEMA_PATHS
    except Exception as exc:                                  # noqa: BLE001
        return [f"run_tests.GSZ_SCHEMA_PATHS could not be read: {exc!r}"]
    for name, root in roots:
        unknown = sorted(_paths(root) - schema)
        if unknown:
            fails.append(f"{name}: tag path(s) GeoStudio's files do not use: "
                         + ", ".join(unknown[:4]))
        for key, vals in _values(root).items():
            odd = sorted(vals - VALUES[key])
            if odd:
                fails.append(f"{name}: {key} = {', '.join(odd)}, a value GeoStudio's "
                             f"files do not use")
    return fails


def check_vendor_values():
    """VALUES and the schema's new paths, read again from SLOPE/W's own files."""
    files = []
    for folder in (GSZ_VENDOR_CORPUS,):
        if os.path.isdir(folder):
            files += [os.path.join(folder, f) for f in sorted(os.listdir(folder))
                      if f.lower().endswith(".gsz")]
    blobs = []
    for zname in ("2025.2 SLOPEW Examples.zip",
                  "2025.2 Slope Stability Verification Examples.zip"):
        z = os.path.join(GSZ_DOWNLOADS, zname)
        if os.path.isfile(z):
            zf = zipfile.ZipFile(z)
            blobs += [zf.read(n) for n in zf.namelist() if n.lower().endswith(".gsz")]
    if not files and not blobs:
        print("gsz round trip: SLOPE/W's own files are not here; their values were "
              "not re-read.")
        return []
    seen = {}
    for src in files + [io.BytesIO(b) for b in blobs]:
        try:
            root = _root(src)
        except Exception:                                     # noqa: BLE001
            continue
        for k, v in _values(root).items():
            seen.setdefault(k, set()).update(v)
    fails = []
    for key, want in VALUES.items():
        extra = sorted(want - seen.get(key, set()))
        if extra:
            fails.append(f"VALUES[{key!r}] holds {', '.join(extra)}, which SLOPE/W's own "
                         f"files here do not use")
    return fails


def run(verbose=True):
    """Every case; returns a list of failure strings (empty = pass)."""
    failures, rows, roots = [], [], []
    with tempfile.TemporaryDirectory() as td:
        for name, path, feature, change in CASES:
            try:
                row, fails = round_trip(name, path, change, td)
                roots.append((name, _root(os.path.join(td, name.replace(" ", "_")
                                                       + ".gsz"))))
            except Exception as exc:                          # noqa: BLE001
                import traceback
                traceback.print_exc()
                row, fails = (name, "-", 0, None, None, 0), [f"{name} raised: {exc!r}"]
            rows.append((row, feature + (f"; {change.what}" if change else "")))
            failures += fails
    failures += check_vocabulary(roots)
    failures += check_vendor_values()
    if verbose:
        print(f"  {'case':30s} {'method':8s} {'n':>3s} {'FS model':>10s} "
              f"{'FS copy':>10s}  feature")
        for (name, method, n, fs0, fs1, _nc), feature in rows:
            f0 = "-" if fs0 is None else f"{fs0:.5f}"
            f1 = "-" if fs1 is None else f"{fs1:.5f}"
            print(f"  {name:30s} {method:8s} {n:3d} {f0:>10s} {f1:>10s}  {feature}")
    return failures


def main():
    print("gsz round trip:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll gsz round-trip checks passed.")


if __name__ == "__main__":
    main()
