"""Standing checks on the Slide2 and RS2 import fixes of the 2026-12 import audit, batches A and B.

Each check holds one fix, on a file built here and, where Rocscience's own file shows
it, on that file too:

  Slide2
   1. THE WATER TABLE'S TYPE. Slide2's default Hu reads pore pressure straight down to
      the water table; the line was written phreatic (cos^2). It is now plain unless
      every material on it uses Hu Auto. Hand Calculation 2's Bishop wet/dry ratio on
      its own circle comes within 0.5% of Slide2's 1.554 / 2.113.
   2. A SHEAR/NORMAL FUNCTION (type 5) imported as an unbreakable 'elastic' material.
      It is now a power curve fitted to the function's points.
   3. AN EMPTY KEY ('aniso_guid:  gw_mode: 0') swallowed the next key.
   4. RU is Slide2's 'withru' value, which int() turned into 0.
   5. THE SEISMIC SIGN for the finite element analysis: a right-to-left slope's k is
      negative.
   6. CRACK WATER 'use water table' (type intersect) imported dry.
   7-10. MATERIAL NAMES, the unit weight below the water table (gamma_sat), phi_b
      (gw_phi_b) and the number of slices, all dropped.
   11. NOTES for what cannot come across (weak layers, B-bar, rapid drawdown, Newmark,
      Sarma, probabilistic, sensitivity and spatial-variability settings), and Sarma
      in the methods note.
   12. THE LAYER-TOP NOTE (fileio.cp_from_layer_top) pointed the wrong way: XSLOPE's
      strength is the higher one where the top is lower.
  Slide2, batch B (features the file holds that XSLOPE can represent)
   B1. SUPPORTS: a grouted tieback's envelope is Slide2's force diagram point for
       point; geosynthetics, end anchored supports and RSPile piles (Tutorials 06, 37).
   B2. DISTRIBUTED LOADS, normal and vertical (Tutorials 02 and 12).
   B3. RAPID DRAWDOWN by Duncan, Wright and Wong: line 2 and d = 64.1, psi = 24.4 from
       c_R = 60, phi_R = 23 on phi' = 45 (Tutorial 17).
   B4-B5. HOEK-BROWN as option hb, reproducing Slide2's mb, s, a (Tutorial 40), and
       SHANSEP as option ratio (Tutorial 31).
   B6. THE LEM METHOD from Slide2's methods, and the SEARCH WINDOW from its slope
       limits and grid.
   B7. A WEAK LAYER as a thin zone of its material (Tutorial 35).
   B8. NORMAL RANDOM VARIABLES as the sigma columns (Tutorial 08).
   B9-B11. MODEL NAMES in the scenario list, material COLORS, and a TRANSIENT water
       table (Tutorials 17 and 19).
   B12. All of it through the .xlsx writer and the loader.
  RS2
   13. THE PIEZOMETRIC LINE'S TYPE, from material-property token 67, against RS2's own
       solved nodal pore pressures.
   14. A MODEL IN MPa: stresses, moduli and unit weights x 1000.
   15. PONDED WATER GIVEN AS A TOTAL HEAD, priced gamma_w (H - y), against RS2's own
       solved tractions; the file's own unit weight of water.
   16. LINE LOADS, counted wrong and dropped; imported where the solved force deck
       confirms their direction.
   17-19. THE SEISMIC COEFFICIENT, K0 = 1 and the Tension SRF setting.
   20. THE STAGE the import takes (the last), with an excavated region left out.
   21. COUNTS of joint networks and bolts, from each block's own header.
   22. THE NOTES: residual tension only when Tr < T, the zone a joint model collapses to,
       Hoek-Brown and the power curve not called missing, joints and supports said to
       map, dilation, staged loads, axisymmetric models, and no "will not re-load".
  RS2, batch B (features the file holds that XSLOPE can represent)
   B13. SSR SEARCH AND EXCLUSION AREAS as SSR zones. RS2 holds the elements it may not
       weaken elastic; the import holds exactly RS2's own elements (#005, #064_02, joint
       #017).
   B14. JOINTS: boundaries and networks onto the joints sheet with their properties, a
       region of no material inside a closed joint left out, segments on the outline
       dropped, MPa converted.
   B15. SUPPORTS: a geotextile liner and its interface joints, a fully bonded bolt
       (RS2-24's #024_01, #060-slope7), and the Side BC from RS2's restraints.
   B16. All of it through the .xlsx writer and the loader.
   B17. STRENGTHS: generalized Hoek-Brown as hb (GSI, mi, D from mb, s, a), the power
       curve as pow, Drucker-Prager as its plane-strain Mohr-Coulomb (RS2-31's #031,
       RS2-30's #040, #056's Drucker-Prager case against its Mohr-Coulomb twin).
   B18. A PORE-PRESSURE GRID as the field RS2 solved from it, on RS2's own mesh, written
       beside the input file (#009 against the hand-built RS2-9 field).
   B19. A PONDED LOAD across its piezometric line, RS2'S COLORS (Tutorial 29's equal
       its Slide2 model's), and RS2's SRF settings left out of the SSRM bracket.

Rocscience's files are their copyrighted material and are not in this repository. The
checks that read them look for the local copy under ``ROC_DOWNLOADS`` and skip cleanly
when it is absent; every item also has a check on a file built here.
"""
import contextlib
import io
import math
import os
import re
import sys
import tempfile
import zipfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

#: Local copy of Rocscience's downloads (git-ignored, not redistributable).
ROC_DOWNLOADS = os.path.expanduser("~/python_projects/vendor_files/rocscience_downloads")
_WORK = os.path.join(ROC_DOWNLOADS, "work")
_TUT = os.path.join(_WORK, "Slide2-Deprecated-Tutorials-v9027",
                    "Slide2 Deprecated Tutorials - v9027", "Model Files")
_RS2 = os.path.join(_WORK, "RS2_Slope Stability Verification RS2 and Slide2 Import")
_GW_ZIP = os.path.join(ROC_DOWNLOADS, "RS2_Groundwater-Analysis-Verification.zip")


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _has(caveats, *words):
    return any(all(w in c for w in words) for c in caveats)


def _close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


# --------------------------------------------------------------------------------------
# Vendor files (skip when absent)
# --------------------------------------------------------------------------------------

def _tutorial(name):
    p = os.path.join(_TUT, name)
    return p if os.path.isfile(p) else None


def _hand_calc(n, title):
    p = os.path.join(_WORK, f"Hand-Calculation-{n}", f"Hand Calculation {n}",
                     f"Hand Calculation {n} - {title}.slim")
    return p if os.path.isfile(p) else None


def _rs2(folder, name):
    p = os.path.join(_RS2, folder, name)
    return p if os.path.isfile(p) else None


def _native(name):
    return _rs2("Slope Stability Verification", name)


def _imported(name):
    return _rs2("Slope Stability Verification (Slide2 Import)", name)


def _joint(name):
    return _rs2("Joint Analysis Verification", name)


def _groundwater(td, name):
    """One RS2 groundwater verification model, written to ``td``, or None."""
    if not os.path.isfile(_GW_ZIP):
        return None
    with zipfile.ZipFile(_GW_ZIP) as zf:
        member = next((m for m in zf.namelist() if os.path.basename(m) == name), None)
        if member is None:
            return None
        out = os.path.join(td, name)
        with open(out, "wb") as fh:
            fh.write(zf.read(member))
    return out


def _slide2(path, scenario=0):
    from xslope.slide2 import read_slide2, slide2_to_slope_data
    return _quiet(slide2_to_slope_data, read_slide2(path), scenario)


def _fez(path):
    from xslope.rs2 import read_fez, fez_to_slope_data
    d = read_fez(path)
    return d, _quiet(fez_to_slope_data, d)


# --------------------------------------------------------------------------------------
# A Slide2 model built here
# --------------------------------------------------------------------------------------

_SLI = """model description:
  version: 9.027
  methods: {methods}
  units: metric
  seismic: {seismic}
  seismicv: 0
  water: hu
  direction: {direction}
  gammaw: 9.81
  nummaterials: 2
  transient: no
  design_selection: 0

material types:
  soil1 = {soil1}
  soil2 = {soil2}

strength functions:
  1  type: 5  num: 4  name: Shale Curve
    n: 0 s: 0
    n: 100 s: 60
    n: 200 s: 98.5
    n: 400 s: 161.7

material properties:
{names}
vertices:
  1 x: 0  y: 0
  2 x: 40  y: 0
  3 x: 40  y: 6
  4 x: 0  y: 6
  5 x: 40  y: 18
  6 x: 20  y: 18
  7 x: 0  y: 9
  8 x: 40  y: 15
  9 x: 30  y: 18
  10 x: 30  y: 13.7

cells:
  1  vertices: [1,2,3] material: soil2
  2  vertices: [1,3,4] material: soil2
  3  vertices: [4,3,5] material: soil1
  4  vertices: [4,5,6] material: soil1

water table:
  from_boreholes: 0  vertices: [7,8]

exterior:
  1  vertices: [1,2,5,6,4]

centers:
  1 x: 12 y: 30 r: 26 unique_id: {{AAAAAAAA-0000-0000-0000-000000000001}}

circular analysis:
  slices: {slices}

tension crack:
{crack}
tension crack properties:
  type: {crack_type}  angle_flag: 0  angle_value: 10
"""

_MC1 = "type: 0 water: 1 wtable: 1 c: 5 phi: 30 uw: 19 hutype: {hu1} withru: 0"
_MC2 = "type: 0 water: {water2} wtable: 1 c: 25 phi: 32 uw: 20 hutype: {hu2} withru: 0"


def _write_slim(td, stem, **kw):
    """A .slim built from ``_SLI``; keyword arguments replace its parts."""
    parts = dict(methods="2", seismic="0", direction="right to left",
                 soil1=_MC1.format(hu1=0), soil2=_MC2.format(water2=1, hu2=0),
                 names="", slices="25", crack="", crack_type="dry")
    parts.update(kw)
    path = os.path.join(td, stem + ".slim")
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(stem + ".sli", _SLI.format(**parts))
    return path


# --------------------------------------------------------------------------------------
# Slide2 checks
# --------------------------------------------------------------------------------------

def check_s2_water_type():
    """1. A water table is Type piezo unless every material on it uses Hu Auto."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        sd, cav = _slide2(_write_slim(td, "plain"))
        if sd["piezo_phreatic"]:
            fails.append("Slide2's default Hu imported as a phreatic (cos^2) line")
        sd, cav = _slide2(_write_slim(td, "auto", soil1=_MC1.format(hu1=1),
                                      soil2=_MC2.format(water2=1, hu2=1)))
        if not sd["piezo_phreatic"]:
            fails.append("Hu Auto on every material did not import as phreatic")
        sd, cav = _slide2(_write_slim(td, "mixed", soil1=_MC1.format(hu1=1)))
        if sd["piezo_phreatic"] or not _has(cav, "soil1", "Hu Auto", "Type piezo"):
            fails.append("a line whose materials disagree on Hu was not imported plain "
                         "with a note naming the Hu Auto material")
        sd, cav = _slide2(_write_slim(td, "custom", soil2=_MC2.format(water2=0.5, hu2=0)))
        if not _has(cav, "soil2", "Hu = 0.5", "higher"):
            fails.append("a custom Hu of 0.5 was not reported")

    hc1 = _hand_calc(1, "Simple Homogeneous Dry Slope")
    hc2 = _hand_calc(2, "Simple Homogeneous Wet Slope")
    if hc1 and hc2:
        from xslope.slice import generate_slices
        from xslope.solve import bishop
        fs = []
        for path in (hc1, hc2):
            sd, _ = _slide2(path)
            ok, res = _quiet(generate_slices, sd, circle=sd["circles"][0],
                             num_slices=sd["num_slices"], debug=False)
            okb, rb = _quiet(bishop, res[0])
            fs.append(rb["FS"])
            if path is hc2 and sd["piezo_phreatic"]:
                fails.append("Hand Calculation 2's water table imported as phreatic")
        ratio, slide2 = fs[1] / fs[0], 1.554 / 2.113
        if abs(ratio / slide2 - 1.0) > 0.005:
            fails.append(f"Hand Calculation 2 Bishop wet/dry {ratio:.4f}, Slide2's "
                         f"{slide2:.4f}: more than 0.5% apart")
    return fails


def check_s2_shear_normal():
    """2. Type 5 is a Shear/Normal function, fitted with the power curve."""
    from xslope.slide2 import _fit_power_curve
    fails = []
    with tempfile.TemporaryDirectory() as td:
        soil2 = "type: 5 water: 1 wtable: 1 uw: 20 hutype: 0 withru: 0 name: Shale Curve"
        sd, cav = _slide2(_write_slim(td, "sn", soil2=soil2))
    m = sd["materials"][1]
    if m["option"] != "pow":
        fails.append(f"a Shear/Normal material imported as {m['option']!r}, not pow")
    else:
        pts = [(0, 0), (100, 60), (200, 98.5), (400, 161.7)]
        worst = max(abs(m["pow_a"] * (s + (m.get("pow_d") or 0.0)) ** m["pow_b"]
                        + m["pow_c"] - t) for s, t in pts)
        if worst > 3.0:
            fails.append(f"the fitted power curve misses the function by {worst:.3g}")
    if not _has(cav, "soil2", "Shear/Normal function", "Shale Curve", "power curve"):
        fails.append("the power-curve fit was not reported")
    if any("Infinite Strength" in c or "elastic" in c for c in cav):
        fails.append("a note still calls type 5 Infinite Strength or elastic")
    if _fit_power_curve([(0.0, 0.0)]) is not None:
        fails.append("a one-point function was fitted")

    t39 = _tutorial("Tutorial 39 COV.slmd")
    if t39:
        sd, cav = _slide2(t39)
        shale = next((m for m in sd["materials"] if m["name"] == "Shale"), None)
        if shale is None or shale["option"] != "pow" or not shale["pow_a"]:
            fails.append("Tutorial 39's Shale did not import as a fitted power curve")
    return fails


def check_s2_kv_empty():
    """3. A key with no value reads as '' and leaves the next key its own value."""
    from xslope.slide2 import _kv
    got = _kv("c: 5 aniso_guid:  gw_mode: 0 mat_tensile: 2 wtable: 0,")
    want = {"c": "5", "aniso_guid": "", "gw_mode": "0", "mat_tensile": "2", "wtable": "0"}
    return [] if got == want else [f"_kv read {got}, expected {want}"]


def check_s2_ru():
    """4. withru holds the ratio itself."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        soil1 = "type: 0 water: 1 wtable: 0 c: 5 phi: 30 uw: 19 hutype: 0 withru: 0.4"
        sd, cav = _slide2(_write_slim(td, "ru", soil1=soil1))
    m = sd["materials"][0]
    if m["u"] != "ru" or not _close(m["ru"], 0.4):
        fails.append(f"withru: 0.4 imported as u={m['u']!r}, ru={m['ru']}")
    t12 = _tutorial("Tutorial 12 Excess Pore Pressure.slmd")
    if t12:
        sd, cav = _slide2(t12, 3)
        emb = [m for m in sd["materials"] if m["u"] == "ru"]
        if len(emb) != 1 or not _close(emb[0]["ru"], 0.4):
            fails.append("Tutorial 12's 'Embankment Pressure' material did not import "
                         "with ru = 0.4")
    return fails


def check_s2_seismic_sign():
    """5. k is negative for a right-to-left slope, positive for left-to-right."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        for direction, want in (("right to left", -0.15), ("left to right", 0.15)):
            sd, cav = _slide2(_write_slim(td, direction.replace(" ", "_"),
                                          seismic="0.15", direction=direction))
            if not _close(sd["k_seismic"], want):
                fails.append(f"{direction}: k = {sd['k_seismic']}, expected {want}")
    t28 = _tutorial("Tutorial 28 Seismic.slmd")
    if t28:
        sd, _ = _slide2(t28, 2)
        g = list(sd["ground_surface"].coords)
        if not (_close(sd["k_seismic"], -0.15) and g[0][1] < g[-1][1]):
            fails.append("Tutorial 28 (Seismic = 0.15, a slope facing -x) did not import "
                         "k = -0.15")
    return fails


def check_s2_crack_water():
    """6. 'Use Water Table' fills the crack to the water table."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        # Crack at x = 30 from the crest (y = 18) down to y = 13.7; the water table runs
        # (0, 9) to (40, 15), so it stands at 13.5 there: below the crack's base, dry.
        crack = "  1 vertices: [9,10]"
        sd, cav = _slide2(_write_slim(td, "dryx", crack=crack, crack_type="intersect"))
        if not _close(sd["tcrack_depth"], 4.3) or sd["tcrack_water"] != 0.0:
            fails.append(f"crack below the water table's level: depth "
                         f"{sd['tcrack_depth']}, water {sd['tcrack_water']}, expected "
                         f"4.3 and 0")
    with tempfile.TemporaryDirectory() as td:
        sli = _SLI.replace("8 x: 40  y: 15", "8 x: 40  y: 17")       # 15.0 at x = 30
        path = os.path.join(td, "wet.slim")
        parts = dict(methods="2", seismic="0", direction="right to left",
                     soil1=_MC1.format(hu1=0), soil2=_MC2.format(water2=1, hu2=0),
                     names="", slices="25", crack="  1 vertices: [9,10]",
                     crack_type="intersect")
        with zipfile.ZipFile(path, "w") as zf:
            zf.writestr("wet.sli", sli.format(**parts))
        sd, cav = _slide2(path)
        if not _close(sd["tcrack_water"], 15.0 - 13.7, 1e-6):
            fails.append(f"crack water {sd['tcrack_water']}, expected 1.3 (the water "
                         f"table at 15.0 over the crack base at 13.7)")
        if not _has(cav, "fills it to the water table"):
            fails.append("the crack water was not reported")
    t16 = _tutorial("Tutorial 16 Tension Crack.slmd")
    if t16:
        sd, _ = _slide2(t16, 1)
        if not (sd["tcrack_water"] > 0 and abs(sd["tcrack_water"] - 2.8) < 0.01):
            fails.append(f"Tutorial 16's crack water imported as {sd['tcrack_water']}, "
                         f"expected 2.8")
    return fails


def check_s2_materials():
    """7-10. Names, gamma_sat, phi_b and the number of slices."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        soil1 = ("type: 0 water: 1 wtable: 1 c: 5 phi: 30 uw: 19 uwbwt: 21 hutype: 0 "
                 "withru: 0 gw_phi_b: 15 gw_aev: 0")
        names = ("  Upper clay    red: 1  green: 2  blue: 3  has_hatch: 0\n"
                 "  Lower clay    red: 4  green: 5  blue: 6  has_hatch: 0\n"
                 "  Support 1    red: 0  green: 0  blue: 255\n")
        sd, cav = _slide2(_write_slim(td, "mats", soil1=soil1, names=names, slices="7"))
    m0, m1 = sd["materials"]
    if (m0["name"], m1["name"]) != ("Upper clay", "Lower clay"):
        fails.append(f"names {m0['name']!r}, {m1['name']!r}, expected Slide2's")
    if m0.get("gamma_sat") != 21.0 or m1.get("gamma_sat") is not None:
        fails.append(f"gamma_sat {m0.get('gamma_sat')}, {m1.get('gamma_sat')}, "
                     f"expected 21 and blank")
    if m0.get("phi_b") != 15.0 or not _has(cav, "Upper clay", "phi_b = 15", "s_cap"):
        fails.append(f"phi_b {m0.get('phi_b')} (or its note), expected 15")
    if sd.get("num_slices") != 7:
        fails.append(f"num_slices {sd.get('num_slices')}, expected 7")

    t11 = _tutorial("Tutorial 11 Overall Slope Reliability.slmd")
    if t11:
        sd, _ = _slide2(t11)
        if not all(m.get("gamma_sat") and m["gamma_sat"] > m["gamma"]
                   for m in sd["materials"]):
            fails.append("Tutorial 11's unit weights below the water table did not "
                         "import as gamma_sat")
    t07 = _tutorial("Tutorial 07 Finite Element Groundwater Seepage.slmd")
    if t07:
        sd, _ = _slide2(t07)
        if [m.get("phi_b") for m in sd["materials"]] != [15.0]:
            fails.append("Tutorial 07's phi_b did not import as 15")
    hc2 = _hand_calc(2, "Simple Homogeneous Wet Slope")
    if hc2 and _slide2(hc2)[0].get("num_slices") != 7:
        fails.append("Hand Calculation 2's 7 slices did not import")
    return fails


def check_s2_notes():
    """11. What cannot come across is named, with its likely effect."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        for code, want in (("648", ("Spencer", "Sarma", "no Sarma method")),
                           ("512", ("only Sarma", "no Sarma method"))):
            _, cav = _slide2(_write_slim(td, "m" + code, methods=code))
            if not _has(cav, *want):
                fails.append(f"methods {code}: Sarma not named in the methods note")
    cases = [
        ("Tutorial 35 Weak Layer 1.slmd", 1, ("weak layer", "APPROXIMATELY", "thick")),
        ("Tutorial 12 Excess Pore Pressure.slmd", 1, ("B-bar", "higher")),
        ("Tutorial 17 Rapid Drawdown.slmd", 1, ("rapid drawdown", "Duncan, Wright and "
                                                "Wong", "piezo line 2",
                                                "Rapid drawdown ticked")),
        ("Tutorial 13 Rapid Drawdown.slmd", 1, ("rapid drawdown", "B-bar", "full-pool",
                                                "higher")),
        ("Tutorial 28 Seismic.slmd", 4, ("Newmark", "not imported")),
        ("Tutorial 26 Sarma Non-Vertical Slices.slmd", 2, ("non-vertical slices",)),
        ("Tutorial 08 Probabilistic Analysis.slmd", 0, ("probabilistic", "NOT imported")),
        ("Tutorial 09 Sensitivity Analysis.slmd", 0, ("sensitivity", "NOT imported")),
        ("Tutorial 33 Spatial Variability.slmd", 0, ("spatially variable",)),
        ("Tutorial 06 Support.slmd", 2, ("grouted tieback", "reinforce sheet", "Lp2")),
    ]
    for name, scen, words in cases:
        path = _tutorial(name)
        if path is None:
            continue
        _, cav = _slide2(path, scen)
        if not _has(cav, *words):
            fails.append(f"{name} #{scen}: no note with {words}")
        if any("will not re-load" in c or "no xslope equivalent" in c
               or "does not map" in c for c in cav):
            fails.append(f"{name} #{scen}: an old wrong note is back")
    return fails


def check_cp_layer_top_note():
    """12. A sloping layer top makes XSLOPE's cp strength the higher one."""
    from shapely.geometry import Polygon
    from xslope.fileio import cp_from_layer_top
    mat = {"name": "clay", "c": 20.0, "cp": 2.0}
    polys = [{"polygon": Polygon([(0, 0), (40, 0), (40, 18), (20, 18), (0, 6)]),
              "mat_id": 0}]
    notes = cp_from_layer_top(mat, polys, 0, "Slide2", "test model")
    if mat["r_elev"] != 18 or not _has(notes, "higher than Slide2's", "unsafe side",
                                        "by up to 24"):
        return [f"the sloping-top note reads {notes}"]
    return []


# --------------------------------------------------------------------------------------
# Batch B: a Slide2 model built here with supports, loads, a rapid drawdown, a weak
# layer, search limits, random variables and colors
# --------------------------------------------------------------------------------------

_SLI_B = """model description:
  version: 9.027
  methods: {methods}
  units: metric
  seismic: 0
  seismicv: 0
  water: hu
  direction: right to left
  gammaw: 9.81
  mode: {mode}
  circularsearch: {csearch}
  advanced_options: yes
  advanced_options_type: {adv}
  advanced_options_rdd_method: {rdd}
  rdd_interpolation_method: 1
  transient: no
  design_selection: 0

material types:
  soil1 = type: 0 water: 1 wtable: 1 c: 5 phi: 30 uw: 19 hutype: 0 withru: 0 rd_undrained: 0
  soil2 = type: 0 water: 1 wtable: 1 c: 0 phi: 45 uw: 20 hutype: 0 withru: 0 rd_undrained: 1 rd_type: 0 rd_cr: 60 rd_phir: 23
  soil3 = type: 0 water: 1 wtable: 1 c: 0 phi: 12 uw: 18 hutype: 0 withru: 0
{extra_mats}
anchor types:
  anchor1 = type: 2 fa: 0 sp: 2 cap: 100 pc: {pc} bst: 0 bs: 15 bt: 1 bl: 50 shear_cap_flag: 0 comp_cap_flag: 0 fo_flag: 1 fo_ang: 30
  anchor2 = type: 4 fa: 1 ts: 40 fo_flag: 1 anch: 2 po_type: 1 po_adh: 2 po_fric: 30 cov_perc: 80 ss_mod: 1 conn_strength_depth_dep: 0 conn_strength: 30 gg_ue: 1
  anchor3 = type: 1 fa: 0 sp: 1.5 cap: 50 fo_flag: 1 fo_ang: 30 ea_common_type: empty
  anchor4 = type: 7 fa: 0 sp: 3 cap: 100 resistance_type: 2 rspile_filename: C:\\Data Files\\pile model.rspile2
  anchor5 = type: 3 fa: 0 sp: 1 cap: 10

pullout strengths:
  anchor2:
    soil1 = 2 30

material properties:
  Upper clay    red: 10  green: 20  blue: 30  has_hatch: 0
  Lower clay    red: 40  green: 50  blue: 60  has_hatch: 0
  Weak seam    red: 70  green: 80  blue: 90  has_hatch: 0
  Tieback A    red: 0  green: 0  blue: 255
  Geogrid B    red: 75  green: 0  blue: 130
  Bar C    red: 0  green: 255  blue: 0
  Pile D    red: 255  green: 0  blue: 255
  Nail E    red: 255  green: 0  blue: 0

vertices:
  1 x: 0  y: 0
  2 x: 40  y: 0
  3 x: 40  y: 6
  4 x: 0  y: 6
  5 x: 40  y: 18
  6 x: 20  y: 18
  7 x: 0  y: 9
  8 x: 40  y: 15
  11 x: 0  y: 7
  12 x: 40  y: 7
  13 x: 5  y: 9
  14 x: 35  y: 11

cells:
  1  vertices: [1,2,3] material: soil2
  2  vertices: [1,3,4] material: soil2
  3  vertices: [4,3,5] material: soil1
  4  vertices: [4,5,6] material: soil1

water table:
  from_boreholes: 0  vertices: [7,8]

drawdown line:
  unique_id: {{BBBBBBBB-0000-0000-0000-000000000001}} vertices: [11,12]

weak layers:
{weak}
exterior:
  1  vertices: [1,2,5,6,4]

anchors:
  1 x1: 10 y1: 12 x2: 24.7721162951831 y2: 9.395277334996  material: anchor1 group_id: 1
  2 x1: 13.3333333333333 y1: 14 x2: 30 y2: 14  material: anchor2 group_id: 2
  3 x1: 16 y1: 15.6 x2: 30 y2: 13  material: anchor3 group_id: 3
  4 x1: 30 y1: 18 x2: 30 y2: 2  material: anchor4 group_id: 4
  5 x1: 6 y1: 9.6 x2: 20 y2: 8  material: anchor5 group_id: 5

forces:
  1 type: 0 x1: 35 y1: 18 x2: 25 y2: 18 angle: 270 load: 50 load2: 50 stage2: 0
  2 type: 0 x1: 21 y1: 18 x2: 24 y2: 18 angle: 270 load: 10 load2: 10 stage2: 1
  3 type: 0 x1: 36 y1: 18 x2: 39 y2: 18 angle: 90 load: 5 load2: 5 stage2: 0

dist load group:
  num: 3
  begin: 0   end: 0
  orient: 0   angle: 0   flip: 0 polyGUID: {{C1}}
  type: 0   params: 1
    50
  begin: 1   end: 1
  orient: 4   angle: 0   flip: 0 polyGUID: {{C2}}
  type: 0   params: 1
    10
  begin: 2   end: 2
  orient: 0   angle: 0   flip: 1 polyGUID: {{C3}}
  type: 0   params: 1
    5

slope limits:
  {limits}

grids:
  1: x1: 5 y1: 25  x2: 25 y2: 45  nx: 20 ny: 20 unique_id: {{G1}}

material random vars:
  num: 3
    0, 0, 2, 1, 3, 3, 5, {{R1}}
    0, 1, 3, 0, 5, 5, 30, {{R1}}
    1, 2, 2, 0.5, 1.5, 1.5, 20, {{R2}}

circular analysis:
  slices: 30
"""

_WEAK_B = "  1 unique_id: {W1} vertices: [13,14]  id: 1 mat: soil3 suppress: 0\n"


def _write_slim_b(td, stem, **kw):
    """A .slim built from ``_SLI_B``; keyword arguments replace its parts."""
    parts = dict(methods="8", mode="0", csearch="0", adv="2", rdd="0", pc="100",
                 extra_mats="", weak=_WEAK_B,
                 limits="x1: 0 y1: 6 x2: 12 y2: 13.2 x3: 20 y3: 18 x4: 40 y4: 18")
    parts.update(kw)
    path = os.path.join(td, stem + ".slim")
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(stem + ".sli", _SLI_B.format(**parts))
    return path


def _slide2_force_diagram(s, L, cap, pc, bs, lb):
    """Slide2's grouted tieback force at distance s from its head: in the free
    length min(cap, pc, bs Lb); in the bonded length (the last lb, from the far end)
    min(cap, pc + bs (s - Lf), bs (L - s))."""
    lf = L - lb
    if s <= lf:
        return min(cap, pc, bs * lb)
    return min(cap, pc + bs * (s - lf), bs * (L - s))


def check_s2_supports():
    """B1. Tiebacks, geosynthetics and end anchored supports onto the reinforce sheet,
    RSPile piles onto the piles sheet; Tutorials 06 and 37."""
    import math as _m
    from xslope.fileio import reinforce_available_tension
    fails = []
    for pc in ("100", "60"):
        with tempfile.TemporaryDirectory() as td:
            sd, cav = _slide2(_write_slim_b(td, "sup" + pc, pc=pc))
        rows = {r["label"]: r for r in sd["reinforcement_lines"]}
        tb = rows.get("Tieback A")
        if tb is None:
            fails.append(f"pc {pc}: the grouted tieback was not imported")
            continue
        L = _m.dist((tb["x1"], tb["y1"]), (tb["x2"], tb["y2"]))
        sp = tb["spacing"]
        if (tb["type"], tb["dir"], tb["appl"], sp, tb["lp1"]) != ("tieback", "axial",
                                                                 "active", 2.0, 0.0):
            fails.append(f"pc {pc}: tieback came in as {tb['type']} {tb['dir']} "
                         f"{tb['appl']} spacing {sp} Lp1 {tb['lp1']}")
        worst = 0.0
        for k in range(101):
            s = L * k / 100
            want = _slide2_force_diagram(s, L, 100.0, float(pc), 15.0, 0.5 * L) / sp
            got = reinforce_available_tension(s, L - s, tb["t_max"], tb["lp1"],
                                              tb["lp2"], tb["tend1"], tb["tend2"])
            worst = max(worst, (want - got) if pc == "60" else abs(want - got))
            if pc == "60" and got > want + 1e-9:
                fails.append(f"pc 60: XSLOPE's tieback carries {got:.4g} at s = {s:.3g}, "
                             f"above Slide2's {want:.4g}")
                break
        if pc == "100" and worst > 1e-9:
            fails.append(f"the tieback envelope misses Slide2's force diagram by {worst:.3g}")
        if pc == "60" and not _has(cav, "Tieback A", "plate capacity 60"):
            fails.append("a tieback whose plate is weaker than its bond was not reported")
    with tempfile.TemporaryDirectory() as td:
        sd, cav = _slide2(_write_slim_b(td, "sup"))
    rows = {r["label"]: r for r in sd["reinforcement_lines"]}
    gg = rows.get("Geogrid B")
    want_delta = _m.degrees(_m.atan(0.8 * _m.tan(_m.radians(30))))
    if gg is None or gg["type"] != "geosynthetic" or gg["appl"] != "passive" or \
            gg["dir"] != "axial" or not _close(gg["t_max"], 40.0) or \
            not _close(gg["adhesion"], 1.6) or not _close(gg["delta"], want_delta) or \
            not _close(gg["tend1"], 30.0) or gg["tend2"] != 0.0:
        fails.append(f"the geosynthetic came in as {gg}")
    if not _has(cav, "Geogrid B", "external loads"):
        fails.append("a geosynthetic Slide2 loads with external loads was not reported")
    bar = rows.get("Bar C")
    if bar is None or bar["type"] != "anchor" or not _close(bar["t_max"], 50 / 1.5) \
            or (bar["lp1"], bar["lp2"]) != (0.0, 0.0):
        fails.append(f"the end anchored support came in as {bar}")
    piles = sd.get("pile_lines") or []
    if len(piles) != 1 or piles[0]["H"] is not None or piles[0]["S"] != 3.0 or \
            piles[0]["label"] != "Pile D":
        fails.append(f"the RSPile pile came in as {piles}")
    if not _has(cav, "RSPile", "pile model.rspile2", "H, the force"):
        fails.append("the RSPile pile's note does not name its RSPile model and H")
    if "Nail E" in rows or not _has(cav, "Nail E", "NOT imported", "lower"):
        fails.append("a support type the import does not read was imported or not named")
    if sd.get("reinforce_lines") is None or len(sd["reinforce_lines"]) != 3:
        fails.append("the LEM point lists were not built for the imported lines")

    t06 = _tutorial("Tutorial 06 Support.slmd")
    if t06:
        sd, cav = _slide2(t06, 2)
        rl = sd["reinforcement_lines"]
        if len(rl) != 5 or not all(_close(r["t_max"], 100.0) and
                                   _close(r["lp2"], 100.0 / 15.0) and r["lp1"] == 0.0
                                   for r in rl):
            fails.append("Tutorial 06's five tiebacks did not import as Tmax 100, "
                         "Lp2 6.67")
        if _slide2(t06, 1)[0]["reinforcement_lines"]:
            fails.append("Tutorial 06's No Support scenario imported a support")
    t37 = _tutorial("Tutorial 37 Geotextile Retaining Wall.slmd")
    if t37:
        sd, cav = _slide2(t37)
        rl = sd["reinforcement_lines"]
        ts = sorted({round(r["t_max"], 3) for r in rl})
        if len(rl) != 16 or ts != [42.78, 71.868, 111.246] or \
                not all(r["appl"] == "passive" and _close(r["delta"], 41.0)
                        and r["tend1"] == r["t_max"] for r in rl):
            fails.append("Tutorial 37's 16 geosynthetics did not import with their "
                         "strengths, Delta 41 and the connection at the face")
    return fails


def check_s2_loads():
    """B2. Distributed loads onto the dloads sheet with the same Direction."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        sd, cav = _slide2(_write_slim_b(td, "loads"))
    blocks = [[(p["X"], p["Y"], p["Normal"]) for p in b] for b in sd["dloads"]]
    want = [[(25.0, 18.0, 50.0), (35.0, 18.0, 50.0)], [(21.0, 18.0, 10.0), (24.0, 18.0, 10.0)]]
    if blocks != want or sd.get("dload_dirs") != ["normal", "vertical"]:
        fails.append(f"loads came in as {blocks} {sd.get('dload_dirs')}")
    if not _has(cav, "excess pore pressure", "B-bar"):
        fails.append("a load Slide2 marks as causing excess pore pressure was not named")
    if not _has(cav, "load 3", "pulling away", "NOT imported"):
        fails.append("a reversed load was not reported")
    if sd.get("water_loads") != "auto":
        fails.append("water loads did not stay auto beside Slide2's own loads")
    t02 = _tutorial("Tutorial 02 Materials and Loading.slmd")
    if t02:
        sd, _ = _slide2(t02)
        if [[(p["X"], p["Y"], p["Normal"]) for p in b] for b in sd["dloads"]] != \
                [[(70.0, 40.0, 50.0), (80.0, 40.0, 50.0)]] or sd["dload_dirs"] != ["normal"]:
            fails.append("Tutorial 02's 50 kPa normal load did not import")
    t12 = _tutorial("Tutorial 12 Excess Pore Pressure.slmd")
    if t12:
        sd, _ = _slide2(t12, 2)
        if sd["dload_dirs"] != ["vertical"] or sd["dloads"][0][0]["Normal"] != 10.0:
            fails.append("Tutorial 12's 10 kPa vertical load did not import")
    return fails


def check_s2_rapid_drawdown():
    """B3. Duncan, Wright and Wong: line 2 and the Kc = 1 envelope; Tutorial 17."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        sd, cav = _slide2(_write_slim_b(td, "rdd"))
        sd_bb, cav_bb = _slide2(_write_slim_b(td, "rdd3", rdd="3"))
        sd_lk, cav_lk = _slide2(_write_slim_b(td, "rdd2", rdd="2"))
    m = sd["materials"]
    if sd["piezo_line2"] != [(0.0, 7.0), (40.0, 7.0)] or sd["piezo_phreatic2"]:
        fails.append(f"the drawdown line came in as {sd['piezo_line2']}")
    if not (abs(m[1]["d"] - 64.1) < 0.05 and abs(m[1]["psi"] - 24.4) < 0.05):
        fails.append(f"c_R 60, phi_R 23 on phi' 45 gave d {m[1]['d']}, psi {m[1]['psi']}; "
                     f"Duncan, Wright and Brandon give 64.1 and 24.4")
    if m[0]["d"] or m[0]["psi"]:
        fails.append("a drained material was given d and psi")
    if not _has(cav, "Rapid drawdown ticked") or not _has(cav, "VandenBerge"):
        fails.append("the rapid drawdown notes are missing")
    if sd_bb["piezo_line2"] or not _has(cav_bb, "B-bar", "NOT imported"):
        fails.append("a B-bar drawdown was imported as Duncan, Wright and Wong")
    if not sd_lk["piezo_line2"] or not _has(cav_lk, "Lowe and Karafiath", "all three"):
        fails.append("a Lowe and Karafiath drawdown did not import with its note")
    t17 = _tutorial("Tutorial 17 Rapid Drawdown.slmd")
    if t17:
        got = []
        for k in (1, 2, 3):
            sd, _ = _slide2(t17, k)
            got.append((tuple(sd["piezo_line"]), tuple(sd["piezo_line2"]),
                        round(sd["materials"][0]["d"], 3), round(sd["materials"][0]["psi"], 3)))
        if got[0][1] != ((0.0, 37.0), (260.0, 37.0)) or len(set(got)) != 1 or \
                abs(got[0][2] - 64.1) > 0.05:
            fails.append(f"Tutorial 17's three drawdown models imported as {got}")
        if _slide2(t17, 0)[0]["piezo_line2"]:
            fails.append("Tutorial 17's full-pool model imported a drawdown line")
    return fails


def check_s2_hoek_brown_shansep():
    """B4-B5. Hoek-Brown as option hb; SHANSEP as option ratio; Tutorials 40 and 31."""
    from xslope.slide2 import _hb_invert
    from xslope.hoekbrown import hb_constants
    fails = []
    mats = ("  soil4 = type: 8 water: 1 wtable: 0 mb: 1.67677248751797 s: "
            "0.00386592013947281 a: 0.505733559924319 sigc: 58000 uw: 27 hutype: 0\n"
            "  soil5 = type: 18 water: 1 wtable: 1 uw: 19 hutype: 0 shansepA: 0 "
            "shansepS: 0.25 shansepm: 0.8 shansepmd: 0\n"
            "  soil6 = type: 18 water: 1 wtable: 1 uw: 19 hutype: 0 shansepA: 0 "
            "shansepS: 0.25 shansepm: 0.8 shansepmd: 1\n")
    from xslope.slide2 import _strength
    f4, _, _, n4, _ = _strength("rock", dict(re.findall(r"(\w+):\s*(\S+)", mats.splitlines()[0])),
                                hb=({"gsi": "50", "mi": "10", "disturbance": "0",
                                     "use_gsi_mi_d": "1"}, {}, {}, {}))
    if (f4["option"], f4["hb_sci"], f4["hb_gsi"], f4["hb_mi"], f4["hb_d"]) != \
            ("hb", 58000.0, 50.0, 10.0, 0.0) or n4:
        fails.append(f"Hoek-Brown came in as {f4} with notes {n4}")
    f5, _, _, n5, _ = _strength("clay", dict(re.findall(r"(\w+):\s*(\S+)", mats.splitlines()[1])))
    if (f5["option"], f5["cp"], f5["c"]) != ("ratio", 0.25, 0.0) or \
            not _has(n5, "overconsolidation", "lower"):
        fails.append(f"SHANSEP came in as {f5}")
    f6, _, _, n6, _ = _strength("clay", dict(re.findall(r"(\w+):\s*(\S+)", mats.splitlines()[2])))
    if f6["option"] != "mc" or f6["c"] or not _has(n6, "material-dependent", "no strength"):
        fails.append("a SHANSEP material with lift factors was not refused")
    for g, mi, d in ((50.0, 10.0, 0.0), (35.0, 17.0, 0.7), (80.0, 5.0, 1.0)):
        inv = _hb_invert(*[float(v) for v in hb_constants(g, mi, d)])
        if inv is None or max(abs(a - b) for a, b in zip(inv, (g, mi, d))) > 1e-6:
            fails.append(f"mb, s, a of GSI {g}, mi {mi}, D {d} inverted to {inv}")
    t40 = _tutorial("Tutorial 40 Damage Regions (initial).slmd")
    if t40:
        sd, cav = _slide2(t40)
        m = sd["materials"][0]
        if (m["option"], m["hb_sci"], m["hb_gsi"], m["hb_mi"], m["hb_d"]) != \
                ("hb", 58000.0, 50.0, 10.0, 0.0) or _has(cav, "differ from the ones"):
            fails.append("Tutorial 40's rock mass did not import as hb 58000/50/10/0 "
                         "reproducing Slide2's mb, s and a")
        sd, cav = _slide2(_tutorial("Tutorial 40 Damage Regions (final).slmd"))
        if sd["materials"][0]["option"] != "hb" or not _has(cav, "damage polyline"):
            fails.append("Tutorial 40's varying D was not reported")
    t31 = _tutorial("Tutorial 31 Staged Embankment on Clay - SHANSEP method long term.slmd")
    if t31:
        sd, cav = _slide2(t31)
        clay = sd["materials"][0]
        if (clay["option"], clay["cp"]) != ("ratio", 0.5) or \
                not _has(cav, "from 1 to 3"):
            fails.append("Tutorial 31's long-term clay did not import as ratio 0.5")
    return fails


def check_s2_methods_window():
    """B6. The LEM method cell, and the search window from slope limits and grid."""
    from xslope.slide2 import _lem_method
    fails = []
    for val, want in ((8, "spencer"), (2, "bishop"), (6, "all"), (648, "all"),
                      (512, None), (128, "mprice")):
        if _lem_method(val)[0] != want:
            fails.append(f"methods {val} set LEM method {_lem_method(val)[0]!r}, not {want!r}")
    with tempfile.TemporaryDirectory() as td:
        sd, cav = _slide2(_write_slim_b(td, "win"))
        sd1, _ = _slide2(_write_slim_b(td, "win1", limits="x1: 2 y1: 7.2 x2: 38 y2: 18",
                                       csearch="2"))
    sw = sd.get("search_window") or {}
    want = {"entry_x_min": 20.0, "entry_x_max": 40.0, "exit_x_min": 0.0, "exit_x_max": 12.0,
            "center_box_x_min": 5.0, "center_box_x_max": 25.0,
            "center_box_y_min": 25.0, "center_box_y_max": 45.0}
    if sw != want or sd.get("lem_method") != "spencer":
        fails.append(f"two sets of limits and a grid came in as {sw}")
    if sd1.get("search_window") != {"entry_x_min": 2.0, "entry_x_max": 38.0,
                                    "exit_x_min": 2.0, "exit_x_max": 38.0}:
        fails.append(f"one set of limits (auto refine) came in as {sd1.get('search_window')}")
    t28 = _tutorial("Tutorial 28 Seismic.slmd")
    if t28:
        sd, _ = _slide2(t28, 1)
        if sd.get("lem_method") != "spencer" or (sd.get("search_window") or {}).get(
                "exit_x_max") != 70.0:
            fails.append("Tutorial 28's Spencer and slope limits did not import")
    return fails


def check_s2_weak_layers():
    """B7. A weak layer as a thin zone of its material under the line; Tutorial 35."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        sd, cav = _slide2(_write_slim_b(td, "weak"))
        sd0, _ = _slide2(_write_slim_b(td, "noweak", weak=""))
    names = [m["name"] for m in sd["materials"]]
    weak = [p for p in sd["polygons"] if names[p["mat_id"]] == "Weak seam"]
    area = sum(p["polygon"].area for p in weak)
    t = 0.18                                  # 1% of the model's height, 18
    want = 30.0 * t                           # the line runs 30 across the zone
    if not weak or abs(area - want) > 1e-6 * want:
        fails.append(f"the weak seam's zone has area {area}, expected {want}")
    if any(p["polygon"].interiors for p in sd["polygons"]) or \
            abs(sum(p["polygon"].area for p in sd["polygons"])
                - sum(p["polygon"].area for p in sd0["polygons"])) > 1e-6:
        fails.append("carving the weak layer changed the model's area or left a hole")
    if not _has(cav, "Weak seam", "0.18 thick", "APPROXIMATELY"):
        fails.append("the weak layer's note does not give its thickness")
    for name, k, n in (("Tutorial 35 Weak Layer 1.slmd", 1, 1),
                       ("Tutorial 35 Weak Layer 2.slmd", 0, 3)):
        path = _tutorial(name)
        if path:
            sd, cav = _slide2(path, k)
            mats = [m["name"] for m in sd["materials"]]
            zones = [p for p in sd["polygons"]
                     if mats[p["mat_id"]] in ("weak layer", "Lining")]
            if len(zones) < n:
                fails.append(f"{name}: {len(zones)} weak-layer zone(s), expected {n}")
    return fails


def check_s2_random_variables():
    """B8. Normal random variables as the sigma columns; Tutorial 08."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        sd, cav = _slide2(_write_slim_b(td, "rv"))
    m = sd["materials"]
    if (m[0]["sigma_c"], m[0]["sigma_phi"], m[1]["sigma_gamma"]) != (1.0, 0.0, 0.5):
        fails.append(f"sigma columns came in as {m[0]['sigma_c']}, {m[0]['sigma_phi']}, "
                     f"{m[1]['sigma_gamma']}")
    if not _has(cav, "friction angle", "not Normal", "NOT imported"):
        fails.append("a non-Normal random variable was not named")
    t08 = _tutorial("Tutorial 08 Probabilistic Analysis.slmd")
    if t08:
        m = _slide2(t08)[0]["materials"][0]
        if (m["sigma_c"], m["sigma_phi"], m["sigma_gamma"]) != (1.0, 3.0, 0.5):
            fails.append("Tutorial 08's standard deviations did not import as 1, 3, 0.5")
    return fails


def check_s2_names_colors_transient():
    """B9-B11. Model names in the scenario list, colors, and a transient water table."""
    from xslope.slide2 import read_slide2, list_scenarios, slide2_style
    fails = []
    with tempfile.TemporaryDirectory() as td:
        path = _write_slim_b(td, "col")
        style = slide2_style(read_slide2(path))
    if style != {"materials": {"0": {"color": "#0a141e"}, "1": {"color": "#28323c"},
                               "2": {"color": "#46505a"}}}:
        fails.append(f"colors came in as {style}")
    t17 = _tutorial("Tutorial 17 Rapid Drawdown.slmd")
    if t17:
        d = read_slide2(t17)
        names = [s["name"] for s in list_scenarios(d)]
        if len(set(names)) != 4 or names[1] != "Drawdown - Duncan Wright Wong: Master Scenario":
            fails.append(f"Tutorial 17's scenarios list as {names}")
        if not _has(_slide2(t17, names[3])[1], "Army Corps"):
            fails.append("selecting a scenario by its listed name failed")
    t28 = _tutorial("Tutorial 28 Seismic.slmd")
    if t28 and [s["name"] for s in list_scenarios(read_slide2(t28))][1] != "No Seismic":
        fails.append("a one-model file's scenario names changed")
    t19 = _tutorial("Tutorial 19 Transient + Slope Stability.slmd")
    if t19:
        sd, cav = _slide2(t19)
        if len(sd["piezo_line"]) < 2 or not all(m["u"] == "piezo" for m in sd["materials"]) \
                or not _has(cav, "MAY BE WRONG", "Stage 5", "50 days"):
            fails.append("Tutorial 19's last-stage water table did not import")
    return fails


def check_s2_round_trip():
    """B12. Everything batch B imports survives the .xlsx writer and the loader."""
    from xslope.slide2 import import_slmd
    from xslope.fileio import load_slope_data
    fails = []
    with tempfile.TemporaryDirectory() as td:
        path = _write_slim_b(td, "rt")
        sd, _ = _slide2(path)
        xlsx = os.path.join(td, "rt.xlsx")
        _quiet(import_slmd, path, None, xlsx)
        rd = _quiet(load_slope_data, xlsx)
    for key in ("lem_method", "search_window", "dload_dirs", "piezo_line2"):
        if rd.get(key) != sd.get(key) and not (key == "piezo_line2" and
                                               [tuple(p) for p in rd[key]] == sd[key]):
            fails.append(f"{key} did not survive the round trip: {rd.get(key)}")
    def key(r):        # the writer keeps ten significant figures
        return (r["label"], round(r["t_max"], 6),
                round(r["lp2"], 6) if r["lp2"] == r["lp2"] else None,
                r["dir"], r["appl"], r["spacing"])
    a = [key(r) for r in sd["reinforcement_lines"]]
    b = [key(r) for r in rd["reinforcement_lines"]]
    if a != b or len(rd.get("pile_lines") or []) != 1:
        fails.append(f"supports did not survive the round trip: {b}")
    return fails


# --------------------------------------------------------------------------------------
# An RS2 model built here
# --------------------------------------------------------------------------------------

def _row(gamma, hu=0, ru=0.0):
    tok = ["0"] * 94
    tok[0], tok[1], tok[67], tok[68] = "1", f"{gamma:g}", str(hu), f"{ru:g}"
    return " ".join(tok)


_FEA = """model description:
version:
11.028
title:
analysis:  solid
option: {option}
strength_reduction_analysis: ON
initial_SRF: 1
final_SRF: 2
tensilestrength_SRF: {tsrf}
RFCunits: {units}
stages: 1

material types:
material 1: soilA
 solid properties:
  rhoS: 2 rhoF: {rhof} porosity: 0.5 Gravity: 9.80665
 Elastic Properties: LinearElastic
  nu: 0.3 E: 50000
 Plasticity Specifications: {model}
  C: 5 phi: 30 dil: {dil} T: 5 Cr: 5 phir: 30 Tr: {tr} Apply_SSR: 1 Phi_b: 0 Air_Entry: 0 UseUnsaturated: 0
material 2: soilB
 solid properties:
  rhoS: 2 rhoF: {rhof} porosity: 0.5 Gravity: 9.80665
 Elastic Properties: LinearElastic
  nu: 0.3 E: 50000
 Plasticity Specifications: MohrCoulomb
  C: 25 phi: 32 dil: 0 T: 0 Cr: 25 phir: 32 Tr: 0 Apply_SSR: 1 Phi_b: 0 Air_Entry: 0 UseUnsaturated: 0

material properties:
soilA
{row1}
soilB
{row2}

material piezos:
 1
 1

groundwater setup:
  gw_type: "Static Analysis"

piezos:
1
1
3
0 9
20 9
40 15

seismic:
{seismic}

field stress:
{field}

materials mesh start:
  num elements: 2
  element 0 start:
    P1: 20, 10
    P2: 21, 10
    P3: 20, 11
    materials start:
      stage 1: 1
    materials end:
  element 0 end:
  element 1 start:
    P1: 20, 2
    P2: 21, 2
    P3: 20, 3
    materials start:
      stage 1: 2
    materials end:
  element 1 end:
materials mesh end:

v6 geometry start:
  num boundaries: 2
  boundary 1 start:
    type: "external"
    vertices start:
      dpoint array start:
        num points: 5
        0: 0, 0
        1: 40, 0
        2: 40, 18
        3: 20, 18
        4: 0, 9
      dpoint array end:
    vertices end:
  boundary 1 end:
  boundary 2 start:
    type: "material"
    vertices start:
      dpoint array start:
        num points: 2
        0: 0, 4.5
        1: 40, 4.5
      dpoint array end:
    vertices end:
  boundary 2 end:
v6 geometry end:

new distributed loads start:
  num distributed loads: 1
  distributed load 1 start:
    vertices start:
      dpoint array start:
        num points: 2
        0: 0, 9
        1: 0, 4.5
      dpoint array end:
    vertices end:
    strLoadName: "Ponded Water Load 1"
    Dist Load Settings start:
      type: "normal"
      triangular: no
      angle_to_bound: 0
      angle: 0
      flip angle: no
      magnitude1: 0
      magnitude2: 0
      is staged: no
      is_groundwater: yes
      use_calculated_pwp: no
      usesPiezos: no
      usesGrids: no
      piezoID: 0
      gridID: 0
      totalhead1: {head}
      num_stages: 1
    Dist Load Settings end:
  distributed load 1 end:
new distributed loads end:

new line loads start:
  num Line loads: 1
  Line load 1 start:
    strLoadName: "Line Load 1"
    the_point: 30, 18
    Line Load Settings start:
      type: "global angle"
      angle: 0
      flip angle: no
      magnitude1: 2
      is staged: no
    Line Load Settings end:
  Line load 1 end:
new lineloads end:
"""


def _write_fez(td, stem, **kw):
    parts = dict(option="plane strain", tsrf="1", units="Metric kPa", rhof="1.00034",
                 model="MohrCoulomb", dil="0", tr="5", row1=_row(19), row2=_row(20),
                 seismic="0 0 1 1 0", field="1 10 10 10 0 0 27 1 1 0 0 1 0 0 1 0 0 1 0 0 1 0 0",
                 head="7")
    parts.update(kw)
    path = os.path.join(td, stem + ".fez")
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(stem + ".fea", _FEA.format(**parts))
    return path


def _pore_pressure_verdict(path):
    """'plain' or 'cos2': which reading of the piezometric line RS2's own solved nodal
    pore pressure follows under the line's sloping parts (None when undecided)."""
    import xslope.rs2 as r2
    with zipfile.ZipFile(path) as zf:
        fea = next(n for n in zf.namelist() if n.lower().endswith(".fea"))
        lines = zf.read(fea).decode("latin-1").splitlines()
    sw = r2._parse_static_water_modes(lines)
    pid = next(v["piezo"] for v in sw.values() if v["mode"] == 3 and v["piezo"])
    line = r2._parse_piezos(lines)[pid]
    gw = 62.4 if "Imperial" in r2._model_description(lines).get("RFCunits", "") else 9.81
    nodes = r2._parse_mesh_nodes(lines, next(i for i, l in enumerate(lines)
                                             if l.startswith("nodes:")))
    ps = next(i for i, l in enumerate(lines) if l.strip() == "pore pressure:")
    u = {}
    for ln in lines[ps + 1:]:
        m = re.match(r"\s*n:\s*(\d+)\s+u:\s*(-?[\d.eE+-]+)", ln)
        if not m:
            break
        u[int(m.group(1))] = float(m.group(2))
    n = plain = cos2 = 0
    for nid, (x, y) in nodes.items():
        if nid not in u:
            continue
        for (x1, y1), (x2, y2) in zip(line, line[1:]):
            if min(x1, x2) <= x <= max(x1, x2) and x2 != x1:
                s = (y2 - y1) / (x2 - x1)
                yp = y1 + s * (x - x1)
                if abs(s) >= 0.05 and yp - y >= 1.0:
                    uh = gw * (yp - y)
                    n += 1
                    plain += abs(u[nid] - uh) <= 0.01 * uh
                    cos2 += abs(u[nid] - uh / (1 + s * s)) <= 0.01 * uh / (1 + s * s)
                break
    if n and plain == n and cos2 < n:
        return "plain"
    if n and cos2 >= 0.99 * n and plain < cos2:
        return "cos2"
    return None


# --------------------------------------------------------------------------------------
# RS2 checks
# --------------------------------------------------------------------------------------

def check_rs2_piezo_type():
    """13. Token 67 decides the line's Type; RS2's own pore pressures agree."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fez(td, "plain"))
        if sd["piezo_phreatic"]:
            fails.append("token 67 = 0 imported a phreatic line")
        _, (sd, cav) = _fez(_write_fez(td, "hu", row1=_row(19, hu=1), row2=_row(20, hu=1)))
        if not sd["piezo_phreatic"]:
            fails.append("token 67 = 1 on every material did not import phreatic")
        _, (sd, cav) = _fez(_write_fez(td, "mix", row1=_row(19, hu=1)))
        if sd["piezo_phreatic"] or not _has(cav, "soilA", "cos^2", "Type piezo"):
            fails.append("materials that disagree on token 67 were not imported plain "
                         "with a note")
    cases = [(_native("slope stability #017_03.fez"), False),
             (_imported("slope stability #016.fez"), False),
             (_native("slope stability #006.fez"), True),
             (_native("slope stability #022.fez"), True),
             (_imported("slope stability #009.fez"), True)]
    for path, want in cases:
        if path is None:
            continue
        verdict = _pore_pressure_verdict(path)
        _, (sd, _) = _fez(path)
        if verdict != ("cos2" if want else "plain") or sd["piezo_phreatic"] != want:
            fails.append(f"{os.path.basename(path)}: RS2's pore pressures read "
                         f"{verdict}, the import wrote phreatic={sd['piezo_phreatic']}")
    return fails


def check_rs2_mpa():
    """14. MPa: stresses, moduli and unit weights x 1000; water at 9.81."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fez(td, "mpa", units="Metric MPa", rhof="0.00100034",
                                       row1=_row(0.019), row2=_row(0.02)))
        m = sd["materials"][0]
        if not (_close(m["gamma"], 19, 1e-6) and _close(m["c"], 5000, 1e-6)
                and _close(m["E"], 5e7, 1e-6) and _close(m["t_cut"], 5000, 1e-6)
                and _close(sd["gamma_water"], 9.81, 1e-3)):
            fails.append(f"MPa model imported gamma {m['gamma']}, c {m['c']}, E {m['E']}, "
                         f"gamma_w {sd['gamma_water']}")
        if not _has(cav, "MPa", "multiplied by 1000"):
            fails.append("the MPa conversion was not reported")
        gw012 = _groundwater(td, "groundwater #012.fez")
        if gw012:
            _, (sd, _) = _fez(gw012)
            g = min(m["gamma"] for m in sd["materials"] if m["gamma"])
            if not (20 < g < 30 and _close(sd["gamma_water"], 9.81, 1e-3)):
                fails.append(f"groundwater #012: soil {g}, water {sd['gamma_water']}")
    return fails


def check_rs2_total_head():
    """15. Ponded water given as a total head: gamma_w (H - y), zero above H."""
    from shapely.geometry import LineString, Point
    import xslope.rs2 as r2
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fez(td, "head"))
    blk = sd["dloads"][0] if sd["dloads"] else []
    want = [(0.0, 9.0, 0.0), (0.0, 7.0, 0.0), (0.0, 4.5, 2.5 * sd["gamma_water"])]
    got = [(p["X"], p["Y"], p["Normal"]) for p in blk]
    if len(got) != 3 or any(not all(_close(a, b, 1e-9) for a, b in zip(g, w))
                            for g, w in zip(got, want)):
        fails.append(f"a total head of 7 on a face from y = 9 to 4.5 priced {got}")
    if not _has(cav, "total head"):
        fails.append("the total-head water load was not reported")
    path = _native("slope stability #007.fez")
    if path:
        d, (sd, _) = _fez(path)
        with zipfile.ZipFile(path) as zf:
            lines = zf.read(next(n for n in zf.namelist() if n.endswith(".fea"))
                            ).decode("latin-1").splitlines()
        deck = r2._parse_traction_deck(lines)
        n_hit = 0
        for blk in sd["dloads"]:
            bl = LineString([(p["X"], p["Y"]) for p in blk])
            for side in deck:
                mx = sum(q[0] for q in side) / len(side)
                my = sum(q[1] for q in side) / len(side)
                if bl.distance(Point(mx, my)) > 1e-6 * max(bl.length, 1.0):
                    continue
                for x, y, qx, qy in side:
                    n_hit += 1
                    w = r2._block_magnitude_at(blk, bl.project(Point(x, y)))
                    if abs(math.hypot(qx, qy) - w) > 1e-3 * max(w, 1.0):
                        fails.append(f"#007: RS2's traction {math.hypot(qx, qy):.4g} at "
                                     f"({x:g}, {y:g}), import {w:.4g}")
        if not n_hit:
            fails.append("#007: no imported water load lies on RS2's loaded boundary")
    with tempfile.TemporaryDirectory() as td:
        gw18 = _groundwater(td, "groundwater #018 - Pore Pressure Dissipation of "
                                "Stratified Soil_1.fez")
        if gw18:
            _, (sd, cav) = _fez(gw18)
            if not _close(sd["gamma_water"], 1.0, 1e-3) or not _has(cav, "unit weight of "
                                                                    "water to 1"):
                fails.append(f"groundwater #018's own unit weight of water (1) imported "
                             f"as {sd['gamma_water']}")
    return fails


def check_rs2_line_loads():
    """16. A line load is counted, and imported only where the force deck confirms it."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        d, (sd, cav) = _fez(_write_fez(td, "ll"))
    if d["counts"]["line_loads"] != 1 or sd["line_loads"]:
        fails.append("an unsolved file's line load was miscounted or imported unchecked")
    if not _has(cav, "Line Load 1", "NOT imported", "solved nodal force"):
        fails.append("the unconfirmed line load was not reported")
    path = _joint("joint #001_a.fez")
    if path:
        d, (sd, cav) = _fez(path)
        ll = sd["line_loads"]
        if (len(ll) != 1 or not _close(ll[0]["P"], 0.5, 1e-9) or ll[0]["angle"] != 0.0
                or not _close(ll[0]["x"], -0.5)):
            fails.append(f"joint #001_a's line load imported as {ll}")
    return fails


def check_rs2_settings():
    """17-19. Seismic, K0 and Tension SRF come across."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fez(td, "s", seismic="-0.15 0 1 1 0", tsrf="0"))
        if not _close(sd["k_seismic"], -0.15) or sd["k0"] != 1.0 or sd["tension_srf"] is not False:
            fails.append(f"k {sd['k_seismic']}, k0 {sd['k0']}, tension_srf "
                         f"{sd['tension_srf']}, expected -0.15, 1, False")
        _, (sd, cav) = _fez(_write_fez(td, "c", field="0 10 10 10 0 0 27 1 1 0 0"))
        if sd["k0"] is not None or not _has(cav, "constant field stress"):
            fails.append("a constant field stress set K0 or went unreported")
        if sd["tension_srf"] is not True:
            fails.append("tensilestrength_SRF = 1 did not import as Tension SRF YES")
    for path, k in ((_native("slope stability #003.fez"), -0.15),
                    (_native("slope stability #064_07.fez"), 0.03)):
        if path and not _close(_fez(path)[1][0]["k_seismic"], k):
            fails.append(f"{os.path.basename(path)}: k is not {k}")
    for path, want in ((_native("slope stability #022.fez"), False),
                       (_imported("slope stability #022-1.fez"), True)):
        if path:
            sd = _fez(path)[1][0]
            if sd["tension_srf"] is not want or sd["k0"] != 1.0:
                fails.append(f"{os.path.basename(path)}: tension_srf "
                             f"{sd['tension_srf']}, k0 {sd['k0']}")
    return fails


def check_rs2_stage():
    """20. The last stage: joint #021's excavated tunnel is left out."""
    path = _joint("joint #021.fez")
    if not path:
        return []
    d, (sd, cav) = _fez(path)
    area = sum(p["polygon"].area for p in sd["polygons"])
    if not (abs(area - (100.0 - math.pi * 4.0)) < 0.2
            and all(not p["polygon"].interiors for p in sd["polygons"])):
        return [f"joint #021 imported {area:.2f} of rock, expected 100 less the "
                f"excavated circle, in hole-free zones"]
    if not _has(cav, "2 stages", "last one") or not _has(cav, "excavated"):
        return ["joint #021's stage and excavation were not reported"]
    return []


def check_rs2_counts():
    """21. One joint network is one; five bolts are five."""
    fails = []
    for path, key, n in ((_joint("joint #016_0deg.fez"), "joint_networks", 1),
                         (_imported("slope stability #060-slope7.fez"), "bolts", 5)):
        if path:
            d, _ = _fez(path)
            if d["counts"][key] != n:
                fails.append(f"{os.path.basename(path)}: {key} = {d['counts'][key]}, "
                             f"expected {n}")
    return fails


def check_rs2_notes():
    """22. The notes say what is true."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fez(td, "same"))
        if _has(cav, "residual tensile"):
            fails.append("Tr equal to T was reported as a drop")
        _, (sd, cav) = _fez(_write_fez(td, "drop", tr="0"))
        if not _has(cav, "soilA", "Tr = 0", "below its peak"):
            fails.append("Tr below T was not reported")
        _, (sd, cav) = _fez(_write_fez(td, "hb", model="GeneralizedHoekBrown"))
        if not _has(cav, "soilA", "hb option") or _has(cav, "soilA", "does not have"):
            fails.append("generalized Hoek-Brown was called missing")
        _, (sd, cav) = _fez(_write_fez(td, "dil", dil="10", option="axisymmetric"))
        if not _has(cav, "dilation angle of 10") or not _has(cav, "axisymmetric"):
            fails.append("dilation or an axisymmetric model went unreported")
        if any("will not re-load" in c or "no jointed-rock" in c for c in cav):
            fails.append("an old wrong note is back")
    path = _joint("joint #016_0deg.fez")
    if path:
        _, (sd, cav) = _fez(path)
        if _has(cav, "seeds of materials") or len(sd["polygons"]) != 2:
            fails.append(f"joint #016_0deg did not import as RS2's two zones, the blocks "
                         f"and the plate: {len(sd['polygons'])} zone(s)")
        if not _has(cav, "joints sheet"):
            fails.append("joint #016_0deg: the joints note does not point to the sheet")
    path = _joint("joint #022_work softening.fez")
    if path and not _has(_fez(path)[1][1], "staged"):
        fails.append("joint #022's staged load was not reported")
    path = _native("slope stability #024_01.fez")
    if path and not _has(_fez(path)[1][1], "reinforce sheet"):
        fails.append("#024_01: the support note does not point to the reinforce sheet")
    return fails


# --------------------------------------------------------------------------------------
# RS2, batch B (features the file holds that XSLOPE can represent)
# --------------------------------------------------------------------------------------

def _write_fez_x(td, stem, extra="", replace=(), **kw):
    """``_write_fez`` with ``extra`` text appended to the model and each ``(old, new)``
    in ``replace`` substituted in it."""
    path = _write_fez(td, stem, **kw)
    with zipfile.ZipFile(path) as zf:
        text = zf.read(stem + ".fea").decode("latin-1")
    for old, new in replace:
        if old not in text:
            raise ValueError(f"fixture text {old!r} not found")
        text = text.replace(old, new)
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(stem + ".fea", text + extra)
    return path


def _fea_lines(path):
    with zipfile.ZipFile(path) as zf:
        fea = next(n for n in zf.namelist() if n.lower().endswith(".fea"))
        return zf.read(fea).decode("latin-1").splitlines()


def _rs2_held_elements(path, zones):
    """(held by RS2, held by the import) per element of RS2's own mesh: RS2 holds an
    element by giving it an elastic twin of its material ('Non', used by no seed); the
    import holds the element whose centroid its SSR overlays put outside the reduced
    region, by fem's own composition rule."""
    import numpy as np
    import xslope.rs2 as r2
    from xslope.fem import _compose_ssr_zone_masks
    lines = _fea_lines(path)
    d = r2.read_fez(path)
    seeds = {n for _, n in d["seeds"]}
    by_name = {m["name"]: m for m in d["materials"]}
    nodes = r2._parse_mesh_nodes(lines, next(i for i, l in enumerate(lines)
                                             if l.startswith("nodes:")))
    e = next(i for i, l in enumerate(lines) if l.startswith("elements:"))
    cen, held = [], []
    for ln in lines[e + 1:]:
        m = re.match(r"\s*\d+\s+type:\s*\S+\s+nodes:\s*\[([^\]]*)\]\s+material:\s*(\S+)",
                     ln)
        if not m:
            if ln.strip() and not ln[0].isspace():
                break
            continue
        ids = [int(t) for t in m.group(1).split(",") if t.strip()]
        corners = ids[0::2] if len(ids) in (6, 8) else ids
        cen.append(np.mean([nodes[c] for c in corners], axis=0))
        mat = by_name.get(m.group(2))
        held.append(mat is not None and mat["num"] not in seeds and mat["model"] == "Non")
    # Each element as a one-node "element" at its centroid, so fem's own centroid
    # rule returns RS2's centroids unchanged.
    cen = np.array(cen)
    fem_data = {"nodes": cen, "elements": np.arange(len(cen)).reshape(-1, 1),
                "element_types": np.ones(len(cen), dtype=int)}
    excl, elastic = _compose_ssr_zone_masks(fem_data, zones)
    ours = np.zeros(len(cen), bool) if excl is None else excl
    return np.array(held), ours, elastic


_SSR_BLOCK = """
SSR_polygonal_zones:
2
4 0 0
10 6
30 6
30 12
10 12
5 0 1
36 0
40 0
40 18
36 18
36 0
"""


def check_rs2_ssr_zones():
    """B13. SSR search and exclusion areas as SSR zones that hold RS2's elements."""
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fez_x(td, "ssr", _SSR_BLOCK))
    zones = sd.get("ssr_zones") or []
    red = [z for z in zones if z["kind"] == "reduce"]
    held = [z for z in zones if z["kind"] == "hold_elastic"]
    if len(red) != 1 or red[0]["polygon"] != [(10.0, 6.0), (30.0, 6.0), (30.0, 12.0),
                                              (10.0, 12.0)]:
        fails.append(f"the search area did not import verbatim as 'ssr reduce': {red}")
    excl = [z for z in held if z["polygon"] == [(36.0, 0.0), (40.0, 0.0), (40.0, 18.0),
                                                (36.0, 18.0)]]
    if len(excl) != 1:
        fails.append("the exclusion area did not import verbatim as 'ssr elastic'")
    rest = unary_union([Polygon(z["polygon"]) for z in held if z not in excl])
    want = sd["domain_polygon"].difference(Polygon(red[0]["polygon"]) if red else
                                           Polygon())
    if (abs(rest.area - want.area) > 1e-9 * want.area
            or rest.symmetric_difference(want).area > 1e-9 * want.area
            or any(Polygon(z["polygon"]).interiors for z in held)):
        fails.append("the rest of the model outside the search area is not held "
                     "elastic in hole-free parts")
    if not _has(cav, "1 SSR search area", "1 SSR exclusion area", "ssr elastic"):
        fails.append("the SSR zones were not reported")
    for path in (_imported("slope stability #005.fez"),
                 _native("slope stability #064_02.fez"), _joint("joint #017.fez")):
        if not path:
            continue
        _, (sd, _) = _fez(path)
        rs2, ours, elastic = _rs2_held_elements(path, sd["ssr_zones"])
        if not (rs2 == ours).all() or elastic is None or not (elastic == ours).all():
            fails.append(f"{os.path.basename(path)}: the import holds "
                         f"{int(ours.sum())} of RS2's elements, RS2 holds "
                         f"{int(rs2.sum())} ({int((rs2 != ours).sum())} differ), or "
                         f"holds them other than elastic")
    return fails


_JOINT_DECK = """joint1 = formulation: joint Jolinear: 1 Ks: 10000 Kn: 100000 PWP: 0 IJD: 1 slip: 1 ssr: 1 Cjo: 0.1 Ajo: 40 Tjo: 0 CResjo: 0.1 AResjo: 40 TResjo: 0 dilation: 0 directional: 0 sigmN: -1 dinit: 0 dEnd: 0.1
joint2 = formulation: joint Jolinear: 1 Ks: 500 Kn: 5000 PWP: 0 IJD: 1 slip: 1 ssr: 0 Cjo: 2 Ajo: 30 Tjo: 1 CResjo: 1 AResjo: 25 TResjo: 0 dilation: 5 directional: 0 sigmN: -1 dinit: 0 dEnd: 0.1

joint properties:
Joint 1
100000 10000 0.1 1 0 0.1 40 90
Joint 2
5000 500 2 0 0 1 30 90
"""

#: A closed joint boundary around a region of no material (its seed is material 0),
#: an open one inside soilA, and a network trace, in the fixture's v6 geometry.
_JOINT_BOUNDARIES = """  boundary 3 start:
    type: "joint"
    end condition: 0
    vertices start:
      dpoint array start:
        num points: 5
        0: 2, 6
        1: 6, 6
        2: 6, 8
        3: 2, 8
        4: 2, 6
      dpoint array end:
    vertices end:
    segment vertex data start:
      segment joint property start:
        segment 1 property: 0
        segment 2 property: 0
        segment 3 property: 0
        segment 4 property: 0
      segment joint property end:
    segment vertex data end:
  boundary 3 end:
  boundary 4 start:
    type: "joint"
    end condition: 0
    vertices start:
      dpoint array start:
        num points: 3
        0: 8, 5
        1: 12, 7
        2: 16, 7
      dpoint array end:
    vertices end:
    segment vertex data start:
      segment joint property start:
        segment 1 property: 1
        segment 2 property: 1
      segment joint property end:
    segment vertex data end:
  boundary 4 end:
v6 geometry end:

joint networks start:
  num joint networks: 1
  joint network 1 start:
    use multiple sets: 0
    num joint sets: 1
    joint set 0 start:
      is used: yes
      joint prop index: 0
      cross bed joint prop index: 1
      cross bed joint segment index: 1
      joint model type: "cross jointed"
      num joint segments: 2
      joint segment 0 start:
        x1: 20
        y1: 0
        x2: 40
        y2: 20
        num diz: 1
        diz start:
          0 mesh id: 0
          0 pts start:
            dpoint array start:
              num points: 3
              0: 25, 5
              1: 30, 10
              2: 35, 15
            dpoint array end:
          0 pts end:
        diz end:
      joint segment 0 end:
      joint segment 1 start:
        x1: 22
        y1: 16
        x2: 38
        y2: 6
        num diz: 1
        diz start:
          0 mesh id: 1
          0 pts start:
            dpoint array start:
              num points: 2
              0: 22, 16
              1: 38, 6
            dpoint array end:
          0 pts end:
        diz end:
      joint segment 1 end:
    joint set 0 end:
  joint network 1 end:
joint networks end:
"""

_VOID_SEED = """  element 2 start:
    P1: 3, 7
    P2: 4, 7
    P3: 3, 7.5
    materials start:
      stage 1: 0
    materials end:
  element 2 end:
materials mesh end:"""


def _write_joint_fez(td, stem, **kw):
    return _write_fez_x(td, stem, replace=(
        ("material properties:\nsoilA", _JOINT_DECK + "\nmaterial properties:\nsoilA"),
        ("  num boundaries: 2", "  num boundaries: 4"),
        ("v6 geometry end:\n", _JOINT_BOUNDARIES),
        ("materials mesh end:", _VOID_SEED)), **kw)


def check_rs2_joints():
    """B14. Joint boundaries and networks onto the joints sheet; the zones they cut."""
    fails = []
    nan = float("nan")
    with tempfile.TemporaryDirectory() as td:
        d, (sd, cav) = _fez(_write_joint_fez(td, "j"))
        _, (sdm, _) = _fez(_write_joint_fez(td, "jm", units="Metric MPa",
                                            rhof="0.00100034", row1=_row(0.019),
                                            row2=_row(0.02)))
    rows = {r["label"]: r for r in sd["joint_lines"]}

    def same(a, b):
        return (a != a and b != b) or _close(a, b, 1e-9)

    want = {
        "jb2-01": ((8, 5, 12, 7), (2.0, 30.0, 1.0, 25.0, 5.0, 1.0, 5000.0, 500.0, "no")),
        "jb2-02": ((12, 7, 16, 7), (2.0, 30.0, 1.0, 25.0, 5.0, 1.0, 5000.0, 500.0, "no")),
        "net1-001": ((25, 5, 35, 15), (0.1, 40.0, nan, nan, nan, 0.0, 1e5, 1e4, "")),
        "net1x-002": ((22, 16, 38, 6), (2.0, 30.0, 1.0, 25.0, 5.0, 1.0, 5000.0, 500.0,
                                        "no")),
    }
    if sorted(rows) != sorted(want):
        fails.append(f"joint rows {sorted(rows)}, expected {sorted(want)} (the closed "
                     f"joint around the empty region lies on the model's outline and "
                     f"is left out)")
    keys = ("c", "phi", "c_res", "phi_res", "dil", "t_cut", "kn", "ks")
    for lab, (xy, vals) in want.items():
        r = rows.get(lab)
        if r is None:
            continue
        got_xy = (r["x1"], r["y1"], r["x2"], r["y2"])
        if not all(_close(a, b) for a, b in zip(got_xy, xy)) or \
                not all(same(r[k], v) for k, v in zip(keys, vals)) or r["jred"] != vals[-1]:
            fails.append(f"joint {lab}: {got_xy} {[r[k] for k in keys]} {r['jred']!r}")
    rm = {r["label"]: r for r in sdm["joint_lines"]}.get("jb2-01")
    if not rm or not (_close(rm["c"], 2000) and _close(rm["kn"], 5e6)
                      and _close(rm["t_cut"], 1000) and _close(rm["c_res"], 1000)):
        fails.append(f"a joint in an MPa model was not converted to kPa: {rm}")
    area = sum(p["polygon"].area for p in sd["polygons"])
    full = 0.5 * (9 + 18) * 20 + 18 * 20
    if not _close(area, full - 8.0, 1e-9) or any(p["polygon"].interiors
                                                 for p in sd["polygons"]):
        fails.append(f"the region of no material inside the closed joint was not left "
                     f"out of hole-free zones: {area:g} of {full - 8.0:g}")
    if not _has(cav, "joints sheet", "4 row(s)") or not _has(cav, "4 joint segment(s)",
                                                              "outline"):
        fails.append("the joints and the segments left out were not reported")
    if not _has(cav, "residual"):
        fails.append("joint 2's drop in tensile strength was not reported")
    return fails


_SUPPORT_DECK = """cbeam1 = formulation: geotextile materialType: 1 EA: 2000 Ft: 50 Ftr: 10
cjoint1 = formulation: joint Jolinear: 1 Ks: 1000 Kn: 10000 PWP: 0 IJD: 1 slip: 1 Cjo: 2 Ajo: 25 Tjo: 0 CResjo: 2 AResjo: 25 TResjo: 0 dilation: 0
bolt1 = formulation: bolt E: 2e+08 sigmay: 400000 d: 0.025
bolt2 = formulation: bolt E: 2e+08 sigmay: 400000 d: 0.025

bolt properties:
Bolt 1
1 0.025 2e+08 196.35 196.35 0 1.5 0 0
Bolt 2
0 0.025 2e+08 196.35 196.35 0 1.5 0 0
"""

_SUPPORT_GEOMETRY = """  boundary 3 start:
    type: "pile_geotextile"
    end condition: 0
    vertices start:
      dpoint array start:
        num points: 3
        0: 0, 7
        1: 7, 7
        2: 14, 7
      dpoint array end:
    vertices end:
    segment vertex data start:
      segment joint property start:
        segment 1 property: 0
        segment 2 property: 0
      segment joint property end:
    segment vertex data end:
  boundary 3 end:
v6 geometry end:

bolts start:
  num bolts: 2
  bolt 1 start:
    vertices start:
      dpoint array start:
        num points: 2
        0: 30, 18
        1: 24, 12
      dpoint array end:
    vertices end:
    property: 0
  bolt 1 end:
  bolt 2 start:
    vertices start:
      dpoint array start:
        num points: 2
        0: 34, 18
        1: 28, 12
      dpoint array end:
    vertices end:
    property: 1
  bolt 2 end:
bolts end:

nodes:  total: 7
1 x: 0 y: 0
2 x: 0 y: 3
3 x: 0 y: 6
4 x: 0 y: 9
5 x: 40 y: 6
6 x: 40 y: 12
7 x: 40 y: 18

restraints:
n: 1 tx: 0 ty: 0
n: 2 tx: 0 ty: {ty}
n: 3 tx: 0 ty: {ty}
n: 4 tx: 0 ty: {ty}
n: 5 tx: 0 ty: {ty}
n: 6 tx: 0 ty: {ty}
n: 7 tx: 0 ty: {ty}
"""


def _write_support_fez(td, stem, ty="0", **kw):
    return _write_fez_x(td, stem, replace=(
        ("material properties:\nsoilA", _SUPPORT_DECK + "\nmaterial properties:\nsoilA"),
        ("  num boundaries: 2", "  num boundaries: 3"),
        ("v6 geometry end:\n", _SUPPORT_GEOMETRY.format(ty=ty))), **kw)


def check_rs2_supports():
    """B15. A geotextile liner and its interface; a fully bonded bolt; RS2-24's liner."""
    nan = float("nan")
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_support_fez(td, "s"))
    rows = sd["reinforcement_lines"]
    liner = [r for r in rows if r["type"] == "geosynthetic"]
    bolts = [r for r in rows if r["type"] == "nail"]
    want = {"x1": 0.0, "y1": 7.0, "x2": 14.0, "y2": 7.0, "t_max": 50.0, "t_res": 10.0,
            "E": 2000.0, "area": 1.0, "dir": "axial", "appl": "passive", "joint": "yes",
            "kn": 10000.0, "ks": 1000.0, "adhesion": 2.0, "delta": 25.0, "tend1": 0.0,
            "tend2": 0.0, "spacing": 1.0}
    if len(liner) != 1 or any(
            (liner[0][k] != v if isinstance(v, str) else not _close(liner[0][k], v))
            for k, v in want.items()):
        fails.append(f"the liner (collinear, one row) imported as {liner}")
    area = math.pi * 0.025 ** 2 / 4
    if len(bolts) != 1 or not (
            _close(bolts[0]["t_max"], 400000 * area / 1.5, 1e-9)
            and _close(bolts[0]["area"], area / 1.5, 1e-9)
            and _close(bolts[0]["spacing"], 1.5) and bolts[0]["lp1"] == 0.0
            and bolts[0]["lp2"] == 0.0 and bolts[0]["t_res"] != bolts[0]["t_res"]):
        fails.append(f"the fully bonded bolt imported as {bolts}")
    if not _has(cav, "1 RS2 geotextile liner") or not _has(cav, "1 RS2 fully bonded bolt",
                                                           "APPROXIMATELY"):
        fails.append("the liner or the bolt was not reported")
    if not _has(cav, "1 RS2 bolt(s) of a type other than fully bonded", "NOT imported"):
        fails.append("the end anchored bolt was not reported as left out")
    if sd["side_bc"] != "fixed":
        fails.append(f"sides held both ways imported Side BC {sd['side_bc']!r}")
    with tempfile.TemporaryDirectory() as td:
        _, (sd2, _) = _fez(_write_support_fez(td, "r", ty="free"))
    if sd2["side_bc"] != "rollers":
        fails.append(f"sides held in x only imported Side BC {sd2['side_bc']!r}")
    path = _native("slope stability #024_01.fez")
    if path:
        _, (sd, _) = _fez(path)
        r = sd["reinforcement_lines"]
        if len(r) != 1 or not (
                _close(r[0]["t_max"], 200) and r[0]["t_res"] == 0.0
                and _close(r[0]["E"] * r[0]["area"], 200000) and r[0]["joint"] == "yes"
                and _close(r[0]["kn"], 1e5) and _close(r[0]["ks"], 1e4)
                and _close(r[0]["delta"], 30.96) and r[0]["adhesion"] == 0.0
                and {r[0]["x1"], r[0]["x2"]} == {-50.0, -1.107}):
            fails.append(f"#024_01's geotextile (RS2-24) imported as {r}")
    path = _imported("slope stability #060-slope7.fez")
    if path:
        _, (sd, _) = _fez(path)
        r = sd["reinforcement_lines"]
        if len(r) != 5 or not all(_close(x["t_max"] * x["spacing"], 25918.1, 1e-5)
                                  and _close(x["spacing"], 5.0) for x in r):
            fails.append(f"#060-slope7's five bolts imported as {r}")
    return fails


def check_rs2_round_trip_b():
    """B16. SSR zones, joints, supports and Side BC survive the writer and the loader."""
    from xslope.fileio import save_slope_data_to_xlsx, load_slope_data
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (a, _) = _fez(_write_fez_x(td, "z", _SSR_BLOCK))
        _, (b, _) = _fez(_write_joint_fez(td, "j"))
        _, (c, _) = _fez(_write_support_fez(td, "s"))
        back = []
        for k, sd in enumerate((a, b, c)):
            out = os.path.join(td, f"{k}.xlsx")
            _quiet(save_slope_data_to_xlsx, sd, out)
            back.append(_quiet(load_slope_data, out))
    za = [(z["kind"], len(z["polygon"])) for z in a["ssr_zones"]]
    zb = [(z["kind"], len(z["polygon"])) for z in back[0].get("ssr_zones") or []]
    if za != zb:
        fails.append(f"SSR zones {za} came back {zb}")
    ja = [(r["label"], round(r["c"], 9), round(r["kn"], 6), r["jred"])
          for r in b["joint_lines"]]
    jb = [(r["label"], round(r["c"], 9), round(r["kn"], 6), r["jred"])
          for r in back[1].get("joint_lines") or []]
    if ja != jb:
        fails.append(f"joint rows {ja} came back {jb}")
    ra = [(r["type"], round(r["t_max"], 6), r["joint"], r["spacing"])
          for r in c["reinforcement_lines"]]
    rb = [(r["type"], round(r["t_max"], 6), r["joint"], r["spacing"])
          for r in back[2].get("reinforcement_lines") or []]
    if ra != rb or back[2].get("side_bc") != "fixed":
        fails.append(f"supports {ra} / Side BC fixed came back {rb} / "
                     f"{back[2].get('side_bc')!r}")
    return fails


_MC_LINE = ("  C: 5 phi: 30 dil: 0 T: 5 Cr: 5 phir: 30 Tr: 5 Apply_SSR: 1 Phi_b: 0 "
            "Air_Entry: 0 UseUnsaturated: 0")


def check_rs2_strengths():
    """B17. Hoek-Brown as hb, the power curve as pow, Drucker-Prager as its plane-strain
    Mohr-Coulomb; RS2-31's, RS2-30's and #056's own files."""
    from xslope.hoekbrown import hb_constants
    fails = []
    mb, s, a = hb_constants(40.0, 10.0, 0.3)
    lines = {
        "hb": f"  ucs: 5000 mb: {float(mb)!r} s: {float(s)!r} a: {float(a)!r} mbr: {float(mb)!r} "
              f"sr: {float(s)!r} ar: {float(a)!r} "
              f"dil: 0 TensileFlag: 1 TensionCutoffOptions: 0 TensionCutoff: 0 Apply_SSR: 1",
        "pow": "  a: 2 b: 0.7 c: 1 d: 0.5 Waviness: 0 DilationRatio: 0 a_r: 2 b_r: 0.7 "
               "c_r: 1 d_r: 0.5 Waviness_r: 0 Apply_SSR: 1",
        "dp": "  KC: 19.696 phi: 0.174 dil: 0 T: 20 KCr: 19.696 phir: 0.174 Tr: 0 "
              "Apply_SSR: 1"}
    models = {"hb": "GeneralizedHoekBrown", "pow": "PowerCurve", "dp": "DruckerPrager"}
    got = {}
    with tempfile.TemporaryDirectory() as td:
        for k, ln in lines.items():
            _, got[k] = _fez(_write_fez_x(td, k, replace=((_MC_LINE, ln),),
                                          model=models[k]))
        _, got["pow_mpa"] = _fez(_write_fez_x(td, "pm", replace=((_MC_LINE, lines["pow"]),),
                                              model="PowerCurve", units="Metric MPa",
                                              rhof="0.00100034", row1=_row(0.019),
                                              row2=_row(0.02)))
    m = got["hb"][0]["materials"][0]
    if m["option"] != "hb" or not all(_close(m[k], v, 1e-6) for k, v in (
            ("hb_sci", 5000), ("hb_gsi", 40), ("hb_mi", 10), ("hb_d", 0.3))):
        fails.append(f"Hoek-Brown from mb, s, a came back {m}")
    m = got["pow"][0]["materials"][0]
    if m["option"] != "pow" or (m["pow_a"], m["pow_b"], m["pow_c"], m["pow_d"]) != \
            (2.0, 0.7, 1.0, 0.5):
        fails.append(f"the power curve came back {m}")
    m = got["pow_mpa"][0]["materials"][0]
    if not (_close(m["pow_a"], 2 * 1000 ** 0.3) and _close(m["pow_c"], 1000)
            and _close(m["pow_d"], 500)):
        fails.append(f"a power curve in MPa was not rescaled to kPa: {m}")
    m, cav = got["dp"][0]["materials"][0], got["dp"][1]
    if m["option"] != "mc" or not (_close(m["c"], 20, 2e-4) and _close(m["phi"], 10, 3e-3)
                                   and m["t_cut"] == 20.0):
        fails.append(f"Drucker-Prager came back {m}")
    if not _has(cav, "Drucker-Prager", "APPROXIMATELY") or not _has(cav, "Tr = 0"):
        fails.append("the Drucker-Prager conversion or its tension drop was not reported")
    for path, want in (
            (_native("slope stability #031-powecurve.fez"),
             {"option": "hb", "hb_sci": 113.132, "hb_gsi": 5.0, "hb_mi": 50.0}),
            (_imported("slope stability #040.fez"),
             {"option": "pow", "pow_a": 2.0, "pow_b": 0.7, "pow_c": 0.0, "pow_d": 0.0}),
            (_native("slope stability #056_02 (case1-dp).fez"),
             {"option": "mc", "c": 20.0, "phi": 10.0})):
        if not path:
            continue
        m = _fez(path)[1][0]["materials"][0]
        if any((m[k] != v) if isinstance(v, str) else not _close(m[k], v, 3e-3)
               for k, v in want.items()):
            fails.append(f"{os.path.basename(path)}: {[(k, m[k]) for k in want]}, "
                         f"expected {want}")
    return fails


_GRID_WATER = """
newmaterialsprop 1 start:
  iStaticWaterMode: 4
  piezo_to_use: 0
newmaterialsprop 1 end:
newmaterialsprop 2 start:
  iStaticWaterMode: 4
  piezo_to_use: 0
newmaterialsprop 2 end:

gwgrids:
1
3
1
Default Grid
0 5 2 10
1 30 2 10
2 30 10 10

element types:
cst_element = type: solid order: linear shape: tri

nodes:  total: 5
1 x: 0 y: 0
2 x: 40 y: 0
3 x: 40 y: 18
4 x: 20 y: 18
5 x: 0 y: 9

elements:
1 type: cst_element nodes: [1,2,3] material: soilB
2 type: cst_element nodes: [1,3,4] material: soilA
3 type: cst_element nodes: [1,4,5] material: soilA

pore pressure:
n: 1 u: 98.1
n: 2 u: 98.1
n: 3 u: 0
n: 4 u: 0
n: 5 u: 9.81
"""


def check_rs2_grid():
    """B18. A pore-pressure grid as the field RS2 solved from it; RS2-9's own file."""
    import numpy as np
    from xslope.mesh import interpolate_at_point
    from xslope.fileio import load_slope_data
    from xslope.rs2 import import_fez
    fails = []
    with tempfile.TemporaryDirectory() as td:
        path = _write_fez_x(td, "g", _GRID_WATER,
                            replace=(("material piezos:\n 1\n 1", "material piezos:\n 0\n 0"),))
        _, (sd, cav) = _fez(path)
        out = os.path.join(td, "g.xlsx")
        _quiet(import_fez, path, None, out)
        back = _quiet(load_slope_data, out)
    if [m["u"] for m in sd["materials"]] != ["seep", "seep"] or sd.get("mesh") is None:
        fails.append(f"the grid's materials took u = {[m['u'] for m in sd['materials']]}")
    else:
        mesh, u = sd["mesh"], sd["seep_u"]
        v = interpolate_at_point(mesh["nodes"], mesh["elements"], mesh["element_types"], u,
                                 (20.0, 3.0))
        # (20, 3) lies in element 1 (nodes 1, 2, 3): u = 98.1 (1 - 3 / 18)
        if len(mesh["nodes"]) != 5 or not _close(v, 98.1 * (1 - 3 / 18), 1e-9):
            fails.append(f"RS2's field came back {len(mesh['nodes'])} nodes, {v} at (20, 3)")
    if not _has(cav, "grid", "APPROXIMATELY", "u = 'seep'"):
        fails.append("the grid's field was not reported")
    if back.get("seep_u") is None or len(back["seep_u"]) != 5 or \
            [m["u"] for m in back["materials"]] != ["seep", "seep"]:
        fails.append("the field did not travel with import_fez's input file")
    path = _native("slope stability #009.fez")
    ref = os.path.join(_REPO, "docs", "verification", "files", "rocscience", "rs2_9.xlsx")
    if path and os.path.isfile(ref):
        _, (sd, _) = _fez(path)
        rf = _quiet(load_slope_data, ref)
        mesh, u = sd["mesh"], sd["seep_u"]
        diffs = []
        for (x, y), ur in zip(rf["mesh"]["nodes"], rf["seep_u"]):
            v, ok = interpolate_at_point(mesh["nodes"], mesh["elements"],
                                         mesh["element_types"], u, (x, y),
                                         return_found=True)
            if ok:
                diffs.append(abs(v - ur))
        if len(diffs) < 2000 or np.mean(diffs) > 0.05 or max(diffs) > 3.0:
            fails.append(f"#009's field against the hand-built RS2-9 field: "
                         f"{len(diffs)} nodes, mean {np.mean(diffs):.3g}, worst "
                         f"{max(diffs):.3g}")
    return fails


def check_rs2_water_colors_srf():
    """B19. A ponded load across its piezometric line; RS2's colors; the SRF note."""
    import xslope.rs2 as r2
    from shapely.geometry import LineString
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fez_x(td, "p", replace=(
            ("      usesPiezos: no", "      usesPiezos: yes"),
            ("      piezoID: 0", "      piezoID: 1"),
            ("      magnitude1: 0", "      magnitude1: 1"),
            ("        0: 0, 9\n        1: 0, 4.5", "        0: 10, 5\n        1: 30, 14"))))
        d, _ = _fez(_write_fez_x(td, "c", "\ncolors:\n  materials\n   01   242 206 000 0 0 "
                                          "000 000 000\n   02   060 179 113 0 0 000 000 "
                                          "000\n"))
    blk = sd["dloads"][0] if sd["dloads"] else []
    pl = LineString([(0, 9), (20, 9), (40, 15)])
    worst = 0.0
    for k in range(101):
        x, y = 10 + 0.2 * k, 5 + 0.09 * k
        want = sd["gamma_water"] * max(0.0, r2._y_on(pl, x) - y)
        got = r2._block_magnitude_at(blk, LineString([(p["X"], p["Y"]) for p in blk])
                                     .project(LineString([(x, y), (x, y)]).centroid))
        worst = max(worst, abs(got - want))
    if not blk or worst > 1e-9:
        fails.append(f"a ponded load crossing its piezometric line is off by {worst:g}")
    if r2.rs2_style(d) != {"materials": {"0": {"color": "#f2ce00"},
                                         "1": {"color": "#3cb371"}}}:
        fails.append(f"RS2's colors came back {r2.rs2_style(d)}")
    t29 = _tutorial("Tutorial 29 Tensile Strength.fez")
    slmd = _tutorial("Tutorial 29 Tensile Strength.slmd")
    if t29 and slmd:
        from xslope.slide2 import read_slide2, slide2_style
        if r2.rs2_style(r2.read_fez(t29)) != slide2_style(read_slide2(slmd), 0):
            fails.append("Tutorial 29's RS2 colors differ from its Slide2 model's")
    if sd.get("ssrm_f_min") is not None or not _has(cav, "automatic SRF search",
                                                    "left blank"):
        fails.append("RS2's SRF settings were carried as the SSRM bracket")
    return fails


CHECKS = [
    ("1. Slide2 water table Type", check_s2_water_type),
    ("2. Slide2 Shear/Normal function", check_s2_shear_normal),
    ("3. Slide2 key with no value", check_s2_kv_empty),
    ("4. Slide2 ru", check_s2_ru),
    ("5. Slide2 seismic sign", check_s2_seismic_sign),
    ("6. Slide2 crack water from the table", check_s2_crack_water),
    ("7-10. Slide2 names, gamma_sat, phi_b, slices", check_s2_materials),
    ("11. Slide2 notes", check_s2_notes),
    ("12. layer-top note direction", check_cp_layer_top_note),
    ("B1. Slide2 supports", check_s2_supports),
    ("B2. Slide2 distributed loads", check_s2_loads),
    ("B3. Slide2 rapid drawdown", check_s2_rapid_drawdown),
    ("B4-B5. Slide2 Hoek-Brown and SHANSEP", check_s2_hoek_brown_shansep),
    ("B6. Slide2 LEM method and search window", check_s2_methods_window),
    ("B7. Slide2 weak layers", check_s2_weak_layers),
    ("B8. Slide2 random variables", check_s2_random_variables),
    ("B9-B11. Slide2 names, colors, transient", check_s2_names_colors_transient),
    ("B12. Slide2 batch B round trip", check_s2_round_trip),
    ("13. RS2 piezometric line Type", check_rs2_piezo_type),
    ("14. RS2 model in MPa", check_rs2_mpa),
    ("15. RS2 total-head ponded water", check_rs2_total_head),
    ("16. RS2 line loads", check_rs2_line_loads),
    ("17-19. RS2 seismic, K0, Tension SRF", check_rs2_settings),
    ("20. RS2 last stage", check_rs2_stage),
    ("21. RS2 counts", check_rs2_counts),
    ("22. RS2 notes", check_rs2_notes),
    ("B13. RS2 SSR search and exclusion areas", check_rs2_ssr_zones),
    ("B14. RS2 joints", check_rs2_joints),
    ("B15. RS2 supports and Side BC", check_rs2_supports),
    ("B16. RS2 batch B round trip", check_rs2_round_trip_b),
    ("B17. RS2 Hoek-Brown, power curve, Drucker-Prager", check_rs2_strengths),
    ("B18. RS2 pore-pressure grid", check_rs2_grid),
    ("B19. RS2 ponded load, colors, SRF", check_rs2_water_colors_srf),
]


def run():
    """Every check; returns a list of failure strings (empty = pass)."""
    if not os.path.isdir(_WORK):
        print("rocscience import: Rocscience's own files are not here; only the "
              "built-file checks run.")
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
    print("rocscience import:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll Rocscience import checks passed.")


if __name__ == "__main__":
    main()
