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
   B1. SUPPORTS: a grouted tieback's and a soil nail's envelopes are Slide2's force
       diagrams point for point; geosynthetics, end anchored supports and RSPile piles
       (Tutorials 06, 37).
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
  RS2, finite element groundwater (decision 844a: the seepage model is set up, where
  it once imported as zero pore pressure)
   B20. A STEADY ANALYSIS: u = 'seep', head boundaries and the exit face along the
       boundary from RS2's nodes and edges, conductivity, anisotropy, storage, a
       user-defined table fitted, the Simple curve a named stand-in, the Time unit, and
       a computed-pore-pressure ponded load priced from its head boundary.
   B21. A TRANSIENT ANALYSIS: a time function checking node elevation as a reservoir
       series on the tseep sheet, the run to the last stage and its stability time, and
       a ponded load read at that instant (none once the water has gone).
   B22. LOUD NOTES for what cannot cross: an infiltration edge, a condition removed in a
       later stage, an unread conductivity model, and missing conductivities. A model
       with no seepage face is solved saturated-unsaturated like RS2's, so it gets no
       such note.
   B23. All of it through import_fez's .xlsx and the loader, into the state of an
       unsolved seepage workbook.
   B24. Rocscience's own #071 (Slide2 import) and #102 at 60 h.
   B25. The still-water note only where preflight refuses; a HEAD ON ONE NODE as a head
       at that one point, which preflight takes and the mesh holds at one node, with no
       sliver; coincident nodes; a log-spaced conductivity table.
   B26. A seepage face in pieces comes across whole; stage changes to its edges.
   B27. A ponded load across two head boundaries; a head on an internal zone edge.
   B28. Stage history of elevation-checked functions, unread settings, Gardner h0.
   B29. Rocscience's own groundwater #004, whose drain toe RS2 holds at one node: one
       node held at (21.9, 0), no sliver, and preflight takes it.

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
  anchor5 = type: 3 fa: 1 sp: 1.2 cap: 110 factor_flag: 0 pc: 30 bst: 0 bs: 15 shear_cap_flag: 0 comp_cap_flag: 0 fo_flag: 1 fo_ang: 30 sn_tensile_capacity: 110 sn_plate_capacity: 30
  anchor6 = type: 5 fa: 0 sp: 1 cap: 10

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
  Other F    red: 128  green: 128  blue: 0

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
  6 x1: 21 y1: 6 x2: 7 y2: 10.2  material: anchor5 group_id: 5
  7 x1: 8 y1: 10.8 x2: 18 y2: 9  material: anchor6 group_id: 6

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


def _slide2_nail_diagram(s, L, cap, pc, bs):
    """Slide2's soil nail force at distance s from its head (the end at the face):
    the smallest of the tensile capacity, stripping (the plate plus the bond in front
    of the point) and pullout (the bond behind it)."""
    return min(cap, pc + bs * s, bs * (L - s))


def check_s2_supports():
    """B1. Tiebacks, soil nails, geosynthetics and end anchored supports onto the
    reinforce sheet, RSPile piles onto the piles sheet; Tutorials 06 and 37."""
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
    nails = [r for r in sd["reinforcement_lines"] if r["label"] == "Nail E"]
    if len(nails) != 2:
        fails.append(f"{len(nails)} of the 2 soil nails were imported")
    for k, nl in enumerate(nails):
        if (nl["type"], nl["dir"], nl["appl"], nl["spacing"]) != ("nail", "axial",
                                                                 "passive", 1.2):
            fails.append(f"soil nail {k + 1} came in as {nl['type']} {nl['dir']} "
                         f"{nl['appl']} spacing {nl['spacing']}")
        # The first nail is drawn from the face, the second toward it.
        p1, p2 = (nl["x1"], nl["y1"]), (nl["x2"], nl["y2"])
        L = _m.dist(p1, p2)
        head_first = k == 0
        worst = 0.0
        for j in range(101):
            d1 = L * j / 100
            s = d1 if head_first else L - d1
            want = _slide2_nail_diagram(s, L, 110.0, 30.0, 15.0) / 1.2
            got = reinforce_available_tension(d1, L - d1, nl["t_max"], nl["lp1"],
                                              nl["lp2"], nl["tend1"], nl["tend2"])
            worst = max(worst, abs(want - got))
        if worst > 1e-9:
            fails.append(f"soil nail {k + 1}'s envelope misses Slide2's force diagram "
                         f"by {worst:.3g}")
    if not _has(cav, "Nail E", "soil nail", "plate capacity 30"):
        fails.append("the soil nails' note does not name them and their plate")
    if "Other F" in rows or not _has(cav, "Other F", "NOT imported", "lower"):
        fails.append("a support type the import does not read was imported or not named")
    if sd.get("reinforce_lines") is None or len(sd["reinforce_lines"]) != 5:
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
    """B9-B11. Model names in the scenario list, colors, and a transient groundwater
    analysis arriving as XSLOPE's own seepage model (844a)."""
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
        if sd.get("piezo_line") or not all(m["u"] == "seep" for m in sd["materials"]) \
                or (sd.get("tseep") or {}).get("stability_time") != 50.0 \
                or _has(cav, "WRONG"):
            fails.append("Tutorial 19's transient groundwater did not import as a "
                         "seepage model read at its last stage")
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


# --------------------------------------------------------------------------------------
# RS2, finite element groundwater (decision 844a): the seepage model is set up
# --------------------------------------------------------------------------------------

# The fixture's boundary is (0,0)-(40,0)-(40,18)-(20,18)-(0,9), soilA above y = 4.5 and
# soilB below. These are the mesh nodes RS2 attaches its conditions to: the left side
# and the base, the right side, the crest and the face.
_FE_NODES = """
nodes:  total: 14
1 x: 0 y: 0
2 x: 0 y: 3
3 x: 0 y: 6
4 x: 0 y: 9
5 x: 10 y: 13.5
6 x: 20 y: 18
7 x: 30 y: 18
8 x: 40 y: 18
9 x: 40 y: 12
10 x: 40 y: 6
11 x: 40 y: 0
12 x: 30 y: 0
13 x: 20 y: 0
14 x: 10 y: 0
"""

_FE_MATERIALS = """
newmaterialsprop 1 start:
  iStaticWaterMode: 0
  piezo_to_use: 0
newmaterialsprop 1 end:
newmaterialsprop 2 start:
  iStaticWaterMode: 0
  piezo_to_use: 0
newmaterialsprop 2 end:

groundwater_material_properties:
 gw_mode: 0  condy: 0.5 kangle: 10  SK: 1e-06 stype: General  wc: 0.3 res_wc: 0.05 use_mv: 3 mv: 0.001
 gw_mode: 4  condy: 1 kangle: 0  gw_user_index: 0  wc: 0.4 res_wc: 0 use_mv: 3 mv: 0.0005

user defined groundwater function start:
  function_name: "Clay table"
  function_index: 0
  function_points start:
    dpoint array start:
      num points: 3
      0: 0, 2e-06
      1: 9.81, 2e-07
      2: 98.1, 2e-08
    dpoint array end:
  function_points end:
  function_wc_points start:
    dpoint array start:
      num points: 2
      0: 0, 0.4
      1: 100, 0.1
    dpoint array end:
  function_wc_points end:
  function_id: 0
user defined groundwater function end:

stages and time:
  stage time units: "hours"
  metric permeability: "meters/second"
  imperial permeability: "feet/second"
  num stages: {n_stages}
{stages}
"""


def _fe_node(i, nid, typ="total head", val=0, fn=-1, seep="no"):
    return (f"      node {i} start:\n        id: {nid}\n        type: \"{typ}\"\n"
            f"        val: {val}\n        seep: {seep}\n        time_fn_id: {fn}\n"
            f"      node {i} end:\n")


def _fe_edge(i, a, b, typ="unknown seepage"):
    return (f"      edge {i} start:\n        node head: {a}\n        node tail: {b}\n"
            f"        type: \"{typ}\"\n        val: 0\n        time_fn_id: -1\n"
            f"      edge {i} end:\n")


def _fe_bcs(stage_nodes, stage_edges):
    """A ``groundwater boundary conditions`` block from per-stage lists."""
    out = ["groundwater boundary conditions start:\n  nodal GWBCs start:\n"]
    for k, nodes in enumerate(stage_nodes, 1):
        out.append(f"    stage #{k} start:\n      num nodes changed: {len(nodes)}\n")
        out += [_fe_node(i, *n) for i, n in enumerate(nodes)]
        out.append(f"    stage #{k} end:\n")
    out.append("  nodal GWBCs end:\n  edge GWBCs start:\n")
    for k, edges in enumerate(stage_edges, 1):
        out.append(f"    stage #{k} start:\n      num edges changed: {len(edges)}\n")
        out += [_fe_edge(i, *e) for i, e in enumerate(edges)]
        out.append(f"    stage #{k} end:\n")
    out.append("  edge GWBCs end:\ngroundwater boundary conditions end:\n")
    return "".join(out)


# Right side held at 15 (nodes 9-11), left side and its base corner at 6 (1-3), and
# the face and the left side above the water a seepage face (edges 3-4, 4-5, 5-6).
_FE_STEADY_NODES = [[(11, "total head", 15), (10, "total head", 15),
                     (9, "total head", 15), (1, "total head", 6), (2, "total head", 6),
                     (3, "total head", 6)]]
_FE_EXIT = [[(3, 4), (4, 5), (5, 6)]]

_FE_DRAWDOWN = """
user defined transient function start:
  function_name: "Drawdown"
  function_type: 2
  function_id: 1
  function_index: 0
  function_elevcheck: yes
  function_points start:
    dpoint array start:
      num points: 2
      0: 0, 15
      1: 10, 8
    dpoint array end:
  function_points end:
user defined transient function end:
"""


def _write_fe_fez(td, stem, transient=False, nodes=None, edges=None, extra="",
                  calc_pwp=True, more_nodes="", more_replace=()):
    """The synthetic model with an RS2 finite element groundwater analysis: steady, or
    transient (stage 2 at 50 hours, where the right side follows the Drawdown
    function). Its left-side ponded load takes its pressure from RS2's computed pore
    pressure."""
    if transient:
        stages = ("  stage 1 start:\n    time: 0\n  stage 1 end:\n"
                  "  stage 2 start:\n    time: 50\n  stage 2 end:\n")
        nodes = nodes or _FE_STEADY_NODES + [[(11, "time total head", 15, 1),
                                              (10, "time total head", 15, 1),
                                              (9, "time total head", 15, 1)]]
        edges = edges or _FE_EXIT + [[]]
        gw = ('  gw_type: "Transient"\n  pore_fluid_uw: 9.81\n'
              '  transientInitialMethod start:\n'
              '    stage 1 initial method: "Finite Element Analysis"\n'
              '    stage 2 initial method: "Transient"\n'
              '  transientInitialMethod end:')
    else:
        stages = "  stage 1 start:\n    time: 0\n  stage 1 end:\n"
        nodes = nodes or _FE_STEADY_NODES
        edges = edges or _FE_EXIT
        gw = '  gw_type: "Finite Element Analysis"\n  pore_fluid_uw: 9.81'
    text = (_FE_MATERIALS.replace("{n_stages}", str(2 if transient else 1))
            .replace("{stages}", stages)
            + _FE_NODES.rstrip("\n") + "\n" + more_nodes + "\n"
            + (_FE_DRAWDOWN if transient else "") + _fe_bcs(nodes, edges) + extra)
    replace = [('  gw_type: "Static Analysis"', gw),
               ("material piezos:\n 1\n 1", "material piezos:\n 0\n 0")]
    if calc_pwp:
        replace.append(("      use_calculated_pwp: no", "      use_calculated_pwp: yes"))
    # A replacement in the groundwater part is made here; the rest go to the base model.
    for old, new in more_replace:
        if old in text:
            text = text.replace(old, new)
        else:
            replace.append((old, new))
    return _write_fez_x(td, stem, text, replace=replace)


def _bc_on(coords, *points, tol=1e-6):
    from shapely.geometry import LineString, Point
    line = LineString(coords if len(coords) > 1 else list(coords) * 2)
    return all(line.distance(Point(p)) <= tol for p in points)


# --------------------------------------------------------------------------------------
# A Slide2 model with a finite element groundwater analysis, built here
# --------------------------------------------------------------------------------------

# The nodes of Slide2's solver deck (.slw) on the boundary of _SLI's model: the base,
# the right side, the crest, the face (0,6)-(20,18) and the left side, and one on the
# zone edge inside.
_S2_FE_NODES = """nodes:
1 x: 0 y: 0
2 x: 10 y: 0
3 x: 20 y: 0
4 x: 30 y: 0
5 x: 40 y: 0
6 x: 40 y: 6
7 x: 40 y: 12
8 x: 40 y: 18
9 x: 30 y: 18
10 x: 20 y: 18
11 x: 10 y: 12
12 x: 0 y: 6
13 x: 0 y: 3
14 x: 20 y: 6
"""

_S2_GW_MAT = ("type: 0 water: 1 wtable: 0 c: {c} phi: {phi} uw: {uw} hutype: 0 gw_mode: 0 "
              "gw_user_index: -1 gw_k_ratio: {ratio} gw_k_angle: 0 gw_ks: {ks} SK: {ks} "
              "STYPE: General gw_wc: 0.4 gw_wcr: 0.1 gw_usemv: {usemv} gw_mv: 0.0002 "
              "gw_use_wc_for_phib: 0 gw_phi_b: 0 gw_aev: 0 withru: 0")

# Right side held at 15 (nodes 5-8); a zero-pressure stretch along the base (1-2), held
# at its own elevation; the face from the toe a seepage face, Slide2's "undefined"
# (11-12).
_S2_FE_STAGE1 = [(5, "total head", 15), (6, "total head", 15), (7, "total head", 15),
                 (8, "total head", 15), (1, "elev head", 0), (2, "elev head", 0),
                 (11, "undefined", 0), (12, "undefined", 0)]
# Stage 2: the right side follows function 1, which checks node elevation.
_S2_FE_STAGE2 = [(n, "total head time", 0, 1, "yes") for n in (5, 6, 7, 8)]


def _write_s2_fe(td, stem, transient=False, stage1=None, usemv=1, slw=True,
                 extra_nodes="", form="slmd", sli_extra=""):
    """A .slmd built from ``_SLI`` whose water is Slide2's finite element groundwater:
    steady, or transient (stages at 5 and 10 days, the right side drawn down from 15
    to 10 over the first 5). ``form`` "slim" writes a .slim holding the deck beside
    the .sli, and "sli" a .sli with the deck saved next to it; ``extra_nodes`` adds
    deck nodes and ``sli_extra`` text to the model."""
    md = ("  water: groundwater\n  transient: {t}\n  time_units: days\n"
          "  permeability_units_metric: meters/second\n").format(t="yes" if transient else "no")
    if transient:
        md += ("  use_date_for_stages: 0\n  Stage_number1: Stage 1\n  Stage_time1: 5\n"
               "  Stage_number2: Stage 2\n  Stage_time2: 10\n")
    soil1 = _S2_GW_MAT.format(c=5, phi=30, uw=19, ratio=1, ks="1e-05", usemv=usemv)
    soil2 = _S2_GW_MAT.format(c=25, phi=32, uw=20, ratio=0.5, ks="1e-07", usemv=1)
    sli = _SLI.format(methods="2", seismic="0", direction="right to left", soil1=soil1,
                      soil2=soil2, names="", slices="25", crack="", crack_type="dry")
    sli = sli.replace("  water: hu\n", md).replace("  transient: no\n", "")
    sli += ("\nuser defined bc:\n1  id: 1  bctype: total_head  elev_check: 1  num: 2  "
            "name: Drawdown\n    val: 0 time: 15\n    val: 5 time: 10\n")
    sli += sli_extra
    deck = ("model description:\n  version: 9.027\n\n" + _S2_FE_NODES + extra_nodes
            + "\n")
    if transient:
        deck += ("User Boundary Conditions:\nid: 1 bctype: total_head elev_flag: 1\n"
                 "nump: 2\n  1 time: 0 scale: 15\n  2 time: 5 scale: 10\n\n")
    stages = [stage1 or _S2_FE_STAGE1] + ([_S2_FE_STAGE2] if transient else [])
    deck += _fe_bcs(stages, [[] for _ in stages])
    if form == "sli":
        path = os.path.join(td, stem + ".sli")
        with open(path, "w") as fh:
            fh.write(sli)
        if slw:
            with open(os.path.join(td, stem + ".slw"), "w") as fh:
                fh.write(deck)
        return path
    if form == "slim":
        path = os.path.join(td, stem + ".slim")
        with zipfile.ZipFile(path, "w") as zf:
            zf.writestr(stem + ".sli", sli)
            if slw:
                zf.writestr(stem + ".slw", deck)
        return path
    guid = "{AAAAAAAA-0000-0000-0000-0000000000FE}"
    path = os.path.join(td, stem + ".slmd")
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(stem + ".slsp", "shared model description:\n  version: 9.027\n\n"
                    f"material types:\n  soil1 = {soil1}\n  soil2 = {soil2}\n")
        zf.writestr(guid + ".slsc", sli)
        if slw:
            zf.writestr(guid + ".slw", deck)
    return path


def _head_at(sd, value):
    return [h for h in sd["seepage_bc"]["specified_heads"] if h["head"] == value]


def check_s2_fe_groundwater():
    """B31. Slide2's finite element groundwater, steady and transient, comes across as
    XSLOPE's own seepage model (844a phase 2), with its ponded water derived (871a)."""
    import numpy as np
    from xslope.slide2 import read_slide2, slide2_to_slope_data
    fails = []
    with tempfile.TemporaryDirectory() as td:
        # Steady.
        sd, cav = _slide2(_write_s2_fe(td, "st"))
        if not all(m["u"] == "seep" for m in sd["materials"]):
            fails.append(f"steady: u came in as {[m['u'] for m in sd['materials']]}")
        m1, m2 = sd["materials"]
        if sd.get("time_unit") != "day" or not _close(m1["k1"], 0.864, 1e-6) \
                or not _close(m2["k2"], 0.5 * 0.00864, 1e-6) \
                or not _close(m1["Sy"], 0.3, 1e-9) or not _close(m1["Ss"], 0.0002 * 9.81, 1e-9):
            fails.append(f"steady: hydraulics came in as time {sd.get('time_unit')}, "
                         f"{[(m['k1'], m['k2'], m['Sy'], m['Ss']) for m in sd['materials']]}")
        right, base = _head_at(sd, 15.0), _head_at(sd, 0.0)
        if len(right) != 1 or not _bc_on(right[0]["coords"], (40, 0), (40, 18)):
            fails.append(f"steady: the right side's head came in as {right}")
        if len(base) != 1 or not _bc_on(base[0]["coords"], (0, 0), (10, 0)):
            fails.append(f"steady: the zero-pressure base came in as {base}")
        if not _bc_on(sd["seepage_bc"]["exit_face"], (0, 6), (10, 12)) \
                or _bc_on(sd["seepage_bc"]["exit_face"], (20, 18)):
            fails.append(f"steady: the seepage face came in as {sd['seepage_bc']['exit_face']}")
        if sd.get("water_loads") != "auto" or sd.get("tseep") or sd.get("piezo_line"):
            fails.append("steady: water loads should be auto, with no tseep and no piezo line")
        if not _has(cav, "zero-pressure boundary (P = 0)") or _has(cav, "WRONG"):
            fails.append(f"steady: notes {[c[:90] for c in cav if 'WRONG' in c or 'zero' in c]}")
        # Transient.
        path = _write_s2_fe(td, "tr", transient=True)
        sd, cav = _slide2(path)
        ts = sd.get("tseep") or {}
        res = [h for h in sd["seepage_bc"]["specified_heads"] if h.get("kind") == "reservoir"]
        if ts.get("stability_time") != 10.0 or len(res) != 1 or res[0]["head"] != "Drawdown":
            fails.append(f"transient: tseep {ts}, reservoir heads {res}")
        else:
            series = ts["series"]["Drawdown"]
            if not (_close(np.interp(0, ts["times"], series), 15)
                    and _close(np.interp(5, ts["times"], series), 10)
                    and _close(np.interp(10, ts["times"], series), 10)):
                fails.append(f"transient: the drawdown came in as {ts['times']}, {series}")
        if not _has(cav, "stage times (0, 5, 10") or _has(cav, "WRONG"):
            fails.append("transient: notes "
                         f"{[c[:90] for c in cav if 'stage' in c or 'WRONG' in c]}")
        if not _has(cav, "Water loads cell", "auto", "at t = 10"):
            fails.append("transient: the derived water's note does not name the stability time")
        d = read_slide2(path)
        sd0, cav0 = _quiet(slide2_to_slope_data, d, 0, stage=0)
        if sd0["tseep"]["stability_time"] != 5.0:
            fails.append(f"stage=0 read {sd0['tseep']['stability_time']}, not Slide2's 5")
        # One note names the stage read, and none still says the last.
        if not _has(cav0, "reads the frame at 5, Stage 1, the stage asked for") \
                or _has(cav0, "the last stage"):
            fails.append("stage=0: the notes do not name the one stage read "
                         f"{[c[:120] for c in cav0 if 'stage' in c]}")
        try:
            _quiet(slide2_to_slope_data, d, 0, stage=2)
            fails.append("stage=2 of a two-stage model did not raise")
        except ValueError:
            pass
        # m_v unchecked in a transient model, and a sloped zero-pressure stretch.
        sd, cav = _slide2(_write_s2_fe(td, "mv", transient=True, usemv=0))
        if not _has(cav, "MAY BE WRONG", "soil1", "water-content") \
                or sd["materials"][0].get("Ss") not in (None, ""):
            fails.append("m_v unchecked: Ss should be blank, with a loud note")
        sloped = [c for c in _S2_FE_STAGE1 if c[0] not in (11, 12)] + \
                 [(11, "elev head", 0), (12, "elev head", 0)]
        sd, cav = _slide2(_write_s2_fe(td, "zp", stage1=sloped))
        if not _has(cav, "MAY BE WRONG", "not level") \
                or not (_head_at(sd, 12.0) and _head_at(sd, 6.0)):
            fails.append("a sloped zero-pressure stretch: no loud note, or no one-point heads")
        # No solver deck: the water cannot come across.
        sd, cav = _slide2(_write_s2_fe(td, "nodeck", slw=False))
        if not _has(cav, "WILL BE WRONG") or any(m["u"] == "seep" for m in sd["materials"]):
            fails.append("a groundwater model with no solver deck did not say so")
        # Seepage-face nodes no face edge on the boundary takes up: two on the zone
        # edge inside (y = 6), one alone on the base between nodes with no condition,
        # and one inside a zone. The lone one on the base is a piece of the exit face
        # one point long (896c); the others are named, never dropped silently.
        odd = [(6, "total head", 15), (7, "total head", 15), (8, "total head", 15),
               (11, "undefined", 0), (12, "undefined", 0), (4, "undefined", 0),
               (14, "undefined", 0), (15, "undefined", 0), (16, "undefined", 0)]
        sd, cav = _slide2(_write_s2_fe(td, "odd", stage1=odd,
                                       extra_nodes="15 x: 30 y: 6\n16 x: 10 y: 3\n"))
        if not _has(cav, "MAY BE WRONG", "seepage-face edge(s) lie on a zone edge inside"):
            fails.append("seepage-face nodes on a zone edge inside the model were dropped "
                         "with no note")
        from xslope.seep import exit_faces
        if (_has(cav, "MAY BE WRONG", "no neighbor")
                or not _has(cav, "1 Slide2 seepage-face node(s)", "no neighbor",
                            "one point long")
                or [(30.0, 0.0)] not in exit_faces(sd["seepage_bc"])):
            fails.append(f"a lone seepage-face node on the boundary, (30, 0), did not come "
                         f"across as a one-point piece of the exit face, with its note: "
                         f"{exit_faces(sd['seepage_bc'])}")
        if not _has(cav, "MAY BE WRONG", "1 Slide2 seepage-face node(s)", "lie on neither"):
            fails.append("a seepage-face node inside a zone was dropped with no note")
        # A .slim and a .sli carry the deck as a .slmd does: inside the .slim, beside
        # the .sli.
        for form in ("slim", "sli"):
            sd, cav = _slide2(_write_s2_fe(td, "f_" + form, form=form))
            if not all(m["u"] == "seep" for m in sd["materials"]) \
                    or len(_head_at(sd, 15.0)) != 1 or _has(cav, "WRONG"):
                fails.append(f"a .{form} with its groundwater deck did not import as a "
                             f"seepage model")
        # No deck, but the water tables Slide2 computed at each stage: the chosen
        # stage's is the piezo line, with a note that is true of what was done.
        tables = ("\ntransient water tables:\n  stage: 0 valid: 1 vertices: [7,8]\n"
                  "  stage: 1 valid: 1 vertices: [4,3]\n")
        path = _write_s2_fe(td, "wt", transient=True, slw=False, form="slim",
                            sli_extra=tables)
        sd, cav = _slide2(path)
        if sd.get("piezo_line") != [(0.0, 6.0), (40.0, 6.0)] \
                or not all(m["u"] == "piezo" for m in sd["materials"]) \
                or not _has(cav, "MAY BE WRONG", "APPROXIMATES", "Stage 2", "solver deck") \
                or _has(cav, "WILL BE WRONG"):
            fails.append(f"a transient model with no deck: piezo {sd.get('piezo_line')}, "
                         f"notes {[c[:100] for c in cav if 'WRONG' in c]}")
        sd0, _c = _quiet(slide2_to_slope_data, read_slide2(path), 0, stage=0)
        if sd0.get("piezo_line") != [(0.0, 9.0), (40.0, 15.0)]:
            fails.append(f"no deck, stage=0: piezo {sd0.get('piezo_line')}")
        # The water-load switch is read at call time, and manual writes the water the
        # head boundaries put on the slope (the face held at 15) as loads.
        from xslope import seep_import
        pool = [c for c in _S2_FE_STAGE1 if c[0] not in (11, 12)] + \
               [(11, "total head", 15), (12, "total head", 15)]
        path = _write_s2_fe(td, "pool", stage1=pool)
        sd_a, cav_a = _slide2(path)
        saved = seep_import.FE_WATER_LOADS
        seep_import.FE_WATER_LOADS = "manual"
        try:
            sd_m, cav_m = _slide2(path)
        finally:
            seep_import.FE_WATER_LOADS = saved
        if sd_a["water_loads"] != "auto" or sd_a["dloads"] \
                or sd_m["water_loads"] != "manual" or not sd_m["dloads"] \
                or not _has(cav_m, "set to manual", "dloads sheet"):
            fails.append(f"the water-load switch: auto {sd_a['water_loads']} with "
                         f"{len(sd_a['dloads'])} load(s), manual {sd_m['water_loads']} with "
                         f"{len(sd_m['dloads'])}")
        else:
            from xslope.water import derive_water_loads, block_resultant
            want = derive_water_loads(sd_a)["resultant"]
            got = sum(block_resultant(b) for b in sd_m["dloads"])
            if not want or not _close(got, want, 1e-9):
                fails.append(f"manual wrote {got}, the derivation gives {want}")
    return fails


def check_s2_fe_vendor():
    """B32. Rocscience's Slide2 tutorials with a finite element groundwater analysis."""
    fails = []
    cases = [("Tutorial 07 Finite Element Groundwater Seepage.slmd", 2, None),
             ("Tutorial 14 Cofferdam Seepage.slmd", 0, None),
             ("Tutorial 15 Levee with Toe Drain.slmd", 0, None),
             ("Tutorial 19 Transient + Slope Stability.slmd", 0, 50.0),
             ("Tutorial 21 Eurocode Design.slmd", 0, None)]
    for name, scen, t_stab in cases:
        path = _tutorial(name)
        if not path:
            continue
        sd, cav = _slide2(path, scen)
        bc = sd.get("seepage_bc") or {}
        if not all(m["u"] == "seep" for m in sd["materials"]) or not bc.get("specified_heads") \
                or not bc.get("exit_face") or sd.get("water_loads") != "auto" \
                or _has(cav, "WRONG"):
            fails.append(f"{name}: did not import as a seepage model with heads, a seepage "
                         f"face and derived water ({[c[:80] for c in cav if 'WRONG' in c]})")
        if (sd.get("tseep") or {}).get("stability_time") != t_stab:
            fails.append(f"{name}: stability time {(sd.get('tseep') or {}).get('stability_time')}")
    t14 = _tutorial("Tutorial 14 Cofferdam Seepage.slmd")
    if t14:
        sd, _ = _slide2(t14)
        if len(_head_at(sd, 13.0)) != 2 \
                or not _bc_on(sd["seepage_bc"]["exit_face"], (9.2, 7.5), (18.0, 7.5)):
            fails.append("Tutorial 14: the ponded heads or the excavation's seepage face moved")
    t15 = _tutorial("Tutorial 15 Levee with Toe Drain.slmd")
    if t15:
        sd, cav = _slide2(t15)
        if not _has(cav, "zero-pressure boundary") or not _has(cav, "zone edges inside"):
            fails.append("Tutorial 15: the drain's zero-pressure heads lost their notes")
        # The drain's top is held at zero pressure from end to end: from its corner
        # at x = 65, where it meets the other zone edges, to the toe at x = 85 on the
        # boundary, as one head boundary with no head left at a lone point.
        drain = _head_at(sd, 0.0)
        if len(drain) != 1 or not _bc_on(drain[0]["coords"], (65, 0), (75, 0), (85, 0)):
            fails.append(f"Tutorial 15: the drain top came in as "
                         f"{[h['coords'] for h in drain]}")
    t19 = _tutorial("Tutorial 19 Transient + Slope Stability.slmd")
    if t19:
        from xslope.slide2 import read_slide2, slide2_to_slope_data
        sd, cav = _quiet(slide2_to_slope_data, read_slide2(t19), 0, stage=2)
        res = [h for h in sd["seepage_bc"]["specified_heads"] if h.get("kind") == "reservoir"]
        if sd["tseep"]["stability_time"] != 6.0 or len(res) != 1 \
                or res[0]["head"] != "Gradual Drawdown":
            fails.append(f"Tutorial 19, stage=2: {sd['tseep']['stability_time']}, {res}")
        if not _has(cav, "reads the frame at 6,", "the stage asked for") \
                or _has(cav, "the last stage"):
            fails.append("Tutorial 19, stage=2: the notes do not name the one stage read")
    # The tutorial's starting file, saved before its boundary conditions were set:
    # every node a seepage face, no head anywhere.
    t19i = _tutorial("Tutorial 19 Transient + Slope Stability initial.slmd")
    if t19i:
        sd, cav = _slide2(t19i)
        if sd["seepage_bc"]["specified_heads"] or not _has(cav, "holds no total head") \
                or _has(cav, "derives the ponded water"):
            fails.append("Tutorial 19 initial: a model with no head did not say so")
    return fails


def check_rs2_fe_steady():
    """B20. A steady finite element groundwater analysis sets up the seepage model:
    u = 'seep', each head boundary and the exit face as polylines along the boundary,
    each material's conductivity, anisotropy, storage and unsaturated curve (a
    user-defined table fitted, the Simple curve a named stand-in), the time base from
    the stage times, and the computed-pore-pressure ponded load priced from its head
    boundary. No loud caveat for anything that came across."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fe_fez(td, "fe"))
    if [m["u"] for m in sd["materials"]] != ["seep", "seep"]:
        fails.append(f"materials took u = {[m['u'] for m in sd['materials']]}, "
                     f"expected seep")
    heads = sd["seepage_bc"]["specified_heads"]
    got = sorted((h["head"], h["kind"]) for h in heads)
    if got != [(6.0, "head"), (15.0, "head")]:
        fails.append(f"head boundaries {got}, expected 6 and 15")
    else:
        right = next(h for h in heads if h["head"] == 15.0)["coords"]
        left = next(h for h in heads if h["head"] == 6.0)["coords"]
        if not _bc_on(right, (40, 0), (40, 6), (40, 12)) or _bc_on(right, (40, 18)):
            fails.append(f"the 15 boundary runs {right}, expected x = 40 from 0 to 12")
        if not _bc_on(left, (0, 0), (0, 6)) or _bc_on(left, (0, 9)):
            fails.append(f"the 6 boundary runs {left}, expected x = 0 from 0 to 6")
    ef = sd["seepage_bc"]["exit_face"]
    if not ef or not _bc_on(ef, (0, 6), (0, 9), (10, 13.5), (20, 18)) or \
            _bc_on(ef, (30, 18)):
        fails.append(f"the exit face runs {ef}, expected (0, 6) up the face to (20, 18)")
    a, b = sd["materials"]
    if sd.get("time_unit") != "hr":
        fails.append(f"Time unit {sd.get('time_unit')!r}, expected 'hr' from the stage "
                     f"times")
    if not (_close(a["k1"], 1e-6 * 3600) and _close(a["k2"], 0.5e-6 * 3600)
            and a["alpha"] == 10.0):
        fails.append(f"soilA k1/k2/angle {a['k1']}/{a['k2']}/{a['alpha']}, expected "
                     f"0.0036 / 0.0018 m/hr at 10 degrees")
    if not (_close(a["Ss"], 9.81 * 0.001) and _close(a["Sy"], 0.25)):
        fails.append(f"soilA Ss/Sy {a['Ss']}/{a['Sy']}, expected 9.81 m_v and wc - res")
    # Simple General and Silt take their fitted van Genuchten stand-ins (alpha per
    # metre); Sand, Clay and Loam the linear front. Each is named as a stand-in.
    if (a["unsat"], a["vg_a"], a["vg_n"]) != ("vg", 0.07, 1.3) or \
            not _has(cav, "soilA", "Simple, General", "van Genuchten", "STAND-IN"):
        fails.append(f"soilA's Simple General curve came across as {a['unsat']} "
                     f"{a.get('vg_a')}/{a.get('vg_n')} without its stand-in note")
    for stype, want in (("Silt", ("vg", 1.0, 2.0)), ("Sand", ("lf", 0.1, -1.0))):
        with tempfile.TemporaryDirectory() as td:
            _, (sd2, cav2) = _fez(_write_fe_fez(td, "fe_" + stype, more_replace=(
                ("stype: General", f"stype: {stype}"),)))
        m = sd2["materials"][0]
        got = ((m["unsat"], m["vg_a"], m["vg_n"]) if want[0] == "vg"
               else (m["unsat"], m["kr0"], m["h0"]))
        word = "van Genuchten" if want[0] == "vg" else "linear front"
        if got != want or not _has(cav2, "soilA", f"Simple, {stype}", word, "STAND-IN"):
            fails.append(f"a Simple {stype} material came across as {got}, expected "
                         f"{want} with its stand-in note")
    # The table falls one decade per metre of suction (9.81 kPa) over 0-10 m.
    if not _close(b["k1"], 2e-6 * 3600) or b["unsat"] not in ("vg", "gard", "lf") or \
            not _has(cav, "soilB", "Clay table", "fitted"):
        fails.append(f"soilB's table came across as k1 {b['k1']}, {b['unsat']}")
    else:
        from xslope.seep import kr_relative
        model = {"lf": 0, "vg": 1, "gard": 2}[b["unsat"]]
        kr1 = kr_relative(-1.0, b["kr0"], b["h0"], b["vg_a"], b["vg_n"], model=model)
        if not 0.05 < kr1 < 0.2:
            fails.append(f"soilB's fitted curve reads kr = {kr1:.3g} at 1 m of suction "
                         f"against the table's 0.1")
    if not _close(b["Sy"], 0.3):
        fails.append(f"soilB Sy {b['Sy']}, expected the table's 0.4 - 0.1")
    blocks = sd["dloads"]
    if len(blocks) != 1 or not _close(max(p["Normal"] for p in blocks[0]),
                                      9.81 * 1.5, 1e-3):
        fails.append(f"the computed-pore-pressure ponded load was priced {blocks}, "
                     f"expected gamma_w (6 - y) down to y = 4.5")
    if any("WRONG" in c for c in cav):
        fails.append("a loud caveat remained: "
                     + next(c for c in cav if "WRONG" in c)[:160])
    if not _has(cav, "steady finite element groundwater", "seepage model", "u = 'seep'"):
        fails.append("the seepage model was not described in the notes")
    if sd.get("tseep") is not None:
        fails.append("a steady analysis carried a tseep sheet")
    return fails


def check_rs2_fe_transient():
    """B21. A transient analysis: the time function's boundary becomes a reservoir
    series on the tseep sheet (RS2 checks node elevation), the run lasts to the last
    stage and the stability analysis reads it; a ponded load priced from the computed
    pore pressure is read at that instant."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fe_fez(td, "tr", transient=True))
    heads = sd["seepage_bc"]["specified_heads"]
    series = [h for h in heads if isinstance(h["head"], str)]
    ts = sd.get("tseep") or {}
    if len(series) != 1 or series[0]["kind"] != "reservoir" or \
            not _bc_on(series[0]["coords"], (40, 0), (40, 12)):
        fails.append(f"the drawdown boundary came across as {heads}")
    else:
        name = series[0]["head"]
        col = ts.get("series", {}).get(name)
        pairs = [(t, v) for t, v in zip(ts.get("times", []), col or []) if v is not None]
        if pairs[:2] != [(0.0, 15.0), (10.0, 8.0)] or pairs[-1] != (50.0, 8.0):
            fails.append(f"series {name!r} is {pairs}, expected 15 at 0, 8 from 10 on")
    if (ts.get("duration"), ts.get("stability_time"), ts.get("save_times")) != \
            (50.0, 50.0, [50.0]):
        fails.append(f"tseep controls {ts.get('duration')}/{ts.get('stability_time')}/"
                     f"{ts.get('save_times')}, expected 50 / 50 / [50]")
    # The left side stays at 6 throughout, so the ponded load is the same at t = 50.
    if len(sd["dloads"]) != 1:
        fails.append(f"the ponded load was priced {sd['dloads']}")
    if not _has(cav, "reservoir boundary") or not _has(cav, "stage times", "tseep"):
        fails.append("the reservoir series and the stage times were not described")
    if any("WRONG" in c for c in cav):
        fails.append("a loud caveat remained: "
                     + next(c for c in cav if "WRONG" in c)[:160])
    # The ponded side drawn down below the loaded boundary (to 3, under its lowest
    # point at y = 4.5) by the stability time: a load with no water left.
    empty = _FE_DRAWDOWN.replace('"Drawdown"', '"Empty"').replace(
        "function_id: 1", "function_id: 2").replace("0: 0, 15", "0: 0, 6").replace(
        "1: 10, 8", "1: 10, 3")
    with tempfile.TemporaryDirectory() as td:
        nodes = _FE_STEADY_NODES + [[(1, "time total head", 6, 2),
                                     (2, "time total head", 6, 2),
                                     (3, "time total head", 6, 2)]]
        _, (sd2, cav2) = _fez(_write_fe_fez(td, "dry", transient=True, nodes=nodes,
                                            extra=empty))
    if sd2["dloads"] or not _has(cav2, "carry no water"):
        fails.append("a computed-pore-pressure load above the water at the stability "
                     "time was imported, or not described")
    return fails


def check_rs2_fe_loud():
    """B22. What cannot come across says so loudly, and is never read as dry: a
    boundary condition type with no XSLOPE equivalent, one removed in a later stage, a
    conductivity model this does not read, and a model whose seepage settings are
    absent."""
    fails = []
    with tempfile.TemporaryDirectory() as td:
        edges = [_FE_EXIT[0] + [(7, 8, "norm infilt")]]
        _, (_, cav) = _fez(_write_fe_fez(td, "infilt", edges=edges))
        if not _has(cav, "MAY BE WRONG", "'norm infilt'", "NOT imported"):
            fails.append("an infiltration edge was not reported loudly")
        _, (_, cav) = _fez(_write_fe_fez(td, "noexit", edges=[[(7, 8, "none")]]))
        if any("confined" in c for c in cav):
            fails.append("a model with no seepage face is still reported as solved "
                         "confined, which the solver no longer does")
        nodes = _FE_STEADY_NODES + [[(1, "none", 0), (2, "none", 0), (3, "none", 0)]]
        _, (sd, cav) = _fez(_write_fe_fez(td, "removed", transient=True, nodes=nodes))
        if not _has(cav, "MAY BE WRONG", "removed in a later stage"):
            fails.append("a condition removed in a later stage was not reported loudly")
        path = _write_fe_fez(td, "mode9")
        with zipfile.ZipFile(path) as zf:
            text = zf.read("mode9.fea").decode("latin-1")
        with zipfile.ZipFile(path, "w") as zf:
            zf.writestr("mode9.fea", text.replace(" gw_mode: 0  condy: 0.5",
                                                  " gw_mode: 9  condy: 0.5"))
        _, (sd, cav) = _fez(path)
        if not _has(cav, "MAY BE WRONG", "soilA", "code 9"):
            fails.append("an unread conductivity model was not reported loudly")
        if sd["materials"][0]["u"] != "seep":
            fails.append("a material with an unread conductivity model lost u = 'seep'")
        # Groundwater settings with no conductivities and no boundary conditions: the
        # materials still read the seepage (u = 'seep'), and the notes say what is
        # missing, never a silent dry.
        _, (sd, cav) = _fez(_write_fez_x(td, "bare", _FE_MATERIALS.split(
            "groundwater_material_properties")[0], replace=(
            ('  gw_type: "Static Analysis"', '  gw_type: "Finite Element Analysis"'),
            ("material piezos:\n 1\n 1", "material piezos:\n 0\n 0"))))
        if [m["u"] for m in sd["materials"]] != ["seep", "seep"] or \
                sd["seepage_bc"]["specified_heads"]:
            fails.append(f"a model with no boundary conditions came across with u = "
                         f"{[m['u'] for m in sd['materials']]}")
        if not _has(cav, "no boundary conditions") or \
                not _has(cav, "MAY BE WRONG", "no RS2 groundwater properties"):
            fails.append("a seepage model with no boundary conditions and no "
                         "conductivities was not described loudly")
    return fails


def check_rs2_fe_round_trip():
    """B23. The seepage model, the tseep sheet and the Time unit survive import_fez's
    .xlsx and the loader, and the reloaded model is the unsolved seepage model a
    native workbook would be: preflight asks for a seepage solution before a limit
    equilibrium run, and finds nothing to refuse in the seepage run itself."""
    from xslope.fileio import load_slope_data
    from xslope.rs2 import import_fez
    from xslope.preflight import preflight
    fails = []
    with tempfile.TemporaryDirectory() as td:
        path = _write_fe_fez(td, "rt", transient=True)
        out = os.path.join(td, "rt.xlsx")
        _quiet(import_fez, path, None, out)
        back = _quiet(load_slope_data, out)
    heads = back["seepage_bc"]["specified_heads"]
    if sorted(str(h["head"]) for h in heads) != ["6.0", "Drawdown"] or \
            next(h for h in heads if h["head"] == "Drawdown")["kind"] != "reservoir":
        fails.append(f"head boundaries came back {[(h['head'], h['kind']) for h in heads]}")
    if not back["seepage_bc"]["exit_face"]:
        fails.append("the exit face did not come back")
    ts = back.get("tseep") or {}
    if ts.get("stability_time") != 50.0 or "Drawdown" not in ts.get("series", {}):
        fails.append(f"the tseep sheet came back {ts}")
    if back.get("time_unit") != "hr" or [m["u"] for m in back["materials"]] != ["seep"] * 2:
        fails.append(f"Time unit / u came back {back.get('time_unit')!r} / "
                     f"{[m['u'] for m in back['materials']]}")
    rule_ids = [f.rule_id for f in preflight(back, "lem").errors]
    if "seep_field.missing" not in rule_ids:
        fails.append(f"preflight did not ask for the seepage solution: {rule_ids}")
    report = preflight(back, "tseep")
    bad = [f.rule_id for f in report.errors]
    if bad:
        fails.append(f"preflight refuses the imported seepage run: {bad}")
    # Warnings count too: a Gardner material once arrived with h0 = 0, an empty
    # drainage band, which preflight only warns about.
    warned = sorted({f.rule_id for f in report.warnings})
    if warned:
        fails.append(f"preflight warns about the imported seepage run: {warned}")
    return fails


def check_rs2_fe_vendor():
    """B24. Rocscience's own finite element groundwater models: Duncan and Wright's
    slope (#071, Slide2 import) and the Huang and Jia drawdown (#102 at 60 h)."""
    fails = []
    path = _imported("slope stability #071_-_duncan_page100_figure_6-37.fez")
    if path:
        _, (sd, cav) = _fez(path)
        heads = sorted((h["head"], tuple(map(tuple, (h["coords"][0], h["coords"][-1]))))
                       for h in sd["seepage_bc"]["specified_heads"])
        want = [(40.0, ((0.0, 40.0), (120.0, 40.0))), (75.0, ((440.0, 75.0), (440.0, 0.0)))]
        if heads != want:
            fails.append(f"#071 head boundaries {heads}, expected {want}")
        ef = sd["seepage_bc"]["exit_face"]
        if not ef or tuple(ef[0]) != (120.0, 40.0) or tuple(ef[-1]) != (440.0, 75.0):
            fails.append(f"#071 exit face runs {ef[:1]}..{ef[-1:]}, expected (120, 40) "
                         f"over the face and crest to (440, 75)")
        if [m["u"] for m in sd["materials"]] != ["seep"] or any("WRONG" in c for c in cav):
            fails.append("#071 did not come across as a seepage model without loud notes")
    path = _imported("slope stability #102_2_60h.fez")
    if path:
        _, (sd, cav) = _fez(path)
        ts = sd.get("tseep") or {}
        res = [h for h in sd["seepage_bc"]["specified_heads"] if h["kind"] == "reservoir"]
        m = sd["materials"][0]
        if len(res) != 1 or ts.get("stability_time") != 60.0 or sd["time_unit"] != "hr":
            fails.append(f"#102 at 60 h: reservoir {len(res)}, stability time "
                         f"{ts.get('stability_time')}, Time unit {sd['time_unit']!r}")
        if not (_close(m["k1"], 0.216) and _close(m["Ss"], 9.81 * 0.002)
                and _close(m["Sy"], 0.4)):
            fails.append(f"#102 hydraulics k1 {m['k1']}, Ss {m['Ss']}, Sy {m['Sy']}, "
                         f"expected 0.216 m/hr, 0.01962, 0.4 (the hand-built VP102's)")
        if sd["dloads"]:
            fails.append("#102 at 60 h carries a reservoir load after the drawdown")
    return fails


def check_rs2_fe_heads():
    """B25. The still-water note only where preflight refuses; a head held at one
    node comes across as a head at that one point, which the mesh holds at one node
    with no sliver beside it; coincident boundary nodes with different conditions; a
    log-spaced conductivity table fitted where its points are."""
    import numpy as np
    from xslope.preflight import preflight
    from xslope.seep_import import fit_kr_table, point_runs
    from shapely.geometry import LineString
    fails = []
    one = [[(11, "total head", 15), (10, "total head", 15), (9, "total head", 15),
            (1, "total head", 15), (2, "total head", 15), (3, "total head", 15)]]
    with tempfile.TemporaryDirectory() as td:
        # One level (15) with the seepage face reaching down to y = 6: a flow problem.
        _, (sd, cav) = _fez(_write_fe_fez(td, "flow", nodes=one))
        refused = "seep.no_gradient" in [f.rule_id for f in preflight(sd, "seep").errors]
        if refused or _has(cav, "still water"):
            fails.append(f"one head level with an exit face below it: still-water note "
                         f"{_has(cav, 'still water')}, preflight refusal {refused}")
        # The same level with the seepage face only above it (the crest): refused.
        _, (sd, cav) = _fez(_write_fe_fez(td, "still", nodes=one,
                                          edges=[[(6, 7), (7, 8)]]))
        refused = "seep.no_gradient" in [f.rule_id for f in preflight(sd, "seep").errors]
        if not (refused and _has(cav, "still water")):
            fails.append(f"a still water table: note {_has(cav, 'still water')}, "
                         f"preflight refusal {refused}")
        # A head held at one node (2, at (0, 3)) between nodes at y = 0 and y = 6.
        single = [[(11, "total head", 15), (10, "total head", 15), (9, "total head", 15),
                   (2, "total head", 6)]]
        _, (sd, cav) = _fez(_write_fe_fez(td, "single", nodes=single))
    h6 = [h for h in sd["seepage_bc"]["specified_heads"] if h["head"] == 6.0]
    if len(h6) != 1 or [tuple(c) for c in h6[0]["coords"]] != [(0.0, 3.0)]:
        fails.append(f"a head held at one node came across as "
                     f"{[h['coords'] for h in h6]}, expected the one point (0, 3)")
    else:
        from xslope.mesh import get_material_polygons, build_mesh_from_polygons
        from xslope.seep import build_seep_data
        mesh = _quiet(build_mesh_from_polygons, get_material_polygons(sd), 2.0, "tri3")
        nd, el = mesh["nodes"], mesh["elements"][:, :3]
        e = min(np.linalg.norm(nd[el[:, i]] - nd[el[:, (i + 1) % 3]], axis=1).min()
                for i in range(3))
        if e < 0.1:
            fails.append(f"the mesh around a one-node head has an edge of {e:.2g} m")
        sd["mesh"] = mesh
        short = [f.message for f in preflight(sd, "seep", {"mesh": mesh}).findings
                 if f.rule_id == "seep.bc_polyline_too_short"]
        if short:
            fails.append(f"preflight refused the one-point head: {short[0][:120]}")
        seep = _quiet(build_seep_data, mesh, sd, check_inputs=False)
        held = np.flatnonzero((seep["bc_type"] == 1)
                              & (np.abs(seep["bc_values"] - 6.0) < 1e-12))
        if len(held) != 1 or np.linalg.norm(nd[held[0]] - (0.0, 3.0)) > 1e-9:
            fails.append(f"a one-point head held {len(held)} nodes, at "
                         f"{[tuple(nd[i]) for i in held]}; expected the one at (0, 3)")
    if not _has(cav, "single node", "that one point"):
        fails.append("a head held at one node was not described")
    try:
        ring = LineString([(0, 0), (10, 0), (10, 10), (0, 10), (0, 0)])
        runs = point_runs(ring, [(10, 5, (("head", 15.0),)), (10, 5, None),
                                 (10, 2, (("head", 15.0),)), (5, 0, None)])
        if not runs:
            fails.append("coincident nodes: the held run was lost")
    except TypeError as exc:
        fails.append(f"coincident boundary nodes with different conditions: {exc}")
    # van Genuchten (a = 0.5 1/m, n = 1.6) to a 1e-6 floor, 25 points 0.01-1e5 m.
    psi = np.geomspace(0.01, 1e5, 25)
    n, a = 1.6, 0.5
    m = 1 - 1 / n

    def vg(p):
        se = (1 + (a * p) ** n) ** (-m)
        return np.maximum(np.sqrt(se) * (1 - (1 - se ** (1 / m)) ** m) ** 2, 1e-6)
    kr = vg(psi)
    try:
        fit_kr_table(psi, kr)
        fails.append("fit_kr_table fitted a table with no suction range given; its "
                     "default, the table's whole range, fits a 1e5 m table on its tail")
    except TypeError:
        pass
    fit = fit_kr_table(psi, kr, psi_max=20.0)
    from xslope.seep import kr_relative
    code = {"lf": 0, "vg": 1, "gard": 2}[fit["unsat"]]
    worst = max(abs(np.log10(kr_relative(-p, fit["kr0"], fit["h0"], fit["vg_a"],
                                         fit["vg_n"], model=code))
                    - np.log10(vg(p))) for p in (1.0, 5.0, 10.0))
    if worst > 0.1:
        fails.append(f"a log-spaced table fitted as {fit['unsat']} is off by "
                     f"{worst:.2f} decades at 1-10 m of suction")
    return fails


def check_rs2_fe_exit_faces():
    """B26. A seepage face in pieces comes across whole, every piece an exit face
    (896c), and two pieces are not joined across an edge with no condition. Seepage-face edges that
    change between stages are named loudly unless a head holds their nodes when RS2
    removes them."""
    fails = []
    face = "15 x: 15 y: 15.75"
    with tempfile.TemporaryDirectory() as td:
        # The face above the low head (3-4-5) and the crest and right side above the
        # pool (6-7-8-9), split by an unconditioned face node at (15, 15.75).
        edges = [[(3, 4), (4, 5), (6, 7), (7, 8), (8, 9)]]
        _, (sd, cav) = _fez(_write_fe_fez(td, "pieces", edges=edges, more_nodes=face))
        from xslope.seep import exit_faces
        pieces = exit_faces(sd["seepage_bc"])
        low = [p for p in pieces if _bc_on(p, (0, 6), (0, 9), (10, 13.5))]
        high = [p for p in pieces if _bc_on(p, (30, 18))]
        if (len(pieces) != 2 or len(low) != 1 or len(high) != 1 or low == high
                or _has(cav, "separate pieces") or not _has(cav, "2 exit faces")):
            fails.append(f"two seepage-face pieces came across as {pieces}; expected "
                         f"both, (0, 6) to (10, 13.5) and the one through (30, 18), "
                         f"and the summary saying '2 exit faces'")
        # Two pieces one mesh edge apart (4-5 has no condition and no node inside).
        _, (sd, cav) = _fez(_write_fe_fez(td, "gap", edges=[[(3, 4), (5, 6)]]))
        pieces = exit_faces(sd["seepage_bc"])
        if len(pieces) != 2 or any(_bc_on(p, (5, 11.25)) for p in pieces):
            fails.append(f"two pieces one unconditioned edge apart were joined: {pieces}")
        # Removed in stage 2 with nothing holding the nodes, and added in stage 2.
        removed = _FE_EXIT + [[(3, 4, "none"), (4, 5, "none"), (5, 6, "none")]]
        _, (_, cav) = _fez(_write_fe_fez(td, "removed", transient=True, edges=removed))
        if not _has(cav, "MAY BE WRONG", "removed in a later RS2 stage", "no head"):
            fails.append("seepage-face edges removed in a later stage, with no head "
                         "holding their nodes, were not named loudly")
        _, (_, cav) = _fez(_write_fe_fez(td, "added", transient=True,
                                         edges=[[]] + _FE_EXIT))
        if not _has(cav, "MAY BE WRONG", "only in a later RS2 stage"):
            fails.append("seepage-face edges added in a later stage were not named")
    return fails


def check_rs2_fe_loads_lines():
    """B27. A computed-pore-pressure ponded load across two head boundaries is priced
    piece by piece from the boundary under each part; a head held on a zone edge
    inside the model (a drain's top) comes across along that edge."""
    fails = []
    load = ("        num points: 2\n        0: 0, 9\n        1: 0, 4.5",
            "        num points: 5\n        0: 0, 4.5\n        1: 0, 9\n"
            "        2: 20, 18\n        3: 40, 18\n        4: 40, 6")
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fe_fez(td, "load", more_replace=(load,)))
        pts = [p for b in sd["dloads"] for p in b]
        at = {(round(p["X"], 6), round(p["Y"], 6)): p["Normal"] for p in pts}
        left = at.get((0.0, 4.5))
        right = at.get((40.0, 6.0))
        if left is None or right is None or not _close(left, 9.81 * 1.5, 1e-3) or \
                not _close(right, 9.81 * 9.0, 1e-3):
            fails.append(f"a load over the heads 6 and 15 was priced {at}, expected "
                         f"gamma_w (6 - y) on the left and gamma_w (15 - y) on the right")
        if any(abs(p["Y"] - 18.0) < 1e-9 and p["Normal"] > 0 for p in pts):
            fails.append("the crest, on no head boundary, carried a ponded load")
        # Head 5 held on three nodes of the material boundary at y = 4.5.
        inner = "16 x: 10 y: 4.5\n17 x: 20 y: 4.5\n18 x: 30 y: 4.5"
        nodes = [_FE_STEADY_NODES[0] + [(16, "total head", 5), (17, "total head", 5),
                                        (18, "total head", 5)]]
        _, (sd, cav) = _fez(_write_fe_fez(td, "inner", nodes=nodes, more_nodes=inner))
    h5 = [h for h in sd["seepage_bc"]["specified_heads"] if h["head"] == 5.0]
    if len(h5) != 1 or not _bc_on(h5[0]["coords"], (10, 4.5), (20, 4.5), (30, 4.5)):
        fails.append(f"a head on a zone edge inside the model came across as "
                     f"{[h['coords'] for h in h5]}")
    if any("NOT imported" in c and "zone" in c for c in cav):
        fails.append("a head on an internal zone edge was reported as not imported")
    return fails


def check_rs2_fe_one_node_vendor():
    """B29. Rocscience's groundwater #004 holds its drain toe, (21.9, 0), at head 0 on
    one node. It comes across as a head at that one point; a six-noded mesh at 0.5 m
    holds that node alone, with no element edge under 0.1 m (a polyline 2e-7 m long
    there once left one of 5e-6 m), and the seepage run's preflight takes it."""
    import numpy as np
    from xslope.mesh import get_material_polygons, build_mesh_from_polygons
    from xslope.preflight import preflight
    from xslope.seep import build_seep_data, bc_node_tolerance
    fails = []
    with tempfile.TemporaryDirectory() as td:
        path = _groundwater(td, "groundwater #004.fez")
        if not path:
            return fails
        _, (sd, cav) = _fez(path)
    toe = [h for h in sd["seepage_bc"]["specified_heads"] if h["head"] == 0.0]
    if [[tuple(c) for c in h["coords"]] for h in toe] != [[(21.9, 0.0)]]:
        return [f"GW #004's drain toe came across as {[h['coords'] for h in toe]}, "
                f"expected the one point (21.9, 0)"]
    mesh = _quiet(build_mesh_from_polygons, get_material_polygons(sd), 0.5, "tri6")
    nd, el = np.asarray(mesh["nodes"]), np.asarray(mesh["elements"])[:, :3]
    # Element edges within a meter of the toe. The pool's shoreline seeds a node of
    # its own (the derived water load, at y = 4, 2 cm below the boundary's end at
    # (8.019, 4.009)), with a short edge there that is not the toe's.
    toe = np.array([21.9, 0.0])
    e = min(np.linalg.norm(a - b, axis=1)[
                np.linalg.norm((a + b) / 2 - toe, axis=1) < 1.0].min()
            for a, b in ((nd[el[:, i]], nd[el[:, (i + 1) % 3]]) for i in range(3)))
    if e < 0.1:
        fails.append(f"GW #004's mesh has an element edge of {e:.2g} m at the drain toe")
    errors = [f"{f.rule_id}: {f.message[:90]}"
              for f in preflight(sd, "seep", {"mesh": mesh}).errors]
    if errors:
        fails.append(f"GW #004's seepage run is refused: {errors}")
    seep = _quiet(build_seep_data, mesh, sd, check_inputs=False)
    tol = bc_node_tolerance(nd)
    held = np.flatnonzero((seep["bc_type"] == 1) & (seep["bc_values"] == 0.0))
    if len(held) != 1 or np.hypot(*(nd[held[0]] - (21.9, 0.0))) > tol:
        fails.append(f"GW #004's drain toe held {len(held)} nodes, at "
                     f"{[tuple(nd[i]) for i in held]}; expected the one at (21.9, 0)")
    return fails


def check_rs2_fe_history_flags():
    """B28. A time function that checks node elevation makes a reservoir boundary in
    whichever stage uses it; a missing function is named for what it is; settings this
    import does not read (a seepage flag on a head, an m_v option) are named loudly;
    a Gardner material gets a drainage band."""
    fails = []
    hist = [[(11, "time total head", 15, 1), (10, "time total head", 15, 1),
             (9, "time total head", 15, 1)] + _FE_STEADY_NODES[0][3:],
            [(11, "total head", 8), (10, "total head", 8), (9, "total head", 8)]]
    with tempfile.TemporaryDirectory() as td:
        _, (sd, cav) = _fez(_write_fe_fez(td, "elev", transient=True, nodes=hist))
        kinds = [h["kind"] for h in sd["seepage_bc"]["specified_heads"]
                 if isinstance(h["head"], str)]
        if kinds != ["reservoir"]:
            fails.append(f"a stage-1 elevation-checked function came across as {kinds}")
        missing = [[(11, "time total head", 15, 7), (10, "time total head", 15, 7),
                    (9, "time total head", 15, 7)] + _FE_STEADY_NODES[0][3:]]
        _, (_, cav) = _fez(_write_fe_fez(td, "nofn", nodes=missing))
        if not _has(cav, "MAY BE WRONG", "3 RS2 nodal",
                    "time function the file does not define"):
            fails.append("a missing time function was not named for what it is")
        flagged = [[(11, "total head", 15, -1, "yes")] + _FE_STEADY_NODES[0][1:]]
        _, (_, cav) = _fez(_write_fe_fez(td, "flag", nodes=flagged, more_replace=(
            ("use_mv: 3 mv: 0.001", "use_mv: 0 mv: 0.001"),)))
        if not _has(cav, "MAY BE WRONG", "seep = yes"):
            fails.append("a head with RS2's seepage flag on was not named")
        if not _has(cav, "MAY BE WRONG", "soilA", "use_mv = 0"):
            fails.append("an m_v option this import does not read was not named")
        # gw_mode 5: Gardner a = 0.15, n = 6 falls to kr = 0.01 at (99 / 0.15)^(1/6).
        _, (sd, cav) = _fez(_write_fe_fez(td, "gard", transient=True, more_replace=(
            (" gw_mode: 0  condy: 0.5 kangle: 10  SK: 1e-06 stype: General ",
             " gw_mode: 5  condy: 0.5 kangle: 10  SK: 1e-06 Gardner_a: 0.15 "
             "Gardner_n: 6 "),)))
    a = sd["materials"][0]
    if a["unsat"] != "gard" or not _close(a["h0"], -(99 / 0.15) ** (1 / 6), 1e-6) or \
            not _has(cav, "soilA", "drainage band", "STAND-IN"):
        fails.append(f"a Gardner material came across with h0 = {a['h0']}, "
                     f"{a['unsat']}")
    return fails


def check_rs2_fe_water_auto():
    """B30. Decision 871a: an RS2 finite element groundwater import with head
    boundaries is written with Water loads = auto, and the engine derives the ponded
    water from those boundaries at the stability time. On Rocscience's own files the
    derivation carries the load phase 1 priced by hand (the same import with the mode
    switched back): Duncan and Wright's tailwater (#072, steady) and the Huang and Jia
    pool before drawdown (#102 InitialStage); after the drawdown (#102 at 60 h) there
    is none. A load RS2 gives its own head is named where the boundary under it stands
    elsewhere (#004), and one on no boundary along the ground is kept (#011_02's
    Load 3, past the end of the head-28 boundary). A load on a model side, which the
    derivation does not read, is still priced (B20, B27)."""
    from xslope import seep_import
    from xslope.water import derive_water_loads, block_resultant
    fails = []

    def both(path):
        # The shared switch itself, which each import reads when it runs.
        _, (sd, cav) = _fez(path)
        saved = seep_import.FE_WATER_LOADS
        seep_import.FE_WATER_LOADS = "manual"
        try:
            _, (sd_m, _c) = _fez(path)
        finally:
            seep_import.FE_WATER_LOADS = saved
        t = (sd.get("tseep") or {}).get("stability_time") or 0.0
        der = derive_water_loads(sd, time=t)
        return sd, cav, sd_m, der

    for name in ("slope stability #072_-_duncan_page101_fig_6-39_tan-to-e197.fez",
                 "slope stability #102_2__InitialStage.fez",
                 "slope stability #102_2_60h.fez"):
        path = _imported(name)
        if not path:
            continue
        sd, cav, sd_m, der = both(path)
        if sd["water_loads"] != "auto" or sd_m["water_loads"] != "manual":
            fails.append(f"{name}: water loads {sd['water_loads']!r} (manual switch "
                         f"{sd_m['water_loads']!r})")
        r_man = sum(block_resultant(b) for b in sd_m["dloads"])
        if sd["dloads"] or not _close(der["resultant"], r_man, 1e-6 * max(r_man, 1.0)):
            fails.append(f"{name}: derived {der['resultant']:.6g} with "
                         f"{len(sd['dloads'])} dload(s) left, against the priced "
                         f"{r_man:.6g}")
        if not _has(cav, "Water loads", "auto", "derives the ponded water"):
            fails.append(f"{name}: the derived water was not described")
        if "60h" in name and (der["blocks"] or not _has(cav, "no water above")):
            fails.append(f"{name}: water derived after the drawdown, or not said")
    with tempfile.TemporaryDirectory() as td:
        path = _groundwater(td, "groundwater #004.fez")
        if path:
            _, (sd, cav) = _fez(path)
            if not _has(cav, "total head of 4.00937", "stands at 4"):
                fails.append("#004: RS2's load head beside the boundary's was not named")
        path = _groundwater(td, "groundwater #011_02.fez")
        if path:
            _, (sd, cav) = _fez(path)
            kept = [b for b in sd["dloads"]]
            if len(kept) != 1 or not _close(sum(block_resultant(b) for b in kept),
                                             220.565, 1e-3) \
                    or not _has(cav, "ponded-water load(s) were imported as distributed"):
                fails.append(f"#011_02: Load 3, on no boundary along the ground, came "
                             f"across as {len(kept)} dload(s)")
    return fails


def _fstring_312_only(path):
    """Lines of a module that only Python 3.12 or later can parse: an f-string whose
    replacement field holds a string in the f-string's own quotes, a backslash, or a
    line break inside a one-line f-string. ``[(line, why), ...]``."""
    import tokenize
    if sys.version_info < (3, 12):
        try:
            compile(open(path, encoding="utf-8").read(), path, "exec")
        except SyntaxError as e:
            return [(e.lineno, e.msg)]
        return []
    def clash(inner, outer):
        # A string inside a replacement field ends a one-line f-string written in
        # the same quote character, and a triple-quoted one in the same triple quote.
        q = inner.lstrip("rRbBfFuU")
        return q.startswith(outer) if len(outer) == 3 else q[0] == outer

    out, stack = [], []          # stack: [quote, brace depth] per open f-string
    with open(path, "rb") as fh:
        for tok in tokenize.tokenize(fh.readline):
            name = tokenize.tok_name[tok.type]
            if name == "FSTRING_START":
                if stack and stack[-1][1] > 0 and clash(tok.string, stack[-1][0]):
                    out.append((tok.start[0], "a nested f-string in the same quotes"))
                stack.append([tok.string.lstrip("rRbBfFuU"), 0])
            elif name == "FSTRING_END":
                stack.pop()
            elif stack and name == "OP" and tok.string in ("{", "}"):
                stack[-1][1] += 1 if tok.string == "{" else -1
            elif stack and stack[-1][1] > 0:
                if name == "STRING" and (clash(tok.string, stack[-1][0])
                                         or "\\" in tok.string):
                    out.append((tok.start[0], "a string in the f-string's own quotes, "
                                              "or a backslash, in a replacement field"))
                elif name == "COMMENT" or (name == "NL" and len(stack[-1][0]) == 1):
                    out.append((tok.start[0], "a comment, or a line break in a one-line "
                                              "f-string, in a replacement field"))
    return out


def check_py39_syntax():
    """B33. Every module of the package parses on Python 3.9, the oldest the package
    supports (pyproject.toml): no f-string syntax that only 3.12 accepts."""
    import glob
    import xslope
    fails = []
    root = os.path.dirname(xslope.__file__)
    for path in sorted(glob.glob(os.path.join(root, "**", "*.py"), recursive=True)):
        for line, why in _fstring_312_only(path):
            fails.append(f"{os.path.relpath(path, root)}:{line}: {why}")
    # The detector itself: the line the review found in rs2.py is caught.
    import tempfile as _tf
    with _tf.TemporaryDirectory() as td:
        probe = os.path.join(td, "probe.py")
        with open(probe, "w") as fh:
            fh.write('w = None\np = "RS2"\n'
                     'x = f"an exit face ({w or p + "\'s seepage face"})"\n')
        if not _fstring_312_only(probe):
            fails.append("the 3.12-only f-string detector missed a nested quote")
    return fails


def check_rs2_fe_handed_over():
    """B34. A ponded load and the head boundaries the engine derives water from (871a):
    a head held at one node states no water, so a load across it is not handed over
    and keeps its staging note; a load handed over in part keeps that note for the
    part kept; each part of a split triangular load keeps its own stretch's
    magnitudes; and a piezo-priced part handed over where the boundary stands at
    another level is named."""
    fails = []
    crest = ("        num points: 2\n        0: 0, 9\n        1: 0, 4.5",
             "        num points: 2\n        0: 20, 18\n        1: 40, 18")
    staged = ("      is staged: no", "      is staged: yes")
    head19 = ("      totalhead1: 7", "      totalhead1: 19")
    with tempfile.TemporaryDirectory() as td:
        # A staged load along the crest with its own total head, over a head held at
        # one node, (30, 18).
        nodes = [_FE_STEADY_NODES[0] + [(7, "total head", 19)]]
        _, (sd, cav) = _fez(_write_fe_fez(td, "one", nodes=nodes, calc_pwp=False,
                                          more_replace=(crest, staged, head19)))
        if _has(cav, "drawn along the ground surface") or len(sd["dloads"]) != 1 \
                or not _has(cav, "'Ponded Water Load 1'", "staged in RS2"):
            fails.append(f"a load across a head at one node: {len(sd['dloads'])} "
                         f"load(s), notes "
                         f"{[c[:90] for c in cav if 'Ponded' in c]}")
        else:
            xs = sorted(p["X"] for p in sd["dloads"][0])
            if not (_close(xs[0], 20.0, 1e-6) and _close(xs[-1], 40.0, 1e-6)):
                fails.append(f"a load across a head at one node was cut: x {xs}")
        # The same load, its right half over a head boundary along the crest.
        nodes = [_FE_STEADY_NODES[0] + [(7, "total head", 19), (8, "total head", 19)]]
        _, (sd, cav) = _fez(_write_fe_fez(td, "half", nodes=nodes, calc_pwp=False,
                                          more_replace=(crest, staged, head19)))
        if not _has(cav, "drawn along the ground surface (in part)") \
                or not _has(cav, "'Ponded Water Load 1' (the part kept)", "staged in RS2"):
            fails.append(f"a staged load handed over in part: notes "
                         f"{[c[:90] for c in cav if 'Ponded' in c]}")
        # A triangular load priced from a piezometric line at 20, magnitude 1 at
        # (0, 9), 2 at (20, 18) and 3 at (40, 18); the crest, held at 19, is handed
        # over, and the face keeps its own magnitudes, 1 to 2.
        tri = (("        num points: 2\n        0: 0, 9\n        1: 0, 4.5",
                "        num points: 3\n        0: 0, 9\n        1: 20, 18\n"
                "        2: 40, 18"),
               ("      triangular: no", "      triangular: yes"),
               ("      magnitude1: 0", "      magnitude1: 1"),
               ("      magnitude2: 0", "      magnitude2: 3"),
               ("      usesPiezos: no", "      usesPiezos: yes"),
               ("      piezoID: 0", "      piezoID: 1"),
               ("piezos:\n1\n1\n3\n0 9\n20 9\n40 15", "piezos:\n1\n1\n2\n0 20\n40 20"))
        nodes = [_FE_STEADY_NODES[0] + [(6, "total head", 19), (7, "total head", 19),
                                        (8, "total head", 19)]]
        _, (sd, cav) = _fez(_write_fe_fez(td, "tri", nodes=nodes, calc_pwp=False,
                                          more_replace=tri))
        pts = [p for b in sd["dloads"] for p in b]
        gw = sd["gamma_water"]
        lo = next((p for p in pts if abs(p["X"]) < 1e-6), None)
        hi = max(pts, key=lambda p: p["X"]) if pts else None
        if lo is None or hi is None or hi["X"] > 20.0 + 1e-6 \
                or not _close(lo["Normal"], 1.0 * gw * 11.0, 1e-6) \
                or not _close(hi["Normal"], 2.0 * gw * (20.0 - hi["Y"]), 1e-3):
            fails.append(f"the face part of a split triangular load: "
                         f"{[(round(p['X'], 4), round(p['Normal'], 4)) for p in pts]}, "
                         f"expected magnitude 1 at x = 0 and 2 at x = 20")
        if not _has(cav, "water at 20 from its piezometric line", "stands at 19"):
            fails.append("a piezo-priced part handed over at another level was not named")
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
    ("B20. RS2 steady FE groundwater", check_rs2_fe_steady),
    ("B21. RS2 transient FE groundwater", check_rs2_fe_transient),
    ("B22. RS2 FE groundwater, loud notes", check_rs2_fe_loud),
    ("B23. RS2 FE groundwater round trip", check_rs2_fe_round_trip),
    ("B24. RS2 FE groundwater, vendor files", check_rs2_fe_vendor),
    ("B25. RS2 FE heads, one level, one node", check_rs2_fe_heads),
    ("B26. RS2 FE seepage faces", check_rs2_fe_exit_faces),
    ("B27. RS2 FE ponded loads, internal edges", check_rs2_fe_loads_lines),
    ("B28. RS2 FE stage history and settings", check_rs2_fe_history_flags),
    ("B29. RS2 FE head on one node, groundwater #004", check_rs2_fe_one_node_vendor),
    ("B30. RS2 FE ponded water derived (871a)", check_rs2_fe_water_auto),
    ("B31. Slide2 FE groundwater, built", check_s2_fe_groundwater),
    ("B32. Slide2 FE groundwater, tutorials", check_s2_fe_vendor),
    ("B33. Python 3.9 syntax", check_py39_syntax),
    ("B34. RS2 FE ponded loads handed over", check_rs2_fe_handed_over),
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
