"""Spencer and Morgenstern-Price do not report a solution no soil could carry.

Their equations can have more than one solution on a slip surface. Some rest on side
forces that slope backward, need more shear than the soil has, or act outside the
slices, usually at a very low factor of safety, and a non-circular search goes straight
to them. Such a solution is kept only if it stands no more than 15% below a simpler
method's on the same slices (Bishop's on a circle, or the Ordinary Method's where
Bishop's has none; uncorrected Janbu's elsewhere). Morgenstern-Price also refuses a
solution that reverses the base normal on any slice, as the other methods do.

WHAT IS CHECKED

* two surfaces of the Slide2 benchmark VP78 where Spencer used to read 0.65 and 0.73:
  it now agrees with Morgenstern-Price, and names the solution it passed over;
* searches that used to end on a false answer: ACADS 4 (VP9) as filed with
  Morgenstern-Price (0.17 to 0.21), and VP17 with every point free with both methods
  (0.50 and 0.14 against a critical circle of 1.341);
* the three VP78 answers docs/lem/search.md quotes (about a minute of the run);
* the reinforced embankment VP30 has no valid Spencer solution on either published
  circle, while Morgenstern-Price, whose side forces look as doubtful, is kept because
  Bishop's method backs it;
* sound solutions with doubtful side forces are kept: the James Bay dike under an 8 m
  crack, where only the Ordinary Method can back Spencer, and strength draws of VP34;
* the side strength `generate_slices` adds up, by hand on a two-layer slope, and NaN
  where a layer has no constant c and phi;
* the direction test reads the same on a slope and on its mirror image;
* two mutations: with the 15% rule off, VP78's false answer comes back; with the rule
  tightened to no allowance at all, sound draws of VP34 are refused.

Run directly:  PYTHONPATH=. python3 test/false_low_answers_check.py
"""
import contextlib
import copy
import io
import os
import sys
import warnings

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
warnings.filterwarnings("ignore")

from shapely import affinity  # noqa: E402
from shapely.geometry import LineString  # noqa: E402

from xslope import solve  # noqa: E402
from xslope.fileio import load_slope_data  # noqa: E402
from xslope.search import noncircular_search  # noqa: E402
from xslope.slice import generate_slices  # noqa: E402

CORPUS = os.path.join(ROOT, "docs", "verification", "files", "rocscience")
JAMES_BAY = os.path.join(ROOT, "docs", "lem", "files", "xslope_james_bay.xlsx")

#: VP78, undrained clay: where today's search used to end with each method.
VP78_SURFACES = (
    [(45.1, 30.0), (65.2, 18.0), (85.8, 0.2), (112.0, 0.0), (136.2, 6.0),
     (155.2, 23.3), (176.1, 44.9), (224.4, 80.0)],
    [(51.7, 30.0), (65.7, 18.4), (86.7, 2.6), (112.0, 0.0), (134.7, 8.8),
     (155.0, 23.5), (177.4, 43.5), (219.8, 80.0)])

#: VP78: eight points on its critical circle (1.135), the ends just outside the ground.
VP78_START = [(33.451, 32.063), (61.53, 11.842), (86.745, 2.634), (111.96, 0.017),
              (137.176, 3.519), (162.391, 13.793), (187.606, 33.705), (214.509, 83.1)]

#: VP17: four points on its critical circle (1.341), the ends just outside the ground.
VP17_START = [(4.639, 5.0375), (9.116, 4.283), (13.342, 5.501), (17.773, 10.23)]
VP17_CIRCLE = 1.341

#: VP34 strengths (c in psf, phi in degrees) of the Phase II and Phase I fills in two
#: draws where Spencer's side forces look doubtful and its answer is sound.
VP34_DRAWS = (((4859.0, 9.9), (898.0, 0.0)), ((4030.0, 14.4), (517.0, 0.0)))


def quiet(fn, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*args, **kwargs)


def load(name):
    return quiet(load_slope_data, os.path.join(CORPUS, name))


def free(points):
    return [{"X": float(x), "Y": float(y), "Movement": "Free"} for x, y in points]


def sliced(sd, num_slices=40, **surface):
    ok, res = quiet(generate_slices, sd, num_slices=num_slices, **surface)
    if not ok:
        raise AssertionError(f"could not slice: {res}")
    return res[0]


def answer(method, df):
    """`(FS or None, results dict or message)`."""
    ok, res = quiet(getattr(solve, method), df.copy())
    return (float(res["FS"]) if ok else None), res


def leg_the_right_solution_is_found():
    fails = []
    for k, points in enumerate(VP78_SURFACES):
        df = sliced(load("vp078.xlsx"), 30, non_circ=free(points))
        spencer, res = answer("spencer", df)
        mprice, _ = answer("mprice", df)
        if spencer is None or mprice is None or abs(spencer / mprice - 1) > 0.02:
            fails.append(f"VP78 surface {k + 1}: Spencer {spencer}, "
                         f"Morgenstern-Price {mprice}")
        elif not any("slope backward" in w for w in res["warnings"]):
            fails.append(f"VP78 surface {k + 1}: the solution passed over is not named: "
                         f"{res['warnings']}")
        else:
            print(f"  VP78 surface {k + 1}: Spencer {spencer:.3f}, "
                  f"Morgenstern-Price {mprice:.3f}")
    return fails


def leg_searches_end_on_a_real_answer():
    fails = []
    cases = [("ACADS 4 as filed", "vp009.xlsx", None, "mprice", 40, 0.68, 0.73)]
    cases += [("VP17, every point free", "vp017.xlsx", VP17_START, m, 30,
               0.98 * VP17_CIRCLE, 1.05 * VP17_CIRCLE) for m in ("spencer", "mprice")]
    for label, name, start, method, n, low, high in cases:
        sd = load(name)
        if start:
            sd["non_circ"] = free(start)
        cache = quiet(noncircular_search, sd, method, diagnostic=False, num_slices=n)[0]
        got = float(cache[0]["FS"]) if cache else float("nan")
        if low <= got <= high:
            print(f"  {label}, {method}: {got:.3f}")
        else:
            fails.append(f"{label}, {method}: the search ends at {got:.3f}, outside "
                         f"{low:.2f} to {high:.2f}")
    return fails


def leg_the_search_page_numbers():
    """docs/lem/search.md: VP78 without a crack, with a 19 ft crack, with the cutoff."""
    fails = []
    for label, want in (("no crack", "below 0.9"), ("19 ft crack", 0.97), ("cutoff", 0.98)):
        sd = load("vp078.xlsx")
        if label == "19 ft crack":
            sd.update(tcrack_depth=19.0, tcrack_water=0.0, tcrack_surface=LineString(
                [(x, y - 19.0) for x, y in sd["ground_surface"].coords]))
        elif label == "cutoff":
            sd["tension_cutoff"] = True
            sd["materials"] = [dict(m, t_cut=0.0) for m in sd["materials"]]
        sd["non_circ"] = free(VP78_START)
        got = float(quiet(noncircular_search, sd, "spencer", diagnostic=False,
                          num_slices=30)[0][0]["FS"])
        # Without a crack the search stops against the 15% rule, and where along it
        # moves with the rounding of the start (0.867 to 0.886).
        if (0.85 < got < 0.9) if want == "below 0.9" else round(got, 2) == want:
            print(f"  VP78 from eight points, {label}: {got:.3f}")
        else:
            fails.append(f"VP78 from eight points, {label}: {got:.4f}, and "
                         f"docs/lem/search.md says {want}")
    return fails


def leg_the_reinforced_embankment():
    fails = []
    for name, bishop in (("vp030a.xlsx", 1.690), ("vp030b.xlsx", 1.656)):
        sd = load(name)
        df = sliced(sd, circle=sd["circles"][0])
        spencer, why = answer("spencer", df)
        mprice, _ = answer("mprice", df)
        if spencer is not None:
            fails.append(f"{name}: Spencer reports {spencer:.3f} against Bishop's {bishop}")
        elif "slope backward" not in why or "below Bishop's" not in why:
            fails.append(f"{name}: the refusal does not say why: {why}")
        elif solve.failure_kind(why) != "inadmissible":
            fails.append(f"{name}: the refusal is classified {solve.failure_kind(why)}")
        if mprice is None or abs(mprice / bishop - 1) > 0.02:
            fails.append(f"{name}: Morgenstern-Price {mprice} against Bishop's {bishop}")
        if not fails:
            print(f"  {name[:-5]}: Spencer has no valid solution, "
                  f"Morgenstern-Price {mprice:.3f}")
    return fails


def _james_bay():
    sd = quiet(load_slope_data, JAMES_BAY)
    sd.update(tension_cutoff=False, tcrack_depth=8.0, tcrack_water=0.0,
              tcrack_surface=LineString([(x, y - 8.0)
                                         for x, y in sd["ground_surface"].coords]))
    return sliced(sd, circle=dict(Xo=33.259, Yo=31.505, R=30.685, Depth=31.505 - 30.685))


def _vp34(draw):
    sd = load("vp034.xlsx")
    sd["materials"] = copy.deepcopy(sd["materials"])
    for m, (c, phi) in zip([sd["materials"][0], sd["materials"][2]], draw):
        m["c"], m["phi"] = c, phi
    return sliced(sd, non_circ=sd["non_circ"])


def leg_sound_solutions_are_kept():
    fails = []
    df = _james_bay()
    got = {m: answer(m, df)[0] for m in ("bishop", "oms", "spencer", "mprice")}
    if got["bishop"] is not None or got["oms"] is None:
        fails.append(f"James Bay no longer tests the Ordinary Method's backing: {got}")
    if not got["spencer"] or not got["mprice"] or \
            abs(got["spencer"] / got["mprice"] - 1) > 0.02:
        fails.append(f"James Bay, 8 m crack: {got}")
    else:
        print(f"  James Bay, 8 m crack: Spencer {got['spencer']:.3f}, "
              f"Morgenstern-Price {got['mprice']:.3f}")
    for k, draw in enumerate(VP34_DRAWS):
        df = _vp34(draw)
        spencer, why = answer("spencer", df)
        mprice, _ = answer("mprice", df)
        if spencer is None or mprice is None or abs(spencer / mprice - 1) > 0.05:
            fails.append(f"VP34 draw {k + 1}: Spencer {spencer or why}, "
                         f"Morgenstern-Price {mprice}")
        else:
            print(f"  VP34 draw {k + 1}: Spencer {spencer:.3f}, "
                  f"Morgenstern-Price {mprice:.3f}")
    return fails


def leg_the_side_strength():
    """A slice's cohesion over its height, and the steepest friction it crosses."""
    fails = []
    sd = load("vp034.xlsx")
    df = sliced(sd, non_circ=sd["non_circ"])
    heights = df[[c for c in df.columns if c[0] == "h" and c[1:].isdigit()]].values
    mats = [sd["materials"][p["mat_id"]] for p in sd["polygons"]]
    if heights.shape[1] == len(mats):
        c = np.array([m["c"] for m in mats])
        t = np.tan(np.radians([m["phi"] for m in mats]))
        if not np.allclose(heights @ c, df["side_c"]):
            fails.append("the cohesion over the slice height is not the layers' sum")
        if not np.allclose(np.where(heights > 0, t, 0).max(axis=1), df["side_t"]):
            fails.append("the friction is not the largest the slice crosses")
    else:
        fails.append(f"{heights.shape[1]} height columns against {len(mats)} zones")
    # one boundary by hand: 100 of cohesion, 200 of thrust at tan(phi) 0.5, 50 of shear
    two = df.iloc[:2].copy()
    two["side_c"], two["side_t"] = [100.0, 80.0], [0.5, 0.2]
    theta = np.arctan(0.25)
    got = solve._side_shear_ratio(two, np.array([0.0, 200.0 / np.cos(theta), 0.0]), theta)
    if abs(got - 50.0 / 200.0) > 1e-9:
        fails.append(f"shear over strength reads {got:.4f}, by hand 0.25")
    two["side_c"] = [100.0, np.nan]
    if solve._side_shear_ratio(two, np.array([0.0, 1e9, 0.0]), theta) != 0.0:
        fails.append("the test runs where a layer's side strength is unknown")
    odd = copy.deepcopy(sd)
    odd["materials"][2].update(option="cp", c=0.0, cp=0.3, r_elev=600.0)
    ok, res = quiet(generate_slices, odd, num_slices=40, non_circ=odd["non_circ"])
    if ok and np.isfinite(res[0]["side_c"]).all():
        fails.append("a layer whose strength varies with depth has a side strength")
    if not fails:
        print("  the side strength is the layers' own, and unknown where it varies")
    return fails


def _mirrored(points, sd):
    """A one-soil model and a surface on it, reflected left to right."""
    out = copy.deepcopy(sd)

    def flip(coords):
        return [(-x, y) for x, y in reversed(list(coords))]

    out["ground_surface"] = LineString(flip(sd["ground_surface"].coords))
    for line in out["profile_lines"]:
        line["coords"] = flip(line["coords"])
    for zone in out["polygons"]:
        zone["polygon"] = affinity.scale(zone["polygon"], xfact=-1, origin=(0, 0))
    out["domain_polygon"] = affinity.scale(sd["domain_polygon"], xfact=-1, origin=(0, 0))
    return out, flip(points)


def leg_the_mirror_image():
    fails = []
    sd = load("vp078.xlsx")
    for k, points in enumerate(VP78_SURFACES):
        flipped, mirrored = _mirrored(points, sd)
        here = sliced(sd, 30, non_circ=free(points))
        there = sliced(flipped, 30, non_circ=free(mirrored))
        for method in ("spencer", "mprice"):
            a, b = answer(method, here)[0], answer(method, there)[0]
            if a is None or b is None or abs(a / b - 1) > 1e-3:
                fails.append(f"VP78 surface {k + 1}, {method}: {a} facing left, "
                             f"{b} facing right")
    if not fails:
        print("  VP78's surfaces read the same facing left and right")
    return fails


def leg_mutations():
    fails, limit = [], solve.DOUBTFUL_MIN_OF_SIMPLER
    try:
        solve.DOUBTFUL_MIN_OF_SIMPLER = 0.0
        off = leg_the_right_solution_is_found()
        solve.DOUBTFUL_MIN_OF_SIMPLER = 1.0
        tight = leg_sound_solutions_are_kept()
    finally:
        solve.DOUBTFUL_MIN_OF_SIMPLER = limit
    for label, caught in (("the rule off", off), ("no allowance at all", tight)):
        if caught:
            print(f"  {label} -> caught ({len(caught)} failure(s))")
        else:
            fails.append(f"with {label} every leg still passes")
    return fails


LEGS = (("the right solution is found", leg_the_right_solution_is_found),
        ("searches end on a real answer", leg_searches_end_on_a_real_answer),
        ("the search page's numbers", leg_the_search_page_numbers),
        ("the reinforced embankment", leg_the_reinforced_embankment),
        ("sound solutions are kept", leg_sound_solutions_are_kept),
        ("the side strength", leg_the_side_strength),
        ("the mirror image", leg_the_mirror_image),
        ("mutations", leg_mutations))


def run():
    """Failures as a list, for run_tests.py."""
    fails = []
    for title, leg in LEGS:
        print(f"[{title}]")
        try:
            fails += leg()
        except Exception as exc:          # a crash is a failure, not a pass
            fails.append(f"{title} raised {exc!r}")
    return fails


if __name__ == "__main__":
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print("  - " + f)
        sys.exit(1)
    print("\nFalse low answers: all legs pass")
