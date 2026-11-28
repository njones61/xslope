"""A circle that only touches the ground at a vertex, and round-off that misses it.

The toe of a steep face is a vertex. A circle can enter on the crest, pass below
the face, touch the toe vertex and dip below the ground again beyond it, with
the ground on both sides of the vertex inside the circle. The vertex is then the
circle's only downhill exit (SLOPE/W's Eurocode design Case 2, analysis 1, has
its critical circle there). When the touch is exact the vertex is a root of both
segments and the circle slices; written to a workbook at ten significant digits
and read back, the vertex sits ~1e-11 inside the circle, there is no root, and
the slicer refused the circle with "Expected at least 2 intersection points, but
got 1."

The fix (``slice._touch_vertices``, called from ``get_sorted_intersections``
only when the crossings fall short of two) counts an interior vertex as a
crossing when it lies inside the circle by no more than 1e-6 of the section's
extent and the ground leaves it into the circle on both sides. What is pinned
here, on a section like the Eurocode one built in code (no vendor file):

  1. the touch circle and its twelve neighbors (Xo, Yo and R each moved by
     +-1e-11 and +-1e-9) all slice, exit at the toe vertex and give Spencer's F
     within 1e-6 of the touch circle's; the same mirrored to face left;
  2. a circle that already has two crossings keeps exactly the pair it had: the
     section extended past the circle's far crossing, the toe vertex a hair
     inside, slices to the far crossing as before;
  3. not touches: a vertex a crossing passes near (the ground leaves it outward
     on one side), a vertex 1e-4 of the section inside the circle (beyond the
     tolerance), and a circle tangent to the flat beyond the toe (a segment, not
     a vertex) give the same intersections with and without the fix;
  4. a mutation: with ``_touch_vertices`` stubbed empty, the inside neighbors of
     leg 1 are refused again with the original message.

Run directly:  PYTHONPATH=. python3 test/circle_vertex_touch_check.py
"""

import contextlib
import copy
import io
import math
import os
import tempfile
import warnings

from shapely.geometry import LineString

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(_REPO, "docs", "lem", "files", "xslope_acads_simple.xlsx")

# The Eurocode Case 2 section: a 15 m face at 1H:2.5V from the crest at (24, 25)
# down to the toe at (30, 10), level ground beyond to the model's end at x = 50.
GROUND = [(0.0, 25.0), (24.0, 25.0), (30.0, 10.0), (50.0, 10.0)]
TOE = (30.0, 10.0)
# SLOPE/W's critical center; the radius puts the circle through the toe vertex.
XO, YO = 40.74850098290233, 39.779526130337686
R_TOUCH = math.hypot(XO - TOE[0], YO - TOE[1])
NUDGES = (1e-11, -1e-11, 1e-9, -1e-9)
NUM_SLICES = 30
F_TOL = 1e-6          # absolute, on Spencer's F
XY_TOL = 1e-6         # the exit point, model units


def _quiet(fn, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with contextlib.redirect_stdout(io.StringIO()):
            return fn(*a, **k)


def _ground(mirror):
    return [(-x, y) for x, y in reversed(GROUND)] if mirror else list(GROUND)


def _model(ground):
    """A dry single-material section on ``ground``, through a workbook round trip
    so every derived key the slicer reads is there."""
    from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
    sd = copy.deepcopy(_quiet(load_slope_data, BASE))
    sd["unit_system"] = "metric"
    sd["gamma_water"] = 9.81
    sd["profile_lines"] = [{"coords": ground, "mat_id": 0, "size": None}]
    sd["materials"] = [dict(sd["materials"][0], name="Soil", gamma=20.0,
                            gamma_sat=None, c=5.0, phi=30.0, option="mc",
                            u="none", ru=0.0)]
    sd["max_depth"] = 0.0
    for key in ("dloads", "dloads2", "line_loads", "reinforcement_lines"):
        if key in sd:
            sd[key] = []
    sd["piezo_line"] = []
    sd["piezo_line2"] = []
    sd["circles"] = [{"Xo": 40.0, "Yo": 40.0, "Depth": 0.0, "R": 32.0}]
    sd["circular"] = True
    path = tempfile.NamedTemporaryFile(suffix=".xlsx", delete=False).name
    try:
        _quiet(save_slope_data_to_xlsx, sd, path)
        return _quiet(load_slope_data, path)
    finally:
        os.unlink(path)


def _circle(Xo, Yo, R):
    return {"Xo": Xo, "Yo": Yo, "R": R, "Depth": Yo - R}


def _slice_and_solve(sd, c):
    """(F, surface, msg) for one circle; F None when slicing or Spencer fails."""
    from xslope.slice import generate_slices
    from xslope.solve import spencer
    ok, res = _quiet(generate_slices, copy.deepcopy(sd), circle=c,
                     num_slices=NUM_SLICES)
    if not ok:
        return None, None, str(res)
    df, surface = res
    ok2, r = _quiet(spencer, df.copy())
    if not ok2:
        return None, surface, str(r)
    return r["FS"], surface, ""


def _pair(ground_coords, c):
    from xslope.slice import get_sorted_intersections
    ok, msg, pts = get_sorted_intersections(None, LineString(ground_coords),
                                            circle_params=c)
    return (ok, msg, [(p.x, p.y) for p in pts] if pts else None)


@contextlib.contextmanager
def _fix_disabled():
    """Mutation harness: the slicer as it was before touch vertices counted."""
    from xslope import slice as sl
    original = sl._touch_vertices
    sl._touch_vertices = lambda *a, **k: []
    try:
        yield
    finally:
        sl._touch_vertices = original


def _neighbors(mirror):
    sgn = -1.0 if mirror else 1.0
    out = []
    for e in NUDGES:
        out.append((f"Xo{e:+g}", _circle(sgn * XO + e, YO, R_TOUCH)))
        out.append((f"Yo{e:+g}", _circle(sgn * XO, YO + e, R_TOUCH)))
        out.append((f"R{e:+g}", _circle(sgn * XO, YO, R_TOUCH + e)))
    return out


def check_touch_family(mirror):
    """Leg 1: the touch circle and its neighbors all exit at the toe."""
    failures = []
    side = "left-facing" if mirror else "right-facing"
    sd = _model(_ground(mirror))
    sgn = -1.0 if mirror else 1.0
    toe = (sgn * TOE[0], TOE[1])
    f0, surf0, msg0 = _slice_and_solve(sd, _circle(sgn * XO, YO, R_TOUCH))
    if f0 is None:
        return [f"{side}: the touch circle itself fails ({msg0})"]
    print(f"  {side}: touch circle R={R_TOUCH!r}  F = {f0:.9f}")
    for name, c in _neighbors(mirror):
        f, surf, msg = _slice_and_solve(sd, c)
        if f is None:
            failures.append(f"{side} {name}: refused ({msg})")
            print(f"    {name:9s} REFUSED: {msg}")
            continue
        x0, _, x1, _ = surf.bounds
        coords = list(surf.coords)
        exit_pt = coords[0] if mirror else coords[-1]
        off = math.hypot(exit_pt[0] - toe[0], exit_pt[1] - toe[1])
        print(f"    {name:9s} exit ({exit_pt[0]:.9f}, {exit_pt[1]:.9f})  "
              f"F = {f:.9f}  dF = {f - f0:+.1e}")
        if off > XY_TOL:
            failures.append(f"{side} {name}: exit at {exit_pt}, not the toe {toe}")
        if abs(f - f0) > F_TOL:
            failures.append(f"{side} {name}: F {f:.9f} vs the touch circle's "
                            f"{f0:.9f}")
    return failures


def check_two_crossings_unchanged():
    """Leg 2: with the section run past the far crossing, the pair is unchanged."""
    failures = []
    long_ground = GROUND[:-1] + [(70.0, 10.0)]
    for e in (0.0, 1e-11, 1e-9):
        c = _circle(XO, YO, R_TOUCH + e)
        now = _pair(long_ground, c)
        with _fix_disabled():
            before = _pair(long_ground, c)
        print(f"    R{e:+g}: {now[2]}  {'same' if now == before else 'CHANGED'}")
        if now != before:
            failures.append(f"long section R{e:+g}: {before} became {now}")
    return failures


def check_not_touches():
    """Leg 3: vertices that are not touches add nothing; a segment tangent stays as it was."""
    from xslope.slice import _touch_vertices
    failures = []
    g = LineString(GROUND)
    span = 50.0
    cases = []
    # A circle crossing the flat 1e-9 beyond the toe: the toe vertex is a hair
    # inside, but the flat leaves it outward — the crossing is the flat's root.
    xc = TOE[0] + 1e-9
    cases.append(("crossing next to the toe", _circle(XO, YO, math.hypot(XO - xc, YO - TOE[1]))))
    # The touch circle grown so the toe is 1e-4 of the section inside it: past
    # the tolerance, the circle dips below the toe and is not a touch.
    cases.append(("toe 1e-4 of the section inside", _circle(XO, YO, R_TOUCH + 1e-4 * span)))
    # Tangent to the flat beyond the toe at (40, 10), from above, meeting the
    # ground nowhere else: a segment touch is not a vertex and is left as it was
    # (refused when exact, a 1e-5-wide arc when the circle cuts the flat).
    for e in (0.0, 1e-11, -1e-11):
        cases.append((f"tangent to the flat R{e:+g}", _circle(40.0, 15.0, 5.0 + e)))
    for name, c in cases:
        tv = _touch_vertices(c["Xo"], c["Yo"], c["R"], g)
        now = _pair(GROUND, c)
        with _fix_disabled():
            before = _pair(GROUND, c)
        pts = "refused" if not now[0] else ", ".join(f"({x:.6f}, {y:.6f})" for x, y in now[2])
        print(f"    {name:32s} touch vertices {len(tv)}  {pts}  "
              f"{'same' if now == before else 'CHANGED'}")
        if tv:
            failures.append(f"{name}: counted {[(p.x, p.y) for p in tv]} as a touch")
        if now != before:
            failures.append(f"{name}: intersections {before} became {now}")
    return failures


def check_mutation():
    """Leg 4: with the fix stubbed out, the inside neighbors are refused again."""
    failures = []
    sd = _model(_ground(False))
    with _fix_disabled():
        f, _, msg = _slice_and_solve(sd, _circle(XO, YO, R_TOUCH + 1e-9))
    print(f"    fix off, R+1e-9: {'F = %.6f' % f if f is not None else msg}")
    if f is not None or "Expected at least 2 intersection points, but got 1" not in msg:
        failures.append("mutation: the toe-inside circle should be refused without "
                        "the fix — this check no longer exercises the bug")
    return failures


def run():
    failures = []
    print("Circle touching the toe vertex, and its round-off neighbors:")
    failures += check_touch_family(mirror=False)
    failures += check_touch_family(mirror=True)
    print("  two crossings already: the pair does not move")
    failures += check_two_crossings_unchanged()
    print("  not touches:")
    failures += check_not_touches()
    print("  mutation:")
    failures += check_mutation()
    return failures


def main():
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll vertex-touch checks passed.")


if __name__ == "__main__":
    main()
