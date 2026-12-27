"""Tension-crack mirror-symmetry regression test.

A tension crack — and the water thrust inside it when the crack is full — must
act the same way regardless of which way the slope faces, so reflecting a model
left-to-right must leave every method's factor of safety unchanged. This guards
the right-facing sign of the tension-crack water force across all six methods.

Background (audit finding, June 2026): the dry crack (geometry truncation only)
was already symmetric, but the water-filled crack was asymmetric by 5-8% for
oms/bishop/janbu/corps/lowe — only Spencer was correct. The cause was a sign
mismatch: slice.py pre-negated the crack water force on right-facing slopes for
Spencer's real-coordinate force balance, but the orientation-normalized methods
consume it as a driving-positive magnitude and did not want that negation. The
fix stores the force as a positive magnitude (like the seismic kw) and lets
Spencer flip it in its own right-facing swap block. Five checks are pinned here:

  1. mirror symmetry — a model and its left-right reflection give the same FS for
     every method, both dry and water-filled;
  2. physical sign — a water-filled crack must LOWER the FS relative to a dry
     crack of the same depth (the water thrust is destabilizing);
  3. shallow surfaces — a surface that never reaches the bottom of the crack is not
     cut by it, so the crack and its water leave its FS unchanged;
  4. drawing — on both facings the water's pressure triangle stands outside the
     sliding mass at the crack, its arrows point into the mass, and it rises from
     the bottom of the crack by the depth of the water; and
  5. line of thrust — it meets the crack where the water's force acts, a third of
     the water's depth above the bottom of the crack, and the bottom of a dry one.

Run directly:  PYTHONPATH=. python3 test/tension_crack_symmetry_check.py
"""

import contextlib
import copy
import io
import math
import os

from shapely.affinity import scale
from shapely.geometry import LineString

from xslope.fileio import load_slope_data
from xslope.slice import generate_slices
from xslope.solve import oms, bishop, spencer, janbu, corps, lowe, mprice

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODEL = os.path.join(_REPO, "docs/lem/files/xslope_acads_simple.xlsx")
TCRACK_DEPTH = 4.0
TCRACK_WATER = 3.0
METHODS = [("oms", oms), ("bishop", bishop), ("janbu", janbu),
           ("corps", corps), ("lowe", lowe), ("spencer", spencer)]
TOL_PCT = 0.05  # mirror asymmetry must be below this (well under arc-discretization noise)


def _mirror_x(geom):
    return scale(geom, xfact=-1.0, yfact=1.0, origin=(0, 0))


def mirror_slope_data(d):
    """Reflect a model about x=0, reproducing what load_slope_data would build for
    the mirror-image input (ground_surface re-sorted ascending in x)."""
    m = copy.deepcopy(d)
    gs = _mirror_x(d["ground_surface"])
    m["ground_surface"] = LineString(sorted(list(gs.coords), key=lambda c: c[0]))
    if d.get("domain_polygon") is not None:
        m["domain_polygon"] = _mirror_x(d["domain_polygon"])
    m["polygons"] = [{"polygon": _mirror_x(p["polygon"]), "mat_id": p["mat_id"]}
                     for p in d["polygons"]]
    if d.get("profile_lines"):
        m["profile_lines"] = [{"coords": [(-x, y) for (x, y) in reversed(p["coords"])],
                               "mat_id": p["mat_id"]} for p in d["profile_lines"]]
    m["circles"] = [dict(c, Xo=-c["Xo"]) for c in d["circles"]]
    return m


def _solve_all(d, ns=40):
    with contextlib.redirect_stdout(io.StringIO()):
        ok, res = generate_slices(d, circle=d["circles"][0], num_slices=ns)
    assert ok, f"generate_slices failed: {res}"
    slice_df, _ = res
    out = {}
    for name, fn in METHODS:
        with contextlib.redirect_stdout(io.StringIO()):
            ok2, r = fn(slice_df.copy())
        out[name] = r["FS"] if ok2 else None
    return out, slice_df


def _load(water):
    d = load_slope_data(MODEL)
    d["tcrack_depth"] = TCRACK_DEPTH
    d["tcrack_water"] = water
    return d


def check_symmetry(water, label):
    base = _load(water)
    left, sdf_l = _solve_all(base)
    right, sdf_r = _solve_all(mirror_slope_data(base))
    rf_l = bool(sdf_l["y_lt"].iat[0] > sdf_l["y_rt"].iat[-1])
    rf_r = bool(sdf_r["y_lt"].iat[0] > sdf_r["y_rt"].iat[-1])
    assert not rf_l and rf_r, f"expected left right_facing=False, mirror=True (got {rf_l}, {rf_r})"

    print(f"  {label} crack (depth={TCRACK_DEPTH}, water={water}):")
    failures = []
    for name, _ in METHODS:
        fl, fr = left[name], right[name]
        if fl is None or fr is None:
            failures.append(f"{name}: solve failed (left={fl}, right={fr})")
            continue
        asym = abs(fl - fr) / fl * 100
        flag = "ok" if asym < TOL_PCT else "FAIL"
        print(f"    {name:8s} left={fl:.6f} mirror={fr:.6f}  asym={asym:.4f}%  {flag}")
        if asym >= TOL_PCT:
            failures.append(f"{name}: {asym:.3f}% mirror asymmetry (left={fl:.5f}, mirror={fr:.5f})")
    return failures


def check_water_lowers_fs():
    """A water-filled crack must lower the FS relative to a dry crack of the same depth."""
    dry, _ = _solve_all(_load(0.0))
    wet, _ = _solve_all(_load(TCRACK_WATER))
    print("  water must LOWER FS vs dry crack:")
    failures = []
    for name, _ in METHODS:
        ok = wet[name] < dry[name]
        print(f"    {name:8s} dry={dry[name]:.5f} -> wet={wet[name]:.5f}  {'ok' if ok else 'WRONG'}")
        if not ok:
            failures.append(f"{name}: water did not lower FS (dry={dry[name]:.5f}, wet={wet[name]:.5f})")
    return failures


def check_shallow_surface():
    """A surface too shallow to reach the crack takes neither the crack nor its water."""
    print("  a surface too shallow to reach the crack is left alone:")
    failures = []

    def shallow(water, depth):
        d = _load(water)
        d["tcrack_depth"] = depth
        # A circle through two points of the slope face, sagging 60% of the crack's
        # depth below the chord between them, so none of it is as deep as the crack.
        pts = list(d["ground_surface"].coords)
        (x1, y1), (x2, y2) = max(zip(pts, pts[1:]),
                                 key=lambda s: abs(s[1][1] - s[0][1]))
        (xa, ya), (xb, yb) = [(x1 + f * (x2 - x1), y1 + f * (y2 - y1)) for f in (0.1, 0.9)]
        chord = math.hypot(xb - xa, yb - ya)
        sag = 0.6 * TCRACK_DEPTH
        R = ((chord / 2) ** 2 + sag ** 2) / (2 * sag)
        up = (R - sag) / chord
        Xo, Yo = (xa + xb) / 2 - up * (yb - ya), (ya + yb) / 2 + up * (xb - xa)
        d["circles"] = [dict(Xo=Xo, Yo=Yo, Depth=Yo - R, R=R)]
        return d

    for facing in ("left-facing", "right-facing"):
        fs = {}
        for label, water, depth in (("no crack", 0.0, 0.0), ("dry", 0.0, TCRACK_DEPTH),
                                    ("water", TCRACK_WATER, TCRACK_DEPTH)):
            d = shallow(water, depth)
            fs[label], sdf = _solve_all(d if facing == "left-facing" else
                                        mirror_slope_data(d))
            if sdf["t"].abs().max() > 0:
                failures.append(f"shallow surface, {facing}: crack water is applied to a "
                                f"surface the crack does not cut")
        solved = [n for n, _ in METHODS if fs["no crack"][n] is not None]
        off = [f"{n} {fs['no crack'][n]:.4f} -> {fs[k][n]}" for n in solved
               for k in ("dry", "water") if fs[k][n] != fs["no crack"][n]]
        print(f"    {facing:13s} bishop {fs['no crack']['bishop']:.4f} with no crack, "
              f"{fs['water']['bishop']:.4f} with a crack holding water  "
              f"{'WRONG' if off else 'ok'}")
        if len(solved) < 3:
            failures.append(f"shallow surface, {facing}: only {solved} solved it")
        if off:
            failures.append(f"shallow surface, {facing}: the crack changed the FS of a "
                            f"surface it does not cut ({'; '.join(off)})")
    return failures


def check_line_of_thrust():
    """The line of thrust meets the crack where the water in it pushes."""
    print("  the line of thrust meets the crack at the water's force:")
    failures = []
    for water in (0.0, TCRACK_WATER, TCRACK_DEPTH):
        base = _load(water)
        for facing, d in (("left-facing", base), ("right-facing", mirror_slope_data(base))):
            with contextlib.redirect_stdout(io.StringIO()):
                ok, res = generate_slices(d, circle=d["circles"][0], num_slices=40)
            assert ok, res
            for name, fn in (("spencer", spencer), ("mprice", mprice)):
                df = res[0].copy()
                with contextlib.redirect_stdout(io.StringIO()):
                    ok, r = fn(df)
                where = f"line of thrust, {name}, {facing}, {water} of water"
                if not ok:
                    failures.append(f"{where}: no solution: {r}")
                    continue
                ends = [(df["yt_l"].iat[0], df["y_lb"].iat[0]),
                        (df["yt_r"].iat[-1], df["y_rb"].iat[-1])]
                crack, toe = ends if facing == "right-facing" else ends[::-1]
                rise = crack[0] - crack[1]
                if abs(rise - water / 3) > 1e-6:
                    failures.append(f"{where}: it meets the crack {rise:.3f} above the "
                                    f"bottom, not {water / 3:.3f}")
                if abs(toe[0] - toe[1]) > 1e-9:
                    failures.append(f"{where}: it leaves the toe off the slip surface")
    print(f"    spencer and mprice, both facings, three water depths  "
          f"{'WRONG' if failures else 'ok'}")
    return failures


def check_drawing():
    """The crack water is drawn on the crack, pushing the mass, as deep as it is."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import FancyArrow
    from xslope import plot
    failures = []
    print("  water is drawn outside the mass, pushing into it:")
    base = _load(TCRACK_WATER)
    for name, d in (("left-facing", base), ("right-facing", mirror_slope_data(base))):
        _fs, sdf = _solve_all(d)
        out = -1 if name == "right-facing" else 1
        x, bottom = ((sdf["x_l"].iat[0], sdf["y_lb"].iat[0]) if out < 0 else
                     (sdf["x_r"].iat[-1], sdf["y_rb"].iat[-1]))
        fig = Figure()
        FigureCanvasAgg(fig)
        ax = fig.add_subplot()
        plot.plot_tcrack_water_force(ax, sdf, d)
        arrows = [p for p in ax.patches if isinstance(p, FancyArrow)]
        outline = [p.get_xy() for p in ax.patches if not isinstance(p, FancyArrow)]
        if len(outline) != 1 or not arrows:
            failures.append(f"drawing, {name}: {len(outline)} triangles and "
                            f"{len(arrows)} arrows")
            continue
        want = (sorted([x, x + out * TCRACK_WATER]), [bottom, bottom + TCRACK_WATER])
        got = ([outline[0][:, 0].min(), outline[0][:, 0].max()],
               [outline[0][:, 1].min(), outline[0][:, 1].max()])
        tips = [a.get_xy()[0][0] for a in arrows]       # an arrow's outline starts at its tip
        ok = (all(abs(g - w) < 1e-6 for gs, ws in zip(got, want) for g, w in zip(gs, ws))
              and all(abs(t - x) < 1e-6 for t in tips))
        print(f"    {name:13s} {'ok' if ok else 'WRONG'}")
        if not ok:
            failures.append(
                f"drawing, {name}: the triangle covers x {got[0][0]:.2f} to {got[0][1]:.2f} "
                f"and y {got[1][0]:.2f} to {got[1][1]:.2f}, with arrows ending at x = "
                f"{tips[0]:.2f}; the crack is at x = {x:.2f} and its water covers x "
                f"{want[0][0]:.2f} to {want[0][1]:.2f} and y {want[1][0]:.2f} to "
                f"{want[1][1]:.2f}")
    return failures


def main():
    print("Tension-crack mirror-symmetry + physical-sign check:")
    failures = []
    failures += check_symmetry(0.0, "DRY")
    failures += check_symmetry(TCRACK_WATER, "WATER")
    failures += check_water_lowers_fs()
    failures += check_shallow_surface()
    failures += check_line_of_thrust()
    failures += check_drawing()
    return failures


def run():
    """Failures as a list, for run_tests.py."""
    return main()


def _cli():
    failures = main()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll tension-crack symmetry and sign checks passed.")


if __name__ == "__main__":
    _cli()
