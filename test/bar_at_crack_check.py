"""Checks for a reinforcement line that crosses a TENSION CRACK (``xslope.slice``,
``xslope.tension_cutoff``).

A crack parts the soil and leaves the bar whole. A bar held in the ground behind the
crack still pulls on the sliding mass, at the point where it leaves the mass, so its
force must not vanish as the crack deepens past it.

  1. MOMENT EQUILIBRIUM BY HAND. Slide2 problem 85's clay slope (phi = 0) with one
     tieback: the factor of safety is the clay's moment over the weight's less the
     tieback's, from the circle and the ground alone. Bishop must give it with the crack
     above the tieback and with the crack below it.
  2. ONE FORCE, ONCE. The crossing is recorded once, with the tension the bar's capacity
     envelope allows at the crack, the bar through the crack's bottom corner included.
     A bar that ends inside the sliding mass adds nothing, and one that ends just behind
     the crack is limited by its pullout.
  3. THE MIRROR IMAGE. The reflected slope gives the same factors of safety.
  4. THE CUTOFF'S CRACK. A table trimmed by the tension cutoff carries the same bar
     forces as the surface sliced again with a drawn crack of that depth.
  5. NO JUMP OVER THE BAR. On Slide2 problem 30's embankment (a geosynthetic under 2 m
     of fill) Spencer's quick trials fail with the crack at the geosynthetic. The cutoff
     must return the surface's own solution, which has no tension at its uphill end, and
     not a crack twice the height of the fill.

Run directly:  PYTHONPATH=. python3 test/bar_at_crack_check.py
Exits non-zero on any failure.
"""
import contextlib
import io
import math
import os
import sys
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "test"))
warnings.filterwarnings("ignore")

from shapely.geometry import Point, Polygon, box            # noqa: E402

from xslope import solve                                    # noqa: E402
from xslope import tension_cutoff as tc                     # noqa: E402
from xslope.fileio import load_slope_data                   # noqa: E402
from xslope.slice import generate_slices                    # noqa: E402

FAILURES = []
FILES = os.path.join(ROOT, "docs", "verification", "files", "rocscience")
CIRCLE = {"Xo": 15.446, "Yo": 31.286003125, "Depth": 10.0, "R": 21.286003125}


def check(label, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(label)


def quiet(fn, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()):
        return fn(*args, **kwargs)


def model(name, crack=0.0, **changes):
    sd = dict(quiet(load_slope_data, os.path.join(FILES, name)))
    sd.update(tcrack_depth=crack, tension_cutoff=False, **changes)
    return sd


def sliced(sd, num_slices=60, **surface):
    ok, out = quiet(generate_slices, sd, num_slices=num_slices, **surface)
    assert ok, out
    return out[0]


def fs(method, df):
    ok, res = quiet(getattr(solve, method), df.copy())
    return res["FS"] if ok else None


def by_hand(sd, circle, x_crack):
    """c R (arc) / (moment of the weight - moment of the bar), about the circle's
    center: phi = 0, one soil, one active bar pulling along its own line."""
    xo, yo, r = circle["Xo"], circle["Yo"], circle["R"]
    ground = list(sd["ground_surface"].coords)
    low = min(y for _, y in ground) - 5 * r
    soil = Polygon(ground + [(ground[-1][0], low), (ground[0][0], low)])
    disk = Point(xo, yo).buffer(r, quad_segs=4000)
    mass = disk.intersection(soil).intersection(box(-1e4, low, x_crack, yo + r))
    parts = getattr(mass, "geoms", [mass])
    mass = max(parts, key=lambda g: g.area)
    m = sd["materials"][0]
    driving = m["gamma"] * mass.area * (mass.centroid.x - xo)
    bar = sd["reinforcement_lines"][0]
    driving -= bar["t_max"] * (yo - bar["y1"])             # the tieback is level
    toe = min(x for x, y in mass.exterior.coords
              if abs(math.hypot(x - xo, y - yo) - r) < 1e-4 * r)
    a0 = math.asin((toe - xo) / r)
    a1 = math.asin((x_crack - xo) / r)
    return m["c"] * r * r * (a1 - a0) / driving


def check_by_hand():
    print("\n1. moment equilibrium by hand: the clay slope with one tieback")
    for depth in (8.0, 10.0, 11.0, 12.0):
        sd = model("vp085a.xlsx", depth)
        df = sliced(sd, circle=CIRCLE)
        hand = by_hand(sd, CIRCLE, float(df["x_r"].iat[-1]))
        got = fs("bishop", df)
        check(f"crack {depth:g} ft: Bishop gives the hand value",
              got is not None and abs(got / hand - 1) < 0.005, f"{got:.4f} / {hand:.4f}")
    bare = fs("bishop", sliced(model("vp085a.xlsx", 11.0, reinforcement_lines=[]),
                               circle=CIRCLE))
    held = fs("bishop", sliced(model("vp085a.xlsx", 11.0), circle=CIRCLE))
    check("with the crack below it the tieback still holds the slope", held > 1.5 * bare,
          f"{held:.3f} against {bare:.3f} without the tieback")


def check_one_force():
    print("\n2. the bar's force at the crack, once")
    sd = model("vp085a.xlsx", 11.0)
    df = sliced(sd, circle=CIRCLE)
    rec = df.attrs["reinf_crossings"]
    x = float(df["x_r"].iat[-1])
    bar = sd["reinforcement_lines"][0]
    check("one crossing, on the slice against the crack, at the crack",
          len(rec) == 1 and rec[0].get("at_crack") and rec[0]["slice"] == len(df)
          and abs(rec[0]["x"] - x) < 1e-6 and abs(rec[0]["y"] - bar["y1"]) < 1e-9, str(rec))
    check("  its tension is the bar's full capacity, on that slice alone",
          abs(rec[0]["T"] - bar["t_max"]) < 1e-6
          and abs(df["p_active"].sum() + df["p_passive"].sum() - bar["t_max"]) < 1e-6)

    def with_bar(**changes):
        lines = [dict(bar, **changes)]
        t = sliced(model("vp085a.xlsx", 11.0, reinforcement_lines=lines), circle=CIRCLE)
        return t.attrs["reinf_crossings"], t["p_active"].sum() + t["p_passive"].sum()

    rec, total = with_bar(x2=x - 0.5)
    check("a bar that ends inside the sliding mass adds nothing", not rec and total == 0)
    rec, total = with_bar(x2=x + 1.0, lp2=10.0, tend2=0.0)
    check("a bar that ends 1 ft behind the crack is limited by its pullout",
          len(rec) == 1 and abs(total - bar["t_max"] / 10.0) < 1e-3 * bar["t_max"],
          f"{total:.1f} of {bar['t_max']:.0f}")
    y_corner = float(df["y_rb"].iat[-1])
    rec, total = with_bar(y1=y_corner, y2=y_corner)
    check("a bar through the crack's bottom corner is counted once",
          len(rec) == 1 and abs(total - bar["t_max"]) < 1e-6, f"{len(rec)}, {total:.0f}")


def mirrored(sd):
    from tension_crack_symmetry_check import mirror_slope_data
    from shapely.geometry import LineString
    out = mirror_slope_data(sd)
    # Reversed, not sorted by x: the wall's face is vertical.
    out["ground_surface"] = LineString([(-x, y) for x, y in
                                        reversed(list(sd["ground_surface"].coords))])
    out["reinforcement_lines"] = [dict(b, x1=-b["x1"], x2=-b["x2"])
                                  for b in sd["reinforcement_lines"]]
    out["dloads"] = [[dict(p, X=-p["X"]) for p in reversed(line)]
                     for line in (sd.get("dloads") or [])]
    return out


def check_mirror():
    print("\n3. the mirror image")
    sd = model("vp060.xlsx", 7.0)
    surface = sd["non_circ"]
    back = [dict(p, X=-p["X"]) for p in reversed(surface)]
    a = sliced(sd, non_circ=surface)
    b = sliced(mirrored(sd), non_circ=back)
    crossed = [sum(bool(r.get("at_crack")) for r in t.attrs["reinf_crossings"]) for t in (a, b)]
    check("the nailed wall's top nail crosses the crack in both", crossed == [1, 1], str(crossed))
    for m in ("spencer", "janbu", "corps", "lowe"):
        f, g = fs(m, a), fs(m, b)
        check(f"{m} gives the same factor of safety",
              f is not None and g is not None and abs(f - g) < 1e-3, f"{f} / {g}")


def check_trimmed():
    print("\n4. the cutoff's trimmed table against the surface sliced again")
    sd = model("vp085a.xlsx", 0.0)
    sd["tension_cutoff"] = True
    sd["materials"] = [dict(m, t_cut=0.0) for m in sd["materials"]]
    df = sliced(sd, circle=CIRCLE)
    n = len(df)
    y = sd["reinforcement_lines"][0]["y1"]
    k = next(k for k in range(1, n - 3) if df["y_rb"].iat[n - 1 - k] < y - 0.2)
    sub = df.iloc[:n - k].copy().reset_index(drop=True)
    sub.attrs = dict(df.attrs)
    tc._bars_across(sub, k, False, df.attrs["reslice"])
    depth = float(sub["y_rt"].iat[-1] - sub["y_rb"].iat[-1])
    again = sliced(dict(sd, tcrack_depth=depth), circle=CIRCLE)
    cols = [f"{p}_{q}" for p in ("pa", "pp") for q in ("cx", "cy", "mx", "my")]
    cols += ["p_active", "p_passive"]
    pairs = [(float(sub[c].iat[-1]), float(again[c].iat[-1])) for c in cols]
    check(f"the same bar force on the slice against a {depth:.2f} ft crack",
          all(abs(p - q) <= 1e-6 * max(abs(p), abs(q), 1.0) for p, q in pairs)
          and pairs[-2][0] + pairs[-1][0] > 0, str([round(p) for p, _ in pairs if p]))
    check("  and the same record of it",
          [(r["line"], r["slice"], bool(r.get("at_crack")))
           for r in sub.attrs["reinf_crossings"]] == [(0, len(sub), True)])


def check_no_jump():
    print("\n5. the cutoff does not jump over a bar")
    sd = model("vp030a.xlsx", 1.0)
    circle = sd["circles"][0]
    # Morgenstern-Price: Spencer has no valid solution on this embankment.
    plain = fs("mprice", sliced(sd, 40, circle=circle))
    sd["tension_cutoff"] = True
    sd["materials"] = [dict(m, t_cut=0.0) for m in sd["materials"]]
    df = sliced(sd, 40, circle=circle)
    ok, res = quiet(solve.mprice, df)
    n_end = float(df["n_eff"].iat[0 if df.attrs["slicer_right_facing"] else -1])
    check("the embankment keeps its own solution, with no tension at the uphill end",
          ok and abs(res["FS"] - plain) < 1e-3 and n_end >= 0
          and not res["tension_cutoff"]["slices_removed"],
          f"{res['FS'] if ok else res} / {plain:.4f}")


def run():
    """Failures as a list, for run_tests.py."""
    FAILURES.clear()
    check_by_hand()
    check_one_force()
    check_mirror()
    check_trimmed()
    check_no_jump()
    return list(FAILURES)


def main():
    failures = run()
    print("\n" + "=" * 72)
    if failures:
        print(f"{len(failures)} bar-at-crack check(s) FAILED:")
        for f in failures:
            print(f"  - {f}")
        sys.exit(1)
    print("All bar-at-crack checks passed.")


if __name__ == "__main__":
    main()
