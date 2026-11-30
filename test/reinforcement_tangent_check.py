"""A tangent reinforcement force acts along the slip surface where its line crosses it.

A flexible line (Dir = Tangent) turns to lie along the slip surface, so its force
acts at the crossing, in the surface's direction there. It used to take the angle
of the slice base it crossed and act at the base's center. A base on a circle is a
straight chord, so the force turned through a whole slice's angle each time its
crossing moved into the next slice, and the factor of safety jumped: about 0.002 in
Spencer on the reinforced-slope tutorial as its layers were moved up 0.02 ft at a
time (600a).

Checked on a c-phi slope with four horizontal layers, active and passive, on a
circle and on a composite surface:
  1. each crossing's force direction is the circle's tangent where the line meets
     the circle, worked out here from the circle and the line alone;
  2. on the circle, the forces' moment about the center is sum(T) * R exactly, as
     for any force tangent to a circle;
  3. the forces arrive in the component sums only: the scalar p and p_pt columns
     (a force along the base at its center) stay zero, so nothing counts twice;
  4. the model and its mirror image give the same factor of safety in every method.

Run directly:  PYTHONPATH=. python3 test/reinforcement_tangent_check.py
"""

import copy
import os
import sys
from math import atan2, degrees, sqrt

_HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.dirname(_HERE) not in sys.path:
    sys.path.insert(0, os.path.dirname(_HERE))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import circle_arc_check as arc  # noqa: E402  (the slope, circles and mirror helpers)

LAYERS = (3.0, 8.0, 13.0, 17.5)
METHODS = ("oms", "bishop", "janbu", "spencer", "lowe", "mprice")


def _with_layers(sd, mirror, appl):
    """Horizontal geosynthetic layers from the face back 25 ft, at full force
    across the circle (bond lengths of 3 ft at each end)."""
    sgn = -1.0 if mirror else 1.0
    lines = []
    for y in LAYERS:
        xa, xb = sgn * (y / 2.0), sgn * (y / 2.0 + 25.0)
        lines.append({"x1": xa, "y1": y, "x2": xb, "y2": y, "t_max": 400.0,
                      "t_res": 0.0, "lp1": 3.0, "lp2": 3.0, "E": 0, "area": 0,
                      "spacing": 1.0, "label": f"L{y:g}", "type": "geosynthetic",
                      "dir": "tangent", "appl": appl, "tend1": 0.0, "tend2": 0.0})
    sd = copy.deepcopy(sd)
    sd["reinforcement_lines"] = lines
    return sd


def _fs(df):
    from xslope import solve
    out = {}
    for m in METHODS:
        fn = (lambda d: solve.mprice(d, f_type="half_sine")) if m == "mprice" else getattr(solve, m)
        ok, res = arc._quiet(fn, df.copy())
        out[m] = res["FS"] if ok else None
    return out


def check_direction_and_moment():
    fails = []
    model = arc.EXIT85
    circle = arc._circle(model)
    Xo, Yo, R = circle["Xo"], circle["Yo"], circle["R"]
    for appl, pre in (("active", "pa"), ("passive", "pp")):
        df = arc._slices(_with_layers(arc._slope(model, arc.CPHI), False, appl), circle, 40)
        crossings = [c for c in df.attrs.get("reinf_crossings", []) if c["T"] > 0]
        if len(crossings) != len(LAYERS):
            fails.append(f"{appl}: {len(crossings)} loaded crossings; expected {len(LAYERS)}")
            continue
        for c in crossings:
            y = LAYERS[c["line"]]
            x = Xo + sqrt(R * R - (y - Yo) ** 2)          # the line meets the circle
            want = degrees(atan2(x - Xo, Yo - y))          # the circle's tangent there
            got = c.get("psi")
            if got is None or abs(got - want) > 1e-6:
                fails.append(f"{appl}, layer at y = {y:g}: force at {got} deg; the circle's "
                             f"tangent where the layer crosses it is {want:.6f} deg")
        cx, cy = df[f"{pre}_cx"].sum(), df[f"{pre}_cy"].sum()
        moment = Yo * cx - df[f"{pre}_my"].sum() + df[f"{pre}_mx"].sum() - Xo * cy
        want_m = sum(c["T"] for c in crossings) * R
        if abs(moment - want_m) > 1e-6 * want_m:
            fails.append(f"{appl}: the forces' moment about the center is {moment:.6f}; "
                         f"forces tangent to the circle give sum(T) R = {want_m:.6f}")
        for col in ("p", "p_pt"):
            if col in df.columns and abs(df[col]).sum() > 0:
                fails.append(f"{appl}: column {col} carries {df[col].sum():.6g}; the "
                             f"force is in the component sums and would count twice")
    return fails


def check_mirror():
    fails = []
    for appl in ("active", "passive"):
        for label, model, composite in (("circle", arc.EXIT85, False),
                                        ("composite surface", arc.COMPOSITE, True)):
            left = arc._slices(_with_layers(arc._slope(model, arc.CPHI), False, appl),
                               arc._circle(model), 40, composite=composite)
            right = arc._slices(_with_layers(arc._slope(model, arc.CPHI, mirror=True),
                                             True, appl),
                                arc._circle(model, mirror=True), 40, composite=composite)
            fl, fr = _fs(left), _fs(right)
            for m in METHODS:
                if fl[m] is None and fr[m] is None:
                    continue
                if fl[m] is None or fr[m] is None or abs(fl[m] - fr[m]) > 1e-6 * fl[m]:
                    fails.append(f"{appl}, {label}, {m}: left-facing {fl[m]}, "
                                 f"mirrored {fr[m]}")
    return fails


CHECKS = [
    ("direction and moment on a circle", check_direction_and_moment),
    ("a model and its mirror image", check_mirror),
]


def run():
    """Every check; returns a list of failure strings (empty = pass)."""
    failures = []
    for name, fn in CHECKS:
        fs = fn()
        print(f"  {name:40s} {'ok' if not fs else f'FAIL ({len(fs)})'}")
        failures += fs
    return failures


def main():
    print("tangent reinforcement:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll tangent reinforcement checks passed.")


if __name__ == "__main__":
    main()
