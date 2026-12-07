"""The ground surface built from material polygons is the top of the model (Norm 850a).

``fileio.build_ground_surface_from_polygons`` traces the upper boundary of the union
of the material zones from its top-left corner to its top-right corner. It used to
split the outline at those corners and keep whichever stretch had the higher
average vertex elevation. On a section whose base rises steeply across the model and
carries many vertices, while the ground line carries few (Ng and Shi's cut slope, as
RS2 and Slide2 model it), that average picked the base, and no circle could be cut.

  1. A base that rises across the section with many vertices, under a ground line
     with few: the ground is the top. (Fails on the average rule.)
  2. An ordinary embankment, drawn clockwise and counter-clockwise, with vertical
     sides: the ground runs from the top-left to the top-right corner, unchanged.
  3. Two disjoint zones: the larger one's top, as before.
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

from shapely.geometry import Polygon  # noqa: E402

from xslope.fileio import build_ground_surface_from_polygons  # noqa: E402

TOL = 1e-9


def _same(coords, expected):
    return (len(coords) == len(expected)
            and all(abs(a[0] - b[0]) < TOL and abs(a[1] - b[1]) < TOL
                    for a, b in zip(coords, expected)))


def run():
    failures = []

    def check(name, ok, detail=""):
        if not ok:
            failures.append(f"{name}: {detail}")

    # 1. Rising base, many vertices; sparse ground. The ground is three points, flat
    #    across the left half and rising to the right; the base rises from -10 at
    #    the left to 44 under the right end, 30 of its vertices close under the
    #    high part of the ground.
    ground = [(0.0, 0.0), (50.0, 0.0), (100.0, 50.0)]
    base = ([(100.0, 45.0)]
            + [(99.0 - 0.31 * k, 99.0 - 0.31 * k - 55.0) for k in range(30)]
            + [(60.0, 3.0), (50.0, -1.0), (0.0, -10.0)])
    poly = Polygon(ground + base)
    check("1 fixture is a valid polygon", poly.is_valid, poly)
    gs, _dom = build_ground_surface_from_polygons([{'polygon': poly, 'mat_id': 1}])
    got = list(gs.coords)
    check("1 rising base: the ground is the top", _same(got, ground),
          f"got {got[:3]} ... {got[-3:]} ({len(got)} points), want {ground}")
    # The average rule's choice, for the record: the base arc's mean is higher.
    base_arc = [(100.0, 50.0)] + base + [(0.0, 0.0)]
    check("1 fixture defeats the average rule",
          sum(p[1] for p in base_arc) / len(base_arc) > sum(p[1] for p in ground) / len(ground),
          "the fixture no longer exercises the old failure")

    # 2. An ordinary embankment with vertical sides, in both drawing directions.
    emb_ground = [(0.0, 10.0), (20.0, 10.0), (40.0, 20.0), (60.0, 20.0)]
    emb = emb_ground + [(60.0, 0.0), (0.0, 0.0)]
    for name, ring in (("clockwise", emb), ("counter-clockwise", emb[::-1])):
        gs, _dom = build_ground_surface_from_polygons([{'polygon': Polygon(ring)}])
        got = list(gs.coords)
        check(f"2 embankment ({name})", _same(got, emb_ground),
              f"got {got}, want {emb_ground}")

    # Two zones sharing the layer boundary: the union's top, not the boundary.
    upper = Polygon([(0.0, 5.0), (60.0, 5.0), (60.0, 20.0), (40.0, 20.0),
                     (20.0, 10.0), (0.0, 10.0)])
    lower = Polygon([(0.0, 0.0), (60.0, 0.0), (60.0, 5.0), (0.0, 5.0)])
    gs, _dom = build_ground_surface_from_polygons([{'polygon': upper}, {'polygon': lower}])
    got = list(gs.coords)
    check("2 two layers", _same(got, emb_ground), f"got {got}, want {emb_ground}")

    # 3. Disjoint zones: the larger one's top.
    big = Polygon([(0.0, 0.0), (50.0, 0.0), (50.0, 10.0), (0.0, 10.0)])
    small = Polygon([(100.0, 0.0), (110.0, 0.0), (110.0, 30.0), (100.0, 30.0)])
    gs, _dom = build_ground_surface_from_polygons([{'polygon': big}, {'polygon': small}])
    got = list(gs.coords)
    check("3 disjoint zones", _same(got, [(0.0, 10.0), (50.0, 10.0)]), f"got {got}")

    return failures


if __name__ == "__main__":
    fails = run()
    for f in fails:
        print("FAIL", f)
    print("ground surface:", "all ok" if not fails else f"{len(fails)} failure(s)")
    sys.exit(1 if fails else 0)
