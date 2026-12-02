"""A specified head given as one point holds the one mesh node there.

A head block of one row on the seep bc sheet is a head held at a single point. The
mesher puts a node there, as a vertex where the point lies on a zone edge or as a
point embedded in the zone where it lies inside one, and the seepage solver holds
that node alone. Two endpoints a hair apart would force a boundary segment that
short into the mesh, with a sliver element beside it.

The model is the book's earth dam (docs/inputs/seep/xslope_earth_dam1.xlsx, feet)
with a drain added downstream: head 0 at (80, 0) on the base, or head 5 at (80, 5)
inside the shell, where the drain holds the pressure at zero.

  A. THE SHEET KEEPS IT AND PREFLIGHT TAKES IT. Written through the real writer and
     read back through the loader, the one-row block comes back as one point, and a
     seepage run's preflight raises no error.
  B. ONE NODE, NO SLIVER. On tri3, tri6, quad4 and quad8 meshes (size 2 ft), exactly
     one node is held by the drain's head, the node at the point, and no element
     edge is shorter than 0.25 ft; the dam's own meshes have none shorter than 0.72.
     The same holds for the base drain typed as two points 0.0001 ft apart. They lie
     closer together than the distance at which the solver binds a node (0.011 ft on
     this dam), so they are one point, and the mesh is not forced to carry a
     0.0001 ft edge.
  C. THE SAME FIELD AS A VERTEX THERE.
       - On the base: the same model with (80, 0) typed as a vertex of the shell and
         that node held by hand meshes to the same nodes and gives the same flow and
         the same heads, to 1e-9.
       - Inside the shell: the shell cut into two polygons of the same material along
         x = 80, with a vertex at (80, 5) held by hand, is a different mesh of the
         same problem. It gives the same flow within 0.5% and the same heads within
         0.05 ft at five points (measured: 0.03% and 0.015 ft).
     Holding nothing at the point, the flow is 21% lower with the drain on the base
     and 4% lower with it inside, where the heads are up to 0.89 ft higher, so both
     comparisons fail when the point holds nothing.
"""
import contextlib

import io
import os
import sys
import tempfile

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

DAM = os.path.join(_REPO, "docs", "inputs", "seep", "xslope_earth_dam1.xlsx")
TEMPLATE = os.path.join(_REPO, "docs", "inputs", "input_template.xlsx")
SIZE = 2.0
BASE = ((80.0, 0.0), 0.0)          # a drain on the base: head 0
INSIDE = ((80.0, 5.0), 5.0)        # a drain inside the shell: pressure zero
SAMPLES = [(30.0, 5.0), (55.0, 10.0), (70.0, 4.0), (90.0, 3.0), (100.0, 1.0)]


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return fn(*a, **k)


def _dam(point=None):
    """The earth dam, with a one-point head at ``point`` = ((x, y), head)."""
    from xslope.fileio import load_slope_data
    sd = _quiet(load_slope_data, DAM)
    if point is not None:
        (xy, head) = point
        sd["seepage_bc"]["specified_heads"].append(
            {"head": head, "coords": [xy], "kind": "head"})
    return sd


def _round_trip(sd):
    from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
    fd, tmp = tempfile.mkstemp(suffix=".xlsx")
    os.close(fd)
    try:
        _quiet(save_slope_data_to_xlsx, sd, tmp, template=TEMPLATE)
        return _quiet(load_slope_data, tmp)
    finally:
        os.unlink(tmp)


def _mesh(polygons, element_type="tri3"):
    from xslope.mesh import build_mesh_from_polygons
    return _quiet(build_mesh_from_polygons, polygons, SIZE, element_type)


def _shortest_edge(mesh):
    nodes, out = np.asarray(mesh["nodes"]), np.inf
    for elem, et in zip(mesh["elements"], mesh["element_types"]):
        n = 3 if et in (3, 6) else 4
        c = nodes[elem[:n]]
        out = min(out, float(np.min(np.linalg.norm(c - np.roll(c, -1, axis=0), axis=1))))
    return out


def _solve(mesh, sd, hold=None, check_inputs=True):
    """Heads and flow; ``hold`` = ((x, y), head) holds the node at (x, y) by hand."""
    from xslope.seep import build_seep_data, run_seepage_analysis
    seep = _quiet(build_seep_data, mesh, sd, check_inputs=check_inputs)
    if hold is not None:
        (xy, head) = hold
        nodes = np.asarray(seep["nodes"])
        k = int(np.argmin(np.hypot(nodes[:, 0] - xy[0], nodes[:, 1] - xy[1])))
        if np.hypot(*(nodes[k] - xy)) > 1e-9:
            raise AssertionError(f"the comparison mesh has no node at {xy}")
        seep["bc_type"][k] = 1
        seep["bc_values"][k] = head
    sol = _quiet(run_seepage_analysis, seep, tol=1e-6, max_iter=1000)
    return seep, sol


def _head_at(seep, sol, x, y):
    """Head at (x, y), interpolated in the element that holds it."""
    from xslope.mesh import interpolate_at_point
    value, found = interpolate_at_point(
        np.asarray(seep["nodes"]), np.asarray(seep["elements"]),
        np.asarray(seep["element_types"]), np.asarray(sol["head"]), (x, y),
        return_found=True, signed=True)
    if not found:
        raise AssertionError(f"({x}, {y}) is in no element")
    return float(value)


def check_sheet_and_preflight():
    """A. The block round-trips as one point, and preflight passes it."""
    from xslope.preflight import preflight
    fails = []
    for point in (BASE, INSIDE):
        sd = _round_trip(_dam(point))
        got = [h["coords"] for h in sd["seepage_bc"]["specified_heads"]
               if h["head"] == point[1] and len(h["coords"]) == 1]
        if got != [[point[0]]]:
            fails.append(f"A: a one-row head block at {point[0]} read back as "
                         f"{[h['coords'] for h in sd['seepage_bc']['specified_heads']]}")
        errors = [f"{f.rule_id}: {f.message[:90]}" for f in preflight(sd, "seep", {}).errors]
        if errors:
            fails.append(f"A: preflight refused a head at the one point {point[0]}: "
                         f"{errors}")
    return fails


def check_one_node():
    """B. One node held, on every element family, and no sliver."""
    from xslope.mesh import get_material_polygons
    from xslope.seep import build_seep_data
    fails = []
    twice = ((80.0, 0.0), (80.0001, 0.0))          # the base drain typed twice
    for (xy, head), coords in ((BASE, None), (INSIDE, None), (BASE, twice)):
        sd = _dam((xy, head))
        if coords is not None:
            sd["seepage_bc"]["specified_heads"][-1]["coords"] = list(coords)
        for et in ("tri3", "tri6", "quad4", "quad8"):
            mesh = _mesh(get_material_polygons(sd), et)
            seep = _quiet(build_seep_data, mesh, sd, check_inputs=False)
            nodes = np.asarray(mesh["nodes"])
            near = np.hypot(nodes[:, 0] - xy[0], nodes[:, 1] - xy[1]) < 10 * SIZE
            held = np.flatnonzero(near & (seep["bc_type"] == 1)
                                  & np.isclose(seep["bc_values"], head))
            if len(held) != 1 or np.hypot(*(nodes[held[0]] - xy)) > 1e-9:
                fails.append(f"B: {et}, head {head:g} at {coords or xy}: held "
                             f"{[tuple(nodes[k]) for k in held]}, expected the one "
                             f"node at {xy}")
            edge = _shortest_edge(mesh)
            if edge < 0.25:
                fails.append(f"B: {et}, head at {coords or xy}: an element edge of "
                             f"{edge:.3g} ft")
    return fails


def check_same_field():
    """C. The same field as the model whose geometry has a vertex at the point."""
    from xslope.mesh import get_material_polygons
    fails = []
    plain = _dam()

    # On the base: (80, 0) as a vertex of the shell, typed into its outline.
    (xy, head) = BASE
    sd = _dam(BASE)
    mesh = _mesh(get_material_polygons(sd))
    seep, sol = _solve(mesh, sd)
    polys = get_material_polygons(plain)
    for p in polys:
        ring = [tuple(c) for c in p["coords"]]
        for i in range(len(ring) - 1):
            (x1, y1), (x2, y2) = ring[i], ring[i + 1]
            if y1 == y2 == 0.0 and min(x1, x2) < xy[0] < max(x1, x2):
                p["coords"] = ring[:i + 1] + [xy] + ring[i + 1:]
                break
    mesh_v = _mesh(polys)
    seep_v, sol_v = _solve(mesh_v, plain, hold=BASE)
    if len(mesh_v["nodes"]) != len(mesh["nodes"]) or \
            not np.allclose(mesh_v["nodes"], mesh["nodes"], rtol=0, atol=1e-9):
        fails.append("C: the base drain and the typed vertex meshed differently")
    else:
        dh = float(np.max(np.abs(np.asarray(sol["head"]) - np.asarray(sol_v["head"]))))
        dq = abs(sol["flowrate"] - sol_v["flowrate"]) / abs(sol_v["flowrate"])
        if dh > 1e-9 or dq > 1e-9:
            fails.append(f"C: the drain on the base differs from the typed vertex held "
                         f"by hand: heads by {dh:.3g} ft, flow by {dq:.3g}")

    # Inside the shell: the shell cut along x = 80, with a vertex at (80, 5).
    (xy, head) = INSIDE
    sd = _dam(INSIDE)
    mesh = _mesh(get_material_polygons(sd))
    seep, sol = _solve(mesh, sd)
    from shapely.geometry import LineString, Polygon
    from shapely.ops import split
    cut = []
    for p in get_material_polygons(plain):
        poly = Polygon(p["coords"])
        if not poly.contains(LineString([(80.0, 0.0), xy])):
            cut.append(p)
            continue
        for piece in split(poly, LineString([(80.0, -1.0), (80.0, 100.0)])).geoms:
            ring = [tuple(c) for c in piece.exterior.coords]
            for i in range(len(ring) - 1):
                (x1, y1), (x2, y2) = ring[i], ring[i + 1]
                if x1 == x2 == 80.0 and min(y1, y2) < xy[1] < max(y1, y2):
                    ring = ring[:i + 1] + [xy] + ring[i + 1:]
                    break
            cut.append(dict(p, coords=ring))
    seep_c, sol_c = _solve(_mesh(cut), plain, hold=INSIDE)
    dq = abs(sol["flowrate"] - sol_c["flowrate"]) / abs(sol_c["flowrate"])
    dh = max(abs(_head_at(seep, sol, x, y) - _head_at(seep_c, sol_c, x, y))
             for x, y in SAMPLES)
    if dq > 0.005 or dh > 0.05:
        fails.append(f"C: the drain inside the shell differs from the cut shell held "
                     f"by hand at (80, 5): flow by {100 * dq:.2f}%, heads by up to "
                     f"{dh:.3g} ft")
    return fails


CHECKS = [
    ("A. sheet and preflight", check_sheet_and_preflight),
    ("B. one node, no sliver", check_one_node),
    ("C. the same field as a vertex there", check_same_field),
]


def run():
    """Every check; a list of failure strings (empty = pass)."""
    failures = []
    for name, fn in CHECKS:
        try:
            fs = fn()
        except Exception as exc:                      # a crash is a failure
            fs = [f"{name}: {type(exc).__name__}: {exc}"]
        failures.extend(fs)
        print(f"  {'ok  ' if not fs else 'FAIL'} {name}")
    return failures


if __name__ == "__main__":
    import warnings
    warnings.simplefilter("ignore")
    fails = run()
    for f in fails:
        print("   -", f)
    sys.exit(1 if fails else 0)
