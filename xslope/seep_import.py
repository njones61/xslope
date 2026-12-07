# Copyright 2025 Norman L. Jones
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Setting up an XSLOPE seepage model from another program's groundwater analysis.

Some models get their pore pressure from a finite element groundwater analysis
that the other program solves itself, and their files hold the analysis's inputs
but not its answer: boundary conditions on that program's own mesh nodes and
edges, a conductivity and an unsaturated curve per material, storage, and the
time functions of a transient run. An importer that meets such a file builds
XSLOPE's own seepage model from those inputs. The materials take ``u = 'seep'``,
and the stability analysis reads the field XSLOPE solves.

The pieces here are the ones every importer needs, whatever the file format:

  - :func:`boundary_line` and :func:`station` place the other program's nodes on
    the imported model's boundary.
  - :func:`point_runs` turns conditions held at nodes into polylines along that
    boundary, or along an internal zone edge, one per run of neighboring nodes that
    share a condition, and :func:`edge_runs` does the same for conditions on mesh
    edges. XSLOPE's ``seep bc`` sheet states a boundary condition as a polyline
    with one value, and its lines bind mesh nodes on internal zone edges too.
  - :func:`join_boundaries` joins heads or fluxes of one value that meet end to
    end, so a condition a vendor states line by line takes one table.
  - :func:`exit_faces_from_runs` joins the seepage-face runs into as few exit
    faces as can be drawn without changing a condition; each is its own table on
    the sheet.
  - :func:`fit_kr_table` fits one of XSLOPE's unsaturated laws to a tabulated
    conductivity function, by least squares in log10 kr over a suction range.
  - :func:`series_table` lays several time series onto the shared time axis of
    the ``tseep`` sheet.
  - :func:`derived_water_notes` says what water load the engine will derive from
    the imported head boundaries (:data:`FE_WATER_LOADS`), at the stability time.

Nothing here writes a file, reads a vendor format, or solves anything. A boundary
condition whose value changes along its length (a pressure head held on a sloping
line, whose total head rises with elevation) is not something one polyline with
one value can state; callers split such a line or report it.
"""

import math

import numpy as np
from shapely.geometry import LineString, MultiLineString, Point
from shapely.ops import linemerge, substring

#: How close a node must lie to the boundary to be on it, as a fraction of the
#: model's larger dimension. It is the fraction XSLOPE's seepage solver binds a mesh
#: node to a boundary polyline with (``xslope.seep.BC_NODE_TOL_FRAC``).
ON_BOUNDARY_FRAC = 1e-4

#: The stand-in for Rocscience's built-in "Simple" unsaturated conductivity curve,
#: which RS2 and Slide2 build from a soil type and store no parameters for, on the
#: soil types with no fitted curve (Sand, Clay and Loam; General and Silt take the
#: van Genuchten curves in ``xslope.rs2._SIMPLE_VG``). Rocscience's help describes
#: its General soil type only as falling "by an order of magnitude within the initial
#: range of matric suction values" and constant beyond, and gives no numbers for any
#: soil type. XSLOPE's linear front with kr0 = 0.1 has that shape; the band it falls
#: over, h0, is not documented anywhere, and this value is a stand-in, named in each
#: import's note. The band is one meter, converted to feet in an Imperial model.
SIMPLE_KR0 = 0.1
SIMPLE_H0_M = -1.0

#: The main sheet's Water loads mode an import writes when it sets up a seepage model
#: with head boundaries: the engine derives the ponded water from those boundaries
#: and their time series, at the instant the stability analysis reads, so the water
#: on the slope follows the stability time the way the pore pressure inside it does.
#: The program's own ponded-water loads on those boundaries are not carried, since a
#: carried load stands where it was when the file was saved.
FE_WATER_LOADS = "auto"


def boundary_line(domain_polygon):
    """The model's outer boundary as one closed line, the reference every node is
    placed on. Its length and the arc-length position along it (:func:`station`)
    order the boundary nodes."""
    return LineString(list(domain_polygon.exterior.coords))


def boundary_tolerance(domain_polygon):
    """How far from the boundary a node may lie and still be on it."""
    x0, y0, x1, y1 = domain_polygon.bounds
    return ON_BOUNDARY_FRAC * max(x1 - x0, y1 - y0, 1e-12)


def station(ring, x, y):
    """Arc-length position of the point (x, y) along ``ring``."""
    return float(ring.project(Point(x, y)))


def _closed(line):
    c = line.coords
    return len(c) > 2 and tuple(c[0]) == tuple(c[-1])


def _along(line, s0, s1):
    """The part of ``line`` from station s0 to station s1 as a coordinate list. On a
    closed line (the outer boundary) the walk goes forward and wraps through the
    start when s1 < s0; on an open one (an internal zone edge) it runs from s0 to s1
    in whichever direction that is."""
    length = line.length
    if s1 >= s0:
        return [tuple(c) for c in substring(line, s0, s1).coords]
    if not _closed(line):
        return [tuple(c) for c in substring(line, s1, s0).coords][::-1]
    first = [tuple(c) for c in substring(line, s0, length).coords]
    second = [tuple(c) for c in substring(line, 0.0, s1).coords]
    return first + second[1:]


def point_runs(line, points):
    """Polylines for conditions held at nodes on a line: the model's outer boundary
    (closed) or an internal zone edge (open).

    ``points`` is ``[(x, y, label), ...]`` for EVERY node of the other program's
    mesh that lies on the line, ``label`` None where the node carries no condition.
    Labels need only compare equal to each other. Nodes are ordered along ``line``;
    each run of neighbors with the same label becomes one polyline that follows the
    line from its first node to its last, through any corner between them.

    A node alone in its run becomes a ONE-POINT polyline at that node: XSLOPE holds a
    head given at one point at the single mesh node it places there, which is what
    the other program does with its one node.

    Returns ``[{"label", "coords", "count", "s0", "s1", "nodes"}, ...]`` for the
    labeled runs, in order along the line; ``nodes`` lists ``(station, x, y)`` of
    the run's own nodes, which a caller needs to split a run whose value varies
    along it (a pressure head on a sloping line).
    """
    if not points:
        return []
    closed = _closed(line)
    length = line.length
    pts = sorted(((station(line, x, y), float(x), float(y), lab)
                  for x, y, lab in points), key=lambda t: t[0])
    n = len(pts)
    labels = [p[3] for p in pts]
    if closed:
        start = next((i for i in range(n) if labels[i] != labels[i - 1]), None)
        if start is None:                   # one condition all the way round
            if labels[0] is None:
                return []
            return [{"label": labels[0], "coords": [tuple(c) for c in line.coords],
                     "count": n, "s0": 0.0, "s1": length,
                     "nodes": [(p[0], p[1], p[2]) for p in pts]}]
        order = list(range(start, n)) + list(range(0, start))
    else:
        order = list(range(n))
    runs = []
    for k, i in enumerate(order):
        s, x, y, lab = pts[i]
        if runs and runs[-1]["label"] == lab:
            runs[-1]["s1"] = s
            runs[-1]["count"] += 1
            runs[-1]["nodes"].append((s, x, y))
            runs[-1]["last"] = k
        else:
            runs.append({"label": lab, "s0": s, "s1": s, "count": 1,
                         "nodes": [(s, x, y)], "first": k, "last": k})
    out = []
    for r in runs:
        if r["label"] is None:
            continue
        if r["count"] == 1:
            r["coords"] = [(r["nodes"][0][1], r["nodes"][0][2])]
        else:
            r["coords"] = _along(line, r["s0"], r["s1"])
        r.pop("first", None)
        r.pop("last", None)
        out.append(r)
    out.sort(key=lambda r: r["s0"])
    return out


def edge_runs(ring, edges):
    """Polylines for conditions on boundary mesh edges.

    ``edges`` is ``[((x1, y1), (x2, y2), label), ...]``, each edge a straight piece
    of the boundary between two of its nodes. Edges with the same label that meet
    end to end merge into one polyline. Returns ``[{"label", "coords", "count",
    "s0", "s1"}, ...]``, with ``s0`` and ``s1`` the stations of each polyline's
    ends in ring order.
    """
    by_label = {}
    for a, b, lab in edges:
        by_label.setdefault(lab, []).append((tuple(a), tuple(b)))
    out = []
    length = ring.length
    for lab, segs in by_label.items():
        merged = linemerge(MultiLineString([list(s) for s in segs]))
        lines = list(merged.geoms) if hasattr(merged, "geoms") else [merged]
        for line in lines:
            coords = [tuple(c) for c in line.coords]
            # Orient each polyline forward along the ring: its first step must move
            # ahead by less than half the ring (a run through the ring's start has
            # its far end at a smaller station).
            step = (station(ring, *coords[1]) - station(ring, *coords[0])) % length
            if step > 0.5 * length:
                coords.reverse()
            sa, sb = station(ring, *coords[0]), station(ring, *coords[-1])
            count = sum(1 for p, q in segs
                        if line.distance(Point(p)) < 1e-9 * length
                        and line.distance(Point(q)) < 1e-9 * length)
            # The run as the boundary itself between its ends: the boundary's own
            # corners and none of the mesh's intermediate nodes.
            out.append({"label": lab, "coords": _along(ring, sa, sb), "count": count,
                        "s0": sa, "s1": sb})
    out.sort(key=lambda r: r["s0"])
    return out


def join_boundaries(items, value_key, tol):
    """Join boundaries of one type that hold the same value and meet end to end.

    ``items`` are head or flux boundaries (``{value_key: value, "coords": [...],
    ...}``, a head's ``kind`` included). Two join when their values are equal (the
    same number or the same tseep series), their kinds are equal, and an end of one
    lies within ``tol`` of an end of the other; a join that would close a ring is not
    made, and a boundary of one point is left as it is. The solver holds a head, or
    loads a flux onto, the mesh edges that lie on a boundary's line, whichever way
    the line runs, so the joined line is the same condition. A vendor model often
    states one condition as many short lines (one per geometry line, or per edge);
    joined, it fits the seep bc sheet's ten tables. Returns new dicts, in the order
    of each one's first line."""
    out = [dict(it, coords=[tuple(c) for c in it["coords"]]) for it in items]

    def close(p, q):
        return math.hypot(p[0] - q[0], p[1] - q[1]) <= tol

    joined = True
    while joined:
        joined = False
        for i, a in enumerate(out):
            if len(a["coords"]) < 2:
                continue
            for j in range(i + 1, len(out)):
                b = out[j]
                if (len(b["coords"]) < 2 or b[value_key] != a[value_key]
                        or b.get("kind") != a.get("kind")):
                    continue
                A, B = a["coords"], b["coords"]
                if close(A[-1], B[0]):
                    line = A + B[1:]
                elif close(A[-1], B[-1]):
                    line = A + B[-2::-1]
                elif close(A[0], B[-1]):
                    line = B + A[1:]
                elif close(A[0], B[0]):
                    line = B[::-1] + A[1:]
                else:
                    continue
                if close(line[0], line[-1]):
                    continue
                a["coords"] = line
                out.pop(j)
                joined = True
                break
            if joined:
                break
    return out


def exit_faces_from_runs(ring, exit_runs, gap_is_held):
    """Join seepage-face runs into XSLOPE's exit faces.

    Two runs are joined along the boundary between them only where
    ``gap_is_held(s0, s1)`` says the stretch between them has nodes and every one
    of them is held at a specified head: XSLOPE gives a specified head precedence
    over the exit face at a shared node, so drawing the exit face through those
    nodes changes nothing. A stretch with no condition (no flow), even a single
    mesh edge with no node inside it, is not crossed: that would make it a seepage
    face. Runs that still do not join are separate exit faces, each its own table
    on the ``seep bc`` sheet.

    Returns the pieces' coordinates in order around the boundary (empty when there
    are no runs).
    """
    if not exit_runs:
        return []
    runs = sorted(exit_runs, key=lambda r: r["s0"])
    if len(runs) == 1:
        return [list(runs[0]["coords"])]
    n = len(runs)
    joinable = [gap_is_held(runs[i]["s1"], runs[(i + 1) % n]["s0"]) for i in range(n)]
    if all(joinable):
        # Every gap is held; break the ring at the longest gap.
        gaps = [(runs[(i + 1) % n]["s0"] - runs[i]["s1"]) % ring.length for i in range(n)]
        cut = int(np.argmax(gaps))
        chains = [[(cut + 1 + k) % n for k in range(n)]]
    else:
        start = next(i for i in range(n) if not joinable[i - 1])
        chains, cur = [], [start]
        for k in range(1, n):
            i = (start + k) % n
            if joinable[cur[-1]]:
                cur.append(i)
            else:
                chains.append(cur)
                cur = [i]
        chains.append(cur)
    chains.sort(key=lambda ch: runs[ch[0]]["s0"])
    return [_along(ring, runs[ch[0]]["s0"], runs[ch[-1]]["s1"]) for ch in chains]


# --------------------------------------------------------------------------------------
# Unsaturated conductivity: fitting a table to one of XSLOPE's two-parameter laws
# --------------------------------------------------------------------------------------

#: The floor every curve is compared at: XSLOPE's own numerical floor on van
#: Genuchten and Gardner conductivity (``xslope.seep.kr_vg_vec``). A table that
#: falls further is read at this floor, since no law here goes lower.
KR_FLOOR = 1e-8


def _kr_law(law, p1, p2, psi):
    """kr of one XSLOPE law at suction head ``psi`` (positive, length)."""
    psi = np.asarray(psi, dtype=float)
    if law == "lf":
        kr0, h = p1, p2                       # h = |h0| > 0
        lin = kr0 + (1.0 - kr0) * (h - psi) / h
        return np.where(psi < h, lin, kr0)
    if law == "gard":
        return 1.0 / (1.0 + p1 * psi ** p2)
    n = max(p2, 1.0 + 1e-6)                   # van Genuchten - Mualem, l = 0.5
    m = 1.0 - 1.0 / n
    se = (1.0 + (p1 * psi) ** n) ** (-m)
    return np.sqrt(se) * (1.0 - (1.0 - se ** (1.0 / m)) ** m) ** 2


def _table_kr(psi_tab, kr_tab, psi):
    """The table read the way the programs that store one read it: straight lines
    between its points in log10 kr, held flat past its last point."""
    lk = np.log10(np.clip(kr_tab, KR_FLOOR, None))
    return 10.0 ** np.interp(psi, psi_tab, lk)


def fit_kr_table(psi, kr, psi_max, laws=("vg", "gard", "lf"), samples=200,
                 spacing="auto"):
    """Fit one of XSLOPE's unsaturated conductivity laws to a tabulated function.

    ``psi`` are suction heads (positive, the model's length unit) and ``kr`` the
    relative conductivity there (1 at psi = 0). The fit is least squares in
    log10 kr against the table, read between its points in log10 kr, at ``samples``
    suctions over ``0 .. psi_max`` plus the table's own points. ``psi_max`` is
    required: it is the largest suction the model can reach (its height, for a
    steady field), and the table's own range is no stand-in, since a table that runs
    to 1e5 m would be fitted on a tail no model visits. ``None`` takes the table's
    range for a caller that means it. ``spacing`` spreads the samples evenly in psi
    (``"linear"``) or in log psi (``"log"``); ``"auto"``, the default, takes log
    when the table's suctions inside the range span more than two decades. Each law
    in ``laws`` is fitted and the one with the smallest root-mean-square misfit is
    returned:

    ``"vg"``   van Genuchten with Mualem conductivity, ``vg_a`` (1/length) and
               ``vg_n``
    ``"gard"`` Gardner, kr = 1 / (1 + a psi^n), ``vg_a`` and ``vg_n``
    ``"lf"``   linear front, kr falling straight from 1 at psi = 0 to ``kr0`` at
               ``-h0``, flat beyond

    Returns ``{"unsat", "vg_a", "vg_n", "kr0", "h0", "rms", "worst", "psi_max",
    "all"}``; ``rms`` and ``worst`` are in decades of kr over the fitted range and
    ``all`` holds every law's own result.
    """
    from scipy.optimize import least_squares

    psi_tab = np.asarray(psi, dtype=float)
    kr_tab = np.asarray(kr, dtype=float)
    order = np.argsort(psi_tab)
    psi_tab, kr_tab = psi_tab[order], kr_tab[order]
    top = float(psi_tab[-1]) if psi_max is None else float(psi_max)
    if not top > 0.0:
        top = float(psi_tab[-1]) if psi_tab[-1] > 0 else 1.0
    if spacing == "auto":
        # A table whose suctions span decades (the usual SEEP/W and laboratory form)
        # is read where its points are, evenly in log psi; an evenly spaced one
        # (RS2's tables) evenly in psi.
        pos = psi_tab[(psi_tab > 0.0) & (psi_tab <= top)]
        spacing = ("log" if pos.size >= 2 and pos.max() / pos.min() > 100.0
                   else "linear")
    if spacing == "log":
        pos = psi_tab[(psi_tab > 0.0) & (psi_tab <= top)]
        lo = float(pos.min()) if pos.size else top * 1e-4
        s = np.concatenate(([0.0], np.geomspace(lo, top, samples)))
    else:
        s = np.linspace(0.0, top, samples)
    s = np.union1d(s, psi_tab[psi_tab <= top])
    target = np.log10(np.clip(_table_kr(psi_tab, kr_tab, s), KR_FLOOR, 1.0))

    def resid(law, x):
        p1, p2 = (10.0 ** x[0], 10.0 ** x[1]) if law != "vg" else (10.0 ** x[0], x[1])
        model = np.clip(_kr_law(law, p1, p2, s), KR_FLOOR, 1.0)
        return np.log10(model) - target

    results = {}
    for law in laws:
        best = None
        if law == "lf":
            floor = max(float(np.min(10.0 ** target)), KR_FLOOR)
            starts = [(math.log10(floor), math.log10(f * top)) for f in (0.02, 0.1, 0.3, 1.0)]
            bounds = ([math.log10(KR_FLOOR), math.log10(1e-6 * top)], [0.0, math.log10(top * 10)])
        elif law == "gard":
            starts = [(a, n) for a in (-2.0, 0.0, 2.0) for n in (0.0, 0.4, 0.8)]
            bounds = ([-10.0, -1.0], [10.0, 1.3])
        else:
            starts = [(a, n) for a in (-2.0, -0.5, 1.0) for n in (1.2, 2.0, 4.0)]
            bounds = ([-6.0, 1.0 + 1e-4], [4.0, 15.0])
        for x0 in starts:
            x0 = np.clip(x0, bounds[0], bounds[1])
            try:
                r = least_squares(lambda x: resid(law, x), x0, bounds=bounds)
            except (ValueError, FloatingPointError):
                continue
            if best is None or r.cost < best.cost:
                best = r
        if best is None:
            continue
        res = resid(law, best.x)
        rms, worst = float(np.sqrt(np.mean(res ** 2))), float(np.max(np.abs(res)))
        if law == "lf":
            out = {"unsat": "lf", "kr0": float(10.0 ** best.x[0]),
                   "h0": -float(10.0 ** best.x[1])}
        else:
            out = {"unsat": law, "vg_a": float(10.0 ** best.x[0]),
                   "vg_n": float(10.0 ** best.x[1]) if law == "gard" else float(best.x[1])}
        out.update(rms=rms, worst=worst)
        results[law] = out
    if not results:
        raise ValueError("no unsaturated law could be fitted to the table")
    pick = min(results.values(), key=lambda r: r["rms"])
    out = {"unsat": pick["unsat"], "vg_a": pick.get("vg_a", 0.0),
           "vg_n": pick.get("vg_n", 0.0), "kr0": pick.get("kr0", 0.0),
           "h0": pick.get("h0", 0.0), "rms": pick["rms"], "worst": pick["worst"],
           "psi_max": top, "all": results}
    return out


# --------------------------------------------------------------------------------------
# Time series
# --------------------------------------------------------------------------------------

def series_table(series):
    """Lay time series onto the one time axis the ``tseep`` sheet shares.

    ``series`` is ``{name: [(t, value), ...]}`` in time order; a time listed twice
    in a row is a step (the value before it, then the value from it on), which is
    how the sheet states one. Returns ``(times, {name: [value or None, ...]})``,
    each series holding a value only at its own breakpoints, which the solver's
    linear reading treats exactly as the series itself.
    """
    slots = {}
    for pts in series.values():
        count = {}
        for t, _v in pts:
            count[float(t)] = count.get(float(t), 0) + 1
        for t, c in count.items():
            slots[t] = max(slots.get(t, 0), c)
    times = []
    for t in sorted(slots):
        times.extend([t] * slots[t])
    out = {}
    for name, pts in series.items():
        col = [None] * len(times)
        used = {}
        for t, v in pts:
            t = float(t)
            k = used.get(t, 0)
            idx = times.index(t) + k
            col[idx] = float(v)
            used[t] = k + 1
        out[name] = col
    return times, out


def derived_water_notes(slope_data, prog):
    """The notes an import gives about the ponded water the engine derives from the
    imported head boundaries (Water loads = auto), read at the instant the stability
    analysis reads: the ``tseep`` stability time of a transient run, t = 0 otherwise.
    Asking the derivation itself, rather than describing it, is what makes the note
    and the solve the same calculation. ``prog`` names the program."""
    from .fileio import main_sheet_cell
    from .water import derive_water_loads
    sd = slope_data or {}
    ts = sd.get("tseep") or {}
    t = ts.get("stability_time") if ts else None
    t = 0.0 if t is None else float(t)
    cell = main_sheet_cell("water_loads")
    when = f"at t = {t:g}, the instant the stability analysis reads" if ts else ""
    derived = derive_water_loads(sd, stage=1, time=t)
    gw = sd.get("gamma_water") or 1.0
    head = (f"the main sheet's Water loads cell ({cell}) is set to auto: the engine "
            f"derives the ponded water from the seepage head boundaries at solve time"
            + (f" ({when})" if when else "") + ". ")
    notes = []
    if derived["blocks"]:
        notes.append(
            head + f"That comes to {len(derived['blocks'])} load(s) up to "
            f"{derived['peak'] / gw:.2f} deep ({derived['peak']:.1f} pressure at the "
            f"deepest point). No water load was written to the dloads sheet for it, "
            f"and none should be added there by hand")
    else:
        notes.append(
            head + "Here the head boundaries put no water above the ground surface"
            + (f" {when.split(',')[0]}" if when else "") + ", so none is derived")
    for note in derived["cut"]:
        notes.append(
            f"the derived water load stops where a boundary ends: {note}. Check it "
            f"against the {prog} model, and if the water goes on past that point, "
            f"add a head boundary along it")
    return notes
