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

"""Water: where the pool stands, and what it weighs.

Ponded water is stored implicitly by most commercial slope-stability programs —
SLOPE/W and Slide2 both derive the weight of water standing on the slope from the
water surface, never as an object of its own — and from template v22 so does
xslope: the engine measures the reservoir at solve time from the model's own water
definition. (RS2 is the exception in both directions: it stores an explicit ponded
water load object, and its whole-domain piezometric surface would not support the
derivation below, so rs2.py imports its models in manual mode.)

This module holds the geometry that measures it:

  - material_above_ground_dload(ground, upper_line, unit_weight): the weight of
    whatever fills the gap between a line and the ground, as dload blocks. Both
    ponded water (upper_line = the water surface, unit_weight = gamma_w) and a
    GeoStudio-style surcharge (upper_line = the fill's top, unit_weight = the
    fill's unit weight) are this same object.
  - ponded_water_dload(ground, piezo_line, gamma_water): the ponded-water name
    for the above, for readers where the intent is only ever water.
  - _y_on(line, x): elevation of a left-to-right polyline at x.

The dload convention is xslope's own: each block is a list of ``{'X','Y','Normal'}``
points along the loaded surface, ``Normal`` the pressure (perpendicular
intensity) at that point, tapering to zero at a water/ground crossing so the load
ends where the water does. It was validated exact against the dry-buoyant oracle
(a fully submerged still-water slope reads identically to the same slope run dry
with gamma' = gamma_sat - gamma_w).

Where the pool stands
---------------------

The blocks above need a water *surface* to measure down from, and a model can
state where the water stands in two ways: with a piezometric line, or with the
seepage boundary conditions. The second half of this module reads either one:

  - :func:`seep_bc_pool_runs` turns each reservoir or head boundary block drawn on
    the ground surface into the pool it states: the water over the ground the
    block is drawn along, ending where the block ends. :func:`seep_bc_water_line`
    is the same water as one line, for readers that want a line.
  - :func:`water_line_for_stage` applies the precedence between the two sources —
    seepage boundary conditions where a seepage analysis is defined, otherwise the
    stage's piezometric line — and returns the line with the sheet it came from.
  - :func:`derive_water_loads` measures the load: pool by pool under the boundary
    conditions, or the piezometric line against the ground surface through
    :func:`material_above_ground_dload`, with the peak pressure and reach reported
    alongside the blocks so a caller can say what it is about to add before it
    adds it.

All three are pure: they read a model and return a description, and nothing here
writes to a model or to a file. Three callers consume them. The preflight remedy
(:mod:`xslope.remedies`) offers the derived blocks for a manual-mode model that
is missing its reservoir; the automatic water-load mode derives the same blocks at
solve time; and the vendor importers (:mod:`xslope.geostudio`,
:mod:`xslope.slide2`) call :func:`derive_water_loads` to *report* what the engine
will apply to the model they just built, rather than writing a load of their own.
One derivation, so a load offered by a button, a load described by an import and a
load applied by the engine can never be different loads.

Where a boundary condition's level is time-varying, its value comes from the
transient march's own series evaluator, so a derived load and the seepage field
it accompanies can never disagree about where the pool was at that moment.

The engine's side of it
-----------------------

``main!D23`` (**Water loads: auto | manual**) decides who supplies the load.

  - :func:`water_loads_mode` reads it. A model that says nothing — every template
    version through v21 — means ``manual``, because those files carry the water
    load already typed in and deriving a second one would double the reservoir.
  - :func:`with_water_loads` is what an engine calls. In manual mode it hands
    back the caller's own model, unchanged and by identity; in auto mode a copy
    carrying the derived blocks in keys of their own. Both the LEM slice forces
    and the FEM tractions go through it, so the two engines cannot end up
    carrying different water.
  - :func:`match_water_blocks` answers when a transcribed block *is* the derived
    reservoir. The auto-mode double-count warning, the switch-to-auto remedy and
    the corpus migration all ask that question, and all three ask it here.
"""

from shapely.geometry import LineString, Point


def _y_on(line, x):
    """Elevation of a left-to-right polyline at x, or None if x is off its ends."""
    if line is None or line.is_empty:
        return None
    coords = list(line.coords)
    if not coords or x < coords[0][0] or x > coords[-1][0]:
        return None
    for (x1, y1), (x2, y2) in zip(coords, coords[1:]):
        if x1 <= x <= x2:
            if x2 == x1:
                return max(y1, y2)
            return y1 + (y2 - y1) * (x - x1) / (x2 - x1)
    return None


def _ground_walk(ground_surface, upper_line):
    """The ground's own vertices in order, with the upper line's vertices spliced in.

    Sampling the ground by its *x* values -- the obvious thing, and what this
    function replaces -- loses a **vertical face**: two vertices share one x, a set
    of x values keeps one of them, and the load on the face disappears into a
    fictitious diagonal drawn to the next vertex. A stepped wall or a bench is
    exactly that shape, so the walk is by vertex and not by coordinate.

    Splicing the upper line's vertices into the segment that contains them keeps
    the other half of the old behaviour: a bend in the water surface between two
    ground vertices still becomes a sample, so the pressure diagram bends where the
    water does. And because every sample now lies on the ground's own polyline, two
    consecutive samples always share one ground segment -- which is what lets the
    caller interpolate a crossing in x *and* y and land exactly on the ground.
    """
    g = list(ground_surface.coords)
    extra = sorted({float(x) for x, _ in upper_line.coords})
    out = []
    for k, (x1, y1) in enumerate(g):
        out.append((float(x1), float(y1)))
        if k + 1 >= len(g):
            break
        x2, y2 = g[k + 1]
        if x2 <= x1:                                  # vertical or repeated: nothing between
            continue
        for x in extra:
            if x1 < x < x2:
                out.append((x, y1 + (y2 - y1) * (x - x1) / (x2 - x1)))
    return out


def material_above_ground_dload(ground_surface, upper_line, unit_weight,
                                vertical_faces=True):
    """The weight of whatever fills the gap between a line and the ground, as dloads.

    Two GeoStudio things are this same object, and both would otherwise be lost:

    * **Ponded water.** GeoStudio has no ponded-water object -- where the piezometric
      line rises above the ground, SLOPE/W simply carries the water's weight. Pass the
      piezo line and gamma_w.
    * **A surcharge.** GeoStudio's ``<Surcharge>`` is a body of fill between a drawn
      line and the ground, and its ``<Pressure>`` is the fill's UNIT WEIGHT, not a
      pressure -- so the load varies with how deep the fill is. (Verified against
      SLOPE/W's own per-slice surcharge forces: a 20 kN/m3 fill under a line running
      1 m to 2 m above flat ground gives 300 kN/m, not 20 x 10 = 200.)

    ``vertical_faces=False`` leaves a vertical stretch of ground unloaded. Water
    presses on a vertical face; a SLOPE/W surcharge does not. SLOPE/W loads each
    column from the stretch of ground across its top, and a vertical face is the top
    of no column, so its saved slice results carry no surcharge there: none on the
    7.8 m wall face under the traffic surcharge of its "Stability of a Mechanically
    Stabilized Earth Wall" example, where a pressure down the face pushed 359 kN/m
    sideways into the wall. A block then ends at the top of the face, and a new one
    starts at its foot when the line still stands above the ground there.

    Returns a list of dload blocks -- one per stretch where the line is above ground --
    each a list of ``{'X','Y','Normal'}``, with ``Normal`` the pressure
    ``unit_weight * depth``, zero at the crossing so the load tapers out correctly.
    """
    if not upper_line or ground_surface is None or ground_surface.is_empty:
        return []
    piezo = LineString(upper_line)
    gamma_water = unit_weight

    samples = []
    for x, yg in _ground_walk(ground_surface, piezo):
        yp = _y_on(piezo, x)
        if yp is not None:
            samples.append((x, yg, yp - yg))          # depth of water over the ground
    if not samples:
        return []

    blocks, run = [], []
    for i, (x, yg, d) in enumerate(samples):
        if not vertical_faces and i > 0 and \
                abs(x - samples[i - 1][0]) <= 1e-12 * max(1.0, abs(x)):
            # A vertical face: it carries none of the load, so the block so far ends
            # at one end of the face and the next starts at the other.
            if len(run) >= 2:
                blocks.append(_drop_redundant(run))
            run = []
            if d > 1e-9:
                run.append({"X": x, "Y": yg, "Normal": gamma_water * d})
            continue
        if d > 1e-9:
            if not run and i > 0:                     # entering the water: add the waterline
                px, pyg, pd = samples[i - 1]
                t = -pd / (d - pd) if (d - pd) else 0.0
                run.append({"X": px + t * (x - px), "Y": pyg + t * (yg - pyg),
                            "Normal": 0.0})
            run.append({"X": x, "Y": yg, "Normal": gamma_water * d})
        elif run:                                     # leaving the water: close at the waterline
            px, pyg, pd = samples[i - 1]
            t = pd / (pd - d) if (pd - d) else 0.0
            run.append({"X": px + t * (x - px), "Y": pyg + t * (yg - pyg),
                        "Normal": 0.0})
            if len(run) >= 2:
                blocks.append(_drop_redundant(run))
            run = []
    if len(run) >= 2:
        blocks.append(_drop_redundant(run))
    return blocks


def _drop_redundant(block):
    """The block's shape, without the vertices that only record where it was sampled.

    The derivation samples wherever *either* line has a vertex, so a bend in the
    water surface over a straight reach of ground -- or the reverse -- leaves a
    point that carries no information: it sits on the straight line between its
    neighbours in position and in pressure alike. Harmless to the statics, and not
    harmless to everything else. A dload vertex places a slice boundary and seeds a
    mesh node, so a derived block that is sampled more finely than the load it
    describes discretises the model differently from the transcribed block it
    replaces. Dropping them is what lets a conversion be a change of expression
    rather than of model.

    Only exact redundancy goes, judged against the block's own scale so the test
    means the same thing in feet and in metres.
    """
    pts = list(block)
    if len(pts) < 3:
        return pts
    ys = [abs(float(p["Y"])) for p in pts]
    ps = [abs(float(p["Normal"])) for p in pts]
    ytol = 1e-9 * max(max(ys), 1.0)
    ptol = 1e-9 * max(max(ps), 1.0)
    out = [pts[0]]
    for prev, cur, nxt in zip(pts, pts[1:], pts[2:]):
        x1, x3 = float(prev["X"]), float(nxt["X"])
        if x3 == x1:                                  # a vertical run: never redundant
            out.append(cur)
            continue
        t = (float(cur["X"]) - x1) / (x3 - x1)
        y = float(prev["Y"]) + t * (float(nxt["Y"]) - float(prev["Y"]))
        p = float(prev["Normal"]) + t * (float(nxt["Normal"]) - float(prev["Normal"]))
        if abs(y - float(cur["Y"])) > ytol or abs(p - float(cur["Normal"])) > ptol:
            out.append(cur)
    out.append(pts[-1])
    return out


def ponded_water_dload(ground_surface, piezo_line, gamma_water):
    """Water standing above the ground surface, as a distributed load.

    A thin name for :func:`material_above_ground_dload` -- ponded water is just the
    material above the ground being water.
    """
    return material_above_ground_dload(ground_surface, piezo_line, gamma_water)


# ===========================================================================
# Where the pool stands: reading a water surface out of a model
# ===========================================================================

#: A boundary vertex counts as drawn ON the ground surface when it sits this
#: close to it, as a fraction of the model's own width. Boundary polylines are
#: normally traced along the ground's own vertices, so this only has to absorb
#: transcription round-off -- and it must stay tight, because the test is what
#: keeps a deep aquifer head boundary from being read as a reservoir.
_ON_GROUND_FRAC = 1e-6


def _as_coords(obj):
    """``[(x, y), ...]`` from a shapely geometry, a list of pairs, or ``None``."""
    if obj is None:
        return []
    if hasattr(obj, "is_empty") and obj.is_empty:
        return []
    if hasattr(obj, "coords"):
        return [(float(x), float(y)) for x, y in obj.coords]
    out = []
    for p in obj:
        try:
            if isinstance(p, dict):
                out.append((float(p["X"]), float(p["Y"])))
            else:
                out.append((float(p[0]), float(p[1])))
        except (TypeError, ValueError, KeyError, IndexError):
            continue
    return out


def _ascending(pts):
    """True when a polyline's x values never decrease.

    The ordering precondition every derivation here depends on: :func:`_y_on`
    walks a polyline's segments in order and returns ``None`` the moment x runs
    backwards, so a line entered right-to-left would silently produce no water
    rather than the reservoir it describes. Checked and reported, never repaired
    in passing -- reversing a line is its own explicit act.
    """
    return all(b[0] >= a[0] for a, b in zip(pts, pts[1:]))


def series_value(slope_data, name, time=0.0):
    """A ``tseep`` time series evaluated at ``time``, or ``None`` if there is none.

    The evaluation goes through the transient march's own
    :func:`xslope.seep._eval_series`, deliberately: a derived water load and the
    seepage field it accompanies must not be able to disagree about where the pool
    stood at that moment, and the only way to guarantee that is one implementation
    of the interpolation.
    """
    ts = (slope_data or {}).get("tseep") or {}
    vals = (ts.get("series") or {}).get(name)
    times = ts.get("times")
    if not vals or times is None:
        return None
    ta, va = [], []
    for t, v in zip(times, vals):
        if v is None:
            continue
        try:
            ta.append(float(t))
            va.append(float(v))
        except (TypeError, ValueError):
            continue
    if not ta:
        return None
    from .seep import _eval_series             # local: seep.py is a heavy import
    return float(_eval_series((ta, va), 0.0 if time is None else float(time)))


def bc_pool_levels(bc, ground_surface, slope_data=None, time=0.0):
    """The pool levels a boundary-condition set describes, with where each applies.

    Returns ``[(level, [x, ...], label), ...]`` -- one entry per specified-head
    block that describes standing water: its level, the x values of the vertices it
    is anchored at, and a label naming it in the sheet's vocabulary.

    Two filters decide what counts, and the first is the important one:

    * **The block must be drawn on the ground surface.** A head boundary along a
      deep aquifer, a cutoff, or a model side is a groundwater condition, not a
      reservoir; reading its level as a water surface would flood the section with
      a pool nobody drew. A block qualifies only where at least one of its vertices
      lies on the ground surface.
    * **Its level must resolve to a number.** A block whose VALUE cell names a
      ``tseep`` series is evaluated at ``time`` (stage 1 reads t = 0); a series that
      does not exist yields nothing rather than a guess.

    Flux boundaries and exit faces never describe standing water and are not read.
    """
    return [(level, anchors, label) for level, anchors, label, _reach
            in _bc_pools(bc, ground_surface, slope_data, time)]


def _bc_pools(bc, ground_surface, slope_data=None, time=0.0):
    """:func:`bc_pool_levels` with each pool's **stretch** as a fourth item: where
    the block's vertices on or above the ground fall along the ground line, as
    ``(s_first, s_last)`` distances measured along it. That is the stretch of
    ground the boundary is drawn along. Measured along the line rather than in x,
    so the two sides of a vertical face are different places. A vertex below the
    ground is on a model side or base, which bounds no pool; a vertex a hair above
    the ground is still the pool's edge (a face traced to its waterline,
    transcribed to the nearest 0.1)."""
    ground = _as_coords(ground_surface)
    if len(ground) < 2:
        return []
    line = LineString(ground)
    xs = [p[0] for p in ground]
    tol = max(1e-12, _ON_GROUND_FRAC * (max(xs) - min(xs)))
    out = []
    for n, blk in enumerate(((bc or {}).get("specified_heads") or [])):
        raw = blk.get("head")
        if isinstance(raw, str):
            level = series_value(slope_data, raw.strip(), time)
            named = f"the '{raw.strip()}' series at t = {0.0 if time is None else time:g}"
        else:
            try:
                level = float(raw)
            except (TypeError, ValueError):
                level = None
            named = None
        if level is None:
            continue
        anchors = [c[0] for c in (blk.get("coords") or [])
                   if line.distance(Point(float(c[0]), float(c[1]))) <= tol]
        if not anchors:
            continue
        kind = str(blk.get("kind") or "head").strip().lower()
        label = (f"{'reservoir' if kind == 'reservoir' else 'head'} boundary #{n + 1}"
                 f" at elevation {level:g}")
        if named:
            label += f" (from {named})"
        stretch = []
        for x, y in (blk.get("coords") or []):
            pt = Point(float(x), float(y))
            yg = _y_on(line, float(x))
            if line.distance(pt) <= tol or (yg is not None and float(y) >= yg - tol):
                stretch.append(line.project(pt))
        out.append((float(level), sorted(anchors), label,
                    (min(stretch), max(stretch))))
    return out


def seep_bc_pool_runs(ground_surface, bc, slope_data=None, time=0.0):
    """The standing water a seepage boundary set states, one run per pool.

    The boundary conditions are the authority on where water stands: a reservoir or
    head block traced along the ground states the pool elevation directly, and no
    seepage solution is needed to read it.

    **A pool covers the stretch of ground its boundary is drawn along, and ends
    where the boundary ends** (:func:`_bc_pools`). Within the stretch it stands
    wherever the ground is below its level, ending at a shoreline where the ground
    rises out of it. Where the boundary ends with the ground beyond still below the
    level, the water ends there too, at full depth. The inputs say nothing about
    water past a boundary's end. A block that touches the ground at a single point
    (a head boundary up a model side) covers no stretch and states no pool. Where
    two blocks' stretches overlap, the higher level governs the overlap. Where one
    block's stretch ends at the vertex another's starts from (a river drawn as one
    block along the floodplain and another up the slope), the water runs on from
    the one to the other: at one level the two are one pool, and at two levels the
    hand-off is not a place where the water stops.

    Returns ``[{"level", "label", "labels", "ground", "cut"}, ...]`` -- each run's
    level, the block that states it (``labels``: the blocks in order along the
    ground, more than one where touching blocks at one level make one pool, and
    ``label`` naming them all), the ground under the water in order along the ground line
    (from where the water starts to where it ends, shorelines included), and
    ``cut``, the ends ("start", "end") where the water stops at full depth with the
    ground beyond still under its level (deeper there than
    :data:`POOL_MIN_DEPTH_FRAC` of the section's height). Empty when no block puts
    water above the ground.
    """
    import math
    ground = _as_coords(ground_surface)
    if len(ground) < 2 or not _ascending(ground):
        return []
    line = LineString(ground)
    width = ground[-1][0] - ground[0][0]
    tol = max(1e-12, _ON_GROUND_FRAC * width)
    pools = [(level, label, stretch) for level, _a, label, stretch
             in _bc_pools(bc, ground_surface, slope_data, time)
             if stretch[1] - stretch[0] > tol]
    if not pools:
        return []

    arc = [0.0]
    for (x1, y1), (x2, y2) in zip(ground, ground[1:]):
        arc.append(arc[-1] + math.hypot(x2 - x1, y2 - y1))
    marks = set(arc)
    for level, _label, (s0, s1) in pools:
        marks.update((s0, s1))
        for k, ((x1, y1), (x2, y2)) in enumerate(zip(ground, ground[1:])):
            if (y1 - level) * (y2 - level) < 0:           # a shoreline
                marks.add(arc[k] + (level - y1) / (y2 - y1) * (arc[k + 1] - arc[k]))
    samples = []
    for m in sorted(marks):
        if not samples or m - samples[-1] > tol:
            samples.append(m)
    # A probe inside each interval between samples. Without one, a block whose
    # stretch is a single straight piece of ground, from a vertex it shares with
    # another block to its shoreline, has no sample strictly under its water -- the
    # shared vertex goes to the other block -- and its pool is lost (the slope half
    # of a river drawn as two blocks). A probe only decides which pool, if any,
    # holds its interval; it is never part of a run's ground.
    steps = [(m, False) for m in samples]
    steps += [(0.5 * (a + b), True) for a, b in zip(samples, samples[1:])]
    steps.sort()
    ys = [y for _x, y in ground]
    dtol = 1e-9 * max(1.0, max(ys) - min(ys))

    def covers(k, m):
        s0, s1 = pools[k][2]
        return s0 - tol <= m <= s1 + tol

    runs, cur, prev = [], None, None
    for m, probe in steps:
        pt = line.interpolate(m)
        x, y = float(pt.x), float(pt.y)
        over = [k for k in range(len(pools)) if covers(k, m)]
        k = max(over, key=lambda i: pools[i][0]) if over else None
        wet = k is not None and pools[k][0] - y > dtol
        if cur is not None and (not wet or k != cur["pool"]):
            # Closing: the run keeps this point too when it is still the run's own
            # ground -- a shoreline, or a stretch handed over to a higher pool.
            if (not probe and covers(cur["pool"], m)
                    and pools[cur["pool"]][0] - y >= -dtol):
                cur["ground"].append((x, y))
            runs.append(cur)
            cur = None
        if wet and cur is None:
            cur = {"pool": k, "ground": []}
            if (prev is not None and covers(k, prev[0])
                    and pools[k][0] - prev[2] >= -dtol):
                cur["ground"].append((prev[1], prev[2]))
        if wet and not probe:
            cur["ground"].append((x, y))
        if not probe:
            prev = (m, x, y)
    if cur is not None:
        runs.append(cur)

    # Runs that touch: the water runs on from one to the next. At one level they
    # are one pool, joined; at two, each keeps its own level.
    joined = []
    for run in runs:
        level, label, _stretch = pools[run["pool"]]
        pts = run["ground"]
        if len(pts) < 2:
            continue
        if joined:
            last = joined[-1]
            gap = math.hypot(pts[0][0] - last["ground"][-1][0],
                             pts[0][1] - last["ground"][-1][1])
            if gap <= tol and abs(level - last["level"]) <= dtol:
                last["ground"].extend(pts[1:])
                last["labels"].append(label)
                continue
        joined.append({"level": level, "labels": [label], "ground": list(pts)})

    def touches(i, end):
        """Whether the neighbouring run takes the water on from this end."""
        j = i - 1 if end == "start" else i + 1
        if not 0 <= j < len(joined):
            return False
        a = joined[i]["ground"][0 if end == "start" else -1]
        b = joined[j]["ground"][-1 if end == "start" else 0]
        return math.hypot(a[0] - b[0], a[1] - b[1]) <= tol

    # A cut end is water standing at a real depth where its boundary ends; a few
    # hundredths left by a vertex transcribed just short of the shoreline is the
    # coordinates' precision, judged by the same fence the load derivation uses.
    fence = POOL_MIN_DEPTH_FRAC * (max(ys) - min(ys))
    out = []
    for i, run in enumerate(joined):
        level, pts = run["level"], run["ground"]
        cut = []
        for name, (x, y), outward in (("start", pts[0], -1), ("end", pts[-1], 1)):
            if touches(i, name):
                continue
            m = line.project(Point(x, y))
            past = m + outward * max(tol, 1e-6 * arc[-1])
            if level - y > fence and 0.0 < past < arc[-1]:
                beyond = line.interpolate(past)
                if level - float(beyond.y) > dtol:
                    cut.append(name)
        out.append({"level": level, "label": " and ".join(run["labels"]),
                    "labels": run["labels"], "ground": pts, "cut": cut})
    return out


def seep_bc_water_line(ground_surface, bc, slope_data=None, time=0.0):
    """The water surface a seepage boundary set implies, as one ``[(x, y), ...]``
    line: at each pool's level over the ground it covers
    (:func:`seep_bc_pool_runs`), and lying on the ground everywhere else. Where a
    pool ends at full depth the line steps straight down to the ground, two points
    at one x.

    For readers that want a single line -- comparing against a piezometric line,
    finding the pool's elevation. The load and the drawing are built from the runs
    themselves.

    Returns ``[]`` when no block describes standing water above the ground.
    """
    ground = _as_coords(ground_surface)
    runs = seep_bc_pool_runs(ground_surface, bc, slope_data, time)
    if not runs:
        return []
    line = LineString(ground)
    spans = []
    items = []
    for run in runs:
        pts, level = run["ground"], run["level"]
        m0 = line.project(Point(*pts[0]))
        m1 = line.project(Point(*pts[-1]))
        spans.append((m0, m1))
        if "start" in run["cut"]:
            items.append((m0, 0, pts[0][0], pts[0][1]))
        for x, y in pts:
            items.append((line.project(Point(x, y)), 1, x, level))
        if "end" in run["cut"]:
            items.append((m1, 2, pts[-1][0], pts[-1][1]))
    for (x, y) in ground:
        m = line.project(Point(x, y))
        if not any(a <= m <= b for a, b in spans):
            items.append((m, 1, x, y))
    items.sort(key=lambda it: (it[0], it[1]))
    return [(float(x), float(y)) for _m, _o, x, y in items]


#: The moment the stage-2 pore-pressure field belongs to, written by
#: :func:`xslope.seep.stage_transient_for_drawdown` and by nothing else. Its
#: presence is what tells the water derivation that this drawdown is running the
#: **transient-staged** route rather than the two-steady one -- see
#: :func:`stage_water_source`.
STAGE2_TIME_KEY = "seep_u2_time"


def staged_from_transient(slope_data):
    """True when this model's stage-2 pore pressures came out of a transient march.

    The two rapid-drawdown routes cannot be told apart from what a file *contains*:
    a model may carry boundary set 2, a pool schedule and stage times all at once,
    and be run either way. Only the run says which, and it says so by what it wrote
    into the model -- :data:`STAGE2_TIME_KEY`, the instant the stage-2 field was
    read at. A model that has not been staged has no such instant.
    """
    return (slope_data or {}).get(STAGE2_TIME_KEY) is not None


def stage_water_source(slope_data, stage=1, time=None):
    """Which boundary set states one stage's pool, and at which moment.

    Returns ``(bc, time, which)`` -- the boundary-condition set to read, the instant
    to read it at, and the phrase that names it in a source description.

    Stage 1 is boundary set 1, at the moment the run is solving for: the transient
    frame's own time when one has been staged, t = 0 otherwise.

    Stage 2 has two answers, one per route. On the **two-steady** route the
    drawn-down state is boundary set 2, read directly -- that is what the second set
    is for. On the **transient-staged** route it is not: the drawdown's two states
    are two instants of one march, both governed by boundary set 1 and its
    time-varying levels, and the stage-2 pool is set 1 as it stands at the stage-2
    time. Reading set 2 there would price the slope against a pool from a different
    analysis than the one supplying its pore pressures -- so on that route set 2 is
    ignored, and preflight says so (``rapid.stage2_bc_ignored``).
    """
    sd = slope_data or {}
    ts = sd.get("tseep") or {}
    if stage == 1:
        if time is None:
            t = sd.get("seep_u_time")
            time = 0.0 if t is None else float(t)
        return sd.get("seepage_bc") or {}, time, "the seepage head boundaries"
    if staged_from_transient(sd):
        t2 = float(sd[STAGE2_TIME_KEY])
        if time is None:
            time = t2
        return (sd.get("seepage_bc") or {}, time,
                f"the seepage head boundaries at t = {t2:g}")
    if time is None:
        time = ts.get("stage_2", 0.0)
    return sd.get("seepage_bc2") or {}, time, "the stage-2 seepage head boundaries"


def water_line_for_stage(slope_data, stage=1, time=None):
    """Where the water stands for one stage, and which sheet says so.

    Applies the load-source precedence: **seepage boundary conditions wherever a
    seepage analysis is defined** (``seep bc`` for stage 1, ``seep bc (2)`` for
    stage 2), **otherwise the stage's piezometric line** (Line 1, or Line 2 for
    stage 2). The boundary conditions win because they are where the modeller
    stated the pool for the analysis that will actually be run; the piezometric
    line is the answer for a model that has no seepage analysis at all.

    Which set answers for stage 2 depends on the route the drawdown is running --
    set 2 on the two-steady route, set 1 at the stage-2 instant on the
    transient-staged one. :func:`stage_water_source` makes that choice.

    ``time`` selects the moment for a time-varying boundary level. Left None it is
    the moment that stage is solved at: the staged frame's own time, or t = 0 for
    stage 1 and the ``tseep`` sheet's ``stage_2`` time for stage 2.

    Returns a dict with ``points`` (the water line, possibly empty), ``source``
    (where it came from, named the way the interface labels it) and ``reason`` (why
    there is no line, when there is none). When the boundary conditions are the
    source it also carries ``runs``, the pools themselves
    (:func:`seep_bc_pool_runs`), which the load and the drawing are built from.
    """
    sd = slope_data or {}
    ground = _as_coords(sd.get("ground_surface"))
    if len(ground) < 2:
        return {"points": [], "source": "", "reason": "the model defines no ground surface"}
    if not _ascending(ground):
        return {"points": [], "source": "",
                "reason": "the ground surface's X values are not in increasing order"}

    bc, time, which = stage_water_source(sd, stage=stage, time=time)
    if bc.get("specified_heads"):
        runs = seep_bc_pool_runs(sd.get("ground_surface"), bc, sd, time)
        pts = seep_bc_water_line(sd.get("ground_surface"), bc, sd, time)
        levels = bc_pool_levels(bc, sd.get("ground_surface"), sd, time)
        if pts:
            names = ", ".join(label for _l, _a, label in levels)
            return {"points": pts, "runs": runs, "source": f"{which} ({names})",
                    "reason": ""}
        return {"points": [], "runs": [], "source": which,
                "reason": f"{which} do not put water above the ground surface"}

    key = "piezo_line" if stage == 1 else "piezo_line2"
    name = "Piezometric Line 1" if stage == 1 else "Piezometric Line 2"
    pz = _as_coords(sd.get(key))
    if len(pz) < 2:
        return {"points": [], "source": "",
                "reason": (f"the model defines neither seepage head boundaries nor "
                           f"{name}, so nothing says where the water stands")}
    if not _ascending(pz):
        return {"points": [], "source": name,
                "reason": (f"{name} does not run left to right, and a water surface "
                           f"can only be measured along a line whose X values "
                           f"increase (Piezometric lines; piezo sheet)")}
    return {"points": pz, "source": name, "reason": ""}


#: How deep a pool must be before it is a pool, as a fraction of the section's own
#: vertical extent. Coordinates are transcribed, digitised off figures, or produced
#: by a parametric frame, and a water line meant to *meet* the ground -- a phreatic
#: surface exiting at a toe, a piezometric line drawn along a flat foreshore, a
#: piezo tail carried past the model's edge -- lands a few millimetres to a few
#: centimetres off it. Those residuals are the coordinates' own precision, not
#: standing water. The Wave 4b corpus audit measured both populations: the deepest
#: residual is 8.0e-4 of its section's height (vp072b, 72 mm at a downstream toe on
#: a 90 ft dam) and the shallowest real pool is 3.96e-2 (vp034, 4.2 ft of tailwater
#: on a 106 ft section) -- a factor of 49 between them, with nothing in between.
#: The fence sits at 1e-3: 1.25x above the deepest residual, 40x below the
#: shallowest pool.
POOL_MIN_DEPTH_FRAC = 1e-3


def _cut_notes(runs):
    """One description per place a pool's water stops at full depth because its
    boundary ends there, with the ground beyond still below its level. The inputs
    say nothing about water past a boundary's end, so the load stops there; if the
    pool goes on (over an impervious blanket the boundary skips, say), the model
    has to say so."""
    out = []
    for run in runs:
        for end in run["cut"]:
            x, y = run["ground"][0 if end == "start" else -1]
            labels = run.get("labels") or [run["label"]]
            label = labels[0 if end == "start" else -1]
            out.append(f"{label} ends at x = {x:.6g} with the ground beyond "
                       f"still below its level, so its water stops there, "
                       f"{run['level'] - y:.4g} deep")
    return out


def derive_water_loads(slope_data, stage=1, time=None):
    """The distributed load the standing water applies, derived from the model.

    The whole derivation in one call: find where the water stands
    (:func:`water_line_for_stage`), measure it against the ground surface (pool by
    pool where the boundary conditions state it, :func:`seep_bc_pool_runs`;
    :func:`material_above_ground_dload` under a piezometric line), and report the
    result with enough
    detail to describe it before anything is changed -- which is what lets a
    remedy state *"1 block, 262 peak, over x = 346.7 to 594"* while the user is
    still deciding.

    Blocks shallower than :data:`POOL_MIN_DEPTH_FRAC` of the section's vertical
    extent are dropped as coordinate round-off rather than water, and what was
    dropped is reported in ``negligible`` so the decision is never silent.

    Returns a dict:

    ``blocks``      dload blocks in xslope's own form (``X``/``Y``/``Normal``)
    ``dirs``        the matching direction words -- water always acts ``normal``
    ``source``      which sheet the water line came from
    ``peak``        the largest pressure in the derived blocks
    ``reach``       ``(x_first, x_last)`` of the loaded stretch
    ``resultant``   the total load per unit width, for comparing against a
                    transcribed block
    ``negligible``  one description per block dropped as too shallow to be a pool
    ``cut``         one description per place a pool's water stops at full depth
                    because its boundary ends there (:func:`_cut_notes`)
    ``reason``      why nothing was derived, when nothing was
    """
    sd = slope_data or {}
    empty = {"blocks": [], "dirs": [], "source": "", "peak": 0.0, "reach": None,
             "resultant": 0.0, "negligible": [], "cut": [], "reason": ""}
    try:
        gamma_w = float(sd.get("gamma_water"))
    except (TypeError, ValueError):
        gamma_w = None
    if not gamma_w or gamma_w <= 0:
        return dict(empty, reason="Unit weight of water is blank or not positive, "
                                  "so the water has no weight to apply (Global "
                                  "parameters; main D10)")

    found = water_line_for_stage(sd, stage=stage, time=time)
    if not found["points"]:
        return dict(empty, source=found["source"], reason=found["reason"])

    ground = _as_coords(sd.get("ground_surface"))
    runs = found.get("runs")
    if runs is not None:
        # Pool by pool: each block is the water over its own stretch of ground, so
        # it ends where its boundary ends, at full depth, the way a typed block does.
        blocks = [_drop_redundant([{"X": x, "Y": y,
                                    "Normal": gamma_w * max(0.0, run["level"] - y)}
                                   for x, y in run["ground"]])
                  for run in runs]
        cut = _cut_notes(runs)
    else:
        blocks = material_above_ground_dload(LineString(ground), found["points"],
                                             gamma_w)
        cut = []
    if not blocks:
        return dict(empty, source=found["source"],
                    reason=(f"{found['source']} does not stand above the ground "
                            f"surface anywhere, so there is no water load to add"))

    ys = [y for _x, y in ground] + [y for _x, y in found["points"]]
    extent = max(ys) - min(ys)
    fence = gamma_w * POOL_MIN_DEPTH_FRAC * extent
    kept, negligible = [], []
    for blk in blocks:
        blk_peak = max(float(p["Normal"]) for p in blk)
        if blk_peak > fence:
            kept.append(blk)
        else:
            bx = [float(p["X"]) for p in blk]
            negligible.append(
                f"{blk_peak / gamma_w:.4g} deep over x = {min(bx):.6g} to {max(bx):.6g} "
                f"-- below {POOL_MIN_DEPTH_FRAC:g} of the section's {extent:.6g} "
                f"height, so it is where the water line meets the ground rather than "
                f"a pool standing on it")
    if not kept:
        return dict(empty, source=found["source"], negligible=negligible, cut=cut,
                    reason=(f"{found['source']} stands above the ground surface only "
                            f"by less than {POOL_MIN_DEPTH_FRAC:g} of the section's "
                            f"height, which is coordinate round-off rather than a pool"))

    peak = max(float(p["Normal"]) for blk in kept for p in blk)
    xs = [float(p["X"]) for blk in kept for p in blk]
    resultant = sum(block_resultant(blk) for blk in kept)
    return {"blocks": kept, "dirs": ["normal"] * len(kept),
            "source": found["source"], "peak": peak, "reach": (min(xs), max(xs)),
            "resultant": resultant, "negligible": negligible,
            "cut": cut, "reason": ""}


# ===========================================================================
# The mode, and the loads the engine derives under it
# ===========================================================================

#: The two values of ``main!D23`` (Water loads), and of ``slope_data['water_loads']``.
WATER_LOAD_MODES = ("auto", "manual")

#: Where the derivation puts its blocks, per stage. They are kept in their own
#: keys rather than appended to ``dloads`` for one reason: a derived load and a
#: load the user typed must stay tellable apart -- by the plots, which draw them
#: differently; by the double-count rule, which compares one against the other;
#: and by the writer, which saves the user's sheet and never the derivation.
DERIVED_KEYS = {1: "dloads_derived", 2: "dloads2_derived"}

#: The marker a derived model carries, so deriving twice is a no-op rather than a
#: second reservoir. It also carries the per-stage description of what was
#: derived, which is what lets a report say where the load came from.
DERIVED_META_KEY = "water_derived"


def water_loads_mode(slope_data):
    """``"auto"`` or ``"manual"`` for a model -- who supplies the water load.

    ``auto`` means the engine derives the ponded-water surface load from the
    model's own water definition at solve time, and the dloads sheets carry
    non-water loads only. ``manual`` means the load is whatever the user typed,
    which is what every template version through v21 meant and therefore what a
    model that says nothing means.
    """
    mode = (slope_data or {}).get("water_loads")
    if mode is None:
        return "manual"
    mode = str(mode).strip().lower()
    if mode not in WATER_LOAD_MODES:
        from .fileio import main_sheet_cell
        raise ValueError(
            f"Water loads is {mode!r}, which is not a mode. Expected one of: "
            f"{', '.join(WATER_LOAD_MODES)} (main {main_sheet_cell('water_loads')}).")
    return mode


def with_water_loads(slope_data, time=None):
    """The model an engine should actually solve, water loads included.

    In **manual** mode this is the caller's own model, returned unchanged and by
    identity: nothing is derived, nothing is copied, and the analysis is
    bit-identical to the one that ran before automatic water loads existed.

    In **auto** mode it is a shallow copy carrying two extra keys --
    ``dloads_derived`` and ``dloads2_derived`` (:data:`DERIVED_KEYS`) -- holding
    the ponded-water blocks derived from the water definition for stage 1 and
    stage 2, plus :data:`DERIVED_META_KEY` describing where each came from. The
    caller's model is never mutated, and the user's own ``dloads`` are passed
    through untouched: under the automatic semantics those are non-water loads,
    and a load the user typed is never removed by an engine.

    ``time`` fixes the moment a time-varying boundary level is read at. Left
    None, each stage is read at the moment it is solved for -- the staged
    transient frame's own time when one has been selected
    (``slope_data['seep_u_time']`` and ``['seep_u2_time']``, written by
    :func:`xslope.seep.select_transient_frame_u` and
    :func:`xslope.seep.stage_transient_for_drawdown`), otherwise t = 0 for stage 1
    and the ``tseep`` sheet's ``stage_2`` time for stage 2. One derivation per
    moment, so the water pressing on the slope and the pore-pressure field inside
    it can never disagree about where the pool stood.

    Calling this on a model that already carries the derivation returns it
    unchanged, so an engine may call it defensively without deriving twice.
    """
    sd = slope_data or {}
    if DERIVED_META_KEY in sd:
        return slope_data
    if water_loads_mode(sd) != "auto":
        return slope_data
    if time is None:
        time = sd.get("seep_u_time")
    out = dict(sd)
    meta = {"mode": "auto"}
    for stage in (1, 2):
        found = derive_water_loads(sd, stage=stage,
                                   time=time if stage == 1 else None)
        out[DERIVED_KEYS[stage]] = found["blocks"]
        meta[stage] = {k: found[k] for k in
                       ("source", "peak", "reach", "resultant", "negligible",
                        "cut", "reason")}
    out[DERIVED_META_KEY] = meta
    return out


def derived_blocks(slope_data, stage=1):
    """The derived water blocks a model carries for one stage (``[]`` in manual mode).

    Reads what :func:`with_water_loads` put there rather than deriving again, so a
    plot and the solve it illustrates show the same load.
    """
    return list((slope_data or {}).get(DERIVED_KEYS.get(stage, "")) or [])


def has_derived_loads(slope_data):
    """True when a model carries any derived water load, either stage."""
    return bool(derived_blocks(slope_data, 1) or derived_blocks(slope_data, 2))


# ===========================================================================
# Matching a transcribed block against the derivation
# ===========================================================================

#: How close a transcribed block must be to the derivation to count as the same
#: load. Every measure below is relative -- to the derived peak, the derived
#: resultant, and the derived reach -- so the number travels between unit systems
#: and model sizes.
#:
#: Read off the Wave 4b corpus audit rather than chosen. Across every input file
#: in the repository that carries both a transcribed water load and a derivable
#: pool -- 52 file-stages spanning piezometric lines, seepage boundary levels,
#: reservoir series and both rapid-drawdown stages -- the worst disagreement is
#: **2.4e-4**, and it is vp069, whose transcribed shoreline vertex is rounded to
#: a tenth of a foot. The median is 0: a faithful transcription and the
#: derivation agree bit for bit, because both measure the same two polylines.
#: 2% is therefore a fence at 82x the worst genuine residual, not a fitted
#: number, and nothing in the corpus sits between the two.
WATER_MATCH_TOL = 0.02


def block_resultant(block):
    """The total force per unit width of one dload block (the area under it).

    Integrated along the loaded surface, not along x, because that is where the
    pressure acts -- the two differ by sec(beta) on a sloping face.
    """
    total = 0.0
    pts = list(block or [])
    for a, b in zip(pts, pts[1:]):
        try:
            length = ((float(b["X"]) - float(a["X"])) ** 2
                      + (float(b["Y"]) - float(a["Y"])) ** 2) ** 0.5
            total += 0.5 * (float(a["Normal"]) + float(b["Normal"])) * length
        except (TypeError, ValueError, KeyError):
            continue
    return total


def _block_xs(block):
    return [float(p["X"]) for p in (block or []) if "X" in p]


def _p_at(block, x):
    """Pressure of a dload block at x, linearly interpolated, zero off its ends."""
    pts = sorted(((float(p["X"]), float(p["Normal"])) for p in (block or [])),
                 key=lambda t: t[0])
    if len(pts) < 2 or x < pts[0][0] or x > pts[-1][0]:
        return 0.0
    for (x1, p1), (x2, p2) in zip(pts, pts[1:]):
        if x1 <= x <= x2:
            if x2 == x1:
                return max(p1, p2)
            return p1 + (p2 - p1) * (x - x1) / (x2 - x1)
    return 0.0


def compare_water_block(block, derived_block):
    """How far one transcribed block is from one derived block, in three measures.

    Returns ``{"pressure", "resultant", "reach", "worst"}`` -- each a relative
    difference, and ``worst`` the largest of them. All three are checked because
    each can be right while another is wrong: two blocks can carry the same total
    force over different reaches, or the same reach at different depths.

    ``pressure`` is the largest pointwise gap between the two pressure diagrams,
    sampled at the union of both blocks' vertices (which is every point at which
    either can bend), relative to the derived peak.
    """
    du = block_resultant(derived_block)
    peak = max([abs(float(p["Normal"])) for p in (derived_block or [])] or [0.0])
    xs_d, xs_u = _block_xs(derived_block), _block_xs(block)
    if not xs_d or not xs_u or peak <= 0.0:
        return {"pressure": float("inf"), "resultant": float("inf"),
                "reach": float("inf"), "worst": float("inf")}
    span = max(xs_d) - min(xs_d)
    span = span if span > 0 else 1.0
    reach = max(abs(min(xs_u) - min(xs_d)), abs(max(xs_u) - max(xs_d))) / span
    pressure = max(abs(_p_at(block, x) - _p_at(derived_block, x))
                   for x in sorted(set(xs_d) | set(xs_u))) / peak
    resultant = abs(block_resultant(block) - du) / abs(du) if du else float("inf")
    return {"pressure": pressure, "resultant": resultant, "reach": reach,
            "worst": max(pressure, resultant, reach)}


def match_water_blocks(blocks, derived, tol=WATER_MATCH_TOL):
    """Which transcribed blocks reproduce the derivation, and how closely.

    The one piece of logic behind three consumers, so they can never disagree
    about what "this block is the reservoir" means: the auto-mode double-count
    warning (a user block that matches the derivation is the reservoir entered
    twice), the switch-to-auto remedy (the blocks it may remove are exactly the
    ones that match), and the corpus migration (same rule, applied per file).

    Each derived block is paired with its closest transcribed block, best first,
    and the pair is a match when every measure of :func:`compare_water_block` is
    within ``tol``. Nothing is matched twice.

    Returns ``{"pairs": [(i, j, measures)], "unmatched": [i, ...],
    "missing": [j, ...], "worst": float}`` -- ``i`` indexing ``blocks``, ``j``
    indexing ``derived``, ``unmatched`` the transcribed blocks that are not the
    reservoir (a surcharge, a footing: user data, never removed), and ``missing``
    the derived blocks nothing transcribed.
    """
    blocks = list(blocks or [])
    derived = list(derived or [])
    scored = []
    for j, d in enumerate(derived):
        for i, b in enumerate(blocks):
            scored.append((compare_water_block(b, d)["worst"], i, j))
    scored.sort(key=lambda t: t[0])
    pairs, used_b, used_d = [], set(), set()
    for score, i, j in scored:
        if i in used_b or j in used_d or score > tol:
            continue
        used_b.add(i)
        used_d.add(j)
        pairs.append((i, j, compare_water_block(blocks[i], derived[j])))
    pairs.sort(key=lambda t: t[0])
    return {"pairs": pairs,
            "unmatched": [i for i in range(len(blocks)) if i not in used_b],
            "missing": [j for j in range(len(derived)) if j not in used_d],
            "worst": max([p[2]["worst"] for p in pairs], default=0.0)}


# ---------------------------------------------------------------------------
# The global water table
#
# One phreatic surface per problem, independent of any material's pore-pressure
# option (the "sidecar" model). It governs unit weight — gamma_sat below it,
# moist gamma above — and the effective overburden an overburden-dependent
# pullout law reads. Base pore pressure stays with the per-material u option.
#
# Source precedence: a seepage solution's water table, the highest point in each
# column where u > 0, beats a hand-drawn piezometric line. Rapid drawdown
# deliberately keys weight to the PRE-drawdown (stage-1) surfaces, never the staged
# ones — the premise of rapid drawdown is that the soil stays saturated while the
# pore pressures fall — so only 'seep_u' and 'piezo_line' are read here, never
# their stage-2 twins.
# ---------------------------------------------------------------------------

def _mesh_outline(nodes, elements, element_types):
    """The mesh outline as corner-node edges used by exactly one element (holes
    included), and half the median corner-edge length, the sample spacing of the
    walk down a column."""
    import numpy as np
    seen = {}
    for e, t in zip(elements, element_types):
        nc = 3 if t in (3, 6) else 4
        for i in range(nc):
            a, b = int(e[i]), int(e[(i + 1) % nc])
            key = (a, b) if a < b else (b, a)
            seen[key] = seen.get(key, 0) + 1
    keys = list(seen)
    edges = np.array(keys, dtype=int)
    h = 0.5 * float(np.median(np.hypot(*(nodes[edges[:, 0]] - nodes[edges[:, 1]]).T)))
    outline = np.array([k for k in keys if seen[k] == 1], dtype=int)
    return outline, h


def _column_intervals(nodes, edges, x):
    """The y-intervals of the mesh along the vertical line at x, lowest first,
    by casting the line through the outline edges (half-open in x, so a vertex
    is counted once)."""
    import numpy as np
    x1, y1 = nodes[edges[:, 0], 0], nodes[edges[:, 0], 1]
    x2, y2 = nodes[edges[:, 1], 0], nodes[edges[:, 1], 1]
    lo, hi = np.minimum(x1, x2), np.maximum(x1, x2)
    hit = (lo <= x) & (x < hi)
    if not hit.any():
        return []
    t = (x - x1[hit]) / (x2[hit] - x1[hit])
    ys = np.sort(y1[hit] + t * (y2[hit] - y1[hit]))
    if len(ys) % 2:                      # degenerate outline: one span
        return [(float(ys[0]), float(ys[-1]))]
    return [(float(ys[i]), float(ys[i + 1])) for i in range(0, len(ys), 2)
            if ys[i + 1] - ys[i] > 0]


def seep_water_table_profile(slope_data):
    """(xs, ys) sample of the water table of the model's seepage solution, or
    None when the model carries no seepage field.

    The water table in each of 201 columns across the mesh is the highest point
    at which the field is positive, found by walking the column down from the
    top of the mesh AT THAT x and bisecting the first dry-to-wet step. A column
    wet at its top reads the mesh top there (the soil is saturated to the
    ground; ponded water above it is a surface load), one with no positive
    pressure reads the mesh bottom there. Suction (u < 0) and a clamped field
    (u = 0 above the water table) are both dry, so an imported solution with no
    unsaturated zone reads its water table to within one element, the most its
    nodal values can say. Soil below the water table is weighed saturated even
    where the field turns negative again underneath (a perched zone): one surface
    per column is all the weight split carries.

    Cached on ``slope_data['_water_table_profile']`` against the identity of the
    field and the mesh it was read from, so a model whose ``seep_u`` is replaced
    (another frame, another boundary set, a re-solve) is read again. The slice
    generator and the reinforcement pullout law ask for the same surface, and
    reading a finite element field 201 times is not something to repeat per trial
    surface.
    """
    import numpy as np
    from .mesh import interpolate_at_point

    mesh = slope_data.get('mesh')
    seep_u = slope_data.get('seep_u')
    if mesh is None or seep_u is None:
        return None
    cache = slope_data.get('_water_table_profile')
    if cache is not None and cache[0] is seep_u and cache[1] is mesh:
        return cache[2]

    u_nodes = np.asarray(seep_u, dtype=float)
    nodes = np.asarray(mesh['nodes'], dtype=float)
    edges, h = _mesh_outline(nodes, np.asarray(mesh['elements']),
                             np.asarray(mesh['element_types']))

    def _u(x, y):
        val, found = interpolate_at_point(mesh['nodes'], mesh['elements'],
                                          mesh['element_types'], u_nodes, (x, y),
                                          return_found=True, signed=True)
        return val if found else np.nan

    x_min, x_max = nodes[:, 0].min(), nodes[:, 0].max()
    xs_grid = np.linspace(x_min, x_max, 201)
    nudge = 1e-6 * (x_max - x_min)
    wt = np.full(xs_grid.shape, np.nan)
    for k, xg in enumerate(xs_grid):
        x = min(max(xg, x_min + nudge), x_max - nudge)
        spans = _column_intervals(nodes, edges, x)
        if not spans:
            continue
        wt[k] = spans[0][0]                       # dry all the way down
        for y_bot, y_top in reversed(spans):      # top span first
            eps = 1e-6 * (y_top - y_bot)
            n = max(3, int(np.ceil((y_top - y_bot) / h)) + 1)
            ys = np.linspace(y_top - eps, y_bot + eps, n)
            us = np.array([_u(x, y) for y in ys])
            wet = np.where(us > 0)[0]
            if len(wet) == 0:
                continue
            j = wet[0]
            if j == 0:
                wt[k] = y_top                     # wet at the top of the span
                break
            lo, hi = ys[j], ys[j - 1]             # lo wet, hi dry
            for _ in range(25):
                mid = 0.5 * (lo + hi)
                if _u(x, mid) > 0:
                    lo = mid
                else:
                    hi = mid
            wt[k] = 0.5 * (lo + hi)
            break
    slope_data['_water_table_profile'] = (seep_u, mesh, (xs_grid, wt))
    return xs_grid, wt


def water_table_source(slope_data):
    """Which surface this model's water table is read from, and the samples to
    read it from: ``('seep', (xs, ys))``, ``('piezo', (xs, ys))``, or
    ``(None, None)`` when the model defines no water table at all.

    ONE water table per problem, and this is the one place its source is chosen.
    The seepage solution's water table wins over a hand-drawn piezometric line
    whenever the model carries one; the choice is independent of any material's
    pore-pressure option, because the water table governs unit weight while the u
    option governs pore pressure. Both engines call it — the limit equilibrium
    slicer to split each slice's weight, the finite element engine to split the
    gravity load and the overburden — so the two can never disagree about where
    the water table is.

    The x samples come back sorted ascending, ready for ``np.interp``.
    """
    import numpy as np
    prof = seep_water_table_profile(slope_data)
    if prof is not None:
        return 'seep', prof
    piezo = slope_data.get('piezo_line') or []
    if len(piezo) >= 2:
        pts = np.asarray(piezo, dtype=float)
        order = np.argsort(pts[:, 0])
        return 'piezo', (pts[order, 0], pts[order, 1])
    return None, None


def water_table_y(slope_data, x):
    """Water-table elevation at x (scalar or array), NaN where the model does
    not define one there.

    Follows the precedence in :func:`water_table_source`: the seepage solution's
    water table first, the piezometric line second. Off the ends of a
    piezometric line the answer is NaN rather than the nearest endpoint, so a
    column outside the line's own extent is treated as undefined instead of
    silently flooded or drained.
    """
    import numpy as np
    x = np.asarray(x, dtype=float)
    kind, src = water_table_source(slope_data)
    if kind == 'seep':
        xs_grid, wt = src
        return np.interp(x, xs_grid, wt)
    if kind == 'piezo':
        xs, ys = src
        return np.interp(x, xs, ys, left=np.nan, right=np.nan)
    return np.full(x.shape, np.nan)
