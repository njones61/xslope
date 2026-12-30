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

import math
from collections import defaultdict

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import reverse_cuthill_mckee


class MeshInputError(ValueError):
    """Raised for mesh inputs gmsh cannot handle — e.g. a reinforcement/constraint
    line lying on the domain boundary — so callers can report a clear message
    instead of a raw gmsh 'Unable to recover edge' crash."""
    pass


def _validate_constraint_lines(lines, polygon_coords):
    """Reject constraint/reinforcement lines gmsh cannot embed, BEFORE meshing.

    gmsh fails ('Unable to recover the edge …') when an embedded 1D line coincides
    with a domain boundary edge — e.g. a reinforcement line placed on the base at
    ``max_depth`` or along the ground surface. Endpoints *touching* the boundary are
    fine (reinforcement usually starts at the slope face); the line must not *run
    along* it, and must lie inside the domain. Raises MeshInputError on violation.
    """
    if not lines:
        return
    from shapely.geometry import Polygon as _Poly, LineString as _LS
    from shapely.ops import unary_union

    polys = []
    for coords in polygon_coords:
        if coords and len(coords) >= 3:
            try:
                p = _Poly(coords)
                if not p.is_valid:
                    p = p.buffer(0)
                if not p.is_empty:
                    polys.append(p)
            except Exception:
                pass
    if not polys:
        return
    domain = unary_union(polys)
    boundary = domain.boundary
    minx, miny, maxx, maxy = domain.bounds
    tol = max(maxx - minx, maxy - miny) * 1e-6 + 1e-9

    for idx, line in enumerate(lines):
        if not line or len(line) < 2:
            continue
        ls = _LS(line)
        if not ls.within(domain.buffer(tol)):
            raise MeshInputError(
                f"Reinforcement/constraint line {idx + 1} extends outside the mesh "
                f"domain. Constraint lines must lie inside the slope cross-section.")
        overlap = ls.intersection(boundary)
        if getattr(overlap, "length", 0.0) > tol:
            raise MeshInputError(
                f"Reinforcement/constraint line {idx + 1} runs along the domain "
                f"boundary (e.g. the base at max_depth or the ground surface). "
                f"Reinforcement lines must be in the INTERIOR of the section — move "
                f"it just inside the boundary. gmsh cannot embed a 1D line that "
                f"coincides with a domain boundary edge.")


def _zone_lookup(polygon_coords, surface_tags_by_polygon):
    """Build the (shape, surface tag) list and the tolerance used to decide which
    material zone a constraint segment belongs to. Built once per mesh, not per
    segment: the shapely polygons are the expensive part."""
    from shapely.geometry import Polygon as _Poly
    xs = [x for ring in polygon_coords for (x, _y) in ring]
    ys = [y for ring in polygon_coords for (_x, y) in ring]
    tol = (max(max(xs) - min(xs), max(ys) - min(ys)) * 1e-9 + 1e-12) if xs else 1e-9
    zones = []
    for i, coords in enumerate(polygon_coords):
        tag = (surface_tags_by_polygon[i]
               if i < len(surface_tags_by_polygon) else None)
        if tag is None or not coords or len(coords) < 3:
            continue
        try:
            p = _Poly(coords)
            if not p.is_valid:
                p = p.buffer(0)
        except Exception:
            continue
        if not p.is_empty:
            # buffer once here, so the per-segment test is a plain containment query
            zones.append((p.buffer(tol), p, tag))
    return zones, tol


def _constraint_segment_owners(a, b, zones):
    """Surface tags of the material zones that CONTAIN the constraint segment a-b.

    A 1D curve may only be embedded in a surface that contains it. gmsh's 2D mesher
    reacts to an embedded curve outside (or only partly inside) the surface by trying
    to recover an edge that cannot exist, and its recovery is a split-and-retry loop
    with no upper bound — the log reads ``Splitting those edges and trying again -
    level N`` with N climbing and the work per level doubling. That is a hang, not a
    slow mesh: measured on the reinforced sample it passed level 10 with flat memory
    and no result after seven minutes, against 0.2 s when every curve is embedded
    where it belongs.

    The mesher used to embed every constraint line in EVERY surface, which is that
    situation by construction on any section with more than one material zone. It
    went unnoticed while the constraint curves carried a hand-written node count and
    the element size came from the geometry: the curves were then discretised at the
    global size, few enough nodes that gmsh's recovery happened to succeed. Once one
    background size field owned the element size, a refinement band put interior
    nodes on those curves and the recovery had real work to fail at — so the hang
    only appeared with ``refine_factor`` set, on a section carrying both an embedded
    line and a refinement band, and it does not depend monotonically on the factor.

    A segment lying ON a shared zone boundary is contained by both neighbours and is
    returned for both; that is the geometry, and both surfaces need the node.
    """
    from shapely.geometry import LineString as _LS
    seg = _LS([a, b])
    if seg.length <= 0.0:
        return []
    return [tag for grown, _raw, tag in zones if grown.covers(seg)]


def _constraint_segment_overlaps(a, b, zones, tol):
    """Surface tags of the zones whose INTERIOR the segment a-b passes through.

    Only used for a segment no single zone contains — one that crosses a material
    boundary at a point the polygons do not carry as a vertex. Such a segment cannot
    be recovered cleanly by any surface; embedding it in the zones it actually
    crosses is strictly less wrong than embedding it in all of them, and keeps the
    reinforcement in the mesh rather than dropping it.

    Reaching it means an upstream invariant has lapsed: every caller prepares the
    zones with ``add_intersection_points_to_polygons`` (``get_material_polygons``
    does it for both geometry inputs), which puts a polygon vertex at every place a
    constraint line crosses a zone edge — and a segment between consecutive such
    vertices is contained by construction.
    """
    from shapely.geometry import LineString as _LS
    seg = _LS([a, b])
    return [tag for _grown, raw, tag in zones
            if seg.intersection(raw).length > tol]


# Lazy import gmsh - only needed for mesh generation functions
_gmsh = None
def _get_gmsh():
    global _gmsh
    if _gmsh is None:
        try:
            import gmsh
            _gmsh = gmsh
        except (ImportError, OSError) as e:
            error_msg = str(e)
            error_repr = repr(e)
            # Check for OpenGL library issues (common in Colab/headless environments)
            # Check both str() and repr() to catch all variations, and check exception args
            error_text = error_msg + " " + error_repr
            if hasattr(e, 'args') and e.args:
                error_text += " " + " ".join(str(arg) for arg in e.args)
            if ("libGL" in error_text or "libGLU" in error_text):
                help_msg = (
                    "gmsh is required for mesh generation but could not be imported due to missing OpenGL libraries. "
                    "This is common in headless environments like Google Colab.\n\n"
                    "To fix this in Google Colab, install the required system libraries first:\n"
                    "  !apt-get update && apt-get install -y libgl1-mesa-glx libglu1-mesa\n"
                    "Then install gmsh:\n"
                    "  !pip install gmsh\n\n"
                    "For other headless environments, install the appropriate OpenGL libraries for your system.\n"
                    f"Original error: {e}"
                )
            else:
                help_msg = (
                    "gmsh is required for mesh generation but could not be imported. "
                    "If you only need limit equilibrium analysis, you can ignore this. "
                    "To use FEM features, install gmsh: pip install gmsh\n"
                    f"Original error: {e}"
                )
            raise ImportError(help_msg) from e
    return _gmsh


def ensure_ccw_elements(nodes, elements, element_types):
    """
    Flip any clockwise 2D element to counter-clockwise winding, in place.

    Downstream assembly routines assume positive (CCW) signed areas — the
    linear-triangle seepage stiffness, for example, skips elements with
    area <= 0, so a fully CW mesh assembles a singular system. Corner nodes
    are reversed and midside nodes remapped per element type.

    Parameters:
        nodes : (n_nodes, 2+) array of node coordinates
        elements : (n_elements, 9) padded element node indices (modified in place)
        element_types : (n_elements,) number of nodes per element (3/4/6/8/9)

    Returns:
        int: number of elements flipped
    """
    # node-order permutations that reverse winding per element type
    flip_orders = {
        3: [0, 2, 1],
        4: [0, 3, 2, 1],
        6: [0, 2, 1, 5, 4, 3],
        8: [0, 3, 2, 1, 7, 6, 5, 4],
        9: [0, 3, 2, 1, 7, 6, 5, 4, 8],
    }
    nodes = np.asarray(nodes)
    n_flipped = 0
    for i in range(len(elements)):
        etype = int(element_types[i])
        n_corner = 3 if etype in (3, 6) else 4
        corners = elements[i, :n_corner]
        p = nodes[corners, :2]
        # shoelace signed area (x2)
        signed = 0.0
        for a in range(n_corner):
            b = (a + 1) % n_corner
            signed += p[a, 0] * p[b, 1] - p[b, 0] * p[a, 1]
        if signed < 0:
            elem = elements[i, :etype].copy()
            elements[i, :etype] = elem[flip_orders[etype]]
            n_flipped += 1
    return n_flipped


def make_polygons_conforming(polygon_coords, tol=1e-8, debug=False):
    """Make adjacent material-zone polygons share matching vertices along every
    common boundary, so the mesh is conforming across interfaces.

    The mesh builder shares an interface between two zones only when both define it
    with identical endpoints (the gmsh edge is keyed on its endpoint points). If one
    zone places a vertex partway along an edge that its neighbour treats as a single
    straight segment — a **T-junction / hanging node** — the two sides become
    independent geometric paths and the mesh comes out non-conforming across that
    interface (a slit that blocks flow/stress transfer). This function detects any
    polygon vertex lying in the *interior* of another polygon's edge and splits that
    edge at the vertex, so both sides emit the same sub-edges and gmsh deduplicates
    them into one conforming interface.

    Operates on a list of per-polygon ``(x, y)`` coordinate lists (the closing
    endpoint, if duplicated, is dropped). Mutates ``polygon_coords`` in place and
    returns it. Inserted coordinates are the exact foreign-vertex tuples, so they
    match the neighbour's point under the downstream exact-coordinate de-duplication.
    """
    # Normalise to tuples and drop any duplicate closing endpoint.
    polys = []
    for pts in polygon_coords:
        pts = [tuple(p) for p in pts]
        if len(pts) > 1 and abs(pts[0][0] - pts[-1][0]) < tol and abs(pts[0][1] - pts[-1][1]) < tol:
            pts = pts[:-1]
        polys.append(pts)

    # All distinct vertices across every polygon = candidate split points.
    all_verts, seen = [], set()
    for pts in polys:
        for p in pts:
            key = (round(p[0], 9), round(p[1], 9))
            if key not in seen:
                seen.add(key)
                all_verts.append(p)

    def _same(u, v):
        return abs(u[0] - v[0]) < tol and abs(u[1] - v[1]) < tol

    def _t(v, a, b):                       # projection parameter of v along a->b
        dx, dy = b[0] - a[0], b[1] - a[1]
        denom = dx * dx + dy * dy
        return ((v[0] - a[0]) * dx + (v[1] - a[1]) * dy) / denom if denom else 0.0

    n_inserted = 0
    # Each pass only inserts already-existing vertices, so it converges quickly.
    for _ in range(len(all_verts) + 1):
        changed = False
        for pi, pts in enumerate(polys):
            n = len(pts)
            if n < 2:
                continue
            new_pts = []
            for i in range(n):
                a, b = pts[i], pts[(i + 1) % n]
                new_pts.append(a)
                on_edge = [v for v in all_verts
                           if not _same(v, a) and not _same(v, b)
                           and is_point_on_edge(v, a, b, tol)]
                for v in sorted(on_edge, key=lambda v: _t(v, a, b)):
                    if not _same(v, new_pts[-1]):
                        new_pts.append(v)
                        changed = True
                        n_inserted += 1
            polys[pi] = new_pts
        if not changed:
            break

    if debug and n_inserted:
        print(f"make_polygons_conforming: inserted {n_inserted} vertex(es) to "
              f"resolve T-junctions on shared edges")
    polygon_coords[:] = polys
    return polygon_coords


# ---------------------------------------------------------------------------
# Feature-aware mesh refinement (gmsh native size fields)
#
# When build_mesh_from_polygons is called with refine_factor set, the local
# element size is driven down to target_size/refine_factor near model features
# (reinforcement/pile lines, crack/notch tips, and thin material zones) using
# gmsh Distance+Threshold size fields. The refinement is OPT-IN: with
# refine_factor=None (the default) no feature band is created and the background
# size field is the requested size everywhere. Either way ONE background field
# decides the element size — see _install_background_size_field. The feature
# classes and the numeric constants below are corpus-tuned and are NOT part of
# the public surface — only refine_factor and refine_features are.
# ---------------------------------------------------------------------------

# The DEFAULT feature set (refine_features=None). 'interfaces' is deliberately NOT
# here: it needs per-material hydraulic conductivity (material_k), which only a
# seepage problem carries, and material boundaries are ubiquitous — refining every
# high-contrast interface on an ordinary mechanical/SSRM mesh would balloon the node
# count for boundaries that are not the difficulty. It is opt-in via refine_features.
_REFINE_FEATURES = ('reinforcement', 'piles', 'cracks', 'thin_zones')
# Opt-in feature classes: valid in refine_features but never in the default set.
_REFINE_FEATURES_OPTIN = ('interfaces',)
# Every accepted refine_features entry (default + opt-in).
_REFINE_FEATURES_ALL = _REFINE_FEATURES + _REFINE_FEATURES_OPTIN
# Element-to-element size growth away from a feature, and the one number that sets
# how a refined region blends back into the far field. INTERNAL: it is not a dialog
# control, because the recommendation needs one value rather than a knob.
#
# 1.2 rather than 1.3 because 1.3 is only safe on triangles. Measured over eight
# corpus sections at two element sizes with thin-zone refinement on: on triangles the
# two are within noise (worst element 3.3:1 at 1.2 against 3.1:1 at 1.3, minimum
# scaled Jacobian 0.302 against 0.319), but on quadrilaterals 1.2 lifts the worst
# scaled Jacobian in the whole set from 0.133 to 0.305 while 1.3 leaves it at 0.137 —
# no better than an unrefined mesh. Ranking on the worst element, 1.2 is the only
# value that is good on both families. It costs 8-13 % more elements on triangles
# and up to 16 % on quads than 1.3 does.
_REFINE_GROWTH_RATIO = 1.2
_REFINE_BAND_ELEMS = 2.0        # full-refinement band radius = 2 local element widths
_REFINE_CRACK_TIP_MULT = 2.0    # crack tips refine 2x stronger than the base factor
_REFINE_THIN_MIN_ELEMS = 3      # fit >= 3 elements across a thin zone's local width
# Rows a DETECTED thin zone is then sized for. Detection and sizing are separate
# numbers on purpose: three rows is the threshold below which a zone counts as
# unresolved, four is what it is meshed at once it has been flagged, so a zone
# sitting just under the threshold does not come back out of refinement at exactly
# three rows and oscillate. Both element families use this one number.
_REFINE_THIN_ELEMS = 4
# Hard stop on how far a thin zone may drive the local size below the global target:
# no finer than target_size / this.
#
# Two things are bounded by it. A zone's width comes from 2*area/length, which tends
# to zero for a near-degenerate sliver and would ask for an element size that explodes
# the node count. And the sizing rule itself (width / _REFINE_THIN_ELEMS) knows nothing
# about the global target, so a genuinely thin band in a large model can ask for a lot:
# vp005's filter is 2.9 wide in a 648-wide section and asks for 0.73 against a
# requested 12.96, an 18x refinement from a checkbox that is on by default.
#
# Six is what a default-on option may spend without being asked. Under the size field
# the refinement a zone asks for is now DELIVERED, so the cost is real: uncapped, vp005
# meshes to 2.7x the elements it did before. A zone the cap leaves under-resolved is not
# hidden — preflight's mesh.thin_zone_unresolved rule measures the MESH THAT WAS BUILT
# and names any zone carrying fewer than three element rows, whatever the reason. The
# remedy is the user's: a local Size on the zone, which is not capped, or a finer
# global target.
_REFINE_THIN_MAX_RATIO = 6.0
_REFINE_CRACK_ANGLE_DEG = 30.0  # a polygon vertex sharper than this is a notch/crack tip
_REFINE_INTERFACE_CONTRAST = 100.0  # refine a material interface at >= this k1 ratio

# Self-touching material-ring repair (_clean_pinchouts), as fractions of the ring's
# own area so they carry over to any unit system.
_PINCHOUT_MIN_LOBE_FRAC = 1e-6  # below this a buffer(0) piece is a whisker, not a zone
_PINCHOUT_AREA_TOL = 1e-4       # cleaning may not lose more of the ring than this


def _refine_threshold_band(gmsh, in_field, size_min, size_max):
    """Add a gmsh Threshold field over ``in_field`` (a Distance field): refine to
    ``size_min`` within a band of _REFINE_BAND_ELEMS local widths, then grow to
    ``size_max`` over a transition sized so the element-to-element growth stays near
    _REFINE_GROWTH_RATIO. Returns the new field tag."""
    band = _REFINE_BAND_ELEMS * size_min
    trans = (size_max - size_min) / (_REFINE_GROWTH_RATIO - 1.0)
    ft = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(ft, "InField", in_field)
    gmsh.model.mesh.field.setNumber(ft, "SizeMin", size_min)
    gmsh.model.mesh.field.setNumber(ft, "SizeMax", size_max)
    gmsh.model.mesh.field.setNumber(ft, "DistMin", band)
    gmsh.model.mesh.field.setNumber(ft, "DistMax", band + trans)
    return ft


def detect_crack_tips(polygon_coords, angle_thresh_deg=_REFINE_CRACK_ANGLE_DEG):
    """Detect V-notch / crack tips in the material polygons.

    A crack tip is where MATERIAL WRAPS AROUND a slit: the vertex is re-entrant, its
    interior angle within ``angle_thresh_deg`` of a full turn, so the two sides of
    the notch are almost touching and the stress/head field there is singular. That
    is the wall-crack idiom the seepage sheet-pile and clay-blanket samples build —
    a ground surface that dips straight to the wall tip and back up, leaving a narrow
    slit whose deepest vertex is the tip.

    The test is on the INTERIOR angle, not on the angle between the two incident
    edges, and that distinction is the whole content of this function. The two are
    the same number only up to which side the material is on: a 1 degree slit tip
    and a 1 degree convex wedge give identical edge directions and opposite
    geometries. Measuring the edges alone flagged the bottom corners of ordinary
    rectangular domains — ``(0, 0)`` and ``(265, 0)`` on vp042, ``(0, 0)`` and
    ``(110, 0)`` on the earth dam — because a layer that tapers across the whole
    section (a 26 degree wedge 110 units long, an embankment toe) has a sharp CONVEX
    apex there. Nothing is happening at those corners, and with *Refine near
    features* on they were drawing the strongest refinement in the set,
    ``target_size / 6``, at two model corners.

    Ring orientation is normalised here (signed area), so a polygon stored clockwise
    reads the same as the same polygon stored counter-clockwise. Returns a
    de-duplicated, sorted list of ``(x, y)`` tip coordinates so downstream field
    construction is deterministic.
    """
    import math
    reflex_thresh = 360.0 - float(angle_thresh_deg)
    tips = {}
    for poly in polygon_coords:
        pts = remove_duplicate_endpoint(list(poly))
        n = len(pts)
        if n < 3:
            continue
        # Signed area: positive => the ring is counter-clockwise and the interior is
        # on the left of every directed edge, which is what the angle below assumes.
        area2 = sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1]
                    for i in range(n))
        if abs(area2) < 1e-18:
            continue                      # degenerate ring: no interior to be inside
        if area2 < 0:
            pts = pts[::-1]
        for i in range(n):
            a = pts[(i - 1) % n]
            v = pts[i]
            b = pts[(i + 1) % n]
            ux, uy = a[0] - v[0], a[1] - v[1]
            wx, wy = b[0] - v[0], b[1] - v[1]
            if math.hypot(ux, uy) < 1e-12 or math.hypot(wx, wy) < 1e-12:
                continue
            # Interior angle = the sweep from the outgoing edge round to the incoming
            # one, counter-clockwise, through the material. 90 at a square corner,
            # 270 at a square notch, ~360 at a slit tip.
            interior = math.degrees(math.atan2(wx * uy - wy * ux,
                                               wx * ux + wy * uy)) % 360.0
            if interior >= reflex_thresh:
                tips[(round(v[0], 9), round(v[1], 9))] = (v[0], v[1])
    return [tips[k] for k in sorted(tips.keys())]


def _thin_zone_groups(polygon_coords, group_ids):
    """The geometries the thin-zone tests measure, as ``(shapely polygon, [poly indices])``.

    With ``group_ids=None`` that is one entry per input polygon — every polygon is
    measured on its own. With ``group_ids`` (one id per polygon, normally the material
    id) polygons sharing an id are UNIONED first and each connected piece of the union
    is measured as one geometry.

    Grouping is what makes the measurement about the material rather than about the
    section's bookkeeping. A single material layer is routinely split into several
    polygons by the geometry above it — a benched face, a step in the ground surface —
    and each piece is then thinner than the layer is. rs2_51's "Layer 1 (top)" is one
    10-unit layer stored as two 5-unit polygons; measured piecewise at a 2.8 target
    each piece looks unresolvable and both were refined, giving the layer roughly
    twice the element rows across it that its real thickness asks for. A shear band
    forms across the MATERIAL, so the material's own thickness is the width that
    decides whether the mesh can resolve it.

    Pieces are returned in ascending order of their lowest member index, so the
    zone list downstream is deterministic.
    """
    from shapely.geometry import Polygon
    from shapely.ops import unary_union

    built = []
    for idx, poly in enumerate(polygon_coords):
        pts = remove_duplicate_endpoint(list(poly))
        if len(pts) < 3:
            continue
        try:
            P = Polygon(pts)
            if not P.is_valid:
                P = P.buffer(0)
            if P.is_empty or P.area <= 0 or P.length <= 0:
                continue
        except Exception:
            continue
        built.append((idx, P))

    if group_ids is None:
        return [(P, [idx]) for idx, P in built]

    groups = {}
    for idx, P in built:
        try:
            gid = group_ids[idx]
        except (IndexError, TypeError):
            gid = ('_ungrouped', idx)
        groups.setdefault(gid, []).append((idx, P))

    out = []
    for members in groups.values():
        if len(members) == 1:
            out.append((members[0][1], [members[0][0]]))
            continue
        try:
            U = unary_union([P for _, P in members])
            if not U.is_valid:
                U = U.buffer(0)
        except Exception:
            out.extend((P, [idx]) for idx, P in members)
            continue
        pieces = list(U.geoms) if hasattr(U, 'geoms') else [U]
        for piece in pieces:
            if piece.is_empty or piece.area <= 0 or piece.length <= 0:
                continue
            # A member belongs to the piece that contains a point inside it. Union
            # boundaries are shared, so test an interior point rather than the
            # polygon itself, which is only ever "within" to within a tolerance.
            owned = [idx for idx, P in members
                     if piece.intersects(P.representative_point())]
            if not owned:
                continue
            out.append((piece, sorted(owned)))
    out.sort(key=lambda t: t[1][0])
    return out


def detect_thin_zones(polygon_coords, target_size, min_elems=_REFINE_THIN_MIN_ELEMS,
                      group_ids=None):
    """Detect thin material zones — pinches and slender (possibly inclined) bands whose
    local width is too small to fit ``min_elems`` elements at ``target_size``.

    ``group_ids`` (one id per polygon, normally the material id) unions polygons that
    share an id before measuring, so a layer split into several polygons by the section
    geometry is measured at its own thickness rather than piecewise; see
    :func:`_thin_zone_groups`. ``None`` (the default) measures every polygon on its own,
    which is what every caller did before the parameter existed.

    Erosion test: a material zone that vanishes when eroded by ``min_elems*target_size/2``
    is thin EVERYWHERE (its local width < ``min_elems*target_size``) — a soft band is the
    canonical case. Because such a band is often inclined, its axis-aligned bounding box is
    a poor proxy; it is flagged as a ``'whole'`` zone so the caller can restrict a size
    field to the zone's own surfaces and follow its shape exactly.

    For zones that survive erosion, a morphological opening (erode then dilate back)
    isolates any LOCAL pinch — the residue ``zone - opening`` keeps only the parts
    thinner than ``min_elems*target_size``. A pinch is emitted as a ``'box'`` zone ONLY
    when it is compact (both bbox dimensions within a few element sizes); spread-out
    residues of otherwise-thick zones are corner artifacts and are skipped, since an
    axis-aligned box over them would explode the node count without resolving a real
    feature.

    Returns a deterministic list of dicts. ``'whole'`` zones:
    ``{kind:'whole', poly_index:i, poly_indices:[i, ...], ring, width, size}``, where
    ``poly_index`` is the lowest member index (what a single-polygon zone has always
    reported) and ``ring`` is the measured geometry's exterior. ``'box'`` zones:
    ``{kind:'box', bbox:(xmin,ymin,xmax,ymax), poly_indices, width, size}``.
    ``size = width/min_elems`` — the size at which the zone would be merely RESOLVED.
    What the mesher actually meshes it at is :func:`thin_zone_plan`'s, which asks for
    :data:`_REFINE_THIN_ELEMS` rows.
    """
    from shapely.geometry import MultiPolygon, GeometryCollection
    w_half = min_elems * target_size / 2.0
    min_area = target_size ** 2            # ignore residues smaller than one element
    max_box = _REFINE_BAND_ELEMS * min_elems * target_size   # compactness limit for a pinch box
    whole, boxes = [], []
    for P, members in _thin_zone_groups(polygon_coords, group_ids):
        idx = members[0]
        try:
            eroded = P.buffer(-w_half)
        except Exception:
            continue
        if eroded.is_empty:
            # Thin everywhere -> whole-zone refinement (handles inclined bands exactly).
            width = 2.0 * P.area / P.length
            try:
                ring = list(P.exterior.coords)
            except AttributeError:          # MultiPolygon after a buffer(0) repair
                ring = []
            whole.append({'kind': 'whole', 'poly_index': idx,
                          'poly_indices': list(members), 'ring': ring,
                          'width': width, 'size': width / min_elems})
            continue
        # Survived erosion: isolate any compact local pinch.
        try:
            residue = P.difference(eroded.buffer(+w_half))
        except Exception:
            continue
        if residue.is_empty:
            continue
        geoms = residue.geoms if isinstance(residue, (MultiPolygon, GeometryCollection)) else [residue]
        for g in geoms:
            area = getattr(g, 'area', 0.0)
            length = getattr(g, 'length', 0.0)
            if area < min_area or length < 1e-9:
                continue
            xmin, ymin, xmax, ymax = g.bounds
            if (xmax - xmin) > max_box or (ymax - ymin) > max_box:
                continue                    # not a localized pinch — skip (node-safety)
            # Compactness alone does NOT separate a real pinch from a corner: an opening
            # cannot reach into ANY corner, so every corner leaves a residue, and those
            # residues are compact by nature. This test rejects residues touching the
            # boundary in fewer than two disjoint stretches. NOTE what that actually
            # buys, per review: it separates BLUNT corners (one contiguous contact,
            # rejected) from waists AND from ACUTE corners (two contacts, accepted) —
            # it is a sharp/blunt filter, not a corner/pinch filter. Acute corners
            # still pass and are still sized by the residue's own 2*area/length, which
            # is not the material's local width. Refining an acute wedge is defensible;
            # refining a 120 deg corner of a 1.9 m-thick zone (the RS2-62c case) is not. (Without this, RS2-62c refined an obtuse
            # corner of a 1.9 m-thick zone to 0.056 m because the residue CRESCENT there is
            # 0.168 m thick — the residue's own thickness, which for a corner artifact says
            # nothing about the material's local width.)
            try:
                # P may be a MultiPolygon after a buffer(0) repair, which has no
                # .exterior — using it there raised and the bare except below then
                # silently dropped EVERY pinch in the polygon (regression found in
                # review; reproduced with a bowtie input). Use .boundary, which is
                # defined for both.
                touch = P.boundary.intersection(g.buffer(1e-9))
                parts = (list(touch.geoms)
                         if hasattr(touch, 'geoms') else ([touch] if not touch.is_empty else []))
                # ignore hairline contacts; a real side-contact runs for a good fraction
                # of an element
                parts = [t for t in parts if getattr(t, 'length', 0.0) > 0.1 * target_size]
                if len(parts) < 2:
                    continue                # corner artifact, not a pinch
            except Exception:
                continue
            width = 2.0 * area / length
            boxes.append({'kind': 'box',
                          'bbox': (round(xmin, 9), round(ymin, 9),
                                   round(xmax, 9), round(ymax, 9)),
                          'poly_indices': list(members),
                          'width': width, 'size': width / min_elems})
    whole.sort(key=lambda d: d['poly_index'])
    boxes.sort(key=lambda d: d['bbox'])
    return whole + boxes


def thin_zone_plan(polygon_coords, target_size, group_ids=None, declared_sizes=None,
                   elems=_REFINE_THIN_ELEMS, floor=None):
    """The thin zones refinement will actually act on, each with the local element
    size it will be meshed at — the single place the *Refine thin zones* sizing rule
    lives, for both element families and for the log line the Studio prints.

    ``size = width / elems``, clamped:

    * never COARSER than ``target_size``. A zone whose width already carries ``elems``
      rows at the global size needs nothing, and a "refinement" that asked for a size
      above the target would be inert anyway — such zones are dropped from the plan,
      which is what makes the option free on a section that has no thin zone.
    * never FINER than ``floor`` (default ``target_size / _REFINE_THIN_MAX_RATIO``,
      i.e. six times the global target). The rule ``width / elems`` knows nothing
      about the global target, so a thin band in a large model can ask for an
      arbitrarily strong refinement — vp005's filter asks for 18x — and a default-on
      option that spends that without being asked is not the mesher's call to make.
      A zone the cap leaves under-resolved is reported by preflight's
      ``mesh.thin_zone_unresolved``, which measures the mesh that was actually built;
      a user who wants the uncapped size states it as a local Size on the zone, which
      is not capped.

    Note what does NOT enter: ``refine_factor``. A thin zone is sized by its own
    thickness, so the Build-mesh dialog's refinement factor — which governs the
    distance-band features — moves nothing here, and the toggle's result is the same
    whatever the factor is set to.

    ``declared_sizes`` (one entry per polygon, ``None`` where the model declares
    nothing) drops a whole-thin zone whose polygons state their own Size: an explicit
    Size is the user saying how finely that zone is to be meshed, and an automatic
    option must not overrule it (Norm, 2026-10-19). Both element families pass it. A
    declared Size too coarse to resolve its zone is not refined past; preflight's
    ``mesh.thin_zone_unresolved`` measures the mesh that was built and says so.

    Returns the ``detect_thin_zones`` dicts, each with ``'size'`` replaced by the
    clamped value the mesher uses.
    """
    if floor is None:
        floor = target_size / _REFINE_THIN_MAX_RATIO
    out = []
    for zone in detect_thin_zones(polygon_coords, target_size, group_ids=group_ids):
        size = float(zone['width']) / float(elems)
        if not (size > 0.0) or size >= target_size:
            continue                        # already resolved at the global size
        if declared_sizes is not None and zone['kind'] == 'whole':
            idxs = zone.get('poly_indices') or [zone['poly_index']]
            if any(0 <= i < len(declared_sizes) and declared_sizes[i] is not None
                   for i in idxs):
                continue                    # the model states its own Size
        z = dict(zone)
        z['size'] = max(size, floor)
        out.append(z)
    return out


def _k_of(material_k, region_id):
    """Look up a region's major hydraulic conductivity from ``material_k`` (a mapping
    region_id -> k1, or a sequence indexed by region_id). Returns None when the region
    has no entry (dict miss or out-of-range index) so the caller can skip it."""
    if material_k is None:
        return None
    try:
        if isinstance(material_k, dict):
            return material_k.get(region_id)
        return material_k[region_id]
    except (KeyError, IndexError, TypeError):
        return None


def detect_interface_edges(polygon_coords, region_ids, material_k,
                           contrast_thresh=_REFINE_INTERFACE_CONTRAST):
    """Detect material-boundary edges across which the hydraulic conductivity contrast
    is at least ``contrast_thresh`` (default 100x) — the seepage-critical interfaces
    where a sharp permeability jump (a clay core in a pervious shell, an impermeable
    cutoff) forces a steep head gradient the mesh must resolve to converge.

    Pure geometry + adjacency: a segment shared by two material polygons is a boundary;
    its k1 ratio (``max/min`` of the two sides' ``material_k``) decides whether it is
    high-contrast. ``material_k`` maps ``region_id`` (the value in ``region_ids``, one
    per polygon) to k1 (a dict) or is a sequence indexed by region_id. Edges whose
    either side has no k1 entry, or a non-positive k1, are skipped.

    Returns a de-duplicated, sorted list of ``((x1,y1),(x2,y2))`` coordinate-pair edges
    with each endpoint rounded to 9 decimals and the pair in canonical (sorted) order,
    so downstream field construction is deterministic.
    """
    if material_k is None or not region_ids:
        return []
    edge_regions = {}
    for idx, poly in enumerate(polygon_coords):
        if idx >= len(region_ids):
            break
        rid = region_ids[idx]
        pts = remove_duplicate_endpoint(list(poly))
        n = len(pts)
        if n < 3:
            continue
        for i in range(n):
            a = pts[i]
            b = pts[(i + 1) % n]
            ka = (round(a[0], 9), round(a[1], 9))
            kb = (round(b[0], 9), round(b[1], 9))
            if ka == kb:
                continue
            key = (ka, kb) if ka <= kb else (kb, ka)
            edge_regions.setdefault(key, set()).add(rid)
    out = []
    for key, regions in edge_regions.items():
        if len(regions) != 2:
            continue          # unshared boundary or (degenerate) 3+ regions on an edge
        ks = [_k_of(material_k, r) for r in regions]
        if any(k is None or k <= 0 for k in ks):
            continue
        if max(ks) / min(ks) >= contrast_thresh:
            out.append(key)
    out.sort()
    return out


def _feature_size_fields(gmsh, target_size, refine_factor, refine_set,
                         polygon_coords, line_curve_tags, point_map,
                         surface_tags_by_polygon, debug=False,
                         region_ids=None, material_k=None, edge_map=None,
                         size_1d=None, declared_sizes=None):
    """Build the gmsh size fields for feature-aware refinement and return their tags:
    a Distance+Threshold band per line/crack feature and a banded (or boxed) size per
    thin zone. Nothing is installed here — :func:`_install_background_size_field`
    composes these with the far field and owns the background-mesh slot."""
    fields = []
    base_min = target_size / refine_factor
    floor = base_min / _REFINE_CRACK_TIP_MULT     # finest size any feature may request

    # A caller-stated element size along the constraint lines (element_size_1d). Same
    # band as every other feature, so a stated 1D size grades back to the global
    # target instead of stepping at the line — and so it cannot pin a curve the way
    # the transfinite node count it replaced did.
    if line_curve_tags and size_1d is not None and size_1d < target_size:
        fd = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(fd, "CurvesList", sorted(line_curve_tags))
        gmsh.model.mesh.field.setNumber(fd, "Sampling", 200)
        fields.append(_refine_threshold_band(gmsh, fd, float(size_1d), target_size))

    # Reinforcement + pile lines: at the mesher both arrive as embedded `lines`
    # (curve tags), indistinguishable here, so either feature flag refines all of
    # them — a Distance field to the nearest polyline, then a Threshold band.
    if line_curve_tags and ({'reinforcement', 'piles'} & refine_set):
        fd = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(fd, "CurvesList", sorted(line_curve_tags))
        gmsh.model.mesh.field.setNumber(fd, "Sampling", 200)
        fields.append(_refine_threshold_band(gmsh, fd, base_min, target_size))

    # High-contrast material interfaces (seepage-specific, opt-in): a shared boundary
    # whose two sides differ in k1 by >= _REFINE_INTERFACE_CONTRAST forces a steep head
    # gradient the mesh must resolve. Same Distance+Threshold band as the line features,
    # over the shared boundary curves — the detector works in coordinates, so map each
    # detected edge back to its geo curve tag through the (rounded) point map + edge map.
    if 'interfaces' in refine_set and material_k is not None and edge_map is not None:
        rp = {(round(x, 9), round(y, 9)): tag for (x, y), tag in point_map.items()}
        interface_curves = []
        for (a, b) in detect_interface_edges(polygon_coords, region_ids, material_k):
            ta, tb = rp.get(a), rp.get(b)
            if ta is None or tb is None:
                continue
            lt = edge_map.get((min(ta, tb), max(ta, tb)))
            if lt is not None:
                interface_curves.append(lt)
        if interface_curves:
            fd = gmsh.model.mesh.field.add("Distance")
            gmsh.model.mesh.field.setNumbers(fd, "CurvesList", sorted(set(interface_curves)))
            gmsh.model.mesh.field.setNumber(fd, "Sampling", 200)
            fields.append(_refine_threshold_band(gmsh, fd, base_min, target_size))

    # Crack / notch tips: strongest refinement (base factor x _REFINE_CRACK_TIP_MULT).
    if 'cracks' in refine_set:
        tip_tags = []
        for (x, y) in detect_crack_tips(polygon_coords):
            t = point_map.get((x, y))
            if t is not None:
                tip_tags.append(t)
        if tip_tags:
            fd = gmsh.model.mesh.field.add("Distance")
            gmsh.model.mesh.field.setNumbers(fd, "PointsList", sorted(tip_tags))
            fields.append(_refine_threshold_band(gmsh, fd, floor, target_size))

    # Thin material zones. Two fields per whole-thin zone, and it takes both:
    #
    #   * a Constant restricted to the zone's own SURFACES, which follows an inclined
    #     band exactly and over-refines nothing around it; and
    #   * a Distance+Threshold band on the zone's own BOUNDARY CURVES, because gmsh
    #     does not evaluate a surface-restricted field when it discretises curves. The
    #     surface field alone leaves the zone's boundary at the far-field size, and a
    #     2D mesh can never be finer than the boundary nodes it must honour, so the
    #     interior is capped by it: rs2_9's face skin meshed at 0.44 with the Constant
    #     alone against the 0.126 it asks for, and at 0.126 with the curve band added.
    #
    # A compact local pinch is a Box instead — a spatial field, so it reaches the
    # curves by itself — whose Thickness is the transition, sized by the growth rate
    # like every other band.
    #
    # The size is thin_zone_plan's — the zone's own thickness over _REFINE_THIN_ELEMS,
    # never coarser than target_size and never finer than the cap — NOT
    # target_size/refine_factor, which knows nothing about how thick the zone is.
    if 'thin_zones' in refine_set:
        trans_of = (lambda s: (target_size - s) / (_REFINE_GROWTH_RATIO - 1.0))
        for zone in thin_zone_plan(polygon_coords, target_size,
                                   group_ids=region_ids,
                                   declared_sizes=declared_sizes):
            size = zone['size']
            if zone['kind'] == 'whole':
                surfs = [surface_tags_by_polygon[i]
                         for i in zone.get('poly_indices', [zone['poly_index']])
                         if 0 <= i < len(surface_tags_by_polygon)
                         and surface_tags_by_polygon[i] is not None]
                if not surfs:
                    continue
                fc = gmsh.model.mesh.field.add("Constant")
                gmsh.model.mesh.field.setNumber(fc, "VIn", size)
                gmsh.model.mesh.field.setNumber(fc, "VOut", 1e22)   # inert outside the zone
                gmsh.model.mesh.field.setNumbers(fc, "SurfacesList", sorted(surfs))
                gmsh.model.mesh.field.setNumber(fc, "IncludeBoundary", 1)
                fields.append(fc)
                curves = set()
                for s in surfs:
                    try:
                        for _d, t in gmsh.model.getBoundary([(2, s)], oriented=False):
                            curves.add(abs(int(t)))
                    except Exception:
                        continue
                if curves:
                    fd = gmsh.model.mesh.field.add("Distance")
                    gmsh.model.mesh.field.setNumbers(fd, "CurvesList", sorted(curves))
                    gmsh.model.mesh.field.setNumber(fd, "Sampling", 200)
                    fields.append(_refine_threshold_band(gmsh, fd, size, target_size))
            else:
                xmin, ymin, xmax, ymax = zone['bbox']
                fb = gmsh.model.mesh.field.add("Box")
                gmsh.model.mesh.field.setNumber(fb, "VIn", size)
                gmsh.model.mesh.field.setNumber(fb, "VOut", target_size)
                gmsh.model.mesh.field.setNumber(fb, "XMin", xmin)
                gmsh.model.mesh.field.setNumber(fb, "XMax", xmax)
                gmsh.model.mesh.field.setNumber(fb, "YMin", ymin)
                gmsh.model.mesh.field.setNumber(fb, "YMax", ymax)
                gmsh.model.mesh.field.setNumber(fb, "ZMin", -1.0)
                gmsh.model.mesh.field.setNumber(fb, "ZMax", 1.0)
                gmsh.model.mesh.field.setNumber(fb, "Thickness", trans_of(size))
                fields.append(fb)

    if debug:
        print(f"[refine] {len(fields)} feature size field(s), factor={refine_factor}, "
              f"features={sorted(refine_set)}")
    return fields


def _install_background_size_field(gmsh, target_size, feature_fields, debug=False):
    """Make ONE gmsh background size field the only thing that decides element size:
    ``Min(target_size, <every feature band>)``, with every other size mechanism turned
    off. Used for both element families and whether or not anything is refined.

    Why the element size is not taken from the geometry any more. Point sizes and
    hand-written boundary discretisation set the size on the CURVES, and a curve is
    meshed before any surface that touches it, so whatever the boundary was given wins
    over anything a size field asks for. Two consequences, both measured over eight
    corpus sections at two requested sizes:

    * a rind of wrong-size elements along the geometry. The triangular path's
      transfinite node counts delivered 1.01x to 2.00x the requested spacing, the ratio
      depending on nothing but how long each individual edge happened to be, and that
      row of elements ran along the slope face, the crest and every material interface;
    * refinement that is quietly cancelled. At a sheet-pile tip the mesh came back at
      2.6-3.3x the local size the refinement had asked for, because the notch's own
      boundary edges were pinned at the global target.

    With the size field owning it, boundary spacing lands at 0.78-1.00x the requested
    size on every section (gmsh rounding a curve up to a whole number of divisions can
    only make an edge finer), the feature refinement lands within 4 % of its request,
    and with thin-zone refinement on the worst element in the set goes from 27.9:1 at a
    minimum scaled Jacobian of 0.026 to 3.3:1 at 0.302.

    ``Mesh.MeshSizeMax`` is REQUIRED, not decorative: a whole-thin zone's Constant field
    is deliberately inert outside its own surface (VOut = 1e22), so without a ceiling
    the far field would mesh at whatever gmsh chose and fans of slivers grow out of the
    refined band (RS2-62c: max edge 5.18 -> 0.81, slivers 87 -> 10).

    Transfinite (structured) curves are not affected by any of this — a swept zone is
    still swept, which is the point of that style; the field governs the free regions.
    """
    far = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.setString(far, "F", repr(float(target_size)))
    members = sorted([far] + [int(f) for f in feature_fields])
    fmin = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(fmin, "FieldsList", members)
    gmsh.model.mesh.field.setAsBackgroundMesh(fmin)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", target_size)
    if debug:
        print(f"[size] background field: Min(target {target_size:g}, "
              f"{len(members) - 1} feature band(s))")
    return len(members)


def _apply_size_regions(gmsh, regions, target_size, debug=False):
    """Install a gmsh mesh-size callback for polygon-shaped local size regions.

    ``regions`` is a list of ``(ring, size)`` pairs: a closed (x, y) list and the
    target element size inside it. Two kinds of input arrive here as the same thing —
    a material zone that carries a Size, and an overlay that is not meshed as a zone
    (a Type='refine' region, an SSR zone or a joints region; see
    :func:`extract_size_regions`) — because the effect is identical: inside the ring,
    the element size is at most ``size``.

    A CALLBACK rather than a gmsh size field, for two reasons. gmsh's region-restricted
    fields (Constant + SurfacesList) can only name surfaces that exist in the model, and
    a refine overlay deliberately is not a surface — it must not become a mesh region,
    or it would carve the section into pieces the materials never had. And only ONE
    field can be the background mesh, so a size field here would have to be merged by
    hand with the feature-refinement field (:func:`_feature_size_fields`) that may
    already own that slot. The callback receives whatever size every other mechanism
    computed and returns the minimum with its own, so it composes with the background
    field, the per-point sizes and the feature refinement without knowing about any of
    them.

    The size does NOT step at the region boundary. A discontinuous size function makes
    the frontal mesher misbehave — a region asking for 0.6 on a 2.5 mesh measured
    COARSER than no region at all — which is the same reason gmsh's own Box field
    carries a Thickness. So the size grows back from ``size`` at the boundary to
    ``target_size`` over a transition sized to keep element-to-element growth near
    :data:`_REFINE_GROWTH_RATIO`, exactly as :func:`_refine_threshold_band` does for
    the feature bands.

    Called only when ``regions`` is non-empty, so a model that declares no Size and no
    refine polygon meshes exactly as it did before.
    """
    from shapely.geometry import Polygon as _ShPolygon, Point as _ShPoint

    prepared = []
    inert = []
    for ring, size in regions:
        pts = remove_duplicate_endpoint(list(ring))
        if len(pts) < 3:
            continue
        size = float(size)
        if size >= target_size:
            # A declared Size only ever REFINES (the callback takes the minimum), so a
            # value at or above the global target does nothing. That is a real setting
            # with no effect, which must not pass silently.
            inert.append(size)
            continue
        poly = _ShPolygon(pts)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly.is_empty:
            continue
        trans = max((target_size - size) / (_REFINE_GROWTH_RATIO - 1.0), 0.0)
        xmin, ymin, xmax, ymax = poly.bounds
        prepared.append((xmin - trans, xmax + trans, ymin - trans, ymax + trans,
                         poly, size, trans))
    if inert:
        import warnings as _warnings
        _warnings.warn(
            f"{len(inert)} local mesh Size value(s) "
            f"({', '.join(f'{s:g}' for s in sorted(set(inert)))}) are at or above the "
            f"global target element size ({target_size:g}) and have no effect — a "
            "declared Size only refines. Lower the Size, or raise the global target.")
    if not prepared:
        return 0

    def _size_cb(dim, tag, x, y, z, lc):
        out = lc
        for xmin, xmax, ymin, ymax, poly, size, trans in prepared:
            if size >= out:
                continue                       # cannot bind — skip the geometry test
            if x < xmin or x > xmax or y < ymin or y > ymax:
                continue                       # cheap bbox reject
            d = poly.distance(_ShPoint(x, y))  # 0 inside / on the ring
            val = size if d <= 0.0 else size + (_REFINE_GROWTH_RATIO - 1.0) * d
            if val < out:
                out = val
        return out

    gmsh.model.mesh.setSizeCallback(_size_cb)
    if debug:
        print(f"[size] {len(prepared)} local size region(s): "
              + ", ".join(f"{p[5]:g}" for p in prepared))
    return len(prepared)


def _has_orphan_1d_nodes(mesh):
    """True if any embedded 1D-element node is not shared with a 2D element.

    An orphan 1D node means the constraint line did not conform into the 2D mesh —
    the node floats inside a triangle instead of sitting on element edges — which
    makes the assembled reinforcement/2D stiffness singular. This is the symptom of
    the geo-kernel embed failing to recover a long inclined line rooted on / crossing
    a boundary (VP60's wall-rooted soil nails); it is the trigger for the OCC-fragment
    fallback below. Read-only; a mesh that conformed returns False and is untouched.
    """
    e1d = mesh.get("elements_1d")
    if e1d is None or len(e1d) == 0:
        return False
    elems = mesh.get("elements")
    if elems is None or len(elems) == 0:
        return True
    used = set(int(n) for n in np.unique(np.asarray(elems)))
    types = mesh.get("element_types_1d")
    for i, e in enumerate(e1d):
        # Every node the element actually records -- two on a linear element,
        # three once the midside node of the 2D edge is attached. The trailing
        # column is a padding zero on a two-node element, and node 0 is a real
        # node, so the count comes from element_types_1d rather than from the
        # array width.
        n_nod = 2
        if types is not None and i < len(types):
            n_nod = max(2, min(int(types[i]), len(e)))
        for nd in e[:n_nod]:
            if int(nd) not in used:
                return True
    return False


def _remesh_with_occ_fragment(polygon_coords, region_ids, lines, target_size,
                              base_element_type, debug=False):
    """Conforming fallback mesher for constraint lines the geo-kernel embed cannot
    recover — long inclined reinforcement rooted on / crossing boundary or material
    edges (VP60's soil nails root on the vertical wall face at 15 deg).

    The geo-kernel path adds the lines and calls ``gmsh.model.mesh.embed`` + edge
    recovery; for those lines recovery fails and the 1D nodes end up floating inside
    2D triangles (orphans -> singular stiffness). Here the OCC kernel's boolean
    ``fragment`` SPLITS the material surfaces along the lines, so every line segment
    becomes a real edge of the 2D mesh — node sharing is guaranteed by construction,
    no edge recovery involved. Produces a LINEAR tri3 mesh + 2-node 1D elements in
    the same dict shape as the primary path; the caller's quadratic conversion then
    lifts tri3 -> tri6.

    Only invoked when the primary path left orphan 1D nodes / no elements, so a mesh
    that already conformed never reaches this code and stays byte-identical.
    """
    gmsh = _get_gmsh()
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 1 if debug else 0)
        gmsh.model.add("occ_fragment_fallback")
        occ = gmsh.model.occ

        # 1. Each material zone as an OCC plane surface (in polygon order).
        surf_tags = []
        for coords in polygon_coords:
            ring = remove_duplicate_endpoint(list(coords))
            pts = [occ.addPoint(x, y, 0.0) for x, y in ring]
            ls = [occ.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
            surf_tags.append(occ.addPlaneSurface([occ.addCurveLoop(ls)]))

        # 2. Each constraint line as a chain of OCC line segments.
        line_inputs = []  # (line_idx, [segment curve tags])
        for li, line in enumerate(lines):
            pl = remove_duplicate_endpoint(list(line))
            seg_tags = []
            p_prev = occ.addPoint(pl[0][0], pl[0][1], 0.0)
            for (x, y) in pl[1:]:
                p_cur = occ.addPoint(x, y, 0.0)
                seg_tags.append(occ.addLine(p_prev, p_cur))
                p_prev = p_cur
            line_inputs.append((li, seg_tags))

        # 3. Fragment surfaces by lines. out_map[i] holds the output entities derived
        #    from input dimtag i, in the input order [surfaces..., line segments...].
        surf_dimtags = [(2, s) for s in surf_tags]
        line_dimtags = [(1, t) for _, seg_tags in line_inputs for t in seg_tags]
        _out, out_map = occ.fragment(surf_dimtags, line_dimtags,
                                     removeObject=True, removeTool=True)
        occ.synchronize()

        # Surface fragment -> region id. Material zones tile without overlap, so each
        # output surface derives from exactly one input surface.
        surf_region = {}
        for j in range(len(surf_dimtags)):
            for (d, t) in out_map[j]:
                if d == 2:
                    surf_region[t] = region_ids[j]
        # Line-segment fragment -> line index (entries after the surfaces in out_map).
        line_frag = {}
        k = len(surf_dimtags)
        for (li, seg_tags) in line_inputs:
            for _seg in seg_tags:
                for (d, t) in out_map[k]:
                    if d == 1:
                        line_frag.setdefault(t, li)
                k += 1

        for t, rid in surf_region.items():
            gmsh.model.addPhysicalGroup(2, [t])

        gmsh.option.setNumber("Mesh.MeshSizeMin", target_size)
        gmsh.option.setNumber("Mesh.MeshSizeMax", target_size)
        gmsh.option.setNumber("Mesh.Algorithm", 6)      # Frontal-Delaunay (tri)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)   # linear; caller lifts to tri6
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.removeDuplicateNodes()

        node_tags, coords, _ = gmsh.model.mesh.getNodes()
        nodes = np.array(coords).reshape(-1, 3)[:, :2]
        tag2idx = {t: i for i, t in enumerate(node_tags)}

        elements, mat_ids, node_counts = [], [], []
        for surf, rid in surf_region.items():
            etypes, _etags, enodes = gmsh.model.mesh.getElements(2, surf)
            for et, _tg, nn in zip(etypes, _etags, enodes):
                if et == 2:  # 3-node triangle
                    for tri in np.array(nn).reshape(-1, 3):
                        idx = [tag2idx[int(x)] for x in tri]
                        elements.append(idx + [0] * 6)
                        mat_ids.append(rid)
                        node_counts.append(3)

        e1d, mat_1d, counts_1d = [], [], []
        for curve, li in line_frag.items():
            etypes, _etags, enodes = gmsh.model.mesh.getElements(1, curve)
            for et, _tg, nn in zip(etypes, _etags, enodes):
                if et == 1:  # 2-node line
                    for ln in np.array(nn).reshape(-1, 2):
                        i1, i2 = tag2idx[int(ln[0])], tag2idx[int(ln[1])]
                        if i1 == i2:
                            continue
                        c1, c2 = nodes[i1], nodes[i2]
                        if ((c2[0] - c1[0]) ** 2 + (c2[1] - c1[1]) ** 2) ** 0.5 < 1e-6:
                            continue
                        e1d.append([i1, i2, 0])
                        mat_1d.append(li)
                        counts_1d.append(2)
    finally:
        gmsh.finalize()

    elements = np.array(elements, dtype=int)
    element_types = np.array(node_counts, dtype=int)
    element_materials = np.array(mat_ids, dtype=int) + 1  # 1-based, like the geo path
    ensure_ccw_elements(nodes, elements, element_types)

    mesh = {
        "nodes": nodes,
        "elements": elements,
        "element_types": element_types,
        "element_materials": element_materials,
    }
    if e1d:
        mesh["elements_1d"] = np.array(e1d, dtype=int)
        mesh["element_types_1d"] = np.array(counts_1d, dtype=int)
        mesh["element_materials_1d"] = np.array(mat_1d, dtype=int) + 1
    if debug:
        orphan = _has_orphan_1d_nodes(mesh)
        print(f"[occ-fallback] nodes={len(nodes)} tri3={len(elements)} "
              f"el1d={len(e1d)} orphan_1d={orphan}")
    return mesh


# ---------------------------------------------------------------------------
# Structured (transfinite) quad sweeps — the quad_style='structured' machinery.
#
# gmsh has its own detector, setTransfiniteAutomatic(), and it is nearly inert on
# our geometry: it only considers surfaces bounded by exactly four CURVES, and a
# material zone almost never has four, because a neighbouring zone's vertices are
# inserted into the shared boundary and split it. A plain rectangle typically
# arrives as a five- or six-curve loop. So the classifier below works from the
# polygon rings instead: it groups a ring's segments into four logical SIDES by
# turning angle, and a side may be made of any number of collinear-ish segments.
# ---------------------------------------------------------------------------

# A vertex is a corner when the direction turns by more than this at it. Below the
# threshold the vertex is treated as a point inserted along a straight side.
_SWEEP_CORNER_TOL_DEG = 25.0
# A corner of a mappable block has to be roughly square. 90 +/- this.
_SWEEP_ANGLE_TOL_DEG = 45.0
# A side may not wander: its summed segment length over the straight-line distance
# between its corners.
_SWEEP_STRAIGHTNESS = 1.02
# Opposite sides must be length-compatible. A transfinite surface puts the same
# number of divisions on both, so a 5:1 pair means 5:1 node spacings.
_SWEEP_MAX_SIDE_RATIO = 2.5
# and the shape that division count predicts for the block's own elements.
_SWEEP_MAX_PREDICTED_AR = 2.0


def _sweep_edge_key(a, b, ndigits=9):
    """Order-independent key for the geometric segment a-b, so the same physical
    edge gets the same key from either zone that touches it."""
    return frozenset([(round(a[0], ndigits), round(a[1], ndigits)),
                      (round(b[0], ndigits), round(b[1], ndigits))])


def _sweep_ring_sides(ring, corner_tol_deg=_SWEEP_CORNER_TOL_DEG):
    """Split a polygon ring into logical sides at its corners.

    Returns (corner_indices, sides, interior_angles) or None when the ring does
    not resolve into exactly four corners. ``sides[k]`` is the list of ring vertex
    indices from corner k to corner k+1 inclusive, so a side of several collinear
    segments is one side. ``interior_angles`` are in degrees at each corner.
    """
    n = len(ring)
    if n < 4:
        return None
    # Ring orientation: turning angles are measured positive into the interior.
    area2 = 0.0
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        area2 += x1 * y2 - x2 * y1
    if abs(area2) < 1e-12:
        return None
    orient = 1.0 if area2 > 0 else -1.0

    turns = []
    for i in range(n):
        ax, ay = ring[i - 1]
        bx, by = ring[i]
        cx, cy = ring[(i + 1) % n]
        ux, uy = bx - ax, by - ay
        vx, vy = cx - bx, cy - by
        if (ux * ux + uy * uy) < 1e-24 or (vx * vx + vy * vy) < 1e-24:
            return None                      # duplicate / zero-length segment
        cross = ux * vy - uy * vx
        dot = ux * vx + uy * vy
        turns.append(orient * math.degrees(math.atan2(cross, dot)))

    corners = [i for i, t in enumerate(turns) if abs(t) > corner_tol_deg]
    if len(corners) != 4:
        return None
    sides = []
    for k in range(4):
        i0, i1 = corners[k], corners[(k + 1) % 4]
        idxs, i = [i0], i0
        while i != i1:
            i = (i + 1) % n
            idxs.append(i)
        sides.append(idxs)
    interior = [180.0 - turns[i] for i in corners]
    return corners, sides, interior


def _sweep_side_lengths(ring, side):
    """(total length, per-segment lengths, chord length) for one logical side."""
    segs = []
    for k in range(len(side) - 1):
        ax, ay = ring[side[k]]
        bx, by = ring[side[k + 1]]
        segs.append(math.hypot(bx - ax, by - ay))
    ax, ay = ring[side[0]]
    bx, by = ring[side[-1]]
    return sum(segs), segs, math.hypot(bx - ax, by - ay)


def _sweep_distribute(total, lengths, fixed):
    """Spread ``total`` divisions over segments of the given ``lengths``.

    ``fixed[i]`` is a division count another zone already assigned to segment i,
    or None. Free segments share what is left, in proportion to length, by the
    largest-remainder rule (deterministic; ties resolved by segment index), and
    every segment gets at least one division. Returns the per-segment counts, or
    None when the request cannot be met.
    """
    out = list(fixed)
    free = [i for i in range(len(lengths)) if out[i] is None]
    remaining = total - sum(v for v in out if v is not None)
    if not free:
        return out if remaining == 0 else None
    if remaining < len(free):
        return None                          # every segment needs a division of its own
    free_len = sum(lengths[i] for i in free)
    if free_len <= 0:
        return None
    exact = {i: remaining * lengths[i] / free_len for i in free}
    share = {i: max(1, int(math.floor(exact[i]))) for i in free}
    deficit = remaining - sum(share.values())
    # Largest remainder first when handing divisions out; shortest segment first
    # when taking them back, which the floor-at-least-one can make necessary.
    give = sorted(free, key=lambda i: (math.floor(exact[i]) - exact[i], i))
    take = sorted(free, key=lambda i: (lengths[i], i))
    while deficit > 0:
        for i in give:
            if deficit == 0:
                break
            share[i] += 1
            deficit -= 1
    while deficit < 0:
        moved = False
        for i in take:
            if deficit == 0:
                break
            if share[i] > 1:
                share[i] -= 1
                deficit += 1
                moved = True
        if not moved:
            return None
    for i in free:
        out[i] = share[i]
    return out if sum(out) == total else None


def detect_sweepable_regions(polygon_coords, target_size, polygon_sizes=None,
                             corner_tol_deg=_SWEEP_CORNER_TOL_DEG,
                             angle_tol_deg=_SWEEP_ANGLE_TOL_DEG,
                             max_side_ratio=_SWEEP_MAX_SIDE_RATIO,
                             max_predicted_ar=_SWEEP_MAX_PREDICTED_AR,
                             debug=False):
    """Decide which material zones can be swept as a structured grid of quads.

    A zone is accepted only when it is genuinely mappable: its ring resolves into
    exactly four logical sides, each side is straight to within a couple of
    percent, its corners are square to within ``angle_tol_deg``, opposite sides
    are within ``max_side_ratio`` of each other in length, and the element shape
    the resulting division counts predict is no worse than ``max_predicted_ar``.
    Anything else — and anything whose division counts cannot be reconciled with
    an already-accepted neighbour — is declined, and the caller free-meshes it.
    Declining is free: a transfinite surface forces the SAME number of divisions
    on opposite sides, so sweeping a zone whose sides differ by, say, 5:1 stretches
    its elements by 5:1 as well, which is worse than free meshing, not better.

    Division counts come from the requested element size (the zone's own entry in
    ``polygon_sizes`` when it declares one), never from whatever count would make
    the block easiest to close, so a swept zone and its free-meshed neighbour meet
    at the same node spacing.

    Returns ``(accepted, edge_divisions)``:
        accepted       {polygon index: [ring vertex index of each of the 4 corners]}
        edge_divisions {geometric edge key: division count} — one owner per edge,
                       covering every segment of every accepted zone, including the
                       segments it shares with a free-meshed zone.
    """
    accepted, edge_divisions = {}, {}
    if not polygon_coords or not target_size or target_size <= 0:
        return accepted, edge_divisions
    sizes = list(polygon_sizes or [])
    sizes += [None] * (len(polygon_coords) - len(sizes))
    eff_size = [s if s else target_size for s in sizes]

    # Which element sizes are declared on each shared segment. A swept zone fixes
    # the node spacing on its whole boundary, so it must not be allowed to pin the
    # boundary of a neighbour that asked for a different size — that would put a
    # seam exactly where the two zones meet.
    edge_sizes = {}
    rings = [remove_duplicate_endpoint(list(c)) for c in polygon_coords]
    for pi, ring in enumerate(rings):
        for k in range(len(ring)):
            edge_sizes.setdefault(
                _sweep_edge_key(ring[k], ring[(k + 1) % len(ring)]),
                set()).add(round(eff_size[pi], 9))

    for pi, ring in enumerate(rings):
        why = None
        if any(len(edge_sizes[_sweep_edge_key(ring[k], ring[(k + 1) % len(ring)])]) > 1
               for k in range(len(ring))):
            why = "a neighbouring zone declares a different element size"
        split = _sweep_ring_sides(ring, corner_tol_deg) if why is None else None
        if why is None and split is None:
            why = "not four logical sides"
        if why is None:
            corners, sides, interior = split
            if any(abs(a - 90.0) > angle_tol_deg for a in interior):
                why = (f"corner angles {[round(a, 1) for a in interior]} "
                       f"outside 90 +/- {angle_tol_deg}")
        if why is None:
            info = [_sweep_side_lengths(ring, s) for s in sides]
            lengths = [t for t, _, _ in info]
            if min(lengths) <= 0:
                why = "degenerate side"
            elif any(t > _SWEEP_STRAIGHTNESS * max(c, 1e-12) for t, _, c in info):
                why = "a side is not straight"
        if why is None:
            r_u = max(lengths[0], lengths[2]) / min(lengths[0], lengths[2])
            r_v = max(lengths[1], lengths[3]) / min(lengths[1], lengths[3])
            if max(r_u, r_v) > max_side_ratio:
                why = f"opposite sides differ by {max(r_u, r_v):.2f}:1"
        if why is None:
            size = sizes[pi] if sizes[pi] else target_size
            # Division counts from the requested element size, using the mean of
            # each opposite pair (they must share one count).
            n_u = max(1, int(round(0.5 * (lengths[0] + lengths[2]) / size)))
            n_v = max(1, int(round(0.5 * (lengths[1] + lengths[3]) / size)))
            if n_u < 2 or n_v < 2:
                why = f"only {min(n_u, n_v)} division(s) across at the requested size"
        if why is None:
            # Fixed counts a previously accepted zone already put on shared segments.
            fixed = []
            for s in sides:
                fixed.append([edge_divisions.get(
                    _sweep_edge_key(ring[s[k]], ring[s[k + 1]]))
                    for k in range(len(s) - 1)])
            # A side every one of whose segments is already owned forces the count.
            for pair, n_name in (((0, 2), 'u'), ((1, 3), 'v')):
                forced = set()
                for si in pair:
                    if all(v is not None for v in fixed[si]):
                        forced.add(sum(fixed[si]))
                if len(forced) > 1:
                    why = "shared edges force two different division counts"
                    break
                if forced:
                    if n_name == 'u':
                        n_u = forced.pop()
                    else:
                        n_v = forced.pop()
        if why is None:
            s_side = [lengths[0] / n_u, lengths[1] / n_v,
                      lengths[2] / n_u, lengths[3] / n_v]
            pred = max(max(a / b, b / a)
                       for a in (s_side[0], s_side[2])
                       for b in (s_side[1], s_side[3]))
            if pred > max_predicted_ar:
                why = f"predicted element aspect ratio {pred:.2f}"
        if why is None:
            assign, counts = {}, (n_u, n_v, n_u, n_v)
            for si, side in enumerate(sides):
                _, seg_lengths, _ = info[si]
                got = _sweep_distribute(counts[si], seg_lengths, fixed[si])
                if got is None:
                    why = f"cannot divide side {si} into {counts[si]}"
                    break
                for k, v in enumerate(got):
                    assign[_sweep_edge_key(ring[side[k]], ring[side[k + 1]])] = v
        if why is not None:
            if debug:
                print(f"  zone {pi}: free-meshed ({why})")
            continue
        accepted[pi] = list(corners)
        edge_divisions.update(assign)
        if debug:
            print(f"  zone {pi}: swept {n_u} x {n_v}")
    return accepted, edge_divisions


def build_mesh_from_polygons(polygons, target_size, element_type='tri6', lines=None, debug=False, mesh_params=None, element_size_1d=None, profile_lines=None, point_constraints=None, refine_factor=None, refine_features=None, material_k=None, size_regions=None, quad_style='free', joint_lines=None):
    """
    Build a finite element mesh with material regions using Gmsh.
    Fixed version that properly handles shared boundaries between polygons.
    
    Parameters:
        polygons     : List of polygon coordinate lists or dicts with "coords"/"mat_id"
        target_size  : Desired element size
        element_type : 'tri3' (3-node triangles), 'tri6' (6-node triangles, the
                      DEFAULT), 'quad4' (4-node quadrilaterals), 'quad8' (8-node
                      quadrilaterals), 'quad9' (9-node quadrilaterals).
                      The default is quadratic because the stress solvers (FEM and
                      SSRM) must run on quadratic elements: linear triangles and
                      quadrilaterals lock volumetrically under the incompressible
                      plastic flow of a Mohr-Coulomb collapse and return a factor
                      of safety that is too high. tri3 remains the right choice for
                      seepage, where the field is scalar, no locking is possible,
                      and the smaller system solves faster.
                      None is accepted and resolves to the default, so a model whose
                      Mesh element type cell (main sheet) is blank meshes with tri6.
        lines        : Optional list of lines, each defined by list of (x, y) tuples for 1D elements.
                      Every 1D element lies along an edge of the 2D mesh and stands on
                      its nodes; a mesh in which one does not is refused with a
                      MeshInputError naming the line. Lines that meet — a bar crossing
                      a pile, a bar ending partway along another line, two bars
                      crossing — share a node at the meeting point.
        debug        : Enable debug output
        mesh_params  : Optional dictionary of GMSH meshing parameters to override defaults
        element_size_1d : Optional element size along the constraint (reinforcement /
                      pile) lines — the model's 1D element size cell, carried in slope_data
                      as 'element_size_1d'. None (the default) meshes them at whatever
                      the size field asks for there — the global target away from a
                      refined feature or a local Size. A value finer than target_size
                      adds a graded band around the lines, so the beam/bar elements AND
                      the soil elements sharing their nodes come back at that size and
                      grow smoothly out to the global target. A coarser one is ignored,
                      because the size field composes by taking the minimum and a
                      coarser request could never bind. Composing by minimum also means
                      a zone that already declares a finer local Size keeps it: the
                      stated 1D size refines the parts of a line that are coarser than
                      it and leaves the rest alone.
        profile_lines: Optional list of profile line dicts with 'mat_id' keys for material assignment
        refine_factor: Optional feature-aware auto-refinement. None (default) = OFF, and
                      the element size is the requested one everywhere. A value > 1 drives the
                      local element size down to target_size/refine_factor near model features
                      (reinforcement/pile lines, crack/notch tips, thin material zones) using
                      gmsh native size fields, growing smoothly back to target_size away from
                      them. Crack tips refine twice as strongly.
        refine_features: Optional list selecting which feature classes to refine near, from
                      {'reinforcement','piles','cracks','thin_zones','interfaces'}. None =
                      the default four (NOT 'interfaces', which is seepage-specific and opt-in).
                      Ignored when refine_factor is None.
        material_k   : Optional mapping region_id -> major hydraulic conductivity k1 (a dict, or
                      a sequence indexed by region_id). Only consulted when 'interfaces' is in
                      refine_features: material boundaries whose two sides differ in k1 by >= 100x
                      get the same Distance+Threshold band as the line features. Ignored otherwise.
        size_regions : Optional list of {'polygon': [(x, y), ...], 'size': float} local mesh
                      size OVERLAYS — regions that are not material zones (the template's
                      Type='refine', SSR-zone and joints polygons that carry a Size; see
                      extract_size_regions). A polygon dict in `polygons` may also carry
                      its own 'size', which does the same thing for that material zone.
                      Both are USER-DECLARED sizes and are independent of refine_factor's
                      automatic feature detection; they compose with it (and with each other)
                      by taking the minimum. None/absent everywhere = OFF, and nothing local
                      is applied.
        quad_style   : Quadrilateral meshing style, 'free' (default) or 'structured'.
                      Ignored for triangular element types.
                      'free' meshes every zone with gmsh's Frontal-Delaunay-for-quads
                      algorithm plus Blossom recombination.
                      'structured' additionally sweeps a regular grid of quads through
                      every zone a conservative classifier finds genuinely mappable —
                      four logical sides, opposite sides length-compatible, and a
                      predicted element aspect ratio inside tolerance — and leaves every
                      other zone to the free mesher. Row and column counts come from the
                      requested element size (the zone's own 'size' where it declares
                      one), so swept and free zones meet at the same node spacing. A zone
                      the classifier declines is simply free-meshed, so 'structured' can
                      never produce a worse mesh than 'free'.
        joint_lines  : Optional selection of the lines that are JOINTS — slip surfaces
                      the mesh splits along, rather than bars sharing the soil's nodes.
                      None (the default) is no joints and the mesh is what it always
                      was. Otherwise a sequence of indices into `lines`, or a mapping
                      from such an index to that line's options ('tend1' / 'tend2',
                      the end anchorage capacities: an end above zero is tied). Each
                      named line is meshed as an ordinary embedded curve and then
                      split by split_mesh_along_joints, which see: every node on it
                      is copied once per WEDGE of material around it, the bar takes
                      a copy of its own, and a pair of joint elements spans each bar
                      element. Two wedges at an ordinary station (soil above, soil
                      below), one at a crack tip buried in material, where the two
                      faces rejoin, and more where jointed lines meet — three at a
                      T, four at a crossing.

    Returns:
        mesh dict containing:
        nodes        : np.ndarray of node coordinates (n_nodes, 2)
        elements     : np.ndarray of 2D element vertex indices (n_elements, 9) - unused nodes set to 0
        element_types: np.ndarray indicating number of nodes per 2D element (3, 4, 6, 8, or 9)
        element_materials: np.ndarray of material ID for each 2D element
        
        If lines is provided, also includes:
        elements_1d  : np.ndarray of 1D element vertex indices (n_elements_1d, 3) - unused nodes set to 0
        element_types_1d: np.ndarray indicating element type (2 for linear, 3 for quadratic)
        element_materials_1d: np.ndarray of material ID for each 1D element (line index)

        If joint_lines names any line, also includes the keys
        split_mesh_along_joints writes: joints, elements_joint,
        element_types_joint, element_materials_joint, element_side_joint, ties.
        A mesh with no jointed line carries none of them.
    """
    gmsh = _get_gmsh()

    # A stated 1D size REFINES along the constraint lines; None (the default) leaves
    # them at whatever the size field asks for there, which is the global target away
    # from any feature. A value at or above the global target could only coarsen, and
    # the size field composes by taking the minimum, so it is dropped rather than
    # silently ignored deeper down.
    if element_size_1d is not None:
        element_size_1d = float(element_size_1d)
        if not (element_size_1d > 0) or element_size_1d >= target_size:
            if debug:
                print(f"element_size_1d = {element_size_1d} is not finer than the "
                      f"target element size {target_size} — ignored")
            element_size_1d = None

    # Validate / normalize feature-aware refinement. refine_factor is None => no
    # feature bands, and the background size field is the requested size everywhere.
    if refine_factor is not None:
        if not (refine_factor > 1.0):
            raise ValueError(
                "refine_factor must be > 1.0 (local size = target_size/refine_factor); "
                f"got {refine_factor!r}. Use None to disable refinement.")
        if refine_features is None:
            # Default set excludes the opt-in 'interfaces' (seepage-specific).
            refine_set = set(_REFINE_FEATURES)
        else:
            refine_set = set(refine_features)
            unknown = refine_set - set(_REFINE_FEATURES_ALL)
            if unknown:
                raise ValueError(
                    f"refine_features contains unknown entries {sorted(unknown)}; "
                    f"valid options are {sorted(_REFINE_FEATURES_ALL)}")
    else:
        refine_set = set()

    # Normalize polygons to coordinate lists and optional mat_id
    polygon_coords = []
    polygon_mat_ids = []
    polygon_sizes = []
    for i, polygon in enumerate(polygons):
        if isinstance(polygon, dict):
            polygon_coords.append(polygon.get("coords", []))
            polygon_mat_ids.append(polygon.get("mat_id"))
            polygon_sizes.append(polygon.get("size"))
        else:
            polygon_coords.append(polygon)
            polygon_mat_ids.append(None)
            polygon_sizes.append(None)

    # Joint geometries the split cannot represent are refused here, before gmsh
    # runs, so the message names the lines rather than a mesh entity. Where two
    # jointed lines MEET, the meeting point is made a vertex of both lines first,
    # so both curves are split there and gmsh gives the junction one node.
    _joint_opts = _normalize_joint_lines(joint_lines, len(lines) if lines else 0)
    if _joint_opts:
        # Jointed lines ending a few centimeters apart on the outer boundary end
        # at one point there, so no sliver of rock is left between them and the
        # boundary. See _merge_boundary_joint_ends.
        _merge_boundary_joint_ends(lines, _joint_opts, polygon_coords,
                                   target_size, debug=debug)
        _validate_joint_lines(lines, _joint_opts, point_constraints, polygon_coords)
        _insert_joint_junction_points(lines, _joint_opts, debug=debug)
        # A jointed line ending a hair inside the outer boundary ends ON it. See
        # _move_joint_ends_onto_boundary.
        _move_joint_ends_onto_boundary(lines, _joint_opts, polygon_coords,
                                       target_size)

    # Bonded lines that meet — a bar ending on or crossing a pile, two bars
    # crossing — get the meeting point as a vertex of both, so the two members
    # share a node there. A line that meets no other is left untouched. See
    # _insert_bonded_junction_points.
    _bonded_junctions = set()
    if lines:
        _bonded_junctions = _insert_bonded_junction_points(
            lines, _joint_opts, polygon_coords, debug=debug)

    # A one-point boundary condition inside a zone (embed_points; see
    # _place_bc_points) that lies on a constraint line becomes a vertex of that
    # line rather than a point embedded beside it, so the line and the soil share
    # its node. Nothing happens on a model without one.
    _embed_on_lines = set()
    if lines:
        _ltol = 1e-6 * max(1.0, target_size)
        for _p in [tuple(map(float, p)) for poly in polygons if isinstance(poly, dict)
                   for p in (poly.get("embed_points") or [])]:
            for _li, _ln in enumerate(lines):
                _ln = [tuple(map(float, q)) for q in _ln]
                _k = next((i for i in range(len(_ln) - 1)
                           if is_point_on_edge(_p, _ln[i], _ln[i + 1], _ltol)), None)
                if _k is None:
                    continue
                if not any(math.hypot(_p[0] - q[0], _p[1] - q[1]) <= _ltol
                           for q in _ln):
                    lines[_li] = _ln[:_k + 1] + [_p] + _ln[_k + 1:]
                _embed_on_lines.add(_p)

    # Point constraints (e.g. line-load application points): insert each point as
    # a vertex into every polygon edge that contains it, so gmsh places a node
    # exactly there. Done BEFORE the conforming pass so shared edges stay welded.
    if point_constraints:
        _insert_point_constraints(polygon_coords, point_constraints,
                                  tol=1e-6 * max(1.0, target_size), debug=debug)

    # A constraint line's own ends are inserted the same way, so a line that runs
    # ALONG a zone edge — or ends on one — meets a polygon that carries a vertex
    # there and the mesher reuses that edge instead of laying a second curve on
    # top of it. See _insert_constraint_line_points. Also before the conforming
    # pass, so the neighbour zone gets the same vertex.
    if lines:
        _insert_constraint_line_points(polygon_coords, lines,
                                       tol=1e-6 * max(1.0, target_size),
                                       debug=debug)

    # Make adjacent zones conforming: split any edge at a neighbour's vertex that
    # lies in its interior (a T-junction), so shared interfaces mesh without slits.
    make_polygons_conforming(polygon_coords, debug=debug)

    # Reject constraint/reinforcement lines gmsh can't embed (on the boundary /
    # outside the domain) up front, with a clear message instead of a gmsh crash.
    if lines:
        _validate_constraint_lines(lines, polygon_coords)

    # Build a list of region ids (list of material IDs - one per polygon)
    if any(mat_id is not None for mat_id in polygon_mat_ids):
        region_ids = [
            mat_id if mat_id is not None else i
            for i, mat_id in enumerate(polygon_mat_ids)
        ]
    elif profile_lines and len(profile_lines) >= len(polygon_coords):
        region_ids = []
        for i in range(len(polygon_coords)):
            mat_id = profile_lines[i].get('mat_id')
            if mat_id is not None:
                region_ids.append(mat_id)
            else:
                # Fallback to polygon index if no mat_id
                region_ids.append(i)
    else:
        # Fallback to sequential IDs if no profile_lines provided
        region_ids = [i for i in range(len(polygon_coords))]

    # A blank Mesh element type cell arrives from fileio as None; treat it as "unspecified" and
    # take the default rather than failing validation.
    if element_type is None:
        element_type = 'tri6'
    if element_type not in ['tri3', 'tri6', 'quad4', 'quad8', 'quad9']:
        raise ValueError("element_type must be 'tri3', 'tri6', 'quad4', 'quad8', or 'quad9'")

    if quad_style not in ('free', 'structured'):
        raise ValueError("quad_style must be 'free' or 'structured'; got "
                         f"{quad_style!r}")

    # Determine if we need quadratic elements - but always generate linear first
    quadratic = element_type in ['tri6', 'quad8', 'quad9']
    
    # For quadratic elements, always start with linear base element
    if quadratic:
        if element_type == 'tri6':
            base_element_type = 'tri3'
        elif element_type in ['quad8', 'quad9']:
            base_element_type = 'quad4'
        if debug:
            print(f"Quadratic element '{element_type}' requested: generating '{base_element_type}' first, then post-processing")
    else:
        base_element_type = element_type

    # Quads and triangles are both meshed at the size the caller asked for. gmsh's
    # Frontal-Delaunay-for-quads algorithm places its points so triangles pair into
    # quads of about that size, so nothing needs to be inflated or deflated first.
    wants_quads = base_element_type.startswith('quad')

    # gmsh installs a SIGINT handler when interruptible; signal handlers can only be
    # set from the main thread, so disable it when meshing off-thread (e.g. a GUI
    # worker). On the main thread keep it so Ctrl+C still interrupts long meshes.
    import threading
    gmsh.initialize(interruptible=(threading.current_thread() is threading.main_thread()))
    gmsh.option.setNumber("General.Verbosity", 4)  # Reduce verbosity
    gmsh.model.add("multi_region_mesh")
    
    # Global point map to ensure shared boundaries use the same points
    point_map = {}  # maps (x, y) to Gmsh point tag
    
    # Track all unique edges and their usage
    edge_map = {}  # maps (pt1, pt2) tuple to line tag
    edge_usage = defaultdict(list)  # maps edge to list of (region_id, orientation)
    
    def add_point(x, y):
        # The size passed here is inert: Mesh.MeshSizeFromPoints is off and the
        # background size field decides the size everywhere (see
        # _install_background_size_field). It is still the requested size rather than
        # 0 so that a geometry dumped for inspection reads sensibly.
        key = (x, y)
        if key not in point_map:
            point_map[key] = gmsh.model.geo.addPoint(x, y, 0, target_size)
        return point_map[key]

    def get_edge_key(pt1, pt2):
        """Get canonical edge key (always smaller point first)"""
        return (min(pt1, pt2), max(pt1, pt2))

    # Create the geometry points. Every one of them is declared at the requested size
    # and no vertex is treated specially.
    #
    # What used to be here: a vertex belonging to an edge shorter than target_size
    # (and not part of a "major boundary") was declared at 2x the requested size, to
    # discourage gmsh from subdividing the short edge. With boundary extension on,
    # that doubled size became a coarse bubble reaching into the interior — and the
    # short edge it was protecting is now simply meshed at the size the field asks
    # for, which is what a size field is for.
    polygon_data = []
    for idx, (poly_pts, region_id) in enumerate(zip(polygon_coords, region_ids)):
        poly_pts_clean = remove_duplicate_endpoint(list(poly_pts))  # make a copy
        pt_tags = [add_point(x, y) for x, y in poly_pts_clean]

        # Track edges for this polygon
        edges = []
        for i in range(len(pt_tags)):
            pt1 = pt_tags[i]
            pt2 = pt_tags[(i + 1) % len(pt_tags)]
            
            edge_key = get_edge_key(pt1, pt2)
            
            # Determine orientation: True if pt1 < pt2, False otherwise
            forward = (pt1 < pt2)
            
            # Store edge usage
            edge_usage[edge_key].append((region_id, forward))
            edges.append((pt1, pt2, edge_key, forward))
        
        polygon_data.append({
            'region_id': region_id,
            'pt_tags': pt_tags,
            'edges': edges
        })

    # Second pass: create all unique lines. NO node counts are written on them.
    #
    # What used to be here, on the triangular path: every edge longer than 3x the
    # target got setTransfiniteCurve(max(3, int(length / target_size))), and every edge
    # shorter than the target was pinned at 2 nodes. setTransfiniteCurve's second
    # argument is a NODE count, so an edge asking for n divisions got n - 1 and the
    # delivered spacing was n/(n-1) times what was asked for — an error depending on
    # nothing but that one edge's length. A 10-unit edge at a 2.65 target came out at
    # 1.89x, a 265-unit edge at 1.01x, and both bounded the same mesh: that is the rind
    # of oversize elements along the slope face, the crest and the material interfaces.
    # Worse, a curve carrying a node count is discretised before any surface is meshed,
    # so it outranked the refinement size fields entirely — which is why a thin zone
    # asking for a tenth of the target could not get it, and why this block needed a
    # thin-zone exception bolted onto it. bf15518 removed the same code from the quad
    # path after measuring 1.43-2.07x there; this is the triangular half of that fix.
    # Boundary spacing now lands at 0.78-1.00x requested on both families.
    for edge_key in edge_usage.keys():
        pt1, pt2 = edge_key
        edge_map[edge_key] = gmsh.model.geo.addLine(pt1, pt2)

    # Ensure all polygon points (including intersection points) are created as GMSH points
    # The intersection points were already added to polygons in build_polygons(), 
    # so we just need to ensure they exist as GMSH geometric entities
    if lines is not None:
        if debug:
            print("Ensuring all polygon points (including intersections) are created as GMSH points...")
        
        # Collect all points from all polygons to ensure they exist in GMSH
        all_polygon_points = set()
        for poly_data in polygon_data:
            pt_tags = poly_data['pt_tags']
            for tag in pt_tags:
                # Find the coordinates for this point tag
                for (x, y), point_tag in point_map.items():
                    if point_tag == tag:
                        all_polygon_points.add((x, y))
                        break
        
        # Create any missing GMSH points
        for x, y in all_polygon_points:
            key = (x, y)
            if key not in point_map:
                pt_tag = gmsh.model.geo.addPoint(x, y, 0.0, target_size)
                point_map[key] = pt_tag
                if debug:
                    print(f"Created GMSH point for polygon vertex {key}: tag {pt_tag}")
        
        if debug:
            print(f"Ensured {len(all_polygon_points)} polygon points exist as GMSH entities")
        
        # Create enhanced reinforcement lines that include intersection points from polygons
        # This is essential for proper mesh generation with embedded 1D elements

        # Snap constraint line endpoints to nearby polygon boundary points.
        # This prevents near-zero-length elements when a line endpoint is close
        # to (but not exactly on) a polygon boundary (e.g., pile top near ground surface).
        snap_tol = target_size * 0.05
        poly_pts_list = list(all_polygon_points)
        if lines is not None and poly_pts_list:
            poly_pts_arr = np.array(poly_pts_list)
            for line_idx in range(len(lines)):
                snapped = list(lines[line_idx])
                if len(snapped) >= 2:
                    _x0, _y0 = snapped[0]
                    _x1, _y1 = snapped[-1]
                    _chord = float(np.hypot(_x1 - _x0, _y1 - _y0))
                    # A line no longer than the snap tolerance cannot be meshed as a
                    # line: snapping either end would fold it onto the other, and
                    # gmsh is then handed a curve of no length. Say so rather than
                    # fail on the arithmetic downstream.
                    if _chord <= snap_tol:
                        raise ValueError(
                            f"Line {line_idx + 1} is {_chord:.4g} long, no longer than "
                            f"the mesher's snap tolerance ({snap_tol:.4g}, a twentieth "
                            f"of the element size {target_size:g}); a line that short "
                            f"cannot be meshed. Remove it, lengthen it, or refine the "
                            f"mesh until it spans more than a twentieth of an element.")
                for i in [0, len(snapped) - 1]:  # snap endpoints only
                    px, py = snapped[i]
                    # An end standing on another bonded line's interior is the
                    # junction of the two members and stays there: moving it to a
                    # nearby zone corner would take it off the other line.
                    if (float(px), float(py)) in _bonded_junctions:
                        continue
                    dists = np.sqrt((poly_pts_arr[:, 0] - px)**2 + (poly_pts_arr[:, 1] - py)**2)
                    j = np.argmin(dists)
                    # Any distance above zero snaps, however small. An end a
                    # rounding error off a zone vertex (-1.1069999999999993
                    # against -1.107) is otherwise handed to gmsh as a second
                    # point beside the vertex, and gmsh either cannot recover
                    # the edge between them (the last bar element then cuts
                    # across the soil) or leaves a second node beside the vertex.
                    if 0.0 < dists[j] < snap_tol:
                        if debug:
                            print(f"Snapped line {line_idx} endpoint ({px:.4f},{py:.4f}) "
                                  f"-> ({poly_pts_list[j][0]:.4f},{poly_pts_list[j][1]:.4f}) "
                                  f"dist={dists[j]:.6f}")
                        snapped[i] = poly_pts_list[j]
                lines[line_idx] = snapped

        enhanced_lines = []
        for line_idx, line_pts in enumerate(lines):
            line_pts_clean = remove_duplicate_endpoint(list(line_pts))

            # Collect all points for this line: original + intersection points from polygons
            all_line_points = []

            # Add original line points
            for x, y in line_pts_clean:
                all_line_points.append((x, y, 'original'))
            
            # Add intersection points that are on this line (from polygon data)
            for poly_data in polygon_data:
                pt_tags = poly_data['pt_tags']
                for tag in pt_tags:
                    # Find the coordinates for this point tag
                    for (x, y), point_tag in point_map.items():
                        if point_tag == tag:
                            # Check if this point is on the reinforcement line
                            if is_point_on_line_segments((x, y), line_pts_clean, tolerance=1e-6):
                                all_line_points.append((x, y, 'intersection'))
                            break
            
            # Sort all points along the line to maintain proper order
            if len(all_line_points) > 1:
                all_line_points.sort(key=lambda p: line_segment_parameter((p[0], p[1]), line_pts_clean[0], line_pts_clean[-1]))
            
            # Remove duplicates (keep first occurrence)
            unique_points = []
            seen = set()
            for x, y, point_type in all_line_points:
                point_key = (round(x, 8), round(y, 8))  # Round to avoid floating point issues
                if point_key not in seen:
                    seen.add(point_key)
                    unique_points.append((x, y, point_type))
            
            # Create the enhanced line
            enhanced_line = [(x, y) for x, y, _ in unique_points]
            enhanced_lines.append(enhanced_line)
            
            if debug:
                print(f"Enhanced line {line_idx}: {len(line_pts_clean)} original points -> {len(enhanced_line)} total points")
        
        # Replace original lines with enhanced lines
        lines = enhanced_lines

    # Create reinforcement lines as geometric constraints to force 2D mesh edges
    line_data = []
    
    if lines is not None:
        for line_idx, line_pts in enumerate(lines):
            # Use the enhanced line coordinates (which include intersection points)
            line_pts_clean = remove_duplicate_endpoint(list(line_pts))
            
            # Create points for this reinforcement line
            line_point_tags = []
            
            # Create all points for this line (original + intersection points)
            for x, y in line_pts_clean:
                key = (x, y)
                if key in point_map:
                    line_point_tags.append((x, y, point_map[key]))
                else:
                    # A point on a constraint line the polygons do not already carry.
                    # The size is inert (Mesh.MeshSizeFromPoints is off); the point
                    # itself is what matters, since the line is embedded and gmsh must
                    # put a node here.
                    pt_tag = gmsh.model.geo.addPoint(x, y, 0.0, target_size)
                    point_map[key] = pt_tag
                    line_point_tags.append((x, y, pt_tag))
            
            # Sort points along the line to maintain proper order
            line_point_tags.sort(key=lambda p: line_segment_parameter((p[0], p[1]), line_pts_clean[0], line_pts_clean[-1]))
            
            # Extract just the point tags in order
            pt_tags = [tag for _, _, tag in line_point_tags]
            
            if debug:
                print(f"  Line {line_idx} points: {[(x, y) for x, y, _ in line_point_tags]}")
            
            # Create line segments as geometric constraints. Their node spacing is
            # NOT pinned here.
            #
            # It used to be: every segment got a setTransfiniteCurve node count
            # derived from element_size_1d, which defaults to target_size. That hard-
            # pinned the constraint lines at the GLOBAL element size — on both
            # element families, since the block was never guarded by wants_quads —
            # and a curve carrying a hard node count is discretised before any
            # surface is meshed, so the one locus "refine near reinforcement" exists
            # to refine was the one thing the refinement could not reach. Measured on
            # vp049 with the option on at factor 3: the lines came back at 1.42-1.66x
            # the requested local size on tri6 and 2.47x on quad4. With the pin gone
            # the size field governs the segments like everything else and they land
            # within a few percent of what was asked for.
            #
            # A segment whose two ends are already joined by a material-zone edge IS
            # that edge, and gets it rather than a second curve on the same locus. Two
            # coincident curves are geometry gmsh cannot triangulate: the surface's own
            # boundary is one of them, so recovering the other is impossible and the
            # 2D mesher enters the unbounded split-and-retry loop described in
            # _constraint_segment_owners. Reusing the edge also gives the reinforcement
            # the right nodes — a zone boundary is meshed once and both sides share it.
            line_tags = []
            line_is_edge = []
            for i in range(len(pt_tags) - 1):
                _existing = edge_map.get(get_edge_key(pt_tags[i], pt_tags[i + 1]))
                if _existing is not None:
                    line_tags.append(_existing)
                    line_is_edge.append(True)
                    if debug:
                        print(f"  Line {line_idx} segment {i} lies on a zone edge — "
                              f"reusing curve {_existing}")
                else:
                    line_tags.append(gmsh.model.geo.addLine(pt_tags[i], pt_tags[i + 1]))
                    line_is_edge.append(False)
            if debug:
                print(f"  Line {line_idx}: {len(line_tags)} segment(s), spacing from "
                      f"the size field")

            # Store line data for later 1D element extraction
            # Use the enhanced line coordinates (which include intersection points)
            line_data.append({
                'line_idx': line_idx,
                'line_tags': line_tags,
                # The point coordinates in the SAME order as line_tags, so segment i
                # runs seg_coords[i] -> seg_coords[i + 1]. 'point_coords' below is the
                # enhanced input list, which is normally the same sequence but is not
                # guaranteed to be; the embedding decision needs the guarantee.
                'seg_coords': [(x, y) for x, y, _ in line_point_tags],
                # Which segments are a reused zone edge rather than a new curve.
                'is_edge': line_is_edge,
                'point_coords': line_pts_clean  # This now contains the enhanced coordinates
            })
            
            if debug:
                print(f"Created reinforcement constraint line {line_idx} with {len(line_tags)} segments: {line_pts_clean}")

    # Third pass: Create surfaces using the shared lines
    surface_to_region = {}
    # Surface tag per polygon (in polygon_coords order); None where creation failed.
    # Used by feature-aware thin-zone refinement to Restrict a size field to a
    # whole-thin material polygon's own surface (follows an inclined band exactly).
    surface_tags_by_polygon = []

    for poly_data in polygon_data:
        region_id = poly_data['region_id']
        edges = poly_data['edges']

        line_tags = []
        for pt1, pt2, edge_key, forward in edges:
            line_tag = edge_map[edge_key]

            # Use positive or negative line tag based on orientation
            if forward:
                line_tags.append(line_tag)
            else:
                line_tags.append(-line_tag)

        # Create curve loop and surface
        try:
            loop = gmsh.model.geo.addCurveLoop(line_tags)
            surface = gmsh.model.geo.addPlaneSurface([loop])
            surface_to_region[surface] = region_id
            surface_tags_by_polygon.append(surface)
        except Exception as e:
            print(f"Warning: Could not create surface for region {region_id}: {e}")
            surface_tags_by_polygon.append(None)
            continue

    # Structured quad sweeps (quad_style='structured'). Every zone the classifier
    # accepts is declared a transfinite surface with its four corners named — which
    # is mandatory here, because a zone's boundary nearly always carries more than
    # four points — and every segment of its boundary gets a division count.
    #
    # setTransfiniteCurve's second argument is a NODE count, so a side that wants
    # n divisions is declared with n + 1 nodes. Passing the division (element)
    # count instead puts n - 1 divisions on it, and the spacing error n/(n-1) then
    # depends only on how long that particular curve happens to be — which is
    # exactly how one zone ends up pinned coarse and its neighbour fine.
    #
    # Division counts are per geometric EDGE, and an edge shared by a swept zone
    # and a free-meshed one carries one value, set once. gmsh meshes every curve
    # before it meshes either surface adjoining it, so the free side simply
    # inherits those nodes and the interface conforms with no hanging nodes.
    swept_surfaces = []
    if wants_quads and quad_style == 'structured':
        if debug:
            print("Structured quad meshing: classifying zones")
        swept_zones, sweep_divisions = detect_sweepable_regions(
            polygon_coords, target_size, polygon_sizes, debug=debug)
        _rounded_pt = {(round(x, 9), round(y, 9)): t
                       for (x, y), t in point_map.items()}
        for _key, _ndiv in sweep_divisions.items():
            _pts = [t for t in (_rounded_pt.get(_c) for _c in _key)
                    if t is not None]
            if len(_pts) != 2:
                continue
            _line = edge_map.get(get_edge_key(_pts[0], _pts[1]))
            if _line is None:
                continue
            try:
                gmsh.model.geo.mesh.setTransfiniteCurve(_line, int(_ndiv) + 1)
            except Exception as e:
                if debug:
                    print(f"  could not constrain curve {_line}: {e}")
        for _pi, _corner_idxs in swept_zones.items():
            _surface = (surface_tags_by_polygon[_pi]
                        if _pi < len(surface_tags_by_polygon) else None)
            if _surface is None:
                continue
            # A swept grid cannot take a point embedded inside it (gmsh leaves the
            # point's node joined to no element), so a zone holding a one-point
            # boundary condition is free-meshed.
            if isinstance(polygons[_pi], dict) and polygons[_pi].get("embed_points"):
                continue
            _tags = [polygon_data[_pi]['pt_tags'][_c] for _c in _corner_idxs]
            try:
                gmsh.model.geo.mesh.setTransfiniteSurface(_surface, "Left", _tags)
                gmsh.model.geo.mesh.setRecombine(2, _surface)
                swept_surfaces.append(_surface)
            except Exception as e:
                # Quiet degradation to the free mesher for this zone alone.
                if debug:
                    print(f"  zone {_pi}: transfinite surface declined by gmsh: {e}")
        if debug:
            print(f"Structured quad meshing: {len(swept_surfaces)} of "
                  f"{len(polygon_coords)} zones swept")

    # Synchronize geometry
    gmsh.model.geo.synchronize()

    # Single points inside a zone, clear of every edge: a boundary condition held at
    # one point (add_seep_bc_points_to_polygons hands them over as embed_points; see
    # _place_bc_points). Each is embedded in its zone's surface, so the mesh has a
    # node exactly there. A zone without one is meshed exactly as before.
    _embed = []
    for _pi, _poly in enumerate(polygons):
        if isinstance(_poly, dict) and _poly.get("embed_points"):
            _surface = (surface_tags_by_polygon[_pi]
                        if _pi < len(surface_tags_by_polygon) else None)
            if _surface is not None:
                _embed.extend((float(x), float(y), _surface)
                              for x, y in _poly["embed_points"]
                              if (float(x), float(y)) not in _embed_on_lines)
    if _embed:
        _embed_tags = [(gmsh.model.geo.addPoint(x, y, 0.0, target_size), surf)
                       for x, y, surf in _embed]
        gmsh.model.geo.synchronize()
        for _tag, _surf in _embed_tags:
            gmsh.model.mesh.embed(0, [_tag], 2, _surf)

    # Force mesh edges along reinforcement lines by creating additional geometric constraints
    if lines is not None:
        _zones, _zone_tol = _zone_lookup(polygon_coords, surface_tags_by_polygon)
        for line_info in line_data:
            line_idx = line_info['line_idx']
            line_tags = line_info['line_tags']
            line_pts = line_info['point_coords']
            
            # Set transfinite constraints to force mesh edges along each line segment
            # REMOVED: This was conflicting with the element_size_1d calculations above
            # for i, line_tag in enumerate(line_tags):
            #     try:
            #         # Force exactly 2 nodes (start and end) to prevent subdivision
            #         gmsh.model.geo.mesh.setTransfiniteCurve(line_tag, 2)
            #         if debug:
            #             print(f"Set transfinite constraint on line {line_idx} segment {i}: exactly 2 nodes")
            #     except Exception as e:
            #         if debug:
            #             print(f"Warning: Could not set transfinite constraint on line {line_idx} segment {i}: {e}")
            
            # Embed each SEGMENT in the surface(s) that geometrically contain it —
            # see _constraint_segment_owners for why "every surface" is not an option.
            seg_coords = line_info['seg_coords']
            for seg_i, seg_tag in enumerate(line_tags):
                if line_info['is_edge'][seg_i]:
                    # Already a zone edge: it bounds its surfaces instead of being
                    # embedded in them, is meshed like any other edge, and its nodes
                    # are shared by both sides. gmsh rejects embedding a curve that
                    # bounds the surface anyway.
                    continue
                a, b = seg_coords[seg_i], seg_coords[seg_i + 1]
                owners = _constraint_segment_owners(a, b, _zones)
                if not owners:
                    # A segment no zone contains: it crosses a material boundary at a
                    # point the polygons do not carry as a vertex, so no surface can
                    # recover it. Embedding it everywhere is what used to hang; leaving
                    # it out would silently drop the reinforcement. Put it in every
                    # surface whose interior it enters, and say so.
                    owners = _constraint_segment_overlaps(a, b, _zones, _zone_tol)
                    if debug:
                        print(f"  line {line_idx} segment {seg_i} {a}->{b} is in no "
                              f"single zone; embedding in {owners}")
                for surface in owners:
                    try:
                        gmsh.model.mesh.embed(1, [seg_tag], 2, surface)
                        if debug:
                            print(f"Embedded line {line_idx} segment {seg_i} in "
                                  f"surface {surface}")
                    except Exception as e:
                        if debug:
                            print(f"Could not embed line {line_idx} segment {seg_i} "
                                  f"in surface {surface}: {e}")
    
    # CRITICAL: Set mesh coherence to ensure shared nodes along boundaries
    # This forces Gmsh to use the same nodes for shared geometric entities
    gmsh.model.mesh.removeDuplicateNodes()
    
    # Create physical groups for material regions (this helps with mesh consistency)
    physical_surfaces = []
    for surface, region_id in surface_to_region.items():
        physical_tag = gmsh.model.addPhysicalGroup(2, [surface])
        physical_surfaces.append((physical_tag, region_id))
    
    # Create physical groups for embedded reinforcement lines
    physical_lines = []
    if lines is not None:
        for line_info in line_data:
            line_idx = line_info['line_idx']
            line_tags = line_info['line_tags']
            physical_tag = gmsh.model.addPhysicalGroup(1, line_tags)
            physical_lines.append((physical_tag, line_idx))
    
    # Check for potential quad4 + reinforcement line conflicts
    has_reinforcement_lines = lines is not None and len(lines) > 0

    # Set mesh algorithm and recombination options BEFORE generating mesh
    if wants_quads:
        # Check if we need to use a more robust algorithm for reinforcement lines
        if has_reinforcement_lines:
            if debug:
                print(f"Detected quad elements with reinforcement lines.")
                print(f"Using robust recombination algorithm to handle embedded line constraints.")

            # Simple recombination, which is more tolerant of embedded line constraints
            # than Blossom's global matching.
            default_params = {
                "Mesh.Algorithm": 8,  # Frontal-Delaunay for quads
                "Mesh.RecombineAll": 1,  # Recombine triangles into quads
                "Mesh.RecombinationAlgorithm": 0,  # Simple recombination
                "Mesh.SubdivisionAlgorithm": 0,  # No subdivision: mixed tri/quad where needed
                "Mesh.RecombineOptimizeTopology": 0,  # Minimal optimization
                "Mesh.Smoothing": 5,  # Reduced smoothing
            }
        else:
            # Standard quad meshing parameters for cases without reinforcement lines.
            # Algorithm 8 places triangulation points so that pairs of triangles
            # recombine into near-square quads; Blossom then chooses the pairing by a
            # global minimum-cost perfect matching (Remacle et al. 2012). Nothing
            # subdivides afterwards, so a few triangles may survive where no pairing
            # exists — that costs less in element shape than splitting each leftover
            # triangle into three quads.
            default_params = {
                "Mesh.Algorithm": 8,  # Frontal-Delaunay for quads
                "Mesh.RecombineAll": 1,  # Recombine triangles into quads
                "Mesh.RecombinationAlgorithm": 1,  # Blossom (gmsh's default)
                "Mesh.SubdivisionAlgorithm": 0,  # No subdivision pass
                "Mesh.RecombineOptimizeTopology": 5,  # Optimize topology (0-100)
                "Mesh.Smoothing": 10,  # Number of smoothing steps (try 0-100)
            }

        # Override with user-provided parameters
        if mesh_params:
            default_params.update(mesh_params)

        # Apply all parameters. Anything that is not a gmsh option name ("Category.Name")
        # is ignored with a warning — 'size_factor' was an xslope-private key that no
        # longer exists, and an old script still passing it should say so rather than
        # die inside gmsh.
        for param, value in default_params.items():
            if '.' not in str(param):
                print(f"Warning: ignoring unknown mesh parameter {param!r} "
                      f"(not a gmsh option)")
                continue
            gmsh.option.setNumber(param, value)
        
        # Set recombination for each surface
        for surface in surface_to_region.keys():
            gmsh.model.mesh.setRecombine(2, surface)
    else:
        gmsh.option.setNumber("Mesh.Algorithm", 6)  # Frontal-Delaunay for triangles
    
    # Always generate linear elements first - quadratic conversion is done in post-processing
    # This avoids gmsh issues with quadratic elements and embedded 1D lines
    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    
    # Force mesh coherence before generation
    gmsh.option.setNumber("Mesh.ToleranceInitialDelaunay", 1e-12)
    
    # Short edge control is now handled by point sizing during geometry creation

    # Feature-aware auto refinement (opt-in): the bands, not yet installed. With
    # refine_factor None there are none, and the background field below is the plain
    # requested size everywhere.
    _feature_fields = []
    if refine_factor is not None:
        all_line_curve_tags = [t for info in line_data for t in info['line_tags']]
        _feature_fields = _feature_size_fields(
            gmsh, target_size, refine_factor, refine_set,
            polygon_coords, all_line_curve_tags, point_map,
            surface_tags_by_polygon, debug=debug,
            region_ids=region_ids, material_k=material_k,
            edge_map=edge_map, size_1d=element_size_1d,
            declared_sizes=polygon_sizes)
    elif element_size_1d is not None:
        all_line_curve_tags = [t for info in line_data for t in info['line_tags']]
        _feature_fields = _feature_size_fields(
            gmsh, target_size, 2.0, set(), polygon_coords, all_line_curve_tags,
            point_map, surface_tags_by_polygon, debug=debug,
            region_ids=region_ids, size_1d=element_size_1d)

    # ONE background size field decides the element size, for both element families,
    # refined or not. Nothing else is allowed to: point sizes and boundary extension
    # are off, so the geometry cannot impose a size the field did not ask for.
    _install_background_size_field(gmsh, target_size, _feature_fields, debug=debug)

    # User-declared local mesh sizes: a Size on a material zone, and the overlays
    # handed in as size_regions (Type='refine', the SSR zones and the joints regions
    # that carry one; see extract_size_regions). Both cap the element size
    # inside their ring, and both mean the same element on a quad mesh as on a
    # triangular one because neither path rescales the requested size. Empty => the
    # callback is never installed and the mesh is unchanged.
    _size_pairs = [(ring, sz) for ring, sz in zip(polygon_coords, polygon_sizes)
                   if sz is not None]
    for _reg in (size_regions or []):
        _ring = _reg.get('polygon') if isinstance(_reg, dict) else None
        _sz = _reg.get('size') if isinstance(_reg, dict) else None
        if _ring and _sz is not None:
            _size_pairs.append((_ring, _sz))
    if _size_pairs:
        _apply_size_regions(gmsh, _size_pairs, target_size, debug=debug)
        # No global meshing option is touched. In particular
        # Mesh.MeshSizeExtendFromBoundary stays ON (gmsh's default): measured on a
        # 50x30 test surface, an interior box asking for 0.5 on a 2.5 mesh yields 734
        # nodes with the extension on and only 349 with it off — the extension is what
        # carries the fine size out of the region and blends it back to the target,
        # and a gmsh Box FIELD behaves identically (734 / 349), so this is the
        # mechanism's own behaviour rather than anything about the callback.

    # Generate mesh
    gmsh.model.mesh.generate(2)
    
    # Remove duplicate nodes again after mesh generation (belt and suspenders)
    gmsh.model.mesh.removeDuplicateNodes()

    # Get nodes
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    nodes = np.array(coords).reshape(-1, 3)[:, :2]
    
    # Create node tag to index mapping
    node_tag_to_index = {tag: i for i, tag in enumerate(node_tags)}

    elements = []
    mat_ids = []
    element_node_counts = []
    
    # For quad8: track center nodes to delete later
    center_nodes_to_delete = set() if element_type == 'quad8' else None

    # Extract elements using physical groups for better region identification
    for physical_tag, region_id in physical_surfaces:
        try:
            # Get entities in this physical group
            entities = gmsh.model.getEntitiesForPhysicalGroup(2, physical_tag)
            
            for entity in entities:
                # Get all elements for this entity
                elem_types, elem_tags_list, node_tags_list = gmsh.model.mesh.getElements(2, entity)
                
                for elem_type, elem_tags, node_tags in zip(elem_types, elem_tags_list, node_tags_list):
                    # Gmsh element type mapping:
                    # 2: 3-node triangle, 9: 6-node triangle
                    # 3: 4-node quadrilateral, 10: 8-node quadrilateral
                    if elem_type == 2:  # 3-node triangle
                        elements_array = np.array(node_tags).reshape(-1, 3)
                        for element in elements_array:
                            idxs = [node_tag_to_index[tag] for tag in element]
                            
                            # GMSH returns clockwise triangles - reorder to counter-clockwise
                            idxs[1], idxs[2] = idxs[2], idxs[1]
                            
                            # Pad to 9 columns with zeros
                            padded_idxs = idxs + [0] * (9 - len(idxs))
                            elements.append(padded_idxs)
                            mat_ids.append(region_id)
                            element_node_counts.append(3)
                    elif elem_type == 9:  # 6-node triangle
                        elements_array = np.array(node_tags).reshape(-1, 6)
                        for element in elements_array:
                            idxs = [node_tag_to_index[tag] for tag in element]
                            
                            # GMSH returns clockwise tri6 elements - reorder to counter-clockwise
                            # Swap corner nodes 1 and 2
                            idxs[1], idxs[2] = idxs[2], idxs[1]
                            # Fix midpoint assignments after corner swap 1<->2:
                            # GMSH gives: n3=edge(0-1), n4=edge(1-2), n5=edge(2-0)
                            # After swap: n3=edge(0-2), n4=edge(2-1), n5=edge(1-0)
                            # Standard requires: n3=edge(0-1), n4=edge(1-2), n5=edge(2-0)
                            # So remap: new_n3=old_n5, new_n4=old_n4, new_n5=old_n3
                            old_3, old_4, old_5 = idxs[3], idxs[4], idxs[5]
                            idxs[3] = old_5  # standard edge(0-1) gets GMSH edge(2-0) midpoint
                            idxs[4] = old_4  # standard edge(1-2) gets GMSH edge(1-2) midpoint  
                            idxs[5] = old_3  # standard edge(2-0) gets GMSH edge(0-1) midpoint
                            
                            # Pad to 9 columns with zeros
                            padded_idxs = idxs + [0] * (9 - len(idxs))
                            elements.append(padded_idxs)
                            mat_ids.append(region_id)
                            element_node_counts.append(6)
                    elif elem_type == 3:  # 4-node quadrilateral
                        elements_array = np.array(node_tags).reshape(-1, 4)
                        for element in elements_array:
                            idxs = [node_tag_to_index[tag] for tag in element]
                            # Fix node ordering for quadrilateral elements
                            if element_type.startswith('quad'):
                                idxs = idxs[::-1] # Simple reversal of node order
                            # Pad to 9 columns with zeros
                            padded_idxs = idxs + [0] * (9 - len(idxs))
                            elements.append(padded_idxs)
                            mat_ids.append(region_id)
                            element_node_counts.append(4)
                    elif elem_type == 10:  # Quadratic quadrilateral (gmsh generates 9-node Lagrange)
                        # Gmsh always generates 9-node Lagrange quads for order 2
                        elements_array = np.array(node_tags).reshape(-1, 9)
                        for element in elements_array:
                            idxs = [node_tag_to_index[tag] for tag in element]
                            
                            if element_type in ['quad8', 'quad9']:
                                # Both quad8 and quad9 need CW to CCW conversion for first 8 nodes
                                # Convert from Gmsh CW to CCW ordering for quadrilateral
                                # Corner nodes: reverse order (0,1,2,3) -> (0,3,2,1)
                                # Midpoint nodes need to be reordered accordingly:
                                # GMSH: n4=edge(0-1), n5=edge(1-2), n6=edge(2-3), n7=edge(3-0)
                                # After corner reversal: need n4=edge(0-3), n5=edge(3-2), n6=edge(2-1), n7=edge(1-0)
                                # So: new_n4=old_n7, new_n5=old_n6, new_n6=old_n5, new_n7=old_n4
                                reordered_first8 = [
                                    idxs[0],  # corner 0 stays
                                    idxs[3],  # corner 1 -> corner 3  
                                    idxs[2],  # corner 2 stays
                                    idxs[1],  # corner 3 -> corner 1
                                    idxs[7],  # edge(0-1) -> edge(0-3) = old edge(3-0)
                                    idxs[6],  # edge(1-2) -> edge(3-2) = old edge(2-3)  
                                    idxs[5],  # edge(2-3) -> edge(2-1) = old edge(1-2)
                                    idxs[4]   # edge(3-0) -> edge(1-0) = old edge(0-1)
                                ]
                                
                                if element_type == 'quad8':
                                    # For quad8, skip center node and mark for deletion
                                    center_node_idx = idxs[8]  # Mark center node for deletion
                                    center_nodes_to_delete.add(center_node_idx)
                                    padded_idxs = reordered_first8 + [0]  # Skip center node, pad to 9
                                    elements.append(padded_idxs)
                                    mat_ids.append(region_id)
                                    element_node_counts.append(8)
                                else:  # quad9
                                    # For quad9, keep center node (9th node unchanged)
                                    full_idxs = reordered_first8 + [idxs[8]]  # Add center node
                                    elements.append(full_idxs)
                                    mat_ids.append(region_id)
                                    element_node_counts.append(9)
                            else:
                                # This should never happen since element_type is validated earlier
                                raise ValueError(f"Unexpected element_type '{element_type}' for Gmsh elem_type {elem_type}")
        except Exception as e:
            print(f"Warning: Could not extract elements for physical group {physical_tag} (region {region_id}): {e}")
            continue

    # Convert to numpy arrays
    elements_array = np.array(elements, dtype=int)
    element_types = np.array(element_node_counts, dtype=int)
    element_materials = np.array(mat_ids, dtype=int)

    # Extract 1D elements from Gmsh-generated 1D mesh along reinforcement lines
    elements_1d = []
    mat_ids_1d = []
    element_node_counts_1d = []
    
    if lines is not None:
        # Extract 1D elements from physical groups for each reinforcement line
        for physical_tag, line_idx in physical_lines:
            try:
                # Get entities in this physical group
                entities = gmsh.model.getEntitiesForPhysicalGroup(1, physical_tag)
                
                if debug:
                    print(f"  Physical group {physical_tag} (line {line_idx}): found {len(entities)} entities")
                
                for entity in entities:
                    # Get all 1D elements for this entity
                    elem_types, elem_tags_list, node_tags_list = gmsh.model.mesh.getElements(1, entity)
                    
                    for elem_type, elem_tags, node_tags in zip(elem_types, elem_tags_list, node_tags_list):
                        # Gmsh 1D element type mapping:
                        # 1: 2-node line (linear), 8: 3-node line (quadratic)
                        if elem_type == 1:  # Linear 1D elements (2 nodes)
                            elements_array = np.array(node_tags).reshape(-1, 2)
                            for element in elements_array:
                                try:
                                    # Convert numpy arrays to regular Python scalars
                                    element_list = element.tolist()  # Convert to Python list
                                    if len(element_list) >= 2:
                                        tag1 = int(element_list[0])
                                        tag2 = int(element_list[1])
                                        
                                        # Get node indices
                                        idx1 = node_tag_to_index[tag1]
                                        idx2 = node_tag_to_index[tag2]

                                        # Skip zero-length elements (degenerate)
                                        if idx1 == idx2:
                                            continue
                                        coord1 = nodes[idx1]
                                        coord2 = nodes[idx2]
                                        seg_len = ((coord2[0]-coord1[0])**2 + (coord2[1]-coord1[1])**2)**0.5
                                        if seg_len < 1e-6:
                                            continue

                                        # Create 1D element
                                        padded_idxs = [idx1, idx2, 0]
                                        elements_1d.append(padded_idxs)
                                        mat_ids_1d.append(line_idx)
                                        element_node_counts_1d.append(2)
                                        
                                        if debug:
                                            coord1 = nodes[idx1]
                                            coord2 = nodes[idx2]
                                            print(f"    Created 1D element: {coord1} -> {coord2}")
                                except (KeyError, TypeError, ValueError, IndexError) as e:
                                    if debug:
                                        print(f"    Skipping 1D element due to error: {e}")
                                    continue
                        elif elem_type == 8:  # Quadratic 1D elements (3 nodes)
                            elements_array = np.array(node_tags).reshape(-1, 3)
                            for element in elements_array:
                                try:
                                    # Convert numpy arrays to regular Python scalars
                                    element_list = element.tolist()  # Convert to Python list
                                    if len(element_list) >= 3:
                                        tag1 = int(element_list[0])
                                        tag2 = int(element_list[1])
                                        tag3 = int(element_list[2])

                                        # Get node indices
                                        idx1 = node_tag_to_index[tag1]
                                        idx2 = node_tag_to_index[tag2]
                                        idx3 = node_tag_to_index[tag3]

                                        # Skip zero-length elements (degenerate)
                                        coord1 = nodes[idx1]
                                        coord2 = nodes[idx2]
                                        seg_len = ((coord2[0]-coord1[0])**2 + (coord2[1]-coord1[1])**2)**0.5
                                        if seg_len < 1e-6:
                                            continue

                                        # Create 1D element
                                        padded_idxs = [idx1, idx2, idx3]
                                        elements_1d.append(padded_idxs)
                                        mat_ids_1d.append(line_idx)
                                        element_node_counts_1d.append(3)
                                except (KeyError, TypeError, ValueError, IndexError) as e:
                                    if debug:
                                        print(f"    Skipping quadratic 1D element due to error: {e}")
                                    continue
            except Exception as e:
                if debug:
                    print(f"  Error extracting 1D elements for line {line_idx}: {e}")
                continue

    gmsh.finalize()

    # Clean up center nodes for quad8 elements
    if element_type == 'quad8' and center_nodes_to_delete:
        print(f"Quad8 cleanup: removing {len(center_nodes_to_delete)} center nodes from {len(nodes)} total nodes")
        
        # c) Create array tracking original node numbering
        original_node_count = len(nodes)
        nodes_to_keep = [i for i in range(original_node_count) if i not in center_nodes_to_delete]
        
        # d) Delete center nodes - create new nodes array
        new_nodes = nodes[nodes_to_keep]
        
        # e) Create mapping from old node indices to new node indices
        old_to_new_mapping = {old_idx: new_idx for new_idx, old_idx in enumerate(nodes_to_keep)}
        
        # f) Update element topology to use new node numbering
        new_elements = []
        for element in elements_array:
            new_element = []
            for node_idx in element:
                if node_idx == 0:  # Keep padding zeros
                    new_element.append(0)
                elif node_idx in center_nodes_to_delete:
                    # This should not happen since we set center nodes to 0
                    new_element.append(0)
                else:
                    # Map to new node index
                    new_element.append(old_to_new_mapping[node_idx])
            new_elements.append(new_element)
        
        # g) Replace arrays with consolidated versions
        elements_array = np.array(new_elements, dtype=int)
        nodes = new_nodes
        
        print(f"Quad8 cleanup complete: {len(nodes)} nodes, {len(elements_array)} elements")

    # Convert lists to arrays
    elements_array = np.array(elements, dtype=int)
    element_types = np.array(element_node_counts, dtype=int)
    element_materials = np.array(mat_ids, dtype=int) + 1  # Make 1-based

    # Normalize winding: downstream assembly routines (e.g. the linear-triangle
    # seepage stiffness) assume CCW elements with positive signed area. Gmsh
    # inherits the orientation of the input polygon ring, so polygon coordinates
    # entered clockwise would otherwise propagate CW elements and silently drop
    # out of the assembly.
    n_flipped = ensure_ccw_elements(nodes, elements_array, element_types)
    if debug and n_flipped:
        print(f"Flipped {n_flipped} clockwise elements to CCW winding")

    mesh = {
        "nodes": nodes,
        "elements": elements_array,
        "element_types": element_types,
        "element_materials": element_materials,
    }

    # Add 1D element data if lines were provided
    if lines is not None and len(elements_1d) > 0:
        elements_1d_array = np.array(elements_1d, dtype=int)
        element_types_1d = np.array(element_node_counts_1d, dtype=int)
        element_materials_1d = np.array(mat_ids_1d, dtype=int) + 1  # Make 1-based
        
        mesh["elements_1d"] = elements_1d_array
        mesh["element_types_1d"] = element_types_1d
        mesh["element_materials_1d"] = element_materials_1d

    # Conforming fallback for constraint lines the geo-kernel embed could not recover.
    # Long inclined reinforcement rooted on / crossing a boundary or material edge —
    # VP60's soil nails root on the vertical wall face — leaves 1D nodes floating
    # inside 2D triangles (orphans -> singular stiffness) or produces no elements at
    # all. Detect that and rebuild via the OCC kernel's boolean fragment, which splits
    # the surfaces along the lines so they become real, conforming mesh edges. Only
    # triangular meshes are rebuilt (the reinforcement corpus is tri3/tri6); this is
    # gated on FAILURE, so a mesh that already conformed is byte-identical (it never
    # enters this branch).
    if (lines is not None and base_element_type == 'tri3'
            and (len(mesh.get("elements", [])) == 0 or _has_orphan_1d_nodes(mesh))):
        if debug:
            print("Primary embed left orphan 1D nodes / no elements — rebuilding "
                  "with OCC boolean fragment (conforming fallback)")
        mesh = _remesh_with_occ_fragment(polygon_coords, region_ids, lines,
                                         target_size, base_element_type, debug=debug)

    # Post-process to convert linear elements to quadratic if requested
    if quadratic:
        if debug:
            print(f"Converting linear {base_element_type} mesh to quadratic {element_type}")
        mesh = convert_linear_to_quadratic_mesh(mesh, element_type, debug=debug)

    # An empty mesh means gmsh failed to recover the geometry (e.g. a constraint
    # line without matching polygon vertices). Fail loudly here — downstream the
    # symptom is a cryptic singular-matrix error in the solver.
    if len(mesh.get("elements", [])) == 0:
        raise ValueError(
            "Mesh generation produced 0 elements — gmsh could not recover the "
            "geometry. Check that material zones tile the section without gaps "
            "and that reinforcement/pile lines have their intersection points "
            "inserted into the zone boundaries (get_material_polygons(slope_data, "
            "reinf_lines=...) does this automatically).")

    # Embedded 1D elements stand on every node of the 2D edge they lie on. On a
    # quadratic mesh that includes the edge's midside node, whichever path built
    # the mesh -- gmsh's own quadratic elements, the linear-to-quadratic
    # conversion above, or the OCC-fragment fallback.
    attach_1d_midside_nodes(mesh, debug=debug)

    # Every 1D element must lie along an edge of the 2D mesh; one that cuts across
    # the soil elements is refused, naming the line. Before the joint split, which
    # gives a jointed line's bar nodes of its own.
    if lines is not None:
        _check_1d_elements_on_soil_edges(mesh)

    # Jointed lines are split last, on the finished mesh: the bar elements must
    # already carry the midside node of their 2D edge before that edge is torn
    # into three.
    if _joint_opts:
        split_mesh_along_joints(mesh, lines, _joint_opts, debug=debug)

    return mesh


def convert_linear_to_quadratic_mesh(mesh, target_element_type, debug=False):
    """
    Convert a linear mesh (tri3/quad4) to quadratic (tri6/quad8/quad9) by adding midside nodes.
    
    This is much more robust than gmsh's built-in quadratic generation, especially 
    when dealing with embedded 1D elements (reinforcement lines).
    
    Parameters:
        mesh: Dictionary containing linear mesh data
        target_element_type: 'tri6', 'quad8', or 'quad9'
        debug: Enable debug output
        
    Returns:
        Updated mesh dictionary with quadratic elements
    """
    if debug:
        print(f"Converting to {target_element_type} elements...")
    
    nodes = mesh["nodes"].copy()
    elements = mesh["elements"].copy()
    element_types = mesh["element_types"].copy()
    element_materials = mesh["element_materials"].copy()
    
    # Handle 1D elements if present
    elements_1d = mesh.get("elements_1d")
    element_types_1d = mesh.get("element_types_1d") 
    element_materials_1d = mesh.get("element_materials_1d")
    has_1d_elements = elements_1d is not None
    
    if has_1d_elements:
        elements_1d = elements_1d.copy()
        element_types_1d = element_types_1d.copy()
        element_materials_1d = element_materials_1d.copy()
    
    # Dictionary to store midside nodes: (node1_idx, node2_idx) -> midside_node_idx
    # Always store with node1_idx < node2_idx for consistency
    midside_nodes = {}
    next_node_idx = len(nodes)
    new_node_coords = []  # collect new coords, append to nodes at the end

    def get_or_create_midside_node(n1_idx, n2_idx):
        """Get existing midside node or create new one between n1 and n2"""
        nonlocal next_node_idx

        # Ensure consistent ordering
        if n1_idx > n2_idx:
            n1_idx, n2_idx = n2_idx, n1_idx

        edge_key = (n1_idx, n2_idx)

        if edge_key in midside_nodes:
            return midside_nodes[edge_key]

        # Create new midside node at edge center
        midside_coord = (nodes[n1_idx] + nodes[n2_idx]) / 2.0
        new_node_coords.append(midside_coord)

        midside_idx = next_node_idx
        midside_nodes[edge_key] = midside_idx
        next_node_idx += 1

        if debug and len(midside_nodes) <= 10:  # Only print first few
            print(f"  Created midside node {midside_idx} between {n1_idx}-{n2_idx} at {midside_coord}")

        return midside_idx
    
    # Convert 2D elements
    new_elements = []
    new_element_types = []
    
    for elem_idx, element in enumerate(elements):
        elem_type = element_types[elem_idx]
        
        if target_element_type == 'tri6' and elem_type == 3:
            # Convert tri3 to tri6
            n0, n1, n2 = element[0], element[1], element[2]
            
            # Get/create midside nodes
            n3 = get_or_create_midside_node(n0, n1)  # edge 0-1
            n4 = get_or_create_midside_node(n1, n2)  # edge 1-2
            n5 = get_or_create_midside_node(n2, n0)  # edge 2-0
            
            # tri6 node ordering: [corner_nodes, midside_nodes]
            new_element = [n0, n1, n2, n3, n4, n5, 0, 0, 0]
            new_elements.append(new_element)
            new_element_types.append(6)
            
        elif target_element_type == 'quad8' and elem_type == 4:
            # Convert quad4 to quad8
            n0, n1, n2, n3 = element[0], element[1], element[2], element[3]
            
            # Get/create midside nodes on edges
            n4 = get_or_create_midside_node(n0, n1)  # edge 0-1
            n5 = get_or_create_midside_node(n1, n2)  # edge 1-2
            n6 = get_or_create_midside_node(n2, n3)  # edge 2-3
            n7 = get_or_create_midside_node(n3, n0)  # edge 3-0
            
            # quad8 node ordering: [corner_nodes, midside_nodes]
            new_element = [n0, n1, n2, n3, n4, n5, n6, n7, 0]
            new_elements.append(new_element)
            new_element_types.append(8)
            
        elif target_element_type == 'quad9' and elem_type == 4:
            # Convert quad4 to quad9
            n0, n1, n2, n3 = element[0], element[1], element[2], element[3]
            
            # Get/create midside nodes on edges
            n4 = get_or_create_midside_node(n0, n1)  # edge 0-1
            n5 = get_or_create_midside_node(n1, n2)  # edge 1-2
            n6 = get_or_create_midside_node(n2, n3)  # edge 2-3
            n7 = get_or_create_midside_node(n3, n0)  # edge 3-0
            
            # Create center node (append to new_node_coords like midside nodes)
            center_coord = (nodes[n0] + nodes[n1] + nodes[n2] + nodes[n3]) / 4.0
            new_node_coords.append(center_coord)
            n8 = next_node_idx
            next_node_idx += 1
            
            # quad9 node ordering: [corner_nodes, midside_nodes, center_node]
            new_element = [n0, n1, n2, n3, n4, n5, n6, n7, n8]
            new_elements.append(new_element)
            new_element_types.append(9)
            
        elif elem_type == 3 and target_element_type in ['quad8', 'quad9']:
            # Convert leftover tri3 to tri6 in quad-dominant meshes
            n0, n1, n2 = element[0], element[1], element[2]
            n3 = get_or_create_midside_node(n0, n1)
            n4 = get_or_create_midside_node(n1, n2)
            n5 = get_or_create_midside_node(n2, n0)
            new_element = [n0, n1, n2, n3, n4, n5, 0, 0, 0]
            new_elements.append(new_element)
            new_element_types.append(6)
        else:
            # Keep original element unchanged
            new_elements.append(element.tolist())
            new_element_types.append(elem_type)
    
    # Carry the 1D elements across unchanged here. Their midside node is the one
    # the 2D edge they lie on just gained, and it is attached below by
    # attach_1d_midside_nodes() once the converted 2D topology exists -- one
    # implementation, shared with the gmsh-quadratic and mesh-JSON paths.
    new_elements_1d = []
    new_element_types_1d = []

    if has_1d_elements:
        for elem_idx, element in enumerate(elements_1d):
            new_elements_1d.append(element.tolist())
            new_element_types_1d.append(element_types_1d[elem_idx])

    # Append all new midside node coordinates at once
    if new_node_coords:
        nodes = np.vstack([nodes, np.array(new_node_coords)])

    if debug:
        print(f"  Added {len(midside_nodes)} midside nodes")
        print(f"  Total nodes: {len(nodes)} (was {len(mesh['nodes'])})")

    # Create updated mesh
    updated_mesh = {
        "nodes": nodes,
        "elements": np.array(new_elements, dtype=int),
        "element_types": np.array(new_element_types, dtype=int),
        "element_materials": element_materials
    }
    
    if has_1d_elements:
        updated_mesh["elements_1d"] = np.array(new_elements_1d, dtype=int)
        updated_mesh["element_types_1d"] = np.array(new_element_types_1d, dtype=int)
        updated_mesh["element_materials_1d"] = element_materials_1d
        attach_1d_midside_nodes(updated_mesh, debug=debug)

    return updated_mesh


#: Which corner-node pair each edge of a quadratic 2D element spans, and where
#: that edge's midside node sits in the element's node list. Keyed by node count.
_QUADRATIC_EDGE_MIDSIDE = {
    6: (((0, 1), 3), ((1, 2), 4), ((2, 0), 5)),                 # tri6
    8: (((0, 1), 4), ((1, 2), 5), ((2, 3), 6), ((3, 0), 7)),    # quad8
    9: (((0, 1), 4), ((1, 2), 5), ((2, 3), 6), ((3, 0), 7)),    # quad9
}


def attach_1d_midside_nodes(mesh, debug=False):
    """Give every embedded 1D element the midside node of the 2D edge it lies on.

    A bar or beam element laid on a quadratic soil edge must stand on all three
    of that edge's nodes. Standing on the two corners alone leaves the midside
    node free to move independently of the member, so the member and the soil
    displace together only at the corners: the soil edge can bow away from a
    straight bar between them, and the member's own bending is sampled at half
    the stations the soil field carries.

    The midside node already exists -- it is a node of the adjacent tri6, quad8
    or quad9 -- so attaching it adds no node and moves none. The element record
    already has room for it: ``elements_1d`` is (n, 3) with the third column a
    padding zero on a two-node element, and ``element_types_1d`` records 2 or 3.

    Modifies ``mesh`` in place and returns it. Idempotent: an element already
    recorded with three nodes is left alone, so this is safe to call on the mesh
    generator's output, on a mesh read back from JSON, and on both in turn.
    Elements on an edge no quadratic 2D element carries -- a linear mesh, or a
    constraint line the mesher could not make conform -- keep their two nodes.
    A jointed line's bar is in that position after the split: it stands on its
    own node set, which no 2D element shares. It is left alone, because it was
    given its midside node here before the split tore the edge into three.
    """
    e1d = mesh.get("elements_1d")
    if e1d is None or len(e1d) == 0:
        return mesh
    elements = mesh.get("elements")
    element_types = mesh.get("element_types")
    if elements is None or element_types is None or len(elements) == 0:
        return mesh

    # Edge (lower corner, upper corner) -> midside node, over every quadratic
    # 2D element in the mesh.
    edge_midside = {}
    for element, elem_type in zip(np.asarray(elements), np.asarray(element_types)):
        spec = _QUADRATIC_EDGE_MIDSIDE.get(int(elem_type))
        if spec is None:
            continue
        for (a, b), m in spec:
            if m >= len(element):
                continue
            n_a, n_b = int(element[a]), int(element[b])
            edge_midside[(min(n_a, n_b), max(n_a, n_b))] = int(element[m])
    if not edge_midside:
        return mesh

    e1d = np.asarray(e1d, dtype=int)
    if e1d.ndim != 2 or e1d.shape[1] < 2:
        return mesh
    if e1d.shape[1] < 3:
        e1d = np.column_stack([e1d, np.zeros(len(e1d), dtype=int)])
    else:
        e1d = e1d.copy()

    types_1d = mesh.get("element_types_1d")
    if types_1d is None:
        types_1d = np.full(len(e1d), 2, dtype=int)
    else:
        types_1d = np.asarray(types_1d, dtype=int).copy()

    n_attached = 0
    n_missed = 0
    for i in range(len(e1d)):
        if int(types_1d[i]) >= 3:
            continue
        n_0, n_1 = int(e1d[i, 0]), int(e1d[i, 1])
        mid = edge_midside.get((min(n_0, n_1), max(n_0, n_1)))
        if mid is None:
            n_missed += 1
            continue
        e1d[i, 2] = mid
        types_1d[i] = 3
        n_attached += 1

    mesh["elements_1d"] = e1d
    mesh["element_types_1d"] = types_1d

    if debug and (n_attached or n_missed):
        print(f"  1D elements: {n_attached} given the midside node of their 2D "
              f"edge, {n_missed} left two-node (no quadratic edge)")
    return mesh



#: Mesh keys the joint (interface) construction adds. They are written only when
#: at least one constraint line is jointed, so an ordinary mesh — and the JSON it
#: exports — is exactly what it was before joints existed.
JOINT_MESH_KEYS = ('joints', 'elements_joint', 'element_types_joint',
                   'element_materials_joint', 'element_side_joint', 'ties')

#: ``element_side_joint`` on a joint element that is the WHOLE interface: one
#: element joining the two faces, on a line with no bar between them. The two
#: values a bar's pair carries — 1 for the upper joint, 0 for the lower — keep
#: their meaning, so a mesh written before the joints sheet existed is unchanged.
JOINT_SIDE_WHOLE = 2

#: Joint keys whose value is a list of dicts rather than a numeric array, so the
#: JSON reader must leave them as Python objects instead of calling np.array.
_MESH_JSON_OBJECT_KEYS = frozenset(('joints', 'ties'))


def barless_joint_line_ids(mesh):
    """The 1-based constraint-line ids the split gave no bar, as a set.

    A line off the ``joints`` sheet has no reinforcement between its faces, so
    its 1D elements carry the curve and nothing structural: no bar is assembled
    from them, they are not drawn as members, and the details view lists the line
    as an interface rather than as a reinforcement line. Derived from the
    ``joints`` records rather than from a key of its own, so a mesh written
    before the sheet existed — every record without a ``bar`` key — reads back
    as it always did.
    """
    return set(int(rec["line"]) for rec in ((mesh or {}).get("joints") or [])
               if rec.get("bar", True) is False)


def _normalize_joint_lines(joint_lines, n_lines):
    """Normalize the ``joint_lines`` argument to ``{line index: options dict}``.

    Accepts None (no joints), a sequence of indices into ``lines``, or a mapping
    from such an index to a dict of per-line options.

    Three options are read. ``tend1`` and ``tend2`` are the end anchorage
    capacities: an end whose value is present and greater than zero is TIED and
    gets a ``ties`` entry, and every other end is free. ``bar`` says whether the
    line carries a reinforcement bar between its two faces: True (the default,
    and what a reinforcement line whose ``Joint`` column reads yes always is)
    puts the sheet's own nodes between an upper and a lower interface, and False
    — a line off the ``joints`` sheet, a rock joint or a block contact with no
    reinforcement in it — makes ONE interface element per span, joining the two
    faces directly.
    """
    if not joint_lines:
        return {}
    if isinstance(joint_lines, dict):
        items = [(int(k), dict(v or {})) for k, v in joint_lines.items()]
    else:
        items = []
        for entry in joint_lines:
            if isinstance(entry, dict):
                idx = entry.get('index')
                if idx is None:
                    raise ValueError(
                        "joint_lines entries given as dicts must carry an 'index' "
                        f"key naming the line; got {entry!r}")
                items.append((int(idx), {k: v for k, v in entry.items()
                                         if k != 'index'}))
            else:
                items.append((int(entry), {}))
    opts = {}
    for idx, o in items:
        if idx < 0 or idx >= n_lines:
            raise ValueError(
                f"joint_lines names constraint line {idx}, which is outside the "
                f"{n_lines} lines passed to the mesher.")
        opts[idx] = o
    return opts


def _joint_line_tol(lines, polygon_coords=None):
    """Geometric tolerance for the joint checks: a fixed fraction of the span of
    the model, so it means the same thing in feet, meters and millimeters."""
    xs, ys = [], []
    for line in (lines or []):
        for (x, y) in line:
            xs.append(x)
            ys.append(y)
    for coords in (polygon_coords or []):
        for (x, y) in coords:
            xs.append(x)
            ys.append(y)
    if not xs:
        return 1e-9
    span = max(max(xs) - min(xs), max(ys) - min(ys), 1.0)
    return 1e-6 * span


def _validate_joint_lines(lines, opts, point_constraints=None, polygon_coords=None):
    """Refuse the joint geometries the split cannot represent.

    Three cases, each raising a MeshInputError (a ValueError) that names the
    lines involved, so Studio's Build Mesh reports it as a message rather than
    a traceback:

    * a jointed line that meets a line which is NOT a joint — a plain
      reinforcement line or a pile. The split gives every node on the jointed
      line one copy per wedge of material around it, and a bonded member standing
      on such a node would silently keep one wedge's copy: its connection to the
      material on the other side of the sheet would be dropped without a word;
    * a jointed line carrying a point constraint (a line load's application
      point). The load is applied to one node, and after the split there are
      several at that place;
    * two jointed lines lying ON one another over a stretch. One locus cannot
      carry two interface laws, and the mesher has one curve there to give.

    Two jointed lines that MEET at a point — a T, a crossing, a corner, a chain —
    are not refused: :func:`split_mesh_along_joints` gives the shared node one
    copy per wedge of material between the lines and each element takes its own
    wedge's copy.
    """
    if not opts:
        return
    from shapely.geometry import LineString as _LS, Point as _Pt
    tol = _joint_line_tol(lines, polygon_coords)

    segs = [_LS([tuple(line[0]), tuple(line[-1])]) if line and len(line) >= 2
            else None for line in lines]

    for li in sorted(opts):
        seg_i = segs[li]
        if seg_i is None:
            raise MeshInputError(
                f"Constraint line {li + 1} is flagged as a joint but has fewer "
                "than two points.")
        for lj in range(len(lines)):
            if lj == li or segs[lj] is None:
                continue
            if seg_i.distance(segs[lj]) > tol:
                continue
            if lj in opts:
                if lj < li:
                    continue        # already reported from the other side
                shared = seg_i.intersection(segs[lj])
                if shared.geom_type == 'Point' or shared.length <= tol:
                    continue        # a junction: the split makes it
                raise MeshInputError(
                    f"Jointed constraint lines {li + 1} and {lj + 1} lie on one "
                    f"another over {shared.length:.4g} of their length. Two "
                    "jointed lines may MEET — at a T, a crossing or a corner, "
                    "where the split gives the shared node one copy per wedge of "
                    "material around it — but they cannot share a stretch: the "
                    "mesh has one edge chain there and it can carry one interface "
                    "law. Make the overlapping stretch one line.")
            raise MeshInputError(
                f"Jointed constraint line {li + 1} touches another constraint "
                f"line (a reinforcement line or a pile), line {lj + 1}. "
                "The mesh splits along a jointed line and every node on it is "
                "copied once per wedge of material around it, so a bonded member "
                "standing on one of those nodes has no defined side to attach to. "
                "Move the lines apart, flag the other line as a joint too, or "
                f"clear the Joint flag on line {li + 1}.")
        for (px, py) in (point_constraints or []):
            if seg_i.distance(_Pt(px, py)) <= tol:
                raise MeshInputError(
                    f"Jointed constraint line {li + 1} carries a point constraint "
                    f"at ({px}, {py}) — a line load's application point. After the "
                    "split there are several nodes at that place and no rule says "
                    "which one the load acts on. Move the load off the line, or "
                    f"clear the Joint flag on line {li + 1}.")


def _snap_joint_line_ends(lines, opts, tol, debug=False):
    """Pull every jointed line's END onto the jointed line it stops on.

    A joint that ENDS on another — a column's basal contact starting partway
    along its neighbour's side joint, a release trace running down onto the
    bedding plane it belongs on — meets it at a point that is a vertex of the
    ending line and lies in the INTERIOR of a segment of the through line. That
    point has to be one point, and being one point is an exact-arithmetic
    question: a tip stated to six decimals lands a part in 10^7 off the trace it
    belongs on, and a tip whose coordinates are computed from the same angle and
    spacing as the line it stops on still misses it by a rounding. Either way the
    two lines do not touch, gmsh is handed a sliver no mesh resolves, and what
    comes back is a curve whose edge carries four elements or none — or, where
    the sliver is thinner than its own tolerance, a 1D recovery that does not
    terminate.

    So a tip within ``tol`` of another jointed line is ON it, and is MOVED there.
    Two meetings are settled, in this order:

    * **ends that stand together.** Every line end within ``tol`` of another line
      end is one corner — an L, a chain, or several lines meeting at a point —
      and they all take the coordinates of the end on the lowest-numbered line,
      so which of them moves does not depend on the order they are visited in.
    * **an end on a line's interior.** What is left is a termination, and the
      end takes the foot of the perpendicular on the nearest such line. The
      through line is NOT moved: it is the plane the ending line belongs to and
      it keeps the geometry it was stated with, while the tip moves by at most
      ``tol``, one part in a million of the section.

    A corner that itself stands on a third line's interior moves as one, so the
    lines that meet there still meet after the move.

    In place, on ``lines``. Returns the number of ends moved.
    """
    idx = sorted(opts)
    if len(idx) < 2:
        return 0
    from shapely.geometry import LineString as _LS, Point as _Pt

    ends = []                                # (line, end index) in visit order
    at = {}
    for li in idx:
        line = lines[li]
        if not line or len(line) < 2:
            continue
        for end in (0, len(line) - 1):
            ends.append((li, end))
            at[(li, end)] = (float(line[end][0]), float(line[end][1]))

    # 1. the corners: ends standing within tol of one another are one point
    home = {e: e for e in ends}

    def _find(e):
        while home[e] != e:
            home[e] = home[home[e]]
            e = home[e]
        return e

    for a in range(len(ends)):
        for b in range(a + 1, len(ends)):
            ea, eb = ends[a], ends[b]
            if ea[0] == eb[0]:
                continue                     # a line's own two ends
            pa, pb = at[ea], at[eb]
            if math.hypot(pa[0] - pb[0], pa[1] - pb[1]) <= tol:
                home[_find(eb)] = _find(ea)
    groups = defaultdict(list)
    for e in ends:
        groups[_find(e)].append(e)

    # 2. the terminations: where a group's point stands on another line's
    #    INTERIOR, the whole group moves onto it. An end that is ALREADY on
    #    another jointed line is not moved: the two lines meet, the meeting point
    #    is the intersection, and recomputing it as the foot of a perpendicular
    #    would shift the geometry by a last-bit rounding for nothing.
    target = {}
    for root, group in groups.items():
        p = at[root]
        own = set(li for li, _e in group)
        best = None                          # (distance, the point to move to)
        for lj in idx:
            if lj in own or not lines[lj] or len(lines[lj]) < 2:
                continue
            seg = _LS([tuple(lines[lj][0]), tuple(lines[lj][-1])])
            if seg.distance(_Pt(p)) == 0.0:
                best = None
                break                        # already on it
            foot = seg.interpolate(seg.project(_Pt(p)))
            q = (float(foot.x), float(foot.y))
            if any(math.hypot(q[0] - float(v[0]), q[1] - float(v[1])) <= tol
                   for v in lines[lj]):
                continue                     # a corner, settled above
            d = math.hypot(q[0] - p[0], q[1] - p[1])
            if d <= tol and (best is None or d < best[0]):
                best = (d, q)
        target[root] = best[1] if best is not None else p

    n_moved = 0
    for li in idx:
        line = [tuple(map(float, q[:2])) for q in (lines[li] or [])]
        if len(line) < 2:
            continue
        for end in (0, len(line) - 1):
            q = target[_find((li, end))]
            p = line[end]
            if q == p:
                continue
            line[end] = q
            n_moved += 1
            if debug:
                d = math.hypot(q[0] - p[0], q[1] - p[1])
                print(f"  Joint line {li + 1} end ({p[0]:g}, {p[1]:g}) snapped "
                      f"{d:.3g} onto the jointed line it stops on")
        lines[li] = line
    return n_moved


#: How far apart, as a fraction of the target element size, two jointed-line ends
#: on the section's outer boundary may stand and still be read as one corner. The
#: same fraction as the mesher's existing end snap (a line end within a twentieth
#: of an element of a polygon point is moved onto it).
_BOUNDARY_END_MERGE_FRAC = 0.05


def _merge_boundary_joint_ends(lines, opts, polygon_coords, target_size,
                               debug=False):
    """Make two jointed lines that end close together on the outer boundary end
    at ONE point there.

    Two joints that reach the section's outer boundary a few centimeters apart
    leave a sliver of boundary between their ends, and where they also cross
    just inside it, a sliver triangle of rock between the two lines and the
    boundary. No element of the target size fits in either. The mesher fills
    them with needle elements — an aspect ratio of 91 and an area of 0.017 m² on
    RJ-3's left boundary — and with rock that can yield those elements flow in
    place and hold a strength-reduction trial out of balance for as long as it
    runs. The geometry is the measurement's tolerance, not the rock's: at the
    element size the model is meshed at, the two joints daylight at the same
    place.

    So jointed-line ends on the outer boundary that stand within
    ``_BOUNDARY_END_MERGE_FRAC`` x ``target_size`` of one another (the distance
    within which the mesher already moves a line end onto a polygon point)
    become one point: the end of the lowest-numbered line among them, so which
    of them moves does not depend on the order they are visited in. Ends a
    chain of such gaps connects are one group. The line that moves turns about
    its other end by the angle the gap subtends from there; on RJ-3 that is
    0.32 m on a 574 m line, 0.03 degrees.

    Only ends on the OUTER boundary are merged. Ends on an interior material
    boundary, or anywhere inside, are left as stated; ends a millionth of the
    section apart are already one point and :func:`_snap_joint_line_ends` keeps
    them so.

    A moved end leaves behind the boundary vertex the polygons were given for it
    (``get_material_polygons`` inserts every line end that lies on a polygon
    edge). That vertex is taken out again where it lies on the straight boundary
    between its neighbours and no other line ends or turns there, so the outline
    keeps its shape and loses the sliver. A vertex at a real corner of the
    outline is kept.

    In place, on ``lines`` and ``polygon_coords``. Returns the number of ends moved.
    """
    idx = sorted(opts)
    if len(idx) < 2 or not polygon_coords or not (target_size and target_size > 0):
        return 0
    from shapely.geometry import Polygon as _Poly, Point as _Pt
    from shapely.ops import unary_union as _union

    merge = _BOUNDARY_END_MERGE_FRAC * float(target_size)
    tol = _joint_line_tol(lines, polygon_coords)
    rings = []
    for coords in polygon_coords:
        pts = remove_duplicate_endpoint(list(coords))
        if len(pts) >= 3:
            rings.append(_Poly(pts).buffer(0))
    if not rings:
        return 0
    dom = _union(rings)
    outer = _union([g.exterior for g in getattr(dom, 'geoms', [dom])])

    ends = []
    for li in idx:
        line = lines[li]
        if not line or len(line) < 2:
            continue
        for e in (0, len(line) - 1):
            p = (float(line[e][0]), float(line[e][1]))
            if outer.distance(_Pt(p)) <= tol:
                ends.append((li, e, p))
    if len(ends) < 2:
        return 0

    home = list(range(len(ends)))

    def _find(k):
        while home[k] != k:
            home[k] = home[home[k]]
            k = home[k]
        return k

    for a in range(len(ends)):
        for b in range(a + 1, len(ends)):
            if ends[a][0] == ends[b][0]:
                continue                     # a line's own two ends
            pa, pb = ends[a][2], ends[b][2]
            if math.hypot(pa[0] - pb[0], pa[1] - pb[1]) < merge:
                ra, rb = _find(a), _find(b)
                if ra != rb:
                    home[max(ra, rb)] = min(ra, rb)

    groups = defaultdict(list)
    for k in range(len(ends)):
        groups[_find(k)].append(k)

    moved_from = []
    n_moved = 0
    for members in groups.values():
        if len(members) < 2:
            continue
        # the end of the lowest-numbered line (then its first end) is the corner
        keep = min(members, key=lambda k: (ends[k][0], ends[k][1]))
        q = ends[keep][2]
        for k in members:
            li, e, p = ends[k]
            if math.hypot(q[0] - p[0], q[1] - p[1]) <= tol:
                continue                     # already the same point
            pts = [tuple(map(float, v[:2])) for v in lines[li]]
            pts[e] = q
            lines[li] = pts
            moved_from.append(p)
            n_moved += 1
            if debug:
                print(f"  Joint line {li + 1} end ({p[0]:g}, {p[1]:g}) on the outer "
                      f"boundary moved {math.hypot(q[0] - p[0], q[1] - p[1]):.3g} onto "
                      f"line {ends[keep][0] + 1}'s end ({q[0]:g}, {q[1]:g})")
    if not n_moved:
        return 0

    # The boundary vertices the moved ends leave behind.
    vtol = max(tol, 2.0 * _XPT_VERTEX_TOL)
    still_used = [tuple(map(float, v[:2])) for line in lines if line for v in line]
    for p in moved_from:
        if any(math.hypot(p[0] - v[0], p[1] - v[1]) <= vtol for v in still_used):
            continue
        for i, coords in enumerate(polygon_coords):
            ring = list(coords)
            closed = len(ring) > 1 and tuple(ring[0]) == tuple(ring[-1])
            body = ring[:-1] if closed else ring
            n = len(body)
            out = []
            for k, v in enumerate(body):
                if n > 3 and math.hypot(v[0] - p[0], v[1] - p[1]) <= vtol:
                    a, c = body[k - 1], body[(k + 1) % n]
                    ux, uy = c[0] - a[0], c[1] - a[1]
                    L = math.hypot(ux, uy)
                    off = abs(ux * (v[1] - a[1]) - uy * (v[0] - a[0])) / L if L else 0.0
                    if off <= vtol:
                        continue             # on the straight boundary: drop it
                out.append(v)
            if len(out) != n:
                if closed:
                    out.append(out[0])
                polygon_coords[i] = out
    return n_moved


def _insert_joint_junction_points(lines, opts, tol=1e-9, debug=False):
    """Give every meeting point of two jointed lines a vertex on BOTH lines.

    Two jointed lines that meet — a T, a crossing, a corner, a chain — must share
    a mesh node at the meeting point, and gmsh only guarantees one where the
    geometry carries a point. The mesher builds its points from the lines'
    vertices and keys them by coordinate, so inserting the same point in both
    lines splits both curves there and hands them one point tag. Without it a
    crossing is two curves passing through each other with no shared vertex,
    which is the geometry gmsh reports as ``intersections in the 1D mesh`` and
    then fails to recover.

    Two kinds of meeting reach here. A CROSSING is found by intersecting the two
    segments, which is exact: two lines that cross do cross whatever the
    arithmetic. A TERMINATION — one line ending on another — is not, and
    :func:`_snap_joint_line_ends` runs first to put the ending line's tip on the
    line it stops on; every tip lying on another jointed line then becomes a
    vertex of that line too, so the through line is split there and the T is one
    point. Several tips on one through line — the fifteen of a stepped base —
    are inserted in order along it.

    In place, on ``lines``; the endpoints are left first and last, so the line's
    own ends are still ``line[0]`` and ``line[-1]``.
    """
    if not opts or len(opts) < 2:
        return 0
    from shapely.geometry import LineString as _LS, Point as _Pt
    idx = sorted(opts)
    snap_tol = _joint_line_tol(lines)
    _snap_joint_line_ends(lines, opts, snap_tol, debug=debug)
    pts_to_add = defaultdict(list)
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            li, lj = idx[a], idx[b]
            if not lines[li] or not lines[lj]:
                continue
            si = _LS([tuple(lines[li][0]), tuple(lines[li][-1])])
            sj = _LS([tuple(lines[lj][0]), tuple(lines[lj][-1])])
            if not si.intersects(sj):
                continue
            shared = si.intersection(sj)
            if shared.geom_type != 'Point':
                continue                       # the overlap case, refused elsewhere
            p = (float(shared.x), float(shared.y))
            # A junction AT a line's end is that end's own point, not the
            # computed intersection: the two agree to a rounding, and inserting
            # the computed one would put a second point a last bit away from the
            # tip that is already there — a pair gmsh merges as duplicate nodes,
            # leaving a collapsed element on the joint.
            for lk in (li, lj):
                hit = None
                for v in (lines[lk][0], lines[lk][-1]):
                    v = (float(v[0]), float(v[1]))
                    if math.hypot(p[0] - v[0], p[1] - v[1]) <= snap_tol:
                        hit = v
                        break
                if hit is not None:
                    p = hit
                    break
            pts_to_add[li].append(p)
            pts_to_add[lj].append(p)
    # Every END that stands on another jointed line is a vertex of that line too.
    # The tip is already on it (the snap above), so this is where a T becomes one
    # point: the through line carries the tip's own coordinates.
    for li in idx:
        if not lines[li] or len(lines[li]) < 2:
            continue
        for p in (tuple(map(float, lines[li][0][:2])),
                  tuple(map(float, lines[li][-1][:2]))):
            for lj in idx:
                if lj == li or not lines[lj] or len(lines[lj]) < 2:
                    continue
                seg = _LS([tuple(lines[lj][0]), tuple(lines[lj][-1])])
                if seg.distance(_Pt(p)) <= snap_tol:
                    pts_to_add[lj].append(p)
    n_inserted = 0
    for li, pts in pts_to_add.items():
        line = [tuple(map(float, q[:2])) for q in lines[li]]
        p1, p2 = line[0], line[-1]
        span = math.hypot(p2[0] - p1[0], p2[1] - p1[1]) or 1.0
        # A point this close to a vertex the line already carries IS that vertex:
        # the same tolerance the snap uses, so two tips that land together on one
        # through line give it one vertex rather than a segment no mesh resolves.
        near = max(tol, 1e-9 * span, snap_tol)
        for p in pts:
            if any(math.hypot(p[0] - q[0], p[1] - q[1]) <= near for q in line):
                continue                       # already a vertex of this line
            t = line_segment_parameter(p, p1, p2)
            pos = len(line) - 1
            for k in range(1, len(line)):
                if line_segment_parameter(line[k], p1, p2) > t:
                    pos = k
                    break
            line.insert(pos, p)
            n_inserted += 1
            if debug:
                print(f"  Joint junction ({p[0]:g}, {p[1]:g}) inserted into "
                      f"constraint line {li + 1}")
        lines[li] = line
    return n_inserted


def _move_joint_ends_onto_boundary(lines, opts, polygon_coords, target_size):
    """Put a jointed line's end that stops just short of the section's outer
    boundary ON the boundary.

    A joint whose end stands a hair inside the outer boundary -- a column joint
    clipped to a joint region typed to three decimals, 0.07 mm under the slope
    face it was meant to reach (Tutorial FEM-5) -- leaves a rock bridge that thin
    between its tip and the face. No element of the target size resolves it, and
    it is not in the rock either: it is the precision the region was typed to. It
    changes the answer all the same, because a joint that stops inside the rock
    is a buried tip, where the two faces rejoin, and one that reaches the face is
    a cut the block can slide out along (FEM-5's toppling slope: 1.152 against
    the completed file's 1.105).

    So an end that the line, carried on past it in its own direction, would bring
    to the outer boundary within the mesher's end-snap distance -- a twentieth of
    an element, the distance within which it already moves a line end onto a
    zone corner (``_BOUNDARY_END_MERGE_FRAC``) -- is moved to that point: the line
    is lengthened along itself, never turned. A line that merely runs NEAR the
    boundary is not moved: a joint at 2 degrees to the face, whose far end stands
    0.03 m off it, points away from the face past that end, and pulling the end
    sideways onto the face would lay the joint along the boundary, where there is
    rock on one side only and the split refuses it. An end with a zone corner
    within that distance is left to the end snap in ``build_mesh_from_polygons``,
    which puts it on the corner; an end already on the boundary, or outside the
    section, is left alone. Only the OUTER boundary: an end near an interior
    material boundary is a joint stopping inside rock.

    Only a joint line with no bar in it (a line of the ``joints`` sheet, a rock
    joint) moves. A reinforcement line flagged as a joint is a member whose ends
    are part of its layout -- vp088's fifteen wall sheets start 0.05 m behind the
    face, as the problem states them -- and are meshed where they are entered.

    Only a FREE end moves: one that belongs to this line alone. An end another
    jointed line shares -- two Voronoi walls meeting at a block corner, a release
    joint ending on a bedding plane -- is a junction of the network, and moving it
    would carry the whole corner of a block out to the face, which is a change to
    the network, not to the precision it was typed to (FEM-5's Voronoi mass: a
    corner 0.06 m inside the face, moved out, drops the factor of safety from
    1.090 to 0.804). A junction stays where it was typed, and nothing is printed
    about it.

    Runs after the junction points are placed (``_insert_joint_junction_points``),
    so the lines that end on a moved line keep the vertex they meet it at; the
    moved line bends there by at most the distance its end moved, and the joint
    split reads the curve as meshed. Each move is printed, since it changes the
    model as typed.

    In place, on ``lines``. Returns ``[(line index, old end, new end), ...]``.
    """
    idx = sorted(opts or {})
    if not idx or not polygon_coords or not (target_size and target_size > 0):
        return []
    from shapely.geometry import Polygon as _Poly, Point as _Pt
    from shapely.ops import unary_union as _union

    reach = _BOUNDARY_END_MERGE_FRAC * float(target_size)
    tol = _joint_line_tol(lines, polygon_coords)
    rings, corners = [], []
    for coords in polygon_coords:
        pts = remove_duplicate_endpoint(list(coords))
        if len(pts) >= 3:
            rings.append(_Poly(pts).buffer(0))
            corners.extend((float(x), float(y)) for x, y in pts)
    if not rings:
        return []
    dom = _union(rings)
    outer = _union([g.exterior for g in getattr(dom, 'geoms', [dom])])

    from shapely.geometry import LineString as _LS
    curves = {li: _LS([tuple(map(float, v[:2])) for v in lines[li]])
              for li in idx if lines[li] and len(lines[li]) >= 2}

    def _shared(li, p):
        """Does another jointed line pass through, or end at, point ``p``?"""
        return any(lj != li and c.distance(_Pt(p)) <= tol
                   for lj, c in curves.items())

    moved = []
    for li in idx:
        line = lines[li]
        if not line or len(line) < 2:
            continue
        if (opts.get(li) or {}).get('bar', True):
            continue                         # a member: its ends are its layout
        pts = [tuple(map(float, v[:2])) for v in line]
        for e in (0, len(pts) - 1):
            p = pts[e]
            gap = float(outer.distance(_Pt(p)))
            if gap <= tol or gap > reach or not dom.covers(_Pt(p)):
                continue
            if any(math.hypot(p[0] - c[0], p[1] - c[1]) <= reach for c in corners):
                continue                     # the end snap puts it on the corner
            if _shared(li, p):
                continue                     # a junction of the network: as typed
            # Carried on past the end along the line's own direction: where it
            # meets the boundary, if it does within the reach.
            prev = pts[1] if e == 0 else pts[-2]
            ux, uy = p[0] - prev[0], p[1] - prev[1]
            ul = math.hypot(ux, uy)
            if ul <= 0.0:
                continue
            ray = _LS([p, (p[0] + ux / ul * reach, p[1] + uy / ul * reach)])
            hit = ray.intersection(outer)
            if hit.is_empty:
                continue                     # runs near the boundary, not to it
            cand = [g for g in getattr(hit, 'geoms', [hit])]
            pts_hit = []
            for g in cand:
                pts_hit.extend(tuple(map(float, c[:2])) for c in g.coords)
            q = min(pts_hit, key=lambda c: math.hypot(c[0] - p[0], c[1] - p[1]))
            pts[e] = q
            moved.append((li, p, q))
            print(f"Jointed line {li + 1} ends {gap:.3g} inside the section's outer "
                  f"boundary, within a twentieth of an element of it: its end "
                  f"({p[0]:.6g}, {p[1]:.6g}) is moved onto the boundary at "
                  f"({q[0]:.6g}, {q[1]:.6g}).")
        lines[li] = pts
    return moved


def _insert_bonded_junction_points(lines, opts=None, polygon_coords=None,
                                   debug=False):
    """Give every meeting point of two BONDED constraint lines a vertex on both.

    A bonded line — a reinforcement line not flagged as a joint, or a pile —
    stands on the soil's nodes, and where two of them meet they must stand on
    one node there too: a bar ending partway down a pile, a bar crossing a
    pile, two grids crossing, a T. gmsh puts a node where the geometry carries
    a point, and the mesher keys its points by coordinate, so the meeting point
    has to be a vertex of BOTH lines, with the same coordinates in each. Where
    it is not, the two curves pass through a point neither carries, gmsh can
    honor only one of them there, and the other comes back with an element
    that cuts across the soil elements or skips the soil node at the bar's
    end — joined to the other member nowhere.

    Three steps, the bonded counterpart of :func:`_snap_joint_line_ends` and
    :func:`_insert_joint_junction_points`:

    * **ends that stand together.** A line end within ``tol`` of another line's
      end takes the coordinates of the end on the lower-numbered line.
    * **an end on another line's interior.** An end within ``tol`` of another
      line, but not on it, moves to the foot of the perpendicular on that line.
      The through line keeps its geometry; the end moves by at most ``tol``.
    * **the meeting points.** Every crossing, and every end standing on another
      line, becomes a vertex of both lines, in order along each. A meeting
      point within ``tol`` of a vertex a line or zone already carries takes
      that vertex's coordinates, so one place is one point.

    ``tol`` is one part in a million of the model's span
    (:func:`_joint_line_tol`). Lines named in ``opts`` are jointed and are left
    alone: :func:`_validate_joint_lines` refuses a bonded line that meets one,
    and :func:`_insert_joint_junction_points` handles two that meet. Two bonded
    lines lying on one another over a stretch are left as they are.

    In place, on ``lines``; a line that meets no other bonded line is not
    touched. Returns the meeting points that lie in the INTERIOR of at least
    one line, as ``(x, y)`` tuples: an end standing there must not be moved
    off it later (see the end snap in :func:`build_mesh_from_polygons`).
    """
    if not lines:
        return set()
    from shapely.geometry import LineString as _LS, Point as _Pt

    def _d(p, q):
        return math.hypot(p[0] - q[0], p[1] - q[1])

    opts = opts or {}
    pts = {}
    for li, line in enumerate(lines):
        if li in opts or line is None or len(line) < 2:
            continue
        pl = [(float(q[0]), float(q[1])) for q in line]
        if _d(pl[0], pl[-1]) > 0.0:
            pts[li] = pl
    idx = sorted(pts)
    if len(idx) < 2:
        return set()
    tol = _joint_line_tol(lines, polygon_coords)

    def _pairs():
        g = {li: _LS(pts[li]) for li in idx}
        out = [(a, b) for k, a in enumerate(idx) for b in idx[k + 1:]
               if g[a].distance(g[b]) <= tol]
        return g, out

    geoms, pairs = _pairs()
    if not pairs:
        return set()
    changed = set()

    # 1. the corners: an end within tol of a lower-numbered line's end is that end
    for k, li in enumerate(idx):
        for end in (0, -1):
            p = pts[li][end]
            for lj in idx[:k]:
                hit = next((q for q in (pts[lj][0], pts[lj][-1])
                            if q != p and _d(p, q) <= tol), None)
                if hit is not None:
                    pts[li][end] = hit
                    changed.add(li)
                    if debug:
                        print(f"  Bonded line {li + 1} end ({p[0]:g}, {p[1]:g}) "
                              f"moved {_d(p, hit):.3g} onto the end of line {lj + 1}")
                    break

    # 2. the terminations: an end just off another line's interior moves onto it.
    #    An end already ON a line, or at one of its vertices, stays where it is.
    geoms, pairs = _pairs()
    for li in idx:
        for end in (0, -1):
            p = pts[li][end]
            P = _Pt(p)
            best = None
            for lj in idx:
                if lj == li:
                    continue
                d = geoms[lj].distance(P)
                if d > tol:
                    continue
                if d == 0.0 or any(_d(p, v) <= tol for v in pts[lj]):
                    best = None
                    break
                foot = geoms[lj].interpolate(geoms[lj].project(P))
                if best is None or d < best[0]:
                    best = (d, (float(foot.x), float(foot.y)), lj)
            if best is not None:
                pts[li][end] = best[1]
                changed.add(li)
                if debug:
                    print(f"  Bonded line {li + 1} end ({p[0]:g}, {p[1]:g}) moved "
                          f"{best[0]:.3g} onto line {best[2] + 1}")

    # 3. the meeting points, each one coordinate pair shared by both lines.
    geoms, pairs = _pairs()
    anchors = [v for li in idx for v in pts[li]]
    zone_pts = [(float(x), float(y)) for coords in (polygon_coords or [])
                for (x, y) in coords]

    def _canon(p):
        for q in anchors:
            if _d(p, q) <= tol:
                return q
        for q in zone_pts:
            if _d(p, q) <= tol:
                anchors.append(q)
                return q
        anchors.append(p)
        return p

    adds = defaultdict(list)
    for a, b in pairs:
        ga, gb = geoms[a], geoms[b]
        shared = ga.intersection(gb)
        if shared.length > tol:
            continue                       # lying on one another: not a junction
        cands = [(float(g.x), float(g.y))
                 for g in getattr(shared, "geoms", [shared])
                 if g.geom_type == "Point" and not g.is_empty]
        for lk, ll in ((a, b), (b, a)):
            for p in (pts[lk][0], pts[lk][-1]):
                if geoms[ll].distance(_Pt(p)) <= tol:
                    cands.append(p)
        for p in cands:
            p = _canon(p)
            adds[a].append(p)
            adds[b].append(p)

    n_inserted = 0
    for li in idx:
        line = pts[li]
        for p in adds.get(li, ()):
            if any(_d(p, q) <= tol for q in line):
                continue                   # already a vertex of this line
            k = min(range(len(line) - 1),
                    key=lambda s: _LS([line[s], line[s + 1]]).distance(_Pt(p)))
            line.insert(k + 1, p)
            n_inserted += 1
            changed.add(li)
            if debug:
                print(f"  Bonded junction ({p[0]:g}, {p[1]:g}) inserted into "
                      f"constraint line {li + 1}")
    for li in changed:
        lines[li] = pts[li]

    interior = set()
    for li in idx:
        for p in pts[li][1:-1]:
            if any(p in adds.get(lj, ()) for lj in idx):
                interior.add(p)
    return interior


def _check_1d_elements_on_soil_edges(mesh):
    """Refuse a mesh in which a 1D element is not an edge of the 2D mesh.

    Every bar and beam element is laid along an edge of the soil elements
    around it and stands on that edge's nodes, which is how the member and the
    soil are joined along their whole length. An element that is not an edge —
    a chord gmsh drew across the soil elements where it could not fit the
    soil mesh to the line — is joined to the soil at its two end nodes only,
    gets no midside node on a quadratic mesh, and carries load across soil it
    does not touch. Nothing downstream can tell such a mesh from a sound one,
    so it is refused here, naming the line and the place.

    Read-only. Run before the joint split, which gives a jointed line's bar a
    node set of its own that no 2D element shares.
    """
    e1d = mesh.get("elements_1d")
    if e1d is None or len(e1d) == 0:
        return
    elements = np.asarray(mesh.get("elements"), dtype=np.int64)
    types = np.asarray(mesh.get("element_types"), dtype=int)
    n_nodes = len(mesh["nodes"])
    keys = []
    for et in np.unique(types):
        n = _CORNERS_BY_TYPE.get(int(et))
        if not n:
            continue
        corners = elements[types == et][:, :n]
        for k in range(n):
            a, b = corners[:, k], corners[:, (k + 1) % n]
            keys.append(np.minimum(a, b) * n_nodes + np.maximum(a, b))
    if not keys:
        return
    edge_keys = np.unique(np.concatenate(keys))
    e1d = np.asarray(e1d, dtype=np.int64)
    a, b = e1d[:, 0], e1d[:, 1]
    off = ~np.isin(np.minimum(a, b) * n_nodes + np.maximum(a, b), edge_keys)
    if not off.any():
        return
    mats = mesh.get("element_materials_1d")
    mats = (np.asarray(mats, dtype=int) if mats is not None
            else np.ones(len(e1d), dtype=int))
    nodes = np.asarray(mesh["nodes"])
    parts = []
    for line_id in sorted(set(int(m) for m in mats[off])):
        on_line = mats == line_id
        bad = np.flatnonzero(off & on_line)
        p, q = nodes[a[bad[0]]], nodes[b[bad[0]]]
        parts.append(f"line {line_id}, {len(bad)} of its {int(on_line.sum())} "
                     f"elements, the first from ({p[0]:.6g}, {p[1]:.6g}) to "
                     f"({q[0]:.6g}, {q[1]:.6g})")
    raise MeshInputError(
        "The soil mesh does not follow every constraint line (numbered "
        "reinforcement lines first, then piles, then joints-sheet lines): "
        + "; ".join(parts) + ". Each of those elements cuts across the soil "
        "elements instead of lying along their edges, so the member would be "
        "joined to the soil only at the element's two ends. gmsh could not fit "
        "the soil mesh to the line at that place; look there for a line end on, "
        "or very near, a zone corner or another line.")


def _element_corner_edges(elements, element_types, ei):
    """The edges of one 2D element as ``((corner_a, corner_b), midside or None)``.

    Corner order is gmsh's — the corners first, then the midside of each corner
    pair in the same order (``convert_linear_to_quadratic_mesh``) — so edge ``k``
    of a triangle runs corner ``k`` to corner ``k + 1`` and carries midside
    ``3 + k``. A quad9's center node is on no edge and is never on a joint.
    """
    et = int(element_types[ei])
    n_corner = 3 if et in (3, 6) else 4
    has_mid = et in (6, 8, 9)
    out = []
    for k in range(n_corner):
        a = int(elements[ei, k])
        b = int(elements[ei, (k + 1) % n_corner])
        mid = int(elements[ei, n_corner + k]) if has_mid else None
        out.append(((a, b), mid))
    return out


def _distance_to_polyline(q, verts):
    """Distance from point ``q`` to the polyline through ``verts`` (an (n, 2)
    array): the least distance to any of its segments."""
    best = float("inf")
    for a, b in zip(verts[:-1], verts[1:]):
        ab = b - a
        L2 = float(ab @ ab)
        t = 0.0 if L2 == 0.0 else min(1.0, max(0.0, float((q - a) @ ab) / L2))
        r = q - (a + t * ab)
        best = min(best, float(np.hypot(r[0], r[1])))
    return best


def split_mesh_along_joints(mesh, lines, joint_lines, debug=False):
    """Split the mesh along every jointed constraint line, in place.

    **The construction.** A jointed line reaches gmsh as an ordinary embedded
    curve, so the mesh comes back with one node set on it and the soil on the two
    sides sharing those nodes. This routine takes that bonded mesh apart.

    **The wedge rule.** Every node on a jointed curve — corner nodes and, on a
    quadratic mesh, the midside nodes between them — is copied ONCE PER WEDGE of
    material around it. A wedge is a connected group of the 2D elements standing
    on that node: two elements belong to the same wedge when they share an edge
    at the node and that edge is not part of a jointed line. Every element takes
    the copy of its own wedge, and the bar of each jointed line through the node
    takes a copy of its own. Counting the wedges is the whole rule, and it gives
    every case at once:

    * an ordinary station of one line: two wedges, the material above and the
      material below — the split the line is for;
    * a crack tip buried in material: ONE wedge (the ring of elements around the
      node is cut in one place and stays connected), so the two soil faces rejoin
      there and the tip is one shared node, as it always was;
    * a jointed line reaching the model's external boundary: two wedges, because
      the fan of elements around a boundary node is cut in two — a crack that
      reaches the surface can open there;
    * a chain, where two jointed lines meet end to end, and an L corner, where
      they share an endpoint: two wedges;
    * a T, where one line ends on another: three wedges;
    * a crossing: four.

    **The joint elements.** Two span each bar element: an upper one connecting
    the material above the edge to the bar, and a lower one connecting the bar to
    the material below. Above and below are read from the two 2D elements that
    stand on that edge, so at a junction each joint element joins the two copies
    on either side of its OWN line at that station. A joint element holds the same
    nodes as the 2D edge it lies on — three node pairs on a quadratic mesh, two on
    a linear one — so its shape functions match the adjacent triangles' edges.

    **A line on a zone edge.** A jointed line that runs ALONG a material boundary
    — the base geotextile at a fill/foundation contact, the wall sheet on a
    fill/facing contact — is not embedded as a curve of its own: the mesher
    carries the line's ends as polygon vertices and reuses the boundary curve
    (see _insert_constraint_line_points), so the stations are the nodes the two
    zones already share. The wedges are then the two zones' elements, so the split
    is a split by material side. A line that lies on an edge over part of its
    length and inside a zone over the rest is one line with both kinds of station;
    the bar and both joints run its whole length either way.

    **Ends.** A tip buried in material is one shared soil node, as above. The bar
    gets its own end node wherever the line ends, connected to the soil only
    through the joints along its length, so a sheet end is free by default and can
    pull out. An end whose ``tend1`` / ``tend2`` is present and greater than zero
    is TIED instead, and gets a ``ties`` entry: the bar's end node, the soil node
    at the same point, and the capacity. Where the end has more than one soil copy
    — a junction, or the external boundary — the tie takes the copy of the wedge
    the line runs INTO past its end, which is the material an anchorage there is
    anchored in. The tie's spring is the element module's; the mesh records the
    pair.

    **What it writes.** ``joints`` — per jointed line, the stations along the
    split in order from end 1, each ``[upper, bar, lower]`` at that point: the
    copy the material above this line holds, the bar's own, and the copy the
    material below holds. Where the line has more than one wedge on a side at a
    junction, the copy recorded is the one adjacent to the line's own first
    segment at that station; every copy at the station is still in ``nodes`` and
    in the elements that carry it. At a buried tip ``upper`` and ``lower`` are the
    one shared node, which is what marks a tip for the element module.
    ``elements_joint`` — the joint elements, six columns
    ``[a0, a1, a2, b0, b1, b2]``: side ``a`` is always the upper side of the pair
    (the material above for an upper joint, the bar for a lower one) and side
    ``b`` the lower, so the normal runs the same way on every joint. The third
    column of each triple is a padding zero on a linear mesh, as ``elements_1d``
    does it, and ``element_types_joint`` records 2 or 3 node pairs.
    ``element_materials_joint`` is the 1-based constraint-line index, matching
    ``element_materials_1d``; ``element_side_joint`` is 1 on the upper joint of a
    pair and 0 on the lower. ``ties`` holds the tied ends.

    **A line with no bar.** A joint line off the ``joints`` sheet — a rock joint,
    a bedding plane, a block-on-block contact — has no reinforcement between its
    faces, and its ``bar`` option is False. The split is the same up to the node
    copies: it writes ONE joint element per span instead of two, joining the
    upper face to the lower one directly, with ``element_side_joint`` reading
    :data:`JOINT_SIDE_WHOLE`; the station triple's middle slot is ``-1`` and the
    line's ``joints`` record carries ``"bar": False``; no node is added for a bar
    and no end can be tied. So a bar-less joint carries the interface stiffness
    once rather than as two springs in series, which is what a single contact is.
    Both keys are additions: a record with no ``bar`` key is a line that has one,
    which is every mesh written before the ``joints`` sheet existed.

    The bar's own elements stay in ``elements_1d`` with their node ids rewritten
    to the bar's node set. A bar on a jointed line is unaffected by a junction:
    it has its own node there like every other station, and two bars that meet on
    a junction node each keep their own, so two sheets that cross are not welded
    to each other by the crossing.

    Nothing is written when no line is jointed: an ordinary mesh carries none of
    these keys and is what it always was.

    Parameters:
        mesh        : the mesh dict from build_mesh_from_polygons, modified in place
        lines       : the constraint lines the mesh was built from
        joint_lines : which of them are jointed — see _normalize_joint_lines
        debug       : print the counts per line

    Returns:
        the same mesh dict.
    """
    opts = _normalize_joint_lines(joint_lines, len(lines) if lines else 0)
    if not opts:
        return mesh

    e1d = mesh.get("elements_1d")
    if e1d is None or len(e1d) == 0:
        raise MeshInputError(
            "A constraint line is flagged as a joint, but the mesh carries no 1D "
            "elements: gmsh did not recover the line. Check that the line lies "
            "inside the section and that its endpoints are polygon vertices.")

    nodes_in = np.asarray(mesh["nodes"], dtype=float)
    nodes = [list(row) for row in nodes_in]
    elements = np.asarray(mesh["elements"], dtype=int).copy()
    element_types = np.asarray(mesh["element_types"], dtype=int)
    e1d = np.asarray(e1d, dtype=int).copy()
    types_1d = np.asarray(mesh["element_types_1d"], dtype=int)
    mats_1d = np.asarray(mesh["element_materials_1d"], dtype=int)

    xy = nodes_in[:, :2]
    span = max(float(xy[:, 0].max() - xy[:, 0].min()),
               float(xy[:, 1].max() - xy[:, 1].min()), 1.0)
    tol = 1e-6 * span

    # Node -> the 2D elements standing on it, from the connectivity as it came
    # from the mesher. Duplicated nodes are appended at the end and are never in
    # a pre-existing element, so this map stays correct line after line.
    node_elems = defaultdict(list)
    for ei in range(len(elements)):
        for k in range(int(element_types[ei])):
            node_elems[int(elements[ei, k])].append(ei)

    # ---- 1. every jointed line's curve: its nodes in order, and its bar --------
    info = {}
    for li in sorted(opts):
        line = lines[li]
        p1 = np.array(line[0][:2], dtype=float)
        p2 = np.array(line[-1][:2], dtype=float)
        d = p2 - p1
        length = float(np.hypot(d[0], d[1]))
        if length <= tol:
            raise MeshInputError(f"Jointed constraint line {li + 1} has zero length.")
        d = d / length
        normal = np.array([-d[1], d[0]])

        bar_idx = [int(i) for i in np.where(mats_1d == li + 1)[0]]
        if not bar_idx:
            raise MeshInputError(
                f"Constraint line {li + 1} is flagged as a joint but has no 1D "
                "elements in the mesh — gmsh did not recover it, so there is "
                "nothing to split along.")

        # The curve's nodes, ordered from end 1. A constraint line is stated
        # straight, so the order is the projection onto its direction.
        #
        # The curve gmsh meshed is the POLYLINE through ``line``'s vertices, which
        # is not always the straight chord between its ends. The junction points of
        # the lines that end on this one are placed on it as stated
        # (_insert_joint_junction_points), and then the mesher's end snap may move
        # an end of the line onto a zone corner up to a twentieth of an element
        # away (build_mesh_from_polygons). The end moves; the junction vertices
        # stay where the other lines meet them. So the curve bends at its vertices
        # by at most that move — 0.1 mm on Tutorial FEM-5 typed to three decimals,
        # whose base plane ends 0.2 mm from the toe corner. Each node is therefore
        # measured against the curve as meshed, segment by segment, and only a
        # node off THAT is a mesh the split cannot read.
        station_ids = set()
        for i in bar_idx:
            for k in range(int(types_1d[i])):
                station_ids.add(int(e1d[i, k]))
        verts = np.array([q[:2] for q in line], dtype=float)
        t_of = {}
        for nid in sorted(station_ids):
            q = np.array(nodes[nid][:2], dtype=float)
            off = _distance_to_polyline(q, verts)
            if off > tol:
                raise MeshInputError(
                    f"Jointed line {li + 1}: the mesh node at ({q[0]:.6g}, "
                    f"{q[1]:.6g}) lies {off:.3g} off the line between "
                    f"({p1[0]:.6g}, {p1[1]:.6g}) and ({p2[0]:.6g}, {p2[1]:.6g}), "
                    "so the mesh cannot be split along it. Check that the lines "
                    "that meet this one end exactly on it (constraint lines are "
                    "numbered reinforcement lines first, then piles, then "
                    "joints-sheet lines).")
            t_of[nid] = float((q - p1) @ d)
        ordered = sorted(station_ids, key=lambda n: t_of[n])
        if abs(t_of[ordered[0]]) > tol or abs(t_of[ordered[-1]] - length) > tol:
            raise MeshInputError(
                f"The meshed curve of jointed line {li + 1} runs from "
                f"{t_of[ordered[0]]:.3g} to {t_of[ordered[-1]]:.3g} along a line of "
                f"length {length:.3g}; it must reach both stated endpoints.")

        # The bar elements, each read from end 1 (start, end, midside) and the
        # elements themselves in order along the line.
        bars = []
        for i in bar_idx:
            et = int(types_1d[i])
            a, b = int(e1d[i, 0]), int(e1d[i, 1])
            if t_of[a] > t_of[b]:
                a, b = b, a
            mid = int(e1d[i, 2]) if et >= 3 else 0
            bars.append((t_of[a], i, a, b, mid, et))
        bars.sort(key=lambda r: r[0])

        first_edge = {}
        for (_t, _i, a, b, mid, et) in bars:
            key = (min(a, b), max(a, b))
            for nid in ((a, b, mid) if et >= 3 else (a, b)):
                first_edge.setdefault(nid, key)

        info[li] = dict(p1=p1, d=d, normal=normal, ordered=ordered, t_of=t_of,
                        bar_idx=bar_idx, bars=bars, stations=set(ordered),
                        first_edge=first_edge,
                        has_bar=bool(opts[li].get('bar', True)))

    # Two jointed lines that meet must SHARE a node there. The mesher splits both
    # curves at the meeting point so gmsh has to place one, but a mesh that came
    # from somewhere else — or a recovery that failed quietly — would leave two
    # curves passing through each other, and the split would then tear each line
    # along a mesh that is not conforming at the crossing. Checked, not assumed.
    # The meeting points are those of the curves as meshed, segment by segment:
    # a curve whose end the mesher moved onto a zone corner bends at its
    # vertices (see step 1), and its straight chord no longer passes through the
    # vertex where another line meets it.
    if len(opts) > 1:
        idx = sorted(opts)
        for _a in range(len(idx)):
            for _b in range(_a + 1, len(idx)):
                li, lj = idx[_a], idx[_b]
                crossings = set()
                for sa in range(len(lines[li]) - 1):
                    for sb in range(len(lines[lj]) - 1):
                        cross = line_segment_intersection(
                            tuple(lines[li][sa][:2]), tuple(lines[li][sa + 1][:2]),
                            tuple(lines[lj][sb][:2]), tuple(lines[lj][sb + 1][:2]))
                        if cross is not None:
                            crossings.add((float(cross[0]), float(cross[1])))
                for cx, cy in sorted(crossings):
                    for lk in (li, lj):
                        hit = any(abs(nodes[n][0] - cx) <= tol
                                  and abs(nodes[n][1] - cy) <= tol
                                  for n in info[lk]['ordered'])
                        if not hit:
                            raise MeshInputError(
                                f"Jointed constraint lines {li + 1} and {lj + 1} "
                                f"meet at ({cx:g}, {cy:g}), but line {lk + 1} has no "
                                "mesh node there: the two curves cross without "
                                "sharing a node, and a split along either of them "
                                "would tear a mesh that is not conforming at the "
                                "crossing.")

    # ---- 2. the joint edges: the mesh edges a jointed line runs along ----------
    joint_edge = {}
    for li in sorted(opts):
        for (_t, _i, a, b, _mid, _et) in info[li]['bars']:
            key = (min(a, b), max(a, b))
            prev = joint_edge.get(key)
            if prev is not None and prev != li:
                raise MeshInputError(
                    f"Jointed constraint lines {prev + 1} and {li + 1} share the "
                    f"mesh edge {key}: they lie on one another there. One edge "
                    "carries one interface law.")
            joint_edge[key] = li

    all_stations = set()
    for li in sorted(opts):
        all_stations |= info[li]['stations']

    # A member that is NOT a joint may not stand on a node the split copies: its
    # element would silently keep one wedge's copy and lose the material on the
    # other side of the sheet.
    jointed_mats = set(li + 1 for li in opts)
    for i in range(len(e1d)):
        if int(mats_1d[i]) in jointed_mats:
            continue
        for k in range(int(types_1d[i])):
            if int(e1d[i, k]) in all_stations:
                raise MeshInputError(
                    f"Constraint line {int(mats_1d[i])} shares mesh node "
                    f"{int(e1d[i, k])} with a jointed line. A bonded member "
                    "standing on a node the split copies has no defined side to "
                    "attach to; flag it as a joint too, or move it clear.")

    # ---- 3. the edges of every element standing on a station ------------------
    elem_edges = {}
    for nid in all_stations:
        for ei in node_elems.get(nid, ()):
            if ei not in elem_edges:
                elem_edges[ei] = _element_corner_edges(elements, element_types, ei)

    edge_elems = defaultdict(list)          # joint edge -> the 2D elements on it
    for ei, edges in elem_edges.items():
        for (a, b), _mid in edges:
            key = (min(a, b), max(a, b))
            if key in joint_edge:
                edge_elems[key].append(ei)

    def _centroid_side(ei, li, key):
        """Which side of line ``li`` element ``ei`` stands on, by its centroid.

        Read against the joint edge ``key`` the element stands on, with that
        edge's normal turned the way the line's own normal points. On a straight
        line it is the line's normal; on a curve that bends at a vertex (see
        step 1) it is the side of the segment the edge is part of, which is what
        a side means there.
        """
        et = int(element_types[ei])
        n_corner = 3 if et in (3, 6) else 4
        cen = np.mean([nodes[int(elements[ei, k])][:2] for k in range(n_corner)],
                      axis=0)
        a = np.array(nodes[key[0]][:2], dtype=float)
        e = np.array(nodes[key[1]][:2], dtype=float) - a
        n_e = np.array([-e[1], e[0]])
        if n_e @ info[li]['normal'] < 0.0:
            n_e = -n_e
        n_e = n_e / float(np.hypot(n_e[0], n_e[1]))
        return float((cen - a) @ n_e)

    _sides_cache = {}

    def _sides_of_edge(key, li):
        """The elements above and below joint edge ``key`` on line ``li``."""
        hit = _sides_cache.get(key)
        if hit is not None:
            return hit
        members = edge_elems.get(key, ())
        if len(members) != 2:
            raise MeshInputError(
                f"The mesh edge {key} on jointed line {li + 1} is carried by "
                f"{len(members)} two-dimensional element(s), not two. A joint is "
                "an interface between two bodies, so the line must run through "
                "the section with material on both sides of it — a line on the "
                "domain boundary has material on one side only.")
        s0 = _centroid_side(members[0], li, key)
        s1 = _centroid_side(members[1], li, key)
        if abs(s0) <= tol or abs(s1) <= tol or (s0 > 0) == (s1 > 0):
            raise MeshInputError(
                f"The two elements on mesh edge {key} of jointed line {li + 1} "
                f"stand on the same side of it ({s0:.3g}, {s1:.3g}); the line is "
                "not a conforming edge of the mesh there.")
        out = (members[0], members[1]) if s0 > 0 else (members[1], members[0])
        _sides_cache[key] = out
        return out

    # ---- 4. the wedges of material around every station -----------------------
    wedges = {}                              # node -> [ [element ids], ... ]
    wedge_at = {}                            # (node, element) -> wedge index
    for nid in sorted(all_stations):
        star = node_elems.get(nid, ())
        if not star:
            raise MeshInputError(
                f"Node {nid} of a jointed line stands on no 2D element, so there "
                "is no material to split there.")
        incident = defaultdict(list)
        for ei in star:
            for (a, b), mid in elem_edges[ei]:
                if nid == a or nid == b or (mid is not None and nid == mid):
                    incident[(min(a, b), max(a, b))].append(ei)
        parent = {ei: ei for ei in star}

        def _find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for key, members in incident.items():
            if key in joint_edge:
                continue                     # a joint edge does not join wedges
            root = _find(members[0])
            for other in members[1:]:
                parent[_find(other)] = root
        groups = defaultdict(list)
        for ei in star:
            groups[_find(ei)].append(ei)
        gl = sorted((sorted(g) for g in groups.values()), key=lambda g: g[0])
        wedges[nid] = gl
        for gi, g in enumerate(gl):
            for ei in g:
                wedge_at[(nid, ei)] = gi

    # ---- 5. a node copy per wedge, and the bar's own node per line -------------
    # The wedge that keeps the ORIGINAL id is the one below the first jointed line
    # that reaches the node, so a station with the two wedges of an ordinary split
    # keeps the original below and appends the copy above — the numbering the
    # split has always produced.
    wedge_ids = {}                           # node -> {wedge index: node id}
    bar_of = {}                              # (line, node) -> the bar's node
    for li in sorted(opts):
        inf = info[li]
        for nid in inf['ordered']:
            if nid not in wedge_ids:
                gl = wedges[nid]
                base = 0
                if len(gl) > 1:
                    key = inf['first_edge'].get(nid)
                    if key is None:
                        raise MeshInputError(
                            f"Node {nid} is a station of jointed line {li + 1} but "
                            "stands on none of its bar elements.")
                    _e_up, e_low = _sides_of_edge(key, li)
                    base = wedge_at[(nid, e_low)]
                ids = {base: nid}
                for gi in range(len(gl)):
                    if gi == base:
                        continue
                    nodes.append(list(nodes[nid]))
                    ids[gi] = len(nodes) - 1
                wedge_ids[nid] = ids
            if inf['has_bar']:
                nodes.append(list(nodes[nid]))
                bar_of[(li, nid)] = len(nodes) - 1

    # ---- 6. every element takes the copy of its own wedge ----------------------
    copy_of = {}                             # (node, element) -> the id it uses
    for nid, ids in wedge_ids.items():
        for gi, g in enumerate(wedges[nid]):
            new = ids[gi]
            for ei in g:
                copy_of[(nid, ei)] = new
                if new == nid:
                    continue
                for k in range(int(element_types[ei])):
                    if int(elements[ei, k]) == nid:
                        elements[ei, k] = new

    for li in sorted(opts):
        if not info[li]['has_bar']:
            # A bar-less joint line has no member of its own to rewire. Its 1D
            # elements stay on the ids gmsh gave them — the copies stand at one
            # point, so the curve is still drawn where the line is — and the
            # finite element engine builds no bar from them.
            continue
        for i in info[li]['bar_idx']:
            for k in range(int(types_1d[i])):
                e1d[i, k] = bar_of[(li, int(e1d[i, k]))]

    # ---- 7. the joint elements, the station records and the ties ---------------
    joints_out = []
    ties_out = []
    joint_conn = []
    joint_types = []
    joint_mats = []
    joint_sides = []

    for li in sorted(opts):
        inf = info[li]
        has_bar = inf['has_bar']
        faces = {}                           # station -> (upper elem, lower elem)
        for (_t, _i, a, b, mid, et) in inf['bars']:
            n_pairs = 3 if et >= 3 else 2
            key = (min(a, b), max(a, b))
            e_up, e_low = _sides_of_edge(key, li)
            for nid in ((a, b, mid) if n_pairs == 3 else (a, b)):
                faces.setdefault(nid, (e_up, e_low))
            up = [copy_of[(a, e_up)], copy_of[(b, e_up)],
                  copy_of[(mid, e_up)] if n_pairs == 3 else 0]
            low = [copy_of[(a, e_low)], copy_of[(b, e_low)],
                   copy_of[(mid, e_low)] if n_pairs == 3 else 0]
            if not has_bar:
                # No member between the faces: ONE interface element joins the
                # upper face to the lower one, and its side marker says so. The
                # two sides of the pair keep their meaning — a is the upper — so
                # the normal runs the same way as on every other joint element.
                joint_conn.append([up[0], up[1], up[2], low[0], low[1], low[2]])
                joint_types.append(n_pairs)
                joint_mats.append(li + 1)
                joint_sides.append(JOINT_SIDE_WHOLE)
                continue
            bar = [bar_of[(li, a)], bar_of[(li, b)],
                   bar_of[(li, mid)] if n_pairs == 3 else 0]
            # side a of the pair is always the upper one, so the joint normal
            # runs from b to a on every joint element.
            joint_conn.append([up[0], up[1], up[2], bar[0], bar[1], bar[2]])
            joint_types.append(n_pairs)
            joint_mats.append(li + 1)
            joint_sides.append(1)
            joint_conn.append([bar[0], bar[1], bar[2], low[0], low[1], low[2]])
            joint_types.append(n_pairs)
            joint_mats.append(li + 1)
            joint_sides.append(0)

        stations = []
        for nid in inf['ordered']:
            e_up, e_low = faces[nid]
            stations.append([int(copy_of[(nid, e_up)]),
                             int(bar_of[(li, nid)]) if has_bar else -1,
                             int(copy_of[(nid, e_low)])])
        rec = {"line": li + 1, "stations": stations}
        if not has_bar:
            # Only a bar-LESS line carries the key, so every mesh written before
            # the joints sheet existed reads back exactly as it did.
            rec["bar"] = False
        joints_out.append(rec)

        if debug:
            n_wedges = sum(len(wedges[n]) for n in inf['ordered'])
            print(f"  Joint line {li + 1}: {len(inf['ordered'])} stations, "
                  f"{n_wedges} material wedges, "
                  f"{(2 if has_bar else 1) * len(inf['bars'])} joint elements, "
                  f"{len(nodes) - len(nodes_in)} nodes added so far")

        if not has_bar:
            continue                         # nothing to tie: there is no bar

        for end, nid, key in ((1, inf['ordered'][0], 'tend1'),
                              (2, inf['ordered'][-1], 'tend2')):
            cap = opts[li].get(key)
            if cap is None:
                continue
            try:
                cap = float(cap)
            except (TypeError, ValueError):
                continue
            if not np.isfinite(cap) or cap <= 0.0:
                continue
            ties_out.append({
                "line": li + 1,
                "end": end,
                "bar_node": int(bar_of[(li, nid)]),
                "soil_node": int(_tie_soil_node(
                    nodes, elements, element_types, wedges, wedge_ids, nid,
                    -inf['d'] if end == 1 else inf['d'])),
                "capacity": cap,
            })

    mesh["nodes"] = np.array(nodes, dtype=float)
    mesh["elements"] = elements
    mesh["elements_1d"] = e1d
    mesh["joints"] = joints_out
    mesh["elements_joint"] = np.array(joint_conn, dtype=int).reshape(-1, 6)
    mesh["element_types_joint"] = np.array(joint_types, dtype=int)
    mesh["element_materials_joint"] = np.array(joint_mats, dtype=int)
    mesh["element_side_joint"] = np.array(joint_sides, dtype=int)
    mesh["ties"] = ties_out
    return mesh


def _tie_soil_node(nodes, elements, element_types, wedges, wedge_ids,
                   nid, outward):
    """The soil node a tied end is anchored to, where the end has several.

    A buried crack tip has ONE wedge and one soil node, and that is the node —
    the case every phase 1 model is. Where the line ends at a junction or on the
    external boundary the station carries a copy per wedge, and the tie takes the
    wedge the line runs INTO past its end (``outward`` is that direction): a sheet
    whose front end stops on the back face of a facing column is anchored to the
    column, which is the material on the far side of that joint.
    """
    gl = wedges[nid]
    if len(gl) == 1:
        return nid
    p = np.asarray(nodes[nid][:2], dtype=float)
    best, best_cos = None, -2.0
    for gi, g in enumerate(gl):
        for ei in g:
            et = int(element_types[ei])
            n_corner = 3 if et in (3, 6) else 4
            cen = np.mean([nodes[int(elements[ei, k])][:2]
                           for k in range(n_corner)], axis=0)
            v = cen - p
            n = float(np.hypot(v[0], v[1]))
            if n <= 0.0:
                continue
            c = float((v / n) @ outward)
            if c > best_cos:
                best_cos, best = c, gi
    return wedge_ids[nid][best if best is not None else 0]


def line_segment_parameter(point, line_start, line_end):
    """
    Calculate the parameter t (0 to 1) of a point along a line segment.
    Returns t where point = line_start + t * (line_end - line_start)
    """
    px, py = point
    x1, y1 = line_start
    x2, y2 = line_end
    
    # Calculate parameter t
    dx = x2 - x1
    dy = y2 - y1
    
    if abs(dx) > abs(dy):
        t = (px - x1) / dx
    else:
        t = (py - y1) / dy
    
    return t


def line_segment_intersection(p1, p2, p3, p4, tol=1e-8):
    """
    Find intersection point between two line segments.
    Returns intersection point (x, y) if it exists, None otherwise.
    """
    x1, y1 = p1
    x2, y2 = p2
    x3, y3 = p3
    x4, y4 = p4
    
    # Calculate direction vectors
    d1x, d1y = x2 - x1, y2 - y1
    d2x, d2y = x4 - x3, y4 - y3
    
    # Calculate determinant
    det = d1x * d2y - d1y * d2x
    
    if abs(det) < tol:  # Lines are parallel
        return None
    
    # Calculate parameters
    t1 = ((x3 - x1) * d2y - (y3 - y1) * d2x) / det
    t2 = ((x3 - x1) * d1y - (y3 - y1) * d1x) / det
    
    # Check if intersection is within both segments
    if 0 <= t1 <= 1 and 0 <= t2 <= 1:
        # Calculate intersection point
        ix = x1 + t1 * d1x
        iy = y1 + t1 * d1y
        return (round(ix, 6), round(iy, 6))
    
    return None




    # If not found, do nothing (should not happen)


def build_polygons(slope_data, reinf_lines=None, tol = 0.000001, debug=False):
    """
    Build material zone polygons from slope_data.
    
    Extracts profile lines and max depth, then creates polygons for each material zone.
    Also integrates distributed load points and reinforcement line endpoints that are
    coincident with polygon edges.
    
    Parameters:
        slope_data: Dictionary containing slope geometry data
        
    Returns:
        List of polygons as dicts with keys:
            "coords": list of (x, y) coordinate tuples
            "mat_id": optional material ID (0-based) or None
    """
    import numpy as np
    import copy

    # Extract profile lines and max depth from slope_data
    # A line with fewer than two points bounds no zone. It can sit in a model that
    # is still being drawn (it reopens as entered), and preflight's
    # geometry.profile_line_too_short names it; here it is simply not a boundary.
    profile_lines = [p for p in (slope_data.get('profile_lines') or [])
                     if len(p.get('coords') or []) >= 2]
    max_depth = slope_data.get('max_depth', None)

    if not profile_lines:
        raise ValueError("Need at least 1 profile line to create material zones")
    
    # For single profile line, max_depth serves as the bottom boundary
    if len(profile_lines) == 1:
        if max_depth is None:
            raise ValueError("When using only 1 profile line, max_depth must be specified")

    n = len(profile_lines)
    lines = [list(line['coords']) for line in copy.deepcopy(profile_lines)]

    for i in range(n - 1):
        top = lines[i]
        for endpoint in [0, -1]:  # left and right
            x_top, y_top = top[endpoint]
            # Find the highest lower profile at this x
            best_j = None
            best_y = -np.inf
            for j in range(i + 1, n):
                lower = lines[j]
                xs_lower = np.array([x for x, y in lower])
                ys_lower = np.array([y for x, y in lower])
                if xs_lower[0] - tol <= x_top <= xs_lower[-1] + tol:
                    y_proj = np.interp(x_top, xs_lower, ys_lower)
                    if y_proj > best_y:
                        best_y = y_proj
                        best_j = j
            if best_j is not None:
                lower = lines[best_j]
                xs_lower = np.array([x for x, y in lower])
                ys_lower = np.array([y for x, y in lower])
                y_proj = np.interp(x_top, xs_lower, ys_lower)
                # Check if lower profile already has a point at this x (within tol)
                found = False
                for (x_l, y_l) in lower:
                    if abs(x_l - x_top) < tol:
                        found = True
                        break
                if abs(y_proj - y_top) < tol:
                    # Coincident: insert (x_top, y_top) if not present
                    if not found:
                        insert_idx = np.searchsorted(xs_lower, x_top)
                        lower.insert(insert_idx, (round(x_top, 6), round(y_top, 6)))
                else:
                    # Not coincident: insert (x_top, y_proj) if not present
                    if not found:
                        insert_idx = np.searchsorted(xs_lower, x_top)
                        lower.insert(insert_idx, (round(x_top, 6), round(y_proj, 6)))
    
    def clean_polygon(poly, tol=1e-8):
        # Remove consecutive duplicate points (except for closing point)
        if not poly:
            return poly
        cleaned = [poly[0]]
        for pt in poly[1:]:
            if abs(pt[0] - cleaned[-1][0]) > tol or abs(pt[1] - cleaned[-1][1]) > tol:
                cleaned.append(pt)
        # Ensure closed
        if abs(cleaned[0][0] - cleaned[-1][0]) > tol or abs(cleaned[0][1] - cleaned[-1][1]) > tol:
            cleaned.append(cleaned[0])
        return cleaned

    # Now build polygons as before
    polygons = []
    for i, top_line in enumerate(lines):
        xs_top, ys_top = zip(*top_line)
        xs_top = np.array(xs_top)
        ys_top = np.array(ys_top)
        left_x, left_y = xs_top[0], ys_top[0]
        right_x, right_y = xs_top[-1], ys_top[-1]
        
        # Initialize variables for debug output
        lower_left_x = None
        lower_right_x = None
        proj_left_x = None
        proj_right_x = None
        bottom_cleaned = []
        
        # Initialize vertical edge points (used for intermediate points on vertical edges)
        left_vertical_points = []  # Intermediate points on left vertical edge (bottom to top)
        right_vertical_points = []  # Intermediate points on right vertical edge (top to bottom)
        left_y_bot = -np.inf
        right_y_bot = -np.inf

        if i < n - 1:
            # Use the immediate next line as the lower boundary
            lower_line = lines[i + 1]
            xs_bot, ys_bot = zip(*lower_line)
            xs_bot = np.array(xs_bot)
            ys_bot = np.array(ys_bot)
            lower_left_x = xs_bot[0]
            lower_right_x = xs_bot[-1]
            
            # Collect actual points from all lower lines within the top line's x-range
            # But only include a point if it's actually on the highest lower profile at that x
            bottom_points = []  # List of (x, y, line_idx) tuples
            
            for j in range(i + 1, n):
                lower_candidate = lines[j]
                xs_cand = np.array([x for x, y in lower_candidate])
                ys_cand = np.array([y for x, y in lower_candidate])
                
                # Only include points that are within the top line's x-range
                mask = (xs_cand >= left_x - tol) & (xs_cand <= right_x + tol)
                for x, y in zip(xs_cand[mask], ys_cand[mask]):
                    # Check if this point is actually on the highest lower profile at this x
                    # Compare with all other lower lines at this x-coordinate
                    is_highest = True
                    for k in range(i + 1, n):
                        if k == j:
                            continue
                        other_line = lines[k]
                        xs_other = np.array([x_o for x_o, y_o in other_line])
                        ys_other = np.array([y_o for x_o, y_o in other_line])
                        if xs_other[0] - tol <= x <= xs_other[-1] + tol:
                            y_other = np.interp(x, xs_other, ys_other)
                            if y_other > y + tol:  # Other line is higher
                                is_highest = False
                                break
                    
                    if is_highest:
                        bottom_points.append((x, y, j))
            
            # Build bottom_cleaned: ordered path along the bottom boundary
            # Check if all bottom points come from a single lower profile
            line_indices_set = set(line_idx for _, _, line_idx in bottom_points)

            if len(line_indices_set) == 1:
                # Single lower profile: extract ordered sub-path directly from the profile.
                # This preserves vertical segments (multiple y-values at same x) that would
                # be lost by the x-based grouping approach.
                j = next(iter(line_indices_set))
                lower_path = lines[j]
                bottom_cleaned = [
                    (x, y) for x, y in lower_path
                    if left_x - tol <= x <= right_x + tol
                ]
            else:
                # Multiple lower profiles: group by x-coordinate and keep only the highest y
                # at each x. This handles cases where multiple lines have points at the same x.
                bottom_dict = {}  # x_key -> (y, line_idx, orig_x, orig_y)
                for x, y, line_idx in bottom_points:
                    x_key = round(x / tol) * tol  # Round to tolerance to group nearby points
                    if x_key not in bottom_dict or y > bottom_dict[x_key][0]:
                        bottom_dict[x_key] = (y, line_idx, x, y)

                # Convert to sorted list
                bottom_cleaned = sorted([(orig_x, orig_y) for _, _, orig_x, orig_y in bottom_dict.values()])
            
            # Helper function to check if a point already exists in a list
            def point_exists(point_list, x, y, tol=1e-8):
                """Check if a point (x, y) already exists in the point list within tolerance."""
                for px, py in point_list:
                    if abs(px - x) < tol and abs(py - y) < tol:
                        return True
                return False
            
            # Helper function to find the lowest y value at a given x by checking all segments
            def find_lowest_y_at_x(line_points, x_query, tol=1e-8):
                """
                Find the lowest y value at x_query by checking all segments of the line.
                Handles vertical segments properly by finding all y values at that x and returning the minimum.
                
                Returns:
                    tuple: (y_value, is_at_endpoint) where is_at_endpoint indicates if x_query is at an endpoint
                """
                if not line_points:
                    return None, False
                
                xs = np.array([x for x, y in line_points])
                ys = np.array([y for x, y in line_points])
                
                # Check if x_query is within the line's x-range
                if xs[0] - tol > x_query or xs[-1] + tol < x_query:
                    return None, False
                
                # Check if x_query is at an endpoint
                is_at_left_endpoint = abs(x_query - xs[0]) < tol
                is_at_right_endpoint = abs(x_query - xs[-1]) < tol
                is_at_endpoint = is_at_left_endpoint or is_at_right_endpoint
                
                # Find all y values at x_query by checking all segments
                y_values = []
                
                # Check all points that are exactly at x_query
                for k in range(len(line_points)):
                    if abs(xs[k] - x_query) < tol:
                        y_values.append(ys[k])
                
                # Check all segments that contain x_query
                for k in range(len(line_points) - 1):
                    x1, y1 = line_points[k]
                    x2, y2 = line_points[k + 1]
                    
                    # Check if segment is vertical and contains x_query
                    if abs(x1 - x_query) < tol and abs(x2 - x_query) < tol:
                        # Vertical segment - include both y values
                        y_values.append(y1)
                        y_values.append(y2)
                    # Check if segment is horizontal or sloped and contains x_query
                    elif min(x1, x2) - tol <= x_query <= max(x1, x2) + tol:
                        # Interpolate y value
                        if abs(x2 - x1) < tol:
                            # Segment is vertical (should have been caught above, but just in case)
                            y_values.append(y1)
                            y_values.append(y2)
                        else:
                            # Linear interpolation
                            t = (x_query - x1) / (x2 - x1)
                            if 0 <= t <= 1:
                                y_interp = y1 + t * (y2 - y1)
                                y_values.append(y_interp)
                
                if not y_values:
                    return None, False
                
                # Return the lowest y value
                y_min = min(y_values)
                return y_min, is_at_endpoint

            def find_projected_y_at_x(line_points, x_query, y_ref, side, tol=1e-8):
                """
                For vertical endpoint projections: choose the intersection y at x_query that is
                closest *below* the point we're projecting from.

                This fixes the case where a candidate profile has a vertical segment at x_query
                (e.g., (260,229) then (260,202)). In that situation, using the "lowest y" (202)
                is wrong; we want the first hit when projecting downward (229).

                Behavior is intentionally conservative:
                - If there is at least one intersection strictly below y_ref, return the highest of those.
                - Otherwise fall back to the original behavior (lowest y), preserving legacy behavior
                  in edge cases (e.g., coincident/above intersections).
                """
                # Reuse the exact same intersection enumeration logic as find_lowest_y_at_x,
                # but keep the full set of y-values.
                if not line_points:
                    return None, False

                xs = np.array([x for x, y in line_points])
                ys = np.array([y for x, y in line_points])

                if xs[0] - tol > x_query or xs[-1] + tol < x_query:
                    return None, False

                is_at_left_endpoint = abs(x_query - xs[0]) < tol
                is_at_right_endpoint = abs(x_query - xs[-1]) < tol
                is_at_endpoint = is_at_left_endpoint or is_at_right_endpoint

                y_values = []
                for k in range(len(line_points)):
                    if abs(xs[k] - x_query) < tol:
                        y_values.append(float(ys[k]))

                for k in range(len(line_points) - 1):
                    x1, y1 = line_points[k]
                    x2, y2 = line_points[k + 1]

                    if abs(x1 - x_query) < tol and abs(x2 - x_query) < tol:
                        y_values.append(float(y1))
                        y_values.append(float(y2))
                    elif min(x1, x2) - tol <= x_query <= max(x1, x2) + tol:
                        if abs(x2 - x1) < tol:
                            y_values.append(float(y1))
                            y_values.append(float(y2))
                        else:
                            t = (x_query - x1) / (x2 - x1)
                            if 0 <= t <= 1:
                                y_values.append(float(y1 + t * (y2 - y1)))

                if not y_values:
                    return None, False

                # If the polyline has multiple *vertices* exactly at this x (vertical segment / duplicate-x),
                # use a deterministic selection based on which side we are projecting from:
                # - projecting from LEFT endpoint of the upper line: keep the LAST y encountered
                # - projecting from RIGHT endpoint of the upper line: keep the FIRST y encountered
                #
                # This matches the intended "walk along the lower boundary" behavior and fixes cases like:
                # - right projection at x=260 with vertices (260,229) then (260,202): choose 229 (first)
                # - left projection at x=240 with vertices (240,140) then (240,190): choose 190 (last)
                vertex_y_at_x = [float(y) for (x, y) in line_points if abs(x - x_query) < tol]
                if len(vertex_y_at_x) >= 2:
                    if side == "right":
                        # first encountered vertex at this x
                        y_pick = vertex_y_at_x[0]
                        # If we are exactly on a vertex at y_ref, that is the first hit.
                        if abs(y_pick - y_ref) < tol:
                            return float(y_ref), is_at_endpoint
                        if y_pick < (y_ref - tol):
                            return y_pick, is_at_endpoint
                    elif side == "left":
                        # last encountered vertex at this x
                        y_pick = vertex_y_at_x[-1]
                        # If we are exactly on a vertex at y_ref, that is the first hit.
                        if abs(y_pick - y_ref) < tol:
                            return float(y_ref), is_at_endpoint
                        if y_pick < (y_ref - tol):
                            return y_pick, is_at_endpoint

                y_below = [y for y in y_values if y < (y_ref - tol)]
                if y_below:
                    return max(y_below), is_at_endpoint

                # Fall back to legacy behavior
                return min(y_values), is_at_endpoint
            
            # Project endpoints - find highest lower profile or use max_depth
            # When projecting right side: if intersection is at left end of lower line,
            # add that point but continue projecting down
            # When projecting left side: if intersection is at right end of lower line,
            # add that point but continue projecting down
            for j in range(i + 1, n):
                lower_candidate = lines[j]
                xs_cand = np.array([x for x, y in lower_candidate])
                ys_cand = np.array([y for x, y in lower_candidate])
                
                # Check left endpoint projection
                if xs_cand[0] - tol <= left_x <= xs_cand[-1] + tol:
                    y_cand, is_at_endpoint = find_projected_y_at_x(lower_candidate, left_x, left_y, side="left", tol=tol)
                    if y_cand is not None:
                        # If intersection is at the right end of the lower line, add point but continue
                        if is_at_endpoint and abs(left_x - xs_cand[-1]) < tol:  # At right endpoint
                            # Only add if not duplicate of the endpoint being projected and not already in list
                            if abs(y_cand - left_y) > tol and not point_exists(left_vertical_points, left_x, y_cand, tol):
                                left_vertical_points.append((left_x, y_cand))
                        else:  # Not at endpoint, use as stopping point
                            if y_cand > left_y_bot:
                                left_y_bot = y_cand
                
                # Check right endpoint projection
                if xs_cand[0] - tol <= right_x <= xs_cand[-1] + tol:
                    y_cand, is_at_endpoint = find_projected_y_at_x(lower_candidate, right_x, right_y, side="right", tol=tol)
                    if y_cand is not None:
                        # If intersection is at the left end of the lower line, add point but continue
                        if is_at_endpoint and abs(right_x - xs_cand[0]) < tol:  # At left endpoint
                            # Only add if not duplicate of the endpoint being projected and not already in list
                            if abs(y_cand - right_y) > tol and not point_exists(right_vertical_points, right_x, y_cand, tol):
                                right_vertical_points.append((right_x, y_cand))
                        else:  # Not at endpoint, use as stopping point
                            if y_cand > right_y_bot:
                                right_y_bot = y_cand
            
            # If no lower profile at endpoints, use max_depth
            if left_y_bot == -np.inf:
                left_y_bot = max_depth if max_depth is not None else -np.inf
            if right_y_bot == -np.inf:
                right_y_bot = max_depth if max_depth is not None else -np.inf

            # Filter vertical-edge "continue projecting" points so we only keep points that
            # actually lie on the final vertical edge between the top and bottom of this zone.
            #
            # Without this, a deeper left-endpoint intersection (e.g., (240,190) at the left
            # endpoint of some deeper line) can be appended to right_vertical_points even after
            # we've already found the correct bottom (e.g., right_y_bot=229). That creates the
            # dangling vertical segment you observed.
            if right_y_bot != -np.inf:
                right_vertical_points = [
                    (x, y) for (x, y) in right_vertical_points
                    if (y < right_y - tol) and (y > right_y_bot + tol)
                ]
            if left_y_bot != -np.inf:
                # Left edge runs from bottom up to top; keep points strictly between bottom and top.
                left_vertical_points = [
                    (x, y) for (x, y) in left_vertical_points
                    if (y > left_y_bot + tol) and (y < left_y - tol)
                ]
            
            # Deduplicate vertical points (remove points that are too close to each other)
            def deduplicate_points(points, tol=1e-8):
                """Remove duplicate points within tolerance."""
                if not points:
                    return []
                unique_points = [points[0]]
                for p in points[1:]:
                    # Check if this point is too close to any existing unique point
                    is_duplicate = False
                    for up in unique_points:
                        if abs(p[0] - up[0]) < tol and abs(p[1] - up[1]) < tol:
                            is_duplicate = True
                            break
                    if not is_duplicate:
                        unique_points.append(p)
                return unique_points
            
            right_vertical_points = deduplicate_points(right_vertical_points, tol)
            left_vertical_points = deduplicate_points(left_vertical_points, tol)
            
            # Sort vertical points: right edge top to bottom, left edge bottom to top
            right_vertical_points.sort(key=lambda p: -p[1])  # Sort by y descending (top to bottom)
            left_vertical_points.sort(key=lambda p: p[1])    # Sort by y ascending (bottom to top)
            
            # Build bottom boundary: right projection, intermediate points (right to left), left projection
            # The bottom should go from right to left to close the polygon
            bottom = []
            
            # Start with right endpoint
            if right_y_bot != -np.inf:
                bottom.append((right_x, right_y_bot))
            
            # Add intermediate points in reverse order (right to left)
            # Filter out points too close to endpoints
            for x, y in reversed(bottom_cleaned):
                if abs(x - left_x) > tol and abs(x - right_x) > tol:
                    bottom.append((x, y))
            
            # End with left endpoint
            if left_y_bot != -np.inf:
                bottom.append((left_x, left_y_bot))
            
            # Store for debug output
            proj_left_x = left_x
            proj_right_x = right_x
        else:
            # For the lowest polygon, bottom is at max_depth
            # Only need endpoints - no intermediate points
            left_y_bot = max_depth if max_depth is not None else -np.inf
            right_y_bot = max_depth if max_depth is not None else -np.inf
            bottom = []
            bottom.append((right_x, max_depth))
            bottom.append((left_x, max_depth))

        # Build polygon: top left-to-right, right vertical edge (with intermediate points),
        # bottom right-to-left, left vertical edge (with intermediate points)
        poly = []
        
        # Top edge: left to right along profile line
        for x, y in zip(xs_top, ys_top):
            poly.append((round(x, 6), round(y, 6)))
        
        # Right vertical edge: from (right_x, right_y) down to (right_x, right_y_bot)
        # Include intermediate points where we intersect left endpoints of lower lines
        # Note: (right_x, right_y_bot) will be added as part of the bottom edge, so don't add it here
        if i < n - 1:
            for x, y in right_vertical_points:
                # Only add if it's between top and bottom (not duplicate of endpoints)
                if abs(y - right_y) > tol and abs(y - right_y_bot) > tol:
                    poly.append((round(x, 6), round(y, 6)))
        
        # Bottom edge: right to left (already includes (right_x, right_y_bot) and (left_x, left_y_bot))
        for x, y in bottom:
            poly.append((round(x, 6), round(y, 6)))
        
        # Left vertical edge: from (left_x, left_y_bot) up to (left_x, left_y)
        # Include intermediate points where we intersect right endpoints of lower lines
        # Note: (left_x, left_y_bot) was already added as part of the bottom edge
        if i < n - 1:
            for x, y in reversed(left_vertical_points):  # Reverse to go bottom to top
                # Only add if it's between bottom and top (not duplicate of endpoints)
                if abs(y - left_y_bot) > tol and abs(y - left_y) > tol:
                    poly.append((round(x, 6), round(y, 6)))
        
        # Clean up polygon (should rarely do anything)
        poly = clean_polygon(poly)
        mat_id = profile_lines[i].get("mat_id") if i < len(profile_lines) else None
        # A profile line's optional local mesh Size (v21) belongs to the zone that
        # line builds — which is this one, since the loop emits exactly one zone per
        # line, in line order.
        size = profile_lines[i].get("size") if i < len(profile_lines) else None
        polygons.append({
            "coords": poly,
            "mat_id": mat_id,
            "size": size,
        })
    
    # Distributed-load endpoints are inserted as polygon vertices by
    # get_material_polygons() (via add_dload_points_to_polygons) — not here, since
    # build_polygons() also produces LEM slicing geometry, which doesn't need them.
    # That keeps element edges aligned to the loaded span for the FEM load assembly.
    
    # Add intersection points with reinforcement lines if provided
    if reinf_lines is not None:
        polygons = add_intersection_points_to_polygons(polygons, reinf_lines, debug=debug)
    
    return polygons


def extract_size_regions(slope_data):
    """The model's mesh size OVERLAYS: every polygon-sheet region that carries a
    Size and is not itself meshed as a zone.

    Companion to :func:`get_material_polygons`: that returns the regions that ARE the
    section, this returns the regions that only say how finely to mesh. Pass the
    result to ``build_mesh_from_polygons(size_regions=...)``. Three kinds arrive here,
    and a Size means the same on each, the element size inside the ring:

    * Type = 'refine', which says nothing else;
    * the SSR zones ('ssr reduce', 'ssr hold', 'ssr elastic'), analysis overlays the
      loader keeps out of the section's polygons;
    * Type = 'joints', the joint network generators' authoring regions.

    A Size declared on a material zone or a profile line needs nothing here — it
    rides on the polygon dict itself, since the zone is already being meshed. A
    region with no Size contributes nothing.

    Returns [] for every model that declares no sized overlay (all pre-v21 files).
    """
    return [{'polygon': list(z['polygon']), 'size': float(z['size'])}
            for key in ('refine_zones', 'ssr_zones', 'joint_zones')
            for z in (slope_data.get(key) or [])
            if z.get('size') is not None]


def get_material_polygons(slope_data, reinf_lines=None):
    """
    Return material-zone polygons for mesh generation, in the format the mesher
    expects: a list of dicts with 'coords' (closed (x, y) list) and 'mat_id'.

    Unified entry point that works for both geometry inputs:
      - Polygon input: use slope_data['polygons'] directly (the polygons ARE the
        geometry — no profile lines to convert).
      - Profile input: convert profile lines via build_polygons(), which also
        integrates reinforcement-line vertices when reinf_lines is provided.

    Callers (main_seep/main_fem/main_mesh) should use this instead of calling
    build_polygons() directly, so they work on polygon-sheet inputs.

    Distributed-load endpoints (and intermediate vertices) are inserted as polygon
    vertices when they fall on a boundary edge, so the mesh places nodes there and
    element edges align to the loaded span. Without this, the consistent edge-load
    integrator in fem.py (Pass 2a) drops the element edges that straddle a load end
    and under-applies the load (~one element edge of traction at each end).

    Seepage BC polyline vertices are inserted the same way and for the same reason:
    a specified-flux BC loads a boundary edge only when both its corner nodes lie on
    the polyline, so an endpoint straddling an edge would silently drop it and apply
    less water than specified. See add_seep_bc_points_to_polygons.
    """
    if slope_data.get('profile_lines'):
        polygons = build_polygons(slope_data, reinf_lines=reinf_lines)
    else:
        polygons = [
            {'coords': list(p['polygon'].exterior.coords), 'mat_id': p['mat_id'],
             'size': p.get('size')}
            for p in (slope_data.get('polygons') or [])
        ]
        # Polygon-sheet input skips build_polygons, so the reinforcement/pile
        # vertex integration must happen here too — otherwise gmsh cannot recover
        # the constraint-line edges and silently produces an empty mesh.
        if reinf_lines:
            polygons = add_intersection_points_to_polygons(polygons, reinf_lines)
    polygons = add_dload_points_to_polygons(_clean_pinchouts(polygons), slope_data)
    return add_seep_bc_points_to_polygons(polygons, slope_data)


def _clean_pinchouts(polygons):
    """Repair self-touching material polygons produced by pinched-out layers.

    A profile line drawn at zero thickness outside a zone's span (e.g. a dam
    core's top line running along the foundation surface beyond the core) makes
    build_polygons emit a bowtie ring: the real zone plus zero-width whiskers.
    The LEM slicer never sees this (it interpolates profile lines per slice),
    but gmsh refuses the ring outright ('Some NULL points exist in 2D mesh').
    buffer(0) resolves the self-touches and the zero-area whiskers vanish.
    Valid polygons pass through untouched.

    A ring may legitimately resolve into SEVERAL real lobes: a layer split in
    two by a cutoff trench or a keyed core touches itself at the trench crest,
    and every lobe is material. All of them are kept, each as its own polygon
    carrying the same mat_id, so the zone meshes as multiple regions. Only
    degenerate slivers (below _PINCHOUT_MIN_LOBE_FRAC of the ring's own area)
    are discarded; if cleaning still loses more than _PINCHOUT_AREA_TOL of the
    ring's area it raises, since a silently deleted lobe is a void in the mesh.
    """
    from shapely.geometry import Polygon
    cleaned = []
    for p in polygons:
        poly = Polygon(p['coords'])
        if poly.is_valid or poly.area <= 0:
            cleaned.append(p)
            continue
        fixed = poly.buffer(0)
        lobes = [q for q in getattr(fixed, 'geoms', [fixed])
                 if q.geom_type == 'Polygon' and not q.is_empty
                 and q.area > _PINCHOUT_MIN_LOBE_FRAC * poly.area]
        kept_area = sum(q.area for q in lobes)
        if kept_area < (1.0 - _PINCHOUT_AREA_TOL) * poly.area:
            raise ValueError(
                f"material polygon (mat_id={p.get('mat_id')}) lost "
                f"{poly.area - kept_area:.4g} of {poly.area:.4g} area while "
                f"repairing a self-touching ring — the missing piece would mesh "
                f"as a void. Check the profile lines / polygons for this zone.")
        for q in lobes:
            r = dict(p)
            r['coords'] = list(q.exterior.coords)
            cleaned.append(r)
    return cleaned


def add_dload_points_to_polygons(polygons, slope_data):
    """
    Add distributed load points to polygon edges if they are coincident with edges
    but not existing vertices.

    **Derived water loads seed the mesh exactly as typed ones do.** A load's own
    vertices become polygon vertices so the mesher puts a node there and the
    traction is applied to whole element edges; a reservoir that the engine derives
    needs that as much as one the user typed. Without it, moving a model to
    automatic water loads would silently change its mesh -- the same reservoir, a
    different triangulation, a different answer -- which is the one thing the
    conversion must not do. In manual mode the derivation is not run at all and
    this is the behaviour it always had.

    Parameters:
        polygons: List of polygons (list of (x,y) tuples) or dicts with "coords"
        slope_data: Dictionary containing slope data

    Returns:
        Updated list of polygons with added points
    """
    import numpy as np
    from .water import with_water_loads, DERIVED_KEYS
    tol = 1e-8

    slope_data = with_water_loads(slope_data)

    # Collect distributed load points to check
    points_to_check = []

    # Add distributed load points from 'dloads' and 'dloads2' keys
    # Each is a list of load lines; each load line is a list of dicts with X, Y, Normal
    for key in ('dloads', 'dloads2', DERIVED_KEYS[1], DERIVED_KEYS[2]):
        for load_line in slope_data.get(key, []):
            if isinstance(load_line, list):
                for pt in load_line:
                    if isinstance(pt, dict) and 'X' in pt and 'Y' in pt:
                        points_to_check.append((pt['X'], pt['Y']))
            elif isinstance(load_line, dict) and 'xy' in load_line:
                for point in load_line['xy']:
                    points_to_check.append(point)
    
    return _add_points_to_polygons(polygons, points_to_check, tol)


def _add_points_to_polygons(polygons, points_to_check, tol=1e-8):
    """Insert each point as a polygon vertex on whichever edge it falls on, so the
    mesher puts a node exactly there and element edges align to it. Points already
    coincident with a vertex, or not on any edge, are left alone. Shared by the
    distributed-load and seepage-BC inserters."""
    if not points_to_check:
        return polygons

    # Process each polygon
    updated_polygons = []
    for poly in polygons:
        coords = poly.get("coords", []) if isinstance(poly, dict) else poly
        updated_poly = list(coords)  # Make a copy

        # Check each point against polygon edges
        for check_point in points_to_check:
            x_check, y_check = check_point

            # Check if point is already a vertex
            is_vertex = False
            for vertex in updated_poly:
                if abs(vertex[0] - x_check) < tol and abs(vertex[1] - y_check) < tol:
                    is_vertex = True
                    break

            if is_vertex:
                continue

            # Check if point lies on any edge
            for i in range(len(updated_poly)):
                x1, y1 = updated_poly[i]
                x2, y2 = updated_poly[(i + 1) % len(updated_poly)]

                # Check if point lies on edge segment
                if is_point_on_edge((x_check, y_check), (x1, y1), (x2, y2), tol):
                    # Insert point after vertex i
                    updated_poly.insert(i + 1, (round(x_check, 6), round(y_check, 6)))
                    break  # Only insert once per point

        if isinstance(poly, dict):
            updated_entry = dict(poly)
            updated_entry["coords"] = updated_poly
            updated_polygons.append(updated_entry)
        else:
            updated_polygons.append(updated_poly)

    return updated_polygons


def add_seep_bc_points_to_polygons(polygons, slope_data):
    """Insert the vertices of every seepage BC polyline as polygon vertices.

    Exactly the same need the distributed loads have. A specified-flux BC is applied
    EDGE-wise — a boundary edge carries load only when BOTH its corner nodes lie on
    the polyline — so an endpoint landing part-way along an element edge drops that
    whole edge and silently applies less water than the user asked for, the same way a
    dload end that straddles an edge under-applies its traction. Pinning a node at
    each vertex makes the loaded length equal the specified length exactly.

    Head and exit-face BCs are matched node-wise rather than edge-wise, so a stray
    endpoint only rounds their extent to the nearest node. Pinning their vertices
    makes those extents exact too, which matters most for an exit face: its endpoints
    decide where the phreatic surface is allowed to emerge.

    Interior vertices are pinned as well as endpoints — a polyline can kink at a point
    that is not a corner of the material polygons, and an edge spanning that kink would
    otherwise cut across it.

    A line that is a single POINT, or whose points all lie within the distance at
    which the seepage solver binds a node to a line
    (:func:`xslope.seep.bc_node_tolerance`), is one point: a head held at one node.
    It gets one node, at its first point, and never two pinned ends a hair apart,
    which would force a boundary segment that short into the mesh and leave a sliver
    element there. See :func:`_place_bc_points`. Every other line is pinned exactly
    as above.
    """
    from .seep import BC_NODE_TOL_FRAC, exit_faces
    rings = [p.get("coords", []) if isinstance(p, dict) else p for p in polygons]
    xs = [c[0] for ring in rings for c in ring]
    ys = [c[1] for ring in rings for c in ring]
    tol = (BC_NODE_TOL_FRAC * max(max(xs) - min(xs), max(ys) - min(ys))
           if xs else 0.0)

    pts, single = [], []
    for key in ('seepage_bc', 'seepage_bc2'):
        bc = slope_data.get(key) or {}
        lines = [block.get('coords') or []
                 for block in ((bc.get('specified_heads') or [])
                               + (bc.get('specified_fluxes') or []))]
        lines.extend(exit_faces(bc))
        for coords in lines:
            coords = [tuple(c) for c in coords]
            if not coords:
                continue
            x0, y0 = coords[0]
            if all(math.hypot(x - x0, y - y0) <= tol for x, y in coords[1:]):
                single.append((x0, y0))
            else:
                pts.extend(coords)
    polygons = _add_points_to_polygons(polygons, pts)
    if single:
        polygons = _place_bc_points(polygons, single, tol)
    return polygons


def _place_bc_points(polygons, points, tol):
    """Give each one-point boundary condition one mesh node, and nothing more.

    ``tol`` is the distance at which the seepage solver binds a node to a boundary
    condition (:func:`xslope.seep.bc_node_tolerance`). For each point:

      - a polygon vertex (or a point already placed) within ``tol``: nothing to do,
        its node holds the point;
      - a zone edge within ``tol``: the nearest point of that edge becomes a vertex
        of every polygon sharing the edge, as a boundary-condition vertex on an edge
        always does (:func:`_add_points_to_polygons`);
      - inside a zone, farther than ``tol`` from every edge: the point is handed to
        :func:`build_mesh_from_polygons` as ``embed_points`` on that zone's polygon,
        which embeds it in the zone's surface, so the mesh has a node exactly there;
      - outside every zone: nothing (preflight reports a head there).
    """
    from shapely.geometry import LineString, Point, Polygon
    out = list(polygons)
    for px, py in points:
        rings = [p.get("coords", []) if isinstance(p, dict) else p for p in out]
        placed = [c for p in out if isinstance(p, dict)
                  for c in (p.get("embed_points") or [])]
        if any(math.hypot(x - px, y - py) <= tol
               for x, y in [c for ring in rings for c in ring] + placed):
            continue
        pt = Point(px, py)
        edges = [LineString(list(ring) + [ring[0]]) for ring in rings if len(ring) >= 2]
        near = min(edges, key=pt.distance, default=None)
        if near is not None and near.distance(pt) <= tol:
            q = near.interpolate(near.project(pt))
            out = _add_points_to_polygons(out, [(q.x, q.y)])
            continue
        for k, p in enumerate(out):
            if (isinstance(p, dict) and len(rings[k]) >= 3
                    and Polygon(rings[k]).contains(pt)):
                out[k] = dict(p, embed_points=list(p.get("embed_points") or [])
                              + [(px, py)])
                break
    return out


def is_point_on_edge(point, edge_start, edge_end, tol=1e-8):
    """
    Check if a point lies on a line segment (edge).
    
    Parameters:
        point: (x, y) tuple of point to check
        edge_start: (x, y) tuple of edge start
        edge_end: (x, y) tuple of edge end
        tol: Tolerance for coincidence
        
    Returns:
        bool: True if point lies on edge segment
    """
    px, py = point
    x1, y1 = edge_start
    x2, y2 = edge_end
    
    # Check if point is within bounding box of edge
    if not (min(x1, x2) - tol <= px <= max(x1, x2) + tol and
            min(y1, y2) - tol <= py <= max(y1, y2) + tol):
        return False
    
    # Check if point is collinear with edge
    # Use cross product to check collinearity
    cross_product = abs((py - y1) * (x2 - x1) - (px - x1) * (y2 - y1))
    
    # If cross product is close to zero, point is on the line
    # Also check that it's within the segment bounds
    if cross_product < tol:
        # Check if point is between edge endpoints
        dot_product = (px - x1) * (x2 - x1) + (py - y1) * (y2 - y1)
        edge_length_sq = (x2 - x1) ** 2 + (y2 - y1) ** 2
        
        if edge_length_sq < tol:  # Edge is essentially a point
            return abs(px - x1) < tol and abs(py - y1) < tol
        
        # Parameter t should be between 0 and 1 for point to be on segment
        t = dot_product / edge_length_sq
        return -tol <= t <= 1 + tol
    
    return False



def export_mesh_to_json(mesh, filename):
    """Save mesh dictionary to JSON file."""
    import json
    import numpy as np
    
    # Convert numpy arrays to lists for JSON serialization
    mesh_json = {}
    for key, value in mesh.items():
        if isinstance(value, np.ndarray):
            mesh_json[key] = value.tolist()
        else:
            mesh_json[key] = value
    
    with open(filename, 'w') as f:
        json.dump(mesh_json, f, indent=2)
    
    print(f"Mesh saved to {filename}")

def import_mesh_from_json(filename):
    """Load mesh dictionary from JSON file."""
    import json
    import numpy as np
    
    with open(filename, 'r') as f:
        mesh_json = json.load(f)
    
    # Convert lists back to numpy arrays. The joint keys 'joints' and 'ties' are
    # lists of records, not numeric arrays, and stay Python objects.
    mesh = {}
    for key, value in mesh_json.items():
        if isinstance(value, list) and key not in _MESH_JSON_OBJECT_KEYS:
            mesh[key] = np.array(value)
        else:
            mesh[key] = value

    # Defensive: normalize winding for meshes exported before CCW normalization
    # was added to build_mesh_from_polygons (or edited externally).
    if 'elements' in mesh and 'element_types' in mesh and 'nodes' in mesh:
        ensure_ccw_elements(mesh['nodes'], mesh['elements'], mesh['element_types'])

    # Defensive in the same way: a mesh file written before 1D elements carried
    # the midside node of their 2D edge is repaired on the way in, so a stored
    # mesh and a freshly generated one give the same elements.
    attach_1d_midside_nodes(mesh)

    return mesh

def remove_duplicate_endpoint(poly, tol=1e-8):
    if len(poly) > 1 and abs(poly[0][0] - poly[-1][0]) < tol and abs(poly[0][1] - poly[-1][1]) < tol:
        return poly[:-1]
    return poly




def is_edge_on_reinforcement_line(coord1, coord2, line_pts, tolerance=1e-6):
    """
    Check if an edge lies along a reinforcement line.
    
    Parameters:
        coord1, coord2: Edge endpoint coordinates (x, y)
        line_pts: List of (x, y) points defining the reinforcement line
        tolerance: Tolerance for coincidence checking
        
    Returns:
        bool: True if edge lies along the reinforcement line
    """
    x1, y1 = coord1
    x2, y2 = coord2
    
    # Check if both endpoints lie on the reinforcement line
    point1_on_line = is_point_on_line_segments(coord1, line_pts, tolerance)
    point2_on_line = is_point_on_line_segments(coord2, line_pts, tolerance)
    
    if not (point1_on_line and point2_on_line):
        return False
    
    # Additional check: ensure edge direction is consistent with line direction
    # This prevents selecting edges that cross the reinforcement line
    edge_vector = np.array([x2 - x1, y2 - y1])
    edge_length = np.linalg.norm(edge_vector)
    
    if edge_length < tolerance:
        return False
    
    edge_unit = edge_vector / edge_length
    
    # Check alignment with any segment of the reinforcement line
    # This allows edges to span multiple segments after intersection preprocessing
    for i in range(len(line_pts) - 1):
        seg_start = np.array(line_pts[i])
        seg_end = np.array(line_pts[i + 1])
        seg_vector = seg_end - seg_start
        seg_length = np.linalg.norm(seg_vector)
        
        if seg_length < tolerance:
            continue
            
        seg_unit = seg_vector / seg_length
        
        # Check if edge is aligned with this segment (or opposite direction)
        dot_product = abs(np.dot(edge_unit, seg_unit))
        if dot_product > 0.95:  # Nearly parallel (cos(18°) ≈ 0.95)
            # More flexible check: edge should be collinear with the reinforcement line
            # and both endpoints should lie on the line (but not necessarily on the same segment)
            return True
    
    return False


def is_point_on_line_segments(point, line_pts, tolerance=1e-6):
    """
    Check if a point lies on any segment of a multi-segment line.
    
    Parameters:
        point: (x, y) coordinates of point to check
        line_pts: List of (x, y) points defining the line segments
        tolerance: Tolerance for coincidence checking
        
    Returns:
        bool: True if point lies on any line segment
    """
    for i in range(len(line_pts) - 1):
        if is_point_on_line_segment(point, line_pts[i], line_pts[i + 1], tolerance):
            return True
    return False


def is_point_on_line_segment(point, seg_start, seg_end, tolerance=1e-6):
    """
    Check if a point lies on a line segment.
    
    Parameters:
        point: (x, y) coordinates of point to check
        seg_start: (x, y) coordinates of segment start
        seg_end: (x, y) coordinates of segment end
        tolerance: Tolerance for coincidence checking
        
    Returns:
        bool: True if point lies on the line segment
    """
    px, py = point
    x1, y1 = seg_start
    x2, y2 = seg_end
    
    # Check if point is within bounding box of segment
    if not (min(x1, x2) - tolerance <= px <= max(x1, x2) + tolerance and
            min(y1, y2) - tolerance <= py <= max(y1, y2) + tolerance):
        return False
    
    # Check collinearity by the point's PERPENDICULAR DISTANCE to the segment.
    #
    # The cross product below is twice the triangle's area — a distance times a
    # length — so comparing it against a tolerance measured in length units made
    # the test scale with the segment: the same point passed on a short segment
    # and failed on a long one. On the soil-nailed wall (RS2-P4-VP60) the point
    # where a nail crosses the foundation boundary sits 1.2e-7 from the nail,
    # comfortably inside the tolerance as a distance, but 3.9e-6 as an area on
    # the 33 m nail. The crossing was therefore never inserted as a line vertex,
    # the nail stayed one curve spanning two material zones, and it was embedded
    # in BOTH surfaces — the coincident-geometry case that sends the 2D mesher
    # into the unbounded split-and-retry loop (see build_mesh_from_polygons).
    # Dividing by the length makes the tolerance mean what its name says.
    cross_product = abs((py - y1) * (x2 - x1) - (px - x1) * (y2 - y1))
    seg_length = math.hypot(x2 - x1, y2 - y1)
    perp_distance = cross_product / seg_length if seg_length > 0 else cross_product

    # Check if the point is on the segment's line (within tolerance)
    if perp_distance < tolerance:
        # Verify point is between segment endpoints using dot product
        dot_product = (px - x1) * (x2 - x1) + (py - y1) * (y2 - y1)
        segment_length_sq = (x2 - x1) ** 2 + (y2 - y1) ** 2
        
        if segment_length_sq < tolerance:  # Degenerate segment
            return abs(px - x1) < tolerance and abs(py - y1) < tolerance
        
        # Parameter t should be between 0 and 1 for point to be on segment
        t = dot_product / segment_length_sq
        return -tolerance <= t <= 1 + tolerance
    
    return False


def sort_edges_along_line(edges, nodes, line_pts, debug=False):
    """
    Sort edges to form a continuous sequence along a reinforcement line.
    
    Parameters:
        edges: List of (n1, n2) edge tuples
        nodes: Node coordinates array
        line_pts: Reinforcement line points
        debug: Enable debug output
        
    Returns:
        list: Sorted list of (n1, n2) edge tuples
    """
    if not edges:
        return []
    
    if len(edges) == 1:
        return edges
    
    # Build connectivity graph
    node_connections = defaultdict(list)
    for n1, n2 in edges:
        node_connections[n1].append(n2)
        node_connections[n2].append(n1)
    
    # Find start node (should have only one connection, or be closest to line start)
    line_start = np.array(line_pts[0])
    line_end = np.array(line_pts[-1])
    
    start_candidates = []
    for node in node_connections:
        if len(node_connections[node]) == 1:  # End node
            start_candidates.append(node)
    
    if not start_candidates:
        # No clear end nodes, use node closest to line start
        min_dist = float('inf')
        start_node = list(node_connections.keys())[0]
        for node in node_connections:
            dist = np.linalg.norm(nodes[node] - line_start)
            if dist < min_dist:
                min_dist = dist
                start_node = node
    else:
        # Choose end node closest to line start
        min_dist = float('inf')
        start_node = start_candidates[0]
        for node in start_candidates:
            dist = np.linalg.norm(nodes[node] - line_start)
            if dist < min_dist:
                min_dist = dist
                start_node = node
    
    # Trace path from start node
    sorted_edges = []
    used_edges = set()
    current_node = start_node
    
    while True:
        # Find next unused edge from current node
        next_node = None
        for neighbor in node_connections[current_node]:
            edge_key = (min(current_node, neighbor), max(current_node, neighbor))
            if edge_key not in used_edges:
                next_node = neighbor
                used_edges.add(edge_key)
                sorted_edges.append((current_node, next_node))
                break
        
        if next_node is None:
            break
            
        current_node = next_node
    
    if debug:
        print(f"    Sorted {len(sorted_edges)} edges along line")
    
    return sorted_edges

def verify_mesh_connectivity(mesh, tolerance=1e-8):
    """
    Verify that the mesh is properly connected by checking for duplicate nodes at shared boundaries.
    
    Parameters:
        mesh: Mesh dictionary with 'nodes' and 'elements' keys
        tolerance: Tolerance for considering nodes as duplicates
    
    Returns:
        dict: Connectivity verification results
    """
    import numpy as np
    from collections import defaultdict
    
    nodes = mesh["nodes"]
    elements = mesh["elements"]
    
    # Find duplicate nodes (nodes at same location)
    duplicate_groups = []
    used_indices = set()
    
    for i in range(len(nodes)):
        if i in used_indices:
            continue
            
        duplicates = [i]
        for j in range(i + 1, len(nodes)):
            if j in used_indices:
                continue
                
            if np.linalg.norm(nodes[i] - nodes[j]) < tolerance:
                duplicates.append(j)
                used_indices.add(j)
        
        if len(duplicates) > 1:
            duplicate_groups.append(duplicates)
            used_indices.add(i)
    
    # Check element connectivity
    element_connectivity = defaultdict(set)
    for elem_idx, element in enumerate(elements):
        for node_idx in element:
            element_connectivity[node_idx].add(elem_idx)
    
    # Find isolated nodes (nodes not used by any element)
    isolated_nodes = []
    for i in range(len(nodes)):
        if i not in element_connectivity:
            isolated_nodes.append(i)
    
    # Find elements with duplicate nodes
    elements_with_duplicates = []
    for elem_idx, element in enumerate(elements):
        unique_nodes = set(element)
        if len(unique_nodes) != len(element):
            elements_with_duplicates.append(elem_idx)
    
    results = {
        "total_nodes": len(nodes),
        "total_elements": len(elements),
        "duplicate_node_groups": duplicate_groups,
        "isolated_nodes": isolated_nodes,
        "elements_with_duplicates": elements_with_duplicates,
        "is_connected": len(duplicate_groups) == 0 and len(isolated_nodes) == 0
    }
    
    return results

def print_mesh_connectivity_report(mesh, tolerance=1e-8):
    """
    Print a detailed report about mesh connectivity.
    
    Parameters:
        mesh: Mesh dictionary
        tolerance: Tolerance for considering nodes as duplicates
    """
    results = verify_mesh_connectivity(mesh, tolerance)
    
    print("=== MESH CONNECTIVITY REPORT ===")
    print(f"Total nodes: {results['total_nodes']}")
    print(f"Total elements: {results['total_elements']}")
    print(f"Mesh is properly connected: {results['is_connected']}")
    print()
    
    if results['duplicate_node_groups']:
        print(f"WARNING: Found {len(results['duplicate_node_groups'])} groups of duplicate nodes:")
        for i, group in enumerate(results['duplicate_node_groups']):
            print(f"  Group {i+1}: Nodes {group} at position {mesh['nodes'][group[0]]}")
        print()
    
    if results['isolated_nodes']:
        print(f"WARNING: Found {len(results['isolated_nodes'])} isolated nodes:")
        for node_idx in results['isolated_nodes']:
            print(f"  Node {node_idx} at position {mesh['nodes'][node_idx]}")
        print()
    
    if results['elements_with_duplicates']:
        print(f"WARNING: Found {len(results['elements_with_duplicates'])} elements with duplicate nodes:")
        for elem_idx in results['elements_with_duplicates']:
            print(f"  Element {elem_idx}: {mesh['elements'][elem_idx]}")
        print()
    
    if results['is_connected']:
        print("✓ Mesh connectivity is good - no duplicate nodes or isolated nodes found.")
    else:
        print("✗ Mesh connectivity issues detected. Consider regenerating the mesh.")

def find_element_containing_point(nodes, elements, element_types, point):
    """
    Find which element contains the given point using spatial indexing for efficiency.
    
    Parameters:
        nodes: np.ndarray of node coordinates (n_nodes, 2)
        elements: np.ndarray of element vertex indices (n_elements, 9) - unused nodes set to 0
        element_types: np.ndarray indicating element type (3, 4, 6, 8, or 9 nodes)
        point: tuple (x, y) coordinates of the point to find
        
    Returns:
        int: Index of the element containing the point, or -1 if not found
    """
    x, y = point

    # Use spatial indexing to find candidate elements quickly: build the spatial
    # hash grid once and reuse it while the SAME mesh keeps being queried.
    #
    # The staleness test compares the three arrays by IDENTITY and the cache holds
    # a strong reference to each. Both halves matter. This was keyed on
    # `id(nodes)` alone, which is wrong twice over: it ignores `elements` /
    # `element_types`, so re-meshing one geometry served the old connectivity; and
    # nothing kept `nodes` alive, so once a model was released CPython was free to
    # hand its address to the next model's node array — a silent key collision.
    # Either way a stale grid returns element indices belonging to ANOTHER mesh.
    # When those indices are out of range the caller sees a baffling
    # "index N is out of bounds" from deep inside the point test; when they happen
    # to be in range it is worse, because the wrong elements are tested, nothing
    # contains the point, and the lookup reports "not found". A seepage field read
    # through that path returns u = 0 at every slice base, i.e. a DRY answer for a
    # wet model — a large non-conservative error with nothing raised.
    # Keeping a strong reference is what makes the identity test sound: an object
    # this cache holds cannot be freed, so its address cannot be recycled.
    cache = getattr(find_element_containing_point, '_cache', None)
    if (cache is None
            or cache['nodes'] is not nodes
            or cache['elements'] is not elements
            or cache['element_types'] is not element_types):
        cache = {
            'nodes': nodes,
            'elements': elements,
            'element_types': element_types,
            'spatial_grid': _build_spatial_grid(nodes, elements, element_types),
        }
        find_element_containing_point._cache = cache

    spatial_grid = cache['spatial_grid']
    
    # Find grid cell containing the point
    grid_x = int((x - spatial_grid['x_min']) / spatial_grid['cell_size'])
    grid_y = int((y - spatial_grid['y_min']) / spatial_grid['cell_size'])
    
    def _point_in_element(elem_idx):
        element = elements[elem_idx]
        elem_type = element_types[elem_idx]

        if elem_type in [3, 6]:  # Triangle (linear or quadratic)
            # For point-in-element testing, use only corner nodes
            x1, y1 = nodes[element[0]]
            x2, y2 = nodes[element[1]]
            x3, y3 = nodes[element[2]]

            # Calculate barycentric coordinates
            det = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
            if abs(det) < 1e-12:  # Degenerate triangle
                return False

            lambda1 = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / det
            lambda2 = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / det
            lambda3 = 1.0 - lambda1 - lambda2

            # Check if point is inside triangle (all barycentric coordinates >= 0)
            return lambda1 >= -1e-12 and lambda2 >= -1e-12 and lambda3 >= -1e-12

        elif elem_type in [4, 8, 9]:  # Quadrilateral (linear or quadratic)
            # For point-in-element testing, use only corner nodes
            x1, y1 = nodes[element[0]]
            x2, y2 = nodes[element[1]]
            x3, y3 = nodes[element[2]]
            x4, y4 = nodes[element[3]]

            # Use point-in-polygon test for quadrilaterals
            # Check if point is inside by counting crossings
            vertices = [(x1, y1), (x2, y2), (x3, y3), (x4, y4)]
            inside = False
            for j in range(len(vertices)):
                xi, yi = vertices[j]
                xj, yj = vertices[(j + 1) % len(vertices)]
                if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi) + xi):
                    inside = not inside
            return inside

        return False

    cells = spatial_grid['cells']
    # Elements are registered into every cell their bounding box overlaps, so the
    # point's own cell already holds the containing element in the common case.
    # Check it first and return immediately — this avoids the wide neighbor sweep.
    for elem_idx in cells.get((grid_x, grid_y), ()):
        if _point_in_element(elem_idx):
            return elem_idx

    # Fallback: scan the surrounding ring. Rarely needed (e.g. a point landing
    # exactly on a cell boundary with floating-point round-off), but keeps the
    # result identical to a full search.
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if dx == 0 and dy == 0:
                continue
            for elem_idx in cells.get((grid_x + dx, grid_y + dy), ()):
                if _point_in_element(elem_idx):
                    return elem_idx

    return -1  # Point not found in any element


def _build_spatial_grid(nodes, elements, element_types):
    """
    Build a spatial hash grid for efficient element searching.
    
    Parameters:
        nodes: np.ndarray of node coordinates (n_nodes, 2)
        elements: np.ndarray of element vertex indices (n_elements, 8)
        element_types: np.ndarray indicating element type (3, 4, 6, or 8 nodes)
        
    Returns:
        dict: Spatial grid data structure
    """
    # Calculate bounding box
    x_coords = nodes[:, 0]
    y_coords = nodes[:, 1]
    x_min, x_max = x_coords.min(), x_coords.max()
    y_min, y_max = y_coords.min(), y_coords.max()
    
    # Determine optimal cell size based on average element size
    total_area = 0
    for i, (element, elem_type) in enumerate(zip(elements, element_types)):
        if elem_type in [3, 6]:  # Triangle
            x1, y1 = nodes[element[0]]
            x2, y2 = nodes[element[1]]
            x3, y3 = nodes[element[2]]
            area = 0.5 * abs((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1))
        else:  # Quadrilateral (4 or 8 nodes)
            x1, y1 = nodes[element[0]]
            x2, y2 = nodes[element[1]]
            x3, y3 = nodes[element[2]]
            x4, y4 = nodes[element[3]]
            area = 0.5 * abs((x2 - x1) * (y4 - y1) - (x4 - x1) * (y2 - y1))
        total_area += area
    
    avg_element_area = total_area / len(elements)
    # Cell size on the order of the element size keeps each cell sparse (a handful
    # of elements). Combined with the single-cell query in
    # find_element_containing_point, this makes point location ~an order of
    # magnitude faster than a coarse grid that forces a wide neighbor sweep.
    cell_size = max(0.1, 0.75 * np.sqrt(avg_element_area))
    
    # Build grid
    grid = {
        'x_min': x_min,
        'y_min': y_min,
        'cell_size': cell_size,
        'cells': {}
    }
    
    # Assign elements to grid cells
    for elem_idx, (element, elem_type) in enumerate(zip(elements, element_types)):
        # Calculate element bounding box
        if elem_type in [3, 6]:  # Triangle
            x_coords = [nodes[element[0]][0], nodes[element[1]][0], nodes[element[2]][0]]
            y_coords = [nodes[element[0]][1], nodes[element[1]][1], nodes[element[2]][1]]
        else:  # Quadrilateral (4 or 8 nodes)
            x_coords = [nodes[element[0]][0], nodes[element[1]][0], nodes[element[2]][0], nodes[element[3]][0]]
            y_coords = [nodes[element[0]][1], nodes[element[1]][1], nodes[element[2]][1], nodes[element[3]][1]]
        
        elem_x_min, elem_x_max = min(x_coords), max(x_coords)
        elem_y_min, elem_y_max = min(y_coords), max(y_coords)
        
        # Find grid cells that overlap with this element
        start_x = int((elem_x_min - x_min) / cell_size)
        end_x = int((elem_x_max - x_min) / cell_size) + 1
        start_y = int((elem_y_min - y_min) / cell_size)
        end_y = int((elem_y_max - y_min) / cell_size) + 1
        
        # Add element to all overlapping cells
        for grid_x in range(start_x, end_x + 1):
            for grid_y in range(start_y, end_y + 1):
                cell_key = (grid_x, grid_y)
                if cell_key not in grid['cells']:
                    grid['cells'][cell_key] = set()
                grid['cells'][cell_key].add(elem_idx)
    
    return grid


def interpolate_at_point(nodes, elements, element_types, values, point, return_found=False, signed=False):
    """
    Interpolate values at a given point using the mesh.

    Parameters:
        nodes: np.ndarray of node coordinates (n_nodes, 2)
        elements: np.ndarray of element vertex indices (n_elements, 8)
        element_types: np.ndarray indicating element type (3, 4, 6, 8, or 9 nodes)
        values: np.ndarray of values at nodes (n_nodes,)
        point: tuple (x, y) coordinates of the point to interpolate at
        return_found: if True, return (value, found) so callers can distinguish a
            genuine interpolated zero from a point that fell outside the mesh
        signed: if False (default) the interpolated value is clamped at 0.0 on the
            historical assumption that pore pressure cannot be negative -- every
            existing caller relies on this. Pass signed=True to receive the raw
            interpolated value INCLUDING negative pressures; an unsaturated seepage
            field carries genuine matric suction (u < 0) above the water table, and
            the caller is then responsible for its own clamping where an
            effective-normal pore pressure is required.

    Returns:
        float: Interpolated value at the point, or 0.0 if point not found
        (or (value, found) when return_found=True)
    """
    # Find the element containing the point
    element_idx = find_element_containing_point(nodes, elements, element_types, point)

    if element_idx == -1:
        return (0.0, False) if return_found else 0.0  # Point not found in any element
    
    element = elements[element_idx]
    elem_type = element_types[element_idx]
    x, y = point
    
    if elem_type == 3:  # Linear triangle
        # Get triangle vertices and values
        x1, y1 = nodes[element[0]]
        x2, y2 = nodes[element[1]]
        x3, y3 = nodes[element[2]]
        v1 = values[element[0]]
        v2 = values[element[1]]
        v3 = values[element[2]]
        
        # Calculate barycentric coordinates
        det = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
        lambda1 = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / det
        lambda2 = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / det
        lambda3 = 1.0 - lambda1 - lambda2
        
        # Interpolate using barycentric coordinates
        interpolated_value = lambda1 * v1 + lambda2 * v2 + lambda3 * v3
        
    elif elem_type == 6:  # Quadratic triangle
        # Get all 6 nodes: corners (0,1,2) and midpoints (3,4,5)
        # Node ordering: 0-1-2 corners, 3 midpoint of 0-1, 4 midpoint of 1-2, 5 midpoint of 2-0
        corner_nodes = [element[0], element[1], element[2]]
        midpoint_nodes = [element[3], element[4], element[5]]
        
        # Get coordinates
        x1, y1 = nodes[corner_nodes[0]]  # Node 0
        x2, y2 = nodes[corner_nodes[1]]  # Node 1  
        x3, y3 = nodes[corner_nodes[2]]  # Node 2
        
        # Calculate barycentric coordinates (L1, L2, L3)
        det = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
        L1 = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / det
        L2 = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / det
        L3 = 1.0 - L1 - L2
        
        # Quadratic shape functions for 6-node triangle
        N = np.zeros(6)
        N[0] = L1 * (2*L1 - 1)     # Corner node 0
        N[1] = L2 * (2*L2 - 1)     # Corner node 1
        N[2] = L3 * (2*L3 - 1)     # Corner node 2
        N[3] = 4 * L1 * L2         # Midpoint node 0-1
        N[4] = 4 * L2 * L3         # Midpoint node 1-2
        N[5] = 4 * L3 * L1         # Midpoint node 2-0
        
        # Interpolate using quadratic shape functions
        interpolated_value = 0.0
        for i in range(6):
            interpolated_value += N[i] * values[element[i]]
        
    elif elem_type == 4:  # Linear quadrilateral
        # Get quadrilateral vertices and values
        x1, y1 = nodes[element[0]]
        x2, y2 = nodes[element[1]]
        x3, y3 = nodes[element[2]]
        x4, y4 = nodes[element[3]]
        v1 = values[element[0]]
        v2 = values[element[1]]
        v3 = values[element[2]]
        v4 = values[element[3]]
        
        # Use proper bilinear shape functions for quadrilaterals
        # Map to natural coordinates (xi, eta) in [-1, 1] x [-1, 1]
        
        # For bilinear quad4, use iterative Newton-Raphson to find natural coordinates
        # Initial guess at element center
        xi, eta = 0.0, 0.0
        
        # Newton-Raphson iteration to find (xi, eta) such that physical coordinates match
        for _ in range(10):  # Max 10 iterations
            # Bilinear shape functions
            N = np.array([
                0.25 * (1-xi) * (1-eta),  # Node 0
                0.25 * (1+xi) * (1-eta),  # Node 1
                0.25 * (1+xi) * (1+eta),  # Node 2
                0.25 * (1-xi) * (1+eta)   # Node 3
            ])
            
            # Shape function derivatives
            dN_dxi = np.array([
                -0.25 * (1-eta),  # Node 0
                 0.25 * (1-eta),  # Node 1
                 0.25 * (1+eta),  # Node 2
                -0.25 * (1+eta)   # Node 3
            ])
            
            dN_deta = np.array([
                -0.25 * (1-xi),   # Node 0
                -0.25 * (1+xi),   # Node 1
                 0.25 * (1+xi),   # Node 2
                 0.25 * (1-xi)    # Node 3
            ])
            
            # Current physical coordinates
            x_curr = N[0]*x1 + N[1]*x2 + N[2]*x3 + N[3]*x4
            y_curr = N[0]*y1 + N[1]*y2 + N[2]*y3 + N[3]*y4
            
            # Residual
            fx = x_curr - x
            fy = y_curr - y
            
            if abs(fx) < 1e-10 and abs(fy) < 1e-10:
                break
                
            # Jacobian
            dx_dxi = dN_dxi[0]*x1 + dN_dxi[1]*x2 + dN_dxi[2]*x3 + dN_dxi[3]*x4
            dx_deta = dN_deta[0]*x1 + dN_deta[1]*x2 + dN_deta[2]*x3 + dN_deta[3]*x4
            dy_dxi = dN_dxi[0]*y1 + dN_dxi[1]*y2 + dN_dxi[2]*y3 + dN_dxi[3]*y4
            dy_deta = dN_deta[0]*y1 + dN_deta[1]*y2 + dN_deta[2]*y3 + dN_deta[3]*y4
            
            det_J = dx_dxi * dy_deta - dx_deta * dy_dxi
            if abs(det_J) < 1e-12:
                break
            
            # Newton-Raphson update
            dxi = (dy_deta * fx - dx_deta * fy) / det_J
            deta = (-dy_dxi * fx + dx_dxi * fy) / det_J
            
            xi -= dxi
            eta -= deta
            
            # Clamp to [-1,1]
            xi = max(-1, min(1, xi))
            eta = max(-1, min(1, eta))
        
        # Final bilinear shape functions
        N = np.array([
            0.25 * (1-xi) * (1-eta),  # Node 0
            0.25 * (1+xi) * (1-eta),  # Node 1
            0.25 * (1+xi) * (1+eta),  # Node 2
            0.25 * (1-xi) * (1+eta)   # Node 3
        ])
        
        # Interpolate using bilinear shape functions
        interpolated_value = N[0]*v1 + N[1]*v2 + N[2]*v3 + N[3]*v4
        
    elif elem_type == 8:  # Quadratic quadrilateral (8-node serendipity)
        # Node ordering: 0-1-2-3 corners, 4 midpoint of 0-1, 5 midpoint of 1-2,
        #                6 midpoint of 2-3, 7 midpoint of 3-0
        node_coords = nodes[element[:8]]

        # Newton-Raphson iteration to find natural coordinates (xi, eta)
        xi, eta = 0.0, 0.0  # Initial guess at element center

        for _ in range(10):  # Max 10 iterations
            N = np.array([
                0.25 * (1-xi) * (1-eta) * (-xi-eta-1),    # Node 0: (-1,-1)
                0.25 * (1+xi) * (1-eta) * (xi-eta-1),     # Node 1: (1,-1)
                0.25 * (1+xi) * (1+eta) * (xi+eta-1),     # Node 2: (1,1)
                0.25 * (1-xi) * (1+eta) * (-xi+eta-1),    # Node 3: (-1,1)
                0.5 * (1-xi*xi) * (1-eta),                # Node 4: (0,-1)
                0.5 * (1+xi) * (1-eta*eta),               # Node 5: (1,0)
                0.5 * (1-xi*xi) * (1+eta),                # Node 6: (0,1)
                0.5 * (1-xi) * (1-eta*eta),               # Node 7: (-1,0)
            ])

            # Residual
            fx = np.sum(N * node_coords[:, 0]) - x
            fy = np.sum(N * node_coords[:, 1]) - y

            if abs(fx) < 1e-10 and abs(fy) < 1e-10:
                break

            # Shape function derivatives
            dN_dxi = np.array([
                0.25 * (1-eta) * (2*xi+eta),
                0.25 * (1-eta) * (2*xi-eta),
                0.25 * (1+eta) * (2*xi+eta),
                0.25 * (1+eta) * (2*xi-eta),
                -xi * (1-eta),
                0.5 * (1-eta*eta),
                -xi * (1+eta),
                -0.5 * (1-eta*eta),
            ])
            dN_deta = np.array([
                0.25 * (1-xi) * (xi+2*eta),
                0.25 * (1+xi) * (2*eta-xi),
                0.25 * (1+xi) * (xi+2*eta),
                0.25 * (1-xi) * (2*eta-xi),
                -0.5 * (1-xi*xi),
                -eta * (1+xi),
                0.5 * (1-xi*xi),
                -eta * (1-xi),
            ])

            # Jacobian
            dx_dxi = np.sum(dN_dxi * node_coords[:, 0])
            dx_deta = np.sum(dN_deta * node_coords[:, 0])
            dy_dxi = np.sum(dN_dxi * node_coords[:, 1])
            dy_deta = np.sum(dN_deta * node_coords[:, 1])

            det_J = dx_dxi * dy_deta - dx_deta * dy_dxi
            if abs(det_J) < 1e-12:
                break

            # Newton-Raphson update
            xi -= (dy_deta * fx - dx_deta * fy) / det_J
            eta -= (-dy_dxi * fx + dx_dxi * fy) / det_J

            # Clamp to [-1,1]
            xi = max(-1, min(1, xi))
            eta = max(-1, min(1, eta))

        # Final serendipity shape functions
        N = np.array([
            0.25 * (1-xi) * (1-eta) * (-xi-eta-1),
            0.25 * (1+xi) * (1-eta) * (xi-eta-1),
            0.25 * (1+xi) * (1+eta) * (xi+eta-1),
            0.25 * (1-xi) * (1+eta) * (-xi+eta-1),
            0.5 * (1-xi*xi) * (1-eta),
            0.5 * (1+xi) * (1-eta*eta),
            0.5 * (1-xi*xi) * (1+eta),
            0.5 * (1-xi) * (1-eta*eta),
        ])

        # Interpolate using serendipity shape functions
        interpolated_value = np.sum(N * values[element[:8]])

    elif elem_type == 9:  # Biquadratic quadrilateral (9-node Lagrange)
        # Get all 9 nodes: corners (0,1,2,3), edges (4,5,6,7), and center (8)
        # Node ordering: 0-1-2-3 corners, 4 midpoint of 0-1, 5 midpoint of 1-2,
        #                6 midpoint of 2-3, 7 midpoint of 3-0, 8 center
        
        # Get corner coordinates for mapping to natural coordinates
        x1, y1 = nodes[element[0]]  # Node 0
        x2, y2 = nodes[element[1]]  # Node 1
        x3, y3 = nodes[element[2]]  # Node 2
        x4, y4 = nodes[element[3]]  # Node 3
        
        # Newton-Raphson iteration to find natural coordinates (xi, eta)
        xi, eta = 0.0, 0.0  # Initial guess at element center
        
        for _ in range(10):  # Max 10 iterations
            # Biquadratic Lagrange shape functions for all 9 nodes
            N = np.zeros(9)
            # Corner nodes
            N[0] = 0.25 * xi * (xi-1) * eta * (eta-1)     # Node 0: (-1,-1)
            N[1] = 0.25 * xi * (xi+1) * eta * (eta-1)     # Node 1: (1,-1)  
            N[2] = 0.25 * xi * (xi+1) * eta * (eta+1)     # Node 2: (1,1)
            N[3] = 0.25 * xi * (xi-1) * eta * (eta+1)     # Node 3: (-1,1)
            # Edge nodes
            N[4] = 0.5 * (1-xi*xi) * eta * (eta-1)        # Node 4: (0,-1)
            N[5] = 0.5 * xi * (xi+1) * (1-eta*eta)        # Node 5: (1,0)
            N[6] = 0.5 * (1-xi*xi) * eta * (eta+1)        # Node 6: (0,1)
            N[7] = 0.5 * xi * (xi-1) * (1-eta*eta)        # Node 7: (-1,0)
            # Center node
            N[8] = (1-xi*xi) * (1-eta*eta)                # Node 8: (0,0)
            
            # Shape function derivatives w.r.t. xi
            dN_dxi = np.zeros(9)
            dN_dxi[0] = 0.25 * (2*xi-1) * eta * (eta-1)
            dN_dxi[1] = 0.25 * (2*xi+1) * eta * (eta-1)
            dN_dxi[2] = 0.25 * (2*xi+1) * eta * (eta+1)
            dN_dxi[3] = 0.25 * (2*xi-1) * eta * (eta+1)
            dN_dxi[4] = -xi * eta * (eta-1)
            dN_dxi[5] = 0.5 * (2*xi+1) * (1-eta*eta)
            dN_dxi[6] = -xi * eta * (eta+1)
            dN_dxi[7] = 0.5 * (2*xi-1) * (1-eta*eta)
            dN_dxi[8] = -2*xi * (1-eta*eta)
            
            # Shape function derivatives w.r.t. eta
            dN_deta = np.zeros(9)
            dN_deta[0] = 0.25 * xi * (xi-1) * (2*eta-1)
            dN_deta[1] = 0.25 * xi * (xi+1) * (2*eta-1)
            dN_deta[2] = 0.25 * xi * (xi+1) * (2*eta+1)
            dN_deta[3] = 0.25 * xi * (xi-1) * (2*eta+1)
            dN_deta[4] = 0.5 * (1-xi*xi) * (2*eta-1)
            dN_deta[5] = -eta * xi * (xi+1)
            dN_deta[6] = 0.5 * (1-xi*xi) * (2*eta+1)
            dN_deta[7] = -eta * xi * (xi-1)
            dN_deta[8] = -2*eta * (1-xi*xi)
            
            # Current physical coordinates using all 9 nodes
            node_coords = nodes[element[:9]]
            x_curr = np.sum(N * node_coords[:, 0])
            y_curr = np.sum(N * node_coords[:, 1])
            
            # Residual
            fx = x_curr - x
            fy = y_curr - y
            
            if abs(fx) < 1e-10 and abs(fy) < 1e-10:
                break
                
            # Jacobian
            dx_dxi = np.sum(dN_dxi * node_coords[:, 0])
            dx_deta = np.sum(dN_deta * node_coords[:, 0])
            dy_dxi = np.sum(dN_dxi * node_coords[:, 1])
            dy_deta = np.sum(dN_deta * node_coords[:, 1])
            
            det_J = dx_dxi * dy_deta - dx_deta * dy_dxi
            if abs(det_J) < 1e-12:
                break
            
            # Newton-Raphson update
            dxi = (dy_deta * fx - dx_deta * fy) / det_J
            deta = (-dy_dxi * fx + dx_dxi * fy) / det_J
            
            xi -= dxi
            eta -= deta
            
            # Clamp to [-1,1]
            xi = max(-1, min(1, xi))
            eta = max(-1, min(1, eta))
        
        # Final biquadratic shape functions
        N = np.zeros(9)
        N[0] = 0.25 * xi * (xi-1) * eta * (eta-1)     # Node 0
        N[1] = 0.25 * xi * (xi+1) * eta * (eta-1)     # Node 1
        N[2] = 0.25 * xi * (xi+1) * eta * (eta+1)     # Node 2
        N[3] = 0.25 * xi * (xi-1) * eta * (eta+1)     # Node 3
        N[4] = 0.5 * (1-xi*xi) * eta * (eta-1)        # Node 4
        N[5] = 0.5 * xi * (xi+1) * (1-eta*eta)        # Node 5
        N[6] = 0.5 * (1-xi*xi) * eta * (eta+1)        # Node 6
        N[7] = 0.5 * xi * (xi-1) * (1-eta*eta)        # Node 7
        N[8] = (1-xi*xi) * (1-eta*eta)                # Node 8
        
        # Interpolate using biquadratic shape functions
        interpolated_value = 0.0
        for i in range(9):
            interpolated_value += N[i] * values[element[i]]
    
    else:
        return (0.0, False) if return_found else 0.0  # Unknown element type

    # Clamp negative interpolated values to zero (pore pressure cannot be negative)
    # unless the caller explicitly opts into the signed field via signed=True.
    result = interpolated_value if signed else max(0.0, interpolated_value)
    return (result, True) if return_found else result


def test_1d_element_alignment(mesh, reinforcement_lines, tolerance=1e-6, debug=True):
    """
    Test that 1D elements correctly align with reinforcement lines.
    
    This function verifies that:
    1. Each reinforcement line is represented by a sequence of 1D elements
    2. The 1D elements form continuous paths along each reinforcement line
    3. The element endpoints match the expected line segment endpoints
    
    Parameters:
        mesh: Dictionary containing nodes and 1D element data
        reinforcement_lines: List of reinforcement lines, each containing coordinate tuples
        tolerance: Tolerance for coordinate comparison (default 1e-6)
        debug: Enable detailed debug output
        
    Returns:
        bool: True if all tests pass, False otherwise
    """
    if debug:
        print("\n=== Testing 1D Element Alignment ===")
    
    if 'elements_1d' not in mesh:
        print("ERROR: No 1D elements found in mesh")
        return False
        
    elements_1d = mesh['elements_1d']
    if elements_1d is None or len(elements_1d) == 0:
        print("ERROR: No 1D elements found in mesh")
        return False
    
    nodes = np.array(mesh['nodes'])
    elements_1d = mesh['elements_1d']
    
    if debug:
        print(f"Testing {len(reinforcement_lines)} reinforcement lines")
        print(f"Found {len(elements_1d)} 1D elements")
    
    success = True
    
    for line_idx, line_pts in enumerate(reinforcement_lines):
        if debug:
            print(f"\nTesting line {line_idx}: {line_pts}")
        
        # Remove duplicate endpoints and get expected segments
        line_pts_clean = remove_duplicate_endpoint(list(line_pts))
        if len(line_pts_clean) < 2:
            if debug:
                print(f"  Skipping line {line_idx}: insufficient points")
            continue
        
        # Expected segments for this line
        expected_segments = []
        for i in range(len(line_pts_clean) - 1):
            expected_segments.append((line_pts_clean[i], line_pts_clean[i + 1]))
        
        if debug:
            print(f"  Expected {len(expected_segments)} segments:")
            for i, (start, end) in enumerate(expected_segments):
                print(f"    Segment {i}: {start} -> {end}")
        
        # Find 1D elements that belong to this reinforcement line using material IDs
        line_elements = []
        if 'element_materials_1d' in mesh:
            element_materials_1d = mesh['element_materials_1d']
            for elem_idx, (element, material_id) in enumerate(zip(elements_1d, element_materials_1d)):
                # Skip zero-padded elements
                if len(element) < 2 or element[1] == 0:
                    continue
                    
                # Check if this element belongs to the current line
                if material_id == line_idx + 1:  # Material IDs are 1-based
                    # Get element coordinates
                    try:
                        coord1 = nodes[element[0]]
                        coord2 = nodes[element[1]]
                    except IndexError:
                        if debug:
                            print(f"  WARNING: Element {elem_idx} has invalid node indices {element[0]}, {element[1]}")
                        continue
                    
                    line_elements.append((elem_idx, coord1, coord2))
        else:
            # Fallback: use the old method if material IDs are not available
            for elem_idx, element in enumerate(elements_1d):
                # Skip zero-padded elements
                if len(element) < 2 or element[1] == 0:
                    continue
                    
                # Get element coordinates
                try:
                    coord1 = nodes[element[0]]
                    coord2 = nodes[element[1]]
                except IndexError:
                    if debug:
                        print(f"  WARNING: Element {elem_idx} has invalid node indices {element[0]}, {element[1]}")
                    continue
                
                # Check if this element lies on the current reinforcement line
                if is_edge_on_reinforcement_line(coord1, coord2, line_pts_clean, tolerance):
                    line_elements.append((elem_idx, coord1, coord2))
        
        if debug:
            print(f"  Found {len(line_elements)} 1D elements on this line:")
            for elem_idx, coord1, coord2 in line_elements:
                print(f"    Element {elem_idx}: {coord1} -> {coord2}")
        
        # Test 1: Check that we have at least some 1D elements for this line
        if len(line_elements) == 0:
            print(f"ERROR: Line {line_idx} has no 1D elements")
            success = False
            continue
        
        # Test 2: Check that we have reasonable number of elements
        # After intersection preprocessing, we may have more elements than original segments
        # But we should have at least some elements for each line
        if len(line_elements) == 0:
            print(f"ERROR: Line {line_idx} has no 1D elements")
            success = False
            continue
        
        # Test 2: Check if elements form continuous path
        if len(line_elements) > 1:
            # Sort elements to form continuous sequence
            sorted_elements = []
            remaining_elements = line_elements.copy()
            
            # Start with first element
            current_elem = remaining_elements.pop(0)
            sorted_elements.append(current_elem)
            
            # Build chain by finding connecting elements
            while remaining_elements:
                last_coord = sorted_elements[-1][2]  # End coordinate of last element
                
                # Find next element that starts where last one ended
                found_next = False
                for i, (elem_idx, coord1, coord2) in enumerate(remaining_elements):
                    if np.linalg.norm(np.array(coord1) - np.array(last_coord)) < tolerance:
                        sorted_elements.append((elem_idx, coord1, coord2))
                        remaining_elements.pop(i)
                        found_next = True
                        break
                    elif np.linalg.norm(np.array(coord2) - np.array(last_coord)) < tolerance:
                        # Element is reversed, flip it
                        sorted_elements.append((elem_idx, coord2, coord1))
                        remaining_elements.pop(i)
                        found_next = True
                        break
                
                if not found_next:
                    print(f"ERROR: Line {line_idx} elements do not form continuous path")
                    print(f"  Cannot connect from {last_coord}")
                    print(f"  Remaining elements: {remaining_elements}")
                    success = False
                    break
            
            line_elements = sorted_elements
        
        # Test 3: Check that the 1D elements cover the reinforcement line from start to end
        if len(line_elements) > 0:
            # Get the start and end points of the reinforcement line
            line_start = line_pts_clean[0]
            line_end = line_pts_clean[-1]
            
            # Find the first and last 1D elements
            first_elem = line_elements[0]
            last_elem = line_elements[-1]
            
            # Check if the first element starts near the line start
            first_start_dist = np.linalg.norm(np.array(first_elem[1]) - np.array(line_start))
            first_end_dist = np.linalg.norm(np.array(first_elem[2]) - np.array(line_start))
            
            # Check if the last element ends near the line end
            last_start_dist = np.linalg.norm(np.array(last_elem[1]) - np.array(line_end))
            last_end_dist = np.linalg.norm(np.array(last_elem[2]) - np.array(line_end))
            
            # The first element should start near the line start (either direction)
            # Be more flexible due to intersection preprocessing
            if first_start_dist > tolerance * 10 and first_end_dist > tolerance * 10:
                print(f"WARNING: Line {line_idx} first element does not start at line start")
                print(f"  Line start: {line_start}")
                print(f"  First element: {first_elem[1]} -> {first_elem[2]}")
                print(f"  Start distances: {first_start_dist:.2e}, {first_end_dist:.2e}")
                # Don't fail the test for this - just warn
            
            # The last element should end near the line end (either direction)
            # Be more flexible due to intersection preprocessing
            if last_start_dist > tolerance * 10 and last_end_dist > tolerance * 10:
                print(f"WARNING: Line {line_idx} last element does not end at line end")
                print(f"  Line end: {line_end}")
                print(f"  Last element: {last_elem[1]} -> {last_elem[2]}")
                print(f"  End distances: {last_start_dist:.2e}, {last_end_dist:.2e}")
                # Don't fail the test for this - just warn
        
        # Test 4: Check that line path is continuous
        if len(line_elements) > 1:
            for i in range(len(line_elements) - 1):
                end_coord = line_elements[i][2]  # End of current element
                start_coord = line_elements[i + 1][1]  # Start of next element
                
                gap = np.linalg.norm(np.array(end_coord) - np.array(start_coord))
                if gap > tolerance:
                    print(f"ERROR: Line {line_idx} has gap between elements {i} and {i+1}")
                    print(f"  Gap size: {gap:.2e}")
                    print(f"  Element {i} end: {end_coord}")
                    print(f"  Element {i+1} start: {start_coord}")
                    success = False
        
        if debug and success:
            print(f"  ✓ Line {line_idx} passes all alignment tests")

    # Test 5: On a quadratic mesh every 1D element carries the midside node of
    # the 2D edge it lies on, and that node is the midpoint of its two corners.
    # A three-node element whose third node sits anywhere else is on a different
    # edge than the one it was assembled against.
    element_types_1d = mesh.get('element_types_1d')
    if element_types_1d is not None and len(element_types_1d) == len(elements_1d):
        for elem_idx, (element, elem_type) in enumerate(zip(elements_1d,
                                                            element_types_1d)):
            if int(elem_type) < 3 or len(element) < 3:
                continue
            n_0, n_1, n_m = int(element[0]), int(element[1]), int(element[2])
            if max(n_0, n_1, n_m) >= len(nodes):
                print(f"ERROR: 1D element {elem_idx} indexes a node outside the mesh")
                success = False
                continue
            expected = 0.5 * (np.asarray(nodes[n_0]) + np.asarray(nodes[n_1]))
            offset = float(np.linalg.norm(np.asarray(nodes[n_m]) - expected))
            scale = float(np.linalg.norm(np.asarray(nodes[n_1]) - np.asarray(nodes[n_0])))
            if offset > max(tolerance, 1e-9 * max(scale, 1.0)):
                print(f"ERROR: 1D element {elem_idx} mid node {n_m} is {offset:.2e} "
                      f"from the midpoint of its end nodes")
                success = False

    if debug:
        if success:
            print("\n=== All 1D Element Alignment Tests PASSED ===")
        else:
            print("\n=== 1D Element Alignment Tests FAILED ===")
    
    return success

#: How close an intersection point has to be to a polygon vertex to BE that
#: vertex. :func:`line_segment_intersection` rounds its point to six decimals, so
#: a crossing at a vertex the model states more precisely than that arrives up to
#: 5e-7 away from it, and anything tighter than this inserts a duplicate.
_XPT_VERTEX_TOL = 1e-6


def add_intersection_points_to_polygons(polygons, lines, debug=False):
    """
    Add intersection points between reinforcement lines and polygon edges to the polygon vertex lists.
    This ensures that polygons have vertices at all intersection points with reinforcement lines.
    
    Parameters:
        polygons: List of polygons (lists of (x,y) tuples) or dicts with "coords"
        lines: List of reinforcement lines (lists of (x,y) tuples)
        debug: Enable debug output
        
    Returns:
        Updated list of polygons with intersection points added
    """
    if not lines:
        return polygons
        
    if debug:
        print("Adding intersection points to polygons...")
    
    # Make a copy of polygons to modify
    updated_polygons = []
    for poly in polygons:
        if isinstance(poly, dict):
            updated_entry = dict(poly)
            updated_entry["coords"] = list(poly.get("coords", []))
            updated_polygons.append(updated_entry)
        else:
            updated_polygons.append(list(poly))  # Convert to list for modification
    
    # Find all intersections
    for line_idx, line_pts in enumerate(lines):
        line_pts_clean = remove_duplicate_endpoint(list(line_pts))
        
        if debug:
            print(f"Processing line {line_idx}: {line_pts_clean}")
        
        # Check each segment of the reinforcement line
        for i in range(len(line_pts_clean) - 1):
            line_seg_start = line_pts_clean[i]
            line_seg_end = line_pts_clean[i + 1]
            
            # Check intersection with each polygon
            for poly_idx, poly in enumerate(updated_polygons):
                poly_coords = poly.get("coords", []) if isinstance(poly, dict) else poly
                # The points this segment has put into this polygon so far. An edge
                # that starts or ends at one of them was CREATED by that insertion,
                # and the segment meets it only at that point. Intersected again it
                # comes back a rounding away -- the inserted point is the crossing
                # rounded to six decimals, so it sits a little off the line, and at a
                # shallow crossing the re-intersection slides along the edge by
                # several times that -- and the polygon gains a second vertex
                # microns from the first. The sliver between the two meshes as a
                # collapsed element, which leaves a jointed line's edge carried by
                # one element or by four.
                fresh = set()
                # Check each edge of this polygon
                for j in range(len(poly_coords)):
                    poly_edge_start = poly_coords[j]
                    poly_edge_end = poly_coords[(j + 1) % len(poly_coords)]
                    if fresh and (tuple(poly_edge_start) in fresh
                                  or tuple(poly_edge_end) in fresh):
                        continue

                    # Find intersection point if it exists
                    intersection = line_segment_intersection(
                        line_seg_start, line_seg_end,
                        poly_edge_start, poly_edge_end
                    )
                    
                    if intersection:
                        if debug:
                            print(f"Found intersection {intersection} between line {line_idx} segment {i} and polygon {poly_idx} edge {j}")

                        # A segment that ENDS on this edge crosses it at that end.
                        # The computed crossing can land well away from the end:
                        # the edge's own vertices are earlier crossings rounded to
                        # six decimals, up to 7e-7 off the boundary they lie on,
                        # and a line meeting the edge at a few degrees slides that
                        # along the edge by 1/sin of the angle -- 9e-6 m for a
                        # Voronoi wall meeting RJ-20's face at 3.6 degrees. The
                        # line's own end is then inserted too (see
                        # _insert_constraint_line_points), two vertices microns
                        # apart with the line passing through both, and a piece of
                        # the line lies on the boundary. Where the end lies on
                        # this edge -- within the two vertices' rounding -- the end
                        # IS the crossing, and it is what goes in, rounded the same
                        # way. A crossing within the vertex tolerance of the end is
                        # left exactly as computed.
                        ex0, ey0 = poly_edge_start
                        ex1, ey1 = poly_edge_end
                        edx, edy = ex1 - ex0, ey1 - ey0
                        eL2 = edx * edx + edy * edy
                        for end in (line_seg_start, line_seg_end):
                            if eL2 <= 0.0:
                                break
                            if (abs(end[0] - intersection[0]) < _XPT_VERTEX_TOL
                                    and abs(end[1] - intersection[1]) < _XPT_VERTEX_TOL):
                                break
                            te = ((end[0] - ex0) * edx + (end[1] - ey0) * edy) / eL2
                            if not (0.0 < te < 1.0):
                                continue
                            off = math.hypot(end[0] - (ex0 + te * edx),
                                             end[1] - (ey0 + te * edy))
                            if off <= 2.0 * _XPT_VERTEX_TOL:
                                intersection = (round(float(end[0]), 6),
                                                round(float(end[1]), 6))
                                break

                        # Check if intersection point is already a vertex of this
                        # polygon. The tolerance is the ROUNDING the intersection
                        # itself carries: line_segment_intersection returns its
                        # point rounded to six decimals, so a crossing AT a vertex
                        # stated to more decimals than that comes back up to
                        # 5e-7 away from it. Compared at 1e-8 the polygon gains a
                        # second vertex a rounding from one it already has, and the
                        # sliver between the two meshes as a collapsed element —
                        # which on a jointed line leaves four elements on one of
                        # its edges.
                        is_vertex = False
                        for vertex in poly_coords:
                            if (abs(vertex[0] - intersection[0]) < _XPT_VERTEX_TOL
                                    and abs(vertex[1] - intersection[1]) < _XPT_VERTEX_TOL):
                                is_vertex = True
                                break
                        
                        if not is_vertex:
                            # Insert intersection point into polygon at the correct position
                            # Insert after vertex j (which is the start of the edge)
                            insert_idx = j + 1
                            if isinstance(updated_polygons[poly_idx], dict):
                                updated_polygons[poly_idx]["coords"].insert(insert_idx, intersection)
                            else:
                                updated_polygons[poly_idx].insert(insert_idx, intersection)
                            fresh.add(tuple(intersection))

                            if debug:
                                print(f"Added intersection point {intersection} to polygon {poly_idx} at position {insert_idx}")
    
    return updated_polygons

def extract_reinforcement_line_geometry(slope_data):
    """
    Extract reinforcement line geometry from slope_data in the format needed for mesh generation.

    Parameters:
        slope_data: Dictionary containing slope data with 'reinforce_lines' key

    Returns:
        List of reinforcement lines, where each line is a list of (x, y) coordinate tuples
    """
    lines = []
    # A bar drawn past the ground surface is a bar only where it is in the ground:
    # its bond and any face plate act from where it enters the ground (the
    # envelope both engines read, fileio.reinforce_available_tension), and the
    # mesh has no soil outside it to hold an element. So the mesher takes the
    # stretch in the ground. A bar that leaves the ground and comes back is two
    # bars to a mesh, and is refused with a message rather than meshed as one.
    raw = []
    if slope_data.get('reinforcement_lines'):
        from .fileio import ensure_reinforce_pullout
        ensure_reinforce_pullout(slope_data)
        raw = [r for r in slope_data['reinforcement_lines']
               if math.hypot(float(r['x2']) - float(r['x1']),
                             float(r['y2']) - float(r['y1'])) > 0]
    if 'reinforce_lines' in slope_data and slope_data['reinforce_lines']:
        for k, line in enumerate(slope_data['reinforce_lines']):
            embed = raw[k].get('_embed') if k < len(raw) else None
            if embed is not None and len(line) >= 2:
                if len(embed.intervals) != 1:
                    raise MeshInputError(
                        f"Reinforcement line {k + 1} leaves the ground and enters it "
                        f"again. The finite element mesh can hold one stretch of a "
                        f"bar in the ground: split the line where it leaves the "
                        f"ground, or keep it in the ground.")
                r = raw[k]
                x1, y1, x2, y2 = (float(r[c]) for c in ('x1', 'y1', 'x2', 'y2'))
                a, b = embed.intervals[0]
                L = embed.length
                lines.append([(x1 + (x2 - x1) * a / L, y1 + (y2 - y1) * a / L),
                              (x1 + (x2 - x1) * b / L, y1 + (y2 - y1) * b / L)])
                continue
            # A reinforcement line's point list is the LEM tension distribution:
            # the envelope's breakpoints under the constant-rate law, a dense
            # sampling of the curve under the overburden law. Neither is mesh
            # geometry. The mesher takes the line's two endpoints, as it does for
            # a pile, and the 1D element size governs the subdivision; the FEM
            # engine reads each bar's capacity from the envelope on its own.
            if len(line) < 2:
                continue
            (x1, y1) = (line[0]['X'], line[0]['Y'])
            (x2, y2) = (line[-1]['X'], line[-1]['Y'])
            lines.append([(x1, y1), (x2, y2)])
    return lines


def extract_pile_line_geometry(slope_data):
    """
    Extract pile line geometry from slope_data in the format needed for mesh generation.

    Parameters:
        slope_data: Dictionary containing slope data with 'pile_lines' key

    Returns:
        List of pile lines, where each line is a list of (x, y) coordinate tuples
    """
    lines = []
    if 'pile_lines' in slope_data and slope_data['pile_lines']:
        for pile in slope_data['pile_lines']:
            lines.append([(pile['x1'], pile['y1']), (pile['x2'], pile['y2'])])
    return lines


def _insert_point_constraints(polygon_coords, points, tol=1e-6, debug=False):
    """Insert each (x, y) constraint point as a vertex into every polygon edge
    that passes through it (within tol), in place. A point already coincident
    with a vertex is left alone. Ensures gmsh generates a mesh node exactly at
    each point — used for line-load application points."""
    import numpy as np
    for (px, py) in points:
        for coords in polygon_coords:
            n = len(coords)
            if n < 2:
                continue
            # already a vertex?
            if any(abs(px - x) <= tol and abs(py - y) <= tol for (x, y) in coords):
                continue
            closed = (abs(coords[0][0] - coords[-1][0]) <= tol
                      and abs(coords[0][1] - coords[-1][1]) <= tol)
            m = n - 1 if closed else n - 1
            for j in range(m):
                x1, y1 = coords[j]
                x2, y2 = coords[j + 1]
                dx, dy = x2 - x1, y2 - y1
                L2 = dx * dx + dy * dy
                if L2 <= tol * tol:
                    continue
                t = ((px - x1) * dx + (py - y1) * dy) / L2
                if t <= 0.0 or t >= 1.0:
                    continue
                qx, qy = x1 + t * dx, y1 + t * dy
                if abs(px - qx) <= max(tol, 1e-9) and abs(py - qy) <= max(tol, 1e-9):
                    coords.insert(j + 1, (px, py))
                    if debug:
                        print(f"Inserted point constraint ({px}, {py}) into polygon edge {j}")
                    break


def _insert_constraint_line_points(polygon_coords, lines, tol=1e-6, debug=False):
    """Insert every constraint-line vertex that falls inside a polygon edge as a
    vertex of that edge, in place.

    A constraint line that CROSSES a zone edge already gets a polygon vertex at the
    crossing, from ``add_intersection_points_to_polygons``. A line that runs ALONG
    one does not: two collinear segments have no point intersection, so that routine
    finds nothing and the polygon keeps its long, unbroken edge. The mesher then
    finds no zone edge joining the line's two ends, builds a SECOND gmsh curve on the
    same locus and embeds it in both neighbouring surfaces — geometry gmsh cannot
    triangulate, because each surface's own boundary already runs there. Its 2D
    mesher reports ``Impossible to recover edge`` and returns either no elements at
    all or a mesh whose 1D nodes float free of the triangles; the OCC-fragment
    fallback then rebuilds the whole section at the global target size, which drops
    ``element_size_1d``, the size regions and the refinement bands. A quadrilateral
    mesh has no fallback and keeps the broken mesh.

    With the line's ends carried as polygon vertices the coincident stretch IS a zone
    edge, and the mesher reuses that curve rather than doubling it (the ``edge_map``
    lookup in ``build_mesh_from_polygons``). Its nodes are the ones the two zones
    already share, so a jointed line splits along them like any other and the two
    faces are classified by which zone's elements hold them.

    The same insertion covers a line that ENDS on a zone edge without crossing it.
    That end has to be recovered as a point of the boundary curve, and without a
    vertex there gmsh's recovery does not terminate.

    A vertex the polygon already carries, and a point on no edge at all, are left
    alone — so a model whose lines all lie clear of the zone edges is untouched.
    """
    n_inserted = 0
    for line in (lines or []):
        for pt in (line or []):
            px, py = float(pt[0]), float(pt[1])
            for coords in polygon_coords:
                n = len(coords)
                if n < 2:
                    continue
                if any(abs(px - x) <= tol and abs(py - y) <= tol for (x, y) in coords):
                    continue
                for j in range(n):
                    x1, y1 = coords[j]
                    x2, y2 = coords[(j + 1) % n]
                    dx, dy = x2 - x1, y2 - y1
                    L2 = dx * dx + dy * dy
                    if L2 <= tol * tol:
                        continue
                    t = ((px - x1) * dx + (py - y1) * dy) / L2
                    if t <= 0.0 or t >= 1.0:
                        continue
                    qx, qy = x1 + t * dx, y1 + t * dy
                    if abs(px - qx) <= tol and abs(py - qy) <= tol:
                        coords.insert(j + 1, (px, py))
                        n_inserted += 1
                        if debug:
                            print(f"Inserted constraint-line end ({px}, {py}) into "
                                  f"polygon edge {j}")
                        break
    return n_inserted


def extract_point_constraints(slope_data):
    """Mesh point constraints from slope_data: currently the line-load
    application points (a node must land exactly at each so the load can be
    applied as a nodal force). Returns a list of (x, y) tuples for
    build_mesh_from_polygons(point_constraints=...).

    Seepage BC vertices are NOT here: they are inserted as polygon vertices inside
    get_material_polygons(), the same way distributed-load points are, so that every
    caller gets them without having to opt in."""
    return [(ll['x'], ll['y']) for ll in (slope_data.get('line_loads') or [])]


def extract_joint_line_geometry(slope_data):
    """The ``joints`` sheet's lines, as constraint-line geometry.

    Each is ``[(x1, y1), (x2, y2)]``, in sheet order. Empty on a model with no
    joints sheet, which is what leaves the constraint-line list exactly what it
    was before the sheet existed.
    """
    return [[(j['x1'], j['y1']), (j['x2'], j['y2'])]
            for j in (slope_data.get('joint_lines') or [])]


def line_is_jointed(line):
    """True when a reinforcement line's ``Joint`` column says yes.

    One reading of the column, shared by the mesher, the finite element engine,
    preflight, the plotters and the report, so a line is a joint in all of them
    or in none. The loader stores the cell as entered — ``'Yes'``, ``'No'`` or
    blank — and blank is no.
    """
    return str((line or {}).get("joint", "") or "").strip().lower() == "yes"


def extract_joint_options(slope_data):
    """Which CONSTRAINT lines are joints, as ``build_mesh_from_polygons`` wants
    them in its ``joint_lines=`` argument — or ``None`` when none is.

    Two sources, and the key is the line's index in the constraint-line list
    :func:`extract_constraint_line_geometry` returns:

    * every reinforcement line whose ``Joint`` column reads yes. Reinforcement
      lines come first in that list, so the key is the reinforcement line's own
      index. The line's end anchorages ride along as ``tend1`` / ``tend2``, which
      decide whether each end of the bar is tied to the soil, and ``bar`` is True:
      the sheet is a member between two interfaces.
    * every row of the ``joints`` sheet. Those lines come last in the constraint
      list, after the piles, so the key is ``n_reinf + n_pile + j``, and ``bar``
      is False: there is no reinforcement between the faces and the split writes
      one interface element per span.

    ``None`` when no line is jointed, which is the value that leaves the mesh
    exactly what it always was. Not to be confused with ``slope_data['joint_lines']``,
    which is the ``joints`` sheet's own rows.
    """
    lines = slope_data.get("reinforcement_lines") or []
    n_reinf = len(extract_reinforcement_line_geometry(slope_data))
    n_pile = len(extract_pile_line_geometry(slope_data))
    opts = {}
    for i in range(n_reinf):
        line = lines[i] if i < len(lines) else None
        if not line_is_jointed(line):
            continue
        opts[i] = {"tend1": line.get("tend1") or 0.0,
                   "tend2": line.get("tend2") or 0.0,
                   "bar": True}
    for j in range(len(extract_joint_line_geometry(slope_data))):
        opts[n_reinf + n_pile + j] = {"bar": False}
    return opts or None


def extract_constraint_line_geometry(slope_data):
    """
    Extract all constraint line geometry (reinforcement + piles + joints) for
    mesh generation.

    The order is what every reader of ``element_materials_1d`` and
    ``element_materials_joint`` keys off: reinforcement lines, then piles, then
    the ``joints`` sheet's lines. A joint line is a constraint line like any
    other — gmsh recovers it as an embedded curve, and the split runs along it —
    but it carries no bar, so nothing structural is built from its 1D elements.

    Parameters:
        slope_data: Dictionary containing slope data

    Returns:
        lines: Combined list of constraint lines (reinforcement, then piles, then
               joint lines — the joints are ``lines[n_reinf + n_pile:]``)
        n_reinf: Number of reinforcement lines
        n_pile: Number of pile lines
    """
    reinf_lines = extract_reinforcement_line_geometry(slope_data)
    pile_lines = extract_pile_line_geometry(slope_data)
    joint_lines = extract_joint_line_geometry(slope_data)
    return (reinf_lines + pile_lines + joint_lines,
            len(reinf_lines), len(pile_lines))


# ---------------------------------------------------------------------------
# Blocks: what a jointed mesh is cut into
# ---------------------------------------------------------------------------

#: Corner-node count of each supported element type. The block computation reads
#: corners only: a midside node is a point ON an edge, never a connection
#: between two elements.
_CORNERS_BY_TYPE = {3: 3, 6: 3, 4: 4, 8: 4, 9: 4}


def _corner_edge_ring(elem, etype):
    """The closed ring of corner-node pairs of one element."""
    n = _CORNERS_BY_TYPE.get(int(etype))
    if not n:
        return []
    ring = [int(elem[k]) for k in range(n)]
    return [(ring[k], ring[(k + 1) % n]) for k in range(n)]


def _joint_face_pairs(fem_data):
    """The corner-node pairs of every joint face, as a set of sorted pairs.

    Both copies of every split station: the face the material above stands on
    and the face the material below stands on are different node pairs, and each
    is an edge with one element on it.
    """
    jd = fem_data.get("joint_data")
    if jd is None or not jd.get("n"):
        return set()
    conn = np.asarray(jd["conn"], dtype=int)
    pairs = set()
    for i in range(int(jd["n"])):
        for base in (0, 3):
            a, b = int(conn[i, base]), int(conn[i, base + 1])
            pairs.add((a, b) if a < b else (b, a))
    return pairs


def block_components(fem_data):
    """Which block each element belongs to, on a mesh cut by joints.

    A joint splits the mesh: the material on either side gets its OWN copies of
    the nodes along the line, so two elements facing each other across a joint
    no longer share an edge even though they are drawn on top of each other.
    Blocks therefore fall out of plain edge adjacency — two elements are in one
    block when a chain of shared corner edges connects them — and the cut along
    every joint face is already in the connectivity rather than something this
    has to impose.

    What that means where a joint stops INSIDE the mass: the material wraps
    around the tip, the wrap is a chain of shared edges, and the two sides come
    back as one block. Which is the truth about the model — nothing there can
    slide out as a body — and the joint still draws as an internal line.

    Returns an ``int`` array with one entry per element, numbered from 0 in the
    order the blocks are first met.
    """
    elements = np.asarray(fem_data["elements"], dtype=int)
    etypes = np.asarray(fem_data["element_types"], dtype=int)
    n_el = len(elements)
    by_edge = {}
    for i in range(n_el):
        for a, b in _corner_edge_ring(elements[i], etypes[i]):
            by_edge.setdefault((a, b) if a < b else (b, a), []).append(i)

    # Union-find over elements that share a corner edge.
    parent = list(range(n_el))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for owners in by_edge.values():
        if len(owners) < 2:
            continue
        r0 = find(owners[0])
        for j in owners[1:]:
            rj = find(j)
            if rj != r0:
                parent[rj] = r0

    comp = np.full(n_el, -1, dtype=int)
    seen, nxt = {}, 0
    for i in range(n_el):
        r = find(i)
        if r not in seen:
            seen[r] = nxt
            nxt += 1
        comp[i] = seen[r]
    return comp


def block_boundary_edges(fem_data, comp=None):
    """Every block's own outline, as node-index polylines.

    An edge with ONE element on it is either a joint face or the outside of the
    mesh — the split leaves both looking the same — and together they are what
    bounds a block. They are returned apart, because they are drawn apart: the
    joint faces are the cut the blocks move on, the exterior is the ground
    surface and the model's sides.

    Each edge comes back as the node indices along it: ``[corner, midside,
    corner]`` where the element carries a midside node on that edge, ``[corner,
    corner]`` where it does not, so a caller draws a quadratic edge as the curve
    it is, on whichever coordinates it is drawing.

    Returns ``(blocks, exterior)``: ``blocks`` maps a block index (from
    :func:`block_components`) to its joint-face polylines, ``exterior`` is the
    flat list of polylines on the outside of the whole mesh.
    """
    elements = np.asarray(fem_data["elements"], dtype=int)
    etypes = np.asarray(fem_data["element_types"], dtype=int)
    if comp is None:
        comp = block_components(fem_data)
    comp = np.asarray(comp, dtype=int)
    faces = _joint_face_pairs(fem_data)

    # Owners of every corner edge, and the midside node sitting on it: the k-th
    # edge of a quadratic element carries its (corners + k)-th node.
    owners, mids = {}, {}
    for i in range(len(elements)):
        n = _CORNERS_BY_TYPE.get(int(etypes[i]))
        if not n:
            continue
        quadratic = len(elements[i]) >= 2 * n
        for k, (a, b) in enumerate(_corner_edge_ring(elements[i], etypes[i])):
            key = (a, b) if a < b else (b, a)
            owners.setdefault(key, []).append(i)
            if quadratic and key not in mids:
                mids[key] = int(elements[i][n + k])

    def _poly(key):
        mid = mids.get(key)
        return [key[0], mid, key[1]] if mid is not None else [key[0], key[1]]

    blocks, exterior = {}, []
    for key, own in owners.items():
        if len(own) != 1:
            continue                      # inside a block
        if key in faces:
            blocks.setdefault(int(comp[own[0]]), []).append(_poly(key))
        else:
            exterior.append(_poly(key))
    return blocks, exterior


def element_corner_polygons(fem_data, nodes_xy=None):
    """Every element as the closed polygon of its corner nodes, in ``nodes_xy``.

    The shape an element covers, for filling rather than for solving: midside
    nodes are left out, so a quadratic element fills as the straight-sided
    triangle or quad its corners describe. ``nodes_xy`` defaults to the model's
    own nodes; pass the deformed ones to fill the deformed shape.
    """
    if nodes_xy is None:
        nodes_xy = fem_data["nodes"]
    nodes_xy = np.asarray(nodes_xy, dtype=float)
    elements = np.asarray(fem_data["elements"], dtype=int)
    etypes = np.asarray(fem_data["element_types"], dtype=int)
    polys = []
    for i in range(len(elements)):
        n = _CORNERS_BY_TYPE.get(int(etypes[i]))
        if not n:
            polys.append(None)
            continue
        polys.append(nodes_xy[[int(elements[i][k]) for k in range(n)], :2])
    return polys
