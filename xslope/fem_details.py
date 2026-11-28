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

"""Per-line detail profiles for the FEM's 1D elements.

The FEM stores reinforcement and pile results one row per 1D element, indexed by
mesh element id. That is the right storage order for the solver and for the
force-colored overlays on the result plots, but it is not the order an engineer
reads a structural member in: along the member, from one end to the other.

This module turns the per-element arrays into **per-line profiles** — position
along the member plus every series measured at that position — and is the single
source those profiles come from. The Studio detail dialog plots them, the
dialog's CSV export writes them, and the checks assert against them, so all
three necessarily agree.

Two properties matter and are deliberate:

*Capacity is never re-derived here.* The reinforcement capacity envelope is
evaluated by calling :func:`xslope.fileio.reinforce_available_tension` — the
same function ``build_fem_data`` calls to fill ``t_allow_by_1d_elem``. A plotted
envelope and the solver's element capacities are therefore the same curve
sampled at different resolutions, and cannot drift.

*The field is the caller's choice.* A profile is read from the converged
solution or from the at-failure snapshot SSRM captured, selected by
``field_state`` — the same switch, the same two names, and the same automatic
fallback as ``plot_fem_results``, so a detail view and a results panel set to
the same state show the same instant of the analysis.

*Everything works from a reloaded solution.* Every quantity below comes either
from ``fem_data`` (rebuilt from the model and mesh on load, so identical) or
from solution fields that ``import_fem_solution`` restores from the sidecars.
Nothing reads a value that exists only in the middle of a live solve.
"""

import numpy as np

from .fileio import reinforce_available_tension

# Utilization at or above which a member is reported as at capacity, and the
# threshold between the "comfortable" and "watch" bands. These set the badge
# colors in the Studio list and the status word in the profile dicts.
UTIL_AT_CAPACITY = 0.995
UTIL_WATCH = 0.70

# Two samples stand at the same utilization when they would be printed as the
# same number. Utilization is reported as a whole percentage everywhere it
# appears — the report's member tables, a detail figure's title, a Studio list
# row — so anything within half a percentage point of the greatest is a sample
# no reader can tell from it, and singling one of them out as THE point of
# greatest utilization states a distinction the numbers do not carry. Half of
# the printed step, and nothing chosen beyond that.
UTIL_TIE_TOL = 0.005

# A 1D element sits inside the failure band when the mechanism field at its
# location reaches this fraction of the field's maximum along that member. Read
# from the at-failure snapshot when one was captured, else from the converged
# field.
#
# The same fraction decides whether a member is crossed by the mechanism AT ALL,
# measured against the mechanism's peak over the whole section rather than along
# the member. Both readings are the one question — is the field here a real part
# of this mechanism — asked of the picture and then of the member, so there is
# one number and not two.
BAND_FRACTION = 0.5

# The two fields a profile can be read from, spelled exactly as
# ``plot_fem_results``' ``field_state`` switch spells them, so the detail views
# and the result plots name the same states.
FIELD_STATES = ("converged", "failure")


# --------------------------------------------------------------------------
# which field a profile is read from
# --------------------------------------------------------------------------

def failure_snapshot(solution, failure_solution=None):
    """The at-failure (unconverged) field SSRM captured, or None.

    There is one source for it and this is the only place it is looked up.
    :func:`xslope.fem.solve_ssrm` returns it as ``result['failure_solution']``
    and :func:`xslope.fem.import_fem_solution` restores it — nodal field,
    element field and the 1D result sidecars alike — nested under
    ``solution['failure_solution']``. A caller holding it separately (Studio
    lifts it onto its results bundle, which is the shape ``plot_fem_results``
    takes as its ``failure_solution`` argument) passes it in; an explicit
    argument wins over the nested one.
    """
    snap = failure_solution
    if snap is None:
        snap = (solution or {}).get("failure_solution")
    return snap or None


def has_failure_state(solution, failure_solution=None):
    """True when there is an at-failure snapshot to read profiles from.

    A snapshot flagged ``capture_failed`` does not count: it is the last CONVERGED
    field standing in for a capture that could not be published (see
    :func:`capture_failed`), so a run carrying one has no failure state, and
    everything that gates on this — the results view's field-state control, the
    report's sentence about which field its plots are drawn from — says so.
    """
    snap = failure_snapshot(solution, failure_solution)
    return snap is not None and not snap.get("capture_failed")


def capture_truncated(solution, failure_solution=None):
    """True when the at-failure snapshot was stopped short of its iteration ceiling.

    The capture solve runs past the failure strength with nothing but the finite
    guard to bound it, and on a slope that is coming apart the guard stops it a
    few iterations in — at a multiple of what the slope moved at the last
    strength it stood at, which is where the mechanism is readable (see
    :func:`xslope.fem.solve_fem`'s ``_finite_guard``). That state IS the
    mechanism the figure exists to show. What it is not is a state the slope
    settled at, so every panel drawn from it names the iteration it was stopped
    at and why, beside the numbers rather than instead of them. The exception is
    a capture the distance fence stopped (kind 'distance'): that is the ordinary
    at-failure state taken at a set distance, so the panel titles leave it as
    they leave a capture that ran its budget, and only the notes beside quoted
    readings name the stop.
    """
    snap = failure_snapshot(solution, failure_solution)
    return bool(snap.get("capture_truncated")) if snap else False


def capture_stop(solution, failure_solution=None):
    """``(iteration, kind, max_u)`` for a stopped capture, or None.

    The three facts a panel needs to name the state it is drawing: the iteration
    the guard stopped the solve at, which of its tests fired, and how far the
    section had moved by then.
    """
    snap = failure_snapshot(solution, failure_solution)
    if not snap or not snap.get("capture_truncated"):
        return None
    return (snap.get("capture_truncated_at"),
            snap.get("capture_truncated_kind") or "runaway",
            snap.get("capture_truncated_max_u"))


def capture_failed(solution, failure_solution=None):
    """The reason no at-failure capture could be published, or None.

    Where the capture solve ran away — displacements marching out of the model
    rather than a mechanism — or did not complete at all, what is carried under
    ``failure_solution`` is the LAST CONVERGED field standing in for it (see
    :func:`xslope.fem.solve_ssrm`). It is a real field and it is drawn, but it is
    not the failure state, and every panel that draws it says so instead of
    titling itself "at failure".
    """
    snap = failure_snapshot(solution, failure_solution)
    if not snap or not snap.get("capture_failed"):
        return None
    return snap.get("capture_failed_reason") or "the at-failure capture is not available"


def field_solution(solution, field_state="converged", failure_solution=None):
    """The solution dict a profile's member forces and displacements come from.

    ``'failure'`` reads the captured at-failure snapshot, ``'converged'`` the
    converged solution. With no snapshot the two selections are the same field —
    there is only one to read — which is the automatic fallback
    ``plot_fem_results`` makes for the same switch.
    """
    if field_state not in FIELD_STATES:
        raise ValueError(f"Unknown field_state: '{field_state}'. "
                         f"Valid: {', '.join(FIELD_STATES)}.")
    if field_state == "failure":
        snap = failure_snapshot(solution, failure_solution)
        if snap is not None:
            return snap
    return solution


def effective_field_state(solution, field_state="converged", failure_solution=None):
    """The state a profile was actually read at: ``'failure'`` only when a
    snapshot existed to read, otherwise ``'converged'``."""
    if field_state == "failure" and has_failure_state(solution, failure_solution):
        return "failure"
    return "converged"


def field_state_label(field_state):
    """The display name for a field state — the wording the results view's own
    Field state control uses."""
    return "at failure" if field_state == "failure" else "last converged"


def band_state(solution, failure_solution=None):
    """Which field the band across a member was read from: ``'failure'`` where a
    mechanism was captured, ``'converged'`` where none was.

    A different question from the profile's own ``field_state``, and it has a
    different answer. The forces switch between the two fields; the band does
    not — it is read from the snapshot in both states when there is one (see
    :func:`_mechanism_field`), so on a strength reduction run it always marks the
    mechanism. On a run that reached no failure there is no mechanism to mark,
    and what the band shows is where the CONVERGED shear strain concentrates —
    a real reading, and not a collapse. The figures name the mark the same way
    either way (:data:`xslope.plot_fem_details.BAND_LABEL`), because the mark is
    where the band crosses the member and not the verdict on the run; what this
    state selects is the sentence the report writes about it.
    """
    return ("failure" if has_failure_state(solution, failure_solution)
            else "converged")


# --------------------------------------------------------------------------
# presence / discovery
# --------------------------------------------------------------------------

def has_1d_details(fem_data):
    """True when the model carries any 1D element — reinforcement bar or pile
    beam — that the detail profiles can describe."""
    if not fem_data:
        return False
    elements_1d = fem_data.get("elements_1d", None)
    return elements_1d is not None and len(elements_1d) > 0




def _reinforcement_line_ids(fem_data):
    """1-based line ids that actually own reinforcement (non-pile) elements."""
    if not has_1d_details(fem_data):
        return []
    n_1d = len(fem_data["elements_1d"])
    mats = np.asarray(fem_data.get("element_materials_1d", np.zeros(n_1d)), dtype=int)
    mask = np.asarray(fem_data.get("pile_elem_mask", np.zeros(n_1d, dtype=bool)), dtype=bool)
    if len(mats) != n_1d:
        return []
    if len(mask) != n_1d:
        mask = np.zeros(n_1d, dtype=bool)
    # A bar-less joint line's 1D elements are the curve the split ran along, not
    # a member: the line is listed as an interface and nowhere else.
    barless = np.asarray(fem_data.get("barless_1d_mask", np.zeros(n_1d, dtype=bool)),
                         dtype=bool)
    if len(barless) != n_1d:
        barless = np.zeros(n_1d, dtype=bool)
    return sorted(int(v) for v in np.unique(mats[~mask & ~barless]) if v > 0)


def _pile_line_indices(fem_data):
    """0-based indices into ``slope_data['pile_lines']`` that own pile elements."""
    n_pile = int(fem_data.get("n_pile_elements", 0) or 0)
    if n_pile == 0:
        return []
    by_elem = np.asarray(fem_data.get("pile_line_idx_by_pile_elem", []), dtype=int)
    if len(by_elem) != n_pile:
        return []
    return sorted(int(v) for v in np.unique(by_elem))


def display_labels(labels, fallback):
    """Display names for one kind of member, in the order they are defined.

    The model's own label is used when it has one. Labels need not be unique —
    a piles sheet where every row is called "pile" is perfectly legal — so a
    label shared with another member of the same kind is numbered, otherwise a
    list would show two rows a reader cannot tell apart. A member with no label
    of its own is numbered from ``fallback``.

    One rule, used everywhere a member is named: the properties table, the
    forces table, the figure that locates the members on the section and the
    figures of each of them all print these names, and a name that differed
    between two of them would read as two different members (the owner's
    ruling, fem_piles review, where the properties table called both piles
    "pile" and everything else called them "pile 1" and "pile 2").
    """
    own = [str(x) if x else "" for x in labels]
    return [name if name and own.count(name) == 1
            else (f"{name} {i + 1}" if name else f"{fallback} {i + 1}")
            for i, name in enumerate(own)]


def _joint_sheet_index(fem_data, line_id):
    """The ``joints`` sheet row a constraint-line id names, or ``None``.

    The constraint lines run reinforcement, then piles, then the joints sheet, so
    a line id past the first two blocks is a row of the sheet. ``None`` on a
    model with no joints sheet, and on any id inside the first two blocks.
    """
    lines = (fem_data or {}).get("joint_lines") or []
    if not lines:
        return None
    base = (int(fem_data.get("n_reinforcement_lines", 0) or 0)
            + int(fem_data.get("n_pile_lines", 0) or 0))
    i = int(line_id) - base - 1
    return i if 0 <= i < len(lines) else None


def _line_label(fem_data, slope_data, kind, index):
    """The display name of one member, by its own index."""
    if kind == "reinforcement":
        j = _joint_sheet_index(fem_data, index)
        if j is not None:
            names = display_labels(
                [ln.get("label") for ln in fem_data["joint_lines"]], "Joint")
            return names[j]
        labels = list(fem_data.get("reinforce_line_labels", None) or [])
        i, fallback = index - 1, "Line"
    else:
        lines = (slope_data or {}).get("pile_lines", []) or []
        labels = [ln.get("label") for ln in lines]
        i, fallback = index, "Pile"
    names = display_labels(labels, fallback)
    return names[i] if 0 <= i < len(names) else f"{fallback} {i + 1}"


def _member_nodes(fem_data, kind, index):
    """Every mesh node one member's 1D elements stand on, as an (n,2) array."""
    nodes = np.asarray(fem_data.get("nodes", np.zeros((0, 2))), dtype=float)
    if kind == "pile":
        n_pile = int(fem_data.get("n_pile_elements", 0) or 0)
        by_line = np.asarray(fem_data.get("pile_line_idx_by_pile_elem", []),
                             dtype=int)
        pairs = list(fem_data.get("pile_node_pairs", []))
        # Every node the element stands on, which on a quadratic mesh includes
        # the midside node of the soil edge; pile_elem_nodes carries all three,
        # with -1 where the element has no midside node.
        triples = np.asarray(fem_data.get("pile_elem_nodes", np.zeros((0, 3))),
                             dtype=int)
        if len(by_line) != n_pile or len(pairs) != n_pile:
            return np.zeros((0, 2))
        if len(triples) == n_pile:
            ids = [n for p in np.where(by_line == index)[0]
                   for n in triples[p] if n >= 0]
        else:
            ids = [n for p in np.where(by_line == index)[0] for n in pairs[p]]
    else:
        elements_1d = np.asarray(fem_data.get("elements_1d", np.zeros((0, 3))),
                                 dtype=int)
        n_1d = len(elements_1d)
        mats = np.asarray(fem_data.get("element_materials_1d", np.zeros(n_1d)),
                          dtype=int)
        mask = np.asarray(fem_data.get("pile_elem_mask", np.zeros(n_1d, bool)),
                          dtype=bool)
        types = np.asarray(fem_data.get("element_types_1d", np.full(n_1d, 2)),
                           dtype=int)
        if len(mats) != n_1d or len(mask) != n_1d:
            return np.zeros((0, 2))
        keep = (mats == index) & (~mask)
        if len(types) != n_1d:
            types = np.full(n_1d, 2, dtype=int)
        ids = [n for e, t in zip(elements_1d[keep], types[keep])
               for n in e[:max(2, min(int(t), len(e)))]]
    ids = [i for i in dict.fromkeys(int(n) for n in ids) if 0 <= i < len(nodes)]
    return nodes[ids] if ids else np.zeros((0, 2))


def member_lines(fem_data, slope_data=None, kind="reinforcement"):
    """``[{index, label, ends}]`` — where each member of one kind runs.

    ``ends`` is the ``((x1, y1), (x2, y2))`` the member spans, taken as the two
    node positions furthest apart among the nodes its elements stand on. Members
    are straight, so those two points are the member.

    This is the geometry the report's locator figure and the Studio details
    dialog's inset both draw (:func:`xslope.plot_fem_details.plot_member_map`),
    read from the same ``fem_data`` the profiles are — so a member drawn on the
    map is one the analysis solved, under the name the table gives it.
    """
    indices = (_pile_line_indices(fem_data) if kind == "pile"
               else _reinforcement_line_ids(fem_data))
    out = []
    for index in indices:
        pts = _member_nodes(fem_data, kind, index)
        if len(pts) < 2:
            continue
        far = pts[int(np.argmax(((pts - pts.mean(axis=0)) ** 2).sum(axis=1)))]
        other = pts[int(np.argmax(((pts - far) ** 2).sum(axis=1)))]
        out.append({"index": int(index),
                    "label": _line_label(fem_data, slope_data, kind, index),
                    "ends": (tuple(float(v) for v in far),
                             tuple(float(v) for v in other))})
    return out


def _badge(util):
    """Badge color name for a utilization ratio (None when unmeasurable)."""
    if util is None or not np.isfinite(util):
        return "none"
    if util >= UTIL_AT_CAPACITY:
        return "red"
    if util >= UTIL_WATCH:
        return "amber"
    return "green"


def list_lines(fem_data, solution, slope_data=None, field_state="converged",
               failure_solution=None):
    """Every reinforcement line and pile in the model, in list order.

    Returns a list of dicts with ``kind`` (``"reinforcement"`` / ``"pile"``),
    ``index`` (the 1-based reinforcement line id, or the 0-based pile line
    index), ``label``, ``n_elements``, ``utilization`` (peak, or None when the
    model supplies no capacity to measure against), ``badge`` and ``status``.
    A reinforcement row carries its ``status_key`` as well.

    ``field_state`` selects the field the utilizations are measured on, exactly
    as it does for the profiles themselves, so the badges and the plotted
    profile always report the same state.

    A jointed line appears TWICE: once as the reinforcement line it is, and
    once as the interface the mesh was split along (``kind == "joint"``), which
    is a different member with a different reading — the bar's tension against
    its capacity, and the interface's traction against its Mohr-Coulomb limit.

    Grouped output is the caller's job; the kinds are returned in order,
    reinforcement first, then joints, then piles, matching the order the solver
    assigns line ids.
    """
    out = []
    if not has_1d_details(fem_data):
        return out
    for line_id in _reinforcement_line_ids(fem_data):
        prof = reinforcement_profile(fem_data, solution, line_id, slope_data,
                                     field_state=field_state,
                                     failure_solution=failure_solution)
        out.append({
            "kind": "reinforcement",
            "index": line_id,
            "label": prof["label"],
            "n_elements": len(prof["s"]),
            "utilization": prof["peak_utilization"],
            "badge": prof["badge"],
            "status": prof["status"],
            "status_key": prof["status_key"],
        })
    for line_id in joint_line_ids(fem_data, solution):
        prof = joint_profile(fem_data, solution, line_id, slope_data,
                             field_state=field_state,
                             failure_solution=failure_solution)
        out.append({
            "kind": "joint",
            "index": line_id,
            "label": prof["label"],
            "n_elements": len(prof["s"]),
            "utilization": prof["peak_utilization"],
            "badge": prof["badge"],
            "status": prof["status"],
            "status_key": prof["status_key"],
        })
    for pidx in _pile_line_indices(fem_data):
        prof = pile_profile(fem_data, solution, pidx, slope_data,
                            field_state=field_state,
                            failure_solution=failure_solution)
        out.append({
            "kind": "pile",
            "index": pidx,
            "label": prof["label"],
            "n_elements": prof["n_elements"],
            "utilization": prof["peak_utilization"],
            "badge": prof["badge"],
            "status": prof["status"],
        })
    return out


# --------------------------------------------------------------------------
# mechanism field sampling (failure-band crossing)
# --------------------------------------------------------------------------

def _element_centroids(fem_data):
    nodes = np.asarray(fem_data["nodes"], dtype=float)
    elements = np.asarray(fem_data["elements"], dtype=int)
    types = np.asarray(fem_data.get("element_types", np.full(len(elements), 3)), dtype=int)
    cents = np.zeros((len(elements), 2))
    for i in range(len(elements)):
        ncor = 3 if int(types[i]) in (3, 6) else 4
        cents[i] = nodes[elements[i][:ncor]].mean(axis=0)
    return cents


def _mechanism_field(fem_data, solution, failure_solution=None):
    """The captured mechanism's viscoplastic shear strain per 2D element, with
    the at-failure snapshot preferred over the converged field when one was
    captured. The failure band is a property of the mechanism, so it is read
    from the snapshot in both field states — the band marks stay put when the
    profiles switch between the converged and the at-failure field. Returns None
    when the field is unavailable."""
    if not solution:
        return None
    src = failure_snapshot(solution, failure_solution) or solution
    field = src.get("vp_shear_strain", None)
    if field is None:
        return None
    field = np.asarray(field, dtype=float)
    n_elem = len(fem_data.get("elements", []))
    if field.shape[0] != n_elem or n_elem == 0:
        return None
    return field


def _sample_mechanism(fem_data, solution, points, failure_solution=None):
    """Mechanism field sampled at ``points`` (n,2) by nearest 2D element, or
    None when there is no mechanism field to sample."""
    field = _mechanism_field(fem_data, solution, failure_solution)
    if field is None or len(points) == 0:
        return None
    cents = _element_centroids(fem_data)
    if len(cents) == 0:
        return None
    try:
        from scipy.spatial import cKDTree
        _, idx = cKDTree(cents).query(np.asarray(points, dtype=float))
    except Exception:
        pts = np.asarray(points, dtype=float)
        idx = np.array([int(np.argmin(((cents - p) ** 2).sum(axis=1))) for p in pts])
    return field[np.asarray(idx, dtype=int)]


def _mechanism_peak(fem_data, solution, failure_solution=None):
    """The mechanism field's greatest value anywhere in the section, or None.

    What a member's own sampled strain is judged against before it is given a
    failure band — see :func:`_band_span`.
    """
    field = _mechanism_field(fem_data, solution, failure_solution)
    if field is None or len(field) == 0:
        return None
    peak = float(np.nanmax(field))
    return peak if np.isfinite(peak) and peak > 0 else None


#: How finely a member is walked when the band crossing it is measured, as a
#: fraction of the member's length and as a floor in the model's length unit.
#: The walk is what makes the band a reading of the SOIL field rather than of
#: the member's own meshing: sampled at the 1D elements instead, the crossing
#: was reported at the nearest element center, and one confined to a single
#: element came back with no width at all — Norm, on a bar element two feet
#: long: "the shear band crossing is a single thin line? shouldn't it be a
#: band?" The step is the coarser of the two so a long member is not walked in
#: thousands of steps and a short one is not walked in a handful.
BAND_SAMPLE_FRACTION = 1.0 / 400.0
BAND_SAMPLE_MIN = 0.05


def _band_walk(p1, p2, length):
    """``(positions, points)`` — a dense walk from one end of a straight member
    to the other: the along-member coordinate of each step, and its ``(x, y)``.

    The step is :data:`BAND_SAMPLE_FRACTION` of the length or
    :data:`BAND_SAMPLE_MIN`, whichever is coarser, and never so coarse that the
    walk is fewer than three steps.
    """
    p1 = np.asarray(p1, dtype=float)
    p2 = np.asarray(p2, dtype=float)
    if not np.isfinite(length) or length <= 0:
        return np.zeros(0), np.zeros((0, 2))
    step = min(max(length * BAND_SAMPLE_FRACTION, BAND_SAMPLE_MIN), length / 3.0)
    n = max(int(np.ceil(length / step)) + 1, 4)
    t = np.linspace(0.0, length, n)
    return t, p1 + (p2 - p1) * (t / length)[:, None]


def _band_span(positions, mech, global_peak=None, step=None):
    """Contiguous run of ``positions`` around the mechanism peak whose field
    reaches ``BAND_FRACTION`` of that peak — the failure band as this member
    sees it. Returns ``(lo, hi, peak_position)`` or ``(None, None, None)``.

    ``positions`` are the along-member coordinates the mechanism field was
    sampled at, and the band is returned as the ends of the run in those
    coordinates — so a walk fine enough resolves where the band crosses the
    member rather than which of the member's elements it crosses. ``step`` is
    the walk's spacing, and is what a run that comes down to a single sample is
    widened to: the field was read there and nowhere either side of it, which is
    a crossing one step wide and not a crossing of no width.

    ``global_peak`` is the mechanism's peak over the whole section
    (:func:`_mechanism_peak`), and it is what decides whether this member is in
    the mechanism at all. Normalizing to the member's own peak alone gives every
    member a band: on a bar the mechanism misses, the largest of its background
    strains becomes a peak by construction and a band is drawn around it — on
    the reinforcement sample that produced a one-sample band on the last element
    of three bars, hard against the end of the frame. A member whose greatest
    sampled strain does not reach ``BAND_FRACTION`` of the section's peak has
    not been crossed, and gets no band.

    The one fraction is applied against TWO normalizations, deliberately: the
    gate below measures the member against the section's peak, and the edges
    against the member's own. A member barely over the gate therefore gets a
    band as wide as one sitting in the heart of the mechanism — the band says
    where along THIS member the field concentrates, and the gate says whether
    that concentration is part of the mechanism at all. Neither reading wants
    the other's denominator, and the asymmetry is not a leftover.
    """
    if mech is None or len(mech) == 0:
        return None, None, None
    mech = np.asarray(mech, dtype=float)
    peak = float(np.nanmax(mech))
    if not np.isfinite(peak) or peak <= 0:
        return None, None, None
    # (1) the gate — this member against the whole section's peak.
    if (global_peak is not None and np.isfinite(global_peak) and global_peak > 0
            and peak < BAND_FRACTION * global_peak):
        return None, None, None
    k = int(np.nanargmax(mech))
    # (2) the edges — the member against its OWN peak. See the note above.
    thresh = BAND_FRACTION * peak
    lo = k
    while lo - 1 >= 0 and mech[lo - 1] >= thresh:
        lo -= 1
    hi = k
    while hi + 1 < len(mech) and mech[hi + 1] >= thresh:
        hi += 1
    p_lo, p_hi = float(positions[lo]), float(positions[hi])
    if step and p_hi - p_lo < step:
        pad = 0.5 * (step - (p_hi - p_lo))
        p_lo = max(p_lo - pad, float(positions[0]))
        p_hi = min(p_hi + pad, float(positions[-1]))
    return p_lo, p_hi, float(positions[k])


# --------------------------------------------------------------------------
# reinforcement
# --------------------------------------------------------------------------

def _line_ends(inputs, pts, s, length):
    """The two ends of one reinforcement line in ``(x, y)``, end 1 first.

    From the model's own endpoints where the line is in ``slope_data``, and
    otherwise from the element centers the profile was built on: they lie on
    the line, so the direction they run in and the arc length of the first of
    them place both ends without inventing any geometry. ``(None, None)`` where
    there are too few centers for that.
    """
    if inputs is not None:
        return ((float(inputs["x1"]), float(inputs["y1"])),
                (float(inputs["x2"]), float(inputs["y2"])))
    if len(pts) < 2 or not np.isfinite(length) or length <= 0:
        return None, None
    ds = float(s[-1] - s[0])
    if ds <= 0:
        return None, None
    unit = (np.asarray(pts[-1], float) - np.asarray(pts[0], float)) / ds
    end1 = np.asarray(pts[0], float) - unit * float(s[0])
    return tuple(end1), tuple(end1 + unit * length)


def _reinforcement_line_inputs(fem_data, slope_data, line_id):
    """The capacity-envelope inputs for one reinforcement line, or None.

    Read from ``slope_data['reinforcement_lines']`` — already reduced to per
    unit width of slope by ``load_slope_data``, the same values
    ``build_fem_data`` passed to the envelope function — so the analytic
    envelope and ``t_allow_by_1d_elem`` are two samplings of one curve.
    """
    lines = (slope_data or {}).get("reinforcement_lines", []) or []
    i = line_id - 1
    if not (0 <= i < len(lines)):
        return None
    ln = lines[i]
    x1, y1 = float(ln.get("x1", 0.0)), float(ln.get("y1", 0.0))
    x2, y2 = float(ln.get("x2", 0.0)), float(ln.get("y2", 0.0))
    length = float(np.hypot(x2 - x1, y2 - y1))
    if length <= 0:
        return None
    return {
        "x1": x1, "y1": y1, "x2": x2, "y2": y2, "length": length,
        "t_max": float(ln.get("t_max", 0.0) or 0.0),
        "t_res": float(ln.get("t_res", float("nan"))),
        "lp1": float(ln.get("lp1", 0.0) or 0.0),
        "lp2": float(ln.get("lp2", 0.0) or 0.0),
        "tend1": float(ln.get("tend1", 0.0) or 0.0),
        "tend2": float(ln.get("tend2", 0.0) or 0.0),
        "pullout": ln.get("_pullout_profile"),
        "embed": ln.get("_embed"),
    }


def capacity_envelope(inputs, n=241):
    """Sample the reinforcement capacity envelope over a whole line.

    ``inputs`` is the dict from :func:`_reinforcement_line_inputs`. Returns
    ``(s, T)`` where ``s`` runs from end 1 to end 2 and ``T`` is
    :func:`xslope.fileio.reinforce_available_tension` — the pullout ramp from
    each free end over its development length, the flat tensile plateau at
    ``Tmax`` in the middle, and the step to the connection capacity ``Tend`` at
    an anchored end. The sample grid always includes the envelope's own kinks,
    so the polyline drawn through it is exact rather than merely dense.

    Under the overburden-dependent pullout law the ramps are curves rather than
    straight lines — the resistance follows the depth of burial along the line —
    and the curve has no kinks to solve for, so the even grid carries it.
    """
    L = inputs["length"]
    t_max, lp1, lp2 = inputs["t_max"], inputs["lp1"], inputs["lp2"]
    tend1, tend2 = inputs["tend1"], inputs["tend2"]
    pullout = inputs.get("pullout")
    embed = inputs.get("embed")

    kinks = {0.0, L}
    if pullout is None:
        if lp1 > 0 and tend1 < t_max and t_max > 0:
            kinks.add(min(L, (t_max - tend1) * lp1 / t_max))
        if lp2 > 0 and tend2 < t_max and t_max > 0:
            kinks.add(max(0.0, L - (t_max - tend2) * lp2 / t_max))
        if lp1 > 0 and lp2 > 0 and t_max > 0:
            m1, m2 = t_max / lp1, t_max / lp2
            s_x = (tend2 + m2 * L - tend1) / (m1 + m2)
            if 0.0 < s_x < L and (tend1 + m1 * s_x) < t_max:
                kinks.add(s_x)
    if embed is not None and pullout is None:
        # On a bar drawn past the ground the ramps run over the ground the bar is
        # in, so their corners move: take them from the LEM point list, which
        # finds them there (and adds where the bar enters and leaves the ground).
        from .fileio import _reinforce_line_points
        x1, y1 = inputs["x1"], inputs["y1"]
        kinks = {float(np.hypot(p["X"] - x1, p["Y"] - y1)) for p in
                 _reinforce_line_points(x1, y1, inputs["x2"], inputs["y2"], t_max,
                                        float("nan"), lp1, lp2, None, None, tend1,
                                        tend2, embed=embed)} | {0.0, L}
    elif embed is not None:
        kinks.update(v for ab in embed.intervals for v in ab)
    s = np.unique(np.concatenate([np.linspace(0.0, L, n), np.array(sorted(kinks))]))
    T = np.array([reinforce_available_tension(float(v), L - float(v), t_max,
                                              lp1, lp2, tend1, tend2,
                                              pullout=pullout, embed=embed)
                  for v in s])
    return s, T


def reinforcement_profile(fem_data, solution, line_id, slope_data=None,
                          field_state="converged", failure_solution=None):
    """Everything the detail view draws for one reinforcement line.

    ``field_state`` selects the field the mobilized force and the element state
    flags are read from — ``'converged'`` (default) the converged solution,
    ``'failure'`` the at-failure snapshot when one was captured (see
    :func:`field_solution`). The capacity envelope is a property of the model
    and does not move with it, and neither do the failure-band marks, which
    always follow the captured mechanism.

    Keys
    ----
    ``kind``, ``index``, ``label``, ``length``
    ``s`` : arc length from end 1 to each element centroid, ascending
    ``x``, ``y`` : centroid coordinates
    ``T`` : mobilized axial force at each centroid
    ``t_allow`` : the solver's capacity at each centroid (``t_allow_by_1d_elem``)
    ``t_res`` : residual (post-peak) capacity, NaN where the line never softens
    ``failed``, ``softened`` : per-element state flags
    ``field_state`` : the state the series above were read at
    ``env_s``, ``env_T`` : the analytic capacity envelope (None without model
        inputs, in which case the per-element ``t_allow`` is the capacity to draw)
    ``bond_s``, ``bond_q`` : mobilized bond force per unit length, dT/ds, at the
        boundaries between consecutive elements
    ``slip_modelled`` : False — see note below
    ``mechanism``, ``mechanism_s`` : the mechanism field sampled along the line,
        on the dense walk the band below was measured from (:func:`_band_walk`)
    ``band_lo``, ``band_hi`` : the ``s`` the band crosses the line between,
        read off that walk and so independent of where the bar elements fall
    ``band_peak`` : the ``s`` the mechanism peaks at on the line
    ``band_state`` : the field that band was read from (:func:`band_state`)
    ``peak_s``, ``peak_T``, ``peak_utilization``, ``badge``, ``status``,
    ``status_key`` : the line's verdict (:func:`reinforcement_status`) as the
        phrase it is displayed as and as its key
    ``peak_indices`` : every sample standing at the greatest utilization
    ``peak_span``, ``peak_T_span`` : the stretch of ``s``, and the range of
        force over it, when more than one sample stands there — None when the
        greatest utilization belongs to one point (see
        :func:`_peak_utilization`)
    ``peak_gap_s`` : the ``s`` of any sample INSIDE that stretch which does not
        stand with the rest — empty where the stretch is unbroken
    ``ruptured_s``, ``softened_s`` : the ``s`` of elements in each state — an
        element that softened with no residual left and no force in it is
        ruptured and appears in the first alone
    ``units`` : the model's display unit strings

    Relative slip has no entry because the model has no slip degree of freedom:
    reinforcement bars are truss elements on the continuum's own nodes, so bar
    and soil displacement are the same number at every node and their difference
    is identically zero. Load transfer is expressed through the capacity
    envelope, not through a slip law, and the bond series below is the mobilized
    transfer rate implied by the axial force gradient.
    """
    state = effective_field_state(solution, field_state, failure_solution)
    field = field_solution(solution, field_state, failure_solution)

    n_1d = len(fem_data.get("elements_1d", []))
    mats = np.asarray(fem_data.get("element_materials_1d", np.zeros(n_1d)), dtype=int)
    mask = np.asarray(fem_data.get("pile_elem_mask", np.zeros(n_1d, dtype=bool)), dtype=bool)
    if len(mask) != n_1d:
        mask = np.zeros(n_1d, dtype=bool)
    idx = np.where((mats == line_id) & (~mask))[0] if len(mats) == n_1d else np.array([], int)

    d1 = _elem_array(fem_data, "dist_end1_1d", n_1d)
    d2 = _elem_array(fem_data, "dist_end2_1d", n_1d)
    elen = _elem_array(fem_data, "elem_length_1d", n_1d)
    t_allow = _elem_array(fem_data, "t_allow_by_1d_elem", n_1d)
    t_res = _elem_array(fem_data, "t_res_by_1d_elem", n_1d, fill=np.nan)
    forces = _sol_array(field, "forces_1d", n_1d)
    failed = _sol_array(field, "failed_1d_elements", n_1d, dtype=bool)
    softened = _sol_array(field, "softened_1d_elements", n_1d, dtype=bool)

    idx = idx[elen[idx] > 0] if len(idx) else idx
    order = np.argsort(d1[idx], kind="stable") if len(idx) else np.array([], int)
    idx = idx[order]

    nodes = np.asarray(fem_data.get("nodes", np.zeros((0, 2))), dtype=float)
    elements_1d = np.asarray(fem_data.get("elements_1d", np.zeros((0, 3))), dtype=int)
    if len(idx):
        pts = np.array([0.5 * (nodes[elements_1d[i][0]] + nodes[elements_1d[i][1]])
                        for i in idx])
    else:
        pts = np.zeros((0, 2))

    s = d1[idx]
    inputs = _reinforcement_line_inputs(fem_data, slope_data, line_id)
    if inputs is not None:
        length = inputs["length"]
        env_s, env_T = capacity_envelope(inputs)
    else:
        length = float(np.max(d1[idx] + d2[idx])) if len(idx) else 0.0
        env_s = env_T = None

    T = forces[idx]
    cap = t_allow[idx]
    with np.errstate(divide="ignore", invalid="ignore"):
        util = np.where(cap > 1e-12, T / cap, np.nan)

    # Mobilized bond transfer rate dT/ds, at the boundary between consecutive
    # elements — the force the ground hands the bar per unit of its length.
    if len(idx) >= 2:
        bond_s = 0.5 * (s[:-1] + s[1:])
        ds = np.diff(s)
        bond_q = np.where(ds > 1e-12, np.diff(T) / np.where(ds > 1e-12, ds, 1.0), 0.0)
    else:
        bond_s = np.zeros(0)
        bond_q = np.zeros(0)

    # Where the shear band crosses this line, measured on a dense walk of the
    # line itself rather than on its bar elements: the band is a feature of the
    # soil field, and sampling it at element centers reported the crossing at
    # the nearest center and gave one confined to a single element no width.
    end1, end2 = _line_ends(inputs, pts, s, length)
    mech_s, mech_pts = (_band_walk(end1, end2, length)
                        if end1 is not None else (np.zeros(0), np.zeros((0, 2))))
    if not len(mech_s):                       # nothing to walk: the centers
        mech_s, mech_pts = s, pts
    mech = _sample_mechanism(fem_data, solution, mech_pts, failure_solution)
    band_lo, band_hi, band_peak = (
        _band_span(mech_s, mech,
                   _mechanism_peak(fem_data, solution, failure_solution),
                   step=float(mech_s[1] - mech_s[0]) if len(mech_s) > 1 else None)
        if len(mech_s) else (None, None, None))

    peak_i, tied = _peak_utilization(util)
    peak_util = float(util[peak_i]) if peak_i is not None else None
    peak_span = (float(s[tied[0]]), float(s[tied[-1]])) if len(tied) > 1 else None
    peak_T_span = ((float(np.min(T[tied])), float(np.max(T[tied])))
                   if len(tied) > 1 else None)
    # A tie set with a hole in it: the samples lying between the first and the
    # last of the tied ones that do NOT stand with them. The span above is the
    # ends of the tie set and says nothing about what is in between, so a line
    # holding capacity from 1 to 19 except at 5 reports the same two ends as one
    # holding it right through — which is the claim the figure declines to make
    # when it breaks the thickened run at the hole.
    peak_gap_s = (s[np.setdiff1d(np.arange(tied[0], tied[-1] + 1), tied)]
                  if len(tied) > 1 else np.zeros(0))

    # Ruptured elements, marked one by one on the figure: the element SOFTENED —
    # dropped off the capacity it was holding — its residual capacity is
    # (finitely) zero, and it now carries no force. That happens where the
    # line's Tres is zero, or where the envelope develops nothing; bond slip
    # alone never leaves an element here, being perfectly plastic (see
    # build_fem_data's t_res assignment). A NaN residual means the line never
    # softens at all, which is neither state.
    # Softening is the latch, not the yield flag: an element that has
    # merely reached its capacity is holding it, and the overlay
    # (:func:`xslope.plot_fem.plot_reinforcement_forces`) reads the same three
    # parts, so a bar marked ruptured on the section figure is the bar marked
    # ruptured here.
    tr = t_res[idx]
    soft = softened[idx] if len(idx) else np.zeros(0, dtype=bool)
    burst = (soft & np.isfinite(tr) & (tr < 1e-6) & (T < 1e-6)) if len(idx) \
        else np.zeros(0, dtype=bool)

    # The LINE's verdict, from the one function that decides it.
    status_key, status = reinforcement_status(
        T, t_allow[idx], t_res=tr, failed=failed[idx], softened=soft,
        utilization=util)
    badge = reinforcement_badge(status_key, peak_util)

    return {
        "kind": "reinforcement",
        "index": int(line_id),
        "label": _line_label(fem_data, slope_data, "reinforcement", line_id),
        "field_state": state,
        "length": length,
        "element_ids": idx,
        "s": s, "x": pts[:, 0] if len(pts) else np.zeros(0),
        "y": pts[:, 1] if len(pts) else np.zeros(0),
        "T": T,
        "t_allow": t_allow[idx],
        "t_res": t_res[idx],
        "utilization": util,
        "failed": failed[idx],
        "softened": softened[idx],
        "env_s": env_s, "env_T": env_T,
        "bond_s": bond_s, "bond_q": bond_q,
        "slip_modelled": False,
        "mechanism": mech, "mechanism_s": mech_s,
        "band_lo": band_lo, "band_hi": band_hi, "band_peak": band_peak,
        "band_state": band_state(solution, failure_solution),
        # Set where the field above is an at-failure capture the finite guard
        # stopped early: what the panel reads is a real state of the model, but
        # not the developed mechanism, and the figure says so beside the numbers.
        "capture_truncated": (state == "failure"
                              and capture_truncated(solution, failure_solution)),
        # Where it was stopped and why, so the panel can name it rather than
        # gesturing at it: iteration, kind (a runaway, 'non_finite' or 'distance'), and the
        # displacement the kept state stood at.
        "capture_stop": (capture_stop(solution, failure_solution)
                         if state == "failure" else None),
        # Set where the "failure" selection is standing on the last CONVERGED field
        # because no capture could be published: the panel is drawn, and titled for
        # what it is.
        # Read on the state the caller ASKED for, not the one it got: a panel that
        # was asked for the failure state and is showing the converged field is
        # exactly the case that has to be named on the figure.
        "capture_failed": (capture_failed(solution, failure_solution)
                           if field_state == "failure" else None),
        "peak_s": float(s[peak_i]) if peak_i is not None else None,
        "peak_T": float(T[peak_i]) if peak_i is not None else None,
        "peak_utilization": peak_util,
        "peak_indices": tied,
        "peak_span": peak_span,
        "peak_T_span": peak_T_span,
        "peak_gap_s": peak_gap_s,
        "peak_tied_s": s[tied] if len(tied) else np.zeros(0),
        "ruptured_s": s[burst] if len(idx) else np.zeros(0),
        # Softened but not ruptured — the two are drawn with different marks
        # and an element is in one state, so a ruptured element is not also a
        # plain softened one with a second mark on top of it.
        "softened_s": s[soft & ~burst] if len(idx) else np.zeros(0),
        "badge": badge,
        "status": status,
        "status_key": status_key,
        "units": unit_labels(fem_data),
    }


#: The states an interface reports, most serious first, each with the phrase it
#: is displayed as and the sentence that says what it means.
JOINT_STATES = (
    ("open", "open", "The normal traction passed the tension cutoff somewhere "
                     "along the line and the two faces have parted there."),
    ("slipping", "slipping", "The shear traction stands on the Mohr-Coulomb "
                             "limit somewhere along the line and the faces are "
                             "sliding on each other."),
    ("intact", "intact", "The interface is everywhere below its limit: the two "
                         "faces are still stuck together."),
)


def joint_line_ids(fem_data, solution=None):
    """1-based constraint-line ids the mesh was split along, in order.

    With a ``solution``, only the lines that solution actually measured: a field
    read back from a saved sidecar carries no interface state, and listing its
    joints would offer a reading nothing produced.
    """
    jd = (fem_data or {}).get("joint_data")
    if jd is None or not jd.get("n"):
        return []
    if solution is not None:
        from .joint import solution_has_joint_state
        if not solution_has_joint_state(solution, jd["n"]):
            return []
    return sorted(int(v) for v in np.unique(np.asarray(jd["line_id"], dtype=int)))


def joint_profile(fem_data, solution, line_id, slope_data=None,
                  field_state="converged", failure_solution=None):
    """Everything the detail view draws for one jointed line's interface.

    A jointed line carries two interfaces — the soil above against the sheet and
    the sheet against the soil below — standing on the same chord. They are read
    TOGETHER, station by station: the normal and shear tractions reported are the
    larger in magnitude of the two, the limit is the one that traction is judged
    against, and the slip is the larger. The alternative, two series per line
    lying on top of each other, says which face is which and nothing else, and
    the reading a user needs from an interface is what its worst point is doing.

    Keys
    ----
    ``kind`` (``"joint"``), ``index``, ``label``, ``length``
    ``s`` : distance from end 1 to each station, ascending
    ``x``, ``y`` : station coordinates
    ``tn``, ``ts`` : normal (compression positive) and shear traction
    ``tlim`` : the Mohr-Coulomb limit the shear is held to
    ``slip`` : accumulated tangential offset of the two faces
    ``open``, ``slipping`` : per-station state flags
    ``bar_s``, ``bar_T``, ``bar_cap`` : the bar's tension profile on the same
        line, so the sheet's force and the interface that develops it are read
        on one panel
    ``field_state``, ``units``
    ``peak_utilization`` : the greatest ``|ts| / tlim`` along the line
    ``badge``, ``status``, ``status_key`` : the line's verdict
    """
    state = effective_field_state(solution, field_state, failure_solution)
    field = field_solution(solution, field_state, failure_solution)
    jd = (fem_data or {}).get("joint_data")
    label = _line_label(fem_data, slope_data, "reinforcement", line_id)
    units = unit_labels(fem_data)
    empty = np.zeros(0)
    blank = {"kind": "joint", "index": int(line_id), "label": label,
             "length": 0.0, "s": empty, "x": empty, "y": empty,
             "tn": empty, "ts": empty, "tlim": empty, "slip": empty,
             "open": np.zeros(0, bool), "slipping": np.zeros(0, bool),
             "bar_s": empty, "bar_T": empty, "bar_cap": empty,
             "field_state": state, "units": units, "peak_utilization": None,
             "badge": "none", "status": "not measured", "status_key": "none"}
    if jd is None or not jd.get("n"):
        return blank

    n = int(jd["n"])
    conn = np.asarray(jd["conn"], dtype=int)
    side = np.asarray(jd["side"], dtype=int)
    line_of = np.asarray(jd["line_id"], dtype=int)
    w = np.asarray(jd["w"], dtype=float) > 0.0
    nodes = np.asarray(fem_data["nodes"], dtype=float)
    tn = _sol_grid(field, "tn", n)
    ts = _sol_grid(field, "ts", n)
    tlim = _sol_grid(field, "tlim", n)
    slip = _sol_grid(field, "slip", n)
    opened = _sol_grid(field, "open", n, dtype=bool)
    slipping = _sol_grid(field, "slipping", n, dtype=bool)

    # One record per NODE of the split, keyed by the node itself, so the upper
    # and the lower interface at a station meet in the same record.
    rows = {}
    for i in np.flatnonzero(line_of == line_id):
        for p in range(3):
            if not w[i, p]:
                continue
            node = int(conn[i, 3 + p] if side[i] == 1 else conn[i, p])
            r = rows.setdefault(node, {"tn": 0.0, "ts": 0.0, "tlim": np.inf,
                                       "slip": 0.0, "open": False,
                                       "slipping": False})
            if abs(ts[i, p]) >= abs(r["ts"]):
                r["ts"] = float(ts[i, p])
                r["tlim"] = float(tlim[i, p])
            if abs(tn[i, p]) >= abs(r["tn"]):
                r["tn"] = float(tn[i, p])
            r["slip"] = max(r["slip"], abs(float(slip[i, p])))
            r["open"] = r["open"] or bool(opened[i, p])
            r["slipping"] = r["slipping"] or bool(slipping[i, p])
    if not rows:
        return blank

    ids = np.array(sorted(rows), dtype=int)
    pts = nodes[ids, :2]
    # Distance from end 1: the stations run along a straight line, so the
    # projection on its chord orders them and measures them at once.
    far = pts[int(np.argmax(((pts - pts.mean(axis=0)) ** 2).sum(axis=1)))]
    other = pts[int(np.argmax(((pts - far) ** 2).sum(axis=1)))]
    axis = other - far
    length = float(np.hypot(*axis))
    if length <= 0:
        return blank
    # End 1 is the line's own first endpoint, so the profile runs the way the
    # sheet is entered rather than the way the node ids happen to fall.
    ends = _joint_end1(fem_data, line_id, far, other)
    axis = (other - far) if ends else (far - other)
    origin = far if ends else other
    t = axis / length
    sdist = (pts - origin) @ t
    order = np.argsort(sdist, kind="stable")
    ids, pts, sdist = ids[order], pts[order], sdist[order]
    rec = [rows[int(k)] for k in ids]

    ts_a = np.array([r["ts"] for r in rec])
    tlim_a = np.array([r["tlim"] for r in rec])
    with np.errstate(divide="ignore", invalid="ignore"):
        util = np.where(tlim_a > 1e-12, np.abs(ts_a) / tlim_a, np.nan)
    peak_util = (float(np.nanmax(util)) if np.any(np.isfinite(util)) else None)
    opened_a = np.array([r["open"] for r in rec], dtype=bool)
    slipping_a = np.array([r["slipping"] for r in rec], dtype=bool)
    if opened_a.any():
        key = "open"
    elif slipping_a.any():
        key = "slipping"
    else:
        key = "intact"
    status = dict((k, phrase) for k, phrase, _ in JOINT_STATES)[key]

    # A bar-less joint has no member between its faces, so there is no tension
    # profile to draw beside the interface's: the panel carries the interface
    # alone.
    if _joint_sheet_index(fem_data, line_id) is None:
        prof = reinforcement_profile(fem_data, solution, line_id, slope_data,
                                     field_state=field_state,
                                     failure_solution=failure_solution)
        bar_s, bar_T, bar_cap = prof["s"], prof["T"], prof["t_allow"]
    else:
        bar_s = bar_T = bar_cap = empty
    return {
        "kind": "joint", "index": int(line_id), "label": label,
        "length": length,
        "s": sdist, "x": pts[:, 0], "y": pts[:, 1],
        "tn": np.array([r["tn"] for r in rec]),
        "ts": ts_a, "tlim": tlim_a,
        "slip": np.array([r["slip"] for r in rec]),
        "open": opened_a, "slipping": slipping_a,
        "utilization": util,
        "bar_s": bar_s, "bar_T": bar_T, "bar_cap": bar_cap,
        "field_state": state,
        "capture_stop": (capture_stop(solution, failure_solution)
                         if state == "failure" else None),
        "capture_failed": (capture_failed(solution, failure_solution)
                           if field_state == "failure" else None),
        "peak_utilization": peak_util,
        "badge": _badge(peak_util),
        "status": status, "status_key": key,
        "units": units,
    }


def _joint_end1(fem_data, line_id, far, other):
    """True when ``far`` is the end of the line the model calls end 1.

    The stations are read off the mesh, which knows nothing about which end the
    sheet was entered from; the reinforcement line does, and the bar's own
    ``dist_end1_1d`` is measured from it, so the two profiles on one panel run
    the same way.
    """
    j = _joint_sheet_index(fem_data, line_id)
    if j is not None:
        lines, i = fem_data["joint_lines"], j
    else:
        lines = (fem_data or {}).get("reinforcement_lines") or []
        i = int(line_id) - 1
    if not (0 <= i < len(lines)):
        return True
    try:
        p1 = np.array([float(lines[i]["x1"]), float(lines[i]["y1"])])
    except (KeyError, TypeError, ValueError):
        return True
    return bool(np.sum((far - p1) ** 2) <= np.sum((other - p1) ** 2))


def _sol_grid(solution, name, n, dtype=float):
    """One of the solution's per-joint-element (n, 3) arrays, or zeros."""
    v = (solution or {}).get(f"joint_{name}")
    if v is None:
        return np.zeros((n, 3), dtype=dtype)
    v = np.asarray(v, dtype=dtype)
    if v.shape != (n, 3):
        return np.zeros((n, 3), dtype=dtype)
    return v


def _peak_utilization(util):
    """``(index, tied)`` for the greatest utilization along a member.

    ``index`` is the first sample at the greatest utilization and ``tied`` the
    indices of every sample standing there with it, within
    :data:`UTIL_TIE_TOL`. Both are empty / None where nothing is measurable.

    A reinforcement line reaches its greatest utilization over a STRETCH far
    more often than at a point: the capacity envelope is flat along the middle
    of the line, the axial force is capped by it, and the ratio sits at one from
    wherever the bar first reaches capacity to wherever it stops. The plain
    ``argmax`` of that ratio is the first sample of the stretch, which is a
    sample like any other in it — presented as the distinguished point, it says
    something about the bar that is not true of the bar.
    """
    util = np.asarray(util, dtype=float)
    if len(util) == 0 or not np.any(np.isfinite(util)):
        return None, np.zeros(0, dtype=int)
    peak = float(np.nanmax(util))
    # The sample AT the maximum is always in its own tie set, whatever the
    # tolerance is set to.
    tied = np.where(util >= peak - max(float(UTIL_TIE_TOL), 0.0))[0]
    return int(tied[0]), tied


#: The states a reinforcement line is reported in, most serious first, each with
#: the display phrase it is written as and the one sentence that says what it
#: means. Everything that reports a line's state reads this table — the Studio
#: list and its detail panel, :func:`xslope.fem.print_reinforcement_summary`,
#: the figure titles, and the report — so a reader who learns the word in one
#: place has learned it in all of them.
#: Each meaning is written to follow the line it describes — "a line reported
#: yielded IS at its full tensile capacity ..." — so one sentence serves the
#: printed summary's notes and the report's prose without either rewording it.
REINFORCEMENT_STATES = {
    "ruptured": (
        "ruptured",
        "has softened with no residual capacity left and now carries nothing"),
    "softened": (
        "softened",
        "has dropped off its peak capacity onto its residual"),
    "yielded": (
        "yielded",
        "is at its full tensile capacity away from the ends and holding it"),
    "pullout": (
        "pullout",
        "is slipping near an end at the capacity its embedment can develop "
        "there"),
    "near capacity": (
        "near capacity",
        "is below capacity everywhere, but close to it where it is most "
        "utilized"),
    "within capacity": (
        "within capacity",
        "is below the capacity available to it everywhere along its length"),
    "inactive": (
        "inactive",
        "carries no tension anywhere and is not engaged"),
    "no capacity declared": (
        "no capacity declared",
        "declares no capacity for its force to be measured against"),
}

#: The order :func:`reinforcement_status` resolves the states in. A line in two
#: of them at once is reported in the first: having shed capacity outranks
#: standing at it, and standing at full capacity away from the ends outranks
#: slipping at an embedment-limited one near them, which is the precedence the
#: printed summary has always used.
REINFORCEMENT_STATE_ORDER = ("ruptured", "softened", "yielded", "pullout",
                             "near capacity", "within capacity", "inactive",
                             "no capacity declared")


def reinforcement_state_phrase(key):
    """The display phrase for a state key (the key itself if it is unknown)."""
    return REINFORCEMENT_STATES.get(key, (str(key), ""))[0]


def reinforcement_state_meaning(key):
    """The one-sentence meaning of a state key, for a page that defines it."""
    return REINFORCEMENT_STATES.get(key, ("", ""))[1]


def _line_array(value, n, fill=0.0, dtype=float):
    """``value`` as a length-``n`` array of ``dtype``, or ``fill`` throughout."""
    if value is None:
        return np.full(n, fill, dtype=dtype)
    arr = np.asarray(value, dtype=dtype).ravel()
    return arr if len(arr) == n else np.full(n, fill, dtype=dtype)


def reinforcement_status(force, t_allow, t_res=None, failed=None, softened=None,
                         utilization=None):
    """The verdict for ONE reinforcement line, from its per-element arrays.

    Returns ``(key, phrase)`` — a key from :data:`REINFORCEMENT_STATES` and the
    lowercase phrase it is displayed as. This is the only place a line's state
    is decided.

    Parameters
    ----------
    force : mobilized axial force in each of the line's elements
    t_allow : the capacity envelope at each element (``t_allow_by_1d_elem``),
        which is what says where the line's pullout ramps are: an element
        carrying less than the line's own maximum is inside one
    t_res : residual capacity at each element, NaN where the line never softens
    failed, softened : the solver's two latches — reached the capacity it was
        given, and dropped off it onto the residual
    utilization : force over capacity, computed here when not supplied

    Precedence, in :data:`REINFORCEMENT_STATE_ORDER`: an element that softened
    with nothing left to hold and no force in it makes the line **ruptured**;
    any softened element makes it **softened**; an element AT capacity at the
    line's full Tmax makes it **yielded**; one at capacity inside a pullout ramp
    makes it **pullout**. A line in none of those is read off its greatest
    utilization — **near capacity** at or above :data:`UTIL_WATCH`, **within
    capacity** below it — and one carrying no tension at all is **inactive**.
    """
    force = np.asarray(force, dtype=float).ravel()
    n = len(force)
    if n == 0:
        return "no capacity declared", REINFORCEMENT_STATES["no capacity declared"][0]

    t_allow = _line_array(t_allow, n, 0.0)
    t_res = _line_array(t_res, n, np.nan)
    failed = _line_array(failed, n, False, bool)
    softened = _line_array(softened, n, False, bool)
    if utilization is None:
        with np.errstate(divide="ignore", invalid="ignore"):
            util = np.where(t_allow > 1e-12, force / t_allow, np.nan)
    else:
        util = _line_array(utilization, n, np.nan)

    def _verdict(key):
        return key, REINFORCEMENT_STATES[key][0]

    # Ruptured: the element SOFTENED — dropped off the capacity it was holding —
    # its residual capacity is (finitely) zero, and it now carries no force. A
    # NaN residual means the line never softens at all, which is neither state.
    if np.any(softened & np.isfinite(t_res) & (t_res < 1e-6) & (force < 1e-6)):
        return _verdict("ruptured")
    if np.any(softened):
        return _verdict("softened")

    # At capacity, by either reading of it: the solver latched the element when
    # it reached the capacity it was given, and the force stands at that
    # capacity. WHERE those elements sit is the whole distinction.
    # An element inside a pullout ramp carries less than the line's Tmax because
    # there is less embedment to develop it; the zero-capacity elements at the
    # very ends belong to the ramps too.
    t_max = float(np.max(t_allow))
    at_cap = failed | (np.isfinite(util) & (util >= UTIL_AT_CAPACITY))
    if t_max > 1e-6:
        in_ramp = t_allow < t_max - 1e-6
        if np.any(at_cap & ~in_ramp):
            return _verdict("yielded")
        if np.any(at_cap & in_ramp):
            return _verdict("pullout")

    if not np.any(np.isfinite(util)):
        return _verdict("no capacity declared")
    if not np.any(force > 0):
        return _verdict("inactive")
    if float(np.nanmax(util)) >= UTIL_WATCH:
        return _verdict("near capacity")
    return _verdict("within capacity")


def reinforcement_badge(key, utilization=None):
    """The list badge color for a state key.

    Both of the at-capacity states carry the at-capacity color, and so does a
    ruptured line. A softened one is amber: it has shed capacity, and what it
    is holding now is a capacity it can hold. Anything below capacity is
    colored by how far it has been worked.
    """
    if key in ("ruptured", "yielded", "pullout"):
        return "red"
    if key == "softened":
        return "amber"
    return _badge(utilization)


# --------------------------------------------------------------------------
# piles
# --------------------------------------------------------------------------

def _pile_line_props(slope_data, index):
    lines = (slope_data or {}).get("pile_lines", []) or []
    if 0 <= index < len(lines):
        return lines[index]
    return {}


def _ito_matsui_limit(slope_data, props, depths, y_head, S):
    """Ito & Matsui limiting lateral soil resistance per unit width of slope,
    sampled at ``depths`` below the pile head.

    ``p(z) = (c*A1 + gamma*z*A2) / S`` with the ``A1``/``A2`` coefficients from
    :func:`xslope.ito_matsui.ito_matsui_coefficients` — the same theory and the
    same code the LEM uses for its passive-pile force, evaluated here as a
    per-depth envelope instead of integrated to a resultant. Returns None when
    the inputs the theory needs are absent (no pile diameter, no spacing, or a
    spacing at or below the diameter, where soil arching between piles does not
    apply).
    """
    D = props.get("D_pile", None)
    if D is None or not np.isfinite(D) or D <= 0:
        return None
    if S is None or not np.isfinite(S) or S <= D:
        return None
    polygons = (slope_data or {}).get("polygons", None)
    materials = (slope_data or {}).get("materials", None)
    if not polygons or not materials or len(depths) == 0:
        return None
    try:
        from .ito_matsui import intersect_pile_with_materials, ito_matsui_coefficients
        x_pile = float(props.get("x1", 0.0))
        y_toe = y_head - float(np.max(depths))
        segments = intersect_pile_with_materials(x_pile, y_head, y_toe, polygons, materials)
    except Exception:
        return None
    if not segments:
        return None
    D1 = S - D
    p = np.full(len(depths), np.nan)
    for seg in segments:
        A1, A2 = ito_matsui_coefficients(D1, D, seg["phi"])
        in_seg = (depths >= seg["z_top"] - 1e-9) & (depths <= seg["z_bot"] + 1e-9)
        p[in_seg] = (seg["c"] * A1 + seg["gamma"] * depths[in_seg] * A2) / S
    return p


def _reaction_at_mesh_scale(depth, p):
    """The per-element reaction reported at the scale the mesh supports.

    Each element's reaction is EI times the FOURTH derivative of its deflected
    shape, and a fourth derivative amplifies whatever element-scale unevenness
    the soil nodes handed the member: on a 0.5 ft wall the raw series wobbles by
    a fifth of its value from one element to the next, with no physical content
    at that scale. Each value is replaced by a least-squares straight line
    fitted through it and its two neighbors (one at either end), evaluated at
    its own depth -- a three-element window, about one and a half elements'
    worth of length either side. Shape and magnitude survive; the element-scale
    wobble does not. Fewer than three elements are returned as they are.
    """
    n = len(p)
    if n < 3:
        return p
    out = np.empty(n)
    for k in range(n):
        lo, hi = max(0, k - 1), min(n, k + 2)
        x, y = depth[lo:hi], p[lo:hi]
        if hi - lo < 2 or np.ptp(x) < 1e-12:
            out[k] = y.mean()
            continue
        a, b = np.polyfit(x, y, 1)
        out[k] = a * depth[k] + b
    return out


def _pile_reaction(fem_data, field, sel, node_ids, node_depth, elem_depth):
    """``(depth, p)`` -- the lateral soil reaction per unit length along one
    pile, and the depths it is reported at.

    On three-node elements each element reports its own: EI times the fourth
    derivative of its deflected shape, read at its midpoint, which is the
    distributed load that shape is carrying. Every element then answers from its
    own kinematics, at the station its shear is already reported at.

    On two-node elements the deflection is a cubic and that quantity is zero
    everywhere, so the reaction is the shear discontinuity between consecutive
    elements, spread over the tributary length of the node between them -- the
    only thing a chain of cubics can say, and what a linear mesh has always
    reported.
    """
    empty = (np.zeros(0), np.zeros(0))
    if len(sel) == 0:
        return empty

    disp = np.asarray((field or {}).get("displacements", np.zeros(0)), dtype=float)
    n_dof_by = np.asarray(fem_data.get("n_dof_by_pile_elem", []), dtype=int)
    dof_idx_all = np.asarray(fem_data.get("dof_indices_pile", np.zeros((0, 9))),
                             dtype=int)
    n_pile = int(fem_data.get("n_pile_elements", 0) or 0)
    elem_len = _pile_array(fem_data, "elem_length_by_pile_elem", n_pile)[sel]

    three_node = (len(n_dof_by) == n_pile
                  and all(int(n_dof_by[p]) == 9 for p in sel))
    if three_node and len(disp):
        from .fem import pile_element_reaction
        cos_t = np.asarray(fem_data.get("cos_theta_pile", np.zeros(n_pile)),
                           dtype=float)
        sin_t = np.asarray(fem_data.get("sin_theta_pile", np.zeros(n_pile)),
                           dtype=float)
        EI = _pile_array(fem_data, "EI_by_pile_elem", n_pile)
        # A hinged element's shape carries a plastic kink that no soil applied;
        # only its elastic part carries EI times a curvature. Absent (an older
        # sidecar), every element reads as unhinged, which is what it was.
        p_rot_all = np.asarray((field or {}).get("pile_plastic_rotation",
                                                 np.zeros((n_pile, 2))), dtype=float)
        if p_rot_all.shape != (n_pile, 2):
            p_rot_all = np.zeros((n_pile, 2))
        out = np.zeros(len(sel))
        for k, p in enumerate(sel):
            p = int(p)
            idx = dof_idx_all[p][:9]
            if int(idx.max()) >= len(disp):
                return empty
            value = pile_element_reaction(disp[idx], cos_t[p], sin_t[p],
                                          float(elem_len[k]), float(EI[p]), 3,
                                          p_rot=p_rot_all[p])
            out[k] = 0.0 if value is None else value
        return elem_depth, _reaction_at_mesh_scale(np.asarray(elem_depth, dtype=float), out)

    shear = _sol_array(field, "forces_pile_lateral", n_pile)[sel]
    if len(sel) < 2:
        return empty
    trib = 0.5 * (elem_len[:-1] + elem_len[1:])
    return (node_depth[1:-1],
            np.where(trib > 1e-12,
                     (shear[:-1] - shear[1:]) / np.where(trib > 1e-12, trib, 1.0),
                     0.0))


def _hinge_end_moments(fem_data, sel, n_pile, moment):
    """The moment profile with each interior node read from the element end that
    carries the hinge there.

    ``moment`` holds two values per element, head to toe: its upper end's and its
    lower end's, so every interior node is stated twice, once by each element
    meeting there. The beam law lets exactly ONE of those two ends release when
    the moment reaches the capacity (:func:`xslope.fem._pile_hinge_ends`, the
    solver's own rule, used here so the two cannot differ). That end's moment is
    the section's: it is held on the capacity once the hinge forms. The other end
    is elastic, and stands on the capacity only through equilibrium at the node.

    In a state in equilibrium -- every converged field -- the two ends agree (to
    a part in 10^11 on the shipped pile models and FEM-4's runs), and reading
    either is the same.
    In the at-failure capture they need not: it is the iterate the capture solve
    was stopped at, not a state in equilibrium, and on FEM-4's tip-fixed piles the
    elastic ends stood at up to 2,684 times the capacity while every hinged end sat
    on it. So both values at a node are replaced by the hinge end's, and the
    profile, its peak and the utilization read from it state the moment the
    section carries. The head and the toe have one element end each and are read
    as they are.

    Returns a new array; ``moment`` is not modified. Where the elements do not
    meet node to node as the solver's rule expects, the profile is returned as it
    was given.
    """
    from .fem import _pile_hinge_ends

    elem_nodes = fem_data.get("pile_elem_nodes")
    if elem_nodes is None or len(elem_nodes) != n_pile or len(sel) < 2:
        return moment
    ends = _pile_hinge_ends(elem_nodes, n_pile)
    out = np.array(moment, dtype=float, copy=True)
    for k in range(len(sel) - 1):
        a, b = int(sel[k]), int(sel[k + 1])
        # Element a's end 1 and element b's end 0 are the two ends at this node,
        # in the order the profile above lays them out.
        if int(elem_nodes[a][1]) != int(elem_nodes[b][0]):
            return moment
        hinge_a, hinge_b = bool(ends[a, 1]), bool(ends[b, 0])
        if hinge_a == hinge_b:
            continue
        value = out[2 * k + 1] if hinge_a else out[2 * k + 2]
        out[2 * k + 1] = out[2 * k + 2] = value
    return out


def pile_profile(fem_data, solution, pile_index, slope_data=None,
                 field_state="converged", failure_solution=None):
    """Everything the detail view draws for one pile, ordered head to toe.

    ``field_state`` selects the field the displacements, shears and moments are
    read from — ``'converged'`` (default) the converged solution, ``'failure'``
    the at-failure snapshot when one was captured (see :func:`field_solution`).
    The Ito & Matsui limiting-resistance envelope is a property of the model and
    does not move with it, and neither does the failure-band depth, which always
    follows the captured mechanism.

    Keys
    ----
    ``kind``, ``index``, ``label``, ``length``, ``n_elements``
    ``node_depth`` : depth below the pile head at each pile node, midside nodes
        included, so a chain of n three-node elements reports 2n+1 stations
    ``u_lateral`` : displacement normal to the pile axis at each node
    ``elem_depth`` : depth at each beam element's midpoint, which is where its
        shear is read
    ``shear`` : element shear force, ``V_cap`` : its capacity where declared
    ``moment_depth``, ``moment`` : the continuous bending-moment profile,
        assembled from the beam elements' end moments; ``M_cap`` where declared
    ``reaction_depth``, ``reaction`` : lateral soil reaction per unit length
        (:func:`_pile_reaction`) -- at each element's midpoint where the elements
        carry a midside node, and at the node between consecutive elements where
        they do not
    ``limit_depth``, ``limit_p`` : the Ito & Matsui limiting resistance
        envelope (None when the model does not supply pile diameter and spacing)
    ``max_moment``, ``max_moment_depth``
    ``max_shear``, ``max_shear_depth`` : the largest shear and the depth of it
    ``band_lo``, ``band_hi`` : the depths the mechanism crosses the pile
        between, read off a dense walk from head to toe (:func:`_band_walk`)
        and so independent of where the beam elements fall
    ``band_depth`` : the depth of the mechanism's peak on the pile
    ``band_state`` : the field that band was read from (:func:`band_state`)
    ``peak_utilization``, ``badge``, ``status``, ``utilization_basis``
    ``field_state`` : the state the series above were read at
    ``units``

    Bending moment is assembled so that it is continuous: the beam formulation
    reports each element's two end moments in the element's own sense, in which
    the second end's value is the negative of the first end's value of the next
    element. No moment capacity is drawn unless the model declares ``Mcap`` —
    the inputs carry force capacities, not section properties, so a capacity
    line without one would be invented.
    """
    state = effective_field_state(solution, field_state, failure_solution)
    field = field_solution(solution, field_state, failure_solution)

    n_pile = int(fem_data.get("n_pile_elements", 0) or 0)
    by_line = np.asarray(fem_data.get("pile_line_idx_by_pile_elem", []), dtype=int)
    sel = np.where(by_line == pile_index)[0] if len(by_line) == n_pile else np.array([], int)

    props = _pile_line_props(slope_data, pile_index)
    units = unit_labels(fem_data)
    empty = {
        "kind": "pile", "index": int(pile_index),
        "label": _line_label(fem_data, slope_data, "pile", pile_index),
        "field_state": state,
        "length": 0.0, "n_elements": 0,
        "node_depth": np.zeros(0), "u_lateral": np.zeros(0),
        "elem_depth": np.zeros(0), "shear": np.zeros(0),
        "moment_depth": np.zeros(0), "moment": np.zeros(0),
        "reaction_depth": np.zeros(0), "reaction": np.zeros(0),
        "limit_depth": None, "limit_p": None, "reaction_ratio": None,
        "V_cap": None, "M_cap": None,
        "max_moment": None, "max_moment_depth": None,
        "max_shear": None, "max_shear_depth": None,
        "band_lo": None, "band_hi": None, "band_depth": None,
        "band_state": band_state(solution, failure_solution),
        # Set where the field above is an at-failure capture the finite guard
        # stopped early: what the panel reads is a real state of the model, but
        # not the developed mechanism, and the figure says so beside the numbers.
        "capture_truncated": (state == "failure"
                              and capture_truncated(solution, failure_solution)),
        # Where it was stopped and why, so the panel can name it rather than
        # gesturing at it: iteration, kind (a runaway, 'non_finite' or 'distance'), and the
        # displacement the kept state stood at.
        "capture_stop": (capture_stop(solution, failure_solution)
                         if state == "failure" else None),
        # Set where the "failure" selection is standing on the last CONVERGED field
        # because no capture could be published: the panel is drawn, and titled for
        # what it is.
        # Read on the state the caller ASKED for, not the one it got: a panel that
        # was asked for the failure state and is showing the converged field is
        # exactly the case that has to be named on the figure.
        "capture_failed": (capture_failed(solution, failure_solution)
                           if field_state == "failure" else None),
        "peak_utilization": None,
        "badge": "none", "status": "no results", "utilization_basis": None,
        "units": units,
    }
    if len(sel) == 0:
        return empty

    nodes = np.asarray(fem_data["nodes"], dtype=float)
    pairs = list(fem_data.get("pile_node_pairs", []))
    cos_t = np.asarray(fem_data.get("cos_theta_pile", np.zeros(n_pile)), dtype=float)
    sin_t = np.asarray(fem_data.get("sin_theta_pile", np.zeros(n_pile)), dtype=float)

    # Order elements head (highest node) to toe.
    def _elem_top(p):
        n0, n1 = pairs[p]
        return max(nodes[n0][1], nodes[n1][1])
    sel = sel[np.argsort([-_elem_top(p) for p in sel], kind="stable")]

    # Chain the node list head to toe, through the midside node of each element
    # where the mesh gave it one. Those nodes carry the beam's deflection and
    # slope like any other node it stands on, so the profiles are read at every
    # station the element actually has rather than at every second one.
    triples = np.asarray(fem_data.get("pile_elem_nodes", np.zeros((0, 3))),
                         dtype=int)
    has_mid = len(triples) == n_pile
    node_ids = []
    end_pos = []          # positions in node_ids of the element boundaries
    for p in sel:
        n0, n1 = pairs[p]
        n_m = int(triples[p][2]) if has_mid else -1
        if nodes[n0][1] < nodes[n1][1]:
            n0, n1 = n1, n0
        if not node_ids:
            node_ids.append(int(n0))
            end_pos.append(0)
        if n_m >= 0:
            node_ids.append(int(n_m))
        node_ids.append(int(n1))
        end_pos.append(len(node_ids) - 1)
    node_ids = np.array(node_ids, dtype=int)
    end_pos = np.array(end_pos, dtype=int)
    xy = nodes[node_ids]
    y_head = float(xy[0][1])
    node_depth = y_head - xy[:, 1]
    end_depth = node_depth[end_pos]      # depth of each element boundary
    length = float(node_depth[-1])

    # Lateral displacement: the component of nodal displacement normal to the
    # pile axis. The axis has two normals; take the one pointing in +x, so a
    # vertical pile reports plain downslope movement whichever way its two
    # endpoints were entered.
    disp = np.asarray((field or {}).get("displacements", np.zeros(0)), dtype=float)
    dof_offset = fem_data.get("dof_offset", None)
    c, s_ = float(cos_t[sel[0]]), float(sin_t[sel[0]])
    nx, ny = -s_, c
    if nx < 0:
        nx, ny = -nx, -ny
    u_lat = np.zeros(len(node_ids))
    for k, nid in enumerate(node_ids):
        base = int(dof_offset[nid]) if dof_offset is not None else 2 * nid
        if base + 1 < len(disp):
            u_lat[k] = disp[base] * nx + disp[base + 1] * ny

    shear = _sol_array(field, "forces_pile_lateral", n_pile)[sel]
    fm = np.asarray((field or {}).get("forces_pile_moment", np.zeros((n_pile, 2))),
                    dtype=float)
    if fm.shape != (n_pile, 2):
        fm = np.zeros((n_pile, 2))
    fm = fm[sel]
    elem_depth = 0.5 * (end_depth[:-1] + end_depth[1:])

    # Continuous bending-moment profile: M1 of each element at its upper node,
    # and -M2 at its lower node (which equals the next element's M1).
    moment_depth = np.empty(2 * len(sel))
    moment = np.empty(2 * len(sel))
    for k in range(len(sel)):
        moment_depth[2 * k] = end_depth[k]
        moment_depth[2 * k + 1] = end_depth[k + 1]
        moment[2 * k] = fm[k, 0]
        moment[2 * k + 1] = -fm[k, 1]
    moment = _hinge_end_moments(fem_data, sel, n_pile, moment)

    # Lateral soil reaction per unit length. Where the elements carry a midside
    # node each one reports its own, from the distributed load its deflected
    # shape is carrying; where they do not, it is the shear step between
    # consecutive elements.
    reaction_depth, reaction = _pile_reaction(
        fem_data, field, sel, node_ids, end_depth, elem_depth)

    S = float(props.get("S")) if props.get("S") else (
        float(_pile_array(fem_data, "S_by_pile_elem", n_pile)[sel[0]]) or None)
    limit_depth = np.linspace(0.0, length, 121) if length > 0 else np.zeros(0)
    limit_p = _ito_matsui_limit(slope_data, props, limit_depth, y_head, S)
    if limit_p is None:
        limit_depth = None

    v_caps = _pile_array(fem_data, "V_cap_by_pile_elem", n_pile, fill=np.inf)[sel]
    m_caps = _pile_array(fem_data, "M_cap_by_pile_elem", n_pile, fill=np.inf)[sel]
    V_cap = float(np.min(v_caps)) if np.all(np.isfinite(v_caps)) and len(v_caps) else None
    M_cap = float(np.min(m_caps)) if np.all(np.isfinite(m_caps)) and len(m_caps) else None

    k_max = int(np.argmax(np.abs(moment))) if len(moment) else None
    max_moment = float(moment[k_max]) if k_max is not None else None
    max_moment_depth = float(moment_depth[k_max]) if k_max is not None else None

    # The largest shear and WHERE it acts, on the same footing as the moment: a
    # peak reported without its depth cannot be found on the pile it came from.
    k_shear = int(np.argmax(np.abs(shear))) if len(shear) else None
    max_shear = float(shear[k_shear]) if k_shear is not None else None
    max_shear_depth = float(elem_depth[k_shear]) if k_shear is not None else None

    # The depths the mechanism crosses this pile between, and the depth of its
    # peak. Measured on a dense walk from head to toe rather than on the pile's
    # own beam elements: the span is where the shear band meets the pile, which
    # is a feature of the soil field and not of how finely the pile is meshed.
    # The walk's positions are depths below the head, the axis the profiles are
    # read down, so the mark and the profiles are on one scale.
    mech_s, mech_pts = _band_walk(xy[0], xy[-1], length)
    mech = _sample_mechanism(fem_data, solution, mech_pts, failure_solution)
    band_lo, band_hi, band_depth = (
        _band_span(mech_s, mech,
                   _mechanism_peak(fem_data, solution, failure_solution),
                   step=float(mech_s[1] - mech_s[0]) if len(mech_s) > 1 else None)
        if len(mech_s) else (None, None, None))

    reaction_ratio = _reaction_ratio(reaction, reaction_depth, limit_depth, limit_p)
    util, basis = _pile_utilization(shear, moment, V_cap, M_cap, reaction_ratio)

    return {
        "kind": "pile",
        "index": int(pile_index),
        "label": _line_label(fem_data, slope_data, "pile", pile_index),
        "field_state": state,
        "length": length,
        "n_elements": int(len(sel)),
        "pile_indices": sel,
        "node_ids": node_ids,
        "x": xy[:, 0],
        "node_depth": node_depth,
        "u_lateral": u_lat,
        "elem_depth": elem_depth,
        "shear": shear,
        "moment_depth": moment_depth,
        "moment": moment,
        "reaction_depth": reaction_depth,
        "reaction": reaction,
        "limit_depth": limit_depth,
        "limit_p": limit_p,
        "reaction_ratio": reaction_ratio,
        "V_cap": V_cap,
        "M_cap": M_cap,
        "max_moment": max_moment,
        "max_moment_depth": max_moment_depth,
        "max_shear": max_shear,
        "max_shear_depth": max_shear_depth,
        "mechanism": mech, "mechanism_s": mech_s,
        "band_lo": band_lo,
        "band_hi": band_hi,
        "band_depth": band_depth,
        "band_state": band_state(solution, failure_solution),
        # Set where the field above is an at-failure capture the finite guard
        # stopped early: what the panel reads is a real state of the model, but
        # not the developed mechanism, and the figure says so beside the numbers.
        "capture_truncated": (state == "failure"
                              and capture_truncated(solution, failure_solution)),
        # Where it was stopped and why, so the panel can name it rather than
        # gesturing at it: iteration, kind (a runaway, 'non_finite' or 'distance'), and the
        # displacement the kept state stood at.
        "capture_stop": (capture_stop(solution, failure_solution)
                         if state == "failure" else None),
        # Set where the "failure" selection is standing on the last CONVERGED field
        # because no capture could be published: the panel is drawn, and titled for
        # what it is.
        # Read on the state the caller ASKED for, not the one it got: a panel that
        # was asked for the failure state and is showing the converged field is
        # exactly the case that has to be named on the figure.
        "capture_failed": (capture_failed(solution, failure_solution)
                           if field_state == "failure" else None),
        "peak_utilization": util,
        "utilization_basis": basis,
        "badge": _badge(util),
        "status": _pile_status(util, basis),
        "units": units,
    }


def _reaction_ratio(reaction, reaction_depth, limit_depth, limit_p):
    """Peak mobilized soil reaction as a fraction of the Ito & Matsui limiting
    resistance at the same depth, or None when the limit is unavailable."""
    if limit_p is None or len(reaction) == 0:
        return None
    p_at = np.interp(reaction_depth, limit_depth, limit_p)
    ok = np.isfinite(p_at) & (p_at > 1e-12) & np.isfinite(reaction)
    if not np.any(ok):
        return None
    ratio = float(np.max(np.abs(reaction[ok]) / p_at[ok]))
    # A ratio that is not a number is not a reading. It cannot arise from a field
    # the finite guard has passed, and where it does arise the panel states no
    # percentage rather than printing 'nan% of limit'.
    return ratio if np.isfinite(ratio) else None


def _pile_utilization(shear, moment, V_cap, M_cap, reaction_ratio):
    """Peak utilization for a pile and the quantity it was measured against.

    Structural capacities win when the model declares them, because they are the
    stated limits. Otherwise the mobilized soil reaction against the Ito &
    Matsui limiting resistance is reported. When neither exists there is nothing
    to measure and the badge stays neutral rather than guessing at one.
    """
    best, basis = None, None
    # Each candidate is checked for being a number as well as for having a capacity
    # to divide by: a utilization of nan sets a badge color, prints in a title, and
    # compares false against every threshold, so it is not reported as a reading.
    if V_cap and np.isfinite(V_cap) and V_cap > 0 and len(shear):
        r = float(np.max(np.abs(shear)) / V_cap)
        if np.isfinite(r):
            best, basis = r, "shear vs Vcap"
    if M_cap and np.isfinite(M_cap) and M_cap > 0 and len(moment):
        r = float(np.max(np.abs(moment)) / M_cap)
        if np.isfinite(r) and (best is None or r > best):
            best, basis = r, "moment vs Mcap"
    if best is None and reaction_ratio is not None:
        best, basis = reaction_ratio, "soil reaction vs Ito-Matsui limit"
    return best, basis


def _pile_status(util, basis):
    if util is None:
        return "no capacity declared"
    if util >= UTIL_AT_CAPACITY:
        return f"at capacity ({basis})"
    if util >= UTIL_WATCH:
        return f"near capacity ({basis})"
    return f"within capacity ({basis})"


# --------------------------------------------------------------------------
# shared array helpers + units
# --------------------------------------------------------------------------

def _elem_array(fem_data, key, n, fill=0.0):
    val = (fem_data or {}).get(key, None)
    if val is None:
        return np.full(n, fill, dtype=float)
    arr = np.asarray(val, dtype=float)
    if arr.shape[:1] != (n,):
        return np.full(n, fill, dtype=float)
    return arr


def _pile_array(fem_data, key, n, fill=0.0):
    return _elem_array(fem_data, key, n, fill)


def _sol_array(solution, key, n, dtype=float, fill=0.0):
    val = (solution or {}).get(key, None)
    if val is None:
        return np.full(n, fill, dtype=dtype)
    arr = np.asarray(val)
    if arr.shape[:1] != (n,):
        return np.full(n, fill, dtype=dtype)
    return arr.astype(dtype)


def unit_labels(fem_data):
    """Display unit strings for the detail plots and the exported CSV.

    ``force`` and ``moment`` follow the FEM's per-unit-width-of-slope
    convention: reinforcement and pile results are already divided by the
    member spacing, so a force reads as force per unit length of slope and a
    moment as force (moment per unit length of slope).
    """
    from .units import labels, normalize_unit_system
    system = normalize_unit_system((fem_data or {}).get("unit_system"))
    if system is None:
        return {"length": "", "force": "", "moment": "", "line_load": "", "stress": ""}
    lb = labels(system, (fem_data or {}).get("time_unit"))
    fpl = lb.get("force_per_len", "")
    force = fpl.split("/")[0] if fpl else ""
    length = lb.get("length", "")
    return {
        "length": length,
        # Force per unit width of slope, e.g. "kN/m".
        "force": fpl,
        # Moment per unit width of slope: force x length / length. Spelled out
        # rather than cancelled to bare force, which reads as the wrong quantity.
        "moment": f"{force}·{length} per {length}" if force and length else "",
        # Force per unit length of member, per unit width of slope — the units
        # of a bond transfer rate or a soil reaction.
        "line_load": f"{force}/{length} per {length}" if force and length else "",
        "stress": lb.get("stress", ""),
    }


# --------------------------------------------------------------------------
# tabular form (the dialog's CSV export)
# --------------------------------------------------------------------------

def profile_table(profile):
    """The profile's plotted series as ``(columns, rows)`` for CSV export.

    Series sampled at different positions (element centroids, nodes, element
    boundaries) cannot share one row without inventing values, so each is
    written as its own position/value column pair. Column headers carry the
    model's units when it declares a system.
    """
    u = profile.get("units", {}) or {}
    ln = f" ({u['length']})" if u.get("length") else ""
    fo = f" ({u['force']})" if u.get("force") else ""
    mo = f" ({u['moment']})" if u.get("moment") else ""
    ll = f" ({u['line_load']})" if u.get("line_load") else ""

    if profile["kind"] == "joint":
        st = f" ({u['stress']})" if u.get("stress") else ""
        series = [
            (f"position{ln}", profile["s"]),
            (f"normal_traction{st}", profile["tn"]),
            (f"shear_traction{st}", profile["ts"]),
            (f"shear_limit{st}", profile["tlim"]),
            (f"slip{ln}", profile["slip"]),
            ("utilization", profile["utilization"]),
            ("open", np.asarray(profile["open"]).astype(int)),
            ("slipping", np.asarray(profile["slipping"]).astype(int)),
        ]
        extra = [(f"bar_position{ln}", profile["bar_s"]),
                 (f"bar_axial_force{fo}", profile["bar_T"]),
                 (f"bar_capacity{fo}", profile["bar_cap"])]
    elif profile["kind"] == "reinforcement":
        series = [
            (f"position{ln}", profile["s"]),
            (f"axial_force{fo}", profile["T"]),
            (f"capacity{fo}", profile["t_allow"]),
            (f"residual_capacity{fo}", profile["t_res"]),
            ("utilization", profile["utilization"]),
            ("failed", profile["failed"].astype(int)),
            ("softened", profile["softened"].astype(int)),
        ]
        extra = []
        if profile.get("env_s") is not None:
            extra += [(f"envelope_position{ln}", profile["env_s"]),
                      (f"envelope_capacity{fo}", profile["env_T"])]
        extra += [(f"bond_position{ln}", profile["bond_s"]),
                  (f"bond_transfer{ll}", profile["bond_q"])]
    else:
        series = [
            (f"node_depth{ln}", profile["node_depth"]),
            (f"lateral_displacement{ln}", profile["u_lateral"]),
        ]
        extra = [
            (f"shear_depth{ln}", profile["elem_depth"]),
            (f"shear{fo}", profile["shear"]),
            (f"moment_depth{ln}", profile["moment_depth"]),
            (f"moment{mo}", profile["moment"]),
            (f"reaction_depth{ln}", profile["reaction_depth"]),
            (f"soil_reaction{ll}", profile["reaction"]),
        ]
        if profile.get("limit_p") is not None:
            extra += [(f"limit_depth{ln}", profile["limit_depth"]),
                      (f"ito_matsui_limit{ll}", profile["limit_p"])]

    cols = series + extra
    n = max((len(v) for _, v in cols), default=0)
    columns = [c for c, _ in cols]
    rows = []
    for i in range(n):
        rows.append(["" if i >= len(v) else _fmt(v[i]) for _, v in cols])
    return columns, rows


def _fmt(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    if not np.isfinite(f):
        return ""
    return f"{f:.6g}"


def profile_comment_lines(profile):
    """Provenance lines for the exported CSV, in the ``#`` comment form the FEM
    result sidecars use. The field state comes first: a reader has to be able to
    tell an at-failure profile from a converged one from the file alone."""
    return [f"# field state: {field_state_label(profile.get('field_state'))}\n"]


def write_profile_csv(profile, path):
    """Write :func:`profile_table` to ``path`` as CSV, under the provenance
    comment lines that record which field the profile was read from."""
    import csv
    columns, rows = profile_table(profile)
    with open(path, "w", newline="") as f:
        for line in profile_comment_lines(profile):
            f.write(line)
        w = csv.writer(f)
        w.writerow(columns)
        w.writerows(rows)
    return path
