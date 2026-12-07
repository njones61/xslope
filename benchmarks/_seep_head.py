"""The solved seepage head at a named point, read inside the element that holds it.

One read for every place that turns a solved head field into a number at a station:
run_tests.py's seep_head and tseep_head rows, and the builders that print those
rows' tags or assert them (benchmarks/geostudio/build_gs2_pond.py, build_gs2_heap.py,
build_gs2_mso.py, tools/build_seep04_transient.py) and the figure script that draws
the same stations (benchmarks/geostudio/make_gs2_transient_figures.py). A tag printed
by a builder and checked by the runner is then read the same way at both ends.
"""


def head_in_element(seep_data, head, xq, yq):
    """The solved head at (xq, yq), read the way the pages' figures draw the field
    (``_sample`` in benchmarks/rocscience/make_gw_transient_figures.py): interpolated
    inside the element that contains the point, with the shape functions the solver
    used, and signed, so nothing is clamped at zero. ``seep_data`` is the dict
    ``xslope.seep.build_seep_data`` returns (its nodes, elements and element types);
    ``head`` is one value per node. Returns None for a point that lies in no element;
    the caller decides what that means (the runner fails the row naming the point).

    An inverse-distance average over the four nearest nodes, which this replaces
    (Norm 915a), blends in nodes outside the containing element near a boundary:
    at x = 1 on GW19's top boundary, where the lagoon holds pressure head +1
    exactly, it read +0.87."""
    from xslope.mesh import interpolate_at_point
    value, found = interpolate_at_point(
        seep_data['nodes'], seep_data['elements'], seep_data['element_types'],
        head, (float(xq), float(yq)), return_found=True, signed=True)
    return float(value) if found else None
