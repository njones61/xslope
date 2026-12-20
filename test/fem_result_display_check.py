"""Checks for two display options on the finite element result plots (GitHub
issue #17).

What this file locks:

  1. THE STRAIN SCALE'S LIMITS. ``plot_fem_results(vmin=, vmax=)`` fixes the ends
     of the shear strain color scale. The contour levels run from the limits
     given, strains beyond them draw in the end colors, and the colorbar carries
     an arrow at each end the field runs past, and none at an end it does not.
     With no limits the scale runs from the field's own smallest to largest
     value, with no arrows.

  2. MATERIAL BOUNDARIES. ``plot_fem_results(material_boundaries=True)`` draws
     the material zone boundaries on the shear strain, displacement vector and
     deformation panels, and on none of them by default. The lines are checked
     against the model's own material polygons, not against the routine that
     draws them: every segment lies on a polygon edge, and every place where two
     materials meet in the input carries a segment. The deformation panel draws
     them on the deformed mesh.

  3. STUDIO. The FEM · Solution Display panel has Strain min and Strain max
     (Auto by default, live only on the shear strain plot) and a Material
     boundaries box (off by default, live on every section plot, dimmed on the
     displacement-vs-F curve). A minimum at or above the maximum is left to the
     field. The view passes all three to the plot.

Run on the Johnson Reservoir sample, whose saved FEM solution (a strength
reduction run with its at-failure mechanism) restores beside it, so nothing is
solved here.
"""

import contextlib
import io
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np                                                  # noqa: E402

MODEL = os.path.join(_REPO, "docs", "seep", "files", "xslope_johnson_res.xlsx")

FAILURES = []


def check(name, cond, detail=""):
    if cond:
        print(f"  ok    {name}")
    else:
        print(f"  FAIL  {name}" + (f": {detail}" if detail else ""))
        FAILURES.append(name + (f" ({detail})" if detail else ""))


_BUNDLE = {}


def _bundle():
    if not _BUNDLE:
        from xslope.fileio import load_slope_data
        from xslope.report import solutions_from_sidecars
        with contextlib.redirect_stdout(io.StringIO()):
            sd = load_slope_data(MODEL)
            sols = solutions_from_sidecars(MODEL, sd)
        _BUNDLE.update(sd=sd, fem=sols["fem"])
    return _BUNDLE["sd"], _BUNDLE["fem"]


def _draw(plot_type, **kw):
    from matplotlib.figure import Figure
    from xslope.plot_fem import plot_fem_results
    _sd, b = _bundle()
    fig = Figure(figsize=(9, 5))
    with contextlib.redirect_stdout(io.StringIO()):
        plot_fem_results(b["fem_data"], b["solution"], plot_type=[plot_type],
                         failure_solution=b.get("failure_solution"), fig=fig, **kw)
    return fig


def _strain_contours(fig):
    from matplotlib.contour import ContourSet
    return [c for ax in fig.axes for c in ax.get_children()
            if isinstance(c, ContourSet)
            and "SHEAR_STRAIN" in str(c.get_gid() or "").upper()]


def _boundary_segments(fig):
    from matplotlib.collections import LineCollection
    return [np.asarray(s) for ax in fig.axes for c in ax.collections
            if isinstance(c, LineCollection) and c.get_gid() == "MATERIAL_BOUNDARIES"
            for s in c.get_segments()]


def check_strain_scale():
    plain = _strain_contours(_draw("shear_strain"))
    check("the strain plot draws one contour set", len(plain) == 1, f"{len(plain)}")
    if len(plain) != 1:
        return
    lo, hi = float(plain[0].levels[0]), float(plain[0].levels[-1])
    check("with no limits the scale has no arrows", plain[0].extend == "neither",
          plain[0].extend)
    check("the field's own range is a real range", hi > lo > -1e-12, f"{lo}, {hi}")
    cap = lo + 0.4 * (hi - lo)
    capped = _strain_contours(_draw("shear_strain", vmax=cap))[0]
    check("a maximum below the field's top ends the scale there",
          abs(float(capped.levels[-1]) - cap) < 1e-12, f"{capped.levels[-1]} vs {cap}")
    check("the strains above it carry an arrow at the top only", capped.extend == "max",
          capped.extend)
    floor = lo + 0.1 * (hi - lo)
    both = _strain_contours(_draw("shear_strain", vmin=floor, vmax=cap))[0]
    check("a minimum above the field's bottom adds the bottom arrow",
          both.extend == "both" and abs(float(both.levels[0]) - floor) < 1e-12,
          f"{both.extend}, {both.levels[0]}")
    wide = _strain_contours(_draw("shear_strain", vmax=2.0 * hi))[0]
    check("a maximum above the field's top clips nothing and draws no arrow",
          wide.extend == "neither", wide.extend)
    # The colorbar beside the plot is the contour set's own: it shows the arrow.
    fig = _draw("shear_strain", vmax=cap)
    bars = [ax for ax in fig.axes if getattr(ax, "_colorbar", None) is not None]
    cb = bars[0]._colorbar if bars else None
    check("the colorbar carries the top arrow",
          cb is not None and cb.extend == "max", cb.extend if cb else "no colorbar")


def _polygon_edges(sd):
    from xslope.mesh import get_material_polygons
    edges = []
    for poly in get_material_polygons(sd):
        pts = np.asarray(poly["coords"] if isinstance(poly, dict) else poly, dtype=float)[:, :2]
        if np.allclose(pts[0], pts[-1]):
            pts = pts[:-1]
        edges += [(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
    return edges


def _distance_to_edges(p, edges):
    best = np.inf
    for a, b in edges:
        ab = b - a
        t = 0.0 if not ab.any() else np.clip(np.dot(p - a, ab) / np.dot(ab, ab), 0.0, 1.0)
        best = min(best, float(np.hypot(*(a + t * ab - p))))
    return best


def check_material_boundaries():
    sd, b = _bundle()
    for pt in ("shear_strain", "displace_vector", "deformation"):
        check(f"{pt}: no material boundaries by default",
              not _boundary_segments(_draw(pt)))
    segs = _boundary_segments(_draw("shear_strain", material_boundaries=True))
    check("shear strain: material boundaries drawn", len(segs) > 0, f"{len(segs)}")
    if not segs:
        return
    edges = _polygon_edges(sd)
    xs = [x for x, _ in sd["ground_surface"].coords]
    tol = 1e-6 * (max(xs) - min(xs))
    off = [s for s in segs if max(_distance_to_edges(s[0], edges),
                                  _distance_to_edges(s[1], edges)) > tol]
    check("every segment lies on an edge of the input's material polygons",
          not off, f"{len(off)} of {len(segs)} off, first {off[:1]}")
    # Every interface between two materials in the input is drawn: sample the
    # midpoints of the polygon edges two different polygons share.
    mids = []
    polys = _polygon_edges(sd)
    for i, (a, b2) in enumerate(polys):
        m = 0.5 * (a + b2)
        if sum(_distance_to_edges(m, [e]) < tol for e in polys) >= 2:
            mids.append(m)
    seg_list = [(s[0], s[1]) for s in segs]
    missed = [m for m in mids if _distance_to_edges(m, seg_list) > tol]
    check("every edge two materials share is drawn", mids and not missed,
          f"{len(missed)} of {len(mids)} shared edges missing")
    vec = _boundary_segments(_draw("displace_vector", material_boundaries=True))
    check("displacement vectors: the same boundaries",
          len(vec) == len(segs), f"{len(vec)} vs {len(segs)}")
    deformed = _boundary_segments(_draw("deformation", material_boundaries=True))
    check("deformation: the same number of boundary segments",
          len(deformed) == len(segs), f"{len(deformed)} vs {len(segs)}")
    if len(deformed) == len(segs):
        moved = max(float(np.abs(d - s).max()) for d, s in zip(deformed, segs))
        check("deformation: drawn on the deformed mesh", moved > tol, f"{moved}")


def check_studio():
    from PySide6.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from tools.studio_settings import redirected
    from types import SimpleNamespace
    from unittest.mock import patch
    with redirected():
        from studio.display_panels import FemResultsDisplayPanel
        from studio import canvas as canvas_mod
        panel = FemResultsDisplayPanel()
        opts = panel.options()
        check("Strain min and max open on Auto, boundaries off",
              opts["vmin"] is None and opts["vmax"] is None
              and opts["material_boundaries"] is False,
              f"{opts['vmin']}, {opts['vmax']}, {opts['material_boundaries']}")
        check("Auto reads Auto", panel.strain_min.text() == "Auto"
              and panel.strain_max.text() == "Auto",
              f"{panel.strain_min.text()!r}, {panel.strain_max.text()!r}")
        for key in ("shear_strain", "deformation", "displace_vector", "ssrm_curve"):
            panel.plot_type.setCurrentIndex(panel.plot_type.findData(key))
            live = panel.strain_max.isEnabled() and panel.strain_min.isEnabled()
            check(f"{key}: strain limits live only on the shear strain plot",
                  live == (key == "shear_strain"))
            check(f"{key}: Material boundaries live on every section plot",
                  panel.material_boundaries.isEnabled() == (key != "ssrm_curve"))
        panel.plot_type.setCurrentIndex(panel.plot_type.findData("shear_strain"))
        panel.strain_max.setValue(0.5)
        panel.strain_min.setValue(0.1)
        panel.material_boundaries.setChecked(True)
        opts = panel.options()
        check("a set range and the box reach the options",
              opts["vmin"] == 0.1 and opts["vmax"] == 0.5
              and opts["material_boundaries"] is True,
              f"{opts['vmin']}, {opts['vmax']}, {opts['material_boundaries']}")
        panel.strain_min.setValue(0.6)
        check("a minimum above the maximum is left to the field",
              panel.options()["vmin"] is None and panel.options()["vmax"] == 0.5)
        got = {}

        def spy(*a, **kw):
            got.update(kw)

        _sd, b = _bundle()
        view = SimpleNamespace(_draw=lambda fn, **k: fn(None))
        with patch.object(canvas_mod, "plot_fem_results", spy):
            canvas_mod.MplCanvas.render_fem_results(
                view, b["fem_data"], b["solution"],
                {"plot_type": "shear_strain", "vmin": 0.1, "vmax": 0.5,
                 "material_boundaries": True})
        check("the view passes the limits and the box to the plot",
              got.get("vmin") == 0.1 and got.get("vmax") == 0.5
              and got.get("material_boundaries") is True,
              f"{ {k: got.get(k) for k in ('vmin', 'vmax', 'material_boundaries')} }")
        panel.deleteLater()


def run():
    """Every check; returns the list of failures (empty = pass), the entry point
    run_tests.py's module checks call."""
    del FAILURES[:]
    for fn in (check_strain_scale, check_material_boundaries, check_studio):
        try:
            fn()
        except Exception as exc:                              # noqa: BLE001
            import traceback
            traceback.print_exc()
            check(f"{fn.__name__} ran", False, repr(exc))
    return list(FAILURES)


def main():
    print("FEM result display options:")
    run()
    if FAILURES:
        print(f"\n{len(FAILURES)} FAILURE(S):")
        for name in FAILURES:
            print(f"  - {name}")
        raise SystemExit(1)
    print("\nAll FEM result display checks passed.")


if __name__ == "__main__":
    main()
