"""Checks for the finite element pore-pressure view (GitHub issue #13).

What this file locks:

  1. THE SOLVER'S OWN VALUES. ``xslope.fem.pore_pressure_by_material`` gives each
     material's pore pressure at its nodes by the rule ``_prepare_fem_model``
     applies at the integration points. Interpolated with the element's own shape
     functions, it reproduces the solver's integration-point values exactly in
     every element the water table does not cross, for each source: a
     piezometric line (Griffiths & Lane's Example 5 slope), a seepage solution
     (the Johnson dam) and a mixed model where a material with no pore pressure
     lies between two below the line (the non-circular FEM sample). Every value is
     zero or more.

     On the seepage model the elements the water table crosses are held too. A
     hydrostatic field below a level water table, given to the solver as its
     seepage solution, must come back at every integration point as the unit
     weight of water times that point's depth below the table, and zero above it.
     (Setting the negative nodal pressures to zero before interpolating put
     pressure on soil above the water table and took some away below it.)

  2. ONE FIELD PER MATERIAL. On the mixed model a node on the boundary between
     the dry material and the one below it carries zero in the dry material's
     entry and a positive pressure in the other's: the field is never averaged
     across a boundary where the source changes.

  3. THE WATER TABLE. ``u_signed`` keeps the negative side: on the piezometric
     model its zero line is the line itself, and on the seepage model it is the
     seepage solution's signed pressure, so the plot's wet zone ends at the
     phreatic surface.

  4. THE PLOT. ``plot_pore_pressure`` draws dry ground in white (the ramp's
     "under" color), defaults to the BGYR ramp, draws the piezometric line where
     a material reads it and the phreatic surface where a material takes its
     water from seepage, and ``plot_fem_results`` offers it as the
     ``pore_pressure`` plot type with the view's name as its title (the Python
     call 1.2.0 published). ``plot_fem_data`` draws it in place of the material
     colors (Studio's FEM · Mesh view, 1137a): its title says so, its color bar
     stands beside the plot as tall as the plot, a contour interval sets the
     levels at its multiples, and no color bar tick names a value past the
     largest one drawn. Every pore pressure color bar (FEM · Mesh, the
     solution-type plot, the report's) says "Dry" just under its low-end
     triangle, the key to the white dry ground, clear of the "0" (1139a).

  5. STUDIO. The FEM · Solution panel no longer offers the pore pressure: it is
     an input, drawn on FEM · Mesh. The FEM · Mesh panel has a Pore pressure box
     whose ramp (BGYR), contour interval (Auto) and water table controls are
     live only while it is ticked, and its options carry them.

The report side (the figure drawn once, with the inputs, its row and its sentence)
is held by report_check.py's test_fem_panels_mirror_the_fem_view.

Run directly:  PYTHONPATH=. python3 test/pore_pressure_check.py
Exits non-zero on any failure.
"""
import contextlib
import io
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import matplotlib                                           # noqa: E402
matplotlib.use("Agg")

import numpy as np                                          # noqa: E402

FAILURES = []
_HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    print(f"  [{status}] {name}" + (f"  — {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


_CACHE = {}


def _model(name):
    """``fem_data`` for one of the three shipped models, on a coarse mesh where
    the file carries none (seconds each)."""
    if name in _CACHE:
        return _CACHE[name]
    from xslope.fem import build_fem_data
    from xslope.fileio import load_slope_data
    from xslope.mesh import (build_mesh_from_polygons,
                             extract_constraint_line_geometry,
                             get_material_polygons)
    path, size = {
        "piezo": ("docs/fem/files/xslope_griffiths5_0p5.xlsx", 4.0),
        "seep": ("docs/seep/files/xslope_johnson_res.xlsx", None),
        "mixed": ("docs/fem/files/xslope_noncircular_fem.xlsx", 2.0),
    }[name]
    with contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()):
        slope_data = load_slope_data(os.path.join(_HERE, path))
        mesh = slope_data.get("mesh")
        if mesh is None:
            lines, _n_reinf, _n_pile = extract_constraint_line_geometry(slope_data)
            mesh = build_mesh_from_polygons(
                get_material_polygons(slope_data, reinf_lines=lines),
                target_size=size, element_type="tri6", lines=lines)
        fem_data = build_fem_data(slope_data, mesh)
    _CACHE[name] = (slope_data, fem_data)
    return _CACHE[name]


def check_solver_values():
    from xslope.fem import _prepare_fem_model, pore_pressure_by_material
    for name, sources in (("piezo", {"piezo"}), ("seep", {"seep"}),
                          ("mixed", {"piezo", "none"})):
        _sd, fd = _model(name)
        with contextlib.redirect_stdout(io.StringIO()):
            prep = _prepare_fem_model(fd)
        by_mat = pore_pressure_by_material(fd)
        check(f"{name}: one entry per material, with the expected sources",
              {p["source"] for p in by_mat} == sources,
              str([(p["material"], p["source"]) for p in by_mat]))
        worst, compared = 0.0, 0
        for p in by_mat:
            check(f"{name}: material {p['material']} is never negative",
                  float(p["u"].min()) >= 0.0)
            for e in p["elements"]:
                t = int(fd["element_types"][e])
                en = fd["elements"][e][:t]
                un = p["u"][en]
                if un.min() > 0.0 or un.max() == 0.0:
                    for g, gd in enumerate(prep["elem_gp_data"][e]):
                        worst = max(worst, abs(float(gd["N"] @ un)
                                               - float(prep["u_gp"][e][g])))
                        compared += 1
        check(f"{name}: the solver's integration-point values, reproduced",
              compared > 0 and worst < 1e-8,
              f"{compared} points, worst difference {worst:.2e}")


def check_elements_the_water_table_cuts():
    from xslope.fem import _prepare_fem_model, build_fem_data
    sd, fd0 = _model("seep")
    mesh, gw = sd["mesh"], float(sd["gamma_water"])
    y = np.asarray(mesh["nodes"], dtype=float)[:, 1]
    # Off every node, so elements straddle it.
    level = float(y.min() + 0.4137 * (y.max() - y.min()))
    model = dict(sd, seep_u=gw * (level - y))
    with contextlib.redirect_stdout(io.StringIO()):
        fd = build_fem_data(model, mesh)
        prep = _prepare_fem_model(fd)
    nodes = np.asarray(fd["nodes"], dtype=float)
    cut, points, worst, old_rule = 0, 0, 0.0, 0.0
    for e, gps in enumerate(prep["elem_gp_data"]):
        en = fd["elements"][e][:int(fd["element_types"][e])]
        ye = nodes[en, 1]
        crosses = ye.min() < level < ye.max()
        cut += crosses
        for g, gd in enumerate(gps):
            truth = gw * max(0.0, level - float(gd["N"] @ ye))
            worst = max(worst, abs(float(prep["u_gp"][e][g]) - truth))
            points += 1
            if crosses:
                nodes_first = max(0.0, float(gd["N"] @ np.maximum(0.0, gw * (level - ye))))
                old_rule = max(old_rule, abs(nodes_first - truth))
    check("hydrostatic field: the water table cuts elements, where setting the "
          "nodes to zero first would be off",
          cut > 10 and old_rule > 0.1 * gw,
          f"{cut} elements, up to {old_rule / gw:.2f} ft of water")
    check("hydrostatic field: every integration point gets its own depth below "
          "the water table",
          points > 0 and worst < 1e-8 * gw * level,
          f"{points} points, worst difference {worst / gw:.2e} ft of water")

    # The dam's own seepage solution, in the elements its phreatic surface cuts.
    with contextlib.redirect_stdout(io.StringIO()):
        prep = _prepare_fem_model(fd0)
    raw, cut, worst = np.asarray(fd0["u_signed"], dtype=float), 0, 0.0
    for e, gps in enumerate(prep["elem_gp_data"]):
        ue = raw[fd0["elements"][e][:int(fd0["element_types"][e])]]
        if ue.min() < 0.0 < ue.max():
            cut += 1
            for g, gd in enumerate(gps):
                worst = max(worst, abs(float(prep["u_gp"][e][g])
                                       - max(0.0, float(gd["N"] @ ue))))
    check("seepage solution: interpolated first, then negative values set to zero",
          cut > 10 and worst < 1e-8, f"{cut} elements the phreatic surface cuts")


def check_one_field_per_material():
    from xslope.fem import pore_pressure_by_material
    _sd, fd = _model("mixed")
    by_mat = {p["material"]: p for p in pore_pressure_by_material(fd)}
    dry = next(p for p in by_mat.values() if p["source"] == "none")
    wet = [p for p in by_mat.values() if p["source"] == "piezo"]

    def nodes_of(p):
        return set(int(k) for e in p["elements"]
                   for k in fd["elements"][e][:fd["element_types"][e]])

    shared = []
    for p in wet:
        for k in sorted(nodes_of(dry) & nodes_of(p)):
            if p["u"][k] > 0.0:
                shared.append((k, p))
    check("the dry material shares nodes with a material below the line",
          len(shared) > 0)
    check("on those nodes the dry material reads zero and its neighbour does not",
          all(dry["u"][k] == 0.0 and p["u"][k] > 0.0 for k, p in shared),
          f"{len(shared)} nodes")


def check_water_table():
    from xslope.fem import pore_pressure_by_material
    _sd, fd = _model("piezo")
    p = pore_pressure_by_material(fd)[0]
    x, y = fd["nodes"][:, 0], fd["nodes"][:, 1]
    coords = sorted(fd["piezo_line_coords"])
    line = np.interp(x, [c[0] for c in coords], [c[1] for c in coords])
    check("piezometric line: the signed field is negative above the line and "
          "positive below it",
          bool(np.all(p["u_signed"][y > line + 1e-9] < 0.0))
          and bool(np.all(p["u_signed"][y < line - 1e-9] > 0.0)))
    _sd, fd = _model("seep")
    p = pore_pressure_by_material(fd)[0]
    raw = np.asarray(fd["u_signed"], dtype=float)
    check("seepage: the signed field is the seepage solution's own, negative "
          "side included",
          np.array_equal(p["u_signed"], raw) and float(raw.min()) < 0.0)


def _check_dry_label(fig, cax, where):
    """The "Dry" label: present once, under the bar's low-end triangle, clear of
    every tick label."""
    from xslope.plot_fem import DRY_LABEL
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    dry = [t for t in cax.texts if t.get_gid() == "PORE_PRESSURE_DRY"]
    check(f"{where}: the low-end triangle is labeled {DRY_LABEL!r}",
          len(dry) == 1 and dry[0].get_text() == DRY_LABEL, str(len(dry)))
    if len(dry) != 1:
        return
    box = dry[0].get_window_extent(r)
    bar = cax.get_window_extent(r)
    # Below the triangle, which hangs below the bar by its extension length.
    tip = bar.y0 - 0.05 * bar.height
    clash = [t.get_text() for t in cax.get_yticklabels()
             if t.get_visible() and t.get_text()
             and t.get_window_extent(r).overlaps(box)]
    check(f"{where}: it sits just under the triangle's point, centered on the "
          f"bar, clear of the tick labels",
          box.y1 <= tip + 0.5 and abs((box.x0 + box.x1) / 2 - (bar.x0 + bar.x1) / 2)
          < 1.0 and not clash, f"label top {box.y1:.1f}, tip {tip:.1f}, {clash}")


def check_plot():
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    from xslope.fem import pore_pressure_by_material
    from xslope.plot_fem import (PORE_PRESSURE_CMAP, PORE_PRESSURE_LABEL,
                                 plot_fem_results, plot_pore_pressure)
    check("the default ramp is BGYR", PORE_PRESSURE_CMAP == "BGYR")
    for name, gid in (("piezo", "PIEZO"), ("seep", "PHREATIC")):
        _sd, fd = _model(name)
        fig, ax = plt.subplots()
        m = plot_pore_pressure(ax, fd, draw_cbar=False)
        check(f"{name}: dry ground is white",
              m is not None and mcolors.to_hex(m.cmap.get_under()) == "#ffffff")
        gids = {a.get_gid() for a in ax.get_children()}
        check(f"{name}: the water table is drawn ({gid})", gid in gids,
              str(sorted(g for g in gids if g)))
        plt.close(fig)
    _sd, fd = _model("mixed")
    fig = plt.figure()
    with contextlib.redirect_stdout(io.StringIO()):
        plot_fem_results(fd, {}, plot_type=["pore_pressure"], fig=fig)
    titles = [a.get_title() for a in fig.axes]
    check("plot_fem_results draws the pore_pressure type under the view's name",
          PORE_PRESSURE_LABEL in titles, str(titles))
    fig.canvas.draw()
    bars = [a for a in fig.axes
            if any(t.get_gid() == "PORE_PRESSURE_DRY" for t in a.texts)] or \
        [a for a in fig.axes if a.get_label() == "<colorbar>"]
    if bars:
        _check_dry_label(fig, bars[0], "plot_fem_results")
    else:
        check("plot_fem_results: the pore pressure has a color bar", False)
    plt.close(fig)

    # The FEM · Mesh drawing: plot_fem_data with the pore pressure in place of
    # the material colors.
    from xslope.plot_fem import plot_fem_data
    _sd, fd = _model("piezo")
    top = max(float(p["u"].max()) for p in pore_pressure_by_material(fd))
    for interval in (None, 25.0):
        fig = plt.figure(figsize=(9.6, 6.9), dpi=100)
        with contextlib.redirect_stdout(io.StringIO()):
            plot_fem_data(fd, pore_pressure=True, pp_interval=interval, fig=fig)
        fig.canvas.draw()
        ax, others = fig.axes[0], fig.axes[1:]
        check(f"plot_fem_data (interval {interval}): titled for the pore pressure",
              ax.get_title().startswith("FEM Mesh with Pore Pressure"),
              ax.get_title())
        cax = others[0] if others else None
        tall = (cax is not None and abs(cax.get_position().height
                                        - ax.get_position().height) < 0.02)
        check(f"plot_fem_data (interval {interval}): one color bar, as tall as "
              f"the plot", len(others) == 1 and tall,
              f"{len(others)} extra axes")
        if cax is not None:
            lo, hi = cax.get_ylim()
            tol = 1e-6 * (hi - lo)
            ticks = [t for t in cax.get_yticks() if lo - tol <= t <= hi + tol]
            check(f"plot_fem_data (interval {interval}): no color bar tick "
                  f"past the largest pressure ({top:.1f})",
                  list(cax.get_yticks()) == ticks and max(ticks) <= top + 1e-6,
                  str(list(cax.get_yticks())))
        if cax is not None:
            _check_dry_label(fig, cax, f"plot_fem_data (interval {interval})")
        cs = [c for c in ax.collections if c.get_gid() == "PORE_PRESSURE_CONTOURS"]
        if interval is not None:
            levels = list(cs[0].levels) if cs else []
            check("the contour interval sets the levels at its multiples, up "
                  "past the largest pressure",
                  bool(levels) and all(abs(v / interval - round(v / interval))
                                       < 1e-6 for v in levels[1:])
                  and levels[-1] >= top, str(levels[:6]))
        plt.close(fig)
    fig = plt.figure()
    with contextlib.redirect_stdout(io.StringIO()):
        plot_fem_data(fd, pore_pressure=True, fig=fig,
                      note="No seepage solution yet for clay.")
    check("a note is the title's second line",
          fig.axes[0].get_title().endswith("\nNo seepage solution yet for clay."))
    plt.close(fig)


def check_studio_panel():
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        print("  [SKIP] Studio panel: PySide6 is not installed")
        return
    app = QApplication.instance() or QApplication([])  # noqa: F841
    from studio.display_panels import (FEM_PLOT_TYPES, FeDataDisplayPanel,
                                       FemResultsDisplayPanel)
    check("the FEM · Solution view does not offer the pore pressure, an input",
          "pore_pressure" not in dict(FEM_PLOT_TYPES)
          and FemResultsDisplayPanel().plot_type.findData("pore_pressure") < 0)
    panel = FeDataDisplayPanel(include_bc_symbol=True, include_pore_pressure=True)
    opts = panel.options()
    controls = (panel.pp_cmap, panel.pp_interval, panel.water_table)
    check("FEM · Mesh: Pore pressure off at first, its controls dormant",
          opts["pore_pressure"] is False and not any(w.isEnabled() for w in controls))
    panel.pore_pressure.setChecked(True)
    opts = panel.options()
    check("ticked: BGYR, Auto interval, water table on, the controls live",
          opts["pore_pressure"] is True and opts["pp_cmap"] == "BGYR"
          and opts["pp_interval"] is None and opts["show_water_table"] is True
          and all(w.isEnabled() for w in controls)
          and not panel.alpha.isEnabled())
    panel.pp_interval.setValue(20.0)
    panel.pp_cmap.setCurrentIndex(panel.pp_cmap.findData("turbo"))
    panel.water_table.setChecked(False)
    opts = panel.options()
    check("and its options carry the interval, the ramp and the water table",
          opts["pp_interval"] == 20.0 and opts["pp_cmap"] == "turbo"
          and opts["show_water_table"] is False)
    panel.set_pore_pressure_available(False)
    check("no material takes a pore pressure: the box and its controls dimmed, "
          "the option off, the tick kept",
          not panel.pore_pressure.isEnabled()
          and not any(w.isEnabled() for w in controls)
          and panel.options()["pore_pressure"] is False
          and panel.pore_pressure.isChecked() and panel.alpha.isEnabled())
    panel.set_pore_pressure_available(True)
    check("and live again when one does",
          panel.pore_pressure.isEnabled() and panel.options()["pore_pressure"] is True)
    seep = FeDataDisplayPanel()
    check("Seep · Mesh has no pore pressure box (the seepage answer is the "
          "solution)", seep.pore_pressure is None
          and "pore_pressure" not in seep.options())


def run():
    """Every check; returns the list of failures (empty = pass), the entry point
    run_tests.py's module checks call."""
    del FAILURES[:]
    for fn in (check_solver_values, check_elements_the_water_table_cuts,
               check_one_field_per_material, check_water_table, check_plot,
               check_studio_panel):
        try:
            fn()
        except Exception as exc:                              # noqa: BLE001
            import traceback
            traceback.print_exc()
            check(f"{fn.__name__} ran", False, repr(exc))
    return list(FAILURES)


def main():
    print("FEM pore-pressure view:")
    run()
    if FAILURES:
        print(f"\n{len(FAILURES)} FAILURE(S):")
        for name in FAILURES:
            print(f"  - {name}")
        raise SystemExit(1)
    print("\nAll pore-pressure checks passed.")


if __name__ == "__main__":
    main()
