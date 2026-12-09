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
     ``pore_pressure`` plot type with the view's name as its title.

  5. STUDIO. The FEM results panel offers "Pore pressure" last, enables the
     color ramp on it, and keeps one ramp per contoured plot: the strain field
     opens in coolwarm and the pore pressure in BGYR, and a ramp picked on one
     survives a visit to the other.

The report side (the figure drawn once per run, its row and its sentence) is held
by report_check.py's test_fem_panels_mirror_the_fem_view.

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


def check_plot():
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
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
    plt.close(fig)


def check_studio_panel():
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        print("  [SKIP] Studio panel: PySide6 is not installed")
        return
    app = QApplication.instance() or QApplication([])  # noqa: F841
    from studio.display_panels import FEM_PLOT_TYPES, FemResultsDisplayPanel
    check("the FEM results view offers Pore pressure last",
          FEM_PLOT_TYPES[-1] == ("pore_pressure", "Pore pressure"))
    panel = FemResultsDisplayPanel()
    panel.plot_type.setCurrentIndex(panel.plot_type.findData("shear_strain"))
    check("the strain field opens in coolwarm",
          panel.cmap.currentData() == "coolwarm")
    panel.plot_type.setCurrentIndex(panel.plot_type.findData("pore_pressure"))
    check("the pore pressure opens in BGYR with the ramp enabled",
          panel.cmap.currentData() == "BGYR" and panel.cmap.isEnabled())
    check("and without the field-state switch, which it does not read",
          not panel.field_state.isEnabled())
    panel.cmap.setCurrentIndex(panel.cmap.findData("turbo"))
    panel.plot_type.setCurrentIndex(panel.plot_type.findData("shear_strain"))
    check("the strain field keeps its own ramp",
          panel.cmap.currentData() == "coolwarm")
    panel.plot_type.setCurrentIndex(panel.plot_type.findData("pore_pressure"))
    check("and the pore pressure keeps the one picked for it",
          panel.cmap.currentData() == "turbo"
          and panel.options()["cmap"] == "turbo")


def run():
    """Every check; returns the list of failures (empty = pass), the entry point
    run_tests.py's module checks call."""
    del FAILURES[:]
    for fn in (check_solver_values, check_one_field_per_material,
               check_water_table, check_plot, check_studio_panel):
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
