"""Bond and end capacity act only in the ground.

A reinforcement bar drawn past the ground surface -- a nail head standing proud of
the face -- develops its pullout, and carries its face plate, only from where it
enters the ground. The checks hold both engines to that:

  1. LEM, constant-rate law: at a slip surface crossing near the face, the tension
     a protruding nail develops equals the tension of the same nail trimmed at the
     ground, and so does the factor of safety. (It used to count bond along the
     metre in the air, and reached Tmax there.)
  2. LEM, overburden law (Adhesion/Delta): the same, to the profile's sampling.
     No adhesion acts on the bar in the air.
  3. A bar wholly in the ground, or ending on the face to round-off, is unchanged.
  4. A bar that leaves the ground and enters it again counts only the stretches in
     the ground; the finite element mesh refuses it with a message.
  5. FEM: the protruding nail meshes (it used to be refused as outside the domain),
     as the stretch in the ground, and every bar element's capacity equals the
     trimmed nail's.
  6. SLOPE/W's "Reinforcement with Soil Nails" analysis 3, whose nails stand
     0.1 to 0.4 m proud of the face with no plate, against SLOPE/W's factor of
     safety on its critical circle (skipped when SLOPE/W's examples are absent).
"""
import contextlib
import io
import math
import os
import sys
import tempfile
import zipfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

GSZ_DOWNLOADS = os.path.expanduser("~/python_projects/vendor_files/geostudio_downloads")
SLOPEW_EXAMPLES_ZIP = "2025.2 SLOPEW Examples.zip"

#: The nail: drawn from (19.6, 12), 1 m out in the air past a face that runs from
#: (20, 5) to (18, 15), to (10, 10) in the slope.
NAIL = ((19.6, 12.0), (10.0, 10.0))
FACE = ((20.0, 5.0), (18.0, 15.0))
#: A circle that crosses the nail about 1.6 m inside the face, where the face end
#: governs.
CIRCLE = {"Xo": 26.0, "Yo": 20.0, "R": 12.41, "Depth": None}


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _entry():
    from shapely.geometry import LineString
    p = LineString(NAIL).intersection(LineString(FACE))
    return (p.x, p.y)


def _model(bar, law, ground=None):
    from shapely.geometry import Polygon
    from xslope.fileio import (build_ground_surface_from_polygons,
                               attach_reinforce_pullout, build_reinforce_lines)
    from xslope.geostudio import _blank_material
    ring = ground or [(0, 0), (40, 0), (40, 5), (20, 5), (18, 15), (0, 15)]
    polys = [{"mat_id": 0, "polygon": Polygon(ring)}]
    gs, dom = build_ground_surface_from_polygons(polys)
    mat = dict(_blank_material("soil"), option="mc", gamma=18.0, c=5.0, phi=30.0,
               u="none", E=1e5, nu=0.3)
    ob = law == "overburden"
    r = {"x1": bar[0][0], "y1": bar[0][1], "x2": bar[1][0], "y2": bar[1][1],
         "t_max": 100.0, "t_res": float("nan"), "lp1": 3.0, "lp2": 3.0,
         "tend1": 20.0, "tend2": 0.0, "E": 2e8, "area": 1e-3, "spacing": 1.0,
         "label": "nail", "type": "nail", "dir": "axial", "appl": "active",
         "adhesion": 10.0 if ob else float("nan"),
         "delta": 5.0 if ob else float("nan")}
    sd = {"polygons": polys, "materials": [mat], "gamma_water": 9.81,
          "ground_surface": gs, "domain_polygon": dom, "piezo_line": [],
          "piezo_line2": [], "k_seismic": 0.0, "k_vertical": 0.0,
          "tcrack_depth": 0.0, "tcrack_water": 0.0, "dloads": [], "dloads2": [],
          "line_loads": [], "pile_lines": [], "reinforcement_lines": [r],
          "water_loads": "manual"}
    sd["reinforce_lines"] = build_reinforce_lines(sd["reinforcement_lines"])
    attach_reinforce_pullout(sd)
    return sd


def _crossing(sd):
    """(T at the crossing, factor of safety) on CIRCLE."""
    from xslope.slice import generate_slices
    from xslope.solve import spencer
    ok, res = _quiet(generate_slices, sd, circle=dict(CIRCLE), num_slices=30,
                     debug=False, check_inputs=False)
    if not ok:
        raise RuntimeError(f"the check circle did not slice: {res}")
    df = res[0]
    cr = df.attrs.get("reinf_crossings") or []
    ok, out = _quiet(spencer, df)
    return (cr[0]["T"] if cr else None), (out["FS"] if ok else None)


def check_lem():
    fails = []
    for law, rtol in (("constant", 1e-9), ("overburden", 1e-4)):
        t_p, fs_p = _crossing(_model(NAIL, law))
        t_t, fs_t = _crossing(_model((_entry(), NAIL[1]), law))
        if t_p is None or abs(t_p - t_t) > rtol * t_t or abs(fs_p - fs_t) > rtol * fs_t:
            fails.append(f"{law} law: a nail 1 m proud of the face develops {t_p} at "
                         f"the crossing (FS {fs_p}); trimmed at the ground it "
                         f"develops {t_t} (FS {fs_t})")
    # The hand number for the constant-rate law: Tend 20 plus 100/3 per metre over
    # the ground between the face and the crossing.
    from shapely.geometry import LineString, Point
    sd = _model(NAIL, "constant")
    t_p, _fs = _crossing(sd)
    from xslope.slice import generate_slices
    ok, res = _quiet(generate_slices, sd, circle=dict(CIRCLE), num_slices=30,
                     debug=False, check_inputs=False)
    c = res[0].attrs["reinf_crossings"][0]
    d = Point(c["x"], c["y"]).distance(Point(_entry()))
    if abs(t_p - (20.0 + 100.0 * d / 3.0)) > 1e-9 * 100.0:
        fails.append(f"constant law: {t_p} at the crossing, not Tend + Tmax x "
                     f"(ground between face and crossing) / Lp = "
                     f"{20.0 + 100.0 * d / 3.0}")
    return fails


def check_unchanged():
    fails = []
    try:
        from xslope.fileio import reinforce_embedment
    except ImportError:
        return ["the engine has no reinforce_embedment: bond outside the ground is "
                "not handled"]
    sd = _model((_entry(), NAIL[1]), "constant")
    if sd["reinforcement_lines"][0].get("_embed") is not None:
        fails.append("a bar drawn to end on the face was treated as partly outside "
                     "the ground")
    gs = sd["ground_surface"]
    (x1, y1), (x2, y2) = _entry(), NAIL[1]
    if reinforce_embedment(x1 + 1e-13, y1, x2, y2, gs) is not None:
        fails.append("a bar ending 1e-13 past the face was treated as protruding")
    if reinforce_embedment(15.0, 12.0, 5.0, 9.0, gs) is not None:
        fails.append("a bar wholly in the ground has an embedment record")
    # Wholly buried: the crossing tension is the classical envelope, by hand.
    from xslope.fileio import reinforce_available_tension
    t = reinforce_available_tension(1.0, 9.0, 100.0, 3.0, 3.0, 20.0, 0.0)
    if abs(t - (20.0 + 100.0 / 3.0)) > 1e-12:
        fails.append(f"the envelope of a buried bar changed: {t}")
    return fails


def check_two_entries():
    """A bar across a trench: in the ground 2 to 8.5, in the air 8.5 to 11.5, in
    the ground again 11.5 to 18."""
    fails = []
    try:
        from xslope.fileio import reinforce_embedment, reinforce_available_tension
    except ImportError:
        return ["the engine has no reinforce_embedment"]
    ring = [(0, 0), (20, 0), (20, 14), (12, 14), (11, 10), (9, 10), (8, 14), (0, 14)]
    sd = _model(((2.0, 12.0), (18.0, 12.0)), "constant", ground=ring)
    e = sd["reinforcement_lines"][0].get("_embed")
    if e is None or len(e.intervals) != 2 or abs(e.total - 13.0) > 1e-9:
        fails.append(f"a bar across a trench has embedment "
                     f"{None if e is None else e.intervals}, not 0-6.5 and 9.5-16")
    else:
        # 2 m from end 1, end 1 fully anchored: end 2 develops over the 11 m of
        # ground between, not the 14 m drawn. 100 x 11 / 20 = 55.
        t = reinforce_available_tension(2.0, 14.0, 100.0, 0.0, 20.0, 0.0, 0.0,
                                         embed=e)
        if abs(t - 55.0) > 1e-9:
            fails.append(f"across the trench the bar develops {t}, not 55 (the air "
                         f"over the trench carries no bond)")
    from xslope.mesh import extract_constraint_line_geometry, MeshInputError
    try:
        extract_constraint_line_geometry(sd)
        fails.append("the mesh took a bar that leaves the ground and comes back")
    except MeshInputError as exc:
        if "enters it again" not in str(exc):
            raise
    return fails


def check_fem():
    import numpy as np
    from xslope.mesh import (extract_constraint_line_geometry, get_material_polygons,
                             build_mesh_from_polygons)
    from xslope.fem import build_fem_data
    fails = []
    for law, rtol in (("constant", 1e-9), ("overburden", 1e-4)):
        got = {}
        for name, bar in (("protruding", NAIL), ("trimmed", (_entry(), NAIL[1]))):
            sd = _model(bar, law)
            try:
                lines, _nr, _np = extract_constraint_line_geometry(sd)
                polys = get_material_polygons(sd, reinf_lines=lines)
                mesh = _quiet(build_mesh_from_polygons, polys, 1.0,
                              element_type="tri6", lines=lines)
                fd = _quiet(build_fem_data, sd, mesh=mesh)
            except Exception as exc:
                fails.append(f"FEM, {law} law: the {name} nail did not mesh: {exc}")
                break
            got[name] = (lines[0], np.sort(np.asarray(fd["t_allow_by_1d_elem"])))
        if len(got) != 2:
            continue
        (lp, tp), (lt, tt) = got["protruding"], got["trimmed"]
        if np.abs(np.asarray(lp) - np.asarray(lt)).max() > 1e-9:
            fails.append(f"FEM, {law} law: the protruding nail was meshed as {lp}, "
                         f"not its stretch in the ground {lt}")
        elif len(tp) != len(tt) or np.abs(tp - tt).max() > rtol * 100.0:
            fails.append(f"FEM, {law} law: the bar elements' capacities differ from "
                         f"the trimmed nail's")
    return fails


def check_soil_nails():
    z = os.path.join(GSZ_DOWNLOADS, SLOPEW_EXAMPLES_ZIP)
    if not os.path.isfile(z):
        return []
    from xslope.geostudio import read_gsz, gsz_to_slope_data, read_gsz_results
    from xslope.slice import generate_slices
    from xslope.solve import spencer
    fails = []
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "nails.gsz")
        with open(p, "wb") as fh:
            fh.write(zipfile.ZipFile(z).read("SLOPE2D/Reinforcement with Soil Nails.gsz"))
        g = read_gsz(p)
        a = next(a for a in g["analyses"] if a["name"].startswith("3 "))
        sd, _cav = _quiet(gsz_to_slope_data, g, a["id"], critical_surface=False)
        row = min((r for r in read_gsz_results(g, a["name"]) if r["circular"]),
                  key=lambda r: r["fs"])
        got = None
        for eps in (0.0, -1e-6, 1e-6):
            c = {"Xo": row["xo"], "Yo": row["yo"], "R": row["r"] * (1 + eps),
                 "Depth": None}
            ok, res = _quiet(generate_slices, sd, circle=c, num_slices=30,
                             debug=False, check_inputs=False)
            if ok:
                ok2, out = _quiet(spencer, res[0])
                got = out["FS"] if ok2 else None
                break
        if got is None or abs(got / row["fs"] - 1.0) > 0.005:
            fails.append(f"SLOPE/W's Soil Nails, {a['name']}: XSLOPE {got} against "
                         f"SLOPE/W {row['fs']:.4f} on its critical circle; expected "
                         f"within 0.5%")
    return fails


CHECKS = [
    ("1-2. LEM: protruding = trimmed, both laws", check_lem),
    ("3. bars in the ground unchanged", check_unchanged),
    ("4. a bar across a trench", check_two_entries),
    ("5. FEM: protruding = trimmed, both laws", check_fem),
    ("6. SLOPE/W Soil Nails 3", check_soil_nails),
]


def run():
    """Every check; returns a list of failure strings (empty = pass)."""
    failures = []
    for name, fn in CHECKS:
        try:
            fs = fn()
        except Exception as exc:
            import traceback
            traceback.print_exc()
            fs = [f"{name} raised: {exc!r}"]
        print(f"  {name:44s} {'ok' if not fs else f'FAIL ({len(fs)})'}")
        failures += fs
    return failures


def main():
    print("reinforcement in the ground:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
