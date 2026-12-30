"""The limit equilibrium tension cutoff (xslope.tension_cutoff; main sheet, Tension
cutoff (LEM), template v30).

A. Off is inert: a model whose materials carry t_cut but whose cutoff is off cuts
   the slice table it always did (no t_cut column) and solves to the same factor of
   safety as with no t_cut at all.
B. On, against a crack drawn by hand: on the shipped tension-crack sample with its
   crack removed and t_cut = 0 on the embankment, the cutoff cracks the crest on both
   of the sample's circles, for every method. The crack is the one found by hand: a
   crack drawn at its depth gives the same factor of safety, the slice against it is
   not in tension beyond its cap, and a crack drawn 1% shallower leaves that slice in
   tension. A slice table that cannot be sliced again (read back from a pickle)
   keeps its crack at a slice edge, and a crack drawn by hand at that depth gives
   the same factor of safety (the slicer's crack geometry against the cutoff's
   removed slices: two code paths).
C. Slide2's Tutorial 29 (when the vendor file is on this machine): the import turns
   the cutoff on, and on the tutorial's critical surface, which rises steeply through
   the no-tension upper layer, Spencer gives the factor of safety of a dry crack
   drawn through that layer by hand, 0.791, with the crack at the bottom of the
   layer (x = 29.1, 8 deep).
D. Rapid drawdown with the cutoff on solves, its per-slice flags one per slice of
   the table it hands back.
E. The cutoff saves and loads on the current template, and a model with the cutoff
   on refuses to save into a version 29 template, which has no cell for it.
F. Preflight: a water-filled tension crack with the cutoff on is an error, and the
   cutoff on with every t_cut blank is a note.
G. Studio: Run LEM opens on the model's cutoff and hands back a change as a model
   input; the materials table tags t_cut LEM & FEM, and its help fits the strip.
H. A surface the method cannot solve uncracked: on LEM-1's embankment (phi = 0) with
   t_cut = 0, Spencer finds no solution on Bishop's critical cutoff circle with 0 to
   2 slices removed. The cutoff steps out to the shortest crack Spencer solves, grows
   it by the slices in tension to 6 slices, and places it inside the sixth: 5.14 deep,
   FS 1.106, the factor of safety of the same crack drawn by hand.
I. A surface the method solves only at a crack tension did not open: on the nailed
   wall of Slide2's verification problem 60 with t_cut = 0, the model's own surface
   cracks to clear the tension at its head, and the same surface with its toe point
   0.84 ft up the wall, which Spencer first solves at an 11 ft crack, past two nails,
   has no solution with the cutoff on, as it has none with the cutoff off.
J. The plots: a solved surface shows its crack as one vertical line from the slip
   surface to the ground, for a drawn crack and a cutoff crack alike, on the solution,
   the search results and the reliability results; none of them draws the crack depth
   line, which the inputs plot does; and a surface with no crack shows neither. The
   crack and its depth line share a color that the line of thrust does not have.
K. Studio's Tension crack display option on the LEM solution view is on by default,
   and switching it off takes the crack off the plot and out of its legend and leaves
   the slip surface as it was.
L. Aiming at the crack: on LEM-1's embankment the cutoff finds the crack that growing
   it slice by slice finds, for Bishop and Spencer, in fewer than half the solves. On
   three circles where Spencer has two solutions with one factor of safety, and some
   trial cracks land on the one whose uphill bases are in large false tension, it
   stops where the tension of the other ends. A circle that needs no crack gets none.
M. A circular search solves each circle once (a few centers it comes back to differ
   from the first by round-off alone, and are solved again).
N. In Studio, a change of the cutoff in Run LEM reaches the model when the run
   finishes. A run that is cancelled or fails leaves the model, its undo list and the
   results shown as they were, and a report still names the method those results were
   solved with; so it is with a change of the surface family. A run that finishes
   stores the change as one edit and drops the other limit equilibrium results, solved
   under the old setting; a finite element solution, and a reliability or parametric
   study made with it, stay. Running with the box as it was drops nothing.
O. A table whose inputs change after it is sliced: the crack is placed on a table with
   the new inputs. On LEM-1's embankment every trial k of a yield coefficient run, and
   Monte Carlo realizations at other strengths, give the factor of safety of a model
   sliced with those inputs. A table changed by hand keeps the change, with its crack
   at a slice edge.
P. Several methods on one slice table: on LEM-1's circle with t_cut = 0, each of the
   seven gives the factor of safety and the crack it gives on slices of its own, in any
   order, and in a sweep of every method on one surface. The method that opened the
   crack keeps it when it solves the table again, a method that finds no solution
   leaves the table alone, and inputs changed on a cracked table stay changed.
Q. A circle that only grazes the ground cuts no slices. With the cutoff on it gives
   the same empty slice table as with it off, and a Janbu search on Slide2 problem
   93 (geotextile wall), which tries such a circle, runs to its end.
R. Lowe and Corps on slices no moment method solves once they are cracked. On circles
   in Slide2 problems 99 and 70 and a GeoStudio slope their only other answers are 0.06
   to 0.10, where Bishop gives 1.8 to 3.0 before the crack. They find no solution
   there, and say what they rejected the low answer against. The three slides start
   under pools the check hides from the cutoff, as a pool entered by hand is.
S. Lowe and Corps are judged by the moment factor of safety on the slices they solved,
   not on slices the moment method cracked for itself. The tieback wall of Slide2
   problem 59 has no tension at its head: with t_cut = 0 both methods open no crack and
   give the factor of safety they give with the cutoff off, 0.573 and 0.592.
T. No crack under standing water. The crest of Slide2 problem 70 is under 30 ft of
   water, and there each of the seven methods gives with t_cut = 0 what it gives with
   the cutoff off. With the pool drawn down below the crest and the soil's cohesion
   raised, the crack opens in the dry ground and stops short of the waterline.
U. A crack depth the user enters follows the same rule. Preflight refuses one where the
   whole slope is under water (Slide2 problem 70), and allows one on Slide2 problem 97,
   a dam whose crest is dry. There a slide that starts under the pool, or whose crack
   would stand under it, gets no crack and no crack water: each method gives what it
   gives with no crack entered, and the Log says so. One that starts on the crest keeps
   its crack. The crest tension note suggests no crack under a pool.
"""

import contextlib
import copy
import functools
import io
import os
import sys
import tempfile

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

_KEY = os.path.join(_REPO, "docs", "lem", "files", "xslope_tension_KEY.xlsx")
_LEM1 = os.path.join(_REPO, "docs", "lem", "files", "xslope_simple_embankment.xlsx")
_VP59 = os.path.join(_REPO, "docs", "verification", "files", "rocscience", "vp059.xlsx")
_VP60 = os.path.join(_REPO, "docs", "verification", "files", "rocscience", "vp060.xlsx")
_VP93 = os.path.join(_REPO, "docs", "verification", "files", "rocscience", "vp093.xlsx")
_VP97 = os.path.join(_REPO, "docs", "verification", "files", "rocscience", "vp097.xlsx")
_VP99 = os.path.join(_REPO, "docs", "verification", "files", "rocscience", "vp099.xlsx")
_VP70 = os.path.join(_REPO, "docs", "verification", "files", "rocscience", "vp070a.xlsx")
_GS43 = os.path.join(_REPO, "docs", "verification", "files", "geostudio", "gs2_43.xlsx")
_RAPID = os.path.join(_REPO, "docs", "lem", "files", "xslope_earth_dam_rapid.xlsx")
_T29 = os.path.join(os.path.expanduser("~"), "python_projects", "vendor_files",
                    "rocscience_downloads", "work", "Slide2-Deprecated-Tutorials-v9027",
                    "Slide2 Deprecated Tutorials - v9027", "Model Files",
                    "Tutorial 29 Tensile Strength.slmd")


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _load(path):
    from xslope.fileio import load_slope_data
    return _quiet(load_slope_data, path)


def _slices(sd, circle=None, non_circ=None, num_slices=40):
    from xslope.slice import generate_slices
    ok, out = _quiet(generate_slices, sd, circle=circle, non_circ=non_circ,
                     num_slices=num_slices)
    if not ok:
        raise RuntimeError(str(out))
    return out


def _uncracked(sd):
    sd = copy.deepcopy(sd)
    sd["tcrack_depth"] = 0.0
    sd["tcrack_water"] = 0.0
    return sd


def check_off_inert(fails):
    from xslope import solve
    base = _uncracked(_load(_KEY))
    capped = copy.deepcopy(base)
    capped["materials"][0]["t_cut"] = 0.0
    capped["tension_cutoff"] = False
    circle = base["circles"][0]
    df0, _ = _slices(base, circle)
    df1, _ = _slices(capped, circle)
    if "t_cut" in df1.columns:
        fails.append("A: a model with the cutoff off cut a t_cut column")
    for m in ("spencer", "bishop", "mprice", "corps", "lowe"):
        ok0, r0 = getattr(solve, m)(df0.copy())
        ok1, r1 = getattr(solve, m)(df1.copy())
        if ok0 != ok1 or (ok0 and r0["FS"] != r1["FS"]):
            fails.append(f"A: {m} with t_cut set and the cutoff off gave "
                         f"{r1.get('FS') if ok1 else r1} against "
                         f"{r0.get('FS') if ok0 else r0}")
        if ok1 and "tension_cutoff" in r1:
            fails.append(f"A: {m} reported a tension cutoff with the cutoff off")


def check_hand_crack(fails):
    import numpy as np
    from xslope import solve
    base = _uncracked(_load(_KEY))
    on = copy.deepcopy(base)
    on["tension_cutoff"] = True
    on["materials"][0]["t_cut"] = 0.0
    for circle in base["circles"]:
        for m in ("spencer", "bishop", "mprice", "janbu", "corps", "lowe"):
            df, _ = _slices(on, circle)
            ok, r = getattr(solve, m)(df)
            if not ok:
                if m == "janbu":
                    continue       # Janbu finds no solution on the shallow circle
                fails.append(f"B: {m} on R = {circle['R']:g} failed with the cutoff: {r}")
                continue
            tc = r.get("tension_cutoff") or {}
            k = tc.get("slices_removed", 0)
            # The slice at the crack is the uphill one of what remains.
            rf = bool(df.attrs.get("slicer_right_facing"))
            j = 0 if rf else len(df) - 1
            side = (df["y_lt"].iat[j] - df["y_lb"].iat[j] if rf
                    else df["y_rt"].iat[j] - df["y_rb"].iat[j])
            if k <= 0 or abs(side - tc.get("depth", -1)) > 1e-6:
                fails.append(f"B: {m} on R = {circle['R']:g} removed {k} slices; the "
                             f"table's crack side is {side:.4g}, its record {tc}")
                continue
            if df.attrs.get("tension_cutoff") != tc:
                fails.append(f"B: {m}: the slice table does not carry the crack")
            sig = df["n_eff"].iat[j] / df["dl"].iat[j]
            if np.isfinite(df["t_cut"].iat[j]) and sig < -df["t_cut"].iat[j] - 1e-6:
                fails.append(f"B: {m}: the slice kept at the crack is in tension, "
                             f"sigma' = {sig:.4g}")
            for depth, fs in ((tc["depth"], r["FS"]), *_edge_crack(on, circle, m)):
                hand = copy.deepcopy(base)
                hand["tcrack_depth"] = depth
                dfh, _ = _slices(hand, circle)
                okh, rh = getattr(solve, m)(dfh)
                if not okh:
                    fails.append(f"B: {m}: the hand-drawn crack {depth:.4g} deep "
                                 f"found no solution: {rh}")
                elif abs(fs - rh["FS"]) > 1e-3 * rh["FS"]:
                    fails.append(f"B: {m} on R = {circle['R']:g}: cutoff "
                                 f"{fs:.4f}, hand-drawn crack {depth:.4g} deep "
                                 f"{rh['FS']:.4f}")
            # A crack 1% shallower leaves the slice against it in tension.
            shallow = copy.deepcopy(base)
            shallow["tcrack_depth"] = 0.99 * tc["depth"]
            dfs, _ = _slices(shallow, circle)
            from xslope.tension_cutoff import without_tension_cutoff
            oks, _rs = _quiet(without_tension_cutoff(getattr(solve, m)), dfs)
            if oks:
                js = 0 if rf else len(dfs) - 1
                if dfs["n_eff"].iat[js] / dfs["dl"].iat[js] >= -1e-6:
                    fails.append(f"B: {m} on R = {circle['R']:g}: a crack 1% shallower "
                                 f"than the cutoff's {tc['depth']:.4g} is clean too")


def _edge_crack(on, circle, m):
    """The cutoff's crack on a table that cannot be sliced again (a pickle round
    trip empties its re-slicer): [(depth, FS)], the crack at a slice edge, for
    Spencer alone; [] for the other methods."""
    import pickle
    from xslope import solve
    if m != "spencer":
        return []
    df, _ = _slices(on, circle)
    df = pickle.loads(pickle.dumps(df))
    n0 = len(df)
    ok, r = solve.spencer(df)
    tc = (r.get("tension_cutoff") or {}) if ok else {}
    k = tc.get("slices_removed", 0)
    if not ok or k <= 0 or len(df) != n0 - k:
        raise AssertionError(f"B: the slice-edge cutoff on a pickled table: {r if not ok else tc}")
    return [(tc["depth"], r["FS"])]


def check_tutorial_29(fails):
    if not os.path.isfile(_T29):
        return
    from xslope import solve
    from xslope.slide2 import read_slide2, slide2_to_slope_data
    sd, _notes = slide2_to_slope_data(read_slide2(_T29), 0)
    if sd.get("tension_cutoff") is not True:
        fails.append("C: Tutorial 29's import left the tension cutoff off")
        return
    # The tutorial's critical surface, traced from its figure: through the middle
    # layer, then up through the upper layer to the crest.
    pts = [(7.1, 8), (11.9, 4.4), (17.1, 3.0), (22.2, 3.1), (26.6, 4.4), (29.1, 8),
           (33, 16)]
    nc = [{"X": x, "Y": y, "Movement": None} for x, y in pts]
    df, _ = _slices(sd, non_circ=nc, num_slices=60)
    ok, r = solve.spencer(df)
    hand = copy.deepcopy(sd)
    hand["tension_cutoff"] = False
    hand["tcrack_depth"] = 7.99        # just above the toe: through the upper layer
    dfh, _ = _slices(hand, non_circ=nc, num_slices=60)
    okh, rh = solve.spencer(dfh)
    if not (ok and okh):
        fails.append(f"C: Tutorial 29: cutoff {r if not ok else 'ok'}, hand crack "
                     f"{rh if not okh else 'ok'}")
        return
    tc = r["tension_cutoff"]
    if abs(tc.get("x", 0) - 29.1) > 0.02 or abs(tc.get("depth", 0) - 8.0) > 0.02:
        fails.append(f"C: Tutorial 29's crack is {tc}, not at x = 29.1, 8 deep")
    if abs(r["FS"] - rh["FS"]) > 1e-3 or abs(r["FS"] - 0.791) > 0.0015:
        fails.append(f"C: Tutorial 29: cutoff {r['FS']:.4f}, hand crack {rh['FS']:.4f}, "
                     f"expected 0.791")


def check_rapid(fails):
    from xslope import solve
    sd = _load(_RAPID)
    sd["tension_cutoff"] = True
    if not any(m.get("t_cut") is not None for m in sd["materials"]):
        fails.append("D: the rapid drawdown sample has no t_cut to cap")
        return
    circle = sd["circles"][0]
    from xslope.slice import generate_slices
    ok, out = _quiet(generate_slices, sd, circle=circle, num_slices=40, rapid=True)
    if not ok:
        fails.append(f"D: rapid drawdown slices: {out}")
        return
    df = out[0]
    r = _quiet(solve.solve_selected, "spencer", df, rapid=True)
    if not isinstance(r, dict):
        fails.append(f"D: rapid drawdown with the cutoff failed: {r}")
        return
    for key in ("rapid_low_k", "stage2_fallback", "stage3_drained"):
        if len(r.get(key) or []) != len(df):
            fails.append(f"D: rapid drawdown's {key} has {len(r.get(key) or [])} "
                         f"entries for {len(df)} slices")


def check_save_load(fails):
    from xslope.fileio import save_slope_data_to_xlsx
    sd = _load(_KEY)
    sd["tension_cutoff"] = True
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "cutoff.xlsx")
        save_slope_data_to_xlsx(sd, out)
        back = _load(out)
        if back.get("tension_cutoff") is not True:
            fails.append(f"E: the cutoff saved on read back as "
                         f"{back.get('tension_cutoff')!r}")
        sd["tension_cutoff"] = False
        save_slope_data_to_xlsx(sd, out)
        if _load(out).get("tension_cutoff") is not False:
            fails.append("E: the cutoff saved off did not read back off")
        sd["tension_cutoff"] = True
        old = os.path.join(_REPO, "docs", "inputs", "input_template_v29.xlsx")
        try:
            save_slope_data_to_xlsx(sd, os.path.join(tmp, "v29.xlsx"), template=old)
            fails.append("E: a model with the cutoff on saved into a v29 template")
        except ValueError as e:
            if "Tension cutoff" not in str(e):
                fails.append(f"E: the v29 refusal does not name the cell: {e}")


def check_preflight(fails):
    from xslope.preflight import preflight
    sd = _load(_KEY)                       # its crack is full of water
    sd["tension_cutoff"] = True
    sd["materials"][0]["t_cut"] = 0.0
    rep = preflight(sd, "lem", {"method": "spencer"})
    if not any(f.rule_id == "crack.water_with_tension_cutoff" for f in rep.errors):
        fails.append("F: a water-filled crack with the cutoff on was not refused")
    dry = _uncracked(sd)
    rep = preflight(dry, "lem", {"method": "spencer"})
    if any(f.rule_id == "crack.water_with_tension_cutoff" for f in rep):
        fails.append("F: a model with no crack was refused for its crack water")
    blank = copy.deepcopy(dry)
    for m in blank["materials"]:
        m["t_cut"] = None
    rep = preflight(blank, "lem", {"method": "spencer"})
    if not any(f.rule_id == "lem.tension_cutoff_inert" for f in rep.infos):
        fails.append("F: the cutoff on with every t_cut blank raised no note")
    rep = preflight(dry, "lem", {"method": "spencer"})
    if any(f.rule_id == "lem.tension_cutoff_inert" for f in rep):
        fails.append("F: the inert-cutoff note fired on a model with a t_cut")


def check_studio(fails):
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    QApplication.instance() or QApplication([])
    from tools.studio_settings import redirected
    with tempfile.TemporaryDirectory() as tmp, redirected(tmp):
        from studio.dialogs import RunLemDialog
        from studio.editors import MATERIALS_HELP
        sd = _load(_KEY)
        sd["tension_cutoff"] = None
        dlg = RunLemDialog(None, defaults={}, slope_data=sd)
        if dlg.tension_cutoff.isChecked():
            fails.append("G: Run LEM opened with the cutoff on for a model without it")
        if dlg.model_inputs() != {"tension_cutoff": None}:
            fails.append(f"G: an untouched box changed the model: {dlg.model_inputs()}")
        dlg.tension_cutoff.setChecked(True)
        if dlg.model_inputs() != {"tension_cutoff": True}:
            fails.append(f"G: ticking the box handed back {dlg.model_inputs()}")
        if dlg.options().get("tension_cutoff") is not True:
            fails.append("G: the run options do not carry the cutoff")
        dlg.deleteLater()
        sd["tension_cutoff"] = True
        dlg = RunLemDialog(None, defaults={}, slope_data=sd)
        if not dlg.tension_cutoff.isChecked():
            fails.append("G: Run LEM opened with the cutoff off for a model with it on")
        # The sample's crack holds water, which the cutoff refuses: the model checks and
        # the Run button follow the box, whichever way the model has it.
        for stored in (True, False):
            sd["tension_cutoff"] = stored
            d = RunLemDialog(None, defaults={}, slope_data=sd)
            for ticked in (stored, not stored, stored):
                d.tension_cutoff.setChecked(ticked)
                refused = [f.rule_id for f in d.preflight.report.errors]
                if (("crack.water_with_tension_cutoff" in refused) != ticked
                        or d._ok.isEnabled() == ticked):
                    fails.append(f"G: a model with the cutoff {stored} and the box "
                                 f"{ticked}: the checks refuse {refused} and Run is "
                                 f"{'on' if d._ok.isEnabled() else 'off'}")
            d.deleteLater()
        dlg.deleteLater()
        if len(MATERIALS_HELP["t_cut"]) > 393:
            fails.append(f"G: t_cut's help is {len(MATERIALS_HELP['t_cut'])} characters; "
                         f"the strip holds 393")
        from studio import editors
        fields = [f for f in editors.MaterialsEditor.FIELDS if f.key == "t_cut"]
        if [f.color_tag for f in fields] != ["both"]:
            fails.append(f"G: the materials table tags t_cut "
                         f"{[f.color_tag for f in fields]}, not LEM & FEM")


def check_unsolved_uncracked(fails):
    from xslope import solve
    from xslope.tension_cutoff import without_tension_cutoff
    base = _uncracked(_load(_LEM1))
    base["tcrack_surface"] = None
    # Bishop's critical circle with the cutoff on (its search, t_cut = 0).
    circle = {"Xo": 5.753125, "Yo": 27.784375, "Depth": 0.0, "R": 27.784375}
    df0, _ = _slices(base, circle)
    ok0, _r0 = _quiet(without_tension_cutoff(solve.spencer), df0)
    if ok0:
        fails.append("H: Spencer now solves the uncracked circle; the check no "
                     "longer reaches the failed-solve path")
    on = copy.deepcopy(base)
    on["tension_cutoff"] = True
    for m in on["materials"]:
        m["t_cut"] = 0.0
    df, _ = _slices(on, circle)
    ok, r = _quiet(solve.spencer, df)
    if not ok:
        fails.append(f"H: Spencer with the cutoff failed: {r}")
        return
    tc = r.get("tension_cutoff") or {}
    if (tc.get("slices_removed") != 6 or abs(r["FS"] - 1.106) > 0.002
            or abs(tc.get("depth", 0) - 5.14) > 0.02):
        fails.append(f"H: Spencer with the cutoff removed {tc.get('slices_removed')} "
                     f"slices, a crack {tc.get('depth', 0):.4g} deep, FS {r['FS']:.4f}; "
                     f"expected 6, 5.14 and 1.106")
        return
    hand = copy.deepcopy(base)
    hand["tcrack_depth"] = tc["depth"]
    dfh, _ = _slices(hand, circle)
    okh, rh = _quiet(solve.spencer, dfh)
    if not okh or abs(r["FS"] - rh["FS"]) > 1e-3 * rh["FS"]:
        fails.append(f"H: the hand-drawn crack {tc['depth']:.4g} deep gives "
                     f"{rh['FS'] if okh else rh}, the cutoff {r['FS']:.4f}")


def check_crack_needs_tension(fails):
    from xslope import solve
    on = _uncracked(_load(_VP60))
    on["tcrack_surface"] = None
    on["tension_cutoff"] = True
    for m in on["materials"]:
        m["t_cut"] = 0.0
    surface = [dict(p) for p in on["non_circ"]]
    df, _ = _slices(on, non_circ=surface)
    ok, r = _quiet(solve.spencer, df)
    depth = (r.get("tension_cutoff") or {}).get("depth", 0) if ok else 0
    if not ok or not 0 < depth < 4:
        fails.append(f"I: the wall's own surface should crack above its top nail; "
                     f"got {f'a crack {depth:.4g} deep' if ok else r}")
    surface[0] = dict(surface[0], Y=0.84)
    df, _ = _slices(on, non_circ=surface)
    n = len(df)
    ok, r = _quiet(solve.spencer, df)
    if ok:
        fails.append(f"I: the surface with its toe up the wall solved with a crack "
                     f"{(r.get('tension_cutoff') or {}).get('depth')} deep, FS {r['FS']:.4f}")
    elif len(df) != n:
        fails.append("I: a surface with no solution lost slices from its table")


def check_plots(fails):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import to_hex
    from matplotlib.figure import Figure
    from shapely.geometry import LineString
    from xslope import plot, solve
    base = _uncracked(_load(_LEM1))
    circle = dict(base["circles"][0])

    def cracks(fn, *a, **k):
        fig = Figure(figsize=(9, 5))
        FigureCanvasAgg(fig)
        _quiet(fn, *a, fig=fig, **k)
        return [(ln.get_label(), [float(v) for v in ln.get_xdata()],
                 [float(v) for v in ln.get_ydata()])
                for ln in fig.axes[0].lines if ln.get_gid() == "TENSION_CRACK"]

    for name, depth, cutoff in (("no crack", 0.0, False), ("a drawn crack", 8.0, False),
                                ("the cutoff", 0.0, True)):
        sd = copy.deepcopy(base)
        sd["tcrack_depth"] = depth
        sd["tcrack_surface"] = LineString(
            [(x, y - depth) for x, y in sd["ground_surface"].coords]) if depth else None
        sd["tension_cutoff"] = cutoff
        for m in sd["materials"]:
            m["t_cut"] = 0.0
        df, surface = _slices(sd, circle=circle)
        ok, r = _quiet(solve.bishop, df)
        if not ok:
            fails.append(f"J: Bishop does not solve LEM-1's circle with {name}: {r}")
            continue
        found = dict(FS=r["FS"], Xo=circle["Xo"], Yo=circle["Yo"], slices=df,
                     failure_surface=surface)
        rel = dict(fs_cache=[dict(name="MLV", result=found)], F_MLV=r["FS"], sigma_F=0.1,
                   COV_F=0.1, reliability=0.9, prob_failure=0.1)
        drawn = {
            "solution": cracks(plot.plot_solution, sd, df, surface, r),
            "circular search": cracks(plot.plot_circular_search_results, sd, [found]),
            "non-circular search": cracks(plot.plot_noncircular_search_results, sd, [found]),
            "reliability": cracks(plot.plot_reliability_results, sd, rel)}
        want = depth or (r.get("tension_cutoff") or {}).get("depth", 0.0)
        if cutoff and not want > 0:
            fails.append("J: the cutoff opens no crack on LEM-1's circle, so its plots "
                         "prove nothing")
        for view, lines in drawn.items():
            if not want:
                if lines:
                    fails.append(f"J: the {view} plot with {name} draws {lines}")
                continue
            if [ln[0] for ln in lines] != ["Tension Crack"]:
                fails.append(f"J: the {view} plot with {name} draws "
                             f"{[ln[0] for ln in lines]}, not its crack alone")
                continue
            _l, (x0, x1), (y0, y1) = lines[0]
            top = float(sd["ground_surface"].interpolate(sd["ground_surface"].project(
                LineString([(x0, -1e3), (x0, 1e3)]).intersection(sd["ground_surface"]))).y)
            if x0 != x1 or abs(y1 - top) > 1e-6 or abs(y1 - y0 - want) > 1e-6:
                fails.append(f"J: the {view} plot with {name} draws its crack from "
                             f"({x0:g}, {y0:g}) to ({x1:g}, {y1:g}); it is {want:g} deep "
                             f"below the ground at {top:g}")
        inputs = [ln[0] for ln in cracks(plot.plot_inputs, sd, mode="lem")]
        if inputs != (["Tension Crack Depth"] if depth else []):
            fails.append(f"J: the inputs plot with {name} draws {inputs}")
        if depth:
            ok, r = _quiet(solve.spencer, df)
            shown = {}
            for fn, a, k in ((plot.plot_solution, (sd, df, surface, r), {}),
                             (plot.plot_inputs, (sd,), dict(mode="lem"))):
                fig = Figure(figsize=(9, 5))
                FigureCanvasAgg(fig)
                _quiet(fn, *a, fig=fig, **k)
                shown.update({ln.get_label(): to_hex(ln.get_color())
                              for ln in fig.axes[0].lines})
            crack, line, thrust = (shown.get(t) for t in (
                "Tension Crack", "Tension Crack Depth", "Line of Thrust"))
            if not (crack and thrust) or crack == thrust or crack != line:
                fails.append(f"J: the crack is drawn in {crack}, its depth line on the "
                             f"inputs plot in {line}, and the line of thrust in {thrust}")


def check_display_option(fails):
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    QApplication.instance() or QApplication([])
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from tools.studio_settings import redirected
    from xslope import solve
    sd = _uncracked(_load(_LEM1))
    sd["tcrack_surface"] = None
    sd["tension_cutoff"] = True
    for m in sd["materials"]:
        m["t_cut"] = 0.0
    df, surface = _slices(sd, circle=dict(sd["circles"][0]))
    ok, r = _quiet(solve.bishop, df)
    if not ok:
        fails.append(f"K: Bishop does not solve LEM-1's circle with the cutoff: {r}")
        return
    with tempfile.TemporaryDirectory() as tmp, redirected(tmp):
        from studio.canvas import MplCanvas
        from studio.display_panels import SolutionDisplayPanel
        panel, view = SolutionDisplayPanel(), MplCanvas()
        changes = []
        panel.changed.connect(lambda: changes.append(1))
        box = panel._boxes.get("tension_crack")
        if box is None or not box.isChecked():
            fails.append("K: the LEM solution view has no Tension crack option on by "
                         "default")
            return

        def drawn():
            view.render_solution(sd, df, surface, r, opts=panel.options())
            fig = Figure(figsize=(9, 5))
            FigureCanvasAgg(fig)
            _quiet(view._draw_fn, fig)
            ax = fig.axes[0]
            legend = [t.get_text() for lg in [ax.get_legend(), *fig.legends] if lg
                      for t in lg.get_texts()]
            return ([ln.get_label() for ln in ax.lines if ln.get_gid() == "TENSION_CRACK"],
                    [t for t in legend if "Crack" in t],
                    [ln.get_xydata().tolist() for ln in ax.lines
                     if ln.get_gid() == "FAILURE_SURFACE"])

        on = drawn()
        box.setChecked(False)
        off = drawn()
        if on[:2] != (["Tension Crack"], ["Tension Crack"]):
            fails.append(f"K: with the option on the plot and legend show {on[:2]}")
        if off[:2] != ([], []):
            fails.append(f"K: with the option off the plot and legend show {off[:2]}")
        if not on[2] or on[2] != off[2]:
            fails.append("K: switching the option changes the slip surface")
        if len(changes) != 1:
            fails.append(f"K: switching the option asked for {len(changes)} redraws")
        view.deleteLater()
        panel.deleteLater()


def check_aim(fails):
    from xslope import solve
    from xslope import tension_cutoff as tc
    sd = _uncracked(_load(_LEM1))
    sd["tcrack_surface"] = None
    sd["tension_cutoff"] = True
    for m in sd["materials"]:
        m["t_cut"] = 0.0

    def solved(method, circle, aim=True):
        """(factor of safety, crack depth, solves) on one circle; aim=False grows the
        crack slice by slice, as a surface that does not settle is solved."""
        raw, calls = tc.without_tension_cutoff(getattr(solve, method)), []

        @functools.wraps(raw)
        def counted(*a, **k):
            calls.append(1)
            return raw(*a, **k)
        trials = tc.AIM_TRIALS
        tc.AIM_TRIALS = trials if aim else 0
        try:
            df, _s = _slices(sd, circle=circle)
            ok, r = _quiet(tc.with_tension_cutoff(counted), df)
        finally:
            tc.AIM_TRIALS = trials
        if not ok:
            return None, None, len(calls)
        return r["FS"], (r.get("tension_cutoff") or {}).get("depth", 0.0), len(calls)

    circle = {"Xo": 5.753125, "Yo": 27.784375, "Depth": 0.0, "R": 27.784375}
    for method in ("bishop", "spencer"):
        fs, d, n = solved(method, circle)
        fs0, d0, n0 = solved(method, circle, aim=False)
        if None in (fs, fs0) or abs(fs - fs0) > 1e-6 or abs(d - d0) > 1e-6 or not d > 0:
            fails.append(f"L: {method} aims at a crack {d} deep, FS {fs}; grown slice by "
                         f"slice it is {d0} deep, FS {fs0}")
        if not n < 0.5 * n0:
            fails.append(f"L: {method} took {n} solves aiming at the crack and {n0} "
                         f"growing it")
    # Where the tension of the sensible solution ends, followed up from a deep crack by
    # seeding each solve with the one before it.
    for two, ends in (({"Xo": 8.287, "Yo": 51.419, "Depth": 7.651, "R": 43.768}, 1.097),
                      ({"Xo": -2.287, "Yo": 61.995, "Depth": 6.301, "R": 55.694}, 0.903),
                      ({"Xo": 5.867, "Yo": 47.164, "Depth": 5.977, "R": 41.187}, 1.529)):
        fs, d, _n = solved("spencer", two)
        if fs is None or abs(d - ends) > 0.02:
            fails.append(f"L: on the circle at ({two['Xo']}, {two['Yo']}), where Spencer has "
                         f"two solutions, the crack is {d} deep, FS {fs}; the tension ends "
                         f"at {ends}")
    flat = {"Xo": 9.35, "Yo": 61.038, "Depth": 15.829, "R": 45.209}
    fs, d, _n = solved("spencer", flat)
    if fs is None or d != 0.0:
        fails.append(f"L: a circle with no base tension came out with a crack {d} deep")


def check_solved_once(fails):
    from xslope import search, solve
    sd = _load(_LEM1)
    seen, real = [], solve.bishop

    def counted(df, *a, **k):
        seen.append((round(float(df["r"].iat[0]), 9) if "r" in df else None,
                     tuple(round(float(v), 9) for v in df["y_lb"]),
                     tuple(round(float(v), 9) for v in df["x_l"])))
        return real(df, *a, **k)
    solve.bishop = counted
    try:
        _quiet(search.circular_search, sd, "bishop")
    finally:
        solve.bishop = real
    if len(seen) < 50 or len(seen) > 1.05 * len(set(seen)):
        fails.append(f"M: the search solved {len(seen)} circles, {len(set(seen))} of them "
                     f"different")


def check_run_keeps_or_stores_its_inputs(fails):
    try:
        from PySide6.QtWidgets import QApplication, QMessageBox
    except ImportError:
        return
    import time
    from unittest.mock import patch
    import xslope.search as search
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QApplication.instance() or QApplication([])
    from tools.studio_settings import redirected
    with tempfile.TemporaryDirectory() as tmp, redirected(tmp):
        from studio.dialogs import RunLemDialog
        from studio.main_window import MainWindow
        w = MainWindow()

        def run(method, analysis, cutoff, surface="circular", how="finish"):
            def fill(dlg):
                for box, value in ((dlg.method, method), (dlg.analysis, analysis),
                                   (dlg.surface, surface)):
                    if box.findData(value) >= 0:
                        box.setCurrentIndex(box.findData(value))
                dlg.tension_cutoff.setChecked(cutoff)
                return True

            def refuse(*a, **k):
                raise search.AnalysisError("no solution")
            real = search.run_lem_analysis
            with patch.object(RunLemDialog, "exec", fill), \
                    patch.object(QMessageBox, "warning", lambda *a, **k: None), \
                    patch.object(search, "run_lem_analysis",
                                 refuse if how == "fail" else real):
                w.run_lem()
                if how == "cancel":
                    w._cancel_run()
                end = time.time() + 120
                while w._runner is not None and time.time() < end:
                    app.processEvents()
                    time.sleep(0.005)

        others = {"reliability": {"app_mode": "lem"}, "design": {"app_mode": "lem"},
                  "newmark": {}, "fem_solution": {}, "sensitivity": {"app_mode": "fem"}}
        try:
            _quiet(w.open_path, _LEM1)
            sd = w.doc.slope_data
            for m in sd["materials"]:
                m["t_cut"] = 0.0
            sd["non_circ"] = [{"X": x, "Y": y, "Movement": "Free"} for x, y in
                              ((0.0, 0.0), (12.0, 1.0), (24.0, 6.0), (37.0, 20.0))]
            _quiet(run, "spencer", "single_surface", False)
            first = w.doc.results.get("lem_solution")
            if not first:
                fails.append("N: Studio's first run on LEM-1 left no solution")
                return
            w.doc.results.update(others)
            keys = ("tension_cutoff", "circular", "surface_family")
            before = {k: w.doc.slope_data.get(k) for k in keys}
            edits = w.doc.undo_labels()
            for how, method, analysis, cutoff, surface in (
                    ("finish", "spencer", "single_surface", False, "circular"),
                    ("cancel", "bishop", "auto_search", True, "circular"),
                    ("fail", "bishop", "single_surface", True, "circular"),
                    ("cancel", "janbu", "auto_search", False, "noncircular")):
                _quiet(run, method, analysis, cutoff, surface, how)
                now = {k: w.doc.slope_data.get(k) for k in keys}
                told = f"a {how} run ({method}, {surface}, cutoff {cutoff})"
                if now != before or w.doc.undo_labels() != edits:
                    fails.append(f"N: {told} changed the model: {now}, edits "
                                 f"{w.doc.undo_labels()}")
                if how == "finish":
                    first = w.doc.results.get("lem_solution")
                if (w.doc.results.get("lem_solution") is not first
                        or not set(others) <= set(w.doc.results)):
                    fails.append(f"N: {told} dropped results: {sorted(w.doc.results)}")
                elif w.report_solutions()["lem"][0]["method"] != "spencer":
                    fails.append(f"N: after {told} a report calls the Spencer solution "
                                 f"{w.report_solutions()['lem'][0]['method']}")
            _quiet(run, "bishop", "single_surface", True)
            got = w.doc.results.get("lem_solution") or {}
            left = set(w.doc.results) & set(others)
            if (w.doc.slope_data.get("tension_cutoff") is not True
                    or w.doc.undo_labels() != ["Tension cutoff"] + list(edits)):
                fails.append(f"N: a finished run left the cutoff "
                             f"{w.doc.slope_data.get('tension_cutoff')}, edits "
                             f"{w.doc.undo_labels()}")
            if left != {"fem_solution", "sensitivity"}:
                fails.append(f"N: a finished run with the cutoff changed leaves "
                             f"{sorted(left)}")
            if not (got.get("results") or {}).get("tension_cutoff"):
                fails.append("N: the finished run did not solve with the cutoff on")
        finally:
            w.doc._dirty = False
            w.close()


def check_inputs_changed_after_slicing(fails):
    from xslope import solve
    from xslope.reliability import _fixed_surface_context
    from xslope.search import run_lem_analysis
    sd = _uncracked(_load(_LEM1))
    sd["tension_cutoff"] = True
    for m in sd["materials"]:
        m["phi"], m["t_cut"] = 5.0, 0.0
    circle = dict(sd["circles"][0])

    def fresh(**changes):
        """(FS, crack depth) of the model with these inputs, sliced and solved."""
        d = copy.deepcopy(sd)
        for m in d["materials"]:
            m.update({k: v for k, v in changes.items() if k in m})
        d.update({k: v for k, v in changes.items() if k not in d["materials"][0]})
        df, _ = _slices(d, circle=circle)
        ok, res = _quiet(solve.bishop, df)
        return (res["FS"], res["tension_cutoff"].get("depth", 0.0)) if ok else (None, 0.0)

    if not fresh()[1] > 0:
        fails.append("O: LEM-1's circle opens no crack, so it proves nothing")
        return
    found = _quiet(run_lem_analysis, {**sd, "k_seismic": 0.1, "k_vertical": 0.05}, "bishop",
                   analysis="single_surface", num_slices=40, ky=True)["yield"]
    for k, f in found["trace"]:
        want = fresh(k_seismic=k, k_vertical=0.5 * k)[0]
        if f is None or want is None or abs(f / want - 1) > 1e-9:
            fails.append(f"O: the yield coefficient run has F = {f} at k = {k:.4f}; the "
                         f"model with that k gives {want}")
            break
    ok, ev = _quiet(_fixed_surface_context, sd, "bishop", "Monte Carlo",
                    search=False)
    if not ok:
        fails.append(f"O: no Monte Carlo evaluator: {ev}")
        return
    for c in (400.0, 600.0):
        d = copy.deepcopy(sd)
        for m in d["materials"]:
            m["c"] = c
        got, want = _quiet(ev["evaluate"], d), fresh(c=c)[0]
        if got is None or abs(got / want - 1) > 1e-6:
            fails.append(f"O: a realization with c = {c:g} has FS {got}; the model with "
                         f"that c gives {want}")
    df, _ = _slices(sd, circle=circle)
    df["c"] = 400.0
    ok, res = _quiet(solve.bishop, df)
    want = fresh(c=400.0)[0]
    if not ok or abs(res["FS"] / want - 1) > 0.02 or set(df["c"]) != {400.0}:
        fails.append(f"O: a table given c = 400 by hand solves to {res}, with c "
                     f"{sorted(set(df['c']))} in the table; the model with that c gives "
                     f"{want}")


def check_each_method_starts_uncracked(fails):
    from xslope import solve
    from xslope.sensitivity import _run_lem_point
    sd = _uncracked(_load(_LEM1))
    sd["tension_cutoff"] = True
    for m in sd["materials"]:
        m["t_cut"] = 0.0
    circle = dict(sd["circles"][0])
    methods = ("oms", "bishop", "janbu", "corps", "lowe", "spencer", "mprice")

    def solved(method, df):
        ok, res = _quiet(getattr(solve, method), df)
        return ((float(res["FS"]), res["tension_cutoff"].get("depth", 0.0), len(df))
                if ok else (None, str(res), len(df)))

    alone = {m: solved(m, _slices(sd, circle=circle)[0]) for m in methods}
    if len({round(d, 2) for _f, d, _n in alone.values() if not isinstance(d, str)}) < 4:
        fails.append(f"P: the methods open the same crack, so the order proves nothing: {alone}")
    for order in (methods, methods[::-1], ("spencer",) + methods):
        df, _ = _slices(sd, circle=circle)
        for m in order:
            got = solved(m, df)
            if got != alone[m]:
                fails.append(f"P: {m} in the order {order} gives (FS, crack depth, slices) "
                             f"{got}; on slices of its own it gives {alone[m]}")
                break
    rows = _quiet(_run_lem_point, copy.deepcopy(sd), methods, False, 40)
    off = {x["method"]: x["fs"] for x in rows if x["fs"] != alone[x["method"]][0]}
    if off:
        fails.append(f"P: a sweep of every method on one surface gives {off}, not "
                     f"{ {m: alone[m][0] for m in off} }")
    # The same method again keeps its crack and its answer.
    df, _ = _slices(sd, circle=circle)
    first = solved("bishop", df)
    again = solved("bishop", df)
    if first[1:] != again[1:] or abs(first[0] - again[0]) > 1e-6:
        fails.append(f"P: Bishop solved again on its own table goes from {first} to {again}")
    # A method that finds no solution leaves the table, and the answer in it, alone.
    kept = df.copy()
    real = solve.lowe
    from xslope.tension_cutoff import with_tension_cutoff

    def lowe(slice_df):
        return False, "no solution"

    solve.lowe = with_tension_cutoff(lowe)
    try:
        ok, _res = _quiet(solve.lowe, df)
    finally:
        solve.lowe = real
    if ok or len(df) != len(kept) or not (df["n_eff"] == kept["n_eff"]).all():
        fails.append("P: a method that found no solution changed the table it was given")
    # Inputs changed on a cracked table stay changed for the next method.
    df["c"] = 400.0
    _quiet(solve.janbu, df)
    if set(df["c"]) != {400.0}:
        fails.append("P: the next method went back to the slices from before c was changed, "
                     f"with c {sorted(set(df['c']))}")


def check_circle_that_cuts_no_slices(fails):
    from xslope.search import circular_search
    from xslope.slice import generate_slices
    sd = _load(_VP93)
    circle = {"Xo": -10.946266165771487, "Yo": 25.21730639038086,
              "Depth": 3.3316075648498535, "R": 21.885698825531005}
    tables = {}
    for on in (False, True):
        sd["tension_cutoff"] = on
        ok, res = _quiet(generate_slices, sd, circle=circle, num_slices=40)
        tables[on] = len(res[0]) if ok else str(res)
    if tables[False] != 0:
        fails.append(f"Q: the circle was meant to cut no slices, but gave {tables[False]}")
    if tables[True] != tables[False]:
        fails.append(f"Q: a circle that cuts no slices gave {tables[True]} with the "
                     f"cutoff on, {tables[False]} with it off")
    sd["tension_cutoff"] = True
    cache = _quiet(circular_search, sd, "janbu")[0]
    if not cache or not cache[0]["FS"] > 0.0:
        fails.append("Q: the Janbu search with the cutoff on found no factor of safety")


def check_low_roots_on_cracked_slices(fails):
    from xslope import solve
    from xslope.tension_cutoff import MOMENT_BEFORE_CRACK, without_tension_cutoff
    named = False
    for name, path, m, circle in (
            ("Slide2 problem 99", _VP99, "lowe",
             {"Xo": 450.0, "Yo": 506.0, "R": 490.2, "Depth": 15.8}),
            ("Slide2 problem 70", _VP70, "lowe",
             {"Xo": 45.0, "Yo": 95.0, "R": 90.0, "Depth": 5.0}),
            ("GeoStudio slope 2_43", _GS43, "corps",
             {"Xo": 68.15, "Yo": 769.4, "R": 117.42, "Depth": 651.98})):
        sd = _uncracked(_load(path))
        sd["tension_cutoff"] = True
        for mat in sd["materials"]:
            mat["t_cut"] = 0.0
        df, _ = _slices(sd, circle)
        df.attrs["standing_water"] = []        # as where the pool is a load by hand
        ok, before = without_tension_cutoff(solve.bishop)(df.copy())
        if not ok:
            fails.append(f"R: Bishop was meant to solve {name} before its crack")
            continue
        ok, res = getattr(solve, m)(df)
        if ok and res["FS"] * solve.FE_MAX_BELOW_MOMENT < before["FS"]:
            fails.append(f"R: {m} on {name} gave {res['FS']:.3f} with the cutoff on, "
                         f"where Bishop gives {before['FS']:.3f} before the crack")
        elif ok:
            fails.append(f"R: {m} on {name} solved ({res['FS']:.3f}); the circle was "
                         "meant to have no solution with the cutoff on")
        else:
            named = named or "before its tension crack" in res
        if MOMENT_BEFORE_CRACK in df.attrs:
            fails.append(f"R: {m} left its moment factor of safety on {name}'s slices")
    if not named:
        fails.append("R: no message names the factor of safety before the crack")


def check_judged_on_its_own_slices(fails):
    from xslope import solve
    sd = _uncracked(_load(_VP59))
    for mat in sd["materials"]:
        mat["t_cut"] = 0.0
    for m in ("corps", "lowe"):
        fs = {}
        for on in (False, True):
            sd["tension_cutoff"] = on
            df, _ = _slices(sd, non_circ=sd["non_circ"])
            ok, res = getattr(solve, m)(df)
            if not ok:
                fails.append(f"S: {m} has no solution on Slide2 problem 59 with the "
                             f"cutoff {'on' if on else 'off'} ({res[:160]})")
                break
            fs[on] = res["FS"]
        else:
            if abs(fs[True] - fs[False]) > 1e-9:
                fails.append(f"S: {m} on Slide2 problem 59 gave {fs[True]:.3f} with the "
                             f"cutoff on, {fs[False]:.3f} with it off")
            if res["tension_cutoff"]["slices_removed"]:
                fails.append(f"S: {m} opened a crack on Slide2 problem 59, whose uphill "
                             "slice is not in tension")


def check_no_crack_under_water(fails):
    from xslope import solve
    circle = {"Xo": 47.6, "Yo": 95.3, "R": 82.2, "Depth": 13.1}
    methods = ("oms", "bishop", "janbu", "spencer", "corps", "lowe", "mprice")
    sd = _uncracked(_load(_VP70))
    for mat in sd["materials"]:
        mat["t_cut"] = 0.0
    in_tension = 0
    for m in methods:
        out = {}
        for on in (False, True):
            sd["tension_cutoff"] = on
            df, _ = _slices(sd, circle)
            out[on] = getattr(solve, m)(df)
        (ok0, r0), (ok1, r1) = out[False], out[True]
        if ok0 != ok1 or (ok0 and abs(r0["FS"] - r1["FS"]) > 1e-9):
            fails.append(f"T: {m} under the pool of Slide2 problem 70 gave "
                         f"{r1['FS'] if ok1 else r1} with the cutoff on, "
                         f"{r0['FS'] if ok0 else r0} with it off")
        elif ok1:
            in_tension += bool((df["n_eff"] < 0).any())
            if r1["tension_cutoff"]["slices_removed"]:
                fails.append(f"T: {m} opened a crack under the pool of Slide2 problem 70")
    if not in_tension:
        fails.append("T: no method had tension under the pool, so nothing was tested")

    pool = 44.7
    sd = _uncracked(_load(_VP70))
    sd["piezo_line"] = [(x, pool) for x, _y in sd["piezo_line"]]
    sd["tension_cutoff"] = True
    for mat in sd["materials"]:
        mat.update(t_cut=0.0, c=1000.0)
    for hidden in (False, True):
        df, _ = _slices(sd, {"Xo": 50.0, "Yo": 70.0, "R": 61.0, "Depth": 9.0})
        if hidden:
            df.attrs["standing_water"] = []
        ok, res = solve.bishop(df)
        crack = res["tension_cutoff"] if ok else {}
        if not crack.get("slices_removed"):
            fails.append("T: Bishop opened no crack in the dry crest above the pool "
                         f"({crack or res})")
        elif not hidden and crack["y_top"] < pool - 1e-6:
            fails.append(f"T: the crack stands at ground level {crack['y_top']:.2f}, "
                         f"under a pool at {pool}")
        elif hidden and crack["y_top"] > pool - 0.1:
            fails.append("T: the crack was meant to pass the waterline where the cutoff "
                         f"does not know of the pool; it stands at {crack['y_top']:.2f}")


def check_no_entered_crack_under_water(fails):
    from xslope import slice as slicer, solve
    from xslope.preflight import preflight
    from xslope.search import crest_tension_note, run_lem_analysis

    def refused(sd, analysis="lem"):
        return [f.message for f in preflight(sd, analysis).errors
                if f.rule_id == "crack.under_water"]

    deep = _uncracked(_load(_VP70))
    if refused(deep):
        fails.append("U: preflight refused Slide2 problem 70 with no crack entered")
    deep["tcrack_depth"] = 4.0
    if len(refused(deep)) != 1 or "before drawdown" in refused(deep)[0]:
        fails.append(f"U: a 4 ft crack on Slide2 problem 70, all under water: {refused(deep)}")
    if "before drawdown" not in "".join(refused(deep, "rapid")):
        fails.append("U: a drawdown of Slide2 problem 70 with a crack was not refused")

    sd = _uncracked(_load(_VP97))
    sd["tension_cutoff"] = False
    cracked = dict(sd, tcrack_depth=4.2, tcrack_water=2.0)
    if refused(cracked):
        fails.append("U: preflight refused a crack on Slide2 problem 97, whose crest is dry")

    def circle(xo, yo, r):
        return {"Xo": xo, "Yo": yo, "R": r, "Depth": yo - r}

    moved = 0
    for c, why in ((circle(82.5, 95.0, 75.0), slicer.STARTS_UNDER_WATER),
                   (circle(112.5, 80.0, 75.0), slicer.CRACK_UNDER_WATER),
                   (circle(140.0, 140.0, 105.0), None)):
        plain, df = _slices(sd, c)[0], _slices(cracked, c)[0]
        if df.attrs.get("no_crack") != why:
            fails.append(f"U: {c}: no_crack is {df.attrs.get('no_crack')}, not {why}")
        if why is None:
            if not (df["t"].max() > 0 and len(df) and df["y_lt"].iat[0] - df["y_lb"].iat[0]
                    + df["y_rt"].iat[-1] - df["y_rb"].iat[-1] > 4.0):
                fails.append("U: a circle that starts on the dry crest lost its crack")
            continue
        real = slicer.standing_water
        slicer.standing_water = lambda _sd: []
        try:
            hidden = _slices(cracked, c)[0]
        finally:
            slicer.standing_water = real
        for m in ("oms", "bishop", "janbu", "spencer", "corps", "lowe", "mprice"):
            (ok0, r0), (ok1, r1), (ok2, r2) = (getattr(solve, m)(t.copy())
                                               for t in (plain, df, hidden))
            if ok0 != ok1 or (ok0 and abs(r0["FS"] - r1["FS"]) > 1e-9):
                fails.append(f"U: {m} on {c} gave {r1['FS'] if ok1 else r1} with a crack "
                             f"entered, {r0['FS'] if ok0 else r0} with none")
            moved += bool(ok0 and (not ok2 or abs(r2["FS"] - r0["FS"]) > 0.02))
    if moved < 7:
        fails.append(f"U: the crack changed only {moved} answers where the pool was "
                     "hidden, so little was tested")

    out = io.StringIO()
    model = dict(cracked, circles=[circle(82.5, 95.0, 75.0)], circular=True)
    with contextlib.redirect_stdout(out):
        run_lem_analysis(model, "bishop", analysis="single_surface")
    if "No tension crack on this surface: it starts under standing water." not in out.getvalue():
        fails.append(f"U: the Log does not say the crack was left out: {out.getvalue()[-300:]}")

    deep["tcrack_depth"] = 0.0
    df = _slices(deep, {"Xo": 47.6, "Yo": 95.3, "R": 82.2, "Depth": 13.1})[0]
    df["n_eff"] = 1.0
    df["c"] = 100.0
    end = -1 if df["y_rt"].iat[-1] > df["y_lt"].iat[0] else 0
    for i in ((end, end - 1, end - 2) if end else (0, 1, 2)):
        df.iloc[i, df.columns.get_loc("n_eff")] = -200.0 * df["dl"].iat[i]
    note = crest_tension_note(df, dict(deep, tension_cutoff=False))
    if note is None or "Consider" in note:
        fails.append(f"U: the crest tension note under a pool reads {note!r}")


def run():
    fails = []
    for check in (check_off_inert, check_hand_crack, check_tutorial_29, check_rapid,
                  check_save_load, check_preflight, check_studio,
                  check_unsolved_uncracked, check_crack_needs_tension,
                  check_plots, check_display_option, check_aim,
                  check_solved_once, check_run_keeps_or_stores_its_inputs,
                  check_inputs_changed_after_slicing,
                  check_each_method_starts_uncracked,
                  check_circle_that_cuts_no_slices,
                  check_low_roots_on_cracked_slices,
                  check_judged_on_its_own_slices,
                  check_no_crack_under_water,
                  check_no_entered_crack_under_water):
        try:
            check(fails)
        except Exception as e:                 # a crash is a failure, named
            import traceback
            fails.append(f"{check.__name__} raised {type(e).__name__}: {e} "
                         f"({traceback.format_exc(limit=-2).strip().splitlines()[-3]})")
    return fails


if __name__ == "__main__":
    out = run()
    print("\n".join(out) if out else "tension cutoff: all checks pass")
    sys.exit(1 if out else 0)
