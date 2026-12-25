"""The limit equilibrium tension cutoff (xslope.tension_cutoff; main sheet, Tension
cutoff (LEM), template v30).

A. Off is inert: a model whose materials carry t_cut but whose cutoff is off cuts
   the slice table it always did (no t_cut column) and solves to the same factor of
   safety as with no t_cut at all.
B. On, against a crack drawn by hand: on the shipped tension-crack sample with its
   crack removed and t_cut = 0 on the embankment, the cutoff cracks the crest on both
   of the sample's circles. A tension crack drawn by hand at the depth the cutoff
   found gives the same factor of safety (the slicer's crack geometry against the
   cutoff's removed slices: two code paths), for every method with interslice
   forces, and the slice the cutoff kept at the crack is not in tension beyond its
   cap.
C. Slide2's Tutorial 29 (when the vendor file is on this machine): the import turns
   the cutoff on, and on the tutorial's critical surface, which rises steeply through
   the no-tension upper layer, Spencer gives the factor of safety of a dry crack
   drawn through that layer by hand, 0.791, with the crack at x = 29.1, 8 deep.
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
   2 slices removed. The cutoff steps out to the shortest crack Spencer solves and
   grows it by the slices in tension, to 6 slices, FS 1.098, the factor of safety of
   the same crack drawn by hand.
"""

import contextlib
import copy
import io
import os
import sys
import tempfile

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

_KEY = os.path.join(_REPO, "docs", "lem", "files", "xslope_tension_KEY.xlsx")
_LEM1 = os.path.join(_REPO, "docs", "lem", "files", "xslope_simple_embankment.xlsx")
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
            n0 = len(df)
            ok, r = getattr(solve, m)(df)
            if not ok:
                if m == "janbu":
                    continue       # Janbu finds no solution on the shallow circle
                fails.append(f"B: {m} on R = {circle['R']:g} failed with the cutoff: {r}")
                continue
            tc = r.get("tension_cutoff") or {}
            k = tc.get("slices_removed", 0)
            if k <= 0 or len(df) != n0 - k:
                fails.append(f"B: {m} on R = {circle['R']:g} removed {k} slices "
                             f"({n0} -> {len(df)})")
                continue
            if df.attrs.get("tension_cutoff") != tc:
                fails.append(f"B: {m}: the slice table does not carry the crack")
            # The slice at the crack is the uphill one of what remains.
            j = len(df) - 1 if not df.attrs.get("slicer_right_facing") else 0
            sig = df["n_eff"].iat[j] / df["dl"].iat[j]
            if np.isfinite(df["t_cut"].iat[j]) and sig < -df["t_cut"].iat[j] - 1e-6:
                fails.append(f"B: {m}: the slice kept at the crack is in tension, "
                             f"sigma' = {sig:.4g}")
            hand = copy.deepcopy(base)
            hand["tcrack_depth"] = tc["depth"]
            dfh, _ = _slices(hand, circle)
            okh, rh = getattr(solve, m)(dfh)
            if not okh:
                fails.append(f"B: {m}: the hand-drawn crack {tc['depth']:.4g} deep "
                             f"found no solution: {rh}")
                continue
            if abs(r["FS"] - rh["FS"]) > 1e-3 * rh["FS"]:
                fails.append(f"B: {m} on R = {circle['R']:g}: cutoff "
                             f"{r['FS']:.4f}, hand-drawn crack {tc['depth']:.4g} deep "
                             f"{rh['FS']:.4f}")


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
    if abs(tc.get("x", 0) - 29.1) > 1e-6 or abs(tc.get("depth", 0) - 8.0) > 1e-6:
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
    sd = _load(_KEY)                       # its crack holds 4.5 of water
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
    if tc.get("slices_removed") != 6 or abs(r["FS"] - 1.098) > 0.002:
        fails.append(f"H: Spencer with the cutoff removed {tc.get('slices_removed')} "
                     f"slices, FS {r['FS']:.4f}; expected 6 and 1.098")
        return
    hand = copy.deepcopy(base)
    hand["tcrack_depth"] = tc["depth"]
    dfh, _ = _slices(hand, circle)
    okh, rh = _quiet(solve.spencer, dfh)
    if not okh or abs(r["FS"] - rh["FS"]) > 1e-3 * rh["FS"]:
        fails.append(f"H: the hand-drawn crack {tc['depth']:.4g} deep gives "
                     f"{rh['FS'] if okh else rh}, the cutoff {r['FS']:.4f}")


def run():
    fails = []
    for check in (check_off_inert, check_hand_crack, check_tutorial_29, check_rapid,
                  check_save_load, check_preflight, check_studio,
                  check_unsolved_uncracked):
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
