"""Standing checks on the transient stability time — WHICH instant of a transient
seepage march a stability run reads, and whether that choice survives the file.

A stability run against a time-dependent seepage field reports a factor of safety for
ONE instant. The instant is chosen in four places that must agree, and each of them is
a behaviour a wording change or a re-wired signal could break in silence:

  A. RESOLUTION — the precedence a run entry point applies: an explicit ``time=``
     beats the model's ``tseep`` ``stability_time``, which beats the engine default.
     The engine default is the LAST saved frame, and that is also what a blank
     ``stability_time`` means; the resolver has to name which of the three it used,
     because the run's log line is built from it.
  B. THE FILE — ``stability_time`` reads off the v22 tseep sheet, round-trips through
     the writer, and is ABSENT (never a stray number in the save_times column) on a
     pre-v22 destination. A model that never declared one comes back declaring none,
     which is the blank-vs-zero contract applied to a time.
  C. THE SCHEDULE — the march has to LAND on the instants a stability run will ask
     for, so ``stability_time`` joins ``stage_1``/``stage_2`` in the saved-frame
     schedule, and a re-march injects a requested time into the save times rather than
     interpolating a field between two frames.
  G. THE OTHER STAGED QUANTITY — the drawdown's stage-2 WATER. Two instants of a
     march supply stage 2's pore pressures, and the pool pressing on the slope has
     to come from the same place: boundary set 1 as the schedule leaves it at the
     stage-2 time, not boundary set 2, which states a different analysis's
     drawn-down state. The same file can be run either way, so what the staging
     wrote into the model decides — and a set-2 steady solve has to take it back.
  D. THE DIALOGS — the Run LEM / Run FEM seepage-time selector: it opens on the
     model's own answer, says in words which instant will be read (and that a blank
     stability time means the last frame), marks a free-entry time as needing a
     re-march, refuses a time outside the run, and hands back the stage times the
     rapid-drawdown path edits at its point of use.
  E. THE RUN GATE — the staging failure that used to be silent. Stage times with no
     saved frames are a real, reachable mistake; the run must be REFUSED and the model
     left exactly as it was, because the alternative is a factor of safety computed
     from the previous run's pore pressures with nothing on screen to say so.
  F. THE OTHER HALF OF THE RUN GATE — the model checks. With ``u = seep`` the field
     is supplied one step before the solver, not by the file, so a run the loaded
     march CAN start must not be refused for the field it is about to stage; a model
     with no seepage solution of any kind must still be refused, in the same words.
     Both halves are asserted together, because it is the pair that is the contract.

No seepage is solved here: the solver has its own checks, and every behaviour above is
about selection, not about the field. The transient solutions are synthetic frame
ledgers, which is all the selection path reads.

Skips cleanly (exit 0) when PySide6 is not installed; the non-Studio checks (A-C) run
either way.
"""
import os
import shutil
import sys
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from tools import studio_settings                      # noqa: E402

import numpy as np

from xslope.fileio import load_slope_data, save_slope_data_to_xlsx
from xslope.seep import (apply_transient_stability_frame, has_transient_frame,
                         resolve_stability_time, select_transient_frame_u,
                         stage_transient_for_drawdown, _transient_saved_schedule)

#: A tseep-bearing model (duration 360, stages 0/47, save_times 2/15/30/47/80).
DAM = os.path.join(_REPO, "docs/seep/files/xslope_earth_dam_tseep.xlsx")
MASTER = os.path.join(_REPO, "docs/inputs/input_template.xlsx")
#: A limit-equilibrium model with a mesh, circles and u = seep throughout — the
#: only kind of model the missing-field gate has an opinion about.
SEEP_LEM = os.path.join(_REPO, "docs/seep/files/xslope_rface_SEEP_KEY.xlsx")
#: The saved frames of the synthetic march the gate checks run against.
_MARCH_TIMES = (2.0, 15.0, 30.0, 47.0, 360.0)


def _solution(times, n_nodes=6):
    """A synthetic transient solution: the frame ledger the selection path reads.

    Each frame's pore pressures are the frame's own time, so a test can tell WHICH
    frame was selected by looking at the field alone."""
    return {"times": [float(t) for t in times],
            "frames": [{"time": float(t), "u": np.full(n_nodes, float(t))}
                       for t in times]}


def _u_time(slope_data):
    """The time the pore pressures in ``slope_data`` came from, read off the field
    itself rather than off the bookkeeping key."""
    return float(np.asarray(slope_data["seep_u"])[0])


# ---------------------------------------------------------------- A. resolution
def test_resolution():
    fails = []
    sol = _solution([2.0, 15.0, 30.0, 47.0, 360.0])

    # No stability_time anywhere: the engine default, the LAST saved frame.
    sd = {"tseep": {"duration": 360.0}}
    t, src = resolve_stability_time(sd, sol)
    if (t, src) != (360.0, "default"):
        fails.append(f"blank stability_time resolved to ({t}, {src}), want (360.0, 'default')")

    # The file's value, which is what makes a scripted re-run reproduce a choice.
    sd = {"tseep": {"duration": 360.0, "stability_time": 30.0}}
    t, src = resolve_stability_time(sd, sol)
    if (t, src) != (30.0, "file"):
        fails.append(f"file stability_time resolved to ({t}, {src}), want (30.0, 'file')")

    # An explicit time overrides the file — the dialog's choice, for that run only.
    t, src = resolve_stability_time(sd, sol, time=15.0)
    if (t, src) != (15.0, "argument"):
        fails.append(f"explicit time resolved to ({t}, {src}), want (15.0, 'argument')")

    # select_transient_frame_u obeys the same order without being told.
    sd = {"tseep": {"duration": 360.0, "stability_time": 30.0}}
    select_transient_frame_u(sd, sol)
    if _u_time(sd) != 30.0:
        fails.append(f"select_transient_frame_u(time=None) read t={_u_time(sd)}, "
                     f"want the file's 30.0")
    sd = {"tseep": {"duration": 360.0}}
    select_transient_frame_u(sd, sol)
    if _u_time(sd) != 360.0:
        fails.append(f"select_transient_frame_u with a blank stability_time read "
                     f"t={_u_time(sd)}, want the last frame 360.0")
    # A model with no tseep sheet at all must not trip the resolver.
    sd = {}
    select_transient_frame_u(sd, sol)
    if _u_time(sd) != 360.0:
        fails.append("select_transient_frame_u failed on a model with no tseep sheet")

    # The entry surface: same resolution, plus a record of what it did.
    sd = {"tseep": {"duration": 360.0, "stability_time": 15.0}}
    info = apply_transient_stability_frame(sd, sol, verbose=False)
    if info["times"] != [15.0] or info["source"] != "file" or info["remarched"]:
        fails.append(f"apply_transient_stability_frame reported {info!r}")
    if _u_time(sd) != 15.0 or sd["seep_u_time"] != 15.0:
        fails.append("apply_transient_stability_frame read the wrong frame")

    # Rapid drawdown reads its two stage times and ignores any single-run time.
    sd = {"tseep": {"duration": 360.0, "stage_1": 15.0, "stage_2": 47.0,
                    "stability_time": 30.0}}
    info = apply_transient_stability_frame(sd, sol, rapid=True, verbose=False)
    if _u_time(sd) != 15.0 or float(np.asarray(sd["seep_u2"])[0]) != 47.0:
        fails.append("rapid staging did not read the stage_1/stage_2 frames")
    if info["source"] != "stages":
        fails.append(f"rapid staging reported source={info['source']!r}")

    # A time with no saved frame is refused by name, not silently snapped.
    sd = {"tseep": {"duration": 360.0}}
    try:
        apply_transient_stability_frame(sd, sol, time=100.0, verbose=False)
        fails.append("a time with no saved frame was accepted")
    except ValueError as e:
        if "100" not in str(e):
            fails.append(f"the refusal does not name the requested time: {e}")
    if has_transient_frame(sol, 100.0):
        fails.append("has_transient_frame said 100.0 is a saved frame")
    if not has_transient_frame(sol, 47.0):
        fails.append("has_transient_frame did not recognise a saved frame")
    return fails


# ------------------------------------------------------------------- B. the file
def test_file():
    fails = []
    sd = load_slope_data(DAM)
    ts = sd.get("tseep") or {}
    if "stability_time" not in ts:
        fails.append("the parsed tseep dict carries no 'stability_time' key")
    if ts.get("stability_time") is not None:
        fails.append(f"a model that declares no stability time read "
                     f"{ts['stability_time']!r} instead of None")

    tmpdir = tempfile.mkdtemp(prefix="stability_time_")
    try:
        # Round-trip a declared value through the v22 master.
        sd["tseep"] = {**ts, "stability_time": 30.0}
        out = os.path.join(tmpdir, "declared.xlsx")
        save_slope_data_to_xlsx(sd, out, template=MASTER)
        back = load_slope_data(out)["tseep"]
        if back.get("stability_time") != 30.0:
            fails.append(f"stability_time round-tripped as {back.get('stability_time')!r}, "
                         f"want 30.0")
        # The cell it lands in must not disturb its neighbours: the save-times list
        # sits directly under it and would read short if the row were off by one.
        if back.get("save_times") != ts.get("save_times"):
            fails.append(f"save_times changed across the round-trip: "
                         f"{ts.get('save_times')} -> {back.get('save_times')}")
        for key in ("duration", "save_interval", "stage_1", "stage_2"):
            if back.get(key) != ts.get(key):
                fails.append(f"tseep {key} changed across the round-trip: "
                             f"{ts.get(key)!r} -> {back.get(key)!r}")

        # A blank stays blank — never a stamped zero.
        sd["tseep"] = {**ts, "stability_time": None}
        out = os.path.join(tmpdir, "blank.xlsx")
        save_slope_data_to_xlsx(sd, out, template=MASTER)
        back = load_slope_data(out)["tseep"]
        if back.get("stability_time") is not None:
            fails.append(f"a blank stability_time came back as "
                         f"{back['stability_time']!r}")
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    return fails


# --------------------------------------------------------------- C. the schedule
def test_schedule():
    fails = []
    # The march has to land on the instant a stability run will read, or the run
    # cannot have it at all.
    tseep_data = {"duration": 100.0, "save_interval": 50.0, "save_times": [],
                  "stage_1": 10.0, "stage_2": 40.0, "stability_time": 33.0,
                  "breakpoints": []}
    sched, _ = _transient_saved_schedule(tseep_data, 100.0)
    for t in (10.0, 33.0, 40.0, 100.0):
        if t not in sched:
            fails.append(f"the saved-frame schedule omits t={t}: {sched}")

    # An unset stability time adds nothing.
    sched2, _ = _transient_saved_schedule({**tseep_data, "stability_time": None}, 100.0)
    if 33.0 in sched2:
        fails.append("a blank stability_time still put t=33 on the schedule")

    # A re-march is an INJECTION into the save schedule, not a blend of two frames:
    # the requested instant becomes a computed state.
    sched3, _ = _transient_saved_schedule(
        {**tseep_data, "stability_time": None, "save_times": [77.0]}, 100.0)
    if 77.0 not in sched3:
        fails.append(f"an injected save time is missing from the schedule: {sched3}")

    # remarch_for_times reaches the solver with the requested instants on the save
    # list and the model's own save times intact. The march itself is the solver's
    # business (and has its own checks), so it is stubbed out here.
    import xslope.seep as seep
    captured = {}
    _orig = seep.run_transient_seepage
    seep.run_transient_seepage = lambda sd, td, **kw: captured.setdefault("td", td)
    try:
        sd = load_slope_data(DAM)
        seep.remarch_for_times(None, sd, [100.0, 0.0, 1e9, None])
    finally:
        seep.run_transient_seepage = _orig
    got = sorted(captured.get("td", {}).get("save_times", []))
    if 100.0 not in got:
        fails.append(f"a re-march did not inject the requested time: {got}")
    for t in (sd["tseep"]["save_times"] or []):
        if t not in got:
            fails.append(f"a re-march dropped the model's own save time {t}: {got}")
    for t in (0.0, 1e9):
        if t in got:
            fails.append(f"a re-march kept t={t}, which no march can land on: {got}")
    if sd["tseep"]["save_times"] == got:
        fails.append("the re-march mutated the model's own save_times")
    return fails


# ------------------------------------------------- G. the drawdown's two pools
def _two_route_model():
    """A drawdown model that can be run either way, and that answers differently.

    Boundary set 1 is a reservoir bound to a falling pool series -- 160 at t = 0,
    110 at the stage-2 time. Boundary set 2 is a constant head at 130, which is a
    level neither instant of the march ever stands at, so the derived stage-2 water
    load says WITHOUT ambiguity which of the two the derivation read.
    """
    from shapely.geometry import LineString
    return {
        "ground_surface": LineString([(0.0, 100.0), (200.0, 100.0), (320.0, 160.0),
                                      (400.0, 180.0), (550.0, 100.0), (750.0, 100.0)]),
        "gamma_water": 62.4,
        "water_loads": "auto",
        "tseep": {"duration": 100.0, "stage_1": 0.0, "stage_2": 50.0,
                  "times": [0.0, 50.0], "series": {"pool": [160.0, 110.0]}},
        "seepage_bc": {"specified_heads": [
            {"head": "pool", "kind": "reservoir",
             "coords": [[0.0, 100.0], [200.0, 100.0], [320.0, 160.0]]}],
            "specified_fluxes": [], "exit_face": []},
        "seepage_bc2": {"specified_heads": [
            {"head": 130.0, "kind": "head",
             "coords": [[0.0, 100.0], [200.0, 100.0], [240.0, 130.0]]}],
            "specified_fluxes": [], "exit_face": []},
    }


def _pool_level(found):
    """The elevation the derived water line stands at over the flat foreshore."""
    pts = found["points"]
    return max((y for x, y in pts if x <= 200.0), default=None)


def test_water_source():
    """Which boundary set states the drawn-down pool -- the two routes disagree.

    A rapid drawdown reaches its stage-2 state one of two ways, and the stage-2
    WATER has to follow the same one as the stage-2 pore pressures. On the
    two-steady route both come from boundary set 2. On the transient-staged route
    both come from the march: the pore pressures from its stage-2 frame, the pool
    from boundary set 1 as the schedule leaves it at that instant. Set 2 belongs to
    the other analysis, and reading it here would press the slope with a pool from
    a run that was never made -- the failure this section exists to catch, since
    nothing about it shows on a factor of safety that still looks plausible.

    The route is a property of the RUN, and the same file can be run either way, so
    the marker is what the staging wrote into the model rather than anything the
    file contains: both models below carry boundary set 2 and the schedule.
    """
    from xslope.water import (derive_water_loads, staged_from_transient,
                              water_line_for_stage)
    fails = []

    # --- the two-steady route: set 2 states the drawn-down pool ---------------
    sd = _two_route_model()
    if staged_from_transient(sd):
        fails.append("an unstaged model reported itself as transient-staged")
    got = water_line_for_stage(sd, stage=1)
    if _pool_level(got) != 160.0:
        fails.append(f"two-steady stage 1 stands at {_pool_level(got)}, want 160.0")
    got = water_line_for_stage(sd, stage=2)
    if _pool_level(got) != 130.0:
        fails.append(f"two-steady stage 2 stands at {_pool_level(got)}, want set 2's 130.0")
    if "stage-2 seepage head boundaries" not in got["source"]:
        fails.append(f"two-steady stage 2 named its source {got['source']!r}")

    # --- the transient-staged route: set 1 at the stage-2 instant -------------
    sol = _solution([0.0, 50.0, 100.0])
    staged = _two_route_model()
    stage_transient_for_drawdown(staged, sol)
    if not staged_from_transient(staged):
        fails.append("staging did not mark the model as transient-staged")
    if staged.get("seep_u2_time") != 50.0:
        fails.append(f"staging wrote seep_u2_time={staged.get('seep_u2_time')}, want 50.0")
    got = water_line_for_stage(staged, stage=1)
    if _pool_level(got) != 160.0:
        fails.append(f"staged stage 1 stands at {_pool_level(got)}, want 160.0")
    got = water_line_for_stage(staged, stage=2)
    if _pool_level(got) != 110.0:
        fails.append(f"staged stage 2 stands at {_pool_level(got)}, want the "
                     f"series' 110.0 at t = 50")
    if "at t = 50" not in got["source"]:
        fails.append(f"staged stage 2 named its source {got['source']!r}, which does "
                     f"not say which instant it was read at")

    # Deleting set 2 must not change the staged answer: it was never read.
    no_bc2 = dict(staged)
    no_bc2.pop("seepage_bc2", None)
    if water_line_for_stage(no_bc2, stage=2)["points"] != got["points"]:
        fails.append("the staged stage-2 water line moved when set 2 was deleted")
    load = derive_water_loads(no_bc2, stage=2)
    if not load["blocks"]:
        fails.append(f"the staged stage-2 water load vanished with set 2 deleted: "
                     f"{load['reason']}")

    # Stage 1 follows the instant its own frame came from, not t = 0.
    late = _two_route_model()
    late["tseep"] = dict(late["tseep"], stage_1=50.0, stage_2=100.0,
                         times=[0.0, 50.0, 100.0],
                         series={"pool": [160.0, 110.0, 100.0]})
    stage_transient_for_drawdown(late, sol)
    if _pool_level(water_line_for_stage(late, stage=1)) != 110.0:
        fails.append("a stage 1 read at t = 50 still took its pool from t = 0")

    # A steady set-2 field clears the mark: that run IS the two-steady route, and a
    # stale instant would send its stage-2 water back to set 1.
    from xslope.seep import apply_steady_stability_field
    reused = dict(staged)
    apply_steady_stability_field(reused, {"u": np.zeros(6)}, bc=2, verbose=False)
    if staged_from_transient(reused):
        fails.append("a steady set-2 field left the transient staging mark behind")
    if _pool_level(water_line_for_stage(reused, stage=2)) != 130.0:
        fails.append("after a steady set-2 solve the stage-2 pool did not return to set 2")
    return fails


# ----------------------------------------------------------------- D+E. Studio
def test_studio():
    fails = []
    from PySide6.QtWidgets import QMessageBox
    from studio.dialogs import RunFemDialog, RunLemDialog
    from studio.main_window import MainWindow

    sd = load_slope_data(DAM)
    sol = _solution([0.0, 2.0, 15.0, 30.0, 47.0, 80.0, 360.0])

    # --- the selector opens on the model's answer and says which one it is ---
    dlg = RunLemDialog(None, slope_data=sd, transient=sol, current_time=15.0)
    opts = dlg.options()
    if opts["seep_time"] is None:
        fails.append("Run LEM offered no seepage-time selector on a transient model")
    elif opts["seep_time"]["time"] != 360.0:
        fails.append(f"the selector defaulted to t={opts['seep_time']['time']}, want "
                     f"the last saved frame 360.0")
    note = dlg.seep_time.note.text()
    if "last saved frame" not in note.lower():
        fails.append("a blank stability time is not stated in the dialog: " + note)
    if opts["seep_time"]["remarch"]:
        fails.append("a saved frame was marked as needing a re-march")

    # "use current" is the named version of the play-bar coupling.
    dlg.seep_time.mode.setCurrentIndex(dlg.seep_time.mode.findData("current"))
    if dlg.options()["seep_time"]["time"] != 15.0:
        fails.append("'frame shown in the results viewer' did not read the viewer's time")

    # free entry: allowed, flagged as a re-march, and refused outside the run
    dlg.seep_time.mode.setCurrentIndex(dlg.seep_time.mode.findData("other"))
    dlg.seep_time.other.setText("100")
    o = dlg.options()["seep_time"]
    if not (o["time"] == 100.0 and o["remarch"]):
        fails.append(f"a free-entry time was not marked for a re-march: {o!r}")
    if dlg.seep_time.problem() is not None:
        fails.append("a valid free-entry time was refused")
    if "re-solve" not in dlg.seep_time.note.text():
        fails.append("the re-march cost is not stated: " + dlg.seep_time.note.text())
    dlg.seep_time.other.setText("9999")
    if dlg.seep_time.problem() is None:
        fails.append("a time beyond the run duration was accepted")
    dlg.seep_time.other.setText("nonsense")
    if dlg.seep_time.problem() is None:
        fails.append("an unreadable seepage time was accepted")

    # The run gate: an unreadable seepage time refuses the run in its own words, and
    # a preflight ERROR still speaks first. (This fixture carries one, so the
    # preflight half is silenced to isolate the seepage half.)
    if not dlg._ok.isEnabled():
        if dlg._ok.toolTip() != dlg.preflight.block_reason():
            fails.append("a preflight error was not the reason Run gave")
    # Clean preflight, seepage time only. The seepage time now feeds the CHECKS as
    # well as the button (it names the frame that will be staged), so refresh has to
    # be stood down too or the fixture's own errors come straight back and speak
    # first; what stays live is the re-gating, which is what is under test here.
    dlg.preflight._report = None
    dlg.preflight.refresh = dlg._sync_run
    dlg._sync_run()
    if dlg._ok.isEnabled():
        fails.append("Run stayed live with an unreadable seepage time")
    if "not a number" not in dlg._ok.toolTip():
        fails.append("Run gave no reason for refusing the seepage time: "
                     + dlg._ok.toolTip())
    dlg.seep_time.other.setText("30")
    if not dlg._ok.isEnabled():
        fails.append("Run stayed blocked after the seepage time was corrected")

    # --- the model's own stability time is what the dialog opens on ---
    sd_declared = load_slope_data(DAM)
    sd_declared["tseep"] = {**sd_declared["tseep"], "stability_time": 30.0}
    d2 = RunLemDialog(None, slope_data=sd_declared, transient=sol)
    if d2.options()["seep_time"]["time"] != 30.0:
        fails.append("the dialog did not open on the model's stability_time")
    d2.seep_time.write_back.setChecked(True)
    if not d2.options()["seep_time"]["write_back"]:
        fails.append("the write-back tick did not reach options()")

    # --- rapid drawdown swaps the single instant for the two stage times ---
    d3 = RunLemDialog(None, slope_data=sd, transient=sol)
    d3.rapid.setChecked(True)
    o3 = d3.options()
    if o3["seep_time"] is not None:
        fails.append("a rapid drawdown still carried a single-instant seepage time")
    if o3["stage_times"] != {"stage_1": 0.0, "stage_2": 47.0, "changed": False}:
        fails.append(f"the stage fields did not prefill from the file: {o3['stage_times']!r}")
    d3.stage_times.stage_2.setText("30")
    o3 = d3.options()
    if not (o3["stage_times"]["stage_2"] == 30.0 and o3["stage_times"]["changed"]):
        fails.append(f"an edited stage time was not reported: {o3['stage_times']!r}")
    d3.stage_times.stage_2.setText("0")
    if d3.stage_times.problem() is None:
        fails.append("stage 2 at or before stage 1 was accepted")
    d3.preflight._report = None
    d3._sync_run()
    if d3._ok.isEnabled():
        fails.append("Run stayed live with stage 2 at or before stage 1")
    d3.stage_times.stage_2.setText("")
    if d3.stage_times.problem() is None:
        fails.append("one blank stage time was accepted")
    d3.stage_times.stage_2.setText("47")

    # --- the FEM dialog carries the same selector ---
    f = RunFemDialog(None, slope_data=sd, transient=sol, current_time=15.0)
    if (f.options().get("seep_time") or {}).get("time") != 360.0:
        fails.append("Run FEM did not carry the seepage-time selector")

    # --- a steady model has no choice to offer ---
    steady = load_slope_data(os.path.join(_REPO, "docs/inputs/slope/xslope_dam.xlsx"))
    d4 = RunLemDialog(None, slope_data=steady)
    if d4.seep_time is not None or d4.options()["seep_time"] is not None:
        fails.append("a steady model was offered a seepage-time selector")

    # --- MainWindow: write-back, the run gate, and the re-march trigger ---
    _warned = []
    _orig_warning = QMessageBox.warning
    QMessageBox.warning = staticmethod(lambda *a, **k: (_warned.append(a[2] if len(a) > 2 else ""),
                                                        QMessageBox.Ok)[1])
    tmpdir = tempfile.mkdtemp(prefix="stability_time_mw_")
    mw = MainWindow()
    try:
        xlsx = os.path.join(tmpdir, "damT.xlsx")
        shutil.copy(DAM, xlsx)
        mw.open_path(xlsx)
        mw.doc.path = None          # no sidecar export from the test
        mw.doc.results["transient_seep"] = {"mode": "transient", "transient": sol,
                                            "frames": [], "seep_data": None}

        # write-back: the dialog's choice becomes the model's, and survives the file.
        def finish(opts):
            """What a run with these options leaves in the model once it finishes."""
            if mw._model_for_run(opts) is None:
                fails.append(f"a run was refused its seepage frame: {opts}")
            mw._keep_run_inputs()

        finish({"seep_time": {"time": 30.0, "write_back": True, "remarch": False},
                "stage_times": None})
        if mw.doc.slope_data["tseep"].get("stability_time") != 30.0:
            fails.append("write-back did not reach the model")
        out = os.path.join(tmpdir, "saved.xlsx")
        save_slope_data_to_xlsx(mw.doc.slope_data, out, template=MASTER)
        if load_slope_data(out)["tseep"].get("stability_time") != 30.0:
            fails.append("the written-back stability time did not survive save/load")

        # without the tick, the file is untouched — the choice governs the run only.
        finish({"seep_time": {"time": 15.0, "write_back": False, "remarch": False},
                "stage_times": None})
        if mw.doc.slope_data["tseep"].get("stability_time") != 30.0:
            fails.append("an unticked seepage time was written to the model anyway")

        # stage times are model inputs edited at the point of use: always stored.
        finish({"seep_time": None,
                "stage_times": {"stage_1": 2.0, "stage_2": 30.0, "changed": True}})
        if (mw.doc.slope_data["tseep"].get("stage_1"),
                mw.doc.slope_data["tseep"].get("stage_2")) != (2.0, 30.0):
            fails.append("edited stage times did not reach the model")

        # the run gate reads the dialog's instant
        mw.doc.slope_data["seep_u"] = None
        if not mw._apply_transient_analysis_frame(mw.doc.slope_data, rapid=False, time=47.0):
            fails.append("a valid seepage time was refused")
        if _u_time(mw.doc.slope_data) != 47.0:
            fails.append(f"the run read t={_u_time(mw.doc.slope_data)}, want 47.0")

        # ...and with no instant given, the model's stability_time.
        mw.doc.slope_data["seep_u"] = None
        mw._apply_transient_analysis_frame(mw.doc.slope_data, rapid=False)
        if _u_time(mw.doc.slope_data) != 30.0:
            fails.append("the run did not fall back to the model's stability_time")

        # THE LOUD FAILURE. Stage times with no saved frames must refuse the run and
        # leave the model exactly as it was — the silent-wrong-pore-pressures bug.
        sentinel = np.full(6, -1.0)
        mw.doc.slope_data["seep_u"] = sentinel
        mw.doc.slope_data["seep_u2"] = sentinel
        mw.doc.slope_data["tseep"] = {**mw.doc.slope_data["tseep"],
                                      "stage_1": 2.0, "stage_2": 999.0}
        _warned.clear()
        undo_before = len(mw.doc.undo_labels())
        if mw._apply_transient_analysis_frame(mw.doc.slope_data, rapid=True) is not False:
            fails.append("a failed rapid-drawdown staging let the run proceed")
        if not _warned:
            fails.append("a failed staging raised no dialog")
        elif "999" not in _warned[0]:
            fails.append(f"the staging failure does not name the bad time: {_warned[0]}")
        if float(np.asarray(mw.doc.slope_data["seep_u"])[0]) != -1.0:
            fails.append("a failed staging left new pore pressures behind")
        if len(mw.doc.undo_labels()) != undo_before:
            fails.append("a failed staging left a half-finished edit on the undo stack")

        # the re-march trigger fires only for instants this solution never saved
        mw.doc.slope_data["tseep"] = {**mw.doc.slope_data["tseep"],
                                      "stage_1": 2.0, "stage_2": 47.0}
        need = mw._remarch_times_needed({"seep_time": {"time": 30.0}, "stage_times": None})
        if need:
            fails.append(f"a saved frame was scheduled for a re-march: {need}")
        need = mw._remarch_times_needed({"seep_time": {"time": 100.0}, "stage_times": None})
        if need != [100.0]:
            fails.append(f"a free-entry time did not trigger a re-march: {need}")
        need = mw._remarch_times_needed(
            {"seep_time": None,
             "stage_times": {"stage_1": 2.0, "stage_2": 123.0, "changed": True}})
        if need != [123.0]:
            fails.append(f"an unsaved stage time did not trigger a re-march: {need}")
        # t = 0 is the initial condition and t > duration is unreachable; neither is
        # a re-march's business.
        need = mw._remarch_times_needed({"seep_time": {"time": 9999.0}, "stage_times": None})
        if need:
            fails.append(f"a time beyond the duration was sent to a re-march: {need}")
    finally:
        QMessageBox.warning = _orig_warning
        mw.doc._dirty = False
        mw.close()
        shutil.rmtree(tmpdir, ignore_errors=True)
    return fails


# ------------------------------------------- F. the run gate against a march
def _seep_lem_model(with_mesh=True):
    """A limit-equilibrium model whose materials read a seepage field, with the
    stored field REMOVED — the state a user is in the moment a transient march
    finishes: a mesh, ``u = seep`` throughout, no ``{base}_seep.csv`` to read.

    Built in memory from a real seepage-coupled sample rather than transcribed, so
    the geometry, the mesh and the material table are a user's and only the two facts
    under test are arranged.
    """
    sd = load_slope_data(SEEP_LEM)
    sd["seep_u"] = None
    if not with_mesh:
        sd["mesh"] = None
    sd["time_unit"] = "days"
    sd["tseep"] = {"duration": 360.0, "save_times": list(_MARCH_TIMES),
                   "save_interval": None, "stage_1": None, "stage_2": None,
                   "stability_time": None, "series": {}, "times": []}
    return sd


def _march(slope_data):
    """A transient solution over ``_MARCH_TIMES`` whose frames are the sample's own
    steady field scaled by t/duration, so a staged frame is recognisable by its
    magnitude and is dimensioned for the sample's mesh."""
    base = np.asarray(load_slope_data(SEEP_LEM)["seep_u"], dtype=float)
    return {"times": list(_MARCH_TIMES),
            "frames": [{"time": t, "u": base * (t / 360.0)} for t in _MARCH_TIMES]}


def test_gate_with_march():
    """A run the transient controls CAN start must not be refused for the field they
    are about to supply — and must still be refused when nothing will supply one.

    The u = seep requirement is satisfied one step before the solver, not by the file:
    a scripted run calls ``apply_transient_stability_frame`` and its entry point's
    gate then sees the field; a dialog cannot, because it has to decide whether Run is
    pressable BEFORE the frame is staged. So the dialog states the fact instead —
    ``selection={"seep_frame": ...}``, *a frame is coming* — and the same rule reads
    it. Both orders end at the same place; neither is a Studio-only bypass.
    """
    from xslope.preflight import preflight

    fails = []
    sd = _seep_lem_model()
    sel = {"surface": "circular"}
    staged = {**sel, "seep_frame": {"times": [30.0]}}

    # 1. NOTHING will supply a field: the ERROR stands, in its own words.
    errs = [f for f in preflight(sd, "lem", sel).errors
            if f.rule_id == "seep_field.missing"]
    if not errs:
        fails.append("a model with u = seep and no field of any kind was let through")
    elif ("takes pore pressure from a seepage solution (u = seep), but this model "
          "carries no pore-pressure field") not in errs[0].message:
        fails.append("the no-solution refusal has been reworded: " + errs[0].message)

    # 2. A frame IS coming: no refusal, and the instant is named.
    report = preflight(sd, "lem", staged)
    if any(f.rule_id == "seep_field.missing" for f in report.errors):
        fails.append("a run with a transient frame staged was still refused for a "
                     "missing pore-pressure field")
    named = [f for f in report.findings if f.rule_id == "seep_field.transient_frame"]
    if not named:
        fails.append("the staged frame was accepted without naming the instant")
    elif "t = 30 days" not in named[0].message:
        fails.append("the finding does not name the instant and its unit: "
                     + named[0].message)
    elif named[0].severity != "info":
        fails.append(f"naming the frame is severity {named[0].severity}, want info")

    # 3. A staged frame is not a substitute for the MESH it would be read onto.
    errs = [f for f in preflight(_seep_lem_model(with_mesh=False), "lem", staged).errors
            if f.rule_id == "seep_field.missing"]
    if not errs:
        fails.append("a staged frame was allowed to stand in for a missing mesh")
    elif "carries no mesh" not in errs[0].message:
        fails.append("the missing-mesh refusal has been reworded: " + errs[0].message)

    # 4. The instant not being readable yet is the DIALOG's refusal to make, not the
    #    registry's: a solution is attached, so "no pore-pressure field" is false.
    report = preflight(sd, "lem", {**sel, "seep_frame": {"times": []}})
    if any(f.rule_id == "seep_field.missing" for f in report.errors):
        fails.append("an unreadable seepage time was reported as a missing solution")
    if any(f.rule_id == "seep_field.transient_frame" for f in report.findings):
        fails.append("an instant that is not readable yet was named anyway")

    # 5. Rapid drawdown names both stages; the FEM engine reads the same statement.
    two = preflight(sd, "rapid", {**sel, "seep_frame": {"times": [15.0, 47.0]}})
    said = [f.message for f in two.findings
            if f.rule_id == "seep_field.transient_frame"]
    if not said or "t = 15 days" not in said[0] or "t = 47 days" not in said[0]:
        fails.append(f"the two drawdown stages were not both named: {said}")

    # ...and the stage-2 field the drawdown needs is those two frames. ONE instant
    # supplies stage 1 only, so the requirement has to survive it — the staged pair
    # is the in-memory equal of the seep.csv / seep2.csv pair, a single frame is not.
    def _stage2(selection):
        return [f.rule_id for f in preflight(sd, "rapid", selection).errors
                if f.rule_id == "rapid.stage2_water_missing"]

    if not _stage2(sel):
        fails.append("a rapid drawdown with no stage-2 seepage field was let through")
    if not _stage2({**sel, "seep_frame": {"times": [15.0]}}):
        fails.append("one staged instant was accepted as both drawdown stages")
    if _stage2({**sel, "seep_frame": {"times": [15.0, 47.0]}}):
        fails.append("a drawdown staging both frames was still refused for a "
                     "missing stage-2 field")
    if not any(f.rule_id == "seep_field.transient_frame"
               for f in preflight(sd, "fem", staged).findings):
        fails.append("a FEM run against a march does not say which instant it reads")

    # 6. The scripted order needs no selection at all: stage first, then the entry
    #    point's own gate sees a model that carries the field.
    scripted = _seep_lem_model()
    apply_transient_stability_frame(scripted, _march(scripted), time=30.0,
                                    verbose=False)
    if any(f.rule_id == "seep_field.missing"
           for f in preflight(scripted, "lem", sel).errors):
        fails.append("a model with the frame already staged was refused")
    return fails


def test_run_with_march():
    """End to end: the dialog offers Run, and what it starts reads the staged frame.

    The bug this stands against was not a wording problem — Run was DISABLED on a
    model whose seepage time group sat live directly above the checks, so the primary
    path of the transient controls could not be walked at all.
    """
    from PySide6.QtWidgets import QLabel
    from studio.dialogs import RunLemDialog
    from studio.main_window import MainWindow
    from xslope import solve
    from xslope.slice import generate_slices

    fails = []
    sd = _seep_lem_model()
    sol = _march(sd)

    # Without a solution the dialog is right to refuse; with one it must not.
    blocked = RunLemDialog(None, slope_data=_seep_lem_model())
    if blocked._ok.isEnabled():
        fails.append("Run was live on a model with u = seep and no seepage solution")
    dlg = RunLemDialog(None, slope_data=sd, transient=sol, current_time=15.0)
    if dlg.preflight.blocked:
        fails.append("the checks refused a run the loaded march can supply: "
                     + dlg.preflight.block_reason())
    if not dlg._ok.isEnabled():
        fails.append("Run stayed disabled with a transient solution loaded: "
                     + dlg._ok.toolTip())
    named = [w.text() for w in dlg.preflight.findChildren(QLabel)
             if w.objectName() == "finding_seep_field.transient_frame"]
    if not named:
        fails.append("the panel does not name the frame the run will use")
    elif "t = 360 days" not in named[0]:
        fails.append("the panel names no instant: " + named[0])

    # The named instant follows the selector rather than going stale.
    dlg.seep_time.mode.setCurrentIndex(dlg.seep_time.mode.findData("saved"))
    dlg.seep_time.frame.setCurrentIndex(1)                       # t = 15
    named = [w.text() for w in dlg.preflight.findChildren(QLabel)
             if w.objectName() == "finding_seep_field.transient_frame"]
    if not named or "t = 15 days" not in named[0]:
        fails.append(f"the panel kept naming the old instant: {named}")
    if not dlg._ok.isEnabled():
        fails.append("Run went dead after a frame was chosen")

    # ...and pressing it stages that frame and runs on those pore pressures.
    tmpdir = tempfile.mkdtemp(prefix="stability_time_run_")
    mw = MainWindow()
    try:
        xlsx = os.path.join(tmpdir, "seeprun.xlsx")
        for ext in ("", "_mesh.json", "_seep.csv"):
            src = os.path.splitext(SEEP_LEM)[0] + (ext or ".xlsx")
            if os.path.exists(src):
                shutil.copy(src, os.path.join(tmpdir, "seeprun" + (ext or ".xlsx")))
        mw.open_path(xlsx)
        mw.doc.path = None
        mw.doc.slope_data.update({k: v for k, v in _seep_lem_model().items()
                                  if k in ("seep_u", "tseep", "time_unit")})
        mw.doc.results["transient_seep"] = {"mode": "transient", "transient": sol,
                                            "frames": [], "seep_data": None}
        if not mw._apply_transient_analysis_frame(mw.doc.slope_data, rapid=False, time=15.0):
            fails.append("the accept path refused a frame the solution carries")
        run_sd = mw.doc.slope_data
        if run_sd.get("seep_u_time") != 15.0:
            fails.append(f"the run staged t={run_sd.get('seep_u_time')}, want 15.0")
        ok, res = generate_slices(run_sd, circle=run_sd["circles"][0], num_slices=20)
        if not ok:
            fails.append(f"the staged run did not get past its own gate: {res}")
        else:
            df = res[0]
            want = float(np.max(np.asarray(sol["frames"][2]["u"])))   # t = 15
            if not (0 < float(df["u"].max()) <= want):
                fails.append(f"the slices did not read the staged frame: max u = "
                             f"{float(df['u'].max())}, frame max {want}")
            good, out = solve.bishop(df)
            if not good or not np.isfinite(out.get("FS", np.nan)):
                fails.append(f"the run against the staged frame failed: {out}")
    finally:
        mw.doc._dirty = False
        mw.close()
        shutil.rmtree(tmpdir, ignore_errors=True)
    return fails


CHECKS = [("time resolution + entry surface", test_resolution),
          ("stability_time on the tseep sheet", test_file),
          ("saved-frame schedule + re-march injection", test_schedule),
          ("the drawdown's stage-2 water source", test_water_source),
          ("the run gate against a loaded march", test_gate_with_march),
          ("run dialogs + write-back + the staging gate", test_studio),
          ("Run LEM end to end on a staged frame", test_run_with_march)]


@studio_settings.isolated
def run():
    """Every check; returns a list of failure strings (empty = pass)."""
    try:
        import PySide6                                    # noqa: F401
        checks = CHECKS
    except Exception:
        print("stability time: PySide6 not installed — Studio checks skipped.")
        checks = [c for c in CHECKS if c[1] not in (test_studio, test_run_with_march)]
    failures = []
    for name, fn in checks:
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
    print("transient stability time:")
    failures = run()
    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        raise SystemExit(1)
    print("\nAll transient stability-time checks passed.")


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    try:
        from PySide6.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
    except Exception:
        pass
    main()
