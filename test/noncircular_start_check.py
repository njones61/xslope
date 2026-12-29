"""A non-circular search that cannot start from the surface entered says why.

The search moves the points of a surface that has a factor of safety, so a starting
surface without one ends the run. The usual cause is a segment steeper than the
search allows (``max_base_angle``, 65 degrees), and the message then names the
segment, its slope, and the limit. It reaches the user through ``run_lem_analysis``
(Studio's Run LEM box and the assistant), the reliability analysis, and the
parametric runs; without it those read "Search produced no valid surfaces.",
"Search failed - no results found", and "list index out of range".

* The four causes a user can act on, each by its own words: a steep segment, an end
  off the ground, a point below the model, and a mass shallower than the minimum.
* A method with no solution on the surface passes its own reason on.
* The segment named is the one that is too steep, and a slope just over the limit is
  not printed as the limit.
* A surface the search can start from reports nothing.
* Each caller hands on the same sentence.
"""
import contextlib
import copy
import io
import os
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)

from xslope.fileio import load_slope_data  # noqa: E402
from xslope.reliability import reliability  # noqa: E402
from xslope.search import (AnalysisError, noncircular_search,  # noqa: E402
                           run_lem_analysis)
from xslope.sensitivity import sensitivity  # noqa: E402

SEAM = os.path.join(ROOT, "docs", "lem", "files", "xslope_noncircular.xlsx")
VP40 = os.path.join(ROOT, "docs", "verification", "files", "rocscience", "vp040.xlsx")
START = "The search can't start from this surface: "
STEEP = (START + "the segment from (4, 53) to (20, 16) slopes at 66.6°, and the search "
         "allows at most 65°. Move one of these points to flatten it.")


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _why(sd, points=None, method="spencer", **window):
    """The reason the search gives, '' when it starts; one iteration is enough."""
    sd = copy.deepcopy(sd)
    if points:
        sd["non_circ"] = [dict(p, X=x, Y=y) for p, (x, y) in zip(sd["non_circ"], points)]
    refused = {}
    cache, _c, _p = _quiet(noncircular_search, sd, method, max_iter=1, diagnostic=False,
                           refused_out=refused, **window)
    if bool(cache) == bool(refused):
        return f"surfaces {len(cache)}, reason {refused}"
    return refused.get("why", "")


def check_reasons():
    sd = _quiet(load_slope_data, SEAM)
    a, b, c, d = [(p["X"], p["Y"]) for p in sd["non_circ"]]
    over = c[0] + (d[1] - c[1]) / 2.1446        # the last segment at 65.001 degrees
    cases = {
        "the surface as shipped": (_why(sd), ""),
        "a steep crest end": (
            _why(sd, [a, b, c, (35.0, d[1])]),
            START + "the segment from (30, -5.8) to (35, 10) slopes at 72.4°, and the "
            "search allows at most 65°. Move one of these points to flatten it."),
        "the same with the limit raised": (
            _why(sd, [a, b, c, (35.0, d[1])], max_base_angle=75.0), ""),
        "ends inside the slope": (
            _why(sd, [(5, 1.0), (9, -6), (12, -6), (16, 5.0)]),
            START + "it doesn't meet the ground surface at both ends. Move its end points "
            "onto the ground."),
        "a point below the model": (
            _why(sd, [a, (b[0], -60), (c[0], -60), d]),
            START + "it reaches y = -60, below the bottom of the model at y = -10. Raise "
            "its lowest points."),
        "shallower than the minimum": (
            _why(sd, min_slip_depth=50.0),
            START + "it is 15.59 deep at most, and the search's minimum slip depth is 50."),
        "a surface Janbu cannot solve": (
            _why(sd, [(-12, 0), (-8, -8), (20, -9), (48, 10)], "janbu"),
            START + "Net horizontal driving force is non-positive (resisting forces "
            "exceed driving forces)."),
    }
    fails = [f"{k}: {got!r}, not {want!r}" for k, (got, want) in cases.items() if got != want]
    near = _why(sd, [a, b, c, (over, d[1])])
    if "slopes at 65.0°" in near or "slopes at 65°" in near or "slopes at 65.0" not in near:
        fails.append(f"a slope just over the limit reads {near!r}")
    return fails


def check_callers():
    sd = _quiet(load_slope_data, VP40)
    fails = []
    try:
        _quiet(run_lem_analysis, sd, "spencer", analysis="auto_search",
               surface="noncircular")
        fails.append("run_lem_analysis ran Slide2 problem 40's search")
    except AnalysisError as e:
        if str(e) != STEEP:
            fails.append(f"run_lem_analysis says {str(e)!r}")
    seam = _quiet(load_slope_data, SEAM)
    seam["non_circ"][-1]["X"] = 35.0
    for m in seam["materials"]:
        m["sigma_gamma"] = 5.0
    ok, msg = _quiet(reliability, seam, "spencer", circular=False)
    if ok or not str(msg).startswith(START + "the segment from (30, -5.8) to (35, 10)"):
        fails.append(f"reliability says {msg!r}")
    ok, res = _quiet(sensitivity, sd, param="mat:Soil:pow_a", methods=("janbu",),
                     search=True, n=2, rel_range=0.05)
    said = str(res) if not ok else str(set(res["df"]["msg"]))
    if STEEP not in said or "out of range" in said:
        fails.append(f"the parametric run says {said}")
    return fails


def run():
    """Failures as a list, for run_tests.py."""
    return check_reasons() + check_callers()


if __name__ == "__main__":
    out = run()
    for f in out:
        print("FAIL", f)
    print("noncircular_start:", "FAILED" if out else "all checks passed")
    raise SystemExit(1 if out else 0)
