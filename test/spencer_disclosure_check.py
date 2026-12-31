"""Surfaces a method admits no admissible solution on — classified, and disclosed.

Spencer's method assumes every interslice force acts at the SAME inclination
theta, which turns equilibrium into two equations in (F, theta). On some trial
surfaces that system has no root the method would accept. No starting guess and
no iteration count reaches one, and until this check's subject shipped, two
things followed from that.

First, the failure read as the solver's: "did not converge within the maximum
number of iterations" says the iteration ran out, when what happened is about the
method. Second — the one that reaches a printed factor of safety — the SEARCH
scored the unanswered trial exactly as it scores a circle that misses the model:
fs_fail, dropped, never mentioned. So a search could report its minimum as
converged while surfaces LOWER than it went unanswered, and nothing said so.

THE MECHANISM, AND WHY IT HAS A CLOSED FORM

At phi = 0, on a circular surface carrying no loads, the system decouples. With
n_i = W_i sin(a_i) - c_i dl_i / F,

    R1 = sum_i n_i sec(a_i - theta)
    R2 = (Xo sin(theta) - Yo cos(theta)) R1 + R sum_i n_i

because on a circle x_b = Xo + R sin(a) and y_b = Yo - R cos(a). Setting both to
zero forces sum_i n_i = 0 — so F is the MOMENT factor of safety, sum(c dl) /
sum(W sin a), which is Bishop's phi = 0 answer term for term — and leaves theta
to satisfy the scalar

    h(theta) = sum_i n_i sec(a_i - theta) = 0

inside the pole-free band max(a) - pi/2 < theta < min(a) + pi/2. h runs to
+/-infinity at both ends of that band, so a sign change means a root exists and
no sign change means there is none. That is a decision, not a tolerance.

THE BAND IS THE WHOLE CLAIM

Outside that band, roots of h are COMMON — and they are not solutions. Past a
pole a slice's m_alpha has changed sign, so its base normal has reversed; the
solver bounds theta to the band at every stage and discards any root reached
outside it, naming the band it fell outside of. Circle (8, 36, R=36) below is the
pinned case: no root inside the band, roots outside it, and the shipped cascade
reaches one of them and refuses it. So the verdict is scoped — no admissible
solution — and a message claiming the surface admits no solution AT ALL is a
defect this check fails on.

WHAT IS CHECKED

* the closed form against the SHIPPED equations, on the solver's own assembled
  arrays (``residual_hook``), not a second transcription of them;
* the tutorial embankment's critical circle, where h stays negative across the
  whole band: classified as admitting no admissible solution and refused BEFORE
  the retry cascade, since no retry reaches a root that is not there;
* circle (8, 36, 36), where the same is true INSIDE the band while roots exist
  outside it: the message must say so and must not claim absolute insolubility;
* INERTNESS, measured rather than asserted: every refused circle is re-run with
  the existence test disabled, so the full retry cascade runs, and none of them
  may reach a solution the solver accepts;
* both facings: the same family mirrored, where alpha and x_b flip together, must
  get the same verdicts;
* the general case, where phi > 0 and loads reach every slice so the closed form
  does not apply: there the verdict is a measured residual floor, and it must
  quote what it measured and decline on a surface the method goes on to solve;
* the search's disclosure line on that model (N > 0), and its absence on a model
  whose every trial solves, where the output must read exactly as it always has;
* the breakdown is only printed from messages this package has READ:
  Morgenstern-Price's two are mapped and pinned by fixtures here, an unmapped
  message suppresses the taxonomy entirely, and neither may ever be reported as
  an iteration failing to converge. Its phrases name no method's mechanism —
  Spencer refuses a root for lying outside its admissible band of interslice
  inclinations while Morgenstern-Price refuses on base tension by extent, so
  "anomalous base tension" would misreport either as the other;
* the line the docs quote, against the line the search prints, byte for byte,
  and each class in the owner's approved words, with no ranking of the
  unsolved trials against the reported minimum;
* the crest-tension advice: printed and carried in the warnings on the
  uncracked tutorial model, absent with its 8 ft crack, silent for tension away
  from the crest and on cohesionless slices, the suggestion dropped where the
  model already has a crack, and the same on both facings;
* the advice's threshold at each edge: 2 slices at just over half the cohesion
  fire, just under does not, 1 slice does not, a sliver is passed over, and a
  a reinforcement or pile force anywhere on the surface silences it, while
  suction strength on the run does not and is counted in the cohesion;
* ten mutations: the silent skip restored, a classifier that calls the refused
  circle an iteration failure, a verdict that claims absolute insolubility, the
  old catch-all that folded unmapped messages into "not_converged", advice that
  ignores the crack the model already has, each of the advice's four
  conditions removed, and suction strength made to silence the advice.

Run directly:  PYTHONPATH=. python3 test/spencer_disclosure_check.py
"""

import contextlib
import io
import os
import re
import warnings

import numpy as np
from shapely import affinity

warnings.filterwarnings('ignore')

from xslope import search as xsearch
from xslope import solve
from xslope.fileio import load_slope_data
from xslope.slice import generate_slices

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

#: The tutorial embankment: one phi = 0 material, a circular search, and the
#: surfaces this whole check is about. Its critical circle is refused.
MODEL = os.path.join(REPO, 'docs', 'lem', 'files', 'xslope_simple_embankment.xlsx')

#: A model whose Spencer search answers on every admissible trial: the control
#: for "clean searches print exactly what they always printed".
CLEAN_MODEL = os.path.join(REPO, 'docs', 'lem', 'files', 'xslope_submerged.xlsx')

#: The circle the search reports as critical on MODEL.
CRITICAL = {'Xo': 5.28, 'Yo': 33.52, 'R': 33.52}

#: A circle from the model's own circles sheet, which IS solvable.
SOLVABLE = {'Xo': 10.0, 'Yo': 40.0, 'R': 40.0}

#: The pinned band case: no root inside the admissible band, 33 roots outside it
#: (all at F = F_m = 1.235922, theta -88.3 to +110.7 deg), and the shipped
#: cascade reaches one and refuses it for lying outside the band. A verdict of
#: "admits no solution" would be false here; "no ADMISSIBLE solution" is the fact.
BAND_CASE = {'Xo': 8.0, 'Yo': 36.0, 'R': 36.0}

#: The general case: phi = 37 deg with reinforcement on every slice, so the
#: closed form does not apply and the verdict rests on the measured residual
#: floor (2.2e-3, and the same at either sweep density).
GENERAL_MODEL = os.path.join(REPO, 'docs', 'lem', 'files', 'xslope_reinforce.xlsx')
GENERAL_INSOLUBLE = {'Xo': -8.0, 'Yo': 48.0, 'R': 45.0}

#: Morgenstern-Price's two failure messages, pinned to circles on MODEL that
#: produce them. Neither is an iteration failure and neither may be reported as
#: one; the first is M-P's own no-admissible-root condition.
MP_NO_CROSSING = {'Xo': 4.0, 'Yo': 30.0, 'R': 30.0}
MP_INADMISSIBLE = {'Xo': -10.0, 'Yo': 30.0, 'R': 30.0}

NUM_SLICES = 40

#: The circles the inertness leg drives, spread over centre and radius.
FAMILY = [{'Xo': xo, 'Yo': 33.52 + dr, 'R': 33.52 + dr}
          for xo in (5.28, 8.0, 10.0, 12.0) for dr in (0.0, 3.0, 6.0)]


def _circle(spec):
    c = dict(spec)
    c['Depth'] = c['Yo'] - c['R']
    return c


def _slices(model, spec, num_slices=NUM_SLICES):
    sd = model if isinstance(model, dict) else load_slope_data(model)
    ok, res = generate_slices(sd, circle=_circle(spec), num_slices=num_slices,
                              check_inputs=False)
    if not ok:
        raise AssertionError(f"could not slice {spec}: {res}")
    return res[0]


def _mirror(model):
    """The same model reflected in x, and the reflection of a circle spec.

    A genuine mirror, not a facing flag: the ground surface, the domain, the
    material polygon and the profile line are all reflected, so the slicer sees a
    right-facing slope and Spencer reaches its equations with alpha negated AND
    x_b mirrored. That pair is why the circle identity the existence test checks
    survives the reflection, which is what this makes testable.
    """
    sd = load_slope_data(model)
    axis = float(max(x for x, _ in sd['ground_surface'].coords))
    flip = lambda g: affinity.scale(g, xfact=-1.0, yfact=1.0, origin=(axis, 0.0))
    md = dict(sd,
              ground_surface=flip(sd['ground_surface']),
              domain_polygon=flip(sd['domain_polygon']),
              polygons=[dict(p, polygon=flip(p['polygon'])) for p in sd['polygons']],
              profile_lines=[dict(p, coords=[(2 * axis - x, y) for x, y in reversed(p['coords'])])
                             for p in sd['profile_lines']],
              circles=[dict(c, Xo=2 * axis - c['Xo']) for c in (sd['circles'] or [])])
    return md, (lambda spec: dict(spec, Xo=2 * axis - spec['Xo']))


def _radii(df):
    """Each base's distance from the circle's centre, along its normal."""
    a = np.radians(df['alpha'].values)
    dx = df['x_c'].values - float(df['xo'].iloc[0])
    if df.attrs.get('right_facing', df['y_cb'].iat[0] > df['y_cb'].iat[-1]):
        # right-facing: alpha is mirrored
        dx = -dx
    return dx * np.sin(a) - (df['y_cb'].values - float(df['yo'].iloc[0])) * np.cos(a)


def _closed_form(df):
    """(n, alpha, F_m) — the decoupled problem, from the slice table alone. F_m is
    the moment factor of safety, sum(r c dl) / sum(r W sin a), with r each base's
    distance from the centre."""
    alpha = np.radians(df['alpha'].values)
    c = df['c'].values.astype(float)
    dl = df['dl'].values.astype(float)
    W = df['w'].values.astype(float)
    r = _radii(df)
    F_m = float(np.sum(r * c * dl) / np.sum(r * W * np.sin(alpha)))
    return W * np.sin(alpha) - c * dl / F_m, alpha, F_m


def _h_over_band(n, alpha, count=2001):
    lo = float(np.max(alpha)) - np.pi / 2
    hi = float(np.min(alpha)) + np.pi / 2
    th = np.linspace(lo + 1e-6 * (hi - lo), hi - 1e-6 * (hi - lo), count)
    return th, np.array([float(np.sum(n / np.cos(alpha - t))) for t in th])


def _quiet(fn, *a, **k):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        out = fn(*a, **k)
    return out, buf.getvalue()


#: Claims that would be false on BAND_CASE, and must never appear in a verdict.
ABSOLUTE_CLAIMS = ("no root at any interslice inclination",
                   "admits no solution on this surface")

#: The mechanism the disclosure's third phrase must NOT name: it is one method's
#: guard, and the class it labels is reached by another method a different way.
MECHANISM_CLAIM = "anomalous base tension"

#: The page that quotes the disclosure line, and the fenced block it quotes it in.
DOCS_PAGE = os.path.join(REPO, 'docs', 'lem', 'search.md')

#: The no-solution phrases the disclosure line prints, as the owner approved
#: Spencer's (2026-10-01) and as each other method's condition reads.
SPENCER_NO_SOLUTION = ("no interslice force inclination satisfies both force "
                       "and moment equilibrium")
MP_NO_SOLUTION = ("no value of λ from -1.5 to 1.5 satisfies both force and "
                  "moment equilibrium")
REJECTED = "solution rejected as physically unreasonable"

#: The ranking the line used to carry. Removed; none of it may come back.
RANKING_WORDS = ("rank lower", "moment measure", "ranking could not be measured")

#: The crest-tension note on the tutorial embankment's uncracked Spencer answer,
#: whose last four slices (at the crest) are in base tension.
#: What follows the first sentence when the slide is shallower than the crack entered.
MISSED_CRACK = (" The tension crack is deeper than this slip surface, so it doesn't cut "
                "it. Enter a smaller depth, or set the depth to 0 and turn on the "
                "tension cutoff.")
CREST_NOTE = ("Tension on the base of 4 slices near the crest. "
              "Consider adding a tension crack or turning on the tension cutoff.")


def leg_closed_form_is_the_shipped_residual():
    """h(theta) must BE R1, on the arrays the solver assembled for itself."""
    fails = []
    for label, spec in (('refused', CRITICAL), ('solvable', SOLVABLE)):
        df = _slices(MODEL, spec)
        box = {}
        solve.spencer(df, residual_hook=lambda f: box.setdefault('f', f))
        if 'f' not in box:
            fails.append(f"{label}: spencer never handed out its residual function")
            continue
        n, alpha, F_m = _closed_form(df)
        # sum r n = 0 is the moment equation at F_m: the decoupling itself.
        rn = _radii(df) * n
        scale = float(np.sum(np.abs(rn)))
        if abs(float(np.sum(rn))) > 1e-9 * scale:
            fails.append(f"{label}: sum r n = {np.sum(rn):.3e} is not zero at F_m")
        th, _ = _h_over_band(n, alpha, count=9)
        worst = 0.0
        for t in th:
            h = float(np.sum(n / np.cos(alpha - t)))
            R1, _R2, _Q, _y = box['f'](F_m, t)
            worst = max(worst, abs(h - R1) / max(abs(R1), 1.0))
        if worst > 1e-11:
            fails.append(f"{label}: closed form differs from the shipped R1 by "
                         f"{worst:.2e} (relative)")
        print(f"  closed form  {label:<10} F_m={F_m:.6f}  max |h - R1|/|R1| = {worst:.1e}")
    return fails


def leg_critical_circle_has_no_admissible_root():
    """The reported critical circle of MODEL has no root in the band, and says so."""
    fails = []
    df = _slices(MODEL, CRITICAL)
    n, alpha, F_m = _closed_form(df)
    th, h = _h_over_band(n, alpha)
    if h.min() < 0 < h.max():
        fails.append("closed form finds a sign change in the band: this circle is "
                     "solvable, and the check's premise is gone")
    ok, msg = solve.spencer(df)
    if ok:
        fails.append(f"spencer solved the refused circle: FS={msg.get('FS')}")
        return fails
    kind = solve.failure_kind(msg)
    if kind != 'no_admissible_solution':
        fails.append(f"classified {kind!r}, expected 'no_admissible_solution': {msg}")
    if 'phi = 0' not in str(msg):
        fails.append(f"the message does not say which test decided it: {msg}")
    print(f"  no adm root  h in [{h.min():.3g}, {h.max():.3g}] over the band; "
          f"F_m={F_m:.4f}")
    print(f"               {msg}")
    return fails


def leg_band_case_does_not_overclaim():
    """(8, 36, 36): no root in the band, roots outside — and the verdict says so.

    This is the case that makes an absolute claim false. The shipped cascade,
    given the chance, reaches one of the out-of-band roots and refuses it on base
    tension; the early verdict must be compatible with that, not contradict it.
    """
    fails = []
    df = _slices(MODEL, BAND_CASE)
    n, alpha, F_m = _closed_form(df)
    _th, h = _h_over_band(n, alpha)
    if h.min() < 0 < h.max():
        fails.append("(8, 36, 36) now has a root inside the band; the pinned case "
                     "no longer pins anything")
        return fails
    ok, msg = solve.spencer(df)
    if ok:
        fails.append(f"spencer solved the pinned band case: FS={msg.get('FS')}")
        return fails
    text = str(msg)
    if solve.failure_kind(msg) != 'no_admissible_solution':
        fails.append(f"pinned band case classified {solve.failure_kind(msg)!r}: {msg}")
    for claim in ABSOLUTE_CLAIMS:
        if claim in text:
            fails.append(f"the verdict claims {claim!r}, which is false here: "
                         f"roots exist outside the admissible band")
    if 'outside that band' not in text:
        fails.append(f"the verdict does not report the out-of-band roots: {msg}")
    # And the cascade's own answer on the same surface, with the test disabled.
    ok2, msg2 = solve.spencer(df, existence_test=False)
    if ok2:
        fails.append(f"with the existence test off the cascade ACCEPTS a solution "
                     f"(FS={msg2.get('FS')}): the early refusal is not inert")
    else:
        print(f"  band case    {solve.failure_kind(msg)} / cascade says "
              f"{solve.failure_kind(msg2)}")
        print(f"               {msg2}")
    return fails


def leg_early_refusal_is_inert():
    """Every refused circle, re-run with the FULL cascade, stays unsolved.

    The existence test is disabled with ``existence_test=False``, so each refused
    surface gets Newton, the Bishop-seeded restarts and all 66 scipy starts —
    the same work the shipped solver did before this round. None of them may
    reach a solution the solver accepts. That, not agreement with the check's own
    copy of the closed form, is the proof the early exit refuses nothing.
    """
    fails = []
    refused = solved = 0
    for spec in FAMILY + [BAND_CASE]:
        try:
            df = _slices(MODEL, spec)
        except AssertionError:
            continue
        ok, msg = solve.spencer(df)
        if ok:
            solved += 1
            continue
        if solve.failure_kind(msg) != 'no_admissible_solution':
            continue
        refused += 1
        ok2, msg2 = solve.spencer(_slices(MODEL, spec), existence_test=False)
        if ok2:
            fails.append(f"{spec}: refused by the existence test, but the full "
                         f"cascade accepts FS={msg2.get('FS'):.4f}")
    if refused < 5:
        fails.append(f"only {refused} circles were refused; the leg proves little")
    print(f"  inertness    {refused} refused circles re-run with the cascade: "
          f"none reached an accepted solution ({solved} solved normally)")
    return fails


def leg_both_facings_agree():
    """A genuine mirror gets the same verdicts, circle for circle.

    The existence test reaches a right-facing model with alpha negated and x_b
    mirrored, which together preserve the circle identity it checks — so the test
    fires on both facings, and this is the leg that says so rather than a comment
    claiming it declines them.
    """
    fails = []
    md, mspec = _mirror(MODEL)
    fired = compared = 0
    for spec in FAMILY:
        try:
            dl_ = _slices(MODEL, spec)
            dr_ = _slices(md, mspec(spec))
        except AssertionError:
            continue
        # The mirror must be faithful before its verdict means anything: Bishop
        # is facing-blind, so the two must agree to slicing noise.
        okl, resl = solve.bishop(dl_.copy())
        okr, resr = solve.bishop(dr_.copy())
        if not (okl and okr):
            fails.append(f"{spec}: Bishop failed on one facing, so the mirror is "
                         f"not comparable")
            continue
        if abs(resl['FS'] - resr['FS']) > 1e-3 * resl['FS']:
            fails.append(f"{spec}: mirror is not faithful — Bishop {resl['FS']:.6f} "
                         f"vs {resr['FS']:.6f}")
            continue
        compared += 1
        sl, ml = solve.spencer(dl_)
        sr, mr = solve.spencer(dr_)
        if sl != sr:
            fails.append(f"{spec}: solved on one facing and not the other "
                         f"({sl} vs {sr})")
            continue
        if not sl:
            kl, kr = solve.failure_kind(ml), solve.failure_kind(mr)
            if kl != kr:
                fails.append(f"{spec}: classified {kl!r} left-facing, {kr!r} "
                             f"right-facing")
            if kl == 'no_admissible_solution':
                fired += 1
        elif abs(ml['FS'] - mr['FS']) > 1e-3 * ml['FS']:
            fails.append(f"{spec}: Spencer {ml['FS']:.6f} vs mirrored "
                         f"{mr['FS']:.6f}")
    if compared < 6:
        fails.append(f"only {compared} mirrored pairs compared; the leg proves little")
    if not fired:
        fails.append("the existence test never fired on the mirrored family, so "
                     "the right-facing path is still untested")
    print(f"  facings      {compared} mirrored pairs agree; the existence test "
          f"fired on {fired} of them")
    return fails


def leg_general_case_is_measured_not_assumed():
    """With phi > 0 and loads on every slice, the verdict rests on measurement."""
    fails = []
    df = _slices(GENERAL_MODEL, GENERAL_INSOLUBLE)
    if float(np.abs(df['phi'].values).max()) <= 0:
        fails.append("the general fixture has phi = 0 everywhere, so it is not "
                     "the general case at all")
    ok, msg = solve.spencer(df)
    if ok:
        fails.append(f"the general fixture now solves (FS={msg.get('FS'):.4f}); "
                     f"it is no longer a no-solution fixture")
        return fails
    kind = solve.failure_kind(msg)
    if kind != 'no_admissible_solution':
        fails.append(f"general case classified {kind!r}, expected "
                     f"'no_admissible_solution': {msg}")
    elif 'times the' not in str(msg):
        fails.append(f"the message does not quote the floor it measured: {msg}")
    else:
        print(f"  general      {msg}")

    sd = load_slope_data(GENERAL_MODEL)
    solvable = dict(sd['circles'][0])
    df_ok = _slices(GENERAL_MODEL, {'Xo': solvable['Xo'], 'Yo': solvable['Yo'],
                                    'R': solvable['R']})
    ok2, msg2 = solve.spencer(df_ok)
    if not ok2:
        fails.append(f"the model's own starting circle no longer solves: {msg2}")
    else:
        print(f"  general      the model's starting circle still solves: "
              f"FS={msg2['FS']:.4f}")
    return fails


def _search(model, method='spencer'):
    sd = load_slope_data(model)
    out = {}
    (fs_cache, converged, _p, _c), text = _quiet(
        xsearch.circular_search, sd, method, num_slices=NUM_SLICES,
        diagnostic=False, unsolved_out=out)
    return fs_cache, converged, out, text


def _breakdown_adds_up(out):
    return (out['no_admissible_solution'] + out['not_converged']
            + out['inadmissible'] + out['unclassified']) == out['unsolved']


def leg_search_discloses():
    """The search says how many trial surfaces its method could not answer on."""
    fails = []
    fs_cache, converged, out, text = _search(MODEL)
    if not out.get('unsolved'):
        fails.append("the Spencer search on the tutorial embankment reported no "
                     "unsolved trials, so nothing was disclosed")
        return fails
    if out['unsolved'] > out['attempted']:
        fails.append(f"{out['unsolved']} unsolved of {out['attempted']} attempted")
    if not _breakdown_adds_up(out):
        fails.append(f"the breakdown does not add up: {out}")
    if not out['no_admissible_solution']:
        fails.append("none of the unsolved trials was classified as admitting no "
                     "admissible solution, though that is this model's class")
    line = [l for l in text.splitlines() if 'could not solve' in l]
    if len(line) != 1:
        fails.append(f"expected exactly one disclosure line, found {len(line)}")
    else:
        for want in ('Spencer could not solve', 'trial surfaces',
                     f"(on {out['no_admissible_solution']}, {SPENCER_NO_SOLUTION})"):
            if want not in line[0]:
                fails.append(f"the disclosure line does not say {want!r}: {line[0]}")
        for gone in RANKING_WORDS:
            if gone in line[0]:
                fails.append(f"the disclosure line still ranks the unsolved trials "
                             f"({gone!r}): {line[0]}")
        for claim in ABSOLUTE_CLAIMS:
            if claim in line[0]:
                fails.append(f"the disclosure line claims {claim!r}: {line[0]}")
        print(f"  disclosure   {line[0].strip()}")
    if not converged:
        fails.append("the search no longer converges on this model")
    print(f"  reported     FS={fs_cache[0]['FS']:.6f} converged={converged}")
    return fails


def leg_breakdown_only_from_read_messages():
    """A taxonomy is printed only where the messages behind it have been read.

    Morgenstern-Price fails on this model two ways, neither of them an iteration
    failure: no F_f/F_m crossing anywhere in its lambda range (its own
    no-admissible-root condition) and its admissibility refusal. Both are pinned
    to circles here, so the mapping is measured rather than assumed. An unmapped
    message must suppress the breakdown entirely rather than fall into a class.
    """
    fails = []
    for label, spec, want in (('no-crossing', MP_NO_CROSSING, 'no_admissible_solution'),
                              ('inadmissible', MP_INADMISSIBLE, 'inadmissible')):
        df = _slices(MODEL, spec)
        ok, msg = solve.mprice(df)
        if ok:
            fails.append(f"M-P fixture {label} now solves (FS={msg.get('FS'):.4f}); "
                         f"the mapping is no longer pinned by it")
            continue
        got = solve.failure_kind(msg)
        if got != want:
            fails.append(f"M-P {label} classified {got!r}, expected {want!r}: {msg}")
        else:
            print(f"  M-P mapping  {label:<12} -> {got}")

    fs_cache, _conv, out, text = _search(MODEL, 'mprice')
    if not out['unsolved']:
        fails.append("the M-P search reported no unsolved trials, so the line "
                     "this leg is about was never printed")
        return fails
    if not _breakdown_adds_up(out):
        fails.append(f"the M-P breakdown does not add up: {out}")
    if out['not_converged']:
        fails.append(f"{out['not_converged']} M-P trials reported as iteration "
                     f"failures, though M-P's two messages are a no-root condition "
                     f"and an admissibility refusal")
    line = [l for l in text.splitlines() if 'could not solve' in l]
    if len(line) != 1:
        fails.append(f"expected one M-P disclosure line, found {len(line)}")
    elif 'failed to converge' in line[0]:
        fails.append(f"the M-P line reports convergence failures: {line[0]}")
    elif MP_NO_SOLUTION not in line[0] or SPENCER_NO_SOLUTION in line[0]:
        fails.append(f"the M-P line does not give M-P's own no-solution phrase "
                     f"({MP_NO_SOLUTION!r}): {line[0]}")
    elif MECHANISM_CLAIM in line[0]:
        fails.append(f"the M-P line names Spencer's guard ({MECHANISM_CLAIM!r}) for "
                     f"refusals that tripped M-P's interslice-tension guard: {line[0]}")
    else:
        print(f"  M-P line     {line[0].strip()}")

    # The phrase must be neutral because the two methods refuse on different
    # measures of the same quantity: Spencer on base tension as a multiple of
    # cohesive capacity, M-P on the extent of base tension over the surface.
    ok_m, msg_m = solve.mprice(_slices(MODEL, MP_INADMISSIBLE))
    if ok_m or solve.failure_kind(msg_m) != 'inadmissible':
        fails.append(f"the M-P inadmissible fixture no longer refuses: {msg_m}")
    elif 'interslice' in str(msg_m):
        fails.append(f"M-P refuses a solution on interslice tension, which is "
                     f"reported and never refused: {msg_m}")
    else:
        pct = float(re.search(r'(\d+)% of base normals', str(msg_m)).group(1))
        if pct <= 100 * solve.MAX_BASE_TENSION_EXTENT:
            fails.append(f"M-P's refusal quotes {pct:.0f}% base normals in tension, "
                         f"at or under its own extent threshold")
        else:
            print(f"  M-P guard    refuses at {pct:.0f}% base normals in tension")

    # An unmapped message must leave the taxonomy off the line entirely.
    tally = xsearch.UnsolvedTrials('bishop')
    tally.record(1.0, 2.0, 3.0, False, "Some solver said something new.")
    if tally.unclassified != 1:
        fails.append("an unmapped message was folded into a class instead of "
                     "being counted as unclassified")
    if '(' in tally.sentence():
        fails.append(f"an unmapped message still produced a breakdown: "
                     f"{tally.sentence()}")
    else:
        print(f"  unmapped     {tally.sentence().strip()}")
    return fails


def leg_docs_quote_matches_the_shipped_line():
    """The line docs/lem/search.md quotes must be the line the search prints.

    The page shows the Spencer disclosure from the tutorial embankment, wrapped
    to the page width inside a fenced block. Unwrapped, it must equal what the
    search printed above, character for character — counts, phrasing and all — so
    the documentation cannot drift from the output it documents.
    """
    fails = []
    _fs, _conv, _out, text = _search(MODEL)
    shipped = [l.strip() for l in text.splitlines() if 'could not solve' in l]
    if len(shipped) != 1:
        fails.append(f"expected one printed line to compare against, found {len(shipped)}")
        return fails
    with open(DOCS_PAGE) as fh:
        lines = fh.read().splitlines()
    blocks, cur, inside = [], [], False
    for l in lines:
        if l.startswith('```'):
            if inside:
                blocks.append(cur)
                cur = []
            inside = not inside
            continue
        if inside:
            cur.append(l)
    quoted = [' '.join(' '.join(b).split()) for b in blocks
              if any('could not solve' in l for l in b)]
    if len(quoted) != 1:
        fails.append(f"expected one quoted disclosure line on {os.path.basename(DOCS_PAGE)}, "
                     f"found {len(quoted)}")
        return fails
    if quoted[0] != shipped[0]:
        fails.append(f"the page quotes a line the search does not print.\n"
                     f"      page: {quoted[0]}\n"
                     f"      code: {shipped[0]}")
    else:
        print(f"  docs quote   matches the printed line, {len(shipped[0])} chars")
    return fails


def leg_clean_search_is_silent():
    """A search whose every trial solved prints what it always printed."""
    fails = []
    fs_cache, converged, out, text = _search(CLEAN_MODEL)
    if out.get('unsolved'):
        fails.append(f"{CLEAN_MODEL} is no longer a clean control: {out}")
    noisy = [l for l in text.splitlines()
             if 'could not solve' in l or 'unsolved' in l]
    if noisy:
        fails.append(f"a clean search printed the disclosure anyway: {noisy}")
    if not converged:
        fails.append("the control search no longer converges")
    print(f"  clean        {os.path.basename(CLEAN_MODEL)}: "
          f"{out['attempted']} trials, none unsolved, FS={fs_cache[0]['FS']:.6f}")
    return fails


def leg_phrases_read_as_approved():
    """Each class prints its approved words, and nothing ranks the trials."""
    fails = []
    tally = xsearch.UnsolvedTrials('spencer')
    tally.record(0.0, 1.0, 0.0, True)
    tally.record(1.0, 1.0, 0.0, False, solve.SPENCER_NO_ADMISSIBLE_SOLUTION + ": x.")
    tally.record(2.0, 1.0, 0.0, False, solve.SPENCER_NO_CONVERGENCE)
    tally.record(3.0, 1.0, 0.0, False, solve.SPENCER_INADMISSIBLE + "; rejected x")
    want = (f"Spencer could not solve 3 of 4 trial surfaces (on 1, "
            f"{SPENCER_NO_SOLUTION}; 1 failed to converge; on 1, {REJECTED})")
    if tally.sentence() != want:
        fails.append(f"the three classes read\n      {tally.sentence()}\n"
                     f"      expected\n      {want}")
    else:
        print(f"  phrases      {tally.sentence()}")
    gone = [k for k in ('lower_by_moment', 'reported_moment_fs', 'unsolved_moment_fs')
            if k in tally.as_dict()]
    if gone:
        fails.append(f"the counts still carry the removed ranking: {gone}")
    return fails


def _crest_run(tcrack, method='spencer'):
    """The tutorial embankment's search (Spencer's unless told), the way Studio runs it."""
    sd = load_slope_data(MODEL)
    sd['tcrack_depth'] = tcrack
    sd['tcrack_water'] = 0.0
    bundle, text = _quiet(xsearch.run_lem_analysis, sd, method,
                          analysis='auto_search', surface='circular',
                          num_slices=NUM_SLICES)
    return sd, bundle, text


def leg_crest_tension_note():
    """The tension-crack advice: where it appears and where it must not.

    It appears on the uncracked tutorial embankment, whose reported Spencer circle
    has four crest slices in base tension, in the warnings and on the console,
    and changes no factor of safety. It is absent on the same model with the
    8 ft crack. On the solved slice table it stays silent for tension away from
    the crest and for cohesionless crest slices, drops the suggestion when the
    model already has a crack, and reads the same on the mirrored slope.
    """
    fails = []
    sd, bundle, text = _crest_run(0.0)
    warns = bundle['results'].get('warnings') or []
    if CREST_NOTE not in warns:
        fails.append(f"the uncracked tutorial model's warnings lack the advice: {warns}")
    if f"[⚠️ crest tension] {CREST_NOTE}" not in text:
        fails.append("the advice was not printed with the run")
    fs_plain = _search(MODEL)[0][0]['FS']
    if bundle['results']['FS'] != fs_plain:
        fails.append(f"the run with the advice reports FS {bundle['results']['FS']!r}, "
                     f"the search alone {fs_plain!r}")
    else:
        print(f"  crest note   uncracked: {CREST_NOTE!r}, FS {fs_plain:.6f} unchanged")

    _sd8, bundle8, text8 = _crest_run(8.0)
    notes8 = [w for w in bundle8['results'].get('warnings') or [] if 'crest' in w]
    if notes8 or 'crest tension' in text8:
        fails.append(f"the 8 ft crack still gets a crest note: {notes8}")
    else:
        print(f"  crest note   8 ft crack: none (FS {bundle8['results']['FS']:.4f})")

    df = bundle['slice_df']
    note = xsearch.crest_tension_note
    away = df.copy()
    away['n_eff'] = np.flip(df['n_eff'].values)      # the tension at the toe end
    if note(away, sd) is not None:
        fails.append(f"tension at the toe drew the crest note: {note(away, sd)}")
    middle = df.copy()
    n = middle['n_eff'].values.copy()
    n = np.abs(n)
    n[18:21] = -500.0                                 # tension mid-surface only
    middle['n_eff'] = n
    if note(middle, sd) is not None:
        fails.append(f"tension mid-surface drew the crest note: {note(middle, sd)}")
    sandy = df.copy()
    c = sandy['c'].values.copy()
    c[-3:] = 0.0
    sandy['c'] = c
    if note(sandy, sd) is not None:
        fails.append(f"cohesionless crest slices drew the crest note: {note(sandy, sd)}")
    cracked = note(df, dict(sd, tcrack_depth=8.0))
    if cracked != CREST_NOTE.split(' Consider')[0]:
        fails.append(f"with a crack already in the model the note reads {cracked!r}")

    md, mspec = _mirror(MODEL)
    left = _slices(MODEL, CRITICAL)
    right = _slices(md, mspec(CRITICAL))
    solve.bishop(left)
    solve.bishop(right)
    nl, nr = note(left, sd), note(right, md)
    if nl is None or nl != nr:
        fails.append(f"the mirror reads differently: left {nl!r}, right {nr!r}")
    else:
        print(f"  crest note   both facings on Bishop's circle: {nl!r}")
    return fails


def leg_crack_deeper_than_the_slide():
    """A crack deeper than the critical slide cuts nothing, and the note says so.

    Bishop's search on the 20 ft tutorial embankment: with a 16 ft and an 18 ft crack
    the critical circle never gets that deep, keeps its crest tension, and the note
    adds what to do. With a 2 ft crack the circle is cut and still has crest tension,
    and with the crack under a pool there is nothing to enter: first sentence alone.
    """
    fails = []
    for depth in (16.0, 18.0):
        sd, bundle, text = _crest_run(depth, 'bishop')
        df = bundle['slice_df']
        deepest = float((df['y_ct'] - df['y_cb']).max())
        if deepest >= depth:
            fails.append(f"{depth:g} ft crack: the critical slide is {deepest:.2f} ft "
                         f"deep, so this case no longer tests a missed crack")
        notes = [w for w in bundle['results'].get('warnings') or [] if 'near the crest' in w]
        if len(notes) != 1 or not notes[0].endswith(" slices near the crest." + MISSED_CRACK):
            fails.append(f"{depth:g} ft crack, missed by the critical slide: {notes}")
        elif f"[⚠️ crest tension] {notes[0]}" not in text:
            fails.append(f"{depth:g} ft crack: the note was not printed with the run")
        else:
            print(f"  missed crack {depth:g} ft, slide {deepest:.1f} ft deep: "
                  f"FS {bundle['results']['FS']:.3f}, the note says so")
    sd, bundle, _text = _crest_run(2.0, 'bishop')
    df = bundle['slice_df']
    notes = [w for w in bundle['results'].get('warnings') or [] if 'near the crest' in w]
    if len(notes) != 1 or not notes[0].endswith("slices near the crest."):
        fails.append(f"2 ft crack, which cuts the slide: {notes}")
    else:
        print(f"  missed crack 2 ft, cuts the slide: {notes[0]!r}")
    _sd, bundle, _text = _crest_run(18.0, 'bishop')
    pooled = xsearch.standing_water
    try:
        xsearch.standing_water = lambda _sd: [[(-100.0, 1.0), (500.0, 1.0)]]
        note = xsearch.crest_tension_note(bundle['slice_df'], _sd)
    finally:
        xsearch.standing_water = pooled
    if note is None or not note.endswith("slices near the crest."):
        fails.append(f"a missed crack under a pool: {note!r}")
    return fails


def _crest_table():
    """A slice table built for the threshold tests: the tutorial embankment's
    refused critical circle, sliced and solved by Bishop, with its base normals
    then set by hand. Every slice starts in compression; each case puts tension
    where it needs it."""
    df = _slices(MODEL, CRITICAL)
    solve.bishop(df)
    df = df.copy()
    df['n_eff'] = np.abs(df['n_eff'].values) + 1.0
    return df


def _tension(df, slices, ratio):
    """Base tension on ``slices`` at ``ratio`` times each one's cohesion."""
    n = df['n_eff'].values.copy()
    for i in slices:
        n[i] = -ratio * df['c'].values[i] * df['dl'].values[i]
    out = df.copy()
    out['n_eff'] = n
    return out


def leg_crest_tension_threshold():
    """The note's threshold, measured at each edge.

    The crest of CRITICAL is the last slice. Two slices at 0.6 c fire; one slice
    does not, two at 0.49 c do not; a sliver at the crest end is passed over and
    does not make up the count; a reinforcement or pile force on any slice of the
    surface, however far from the run, silences it. Suction strength on the run
    does not: it adds to each slice's cohesion, so the same tension fires against
    c alone and stays silent once suction doubles the cohesion.
    """
    fails = []
    note = xsearch.crest_tension_note
    sd = {'tcrack_depth': 0.0}
    df = _crest_table()
    n = len(df)
    crest = [n - 1, n - 2]
    want = ("Tension on the base of 2 slices near the crest. "
            "Consider adding a tension crack or turning on the tension cutoff.")

    def expect(label, table, wanted):
        got = note(table, sd)
        if got != wanted:
            fails.append(f"{label}: {got!r}, expected {wanted!r}")
        else:
            print(f"  threshold    {label:<34} {'fires' if got else 'silent'}")

    expect("2 slices at 0.51 c", _tension(df, crest, 0.51), want)
    expect("2 slices at 0.49 c", _tension(df, crest, 0.49), None)
    expect("1 slice at 2 c", _tension(df, [n - 1], 2.0), None)
    sliver = _tension(df, crest, 0.8)
    dl = sliver['dl'].values.copy()
    dl[n - 1] = 0.004 * dl.sum()               # under 0.5% of the surface length
    sliver['dl'] = dl
    sliver = _tension(sliver, [n - 1], 0.8)    # its tension at the new length
    expect("a sliver and 1 slice", sliver, None)
    deep = _tension(df, [n - 1, n - 2, n - 3], 0.8)
    deep['dl'] = dl
    deep = _tension(deep, [n - 1], 0.8)
    expect("a sliver and 2 slices", deep, want)
    supported = _tension(df, crest, 0.8)
    expect("same run, no support force", supported, want)
    for col, i, label in (('p', n - 3, "reinforcement beside the run"),
                          ('p', 0, "reinforcement at the toe"),
                          ('pa_cx', n // 2, "axial reinforcement mid-surface"),
                          ('h_pile', n // 2, "a pile mid-surface")):
        table = supported.copy()
        vals = table[col].values.astype(float).copy()
        vals[i] = 500.0
        table[col] = vals
        expect(label, table, None)
    suction = supported.copy()
    cs = suction['c_suction'].values.astype(float).copy()
    cs[crest] = suction['c'].values[crest]     # suction doubles the run's cohesion
    suction['c_suction'] = cs
    expect("suction, run at 1.2 c", _tension(suction, crest, 1.2), want)
    expect("suction, run at 0.8 c", _tension(suction, crest, 0.8), None)
    cracked = note(_tension(df, crest, 0.8), {'tcrack_depth': 2.0})
    if cracked != want.split(' Consider')[0]:
        fails.append(f"with a crack, a run over the threshold reads {cracked!r}")
    below = note(_tension(df, crest, 0.3), {'tcrack_depth': 2.0})
    if below is not None:
        fails.append(f"with a crack, a run under the threshold still prints {below!r}")
    return fails


def _mutation(label, patch, restore, leg, fails):
    patch()
    try:
        caught = leg()
    finally:
        restore()
    if not caught:
        fails.append(f"{label}: the leg passed with the defect in place")
    else:
        print(f"  mutation     {label} -> caught ({len(caught)} failure(s))")


def leg_mutations():
    """Every defect this check exists for must make it fail."""
    fails = []

    # 1. The silent skip: the search stops counting what it could not solve.
    original = xsearch.UnsolvedTrials.record
    _mutation("silent skip",
              lambda: setattr(xsearch.UnsolvedTrials, 'record',
                              lambda self, *a, **k: None),
              lambda: setattr(xsearch.UnsolvedTrials, 'record', original),
              leg_search_discloses, fails)

    # 2. The classifier calls the refused circle an iteration failure.
    original_kind = solve.failure_kind
    _mutation("misclassification",
              lambda: setattr(solve, 'failure_kind', lambda msg: 'not_converged'),
              lambda: setattr(solve, 'failure_kind', original_kind),
              leg_critical_circle_has_no_admissible_root, fails)

    # 3. The verdict claims the surface admits no solution AT ALL — false on
    #    BAND_CASE, where roots exist outside the admissible band.
    original_spencer = solve.spencer

    def overclaiming(df, *a, **k):
        ok, msg = original_spencer(df, *a, **k)
        if not ok and solve.failure_kind(msg) == 'no_admissible_solution':
            return ok, ("Spencer's parallel interslice force assumption admits no "
                        "solution on this surface: no root at any interslice "
                        "inclination.")
        return ok, msg

    _mutation("absolute claim",
              lambda: setattr(solve, 'spencer', overclaiming),
              lambda: setattr(solve, 'spencer', original_spencer),
              leg_band_case_does_not_overclaim, fails)

    # 5. The advice ignores the crack the model already has.
    original_note = xsearch.crest_tension_note
    _mutation("advice despite a crack",
              lambda: setattr(xsearch, 'crest_tension_note',
                              lambda df, sd: original_note(df, dict(sd, tcrack_depth=0))),
              lambda: setattr(xsearch, 'crest_tension_note', original_note),
              leg_crest_tension_note, fails)

    # 6-8. Each threshold of the crest note removed in turn.
    for label, name, value in (("no slice-count threshold", 'CREST_TENSION_MIN_SLICES', 1),
                               ("no tension threshold", 'CREST_TENSION_MIN_RATIO', 0.0),
                               ("slivers counted", 'CREST_SLIVER_FRAC', 0.0)):
        was = getattr(xsearch, name)
        _mutation(label,
                  lambda name=name, value=value: setattr(xsearch, name, value),
                  lambda name=name, was=was: setattr(xsearch, name, was),
                  leg_crest_tension_threshold, fails)
    def suction_silences(df, sd):
        if 'c_suction' in df.columns and (df['c_suction'].values > 0).any():
            return None
        return original_note(df, sd)

    _mutation("suction strength silences the advice",
              lambda: setattr(xsearch, 'crest_tension_note', suction_silences),
              lambda: setattr(xsearch, 'crest_tension_note', original_note),
              leg_crest_tension_threshold, fails)
    was_cols = xsearch._SUPPORT_COLUMNS
    _mutation("reinforcement ignored",
              lambda: setattr(xsearch, '_SUPPORT_COLUMNS', ()),
              lambda: setattr(xsearch, '_SUPPORT_COLUMNS', was_cols),
              leg_crest_tension_threshold, fails)

    # 4. The old catch-all: every unmapped message becomes a convergence failure.
    _mutation("catch-all class",
              lambda: setattr(solve, 'failure_kind',
                              lambda msg: original_kind(msg) or 'not_converged'),
              lambda: setattr(solve, 'failure_kind', original_kind),
              leg_breakdown_only_from_read_messages, fails)
    return fails


LEGS = [
    ("the closed form is the shipped residual", leg_closed_form_is_the_shipped_residual),
    ("the critical circle has no admissible root", leg_critical_circle_has_no_admissible_root),
    ("the pinned band case does not overclaim", leg_band_case_does_not_overclaim),
    ("the early refusal is inert under the full cascade", leg_early_refusal_is_inert),
    ("both facings agree", leg_both_facings_agree),
    ("the general case is measured", leg_general_case_is_measured_not_assumed),
    ("the search discloses what it could not solve", leg_search_discloses),
    ("the breakdown comes only from read messages", leg_breakdown_only_from_read_messages),
    ("the phrases read as approved", leg_phrases_read_as_approved),
    ("the docs quote the line that is printed", leg_docs_quote_matches_the_shipped_line),
    ("the crest-tension advice", leg_crest_tension_note),
    ("a crack deeper than the slide", leg_crack_deeper_than_the_slide),
    ("the crest-tension threshold", leg_crest_tension_threshold),
    ("a clean search stays silent", leg_clean_search_is_silent),
    ("mutations", leg_mutations),
]


def run():
    failures = []
    for label, fn in LEGS:
        print(f"{label}:")
        failures += fn()
    return failures


def main():
    failures = run()
    if failures:
        print("\nFAILED:")
        for f in failures:
            print(f"  {f}")
        raise SystemExit(1)
    print("\nPASS: surfaces with no admissible solution are classified as that and "
          "no more, refused without iterating, and disclosed by the search that "
          "met them.")


if __name__ == "__main__":
    main()
