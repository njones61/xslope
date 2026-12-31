"""Spencer's sweep descends from all its starts at once, and ends where SciPy does.

Where Spencer's method finds no admissible root from its usual starts, it descends
from a grid of starting values spread across the admissible band and collects every
crossing they reach (`sweep_the_band` in `solve.spencer`). `xslope.descents.descend`
takes those descents together, in array operations. It is SciPy's bounded
`least_squares` written out for two unknowns, so the crossings, and with them the
factor of safety chosen among them, must be the ones SciPy finds a start at a time.

WHAT IS CHECKED

* on slip surfaces of three benchmarks where the sweep runs, the end point of every
  start against SciPy's own from the same start, on the residuals the solver uses;
* the same on a plain test problem whose solution stands on a bound;
* Spencer's residuals and band taken many points at a time equal those taken one at
  a time, to the last digit: Newton's line search relies on it;
* a mutation: a sweep that starts from one point misses a crossing and is caught.

Run directly:  PYTHONPATH=. python3 test/spencer_descents_check.py
"""

import contextlib
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from scipy.optimize import least_squares  # noqa: E402

import spencer_root_check as roots  # noqa: E402
from xslope import descents, solve  # noqa: E402

#: Every third start of the 126: SciPy takes them one at a time.
EVERY = 3


def _surfaces():
    for name, spec in roots.DISPUTED.items():
        yield name, roots._disputed_slices(spec), 8.0
    # a circle through a reinforced wall on which Spencer has no solution
    yield 'vp087', roots._disputed_slices(dict(
        model=os.path.join(roots.CORPUS, 'vp087.xlsx'), num_slices=40,
        circle=dict(Xo=-5.713, Yo=17.64995, Depth=1.49377421875,
                    R=16.15617578125))), None


@contextlib.contextmanager
def _no_simpler_answer():
    """Spencer without the simpler method's answer, which on VP9 leads Newton to the
    root before the sweep is needed."""
    real = solve._simpler_answer
    solve._simpler_answer = lambda df: None
    try:
        yield
    finally:
        solve._simpler_answer = real


def _sweep_inputs(df, theta_seed):
    """What `spencer` hands `descend` on this slice table."""
    calls, real = [], descents.descend

    def spy(fun, starts, lb, ub, **kw):
        calls.append((fun, np.array(starts, dtype=float), lb, ub, kw))
        return real(fun, starts, lb, ub, **kw)

    if theta_seed is not None and df.attrs.get(
            'right_facing', df['y_cb'].iat[0] > df['y_cb'].iat[-1]):
        theta_seed = -theta_seed
    descents.descend = spy
    try:
        solve.spencer(df.copy(), theta_seed=theta_seed)
        if not calls:                               # VP9
            with _no_simpler_answer():
                solve.spencer(df.copy(), theta_seed=theta_seed)
    finally:
        descents.descend = real
    return calls


def _scipy_ends(fun, starts, lb, ub, max_nfev=200):
    return np.array([
        least_squares(lambda x: fun(x[None, :])[0], s, bounds=(lb, ub), xtol=1e-12,
                      ftol=1e-12, max_nfev=max_nfev).x for s in starts])


def leg_the_ends_are_scipys():
    fails = []
    for name, df, seed in _surfaces():
        calls = _sweep_inputs(df, seed)
        if not calls:
            fails.append(f"{name}: the sweep did not run, so nothing was compared")
            continue
        fun, starts, lb, ub, kw = calls[0]
        ours = descents.descend(fun, starts, lb, ub, **kw)[::EVERY]
        theirs = _scipy_ends(fun, starts[::EVERY], lb, ub, **kw)
        apart = np.max(np.abs(ours - theirs), axis=1)
        solved = np.sum(fun(theirs) ** 2, axis=1) < 1e-16
        if apart.max() > 1e-5:
            fails.append(f"{name}: {int((apart > 1e-5).sum())} of {len(apart)} starts "
                         f"end away from SciPy's, by up to {apart.max():.3g}")
        else:
            print(f"  {name:8s} {len(apart)} starts end within {apart.max():.1e} of "
                  f"SciPy's; {int(solved.sum())} of them on a crossing")
    return fails


def leg_a_solution_on_a_bound():
    """Rosenbrock's residuals with the minimum outside the box."""
    def fun(x):
        return np.column_stack((10 * (x[:, 1] - x[:, 0] ** 2), 1 - x[:, 0]))

    lb, ub = [-2.0, -1.0], [0.6, 2.0]
    starts = np.array([(a, b) for a in (-2.0, -1.2, 0.1, 0.6) for b in (-1.0, 0.3, 1.9)])
    ours = descents.descend(fun, starts, lb, ub)
    apart = np.max(np.abs(ours - _scipy_ends(fun, starts, lb, ub)), axis=1)
    if apart.max() > 1e-6:
        return [f"on the bounded test problem a start ends {apart.max():.3g} from "
                f"SciPy's"]
    print(f"  {len(starts)} starts end within {apart.max():.1e} of SciPy's, at "
          f"x = {ours[0][0]:.3f} on the bound")
    return []


def leg_many_points_read_as_one():
    fails = []
    for name, df, _seed in _surfaces():
        box = {}
        solve.spencer(df.copy(), residual_hook=lambda f: box.setdefault('f', f))
        F = np.geomspace(0.05, 10.0, 60)
        th = np.linspace(-1.2, 1.2, 60)
        R1, R2, _, _ = box['f'](F[:, None], th[:, None])
        one = np.array([box['f'](float(a), float(b))[:2] for a, b in zip(F, th)])
        alpha, tan_p = np.radians(df['alpha'].values), np.tan(np.radians(df['phi'].values))
        lo, hi = solve.spencer_theta_bounds(alpha, tan_p, F, 0.5)
        ends = np.array([solve.spencer_theta_bounds(alpha, tan_p, float(a), 0.5)
                         for a in F])
        if not (np.array_equal(R1, one[:, 0]) and np.array_equal(R2, one[:, 1])):
            fails.append(f"{name}: the residuals of 60 points taken together are not "
                         f"those taken one at a time")
        elif not (np.array_equal(lo, ends[:, 0]) and np.array_equal(hi, ends[:, 1])):
            fails.append(f"{name}: the band at 60 factors of safety taken together is "
                         f"not the band taken one at a time")
        else:
            print(f"  {name:8s} residuals and band identical at 60 points")
    return fails


def leg_mutation():
    grid = solve.SPENCER_SWEEP_GRID
    with _no_simpler_answer():
        clean = roots.leg_two_roots_inside_the_band()
        solve.SPENCER_SWEEP_GRID = (1, 1)
        try:
            caught = roots.leg_two_roots_inside_the_band()
        finally:
            solve.SPENCER_SWEEP_GRID = grid
    if clean:
        return [f"the full sweep fails the two-root surfaces: {clean}"]
    if not caught:
        return ["a sweep from one start passed the two-root surfaces"]
    print(f"  a sweep from one start -> caught ({len(caught)} failure(s))")
    return []


LEGS = [
    ("every start ends where SciPy's does", leg_the_ends_are_scipys),
    ("a solution on a bound", leg_a_solution_on_a_bound),
    ("many points at a time", leg_many_points_read_as_one),
    ("mutation", leg_mutation),
]


def run():
    failures = []
    for label, fn in LEGS:
        print(f"[{label}]")
        try:
            failures.extend(fn())
        except Exception as e:
            failures.append(f"{label}: raised {type(e).__name__}: {e}")
    return failures


if __name__ == '__main__':
    fails = run()
    if fails:
        print("\nFAILURES:")
        for f in fails:
            print("  -", f)
        sys.exit(1)
    print("\nSpencer's sweep: all legs pass")
