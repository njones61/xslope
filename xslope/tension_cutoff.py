"""The limit equilibrium tension cutoff.

Soil carries little or no tension, but the slice equilibrium of a limit equilibrium
method does not know that: near the crest of a slope in cohesive soil, the base of
the uphill slices can come out in tension, and the factor of safety then counts
strength the soil cannot supply. A tension crack drawn by hand removes that zone.
The cutoff finds it.

With the cutoff on (main sheet, Tension cutoff (LEM)), each slice carries the
tensile strength ``t_cut`` of its base material (``xslope.slice.generate_slices``
writes the column; NaN where the material states none, which is no cap). After a
solve, a slice whose base effective normal stress is more tensile than its cap is
cracked. Cracking runs from the uphill end of the surface, where a tension crack
opens at the ground: the uphill run of cracked slices is removed, so the sliding
mass ends at the vertical side of the first slice kept, a dry crack as deep as that
side is tall, and the surface is solved again. This repeats until the uphill slice
is not in tension beyond its cap.

Removing the slices, rather than giving their bases zero strength, keeps the crack
vertical. A zero-strength base on a surface that rises steeply through the capped
soil would drive the mass with the weight of the wedge above it and resist with
nothing, and a search would chase those surfaces: on Slide2's Tutorial 29 a Spencer
search with zero-strength bases reaches 0.44, where the tutorial's answer with a
tension crack, and with Slide2's own tensile-strength option, is 0.73. Removing the
slices gives 0.741 on the critical surface of XSLOPE's search with the crack drawn
by hand, which finds 0.740.

A surface whose solve fails (Spencer often finds no admissible solution until the
crack opens) is cracked further, to the shortest longer crack the method solves:
the search steps out by 1, 2, 4, ... slices and bisects back, and the crack grows
from there by the slices still in tension. When no crack length solves, the
uncracked surface's failure is reported. Those trial solves are quick ones where
the method offers it (Spencer's ``quick``), which skip the sweep that proves no
solution exists; the solve the cutoff settles on is a full one.

The cutoff wraps each limit equilibrium method in ``xslope.solve`` and the
multi-stage procedures in ``xslope.advanced`` (rapid drawdown and the two-stage
seismic analysis), which solve their stages on the method without it: a crack is
found on the procedure's governing answer, not stage by stage, so the stages always
solve the same slices.
"""

import functools
import inspect

import numpy as np


#: The fewest slices a cutoff leaves in the sliding mass.
MIN_SLICES_KEPT = 3


def tension_caps(slice_df):
    """Each slice's tensile strength, or None when the cutoff is off for this slice
    table (no ``t_cut`` column, or no slice whose material states a cap)."""
    if 't_cut' not in slice_df.columns:
        return None
    caps = slice_df['t_cut'].to_numpy(dtype=float)
    return caps if np.isfinite(caps).any() else None


def without_tension_cutoff(fn):
    """``fn`` without the tension cutoff, for a procedure that applies the cutoff
    around its own stages; ``fn`` itself when it has none."""
    return getattr(fn, '_without_tension_cutoff', fn)


def _uphill_first(slice_df):
    """Slice positions from the uphill end of the surface down."""
    n = len(slice_df)
    rf = slice_df.attrs.get('slicer_right_facing')
    if rf is None:
        rf = slice_df.attrs.get('right_facing')
    if rf is None:
        rf = slice_df['y_lb'].iat[0] > slice_df['y_rb'].iat[-1]
    rf = bool(rf)
    return rf, (np.arange(n) if rf else np.arange(n)[::-1])


def _crack_of(sub, right_facing):
    """Where the crack stands on a trimmed slice table: its x, the elevations of
    its bottom (the slip surface) and top (the ground), and its depth."""
    if right_facing:
        x, y_b, y_t = (float(sub['x_l'].iat[0]), float(sub['y_lb'].iat[0]),
                       float(sub['y_lt'].iat[0]))
    else:
        x, y_b, y_t = (float(sub['x_r'].iat[-1]), float(sub['y_rb'].iat[-1]),
                       float(sub['y_rt'].iat[-1]))
    return {'x': x, 'y_bottom': y_b, 'y_top': y_t, 'depth': y_t - y_b}


def with_tension_cutoff(fn):
    """``fn(slice_df, ...) -> (success, result)`` with the tension cutoff applied
    whenever ``slice_df`` carries tensile strengths (:func:`tension_caps`).

    ``fn`` must write each slice's base effective normal force to
    ``slice_df['n_eff']``, as every limit equilibrium method does. Where the cutoff
    removes slices it removes them from the caller's ``slice_df`` too, in place, so
    the slices a caller plots or tabulates are the ones that were solved; the result
    and ``slice_df.attrs['tension_cutoff']`` both say how many were removed and
    where the crack stands.
    """
    try:
        takes_quick = 'quick' in inspect.signature(fn).parameters
    except (TypeError, ValueError):
        takes_quick = False

    @functools.wraps(fn)
    def wrapped(slice_df, *args, **kwargs):
        caps = tension_caps(slice_df)
        if caps is None:
            out = fn(slice_df, *args, **kwargs)
            # A table an earlier solve already cracked may have no capped slice
            # left; it still ends at that crack.
            if (slice_df.attrs.get('tension_cutoff') or {}).get('slices_removed'):
                return _annotate(out, slice_df, 0, None)
            return out
        return _solve_with_cutoff(fn, takes_quick, slice_df, caps, args, kwargs)

    wrapped._without_tension_cutoff = fn
    return wrapped


def _solve_with_cutoff(fn, takes_quick, slice_df, caps, args, kwargs):
    n = len(slice_df)
    right_facing, up = _uphill_first(slice_df)
    # The uphill run of slices whose base material has a cap: the most the crack
    # can take.
    K = 0
    for i in up:
        if np.isfinite(caps[i]) and K < n - MIN_SLICES_KEPT:
            K += 1
        else:
            break
    if K == 0:
        out = fn(slice_df, *args, **kwargs)
        return _annotate(out, slice_df, 0, None)

    dl = slice_df['dl'].to_numpy(dtype=float)
    w = np.abs(slice_df['w'].to_numpy(dtype=float))
    # A base reads as in tension when its stress is below -cap by more than round-off
    # on the slice stresses of this surface.
    tol = 1e-9 * max(float(np.max(w / np.where(dl > 0, dl, 1.0))), 1.0)

    def trimmed(k):
        sub = (slice_df.iloc[k:] if right_facing else slice_df.iloc[:n - k]).copy()
        sub.reset_index(drop=True, inplace=True)
        sub.attrs = dict(slice_df.attrs)
        if k:
            # The trimmed table's ends no longer both reach the ground, so its facing
            # cannot be read off its end elevations.
            sub.attrs['right_facing'] = right_facing
        return sub

    memo = {}

    def attempt(k, full=False):
        """Solve with the uphill k slices removed: (success, result, the length of
        the uphill run still in tension beyond its cap, the solved table)."""
        key = (k, full or not takes_quick)
        if key in memo:
            return memo[key]
        sub = trimmed(k)
        kw = dict(kwargs)
        if takes_quick and not full:
            kw['quick'] = True
        ok, res = fn(sub, *args, **kw)
        run = 0
        if ok:
            sig = sub['n_eff'].to_numpy(dtype=float) / np.where(
                sub['dl'].to_numpy(dtype=float) > 0, sub['dl'].to_numpy(dtype=float), 1.0)
            kept = up[k:]
            order = (range(len(sub)) if right_facing else range(len(sub) - 1, -1, -1))
            for j, i in zip(order, kept):
                if np.isfinite(caps[i]) and sig[j] < -caps[i] - tol:
                    run += 1
                else:
                    break
        memo[key] = (ok, res, run, sub)
        return memo[key]

    def clean(k):
        ok, _res, run, _sub = attempt(k)
        return ok and run == 0

    def first_solved(f):
        """The shortest crack longer than ``f``, up to K slices, that the method
        solves, or None. A method that cannot solve a surface with a short crack can
        fail on a long one too (a handful of slices at the toe), so the search steps
        out from the failure by 1, 2, 4, ... slices and bisects back between the last
        length that failed and the first that solved."""
        step, last_fail = 1, f
        while True:
            t = min(f + step, K)
            if attempt(t)[0]:
                break
            last_fail = t
            if t == K:
                return None
            step *= 2
        lo, hi = last_fail, t
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if attempt(mid)[0]:
                hi = mid
            else:
                lo = mid
        return hi

    # Grow the crack by the run in tension while the solves succeed. A failed solve
    # moves the crack to the shortest longer one the method solves, and growth goes on
    # from there. A run that would pass the capped slices is settled by bisection for
    # the shortest clean length.
    k = 0
    stepped = False          # whether some of the k slices were removed by a step
    while True:
        ok, _res, run, _sub = attempt(k)
        if ok and run == 0:
            break
        if ok and k + run <= K:
            k += run
            continue
        if ok:
            lo, hi = k, K
            if clean(hi):
                while hi - lo > 1:
                    mid = (lo + hi) // 2
                    if clean(mid):
                        hi = mid
                    else:
                        lo = mid
                k = hi
            elif attempt(K)[0]:
                k = K
            break
        s = first_solved(k) if k < K else None
        if s is None:
            break
        k, stepped = s, True

    # Settle on a full solve at that length, reusing the trial's solve where it was
    # already a full one.
    ok, res, run, sub = attempt(k)
    if takes_quick and (not ok or not isinstance(res, dict) or res.get('quick_unsettled', True)):
        ok, res, run, sub = attempt(k, full=True)
    if not ok:
        if k and isinstance(res, str):
            res = (f"{res} (The tension cutoff had removed the {k} uphill "
                   f"slice{'s' if k > 1 else ''}{'' if stepped else ' in tension'}, "
                   f"ending the surface at a crack "
                   f"{_crack_of(sub, right_facing)['depth']:.4g} deep.)")
        return ok, res
    if isinstance(res, dict):
        res = dict(res)
        res.pop('quick_unsettled', None)
    _adopt(slice_df, sub, k, right_facing)
    return _annotate((ok, res), slice_df, k, _crack_of(sub, right_facing) if k else None)


def _adopt(slice_df, sub, k, right_facing):
    """Make the caller's table the solved one: drop the k removed slices in place and
    take every column the solve wrote."""
    n = len(slice_df)
    if k:
        drop = slice_df.index[:k] if right_facing else slice_df.index[n - k:]
        slice_df.drop(index=drop, inplace=True)
        slice_df.reset_index(drop=True, inplace=True)
    for col in sub.columns:
        slice_df[col] = sub[col].to_numpy()
    slice_df.attrs.update(sub.attrs)


def _annotate(out, slice_df, k, crack):
    ok, res = out
    # A table solved again after a cutoff already cracked it (a report re-solving a
    # search's critical surface) still ends at that crack, and a solve that removes
    # more slices deepens it: the record is cumulative.
    prior = slice_df.attrs.get('tension_cutoff') or {}
    removed = int(prior.get('slices_removed') or 0)
    if crack:
        info = {'slices_removed': removed + int(k), **crack}
    elif removed:
        info = dict(prior)
    else:
        info = {'slices_removed': 0}
    slice_df.attrs['tension_cutoff'] = info
    if ok and isinstance(res, dict):
        res = dict(res)
        res['tension_cutoff'] = info
    return ok, res


def crack_face(slice_df):
    """The crack a cutoff opened on this solved slice table, as its bottom and top
    points ``((x, y_bottom), (x, y_top))``, or None where it opened none."""
    info = getattr(slice_df, 'attrs', {}).get('tension_cutoff') if slice_df is not None else None
    if not info or not info.get('slices_removed'):
        return None
    return (info['x'], info['y_bottom']), (info['x'], info['y_top'])


def surface_to_crack(failure_surface, slice_df):
    """The slip surface as far as the solved slices reach: the whole of
    ``failure_surface`` where the cutoff opened no crack, and otherwise the part
    below the sliding mass, ending at the crack's bottom."""
    if failure_surface is None or crack_face(slice_df) is None:
        return failure_surface
    from shapely.geometry import LineString, MultiLineString
    from shapely.ops import clip_by_rect, linemerge
    x0 = float(slice_df['x_l'].min())
    x1 = float(slice_df['x_r'].max())
    minx, miny, maxx, maxy = failure_surface.bounds
    clipped = clip_by_rect(failure_surface, x0, miny - 1.0, x1, maxy + 1.0)
    if isinstance(clipped, MultiLineString):
        clipped = linemerge(clipped)
    if isinstance(clipped, LineString) and not clipped.is_empty:
        return clipped
    return failure_surface
