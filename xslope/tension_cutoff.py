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

Base tension is the only test. Behind a steep face in clay the upper part of every
vertical section is in tension, and where the sections are short enough the net
interslice force on all of them is tensile: a crack at the head relieves only the
section it opens on, so a cutoff that also cracked interslice tension would crack
the whole mass (on the 25 ft nailed clay wall of Slide2's verification problem 60
it cracks 23 ft and reaches 0.46). Duncan, Wright and Brandon (2014, Sec. 7.7.1)
find the crack on Tschebotarioff's vertical cut in clay from base tension.

Removing the slices, rather than giving their bases zero strength, keeps the crack
vertical. A zero-strength base on a surface that rises steeply through the capped
soil would drive the mass with the weight of the wedge above it and resist with
nothing, and a search would chase those surfaces: on Slide2's Tutorial 29 a Spencer
search with zero-strength bases reaches 0.44, where the tutorial's answer with a
tension crack, and with Slide2's own tensile-strength option, is 0.73. Removing the
slices gives 0.741 on the critical surface of XSLOPE's search with the crack drawn
by hand, which finds 0.740.

Removing whole slices finds the slice the crack falls in, and the crack is then
placed inside it: where the slice table can be sliced again (``generate_slices``
puts a ``CrackReslicer`` on it), the surface is sliced with a drawn crack whose
depth is bisected inside that slice for the shallowest at which the slice against
the crack is not in tension beyond its cap. The answer is then the one found by
hand, a drawn crack deepened until the tension at its foot is gone. A crack left at
a slice edge runs up to one slice deeper than that, and where the base tension
clears before the factor of safety bottoms out (DW&B 2014, Fig. 14.13), the extra
slice lowers the factor of safety: by 1.1% on Slide2's verification problem 64, where
a slice near the crest is 4.7 ft wide.

A surface whose solve fails (Spencer often finds no admissible solution until the
crack opens) is cracked further, to the shortest longer crack the method solves:
the search steps out by 1, 2, 4, ... slices and bisects back, and the crack grows
from there by the slices still in tension. The crack is kept only where a solved
surface showed tension at a crack no longer than it. Without one nothing says that
tension put the crack there: a surface whose toe is kinked can have no solution at
any crack until most of it is gone, and the first length that solves then has a low
factor of safety for want of the soil and the reinforcement removed (Slide2's
verification problem 60 with its toe point 0.84 ft up the wall solves first at an
11 ft crack, past two nails). Such a surface, and one no crack length solves,
reports the uncracked surface's failure. Those trial solves are quick ones where
the method offers it (Spencer's ``quick``), which skip the sweep that proves no
solution exists and the check of a disputed root. A quick trial can fail where the
full solve succeeds, but a failure matters only where no tension shows between it
and the crack the cutoff arrives at: past a crack that solves and is still in
tension, the crack has to deepen whatever the shorter one would have said. So the
crack is found on quick trials first, and where a failed one could matter it is
found again with each failure confirmed by a full solve (about 0.2 s each for
Spencer, against milliseconds for a quick one that solves). The length the cutoff settles on is
solved in full unless its quick solve already returned the root the full solve
would.

A search solves hundreds of surfaces, so the cutoff first aims at the crack instead
of growing it: the base stresses of one solved table show where the tension ends,
and a few solves with a crack drawn near there close in on it (``aimed`` below). A
crack found that way is accepted only where it leaves the slice against it out of
tension and the crack one depth step shallower, on the same steps the placement
uses, solves with that slice in tension. Anything else is left to the growth and
placement above. On a circle in phi = 0 soil Spencer's equations can have two
solutions with one factor of safety, their side forces some 50 degrees apart, and
the steep one puts the uphill bases in large tension whatever the crack. So where
the two cracks come out on different solutions, the shallower is solved again from
the clean one's, and its tension counts only if it is still there.

No crack is put where the ground is under standing water. A crack there fills, and the
water in it pushes the mass out as hard as the pore pressure on the bases it replaced,
so it hardly changes the factor of safety. A dry one leaves the pool pushing on the
slope with nothing against it: on Slide2's verification problem 70, whose crest is
under 30 ft of water, a dry crack 4 ft deep takes Spencer from 1.594 to 2.263, and the
same crack full of water gives 1.590. A crack depth the user enters follows the same rule
(``xslope.slice._failure_surface_and_crack``).

The cutoff wraps each limit equilibrium method in ``xslope.solve`` and the
multi-stage procedures in ``xslope.advanced`` (rapid drawdown and the two-stage
seismic analysis), which solve their stages on the method without it: a crack is
found on the procedure's governing answer, not stage by stage, so the stages always
solve the same slices.
"""

import functools
import hashlib
import inspect

import numpy as np


#: The fewest slices a cutoff leaves in the sliding mass.
MIN_SLICES_KEPT = 3

#: How many times the cutoff halves the depth range of the slice its crack falls in
#: when it places the crack inside that slice: to 1/64 of the slice's range.
PLACE_STEPS = 6

#: The most cracks the cutoff tries when it aims at the crack before it leaves the
#: surface to the growth and placement.
AIM_TRIALS = 12

#: How far apart, in degrees, the side force inclinations of cracks one depth step
#: apart can be and still belong to the same solution of Spencer's equations.
SAME_SOLUTION_DEG = 2.0

#: The slice-table attributes ``xslope.slice.generate_slices`` writes, which a
#: table sliced again replaces as a set.
SLICER_ATTRS = ('slicer_right_facing', 'facing_note', 'pile_report',
                'reinf_crossings', 'mat_breakdown', 'right_facing', 'reslice',
                'slicer_inputs', 'standing_water', 'no_crack',
                'missed_crack')

#: The slice-table columns that carry the model's strengths, weights, water, and loads.
SLICER_INPUT_COLUMNS = ('w', 'kw', 'kvw', 'c', 'phi', 'c1', 'phi1', 'd', 'psi', 'u', 'u2',
                        'dload', 'dload2', 'lload', 'p', 't', 't_cut')


def tension_caps(slice_df):
    """Each slice's tensile strength, or None when the cutoff is off for this slice
    table (no ``t_cut`` column, or no slice whose material states a cap)."""
    if 't_cut' not in slice_df.columns:
        return None
    caps = slice_df['t_cut'].to_numpy(dtype=float)
    return caps if np.isfinite(caps).any() else None


def slicer_inputs(slice_df):
    """A fingerprint of a slice table's input columns. ``generate_slices`` keeps it on
    the table (``attrs['slicer_inputs']``), and a table that no longer matches it was
    changed after it was sliced."""
    h = hashlib.blake2b(digest_size=8)
    for col in SLICER_INPUT_COLUMNS:
        if col in slice_df.columns:
            h.update(slice_df[col].to_numpy(dtype=float).tobytes())
    return h.hexdigest()


def follow_inputs(slice_df, **inputs):
    """For code that rewrites a slice table's input columns instead of slicing again
    (a Monte Carlo realization's strengths, the seismic force at a trial k): gives the
    table's re-slicer the model inputs the new columns stand for, by their
    ``slope_data`` keys. Without this the cutoff would place its crack on a table sliced
    from the old inputs. Does nothing on a table with the cutoff off."""
    reslice = slice_df.attrs.get('reslice')
    if reslice is not None:
        slice_df.attrs['reslice'] = reslice.with_inputs(**inputs)
        slice_df.attrs['slicer_inputs'] = slicer_inputs(slice_df)


class UncrackedSlices:
    """The slice table as it was before a method's cutoff cracked it, kept on the
    cracked table under ``attrs['uncracked']``: each method opens a crack of its own,
    so another method given the cracked table starts from these slices.

    ``solver`` names the method that opened the crack, and ``inputs`` is the
    :func:`slicer_inputs` of the cracked table, which no longer matches once its inputs
    are changed: the changed table is then the one to solve. Copies of a slice table
    share one of these, so it is never changed in place."""

    def __init__(self, table, solver, inputs=None):
        self.table, self.solver, self.inputs = table, solver, inputs

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self


#: The methods that judge their roots against a moment method's factor of safety on the
#: same slices (``xslope.solve._force_closure_root``), and the slice-table attribute
#: that holds the one to use where the moment method cannot solve the cracked slices.
JUDGED_BY_MOMENT = ('corps', 'lowe')
MOMENT_BEFORE_CRACK = 'moment_before_crack'


class MomentBeforeCrack:
    """The moment factor of safety of a surface before the cutoff cracked it, Bishop's
    on a circular surface and Spencer's otherwise, solved when it is first asked for.
    It is on a table's attributes only while the cutoff is solving that table, and
    copies of the table share it."""

    def __init__(self, table):
        self._table, self._solved = table, None

    def fs(self):
        if self._solved is None:
            from . import solve
            method = solve.bishop if solve._has_circle_center(self._table) else solve.spencer
            self._solved = (solve._solved_fs(without_tension_cutoff(method), self._table),)
        return self._solved[0]

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self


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


def standing_water(slope_data):
    """The (x, pressure) points of each pool that stands on a model's ground, as
    ``xslope.water.with_water_loads`` derives it (before drawdown, where there is one).
    ``generate_slices`` keeps it on the table (``attrs['standing_water']``)."""
    from .water import derived_blocks, with_water_loads
    return [[(float(p['X']), float(p['Normal'])) for p in block]
            for block in derived_blocks(with_water_loads(slope_data))]


def under_water(pools, x):
    """Whether the ground at ``x`` is under one of the pools :func:`standing_water` gives."""
    for pool in pools or ():
        xs, ps = zip(*pool)
        if xs[0] <= x <= xs[-1] and np.interp(x, xs, ps) > 1e-6 * max(ps):
            return True
    return False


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


def _bar_at_crack(sub):
    """Whether a reinforcement line pulls on this table across its tension crack."""
    return any(r.get('at_crack') and r['T'] > 0
               for r in sub.attrs.get('reinf_crossings') or [])


def _bars_across(sub, k, right_facing, reslice):
    """The reinforcement of a table whose k uphill slices were removed: a line that
    crossed one of their bases now crosses the crack, and pulls on the slice against it."""
    from .slice import _bar_sums, _crack_record
    end = 0 if right_facing else len(sub) - 1
    shift = k if right_facing else 0
    records = [{**r, 'slice': r['slice'] - shift} for r in sub.attrs['reinf_crossings']
               if 0 < r['slice'] - shift <= len(sub) and not r.get('at_crack')]
    crack = _crack_of(sub, right_facing)
    crossed = [(r['line'], r['x'], r['y']) for r in records]
    for hit in reslice.bars_at_crack(crack['x'], crack['y_bottom'], crack['y_top'], crossed):
        records.append(_crack_record(hit, end + 1))
        for col, value in _bar_sums(hit).items():
            sub.loc[end, col] += value
    sub.attrs['reinf_crossings'] = records


def with_tension_cutoff(fn):
    """``fn(slice_df, ...) -> (success, result)`` with the tension cutoff applied
    whenever ``slice_df`` carries tensile strengths (:func:`tension_caps`).

    ``fn`` must write each slice's base effective normal force to
    ``slice_df['n_eff']``, as every limit equilibrium method does. Where the cutoff
    cracks the surface it changes the caller's ``slice_df`` too, in place: it removes
    the slices, or, where the crack was placed inside a slice, makes the table the
    one sliced again with the crack, so the slices a caller plots or tabulates are
    the ones that were solved. The result and ``slice_df.attrs['tension_cutoff']``
    both say where the crack stands and how many slices of the original table it
    took.

    A table another method already cracked is solved from the slices it had before
    (:class:`UncrackedSlices`), so the order methods run in does not change their
    answers. The method that opened the crack keeps it when it solves the table again.
    """
    try:
        signature = inspect.signature(fn)
        params = signature.parameters
    except (TypeError, ValueError):
        signature, params = None, ()
    takes_quick, takes_seeds = 'quick' in params, 'theta_seed' in params

    def solver_of(slice_df, args, kwargs):
        """What decides the crack: the method, or the one a drawdown or two-stage
        seismic procedure runs, and Morgenstern-Price's interslice function."""
        given = {}
        if signature is not None:
            try:
                given = signature.bind_partial(slice_df, *args, **kwargs).arguments
            except TypeError:
                pass
        return given.get('method_name') or fn.__name__, given.get('f_type')

    def keep_uncracked(slice_df, args, kwargs):
        before = slice_df.attrs.get('uncracked')
        if before is not None:
            slice_df.attrs['uncracked'] = UncrackedSlices(
                before.table, solver_of(slice_df, args, kwargs), slicer_inputs(slice_df))

    @functools.wraps(fn)
    def wrapped(slice_df, *args, **kwargs):
        before = slice_df.attrs.get('uncracked')
        if before is not None:
            if before.inputs != slicer_inputs(slice_df):
                del slice_df.attrs['uncracked']
                before = None
            elif before.solver != solver_of(slice_df, args, kwargs):
                sub = before.table.copy()
                out = wrapped(sub, *args, **kwargs)
                if out[0]:
                    _replace(slice_df, sub)
                    for key in ('uncracked', 'tension_cutoff'):
                        slice_df.attrs.pop(key, None)
                    slice_df.attrs.update(sub.attrs)
                return out
        caps = tension_caps(slice_df)
        if fn.__name__ not in JUDGED_BY_MOMENT or (caps is None and before is None):
            return solved(slice_df, caps, args, kwargs)
        slice_df.attrs[MOMENT_BEFORE_CRACK] = MomentBeforeCrack(
            slice_df if before is None else before.table)
        try:
            return solved(slice_df, caps, args, kwargs)
        finally:
            slice_df.attrs.pop(MOMENT_BEFORE_CRACK, None)

    def solved(slice_df, caps, args, kwargs):
        if caps is None:
            out = fn(slice_df, *args, **kwargs)
            keep_uncracked(slice_df, args, kwargs)
            # A table an earlier solve already cracked may have no capped slice
            # left; it still ends at that crack.
            if (slice_df.attrs.get('tension_cutoff') or {}).get('slices_removed'):
                return _annotate(out, slice_df, 0, None)
            return out
        # A table changed after it was sliced, by code that did not say what for
        # (follow_inputs), can't be sliced again: that would undo the change. Its crack
        # stays at a slice edge.
        reslice = slice_df.attrs.get('reslice')
        if not (callable(reslice)
                and slice_df.attrs.get('slicer_inputs') == slicer_inputs(slice_df)):
            reslice = None
        out = _solve_with_cutoff(fn, takes_quick, takes_seeds, slice_df, caps, reslice,
                                 args, kwargs)
        # What the solve itself wrote (the tangent strengths of a curved envelope, a
        # drawdown's stage strengths) is not a change of the inputs.
        if reslice is not None:
            slice_df.attrs['slicer_inputs'] = slicer_inputs(slice_df)
        keep_uncracked(slice_df, args, kwargs)
        return out

    wrapped._without_tension_cutoff = fn
    return wrapped


def _solve_with_cutoff(fn, takes_quick, takes_seeds, slice_df, caps, reslice, args,
                       kwargs):
    n = len(slice_df)
    right_facing, up = _uphill_first(slice_df)
    # The uphill run of slices whose base material has a cap, on ground clear of
    # standing water: the most the crack can take.
    head, foot = ('x_l', 'x_r') if right_facing else ('x_r', 'x_l')
    K = 0
    pools = slice_df.attrs.get('standing_water')
    for i in up if not under_water(pools, slice_df[head].iat[up[0]]) else ():
        if (np.isfinite(caps[i]) and K < n - MIN_SLICES_KEPT
                and not under_water(pools, slice_df[foot].iat[i])):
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
            if reslice is not None and sub.attrs.get('reinf_crossings') is not None:
                _bars_across(sub, k, right_facing, reslice)
        return sub

    def judged(sub):
        """A table sliced again, with the moment factor of safety its method's answers
        are judged against (:class:`MomentBeforeCrack`), which the slicer cannot write."""
        if MOMENT_BEFORE_CRACK in slice_df.attrs:
            sub.attrs[MOMENT_BEFORE_CRACK] = slice_df.attrs[MOMENT_BEFORE_CRACK]
        return sub

    def reach(sub):
        """How far down the surface from its uphill end a table's crack stands."""
        x = _crack_of(sub, right_facing)['x']
        return x if right_facing else -x

    memo = {}
    drawn = {}
    barred = []              # drawn crack depths that failed with a bar at the crack
    tense = []               # drawn crack depths that solved with tension at the crack
    failed_at = []           # where the cracks of the failed quick trials stand
    tense_at = []            # where the cracks that solved with tension stand
    confirm = False          # whether a full solve confirms each failed quick trial

    def attempt(k, full=False):
        """Solve with the uphill k slices removed: (success, result, the length of
        the uphill run still in tension beyond its cap, the solved table)."""
        full = full or not takes_quick
        key = (k, full)
        if key in memo:
            if confirm and not full and not memo[key][0]:
                return attempt(k, full=True)
            return memo[key]
        sub = trimmed(k)
        kw = dict(kwargs)
        if not full:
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
        if run:
            tense_at.append(reach(sub))
        if not ok and not full:
            failed_at.append(reach(sub))
            if confirm:
                return attempt(k, full=True)
        return memo[key]

    def clean(k):
        ok, _res, run, _sub = attempt(k)
        return ok and run == 0

    def placed(k):
        """The crack inside a slice, where the table can be sliced again
        (``attrs['reslice']``): the surface sliced with a drawn crack, at the
        shallowest depth at which the slice against the crack solves and is not in
        tension beyond its cap. Returns (result, solved table), or None where the
        table cannot be sliced again or no drawn crack comes out clean down to the
        deepest section of the mass (or the K-th slice edge).

        The removed slices put the crack at the edge of depth ``D[k]`` (the height
        of the side it stands on), with the slice above that edge in tension. The
        depth is bisected inside that slice, between ``D[k-1]`` and ``D[k]``, and
        only inside: a crack drawn exactly at an edge leaves a sliver of a slice at
        the head, which no method solves well. A surface sliced afresh has thinner
        slices than the trimmed table, so its first clean depth can lie before the
        edge below the slice (where the bisection ends at the slice's upper edge, the
        slice above is bisected too) or in a slice beyond ``D[k]`` (where no depth
        inside the slice comes out clean, the next one is tried).
        """
        if reslice is None:
            return None
        top, bot = ('y_lt', 'y_lb') if right_facing else ('y_rt', 'y_rb')
        # The side heights deepen from the head to the deepest section of the mass;
        # a drawn crack can stand only where they do.
        D = [float(slice_df[top].iat[up[0]] - slice_df[bot].iat[up[0]])]
        for i in up[1:K + 1]:
            d = float(slice_df[top].iat[i] - slice_df[bot].iat[i])
            if not d > D[-1]:
                break
            D.append(d)
        last = len(D) - 1
        if last < k:
            return None

        def sliced(d):
            out = reslice(d, right_facing=right_facing)
            if not out or not out[0] or out[1][0] is None:
                return None
            sub = out[1][0]
            if len(sub) < MIN_SLICES_KEPT or 't_cut' not in sub.columns:
                return None
            return judged(sub)

        def trial(d, full=False):
            """(result, table, whether the solve was a full one) where the drawn
            crack d solves clean, else None."""
            full = full or not takes_quick
            key = (d, full)
            if key not in drawn:
                sub = sliced(d)
                if sub is None:
                    drawn[key] = (None, None)
                    return None
                kw = dict(kwargs)
                if not full:
                    kw['quick'] = True
                ok, res = fn(sub, *args, **kw)
                if ok:
                    j = 0 if right_facing else len(sub) - 1
                    cap = float(sub['t_cut'].iat[j])
                    dl_j = float(sub['dl'].iat[j])
                    sig = float(sub['n_eff'].iat[j]) / (dl_j if dl_j > 0 else 1.0)
                    if np.isfinite(cap) and sig < -cap - tol:
                        tense.append(d)
                        tense_at.append(reach(sub))
                        drawn[key] = (True, None)
                    else:
                        drawn[key] = (True, (res, sub, full))
                else:
                    drawn[key] = (False, None)
                    if _bar_at_crack(sub):
                        barred.append(d)
                    if not full:
                        failed_at.append(reach(sub))
            ok, out = drawn[key]
            if ok is False and confirm and not full:
                return trial(d, full=True)
            return out

        def bisect(i):
            """Bisect inside the slice between edges i-1 and i: ((the shallowest clean
            depth found, its trial) or (None, None), whether every depth tried was
            clean, so that the clean ones reach the slice's upper edge)."""
            lo, hi, best = D[i - 1], D[i], None
            for _ in range(PLACE_STEPS):
                mid = 0.5 * (lo + hi)
                t = trial(mid)
                if t is None:
                    lo = mid
                else:
                    hi, best = mid, t
            return (hi, best) if best is not None else (None, None), lo == D[i - 1]

        i = k
        while True:
            (hi, best), reached_top = bisect(i)
            # Not past a bar the method could not solve at: see answer().
            if best is not None or i == last or barred:
                break
            i += 1
        if best is None:
            return None
        while reached_top and i > 1:
            i -= 1
            (h, b), reached_top = bisect(i)
            if b is None:
                break
            hi, best = h, b
        res, sub, full = best
        if not full and (not isinstance(res, dict) or res.get('quick_unsettled', True)):
            sub = sliced(hi)
            ok, res = fn(sub, *args, **kwargs) if sub is not None else (False, None)
            if not ok:
                return None
        return res, sub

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

    def grown():
        """The slices the crack takes, and whether some of them were removed by
        stepping past a failed solve.

        The crack grows by the run in tension while the solves succeed. The tension
        shrinks as the crack deepens, so a growth step that lands clean can overshoot
        the crack that clears it: bisection settles on the shortest clean length in
        the step. A failed solve moves the crack to the shortest longer one the method
        solves, and growth goes on from there. A run that would pass the capped slices
        is settled the same way between the crack and K."""
        def shortest_clean(lo, hi):
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if clean(mid):
                    hi = mid
                else:
                    lo = mid
            return hi

        k, stepped = 0, False
        while True:
            ok, _res, run, _sub = attempt(k)
            if ok and run == 0:
                return k, stepped
            if ok and k + run <= K:
                nxt = k + run
                if clean(nxt):
                    return shortest_clean(k, nxt), stepped
                k = nxt
                continue
            if ok:
                if clean(K):
                    k = shortest_clean(k, K)
                elif attempt(K)[0]:
                    k = K
                return k, stepped
            s = first_solved(k) if k < K else None
            if s is None:
                return k, stepped
            k, stepped = s, True

    def aimed():
        """The crack found by aiming at it, as :func:`answer` returns it, or None where
        the surface needs no crack, cannot be sliced again, or does not settle.

        The depth steps are the ones :func:`placed` bisects to: each slice's range of
        depths in ``2 ** PLACE_STEPS`` parts, never a slice edge itself. The first aim
        is read off the uncracked surface's own solve, or off Bishop's where the
        method has none."""
        ok, _res, run, sub = attempt(0)
        if ok and not run:
            return None
        if reslice is None:
            return None
        y_top, y_bot, x_end = (slice_df[c].to_numpy(dtype=float) for c in (
            ('y_lt', 'y_lb', 'x_l') if right_facing else ('y_rt', 'y_rb', 'x_r')))
        # The slice edges a drawn crack can stand between: how deep each is, and how far
        # down the surface from the head.
        D, S = [], []
        for i in up[:K + 1]:
            d = float(y_top[i] - y_bot[i])
            if D and not d > D[-1]:
                break
            D.append(d)
            S.append(abs(float(x_end[i] - x_end[up[0]])))
        last = len(D) - 1
        if last < 1:
            return None
        N = 2 ** PLACE_STEPS

        def aim(tab):
            """From a solved table: how far its uphill slice is from its cap (negative
            in tension beyond it), and the depth step, a fraction, that would bring the
            uphill slice to its cap, or None where the stresses do not show it."""
            dl_t = tab['dl'].to_numpy(dtype=float)
            g = (tab['n_eff'].to_numpy(dtype=float) / np.where(dl_t > 0, dl_t, 1.0)
                 + tab['t_cut'].to_numpy(dtype=float))
            x0, x1 = tab['x_l'].to_numpy(dtype=float), tab['x_r'].to_numpy(dtype=float)
            if not right_facing:
                g, x0, x1 = g[::-1], x0[::-1], x1[::-1]
            at = np.abs(0.5 * (x0 + x1) - x_end[up[0]])
            j = 1
            if g[0] < -tol:
                clear = np.nonzero(~(g < -tol))[0]
                if not len(clear):
                    return g[0], None
                j = int(clear[0])
            a = j - 1
            if not (np.isfinite(g[a]) and np.isfinite(g[j]) and g[j] > g[a]):
                return g[0], None
            s = (at[a] - g[a] * (at[j] - at[a]) / (g[j] - g[a])
                 - 0.5 * abs(float(x1[0] - x0[0])))
            i = min(max(int(np.searchsorted(S, s)) - 1, 0), last - 1)
            return g[0], (i + min(max((s - S[i]) / (S[i + 1] - S[i]), 0.0), 1.0)) * N

        if ok:
            step = aim(sub)[1]
        else:
            from .solve import bishop
            guess = without_tension_cutoff(bishop)
            sub = trimmed(0)
            if not guess(sub)[0]:
                return None
            g, step = aim(sub)
            if not g < -tol:
                return None
            if step is not None:
                sub = trimmed(min(int(np.ceil(step / N)), last))
                if guess(sub)[0]:
                    step = aim(sub)[1] or step
        if step is None:
            return None

        def sliced(t):
            i, j = divmod(t, N)
            out = reslice(D[i] + (D[i + 1] - D[i]) * j / N, right_facing=right_facing)
            if not out or not out[0] or out[1][0] is None:
                return None
            tab = out[1][0]
            if len(tab) < MIN_SLICES_KEPT or 't_cut' not in tab.columns:
                return None
            return judged(tab)

        def side_angle(res):
            return res.get('theta') if isinstance(res, dict) else None

        def adjacent():
            return lo == hi - (1 if (hi - 1) % N else 2)

        kw = dict(kwargs)
        if takes_quick:
            kw['quick'] = True
        lo, hi = 0, last * N     # the deepest step in tension, the shallowest clean one
        g_lo = g_hi = best = width = angle_lo = None
        solved, settled = [], False
        for _ in range(AIM_TRIALS):
            again = best is not None and g_lo is not None and adjacent()
            if again:
                # Settled, unless the two cracks are on different solutions.
                angle = side_angle(best[0])
                if (not takes_seeds or 'theta_seed' in kw or angle is None
                        or angle_lo is None or abs(angle - angle_lo) <= SAME_SOLUTION_DEG):
                    settled = True
                    break
                kw.update(fs_seed=best[0]['FS'], theta_seed=angle)
                t = lo
            else:
                t = min(max(int(np.ceil(step)), lo + 1), hi - 1)
                if t % N == 0:
                    t += 1 if t + 1 < hi else -1
                if not lo < t < hi:
                    break
            sub = sliced(t)
            if sub is None:
                return None
            ok, res = fn(sub, *args, **kw)
            if not ok:
                lo, g_lo = t, None
                step = t + N / 2 if best is None else 0.5 * (t + hi)
                continue
            g, step = aim(sub)
            if g < -tol:
                lo, g_lo, angle_lo = t, g, side_angle(res)
                if again:
                    settled = True
                    break
            else:
                hi, g_hi, best = t, g, (res, sub)
                if again:
                    # The tension was the other solution's, here and maybe shallower.
                    lo, g_lo, width, solved = 0, None, None, []
            solved.append((t, g))
            if best is not None and g_lo is not None:
                if adjacent():
                    continue
                # Between the two, interpolate, or halve where that did not halve the
                # range last time: the stress jumps where the base changes material.
                if not np.isfinite(g_hi) or (width is not None and hi - lo > 0.5 * width):
                    step = 0.5 * (lo + hi)
                else:
                    step = lo + (hi - lo) * -g_lo / (g_hi - g_lo)
                width = hi - lo
            elif len(solved) > 1 and (g - solved[-2][1]) * (t - solved[-2][0]) > 0:
                # Still on one side: go by the rate the last two cracks show, and from
                # the third on by at least twice the last step.
                t0, g0 = solved[-2]
                far = max(abs(g * (t - t0) / (g - g0)),
                          2 * abs(t - t0) if len(solved) > 2 else 0)
                step = t + far if g < -tol else t - far
            elif step is None:
                step = 0.5 * (lo + hi)
        if not settled:
            return None
        res, sub = best
        if takes_quick and (not isinstance(res, dict) or res.get('quick_unsettled', True)):
            sub = sliced(hi)
            ok, res = fn(sub, *args, **{**kw, 'quick': False})
            if not ok:
                return None
        return True, res, sub, hi // N + 1, True

    def answer():
        """(success, result, solved table, slices removed, whether the crack was
        placed inside a slice)."""
        k, stepped = grown()
        # A crack that parts the soil in front of a bar carries the bar's whole force
        # on the slice against it, and the method can fail there and solve again only
        # where the crack has passed most of the mass. A crack reached across such a
        # failure is not the one that clears the tension: without a shorter answer
        # from the full solves, the surface has no solution.
        if stepped and any(not o and _bar_at_crack(table) for (j, _), (o, _r, _n, table)
                           in memo.items() if j <= k):
            if takes_quick and not confirm:
                return False, None, None, k, False
            return False, attempt(0, full=True)[1], None, k, False
        # Settle on a full solve at that length, reusing the trial's solve where it
        # was already a full one.
        ok, res, run, sub = attempt(k)
        if not ok and takes_quick and not confirm:
            return False, res, sub, k, False
        if takes_quick and (not ok or not isinstance(res, dict)
                            or res.get('quick_unsettled', True)):
            ok, res, run, sub = attempt(k, full=True)
        if not ok:
            if k and isinstance(res, str):
                res = (f"{res} (The tension cutoff had removed the {k} uphill "
                       f"slice{'s' if k > 1 else ''}{'' if stepped else ' in tension'}, "
                       f"ending the surface at a crack "
                       f"{_crack_of(sub, right_facing)['depth']:.4g} deep.)")
            return False, res, sub, k, False
        # The crack found so far stands at a slice edge, and the crack that clears the
        # tension lies inside the slice beyond it: where the table can be sliced
        # again, it is placed there.
        inside = placed(k) if k and run == 0 else None
        if inside is not None:
            res, sub = inside
        # A crack reached by stepping past failed solves counts only where a solved
        # surface showed tension at a crack no longer than it, slice by slice or
        # inside the slice. Otherwise the surface has no solution, as it has without
        # the cutoff.
        if stepped and not any(o and r for (j, _), (o, _res, r, _sub) in memo.items() if j <= k):
            depth = _crack_of(sub, right_facing)['depth']
            if not any(d < depth for d in tense):
                if takes_quick and not confirm:
                    return False, res, sub, k, False
                return False, attempt(0, full=True)[1], sub, k, False
        return True, res, sub, k, inside is not None

    found = aimed()
    ok, res, sub, k, inside = found or answer()
    if takes_quick and not found:
        # Where the quick trials gave no answer, or one of them failed with no tension
        # between it and the crack they found, a full solve there could change the
        # answer: the crack is found again with every failure confirmed.
        if ok and failed_at:
            end, last = reach(sub), max(failed_at)
            ok = any(last < t < end for t in tense_at)
        if not ok:
            confirm = True
            ok, res, sub, k, inside = answer()
    if not ok:
        return ok, res
    if isinstance(res, dict):
        res = dict(res)
        res.pop('quick_unsettled', None)
    if k and 'uncracked' not in slice_df.attrs:
        table = slice_df.copy()
        table.attrs.pop(MOMENT_BEFORE_CRACK, None)
        slice_df.attrs['uncracked'] = UncrackedSlices(table, None)
    if inside:
        _replace(slice_df, sub)
    else:
        _adopt(slice_df, sub, k, right_facing)
    return _annotate((True, res), slice_df, k, _crack_of(sub, right_facing) if k else None)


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


def _replace(slice_df, sub):
    """Make the caller's table, in place, the table sliced again with the crack
    inside a slice: its rows, its columns, and the attributes the slicer writes."""
    m = len(sub)
    if len(slice_df) > m:
        slice_df.drop(index=slice_df.index[m:], inplace=True)
    slice_df.reset_index(drop=True, inplace=True)
    for i in range(len(slice_df), m):
        slice_df.loc[i] = np.nan
    for col in sub.columns:
        slice_df[col] = sub[col].to_numpy()
    for col in [c for c in slice_df.columns if c not in sub.columns]:
        del slice_df[col]
    for key in SLICER_ATTRS:
        slice_df.attrs.pop(key, None)
    slice_df.attrs.update({key: sub.attrs[key] for key in SLICER_ATTRS if key in sub.attrs})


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


def crack_face(slice_df, drawn_depth=None):
    """The tension crack a solved slice table ends at, as its bottom and top points
    ``((x, y_bottom), (x, y_top))``, or None where it ends at the ground: the crack the
    cutoff opened, or else, where the model draws a crack (``drawn_depth``, the main
    sheet's Tension crack depth), the vertical side the uphill slice stands at."""
    if slice_df is None:
        return None
    info = getattr(slice_df, 'attrs', {}).get('tension_cutoff')
    if not info or not info.get('slices_removed'):
        if not drawn_depth or not len(slice_df):
            return None
        info = _crack_of(slice_df, _uphill_first(slice_df)[0])
        if not info['depth'] > 1e-6 * drawn_depth:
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
