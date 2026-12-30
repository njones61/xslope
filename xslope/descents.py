"""Bounded least-squares descents in two unknowns, many starts in one calculation.

Spencer's method looks for every crossing its admissible band holds by descending
from a grid of starting values. Run one start at a time, each descent spends its
time in Python on arrays of a few dozen slices. Here every start takes its step in
the same array operation.

The algorithm is `scipy.optimize.least_squares` with bounds and its defaults (the
trust region reflective method with exact steps, forward differences, unit scaling,
linear loss), written out for two residuals in two unknowns with one row per start.
Each start keeps its own trust region and stops on its own test, so a start ends
where SciPy's would, to rounding. `test/spencer_descents_check.py` compares the two.
"""

import numpy as np

_EPS = float(np.finfo(float).eps)


def _norm(v):
    return np.sqrt(np.sum(v * v, axis=1))


def _dot(a, b):
    return np.sum(a * b, axis=1)


def _times(J, s):
    """J s, row by row: J is (rows, 2 residuals, 2 unknowns)."""
    return J[:, :, 0] * s[:, :1] + J[:, :, 1] * s[:, 1:]


def _svd(A):
    """Singular values and vectors of each (k, 2) matrix, largest value first.

    One Jacobi rotation makes two columns orthogonal, which keeps the small
    singular value accurate where forming A'A would lose it. Returns ``s`` (rows,
    2), ``V`` (rows, 2, 2) with the vectors in its columns, and ``US`` (rows, k, 2),
    the left vectors times their singular values.
    """
    a, b = A[:, :, 0], A[:, :, 1]
    aa, bb, ab = _dot(a, a), _dot(b, b), _dot(a, b)
    turn = ab != 0
    zeta = (bb - aa) / (2.0 * np.where(turn, ab, 1.0))
    t = np.where(zeta >= 0, 1.0, -1.0) / (np.abs(zeta) + np.hypot(1.0, zeta))
    t = np.where(turn, t, 0.0)
    cs = 1.0 / np.sqrt(1.0 + t * t)
    sn = cs * t
    p = cs[:, None] * a - sn[:, None] * b
    q = sn[:, None] * a + cs[:, None] * b
    sp, sq = _norm(p), _norm(q)
    swap = (sq > sp)[:, None]
    s = np.where(swap, np.column_stack((sq, sp)), np.column_stack((sp, sq)))
    v1, v2 = np.column_stack((cs, -sn)), np.column_stack((sn, cs))
    V = np.stack((np.where(swap, v2, v1), np.where(swap, v1, v2)), axis=2)
    US = np.stack((np.where(swap, q, p), np.where(swap, p, q)), axis=2)
    return s, V, US


def _scaling(x, g, lb, ub):
    """Coleman-Li scaling: the distance to the bound each unknown is heading for."""
    v, dv = np.ones_like(x), np.zeros_like(x)
    up, down = g < 0, g > 0
    v = np.where(up, ub - x, np.where(down, x - lb, v))
    dv = np.where(up, -1.0, np.where(down, 1.0, dv))
    return v, dv


def _to_bound(x, s, lb, ub):
    """The step along s that reaches a bound, and which unknowns reach it."""
    moving = s != 0
    safe = np.where(moving, s, 1.0)
    steps = np.where(moving, np.maximum((lb - x) / safe, (ub - x) / safe), np.inf)
    least = np.min(steps, axis=1)
    return least, (steps == least[:, None]) & moving


def _quadratic(J, g, s, diag):
    Js = _times(J, s)
    return 0.5 * (_dot(Js, Js) + _dot(s * diag, s)) + _dot(s, g)


def _least_on(a, b, c, lo, hi):
    """The least value of a t^2 + b t + c over [lo, hi], and where it is."""
    curved = a != 0
    mid = np.where(curved, -0.5 * b / np.where(curved, a, 1.0), lo)
    mid = np.where((mid > lo) & (mid < hi), mid, lo)
    t = np.column_stack((lo, hi, mid))
    y = t * (a[:, None] * t + b[:, None]) + c[:, None]
    k = np.argmin(y, axis=1)
    rows = np.arange(len(k))
    return t[rows, k], y[rows, k]


def _trust_region_step(uf, s, V, Delta, alpha):
    """The least-squares step no longer than Delta, and its damping."""
    suf = s * uf
    full = s[:, 1] > _EPS * 2 * s[:, 0]
    w = -np.where(full[:, None], uf / np.where(s > 0, s, 1.0), 0.0)
    p = np.einsum('ijk,ik->ij', V, w)
    done = full & (_norm(p) <= Delta)
    alpha_out = np.where(done, 0.0, alpha)
    left = np.flatnonzero(~done)
    if left.size:
        suf_, s2, D = suf[left], s[left] ** 2, Delta[left]
        full_, al = full[left], alpha[left].copy()

        def phi_of(a):
            denom = s2 + a[:, None]
            pn = _norm(suf_ / denom)
            return pn - D, -np.sum(suf_ ** 2 / denom ** 3, axis=1) / pn

        upper = _norm(suf_) / D
        phi, slope = phi_of(np.zeros_like(D))
        lower = np.where(full_, -phi / slope, 0.0)
        middle = np.maximum(0.001 * upper, np.sqrt(np.maximum(lower * upper, 0.0)))
        al = np.where(~full_ & (al == 0), middle, al)
        live = np.ones(len(left), dtype=bool)
        for _ in range(10):
            middle = np.maximum(0.001 * upper, np.sqrt(lower * upper))
            al = np.where(live & ((al < lower) | (al > upper)), middle, al)
            phi, slope = phi_of(al)
            upper = np.where(live & (phi < 0), al, upper)
            ratio = phi / slope
            lower = np.where(live, np.maximum(lower, al - ratio), lower)
            al = np.where(live, al - (phi + D) * ratio / D, al)
            live = live & ~(np.abs(phi) < 0.01 * D)
            if not live.any():
                break
        step = np.einsum('ijk,ik->ij', V[left], -suf_ / (s2 + al[:, None]))
        p[left] = step * (D / _norm(step))[:, None]
        alpha_out[left] = al
    return p, alpha_out


def _choose_step(x, J_h, diag_h, g_h, p_h, d, Delta, lb, ub, theta):
    """The better of the trust-region, reflected, and steepest-descent steps."""
    p = d * p_h
    trial = x + p
    inside = np.all((trial >= lb) & (trial <= ub), axis=1)
    step, step_h = p.copy(), p_h.copy()
    predicted = np.empty(len(x))
    if inside.any():
        predicted[inside] = -_quadratic(J_h[inside], g_h[inside], p_h[inside],
                                        diag_h[inside])
    k = np.flatnonzero(~inside)
    if not k.size:
        return step, step_h, predicted
    x, J_h, diag_h, g_h, p_h, p, d = (x[k], J_h[k], diag_h[k], g_h[k], p_h[k],
                                      p[k], d[k])
    Delta, th = Delta[k], theta[k]

    p_stride, hits = _to_bound(x, p, lb, ub)
    r_h = np.where(hits, -p_h, p_h)
    r = d * r_h
    p = p * p_stride[:, None]
    p_h = p_h * p_stride[:, None]

    # where the reflected ray leaves the trust region
    a = _dot(r_h, r_h)
    b = _dot(p_h, r_h)
    c = np.minimum(_dot(p_h, p_h) - Delta ** 2, 0.0)
    q = -(b + np.copysign(np.sqrt(np.maximum(b * b - a * c, 0.0)), b))
    t1 = q / a
    t2 = np.where(q != 0, c / np.where(q != 0, q, 1.0), 0.0)
    to_tr = np.maximum(t1, t2)
    to_bound, _ = _to_bound(x + p, r, lb, ub)
    r_stride = np.minimum(to_bound, to_tr)
    ahead = r_stride > 0
    r_lo = np.where(ahead, (1 - th) * p_stride / np.where(ahead, r_stride, 1.0), 0.0)
    r_hi = np.where(ahead, np.where(r_stride == to_bound, th * to_bound, to_tr), -1.0)
    usable = r_lo <= r_hi
    v, u = _times(J_h, r_h), _times(J_h, p_h)
    qa = 0.5 * (_dot(v, v) + _dot(r_h * diag_h, r_h))
    qb = _dot(g_h, r_h) + _dot(u, v) + _dot(p_h * diag_h, r_h)
    qc = 0.5 * _dot(u, u) + _dot(g_h, p_h) + 0.5 * _dot(p_h * diag_h, p_h)
    lo = np.where(usable, r_lo, 0.0)
    hi = np.where(usable, r_hi, 0.0)
    r_stride, r_value = _least_on(qa, qb, qc, lo, hi)
    r_value = np.where(usable, r_value, np.inf)
    r_h = r_h * r_stride[:, None] + p_h
    r = r_h * d

    p = p * th[:, None]
    p_h = p_h * th[:, None]
    p_value = _quadratic(J_h, g_h, p_h, diag_h)

    ag_h = -g_h
    ag = d * ag_h
    to_tr = Delta / _norm(ag_h)
    to_bound, _ = _to_bound(x, ag, lb, ub)
    ag_max = np.where(to_bound < to_tr, th * to_bound, to_tr)
    v = _times(J_h, ag_h)
    ag_stride, ag_value = _least_on(
        0.5 * (_dot(v, v) + _dot(ag_h * diag_h, ag_h)), _dot(g_h, ag_h),
        np.zeros(len(k)), np.zeros(len(k)), ag_max)
    ag_h = ag_h * ag_stride[:, None]
    ag = ag * ag_stride[:, None]

    take_p = (p_value < r_value) & (p_value < ag_value)
    take_r = ~take_p & (r_value < p_value) & (r_value < ag_value)
    pick = lambda A, B, C: np.where(take_p[:, None], A, np.where(take_r[:, None], B, C))
    step[k] = pick(p, r, ag)
    step_h[k] = pick(p_h, r_h, ag_h)
    predicted[k] = -np.where(take_p, p_value, np.where(take_r, r_value, ag_value))
    return step, step_h, predicted


def _strictly_inside(x, lb, ub):
    x = np.where(x <= lb, np.nextafter(lb, ub), x)
    return np.where(x >= ub, np.nextafter(ub, lb), x)


def _jacobian(fun, x, f, lb, ub):
    """Forward differences, with a step that would cross a bound turned back."""
    h = np.sqrt(_EPS) * np.where(x >= 0, 1.0, -1.0) * np.maximum(1.0, np.abs(x))
    below, above = x - lb, ub - x
    ahead = x + h
    crosses = (ahead < lb) | (ahead > ub)
    fits = np.abs(h) <= np.maximum(below, above)
    h = np.where(fits, np.where(crosses, -h, h),
                 np.where(above >= below, above, -below))
    m = len(x)
    moved = np.concatenate((x, x))
    moved[:m, 0] += h[:, 0]
    moved[m:, 1] += h[:, 1]
    fs = fun(moved)
    dx = np.column_stack(((x[:, 0] + h[:, 0]) - x[:, 0],
                          (x[:, 1] + h[:, 1]) - x[:, 1]))
    return np.stack(((fs[:m] - f) / dx[:, :1], (fs[m:] - f) / dx[:, 1:]), axis=2)


def descend(fun, starts, lb, ub, xtol=1e-12, ftol=1e-12, gtol=1e-8, max_nfev=200):
    """Descend on ``|fun|^2`` from every start at once, inside the bounds.

    Parameters:
        fun (callable): takes an (m, 2) array of points and returns their (m, 2)
            residuals.
        starts (array): (m, 2) starting points, inside the bounds or on them (one
            that stands on a bound is first moved a hair inside it).
        lb, ub (sequence of 2 floats): the bounds.
        xtol, ftol, gtol, max_nfev: each start's stopping tests, as in
            `scipy.optimize.least_squares` (the evaluations that form the
            derivatives are not counted against ``max_nfev``).

    Returns:
        (m, 2) array of end points. A start whose residuals are not finite at the
        outset ends as NaN.
    """
    lb, ub = np.asarray(lb, dtype=float), np.asarray(ub, dtype=float)
    ends = np.array(starts, dtype=float)
    hair_lb = 1e-10 * np.maximum(1.0, np.abs(lb))
    hair_ub = 1e-10 * np.maximum(1.0, np.abs(ub))
    ends = np.where(ends - lb <= np.minimum(ub - ends, hair_lb), lb + hair_lb, ends)
    ends = np.where(ub - ends <= np.minimum(ends - lb, hair_ub), ub - hair_ub, ends)
    with np.errstate(all='ignore'):
        f = fun(ends)
        ok = np.isfinite(f).all(axis=1)
        ends[~ok] = np.nan
        row = np.flatnonzero(ok)
        x, f = ends[row].copy(), f[row]
        nfev = np.ones(len(row), dtype=int)
        cost = 0.5 * _dot(f, f)
        J = _jacobian(fun, x, f, lb, ub)
        g = np.einsum('ijk,ij->ik', J, f)
        v, _ = _scaling(x, g, lb, ub)
        Delta = _norm(x / np.sqrt(v))
        Delta = np.where(Delta == 0, 1.0, Delta)
        alpha = np.zeros(len(row))
        stop = np.zeros(len(row), dtype=bool)
        fresh = np.ones(len(row), dtype=bool)      # the model below needs rebuilding
        model = None

        while row.size:
            # Starts whose last step was accepted (or that have just begun) are
            # tested on their gradient and get a new model; one whose step was
            # refused keeps its model and tries again on a smaller region.
            v, dv = _scaling(x, g, lb, ub)
            g_norm = np.max(np.abs(g * v), axis=1)
            stop |= fresh & (g_norm < gtol)
            stop |= nfev >= max_nfev
            if stop.any():
                ends[row[stop]] = x[stop]
                keep = ~stop
                row, x, f, J, g, v, dv, g_norm = (
                    A[keep] for A in (row, x, f, J, g, v, dv, g_norm))
                nfev, cost, Delta, alpha, fresh = (
                    A[keep] for A in (nfev, cost, Delta, alpha, fresh))
                stop = np.zeros(len(row), dtype=bool)
                if model is not None:
                    model = tuple(A[keep] for A in model)
                if not row.size:
                    break

            d = np.sqrt(v)
            diag_h = g * dv
            g_h = d * g
            J_h = J * d[:, None, :]
            if model is None or fresh.any():
                full = np.zeros((len(row), 4, 2))
                full[:, :2] = J_h
                full[:, 2, 0] = np.sqrt(diag_h[:, 0])
                full[:, 3, 1] = np.sqrt(diag_h[:, 1])
                s, V, US = _svd(full)
                uf = (np.einsum('ijk,ij->ik', US[:, :2], f)
                      / np.where(s > 0, s, 1.0))
                model = (s, V, uf)
            s, V, uf = model
            theta = np.maximum(0.995, 1 - g_norm)

            p_h, alpha = _trust_region_step(uf, s, V, Delta, alpha)
            step, step_h, predicted = _choose_step(
                x, J_h, diag_h, g_h, p_h, d, Delta, lb, ub, theta)
            x_new = _strictly_inside(x + step, lb, ub)
            f_new = fun(x_new)
            nfev += 1
            step_h_norm = _norm(step_h)
            finite = np.isfinite(f_new).all(axis=1)

            cost_new = 0.5 * _dot(f_new, f_new)
            actual = np.where(finite, cost - cost_new, -1.0)
            ratio = np.where(predicted > 0,
                             actual / np.where(predicted > 0, predicted, 1.0),
                             np.where((predicted == 0) & (actual == 0), 1.0, 0.0))
            Delta_new = np.where(ratio < 0.25, 0.25 * step_h_norm,
                                 np.where((ratio > 0.75)
                                          & (step_h_norm > 0.95 * Delta),
                                          2.0 * Delta, Delta))
            small_f = (actual < ftol * cost) & (ratio > 0.25)
            small_x = _norm(step) < xtol * (xtol + _norm(x))
            stop = finite & (small_f | small_x)
            alpha = np.where(finite & ~stop, alpha * Delta / Delta_new, alpha)
            Delta = np.where(finite, np.where(stop, Delta, Delta_new),
                             0.25 * step_h_norm)

            fresh = actual > 0
            if fresh.any():
                x[fresh], f[fresh], cost[fresh] = (x_new[fresh], f_new[fresh],
                                                   cost_new[fresh])
                need = fresh & ~stop
                if need.any():
                    J[need] = _jacobian(fun, x[need], f[need], lb, ub)
                    g[need] = np.einsum('ijk,ij->ik', J[need], f[need])
    return ends
