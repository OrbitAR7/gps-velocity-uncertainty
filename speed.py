"""Three ways to get a station's up speed [mm/yr] and its uncertainty."""
import collections, functools, numpy as np
from numba import njit
from scipy.linalg import cho_factor, cho_solve
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar

EARLY, LATER = (2008.0, 2016.0), (2016.0, 2026.0); WEEK = 7 / 365.25


def read(sta):
    """Decimal year and up position [mm]."""
    d = np.loadtxt(f'data/series/{sta}.tenv3', skiprows=1, usecols=(2, 11, 12, 14, 15, 16)); d = d[(d[:, 3] <= 0.03) & (d[:, 4] <= 0.03) & (d[:, 5] <= 0.1)]
    return d[:, 0], (d[:, 1] - d[0, 1] + d[:, 2]) * 1e3


@functools.lru_cache
def all_steps():
    s = collections.defaultdict(set)
    for l in open('data/midas_steps.txt'): w = l.split(); s[w[0]].add(float(w[1]))
    return s


def steps(sta): return np.array(sorted(all_steps().get(sta, ())))


# ---- MIDAS (Blewitt et al. 2016): median of slopes over one year, written after the published program
@njit(cache=True)
def _pairs(t, st, tol=0.001):
    m = len(t); out = np.empty((m, 2), np.int64); n = 0; k = 0; s = 0; ns = len(st)
    for i in range(m):
        if t[i] > t[m-1] + tol - 1: break
        while s < ns and not t[i] < st[s] + tol: s += 1
        if s < ns and t[i] > st[s] + tol - 1: continue
        for j in range(i + 1, m):
            if k < j: k = j
            if s < ns and t[j] > st[s] - tol: break
            f = t[j] - t[i] - 1
            if f < -tol: continue
            if f < tol: p = j
            else:
                p = k
                if s < ns and t[p] > st[s] - tol: k = 0; continue
                if k == m - 1: k = 0
                k += 1
            out[n, 0] = i; out[n, 1] = p; n += 1; break
    return out[:n]


def midas(t, u, st):
    st = st[(st >= t[0]) & (st <= t[-1])]; a = _pairs(t, st); b = _pairs(-t[::-1], np.sort(-st)); m = len(t) - 1
    i, j = np.r_[a[:, 0], m - b[:, 1]], np.r_[a[:, 1], m - b[:, 0]]; v = (u[j] - u[i]) / (t[j] - t[i])
    mid = np.median(v); s = 1.4826 * np.median(np.abs(v - mid)); v = v[np.abs(v - mid) < 2 * s]; mid = np.median(v); s = 1.4826 * np.median(np.abs(v - mid))
    return mid, 3 * 1.2533 * s / np.sqrt(len(v) / 4)


# ---- straight line with waves and offsets
def clean(t, u):
    r = u - median_filter(u, 61, mode='nearest'); return np.abs(r) < 4 * 1.4826 * np.median(np.abs(r))


def design(t, st, edge=56 / 365.25):
    """Columns: speed, level, waves, one offset per step. Also which epochs to keep (steps too close to the edge cut the window)."""
    keep = np.ones(len(t), bool); inside = []
    for s in st:
        if s <= t[0] or s > t[-1]: continue
        if s - t[0] < edge: keep &= t >= s
        elif t[-1] - s < edge: keep &= t < s
        else: inside.append(s)
    x = t - t.mean(); w = 2 * np.pi * t; A = [x, np.ones(len(t)), np.sin(w), np.cos(w), np.sin(2*w), np.cos(2*w)]; A = np.array(A).T
    for s in inside:
        c = (t >= s).astype(float)
        if keep.any() and 7 < c[keep].sum() < keep.sum() - 7 and np.linalg.matrix_rank(np.c_[A, c][keep]) > A.shape[1]: A = np.c_[A, c]
    return A[keep], keep


def plain(t, u, st):
    A, k = design(t, st); u = u[k]; N = np.linalg.inv(A.T @ A); x = N @ A.T @ u; r = u - A @ x; return x[0], np.sqrt(r @ r / (len(u) - len(x)) * N[0, 0])


def weekly(t, u):
    """Means of weeks with 4 days or more, on one weekly grid that starts at the first window."""
    i = np.floor((t - EARLY[0]) / WEEK).astype(int); n = np.bincount(i); s = np.bincount(i, u); g = np.where(n >= 4)[0]; return g, EARLY[0] + (g + 0.5) * WEEK, s[g] / n[g]


@functools.lru_cache
def flicker(n):
    """Covariance of n steps of flicker noise that starts at the first one (Williams 2003, spectral index -1)."""
    h = np.cumprod(np.r_[1, (np.arange(1, n) - 0.5) / np.arange(1, n)]); T = np.array([np.r_[h[i::-1], np.zeros(n-1-i)] for i in range(n)]); return T @ T.T


def noise(g, A, u):
    """White and flicker variance (weekly) by restricted maximum likelihood."""
    F = flicker(1000)[np.ix_(g - g[0], g - g[0])]; I = np.eye(len(g))
    def f(q, full=False):
        p = 1 / (1 + np.exp(-q)); c = cho_factor((1 - p) * I + p * F, lower=True); B = cho_solve(c, A); M = A.T @ B; r = u - A @ np.linalg.solve(M, B.T @ u); n = len(u) - A.shape[1]; s = r @ cho_solve(c, r) / n
        return (s * (1 - p), s * p) if full else 0.5 * n * np.log(s) + np.log(np.diag(c[0])).sum() + 0.5 * np.linalg.slogdet(M)[1]
    return f(minimize_scalar(f, bounds=(-8, 8), method='bounded', options=dict(xatol=0.02)).x, True)


def flicker_rule(t, u, st):
    """Early speed, later speed and the spread of their difference. The noise comes from the early window only."""
    g, tw, uw = weekly(t, u); part = []
    for a, b in (EARLY, LATER):
        k = np.where((tw >= a) & (tw < b))[0]; A, keep = design(tw[k], st); part.append((k[keep], A))
    (k1, A1), (k2, A2) = part; w, f = noise(g[k1], A1, uw[k1]); k = np.r_[k1, k2]; C = f * flicker(1000)[np.ix_(g[k], g[k])] + w * np.eye(len(k)); n = len(k1); L = np.zeros((2, len(k)))
    for row, A, s in ((0, A1, slice(0, n)), (1, A2, slice(n, None))): B = np.linalg.solve(C[s, s], A); L[row, s] = np.linalg.solve(A.T @ B, B.T)[0]
    v = L @ uw[k]; V = L @ C @ L.T; return v[0], v[1], np.sqrt(V[0, 0]), np.sqrt(V[0, 0] + V[1, 1] - 2*V[0, 1]), np.sqrt(w), np.sqrt(f)


def compare(t, u, st):
    """For each rule: early speed, later speed, uncertainty of the early speed, uncertainty of the difference."""
    g = (t >= EARLY[0]) & (t < LATER[1]); t, u = t[g], u[g]; g = t < LATER[0]; ok = np.r_[clean(t[g], u[g]), clean(t[~g], u[~g])]; out = []     # each window cleaned on its own
    for rule, tt, uu in ((plain, t[ok], u[ok]), (midas, t, u)):
        (a, s), (b, r) = (rule(tt[g], uu[g], st) for g in ((tt >= p) & (tt < q) for p, q in (EARLY, LATER))); out.append((a, b, s, np.hypot(s, r)))
    x = flicker_rule(t[ok], u[ok], st); return np.array([out[0], x[:4], out[1]]), x[4:]
