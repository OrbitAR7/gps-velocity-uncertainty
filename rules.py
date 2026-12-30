"""Four rules for how much a station's speed will change, fitted on the building part."""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm, t as student

MISSING = {'halves': 1.48, 'yearly': 2.23}     # medians of the building part, for the few stations where a measure cannot be worked out
LOGS = ('s1', 'halves', 'yearly', 'speed', 'steps')


def load(part):
    f = open(f'results/{part}.txt'); names = f.readline().split(); rows = [l.split() for l in f]; d = {n: np.array([r[i] if i == 0 else float(r[i]) for r in rows]) for i, n in enumerate(names)}
    d['speed'] = np.abs(d['early']); d['change'] = d['later'] - d['early']; d['s'] = np.hypot(d['s1'], d['s2']); d['block'] = d['row'] * 1000 + d['column']; return d


def features(d, use):
    """Logs of the measures (with a floor of 0.1 mm/yr, or 1 step), place as 0 or 1."""
    X = {n: np.log(np.maximum(np.where(np.isnan(d[n]), MISSING.get(n, np.nan), d[n]), 0.1)) for n in ('s1', 'halves', 'yearly', 'speed')}; X['steps'] = np.log1p(d['steps']); X['ice'] = d['ice']; X['quake'] = (d['quake'] >= 7).astype(float); return np.array([X[n] for n in use]).T.reshape(len(d['s1']), len(use))


def spread(p, X, s): return np.sqrt(np.exp(2 * p[0]) * s**2 + np.exp(2 * np.clip(p[2] + X @ p[3:], -12, 12)))


def logscore(p, X, d): w = spread(p, X, d['s']); return student.logpdf(d['change'] / w, 2 + np.exp(p[1])) - np.log(w)


def fit(d, use, pull=0.02):
    """p = log a, log(tails - 2), log tau at the average station, weights. Weights are pulled towards zero a little."""
    X = features(d, use); m, r = X.mean(0), X.std(0) + 1e-9; Z = (X - m) / r; best = None
    f = lambda p: -logscore(p, Z, d).mean() + pull * (p[3:]**2).sum() + 1e-3 * (p[:3]**2).sum(); n = len(use)
    for tau, w in [(-1.5, np.zeros(n)), (0., np.zeros(n))] + [(-0.5, 0.8 * e) for e in np.eye(n)] + ([(-0.5, np.full(n, 0.5))] if n > 1 else []):     # several starts, because the fit is flat where tau is near zero
        q = minimize(f, np.r_[-0.4, 1., tau, w], method='BFGS')
        if best is None or q.fun < best.fun: best = q
    p = best.x.copy(); p[3:] /= r; p[2] -= m @ p[3:]; return p


def scores(d, p, use):
    """Log score, share inside 95% and spread for one rule. p = None is the rule as published."""
    if p is None: w = d['s']; z = d['change'] / w; return norm.logpdf(z) - np.log(w), np.abs(z) < norm.ppf(0.975), 1.959964 * w
    X = features(d, use); w = spread(p, X, d['s']); q = student.ppf(0.975, 2 + np.exp(p[1])); return logscore(p, X, d), np.abs(d['change'] / w) < q, q * w
