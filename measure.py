"""Speeds and early-year measures of every station of one part, saved as a table.

python measure.py build | test        (test needs the frozen rules, see score.py)
"""
import collections, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
import speed as S
from small_test import ICE

NAMES = ('early', 's1', 'later', 's2', 'halves', 'yearly', 'steps', 'ice', 'quake')


def yearly(t, u, st):
    """Median slope of the one-year pairs that start in each year, and the spread of these medians [mm/yr]."""
    st = st[(st >= t[0]) & (st <= t[-1])]; p = S._pairs(t, st); v = (u[p[:, 1]] - u[p[:, 0]]) / (t[p[:, 1]] - t[p[:, 0]]); y = np.floor(t[p[:, 0]]); m = [np.median(v[y == k]) for k in np.unique(y) if (y == k).sum() >= 30]
    return np.std(m, ddof=1) if len(m) >= 3 else np.nan


def early_years(sta, lat, lon, t, u):
    """Everything here uses positions and knowledge up to the end of 2015."""
    k = t < S.EARLY[1]; t, u = t[k], u[k]; st = S.steps(sta); st = st[st < S.EARLY[1]]; half = sum(S.EARLY) / 2; a, b = (S.midas(t[g], u[g], st)[0] for g in (t < half, t >= half))
    ice = any(p <= lat <= q and r <= lon <= s for p, q, r, s in ICE.values()); h, y = abs(b - a), yearly(t, u, st); return h, h if np.isnan(y) else y, ((st >= S.EARLY[0]) & (st < S.EARLY[1])).sum(), ice, quakes().get(sta, 0)


def quakes(out={}):
    """Largest listed earthquake of each station up to the end of 2015."""
    if not out:
        for l in open('data/midas_steps.txt'):
            w = l.split()
            if w[3] == '2' and float(w[1]) < S.EARLY[1]: out[w[0]] = max(out.get(w[0], 0), float(w[6]))
    return out


def one(row):
    sta, lat, lon = row[0], float(row[1]), float(row[2]); t, u = S.read(sta); k = (t >= S.EARLY[0]) & (t < S.LATER[1]); t, u = t[k], u[k]
    parts = [(t >= a) & (t < b) for a, b in (S.EARLY, S.LATER)]; share = min(p.sum() / ((b - a) * 365.25) for p, (a, b) in zip(parts, (S.EARLY, S.LATER)))
    if share < 0.7: return None
    x = [v for p in parts for v in S.midas(t[p], u[p], S.steps(sta))]; return (*x, *early_years(sta, lat, lon, t, u))


def table(part):
    rows = [l.split() for l in open('data/study.txt')]; rows = [r for r in rows if r[5] == part]
    with ProcessPoolExecutor(6) as p: R = list(p.map(one, rows, chunksize=8))
    lost = [r[0] for r, x in zip(rows, R) if x is None]; print(len(rows), 'stations,', len(lost), 'dropped for missing days:', *lost); keep = [(r, x) for r, x in zip(rows, R) if x is not None]
    with open(f'results/{part}.txt', 'w') as f:
        f.write('station lat lon row column ' + ' '.join(NAMES) + '\n')
        for r, x in keep: f.write(' '.join(r[:5]) + ' ' + ' '.join('%.4f' % v for v in x) + '\n')


if __name__ == '__main__':
    if sys.argv[1] == 'test': import score; score.frozen()
    table(sys.argv[1])
