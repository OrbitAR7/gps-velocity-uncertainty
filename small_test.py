"""The small test: up speed in 2008 to 2015 against 2016 to 2025, with three kinds of uncertainty."""
import collections, numpy as np
from concurrent.futures import ProcessPoolExecutor
import speed as S

RULES = ('plain fit', 'flicker noise', 'MIDAS')
ICE = {'Greenland': (59, 84, -74, -11), 'Antarctica': (-90, -60, -180, 180), 'Alaska and Yukon': (54, 72, -170, -129), 'Iceland': (63, 67, -25, -13), 'Svalbard': (76, 81, 10, 34), 'Patagonia': (-56, -45, -77, -65)}


def group(sta, lat, lon, quakes):
    for a, b, c, d in ICE.values():
        if a <= lat <= b and c <= lon <= d: return 'ice'
    return 'earthquake' if any(m >= 6.5 and y >= 2003 for y, m in quakes.get(sta, ())) else 'other'


def earthquakes():
    q = collections.defaultdict(list)
    for l in open('data/midas_steps.txt'):
        w = l.split()
        if w[3] == '2': q[w[0]].append((float(w[1]), float(w[6])))
    return q


def one(sta):
    t, u = S.read(sta); share = [((t >= a) & (t < b)).sum() / ((b - a) * 365.25) for a, b in (S.EARLY, S.LATER)]
    return (share, *S.compare(t, u, S.steps(sta))) if min(share) >= 0.7 else (share, None, None)


def line(z, seed=1):
    i = np.random.default_rng(seed).integers(0, len(z), (4000, len(z))); f = [lambda x, a: 100 * (np.abs(x) < 1.959964).mean(a), lambda x, a: 100 * (np.abs(x) < 1).mean(a), lambda x, a: (x**2).mean(a)]
    return '   '.join('%5.1f (%5.1f to %5.1f)' % (g(z, 0), *np.percentile(g(z[i], 1), [2.5, 97.5])) if k < 2 else '%6.2f (%.2f to %.2f)' % (g(z, 0), *np.percentile(g(z[i], 1), [2.5, 97.5])) for k, g in enumerate(f))


if __name__ == '__main__':
    rows = [l.split() for l in open('results/stations.txt')]; q = earthquakes()
    with ProcessPoolExecutor(8) as p: R = list(p.map(one, [r[0] for r in rows]))
    out = [(r[0], round(min(x[0]), 2)) for r, x in zip(rows, R) if x[1] is None]; rows, R = zip(*[(r, x) for r, x in zip(rows, R) if x[1] is not None]); V = np.array([x[1] for x in R]); N = np.array([x[2] for x in R]); z = (V[:, :, 1] - V[:, :, 0]) / V[:, :, 3]
    G = np.array([group(r[0], float(r[2]), float(r[3]), q) for r in rows]); print(len(rows), 'stations. Dropped for missing days:', out); print('\nrule            group        n    inside 95% range         inside 68% range         mean squared (1 is right)')
    for j, n in enumerate(RULES):
        for g in ('all', 'other', 'earthquake', 'ice'): k = (G == g) | (g == 'all'); print(f'{n:15s} {g:11s} {k.sum():3d}   {line(z[k, j])}')
    print('\nmedian change of speed [mm/yr], stated one-sigma of the change:'); [print(f'{g:11s}', '  '.join('%s %.2f, %.2f' % (n, np.median(np.abs(V[G == g, j, 1] - V[G == g, j, 0])), np.median(V[G == g, j, 3])) for j, n in enumerate(RULES))) for g in ('other', 'earthquake', 'ice')]
    print('\nstation  lat      lon      group       speed early, later (flicker)   change   sigma     z   | MIDAS early, later     z   white, flicker noise [mm, weekly]')
    for i in np.argsort(-np.abs(z[:, 1])): r = rows[i]; print(f'{r[0]}  {float(r[2]):7.2f}  {float(r[3]):8.2f}  {G[i]:10s}  {V[i,1,0]:7.2f} {V[i,1,1]:7.2f}   {V[i,1,1]-V[i,1,0]:18.2f} {V[i,1,3]:7.2f} {z[i,1]:6.1f}   | {V[i,2,0]:7.2f} {V[i,2,1]:7.2f} {z[i,2]:6.1f}   {N[i,0]:5.1f} {N[i,1]:5.1f}')
