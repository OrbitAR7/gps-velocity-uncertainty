"""Building part: which early-year measures help? Cross-validation that leaves out whole blocks."""
import itertools, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
import rules as R


def cross(a):
    """Log score, inside 95% and half width of every station, each from a fit that did not see its block."""
    d, use, seed = a; b = np.unique(d['block']); fold = dict(zip(b, np.random.default_rng(seed).permutation(len(b)) % 8)); f = np.array([fold[x] for x in d['block']]); out = np.empty((3, len(f)))
    for k in range(8): tr, te = ({n: v[g] for n, v in d.items()} for g in (f != k, f == k)); out[:, f == k] = R.scores(te, R.fit(tr, use), use)
    return out


def gain(x, y, block, seed=1, n=4000):
    """Mean difference of two log scores with a 95% interval from resampling blocks."""
    b, i = np.unique(block, return_inverse=True); s = np.bincount(i, x - y); c = np.bincount(i); j = np.random.default_rng(seed).integers(0, len(b), (n, len(b))); return (x - y).mean(), *np.percentile(s[j].sum(1) / c[j].sum(1), [2.5, 97.5])


if __name__ == '__main__':
    d = R.load('build'); print(len(d['s1']), 'stations in', len(np.unique(d['block'])), 'blocks'); l, k, w = R.scores(d, None, ()); print(f'as published: log score {l.mean():.3f}, inside 95% {100*k.mean():.1f}, half width {np.median(w):.2f}')
    sets = [c for n in range(6) for c in itertools.combinations(R.LOGS, n)]; sets += [s + p for s in ((), ('yearly',), ('halves', 'yearly'), ('yearly', 'speed'), ('halves', 'yearly', 'speed')) for p in (('ice',), ('quake',), ('ice', 'quake'))]
    with ProcessPoolExecutor(8) as p: C = np.array(list(p.map(cross, [(d, s, seed) for s in sets for seed in range(3)], chunksize=2))).reshape(len(sets), 3, 3, -1).mean(1)
    base = C[0, 0]
    for i in np.argsort(-C[:, 0].mean(1)): print('%-36s log score %.3f  gain on "same for all" %+.3f (%+.3f to %+.3f)  inside 95%% %.1f  half width %.2f' % (' '.join(sets[i]) or 'same for all', C[i, 0].mean(), *gain(C[i, 0], base, d['block']), 100*C[i, 1].mean(), np.median(C[i, 2])))
