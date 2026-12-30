"""Freeze the rules, then score them once on the test part.

python score.py freeze | test
"""
import hashlib, json, pathlib, sys, numpy as np
from scipy.stats import norm, t as student
import rules as R
from build import gain
from stations import cell, km

FILES = ('settings.json', 'speed.py', 'measure.py', 'rules.py', 'score.py', 'data/study.txt'); LOCK = pathlib.Path('frozen.txt'); OUT = pathlib.Path('results/score.txt'); NAMES = ('as published', 'same for all', 'early years', 'early years and place')
sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()


def frozen():
    if not LOCK.exists(): sys.exit('The rules are not frozen yet, so the test part stays closed.')
    bad = [f for f, h in (l.split() for l in LOCK.read_text().splitlines()) if sha(f) != h]
    if bad: sys.exit('Changed after the freeze: ' + ', '.join(bad))


def crps(w, z, nu, seed=0):
    """Mean distance score of a scaled t (or normal) by sampling: E|X - z| - E|X - X'| / 2, in mm/yr."""
    q = (np.arange(400) + 0.5) / 400; x = norm.ppf(q) if nu is None else student.ppf(q, nu); return w * (np.abs(x[:, None] - z / w).mean(0) - 0.5 * np.abs(x[:, None] - x).mean())


def share(k, block, seed=1, n=4000):
    b, i = np.unique(block, return_inverse=True); s, c = np.bincount(i, k), np.bincount(i); j = np.random.default_rng(seed).integers(0, len(b), (n, len(b))); return '%5.1f (%5.1f to %5.1f)' % (100 * k.mean(), *np.percentile(100 * s[j].sum(1) / np.maximum(c[j].sum(1), 1), [2.5, 97.5]))


def report(d, P, third, say):
    res = [R.scores(d, None if p is None else np.array(p['p']), () if p is None else p['use']) for p in P]; X = [None if p is None else R.features(d, p['use']) for p in P]
    say('rule                      n   inside 95%, all          third with largest expected change   the other two thirds      log score   distance score   median half width: third, others')
    for name, p, x, (l, k, w) in zip(NAMES, P, X, res):
        c = crps(d['s'], d['change'], None) if p is None else crps(R.spread(np.array(p['p']), x, d['s']), d['change'], 2 + np.exp(p['p'][1]))
        say(f'{name:22s} {len(k):4d}   {share(k, d["block"])}   {share(k[third], d["block"][third])}              {share(k[~third], d["block"][~third])}   {l.mean():8.3f}   {c.mean():8.3f}         {np.median(w[third]):.2f}, {np.median(w[~third]):.2f} mm/yr')
    for a, b in ((1, 0), (2, 1), (2, 0), (3, 2)): say('log score gain, %s over %s: %+.3f (%+.3f to %+.3f)' % (NAMES[a], NAMES[b], *gain(res[a][0], res[b][0], d['block'])))
    return res



if __name__ == '__main__':
    if sys.argv[1] == 'freeze':
        if LOCK.exists(): sys.exit('Already frozen.')
        LOCK.write_text('\n'.join(f'{f} {sha(f)}' for f in FILES) + '\n'); print(LOCK.read_text()); sys.exit()
    frozen()
    if OUT.exists(): sys.exit('Scored already, see results/score.txt.')
    lines = []; say = lambda s='': (print(s), lines.append(s)); S = json.load(open('settings.json')); P = [None, S['same for all'], S['early years'], S['early years and place']]
    d = R.load('test'); none = np.isnan(d['early']); say('no early speed, so nothing to test (steps more than once a year): ' + ' '.join(d['station'][none])); d = {n: v[~none] for n, v in d.items()}; early = P[2]; tau = R.features(d, early['use']) @ np.array(early['p'][3:]); third = tau > np.quantile(tau, 2 / 3); say('MAIN'); report(d, P, third, say)
    pick = lambda g: {n: v[g] for n, v in d.items()}; at = list(zip(d['lat'], d['lon'])); c = [cell(*a, 5) for a in at]; one = np.zeros(len(c), bool); one[np.random.default_rng(3).permutation(len(c))[np.unique([c[i] for i in np.random.default_rng(3).permutation(len(c))], axis=0, return_index=True)[1]]] = True
    b = R.load('build'); far = km(at, list(zip(b['lat'], b['lon']))).min(1) > 100; say('\nONE STATION PER 5 DEGREE CELL'); report(pick(one), P, third[one], say); say('\nMORE THAN 100 KM FROM ANY BUILDING STATION'); report(pick(far), P, third[far], say)
    e = dict(d); e['s'] = d['s1'] * np.sqrt(1 + S['later over early']**2); say('\nLATER UNCERTAINTY PREDICTED FROM THE EARLY ONE'); report(e, P, third, say); OUT.write_text('\n'.join(lines) + '\n')
