"""After the scoring: where the published uncertainty fails, and whether neighbors change together. Description only, nothing is fitted."""
import json, numpy as np
import rules as R

REGIONS = {'Europe': (34, 72, -25, 45), 'western North America': (15, 55, -130, -100), 'eastern North America': (15, 55, -100, -50), 'Alaska and Yukon': (54, 72, -170, -129), 'Japan': (24, 46, 128, 147), 'southern half': (-90, 0, -180, 180)}


def by_block(f, block, n=4000, seed=1):
    """f(indices) with a 95% interval from resampling blocks."""
    b, i = np.unique(block, return_inverse=True); g = [np.where(i == k)[0] for k in range(len(b))]; r = np.random.default_rng(seed); x = [f(np.concatenate([g[k] for k in r.integers(0, len(b), len(b))])) for _ in range(n)]
    return '%.2f (%.2f to %.2f)' % (f(np.arange(len(block))), *np.nanpercentile(x, [2.5, 97.5]))


if __name__ == '__main__':
    P = json.load(open('settings.json')); p = P['early years']; d = R.load('test'); k = ~np.isnan(d['early']); d = {n: v[k] for n, v in d.items()}; tau = R.features(d, p['use']) @ np.array(p['p'][3:]); top = tau > np.quantile(tau, 2 / 3); z = d['change'] / d['s']; bad = np.abs(z) >= 1.959964; L = {n: R.scores(d, np.array(P[n]['p']), P[n]['use']) for n in ('same for all', 'early years')}
    print('share outside the published 95%% range: risky third %.1f%%, others %.1f%%' % (100 * bad[top].mean(), 100 * bad[~top].mean())); print('difference in points', by_block(lambda i: 100 * (bad[i][top[i]].mean() - bad[i][~top[i]].mean()), d['block'])); print('of %d misses, %d are in the risky third' % (bad.sum(), (bad & top).sum()))
    print('inside the published 68%% range: %.1f%%' % (100 * (np.abs(z) < 0.994458).mean())); print('\nmedian change of speed [mm/yr] and misses by region')
    for n, (a, b, c, e) in REGIONS.items(): g = (d['lat'] >= a) & (d['lat'] < b) & (d['lon'] >= c) & (d['lon'] < e); print(f'{n:24s} {g.sum():3d} stations   change', by_block(lambda i: np.median(d['change'][g][i]), d['block'][g]) if g.sum() > 3 else '', '  outside %d (up %d, down %d)' % (bad[g].sum(), (bad & g & (z > 0)).sum(), (bad & g & (z < 0)).sum()))
    print('\nstation   lat     lon      speed early (s)   later (s)       z   year-to-year   steps  risky third  outside with: same for all, early years')
    for i in np.where(bad)[0][np.argsort(-np.abs(z[bad]))]: print('%s %8.2f %8.2f  %8.2f (%.2f) %8.2f (%.2f) %7.1f %8.2f %8d       %-5s      %-5s %s' % (d['station'][i], d['lat'][i], d['lon'][i], d['early'][i], d['s1'][i], d['later'][i], d['s2'][i], z[i], d['yearly'][i], d['steps'][i], 'yes' if top[i] else '-', '-' if L['same for all'][1][i] else 'out', '-' if L['early years'][1][i] else 'out'))
