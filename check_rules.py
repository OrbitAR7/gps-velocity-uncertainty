"""Made-up stations with a known answer: does the fit find it, and are its ranges right on new stations?"""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import rules as R


def made_up(rng, n, link):
    """tau is 0.5 mm/yr at the average station and grows with the year-to-year spread to the power `link`; tails of a t with 4 degrees of freedom."""
    e = rng.normal(size=(5, n)); common = e[0]; d = {'s1': np.exp(0.1 + 0.3 * common + 0.2 * e[1]), 'halves': np.exp(0.2 + 0.4 * common + 0.8 * e[2]), 'yearly': np.exp(0.6 + 0.6 * common + 0.3 * e[3]), 'speed': np.exp(0.3 + e[4]), 'steps': rng.poisson(2, n).astype(float), 'ice': np.zeros(n), 'quake': np.zeros(n)}
    d['s2'] = d['s1'] * 0.9; d['s'] = np.hypot(d['s1'], d['s2']); tau = 0.5 * np.exp(link * (np.log(d['yearly']) - 0.6)); d['change'] = np.sqrt((0.7 * d['s'])**2 + tau**2) * rng.standard_t(4, n); return d


def one(a):
    seed, link = a; rng = np.random.default_rng(seed); A, B = made_up(rng, 446, link), made_up(rng, 569, link); out = []
    for use in ((), ('halves', 'yearly', 'speed')): p = R.fit(A, use); l, k, w = R.scores(B, p, use); out += [l.mean(), 100 * k.mean()]
    return out


if __name__ == '__main__':
    for link in (0., 0.7, 1.5):
        with ProcessPoolExecutor(6) as p: x = np.array(list(p.map(one, [(s, link) for s in range(40)])))
        g = x[:, 2] - x[:, 0]; print(f'link {link}: inside 95% same for all {x[:,1].mean():.1f}, early years {x[:,3].mean():.1f} (one run varies by {x[:,3].std():.1f}); log score gain {g.mean():+.3f}, positive in {100*(g>0).mean():.0f}% of runs')
