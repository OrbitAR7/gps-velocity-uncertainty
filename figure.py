"""Two figures of the test: how often the later speed is inside the 95% range, and a map of where the published range missed."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import rules as R
from score import share

RED, BLUE = '#b5512b', '#2f6d8a'


def land():
    """Outlines of the land as lists of longitude and latitude."""
    return [np.array([l.split() for l in part.splitlines() if l], float) for part in open('data/land.txt').read().split('>')[1:]]


def inside(d, top, P):
    fig, a = plt.subplots(figsize=(7.4, 4.2)); groups = (('all stations', np.ones(len(top), bool), '0.25', 'o', .2), ('stations flagged by their early years', top, RED, 's', 0), ('the others', ~top, BLUE, '^', -.2))
    for y, (q, use) in enumerate(((None, ()), *((np.array(P[n]['p']), P[n]['use']) for n in ('same for all', 'early years')))):
        ok = R.scores(d, q, use)[1]
        for g, m, c, s, dy in groups: v = [float(x) for x in share(ok[m], d['block'][m]).replace('(', ' ').replace(')', ' ').replace('to', ' ').split()]; a.plot(v[1:], [2 - y + dy] * 2, color=c, lw=1.6); a.plot(v[0], 2 - y + dy, s, color=c, ms=6.5, label=g if y == 0 else None)
    a.axvline(95, color='0.4', lw=.9, ls='--'); a.set_yticks([2, 1, 0], ['as published', 'same widening\nfor all', 'widening from\nthe early years']); a.set_xlim(75, 101); a.set_ylim(-.95, 2.5); a.set_xlabel('later speed inside the 95% range [% of stations]'); a.legend(fontsize=8.5, loc='lower left'); a.grid(color='0.9', lw=.6); a.set_axisbelow(True)
    a.tick_params(direction='in', top=True, right=True); fig.tight_layout(); fig.savefig('results/inside_95.png', dpi=140)


def world(d, top):
    out = np.abs(d['change'] / d['s']) >= 1.959964; fig, b = plt.subplots(figsize=(11, 5.4)); b.set_axisbelow(True); b.grid(color='0.88', lw=.6)
    for p in land(): sea = (p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1]).sum() > 0; b.fill(p[:, 0], p[:, 1], fc='white' if sea else '#ece8df', ec='#a9a294', lw=.6, zorder=1)     # the Caspian Sea runs the other way round
    b.plot(d['lon'][~out], d['lat'][~out], '.', color='0.42', ms=4.5, zorder=2, label=f'inside the published range ({(~out).sum()})')
    for m, c, s, n in ((out & top, RED, 's', 'outside, flagged by the early years'), (out & ~top, BLUE, '^', 'outside, not flagged')): b.plot(d['lon'][m], d['lat'][m], s, color=c, ms=7, mec='white', mew=.7, zorder=3, label=f'{n} ({m.sum()})')
    b.set_xlim(-180, 180); b.set_ylim(-75, 85); b.set_aspect('equal'); b.set_xticks(range(-180, 181, 30)); b.set_yticks(range(-60, 85, 30)); b.set_xlabel('longitude [deg]'); b.set_ylabel('latitude [deg]'); b.legend(fontsize=9, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False); b.tick_params(direction='in', top=True, right=True); fig.tight_layout(); fig.savefig('results/map.png', dpi=140)


if __name__ == '__main__':
    P = json.load(open('settings.json')); p = P['early years']; d = R.load('test'); k = ~np.isnan(d['early']); d = {n: v[k] for n, v in d.items()}; tau = R.features(d, p['use']) @ np.array(p['p'][3:]); top = tau > np.quantile(tau, 2 / 3); inside(d, top, P); world(d, top)
