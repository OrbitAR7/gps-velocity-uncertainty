"""Four stations: the speed and its 95% range from 2008 to 2015, carried on over the later years.

python plot.py FILE "P307=Madera, California" ...        (needs the station files)
"""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import speed as S

if __name__ == '__main__':
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.4))
    for ax, (s, title) in zip(axes.ravel(), [a.split('=') for a in sys.argv[2:]]):
        t, u = S.read(s); g = (t >= 2008) & (t < 2026); t, u = t[g], u[g]; e = t < 2016; v, sd = S.midas(t[e], u[e], S.steps(s)); c = t[e].mean(); level = np.median(u[e] - v * (t[e] - c)); g, tw, uw = S.weekly(t, u); k = 1000 if np.ptp(uw) > 2000 else 1
        ax.plot(tw, (uw - level) / k, '.', ms=2.5, color='0.45'); x = np.array([2008, 2026.]); f = np.linspace(2016, 2026, 50); ax.plot(x, v * (x - c) / k, '-', color='#b5512b', lw=1.4, label='speed from 2008 to 2015'); ax.fill_between(f, (v - 1.96*sd) * (f - c) / k, (v + 1.96*sd) * (f - c) / k, color='#b5512b', alpha=.22, lw=0, label='its 95% range')
        ax.axvline(2016, color='0.3', lw=.8, ls='--'); ax.set_title(title, fontsize=10.5); ax.set_ylabel('height [%s]' % ('m' if k == 1000 else 'mm')); ax.set_xlim(2008, 2026); ax.grid(color='0.9', lw=.6); ax.set_axisbelow(True); ax.tick_params(direction='in', top=True, right=True)
    axes[0, 0].legend(fontsize=8.5, loc='best'); fig.tight_layout(); fig.savefig(sys.argv[1], dpi=140)
