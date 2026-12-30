"""Check the methods on known answers: the laboratory's own speeds, and made-up series."""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
import speed as S

STA = open('data/chosen.txt').read().split()


def against_table(sta): t, u = S.read(sta); return S.midas(t, u, S.steps(sta))


def made_up(a):
    sta, seed = a; rng = np.random.default_rng([seed, STA.index(sta)]); t, _ = S.read(sta); st = S.steps(sta); g = (t >= S.EARLY[0]) & (t < S.LATER[1]); t = t[g]; i = np.round((t - t[0]) * 365.25).astype(int); n = i[-1] + 1
    h = np.cumprod(np.r_[1, (np.arange(1, n) - 0.5) / np.arange(1, n)]); m = 2 * n; f = np.fft.irfft(np.fft.rfft(h, m) * np.fft.rfft(rng.normal(size=n), m), m)[:n] * 15 * 365.25**-0.25
    u = f[i] + 4 * rng.normal(size=len(t)) + 2 * t - 2 * t[0] + 5 * np.sin(2 * np.pi * t + rng.uniform(0, 6.3)) + sum(rng.normal() * 10 * (t >= s) for s in st if t[0] < s < t[-1]); return S.compare(t, u, st)[0]


if __name__ == '__main__':
    with ProcessPoolExecutor(8) as p:
        if sys.argv[1] == 'table':
            mine = np.array(list(p.map(against_table, STA))); T = {w[0]: (float(w[10]) * 1e3, float(w[13]) * 1e3) for w in (l.split() for l in open('data/midas.txt'))}; ok = [i for i, s in enumerate(STA) if s in T]; print('not in the table:', [s for s in STA if s not in T]); mine = mine[ok]; names = [STA[i] for i in ok]; lab = np.array([T[s] for s in names])
            d = np.abs(mine[:, 0] - lab[:, 0]); r = mine[:, 1] / lab[:, 1]; print('speed within 0.1 mm/yr: %d of %d, uncertainty within 10%%: %d' % ((d <= 0.1).sum(), len(d), (np.abs(r - 1) <= 0.1).sum())); print('median difference %.3f mm/yr, median ratio of uncertainties %.3f' % (np.median(d), np.median(r)))
            for i in np.argsort(-d)[:6]: print(names[i], 'mine %.2f +- %.2f, laboratory %.2f +- %.2f' % (*mine[i], *lab[i]))
        else:
            R = np.array(list(p.map(made_up, [(s, k) for k in range(4) for s in STA], chunksize=5))); z = (R[:, :, 1] - R[:, :, 0]) / R[:, :, 3]
            for j, n in enumerate(('plain fit', 'flicker noise', 'MIDAS')): print(f'{n:14s} inside 95%: {100*np.mean(np.abs(z[:, j]) < 1.96):.1f}%, inside 68%: {100*np.mean(np.abs(z[:, j]) < 1):.1f}%, mean squared {np.mean(z[:, j]**2):.2f}, early speed off by {np.std(R[:, j, 0] - 2):.2f} mm/yr, stated {np.sqrt(np.mean(R[:, j, 2]**2)):.2f}')
            print(len(R), 'made-up series, true speed 2 mm/yr, counting error about %.1f points' % (100 * np.sqrt(.05 * .95 / len(R))))
