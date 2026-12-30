"""Choose the stations of the small test: long and nearly complete records, one per 5 degree cell, 100 cells at random."""
import numpy as np

day = lambda s: np.datetime64(s, 'D')


def candidates(path='data/stations.txt'):
    best = {}
    for l in open(path):
        w = l.split()
        if len(w) < 11 or w[0] == 'Sta': continue
        a, b, n = day(w[7]), day(w[8]), int(w[10]); lat, lon = float(w[1]), (float(w[2]) + 180) % 360 - 180
        if a > day('2008-01-01') or b < day('2025-12-01') or n < 0.85 * ((b - a).astype(int) + 1): continue
        row = np.floor((lat + 90) / 5); wide = max(1, round(72 * np.cos(np.radians(row * 5 - 87.5)))); cell = int(row), int((lon + 180) / 360 * wide)
        if cell not in best or n > best[cell][1]: best[cell] = (w[0], n, lat, lon)
    return [best[c] for c in sorted(best)]


if __name__ == '__main__':
    c = candidates(); pick = sorted(np.random.default_rng(1).choice(len(c), min(100, len(c)), replace=False)); print(len(c), 'cells with a long record,', len(pick), 'chosen')
    open('data/chosen.txt', 'w').write('\n'.join(c[i][0] for i in pick) + '\n'); open('results/stations.txt', 'w').write('\n'.join('%s %6d %8.3f %9.3f' % c[i] for i in pick) + '\n')
