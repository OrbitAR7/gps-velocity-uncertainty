"""Choose the stations of the study and split them into a building part and a test part (whole 10 degree blocks)."""
import numpy as np
from choose import day

FAR = 100     # km from the small-test stations


def long_records():
    for l in open('data/stations.txt'):
        w = l.split()
        if len(w) < 11 or w[0] == 'Sta': continue
        a, b, n = day(w[7]), day(w[8]), int(w[10])
        if a <= day('2008-01-01') and b >= day('2025-12-01') and n >= 0.85 * ((b - a).astype(int) + 1): yield w[0], float(w[1]), (float(w[2]) + 180) % 360 - 180, n


def cell(lat, lon, size):
    """Cells that keep their width in km towards the poles."""
    row = int((lat + 90) // size); wide = max(1, round(360 / size * np.cos(np.radians(row * size - 90 + size / 2)))); return row, int((lon + 180) / 360 * wide)


def km(a, b):
    """Distances between two lists of (latitude, longitude)."""
    x, y = (np.array([np.cos(p) * np.cos(l), np.cos(p) * np.sin(l), np.sin(p)]).T for p, l in (np.radians(np.array(c)).T for c in (a, b))); return 6371 * np.arccos(np.clip(x @ y.T, -1, 1))


if __name__ == '__main__':
    old = set(open('data/chosen.txt').read().split()); best = {}; seen = []
    for s, lat, lon, n in long_records():
        if s in old: seen.append((lat, lon)); continue
        c = cell(lat, lon, 1)
        if c not in best or n > best[c][3]: best[c] = (s, lat, lon, n)
    S = [best[c] for c in sorted(best)]; B = [cell(s[1], s[2], 10) for s in S]; blocks = sorted(set(B)); build = set(); count = 0
    for i in np.random.default_rng(2).permutation(len(blocks)):
        if count >= 0.4 * len(S): break
        build.add(blocks[i]); count += B.count(blocks[i])
    near = km([s[1:3] for s in S], seen).min(1) < FAR; part = ['build' if b in build or k else 'test' for b, k in zip(B, near)]
    with open('data/study.txt', 'w') as f: [f.write('%s %8.3f %9.3f  %3d %3d  %s\n' % (*s[:3], *b, p)) for s, b, p in zip(S, B, part)]
    print(len(S), 'stations in', len(blocks), 'blocks:', part.count('build'), 'to build,', part.count('test'), 'to test in', len({b for b, p in zip(B, part) if p == 'test'}), 'blocks')
