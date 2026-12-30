"""Get the lists and then the stations of the small test or of the study from the Nevada Geodetic Laboratory.

python get_data.py lists | stations | study
"""
import sys, time, urllib.request, pathlib
from concurrent.futures import ThreadPoolExecutor

HOME = 'https://geodesy.unr.edu/'; D = pathlib.Path('data')
LISTS = {'stations.txt': 'NGLStationPages/DataHoldings.txt', 'steps.txt': 'NGLStationPages/steps.txt', 'midas.txt': 'gps_timeseries/IGS20/midas/midas.IGS.txt', 'midas_steps.txt': 'gps_timeseries/IGS20/midas/midas.IGS.step'}


def get(name, url):
    p = D / name
    if p.exists(): return 0
    p.parent.mkdir(parents=True, exist_ok=True)
    for wait in (2, 10, 30):
        try:
            b = urllib.request.urlopen(HOME + url, timeout=120).read(); p.with_suffix('.part').write_bytes(b); p.with_suffix('.part').rename(p); return len(b)
        except OSError as e: print(name, e, flush=True); time.sleep(wait)
    return -1


if __name__ == '__main__':
    want = LISTS if sys.argv[1] == 'lists' else {f'series/{s}.tenv3': f'gps_timeseries/IGS20/tenv3/IGS20/{s}.tenv3' for s in (l.split()[0] for l in open('data/chosen.txt' if sys.argv[1] == 'stations' else 'data/study.txt'))}
    with ThreadPoolExecutor(3) as p: n = list(p.map(lambda a: get(*a), want.items()))
    print(len(n), 'files,', sum(x for x in n if x > 0) // 10**6, 'MB new, failed:', [k for k, x in zip(want, n) if x < 0])
