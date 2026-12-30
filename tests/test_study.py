import pathlib, sys
from unittest.mock import patch
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent))
import measure as M, rules as R, score, speed as S, stations as P

NONE = np.array([]); T = 2008 + np.arange(18 * 365) / 365.25


def test_midas_finds_a_straight_line_with_a_yearly_wave():
    v, s = S.midas(T, 3.0 * (T - 2008) + 8 * np.sin(2 * np.pi * T), NONE)
    assert abs(v - 3) < 0.02 and s < 0.02


def test_midas_with_a_listed_and_an_unlisted_jump():
    u = 3.0 * (T - 2008) + np.random.default_rng(1).normal(0, 3, len(T)) + 80 * (T >= 2015.3)
    assert abs(S.midas(T, u, np.array([2015.3]))[0] - 3) < 0.3
    assert abs(S.midas(T, u, NONE)[0] - 3) < 0.6


def test_no_pair_crosses_a_listed_step():
    st = np.array([2010.2, 2013.7]); p = S._pairs(T, st)
    assert not any(((T[p[:, 0]] < s) & (T[p[:, 1]] > s)).any() for s in st)


def test_early_measures_use_nothing_after_2015():
    g = np.random.default_rng(2); u = 2 * (T - 2008) + g.normal(0, 4, len(T)); w = np.where(T >= S.EARLY[1], g.normal(0, 900, len(T)), u)
    with patch.object(S, 'steps', lambda s: np.array([2011.4, 2018.2])), patch.object(M, 'quakes', lambda: {}): assert M.early_years('X', 10.0, 20.0, T, u) == M.early_years('X', 10.0, 20.0, T, w)


def test_ranges_of_the_fitted_rule_hold_on_new_made_up_stations():
    from check_rules import made_up
    g = np.random.default_rng(3); use = ('yearly', 'speed'); p = R.fit(made_up(g, 1500, 1.0), use); inside = R.scores(made_up(g, 6000, 1.0), p, use)[1]
    assert abs(inside.mean() - 0.95) < 0.015


def test_distances():
    assert np.allclose(P.km([(0, 0), (90, 0)], [(0, 90)]), 6371 * np.pi / 2)


def test_no_test_station_is_near_one_of_the_small_test():
    seen = [tuple(map(float, l.split()[2:4])) for l in open('results/stations.txt')]; rows = [l.split() for l in open('data/study.txt')]
    assert P.km([(float(r[1]), float(r[2])) for r in rows if r[5] == 'test'], seen).min() > P.FAR


def test_rules_are_the_frozen_ones():
    score.frozen()
