"""Injection-recovery and known answers for the gap fits in paper_numbers.py."""
import numpy as np
import pytest
from mf05_schedule import mf05
from paper_numbers import XS, mf05_gaps, best_fit, geometric_rms, lead_long

N, T = 12, 60.0
G = mf05_gaps(N, T)


@pytest.mark.parametrize('x0', [0.90, 0.93, 0.95, 0.97])
def test_noise_free_recovery(x0):
    xh, r = best_fit(G, np.diff(mf05(N, x0, T)))
    assert xh == pytest.approx(x0) and r == pytest.approx(0, abs=1e-9)


@pytest.mark.parametrize('x0', [0.93, 0.95, 0.97])
def test_noisy_recovery(x0):
    # 0.2 d gap noise, comparable to the 0.20-0.58 d sorted-gap rms in the paper
    rng = np.random.default_rng(20261214)
    est = []
    for _ in range(200):
        g = np.sort(np.diff(mf05(N, x0, T)) + rng.normal(0, 0.2, N - 1))
        est.append(best_fit(G, g)[0])
    assert abs(np.median(est) - x0) <= 0.02


def test_equal_spacing_hits_grid_top():
    # equal gaps are the xx -> 1 limit, so the fit runs to the top of the grid
    xh, _ = best_fit(G, np.full(N - 1, T / (N - 1)))
    assert xh == XS[-1]


def test_geometric_exact():
    q = 1.2
    g = q ** np.arange(N - 1); g *= T / g.sum()
    assert geometric_rms(g, T) < 1e-3


@pytest.mark.parametrize('g,want', [
    ([1, 2, 3, 4, 10, 11], False),   # ascending, the MF05 order
    ([11, 1, 2, 3, 4, 10], True),    # longest first
    ([1, 10, 2, 3, 4, 11], True),    # second-longest in second place
    ([1, 2, 11, 3, 4, 10], False),   # long gaps, but not in the first two places
])
def test_lead_long(g, want):
    assert lead_long(np.array(g, float)) is want
