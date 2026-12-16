"""Known answers for the scheduling-latitude helpers in latitude.py."""
import numpy as np
import pytest
from mf05_schedule import mf05
from paper_numbers import mf05_gaps, lead_long
import latitude


@pytest.mark.parametrize('seq,want', [
    ([1, 2, 3, 4, 5], []),                                  # in order
    (['13', '14', '15', '1d', '12'], ['12']),               # first-numbered visit flown last
    (['01', '02', '04', '06', '0a', '05', '0b'], ['05']),   # one visit flown late
    ([3, 1, 2], [3]),
])
def test_out_of_sequence(seq, want):
    assert latitude.out_of_sequence(seq) == want


def test_lead_long_rows_matches_lead_long():
    cases = [[1, 2, 3, 4, 10, 11], [11, 1, 2, 3, 4, 10], [1, 10, 2, 3, 4, 11], [1, 2, 11, 3, 4, 10]]
    G = np.array(cases, float)
    assert latitude.lead_long_rows(G).tolist() == [lead_long(g) for g in G]


def test_no_jitter_keeps_ascending_order():
    rng = np.random.default_rng(1)
    assert latitude.jitter_lead_prob(mf05(12, 0.95, 60.0), 0.0, 100, rng) == 0.0


def test_no_jitter_fits_exactly_in_any_order():
    # the sorted-gap fit ignores order, so a design flown in any order, unjittered, fits with rms 0
    rng = np.random.default_rng(2)
    g = np.diff(mf05(12, 0.95, 60.0))[::-1]
    t = np.concatenate([[0], np.cumsum(g)])
    assert latitude.jitter_sorted_rms(t, mf05_gaps(12, 60.0), 0.0, 10, rng) == pytest.approx(0, abs=1e-9)


@pytest.mark.parametrize('p,k,want', [([0.5, 0.5], 1, 0.75), ([0.5, 0.5], 2, 0.25), ([1, 1, 1], 3, 1.0),
                                      ([0.2, 0.3, 0.4], 0, 1.0)])
def test_poisson_binomial_tail(p, k, want):
    assert latitude.poisson_binomial_tail(p, k) == pytest.approx(want)
