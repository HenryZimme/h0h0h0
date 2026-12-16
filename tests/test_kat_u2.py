"""Known answers for MF05's uniformity index U^2 = N/(N-1) [1 - sum(dphi^2)] (paper_numbers.U2)."""
import numpy as np
import pytest
from paper_numbers import U2

P = np.array([10.0])


@pytest.mark.parametrize('N', [2, 3, 7, 12])
def test_evenly_spaced_phases_give_one(N):
    t = P[0] * np.arange(N) / N
    assert U2(t, P)[0] == pytest.approx(1.0)


def test_same_phase_gives_zero():
    t = P[0] * np.arange(6)   # every visit lands on phase 0
    assert U2(t, P)[0] == pytest.approx(0.0)


def test_hand_case():
    # phases 0, 0.25, 0.5 -> cyclic gaps .25 .25 .5 -> sum of squares .375 -> 1.5 * .625
    t = P[0] * np.array([0, 0.25, 0.5])
    assert U2(t, P)[0] == pytest.approx(0.9375)


def test_shift_and_order_invariant():
    rng = np.random.default_rng(1)
    t = rng.uniform(0, 60, 12)
    Ps = np.linspace(10, 80, 50)
    base = U2(t, Ps)
    assert np.allclose(U2(t + 3.7, Ps), base)            # phase origin doesn't matter
    assert np.allclose(U2(rng.permutation(t), Ps), base)  # only the set of times does
    assert np.all((base >= 0) & (base <= 1 + 1e-12))
