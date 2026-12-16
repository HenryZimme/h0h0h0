"""Known answers for the MF05 Appendix A spacing rule (scripts/mf05_schedule.py).

Answers come from the closed form t_n = T**(xx**(N-n)) (before rescaling) and from
MF05's printed Tables 1-2, not from this code.
"""
import numpy as np
import pytest
from mf05_schedule import mf05, read_tables_csv

TAB = read_tables_csv()


@pytest.mark.parametrize('N,xx,T', [(2, 0.9, 100.0), (3, 0.91, 100.0), (5, 0.95, 45.0), (12, 0.96, 60.0)])
def test_closed_form(N, xx, T):
    raw = T ** (xx ** np.arange(N - 1, -1, -1.0))
    want = (raw - raw[0]) * T / (T - raw[0])
    assert np.allclose(mf05(N, xx, T), want, rtol=0, atol=1e-9)


def test_n3_by_hand():
    # T=100, xx=0.91: 100**0.91 = 66.06934, 100**0.8281 = 45.31062 -> rescaled middle = 37.96 (MF05 Table 1)
    t = mf05(3, 0.91)
    assert t[1] == pytest.approx((66.06934 - 45.31062) * 100 / (100 - 45.31062), abs=1e-4)
    assert round(t[1], 2) == 37.96


@pytest.mark.parametrize('xx', [0.85, 0.9, 0.95, 0.99])
def test_endpoints_and_increasing_gaps(xx):
    t = mf05(12, xx, 60.0)
    assert t[0] == 0 and t[-1] == pytest.approx(60.0)
    assert np.all(np.diff(np.diff(t)) > 0)   # shortest gap first, by construction


@pytest.mark.parametrize('N', [N for N in sorted(TAB) if N != 12])
def test_printed_tables_reproduced(N):
    # tables print 2 decimals, so 0.005 rounding; 0.01 leaves room for their own arithmetic
    xx, ref = TAB[N]
    assert len(ref) == N
    assert np.max(abs(mf05(N, xx) - np.array(ref))) <= 0.01


def test_n12_printing_error():
    # the N=12 row is labelled 0.960 but its numbers come from 0.950
    xx, ref = TAB[12]
    assert xx == 0.96
    assert np.max(abs(mf05(12, 0.96) - np.array(ref))) > 1.0
    assert np.max(abs(mf05(12, 0.95) - np.array(ref))) <= 0.01


def test_table_covers_n3_to_n20():
    assert sorted(TAB) == list(range(3, 21))
