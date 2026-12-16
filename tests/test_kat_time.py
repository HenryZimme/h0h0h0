"""Known answers for the time conventions: MJD = JD - 2400000.5, and Freedman+94's
'JD + 2,400,000' column is MJD."""
import csv
import numpy as np
import pytest
from astropy.time import Time
from conftest import ROOT


def test_mjd_definition():
    assert Time(51544.5, format='mjd').jd == 2451545.0           # J2000.0
    assert Time(51544.5, format='mjd', scale='utc').iso == '2000-01-01 12:00:00.000'


def test_visit_log_uses_mjd():
    rows = list(csv.DictReader(open(ROOT / 'data/m81/m81_visit_log_from_paper.csv')))
    for r in rows:
        assert float(r['jd']) - float(r['mjd_paper']) == pytest.approx(2400000.5, abs=1e-6)
        utc = Time(float(r['mjd_paper']), format='mjd').iso[:16]
        assert utc == r['utc']


def test_printed_column_is_mjd_not_jd():
    # against MAST exposure starts, MJD agrees to the 0.001 d rounding; JD would be 0.5 d off
    m = list(csv.DictReader(open(ROOT / 'data/m81/m81_paper_vs_mast.csv')))
    d = np.array([float(r['mjd_paper']) - (float(r['jd_mast_start']) - 2400000.5) for r in m])
    assert np.median(abs(d)) < 0.001
    assert np.all(abs(d - 0.5) > 0.4)


def test_heliocentric_bound():
    # |light travel time across 1 AU| <= 8.32 min, the largest a heliocentric correction can be
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    t = Time(2448621.09951, format='jd', scale='utc')
    ltt = t.light_travel_time(SkyCoord('09h55m33.2s', '+69d03m55s'), 'heliocentric',
                              location=EarthLocation.from_geocentric(0, 0, 0, u.m)).to(u.min).value
    assert abs(ltt) < 8.32
