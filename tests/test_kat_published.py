"""The recovered M81 schedule against what Freedman et al. (1994) print: 18 V and 6 I
epochs per field over Cycles 1 (12 V) and 2 (6 V), 56 frames in Tables 4-5."""
import csv
from collections import Counter
from build_schedules import build
from conftest import ROOT

M = list(csv.DictReader(open(ROOT / 'data/m81/m81_paper_vs_mast.csv')))


def test_56_frames_one_to_one():
    assert len(M) == 56
    assert len({r['obs_id'] for r in M}) == 56
    assert all(r['filter_paper'] == r['filter_mast'] for r in M)


def test_v_epochs_per_cycle():
    rows, _ = build(0.0)
    n = Counter(r['block'] for r in rows)
    assert n['M81 Cyc. 1'] == 12 and n['M81 Cyc. 2'] == 6


def test_epochs_per_field():
    for field in ('major', 'V30'):
        fr = sorted((float(r['mjd_paper']), r['filter_paper']) for r in M if r['field'] == field)
        ep = {}
        for t, f in fr:
            ep.setdefault(f, [])
            if not ep[f] or t - ep[f][-1] > 0.05:
                ep[f].append(t)
        assert len(ep['F555W']) == 18 and len(ep['F785LP']) == 6
