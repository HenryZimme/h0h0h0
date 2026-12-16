"""Known answers for epoch grouping (build_schedules.epochs): merge frames that start
within SEP of the epoch's FIRST frame, so close frames don't chain."""
from build_schedules import epochs


def test_merge_and_split():
    fr = [(0.0, 'a'), (0.01, 'b'), (0.04, 'c'), (1.0, 'd'), (1.06, 'e')]
    assert epochs(fr, 0.05) == [(0.0, ['a', 'b', 'c']), (1.0, ['d']), (1.06, ['e'])]


def test_no_chaining():
    # 0.04 apart each, but the third is 0.08 from the epoch start
    assert epochs([(0.0, 'a'), (0.04, 'b'), (0.08, 'c')], 0.05) == [(0.0, ['a', 'b']), (0.08, ['c'])]


def test_boundary_inclusive():
    assert epochs([(0.0, 'a'), (0.5, 'b')], 0.5) == [(0.0, ['a', 'b'])]


def test_single_and_empty():
    assert epochs([], 0.5) == []
    assert epochs([(3.0, 'a')], 0.5) == [(3.0, ['a'])]
