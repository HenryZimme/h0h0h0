"""Scheduling latitude: was the executed order something the HST schedulers could have produced
from an ascending MF05 design, by placing each visit anywhere within a tolerance window?

Two kinds of departure are treated separately:
- Moved visits: a visit flown out of its visit-number order (the Phase II visit numbers run in
  planned order in every block with no rescheduled visit). Found from the archive rootnames.
- Jitter: every epoch displaced independently by up to +-tau d from its design time.
"""
import csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def lead_long_rows(G):
    """Row-wise long-leading-gap test (same definition as paper_numbers.lead_long):
    one of the two longest gaps sits in the first two positions. G: (n, N-1)."""
    top2 = np.argsort(-G, axis=1)[:, :2]
    return np.any(top2 <= 1, axis=1)


def out_of_sequence(seq):
    """Items to remove so the rest is increasing: the complement of a longest increasing
    subsequence (the earliest-ending one, ties broken toward keeping earlier items)."""
    n = len(seq)
    best = [1] * n; prev = [-1] * n
    for i in range(n):
        for j in range(i):
            if seq[j] < seq[i] and best[j] + 1 > best[i]:
                best[i], prev[i] = best[j] + 1, j
    i = int(np.argmax(best)); keep = set()
    while i >= 0:
        keep.add(i); i = prev[i]
    return [seq[k] for k in range(n) if k not in keep]


def visits(target):
    """Visits of one GO 5397 target in execution order: list of (visit ss, start mjd, filters),
    all filters. ss = characters 5-6 of the rootname u ppp ss oo t."""
    v = {}
    for r in csv.DictReader(open(ROOT / 'data/kp5397/kp5397_frames.csv')):
        if r['target_name'] == target:
            v.setdefault(r['obs_id'][4:6], []).append((float(r['t_min']), r['filters']))
    return sorted(((ss, min(x[0] for x in fr), sorted({x[1] for x in fr})) for ss, fr in v.items()),
                  key=lambda x: x[1])


def jitter_lead_prob(design, tau, n, rng):
    """P(long leading gap) when each epoch of `design` (ascending times) moves by U(-tau, tau)."""
    t = np.sort(design[None, :] + rng.uniform(-tau, tau, (n, design.size)), axis=1)
    return float(np.mean(lead_long_rows(np.diff(t, axis=1))))


def jitter_sorted_rms(design_ordered, G, tau, n, rng):
    """Median best-fit sorted-gap rms (grid G of model gaps) when the epochs of a design flown in a
    given order (times design_ordered) each move by U(-tau, tau)."""
    t = np.sort(design_ordered[None, :] + rng.uniform(-tau, tau, (n, design_ordered.size)), axis=1)
    g = np.sort(np.diff(t, axis=1), axis=1)
    r = np.sqrt(np.mean((G[None, :, :] - g[:, None, :]) ** 2, axis=2)).min(axis=1)
    return float(np.median(r))


def poisson_binomial_tail(p, k):
    """P(at least k successes) for independent trials with probabilities p."""
    dist = np.zeros(len(p) + 1); dist[0] = 1.0
    for q in p:
        dist[1:] = dist[1:] * (1 - q) + dist[:-1] * q; dist[0] *= 1 - q
    return float(dist[k:].sum())
