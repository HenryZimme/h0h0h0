"""Executed V-band (F555W) epoch schedules for the ten KP monitoring blocks, from raw MAST rows.

Rules (as stated in the paper):
- F555W exposures only; drop exposures shorter than MIN_EXPTIME s (failed visits: e.g. u2780j01t,
  EXPFLAG=INTERRUPTED, "failed to lock on guide stars ... essentially no data").
- Merge frames into one epoch while they start within SEP of the epoch's first frame:
  0.05 d for WF/PC-1 (GO 2227), 0.5 d for WFPC2 (GO 5397, same-visit exposures 0.01-0.09 d apart).
- Epoch time = start (MJD) of its first good frame.
- M81: major-axis field (NGC3031-FIELD), split into Cycle 1/2 at MJD 48800.
- GO 5397: first season only (seasons split at gaps > 100 d). This drops the one F555W visit flown
  about a year after its block (NGC 5457 f1, visit u2780d), which refined periods and was not part of
  the monitoring cadence.
- Repeat visits: u2785j repeats NGC 925 visit u2780j (whose F555W exposures failed guide-star
  acquisition) with the same nine-exposure filter sequence. The realized data keep the repeat;
  the scheduled (planned) times keep u2780j at its scheduled time and drop the repeat.
Writes data/schedules.csv (one row per epoch) and prints a per-block summary.
"""
import csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MIN_EXPTIME = 10.0
SEP = {'WF/PC-1': 0.05, 'WFPC2': 0.5}
KP5397 = {'NGC3351': 'NGC 3351', 'NGC3621': 'NGC 3621', 'NGC4321': 'NGC 4321', 'NGC4414': 'NGC 4414',
          'NGC4725': 'NGC 4725', 'NGC5457-FLD1': 'NGC 5457 (f1)', 'NGC7331': 'NGC 7331', 'NGC925': 'NGC 925'}
REPEAT_OF = {'u2785j': 'u2780j'}   # repeat visit rootname -> visit it repeats


def epochs(frames, sep):
    """frames: sorted list of (mjd, obs_id). Returns list of (epoch_mjd, [obs_ids])."""
    out = []
    for t, oid in frames:
        if out and t - out[-1][0] <= sep:
            out[-1][1].append(oid)
        else:
            out.append((t, [oid]))
    return out


def load_frames():
    """(block_source, instrument) -> list of (mjd, obs_id, exptime) for F555W."""
    src = {}
    for r in csv.DictReader(open(ROOT / 'data/m81/m81_paper_vs_mast.csv')):
        if r['target'] == 'NGC3031-FIELD' and r['filter_mast'] == 'F555W':
            src.setdefault(('M81', 'WF/PC-1'), []).append(
                (float(r['jd_mast_start']) - 2400000.5, r['obs_id'], float(r['exptime'])))
    for r in csv.DictReader(open(ROOT / 'data/kp5397/kp5397_frames.csv')):
        if r['target_name'] in KP5397 and r['filters'] == 'F555W':
            src.setdefault((r['target_name'], 'WFPC2'), []).append(
                (float(r['t_min']), r['obs_id'], float(r['t_exptime'])))
    return src


def build(min_exptime=MIN_EXPTIME, repeats=True, exclude=()):
    """Realized data: the defaults. Scheduled (planned) times: min_exptime=0 keeps failed exposures
    at the times the scheduler chose, and repeats=False drops visits that repeat a failed one.
    exclude: visit rootnames (ipppss) to leave out."""
    rows, dropped = [], []
    for (tgt, instr), fr in sorted(load_frames().items()):
        fr.sort()
        fr = [x for x in fr if x[1][:6] not in exclude and (repeats or x[1][:6] not in REPEAT_OF)]
        dropped += [(tgt, o, e) for t, o, e in fr if e < min_exptime]
        good = [(t, o) for t, o, e in fr if e >= min_exptime]
        if tgt == 'M81':
            blocks = {'M81 Cyc. 1': [x for x in good if x[0] < 48800],
                      'M81 Cyc. 2': [x for x in good if x[0] >= 48800]}
        else:
            t = np.array([x[0] for x in good])
            cut = np.where(np.diff(t) > 100)[0]
            first = good[:cut[0] + 1] if len(cut) else good
            blocks = {KP5397[tgt]: first}
        for name, frames in blocks.items():
            ep = epochs(frames, SEP[instr])
            t0 = ep[0][0]
            for i, (t, ids) in enumerate(ep):
                rows.append(dict(block=name, instrument=instr, epoch=i + 1, mjd=round(t, 5),
                                 t_rel_d=round(t - t0, 4), n_frames=len(ids), obs_ids=' '.join(ids)))
    return rows, dropped


if __name__ == '__main__':
    rows, dropped = build()
    out = ROOT / 'data/schedules.csv'
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print('dropped (exptime < %g s):' % MIN_EXPTIME, dropped)
    for b in dict.fromkeys(r['block'] for r in rows):
        e = [r for r in rows if r['block'] == b]
        print(f"{b:14s} {e[0]['instrument']:7s} N={len(e):2d} T={e[-1]['t_rel_d']:6.2f} "
              f"frames/epoch={[r['n_frames'] for r in e]}  t-t0: {' '.join('%.2f' % r['t_rel_d'] for r in e)}")
    print('wrote', out.relative_to(ROOT), len(rows), 'rows')
