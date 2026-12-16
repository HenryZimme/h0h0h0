"""Recompute every number stated in the RNAAS note from data/ (raw MAST rows) and the MF05 tables.
Run: python scripts/paper_numbers.py > data/paper_numbers.txt
"""
import csv, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from mf05_schedule import mf05, read_tables_csv
import build_schedules

XS = np.round(np.arange(0.80, 0.99951, 0.0005), 4)   # exponent grid; upper edge 0.9995
RNG = np.random.default_rng(20261213)
N_RANDOM = 2000
# Freedman et al. (1994) Tables 4-5 print times to 0.001 d, so rounding alone allows
# |paper - MAST| <= 0.0005 d = 0.72 min. A frame within this is a match in time.
ROUND_TOL_MIN = 0.0005 * 1440


def schedules(min_exptime=build_schedules.MIN_EXPTIME):
    rows, _ = build_schedules.build(min_exptime)
    S = {}
    for r in rows:
        S.setdefault(r['block'], ([], r['instrument']))[0].append(r['t_rel_d'])
    return {k: (np.array(v[0]), v[1]) for k, v in S.items()}


def mf05_gaps(N, T):
    """(len(XS), N-1) model gaps for every exponent on the grid."""
    return np.array([np.diff(mf05(N, x, T)) for x in XS])


def best_fit(G, gaps):
    r = np.sqrt(np.mean((G - gaps[None, :]) ** 2, axis=1)); i = int(np.argmin(r))
    return XS[i], r[i]


def geometric_rms(gaps, T):
    """Best constant-ratio gap sequence (ascending) normalized to span T, fitted to sorted gaps."""
    n = len(gaps); best = np.inf
    for q in np.arange(1.0005, 2.0, 0.0005):
        c = T * (q - 1) / (q ** n - 1)
        best = min(best, np.sqrt(np.mean((c * q ** np.arange(n) - gaps) ** 2)))
    return best


def U2(t, P):
    """Uniformity index squared (MF05 Eq. 4; Eq. 1 of the note): U^2 = N/(N-1) [1 - sum(cyclic phase gaps^2)]; 1 = uniform, 0 = all at one phase."""
    ph = np.sort((t[None, :] / P[:, None]) % 1, axis=1)
    d = np.diff(np.concatenate([ph, ph[:, :1] + 1], axis=1), axis=1)
    N = t.size
    return N / (N - 1) * (1 - np.sum(d ** 2, axis=1))


def section(title):
    print('\n' + '=' * 8, title)


def lead_long(g):
    """Long leading gap, the one definition used throughout: one of the two longest gaps sits in the
    first two positions."""
    return bool(lead_long_gaps(g))


def lead_long_gaps(g):
    """The gaps among the first two that are also among the two longest."""
    top2 = set(np.argsort(-g)[:2].tolist())
    return [float(g[i]) for i in (0, 1) if i in top2]


def main():
    # Design tests use the SCHEDULED times: every visit as executed, including the four F555W exposures that
    # failed to acquire guide stars (their times are what the scheduler chose): u2781x01t in NGC 7331, whose
    # epoch keeps its other frames, and u2780j01t-j03t, one whole NGC 925 visit, which the realized data lose.
    # Realized-data differences are reported in the last section.
    Sreal = schedules()
    S = schedules(0.0)

    section('M81 / GO 2227 validation')
    m = list(csv.DictReader(open(ROOT / 'data/m81/m81_paper_vs_mast.csv')))
    dt = np.array([float(r['dt_min']) for r in m])
    print('frames', len(m), 'unique MAST ids', len({r['obs_id'] for r in m}),
          'filter mismatches', sum(r['filter_paper'] != r['filter_mast'] for r in m))
    # dt_min = paper - MAST
    print('|dt| <= %.2f min (rounding of 0.001 d): %d  outside:' % (ROUND_TOL_MIN, int(np.sum(abs(dt) <= ROUND_TOL_MIN))),
          [(r['obs_id'], r['field'], r['filter_mast'], r['dt_min']) for r in m if abs(float(r['dt_min'])) > ROUND_TOL_MIN])
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    m81 = SkyCoord('09h55m33.2s', '+69d03m55s')
    tt = Time([float(r['jd_mast_start']) for r in m], format='jd', scale='utc')
    ltt = tt.light_travel_time(m81, 'heliocentric', location=EarthLocation.from_geocentric(0, 0, 0, u.m)).to(u.min).value
    print('heliocentric correction HJD - JD, all 56 frames (min): %.2f to %.2f' % (ltt.min(), ltt.max()))
    # If the paper's times were heliocentric, every frame would have dt = +ltt to within rounding.
    hel = abs(dt - ltt) <= ROUND_TOL_MIN
    print('frames consistent with heliocentric times (|dt - ltt| <= %.2f min): %d of %d' % (ROUND_TOL_MIN, int(hel.sum()), len(m)))
    for r, d_, l_ in zip(m, dt, ltt):
        if abs(d_) > ROUND_TOL_MIN:
            print(f"  {r['obs_id']} {r['filter_mast']:6s} dt {d_:+6.2f}  ltt {l_:+5.2f}  dt-ltt {d_ - l_:+6.2f}  sign matches ltt: {np.sign(d_) == np.sign(l_)}")
    for cyc, lo, hi in [(1, 0, 2448800), (2, 2448800, 1e9)]:
        j = [float(r['jd_mast_start']) for r in m if lo <= float(r['jd_mast_start']) < hi]
        print(f'Cycle {cyc} (all frames, both fields): {Time(min(j), format="jd").iso[:16]} to {Time(max(j), format="jd").iso[:16]}')

    section('GO 5397 target coverage')
    for r in csv.DictReader(open(ROOT / 'data/kp5397/kp5397_summary.csv')):
        print(f"  {r['target']:14s} nV={r['nV']:>2s} seasons={r['seasons']}")

    section('Epoch merging')
    rows, dropped = build_schedules.build()
    print('dropped exposures (< %g s):' % build_schedules.MIN_EXPTIME, dropped)
    seps = []
    for (tgt, instr), fr in build_schedules.load_frames().items():
        if instr != 'WFPC2': continue
        t = np.array(sorted(x[0] for x in fr if x[2] >= build_schedules.MIN_EXPTIME))
        d = np.diff(t); seps += list(d[d < 0.5])
    print('within-epoch frame separations (d): min %.3f  max %.3f  n=%d' % (min(seps), max(seps), len(seps)))
    pairs = []
    for (tgt, instr), fr in build_schedules.load_frames().items():
        if instr != 'WFPC2': continue
        visits = {}
        for t, o, e in fr:
            if e >= build_schedules.MIN_EXPTIME: visits.setdefault(o[:6], []).append(t)   # rootname ipppss = visit
        for t in visits.values():
            pairs += list(np.diff(sorted(t)))
    print('consecutive F555W exposures within one visit (d): %.3f-%.3f, median %.3f, n=%d'
          % (min(pairs), max(pairs), np.median(pairs), len(pairs)))
    multi = [r for r in rows if len({o[:6] for o in r['obs_ids'].split()}) > 1]   # epochs spanning >1 visit (rootname ipppss)
    tmin = {x[1]: x[0] for fr in build_schedules.load_frames().values() for x in fr}
    for r in multi:
        t = sorted(tmin[o] for o in r['obs_ids'].split())
        print('epoch merging two visits: %s epoch %d, visits %s, span %.3f d' % (
            r['block'], r['epoch'], sorted({o[:6] for o in r['obs_ids'].split()}), t[-1] - t[0]))
    print('smallest between-epoch gap (d): %.3f' % min(np.min(np.diff(t)) for t, _ in S.values()))

    section('Known-answer test vs MF05 Tables 1-2')
    tab = read_tables_csv()
    res = {N: np.max(abs(mf05(N, xx) - np.array(ref))) for N, (xx, ref) in tab.items()}
    ok = {N: r for N, r in res.items() if r <= 0.01}
    print('rows', len(tab), 'reproduced', len(ok), 'max residual among them %.3f' % max(ok.values()))
    print('N=12 at printed %.3f: %.3f; at 0.950: %.3f' % (tab[12][0], res[12], np.max(abs(mf05(12, 0.95) - np.array(tab[12][1])))))

    section('Table 1 and gap-set fits')
    stats = {}
    print(f"{'block':14s} {'instr':7s} {'N':>2s} {'span':>6s} {'xx_sort':>7s} {'rms_sort':>8s} {'rms_geom':>8s} "
          f"{'xx_exec':>7s} {'rms_exec':>8s} {'sd_gaps':>7s} {'p_rand':>7s}")
    for k, (t, instr) in S.items():
        g = np.diff(t); N = t.size; T = t[-1]; G = mf05_gaps(N, T)
        xs_s, r_s = best_fit(G, np.sort(g)); xs_e, r_e = best_fit(G, g)
        r_g = geometric_rms(np.sort(g), T)
        # random uniform schedules, same N and span, ends pinned
        R = np.sort(RNG.uniform(0, T, (N_RANDOM, N - 2)), axis=1)
        R = np.sort(np.diff(np.concatenate([np.zeros((N_RANDOM, 1)), R, np.full((N_RANDOM, 1), T)], axis=1)), axis=1)
        r_rand = np.sqrt(np.mean((G[None, :, :] - R[:, None, :]) ** 2, axis=2)).min(axis=1)
        p = (1 + np.sum(r_rand <= r_s)) / (N_RANDOM + 1)
        stats[k] = dict(t=t, g=g, rs=r_s, sd=np.std(g), xs=xs_s, re=r_e, rg=r_g)
        print(f"{k:14s} {instr:7s} {N:2d} {T:6.1f} {xs_s:7.4f} {r_s:8.2f} {r_g:8.2f} {xs_e:7.4f} {r_e:8.2f} {np.std(g):7.2f} {p:7.4f}")
    rs = [s['rs'] for s in stats.values()]; xs_ = [s['xs'] for s in stats.values()]
    d = [s['rg'] - s['rs'] for s in stats.values()]
    print('sorted xx range %.4f-%.4f (2 dp: %.2f-%.2f); rms range %.2f-%.2f' % (min(xs_), max(xs_), min(xs_), max(xs_), min(rs), max(rs)))
    print('geometric better in %d, worse in %d, max |diff| %.2f d' % (sum(x < 0 for x in d), sum(x > 0 for x in d), max(abs(np.array(d)))))

    section('Execution order')
    reordered = []
    for k, s in stats.items():
        g = s['g']; rank = np.argsort(np.argsort(-g)) + 1      # 1 = longest
        asc = bool(np.all(np.diff(g) >= 0))
        if lead_long(g): reordered.append(k)
        if not asc and not lead_long(g):
            inv = [(round(float(a), 2), round(float(b), 2)) for a, b in zip(g, g[1:]) if b < a]
            print(f'  NOTE {k}: not strictly ascending, but no long gap leads; inversions {inv}')
        print(f"{k:14s} ascending={asc!s:5s} first gaps {np.round(g[:3], 2).tolist()} ranks(1=longest) {rank[:3].tolist()} "
              f"long leading gaps {[round(x, 2) for x in lead_long_gaps(g)]}  exec-order fit no better than equal spacing={s['re'] >= s['sd'] - 0.005}")
    lead = [x for k in reordered for x in lead_long_gaps(stats[k]['g'])]
    ratio = [stats[k]['sd'] / stats[k]['rs'] for k in reordered]
    print('reordered blocks:', len(reordered), reordered)
    print('long leading gaps in reordered blocks: %.2f-%.2f d' % (min(lead), max(lead)))
    print('executed sd / sorted rms (reordered): %.1f-%.1f, median %.1f' % (min(ratio), max(ratio), np.median(ratio)))
    print('executed-order best fit vs equal spacing: min over blocks of (rms_exec - sd_gaps) = %.3f d'
          % min(stats[k]['re'] - stats[k]['sd'] for k in reordered))

    section('Phase uniformity, U^2 (all differences below are in U^2, not U)')
    for lo, hi in [(10, 80), (10, 100), (5, 150)]:
        P = np.arange(lo, hi + 1e-9, 0.01); dm, ds, worse = [], [], 0
        for k in reordered:
            t = stats[k]['t']; a = np.concatenate([[0], np.cumsum(np.sort(np.diff(t)))])
            ue, ua = U2(t, P), U2(a, P)
            dm.append(ue.mean() - ua.mean()); ds.append(ue.std() - ua.std()); worse += ue.std() > ua.std()
            if (lo, hi) == (10, 80):
                print(f"  {k:14s} mean exec {ue.mean():.3f} asc {ua.mean():.3f} | sd exec {ue.std():.3f} asc {ua.std():.3f}")
        print(f'P={lo}-{hi} d: max|mean diff| {max(map(abs, dm)):.3f}  max|sd diff| {max(map(abs, ds)):.3f}  '
              f'spread larger for executed in {worse}/{len(reordered)}')

    section('Realized data (failed exposures dropped) vs scheduled times used above')
    for k in S:
        a, b = Sreal[k][0], S[k][0]
        if a.size != b.size or np.max(abs(a - b)) > 1e-3:
            g = np.diff(a); G = mf05_gaps(a.size, a[-1]); xs_s, r_s = best_fit(G, np.sort(g))
            print(f"{k}: scheduled N={b.size}, realized N={a.size}; realized sorted xx={xs_s:.4f} rms={r_s:.2f} sd={np.std(g):.2f}  "
                  f"t-t0: {np.round(a, 2).tolist()}")


if __name__ == '__main__':
    main()
