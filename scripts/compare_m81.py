"""Match the Freedman+1994 table dates to MAST t_min (exposure start, MJD) for program 2227."""
import csv, sys
from astroquery.mast import Observations
o=Observations.query_criteria(proposal_id="2227", obs_collection="HST")
o=o[o['dataproduct_type']=='image']; o.sort('t_min')
print('MAST program 2227 image rows:', len(o), 'targets:', sorted(set(o['target_name'])), 'filters:', sorted(set(o['filters'])))
paper=list(csv.DictReader(open(sys.argv[1])))
rows=[]
for p in paper:
    mjd=float(p['mjd_paper'])  # column labelled "JD + 2,400,000"; it matches t_min only when read as MJD
    i=abs(o['t_min']-mjd).argmin(); m=o[i]
    rows.append(dict(field=p['field'],filter_paper=p['filter'],mjd_paper=mjd,obs_id=m['obs_id'],target=m['target_name'],
        filter_mast=m['filters'],jd_mast_start=round(m['t_min']+2400000.5,5),exptime=m['t_exptime'],
        dt_min=round((mjd-m['t_min'])*1440,2)))
w=csv.DictWriter(open(sys.argv[2],'w',newline=''),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
used={r['obs_id'] for r in rows}
print('paper frames',len(paper),'unique MAST matches',len(used))
print('filter mismatches',sum(r['filter_paper']!=r['filter_mast'] for r in rows))
print('field mismatches',sum((r['field']=='V30')!=(r['target'].endswith('V30')) for r in rows))
d=[r['dt_min'] for r in rows]; print('paper MJD - MAST start (min): min %.2f max %.2f'%(min(d),max(d)))
print('MAST 2227 science frames NOT in paper:', [ (m['obs_id'],m['target_name'],m['filters'],round(m['t_min'],3)) for m in o if m['obs_id'] not in used])
