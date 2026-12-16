"""M81 visit log as stated in Freedman+1994 Tables 4 (V) and 5 (I). Transcribed from the printed tables; each date appears in >= 4 Cepheid columns.
The column is labelled "JD + 2,400,000" but holds MJD of exposure start (checked against MAST, compare_m81.py)."""
import csv, sys
from astropy.time import Time
major_V=[48620.600,48620.612,48621.536,48630.493,48641.213,48641.956,48643.224,48644.567,48646.365,48646.377,48649.188,
         48653.136,48653.148,48657.704,48662.852,48662.864,48984.166,48987.246,48992.272,49000.029,49012.208,49029.177]
major_I=[48630.549,48643.280,48649.244,48662.920,48987.302,49000.085]
v30_V=[48620.867,48620.879,48621.803,48630.759,48641.150,48642.025,48643.098,48644.633,48646.231,48646.243,48649.062,
       48653.002,48653.014,48658.106,48663.053,48663.065,48984.101,48987.380,48992.334,49000.162,49012.273,49029.241]
v30_I=[48630.815,48643.153,48649.113,48663.120,48987.441,49000.291]
rows=[]
for field,band,jds in [('major','F555W',major_V),('major','F785LP',major_I),('V30','F555W',v30_V),('V30','F785LP',v30_I)]:
    for j in jds:
        t=Time(j,format='mjd',scale='utc')   # printed value is MJD, so JD = value + 2400000.5
        rows.append(dict(field=field,filter=band,mjd_paper=j,jd=round(t.jd,4),utc=t.iso[:16],cycle=1 if j<48800 else 2))
rows.sort(key=lambda r:r['jd'])
w=csv.DictWriter(open(sys.argv[1],'w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for f in ['major','V30']:
    v=[r['jd'] for r in rows if r['field']==f and r['filter']=='F555W']
    # epochs: merge CR-split pairs closer than 0.05 d
    ep=[v[0]]
    for j in v[1:]:
        if j-ep[-1]>0.05: ep.append(j)
    c1=[e for e in ep if e<2448800]; c2=[e for e in ep if e>2448800]
    print(f, 'V frames',len(v),'V epochs',len(ep),'(cycle1',len(c1),'cycle2',len(c2),')')
    print('  cycle1 t-t0 (d):',[round(float(e-c1[0]),2) for e in c1])
    print('  cycle1 gaps (d):',[round(float(b-a),2) for a,b in zip(c1,c1[1:])])
    print('  cycle2 t-t0 (d):',[round(float(e-c2[0]),2) for e in c2], ' gap c1->c2:',round(float(c2[0]-c1[-1]),1))
    print('  first/last UTC:',Time(c1[0],format='jd').iso[:16],Time(c1[-1],format='jd').iso[:16],'|',Time(c2[0],format='jd').iso[:16],Time(c2[-1],format='jd').iso[:16])
