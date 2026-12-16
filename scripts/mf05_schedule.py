"""Madore & Freedman 2005 Appendix A: T(L)=TINT, T(n)=T(n+1)**XX, rescale to [0,TINT]."""
import numpy as np
def mf05(N, xx, tint=100.0):
    t=np.empty(N); t[-1]=tint
    for n in range(N-2,-1,-1): t[n]=t[n+1]**xx
    return (t-t[0])*t[-1]/(t[-1]-t[0])
TABLES_CSV='mf05_tables_1_2.csv'
def read_tables_csv(path=None):
    """MF05 Tables 1-2 as transcribed into data/mf05_tables_1_2.csv: {N: (printed xx, times)}."""
    import csv
    from pathlib import Path
    path=path or Path(__file__).resolve().parents[1]/'data'/TABLES_CSV
    return {int(r['N']):(float(r['xx_printed']),[float(x) for x in r['times'].split()]) for r in csv.DictReader(open(path))}
if __name__=='__main__':
    # known-answer test: every row of their Tables 1-2, at the printed exponent
    tab=read_tables_csv()
    print('rows read:',sorted(tab))
    for N,(xx,ref) in sorted(tab.items()):
        assert len(ref)==N,(N,len(ref))
        r=np.max(abs(mf05(N,xx)-np.array(ref)))
        line=f'N={N:2d} printed xx={xx:.3f}  max|code-table| = {r:.3f}'
        if r>0.01:  # row not reproduced: which exponent does reproduce it?
            xs=np.arange(0.85,0.995,0.0005); rr=[np.max(abs(mf05(N,x)-np.array(ref))) for x in xs]; j=int(np.argmin(rr))
            line+=f'   printed xx does not reproduce this row; xx={xs[j]:.4f} gives {rr[j]:.3f}'
        print(line)
