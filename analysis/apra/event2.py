import numpy as np, pandas as pd
from paths import OUT_SEARCH as OUT
from data import load; from est import dk
d=load()
bins=[('pre -8..-5',-8,-5),('pre -4..-2',-4,-2),('post 0..3',0,3),('post 4..7',4,7),('post 8..11',8,11)]
events=[('2014Q4',1),('2017Q1',1),('2018Q2',-1),('2021Q4',1)]
C4=['Sydney','Melbourne','Brisbane','Adelaide']
def within(df,cols,g1,g2):
    Z=df[cols].astype(float).copy()
    for _ in range(500):
        Z0=Z; Z=Z-Z.groupby(df[g1]).transform('mean'); Z=Z-Z.groupby(df[g2]).transform('mean')
        if np.max(np.abs((Z-Z0).values))<1e-12: break
    return Z
def stack(y,cities,evs):
    parts=[]
    for ev,sg in evs:
        x=d[d.city.isin(cities)].copy() if cities else d.copy()
        x['k']=(x.q-pd.Period(ev)).apply(lambda o:o.n); x=x[(x.k>=-8)&(x.k<=11)].dropna(subset=[y])
        x['ev']=ev; x['sg']=sg; parts.append(x)
    x=pd.concat(parts); s=x.groupby('city').s14.first(); x['sc']=(x.s14-s.mean())*10*x.sg
    cols=[]
    for b,lo,hi in bins: x[b]=x.sc*((x.k>=lo)&(x.k<=hi)); cols.append(b)
    x['ce']=x.city+x.ev; x['qe']=x.q.astype(str)+x.ev
    W=within(x,[y]+cols,'ce','qe'); X=W[cols].values; Y=W[y].values
    A=np.linalg.inv(X.T@X); bb=A@X.T@Y; r=Y-X@bb; V=A@dk(X*r[:,None],x['q'],4)@A
    pre=np.array([0,1]); w=bb[pre]@np.linalg.solve(V[np.ix_(pre,pre)],bb[pre])
    from scipy import stats
    return bb,np.sqrt(np.diag(V)),1-stats.chi2.cdf(w,2)
rows=[]
for lab,evs in [('all 4 events, signed',events),('2014Q4 only',events[:1]),('2017Q1 only',events[1:2]),('2018Q2 loosening only',events[2:3]),('2021Q4 only',events[3:])]:
    for y,nm,cs in [('li','Investor commitments',None),('lp','Prices',None),('ln','New-lease rents',C4),('lr','CPI rents',None)]:
        b,se,p=stack(y,cs,evs)
        r=dict(events=lab,outcome=nm,pre_p=p)
        for i,(bn,_,_) in enumerate(bins): r[bn]=f'{b[i]:.3f} ({se[i]:.3f})'
        rows.append(r)
R=pd.DataFrame(rows); R.to_csv(OUT/'event_signed.csv',index=False)
pd.set_option('display.width',250); print(R.round(3).to_string(index=False))
