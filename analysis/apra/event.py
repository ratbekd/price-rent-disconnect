import sys, numpy as np, pandas as pd
from paths import OUT
from data import load; from est import demean, dk
d=load()
bins=[('pre -8..-5',-8,-5),('pre -4..-2',-4,-2),('post 0..3',0,3),('post 4..7',4,7),('post 8..11',8,11)]
rows=[]
for ev in ['2014Q4','2017Q1']:
    e=pd.Period(ev)
    for y,nm,cities in [('li','Investor commitments',None),('lp','Dwelling prices',None),('ln','New-lease rents',['Sydney','Melbourne','Brisbane','Adelaide']),('lr','CPI rents',None),('lp','Dwelling prices (4 cities)',['Sydney','Melbourne','Brisbane','Adelaide']),('lr','CPI rents (4 cities)',['Sydney','Melbourne','Brisbane','Adelaide'])]:
        x=d if cities is None else d[d.city.isin(cities)]
        x=x.copy(); x['k']=(x.q-e).apply(lambda o:o.n)
        x=x[(x.k>=-8)&(x.k<=11)].dropna(subset=[y])
        s=x.groupby('city').s14.first(); x['sc']=(x.s14-s.mean())*10  # per 10 pp
        cols=[]
        for b,lo,hi in bins:
            x[b]=x.sc*((x.k>=lo)&(x.k<=hi)); cols.append(b)
        W=demean(x,[y]+cols,True)
        X=W[cols].values; Y=W[y].values
        A=np.linalg.inv(X.T@X); bb=A@X.T@Y; res=Y-X@bb
        V=A@dk(X*res[:,None],x['q'],4)@A
        for i,(b,_,_) in enumerate(bins):
            rows.append(dict(event=ev,outcome=nm,bin=b,coef=bb[i],se=np.sqrt(V[i,i])))
R=pd.DataFrame(rows); R.to_csv(OUT/'event_results.csv',index=False)
R['t']=R.coef/R.se
print(R.pivot_table(index=['event','outcome'],columns='bin',values='coef',sort=False).round(3).to_string())
print(R.pivot_table(index=['event','outcome'],columns='bin',values='t',sort=False).round(1).to_string())
