"""Do changes in the APRA measures predict lending and price growth over the previous year?
(Online Appendix S5, third check.) Prints the results."""
import numpy as np, pandas as pd
from paths import OUT_SEARCH as OUT
from data import load, CFG as cfg, C4, C5
d=load()
from scipy import stats
from est import demean
from est2 import resid, wald
g=d.groupby('city')
for v in ['lim','ioc','buf','nat']: d['p_'+v]=d[v]-g[v].shift(1)   # +1 onset, -1 removal
for j in range(5,9):
    for v in ['di','dp','dr','dn']: d[f'{v}_l{j}']=g[v].shift(j)
d['tight_l5']=g.tightness.shift(5); d['dc_l5']=g.dc.shift(5)
print('Pre-period change l(t-1)-l(t-5) on policy switches at t (onset +1, removal -1); joint p')
for zs in [['p_nat'],['p_lim','p_ioc','p_buf']]:
  for name,yv,own,cs in cfg:
    x=d[d.city.isin(cs)].copy(); g2=x.groupby('city')
    x['Y']=g2[yv].shift(1)-g2[yv].shift(5)
    ctrl=[f'di_l{j}' for j in range(5,9)]+([f'{own}_l{j}' for j in range(5,9)] if own!='di' else [])+['tight_l5','dc_l5']
    x=x.replace([np.inf,-np.inf],np.nan).dropna(subset=['Y']+zs+ctrl)
    W=demean(x,['Y']+zs+ctrl,False); C=W[ctrl].values
    b,V,w=wald(resid(W['Y'].values,C),resid(W[zs].values,C),x['q'])
    print(zs,name,'coef',np.round(b,3),'se',np.round(np.sqrt(np.diag(V)),3),'p',round(1-stats.chi2.cdf(w,len(zs)),3))
# raw national path of investor commitments around switches
n=d[d.city.isin(C5)].groupby('q')[['di','dp']].mean()
for e in ['2014Q4','2015Q1','2017Q2','2018Q3','2019Q1','2021Q4']:
    q=pd.Period(e); print(e,'mean di t-4..t-1',round(n.loc[q-4:q-1,'di'].mean(),3),' t..t+3',round(n.loc[q:q+3,'di'].mean(),3),' dp pre',round(n.loc[q-4:q-1,'dp'].mean(),3),'post',round(n.loc[q:q+3,'dp'].mean(),3))
