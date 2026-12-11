"""The three-measure instrument set on the four-city common-control rows (Online Appendix S5):
prices, new-lease and CPI rents and their gaps, all four cities and without Sydney.
Writes results/instrument_search/common3.csv."""
import numpy as np, pandas as pd
from paths import OUT_SEARCH as OUT
from data import load, CFG as cfg, C4, C5
d=load()
from est2 import fit2
rows=[]
for lab,cs in [('4 cities',C4),('no Sydney',C4[1:])]:
  for h in [0,4,8,12]:
    x=d[d.city.isin(cs)].copy(); g=x.groupby('city')
    for v in ['lp','ln','lr','li']: x['Y_'+v]=g[v].shift(-h)-g[v].shift(1)
    x['X']=x['Y_li']; x['gap1']=x.Y_lp-x.Y_ln; x['gap2']=x.Y_ln-x.Y_lr
    ctrl=[f'{v}_l{j}' for v in ['di','dp','dn','dr'] for j in range(1,5)]+['tight_l1','dc_l1']
    zs=['lim','ioc','buf']
    x=x.dropna(subset=['Y_lp','Y_ln','Y_lr','X']+zs+ctrl)
    for y,nm in [('Y_lp','Prices'),('Y_ln','New-lease'),('Y_lr','CPI rents'),('gap1','Prices - new-lease'),('gap2','New-lease - CPI')]:
        r=fit2(x,y,'X',zs,ctrl,False); r.update(sample=lab,h=h,outcome=nm); rows.append(r)
R=pd.DataFrame(rows); R.to_csv(OUT/'common3.csv',index=False)
pd.set_option('display.width',200); print(R[['sample','h','outcome','iv','iv_se','ols','F','ar_p','J_p','n']].round(3).to_string(index=False))
