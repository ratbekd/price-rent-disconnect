import sys, numpy as np, pandas as pd
from paths import OUT
from data import load; from est import fit
d=load()
def prep(d,yv,own,z,h,tw,cities):
    x=d[d.city.isin(cities)].copy(); g=x.groupby('city')
    x['Y']=g[yv].shift(-h)-g[yv].shift(1); x['X']=g['li'].shift(-h)-g['li'].shift(1)
    ctrl=[f'di_l{j}' for j in range(1,5)]+[f'{own}_l{j}' for j in range(1,5)]+['tight_l1']+([] if tw else ['dc_l1'])
    x=x.replace([np.inf,-np.inf],np.nan).dropna(subset=['Y','X',z]+ctrl)
    return x,ctrl
C5=['Sydney','Melbourne','Brisbane','Adelaide','Perth']; C4=C5[:4]
cfg=[('Prices','lp','dp',C5),('CPI rents','lr','dr',C5),('Prices (4 cities)','lp','dp',C4),('CPI rents (4 cities)','lr','dr',C4),('New-lease rents','ln','dn',C4)]
rows=[]
for ins,z,tw in [('National timing','nat',False),('Exposure','zexp',True)]:
    for name,yv,own,cs in cfg:
        for h in range(13):
            x,ctrl=prep(d,yv,own,z,h,tw,cs)
            r=fit(x,'Y','X',z,ctrl,tw); r.update(h=h,outcome=name,instrument=ins); rows.append(r)
R=pd.DataFrame(rows); R.to_csv(OUT/'lpiv_results.csv',index=False)
pd.set_option('display.width',200)
print(R[R.h.isin([0,4,8,12])][['instrument','outcome','h','iv','iv_se','ols','F','ar_p','n']].round(3).to_string(index=False))
