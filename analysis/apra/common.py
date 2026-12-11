import sys, numpy as np, pandas as pd
from paths import OUT
from data import load; from est import fit
d=load(); C4=['Sydney','Melbourne','Brisbane','Adelaide']
def run(cities, label):
    rows=[]
    for ins,z,tw in [('National timing','nat',False),('Exposure','zexp',True)]:
        for h in [0,4,8,12]:
            x=d[d.city.isin(cities)].copy(); g=x.groupby('city')
            for v in ['lp','ln','lr','li']: x['Y_'+v]=g[v].shift(-h)-g[v].shift(1)
            x['X']=x['Y_li']; x['gap1']=x.Y_lp-x.Y_ln; x['gap2']=x.Y_ln-x.Y_lr
            ctrl=[f'{v}_l{j}' for v in ['di','dp','dn','dr'] for j in range(1,5)]+['tight_l1']+([] if tw else ['dc_l1'])
            x=x.dropna(subset=['Y_lp','Y_ln','Y_lr','X',z]+ctrl)
            for y,nm in [('Y_lp','Prices'),('Y_ln','New-lease'),('Y_lr','CPI rents'),('gap1','Prices - new-lease'),('gap2','New-lease - CPI')]:
                r=fit(x,y,'X',z,ctrl,tw); rows.append(dict(sample=label,instrument=ins,h=h,outcome=nm,iv=r['iv'],se=r['iv_se'],ols=r['ols'],F=r['F'],ar_p=r['ar_p'],n=r['n']))
    return pd.DataFrame(rows)
R=pd.concat([run(C4,'4 cities'),run(C4[1:],'no Sydney')])
R.to_csv(OUT/'common_results.csv',index=False)
pd.set_option('display.width',200)
print(R.round(3).to_string(index=False))
