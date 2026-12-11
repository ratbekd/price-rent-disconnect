import numpy as np, pandas as pd
from paths import OUT_SEARCH as OUT
from data import load, CFG as cfg; from est2 import fit2
d=load()
specs=[('A national 2015-18 dummy (current)',['nat'],False),
       ('B national stance, all episodes',['stance'],False),
       ('C national, 3 separate episodes',['lim','ioc','buf'],False),
       ('D exposure x 2017 IO cap (current)',['zexp'],True),
       ('E exposure x stance, all episodes',['x_stance'],True),
       ('F exposure x 3 separate episodes',['x_lim','x_ioc','x_buf'],True),
       ('G exposure x investor-only stance',['x_stance_inv'],True)]
rows=[]
for lab,zs,tw in specs:
    for name,yv,own,cs in cfg:
        for h in [0,4,8,12]:
            x=d[d.city.isin(cs)].copy(); g=x.groupby('city')
            x['Y']=g[yv].shift(-h)-g[yv].shift(1); x['X']=g['li'].shift(-h)-g['li'].shift(1)
            ctrl=[f'di_l{j}' for j in range(1,5)]+([f'{own}_l{j}' for j in range(1,5)] if own!='di' else [])+['tight_l1']+([] if tw else ['dc_l1'])
            x=x.replace([np.inf,-np.inf],np.nan).dropna(subset=['Y','X']+zs+ctrl)
            if yv=='li':
                r=fit2(x,'X','X',zs,ctrl,tw); r['iv']=np.nan; r['iv_se']=np.nan; r['ols']=np.nan
            else: r=fit2(x,'Y','X',zs,ctrl,tw)
            r.update(spec=lab,outcome=name,h=h); rows.append(r)
R=pd.DataFrame(rows); R.to_csv(OUT/'ext_lpiv.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_rows',500)
print(R[['spec','outcome','h','fs','F','iv','iv_se','ols','ar_p','J_p','n']].round(3).to_string(index=False))
