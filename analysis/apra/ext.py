"""APRA-instrumented projections for the three instrument sets in Online Appendix S5,
plus the exploratory exposure pairings cited in S5's instrument description.
Writes results/instrument_search/ext_lpiv.csv; also prints the first stage for investor commitments."""
import numpy as np, pandas as pd
from paths import OUT_SEARCH as OUT
from data import load, CFG as cfg; from est2 import fit2
d=load()
# The three instrument sets the paper reports (Online Appendix S5):
#   three APRA measures as separate national indicators (Table S5.1),
#   national timing: either 2015-18 measure in force (Table S5.2, Panel A),
#   exposure: 2014 investor share x interest-only cap (Table S5.2, Panel B).
specs=[('Three APRA measures',['lim','ioc','buf'],False),
       ('National timing',['nat'],False),
       ('Exposure x interest-only cap',['zexp'],True),
# Exploratory exposure pairings, not tabulated; S5 cites their first-stage F and
# price responses when it explains why exposure is paired with the cap:
       ('Exposure x all three measures, summed',['x_stance'],True),
       ('Exposure x three measures, separate',['x_lim','x_ioc','x_buf'],True),
       ('Exposure x 2015-18 measures, summed',['x_stance_inv'],True)]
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
