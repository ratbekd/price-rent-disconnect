"""Panel for the APRA instrument scripts: R pipeline panel, ABS lending by purpose, new-lease index.
Reads output/panel_combined.csv (01_build_panel.R), raw/ABS_LEND_HOUSING*.csv and
clean_rev/new_lease_rents.csv."""
import glob, numpy as np, pandas as pd
from paths import ROOT
S2C={'New South Wales':'Sydney','Victoria':'Melbourne','Queensland':'Brisbane','South Australia':'Adelaide','Western Australia':'Perth'}
def load():
    p=pd.read_csv(f'{ROOT}/output/panel_combined.csv')
    p['q']=pd.PeriodIndex(p['quarter'].str.replace(' ',''),freq='Q')
    f=glob.glob(f'{ROOT}/raw/ABS_LEND_HOUSING*')[0]
    l=pd.read_csv(f,dtype=str)
    l=l[(l['Measure']=='Value')&(l['Loan Purpose']=='Total dwellings excluding refinancing')&(l['Housing Purpose'].isin(['Investor','Owner occupier']))&(l['Adjustment Type']=='Seasonally Adjusted')&(l['Region'].isin(S2C))]
    l['city']=l['Region'].map(S2C); l['q']=pd.PeriodIndex(l['TIME_PERIOD'].str.replace('-',''),freq='Q')
    l['v']=pd.to_numeric(l['OBS_VALUE'],errors='coerce')
    out={}
    for lt in ['Total lender type']:
        m=l[l['Lender Type']==lt].drop_duplicates(['city','q','Housing Purpose']).pivot_table(index=['city','q'],columns='Housing Purpose',values='v').reset_index()
        out[lt]=m
    m=out['Total lender type'].rename(columns={'Investor':'inv','Owner occupier':'oo'})
    d=p.merge(m,on=['city','q'],how='left')
    n=pd.read_csv(f'{ROOT}/clean_rev/new_lease_rents.csv'); n['q']=pd.PeriodIndex(n['quarter'],freq='Q')
    d=d.merge(n[['city','q','index_sa']].rename(columns={'index_sa':'nl'}),on=['city','q'],how='left')
    d=d.sort_values(['city','q']).reset_index(drop=True)
    g=d.groupby('city')
    d['lp']=np.log(d.prop_price); d['lr']=np.log(d.rents); d['li']=np.log(d.inv); d['ln']=np.log(d.nl)
    for a,b in [('dp','lp'),('dr','lr'),('di','li'),('dn','ln')]: d[a]=d[b]-g[b].shift(1)
    d['dc']=d.cash_rate-g.cash_rate.shift(1)
    g=d.groupby('city')
    d['tight_l1']=g.tightness.shift(1); d['dc_l1']=g.dc.shift(1)
    for v in ['di','dp','dr','dn']:
        for j in range(1,5): d[f'{v}_l{j}']=g[v].shift(j)
    s14=d[d.q.dt.year==2014].groupby('city').apply(lambda x:(x.inv/(x.inv+x.oo)).mean()).rename('s14')
    d=d.merge(s14,on='city')
    qi=d.q
    d['nat']=((qi>=pd.Period('2015Q1'))&(qi<=pd.Period('2018Q4'))).astype(int)
    d['io']=((qi>=pd.Period('2017Q2'))&(qi<=pd.Period('2018Q4'))).astype(int)
    d['bm']=((qi>=pd.Period('2015Q1'))&(qi<=pd.Period('2018Q2'))).astype(int)
    d['zexp']=d.s14*d.io
    # APRA episodes used by the instrument search (ext.py and the scripts that follow it)
    P=pd.Period
    d['lim']=((qi>=P('2015Q1'))&(qi<=P('2018Q2'))).astype(int)   # investor 10% growth limit
    d['ioc']=((qi>=P('2017Q2'))&(qi<=P('2018Q4'))).astype(int)   # interest-only 30% cap
    d['buf']=(qi>=P('2021Q4')).astype(int)                       # serviceability buffer 2.5->3 pp
    # Exploratory exposure pairings (Online Appendix S5): 2014 investor share x each measure
    d['stance']=d.lim+d.ioc+d.buf
    d['stance_inv']=d.lim+d.ioc
    for v in ['lim','ioc','buf','stance','stance_inv']: d['x_'+v]=d.s14*d[v]
    return d.sort_values(['city','q']).reset_index(drop=True)

C5=['Sydney','Melbourne','Brisbane','Adelaide','Perth']; C4=C5[:4]
# outcome, log level, own growth, cities (instrument search)
CFG=[('Investor commitments','li','di',C5),('Prices','lp','dp',C5),('New-lease rents','ln','dn',C4),('CPI rents','lr','dr',C5)]
