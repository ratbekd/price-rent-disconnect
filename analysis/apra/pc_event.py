"""Sydney postcode event study (reduced form): rents of new bonds by 2016 flat share around APRA episodes.
Reads output/sydney_bond/bonds_clean.rds, which 01c_sydney_bond_index.R writes (needs the NSW bond
records in raw_rev/nsw/bonds/). Needs pyreadr."""
import pandas as pd, numpy as np, pyreadr
from scipy import stats
from paths import ROOT, OUT_SEARCH as OUT
b=list(pyreadr.read_r(str(ROOT/'output'/'sydney_bond'/'bonds_clean.rds')).values())[0]; b=b[b.keep & b.type.isin(['F','H','T'])].copy()
b['cell']=b.postcode.astype(str)+b.type+b.nbeds.clip(upper=5).astype(str)
b['res']=b.lr-b.groupby('cell').lr.transform('mean')
p=b.groupby(['postcode','qn']).agg(y=('res','mean'),n=('res','size')).reset_index()
e16=b[b.qn<8068].groupby('postcode').agg(flat=('type',lambda s:(s=='F').mean()),n16=('type','size'))
p=p.merge(e16,on='postcode'); p=p[(p.n16>=200)]          # postcodes with >=200 bonds in 2016
bal=p.groupby('postcode').qn.count(); p=p[p.postcode.isin(bal[bal>=38].index)]
p['reg']=(p.postcode//10).astype(str)                     # ~3-digit postcode region
p['ex']=(p.flat-p.flat.mean())*10                         # per 10 pp of 2016 flat share
print('postcodes',p.postcode.nunique(),'regions',p.reg.nunique(),'flat share sd',round(p.groupby('postcode').flat.first().std(),3))
def lab(qn): return f"{qn//4}Q{qn%4+1}"
def within(df,cols,gs):
    Z=df[cols].astype(float).copy(); w=df['n'].values
    for _ in range(300):
        Z0=Z.copy()
        for g in gs:
            Zw=Z.mul(w,axis=0); Z=Z-(Zw.groupby(df[g]).transform('sum').div(df['n'].groupby(df[g]).transform('sum'),axis=0))
        if np.max(np.abs((Z-Z0).values))<1e-10: break
    return Z
def es(ev,lo,hi,fe):
    e=int(ev[:4])*4+int(ev[-1])-1
    x=p[(p.qn>=e+lo)&(p.qn<=e+hi)].copy(); x['k']=x.qn-e
    ks=[k for k in range(lo,hi+1) if k!=-1]; cols=[]
    for k in ks: x[f'k{k}']=x.ex*(x.k==k); cols.append(f'k{k}')
    W=within(x,['y']+cols,fe)
    X=W[cols].values; Y=W['y'].values; w=x.n.values
    A=np.linalg.inv((X*w[:,None]).T@X); bb=A@(X*w[:,None]).T@Y; r=(Y-X@bb)*w
    S=pd.DataFrame(X*r[:,None]).groupby(x.postcode.values).sum().values; V=A@(S.T@S)@A
    pre=[i for i,k in enumerate(ks) if k<-1]
    pp=1-stats.chi2.cdf(bb[pre]@np.linalg.solve(V[np.ix_(pre,pre)],bb[pre]),len(pre)) if pre else np.nan
    return pd.DataFrame(dict(event=ev,k=ks,coef=bb,se=np.sqrt(np.diag(V)))),pp
out=[]
for ev,lo,hi,nm in [('2017Q1',-4,8,'IO cap (tightening)'),('2018Q2',-8,7,'limits removed (loosening)'),('2021Q4',-6,11,'buffer rise (tightening)')]:
    for fe,fl in [(['postcode','qn'],'postcode + quarter FE'),(['postcode','rq'],'postcode + region-by-quarter FE')]:
        p['rq']=p.reg+'_'+p.qn.astype(str)
        r,pp=es(ev,lo,hi,fe); r['spec']=fl; r['name']=nm; r['pre_p']=pp; out.append(r)
        r['t']=r.coef/r.se
        print(f'\n{ev} {nm} | {fl} | joint pre-trend p={pp:.3f}')
        print(' '.join(f"{k:+d}:{c*100:+.2f}({s*100:.2f})" for k,c,s in zip(r.k,r.coef,r.se)))
pd.concat(out).to_csv(OUT/'postcode_event.csv',index=False)
