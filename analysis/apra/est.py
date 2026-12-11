import numpy as np, pandas as pd
from scipy import stats
def demean(df, cols, tw):
    X=df[cols].astype(float).copy()
    if not tw:
        return X-X.groupby(df['city']).transform('mean')
    # two-way within by alternating projections (unbalanced ok)
    Z=X.copy()
    for _ in range(200):
        Z0=Z
        Z=Z-Z.groupby(df['city']).transform('mean')
        Z=Z-Z.groupby(df['q']).transform('mean')
        if np.max(np.abs((Z-Z0).values))<1e-12: break
    return Z
def dk(scores, t, L=4):
    T=pd.DataFrame(scores).groupby(t.values).sum().sort_index().values
    O=T.T@T
    for l in range(1,L+1):
        w=1-l/(L+1); G=T[l:].T@T[:-l]; O+=w*(G+G.T)
    return O
def fit(df, y, x, z, ctrl, tw, L=4):
    cols=[y]+([x] if x else [])+([z] if z else [])+ctrl
    W=demean(df, cols, tw)
    Y=W[y].values; C=W[ctrl].values
    out={}
    def ols(Yv, Xm):
        XtX=np.linalg.inv(Xm.T@Xm); b=XtX@Xm.T@Yv; e=Yv-Xm@b
        V=XtX@dk(Xm*e[:,None],df['q'],L)@XtX; return b,V
    if z:
        Xf=np.column_stack([W[z].values,C]); b,V=ols(W[x].values,Xf); out['F']=b[0]**2/V[0,0]; out['fs']=b[0]
        b,V=ols(Y,Xf); out['ar_p']=1-stats.chi2.cdf(b[0]**2/V[0,0],1); out['rf']=b[0]; out['rf_se']=np.sqrt(V[0,0])
        Xm=np.column_stack([W[x].values,C]); Zm=np.column_stack([W[z].values,C])
        Pi=np.linalg.lstsq(Zm,Xm,rcond=None)[0]; Xh=Zm@Pi
        A=np.linalg.inv(Xh.T@Xm); b=A@Xh.T@Y; e=Y-Xm@b
        V=A@dk(Xh*e[:,None],df['q'],L)@A.T; out['iv']=b[0]; out['iv_se']=np.sqrt(V[0,0])
    if x:
        b,V=ols(Y,np.column_stack([W[x].values,C])); out['ols']=b[0]
    out['n']=len(df); return out
