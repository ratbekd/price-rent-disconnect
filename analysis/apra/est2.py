import numpy as np, pandas as pd
from scipy import stats
from est import demean, dk
def resid(A,C):
    if C.shape[1]==0: return A
    return A-C@np.linalg.lstsq(C,A,rcond=None)[0]
def wald(Yv,Zm,t,L=4):
    b=np.linalg.lstsq(Zm,Yv,rcond=None)[0]; e=Yv-Zm@b
    A=np.linalg.inv(Zm.T@Zm); V=A@dk(Zm*e[:,None],t,L)@A
    return b, V, float(b@np.linalg.solve(V,b))
def fit2(df,y,x,zs,ctrl,tw,L=4):
    W=demean(df,list(dict.fromkeys([y,x]+zs+ctrl)),tw); C=W[ctrl].values
    Y=resid(W[y].values,C); X=resid(W[x].values,C); Z=resid(W[zs].values,C); t=df['q']
    k=len(zs); out=dict(n=len(df),k=k)
    fb,fV,fw=wald(X,Z,t,L); out['F']=fw/k; out['fs']=fb[0]
    rb,rV,rw=wald(Y,Z,t,L); out['ar_p']=1-stats.chi2.cdf(rw,k)
    Xh=Z@np.linalg.lstsq(Z,X,rcond=None)[0]
    b=(Xh@Y)/(Xh@X); e=Y-X*b
    # residual df correction ignored; DK on Xh*e
    v=dk((Xh*e)[:,None],t,L)[0,0]/(Xh@X)**2
    out['iv']=b; out['iv_se']=np.sqrt(v)
    out['ols']=(X@Y)/(X@X)
    if k>1 and y!=x:
        g=Z.T@e; S=dk(Z*e[:,None],t,L); J=float(g@np.linalg.solve(S,g)); out['J_p']=1-stats.chi2.cdf(J,k-1)
    return out
