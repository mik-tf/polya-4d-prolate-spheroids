# NON-RIGOROUS float probe (not a certificate): best-of-nslab 4D needle ratio A(x) + rho_n B(x).
# Used only to show the thin needle cannot reach the lam needed on (0.02, 0.20]. See pass7_4d_master.md.
import numpy as np
from scipy.optimize import brentq
xmax=25000; tmax=np.sqrt(xmax)
def G(t,nu): return 0 if nu>=t else (np.sqrt(t*t-nu*nu)-nu*np.arccos(nu/t))/np.pi
sig=[];mul=[]
l=0
while l+0.5<tmax:
    nu=l+0.5;k=1
    while True:
        if G(tmax,nu)+0.25<k: break
        f=lambda t:G(t,nu)+0.25-k
        t=brentq(f,nu,tmax+1e-9) if f(tmax)>=0 else None
        sig.append(t*t);mul.append(2*l+1);k+=1
    l+=1
sig=np.array(sig);mul=np.array(mul,float)
print(len(sig))
xs=np.exp(np.linspace(np.log(20),np.log(xmax),400))
res={}
for n in [24,32,48,64,96,128,192]:
    s=np.sin(np.pi/2*np.arange(n+1)/n);q=1-s[:-1]**2;ds=2*(s[1:]-s[:-1])
    A=[];B=[]
    for x in xs:
        a1=0;a2=0
        for j in range(n):
            thr=sig/q[j];m=thr<x
            a1+=ds[j]*np.sum(mul[m]*np.sqrt(x-thr[m]));a2+=2*np.sum(mul[m])
        A.append(a1/np.pi/(x*x/64));B.append(a2/(x*x/64))
    res[n]=(np.array(A),np.array(B))
for rn in [0.005,0.01,0.02,0.025,0.03,0.04,0.05]:
    R=np.min([res[n][0]+rn*res[n][1] for n in res],axis=0)
    bad=np.where(R>=1)[0]
    xc=xs[bad[0]-1] if len(bad) else xs[-1]
    print(rn,'x_cov~',round(xc),'lam~',round(xc/np.sqrt(rn)), 'minR at end', R[-1])
for n in res: print(n,res[n][0][-1],res[n][1][-1])
