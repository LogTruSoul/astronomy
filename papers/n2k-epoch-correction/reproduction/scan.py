"""Independent, local reconstruction using the journal rows, not their reported residuals."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
import raw as rp
out=Path(__file__).resolve().parent
import numpy as np
from scipy.optimize import least_squares
from itertools import product
from collections import defaultdict
import csv,math
D=out/'results'
orbits=defaultdict(list);obs=defaultdict(list)
for x in rp.table(4,40):
    name=x[:11].strip();h=name[:-2]
    vals=[float(x[i:j])for i,j in [(12,25),(55,62),(40,47),(73,80),(89,100)]]
    orbits[h].append((name,*vals,float(x[144:151].strip() or 0)))
for x in rp.table(2,15):
    name=next((u for u in orbits if u.replace(' ','')==x[:10].replace(' ','').upper()),'')
    if name in orbits: obs[name].append([float(x[11:21]),float(x[22:40]),float(x[41:52]),float(x[53:59].strip() or 'nan')])
def anomaly(u,e):
    M=(u-np.floor(u))*2*np.pi
    E=M+.85*e*np.sign(np.sin(M))
    for _ in range(12): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def pair(t,P,e,T):
    E=anomaly((t-T)/P,e);c=np.cos(E);r=1-e*c
    return np.c_[(1-e**2)*c/r,-np.sqrt(1-e**2)*np.sin(E)/r]
def velocity(t,P,e,K,w,T,z=0):
    w=np.deg2rad(w)
    return z+pair(t,P,e,T)@np.array([K*np.cos(w),K*np.sin(w)])
def scan():
    delta=np.arange(-20000,20001);scores=[]
    for h in sorted(orbits):
        t,y,*_=np.array(obs[h]).T
        els=orbits[h]
        y=y-(t-np.mean(t))*next((x[-1]for x in els if x[-1]),0)/365.25
        y-=y.mean()
        n=16384;grid=np.arange(n,dtype=float)/n
        models=[(P,T,velocity(grid,1,e,K,w,0))for key,P,e,K,w,T,s in els]
        stats=[]
        for i in range(0,len(delta),256):
            u=delta[i:i+256,None]
            r=np.broadcast_to(y,(len(u),len(y))).copy()
            for P,T,tab in models:
                q=((t-u-T)/P%1)*n;j=q.astype(int)
                r-=tab[j%n]+(q-j)*(tab[(j+1)%n]-tab[j%n])
            stats.extend(np.std(r,axis=1)/np.std(y))
        for x in (0,10000):
            direct=y-sum(velocity(t,P,e,K,w,T+x)for _,P,e,K,w,T,s in els)
            assert np.isclose(np.std(direct)/np.std(y),stats[x+20000],rtol=.0002)
        scores.append(np.log(stats))
    m=np.array(scores);res=np.c_[delta,np.median(m,axis=0),np.median(m[::2],axis=0),np.median(m[1::2],axis=0)]
    prev=np.loadtxt(D/'scan_new.csv.gz',skiprows=1,delimiter=',')
    print('Scan minima',delta[res[:,1:].argmin(axis=0)],np.exp(res[[20000,30000],1]),'max difference in log scores',np.max(abs(prev-res)))
    assert np.allclose(prev,res,atol=1e-7)
