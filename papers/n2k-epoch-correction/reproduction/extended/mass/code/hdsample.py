"""Tempered SMC on local orbital priors. No prior fits passed to the sampler."""
import sys,json,os,time,ctypes as ct
from pathlib import Path
import numpy as np
from numpy.ctypeslib import ndpointer
from scipy.special import ndtri,ndtr,logsumexp
from scipy.optimize import brentq
from scipy.linalg import block_diag
pi2=2*np.pi
def physical(x):
    v=x.copy()
    v[:,0]=1400+900*x[:,0]
    v[:,1]=.88*x[:,1]
    v[:,2]=2452450.+1800*x[:,2]
    v[:,3]=1.6+4.5*x[:,3]
    v[:,4]=7.*(60/7.)**x[:,4]
    v[:,5]=2*x[:,5]-1.
    v[:,6]=pi2*x[:,6]
    b,c=ndtr((np.array([.64,1.56])-1.08)/.15)
    v[:,7]=1.08+.15*ndtri(b+(c-b)*x[:,7])
    if x.shape[1]>8:
        v[:,8]=3600.*(73000./3600.)**x[:,8]
        v[:,9]=.8*x[:,9]
        v[:,10]=pi2*x[:,10]
        v[:,11]=pi2*x[:,11]
        v[:,12]=.1*400.**x[:,12]
        v[:,13]=2*x[:,13]-1.
        v[:,14]=pi2*x[:,14]
    return v
class Kernel:
    def __init__(self,key,lib='code/hdraw.so',data='data'):
        self.key=key
        f=ct.CDLL(str(Path(lib).resolve())).draw
        v=ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        f.argtypes=[ct.c_int]*4+[v]*6+[ct.c_int];f.restype=None
        self.f=f
        with np.load(Path(data)/(key+'.npz'))as d:
            self.t,self.S,self.C=[np.ascontiguousarray(d[q])for q in ['t','S','C']]
            self.y,self.r=d['anchor'],d['rv']
            self.P,self.X=d['P'],d['X']
        self.n=len(self.t);self.ns=len(self.S)
    def raw(self,v,fil=0):
        z=np.zeros((len(v),4))
        a=np.zeros((len(v),self.n))
        self.f(len(v),self.n,self.ns,v.shape[1],self.t,self.S,self.C,np.ascontiguousarray(v),a,z,fil)
        return a,z
    def cost(self,v):
        a,z=self.raw(v)
        h=a[:,:self.ns]@self.P.T-self.y
        r=a[:,self.ns:]@self.X.T-self.r
        return np.einsum('ij,ij->i',h,h),np.einsum('ij,ij->i',r,r),z
    def evaluate(self,x):
        c,d,z=self.cost(physical(x))
        w=-.5*(c+d)
        w[(z[:,0]>=80.)|(z[:,1]<2.)|~np.isfinite(w)]=-np.inf
        return w
def prior(rng,fun,n,dim):
    a=[];k=0;num=0
    while k<n:
        x=rng.random((2048,dim))
        _,z=fun.raw(physical(x),1)
        ok=(z[:,0]<80.)&(z[:,1]>=2.)
        a.append(x[ok]);k+=ok.sum();num+=len(x)
    return np.vstack(a)[:n],k/num
def jitter(rng,xx,lp,beta,model,rep):
    # two conditional sub-ensemble steps. Partner values fixed in each half.
    n,d=xx.shape
    wrap=[6]if d==8 else [6,10,11,14]
    counts=np.zeros((6,2),int)
    for s in range(rep):
        a,b=np.split(rng.permutation(n),2)
        for target,partners in [(a,b),(b,a)]:
            u=xx[target]
            N=len(u)
            step=rng.random()
            if step<.46:
                idx=np.arange(d);mode=0
            elif step<.68:
                idx=np.arange(8);mode=1
            elif step<.87 and d==15:
                idx=np.arange(8,15);mode=2
            elif step<.95:
                idx=np.array([rng.integers(d)]);mode=3
            else:
                idx=[];mode=4 if d==8 or rng.random()<.45 else 5
            y=u.copy()
            if mode==4:
                y[:,5]=1.-u[:,5]
            elif mode==5:
                y[:,8:]=rng.random((N,7))
            else:
                j=rng.integers(N,size=N)
                k=(j+rng.integers(1,N,size=N))%N
                delta=xx[partners[j]][:,idx]-xx[partners[k]][:,idx]
                for l,m in enumerate(idx):
                    if m in wrap:delta[:,l]-=np.round(delta[:,l])
                G=rng.choice([.38,1.,1.,1.,1.45],N)[:,None]*2.38/np.sqrt(2.*len(idx))
                if rng.random()<.14:G[:]=1.
                y[:,idx]+=G*delta+rng.standard_normal(delta.shape)*2.e-5
            y[:,wrap]%=1.
            v=np.all((y>0.)&(y<1.),axis=1)
            z=np.full(N,-np.inf)
            if v.any():z[v]=model.evaluate(y[v])
            ac=np.log(rng.random(N))<beta*(z-lp[target])
            xx[target[ac]]=y[ac]
            lp[target[ac]]=z[ac]
            counts[mode]+=[ac.sum(),N]
    return counts
def guard():
    if Path('STOP').exists(): raise SystemExit(2)
def run(model,d,n,seed,rep,save=True):
    assert n%2==0
    rng=np.random.default_rng(seed)
    st=time.time()
    x,survive=prior(rng,model,n,d)
    ll=model.evaluate(x)
    assert np.isfinite(ll).all()
    beta=0.;Z=0.;hist=[]
    while beta<1.:
        guard()
        def ess(t):
            p=(t-beta)*ll
            return np.exp(2*logsumexp(p)-logsumexp(2*p))/n-.69
        new=1. if ess(1.)>=0 else brentq(ess,beta,1.,xtol=1.e-13)
        w=(new-beta)*ll
        Z+=logsumexp(w)-np.log(n)
        c=np.cumsum(np.exp(w-logsumexp(w)))
        c[-1]=1.
        j=np.searchsorted(c,(np.arange(n)+rng.random())/n)
        x=x[j];ll=ll[j]
        beta=new
        counts=jitter(rng,x,ll,beta,model,rep)
        hist.append([beta,Z,ll.max(),np.median(ll),np.mean(x[:,5]<.5),time.time()-st,*counts.ravel()])
        if len(hist)%5==0 or beta==1.:
            print(time.ctime(),model.key,d,seed,len(hist),f'{beta:.6f}',round(Z,3),round(time.time()-st,2),flush=True)
        if len(hist)>250:raise ValueError('stalled')
    u=physical(x)
    al,rv,m=model.cost(u)
    print('final',np.percentile(m[:,0],[2.5,16,50,84,97.5]),(u[:,5]<0).mean(),np.sum(np.array(hist)[:,6::2],axis=0)/np.maximum(1,np.sum(np.array(hist)[:,7::2],axis=0)),flush=True)
    if save:
        fn=Path('results/hdmc')/f'{model.key}_{d}_{seed}.npz'
        fn.parent.mkdir(exist_ok=True,parents=True)
        assert not fn.exists()
        with fn.with_suffix('.tmp').open('wb')as g:
            np.savez_compressed(g,orbit=u,ast=al,rv=rv,metrics=m,trace=np.asarray(hist),norm=survive)
        fn.with_suffix('.tmp').rename(fn)
def test():
    model=Kernel('base')
    # Reference single solution for a true-mass consistency test only.
    v=np.array([[1822.079213120627,.5690920642484157,2453372.8212201465,3.986503901077573,25.674716545731613,np.cos(2.8866993851701253),5.146684025804177,1.12228]])
    a,r,m=model.cost(v)
    print('reference',a,r,m)
    assert abs(a[0]+r[0]-61.08496676179528)<1.e-5 and abs(m[0,0]-5.450811260361581)<1e-7
    rg=np.random.default_rng(743687)
    x,_=prior(rg,model,512,15);v=physical(x)
    obs,mm=model.raw(v)
    def solve(P,e,T,w,K,ci,o,amp):
        tt=model.t[None,:]
        M=(tt-T)*pi2/P;E=M.copy()
        for _ in range(18):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
        assert np.max(abs(E-e*np.sin(E)-M))<1.e-10
        X=np.cos(E)-e;Y=np.sin(E)*np.sqrt(1-e**2)
        U=X*np.cos(w)-Y*np.sin(w);V=X*np.sin(w)+Y*np.cos(w)
        al=(np.sin(o)*U+ci*np.cos(o)*V)[:,:model.ns]*model.S+(np.cos(o)*U-ci*np.sin(o)*V)[:,:model.ns]*model.C
        f=np.arctan2(Y,X)
        vel=K*(np.cos(f+w)+e*np.cos(w))
        return np.column_stack([amp*al,vel[:,model.ns:]])
    p,e,T,w,K,c,o,ms,q,g,phi,l,m2,c2,l2=v.T[:,:,None]
    mm0,h,k2,A=mm.T[:,:,None]
    u=solve(p,e,T,w,K,c,o,A)
    b=k2*(q*86400/pi2)*np.sqrt((1-g**2)/(1-c2**2))/149597870700.*20.55
    z=solve(q,g,2457936.875-q*phi/pi2,l,k2,c2,l2,b)
    print('random maximum',np.max(abs(obs-u-z)),flush=True)
    assert np.max(abs(obs-u-z))<1.e-6
    run(model,15,320,31415,5,False)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:
        start,stop,n,rep=map(int,sys.argv[1:5])
        for k in range(start,stop):
            for l,key in enumerate(sys.argv[5:]):
                for d in [8,15]:
                    guard()
                    run(Kernel(key),d,n,1135020+1000*k+100*l+d,rep)
