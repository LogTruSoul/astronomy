"""Independent, local reconstruction using the journal rows, not their reported residuals."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from verify import records,rp,out,d,save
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
def curves():
    allpath=np.loadtxt(d/'curves.csv',skiprows=1,delimiter=',')
    rows=[]
    for s in records('author_figures'):
        h=s['host'];n=int(s['page']);t,y=allpath[allpath[:,0]==n,1:].T
        p=np.linalg.qr(np.vander((t-t.mean())/t.std(),int(s['degree'])+1))[0]
        detr=lambda v:v-p@(p.T@v)
        u=detr(y);row=dict(page=n,host=h)
        for dt,tag in [(10000,'A'),(0,'B')]:
            test=detr(sum(velocity(t,P,e,K,w,T+dt)for _,P,e,K,w,T,c in orbits[h]))
            row[tag]=np.corrcoef(u,test)[0,1]
            assert abs(row[tag]-float(s['r_'+tag]))<1.e-7
        rows.append(row)
        if n==60: exception(t,y)
    save(D/'curves_check.csv',rows)
    print('Curves',len(rows),sum(r['B']>.9999 for r in rows),max(r['A'] for r in rows if r['B']>.9999))
def exception(t,y):
    # Original Fig. 41 upper axis vertical limits -40 and 40 m/s.
    yy=(y+(275.2506971+75.91483466)/2)*80/(275.2506971-75.91483466)
    q=least_squares(lambda a:velocity(t,*a)-yy,[160.07,.197,20.73,1.,13210.,0.],xtol=1e-12,ftol=1e-12,x_scale='jac').x
    raw=np.array(obs['HD 207832'])
    t,v,sig,s=raw[np.isfinite(raw[:,3])].T
    y=v-np.polyval(np.polyfit(s,v,1),s)
    err=np.hypot(sig,4.03)
    assert len(t)==64
    pp=orbits['HD 207832'][0][1:6]
    cases=[[*pp[:4],pp[-1]+10000],[*pp],[*pp[:4],q[4]]]
    RMS=[np.std(velocity(t,*z)-y)for z in cases]
    assert np.allclose(RMS,[11.95,27.21,5.53],atol=.005)
    fits=[least_squares(lambda z:(velocity(t,*z)-y)/err,[*pp[:4],pp[-1]+p*pp[0],0],bounds=([154,0,.1,-720,12800,-100],[166,.8,90,720,13700,100]),x_scale='jac',max_nfev=500)for p in np.arange(8)/8]
    fitted=min(fits,key=lambda f:f.cost).x
    fitted[4]-=round((fitted[4]-pp[-1])/fitted[0])*fitted[0]
    print('HD 207832: digitized',q,'RMS',RMS,'fit',fitted)
    assert abs(fitted[4]-13209.92)<.01 and abs(q[4]-13209.68)<.01
    save(D/'exception.csv',[dict(method=k,P=z[0],e=z[1],K=z[2],omega=z[3],T0=z[4],offset=z[5])for k,z in [('path',q),('RV',fitted)]])
    save(D/'rv64.csv',[dict(day=tt,velocity=vv,error=ss)for tt,vv,ss in zip(t,y,err)])
def inputs(h,name):
    t,v,err,_=np.array(obs[h]).T;t=t+2440000
    X=[np.ones(len(t))]
    if h=='HD 79498':
        b=np.loadtxt(d/'input/smith_tull.csv',skiprows=1,delimiter=',')
        X=[np.r_[X[0],np.zeros(len(b))],np.r_[np.zeros(len(v)),np.ones(len(b))]]
        t=np.r_[t,b[:,0]+2450000];v=np.r_[v,b[:,1]];err=np.r_[err,b[:,2]]
    dt=(t-t.mean())/365.25
    X.append(dt)
    if h=='HD 164509':X.append(dt**2)
    for key,P,e,K,w,T,s in orbits[h]:
        if key!=name:X.append(pair(t,P,e,T+2440000))
    ix=t.argsort()
    return t[ix],v[ix],err[ix],np.column_stack(X)[ix]
def test():
    rows=[];count=0
    for file,j in [('impact_all_single',''),('official_multi','1')]:
        for x in records(file):
            if '2018AJ....156..213M' not in x['param_ads_codes'+j]:continue
            count+=1
            s,=[a for a in records('gaia_audit')if a['source_id']==x['source_id'] and a['solution']==x['solution_type']]
            h=s['planet'][:-2];name=s['planet'];t,y,err,Z=inputs(h,name)
            def val(k,ext=''):return float(x[k+j+ext])
            P,e,T=val('period'),val('eccentricity'),val('t_periastron')+2457936.875
            _,p,_,_,_,t0,_=next(u for u in orbits[h]if u[0]==name)
            A=2450000+t0;B=A-10000;anchor=B+round((T-B)/p)*p
            dist=lambda a:abs((T-a)/p-round((T-a)/p))
            assert abs(val('t0_rv')-A)<.01 and abs(val('p_rv')/p-1)<.001 and abs(T-float(s['jd_output']))<1.e-6
            assert dist(A)<dist(B)
            g=np.cumsum(np.r_[0,np.diff(t)>4])
            ans=dict(planet=name,model=x['solution_type'],group=len(set(g)),T_out=T,P=P,e=e,T_anchor=anchor,dA=dist(A),dB=dist(B))
            for tag,w in [('equal',np.ones(len(t))),('floor5',1/np.hypot(err,5))]:
                circ=[]
                for label,tp in [('archive',T),('anchor',anchor),('minus10k',T-10000)]:
                    X=np.c_[Z,pair(t,P,e,tp)]
                    Xc=np.c_[Z,pair(t,P,0,tp)]
                    def solve(X,mask):
                        a=np.linalg.lstsq((X*w[:,None])[mask],(y*w)[mask],rcond=1.e-10)[0]
                        return y-X@a
                    circ.append(np.linalg.norm(w*solve(Xc,g>=0)))
                    rr=np.zeros(len(t))
                    for ix in set(g):
                        rr[g==ix]=solve(X,g!=ix)[g==ix]
                    key='loo_'+tag+'_'+label;ans[key]=np.sqrt(np.mean(rr**2))
                    if label!='minus10k':assert abs(ans[key]-float(s[key]))<2.e-5,(key,name,ans[key],s[key])
                assert np.ptp(circ)<1.e-6
            for tag in ['equal','floor5']:
                ans[tag]=ans['loo_'+tag+'_archive']/ans['loo_'+tag+'_anchor']
            Q=np.linalg.qr(Z)[0];v=y-Q@(Q.T@y)
            def residual(a):
                F=pair(t,*a);J=F-Q@(Q.T@F)
                return v-J@np.linalg.lstsq(J,v,rcond=None)[0]
            cen=np.array([P,e,T])
            lo,hi=[sign*3*np.array([val(k,'_error_'+tail) for k in ['period','eccentricity','t_periastron']])for tail,sign in [('m',-1),('p',1)]]
            lo[1]=max(lo[1],-e);hi[1]=min(hi[1],.97-e)
            best=min((least_squares(lambda z:residual(cen+z),z0,bounds=(lo,hi),max_nfev=130,x_scale='jac',ftol=1.e-10)
                        for z0 in product(*zip(lo,(lo+hi)/2,hi))),key=lambda r:r.cost)
            ans['flex']=np.linalg.norm(best.fun)/np.linalg.norm(residual([P,e,anchor]))
            assert abs(ans['flex']-float(s['vs_fixed']))<.0002,(name,ans['flex'],s['vs_fixed'])
            rows.append(ans)
    assert len(rows)==18
    save(D/'gaia18.csv',rows)
    for k in ['dA','dB','equal','flex']:print(k,min(u[k] for u in rows),max(u[k] for u in rows))
    print('Grouped',sum(u['equal']>1 for u in rows),sum(u['loo_equal_minus10k']<u['loo_equal_archive']for u in rows))
    for h in sorted(set(s['planet']for s in rows)):
        arr=[s for s in rows if s['planet']==h]
        print(h,len(arr),*[round(min(x[k]for x in arr),4)for k in ['equal','floor5','flex']])
