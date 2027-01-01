from pathlib import Path
import csv,numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp
out=Path(__file__).resolve().parent
d=out/'data'
D=out/'results'
def records(name):
    with (d/(name+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def save(path,results):
    with path.open(encoding='utf-8-sig')as f:old=list(csv.DictReader(f))
    for a,b in zip(old,results,strict=True):
        for k in a:
            if str(b[k])!=a[k]:
                assert np.isclose(float(b[k]),float(a[k]),rtol=1e-5,atol=1e-5),(k,a[k],b[k])
    print('Checked',path.name,len(results))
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
def common():
    t,psi,par,y,sigma,N=np.loadtxt(d/'sky46.csv',delimiter=',',usecols=range(6),skiprows=1).T
    err=[];rows=records('ccd_errors')
    for v in records('sky46'):
        g=[s for s in rows if s['visit']==v['transit_id']]
        x,z,pos=np.array([[float(s[k]) for k in ('error','ipd','y')]for s in g]).T
        w=x**-2
        assert abs(np.average(pos,weights=w)-float(v['pos_mas']))<1.e-7
        a=w/w.sum()
        err.append(np.sqrt(max(0.,a@(x*x-z*z))+np.linalg.norm(a*z)**2))
    u=((t-2457936.875)/365.25)[:,None];S=np.c_[np.sin(psi),np.cos(psi)]
    H=np.c_[S,par,u*S]
    def mat(P,e,T):
        E=anomaly((t-T)/P,e)[:,None]
        return np.c_[H,S*(np.cos(E)-e),S*np.sin(E)*np.sqrt(1-e**2)]
    models={'5p':H,'A':mat(1807,.575,2463380),'B':mat(1807,.575,2453380),'4500':mat(4500,0,2457936.875),'drift':np.c_[H,S*u**2,S*u**3]}
    result=[]
    for mode,ss in [('independent',sigma),('shared',np.asarray(err))]:
        print(mode,'median error',np.median(ss))
        for omit in range(-1,len(t)):
            keep=np.arange(len(t))!=omit
            scores=[]
            for name,M in models.items():
                def fun(j):
                    v=ss[keep]**2+j**2
                    X=M[keep]/np.sqrt(v)[:,None];z=y[keep]/np.sqrt(v)
                    z-=X@np.linalg.lstsq(X,z,rcond=None)[0]
                    return z@z+np.log(v).sum(),z@z
                opt=minimize_scalar(lambda x:fun(np.exp(x))[0],bounds=(-12,3),method='bounded')
                s=min([np.exp(opt.x),0],key=lambda j:fun(j)[0]);v,chi=fun(s);scores.append(v)
                result.append(dict(mode=mode,omit=omit,model=name,chi=chi,Q=scores[0]-v,s=s))
            if omit==-1:print('Q, s, chi2',[(z['model'],*[round(z[k],5)for k in ['Q','s','chi']])for z in result[-5:]])
        q=np.array([z['Q'] for z in result if z['mode']==mode]).reshape(-1,5)
        diff=q[:,2]-q[:,1]
        assert diff.min()>0
        print('delta logL',diff[0]/2,'delta Q omit',diff[1:].min(),diff[1:].max())
    save(D/'noise_modes.csv',result)
def mass():
    result=[]
    with np.load(d/'posterior.npz',allow_pickle=False)as a:
        for s in records('hdmc'):
            key=s['model']+'_'+s['dim']+'_'
            names=[z for z in a.files if z.startswith(key) and not z.endswith('lnZ')]
            assert names
            assert len(names)==5
            vals=np.concatenate([a[n]for n in names]);assert len(vals)==40960
            logz=logsumexp([a[k+'_lnZ'].item() for k in names])-np.log(len(names))
            assert abs(logz-float(s['Z']))<1e-8
            row={'model':s['model'],'ncomp':1 if s['dim']=='8' else 2,'lnZ':logz}
            for j,label in enumerate(['m1','i1']):
                for k,v in zip(['025','16','50','84','975'],np.percentile(vals[:,j],[2.5,16,50,84,97.5])):
                    assert abs(v-float(s[label+k]))<1.e-8
                    row[label+k]=v
            result.append(row)
            print(key,*[round(row[k],3)for k in ['m1025','m150','m1975','i1025','i150','i1975','lnZ']])
    assert len(result)==12
    save(out/'results/mass_check.csv',result)

if __name__=='__main__':
    common()
    mass()
    with np.load(d/'duo_mc.npz')as groups,np.load(d/'pairh_masses.npz')as one:
        print('pairh fields',one.files)
        assert np.allclose(np.sort(one[one.files[0]].flatten()),np.sort(groups['pairh'].flatten()))
        assert np.round(np.percentile(groups['pairh'],[2.5,50,97.5]),2).tolist()==[4.32,6.05,8.23]
