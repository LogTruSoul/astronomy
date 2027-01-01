"""Grouped conditional ground-RV comparisons and summary indicators."""
from orbits import *
import statistics
def groups():
    outrows=[]
    for x in csv.DictReader((D/'gaia18.csv').open(encoding='utf-8-sig')):
        name=x['planet'];t,y,err,Z=inputs(name[:-2],name)
        P,e,T,ref=[float(x[k])for k in ['P','e','T_out','T_anchor']]
        for gap in (1,4,10,20,30,60,90):
            g=np.cumsum(np.r_[0,np.diff(t)>gap])
            for tag,w in [('equal',np.ones(len(t))),('floor5',1/np.hypot(err,5))]:
                r=dict(planet=name,model=x['model'],gap_d=gap,weight=tag,n_groups=len(set(g)),fullrank=True)
                for k,tp in [('output',T),('reference',ref)]:
                    X=np.c_[Z,pair(t,P,e,tp)]
                    residual=np.zeros(len(t))
                    for j in set(g):
                        ok=g!=j
                        a,_,rank,_=np.linalg.lstsq((X*w[:,None])[ok],(y*w)[ok],rcond=1.e-10)
                        if rank<X.shape[1]:r['fullrank']=False
                        residual[~ok]=y[~ok]-X[~ok]@a
                    r[k]=np.sqrt(np.mean(residual**2))
                r['ratio']=r['output']/r['reference']
                if gap==4:assert abs(r['ratio']-float(x[tag]))<1e-7
                outrows.append(r)
    assert len(outrows)==252
    save(D/'group_sensitivity.csv',outrows)
    for n in sorted(set(r['planet']for r in outrows)):
        m=[r for r in outrows if r['planet']==n]
        print(n,'all min, max; rank deficient',round(min(o['ratio']for o in m),4),round(max(o['ratio']for o in m),4),sum(not o['fullrank'] for o in m))

if __name__=='__main__':
    test()
    groups()
