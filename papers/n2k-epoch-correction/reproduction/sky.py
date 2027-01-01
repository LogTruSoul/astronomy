"""Along-scan template test. Pass --xml to regenerate visit averages with Astropy."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import csv,sys,numpy as np,warnings
from scipy.optimize import minimize_scalar
def combine(src,dest):
    from astropy.io.votable import parse_single_table
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        raw=parse_single_table(str(src)).array
    vals=[]
    for row in raw:
        if row['blended'] or row['multipeak']:continue
        err=np.asarray(row['centroid_pos_error_al'],float)
        pos=np.asarray(row['centroid_pos_al'],float)
        mask=np.asarray(row['used_by_agis_al'],bool)&np.isfinite(err)&np.isfinite(pos)&(err>0)
        if not mask.any():continue
        wt=err[mask]**-2
        avg=lambda x:np.average(np.asarray(x,dtype=float)[mask],weights=wt)
        day=2455197.5+(avg(row['obs_time_tcb'])+float(row['obs_time_bary_corr']))/86400e9
        angle=avg(np.deg2rad(np.asarray(row['scan_pos_angle'],float)))
        vals.append([day,angle,float(row['parallax_factor_al']),avg(pos),wt.sum()**-.5,mask.sum(),str(row['transit_id'])])
    assert len(vals)==46
    with dest.open('w',newline='',encoding='utf8')as f:
        wr=csv.writer(f);wr.writerow(['BJD_TCB','psi_rad','parallax_factor_al','pos_mas','sigma_mas','ccd_n','transit_id']);wr.writerows(sorted(vals))
    print('AL visits',len(vals))
def run():
    h=Path(__file__).resolve().parent;d=h/'data'
    if '--xml' in sys.argv:combine(d/'HD79498.xml',d/'sky46.csv')
    t,psi,par,y,sigma,N=np.loadtxt(d/'sky46.csv',delimiter=',',usecols=range(6),skiprows=1).T
    dt=(t-2457936.875)/365.25;S=np.c_[np.sin(psi),np.cos(psi)]
    X=np.c_[S,par,dt[:,None]*S]
    def score(A,mask):
        def objective(j):
            v=sigma[mask]**2+j*j
            a=A[mask]/np.sqrt(v)[:,None];b=y[mask]/np.sqrt(v)
            b=b-a@np.linalg.lstsq(a,b,rcond=None)[0]
            return b@b+np.log(v).sum()
        res=minimize_scalar(lambda log:objective(np.exp(log)),bounds=(-9,3),method='bounded')
        return min((res.fun,np.exp(res.x)),(objective(0),0))
    def xy(P,e,tp):
        M=2*np.pi*(t-tp)/P;E=M.copy()
        for _ in range(25):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        return np.c_[X,S*(np.cos(E)-e)[:,None],S*(np.sin(E)*np.sqrt(1-e*e))[:,None]]
    models={'literal':xy(1807,.575,2463380),'alternate':xy(1807,.575,2453380),'circular4500':xy(4500,0,2457936.875),'jerk9p':np.c_[X,S*dt[:,None]**2,S*dt[:,None]**3]}
    diag={s['template']:float(s['two_dlnL'])for s in csv.DictReader((d/'diagnostic.csv').open())}
    arr=[]
    for k in range(-1,len(t)):
        mask=np.arange(len(t))!=k;v,j=score(X,mask);out={'omit':k,'jitter5':j}
        for name,matrix in models.items():
            z,noise=score(matrix,mask);out[name]=v-z;out['j_'+name]=noise
            if k<0:assert abs(v-z-diag[name])<1e-5,(name,v-z,diag[name])
        arr.append(out)
    shift=np.array([r['alternate']-r['literal']for r in arr[1:]])
    print('AL CCDs, span',sum(N),np.ptp(t),'Q and jitter',arr[0],'deletion delta Q',shift.min(),shift.max())
    with (h/'results/sky.csv').open('w',encoding='utf8',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=arr[0]);wr.writeheader();wr.writerows(arr)
if __name__=='__main__':run()
