"""Rebuild the projected matrices of the six HD 79498 samplers without resampling."""
from pathlib import Path
import os,re,xml.etree.ElementTree as ET
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
import numpy as np,pandas as pd
from functools import lru_cache
from types import SimpleNamespace as NS
root=Path(__file__).resolve().parent.parent
d0=root/'data'
out=d0/'reference'
epoch=2457936.875
stars={79498:(686996756484129664,45406,1.08)}
def vot(hd):
    vals={i.attrib.get('name'):i.attrib.get('value')for i in ET.parse(d0/'HD79498.xml').iter() if i.tag.endswith('PARAM')}
    return None,float(vals['ra0']),float(vals['dec0'])
def cat(hip,target):
    f=out/f'{target}_{hip}.tsv.txt'
    v=[s for s in f.read_text(encoding='utf8').splitlines() if s and not s.startswith('#')]
    return NS(**{k:float(x) if re.fullmatch('[+-]?[0-9]+(?:[.][0-9]*)?(?:e[+-]?[0-9]+)?',x.strip()) else x.strip() for k,x in zip(v[0].split('\t'),v[-1].split('\t'))})
au=149597870700.
muS=1.3271244e20
muJ=1.2668653e17
def proj(d,order):
    t=d.td.values
    s,c=np.sin(d.theta.values),np.cos(d.theta.values)
    A=np.column_stack((s,c,t*s,t*c,d.pf))
    if order>=2:A=np.column_stack((A,.5*t*t*s,.5*t*t*c))
    if order>=3:A=np.column_stack((A,t**3*s/6,t**3*c/6))
    return A
def setup(hd,order=1,mask='agis',noise='robust',d=None):
    assert d is not None
    if mask=='good':d=d[(d.n>=8)&(d.scatter<.30)]
    _,hip,ms=stars[hd]
    h=cat(hip,'hgca')
    A=proj(d,order)
    t=d.td.values
    # Remove the apparent quadratic term of rectilinear motion in a tangent plane.
    frac=h.RV*1000*31557600*h.plx/206264806.247/au
    y=d.y.values+frac*t**2*(h.pmRAhg*A[:,0]+h.pmDEhg*A[:,1])
    if noise=='equal':sig=np.full(len(t),.08)
    elif noise=='tight':sig=np.hypot(d.sigma,.03).values
    else:sig=d.robust.values
    Cov=np.diag(sig**2)
    if noise=='groups':Cov+=(d.group.values[:,None]==d.group.values)*.055**2
    if noise=='season':Cov+=.055**2*np.exp(-abs(t[:,None]-t)*365.25/90)*np.cos(d.theta.values[:,None]-d.theta.values)
    W=np.linalg.inv(np.linalg.cholesky(Cov))
    X=W@A;pinv=np.linalg.pinv(X)
    L=pinv@W
    err=pinv@pinv.T
    P=W-X@L
    return NS(hd=hd,h=h,d=d,A=A,y=y,P=P,L=L,err=err,W=W,order=order,ms=ms,q=L@y,frac=frac)
mas=180/np.pi*3600000.
def tangent(ra,dec,a0,d0):
    a=np.deg2rad(ra-a0);b=np.deg2rad(dec);c=np.deg2rad(d0)
    den=np.sin(b)*np.sin(c)+np.cos(b)*np.cos(c)*np.cos(a)
    return mas*np.array([np.cos(b)*np.sin(a),np.sin(b)*np.cos(c)-np.cos(b)*np.cos(a)*np.sin(c)])/den
def hipscan(hd,j):
    sid,hip,_=stars[hd]
    row=cat(hip,'h'+str(j))
    if j==1:
        v=[s.split('|') for s in (out/f'iad{hip}.html.txt').read_text().splitlines() if s.count('|')==9 and s.split('|')[0].strip().isdigit()]
        good=[s for s in v if s[1].isupper()]
        num,x,y,p,u,vv,res,sig,cor=np.array([[float(z.strip() or '0') for z in k[:1]+k[2:]] for k in good]).T
        t=(x*u+y*vv)/(x*x+y*y)
        A=np.column_stack((x,y,u,vv,p))
        C=np.outer(sig,sig)*cor*(num[:,None]==num)
        np.fill_diagonal(C,sig**2)
        assert np.allclose(C,C.T)
        ra=row.RAICRS;dec=row.DEICRS
        nfull=len(v)
    else:
        file=out/f'hip{hip}.d.txt'
        f=file.read_text().splitlines()
        v=np.loadtxt(file)
        nfull=int(f[6].split()[3])
        assert len(v)==nfull==int(f[8].split()[4])
        num,t,p,x,y,res,sig=v[v[:,-1]>0].T
        A=np.column_stack((x,y,x*t,y*t,p))
        C=np.diag(sig**2)
        ra=row.RArad;dec=row.DErad
    W=np.linalg.inv(np.linalg.cholesky(C));L=np.linalg.pinv(W@A)@W
    cov=L@C@L.T
    cen=1991.25-np.diag(cov[:2,2:4])/np.diag(cov)[2:4]
    chi=sum((W@res)**2)
    dof=len(t)-5
    f2=((chi/dof)**(1/3)-1+2/(9*dof))*np.sqrt(9*dof/2)
    return NS(hd=hd,j=j,nfull=nfull,n=len(t),norb=len(set(num)),epoch=cen,W=W,A=A,L=L,t=t,jd=epoch+(t-26.25)*365.25,res=res,
           ra=ra,dec=dec,pm=np.array([row.pmRA,row.pmDE]),cov=cov,err=np.sqrt(np.diag(cov)),offset=L@res,chi=chi,f2=f2,pubf2=row.F2)
def observed(hd):
    _,a,b=vot(hd)
    sid,hip,ms=stars[hd]
    h=cat(hip,'hgca')
    dr=pd.read_csv(out/'ment_gaiadr3.csv')
    d=dr[dr.source_id==sid].iloc[0]
    gaia=tangent(d.ra,d.dec,a,b)
    H=np.array([h.EpochRAhip,h.EpochDEhip])
    G=np.array([h.EpochRAgaia,h.EpochDEgaia])
    pmhg=np.array([h.pmRAhg,h.pmDEhg])
    pmhip=np.array([h.pmRAhip,h.pmDEhip])
    pmdr=np.array([d.pmra,d.pmdec])
    # EDR3 times at their quoted per-coordinate central epochs.
    # HGCA reports long-baseline motions transformed to the EDR3 frame, corrected for nonlinearity.
    posH=gaia+(G-2016.)*pmdr-(G-H)*pmhg
    chips=[]
    for j in [1,2]:
        q=hipscan(hd,j)
        p=tangent(q.ra,q.dec,a,b)
        chips.append(p+q.pm*(H-1991.25))
    return NS(hd=hd,a=a,b=b,h=h,H=H,G=G,gaia=gaia,posH=posH,pmdr=pmdr,pmhg=pmhg,pmhip=pmhip,raw=np.array(chips))
@lru_cache(None)
def hip_set(hd):
    return observed(hd),hipscan(hd,1),hipscan(hd,2)
def covpair(x,y,r):
    return np.array([[x*x,x*y*r],[x*y*r,y*y]])
def external(z,r,kind='h2',floor=.5,pmfloor=.25,plx=None):
    u,q1,q2=hip_set(z.hd)
    if plx is None:plx=z.q[4]
    h=u.h
    def matrices(x):
        tc=x.t-26.25
        s,c=x.A[:,0],x.A[:,1]
        A=x.A.copy()
        A[:,2]=s*tc;A[:,3]=c*tc
        if z.order>=2:A=np.column_stack((A,.5*tc**2*s,.5*tc**2*c))
        if z.order>=3:A=np.column_stack((A,tc**3*s/6,tc**3*c/6))
        B=np.zeros((len(x.jd),4))  # trial template unnecessary for the design
        return A,B
    if kind.startswith('h1') or kind.startswith('h2'):
        x=q1 if kind.startswith('h1') else q2
        p=tangent(x.ra,x.dec,u.a,u.b)
        ah,bh=matrices(x)
        y=x.res+x.A@np.r_[p,x.pm,cat(stars[z.hd][1],'h'+str(x.j)).Plx]
        # Remove perspective curvature accumulated relative to DR4 tangent epoch.
        y+=(ah[:,0]*h.pmRAhg+ah[:,1]*h.pmDEhg)*z.frac*(x.t-26.25)**2
        C=x.cov
        V=np.linalg.inv(x.W)
        C=V@V.T
        # Frame/epoch nuisance. Never combine H1 and H2 residual likelihoods.
        C+=x.A@np.diag([floor**2]*2+[pmfloor**2]*2+[.25**2])@x.A.T
        if kind.endswith('res'):
            return x.W@(np.eye(x.n)-x.A@x.L),ah,y,bh
    elif kind.startswith('hg'):
        # HGCA's central Hipparcos epoch, not a single instantaneous sample.
        shift=np.eye(5)
        shift[:2,2:4]=np.diag(u.H-1991.25)
        a1,b1=matrices(q1);a2,b2=matrices(q2)
        ah=shift[:4]@(.4*q1.L@a1+.6*q2.L@a2)
        bh=shift[:4]@(.4*q1.L@b1+.6*q2.L@b2)
        y=np.r_[u.posH,u.pmhip]
        C=np.zeros((4,4))
        C[:2,:2]=covpair(h.e_pmRAhg,h.e_pmDEhg,h.pmRApmDEhg)*np.outer(u.G-u.H,u.G-u.H)+np.eye(2)*floor**2
        C[2:,2:]=covpair(h.e_pmRAhip,h.e_pmDEhip,h.pmRApmDEhip)+np.eye(2)*pmfloor**2
        if kind=='hgpos':
            C=C[:2,:2];ah=ah[:2];bh=bh[:2];y=y[:2]
    return np.linalg.inv(np.linalg.cholesky(C)),ah,y,bh
def ctx(z,kind,floor=.5):
    # Stacked design independent of orbit. B computed for each orbit by fixed linear projection.
    X=z.W@z.A;Y=z.W@z.y;n=len(Y)
    h=z.hd
    if kind=='none':
        t=z.d.jd.values;S=z.A[:,0];C=z.A[:,1]
        T=z.W
    else:
        a,h1,h2=hip_set(h)
        W,ah,y,_=external(z,None,kind,floor)
        X=np.vstack((X,W@ah));Y=np.r_[Y,W@y]
        if kind.startswith('hg'):
            shift=np.eye(5);shift[:2,2:4]=np.diag(a.H-1991.25)
            V=W@shift[:len(W)]@np.column_stack((.4*h1.L,.6*h2.L))
            hh=np.vstack([h1.A,h2.A]);times=np.r_[h1.jd,h2.jd]
        else:
            q=h1 if kind=='h1' else h2
            V=W;hh=q.A;times=q.jd
        t=np.r_[z.d.jd.values,times];S=np.r_[z.A[:,0],hh[:,0]];C=np.r_[z.A[:,1],hh[:,1]]
        T=np.zeros((len(Y),len(t)));T[:n,:n]=z.W;T[n:,n:]=V
    L=np.linalg.pinv(X);proj=np.eye(len(Y))-X@L
    y=proj@Y
    return NS(z=z,X=X,Y=Y,t=t,S=S,C=C,T=T,n=n,L=L,y=y,P=proj@T,loss=y@y)
def controls(hd):
    a=pd.read_csv(out/f'frame{hd}_3.csv')
    b=pd.read_csv(out/f'frame{hd}_4.csv')
    u=a.merge(b,on='source_id',suffixes=('_3','_4'))
    u=u[~u.source_id.isin([686996756484129664,5565208310497615232,686996515965961728])].copy()
    u['x']=(u.ra_4-u.ra_3)*np.cos(np.deg2rad(u.dec_3))*3600000.-1.5*u.pmra_3
    u['y']=(u.dec_4-u.dec_3)*3600000.-1.5*u.pmdec_3
    u['u']=u.pmra_4-u.pmra_3
    u['v']=u.pmdec_4-u.pmdec_3
    u['p']=u.parallax_4-u.parallax_3
    return u[(np.hypot(u.x,u.y)<2.)&(abs(u.phot_g_mean_mag_4-u.phot_g_mean_mag_3)<.2)]
def ref(hd):
    d=controls(hd)
    outrows=[]
    for lo,hi in [(6,10),(6,7.5),(7.5,8.5),(8.5,10),(7,9)]:
        u=d[(d.phot_g_mean_mag_4>=lo)&(d.phot_g_mean_mag_4<hi)]
        row=dict(hd=hd,lo=lo,hi=hi,n=len(u))
        for k in 'xyuvp':
            row[k]=u[k].median()
            row['scatter_'+k]=np.median(abs(u[k]-row[k]))*1.4826
        outrows.append(row)
    return pd.DataFrame(outrows)

def rebuild():
    table=pd.read_csv(d0/'sky46.csv',float_precision="round_trip")
    ccd=pd.read_csv(d0/'ccd_errors.csv',float_precision="round_trip")
    std=[]
    for tr in table.transit_id:
        g=ccd[ccd.visit==tr]
        w=g.error.values**-2
        ipd=g.ipd.values
        systematic=max(0.,np.average(1/w-ipd**2,weights=w))
        std.append(np.sqrt(systematic+(np.linalg.norm(w*ipd)/w.sum())**2))
    df=pd.DataFrame(dict(jd=table.BJD_TCB,td=(table.BJD_TCB-epoch)/365.25,theta=table.psi_rad,pf=table.parallax_factor_al,y=table.pos_mas,sigma=table.sigma_mas,robust=std))
    q=ref(79498).query('lo==7').iloc[0]
    print('Frame',q.n,q.x,q.y,q.u,q.v)
    assert q.n==143
    smith=pd.read_csv(d0/'input/smith_tull.csv')
    keck=np.array([[float(x[11:21]),float(x[22:40]),float(x[41:52])] for x in (d0/'input/ment_t2.txt').read_text().splitlines()[15:]if x[:10].strip()=='HD 79498'])
    t=np.r_[smith.BJD2450000+2450000.,keck[:,0]+2440000.]
    v=np.r_[smith.v,keck[:,1]]
    e=np.hypot(np.r_[smith.err,keck[:,2]],5.)
    for name,noise,kind in [('base','robust','hg'),('split','robust','hg'),('season','season','hg'),('gaia','robust','none'),('hip','robust','h2'),('tight','tight','hg')]:
        z=setup(79498,noise=noise,d=df)
        z.y=z.y-z.A[:,:4]@np.array([q.x,q.y,q.u,q.v])
        z.q=z.L@z.y
        m=ctx(z,kind)
        I=np.arange(len(t))>=65
        B=np.c_[~I,I]
        if name=='split':B=np.c_[B,I&(t<2453200.)]
        W=np.diag(1/e);X=(np.eye(len(t))-(W@B)@np.linalg.pinv(W@B))@W
        inp=dict(t=np.r_[m.t,t],S=m.S,C=m.C,P=m.P,anchor=m.y,X=X,rv=X@v,raw=v,err=e)
        with np.load(root/'extended/mass/data'/(name+'.npz'))as saved:
            for key,y in inp.items():
                diff=np.max(np.abs(y-saved[key]))
                assert diff < (2.e-5 if key=='anchor' else 1.e-7),(name,key,diff)
            print(name,'max anchor, P and RV differences',*[np.max(abs(inp[k]-saved[k]))for k in ['anchor','P','rv']])
if __name__=='__main__':rebuild()
