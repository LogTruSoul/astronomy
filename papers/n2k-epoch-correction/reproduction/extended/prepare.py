from pathlib import Path
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
folder=Path(__file__).resolve().parent/'mass'
d0=folder.parent.parent/'data'
def build():
    (folder/'data').mkdir(exist_ok=True)
    smith=pd.read_csv(d0/'input/smith_tull.csv')
    keck=np.array([[float(x[11:21]),float(x[22:40]),float(x[41:52])] for x in (d0/'input/ment_t2.txt').read_text().splitlines()[15:]if x[:10].strip()=='HD 79498'])
    t=np.r_[smith.BJD2450000+2450000.,keck[:,0]+2440000.]
    v=np.r_[smith.v,keck[:,1]]
    e=np.hypot(np.r_[smith.err,keck[:,2]],5.)
    for name,noise,kind in [('base','robust','hg'),('split','robust','hg'),('season','season','hg'),('gaia','robust','none'),('hip','robust','h2'),('tight','tight','hg')]:
        with np.load(folder/'astrometry'/(name+'.npz')) as z:
            m=NS(t=z['t'],S=z['S'],C=z['C'],P=z['P'],y=z['anchor'])
        I=np.arange(len(t))>=65
        B=np.c_[~I,I]
        if name=='split':B=np.c_[B,I&(t<2453200.)]
        W=np.diag(1/e);X=(np.eye(len(t))-(W@B)@np.linalg.pinv(W@B))@W
        inp=dict(t=np.r_[m.t,t],S=m.S,C=m.C,P=m.P,anchor=m.y,X=X,rv=X@v,raw=v,err=e)
        assert len(t)==72
        np.savez_compressed(folder/'data'/(name+'.npz'),epoch=2457936.875,**inp)
        print(name,len(m.t),len(t))
if __name__=='__main__':build()
