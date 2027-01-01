"""Independent raw-table replay of the epoch test, using only Python standard library.
Read columns at byte offsets published by the journal. Refit each deletion explicitly.
No access to the main fitting implementation or to its predictions during calculation.
"""
from pathlib import Path
from collections import defaultdict
from math import pi,cos,sin,sqrt,radians,fsum
from itertools import product
import csv
W=Path(__file__).resolve().parent
R=W
def table(k,skip):
    return [s for s in (R/'input'/('ment_t%d.txt'%k)).read_bytes().decode('ascii').splitlines()[skip:] if s.strip()]
def velocity(s,t,shift):
    p,K,e,w,t0=[float(s[i:j])for i,j in [(12,25),(40,47),(55,62),(73,80),(89,100)]]
    w=radians(w)
    M=2*pi*(((t-t0-shift)/p+.5)%1-.5)
    u=M+.85*(e if M>=0 else -e)
    for it in range(40):
        du=(u-e*sin(u)-M)/(1-e*cos(u))
        u-=du
        if abs(du)<1e-15:break
    assert abs(u-e*sin(u)-M)<1e-12
    return K*((1-e*e)*cos(u)*cos(w)-sqrt(1-e*e)*sin(u)*sin(w))/(1-e*cos(u))
def dot(x,y):return fsum(a*b for a,b in zip(x,y))
def ortho(T,degree):
    basis=[]
    for k in range(degree+1):
        v=[x**k for x in T]
        for q in basis:
            a=dot(q,v)
            v=[x-a*b for x,b in zip(v,q)]
        norm=sqrt(dot(v,v))
        assert norm>1e-10
        basis.append([a/norm for a in v])
    return basis
def residual(y,basis):
    for q in basis:
        a=dot(y,q)
        y=[v-a*b for v,b in zip(y,q)]
    return sqrt(dot(y,y)/len(y))
def raw():
    norm=lambda x:x.upper().replace(' ','')
    hosts=defaultdict(list)
    obs=defaultdict(list)
    for s in table(4,40):hosts[norm(s[:11].strip()[:-2])].append(s)
    for s in table(2,15):obs[norm(s[:10])].append((float(s[11:21]),float(s[22:40])))
    total=models=0
    outcomes={}
    for h,signals in hosts.items():
        t,v=zip(*obs[h])
        n=len(v)
        total+=n
        k=len(signals)
        T=[(a-fsum(t)/n)/365.25 for a in t]
        deg=2 if any(s[158] in 'abcd' for s in signals)else 1
        curves=[[[velocity(s,d,shift)for d in t]for shift in [10000,0]]for s in signals]
        series={m:[v[j]-fsum(curves[i][m[i]][j]for i in range(k))for j in range(n)]for m in product([0,1],repeat=k)}
        models+=len(series)
        counts=[0]*k
        for omit in range(-1,n):
            cut=lambda z:z if omit<0 else z[:omit]+z[omit+1:]
            b=ortho(cut(T),deg)
            rms={m:residual(cut(y),b)for m,y in series.items()}
            profiles=[[min(value for m,value in rms.items()if m[i]==j)for j in [0,1]]for i in range(k)]
            if omit<0:full=profiles
            else:
                for i,(a,z)in enumerate(profiles):counts[i]+=z<a
        for s,(a,z),count in zip(signals,full,counts):
            key=s[:11].strip()
            assert key not in outcomes
            outcomes[key]=(a,z,count,n)
    assert (len(hosts),total,models,len(outcomes))==(49,2286,128,62)
    return outcomes
def main():
    if not __debug__:raise ValueError('Assertions required')
    q=raw()
    exceptions=[s for s,(a,b,c,n) in q.items()if b>=a]
    stable=sum(c==n for a,b,c,n in q.values())
    assert exceptions==['HD 207832 b'] and stable==59
    print('49 hosts, 2286 velocities, 128 combinations. B preferred in',len(q)-len(exceptions),'stable under every one-point deletion in',stable)

    with (R.parent/'N2K_epoch_review.csv').open(encoding='utf-8-sig')as f:
        for x in csv.DictReader(f):
            a,b,c,n=q[x['Source_name']]
            assert max(abs(a-float(x['Profile_RMS_A_ms'])),abs(b-float(x['Profile_RMS_B_ms'])))<1e-7
            assert c==int(x['Delete_one_B_wins']) and n==int(x['RV_n'])
if __name__=='__main__':
    import sys,hashlib
    for rec in csv.DictReader((R/'inputs.csv').open()):
        assert hashlib.sha256((R/'input'/rec['filename']).read_bytes()).hexdigest()==rec['sha256']
    main()
    if '--scan' in sys.argv:
        from scan import scan
        scan()
