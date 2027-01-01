from pathlib import Path
import statistics as st, csv, sys
out=Path(__file__).resolve().parent.parent
d=out/'data'
sys.path.insert(0,str(out))
import raw as rp
def records(name):
    with (d/(name+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def first_test():
    orbit=next(s for s in rp.table(4,40)if s[:11].strip()=='HD 79498 b')
    series=[[(float(s[11:21]),float(s[22:40]),float(s[41:52])) for s in rp.table(2,15) if s[:10].strip()=='HD 79498'],
            [(float(x['BJD2450000'])+10000,float(x['v']),float(x['err'])) for x in records('input/smith_tull')]]
    plots=[];detail=[]
    for instrument,a in zip(['Keck/HIRES','Smith/Tull'],series):
        t,v,e=zip(*a);n=len(t)
        r=[]
        for shift in [10000,0]:
            y=[rp.velocity(orbit,x,shift) for x in t]
            z=st.mean(v)-st.mean(y)
            r.append([u+z for u in y])
        def rms(curve,omit):
            diff=[x-y for i,(x,y) in enumerate(zip(v,curve)) if i!=omit]
            return st.pstdev(diff)
        score=[tuple(rms(curve,omit)for curve in r) for omit in range(-1,n)]
        print(instrument,n,score[0],sum(b<a for a,b in score[1:]),'reverse',[(t[i],val)for i,val in enumerate(score[1:])if val[0]<val[1]])
        assert tuple(round(x,2)for x in score[0])==((7.66,3.34) if n==7 else (25.06,5.68))
        for i in range(n):
            detail.append(dict(instrument=instrument,reported_day_minus_2440000=t[i],RV_ms=v[i],reported_error_ms=e[i],A_ms=r[0][i],B_ms=r[1][i],RMS_A_omit_this_row=score[i+1][0],RMS_B_omit_this_row=score[i+1][1]))
        plots.append((t,v,e,r))
    return plots,detail,orbit
