"""Verify tabulated English manuscript values directly against the archived results."""

from pathlib import Path
from collections import Counter
import numpy as np
import csv,re
from statistics import median
root=Path(__file__).resolve().parent
def read(x):return (root/x).read_text('utf-8-sig')
def rows(x):return list(csv.DictReader(read(x+'.csv').splitlines()))
def col(rr,k):return np.array([float(r[k])for r in rr])
def nums(t):return list(map(float,re.findall(r'[+-]?\d+(?:\.\d+)?',t)))
def close(a,b,atol=.005001):
    assert len(a)==len(b) and np.allclose(a,b,rtol=0,atol=atol),(a,b)
tabs={}
for key,body in re.findall(r'\\label\{tab:(\w+)\}.*?\\midrule\s*(.*?)\\bottomrule',read('../sources/en/N2K.tex'),re.S):
    tabs[key]=[[v.strip() for v in line.split('\\\\')[0].split('&')]for line in body.strip().splitlines()]
assert len(tabs)==11
rv=rows('data/hd79498')
for name,*vals in tabs['1']:
    z=[i for i in rv if i['instrument']==name]
    close(nums(' '.join(vals)),[len(z),*[np.sqrt(np.mean(col(z,'sq_'+k)))for k in 'AB'],sum(col(z,'RMS_A_omit_this_row')>col(z,'RMS_B_omit_this_row')),len(z)])
ground=rows('data/ment_ground')
assert len(ground)==49 and col(ground,'n').sum()==2286 and sum(col(ground,'n')!=col(ground,'n_pub'))==34
g=next(i for i in ground if i['name']=='HD 207832')
close([68,13.74,29.82],list(map(float,[g['n'],g['wrong'],g['repaired']])))
for row,x in zip(tabs['2'],rows('data/hd207832'),strict=True):
    assert int(x['n'])==64
    close(nums(' '.join(row[1:])),[float(x['JD']),np.sqrt(float(x['centered_sum_squares'])/64)])
svc=rows('data/service_audit')
for j,row in enumerate(tabs['3']):
    z=[s for s in svc if (not j or s['planet']!='HD 207832 b')and [True,True,s['api_default']=='1',s['api_mostprecise']=='1',s['other_API_rows']=='0'][j]]
    close(nums(' '.join(row[1:])),[len(z),sum(col(z,'absolute_phase')>.25),median(abs(col(z,'paired_B_minus_A_d')))])
tm=rows('results/timings')
for row in tabs['4']:
    z=[s for s in tm if s['planet']==row[0]]
    D=col(z,'duration_h');assert min(abs(col(z,'uA'))-col(z,'epsilon'))>1
    close(nums(' '.join(row[1:])),[len(z),median(D),median(D*col(z,'uA')),median(D*col(z,'uB')),sum(abs(col(z,'uB'))+col(z,'epsilon')<.5)])
gg=rows('results/gaia18');ss=rows('results/group_sensitivity')
assert len(ss)==252 and len(gg)==18 and np.all(col(gg,'dA')<col(gg,'dB')) and sum(col(gg,'equal')>1)==16
for key in ['5','B2']:
    for name,*vals in tabs[key]:
        z=[x for x in gg if x['planet']==name]
        z1=[x for x in ss if x['planet']==name]
        close(nums(' '.join(vals)),[len(z)]+([min(col(z,'equal')),min(col(z,'floor5'))] if key=='B2' else [])+[min(col(z1,'ratio')),min(col(z,'flex'))])
noise=rows('results/noise_modes')
for row,m in zip(tabs['6'],['5p','A','B','4500','drift']):
    z=[x for x in noise if x['omit']=='-1' and x['model']==m]
    for s in range(2):
        vals=nums(' '.join(row[1+s*3:4+s*3]))
        close(vals,[float(z[s][k])for k in ('Q','s','chi')]);assert abs(vals[1]-float(z[s]['s']))<=.00050001
for typ,circ,drift in [('independent',1.11,.34),('shared',.14,.21)]:
    z={x['model']:float(x['Q']) for x in noise if x['omit']=='-1' and x['mode']==typ}
    close([z['B']-z['4500'],z['drift']-z['B']],[circ,drift])
cat=rows('../N2K_epoch_review')
c=Counter(x['Action']for x in cat)
assert len(cat)==62 and [int(x[1])for x in tabs['7']]==[c[k] for k in ('check_origin','review_few_points','investigate_phase')]==[59,2,1]
assert [x['Source_name']for x in cat if not x['Proposed_JD']]==['HD 207832 b']
a=rows('data/external')
for row in tabs['A1']:
    x,=[z for z in a if z['name']==row[0]]
    close(nums(' '.join(row[1:])),[float(x[k])for k in ['n','chi0','old','new']])
for row,x in zip(tabs['B1'],rows('results/hat4')):
    close(nums(' '.join(row)),[float(x[k])for k in ['orbit','cycles','reference_h','period_h','photometric_h']],.000501)
mass=rows('results/mass_check')
assert len(mass)==12
for row,model in zip(tabs['C1'],['base','tight','season','split','gaia','hip']):
    x,y=sorted([s for s in mass if s['model']==model],key=lambda u:u['ncomp'])
    close(nums(row[1]+row[2]),[float(s[k])for s in [x,y]for k in ['m150','m1025','m1975']])
    close(nums(row[-1]),[float(y['lnZ'])-float(x['lnZ'])],.05001)
with np.load(root/'data/duo_mc.npz') as f:
    assert len(f.files)==7
    for row in rows('data/duo'):
        a=f[row['model']];assert a.shape==(4,6144)
        close(np.percentile(a,[2.5,50,97.5]),[float(row[k]) for k in ['m2025','m250','m2975']],1.e-8)
print('PASS. Table row counts',[(k,len(x))for k,x in tabs.items()])
print('PASS. HD 79498 b (12 models), HD 148164 c (7 models).')
