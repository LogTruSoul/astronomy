"""Recheck the small corrections against stored results with Python and NumPy."""
from pathlib import Path
from collections import Counter
import csv,json,numpy as np
d=Path(__file__).resolve().parent
def rows(f):
    with (d/f).open(encoding='utf-8-sig')as a:return list(csv.DictReader(a))
tex=(d/'../sources/en/N2K.tex').read_text('utf8')
catalog=rows('../N2K_epoch_review.csv')
zero=[x for x in catalog if float(x['e'])==0]
assert len(zero)==8 and Counter(x['phase_usage']for x in zero)=={'circular_epoch_and_omega':7,'activity_proxy':1}
assert [x['Source_name']for x in zero if x['phase_usage']=='activity_proxy']==['HD 75898 c']
assert sum(x['phase_usage']=='eccentric_orbit'for x in catalog)==53
print('e=0',Counter(x['phase_usage'] for x in zero))
s=np.loadtxt(d/'results/scan_new.csv.gz',skiprows=1,delimiter=',')
q=np.exp(s[s[:,0]==0,1][0])
assert q==min(np.exp(s[:,1])) and round(q*100,1)==15.9
print('Median normalized residual',q)
g=rows('results/gaia18.csv')
for key in ['dA','dB']:
    a=[float(x[key])for x in g]
    assert all(f'{value:.6f}' in tex for value in [min(a),max(a)])
    print(key,min(a),max(a))
assert sum('Multiple' in x['model']for x in g)==4
cv=rows('results/group_sensitivity.csv')
priority=[]
for planet in sorted(set(x['planet'] for x in g)):
    fits=[float(x['flex']) for x in g if x['planet']==planet]
    tests=[x for x in cv if x['planet']==planet]
    assert len(tests)==len(fits)*14
    if min(fits)>2 and min(float(x['ratio'])for x in tests)>2:priority.append(planet)
    if planet=='HD 55696 b':
        assert len(fits)==3 and round(min(fits),2)==4.75
        print('HD 55696 b',fits)
    if planet=='HD 207832 b':
        a=[float(x['ratio'])for x in tests if x['gap_d']=='4']
        b=[float(x['ratio'])for x in tests if x['gap_d']=='1']
        assert max(a)<1<min(b)
        print(planet,'4-day threshold',a,'1-day threshold',b)
assert priority==['HD 148164 b','HD 55696 b','HD 79498 b']
print('Priority',priority)
with np.load(d/'data/posterior.npz') as data:
    medians=[float(np.median(data[k][:,0])) for k in sorted(data.files) if k.startswith('base_15_') and not k.endswith('lnZ')]
    assert len(medians)==5 and round(min(medians),3)==4.847
    assert abs(min(medians)-float(next(x['low']for x in rows('results/batch_check.csv')if x['model']=='base'and x['n']=='15')))<1e-12
    assert '4.847$--$4.914' in tex
    print('Two-companion baseline batch medians',medians)
print('PASS')
