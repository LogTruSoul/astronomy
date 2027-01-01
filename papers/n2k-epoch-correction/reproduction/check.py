"""Run after extracting N2K_sources.zip into sources/ and N2K_reproduction.zip into reproduction/."""
from pathlib import Path
import csv,sys,os,subprocess,hashlib
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np
here=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Enable Python assertions')
def check(f):
    for row in (f/'SHA256SUMS').read_text('utf8').splitlines():
        digest,name=row.split('  ',1)
        assert hashlib.sha256((f/name).read_bytes()).hexdigest()==digest,name
def rows(k):
    with (here/(k+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
check(here)
check(here.parent/'sources')
assert hashlib.sha256((here.parent/'N2K_epoch_review.csv').read_bytes()).hexdigest()==(here/'catalog.sha256').read_text('utf8').strip()
for f in ('../sources/crosscheck','tables','review','fits'):
    subprocess.run([sys.executable,'-B',str(here/(f+'.py'))],check=True)
cat=rows('../N2K_epoch_review')
lookup={x['Archive_name']:x for x in cat}
assert len(lookup)==62
for x in cat:
    assert abs(float(x['A_literal_JD'])-float(x['B_trial_JD'])-10000)<1e-8
    assert abs(float(x['Abs_phase_cycles'])-abs((10000/float(x['P_d'])+.5)%1-.5))<1e-8
    if x['Proposed_JD']:assert float(x['Proposed_JD'])==float(x['B_trial_JD'])
assert sum(float(x['Profile_RMS_B_ms'])<float(x['Profile_RMS_A_ms']) for x in cat)==61
assert sum(int(x['Delete_one_B_wins'])==int(x['RV_n']) for x in cat)==59
g=rows('data/ment_ground')
assert sum(float(x['wrong'])>float(x['repaired'])for x in g)==48
q=rows('results/curves_check')
assert len(q)==18 and sum(float(x['B'])>float(x['A'])for x in q)==17
v=rows('data/external')
assert len(v)==16 and sum(int(x['n']) for x in v)==608 and all(float(x['old'])>float(x['new'])for x in v)
service=rows('data/service_audit')
assert len(service)==53 and max(abs(float(x['A_reproduction_ms']))for x in service)<1
t=rows('results/timings')
assert len(t)==43 and sum(abs(float(x['uB']))+float(x['epsilon'])<.5 for x in t)==38
for x in rows('results/gaia18'):
    c=lookup[x['planet']]
    for k,col in [('A','A_literal_JD'),('B','B_trial_JD')]:
        phase=abs(( (float(x['T_out'])-float(c[col]))/float(c['P_d'])+.5)%1-.5)
        assert abs(phase-float(x['d'+k]))<1e-7,(x['planet'],phase,x['d'+k])
m=rows('results/catalog_matches')
assert len(m)==18 and len(set(x['source'] for x in m))==11 and all(abs(float(x['date_diff']))<.01 for x in m)
print('PASS. 62 entries, 49 hosts, 18 curves, 16 spectroscopic tests, 53 ephemerides, 43 transits, 18 constrained solutions.')
