"""Check the three manuscript sources. Uses only Python 3 standard library."""
from pathlib import Path
import re,sys,hashlib
root=Path(__file__).resolve().parent
def read(f):return (root/f).read_text('utf-8-sig')
def manifest():
    for row in read('SHA256SUMS').splitlines():
        digest,name=row.split('  ',1)
        assert digest==hashlib.sha256((root/name).read_bytes()).hexdigest(), name
    print('SHA-256 PASS')
def tables(data,zh):
    tag=r'\\tabtitle\{tab(\w+)\}' if zh else r'\\label\{tab:(\w+)\}'
    end=r'\\end\{tabbox\}' if zh else r'\\bottomrule'
    blocks=re.findall(tag+r'.*?\\midrule\s*(.*?)'+end,data,re.S)
    return {key:[[x.strip()for x in line.split('\\\\')[0].split('&')]for line in body.strip().splitlines()if '&' in line]for key,body in blocks}
def vals(c):
    return re.findall(r'[+-]?[0-9]+(?:\.[0-9]+)?',c.replace("M18",""))
def check():
    md=read('zh/N2K.md')
    zh=read('zh/N2K.tex')
    en=read('en/N2K.tex')
    C=tables(zh,True)
    E=tables(en,False)
    M={}
    for b in md.split('**表 ')[1:]:
        k=b.split('**')[0]
        M[k]=[list(map(str.strip,t[1:-1].split('|')))for t in b.splitlines()if t.startswith('|')][2:]
    assert len(C)==11 and C.keys()==M.keys()==E.keys()
    assert sum(map(len,M.values()))==59
    for k in C:
        assert len(M[k])==len(C[k])==len(E[k]),k
        for i,(m,c,e) in enumerate(zip(M[k],C[k],E[k])):
            assert len(m)==len(c)==len(e),(k,i)
            for j,(x,y,z) in enumerate(zip(m,c,e)):
                assert vals(x)==vals(y)==vals(z),(k,i,j,x,y,z)
        print('Table',k,len(C[k]),'rows PASS')
    labels=[str(i)for i in range(1,23)]+['C1','D1']
    assert re.findall(r'\\tag\{(\w+)\}',md)==labels
    for text in [zh,en]:
        assert re.findall(r'\\label\{eq:(\w+)\}',text)==labels
    for text in (zh,en,md):
        assert '4.847' in text and '4.848' not in text
        for value in ('4.914','4.97','3.50','6.65','0.000029','0.033801','0.289729','0.480555','2440000','2450000'):
            assert value in text,value
    links=set(re.findall(r'\]\((https://[^)]+)\)',md))
    assert len(links)==39 and all(i in zh and i in en for i in links)
    assert en.count(r'\bibitem[')==zh.count(r'\paperref{')==md.count('<a id="bib-')==19
    for lang in ['zh','en']:
        assert all((root/lang/'figures'/('f%d.pdf'%i)).is_file()for i in range(1,7))
    print('PASS. 11 tables / 59 rows. Matching numeric tokens by cell, including signs.')
    print('PASS. 24 equation identifiers, 19 references, 39 URL targets, 6 figures per edition.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    if '--manifest' in sys.argv:manifest()
    check()
