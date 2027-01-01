"""Read numerical paths from Ment et al. arXiv:1809.01228. No figure images are distributed."""
from pathlib import Path
import numpy as np
import csv,sys,hashlib,json
def digitize(src,d):
    import pdfplumber
    recorded='a49d52320ee043fa503bfeb11089313627c27823c20d2a549f4d12b7beb433f0'
    assert hashlib.sha256(src.read_bytes()).hexdigest()==recorded
    with (d/'author_figures.csv').open(encoding='utf-8-sig') as f: ref=list(csv.DictReader(f))
    with pdfplumber.open(src) as pdf, (d/'curves.csv').open('w',encoding='utf8',newline='')as file:
        wr=csv.writer(file);wr.writerow(['page','JD_minus_2440000','y_up'])
        for s in ref:
            page=pdf.pages[int(s['page'])-1]
            labs=[int(w['text'][-5:]) for w in page.extract_words() if w['top']<355 and len(w['text'])>=5 and w['text'][-5:].isdigit() and 12000<int(w['text'][-5:])<19000]
            lower,upper=[x for x in page.lines if x['width']>160][:2]
            left,right=lower['x0'],lower['x1']
            assert (labs[0],labs[-1])==(int(s['x0']),int(s['x1']))
            top=[k for k in page.curves if k['top']>upper['top']-1 and k['bottom']<lower['top']+1]
            model,=[k for k in top if str(k['stroking_color']).startswith('(0.867') and len(k['pts'])>=30]
            x,y=np.array(model['pts']).T
            t=labs[0]+(x-left)*((labs[-1]-labs[0])/(right-left))
            assert len(t)==int(s['n_axes'])
            for time,height in zip(t,-y):wr.writerow([s['page'],time,height])
    print('Calibrated paths:',len(ref))
if __name__=='__main__':digitize(Path(sys.argv[1]),Path(__file__).resolve().parent.parent/'data')
