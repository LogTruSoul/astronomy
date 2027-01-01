"""Vector figures from the replays. Times follow the native units of each series."""
from orbits import *
from verify import first_test
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
font=fm.findfont('DejaVu Sans')
fm.fontManager.addfont(font)
A='#b34d22';B='#006d6b';C='#4d5296';G='#53687a';K='#192e43';light='#e2e9eb'
mpl.rcParams.update({'pdf.fonttype':42,'font.family':[fm.FontProperties(fname=font).get_name(),'DejaVu Sans'],'axes.unicode_minus':False,'mathtext.fontset':'stix','font.size':9.8,'axes.labelsize':10.3,'axes.titlesize':10.7,'axes.titlepad':7,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#97a9b3','axes.labelcolor':K,'text.color':K,'xtick.color':G,'ytick.color':G,'xtick.labelsize':9.2,'ytick.labelsize':9.2,'xtick.major.size':3,'ytick.major.size':3,'axes.linewidth':.68,'axes.axisbelow':True,'legend.frameon':False,'legend.fontsize':9.3,'grid.color':light,'grid.linewidth':.6,'lines.linewidth':1.48})
def end(f,k):
    f.savefig(out/f'figures_en/f{k}.pdf',bbox_inches='tight',pad_inches=.055,dpi=320)
    plt.close(f)
def label(a,t):
    a.set_title(t,loc='left',fontweight='normal')
def f1():
    series,det,s=first_test()
    f,ax=plt.subplots(2,1,figsize=(7.5,3.72),sharex=True,sharey=True,gridspec_kw={'hspace':.43},layout='none')
    for k,(t,v,e,pred)in enumerate(series):
        a=ax[k];a.set(xlim=(12840,16800),ylim=(-60,45),yticks=[-40,-20,0,20,40]);a.grid(axis='y')
        grid=np.linspace(12800,16850,1800)
        for u,shift in enumerate([10000,0]):
            z=pred[u][0]-rp.velocity(s,t[0],shift)
            a.plot(grid,[rp.velocity(s,q,shift)+z for q in grid],c=[A,B][u],ls=['--','-'][u],label=[r'Header epoch',r'Corrected epoch'][u])
        a.errorbar(t,v,yerr=e,fmt='o',ms=4.1,mec='white',mew=.52,c=K,ecolor=G,elinewidth=.8,capsize=1.4,zorder=4,label='Data')
        if not k:
            a.scatter(t[4],v[4],s=92,edgecolor=K,facecolors='none',zorder=6,lw=.9)
            a.annotate('JD 2453480.816',xy=(t[4]+25,v[4]+7),xytext=(t[4]+390,30),fontsize=8.6,arrowprops={'arrowstyle':'-','lw':.7,'color':K})
        label(a,['(a)  Keck / HIRES     N = 7','(b)  Smith / Tull     N = 65'][k])
    ax[0].legend(ncol=3,bbox_to_anchor=(1.02,1.005),loc='lower right',borderaxespad=0,columnspacing=1.2)
    ax[1].set_xticks(np.arange(13000,16501,500));ax[1].set_xlabel(r'JD $-\,$2440000 (days)')
    f.text(.011,.5,r'Stellar RV (m s$^{-1}$)',va='center',rotation=90,fontsize=10.8)
    end(f,1)
def f2():
    f,(a,b)=plt.subplots(1,2,figsize=(7.6,3.45),gridspec_kw={'width_ratios':[.98,1.18]});f.subplots_adjust(wspace=.39)
    tab={x['name']:dict(host_rms_A=x['wrong'],host_rms_B=x['repaired']) for x in records('ment_ground')}
    a.set(xscale='log',yscale='log',xlim=(1.35,4000),ylim=(1.35,4000));a.set_aspect('equal')
    x=np.geomspace(1.3,4000);a.fill_between(x,1,x,color='#eff7f6');a.plot(x,x,c=G,lw=1);a.plot(x,x/2,c=G,ls=':',lw=1.2)
    for h,row in tab.items():
        x,y=map(float,(row['host_rms_A'],row['host_rms_B']))
        a.scatter(x,y,s=24,c=B if x>y else A,edgecolor='white',lw=.55,marker='o' if x>y else 'D',zorder=4)
    a.annotate('HD 207832',xy=(13.74,29.82),xytext=(2,405),color=A,arrowprops={'arrowstyle':'-','color':A,'lw':.7},fontsize=8.9)
    for axis in [a.xaxis,a.yaxis]:
        axis.set_ticks([2,10,100,1000]);axis.set_ticklabels(['2','10','100','1000']);axis.set_minor_locator(mpl.ticker.NullLocator())
    a.set_xlabel(r'Header RMS (m s$^{-1}$)');a.set_ylabel(r'Corrected RMS (m s$^{-1}$)')
    label(a,'(a)  Fixed M18 trends')
    raw=np.loadtxt(D/'scan_new.csv.gz',delimiter=',',skiprows=1)
    x=raw[:,0]/1000;y=np.exp(raw[:,1]);q=y[:-1].reshape(-1,100);xx=x[:-1].reshape(-1,100).mean(axis=1)
    b.fill_between(xx,q.min(1),q.max(1),color='#b6cbd6',lw=.6);b.plot(xx,np.median(q,axis=1),c=G,lw=.65)
    b.set(xlim=(-20,20),xticks=np.arange(-20,21,10),ylim=(0,2.1),yticks=[0,.5,1,1.5,2])
    b.grid(axis='y');b.set_ylabel(r'$S(\delta)$');b.set_xlabel(r'Common offset $\delta$ ($10^3$ days)')
    for i,c,xy,msg in [(20000,B,(-16,.45),'Corrected  0.159'),(30000,A,(-3,1.94),'Header  1.595')]:
        b.scatter(x[i],y[i],c=c,s=31,zorder=4)
        b.annotate(msg,xy=(x[i],y[i]),xytext=xy,color=c,arrowprops={'arrowstyle':'-','color':c,'lw':.7})
    label(b,'(b)  Linear trends only')
    ins=b.inset_axes([.635,.075,.337,.277],zorder=6)
    ins.patch.set_facecolor('white')
    ins.plot(raw[19998:20003,0],y[19998:20003],marker='o',ms=3,c=B,lw=1.1)
    ins.set(xlim=(-2.28,2.28),ylim=(.11,.4),xticks=[-2,0,2],yticks=[.16,.36])
    ins.tick_params(labelsize=7,pad=1,length=2);ins.set_title('Central ±2 days',fontsize=7.6,pad=1.8)
    end(f,2)
def f3():
    f,(a,b)=plt.subplots(1,2,figsize=(8.25,3.22));f.subplots_adjust(wspace=.35)
    path=np.loadtxt(d/'curves.csv',delimiter=',',skiprows=1)
    _,t,y=path[path[:,0]==24].T
    norm=lambda x:(x-x.mean())/x.std()
    name,P,e,amp,w,T,s=orbits['HD 148284'][0]
    phase=((t-T)/P+.5)%1-.5;u=np.linspace(-.5,.5,600)
    for sh,c,l,key in [(10000,A,'--','Header'),(0,B,'-','Corrected')]:
        z=velocity(t,P,e,amp,w,T+sh)
        a.plot(u,(velocity(T+P*u,P,e,amp,w,T+sh)-z.mean())/z.std(),color=c,ls=l,label=key)
    a.scatter(phase,norm(y),s=5,c=K,alpha=.56,marker='.',zorder=5,label='M18 curve')
    a.set(ylabel='Normalized RV',xlabel='Phase from corrected epoch (cycles)');label(a,'(a)  HD 148284 b')
    et=list(csv.DictReader((D/'exception.csv').open(encoding='utf-8-sig')))
    Tref=float(et[0]['T0']);t,v,err=np.loadtxt(D/'rv64.csv',skiprows=1,delimiter=',').T
    name,P,e,amp,w,T,s=orbits['HD 207832'][0]
    b.errorbar(((t-Tref)/P+.5)%1-.5,v,err,fmt='o',c=K,mec='white',mew=.46,ms=3.8,ecolor='#9aa6ad',elinewidth=.68,zorder=2)
    for tp,c,l,key in [(T+10000,A,'--','Header'),(T,B,'-.' ,'Corrected'),(Tref,C,'-','Fig. 41')]:
        dc=np.mean(v-velocity(t,P,e,amp,w,tp))
        b.plot(u,velocity(Tref+P*u,P,e,amp,w,tp,dc),c=c,ls=l,label=key,zorder=4)
    label(b,'(b)  HD 207832 b');b.set(ylabel=r'RV (m s$^{-1}$)',xlabel='Phase from Fig. 41 epoch (cycles)')
    for k in [a,b]:
        k.set(xlim=(-.5,.5),xticks=[-.5,-.25,0,.25,.5]);k.grid(axis='y')
        k.legend(loc='upper center',bbox_to_anchor=(.48,-.23),ncol=3,columnspacing=.91,handletextpad=.3,fontsize=9.6,handlelength=1.7)
    end(f,3)
def f4():
    f,(a,b)=plt.subplots(2,1,figsize=(8.3,4.25),sharex=True,gridspec_kw={'height_ratios':[1,1.16],'hspace':.15})
    rows=list(csv.DictReader((D/'timings.csv').open(encoding='utf-8-sig')))
    xx=np.arange(1,len(rows)+1)
    start=1
    for j,n in enumerate(dict.fromkeys(r['planet']for r in rows)):
        stop=start+sum(x['planet']==n for x in rows)
        for ax in (a,b):
            if j%2:ax.axvspan(start-.5,stop-.5,color='#f2f5f7',zorder=-3)
            if j:ax.axvline(start-.5,c='#b3c2ca',lw=.68)
        a.text((start+stop-1)*.5,1.09,n,ha='center',transform=a.get_xaxis_transform(),fontsize=9.9)
        start=stop
    for ax,letter,c in [(a,'A',A),(b,'B',B)]:
        y=np.array([float(s['u'+letter])for s in rows]);u=np.array([float(s['epsilon'])for s in rows])
        ax.errorbar(xx,y,yerr=u,fmt='o' if ax==b else 'D',ms=4.25,ecolor=c,elinewidth=.98,mew=.42,mec='white',c=c,capsize=1.35,zorder=4)
        ax.set_ylabel('Header  $u_A$' if letter=='A' else 'Corrected  $u_B$');ax.grid(axis='y');ax.axhline(0,color=G,lw=.8);ax.set_xlim(.4,43.6)
    a.set_yscale('symlog',linthresh=1.);a.set_ylim(-40,113);a.set_yticks([-10,-1,0,1,10,50]);a.set_yticklabels(['−10','−1','0','1','10','50'])
    for s in [-1,1]:a.axhline(s,ls=':',c=K,lw=.92)
    b.axhspan(-.5,.5,fc='#e3f4ef',zorder=-2);b.set(ylim=(-1.69,.8),yticks=[-1.5,-1,-.5,0,.5])
    b.set_xticks([1,5,10,15,20,24,29,35,40,43]);b.set_xlabel('Event index (chronological within each system)')
    for v in [-.5,.5]:b.axhline(v,c=B,lw=.8,ls=':')
    end(f,4)
def f5():
    f,(a,b)=plt.subplots(1,2,figsize=(8.3,5.05),sharey=True,gridspec_kw={'width_ratios':[1,1.05]});f.subplots_adjust(wspace=.075)
    rows=sorted(csv.DictReader((D/'gaia18.csv').open(encoding='utf-8-sig')),key=lambda z:(int(z['planet'].split()[1]),z['model']))
    order={'':'O','Acceleration':'Q','Jerk':'J','Multiple':'M'};labs=[]
    for j,s in enumerate(rows):
        labs.append(s['planet']+'   '+order[s['model'][18:-16]])
        lo,hi=float(s['dA']),float(s['dB'])
        a.plot([lo,hi],[j,j],color='#9cafb9',lw=.85,zorder=0)
        for x,c,m in [(lo,A,'o'),(hi,B,'D')]:a.scatter(x,j,c=c,marker=m,s=23)
        for dy,k,c,m in [(-.135,'equal',B,'o'),(.135,'flex',C,'s')]:
            b.plot([1,float(s[k])],[j+dy]*2,c=c,lw=.84,alpha=.75)
            b.scatter(float(s[k]),j+dy,c=c,s=20,marker=m,zorder=4)
        if j and rows[j-1]['planet']!=s['planet']:
            for ax in (a,b):ax.axhline(j-.5,c=light,lw=.7,zorder=-1)
    a.set(yticks=range(18),yticklabels=labs,ylim=(17.5,-.55),xlim=(-.023,.515),xticks=[0,.1,.2,.3,.4,.5],xlabel='Phase distance (cycles)')
    b.set(xlim=(.65,7.8),xticks=range(1,8),xlabel='RMS ratio (output / reference)')
    a.tick_params(axis='y',length=0,pad=6);b.tick_params(axis='y',length=0)
    b.axvline(1,c=K,lw=.85);b.axvline(2,c=G,lw=1,ls='--')
    for ax,items in [(a,[(A,'o','Header epoch'),(B,'D','Corrected epoch')]),(b,[(B,'o','Held out'),(C,'s','In sample')])]:
        ax.legend(handles=[Line2D([],[],marker=m,ls='none',c=c,label=s,ms=5.5)for c,m,s in items],loc='lower center',bbox_to_anchor=(.49,.992),ncol=2,columnspacing=1.4,handletextpad=.18)
    end(f,5)
def f6():
    rows=list(csv.DictReader((D/'noise_modes.csv').open(encoding='utf-8-sig')))
    f,(a,b)=plt.subplots(1,2,figsize=(8.46,3.45),gridspec_kw={'width_ratios':[1,1.2]});f.subplots_adjust(wspace=.36)
    xx=np.arange(1,47)
    for mode,c,marker,tag in [('independent',B,'o','Independent'),('shared',C,'s','Shared')]:
        q=np.array([float(r['Q'])for r in rows if r['mode']==mode]).reshape(-1,5)
        diff=q[:,2]-q[:,1]
        a.axhline(diff[0],c=c,ls='--',lw=1)
        a.scatter(xx,diff[1:],s=13,c=c,marker=marker,zorder=3,label=tag)
    a.grid(axis='y')
    a.legend(loc='center',ncol=2,handletextpad=.18,columnspacing=.8,fontsize=8.4)


    a.set(xlim=(0,47),ylim=(7,53),yticks=[10,20,30,40,50],xticks=[1,10,20,30,40,46],xlabel='Omitted transit',ylabel=r'$Q_B-Q_A$')
    label(a,'(a)  Influence of each transit')
    with np.load(d/'posterior.npz')as s:
        v=np.concatenate([s[k]for k in s.files if k.startswith('base_8_') and 'lnZ'not in k])
    m,i=v.T
    from matplotlib.colors import LinearSegmentedColormap as cmap
    z=b.hexbin(i,m,gridsize=37,mincnt=1,cmap=cmap.from_list('mc',['#dbe9eb','#178679','#173956']),extent=[140,172,1.5,8.8],bins='log',rasterized=True)
    assert int(z.get_array().sum())==len(m)==40960
    cb=f.colorbar(z,ax=b,pad=.035,fraction=.055,aspect=22)
    cb.ax.tick_params(labelsize=8);cb.ax.set_title('Count',fontsize=8,pad=4)
    x=np.linspace(140,172,330)
    b.plot(x,1.34/np.sin(x*np.pi/180),ls='--',lw=1.3,c=A)
    label(b,'(b)  One-companion posterior')
    b.set(xlim=(139.5,172.5),ylim=(1.45,8.85),xticks=[140,150,160,170],xlabel=r'Inclination $i$ (deg)',ylabel=r'Mass $m_p$ ($M_{\rm Jup}$)')
    end(f,6)
if __name__=='__main__':
    import sys
    (out/'figures_en').mkdir(exist_ok=True)
    (out/'figures_zh').mkdir(exist_ok=True)
    which=sys.argv[1:] or ['1','2','3','4','5','6']
    if '3' in which:curves()
    for k in which:globals()['f'+str(int(k))]()
