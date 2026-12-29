from pathlib import Path
import csv, numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
(root/'figures').mkdir(exist_ok=True)
def rows(i):
    with (root/'data'/('%02d.csv'%i)).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
mpl.rcParams.update({'font.family':'DejaVu Serif','font.size':8.6,'pdf.fonttype':42,'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65})
a=rows(1)
def series(name):
    part=sorted((x for x in a if x['method']==name),key=lambda x:(x['instance'],x['gamma']))
    assert len(set((x['instance'],x['gamma']) for x in part))==len(part)==144
    return np.array([float(x['full_algorithm_seconds']) if x['status']=='2' else np.inf for x in part]),np.array([100*float(x['gap']) for x in part])
u,v=series('cor_witness34'),series('bold_common_sgs')
best=np.minimum(u[0],v[0])
assert np.isfinite(best).sum()==134
fig,ax=plt.subplots(1,2,figsize=(5.9,2.6),layout='constrained')
for (t,g),name,c,ls in [(u,'LBBD','#155689','-'),(v,'BG','#ab4916','--')]:
    valid=np.isfinite(t)
    for j,x,lo,hi in [(0,t[valid]/best[valid],1,32),(1,g,0,50)]:
        assert max(x)<=hi
        p=np.unique(np.r_[lo,x,hi])
        ax[j].step(p,[100*np.sum(x<=z)/144 for z in p],where='post',label=name,color=c,ls=ls,lw=1.45)
        ax[j].set_xlim(lo,hi)
    print(name,valid.sum(),sum(t[valid]==best[valid]),max(g))
ax[0].set_xscale('log',base=2)
ticks=[1,2,4,8,16,32]
ax[0].set_xticks(ticks,[str(x) for x in ticks])
ax[0].set_ylim(0,103)
ax[1].set_ylim(70,102)
for i,(z,title) in enumerate(zip(ax,['(a) Time ratio','(b) Final optimality gap (%)'])):
    z.set_xlabel(title)
    z.set_ylabel('Cases (%)')
    z.grid(color='.89',lw=.5)
    z.set_axisbelow(True)
    z.spines[['right','top']].set_visible(False)
    z.legend(frameon=False,loc='lower right',fontsize=8)
def save(name):
    fig.savefig(root/'figures'/(name+'.pdf'),metadata={'CreationDate':None})
    fig.savefig(root/'figures'/(name+'.png'),dpi=180)
save('cor-profiles')
a=rows(8)
assert len(set((x['instance'],x['gamma']) for x in a))==len(a)==1440
n=np.zeros(48,int)
for x in a:
    assert x['status'] in ('2','9')
    n[int(x['instance'][3:].split('_')[0])-1]+=int(x['status']=='9')
assert sum(n)==60
fig,axes=plt.subplots(1,3,figsize=(5.9,2.22),layout='constrained')
for i,(z,m) in enumerate(zip(axes,n.reshape(3,4,4))):
    z.pcolormesh(m.T,cmap='Blues',vmin=0,vmax=25,edgecolors='#c0cddb',linewidth=.45)
    z.set_aspect('equal')
    z.set_ylim(4,0)
    z.set_title('('+chr(97+i)+') NC = '+str([1.5,1.8,2.1][i]),fontsize=9)
    z.set_xticks(np.arange(4)+.5,['0.25','0.50','0.75','1.00'])
    z.set_yticks(np.arange(4)+.5,['0.2','0.5','0.7','1.0'])
    z.set_xlabel('RF')
    z.tick_params(length=0,pad=3,labelsize=8.2)
    for (x,y),v in np.ndenumerate(m):
        z.text(x+.5,y+.5,str(v),ha='center',va='center',color='white' if v>13 else '#172a3b' if v else '#596776')
axes[0].set_ylabel('RS')
save('cor-groups')
