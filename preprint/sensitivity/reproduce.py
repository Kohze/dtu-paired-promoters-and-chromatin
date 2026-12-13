from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)
counts=read('longread_junction_origin_counts.tsv.gz')
g=counts.query('arm in ["a","b"]').groupby(['pair','arm','origin']).molecules.sum().unstack(fill_value=0)
g['total']=g.sum(axis=1)
g=g.join(read('m39_frozen_arm_specificity.tsv.gz').query('side=="first"').set_index(['pair','arm'])).query('total>=20 and mapped and other_gene==0').copy()
g['role']=np.where(g.internal_or_opposite_role>0,'alternative','exclusive')
g['continued']=g.upstream_continuation+g.upstream_with_start_tag
assert len(g)==1495
r=[]
for n in [1,2,5,10,15,20]:
 for col in ['continued','upstream_with_start_tag']:
    g['p']=hypergeom.sf(0,g.total,g[col],n)
    p=g.reset_index().pivot_table(index='pair',columns='role',values='p').dropna()
    assert len(p)==73
    for scope,df in [('all',g.groupby('role').p.mean()),('paired',p.mean())]:
        r.append([n,col,scope,df.alternative,df.exclusive])
    if n==20 and col=='continued':
        save(p.reset_index(),'02_pairs')
z=pd.DataFrame(r,columns=['n','rule','set','alternative','exclusive'])
save(z,'02_promoter');print(z.query('n in [1,20]').round(4))

from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['Detecting an upstream continuation','Within the same gene'],[[.08,.2,.36,.57],[.59,.2,.375,.57]])
g=file('02_promoter');sub(a1,'Detection probability (%)  •  1,495 arms')
for role,c,symbol,lab in [('alternative',teal,'o','Alternative role'),('exclusive',coral,'s','Exclusive role')]:
 x=g.query('set=="all" and rule=="continued"')
 a1.plot(x.n,x[role]*100,color=c,marker=symbol,ms=4,label=lab)
 a1.text(20.8,100*x[role].iloc[-1],f'{100*x[role].iloc[-1]:.1f}',color=c,weight='bold',va='center')
a1.set(xticks=[1,5,10,15,20],xlim=(0,24),ylim=(-1,60),xlabel='Molecules sampled per arm')
a1.legend(loc='upper left',ncol=2,borderaxespad=.12)
p=file('02_pairs');v=np.sort((p.alternative-p.exclusive)*100);sub(a2,'Alternative minus exclusive at 20 draws (points)')
a2.axhline(0,lw=.75,color=gray);a2.vlines(np.arange(1,74),0,v,color=np.where(v<0,coral,teal),lw=1.2)
a2.scatter(np.arange(1,74),v,color=np.where(v<0,coral,np.where(v>0,teal,gray)),s=4)
a2.set(xlim=(0,74),xticks=[1,20,40,60,73],ylim=(-15,108),xlabel='Gene rank')
a2.text(3,92,'57 higher',weight='bold');a2.text(3,78,'15 tied, 1 lower',color=gray);a2.text(3,65,'Minimum  −0.09',color=gray,size=7.8)
end(2)
