from style_shared import *
fig=make(5.3)
title(.005,.949,'a','Upstream continuation after matching both arms','Difference in detection probability, alternative role minus exclusive role')
a=axis([.214,.716,.6,.128])
s=read('cell_stats.tsv')
for y,(unit,d,label) in enumerate([('cell',2,'Barcode, 2 draws'),('cell',1,'Barcode, 1 draw'),('library',5,'Library, 5 draws')]):
 t=s[(s.unit==unit)&(s.depth==d)&(s.group=='all')]
 for j,(k,c,m) in enumerate([('both',blue,'o'),('upstream_with_start_tag',teal,'s')]):
    v=t[t.measure==k].iloc[0]
    h=y+.133-.266*j
    a.plot([100*v.lo,100*v.hi],[h]*2,color=c,lw=1.6)
    dot(a,100*v.difference,h,c,m,6.3)
 a.text(-1.6,y,label,ha='right',va='center')
 a.text(61,y,f'{v.genes} genes',va='center',color=muted)
a.set(xlim=(0,60),ylim=(-.45,2.45),yticks=[],xlabel='Difference (percentage points)')
fig.legend([Line2D([],[],color=blue,marker='o',ms=4),Line2D([],[],color=teal,marker='s',ms=4)],['All continuations','Start tag required'],ncol=2,loc='upper right',bbox_to_anchor=(1,.974))
x=read('evl_reads.tsv')
x['up']=(x.prior_junctions>0)&(x.start_offset<=-500)
x['local']=(x.prior_junctions==0)&(x.start_offset.abs()<=100)&x.local_tag
q=x[x.up|x.local]
c=q.groupby(['library','cell']).agg(n=('umi','size'),up=('up','sum'),loc=('local','sum'))
c=c[c.n>=2].sort_values(['n','up'],ascending=[False,False])
assert len(c)==46
title(.005,.572,'b','Origins of Evl B molecules sharing a barcode','Each column is one barcode with at least two resolved molecules')
b=axis([.128,.401,.843,.113],None)
for i,v in enumerate(c.itertuples()):
 for k in range(v.n):b.add_patch(Rectangle((i-.438,k+.04),.876,.90,fc=rust if k<v.up else blue))
 if v.up*v.loc:b.add_patch(Rectangle((i-.53,-.115),1.06,v.n+.24,fc='none',ec=ink,lw=.95))
b.set(xlim=(-.6,45.6),ylim=(-.22,5.25),yticks=[.5,2.5,4.5],yticklabels=[1,3,5],xticks=[],ylabel='Molecules')
b.spines['bottom'].set_visible(False)
fig.legend([Rectangle((0,0),1,1,fc=blue),Rectangle((0,0),1,1,fc=rust)],['Local','Upstream'],ncol=2,loc='upper right',bbox_to_anchor=(1,.597))
title(.005,.337,'c','How often would the two origins coincide?','Exact redistribution of resolved labels within each stratum')
a=axis([.128,.094,.544,.157],'y')
d=read('evl_distribution.tsv')
for f,h,color,lab in [('population',-.185,teal,'Library and population'),('depth',.185,plum,'Also match depth')]:
 z=d[(d.analysis=='all')&(d.strata==f)]
 a.bar(z.dual+h,z.probability*100,width=.36,color=color,label=lab)
a.set(xlim=(-.6,17.65),ylim=(0,95),ylabel='Probability (%)',xlabel='Barcodes with both origins',xticks=range(0,18,2),yticks=[0,40,80])
a.axvline(1,lw=.9,ls='--',color=rust)
a.annotate('1 observed',xy=(1,42),xytext=(4.5,50),color=rust,weight='bold',size=8.2,arrowprops=dict(arrowstyle='->',lw=.8,color=rust,connectionstyle='arc3,rad=-.28'))
a.legend(loc='upper left',bbox_to_anchor=(1.03,1.08),handlelength=1)
fig.text(.709,.132,'46 eligible barcodes\n406 resolved singletons',size=8.35,color=muted,linespacing=1.4)
save('cell_check')

