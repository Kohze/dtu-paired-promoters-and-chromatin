from style_shared import *
fig=make(6.32)
title(.005,.962,'a','Two ways to reach the same Evl junction','Plus strand, chromosome 12. Boxes show retained sequence. Introns are compressed.')
a=fig.add_axes([.013,.692,.972,.196]);a.set(xlim=(0,100),ylim=(0,3.55));a.set_axis_off()
def box(x,r,y,color,label):
 a.add_patch(Rectangle((x,y-.235),r-x,.47,color=color,lw=0))
 a.text((x+r)/2,y,label,ha='center',va='center',color='white',weight='bold',size=8.1)
def join(x,r,y,label,col):
 a.plot([x,(x+r)/2,r],[y,y+.49,y],lw=1.3,color=col)
 a.text((x+r)/2,y+.46,' '+label+' ',va='center',ha='center',color=col,bbox=dict(fc='white',ec='none',pad=.2),weight='bold')
for i,name in enumerate(['Direct','Upstream splice','Continuous']):
 y=2.84-i*1.14
 a.text(.5,y,name,va='center',weight='bold')
 box(81,99,y,ink,'Common exon')
 if i!=2:box(23,35,y,blue,'Exon A')
 if i==0:join(35,81,y,'A',blue);continue
 box(54,68,y,teal,'101 nt')
 join(68,81,y,'B',teal)
 if i==1:join(35,54,y,'U',rust)
 else:
    box(39,54,y,plum,'Flank')
    a.plot([54,54],[y-.32,y+.32],lw=1.2,color=ink)
    a.text(54,y+.42,'C',ha='center',color=plum,weight='bold')
title(.005,.645,'b','Fetal reads spanning B','One dot per qualifying PacBio read')
u=read('evl_prenatal.tsv').query('target_anchor>=10')
a=axis([.115,.375,.348,.172],None)
a.set(xlim=(-1,17),ylim=(-.7,3.75),yticks=[],xticks=[])
for spine in a.spines.values():spine.set_visible(False)
labels=['U','C','Other']
for i,r in enumerate(['SRR29089093','SRR29089092']):
 data=u[u.run==r]
 y=3-2.27*i
 a.text(-1.3,y-.4,['E14.5','E18.5'][i],ha='right',va='center',weight='bold')
 for j,(route,col,mk) in enumerate([('upstream',rust,'o'),('continuous',plum,'s'),('other',muted,'D')]):
    n=sum(data.route==route)
    dot(a,np.arange(n),np.full(n,y-j*.545),col,mk,5.9)
    a.text(16.95,y-j*.545,str(n),ha='right',va='center',color=col,weight='bold')
a.legend(handles=[Line2D([],[],marker=m,color=c,ls='none',label=l,ms=5) for c,m,l in zip([rust,plum,muted],'osD',labels)],ncol=3,loc='lower center',bbox_to_anchor=(.47,.964))
title(.512,.645,'c','Transfer of junction roles','Mean upstream fraction across paired arms (%)')
a=axis([.688,.38,.258,.17])
v=read('depth_check.tsv')
for y,(run,group,name) in enumerate([('SRR29089092','depth5','≥5 each'),('SRR29089092','all','E18.5'),('SRR29089093','depth5','≥5 each'),('SRR29089093','all','E14.5')]):
 h=v[(v.run==run)&(v.group==group)].iloc[0]
 x,r=100*h.exclusive,100*h.alternative
 a.plot([x,r],[y,y],color=muted,lw=1)
 dot(a,x,y,blue,'s',6);dot(a,r,y,rust,'o',6)
 a.text(-.06,y,name+f'  ({int(h.genes)})',transform=a.get_yaxis_transform(),ha='right',va='center',size=8.2)
 a.text(r+1.6,y,f'{r:.1f}',va='center',size=7.6,color=rust)
a.set(xlim=(-2,46),ylim=(-.45,3.5),yticks=[],xticks=[0,10,20,30,40])
a.legend(handles=[Line2D([],[],marker=m,color=c,ls='none',label=l,ms=5) for c,m,l in [(blue,'s','Exclusive'),(rust,'o','Alternative')]],ncol=2,loc='lower center',bbox_to_anchor=(.34,.99))
title(.005,.287,'d','Telencephalon fragments by age','Each point is one animal. Horizontal bars give the mean of six animals per age.')
z=read('short_counts.tsv').query('anchor==10').sort_values(['age','sex','run'])
for j,(num,other,hi,ticks,col) in enumerate([('B','A',12,[0,4,8,12],teal),('C','A',9,[0,3,6,9],plum),('U','A',6,[0,2,4,6],rust),('C','U',100,[0,50,100],blue)]):
 a=axis([.062+.246*j,.059,.178,.14],'y')
 for l,age in enumerate([11.5,14.5]):
    g=z[z.age==age]
    f=100*g[num]/(g[num]+g[other])
    assert len(f)==6 and f.max()<=hi
    a.plot([l-.355,l+.355],[f.mean()]*2,color=ink,lw=1.6)
    for k,mk in enumerate(['o','^']):
        dot(a,l+np.linspace(-.28,.28,6)[3*k:3*k+3],f.values[3*k:3*k+3],col,mk,5.9)
 a.set(xlim=(-.48,1.48),ylim=(-hi*.06,1.07*hi),xticks=[0,1],xticklabels=['E11.5','E14.5'],yticks=ticks)
 a.tick_params(labelsize=7.85)
 a.set_title(f'{num} / ({num} + {other})  (%)',color=col,size=8.35,weight='bold',pad=3)
save('prenatal')
