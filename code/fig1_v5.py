"""Figure 1, two-level framed overview (a: question, test cycle, findings; b: zoom into the method). All matrices, maps and plots are real results. Icons: Bioicons."""
import io, contextlib
src=open(__import__('os').path.expandvars('$NANO_ROOT/code/fig_heat_v4.py')).read().split("# ---- Figure: 255 x 255 map")[0].replace("def icon(*a,**k): pass\n","")
with contextlib.redirect_stdout(io.StringIO()): exec(src)
import matplotlib.patheffects as pe
from matplotlib.patches import Circle, Polygon, Rectangle, Wedge
EX=np.load('results4/fig1_example.npz'); BM=pd.read_csv('results4/ml_bench.csv'); BM=BM[(~BM.scrambled)&BM.tag.isna()]; GA=BM.groupby(['model','split','controls']).auc.mean(); KI=pd.read_csv('results4/particle_ion_by_dose.csv'); KI=KI[KI.time>2]
FR,TXT,RD,BU,TE,LV,OR='#b5b5b5','#1d1d1d','#d1543f','#3a6b8c','#5bb5a8','#8d8fc4','#eea02b'; PINK_,LAV,CREAM='#f3b7b0','#cdd0ea','#fbe3bd'
WW,HH=183,200; f=plt.figure(figsize=(WW*MM,HH*MM)); ax=f.add_axes([0,0,1,1]); ax.set_xlim(0,WW); ax.set_ylim(0,HH); ax.axis('off'); tx=[]
def T(x,y,s,z=7.4,c=TXT,**k): t=ax.text(x,y,s,fontsize=z,color=c,ha=k.pop('ha','center'),va=k.pop('va','center'),linespacing=1.1,zorder=k.pop('zorder',9),**k); tx.append(t); return t
def fr(x,y,w,h,lw=1,ec=FR,ls='-',fc='white',z=1): ax.add_patch(Rectangle((x,y),w,h,fc=fc,ec=ec,lw=lw,ls=ls,zorder=z))
def rb(x,y,w,h,fc,ec='none',r=1.4,lw=.9,z=3,ls='-'): ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',fc=fc,ec=ec,lw=lw,zorder=z,ls=ls))
def ar(a,b,c=TXT,lw=1.1,ls='-',rad=0,z=6,hs=2.6): ax.add_patch(FancyArrowPatch(a,b,arrowstyle=f'-|>,head_length={hs},head_width={hs*.6}',lw=lw,color=c,ls=ls,connectionstyle=f'arc3,rad={rad}',shrinkA=0,shrinkB=0,zorder=z))
def elbow(p,c,lw=1.1): ax.plot(*zip(*p[:-1]),color=c,lw=lw,zorder=5,solid_joinstyle='miter'); ar(p[-2],p[-1],c,lw)
def grad(x,y,w,h,c0,c1,vertical=False,clip=None,z=2):
    a0,a1=np.array(mpl.colors.to_rgba(c0)),np.array(mpl.colors.to_rgba(c1)); t=np.linspace(0,1,200)[:,None]; g=a0*(1-t)+a1*t; im=ax.imshow(g[:,None,:] if vertical else g[None,:,:],extent=(x,x+w,y,y+h),aspect='auto',origin='lower',zorder=z,interpolation='bilinear')
    if clip is not None: im.set_clip_path(clip)
    ax.set_xlim(0,WW); ax.set_ylim(0,HH)
def cream(x,y,w=6.5): p=Polygon([(x,y-.9),(x+w*.6,y-.9),(x+w*.6,y-1.9),(x+w,y),(x+w*.6,y+1.9),(x+w*.6,y+.9),(x,y+.9)],transform=ax.transData,fc='none',ec='none'); ax.add_patch(p); grad(x,y-2,w,4,(1,1,1,0),'#f6cf8c',clip=p)
def ins(x,y,w,h,**k): a=f.add_axes([x/WW,y/HH,w/WW,h/HH],zorder=12,**k); a.tick_params(labelsize=7,pad=1,length=1.6,width=.5); [s.set_linewidth(.6) for s in a.spines.values()]; return a
def dots(x,y,cols,n=4,s=2.5,r=.95): [ax.add_patch(Circle((x+(i%n)*s,y-(i//n)*s),r,fc=c,ec='white',lw=.4,zorder=7)) for i,c in enumerate(cols)]
D1,D2='#3a6b8c','#9cc5dd'
# ============================== a
T(1.2,198,'a',12,fontweight='bold',ha='left'); fr(1,115,181,80.5)
fr(3.5,117.5,42,75.5); fr(48,117.5,64,75.5); fr(114.5,117.5,65,75.5)
T(24.5,189.5,'Question',8.6); T(80,189.5,'Shared-control test',8.6); T(147,189.5,'Main results',8.6)
icon(ax,'scientist',(10.5,167.5),23); fr(17.5,154.5,26,29.5,1.2,TXT,z=2)
T(30.5,179,'Do two',7.8); T(30.5,174.8,'nanomaterials',7.8,TE,fontweight='bold'); T(30.5,170.6,'act alike, or only',7.8); T(30.5,166.4,'share the',7.8); T(30.5,162.2,'same control?',7.8,RD,fontweight='bold')
ar((24.5,148),(24.5,153.7)); T(24.5,145,'Public experiments',7.8)
icon(ax,'np',(7.4,136.5),5.4); icon(ax,'np_sharp',(14.4,136.3),6.4); icon(ax,'np',(10.8,129),4.6)
icon(ax,'epi_col',(25,137),5); icon(ax,'macro',(21.6,128.6),6.4); icon(ax,'lung',(28.8,128.6),6.6)
icon(ax,'array',(38.8,137),4); icon(ax,'seq',(38.8,128.8),6.2)
for x,s in ((10.8,'Materials'),(25,'Cells'),(38.8,'Profiles')): T(x,121.6,s,7.3)
# cycle
cx,cy=66,166; nodes={'Pair':(cx,cy+15),'Split':(cx-10.4,cy),'Compare':(cx,cy-15),'Repeat':(cx+10.4,cy)}
for k,(x,y) in nodes.items(): w=15 if k=='Compare' else 10 if k=='Split' else 11.6; rb(x-w/2,y-3,w,6,'white',TXT,1.2,1.1,z=8); T(x,y,k,7.6)
icon(ax,'dish_blue',(cx-.4,cy),4.8); ar((cx-6.5,cy+14),(cx-12,cy+3.6),lw=1.7,rad=.28,hs=3.2); ar((cx-12,cy-3.6),(cx-8,cy-13.6),lw=1.7,rad=.28,hs=3.2); ar((cx+8,cy-13.6),(cx+12,cy-3.6),lw=1.7,rad=.28,hs=3.2); ar((cx+12,cy+3.6),(cx+6.5,cy+14),lw=1.7,rad=.28,hs=3.2)
fan=Polygon([(79,166),(86,186),(86,146)],fc='none',ec='none'); ax.add_patch(fan); grad(79,146,7,40,'#ece8da',(1,1,1,.2),clip=fan)
st=[('Correction','doc',182),('Unseen studies','nn',171),('Real pairs','np',160),('Controls only','dish_blue',149)]
for l,n,y in st: grad(84,y-3,19.6,6,PINK_,'#fdf0ee'); T(93.8,y,l,7); icon(ax,n,(107,y),{'doc':6.2,'nn':5.6,'np':5.6,'dish_blue':3.6}[n])
for y in (152.5,163.5,174.5): ar((93.5,y),(93.5,y+4.1))
fr(50,119.5,60,22.5,1.1,TXT,(0,(3,2)),z=2); ax.plot([86,50],[145.8,142],color=TXT,lw=.8,ls=(0,(3,2)),zorder=2); ax.plot([103,110],[145.8,142],color=TXT,lw=.8,ls=(0,(3,2)),zorder=2)
T(57.5,139,'Controls',7.2); dots(53.8,132,[D1]*8); ar((64,130.6),(68,130.6)); T(75,139,'Groups of 2',7.2)
[(dots(70+6.4*(i%2),134 if i<2 else 127,[c]*2,n=2),T(71.2+6.4*(i%2),(134 if i<2 else 127)-3,l,7)) for i,(c,l) in enumerate(((OR,'a'),(TE,'b'),(D1,'$C_1$'),(D2,'$C_2$')))]; ar((82,130.6),(85.8,130.6))
T(98,139,'Effects of noise',7.2)
for x,k,c,v in ((87.5,'p_bs',RD,EX['N'][0]),(99,'p_bd',BU,EX['N'][1])):
    a=ins(x,124.5,9.6,11.5); i=np.random.default_rng(1).choice(len(EX['p_a']),700,replace=False); l=np.percentile(np.abs(EX['p_a']),99); a.scatter(EX['p_a'][i],EX[k][i],s=1.1,lw=0,color=c,alpha=.55,rasterized=True); a.set_xlim(-l,l); a.set_ylim(-l,l); a.set_xticks([]); a.set_yticks([]); T(x+4.8,122,'r = %.2f'%v,7,c,fontweight='bold')
# findings
def big(x,y,s,c,sub): T(x-.6,y+2.1,s,8.2,c,fontweight='bold'); T(x-.6,y-2.6,sub,7)
rows_y=(176.5,160.5,144.5,128)
for y in rows_y[1:]: ax.plot([116.5,177.5],[y+8.1]*2,color='#e6e6e6',lw=.8,zorder=2)
for d in (-3.2,3.2): icon(ax,'dish_blue',(122+d*.9,rows_y[0]+d*.6),4.2)
icon(ax,'np',(119.5,rows_y[1]+1.5),5.6); icon(ax,'np_sharp',(125.2,rows_y[1]-1.8),6.6); icon(ax,'nn',(122.2,rows_y[2]),8.6); icon(ax,'np',(119.3,rows_y[3]),5.4); T(123.4,rows_y[3],'≈',9)
[ax.add_patch(Circle((126.6+a_,rows_y[3]+b_),.5,fc=RD,ec='none',zorder=7)) for a_,b_ in ((0,0),(1.5,1.4),(-.6,1.8),(1.3,-1.4),(-.7,-1.7))]
for y in rows_y: cream(128.2,y,5.6)
nz=N.groupby('gse')[['g_same','g_disj']].mean()
a=ins(141.5,rows_y[0]-5.2,16,11.6)
for i,(k,c) in enumerate((('g_same',RD),('g_disj',BU))): a.scatter(i+rng.uniform(-.2,.2,len(nz)),nz[k],s=4,lw=0,color=c,alpha=.75); a.plot([i-.32,i+.32],[nz[k].mean()]*2,color=TXT,lw=1.2)
a.set_xticks([]); a.set_xlim(-.6,1.6); a.set_yticks([0,.5]); a.set_ylabel('r',fontsize=7,labelpad=0,style='italic'); big(170,rows_y[0],'%.2f → %.2f'%(nz.g_same.mean(),nz.g_disj.mean()),RD,'no exposure')
a=ins(141.5,rows_y[1]-5.2,16,11.6); [a.plot([0,1],[q.g_same,q.g_disj],color='#c9c9c9',lw=.45) for q in M.itertuples()]; a.plot([0,1],[M.g_same.mean(),M.g_disj.mean()],color=RD,lw=2); a.set_xticks([]); a.set_xlim(-.15,1.15); a.set_yticks([0,.5]); a.set_ylabel('r',fontsize=7,labelpad=0,style='italic'); big(170,rows_y[1],'%.2f → %.2f'%(M.g_same.mean(),M.g_disj.mean()),RD,'real pairs')
a=ins(141.5,rows_y[2]-5.2,16,11.6); bars=[GA['Random forest','random','shared'],GA['Random forest','random','disjoint'],GA['Random forest','series','disjoint']]; a.bar(range(3),[b-.5 for b in bars],bottom=.5,color=[RD,BU,GREY],width=.66); a.plot(2,bars[2],'_',color=TXT,ms=8); a.axhline(.5,color=TXT,lw=.6); a.set_ylim(.47,.78); a.set_xticks([]); a.set_yticks([.5,.7]); a.set_ylabel('AUC',fontsize=7,labelpad=0); big(170,rows_y[2],'%.2f → %.2f'%(bars[0],bars[2]),RD,'unseen studies')
a=ins(141.5,rows_y[3]-4.6,16,11.2); L3=['low','mid','high']
for own,c in ((True,TE),(False,GREY)): a.plot(range(3),[KI[(KI.own==own)&(KI.lev==l)].r.mean() for l in L3],color=c,lw=1.9,marker='o',ms=2.4)
a.set_xticks([0,2]); a.set_xticklabels(['low','high']); a.set_yticks([0,.5]); a.set_ylabel('r',fontsize=7,labelpad=0,style='italic'); a.text(2.05,.3,'other',fontsize=7,color=MID,ha='right'); a.text(1.1,.55,'own',fontsize=7,color=TE,ha='right'); big(170,rows_y[3],'r = %.2f'%KI[KI.own&(KI.lev=='high')].r.mean(),TE,'own ion, high')
# zoom wedge
wd=Polygon([(50,119.3),(110,119.3),(150,108.6),(20,108.6)],fc='none',ec='none'); ax.add_patch(wd); grad(20,108.6,130,10.7,(1,1,1,.1),'#ddd8c6',vertical=True,clip=wd,z=1.5)
# ============================== b
T(1.2,110.8,'b',12,fontweight='bold',ha='left'); fr(1,2,181,106.5)
fr(3.5,67,86,38); T(46.5,102,'Public data',8.4)
icon(ax,'db',(12.5,85.5),13); T(13.6,73.2,'798 series\n18,980 samples',7); T(22.6,85.5,'+',11); icon(ax,'array',(31,90.5),4.4); icon(ax,'seq',(31,81.5),6.8); T(32.5,73.2,'Arrays and\nRNA-seq',7)
ar((38.6,85.5),(42.8,85.5)); rb(43.6,76.5,7.6,18,LAV,r=2.2); T(47.4,85.5,'Label rules',7.2,rotation=90); ar((52,85.5),(56.2,85.5))
for x,y,c,k in ((63,90.5,'#fbd9d6',RD),(73,94,'#dcddf0',LV),(81.5,87.5,'#fdebc8',OR),(70,82.6,'#d6eeea',TE)):
    ax.add_patch(Ellipse((x,y),10.4,7.2,fc=c,ec='none',zorder=3)) if 'Ellipse' in globals() else ax.add_patch(mpl.patches.Ellipse((x,y),10.4,7.2,fc=c,ec='none',zorder=3))
    for j,(o,w) in enumerate(((-.6,5),(0,4),(.5,5))): ax.plot([x-w/2+o,x+w/2+o],[y+1.7-1.7*j]*2,color=k,lw=1.3,zorder=4)
T(72,73.2,'161 series labeled,\n53 tested',7)
T(136.5,102,'Repeated random splits',8.4)
sq=np.random.default_rng(6)
for x,l,k in ((98,'Split 1',0),(118,'Split 2',1),(146,'Split 10',2)):
    p=sq.permutation([D1]*4+[D2]*4); dots(x,91.5,list(p),r=1.05,s=2.7); T(x+4,96.6,l,7.2)
ar((109.5,90.2),(114.8,90.2)); T(135.5,90.2,'· · ·',10); ar((156.5,90.2),(160.5,90.2))
a=ins(168,83.5,11.5,13)
a.bar([0,1],[M.g_same.mean(),M.g_disj.mean()],color=[RD,BU],width=.66); a.set_xticks([]); a.set_yticks([0,.5]); a.set_ylabel('mean r',fontsize=7,labelpad=0)
dots(99,76.5,[D1],r=1.05); T(101.4,76.5,'control half 1',7,ha='left'); dots(123,76.5,[D2],r=1.05); T(125.4,76.5,'control half 2',7,ha='left'); T(171.5,76.5,'53 series',7)
# row 2
T(17.5,61.2,'Expression',8); a=ins(4.8,27,26,29); a.imshow(EX['Z'],cmap='RdBu_r',vmin=-2.2,vmax=2.2,aspect='auto',interpolation='nearest'); a.set_xticks([]); a.set_yticks([]); [a.axvline(v,color='white',lw=1.6) for v in (3.5,7.5,11.5)]
for i,(l,c) in enumerate((('$C_1$',D1),('$C_2$',D2),('A',OR),('B',TE))): ax.add_patch(Rectangle((4.8+6.5*i+.3,25),5.9,1.2,fc=c,ec='none',zorder=5)); T(8.05+6.5*i,22.4,l,7.6)
T(17.5,17.2,'genes × samples',7); ar((32.2,41.5),(36.8,41.5))
T(49.5,61.2,'Two comparisons',8)
for y,c,lab,cols,nm_ in ((39.5,RD,'shared',(0,1),('$A-C_1$','$B-C_1$')),(16.5,BU,'separate',(0,2),('$A-C_1$','$B-C_2$'))):
    rb(38,y,23,18.8,'white',c,1.2,1.3,z=2); v=float(np.percentile(np.abs(EX['E']),95))
    for j,k in enumerate(cols): a=ins(41.2+10.2*j,y+4.8,6.2,12.6); a.imshow(EX['E'][:,[k]],cmap='RdBu_r',vmin=-v,vmax=v,aspect='auto',interpolation='nearest'); a.set_xticks([]); a.set_yticks([]); T(44.3+10.2*j,y+2.3,nm_[j],7)
    T(63.2,y+9.4,lab,7.2,c,rotation=90,fontweight='bold'); ar((65.4,y+9.4),(69.2,y+9.4),c)
T(81,61.2,'Similarity maps',8); k_=order[:150]
for y,m_,c in ((39.5,S,RD),(16.5,Dj,BU)):
    for o in (1.6,.8): fr(71.4+o,y+o-.6,18.2,18.2,.6,FR,z=3)
    a=ins(71.4,y-.6,18.2,18.2); C_=m_[np.ix_(k_,k_)].copy(); np.fill_diagonal(C_,np.nan); a.imshow(C_,cmap=cm_ if 'cm_' in globals() else 'RdBu_r',vmin=-1,vmax=1,aspect='auto',interpolation='nearest'); a.set_xticks([]); a.set_yticks([]); [s.set_color(c) or s.set_linewidth(1.2) or s.set_visible(True) for s in a.spines.values()]
rb(95,31.5,20.5,20,CREAM,r=3); T(105.2,47.6,'Noise rule',7.6,fontweight='bold'); T(105.2,39.6,r'$r=\frac{n_t}{n_t+n_c}$',11.5); 
T(105,25.6,'checked on real\ncontrols',7); T(105,19.6,'r = 0.994',7.6,RD,fontweight='bold')
fr(119,14.5,34.5,43.6,1,MID,(0,(3,2)),z=2); T(136.2,61.2,'Model test',8)
T(125.4,54.6,'Design',7.2); fv=np.array([.9,.2,.6,.1,.75,.35,.5]); [ax.add_patch(Rectangle((123.4,33.6+2.7*i),3.6,2.5,fc=mpl.colormaps['Reds'](.12+.5*v_),ec='white',lw=.4,zorder=5)) for i,v_ in enumerate(fv)]
ar((128.4,43),(132,43)); T(142.6,54.6,'Nested folds',7.2)
for i in range(5):
    for j in range(5): ax.add_patch(Rectangle((133.6+3.6*j,49-3.4*i),3.2,2.8,fc=RD if i==j else LAV,ec='none',zorder=5))
ar((142.6,34.3),(142.6,30.6)); icon(ax,'nn',(136.2,23.6),8.4); T(147.4,23.6,'8 models',7.2); ar((154.2,36.5),(157.6,36.5))
T(169,61.2,'AUC, 8 models',8); a=ins(159.8,27.6,18.6,21,projection='polar'); ms=GA.xs(('random','shared'),level=(1,2)).index.tolist(); th_=np.linspace(0,2*np.pi,8,endpoint=False)
for (s_,c_),c in ((('random','shared'),RD),(('random','disjoint'),BU),(('series','disjoint'),MID)): v=np.array([GA[(q,s_,c_)] for q in ms]); a.plot(np.r_[th_,th_[:1]],np.r_[v,v[:1]],color=c,lw=1.4); a.fill(np.r_[th_,th_[:1]],np.r_[v,v[:1]],color=c,alpha=.12)
a.plot(np.linspace(0,6.3,90),[.5]*90,color=TXT,lw=.6,ls=(0,(2,1.5))); a.set_ylim(.38,.76); a.set_xticks(th_); a.set_xticklabels([]); a.set_yticks([.5,.7]); a.set_yticklabels([]); a.grid(color='#dddddd',lw=.5); a.spines['polar'].set_color('#cccccc')
for y,c,s in ((23.4,RD,'shared'),(20,BU,'separate'),(16.6,MID,'unseen')): ax.plot([159.6,161.8],[y,y],color=c,lw=1.8,zorder=6); T(162.6,y,s,7,ha='left')
# links between rows
elbow([(105.2,73.6),(105.2,52.4)],LV) if False else None
elbow([(136,73.6),(136,66.5),(105.2,66.5),(105.2,52.2)],RD)
elbow([(49.5,16),(49.5,13.4),(136.2,13.4),(136.2,14.4)],RD) if False else (ax.plot([49.5,49.5,116.4,116.4],[16.2,13.6,13.6,36.5],color=LV,lw=1.1,zorder=5),ar((116.4,36.5),(118.8,36.5),LV))
elbow([(102,73.6),(102,64.6),(49.5,64.6),(49.5,63.2)],LV); elbow([(24,66.8),(24,64.6),(17.5,64.6),(17.5,63.2)],LV)
# stage arrows
for x0,x1,c,s,first in ((3.5,36,'#d8d3e8','Data',True),(35,118,'#cfd5ea','Split and compare',False),(117,180,'#cde0ee','Predict',False)):
    ax.add_patch(Polygon([(x0,4),(x1-3,4),(x1,8),(x1-3,12),(x0,12)]+([] if first else [(x0+3,8)]),fc=c,ec='none',zorder=3)); T((x0+x1)/2,8,s,8.2)
f.canvas.draw(); r_=f.canvas.get_renderer(); bb=[t.get_window_extent(r_) for t in tx]; ov=[(tx[i].get_text(),tx[j].get_text()) for i in range(len(bb)) for j in range(i) if bb[i].overlaps(bb[j])]; W_px,H_px=f.bbox.width,f.bbox.height; out=[t.get_text() for t,b in zip(tx,bb) if b.x0<0 or b.x1>W_px or b.y0<0 or b.y1>H_px]
axb=[(a_,a_.get_tightbbox(r_)) for a_ in f.axes if a_ is not ax]; print('text on plots',[(t.get_text()) for t,b in zip(tx,bb) for a_,q in axb if b.overlaps(q)]); print('overlaps',ov,'| outside',out,'| words',sum(len(t.get_text().split()) for t in tx))
for e,dp in (('png',600),('pdf',None)): f.savefig(f'figures4/Figure1_workflow.{e}',dpi=dp,facecolor='white')
f.savefig('figures4/Figure1_workflow_preview.png',dpi=190,facecolor='white')
