"""ACS TOC graphic, 90 x 40 mm. All artwork is drawn here from scratch (no third-party icons). Lower panel: real per-series similarity, 53 series."""
import io, contextlib
src=open(__import__('os').path.expandvars('$NANO_ROOT/code/figs_v4.py')).read().split("# ---------------- Figure 1")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
from matplotlib.patches import Circle, Polygon, PathPatch
from matplotlib.path import Path
from scipy.stats import gaussian_kde
W_,H_=90,40; RD,BU,TX='#cf4f3b','#2f6690','#22262b'; AM,TE=('#f6c453','#c77f12'),('#63c7b2','#1f8473')
f=plt.figure(figsize=(W_*MM,H_*MM)); ax=f.add_axes([0,0,1,1]); ax.set_xlim(0,W_); ax.set_ylim(0,H_); ax.axis('off'); tx=[]
def T(x,y,s,z,c=TX,**k): t=ax.text(x,y,s,fontsize=z,color=c,ha=k.pop('ha','center'),va='center',zorder=20,**k); tx.append(t)
def glow(x0,x1,y0,y1,clip,c0,c1,z,ctr=(.42,.6)):
    g=np.linspace(0,1,160); X,Y=np.meshgrid(g,g); r=np.clip(np.hypot(X-ctr[0],Y-ctr[1])/.75,0,1)[...,None]
    im=ax.imshow(np.array(mpl.colors.to_rgb(c0))*(1-r)+np.array(mpl.colors.to_rgb(c1))*r,extent=(x0,x1,y0,y1),origin='lower',aspect='auto',zorder=z,interpolation='bilinear'); im.set_clip_path(clip); ax.set_xlim(0,W_); ax.set_ylim(0,H_)
def blob(x,y,r,q,amp=.1):
    t=np.linspace(0,2*np.pi,140); rr=1+sum(q.normal(0,amp/k)*np.cos(k*t+q.uniform(0,6.28)) for k in (2,3,4)); a=q.uniform(0,3.1); u,v=r*1.1*rr*np.cos(t),r*.92*rr*np.sin(t)
    return np.c_[x+u*np.cos(a)-v*np.sin(a),y+u*np.sin(a)+v*np.cos(a)]
def cell(x,y,r,q,clip):
    xy=blob(x,y,r,q); p=Polygon(xy,fc='none',ec='#c9748a',lw=.45,zorder=6); ax.add_patch(p); p.set_clip_path(clip); pc=Polygon(xy,fc='none',ec='none'); ax.add_patch(pc); glow(*[xy[:,0].min(),xy[:,0].max(),xy[:,1].min(),xy[:,1].max()],pc,'#fde9ec','#f0aebb',5)
    n=blob(x+q.normal(0,.1),y+q.normal(0,.1),r*.42,q,.06); pn=Polygon(n,fc='none',ec='#4d3b80',lw=.3,zorder=8); ax.add_patch(pn); glow(n[:,0].min(),n[:,0].max(),n[:,1].min(),n[:,1].max(),pn,'#a493d6','#6753a3',7); ax.add_patch(Circle((x+.12*r,y-.06*r),r*.1,fc='#4d3b80',ec='none',zorder=9))
def particle(x,y,r,col,spiky):
    if spiky: t=np.linspace(0,2*np.pi,21)[:-1]; rr=np.where(np.arange(20)%2,r*.72,r*1.25); p=Polygon(np.c_[x+rr*np.cos(t),y+rr*np.sin(t)],fc=col[0],ec=col[1],lw=.35,zorder=12)
    else: p=Circle((x,y),r,fc=col[0],ec=col[1],lw=.35,zorder=12)
    ax.add_patch(p); ax.add_patch(Circle((x-.28*r,y+.3*r),r*.24,fc='white',ec='none',alpha=.85,zorder=13))
CP=[(-1.9,1.75),(1.85,1.7),(-2.0,-1.7),(1.8,-1.85)]; PP=[(0,2.9),(-.05,.1),(3.2,0),(-3.3,.1),(.05,-3.0),(-1.15,.55),(2.6,2.75),(-2.8,-2.9),(1.0,-.9)]
def view(x,y,seed,ring,col=None,spiky=False,R=4.7):
    ax.add_patch(Circle((x,y),R+.55,fc='white',ec='none',zorder=3)); c=Circle((x,y),R,fc='#eef6fa',ec=ring,lw=1.25,zorder=4); ax.add_patch(c); clip=Circle((x,y),R-.12,fc='none',ec='none'); ax.add_patch(clip); q=np.random.default_rng(seed)
    for dx,dy in CP: cell(x+dx+q.normal(0,.1),y+dy+q.normal(0,.1),1.62,q,clip)
    if col: [particle(x+dx,y+dy,.5,col,spiky) for dx,dy in PP]
def ribbon(a,b,c,w=1.5):
    m=(a[0]+b[0])/2; P0=lambda o:[(a[0],a[1]+o),(m,a[1]+o),(m,b[1]+o),(b[0],b[1]+o)]; u,d=P0(w/2),P0(-w/2)[::-1]
    pa=Path(u+d+[u[0]],[1,4,4,4,2,4,4,4,79]); pt=PathPatch(pa,fc='none',ec='none'); ax.add_patch(pt); g=np.linspace(.75,.28,200)[None,:,None]; im=ax.imshow(np.concatenate([np.ones((1,200,3))*mpl.colors.to_rgb(c),g],2),extent=(a[0],b[0],min(a[1],b[1])-w,max(a[1],b[1])+w),aspect='auto',zorder=2); im.set_clip_path(pt); ax.set_xlim(0,W_); ax.set_ylim(0,H_)
for x0,fc in ((.6,'#fdf1ee'),(28.4,'#eef4f9')): ax.add_patch(FancyBboxPatch((x0,.6),27,38.8,boxstyle='round,pad=0,rounding_size=1.6',fc=fc,ec='none',zorder=0))
T(14.1,36.6,'Shared control',7.4,RD,fontweight='bold'); T(41.9,36.6,'Separate controls',7.4,BU,fontweight='bold')
yA,yB,yM=27.1,8.4,17.7
ribbon((7,yM),(21,yA),RD); ribbon((7,yM),(21,yB),RD); view(7,yM,3,RD,R=5)
ribbon((34.6,yA),(49.2,yA),BU); ribbon((34.6,yB),(49.2,yB),BU); view(34.6,yA,3,BU,R=5); view(34.6,yB,8,BU,R=5)
for x in (21,49.2): view(x,yA,11,AM[1],AM,True,R=5); view(x,yB,17,TE[1],TE,R=5)
s_,d_=M.g_same.values,M.g_disj.values; a=f.add_axes([58.5/W_,9.3/H_,29.5/W_,21/H_],zorder=10); xs=np.linspace(-.6,1,500); top=0
for v_,c in ((d_,BU),(s_,RD)):
    kd=gaussian_kde(v_); k=kd(xs)+kd(2-xs)+kd(-2-xs); top=max(top,k.max()); a.fill_between(xs,k,color=c,alpha=.28,lw=0); a.plot(xs,k,color=c,lw=1.2); a.plot([v_.mean()]*2,[0,np.interp(v_.mean(),xs,k)],color=c,lw=.8,ls=(0,(2,1.3)))
a.set_xlim(-.6,1.04); a.set_ylim(0,top*1.08); a.patch.set_alpha(0); a.set_yticks([]); [a.spines[q].set_visible(False) for q in ('left','top','right')]; a.set_xticks([-.5,0,.5,1]); a.set_xticklabels(['−0.5','0','0.5','1']); a.tick_params(labelsize=6.6,pad=1,length=1.6,width=.5)
T(83.3,35.6,'%.2f'%s_.mean(),9.5,RD,fontweight='bold'); T(65.5,35.6,'%.2f'%d_.mean(),9.5,BU,fontweight='bold'); ax.add_patch(FancyArrowPatch((79.2,35.6),(69.6,35.6),arrowstyle='-|>,head_length=2.6,head_width=1.6',lw=1.1,color=TX,shrinkA=0,shrinkB=0,zorder=20))
T(73.2,3,'Similarity, $r$ (53 studies)',7)
f.canvas.draw(); r_=f.canvas.get_renderer(); bb=[t.get_window_extent(r_) for t in tx]+[t.get_window_extent(r_) for t in a.get_xticklabels()]; n=len(bb)
print('TOC overlaps',[(i,j) for i in range(n) for j in range(i) if bb[i].overlaps(bb[j])],'outside',[i for i,b in enumerate(bb) if b.x0<0 or b.x1>f.bbox.width or b.y0<0 or b.y1>f.bbox.height])
f.savefig('figures4/TOC_ACS_90x40mm.png',dpi=600,facecolor='white'); f.savefig('figures4/TOC_ACS_90x40mm.pdf',dpi=600,facecolor='white')
from PIL import Image
im=Image.open('figures4/TOC_ACS_90x40mm.png').convert('RGB'); im.save('figures4/TOC_ACS_90x40mm.tif',dpi=(600,600),compression='tiff_lzw'); im.save('figures4/TOC_ACS_preview.png'); print(im.size,[round(v/600*25.4,2) for v in im.size])
