import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLUE,INK,INK2,GRAY,GRID='#257de0','#191919','#666666','#9c9c9c','#e6e6e6'
REC,LNG='#f47230','#257de0'
plt.rcParams.update({'font.size':11,'axes.edgecolor':INK2,'axes.labelcolor':INK,'xtick.color':INK2,'ytick.color':INK2,
    'axes.titlesize':12,'axes.titleweight':'bold','axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'legend.fontsize':10})
d=np.load('reh_annealed.npz'); RB=d['RB']; TB=d['TB']
mem=np.array([np.load('/home/claude/work/dep/out/mem2_annealed_%d.npz'%s)['raw'][0] for s in range(5)])  # n1,h1,n0,h0
rat=np.array([np.load('/home/claude/work/dep/out/mem2_annealed_%d.npz'%s)['ratio'][0] for s in range(5)])
n=d['n']; k=d['k']
near_rec=n[:,0,:5].sum(1)/mem[:,0]; near_lng=n[:,1,:5].sum(1)/mem[:,2]
print('share at S<=2.5: recent %.3f long %.3f'%(near_rec.mean(),near_lng.mean()))
f,ax=plt.subplots(1,3,figsize=(16,5.6)); plt.subplots_adjust(wspace=0.28,top=0.78,bottom=0.22,left=0.05,right=0.99)
for a in ax: a.grid(True,color=GRID,lw=0.8); a.set_axisbelow(True)
# A
a=ax[0]; mid=np.sqrt(RB[:-1]*RB[1:])
for g,col,lab in [(0,REC,'left the S ≤ 2 set 1 cycle ago'),(1,LNG,'out of the set for ≥ 3 cycles')]:
    P=k[:,g]/n[:,g]; a.fill_between(mid,P.mean(0)-P.std(0,ddof=1),P.mean(0)+P.std(0,ddof=1),color=col,alpha=0.18,lw=0)
    a.plot(mid,P.mean(0),'-o',color=col,lw=2,ms=4,label=lab)
a.set_xscale('log'); a.set_xticks([2,2.5,3,4,5]); a.set_xticklabels(['2','2.5','3','4','5']); a.set_xlim(2,5)
a.set_xlabel('S now'); a.set_ylabel('chance of S ≤ 2 next cycle'); a.legend(loc='upper right')
a.set_title('A  At the same S, rays that just left come back LESS')
a.text(0.97,0.70,'All rays together, just-left rays\ncome back %.1f× more often, because\n%.0f%% of them sit at S ≤ 2.5\n(vs %.0f%% of the others).'%(rat[:,0].mean(),100*near_rec.mean(),100*near_lng.mean()),
       transform=a.transAxes,ha='right',va='top',fontsize=9.5,color=INK2)
# B
a=ax[1]; ct=d['nt'].sum(0); kt=d['kt'].sum(0); c=(TB[:-1]+TB[1:])/2; w=6
a.bar(c-3.2,100*ct[0]/ct[0].sum(),width=w,color=REC,label='just left'); a.bar(c+3.2,100*ct[1]/ct[1].sum(),width=w,color=LNG,label='out ≥ 3 cycles')
a.set_xticks(TB); a.set_xlim(-92,92); a.set_xlabel('lean of the stretch axis θ (degrees from the x axis)'); a.set_ylabel('% of rays (S between 2 and 2.5)')
a.set_title('B  Rays that just left all lean the same way'); a.legend(loc='upper left')
a.text(0.03,0.76,'%.0f%% of just-left rays lean\n+15° to +60°: the drift keeps\nstretching that lean'%(100*ct[0][(c>15)&(c<60)].sum()/ct[0].sum()),transform=a.transAxes,ha='left',va='top',fontsize=9.5,color=INK2)
# C
a=ax[2]
for g,col,lab in [(0,REC,'just left'),(1,LNG,'out ≥ 3 cycles')]:
    yv=np.where(ct[g]>200,100*kt[g]/np.maximum(ct[g],1),np.nan); a.plot(c,yv,'-o',color=col,lw=2,ms=4,label=lab)
a.set_xticks(TB); a.set_xlim(-92,92); a.set_xlabel('lean of the stretch axis θ (degrees)'); a.set_ylabel('% back at S ≤ 2 next cycle (S 2–2.5)')
a.set_title('C  The lean decides the comeback'); a.legend(loc='upper right')
a.text(0.97,0.72,'Lean −60° to −30°: about half come back.\nNear ±90° (axis along p): almost none.\nGap: no just-left rays lean −45° to 0°.\nWhat is left between the lines is S\n(just-left rays sit closer to 2).',transform=a.transAxes,ha='right',va='top',fontsize=9.5,color=INK2)
f.text(0.05,0.93,'Does a low-stretch past make a ray come back? Only by keeping it near S = 2. Leaving points it away.',fontsize=13,weight='bold',color=INK)
f.text(0.05,0.875,'Annealed, 5 seeds, rays every 4 px, cycles 3–30. "Just left" = S ≤ 2 one cycle ago, S > 2 now. Bands = spread over seeds.',fontsize=9.5,color=INK2)
f.text(0.05,0.05,'Ratio of comeback chance, just left / out ≥ 3 cycles:   all rays %.1f×   →   same S %.2f×   →   same S and same lean %.2f ± %.2f×  (no history effect left).   Quenched: %.1f×, %.2f×, %.2f×.'%(
    rat[:,0].mean(),rat[:,1].mean(),rat[:,2].mean(),rat[:,2].std(ddof=1),5.383,0.66,0.998),fontsize=10.5,color=INK)
plt.savefig('/mnt/user-data/outputs/dependence_test/reentry_history_vs_lean.png',dpi=150)
