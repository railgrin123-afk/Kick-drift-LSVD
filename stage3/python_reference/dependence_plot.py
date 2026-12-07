import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
A=np.load('/home/claude/work/indep/fig_annealed.npz'); Q=np.load('/home/claude/work/indep/fig_quenched.npz')
BLUE,ORNG,INK,INK2,GRAY,GRID='#257de0','#f47230','#191919','#666666','#9c9c9c','#e6e6e6'
plt.rcParams.update({'font.size':11,'axes.edgecolor':INK2,'axes.labelcolor':INK,'xtick.color':INK2,'ytick.color':INK2,
    'axes.titlesize':12,'axes.titleweight':'bold','axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,
    'legend.frameon':False,'legend.fontsize':10})
f,ax=plt.subplots(2,2,figsize=(13,9.6)); plt.subplots_adjust(hspace=0.55,wspace=0.25,top=0.88,bottom=0.08,left=0.07,right=0.98)
for a in ax.flat: a.grid(True,color=GRID,lw=0.8); a.set_axisbelow(True)
N=np.arange(41)
def band(a,x,Y,col,ls='-',lab=None,lw=2):
    mu=Y.mean(0); sd=Y.std(0,ddof=1); a.fill_between(x,mu-sd,mu+sd,color=col,alpha=0.15,lw=0); a.plot(x,mu,ls,color=col,lw=lw,label=lab)
# A
a=ax[0,0]
band(a,N,A['med_real'],BLUE,'-','real: its own past')
band(a,N,A['med_shuf'],INK,'--','its own kick, ANOTHER ray\'s past',lw=1.6)
band(a,N,A['med_reset'],GRAY,'-','past thrown away (one cycle only)')
a.set_yscale('log'); a.set_xlim(0,40); a.set_xlabel('cycle N'); a.set_ylabel('median S over all rays')
a.set_title('A  Build-up: real and "someone else\'s past" are identical')
a.legend(loc='upper left')
a.text(39,2.2,'At cycle 30: real 166, another ray\'s past 165.\nBuild-up shows S is a running product,\nnot whose past it came from.',ha='right',va='bottom',fontsize=9.5,color=INK2)
# B
a=ax[0,1]; x=np.arange(1,40)
band(a,x,A['lag_real'],BLUE,'-','real rays')
band(a,x,A['lag_copy'],INK,'--','copy with independent steps',lw=1.6)
a.set_xlim(0,40); a.set_ylim(0.5,1.0); a.set_xlabel('cycle N'); a.set_ylabel('Pearson of ln S(N) with ln S(N+1)')
a.set_title('B  Today–tomorrow correlation: independent steps give it too')
a.legend(loc='lower right')
a.text(12,0.62,'cycle 10: real %.3f, independent steps %.3f\ncycle 20: real %.3f, independent steps %.3f'%(
    A['lag_real'][:,9].mean(),A['lag_copy'][:,9].mean(),A['lag_real'][:,19].mean(),A['lag_copy'][:,19].mean()),fontsize=9.5,color=INK2)
# C
a=ax[1,0]
for D,col,nm in [(A,BLUE,'annealed'),(Q,ORNG,'quenched')]:
    xm=D['binx_real'].mean(0); a.plot(xm,D['biny_real'].mean(0),'-o',color=col,lw=2,ms=4,
        label='%s, real  (Pearson %+.3f ± %.3f)'%(nm,D['r_real'].mean(),D['r_real'].std(ddof=1)))
xm=A['binx_copy'].mean(0); a.plot(xm,A['biny_copy'].mean(0),'--',color=INK,lw=1.6,label='independent steps  (Pearson %.3f)'%abs(A['r_copy'].mean()))
a.axhline(0,color=INK2,lw=0.8); a.set_ylim(-0.01,0.31)
a.set_xlabel('change of ln S during this cycle'); a.set_ylabel('average change of ln S\nduring the NEXT cycle')
a.set_title('C  The real test: is the next step tied to this one?')
a.legend(loc='lower right',fontsize=9.5)
a.text(0.02,0.97,'Kicks are new every cycle (annealed), yet a\nstretching step tends to be followed by another:\nthe stretch direction carries over.\nCycles 10–40 pooled, 5 seeds.',transform=a.transAxes,ha='left',va='top',fontsize=9.5,color=INK2)
# D
a=ax[1,1]
def rate(F): Ns=np.arange(20,41); return np.array([-np.polyfit(Ns,np.log(r[Ns]),1)[0] for r in F])
for D,col,nm in [(A,BLUE,'annealed'),(Q,ORNG,'quenched')]:
    rr,rc=rate(D['frac_real']),rate(D['frac_copy'])
    band(a,N,D['frac_real'],col,'-','%s, real: decays %.3f ± %.3f per cycle'%(nm,rr.mean(),rr.std(ddof=1)))
    band(a,N,D['frac_copy'],col,'--','%s, independent steps: %.3f ± %.3f'%(nm,rc.mean(),rc.std(ddof=1)),lw=1.6)
a.set_yscale('log'); a.set_xlim(0,40); a.set_ylim(5e-4,1.2); a.set_xlabel('cycle N'); a.set_ylabel('share of rays with S ≤ 2')
a.set_title('D  What the link does: weakly stretched rays last longer')
a.legend(loc='lower left',fontsize=9.2)
f.text(0.07,0.955,'Top row: what a build-up plot shows, and why it is not proof that S is dependent.',fontsize=12.5,weight='bold',color=INK)
f.text(0.07,0.475,'Bottom row: what does show dependence, and why it matters.',fontsize=12.5,weight='bold',color=INK)
f.text(0.07,0.925,'Python reproduction of the MATLAB map, rays every 4 px (230,400 rays), 5 seeds; bands = spread over seeds. "Independent steps": each cycle every ray gets the step of a random other ray.',fontsize=9.5,color=INK2)
plt.savefig('/mnt/user-data/outputs/dependence_test/dependence_what_to_plot.png',dpi=150)
print('A cyc30 real %.1f shuf %.1f'%(A['med_real'][:,30].mean(),A['med_shuf'][:,30].mean()))
for D,nm in [(A,'ann'),(Q,'que')]: print(nm,rate(D['frac_real']).mean(),rate(D['frac_copy']).mean())
