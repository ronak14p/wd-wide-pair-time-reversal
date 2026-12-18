from pipeline.analysis import sample
import numpy as np
def tables(t):
    d=sample()
    r=t.iloc[::2]
    rows={}
    def line(s,*v):
        return ' & '.join(map(str,[s.kind+' '+'ABC'[s.i],*v]))+r' \\'+'\n'
    def f(x):
        return f'$ {x:.4f} $'
    rows['signs']=''.join(line(s,s.axis,s.n,s.plus,f(s['median']),f(s.lo),f(s.hi),f'{s.p:.5f}',f'{s.adj:.5f}') for _,s in t.iterrows())
    rows['power']=''.join(line(s,*[f'{s[j]:.5f}' for j in ['0','0.025','0.05','0.1','0.2','0.4']]) for _,s in r.iterrows())
    rows['checks']=''.join(line(s,int(s.strict_n),f(s.strict),int(s.bright_n),f(s.bright),f(s.other),f(s.low100),f(s.high100)) for _,s in r.iterrows())
    nums={}
    from pipeline.analysis import context
    scales,main=context()
    rows['scales']=''.join(line(s,f'{s.period_kyr:.1f}',f'{s.speed:.3f}',f'{s.fraction_pct:.1f}',f'{s.drift100_mps:.3f}',f'{s.drift1000_mps:.3f}',int(s.rv_n),f(s.before) if s.rv_n else '--',f(s.after) if s.rv_n else '--') for _,s in scales.iterrows())
    nums.update(rvcount=scales.rv_n.sum(),rvflips=scales.flips.sum(),
                rvshift=f'{(scales.before-scales.after).abs().max():.6f}',
                rvtyp=f'{main.correction.abs().median():.6f}',
                crossing=f'{9700*4.74047/1000:.1f}')
    for kind,g in d.groupby('BinType'):
        nums[kind+'raw']=len(g)
        nums[kind+'clean']=int(g.clean.sum())
        nums[kind+'used']=r[r.kind==kind].n.sum()
    nums.update(best=f'{t.adj.min():.5f}',minrad=f'{r.p.min():.5f}',upper=f'{r.hi.iloc[:3].max():.4f}',lower=f'{r.lo.iloc[:3].min():.4f}',worst=f'{r.high100.iloc[:3].max():.4f}',weak=f'{r["0.1"].iloc[3:].max():.4f}',strong=f'{r["0.1"].iloc[:3].min():.5f}',peak=f'{r["0"].max():.5f}')
    rows['numbers']=''.join('\\newcommand{\\'+'res'+k+'}{'+str(v)+'}\n' for k,v in nums.items())
    return rows

def plot(t):
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(7.3,3.35),sharey=True)
    for ax,(kind,g) in zip(axes,t.groupby('kind')):
        for j,(key,color,name) in enumerate([('rad','#03696c','Separation'),('side','#a34619','Transverse')]):
            z=g[g.axis==key]
            y=np.arange(3)[::-1]+(.10 if not j else -.10)
            ax.errorbar(z['median'],y,xerr=[z['median']-z.lo,z.hi-z['median']],fmt='o' if not j else 's',ms=4,capsize=3,color=color,label=name)
        ax.set(title=kind,yticks=[0,1,2],yticklabels=['C','B','A'],ylim=(-.45,2.45),xlabel='Apparent velocity (km/s)')
        ax.axvline(0,color='#666666',lw=.8,ls='--')
        ax.spines[['top','right']].set_visible(False)
    axes[0].legend(loc='upper center',bbox_to_anchor=(1.08,-.27),ncol=2,frameon=False)
    fig.subplots_adjust(bottom=.31,left=.07,right=.98,wspace=.15)
    fig.savefig('paper/flow.pdf',metadata={'CreationDate':None})
