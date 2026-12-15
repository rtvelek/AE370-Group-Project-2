from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p = Path(__file__).resolve().parent
with (p/'summary.csv').open() as f:
    rows = list(csv.DictReader(f))
with np.load(p/'curves.npz') as data:
    t, V = data['t'], data['V']
assert V.shape == (len(rows), len(t)) and np.isclose(t[1]-t[0],0.05)
def find(rc, gamma):
    ids = [i for i,r in enumerate(rows) if float(r['rc_m'])==rc and float(r['Gamma0_m2_s'])==gamma and float(r['nu0_m2_s'])==0.5 and float(r['alpha'])==0]
    assert len(ids)==1
    i=ids[0]
    assert np.isclose(V[i,0],float(rows[i]['V0_m_s']))
    assert np.isclose(V[i,-1],float(rows[i]['V300_m_s']))
    return i

fig, axs = plt.subplots(1,2,figsize=(9.6,4.1),layout='constrained',sharey=True)
colors=['#183a5a','#20798b','#ad4b12']
styles=['-','--','-.']
for ax, specs, title in zip(axs, [[(5,100),(5,300),(5,600)],[(2,300),(5,300),(8,300)]], ['(a) Initial circulation','(b) Initial core radius']):
    for (rc,gamma),color,style in zip(specs,colors,styles):
        i=find(rc,gamma)
        label=fr'$\Gamma_0={gamma}$ m$^2$/s' if ax is axs[0] else fr'$r_c={rc}$ m'
        ax.plot(t,V[i],label=label,color=color,ls=style,lw=1.9)
        td=float(rows[i]['t50_s'])
        ax.plot(td,V[i,0]/2,'o',color=color,markersize=4)
        print(f'rc={rc:g}, Gamma={gamma:g}, V0={V[i,0]:.4f}, t50={td:.4f}',flush=True)
    ax.set(xlabel='Time (s)',xlim=(0,120),ylim=(0,16),title=title)
    ax.grid(alpha=.25)
    ax.legend(fontsize=9)
axs[0].set_ylabel('Maximum tangential velocity (m/s)')
fig.savefig(p/'initial-vortex-properties.pdf',bbox_inches='tight')
fig.savefig(p/'initial-vortex-properties.png',dpi=300,bbox_inches='tight')
plt.close(fig)

