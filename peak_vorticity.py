from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.sparse import diags, eye
from scipy.sparse.linalg import factorized

def peak_history(nu, dr=0.125, dt=0.05, R=300.0, T=300.0, gamma=300.0, rc=5.0):
    r = np.linspace(0, R, round(R/dr)+1)
    t = np.linspace(0, T, round(T/dt)+1)
    mid = r[:-1] + dr/2
    lower = np.r_[mid[:-1]*nu/(r[1:-1]*dr**2), 0.0]
    upper = np.r_[4*nu/dr**2, mid[1:]*nu/(r[1:-1]*dr**2)]
    main = -(np.r_[0.0, lower] + np.r_[upper, 0.0])
    L = diags([lower, main, upper], [-1, 0, 1], format="csc")
    I = eye(len(r), format="csc")
    solve = factorized(I-dt*L/2)
    B = I+dt*L/2
    w = gamma/(np.pi*rc**2)*np.exp(-r**2/rc**2)
    w[-1] = 0
    peak = np.empty_like(t)
    peak[0] = np.max(w)
    for k in range(1, len(t)):
        w = solve(B@w)
        peak[k] = np.max(w)
    exact = gamma/(np.pi*(rc**2+4*nu*t))
    assert np.max(np.abs(peak-exact)/exact) < 0.003
    return t, peak, exact

def main():
    out = Path(__file__).resolve().parent
    diffusivities = [0.1, 0.25, 0.5, 1.0, 2.0]
    histories = []
    fig, ax = plt.subplots(figsize=(7.1,4.3), layout="constrained")
    styles = ['-', '--', '-.', ':', (0,(3,1,1,1,1,1))]
    colors = ['#183a5a','#20798b','#3a914d','#c06b21','#9a416e']
    for nu, color, style in zip(diffusivities, colors, styles):
        t, peak, exact = peak_history(nu)
        histories.append(peak)
        ax.semilogy(t, peak, label=fr'$\nu_0={nu:g}$ m$^2$/s', color=color, linestyle=style, lw=2)
        print(f'nu={nu:g}, initial={peak[0]:.6f}, final={peak[-1]:.6f}, analytical={exact[-1]:.6f}, reduction={100*(1-peak[-1]/peak[0]):.2f}%', flush=True)
    ax.set(xlabel='Time (s)', ylabel=r'Peak vorticity (s$^{-1}$)', xlim=(0,300))
    ax.grid(True, which='major', color='0.85', linewidth=0.7)
    ax.legend(loc='upper right', frameon=True, fontsize=9)
    fig.savefig(out/'peak-vorticity.pdf', bbox_inches='tight')
    fig.savefig(out/'peak-vorticity.png', dpi=300, bbox_inches='tight')
    np.savetxt(out/'peak-vorticity.csv', np.column_stack([t,*histories]), delimiter=',', header='time_s,'+','.join(f'nu_{v:g}_peak_s_inv' for v in diffusivities), comments='', fmt='%.10g')
    plt.close(fig)

if __name__ == '__main__':
    main()

