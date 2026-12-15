"""Run with Python 3, NumPy, SciPy and ReportLab. Based on AE370_Project2.ipynb."""
from pathlib import Path
import numpy as np
import csv

try:
    from scipy.linalg.lapack import dgtsv
    def solve(lo,mid,hi,b):
        *_,x,info=dgtsv(lo,mid,hi,b[:,None])
        assert info==0
        return x[:,0]
except ImportError:
    import ctypes as ct
    lib=ct.CDLL(str(next((Path(np.__file__).parent.parent/'numpy.libs').glob('libscipy_openblas64*.dll'))))
    g=lib.scipy_LAPACKE_dgtsv64_
    g.argtypes=[ct.c_int,ct.c_int64,ct.c_int64]+[ct.c_void_p]*4+[ct.c_int64]
    g.restype=ct.c_int64
    def solve(lo,mid,hi,b):
        arrays=[lo.copy(),mid.copy(),hi.copy(),b]
        info=g(102,len(b),1,*(a.ctypes.data for a in arrays),len(b))
        assert info==0
        return b

def simulate(rc=5,nu=.5,alpha=0,ell=10,Gamma=300,h=.125,dt=.05,T=300):
    r=np.linspace(0,300,round(300/h)+1)
    t=np.linspace(0,T,round(T/dt)+1)
    z=r[:-1]+h/2
    flux=z*nu*(1+alpha*z**2/(z**2+ell**2))*dt/(2*h**2)
    left=flux/r[1:]
    left[-1]=0
    right=np.r_[2*dt*nu/h**2,flux[1:]/r[1:-1]]
    diag=np.r_[0,left]+np.r_[right,0]
    w=Gamma/(np.pi*rc**2)*np.exp(-(r/rc)**2)
    w[-1]=0
    V=np.empty_like(t)
    for j in range(len(t)):
        wr=w*r
        V[j]=np.max(np.abs(np.cumsum(wr[1:]+wr[:-1])*(h/2)/r[1:]))
        if j==len(t)-1: break
        b=(1-diag)*w
        b[1:]+=left*w[:-1]
        b[:-1]+=right*w[1:]
        w=solve(-left,1+diag,-right,b)
    return t,V

def crossing(t,S,beta):
    ids=np.flatnonzero(S<=beta)
    if not ids.size: return np.nan
    j=ids[0]
    return t[j-1]+(t[j]-t[j-1])*(beta-S[j-1])/(S[j]-S[j-1])

cases=[(5,.5,a,L,300) for a in range(4) for L in ([10] if not a else [5,10,20])]
cases+=[(5,n,0,10,300) for n in [.1,.25,1,2]]+[(rc,.5,0,10,300) for rc in [2,8]]
cases+=[(5,.5,0,10,G) for G in [100,600]]+[(8,.1,0,10,300),(2,2,3,5,600)]
if __name__=='__main__':
    curves=[]
    with open('summary.csv','w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['rc_m','nu0_m2_s','alpha','ell_m','Gamma0_m2_s','V0_m_s','V300_m_s','t75_s','t50_s','t25_s'])
        for case in cases:
            t,V=simulate(*case)
            curves.append(V)
            row=[*case,V[0],V[-1],*[crossing(t,V/V[0],b) for b in [.75,.5,.25]]]
            writer.writerow(row)
            print(*[round(float(x),4) for x in row],flush=True)
    np.savez('curves.npz',t=t,V=curves)
    for case in [cases[0],cases[7],cases[8]]:
        t,V=simulate(*case,h=.0625,dt=.025,T=45)
        print('Refinement',case,crossing(t,V/V[0],.5))

