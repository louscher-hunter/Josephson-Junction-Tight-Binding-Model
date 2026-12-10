#%% Setup
import numpy as np
from numpy import exp
adj = lambda A: A.conj().T


#%% Functions
def lead_cell(t,mu,Delta,phase):

    h00 = np.array([
        [-mu, Delta*exp(1j*phase)],
        [Delta*exp(-1j*phase),mu]
    ])
    tau = np.diag([-t,t])
    
    return h00, tau

def surface_gf(E,h00,tau,eta, its = 2400):

    g_init = np.zeros([2,2],complex)
    g = g_init.copy()
    for _ in range(its):
        g = np.linalg.inv(
            np.array((E+1j*eta)*np.eye(2)-h00-tau @ g @ adj(tau))
        )

    return g

def H_2N(n,t=1,eps = 0, mu = 0):

    T = np.ones(n-1)*(-t)
    Eps = np.ones(n)*(eps-mu)

    M1 = np.diag(T,k=-1) + np.diag(Eps,k=0) + np.diag(T,k=1)

    M2 = np.zeros([2*n,2*n],complex)
    M2[0:n,0:n] = M1
    M2[n:2*n,n:2*n] = -M1
    perm = []
    for i in range(n):
        perm += [i,i+n]
    M3 = M2[perm][:,perm]

    return M3

def abs_levels(phi, HN, gs, Es, tau):
    nE = len(Es)
    U = np.diag([np.exp(1j*phi/2), np.exp(-1j*phi/2)])
    f = []
    for E, g in zip(Es, gs):
        SigL = tau.conj().T @ g @ tau
        SigR = U @ (tau @ g @ tau.conj().T) @ U.conj().T
        H = HN.astype(complex).copy()
        H[:2, :2] += SigL; H[-2:, -2:] += SigR
        f.append(np.linalg.eigvalsh(0.5*(H + H.conj().T)) - E)
    f = np.array(f).T

    E_eigenvals = []

    for level in f:
    
        for j in range(nE-1):
            if level[j]*level[j+1]<0:
                x1,x2 = Es[j],Es[j+1]
                y1,y2 = level[j],level[j+1]

                E = x1-y1*(x2-x1)/(y2-y1)
                E_eigenvals += [E]
    return np.sort(E_eigenvals)
    

def abs_curve(phis, NN=2, eps_N=0.0):
    HN = H_2N(NN, eps=eps_N)     # interleaved, rebuilt for this NN / eps_N
    out = []
    for p in phis:
        lv = abs_levels(p, HN, gs, Es, tau)
        out.append(lv.min() if len(lv) else np.nan)
    return np.array(out)

def all_levels(phi, NN, eps_N=0.0):
    return abs_levels(phi, H_2N(NN, eps=eps_N), gs, Es, tau)


#%% Globals

# ---- one-time lead setup (left lead, phase 0; right lead = U g U^dagger) ----

t = 1
mu = 0
Delta = 0.1
eta = 1e-3
Es = np.linspace(1e-4*Delta, 0.999*Delta, 400)
hL, tau = lead_cell(t, mu, Delta, 0.0)
gs = [surface_gf(E, hL, tau, eta) for E in Es]     # ~13 s on import

#%% Testing
if __name__ == "__main__":

    N = 2
    HN = H_2N(N)

    Es = np.linspace(1e-4*Delta, 0.999*Delta, 400)
    hL, tau = lead_cell(t, mu, Delta, 0.0)
    gs = [surface_gf(E, hL, tau, eta) for E in Es]

    phis = np.linspace(0,2*np.pi,121)
    spaghetti = []
    for phi in phis:
        spaghetti += [abs_levels(phi, HN, gs, Es, tau)]

# %% PLOTZ
if __name__ == "__main__":
    dots = []
    for phi,spagh in zip(phis,spaghetti):
        dots += [(phi,spa) for spa in np.atleast_1d(spagh)]
    X,Y = np.transpose(dots)
    fig, ax = plt.subplots();
    ax.scatter(X,Y,s=1)

