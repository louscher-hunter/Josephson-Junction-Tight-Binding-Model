import numpy as np

def bdg_sns_chain(NL, NN, NR, t=1.0, mu=0.0, Delta=0.1, phi=0.0, eps_N=0.0, t_int=None):
    """BdG matrix for a 1D S-N-S chain in the basis (c_1up..c_Nup, c_1dn^dag..c_Ndn^dag)."""
    N = NL + NN + NR
    t_int = t if t_int is None else t_int
    # normal-state tight-binding part H0 (N x N), exactly as in class
    onsite = np.full(N, -mu, dtype=complex)
    onsite[NL:NL+NN] += eps_N                  # N region: shifted band = "semiconductor"
    H0 = np.diag(onsite)
    for i in range(N - 1):
        hop = t_int if i in (NL - 1, NL + NN - 1) else t   # interface bonds
        H0[i, i+1] = H0[i+1, i] = -hop
    # pairing: Delta on S sites only, phase 0 on the left, phi on the right
    gap = np.zeros(N, dtype=complex)
    gap[:NL] = Delta
    gap[NL+NN:] = Delta * np.exp(1j * phi)
    D = np.diag(gap)
    return np.block([[H0, D], [D.conj().T, -H0.conj()]])

if __name__ == "__main__":
    Delta = 0.1
    for phi in np.linspace(0, 2*np.pi, 9):
        E = np.linalg.eigvalsh(bdg_sns_chain(300, 2, 300, Delta=Delta, phi=phi))
        Epos = np.sort(E[E > 0])
        print(f"phi/pi={phi/np.pi:4.2f}  lowest E/Delta={Epos[0]/Delta:.4f}  cos(phi/2)={abs(np.cos(phi/2)):.4f}")
