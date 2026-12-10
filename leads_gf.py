import numpy as np

def surface_gf(E, h00, h01, eta=1e-8, tol=1e-12, maxit=200):
    """Sancho-Rubio decimation: surface Green's function of a semi-infinite lead
    made of repeated unit cells h00, coupled to the next cell by h01 (cell n -> n+1)."""
    z = (E + 1j*eta) * np.eye(h00.shape[0])
    a, b = h01.copy(), h01.conj().T.copy()
    eps_s, eps = h00.copy(), h00.copy()
    for _ in range(maxit):
        g = np.linalg.inv(z - eps)
        agb, bga = a @ g @ b, b @ g @ a
        eps_s = eps_s + agb
        eps = eps + agb + bga
        a, b = a @ g @ a, b @ g @ b
        if np.abs(a).max() < tol and np.abs(b).max() < tol:
            break
    return np.linalg.inv(z - eps_s)

def bdg_cell(t=1.0, mu=0.0, Delta=0.1, phase=0.0):
    """One-site BdG unit cell of a superconducting chain: on-site block and hopping block."""
    d = Delta*np.exp(1j*phase)
    h00 = np.array([[-mu, d], [np.conj(d), mu]], dtype=complex)
    h01 = np.array([[-t, 0], [0, t]], dtype=complex)   # electron hops -t, hole hops +t
    return h00, h01

def abs_energies_gf(phi, NN=2, t=1.0, mu=0.0, Delta=0.1, eps_N=0.0, nE=400):
    """Scan E inside the gap; ABS sit where H_N + Sigma_L(E) + Sigma_R(E) has an eigenvalue equal to E."""
    hL00, hL01 = bdg_cell(t, mu, Delta, 0.0)
    hR00, hR01 = bdg_cell(t, mu, Delta, phi)
    # N region BdG (electron block then hole block)
    H0 = np.diag(np.full(NN, -mu + eps_N)) - t*(np.eye(NN, k=1) + np.eye(NN, k=-1))
    Z = np.zeros((NN, NN))
    HN = np.block([[H0, Z], [Z, -H0]]).astype(complex)
    # coupling: lead surface site <-> first / last N site (same -t, +t structure)
    def V(site):
        v = np.zeros((2, 2*NN), dtype=complex)
        v[0, site] = -t; v[1, NN + site] = t
        return v
    VL, VR = V(0), V(NN - 1)
    Es = np.linspace(-0.999*Delta, 0.999*Delta, nE)
    ev = []
    for E in Es:
        gL = surface_gf(E, hL00, hL01.conj().T)  # left lead extends to the left
        gR = surface_gf(E, hR00, hR01)           # right lead extends to the right
        Heff = HN + VL.conj().T @ gL @ VL + VR.conj().T @ gR @ VR
        Heff = 0.5*(Heff + Heff.conj().T)        # Hermitian inside the gap (eta -> 0)
        ev.append(np.linalg.eigvalsh(Heff) - E)
    ev = np.array(ev)                            # shape (nE, 2*NN)
    roots = []
    for j in range(ev.shape[1]):                 # a bound state = a sign change of eig(Heff(E)) - E
        k = np.where(np.sign(ev[:-1, j]) != np.sign(ev[1:, j]))[0]
        for i in k:
            roots.append(Es[i] - ev[i, j]*(Es[i+1]-Es[i])/(ev[i+1, j]-ev[i, j]))
    return np.sort(roots)
