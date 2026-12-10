"""Figures for the S-N-S Josephson junction talk.

Model: 1D chain, BdG basis (c_up, c_dn^dag), t = 1, mu = 0, Delta = 0.1 in both S
leads (phase 0 left, phi right), Delta = 0 in N, band offset eps_N in N.

Scope (class topic: "calculation of the Josephson current, 1D tight-binding model"):
CORE figures  1 (E(phi): your GF leads vs your partner's finite leads), 3 (current I(phi)),
              6 (Josephson potential, qubit link).
BACKUP figures 2 (barrier sweep vs Beenakker), 4 (LDOS, needs your ldos_N), 5 (length sweep).

Split: your partner already has the finite-lead calculation (bdg_sns_chain here stands in
for it; swap in their code or their numbers if they differ). Your part is the GF leads.

Your GF code is imported from mygf.py (rename the import below to match your file).
The finite-lead functions (ground_energy, current) are filled in; swap in your
partner's versions if they have their own. No stubs remain.

Run from this folder:  python make_figures.py          -> core figures 1, 3, 6
                       python make_figures.py 2 5      -> backup figures
Set NPHI = 41 while you are debugging.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from physics2 import abs_curve, all_levels
from leads_gf import surface_gf, bdg_cell   # decimation GF, used only by the backup LDOS figure
from sns_chain import bdg_sns_chain

T, MU, DELTA = 1.0, 0.0, 0.1
NPHI = 121                      # phase points per curve (41 for quick drafts)
EPS_SWEEP = [0.0, 1.0, 2.0]     # tau = 1.00, 0.80, 0.20  (0.5 only gives tau = 0.98)
OUT = "figs"
os.makedirs(OUT, exist_ok=True)

C = ["#257de0", "#f47230", "#00b894"]    # one fixed colour per eps_N value
REF = "#666666"                           # analytic benchmarks: grey dashed
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "lines.linewidth": 2,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})


# =================================================================== physics: given
def transmission(eps_N, NN=2, E=0.0):
    """Normal-state (Delta = 0) transmission through N, Caroli formula
    tau = Gamma_L |G_1N|^2 Gamma_R,  Gamma = -2 Im Sigma,  Sigma = t^2 g_s.
    Uses the analytic surface GF g_s = (x - i sqrt(4t^2 - x^2)) / 2t^2 (inside the band)."""
    x = E + MU
    gs = (x - 1j*np.sqrt(4*T**2 - x**2))/(2*T**2)
    sig = T**2 * gs
    H = (np.diag(np.full(NN, -MU + eps_N)) - T*(np.eye(NN, k=1) + np.eye(NN, k=-1))).astype(complex)
    H[0, 0] += sig; H[-1, -1] += sig
    G = np.linalg.inv(E*np.eye(NN) - H)
    return float((2*sig.imag)**2 * abs(G[0, -1])**2)


def beenakker(phi, tau):
    return DELTA*np.sqrt(1 - tau*np.sin(phi/2)**2)


# =================================================================== physics: GF leads (Hunter)
# Your Green's-function code. Change "mygf" to your file's name.
# It must define abs_curve(phis, NN, eps_N) and all_levels(phi, NN, eps_N).


# =================================================================== physics: finite leads
# Your partner's part. Swap in their versions if they have them.
def ground_energy(phi, NS=300, NN=2, eps_N=0.0):
    """E_gs(phi): sum of the negative BdG eigenvalues of the finite-lead chain.
    In the 2N basis (c_up, c_dn^dag) each mode appears once, and the ground state
    fills every negative-energy level. Constant offsets drop out of the current."""
    E = np.linalg.eigvalsh(bdg_sns_chain(NS, NN, NS, t=T, mu=MU, Delta=DELTA, phi=phi, eps_N=eps_N))
    return E[E < 0].sum()


def current(phis, Egs):
    """I = (2e/hbar) dE_gs/dphi, returned in units of e*Delta/hbar."""
    return 2*np.gradient(Egs, phis)/DELTA


def ldos_N(phi, Es, NN=2, eps_N=0.0, eta=1.5e-3):
    """Backup figure only. LDOS on the middle N site: -Im G_ee(E + i eta)/pi (block ordering)."""
    site = NN//2
    hL00, hL01 = bdg_cell(T, MU, DELTA, 0.0)
    hR00, hR01 = bdg_cell(T, MU, DELTA, phi)
    H0 = np.diag(np.full(NN, -MU + eps_N)) - T*(np.eye(NN, k=1) + np.eye(NN, k=-1))
    Z = np.zeros((NN, NN))
    HN = np.block([[H0, Z], [Z, -H0]]).astype(complex)
    def V(s):
        v = np.zeros((2, 2*NN), complex); v[0, s] = -T; v[1, NN + s] = T
        return v
    VL, VR = V(0), V(NN - 1)
    out = []
    for E in Es:
        gL = surface_gf(E, hL00, hL01.conj().T, eta=eta)
        gR = surface_gf(E, hR00, hR01, eta=eta)
        G = np.linalg.inv((E + 1j*eta)*np.eye(2*NN) - HN
                          - VL.conj().T @ gL @ VL - VR.conj().T @ gR @ VR)
        out.append(-G[site, site].imag/np.pi)
    return np.array(out)


# =================================================================== figures (done)
def _phis():
    return np.linspace(0, 2*np.pi, NPHI)


def fig_spectrum():
    """1. Andreev levels vs phi: GF leads, finite leads, analytic short-junction curve."""
    phis = _phis()
    gf = abs_curve(phis, NN=2)
    fin = np.array([np.linalg.eigvalsh(bdg_sns_chain(300, 2, 300, Delta=DELTA, phi=p)) for p in phis])
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.plot(phis/np.pi, fin/DELTA, color="#c8c8c8", lw=0.6, zorder=1)
    ax.plot([], [], color="#c8c8c8", lw=1, label="finite leads (300 sites), all levels")
    for s in (1, -1):
        ax.plot(phis/np.pi, s*np.abs(np.cos(phis/2)), "--", color=REF, lw=1.5,
                label=r"$\Delta|\cos(\varphi/2)|$" if s > 0 else None)
        ax.plot(phis/np.pi, s*gf/DELTA, "o", ms=4, color=C[0],
                label="Green's-function leads" if s > 0 else None)
    ax.axhspan(1, 1.3, color="#f2f2f2", zorder=0); ax.axhspan(-1.3, -1, color="#f2f2f2", zorder=0)
    ax.set(xlim=(0, 2), ylim=(-1.3, 1.3), xlabel=r"phase difference $\varphi/\pi$", ylabel=r"$E/\Delta$",
           title=r"Andreev bound states, N = 2 sites, $\varepsilon_N = 0$")
    ax.legend(loc="upper center", fontsize=10, framealpha=0.95)
    fig.savefig(f"{OUT}/1_abs_spectrum.png"); plt.close(fig)


def fig_barrier_sweep():
    """2. eps_N sweep with the Beenakker curve, tau taken from normal-state transport."""
    phis = _phis()
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for c, eN in zip(C, EPS_SWEEP):
        tau = transmission(eN)
        ax.plot(phis/np.pi, abs_curve(phis, NN=2, eps_N=eN)/DELTA, "o", ms=3.5, color=c,
                label=rf"$\varepsilon_N={eN}$,  $\tau={tau:.2f}$")
        ax.plot(phis/np.pi, beenakker(phis, tau)/DELTA, "-", color=c, lw=1.2, alpha=0.8)
    ax.plot([], [], "-", color=REF, lw=1.2, label=r"Beenakker $\Delta\sqrt{1-\tau\sin^2(\varphi/2)}$")
    ax.set(xlim=(0, 2), ylim=(0, 1.05), xlabel=r"$\varphi/\pi$", ylabel=r"lowest $E_{ABS}/\Delta$",
           title="Band offset in N acts as a barrier")
    ax.legend(fontsize=10, loc="lower left", framealpha=0.95)
    fig.savefig(f"{OUT}/2_barrier_sweep.png"); plt.close(fig)


def fig_current():
    """3. Current-phase relation for the same eps_N values."""
    phis = np.linspace(0, 2*np.pi, 2*NPHI - 1)
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for c, eN in zip(C, EPS_SWEEP):
        Egs = np.array([ground_energy(p, eps_N=eN) for p in phis])
        ax.plot(phis/np.pi, current(phis, Egs), color=c, label=rf"$\tau={transmission(eN):.2f}$")
    ax.plot(phis/np.pi, np.sin(phis/2)*np.sign(np.cos(phis/2)), "--", color=REF, lw=1.3,
            label=r"KO limit $(e\Delta/\hbar)\sin(\varphi/2)$")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set(xlim=(0, 2), xlabel=r"$\varphi/\pi$", ylabel=r"$I\ /\ (e\Delta/\hbar)$",
           title=r"Supercurrent $I=(2e/\hbar)\,dE_{gs}/d\varphi$")
    ax.legend(fontsize=10, loc="lower left", framealpha=0.95)
    fig.savefig(f"{OUT}/3_current_phase.png"); plt.close(fig)


def fig_ldos(eps_N=1.0):
    """4. LDOS on the middle N site as a colour map in (phi, E)."""
    phis = np.linspace(0, 2*np.pi, 81)
    Es = np.linspace(-2*DELTA, 2*DELTA, 241)
    M = np.array([ldos_N(p, Es, NN=2, eps_N=eps_N) for p in phis]).T
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    im = ax.pcolormesh(phis/np.pi, Es/DELTA, np.log10(M + 1e-2), cmap="Blues", shading="auto")
    ax.grid(False)
    fig.colorbar(im, ax=ax).set_label(r"$\log_{10}$ LDOS (arb.)")
    ax.set(xlabel=r"$\varphi/\pi$", ylabel=r"$E/\Delta$",
           title=rf"LDOS in N ($\varepsilon_N={eps_N}$)")
    fig.savefig(f"{OUT}/4_ldos_map.png"); plt.close(fig)


def fig_length():
    """5. Longer N: more Andreev levels in the gap (spacing ~ pi hbar v_F / L)."""
    phis = np.linspace(0, 2*np.pi, 61)
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    for ax, c, NN in zip(axs, C, [2, 20, 60]):
        for p in phis:
            r = all_levels(p, NN)
            ax.plot(np.full(len(r), p/np.pi), r/DELTA, ".", ms=3, color=c)
        ax.set(title=rf"N = {NN}  ($L/\xi \approx$ {NN*DELTA/(2*T):.1f})", xlabel=r"$\varphi/\pi$",
               xlim=(0, 2), ylim=(-1, 1))
    axs[0].set_ylabel(r"$E_{ABS}/\Delta$")
    fig.suptitle("Longer junction: more bound states", y=1.08)
    fig.savefig(f"{OUT}/5_length_sweep.png"); plt.close(fig)


def fig_qubit():
    """6. E_gs(phi) as the Josephson potential vs E_J(1 - cos phi), E_J = tau*Delta/4."""
    phis = _phis()
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for c, eN in zip([C[0], C[2]], [EPS_SWEEP[0], EPS_SWEEP[2]]):
        tau = transmission(eN)
        U = np.array([ground_energy(p, eps_N=eN) for p in phis]); U -= U.min()
        EJ = tau*DELTA/4
        ax.plot(phis/np.pi, U/DELTA, color=c, label=rf"model, $\tau={tau:.2f}$")
        ax.plot(phis/np.pi, EJ*(1 - np.cos(phis))/DELTA, "--", color=c, lw=1.2,
                label=rf"$E_J(1-\cos\varphi)$, $E_J=\tau\Delta/4$")
    ax.set(xlim=(0, 2), xlabel=r"$\varphi/\pi$", ylabel=r"$E_{gs}(\varphi)-E_{gs}(0)\ \ [\Delta]$",
           title="Ground-state energy = Josephson potential")
    ax.legend(fontsize=10, loc="upper left", framealpha=0.95)
    fig.savefig(f"{OUT}/6_josephson_potential.png"); plt.close(fig)


FIGS = {"1": fig_spectrum, "2": fig_barrier_sweep, "3": fig_current,
        "4": fig_ldos, "5": fig_length, "6": fig_qubit}

if __name__ == "__main__":
    for k in (sys.argv[1:] or ["1", "3", "6"]):
        print("figure", k); FIGS[k]()
