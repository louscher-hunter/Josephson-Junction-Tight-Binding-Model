
import numpy as np
from scipy.linalg import eig_banded

# 1. Regular semiconducting wire
def H0(n, t=1, E_s1=0):
    """Hunter's normal finite wire, with input parameters respected."""
    H = np.zeros((n, n), dtype=complex)
    for i in range(n):
        H[i, i] = E_s1
        if i < n - 1:
            H[i, i+1] = -t
            H[i+1, i] = -t
    return H


# 2. Normal tight-binding dispersion


def normal_dispersion(k, t=1, E_s1=0,
                      mu=0, a=1):

    xi = E_s1 - 2*t*np.cos(k*a) - mu

    return xi



# 3. Bulk superconducting BdG Hamiltonian


def bulk_bdg(k, t=1, E_s1=0,
             mu=0, Delta=0.1, phi=0, a=1):

    # Normal energy relative to chemical potential

    xi = normal_dispersion(
        k, t, E_s1, mu, a
    )

    # Complex superconducting order parameter

    delta = Delta*np.exp(1j*phi)

    # Construct BdG Hamiltonian

    H = np.array([
        [xi, delta],
        [np.conj(delta), -xi]
    ], dtype=complex)

    return H




# 4. Calculate bulk quasiparticle spectrum

def bulk_spectrum(k_values, t=1, E_s1=0,
                  mu=0, Delta=0.1, phi=0, a=1):

    energies = []

    for k in k_values:

        H = bulk_bdg(
            k, t, E_s1, mu, Delta, phi, a
        )

        E = np.linalg.eigvalsh(H)

        energies.append(E)

    return np.array(energies)


# 5. Finite SNS superconducting pairing


def pairing_profile(NL, NN, NR, Delta=0.1, phi=0):

    # Left superconducting region
    left = np.full(NL, Delta, dtype=complex)

    # Normal semiconductor region
    normal = np.zeros(NN, dtype=complex)

    # Right superconducting region
    right = np.full(
        NR,
        Delta*np.exp(1j*phi),
        dtype=complex
    )

    # Combine all three regions
    delta = np.concatenate([left, normal, right])

    return delta


# 6. Superconducting pairing matrix


def pairing_matrix(NL, NN, NR, Delta=0.1, phi=0):

    # Calculate the pairing profile
    delta = pairing_profile(
        NL, NN, NR, Delta, phi
    )

    # Convert the array into a diagonal matrix
    D = np.diag(delta)

    return D


# 7. Normal electron Hamiltonian of SNS


def sns_normal_hamiltonian(
    NL, NN, NR, t=1, E_s1=0,
    mu=0, eps_N=0, t_int=None
):

    # Total number of lattice sites
    N = NL + NN + NR

    # Normal Hamiltonian including chemical potential
    h = H0(N, t=t, E_s1=E_s1) - mu*np.eye(N)

    # Modify on-site energies in the normal region
    normal = np.arange(NL, NL+NN)

    h[normal, normal] += eps_N

    # Modify hopping at the two SNS interfaces
    if t_int is not None:

        for i in (NL-1, NL+NN-1):

            h[i, i+1] = -t_int
            h[i+1, i] = -t_int

    return h


# 8. Complete finite SNS BdG Hamiltonian


def sns_hamiltonian(
    NL, NN, NR, t=1, mu=0,
    Delta=0.1, phi=0, E_s1=0,
    eps_N=0, t_int=None
):

    # Electron Hamiltonian
    h = sns_normal_hamiltonian(
        NL, NN, NR,
        t=t,
        E_s1=E_s1,
        mu=mu,
        eps_N=eps_N,
        t_int=t_int
    )

    # Superconducting pairing matrix
    D = pairing_matrix(
        NL, NN, NR,
        Delta=Delta,
        phi=phi
    )

    # Complete BdG Hamiltonian
    H_BdG = np.block([
        [h, D],
        [D.conj().T, -h.conj()]
    ])

    return H_BdG


# 9. Diagonalize finite SNS Hamiltonian


def sns_spectrum(
    NL, NN, NR, t=1, mu=0,
    Delta=0.1, phi=0, E_s1=0,
    eps_N=0, t_int=None
):

    # Construct the complete Hamiltonian
    H = sns_hamiltonian(
        NL, NN, NR,
        t=t,
        mu=mu,
        Delta=Delta,
        phi=phi,
        E_s1=E_s1,
        eps_N=eps_N,
        t_int=t_int
    )

    # Calculate the energy eigenvalues
    E = np.linalg.eigvalsh(H)

    return E


# 10. Extract subgap Andreev bound states


def andreev_states(E, Delta, tol=1e-10):

    # Identify states inside the bulk gap
    mask = np.abs(E) < abs(Delta) - tol

    # Extract the selected energies
    E_ABS = E[mask]

    return E_ABS


# 11. Efficient subgap energy calculation


from scipy.linalg import eig_banded


def sns_subgap_spectrum(
    NL, NN, NR, t=1, mu=0,
    Delta=0.1, phi=0, E_s1=0,
    eps_N=0, t_int=None
):

    N = NL + NN + NR

    # Construct original BdG Hamiltonian

    H = sns_hamiltonian(
        NL, NN, NR,
        t=t,
        mu=mu,
        Delta=Delta,
        phi=phi,
        E_s1=E_s1,
        eps_N=eps_N,
        t_int=t_int
    )

    # Rearrange the basis into
    # e1, h1, e2, h2, ...

    order = np.column_stack((
        np.arange(N),
        np.arange(N) + N
    )).ravel()

    # Store the three upper diagonals

    ab = np.zeros(
        (3, 2*N),
        dtype=complex
    )

    for d in range(3):

        ab[2-d, d:] = H[
            order[:2*N-d],
            order[d:]
        ]

    # Calculate only eigenvalues inside the gap

    E = eig_banded(
        ab,
        lower=False,
        eigvals_only=True,
        select="v",
        select_range=(-abs(Delta), abs(Delta))
    )

    return andreev_states(E, Delta)


# 12. Analytical short-junction ABS energy


def short_junction_abs(phi, Delta=0.1, tau=1):

    E_positive = abs(Delta)*np.sqrt(
        1 - tau*np.sin(phi/2)**2
    )

    E_negative = -E_positive

    return E_negative, E_positive


# 13. Lowest positive ABS and its eigenvector


from scipy.linalg import eigh


def lowest_abs_state(
    NL, NN, NR, t=1, mu=0,
    Delta=0.1, phi=0, E_s1=0,
    eps_N=0, t_int=None, tol=1e-10
):

    # Construct the complete BdG Hamiltonian

    H = sns_hamiltonian(
        NL, NN, NR,
        t=t,
        mu=mu,
        Delta=Delta,
        phi=phi,
        E_s1=E_s1,
        eps_N=eps_N,
        t_int=t_int
    )

    # Calculate positive subgap eigenvalues
    # and their corresponding eigenvectors

    E, V = eigh(
        H,
        subset_by_value=(
            tol,
            abs(Delta)-tol
        )
    )

    # Check whether an ABS exists

    if E.size == 0:

        raise ValueError(
            "No positive subgap state found."
        )

    # Select the lowest positive ABS

    E_ABS = E[0]

    psi_ABS = V[:, 0]

    return E_ABS, psi_ABS


# 14. Electron and hole wavefunction weights


def wavefunction_weights(psi):

    # Number of spatial lattice sites

    N = len(psi)//2

    # Extract electron amplitudes

    u = psi[:N]

    # Extract hole amplitudes

    v = psi[N:]

    # Calculate electron probability weights

    Pe = np.abs(u)**2

    # Calculate hole probability weights

    Ph = np.abs(v)**2

    # Calculate total probability weights

    P_total = Pe + Ph

    return Pe, Ph, P_total


# 15. ABS spectrum for a phase sweep


def abs_phase_sweep(
    phi_values, NL, NN, NR,
    t=1, mu=0, Delta=0.1,
    E_s1=0, eps_N=0, t_int=None
):

    phase_data = []
    energy_data = []
    E_lowest = []
    N_positive = []

    for phi in phi_values:

        # Calculate all subgap eigenvalues
        E_ABS = sns_subgap_spectrum(
            NL, NN, NR,
            t=t,
            mu=mu,
            Delta=Delta,
            phi=phi,
            E_s1=E_s1,
            eps_N=eps_N,
            t_int=t_int
        )

        # Store all ABS energies
        for energy in E_ABS:

            phase_data.append(phi)
            energy_data.append(energy)

        # Select positive-energy states
        E_positive = E_ABS[E_ABS > 1e-10]

        N_positive.append(len(E_positive))

        # Find the lowest positive ABS
        if len(E_positive) > 0:

            E_lowest.append(np.min(E_positive))

        else:

            E_lowest.append(np.nan)

    return (
        np.array(phase_data),
        np.array(energy_data),
        np.array(E_lowest),
        np.array(N_positive)
    )


# 16. Normal-state transmission
#     Two-site normal region, half-filling


def normal_transmission_two_site(
    t=1, t_int=1, eps_N=0
):

    # Disconnected interfaces

    if t_int == 0:
        return 0.0

    # Lead self-energy scale

    gamma = t_int**2/t

    # Numerator of transmission expression

    numerator = 4*gamma**2*t**2

    # Denominator

    denominator = (
        (eps_N**2-gamma**2-t**2)**2
        + 4*eps_N**2*gamma**2
    )

    tau = numerator/denominator

    return tau

#17
#  Function	                    Purpose
#sns_banded_hamiltonian()	Efficiently construct the finite SNS matrix
#sns_positive_spectrum()	Calculate all nonnegative BdG energies
#josephson_energy()	Calculate phase-dependent ground-state energy
#josephson_current()	Calculate normalized Josephson current


# 18. Direct banded SNS Hamiltonian

def sns_banded_hamiltonian(
    NL, NN, NR, t=1, mu=0,
    Delta=0.1, phi=0, E_s1=0,
    eps_N=0, t_int=None
):

    # Total number of spatial sites
    N = NL + NN + NR

    # On-site energies relative to mu
    onsite = np.full(
        N, E_s1-mu, dtype=float
    )

    # Additional normal-region potential
    onsite[NL:NL+NN] += eps_N

    # Nearest-neighbor hopping values
    hopping = np.full(
        N-1, t, dtype=float
    )

    # Modify interface hopping
    if t_int is not None:

        hopping[NL-1] = t_int
        hopping[NL+NN-1] = t_int

    # Superconducting pairing profile
    delta = pairing_profile(
        NL, NN, NR,
        Delta=Delta,
        phi=phi
    )

    # Three upper diagonals of BdG matrix
    ab = np.zeros(
        (3, 2*N),
        dtype=complex
    )

    # Main diagonal: electron energies
    ab[2, 0::2] = onsite

    # Main diagonal: hole energies
    ab[2, 1::2] = -onsite

    # First upper diagonal: pairing
    ab[1, 1::2] = delta

    # Second upper diagonal: electron hopping
    ab[0, 2::2] = -hopping

    # Second upper diagonal: hole hopping
    ab[0, 3::2] = hopping

    return ab


# 19. All positive BdG energy eigenvalues


from scipy.linalg import eig_banded


def sns_positive_spectrum(
    NL, NN, NR, t=1, mu=0,
    Delta=0.1, phi=0, E_s1=0,
    eps_N=0, t_int=None
):

    N = NL + NN + NR

    # Construct banded Hamiltonian
    ab = sns_banded_hamiltonian(
        NL, NN, NR,
        t=t,
        mu=mu,
        Delta=Delta,
        phi=phi,
        E_s1=E_s1,
        eps_N=eps_N,
        t_int=t_int
    )

    # Calculate all eigenvalues
    E = eig_banded(
        ab,
        lower=False,
        eigvals_only=True
    )

    # Select nonnegative half of spectrum
    E_positive = E[N:]

    return E_positive



# 20. Phase-dependent Josephson energy


def josephson_energy(
    phi_values, NL, NN, NR,
    t=1, mu=0, Delta=0.1,
    E_s1=0, eps_N=0, t_int=None
):

    # Calculate positive energies
    # at the reference phase phi = 0

    E_reference = sns_positive_spectrum(
        NL, NN, NR,
        t=t,
        mu=mu,
        Delta=Delta,
        phi=0,
        E_s1=E_s1,
        eps_N=eps_N,
        t_int=t_int
    )

    # Lists for storing results
    U_values = []
    spectra = []

    for phi in phi_values:

        # Calculate positive BdG spectrum
        E_positive = sns_positive_spectrum(
            NL, NN, NR,
            t=t,
            mu=mu,
            Delta=Delta,
            phi=phi,
            E_s1=E_s1,
            eps_N=eps_N,
            t_int=t_int
        )

        # Calculate relative grand energy
        U = -np.sum(
            E_positive-E_reference
        )

        # Store results
        U_values.append(U)

        spectra.append(E_positive)

    return (
        np.array(U_values),
        np.array(spectra)
    )


# 21. Normalized Josephson current


def josephson_current(
    phi_values, U_values, Delta
):

    phi_values = np.asarray(phi_values)
    U_values = np.asarray(U_values)

    # Uniform phase spacing
    dphi = phi_values[1]-phi_values[0]

    # Periodic central finite difference
    dU_dphi = (
        np.roll(U_values, -1)
        - np.roll(U_values, 1)
    )/(2*dphi)

    # Normalized Josephson current
    J = 2*dU_dphi/Delta

    return J
# regular semiconducting wire

def H0(n, t=1, E_s1=0):
    E_s1 = 0
    t = 1

    H = np.zeros((n,n),dtype = complex)

    for i in range(n):
        H[i,i] = E_s1
        if i < n-1:
            H[i,i+1] = -t
            H[i+1,i] = -t

    return H

# supercon
