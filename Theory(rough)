# Theory1
## Tight Binding and LCAO

The electronic structure of a crystalline solid can be described by solving the single-particle Schrödinger equation,

$$
\hat{H}\lvert\psi_n\rangle=E_n\lvert\psi_n\rangle,
$$

where $\hat{H}$ is the electronic Hamiltonian, $E_n$ is an energy eigenvalue, and $\lvert\psi_n\rangle$ is the corresponding eigenstate.

For a crystalline solid, the electronic potential satisfies the periodicity condition

$$
V({r}+{R})=V({r}),
$$

where ${R}$ is a lattice translation vector. According to Bloch's theorem, the electronic eigenfunctions of a periodic system can be written as

$$
\psi_{n\mathbf{k}}(\mathbf{r})
=e^{i\mathbf{k}\cdot\mathbf{r}}
u_{n\mathbf{k}}(\mathbf{r}),
$$

where the function $u_{n\mathbf{k}}(\mathbf{r})$ has the same periodicity as the crystal lattice.

### Linear Combination of Atomic Orbitals

The tight-binding approximation describes electronic states using localized orbitals centered at individual lattice sites. In the linear combination of atomic orbitals (LCAO) approach, an electronic wave function is approximated by a superposition of atomic orbitals,

$$
\lvert\psi_n\rangle
=\sum_{j,\alpha}C_{n,j\alpha}
\lvert j,\alpha\rangle,
$$

where $j$ labels the lattice site, $\alpha$ labels the orbital, and $C_{n,j\alpha}$ represents the corresponding expansion coefficient.

The localized basis is defined by

$$
\langle\mathbf{r}\vert j,\alpha\rangle
=\varphi_{\alpha}({r}-{R}_j).
$$

Atomic orbitals centered on different lattice sites are not necessarily orthogonal. In the general LCAO formulation, projecting the Schrödinger equation onto the localized basis gives

$$
\sum_{j,\beta}
H_{i\alpha,j\beta}C_{n,j\beta}
=
E_n\sum_{j,\beta}
S_{i\alpha,j\beta}C_{n,j\beta},
$$

where

$$
H_{i\alpha,j\beta}
=\langle i,\alpha\vert
\hat{H}
\vert j,\beta\rangle
$$

is the Hamiltonian matrix and

$$
S_{i\alpha,j\beta}
=\langle i,\alpha\vert j,\beta\rangle
$$

is the orbital overlap matrix.

Thus, the electronic structure is obtained by solving the generalized eigenvalue problem

$$
HC_n=E_nSC_n.
$$

For simplicity, we adopt an orthonormal localized basis and retain one effective electronic orbital per lattice site. This approximation reduces the overlap matrix to the identity,

$$
S_{ij}=\delta_{ij},
$$

and the eigenvalue problem becomes

$$
HC_n=E_nC_n.
$$

The use of localized orbitals and their connection to Bloch and Wannier functions is discussed in Snoke [1, Section 1.9.2] and Girvin and Yang [2, Section 7.4].

### One-Dimensional Tight-Binding Model

We consider a one-dimensional lattice with lattice constant $a$, such that the position of the $j$th lattice site is

$$
R_j=ja.
$$

Within the single-orbital approximation, the electronic wave function becomes

$$
\lvert\psi_n\rangle
=\sum_{j=1}^{N}C_{n,j}\lvert j\rangle.
$$

The diagonal Hamiltonian matrix elements represent the on-site energies,

$$
\epsilon_j=\langle j\vert\hat{H}\vert j\rangle,
$$

while the off-diagonal matrix elements describe hopping between different lattice sites.

Retaining only nearest-neighbor hopping, we define

$$
-t_j=\langle j\vert\hat{H}\vert j+1\rangle.
$$

The hopping parameter characterizes the coupling between neighboring localized electronic states. In this project, we assume real hopping amplitudes and adopt the convention $t_j>0$.

The resulting real-space tight-binding Hamiltonian is

$$
h=
\begin{pmatrix}
\epsilon_1-\mu & -t_1 & 0 & \cdots & 0\\
-t_1 & \epsilon_2-\mu & -t_2 & \cdots & 0\\
0 & -t_2 & \epsilon_3-\mu & \cdots & 0\\
\vdots & \vdots & \vdots & \ddots & -t_{N-1}\\
0 & 0 & 0 & -t_{N-1} & \epsilon_N-\mu
\end{pmatrix},
$$

where $\mu$ is the chemical potential. Subtracting $\mu$ allows the electronic energies to be measured relative to the chemical potential.

The corresponding matrix elements can be written as

$$
h_{ij}=
(\epsilon_i-\mu)\delta_{ij}
-t_i\delta_{j,i+1}
-t_j\delta_{i,j+1}.
$$

This formulation is particularly useful for finite and spatially nonuniform systems, since the on-site energies and hopping amplitudes can be independently assigned to different regions of the lattice.

### Energy Dispersion of a Uniform Chain

For a uniform periodic chain, the on-site energies and hopping amplitudes are independent of position,

$$
\epsilon_j=\epsilon_0,
\qquad
t_j=t.
$$

The translational symmetry of the system allows the electronic eigenstates to be expressed in Bloch form,

$$
\lvert k\rangle
=\frac{1}{\sqrt{N}}
\sum_j e^{ikja}\lvert j\rangle.
$$

Acting with the tight-binding Hamiltonian on the localized basis gives

$$
h\lvert j\rangle
=(\epsilon_0-\mu)\lvert j\rangle
-t\lvert j-1\rangle
-t\lvert j+1\rangle.
$$

Applying the Hamiltonian to the Bloch state,

$$
h\lvert k\rangle
=
\frac{1}{\sqrt{N}}
\sum_j e^{ikja}
\left[
(\epsilon_0-\mu)\lvert j\rangle
-t\lvert j-1\rangle
-t\lvert j+1\rangle
\right].
$$

Reindexing the neighboring-site contributions gives

$$
h\lvert k\rangle
=
\left[
\epsilon_0-\mu
-t e^{ika}
-t e^{-ika}
\right]\lvert k\rangle.
$$

Using Euler's identity,

$$
e^{ika}+e^{-ika}=2\cos(ka),
$$

we obtain the one-dimensional tight-binding dispersion,

$$
\xi_k=\epsilon_0-\mu-2t\cos(ka).
$$

Choosing the reference on-site energy as $\epsilon_0=0$, the normal-state dispersion becomes

$$
\boxed{\xi_k=-2t\cos(ka)-\mu.}
$$

The wave vector lies within the first Brillouin zone,

$$
-\frac{\pi}{a}\leq k<\frac{\pi}{a}.
$$

For $\mu=0$, the minimum and maximum electronic energies are

$$
\xi_{\mathrm{min}}=-2t,
\qquad
\xi_{\mathrm{max}}=2t.
$$

Therefore, the electronic bandwidth is

$$
W=\xi_{\mathrm{max}}-\xi_{\mathrm{min}}=4t.
$$

At half-filling, the Fermi points satisfy $\xi_{k_F}=0$, giving

$$
k_F=\pm\frac{\pi}{2a}.
$$

### Second-Quantized Tight-Binding Hamiltonian

To incorporate superconducting pairing in the following section, we express the tight-binding Hamiltonian using fermionic creation and annihilation operators.

Let $c_{j\sigma}^{\dagger}$ and $c_{j\sigma}$ denote the creation and annihilation operators for an electron at site $j$ with spin $\sigma$, respectively.

The normal-state Hamiltonian is

$$
\hat{H}_0=
\sum_{j,\sigma}
(\epsilon_j-\mu)c_{j\sigma}^{\dagger}c_{j\sigma}
-\sum_{j,\sigma}
t_j\left(
c_{j\sigma}^{\dagger}c_{j+1,\sigma}
+c_{j+1,\sigma}^{\dagger}c_{j\sigma}
\right).
$$

For the uniform periodic chain, introducing the Fourier transformation

$$
c_{j\sigma}
=
\frac{1}{\sqrt{N}}
\sum_k e^{ikja}c_{k\sigma}
$$

diagonalizes the normal-state Hamiltonian in momentum space,

$$
\boxed{
\hat{H}_0=
\sum_{k,\sigma}
\xi_k c_{k\sigma}^{\dagger}c_{k\sigma}
}
$$

with

$$
\xi_k=-2t\cos(ka)-\mu.
$$

This normal-state tight-binding Hamiltonian provides the starting point for introducing conventional $s$-wave superconducting pairing and constructing the Bogoliubov–de Gennes Hamiltonian in the following section.
## Modeling $s$-wave Superconductivity

Following the tight-binding formulation introduced above, we consider a one-dimensional lattice with one effective orbital per site, nearest-neighbor hopping $t$, lattice constant $a$, and chemical potential $\mu$. The normal-state Hamiltonian is

$$
\hat{H}_0 =
-t\sum_{j,\sigma}
\left(
c_{j\sigma}^{\dagger}c_{j+1,\sigma}
+c_{j+1,\sigma}^{\dagger}c_{j\sigma}
\right)
-\mu\sum_{j,\sigma}
c_{j\sigma}^{\dagger}c_{j\sigma}.
$$

Here, $c_{j\sigma}^{\dagger}$ and $c_{j\sigma}$ are the creation and annihilation operators for an electron at lattice site $j$ with spin $\sigma$, respectively.

For a translationally invariant system, we introduce the Fourier transformation

$$
c_{j\sigma}=\frac{1}{\sqrt{N}}
\sum_k e^{ikja}c_{k\sigma}.
$$

Substituting into the normal-state Hamiltonian gives

$$
\hat{H}_0=\sum_{k,\sigma}
\xi_k c_{k\sigma}^{\dagger}c_{k\sigma},
$$

where the normal-state tight-binding dispersion is

$$
\xi_k=-2t\cos(ka)-\mu.
$$

### Superconducting Pairing

In conventional BCS superconductivity, electrons with opposite momenta and spins form Cooper pairs. For isotropic $s$-wave superconductivity, the superconducting order parameter is independent of momentum and can be expressed as

$$
\Delta=|\Delta|e^{i\phi},
$$

where $|\Delta|$ is the pairing magnitude and $\phi$ is the macroscopic superconducting phase.

Within the mean-field approximation, the superconducting pairing contribution is

$$
\hat{H}_{\Delta}=
\sum_k\left(
\Delta c_{k\uparrow}^{\dagger}
c_{-k\downarrow}^{\dagger}
+\Delta^*c_{-k\downarrow}c_{k\uparrow}
\right).
$$

The first term represents Cooper-pair creation, while the second represents Cooper-pair annihilation. The complete mean-field Hamiltonian, apart from an additive constant, is therefore

$$
\hat{H}=\hat{H}_0+\hat{H}_{\Delta}.
$$

Since the pairing term couples electron creation and annihilation operators, the Hamiltonian is conveniently expressed using the Nambu basis

$$
\hat{\Psi}_k=
\begin{pmatrix}
c_{k\uparrow}\\
c_{-k\downarrow}^{\dagger}
\end{pmatrix}.
$$

### Bogoliubov–de Gennes Hamiltonian

Using the Nambu basis and the fermionic anticommutation relation,

$$
c_{-k\downarrow}^{\dagger}c_{-k\downarrow}
=
1-c_{-k\downarrow}c_{-k\downarrow}^{\dagger},
$$

the Hamiltonian can be expressed, up to an additive constant, as

$$
\hat{H}=\sum_k
\hat{\Psi}_k^{\dagger}
H_{\mathrm{BdG}}(k)
\hat{\Psi}_k,
$$

where

$$
H_{\mathrm{BdG}}(k)=
\begin{pmatrix}
\xi_k & \Delta\\
\Delta^* & -\xi_k
\end{pmatrix}.
$$

Here, we have used the symmetry $\xi_{-k}=\xi_k$. The diagonal elements describe the electron and hole sectors, while the off-diagonal elements represent the superconducting pairing.

This is the Bogoliubov–de Gennes (BdG) Hamiltonian for a uniform one-dimensional $s$-wave superconductor.

### Superconducting Energy Spectrum

The quasiparticle energies are obtained by solving the BdG eigenvalue equation,

$$
H_{\mathrm{BdG}}(k)
\begin{pmatrix}
u_k\\
v_k
\end{pmatrix}
=
E_k
\begin{pmatrix}
u_k\\
v_k
\end{pmatrix}.
$$

The characteristic equation is

$$
\det\left[H_{\mathrm{BdG}}(k)-EI\right]=0.
$$

Expanding the determinant,

$$
(\xi_k-E)(-\xi_k-E)-|\Delta|^2=0,
$$

which gives

$$
E^2=\xi_k^2+|\Delta|^2.
$$

Therefore, the BdG energy eigenvalues are

$$
\boxed{
E_{\pm}(k)=\pm\sqrt{\xi_k^2+|\Delta|^2}
}
$$

or, explicitly in terms of the tight-binding dispersion,

$$
E_{\pm}(k)=
\pm\sqrt{
[-2t\cos(ka)-\mu]^2+|\Delta|^2
}.
$$

This expression agrees with the BCS quasiparticle excitation spectrum discussed in Snoke [1, Section 11.9, Eq. (11.9.15)].

In the absence of superconductivity, $\Delta=0$, the electron and hole branches are

$$
E_e(k)=\xi_k,
\qquad
E_h(k)=-\xi_k.
$$

At half-filling, $\mu=0$, these branches intersect at the Fermi points

$$
k_F=\pm\frac{\pi}{2a}.
$$

When superconducting pairing is introduced, the electron and hole sectors hybridize. At the Fermi points, $\xi_{k_F}=0$, giving

$$
E_{\pm}(k_F)=\pm|\Delta|.
$$

The resulting separation between the positive- and negative-energy branches is

$$
E_{\mathrm{gap}}=2|\Delta|.
$$

The minimum positive quasiparticle excitation energy is $|\Delta|$.

### Electron and Hole Components

The BdG eigenvalue equation also determines the electron and hole amplitudes of each quasiparticle state. For the positive-energy branch,

$$
\xi_k u_k+\Delta v_k=E_k u_k.
$$

Together with the normalization condition

$$
|u_k|^2+|v_k|^2=1,
$$

this gives the BCS coherence factors

$$
|u_k|^2=
\frac{1}{2}
\left(1+\frac{\xi_k}{E_k}\right),
$$

$$
|v_k|^2=
\frac{1}{2}
\left(1-\frac{\xi_k}{E_k}\right),
$$

where

$$
E_k=\sqrt{\xi_k^2+|\Delta|^2}.
$$

At the Fermi points, the quasiparticle has equal electron and hole weights,

$$
|u_{k_F}|^2=|v_{k_F}|^2=\frac{1}{2}.
$$

These components will subsequently be generalized to spatially dependent electron and hole amplitudes when constructing the SNS Josephson junction.

### Characteristic Coherence Length

The characteristic length scale for Andreev quasiparticle propagation is

$$
\xi_A=\frac{\hbar v_F}{|\Delta|},
$$

where the Fermi velocity is obtained from the normal-state dispersion,

$$
v_F=
\frac{1}{\hbar}
\left|
\frac{\partial \xi_k}{\partial k}
\right|_{k=k_F}.
$$

For the half-filled tight-binding chain,

$$
v_F=\frac{2ta}{\hbar}.
$$

Consequently,

$$
\xi_A=\frac{2ta}{|\Delta|}.
$$

Using $t=1$, $\mu=0$, and $|\Delta|=0.1t$, the bulk superconducting gap and characteristic Andreev coherence length are

$$
E_{\mathrm{gap}}=0.2t,
\qquad
\xi_A=20a.
$$

The coherence length provides a characteristic scale for selecting the normal-region length and superconducting lead lengths in the following SNS junction model.

## Josephson Junction on a Chain

Having established the tight-binding Hamiltonian and the Bogoliubov–de Gennes (BdG) description of a uniform $s$-wave superconductor, we now extend the model to a spatially nonuniform superconductor–normal–superconductor (SNS) Josephson junction.

The system consists of a finite normal region connected to two superconducting leads. The superconducting leads have identical pairing magnitudes but possess a relative superconducting phase difference. The objective is to investigate how the electronic excitation spectrum and Josephson current depend on this phase difference, the length of the normal region, and the transparency of the interfaces.

The introduction of interfaces breaks the translational symmetry of the complete system. Consequently, the momentum-space BdG Hamiltonian derived in the previous section must be generalized to a real-space representation.

We adopt the real-space BdG formulation, together with the prescribed superconducting pairing profile.

### Finite Conventional Semiconductor

The central region of the Josephson junction is modeled as a finite one-dimensional tight-binding chain containing $N_N$ lattice sites. Unlike the superconducting regions, the normal region does not possess an intrinsic superconducting pairing potential,

$$
\Delta_N=0.
$$

Using the real-space tight-binding formulation established previously, the normal-region Hamiltonian is

$$
\hat{H}_N=
\sum_{j=1}^{N_N}\sum_{\sigma}
(\epsilon_N-\mu)c_{j\sigma}^{\dagger}c_{j\sigma}
-t_N\sum_{j=1}^{N_N-1}\sum_{\sigma}
\left(
c_{j\sigma}^{\dagger}c_{j+1,\sigma}
+c_{j+1,\sigma}^{\dagger}c_{j\sigma}
\right).
$$

Here, $\epsilon_N$ represents the on-site energy of the normal region, while $t_N$ is its nearest-neighbor hopping parameter.

The corresponding single-particle Hamiltonian is

$$
h_N=
\begin{pmatrix}
\epsilon_N-\mu & -t_N & 0 & \cdots & 0\\
-t_N & \epsilon_N-\mu & -t_N & \cdots & 0\\
0 & -t_N & \epsilon_N-\mu & \cdots & 0\\
\vdots & \vdots & \vdots & \ddots & -t_N\\
0 & 0 & 0 & -t_N & \epsilon_N-\mu
\end{pmatrix}.
$$

Because the isolated normal region is finite, its electronic eigenstates satisfy open boundary conditions. The single-particle eigenvalue equation at site $j$ is

$$
-t_N(C_{j-1}+C_{j+1})
+(\epsilon_N-\mu)C_j
=EC_j,
$$

with boundary conditions

$$
C_0=C_{N_N+1}=0.
$$

The normalized eigenfunctions are

$$
C_j^{(m)}=
\sqrt{\frac{2}{N_N+1}}
\sin\left(\frac{m\pi j}{N_N+1}\right),
$$

where $m=1,2,\ldots,N_N$.

Substituting into the eigenvalue equation gives the discrete energy spectrum

$$
\boxed{
E_m=\epsilon_N-\mu
-2t_N\cos\left(\frac{m\pi}{N_N+1}\right).
}
$$

In the infinite-chain limit, this expression approaches the continuous tight-binding dispersion

$$
\xi_N(k)=\epsilon_N-\mu-2t_N\cos(ka).
$$

The on-site parameter $\epsilon_N$ allows us to control the energetic alignment of the normal-region band relative to the superconducting leads. For example, increasing $\epsilon_N$ shifts the normal-region band upward relative to the Fermi energy and introduces electronic mismatch at the interfaces.

For sufficiently large positive $\epsilon_N-\mu$, the Fermi energy lies below the normal-region band minimum,

$$
\epsilon_N-\mu-2t_N>0.
$$

In this regime, the corresponding infinite normal chain has no propagating electronic states at the Fermi energy, although transmission through a finite region remains possible through tunneling.

The normal region is therefore treated as an effective semiconductor or normal-metal channel whose carrier occupation and transmission properties can be controlled through its on-site energy and hopping amplitude. This single-band approximation does not explicitly describe separate semiconductor conduction and valence bands.

Since $\Delta_N=0$, the BdG Hamiltonian of the isolated normal region is block diagonal,

$$
\boxed{
H_N^{\mathrm{BdG}}=
\begin{pmatrix}
h_N & 0\\
0 & -h_N^*
\end{pmatrix}.
}
$$

The electron and hole sectors are therefore uncoupled within the isolated normal region.

For the initial reference junction, we select

$$
\epsilon_N=0,\qquad t_N=t,\qquad N_N=2.
$$

The effects of varying the normal-region length and on-site energy are investigated in the subsequent numerical calculations.


### Superconducting Leads

The normal region is connected to two conventional $s$-wave superconductors. Ideally, the superconducting leads are semi-infinite, extending from the two interfaces toward opposite spatial directions.

The superconducting order parameters are represented by complex quantities,

$$
\Delta_L=\Delta e^{i\phi_L},
\qquad
\Delta_R=\Delta e^{i\phi_R},
$$

where $\Delta$ is the common pairing magnitude, and $\phi_L$ and $\phi_R$ are the superconducting phases of the left and right leads, respectively.

The relative superconducting phase difference is

$$
\boxed{\phi=\phi_R-\phi_L.}
$$

In the absence of an applied magnetic field, a common global phase can be removed by a gauge transformation. We therefore choose

$$
\phi_L=0,\qquad\phi_R=\phi,
$$

giving

$$
\Delta_L=\Delta,
\qquad
\Delta_R=\Delta e^{i\phi}.
$$

The normal-state Hamiltonian of each superconducting lead is constructed using the same nearest-neighbor tight-binding model,

$$
(h_S)_{ij}
=
-\mu\delta_{ij}
-t(\delta_{i,j+1}+\delta_{i,j-1}).
$$

For a superconducting lead containing $N_S$ lattice sites, the pairing matrix is

$$
D_S=\Delta e^{i\phi_S}I_{N_S},
$$

where $I_{N_S}$ denotes the identity matrix.

The corresponding real-space BdG Hamiltonian of an isolated superconducting lead is

$$
H_S^{\mathrm{BdG}}=
\begin{pmatrix}
h_S & D_S\\
D_S^{\dagger} & -h_S^*
\end{pmatrix}.
$$

Explicitly, the left and right superconducting Hamiltonians are

$$
H_L^{\mathrm{BdG}}=
\begin{pmatrix}
h_L & \Delta I_{N_L}\\
\Delta I_{N_L} & -h_L^*
\end{pmatrix}
$$

and

$$
H_R^{\mathrm{BdG}}=
\begin{pmatrix}
h_R & \Delta e^{i\phi}I_{N_R}\\
\Delta e^{-i\phi}I_{N_R} & -h_R^*
\end{pmatrix}.
$$

Far from the interfaces, both superconducting leads approach the bulk excitation spectrum derived previously,

$$
E_{\pm}(k)=
\pm\sqrt{\xi_k^2+\Delta^2}.
$$

Consequently, propagating bulk quasiparticle states exist outside the superconducting gap, while excitations satisfying

$$
|E|<\Delta
$$

decay inside the superconducting leads.

#### Approximation of Semi-Infinite Leads

To investigate the spatial decay of subgap quasiparticle states, we rearrange the bulk excitation spectrum,

$$
E^2=\xi_k^2+\Delta^2,
$$

giving

$$
\xi_k=\pm i\sqrt{\Delta^2-E^2}
$$

for energies inside the superconducting gap.

Near the Fermi point, the normal-state dispersion can be linearized as

$$
\xi_k\approx\hbar v_F(k-k_F).
$$

Therefore,

$$
k=k_F\pm i\kappa,
$$

where

$$
\kappa=
\frac{\sqrt{\Delta^2-E^2}}{\hbar v_F}.
$$

The imaginary wave vector produces an exponentially decaying quasiparticle amplitude inside the superconductor,

$$
|\Psi(x)|\propto e^{-\kappa x}.
$$

The characteristic amplitude decay length is consequently

$$
\boxed{
\ell_A(E)=
\frac{\hbar v_F}{\sqrt{\Delta^2-E^2}}.
}
$$

Using the characteristic Andreev coherence length established previously,

$$
\xi_A=\frac{\hbar v_F}{\Delta},
$$

this becomes

$$
\ell_A(E)=
\frac{\xi_A}{\sqrt{1-(E/\Delta)^2}}.
$$

For subgap states sufficiently separated from the bulk gap edges, superconducting leads much longer than the decay length provide a reasonable approximation to semi-infinite superconductors.

For the selected parameters,

$$
t=1,\qquad\mu=0,\qquad\Delta=0.1t,
$$

the characteristic coherence length is

$$
\xi_A=20a.
$$

We initially approximate the semi-infinite superconducting leads by finite chains containing

$$
N_L=N_R=300
$$

lattice sites, corresponding to a lead length of approximately

$$
L_S=300a=15\xi_A.
$$

The validity of this approximation can be established through numerical convergence with increasing superconducting lead length. States close to the bulk gap edges require particular attention because their penetration lengths can become large.

Throughout this work, the superconducting pairing magnitude is prescribed rather than determined self-consistently. This approximation is consistent with the fixed pairing profile considered by Beenakker [3].
### Stitching It Together

The complete SNS Josephson junction is constructed by connecting the finite normal region to the left and right superconducting leads through nearest-neighbor interface hopping.

The total number of lattice sites is

$$
N=N_L+N_N+N_R.
$$

#### Normal-State Hamiltonian of the Complete Junction

The normal-state Hamiltonian of the complete system is

$$
\hat{H}_0=
\sum_{j=1}^{N}\sum_{\sigma}
(\epsilon_j-\mu)c_{j\sigma}^{\dagger}c_{j\sigma}
-\sum_{j=1}^{N-1}\sum_{\sigma}
t_j
\left(
c_{j\sigma}^{\dagger}c_{j+1,\sigma}
+c_{j+1,\sigma}^{\dagger}c_{j\sigma}
\right).
$$

The spatially dependent on-site energies are defined as

$$
\epsilon_j=
\begin{cases}
0, & j\in S_L,\\
\epsilon_N, & j\in N,\\
0, & j\in S_R.
\end{cases}
$$

The hopping amplitudes are

$$
t_j=
\begin{cases}
t_{\mathrm{int}}, & j=N_L,\\
t_{\mathrm{int}}, & j=N_L+N_N,\\
t_N, & \text{bonds inside the normal region},\\
t, & \text{bonds inside the superconductors}.
\end{cases}
$$

Here, $t_{\mathrm{int}}$ denotes the hopping amplitude across the two normal–superconducting interfaces.

The complete normal-state Hamiltonian can equivalently be written in block form,

$$
h=
\begin{pmatrix}
h_L & V_{LN} & 0\\
V_{LN}^{\dagger} & h_N & V_{NR}\\
0 & V_{NR}^{\dagger} & h_R
\end{pmatrix},
$$

where $V_{LN}$ and $V_{NR}$ describe the coupling between neighboring regions.

Because only nearest-neighbor hopping is retained, the left interface coupling matrix contains a single nonzero element,

$$
(V_{LN})_{N_L,1}=-t_{\mathrm{int}},
$$

and the right interface coupling matrix contains

$$
(V_{NR})_{N_N,1}=-t_{\mathrm{int}}.
$$

There is no direct hopping between the left and right superconductors.

For the initial reference junction, we assume perfectly matched normal-state interfaces,

$$
\epsilon_N=0,\qquad
t_N=t_{\mathrm{int}}=t.
$$

#### Spatial Superconducting Pairing Matrix

The complete superconducting pairing contribution is

$$
\hat{H}_{\Delta}
=
\sum_{j=1}^{N}
\left(
\Delta_j c_{j\uparrow}^{\dagger}
c_{j\downarrow}^{\dagger}
+
\Delta_j^*c_{j\downarrow}c_{j\uparrow}
\right),
$$

where the spatially dependent pairing potential is

$$
\Delta_j(\phi)=
\begin{cases}
\Delta, & 1\leq j\leq N_L,\\
0, & N_L<j\leq N_L+N_N,\\
\Delta e^{i\phi}, & N_L+N_N<j\leq N.
\end{cases}
$$

The corresponding pairing matrix is

$$
D(\phi)=
\operatorname{diag}
(\Delta_1,\Delta_2,\ldots,\Delta_N).
$$

In terms of the three regions,

$$
D(\phi)=
\begin{pmatrix}
\Delta I_{N_L} & 0 & 0\\
0 & 0_{N_N\times N_N} & 0\\
0 & 0 & \Delta e^{i\phi}I_{N_R}
\end{pmatrix}.
$$

Although the intrinsic pairing potential is zero in the normal region, superconducting pair correlations may be induced through coupling to the superconducting leads. This is the superconducting proximity effect.

#### Complete Bogoliubov–de Gennes Hamiltonian

The momentum-space Nambu basis introduced for the uniform superconductor is generalized to the real-space basis,

$$
\hat{\Psi}=
\begin{pmatrix}
c_{1\uparrow}\\
\vdots\\
c_{N\uparrow}\\
c_{1\downarrow}^{\dagger}\\
\vdots\\
c_{N\downarrow}^{\dagger}
\end{pmatrix}.
$$

Following the real-space formulation of Girvin and Yang [2, Section 20.6], the complete BdG Hamiltonian becomes

$$
\boxed{
H_{\mathrm{BdG}}(\phi)=
\begin{pmatrix}
h & D(\phi)\\
D^{\dagger}(\phi) & -h^*
\end{pmatrix}.
}
$$

We retain the pairing sign convention established in the previous section, which is equivalent to the convention in Ref. [2] under a redefinition of the pairing parameter.

Each block has dimensions $N\times N$, resulting in a complete BdG matrix of dimensions $2N\times2N$.

For the initial model,

$$
N_L=N_R=300,\qquad N_N=2,
$$

we obtain

$$
N=602,
\qquad
H_{\mathrm{BdG}}\in\mathbb{C}^{1204\times1204}.
$$

The BdG eigenvalue equation is

$$
H_{\mathrm{BdG}}(\phi)
\begin{pmatrix}
\mathbf{u}_n\\
\mathbf{v}_n
\end{pmatrix}
=
E_n(\phi)
\begin{pmatrix}
\mathbf{u}_n\\
\mathbf{v}_n
\end{pmatrix}.
$$

This can be expressed as two coupled equations,

$$
h\mathbf{u}_n+D\mathbf{v}_n
=E_n\mathbf{u}_n,
$$

$$
D^{\dagger}\mathbf{u}_n-h^*\mathbf{v}_n
=E_n\mathbf{v}_n.
$$

The eigenvalues describe the phase-dependent quasiparticle excitation spectrum, while the eigenvectors contain the electron and hole amplitudes at each lattice site.

Due to the particle-hole symmetry of the BdG Hamiltonian, an eigenstate at energy $E_n$ has a corresponding partner at energy $-E_n$. In our reduced spin-singlet Nambu basis, the corresponding eigenvectors are related by

$$
\begin{pmatrix}
\mathbf{u}_n\\
\mathbf{v}_n
\end{pmatrix}
\longrightarrow
\begin{pmatrix}
\mathbf{v}_n^*\\
-\mathbf{u}_n^*
\end{pmatrix}.
$$

Furthermore, since

$$
D(\phi+2\pi)=D(\phi),
$$

the energy spectrum is periodic,

$$
E_n(\phi+2\pi)=E_n(\phi).
$$

#### Andreev Bound States

From the bulk superconducting dispersion, propagating quasiparticle states are absent within the energy interval

$$
-\Delta<E<\Delta.
$$

However, when a normal region is introduced between two superconductors, discrete bound states can form inside this gap.

At a normal–superconducting interface, an electron-like excitation with subgap energy can be reflected as a hole-like excitation, accompanied by Cooper-pair transfer into the superconducting condensate. This process is known as Andreev reflection.

In an SNS junction, coherent electron-to-hole and hole-to-electron reflections at opposite interfaces produce discrete Andreev bound states (ABSs).

The phase acquired during ideal Andreev reflection is

$$
\alpha(E)=\cos^{-1}\left(\frac{E}{\Delta}\right).
$$

The corresponding reflection amplitudes at a superconducting interface with phase $\phi_S$ are

$$
r_{he}=e^{-i\alpha(E)}e^{-i\phi_S},
$$

$$
r_{eh}=e^{-i\alpha(E)}e^{i\phi_S}.
$$

An electron-hole round trip through the normal region also introduces a propagation phase,

$$
(k_e-k_h)L\approx\frac{2EL}{\hbar v_F}.
$$

Combining the propagation and reflection phases gives the bound-state quantization condition for a perfectly transparent junction in the Andreev approximation,

$$
\boxed{
\frac{2EL}{\hbar v_F}
-2\cos^{-1}\left(\frac{E}{\Delta}\right)
\pm\phi=2\pi m,
}
$$

where $m$ is an integer.

This condition demonstrates that the Andreev bound state energies depend on both the superconducting phase difference and the normal-region length.

#### Short-Junction Limit and Transmission Probability

For a short Josephson junction,

$$
L\ll\xi_A,
$$

the propagation phase within the normal region can be neglected.

For a perfectly transmitting junction, the resulting BdG energies are

$$
E_A^{\pm}(\phi)=
\pm\Delta\left|\cos\left(\frac{\phi}{2}\right)\right|.
$$

For a junction with finite normal-state transmission probability $\tau$, Beenakker [3, Eq. (14)] derived the more general short-junction expression,

$$
\boxed{
E_A^{\pm}(\phi)=
\pm\Delta
\sqrt{1-\tau\sin^2\left(\frac{\phi}{2}\right)}.
}
$$

The transmission probability satisfies

$$
0\leq\tau\leq1.
$$

For perfect transmission, $\tau=1$, the ideal positive and negative branches approach zero energy at $\phi=\pi$.

For imperfect transmission, $\tau<1$, the minimum positive energy is

$$
E_A(\pi)=\Delta\sqrt{1-\tau}.
$$

Consequently, a finite separation appears between the positive and negative branches at $\phi=\pi$,

$$
\delta E=2\Delta\sqrt{1-\tau}.
$$

Within the ideal short-junction approximation, the transmission probability can be extracted from the ABS energy at $\phi=\pi$,

$$
\boxed{
\tau=
1-\left[\frac{E_A(\pi)}{\Delta}\right]^2.
}
$$

This provides an analytical benchmark for investigating the effects of interface hopping and normal-region on-site energy.

For a finite tight-binding junction, deviations from this expression may arise from finite junction length, energy-dependent normal-state scattering, and ordinary reflection associated with the abrupt superconducting pairing profile. Therefore, transmission values obtained by fitting the numerical spectrum should generally be interpreted as effective short-junction transmission parameters.

#### Long-Junction Limit

When the normal-region length becomes comparable to or larger than the coherence length, the propagation phase cannot be neglected.

For low-energy states, $E\ll\Delta$, we approximate

$$
\cos^{-1}\left(\frac{E}{\Delta}\right)
\approx
\frac{\pi}{2}-\frac{E}{\Delta}.
$$

Substituting into the transparent-junction quantization condition gives

$$
E_m^{\pm}(\phi)
\approx
\frac{\hbar v_F}{2(L+\xi_A)}
\left[(2m+1)\pi\pm\phi\right].
$$

In the asymptotic long-junction limit, $L\gg\xi_A$, this reduces to

$$
\boxed{
E_m^{\pm}(\phi)
\approx
\frac{\hbar v_F}{2L}
\left[(2m+1)\pi\pm\phi\right].
}
$$

The approximate spacing between consecutive Andreev levels within a branch is

$$
\delta E\approx\frac{\pi\hbar v_F}{L}.
$$

Thus, increasing the normal-region length produces additional subgap states and reduces the characteristic energy spacing.

#### Spatial Electron and Hole Weights

The eigenvectors of the real-space BdG Hamiltonian have the form

$$
\Psi_n=
\begin{pmatrix}
u_{n,1}\\
\vdots\\
u_{n,N}\\
v_{n,1}\\
\vdots\\
v_{n,N}
\end{pmatrix}.
$$

The electron and hole probability weights at lattice site $j$ are defined as

$$
P_{e,n}(j)=|u_{n,j}|^2,
$$

$$
P_{h,n}(j)=|v_{n,j}|^2.
$$

The total quasiparticle probability density is

$$
P_n(j)=|u_{n,j}|^2+|v_{n,j}|^2.
$$

The normalization condition requires

$$
\sum_{j=1}^{N}
\left(
|u_{n,j}|^2+|v_{n,j}|^2
\right)=1.
$$

The integrated probability weight within the normal region is

$$
W_N^{(n)}
=
\sum_{j=N_L+1}^{N_L+N_N}
\left(
|u_{n,j}|^2+|v_{n,j}|^2
\right).
$$

The spatial distribution of the BdG eigenvectors can be used to distinguish localized Andreev bound states from extended superconducting lead states. An Andreev bound state is expected to exhibit enhanced probability density near the junction and exponential penetration into the superconducting leads.

The numerical analysis therefore consists of diagonalizing $H_{\mathrm{BdG}}(\phi)$ over a range of superconducting phase differences to obtain the energy spectrum $E_n(\phi)$ and examining the electron and hole components of selected subgap eigenstates.

## Josephson Current

The phase-dependent Andreev bound states provide a microscopic description of the Josephson supercurrent flowing through the normal region.

The equilibrium Josephson current is related to the derivative of the free energy with respect to the superconducting phase difference,

$$
\boxed{
I(\phi)=
\frac{2e}{\hbar}
\frac{\partial F}{\partial\phi}.
}
$$

For the spin-degenerate BdG Hamiltonian considered here, the quasiparticle contribution to the free energy is

$$
F(\phi,T)=
-2k_BT
\sum_{E_n>0}
\ln\left[
2\cosh\left(
\frac{E_n(\phi)}{2k_BT}
\right)
\right]+C,
$$

where $C$ is phase independent for the prescribed pairing magnitude and normal Hamiltonian.

Differentiating with respect to the superconducting phase difference gives

$$
\boxed{
I(\phi,T)=
-\frac{2e}{\hbar}
\sum_{E_n>0}
\tanh\left(
\frac{E_n(\phi)}{2k_BT}
\right)
\frac{\partial E_n}{\partial\phi}.
}
$$

The expression is consistent with the excitation-spectrum formulation of the Josephson current discussed by Beenakker [3, Eq. (3)].

At zero temperature, away from exact zero-energy degeneracies, the expression simplifies to

$$
\boxed{
I(\phi)=
-\frac{2e}{\hbar}
\sum_{E_n>0}
\frac{\partial E_n}{\partial\phi}.
}
$$

For the finite-lead model, the sum should include all positive BdG eigenvalues, rather than only the subgap Andreev bound states, since states outside the superconducting gap may also contribute to the current.

Numerically, defining

$$
S(\phi)=\sum_{E_n>0}E_n(\phi),
$$

the derivative can be approximated using central finite differences,

$$
I(\phi_j)\approx
-\frac{2e}{\hbar}
\frac{S(\phi_{j+1})-S(\phi_{j-1})}
{2\delta\phi}.
$$

