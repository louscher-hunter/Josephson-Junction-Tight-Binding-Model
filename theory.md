# Modeling a Josephson Junction with the Tight Binding Model
Fall 2026 Advanced Solid State: Final Project

Hunter Louscher and Raj Bhandari

-----

Contents:
1. [Tight Binding and LCAO](#tight-binding-and-lcao)
2. [Modeling $s$-Wave Superconductivity](#modeling--wave-superconductivity)
3. [Josephson Junction on a Chain](#josephson-junction-on-a-chain)
    - [Finite Conventional Semiconductor](#finite-conventional-semiconductor)
    - [Superconducting Leads](#superconducting-leads)
    - [Stitching It Together](#stitching-it-together)


## Tight Binding and LCAO

Everything always boils down to solving the Schr&ouml;dinger equation.

$$H\ket{\psi_n}=E_n\ket{\psi_n}$$

Identifying the Hamiltonian that best describes the energy of the system, and a useful basis of candidate states we can work from that quickly converge to the eigenstates $\ket{\psi_n}$.

In a crystal of identical atoms, the potential is periodic: $V(\vec{r}+\vec{R}) = V(\vec{r})$ for any displacement vector between lattice points $\vec{R}$. The eigenfunction for the electrons in the potential is going to have to also be periodic in its magnitude, while the phase needs to linear in $\vec{R}$. In the LCAO approach, we use the sum of single-atom orbitals shifted to each site in the lattice as our orthonormal basis $\phi_{\alpha}(\vec{r}-\vec{R})$, that is:

$$\ket{\psi_{n\vec{k}}(\vec{r})}=\sum_{\vec{R},\alpha}c_{n\alpha}(\vec{k})e^{i\vec{k}\cdot\vec{R}}\ket{\phi_{\alpha}(\vec{r}-\vec{R})}$$

In a finite crystal where we are close enough to the edge to care about its effects, we lose the assumption of the same amount of each orbital between each lattice site. So we need to break the coefficients $c_{n\alpha}(\vec{k})$ into site-local parts $c_{n\alpha\vec{R}}$:

$$\ket{\psi_{n\vec{k}}(\vec{r})}=\sum_{\vec{R},\alpha}c_{n\alpha\vec{R}}e^{i\vec{k}\cdot\vec{R}}\ket{\phi_\alpha(\vec{r}-\vec{R})}$$

Or we can do a combination of both, where the coefficient $c$ is localized along finite dimensions of the sytem and a function of $\vec{k}$ along infinite dimensions, i.e. $c_{n\alpha z}(k_x,k_y)$. 

In either case, we know $c_{n\alpha}(\vec{k})$ or $c_{n\alpha\vec{R}} = \braket{\phi_{n}(\vec{r}-\vec{R})|\psi_{n\vec{k}}(\vec{r})}$, which we get from the Schr&ouml;dinger equation.

$$\bra{\phi_{n}(\vec{r}-\vec{R})}H\ket{\psi_{n\vec{k}}(\vec{r})}=c_{n\alpha\vec{R}}E_{n\vec{k}}$$

And so now we need to work out how the shape of $H$ and its affect on our vectors. We build it in the basis of [lattice sites]$\otimes$[atomic orbitals]. Examples of effects we would want to track, in somewhat descending order of strength of contribution:

* $\sum_{n,\vec{R}}\epsilon_{n\vec{k}}\hat{n}_{\vec{k}}(\vec{R})$
    * (The sum of energies of each atomic orbital at each location times the number of electrons in that state.)
* $\sum_{mn\vec{R}}t_{mn}(\vec{R})\hat{c}_{n\vec{R}}^\dagger \hat{c}_{m\vec{0}}$
    + The energy of/ease with which an electron in state $m$ can "hop" to state $n$ at a site $\vec{R}$ away.
* Interaction: Energy/ease with which a pair of electrons in two states separated by some distance transition to another pair of states in some other locations (or stay the same).
* Etc.

The contributions we need to keep track of come from how complicated our system is, and how far down the list is the effect that causes the phenomenon we want to model appear.

* The ground state $s_1$ is going to be the most commonly occupied state orbital and is often sufficient by sheer relative number of , so we may only need to "iterate" over one value of $n$.
* After some state-dependent distance, orbital wavefunctions decay exponentially, and so the likelihood of an electron in one place tunneling or "hopping" to another drops to a negligible amount, so we often only care about the hopping to nearest, and perhaps next-nearest, neighbors lattice sites.
* Electric potential goes down like $1/r^2$, and so likewise may have only a small number of neighbors it affects at all, and a small likelihood of inducing a transition at all: The Hubbard Model only tracks the potential energy of two electrons at neighboring lattice sites *without transitioning*.

All this ends up allowing us to work with a pretty sparse matrix that for some *fairly* large numbers of lattice sites can be solved with a computer or even by hand.

## Modeling $s$-wave Superconductivity

## Josephson Junction on a Chain

### Finite Conventional Semiconductor

### Superconducting Leads

### Stitching it Together


