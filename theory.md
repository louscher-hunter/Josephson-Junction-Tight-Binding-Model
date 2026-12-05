# Modeling a Josephson Junction with the Tight Binding Model
Fall 2026 Advanced Solid State: Final Project

Hunter Louscher and Raj Bhandari

-----

## Contents:
1. [Tight Binding and LCAO](#tight-binding-and-lcao)
2. [Modeling $`s`$-Wave Superconductivity](#microscopic--wave-superconductivity-model)
3. [Josephson Junction on a Chain](#josephson-junction-on-a-chain)
    - [Finite Conventional Semiconductor](#finite-conventional-semiconductor)
    - [Superconducting Leads](#superconducting-leads)
    - [Stitching It Together](#stitching-it-together)
4. [Results](#results)
## Tight Binding and LCAO

Everything always boils down to solving the Schr&ouml;dinger equation.

$$H\ket{\psi_n}=E_n\ket{\psi_n}$$

Identifying the Hamiltonian that best describes the energy of the system, and a useful basis of candidate states we can work from that quickly converge to the eigenstates $\ket{\psi_n}$.

In a crystal of identical atoms, the potential is periodic: $V(\vec{r}+\vec{R}) = V(\vec{r})$ for any displacement vector between lattice points $\vec{R}$. The eigenfunction for the electrons in the potential is going to have to also be periodic in its magnitude, while the phase needs to linear in $\vec{R}$. In the LCAO approach, we use the sum of wannierized single-atom orbitals shifted to each site in the lattice as our orthonormal basis $\phi_{\alpha}(\vec{r}-\vec{R})$, that is:

$$\ket{\psi_{n\vec{k}}(\vec{r})}=\sum_{\vec{R},\alpha}c_{n\alpha}(\vec{k})e^{i\vec{k}\cdot\vec{R}}\ket{\phi_{\alpha}(\vec{r}-\vec{R})}$$

In a finite crystal where we are close enough to the edge to care about its effects, we lose the assumption of the same amount of each orbital between each lattice site. So we need to break the coefficients $c_{n\alpha}(\vec{k})$ into site-local parts $c_{n\alpha\vec{R}}$:

$$\ket{\psi_{n\vec{k}}(\vec{r})}=\sum_{\vec{R},\alpha}c_{n\alpha\vec{R}}e^{i\vec{k}\cdot\vec{R}}\ket{\phi_\alpha(\vec{r}-\vec{R})}$$

Or we can do a combination of both, where the coefficient $c$ is localized along finite dimensions of the sytem and a function of $\vec{k}$ along infinite dimensions, i.e. $c_{n\alpha z}(k_x,k_y)$. 

In either case, we know $c_{n\alpha}(\vec{k})$ or $c_{n\alpha\vec{R}} = \braket{\phi_{n}(\vec{r}-\vec{R})|\psi_{n\vec{k}}(\vec{r})}$, which we get from the Schr&ouml;dinger equation.

$$\bra{\phi_{n}(\vec{r}-\vec{R})}H\ket{\psi_{n\vec{k}}(\vec{r})}=c_{n\alpha\vec{R}}E_{n\vec{k}}$$

And so now we need to work out how the shape of $H$ and its affect on our vectors. We build it in the basis of [lattice sites]$\otimes$[atomic orbitals]. Examples of effects we would want to track, in somewhat descending order of strength of contribution:

* $\sum_{n,\vec{R}}\epsilon_{n\vec{k}}\hat{n}_{\vec{k}}(\vec{R})$
    * (The sum of energies of each atomic orbital at each location times the number of electrons in that state.)
* $\sum_{mn\vec{R}}t_{mn}(\vec{R})\hat{c}_{n\vec{R}}^{\dagger}\hat{c}_{m\vec{0}}$
    + The energy of/ease with which an electron in state $m$ can "hop" to state $n$ at a site $\vec{R}$ away.
* Interaction: Energy/ease with which a pair of electrons in two states separated by some distance transition to another pair of states in some other locations (or stay the same).
* Etc.

The contributions we need to keep track of come from how complicated our system is, and how far down the list is the effect that causes the phenomenon we want to model appear.

* The ground state $s_1$ is going to be the most commonly occupied state orbital and is often sufficient by sheer relative number of , so we may only need to "iterate" over one value of $n$.
* After some state-dependent distance, orbital wavefunctions decay exponentially, and so the likelihood of an electron in one place tunneling or "hopping" to another drops to a negligible amount, so we often only care about the hopping to nearest, and perhaps next-nearest, neighbors lattice sites.
* Electric potential goes down like $1/r^2$, scaling on top of the exponential rolloff for the wavefunctions, and so likewise may have only a small number of neighbors it affects at all, and a small likelihood of inducing a transition at all: The Hubbard Model only tracks the potential energy of two electrons at neighboring lattice sites *without transitioning*.

All this ends up allowing us to work with a pretty sparse matrix that for some *fairly* large numbers of lattice sites can be solved with a computer or even by hand.
## Microscopic $s$-wave Superconductivity Model
### Normal Stuff:
* Because we are working on a 1d chain we can index lattice sites with the single index $j$, with lattice position vectors along the single dimension $jR_x\hat{x}$.
* Since we are only working with the $s_1$ orbital we can drop the $\alpha$ orbital iteration term altogether.
* We will only worry about nearest-neighbor hopping and so we only need one value for our hopping matrix $t_{jk}(R_x)=-t$ with creation and annihilation only at neighboring sites i.e. $-t\left(c_{j}^{\dagger}c_{j+1}+c_{j+1}^{\dagger}c_j\right)$
* Because wannierized atomic orbitals are orthogonalized over *both* energy and site displacements, we don't need to worry about the superposition overlap energies. That basically gets tucked away into the hopping term $t$.

### Superconductivity
Cooper Pairs are believed to be a primary mechanism giving rise to superconductivity. When two electrons land share a site orbital (which can happen when they have opposite spin), motion of the lattice of positive ions makes this a slightly lower energy state (attractive potential) that makes the situation stable. This means we need to model both spin-up $\uparrow$ and spin-down $\downarrow$ electrons as separate species.

We model the attraction by introducing a simple on-site interaction term $U$ to make any pair of electrons at a site hang out for a bit:

$$-U\sum_{j}(\hat{n}_{j\uparrow}\hat{n}_{j\downarrow})$$

These two electrons form a net spin-0 unit (integer spin means boson!) called a Cooper Pair which, as a unit, is subject to Bosonic Statistics instead of Fermionic Statistics. As Bosons, they are not subject to Pauli Exclusion and thus are free to join the other Cooper Pairs in a condensate reservoir of spinless, $2e^{-}$ charged objects.

Rather than modeling a variable number of Cooper Pairs, we model them as a reservoir that removes and repairs pairs of electrons. This variable population exchanging with a reservoir puts us in the Grand Canonical statistical ensemble, so we choose a fermi level to form an equilibrium state around by introducing a chemical potential $\mu$ for the population of electrons at each site, which for our model can be the same everywhere.

$$-\mu\sum_{j,k}(\hat{n}_{j\uparrow}+\hat{n}_{j\downarrow})$$

The standard construction of the *Bugoliubov-deGennes* (BdG) Hamiltonian

And of course we need to model the cooper pair function: an empty site can gain an $\uparrow$ and $\downarrow$ electron pay from the Cooper Pair reservoir, and a full site can give up its electrons to the reservoir. A more complicated model would consider pairs that don't share a site with coefficients that vary with distance and position, and triplet-state Cooper pairs that could form in a $p$-wave superconductor. For our model we only use electrons that share a site and we govern that process everywhere with the single complex value $\Delta$:

$$-\Delta\sum_{j}\hat{c}_{j\uparrow}\hat{c}_{j,\downarrow}$$

So we need to 

## Josephson Junction on a Chain

### Finite Conventional Semiconductor

### Superconducting Leads

### Stitching it Together

## Results