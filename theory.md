## LCAO and the Tight Binding Model on a uniform 1d chain

Everything always boils down to solving the Schr&ouml;dinger equation.

$$H\ket{\psi_n}=E_n\ket{\psi_n}$$

Identifying the Hamiltonian that best describes the energy of the system, and a useful basis of candidate states we can work from that quickly converge to the eigenstates $\ket{\psi_n}$.

In a crystal of identical atoms, the potential is periodic: $V(\vec{r}+\vec{R}) = V(\vec{r})$ for any displacement vector between lattice points $\vec{R}$. The eigenfunction for the electrons in the potential is going to have to also be periodic in its magnitude, while the phase needs to linear in $\vec{R}$. In the LCAO approach, we use the sum of single-atom orbitals shifted to each site in the lattice as our orthonormal basis $\phi_{\alpha}(\vec{r}-\vec{R})$, that is:

$$\ket{\psi_{n\vec{k}}}=\sum_{\vec{R},\alpha}c_{n\alpha}(\vec{k})e^{i\vec{k}\cdot\vec{R}}\ket{\phi_{\alpha}(\vec{r}-\vec{R})}$$

In a finite crystal where we are close enough to the edge to care about its effects, we lose the assumption of the same amount of each orbital between each lattice site. So we need to break the coefficients $c_{n\alpha}(\vec{k})$ into site-local parts $c_{n\alpha\vec{R}}$:

$$\ket{\psi_{n\vec{k}}(\vec{r})}=\sum_{\vec{R},\alpha}c_{n\alpha\vec{R}}e^{i\vec{k}\cdot\vec{R}}\ket{\phi_\alpha(\vec{r}-\vec{R})}$$

We know $c_{n\alpha\vec{R}} = \braket{\phi_{n}(\vec{r}-\vec{R})|\psi_{n\vec{k}}(\vec{r})}$, which we get from the Schr&ouml;dinger equation.

$$\bra{\phi_{n}(\vec{r}-\vec{R})}H\ket{\psi_{n\vec{k}}(\vec{r})}=c_{n\alpha\vec{R}}E_{n\vec{k}}$$

And so now we need to work out how the shape of $H$ and its affect on our vectors. We build it in the basis of [lattice sites]$\otimes$[atomic orbitals].

