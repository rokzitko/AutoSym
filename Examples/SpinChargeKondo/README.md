# Exchanging spin and charge

One repulsive and one attractive Anderson site couple to the same
channel, as in the [spin–charge Kondo problem](https://doi.org/10.1103/PhysRevB.74.224411).
Can an experiment on charge fluctuations stand in for spin spectroscopy?
The answer depends on the state of the sample as well as on the Hamiltonian.

## A unitary change of species

Let $`q_i=n_i-1`$, $U=3$, $V=1$ and define

```math
H=\frac U2(q_1^2-q_2^2)
+V\sum_{i=1}^2\sum_\sigma(d_{i\sigma}^\dagger f_{0\sigma}+\mathrm{H.c.})
+H_{\mathrm{chain}}.
```

Use one site initially, then add a second with hopping 2. Interchange the
dots on both spins, exchange particles and holes on the down spin, and
give down holes on bath site $n$ the sign $(-1)^{n+1}$. Search the finite
group and select this unitary by its action on the annihilators.

<!-- calculation -->

Run [`SpinChargeKondo.wl`](SpinChargeKondo.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/SpinChargeKondo/SpinChargeKondo.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = {d[1], d[2], f[0]};
h = HubbardAtom[d[1], 3] + HubbardAtom[d[2], -3] +
  hop[d[1], f[0]] + hop[d[2], f[0]];
group = FindDiscreteSymmetries[h, levels];
rules = {d[t_,i_,UP] :> d[t,3-i,UP],
  d[t_,i_,DO] :> d[1-t,3-i,DO],
  f[t_,i_,DO] :> (-1)^(i+1) f[1-t,i,DO]};
dual = unitary[group, rules];
sz = spinz[d[1]]; iz = (number[d[2]] - 1)/2;
mapped = Expand[SymmetryAction[sz, dual] - iz] === 0;
show["Local spin maps to isospin", mapped];
show["Parity sign", dual["ParitySign"]];
h2 = h + 2 hop[f[0], f[1]];
paired = {CommutantDimensions[h, levels]["ParityPaired"],
  CommutantDimensions[h2, Append[levels, f[1]]]["ParityPaired"]};
show["Paired with one, two bath sites", paired];
```

```text
Local spin maps to isospin: True
Parity sign: -1
Paired with one, two bath sites: {True, False}
```

<!-- end calculation -->

## A response identity

On one site the partial particle-hole map interchanges $S^z$ and
$I^z=q/2$. The operator identity $(2S^z)^2+q^2=1$ follows on the four
local states. Each repulsion becomes an attraction plus a constant; the
two constants cancel after the swap. Reordering the transformed hopping
produces a minus sign, canceled by the opposite signs on neighboring sites.
This proves invariance for *any* length of real nearest-neighbor chain
with zero site energies.

Let $X$ implement this transformation and take a stationary density matrix
$\rho$ with $X\rho X^\dagger=\rho$, for example the full Gibbs ensemble.
For $`\chi_{AB}^R(t)=-i\theta(t)\mathop{\mathrm{Tr}}\rho[A(t),B]`$, inserting
$X^\dagger X$ and commuting $X$ through the propagator gives

```math
\chi^R_{S_1^z S_1^z}(\omega)=\chi^R_{I_2^z I_2^z}(\omega)
=\tfrac14\chi^R_{n_2n_2}(\omega).
```

The same factor holds for the connected imaginary-time correlation.
It is the square of the factor in $I^z$, independent of the bandwidth.
This is stronger than equality of two fitted low-energy scales, but
requires equal contacts, opposite interactions and symmetric gates.

## A degeneracy that depends on chain length

One down mode changes particle to hole per spinful level. With $L$ levels,
$X(-1)^N X^\dagger=(-1)^L(-1)^N$. At odd $L$ every energy occurs equally
often in both parities. At even $L$ the identity does not require this,
and the second calculation disproves it for that chain. A density matrix
restricted to one parity at odd $L$ is not invariant: then the response
on the right is in the **other** parity sector.

The checks independently conjugate the Hamiltonian and spin matrices,
and compare parity characteristic polynomials. To probe imperfect tuning,
add a field $`hS_1^z`$ and a gate $`g(n_2-1)`$: the two perturbations are
exchanged if $h=2g$. A field alone breaks the interchange.
