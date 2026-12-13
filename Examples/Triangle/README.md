# Pair ladders around a triangle

A triangular cluster frustrates the alternating signs of the usual
Hubbard pair operator. A flux can remove that obstruction. This calculation
combines the [triangular impurity geometry](https://doi.org/10.1103/PhysRevB.77.245112)
with [Zhai's generalized pairing condition](https://doi.org/10.1103/PhysRevB.71.012512).
It concerns the cluster and an attached bond, not the continuum phase diagram.

## Finding a flux without scanning angles

For $`q_i=n_i-1`$ and oriented bonds $(12),(23),(31)$ use

```math
H=\sum_i\left(\frac{3}{2}q_i^2+\delta q_i\right)
+\sum_{(ij),\sigma}(t_{ij}d_{i\sigma}^\dagger d_{j\sigma}+\mathrm{H.c.}),
\qquad (t_{12},t_{23},t_{31})=(1,1,x+i).
```

Varying real $x$ changes both the phase and the modulus of the closing
link. No link vanishes. This path is polynomial, so the scan is exact.
First set $\delta=0$, then impose the special hopping and shift every gate
to $\delta=2/5$.

<!-- calculation -->

Run [`Triangle.wl`](Triangle.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/Triangle/Triangle.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = d /@ Range[3];
h = Total[HubbardAtom[#, 3] & /@ levels] +
  hop[d[1], d[2]] + hop[d[2], d[3]] + genhop[x + I, d[3], d[1]];
scan = FindSymmetryEnhancements[h, levels, x];
show["Generic dimension", scan["GenericDimension"]];
show["Enhanced {x, dim}", Lookup[#, {"Value", "Dimension"}] & /@
  scan["Enhancements"]];
hd = (h /. x -> 0) + 2/5 (Total[number[levels]] - 3);
eta = {1, -1, 1} . isospinplus[levels];
raised = FindEigenoperators[hd, levels, "Frequency" -> 4/5];
show["Raising space dimension", raised["Dimension"]];
show["Pair ladder", Expand[komutator[hd, eta] - 4/5 eta] === 0];
```

```text
Generic dimension: 4
Enhanced {x, dim}: {{0, 6}}
Raising space dimension: 1
Pair ladder: True
```

<!-- end calculation -->

## Closing the loop

Try $`\eta^+=\sum_i z_i d_{i\uparrow}^\dagger d_{i\downarrow}^\dagger`$.
The bond commutator creates a singlet across that bond with coefficient
$`t_{ij}z_j+t_{ij}^*z_i`$. Singlets on different bonds are independent.
Consequently one must propagate the phases according to

```math
\frac{z_j}{z_i}=-\frac{t_{ij}^*}{t_{ij}},\qquad
1=(-1)^3 e^{-2i\Phi},\quad \Phi=\arg(t_{12}t_{23}t_{31}).
```

The condition is $\Phi=\pi/2\bmod\pi$, independent of the positive
bond moduli. Here $x=0$ and $z=(1,-1,1)$. The same result therefore
holds at fixed hopping magnitude. Normalizing $`|z_i|=1`$ gives
$`[\eta^+,\eta^-]=2\eta^z`$ with $`\eta^z=\sum_i q_i/2`$.
Empty and double states have the same interaction energy, so the
uniform gate alone gives $`[H,\eta^+]=2\delta\eta^+`$. At zero gate the
two additional Hermitian generators account for the full dimension jump.

**Pair spectroscopy.** Starting at the vacuum, at most three pairs can
be added, with equal energy spacing $4/5$. In a general state the
absorption weight of this particular source is proportional to
$\langle\eta^-\eta^+\rangle$; a highest-weight state gives no line.
A spatially uniform pair probe need not select this mode.

**Check and extension.** The script checks the two brackets in the
original fields. A new real bond at site 1 forces $`z_f=-1`$; the ladder
extends if the new site also has detuning $2/5$. A zero-detuning lead
fails this test at nonzero frequency. On a network propagate $`z_i`$ on
a spanning tree and test each remaining bond, including its phase.
