# Assisted hopping and a nonlinear reflection

The [assisted-hopping Anderson model](https://doi.org/10.1088/1367-2630/16/5/055001)
changes one tunneling amplitude according to the occupation of the
opposite spin. It gives a simple way to test whether an operator cutoff
can hide the elementary excitations.

## Two tunneling paths

Take a zero-energy bath orbital and unit bare hopping:

```math
H(x)=\frac U2(n_d-1)^2+
\sum_\sigma(1-x n_{d\bar\sigma})
(d_\sigma^\dagger f_\sigma+f_\sigma^\dagger d_\sigma).
```

The paths $0\leftrightarrow1$ and $1\leftrightarrow2$ on the dot have
amplitudes $1$ and $1-x$. Start with the quartic projector
$`D=n_{d\uparrow}n_{d\downarrow}`$. With a level spacing chosen so that
the free bonding energies are $\pm1$, ask for a field at frequency $+1$.

<!-- calculation -->

Run [`AssistedHopping.wl`](AssistedHopping.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/AssistedHopping/AssistedHopping.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = {d[], f[]};
double = hubbard[d[]];
dual = 1 - 2 double;
h = HubbardAtom[d[], u] + Sum[
  nc[1 - x number[d[], 1-s], hop[d[], f[], s]], {s, {UP, DO}}];
show["Projector conserved at x=0,1,2",
  Table[ConservedQ[h /. x -> a, double], {a, 0, 2}]];
show["Reflection", Expand[nc[dual, h, dual] - (h /. x -> 2-x)] === 0];
charges = FindConservedOperators[h /. {x -> 1, u -> 3}, levels, 4];
show["Even integrals through degree four", charges["Dimension"]];
h2 = h /. {x -> 2, u -> 0};
dressed = nc[1 - 2 number[d[], DO], d[CR, UP]] + f[CR, UP];
search[k_] := FindEigenoperators[h2, levels, k,
  "Parity" -> -1, "Frequency" -> 1];
show["Linear, up to cubic at +1", {search[1]["Dimension"],
  search[3]["Dimension"]}];
```

```text
Projector conserved at x=0,1,2: {False, True, False}
Reflection: True
Even integrals through degree four: 18
Linear, up to cubic at +1: {0, 4}
```

<!-- end calculation -->

## A fixed point and two equivalent Hamiltonians

Only the second path changes $D$, so $`[H(x),D]=(1-x)[H(0),D]`$.
At $x=1$ the doubly occupied dot forms a dynamically disconnected sector.
The script subtracts the normalized trace $1/4$ from $D$ and checks by
matrix rank that it lies in the discovered even space through degree four.
Counting integrals alone would not identify this projector.

The Hermitian involution $R=1-2D$ changes only the sign of the doubly
occupied dot state. Its exact action is

```math
R d_\sigma R=(1-2 n_{d\bar\sigma})d_\sigma,\qquad
R H(x) R=H(2-x).
```

It commutes with the bath and all dot densities. Consequently the
equilibrium charge and spin spectra agree at reflected couplings if the
ensemble is transformed as well. A **bare dot electron** must be compared
to the dressed electron at the reflected point. A discrete search confined
to linear transformations of fields cannot generate $R$ this way.

## From a free fermion to a cubic field

For $U=0,x=0$ the symmetric creator has energy $+1$. Conjugate it by $R$
to obtain at $x=2$

```math
p_\uparrow^\dagger=
\frac{(1-2n_{d\downarrow})d_\uparrow^\dagger+f_\uparrow^\dagger}{\sqrt2}.
```

The script tests the unnormalized numerator, whose anticommutator with
its adjoint is 2. At $+1$ the four independent fields are the creators
of the positive orbital and annihilators of the negative orbital for
both spins, all transformed by $R$. None is purely linear. A normalized
$`p_\uparrow`$ has a unit-weight line at $+1$. This free-point result
does not assume a sharp ladder at nonzero $U$.

**Extension.** Add a second real bath hopping and a gate. The reflection
still holds because the new terms commute with $D$. Diagonalize the
three-level problem at $U=0$ before dressing its fields. A dot pair
source, by contrast, changes sign under the reflection.
