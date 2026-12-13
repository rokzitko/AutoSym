# Blocking on a floating superconducting island

Pairing on a [floating island](https://doi.org/10.1103/PhysRevB.104.L241409)
can conserve the total number exactly. In a [flat band](https://doi.org/10.1103/PhysRevB.106.024513)
the choice of single-particle orbitals is also important. Which orbital
can remain blocked when both original orbitals tunnel to the dot?

## A two-orbital Richardson grain

Let $`N_g=n_1+n_2`$, $`P^\dagger=\sum_i f_{i\uparrow}^\dagger f_{i\downarrow}^\dagger`$
and $`q_d=n_d-1`$. Use

```math
\begin{aligned}
H_b &=\tfrac52 q_d^2+\tfrac13 q_d+
\sum_{i,\sigma}(d_\sigma^\dagger f_{i\sigma}+\mathrm{H.c.}),
\\ H &= H_b-P^\dagger P+2(N_g-2)^2.
\end{aligned}
```

The attraction includes the diagonal pair terms. First lift the degeneracy
by adding $`n_1-n_2`$. In a separate comparison replace both the attraction
and charging energy by a phase-fixed source $-P^\dagger-P$. This comparison
tests symmetry; the two pairing strengths have not been matched by a gap
equation.

<!-- calculation -->

Run [`Island.wl`](Island.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/Island/Island.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
grain = {f[1], f[2]}; levels = Prepend[grain, d[]];
ng = Total[number[grain]];
nt = number[d[]] + ng;
pair = Total[isospinplus[grain]];
base = HubbardAtom[d[], 5, 1/3] + hop[d[], f[1]] + hop[d[], f[2]];
h = base - nc[pair, conj[pair]] + 2 pow[ng - 2, 2];
bcsModel = base - Total[bcs /@ grain];
odd = (ng - hop @@ grain)/2;
blocked = 2 odd - pow[odd, 2];
split = h + number[f[1]] - number[f[2]];
table = Table[{FindSymmetries[k, levels]["Dimension"],
  ConservedQ[k, nt], ConservedQ[k, blocked], ConservedQ[k, odd]},
  {k, {h, split, bcsModel}}];
show["{dim, total N, blocked, odd N}", table];
```

```text
{dim, total N, blocked, odd N}: {{7, True, True, False}, {4, True, False, False}, {7, False, True, False}}
```

<!-- end calculation -->

## Blocking is a projector

In the isolated reduced pairing Hamiltonian, a singly occupied level can
neither emit nor accept a pair. Its projector is
$`B_i=n_i(2-n_i)`$. Contact tunneling spoils that argument in the original
basis. Rotate both spins by the same real orthogonal matrix to form
$`b=(f_1+f_2)/\sqrt2`$ and $`a=(f_1-f_2)/\sqrt2`$. The pair sum is invariant
because the two orbital matrices contract to the identity:

```math
P^\dagger=b_\uparrow^\dagger b_\downarrow^\dagger+
a_\uparrow^\dagger a_\downarrow^\dagger .
```

Only $b$ tunnels. The dark orbital $a$ exchanges pairs and hence has
no sharp number in general. Its projector $`B_a`$ survives, as does its
spin. In the flat number-conserving problem there are separate spin
rotations on $a$ and on the rest, plus total charge. For the phase-fixed
model total charge is lost but the decoupled paired orbital has a
conserved pseudospin component along the pair field. Both dimensions are
seven. The equal counts conceal different operators.

## A spectroscopic distinction

The exchange of the original orbitals is $`1-2B_a`$. A dot electron preserves
this label, so it cannot change the blocked sector. A probe on only one
original grain orbital contains a dark component and can do so. The
perturbation $`n_1-n_2`$ becomes a bright–dark hopping, releasing this
restriction while preserving total number. Separately, the mean-field
source can connect different even total charges.

The script tests idempotence, checks that the original orbital is not
blocked, and compares the discovered reflection to the polynomial on the
entire Fock space. As a follow-up, try unequal **real** contacts in the
flat band. Rotating to their normalized direction preserves the pair sum;
generic relative complex phases require a new check.
