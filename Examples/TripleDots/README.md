# Three spinless dots and conjugate multiplets

The [spinless triple-dot proposal](https://doi.org/10.1103/PhysRevB.87.035135)
uses capacitive interactions rather than interdot tunneling. Three
degenerate one-electron states suggest an SU(3) impurity. Does the
symmetry also act on tunneling into the leads?

## Separate the atom from its contacts

Take spinless dots $`d_i`$ and matching bath modes $`f_i`$, $i=1,2,3$.
In the script these are `c[1]` through `c[3]` and `c[4]` through `c[6]`.
Set $`N=\sum_i n_i`$ and

```math
H_d=-N+2\sum_{i\lt j} n_i n_j=N(N-2),\qquad
H=H_d+\sum_i V_i(d_i^\dagger f_i+\mathrm{H.c.}).
```

Decompose the **atom** first. Then add the contacts with $`V_i=1`$.
Perturb the interaction of dots 1 and 2, double the third hopping, or
set the three hoppings to $(1,2,3)$, one change at a time.

<!-- calculation -->

Run [`TripleDots.wl`](TripleDots.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/TripleDots/TripleDots.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
dots = c /@ Range[3]; bath = c /@ Range[4, 6];
levels = Join[dots, bath];
n = number /@ dots;
atom = -Total[n] + 2 Total[nc @@@ Subsets[n, {2}]];
r = FindSymmetries[atom, dots];
show["Atomic algebra", r["LieAlgebra"]];
content = Sort[Function[m,
  {First[Cases[m["States"], vc[a__] :> Total[{a}], Infinity]],
    m["Dimension"], m["DynkinLabels"]}] /@ IrrepDecomposition[r]];
show["{N, dimension, labels}", content];
links = Table[hop[c[i], c[i+3]], {i, 3}];
h = atom + Total[links];
dims = Table[FindSymmetries[h + perturb, levels]["Dimension"],
  {perturb, {0, nc[n[[1]], n[[2]]], links[[3]], {0,1,2} . links}}];
show["Dimensions with perturbations", dims];
```

```text
Atomic algebra: "u(1) + su(3)"
{N, dimension, labels}: {{0, 1, {0, 0}}, {1, 3, {1, 0}}, {2, 3, {0, 1}}, {3, 1, {0, 0}}}
Dimensions with perturbations: {9, 5, 5, 3}
```

<!-- end calculation -->

## Same dimension, different charge and representation

The $N$-particle subspace is the exterior power of the one-electron
space. At $N=1$ it is the fundamental $\mathbf3$; at $N=2$ the tensor
$`\epsilon_{ijk}d_j^\dagger d_k^\dagger/2`$ transforms as the conjugate
$\overline{\mathbf3}$. They have Dynkin labels $(1,0)$ and $(0,1)$ up to
interchanging the simple roots. Empty and full states are SU(3) singlets.
The determinant of a general U(3) matrix distinguishes the full state
from the vacuum. The script reads $N$ from the occupations of the
highest-weight states, independent of the normalization of the center.

The atomic energies at $N=0,1,2,3$ are $0,-1,0,3$. Thus an accidental
coincidence between the vacuum and a triplet cannot justify putting
them into the same representation. From an incoherent mixture of the
three ground states a particular dot has removal weight $1/3$ and addition
weight $2/3$, both at excitation cost 1. These atomic weights follow
from $`\langle n_i\rangle=1/3`$ and the anticommutation sum rule.

## The bath test

Joint rotations generated in the complexified algebra by
$`d_i^\dagger d_j+f_i^\dagger f_j`$ preserve the hybridization if the
real positive $`V_i`$ and $`V_j`$ agree. The mixed commutator is proportional
to $`V_i-V_j`$. A distinct $`U_{12}`$ preserves rotations of flavors 1 and 2
because $`n_1n_2=(n_1+n_2)(n_1+n_2-1)/2`$. Either single perturbation leaves
$\mathfrak u(2)\oplus\mathfrak u(1)$; three distinct hoppings leave three
charges. The script checks the atomic eigenvalues and a specific broken
transfer directly.

**Further test.** Extend each channel by one site. Identical tails respect
the joint action; different dispersions need not. If the microscopic
dimensions fall to three, a low-temperature SU(3) regime is still a
dynamical possibility. Testing that requires scale-dependent spectra or
correlators, not just tuning the bare addition energies.
