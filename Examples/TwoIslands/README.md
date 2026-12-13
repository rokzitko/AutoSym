# Two islands and a shared screening spin

The [two-island device](https://doi.org/10.1038/s41467-024-47694-7)
motivates a minimal model of two bound quasiparticles coupled to one dot.
Can the spins on separate islands align even if both exchanges to the dot
are antiferromagnetic? A tunable direct exchange provides a way to test
which level crossing is protected.

## A controlled sector of a paired model

Represent each island by one spinful level with a singlet pair field.
Use $`q_i=n_i-1`$, $`P_i^\dagger=f_{i\uparrow}^\dagger f_{i\downarrow}^\dagger`$
and dot spin $\mathbf S$. Energies are in units of the mean dot exchange:

```math
\begin{aligned}
H_0&=5q_d^2+q_d/3+
\sum_{i=L,R}\left[3q_i^2+q_i/5-(P_i^\dagger+P_i)/2\right],
\\ H&=H_0+(1+x)\mathbf S\cdot\mathbf s_L
+(1-x)\mathbf S\cdot\mathbf s_R+j\mathbf s_L\cdot\mathbf s_R.
\end{aligned}
```

Local parities are exact. Work in the three singly occupied levels,
where $`H_0=0`$ and the pair fields are blocked. The charging penalties
place this sector low at the parameters tested. This is an exchange
model of already formed moments; it does not calculate the binding
threshold of a quasiparticle in a microscopic grain.

<!-- calculation -->

Run [`TwoIslands.wl`](TwoIslands.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/TwoIslands/TwoIslands.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = {d[], f[1], f[2]};
local = HubbardAtom[d[], 10, 1/3] + Sum[
  HubbardAtom[f[i], 6, 1/5] - bcs[f[i]]/2, {i, 2}];
left = spinspin[d[], f[1]]; right = spinspin[d[], f[2]];
corr = spinspin[f[1], f[2]];
h = local + (1+x) left + (1-x) right + j corr;
group = FindDiscreteSymmetries[h /. {j -> 1/2, x -> 0}, levels];
swap = unitary[group, {f[a_,i_,s_] :> f[a,3-i,s]}];
lift = ManyBodySymmetry[group, swap];
{sx, sy, sz, ss} = manyspin[levels];
penalty = Total[isozsq /@ levels] + pow[sz-1/2, 2] + ss - 3/4;
rows = Orthogonalize[NullSpace[matrix[penalty, levels]]];
restrict[m_] := rows . m . Transpose[rows];
{labels, vMirror} = Eigensystem[restrict[lift["Matrix"]]];
rows = (Normalize /@ vMirror[[Ordering[labels]]]) . rows;
block = Simplify[restrict[matrix[h, levels]]];
show["Mirror eigenvalues", Sort[labels]];
show["Spin correlations", Simplify[Diagonal[restrict[matrix[corr, levels]]]]];
show["Doublet energies at symmetry", Diagonal[block /. x -> 0]];
show["Gap squared", Factor[Tr[block]^2 - 4 Det[block]]];
```

```text
Mirror eigenvalues: {-1, 1}
Spin correlations: {1/4, -3/4}
Doublet energies at symmetry: {(-4 + j)/4, (-3*j)/4}
Gap squared: 1 - 2*j + j^2 + 3*x^2
```

<!-- end calculation -->

## Why the symmetric spin state is mirror odd

For $x=0$ couple the two island spins to $T=0,1$ and then couple to
the dot to get $F$. The identity
$2\mathbf S\cdot\mathbf T=F(F+1)-T(T+1)-3/4$ gives

| $T$ | $F$ | Energy | Island correlation | Fermionic mirror |
|---:|---:|---:|---:|---:|
| 1 | $1/2$ | $-1+j/4$ | $1/4$ | $-1$ |
| 0 | $1/2$ | $-3j/4$ | $-3/4$ | $+1$ |
| 1 | $3/2$ | $1/2+j/4$ | $1/4$ | $-1$ |

Exchanging the occupied fermion orbitals reverses two creators. That
minus sign reverses the familiar spin-only exchange labels. Below
$j=1$ the lower doublet has a triplet on the islands and correlation
$-1/2$ between the dot and *each* island. Two spins try to screen a single
spin, leaving a residual doublet. This finite overscreened configuration
does not establish a two-channel non-Fermi-liquid fixed point.

## Resolving an avoided crossing

The code selects $F=1/2,M=1/2$ by a null space. In this sector the two
doublets have opposite mirror eigenvalues. The imbalance couples them
by $`x\mathbf S\cdot(\mathbf s_L-\mathbf s_R)`$, which is mirror odd.
In the mirror basis its diagonal vanishes and its off-diagonal magnitude
is $`\sqrt3|x|/2`$. The splitting is

```math
\Delta E=\sqrt{(j-1)^2+3x^2}.
```

At symmetry a common modulation of the exchanges cannot excite the
other doublet; an antisymmetric drive can. At the crossing even a small
static imbalance opens a gap linear in $`|x|`$. The script checks the
fourfold crossing on all 64 states and the ground energy at $j=1/2$.
One extension is to allow symmetric charge transfer to the dot. Local
parities will then fail; the total mirror still separates levels, but the
crossing position must be redetermined.
