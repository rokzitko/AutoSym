# A spin-one adsorbate and its auxiliary states

Anisotropy splits the inelastic lines of a magnetic atom on a surface.
Following the [magnetic-impurity problem](https://doi.org/10.1103/PhysRevB.78.224404),
consider an isolated spin with

```math
H_A=D S_z^2+E(S_x^2-S_y^2).
```

Can one infer the easy axis from an enlarged fermionic symmetry algebra?
The test below shows why the physical subspace matters.

## An exact embedding

The local-moment search allows one Cartesian component per moment in
each monomial. Instead realize $`\mathbf S=\mathbf s_1+\mathbf s_2`$ with
two spinful fermion levels and **project** onto $S^2=2$. This triplet
necessarily has one fermion per level. Add $-5S^2$ and the auxiliary
energies $`7q_1^2+11q_2^2+q_1/5+q_2/3`$, $`q_i=n_i-1`$. These commute with
$S^2$ and contribute just $-10$ in the triplet. No large-energy limit is
needed. Use $D=3$, with `x` denoting $E$.

<!-- calculation -->

Run [`Anisotropy.wl`](Anisotropy.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/Anisotropy/Anisotropy.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = {d[1], d[2]};
{sx, sy, sz, ss} = manyspin[levels];
anis = 3 pow[sz, 2] + x (pow[sx, 2] - pow[sy, 2]);
h = anis - 5 ss + HubbardAtom[d[1], 14, 1/5] +
  HubbardAtom[d[2], 22, 1/3];
scan = FindSymmetryEnhancements[h, levels, x];
show["Enhanced E", Sort[Lookup[scan["Enhancements"], "Value"]]];
show["Axes at E=-D,0,D", Table[ConservedQ[h /. x -> e, axis],
  {e, {-3, 0, 3}}, {axis, {sx, sy, sz}}]];
t = matrix[ss, levels];
triplet = Orthogonalize[NullSpace[t - 2 IdentityMatrix[16]]];
project[op_] := triplet . matrix[op, levels] . Transpose[triplet];
{energies, vec} = Eigensystem[project[anis /. x -> 1]];
vec = Normalize /@ vec[[Ordering[energies]]];
show["Triplet energies", Sort[energies]];
lines = (Abs[vec . project[#] . First[vec]]^2 &) /@ {sx, sy, sz};
show["Weights from ground state (x,y,z)", lines];
extra = {spinx[d[1]] - spinx[d[2]], spiny[d[1]] - spiny[d[2]]};
show["{integral, preserves spin} at -7,+7", MapThread[
  {ConservedQ[h /. x -> #1, #2], ConservedQ[ss, #2]} &,
  {{-7, 7}, extra}]];
```

```text
Enhanced E: {-7, -3, 0, 3, 7}
Axes at E=-D,0,D: {{True, False, False}, {False, False, True}, {False, True, False}}
Triplet energies: {0, 2, 4}
Weights from ground state (x,y,z): {{0, 0, 1}, {0, 1, 0}, {0, 0, 0}}
{integral, preserves spin} at -7,+7: {{True, False}, {True, False}}
```

<!-- end calculation -->

## Five roots, three physical axes

The anisotropy tensor is diagonal with entries $(E,-E,D)$. A repeated
eigenvalue permits rotations about the remaining axis, giving $x,z,y$
at $E=-D,0,D$, respectively. At the origin all three rotations survive.
For generic $D,E$ the three half turns remain. For example $`R_z(\pi)`$
negates $`S_x,S_y`$ and preserves $`S_z`$; the script locates this action in
the discrete group.

The two extra roots can be derived before projection. Apart from on-site
scalars the exchange coefficients of $`s_{1a}s_{2a}`$ are
$2(E-5,-E-5,D-5)$. If two transverse coefficients are **opposite**,
counter-rotation about the third axis is possible. At $E=-7$ this
conserves $`s_{1x}-s_{2x}`$, and at $E=7$ it conserves $`s_{1y}-s_{2y}`$.
Both operators connect the singlet and triplet. Their projections in
the triplet vanish. Changing the auxiliary Hund term moves these roots
without changing any physical transition energy.

## Polarized lines

In the triplet, the states $`|0\rangle`$ and
$`(|1\rangle\pm|-1\rangle)/\sqrt2`$ have energies $0,D\pm E$, measured
without the common offset. For $D=3,E=1$ the $x$ probe from the ground
state excites the symmetric state at 4, the $y$ probe the antisymmetric
one at 2; $`S_z`$ annihilates the ground state. Each allowed squared matrix
element is unity. The script constructs the projector from the full
16-state matrix, then verifies these strengths. The two inelastic weights
sum to $S(S+1)=2$.

**Further test.** Add a longitudinal field and diagonalize the resulting
two-state block. Its splitting becomes $`2\sqrt{E^2+h_z^2}`$. The half turn
about $z$ survives even as the linear polarizations mix.
