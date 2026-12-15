# Three-orbital impurities

Run the blocks in order from the repository root in a fresh kernel.
Evaluate each `Get` before reading the model expressions.

```wl
Get["AutoSym.wl"]
Get["Examples/Models.wl"]
snegfermionoperators[d, f];
snegrealconstants[u, v, x];
```

The [atomic and bath tests](../../Tests/Orbitals.wlt) also resolve
symmetry breaking by a crystal field, spin-orbit coupling and unequal
hybridizations.

## Real rotations or all unitary rotations?

For the [three-orbital models](https://doi.org/10.1103/PhysRevB.94.165140),
the convention is

```math
H_d=\frac{U-3J}{2}(N_d-3)^2+x(N_d-3)-2J\mathbf S^2
    -\frac{\alpha J}{2}\mathbf L^2,\qquad
x=\epsilon_0+\frac52(U-3J).
```

Use a real Cartesian basis $x,y,z$ for the three orbitals. For example
$`L_x=-i\sum_\sigma(d_{y\sigma}^\dagger d_{z\sigma}-\mathrm{H.c.})`$,
and cyclically for $`L_y,L_z`$. Here the subscript $x$ on $`L_x`$ labels
an axis; the scalar $x$ in $`H_d`$ is instead the gate. The hybridization
is $`V\sum_{m,\sigma}(d_{m\sigma}^\dagger f_{m\sigma}+\mathrm{H.c.})`$
to three identical zero-energy levels. In the first two rows below
take generic nonzero Hund coupling away from special charge symmetries.

| Three equivalent ZBW bath levels | Quadratic dimension | Atomic two-electron multiplets |
|---|---:|---|
| Kanamori, $\alpha=1$ | 7 | $9+5+1$ |
| Dworin–Narath, $\alpha=0$ | 12 | $9+6$ |
| $J=0$, $U\ne0$ | 36 | $15$ |

```wl
dots = d /@ Range[3];
bath = f /@ Range[3];
Table[
  h3 = ThreeOrbitalZBW[dots, bath, 8, 1, 1, alpha, 1];
  FindSymmetries[h3, Join[dots, bath]]["LieAlgebra"],
  {alpha, {1, 0}}]
(* {"u(1) + su(2) + su(2)", "u(1) + su(2) + su(3)"} *)
```

For $\alpha=1$, the orbital Casimir selects the real rotation subgroup
of the three equivalent complex flavors. The three antisymmetric
imaginary currents generate that subgroup. For $\alpha=0$, spin and
charge alone appear in the atomic energy. Symmetric orbital transfers
and traceless diagonal splittings are then also generators. The same
rotation must act at the contacts to preserve the hybridization.

```wl
realRotation = current[d[1],d[2]] + current[f[1],f[2]];
mixing = hop[d[1],d[2]] + hop[f[1],f[2]];
Table[
  h3 = ThreeOrbitalZBW[dots, bath, 8, 1, 1, alpha, 1];
  {ConservedQ[h3, realRotation], ConservedQ[h3, mixing],
    ConservedQ[h3, current[d[1],d[2]]]}, {alpha, {1,0}}]
(* {{True, False, False}, {True, True, False}} *)
```

## What splits in the atom?

Set $V=0$ and omit the free bath from `levels`. Two electrons in six
spin orbitals give 15 states. A spin triplet needs an antisymmetric
orbital factor: the three antisymmetric pairs of a three-vector have
$L=1$. The spin singlet needs a symmetric factor, which splits into a
traceless tensor $L=2$ and the scalar trace $L=0$. Thus the allowed
$(S,L)$ are $(1,1),(0,2),(0,0)$ with dimensions 9, 5 and 1.
At $\alpha=0$ the two spin singlet terms form a single six-dimensional
SU(3) representation. At $J=0$ spin and orbital flavors can mix and all
15 states form the two-index antisymmetric SU(6) representation.

The following calculation compares irrep dimensions obtained from highest
weights with energy degeneracies in the occupation basis. Selecting the
two-electron states by their occupations avoids guessing the order or
sign of the returned central charges.

```wl
twoElectrons[alpha_] := Block[{BASIS}, Module[
  {atom, ms, dims, states, energies},
  atom = ThreeOrbitalZBW[dots, bath, 8, 1, 0, alpha, 1];
  ms = IrrepDecomposition[FindSymmetries[atom, dots]];
  dims = Lookup[Select[ms, Union[Cases[#["States"],
    vc[a__] :> Total[{a}], Infinity]] === {2} &], "Dimension"];
  states = Select[nonebasisvc[dots][[1,2]], Total[List @@ #] == 2 &];
  energies = Eigenvalues[Normal[matrixrepresentationvcsparse[atom, states]]];
  {Sort[dims], Sort[Tally[energies]]}
]];
twoElectrons /@ {1,0}
(* {{{1,5,9}, {{-7/2,9},{-3/2,5},{3/2,1}}},
    {{6,9}, {{-5/2,9},{3/2,6}}}} *)
```

For these parameters the common charge term is $3/2$ at $`N_d=2`$.
Subtract $2J S(S+1)+\alpha J L(L+1)/2$ to recover the displayed
energies. In a measurement resolving spin-singlet final states, the
orbital splitting at $\alpha=1$ is $3J$. A single-electron probe from
the vacuum cannot reach these levels; consider pair addition or
electron addition from an occupied atom.

## A one-body spin-orbit perturbation

The microscopic spin-orbit term sums $\boldsymbol{\ell}\cdot\mathbf s$
over electrons. Using the product of total many-body $\mathbf L$ and
$\mathbf S$ instead introduces cross terms involving different electrons.
The Cartesian matrices below construct the one-body version. The
simultaneous rotation of orbital and spin indices survives, leaving
three generators in addition to charge.

```wl
soc = Total[MapThread[matrixhop, {-I {PauliX, PauliY, PauliZ}/2,
  RotateLeft[dots], RotateRight[dots]}]];
Table[
  h3 = ThreeOrbitalZBW[dots, bath, 8, 1, 1, alpha, 1];
  Table[FindSymmetries[h3 + term, Join[dots, bath],
    "Classify" -> False]["Dimension"],
    {term, {number[d[3]], hop[d[1],f[1]], soc}}], {alpha, {1,0}}]
(* {{5,5,4}, {8,8,4}} *)
```

The first two perturbations distinguish one orbital through its energy
or its hopping. The equal counts in each row are consistent with an
unbroken pair of equivalent orbitals; they do not imply identical
spectra.

## Why pair rotations return

At $U=3J$, $x=0$ the atomic energy contains no explicit charge term.
For Dworin–Narath it is just $-2J\mathbf S^2$. Every spin-singlet pair
commutes with this operator. Given a symmetric complex $3\times3$ matrix
$A$, consider

```math
P_A^\dagger=\sum_{m,n=1}^3 A_{mn}
\left(d_{m\uparrow}^\dagger d_{n\downarrow}^\dagger
-f_{m\uparrow}^\dagger f_{n\downarrow}^\dagger\right).
```

Symmetry of $A$ makes the pair a spin singlet. Equal real contact
hoppings require the relative minus sign: the two contributions to a
mixed dot–bath pair then cancel. Six independent complex entries give
twelve Hermitian generators. Together with the nine number-preserving
orbital rotations they give the 21-dimensional $\mathfrak{usp}(6)$.
The three spin generators bring the total to 24.

For Kanamori, the orbital Casimir distinguishes the trace of $A$ from
the traceless symmetric tensor. Only the trace pair is an orbital scalar.
It and its adjoint complete the charge algebra to isospin SU(2), giving
nine generators in all. Test the scalar and one off-diagonal pair:

```wl
tracePair = Total[isospinplus[dots] - isospinplus[bath]];
crossPair = anhop[d[1],d[2]] - anhop[f[1],f[2]];
Table[
  h3 = ThreeOrbitalZBW[dots, bath, 3, 1, 1, alpha, 0];
  {FindSymmetries[h3, Join[dots, bath], "Classify" -> False]["Dimension"],
    ConservedQ[h3, tracePair], ConservedQ[h3, crossPair]}, {alpha, {1,0}}]
(* {{9, True, False}, {24, True, True}} *)
```

The 21-dimensional factor here and the $\mathfrak{so}(7)$ algebra of
the [two-orbital Hund cluster](../../docs/Methods/README.md#finding-enhanced-symmetry)
have the same rank and dimension. Their long and short roots distinguish
them. To extend either symmetry to a Wilson chain one must check each
added bond and site energy.

## Which orbital responses coincide?

The orbital symmetry decides which local susceptibilities must be equal.
Compare the charge, the dipole $`L_z`$, the quadrupoles
$`Q_1\propto n_x-n_y`$ and
$`Q_2\propto\sum_\sigma(d_{x\sigma}^\dagger d_{y\sigma}+\mathrm{H.c.})`$,
and the real parts of the orbital-scalar and quadrupolar singlet pairs
$`P_0=\sum_m P_{mm}/\sqrt3`$ and $`P_2=(P_{xx}-P_{yy})/\sqrt2`$, where
$`P_{mm}=d_{m\downarrow}d_{m\uparrow}`$. All six probes have the same
trace norm, so equal signatures mean equal correlators. The calculation
groups them by signature, at generic parameters and at $U=3J$, $x=0$:

```wl
pairs = nc[d[AN,#,DO], d[AN,#,UP]] & /@ Range[3];
re[p_] := p + conj[p];
probes = {(Total[number /@ dots] - 3)/Sqrt[3], re[Total[pairs]]/Sqrt[3],
  current[d[1],d[2]]/Sqrt[2], (number[d[1]] - number[d[2]])/Sqrt[2],
  hop[d[1],d[2]]/Sqrt[2], re[pairs[[1]] - pairs[[2]]]/Sqrt[2]};
names = {"N", "P0", "Lz", "Q1", "Q2", "P2"};
classes[uu_, gate_, alpha_] := Module[{r, m, s},
  r = FindSymmetries[ThreeOrbitalZBW[dots, bath, uu, 1, 1, alpha, gate],
    Join[dots, bath]];
  m = OperatorMultiplets[r, dots];
  s = CorrelatorSignature[m, #] & /@ probes;
  Map[names[[#]] &, GatherBy[Range[6], s[[#]] &], {2}]];
Table[classes[Sequence @@ p, alpha], {p, {{8, 1}, {3, 0}}}, {alpha, {1, 0}}]
(* {{{{"N"}, {"P0"}, {"Lz"}, {"Q1", "Q2"}, {"P2"}},
     {{"N"}, {"P0", "P2"}, {"Lz", "Q1", "Q2"}}},
    {{{"N", "P0"}, {"Lz"}, {"Q1", "Q2", "P2"}},
     {{"N", "P0", "Lz", "Q1", "Q2", "P2"}}}} *)
```

For Kanamori the orbital rotations form SO(3). The dipole ($L=1$) and
the quadrupoles ($L=2$) lie in different multiplets, so the
orbital-moment and quadrupolar responses are independent, and so are the
scalar and quadrupolar pairing channels. Dworin–Narath has the full
SU(3). The eight orbital generators then form one octet, and the six
symmetric singlet pairs one sextet. At $U=3J$, $x=0$ the isospin
rotations relate charge to scalar pairing in both models. For Kanamori
they also relate the quadrupolar density to the quadrupolar pair, while
$`L_z`$ remains an isospin singlet. For Dworin–Narath all six probes lie
in the 21 of $`\mathfrak{usp}(6)`$ and have identical correlators.
