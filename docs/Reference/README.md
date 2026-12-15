# Public function reference

The public context is `` AutoSym` ``. The [first session](../../README.md#getting-started)
shows how to load it. Option names and association keys below are **strings**;
use `r["Dimension"]`, not `r[Dimension]`. All indices in Wolfram lists
start at one. Script examples in the [methods guide](../Methods/README.md)
use the names `h` for the Hamiltonian and `levels` for the ordered templates.

## Conventions and errors

- Supply an exact Hermitian, even SNEG polynomial with `EMPTY` fermion
  ordering, declared scalar parameters and distinct levels. `d` is shorthand
  for `d[]` in level lists. Include spectator modes. A symbolic result is
  generic unless a parameter condition is explicitly returned.
- `"Levels"` is the normalized template list, `"Modes"` the ordered
  annihilators; $M$ denotes their number. `"Spins"` lists independent
  local moments. If supported, each contributes three generators and at
  most one component of that moment may occur per monomial.
- Only the continuous search, enhancement scan and NRG matching have a
  `"Spins"` option. `ConservedQ` tests any commutator SNEG can evaluate.
  The word, discrete, state-space and operator-multiplet routines here
  require pure fermions.
- A documented input or resource error normally gives a message and
  `$Failed`. Inspect the **first** message before indexing an answer.
  Unsupported call patterns may stay unevaluated in Wolfram Language.
  Use the original returned associations rather than hand-editing them.
  Empty lists and a zero dimension are successful answers. An unresolved
  Lie type is `Missing["Unclassified"]`, not the zero algebra.
- Fock routines store occupation vectors as `"FockStates"` and restore
  SNEG's `BASIS`. Before applying independent SNEG state operations call
  `makebasis[result["Levels"]]`. Rows of vector arrays are **kets**.
  At $M=8$ a complete basis has 65,536 coefficients. Exact radicals may
  require much more storage than machine numbers.

## Continuous discovery

### FindSymmetries

`FindSymmetries[h, levels]` finds the real vector space of Hermitian
quadratics commuting with `h`, modulo the identity.

- `"Spins" -> {}` adds the listed local Cartesian rotations.
- `"Classify" -> True` computes brackets, a Cartan subalgebra and the
  compact Lie type. Use `False` for generators alone.

In addition to `Levels`, `Modes`, `Spins`, the result has `Planes` (axis
pairs), `Dimension`, `Coefficients` (one row in plane order per generator)
and `Generators` (the corresponding SNEG polynomials). Axis pairs of
mode $j$ are $2j-1,2j$; each subsequent spin triple uses local planes
12, 13, 23 representing $`-S_z,S_y,-S_x`$. There are $M(2M-1)+3s$ columns
for $s$ local moments.

Classification adds `StructureConstants` with $`[G_i,G_j]=i f_{ij}{}^kG_k`$,
`Center`, `Rank`, `CartanGenerators` and `LieAlgebra`. A successful
classification also gives `SimpleFactors` (each with `Type`, `Algebra`,
`Rank`, `Dimension`, `RootIndices`) and `CartanMatrix`. For a non-Abelian
result `CartanNormalization`, `PositiveRoots` and `SimpleRoots` give the
numerical root coordinates. Do not assume simple-root order equals the
display order of the factors. The rank includes the center.

Failure to verify reality, exactness or the kernel aborts the search.
Inconclusive classification preserves the exact results. The brackets
alone store the cube of the generator count. See [the algorithm](../Algorithms/README.md#identifying-the-compact-lie-algebra).

### ConservedQ

`ConservedQ[h, op]` returns `True` if the complete expanded SNEG
commutator is recognized as zero. `op` may be non-Hermitian. There are
no options, level list or degree cutoff. This tests a proposed expression,
not the validity of the Hamiltonian or linear independence. A `False`
on symbolic input can reflect insufficient simplification. Inspect
`Expand[komutator[h, op]]` in the same gauge. Cost depends on the
normal-ordered products of the two inputs.

### FindSymmetryEnhancements

Use `FindSymmetryEnhancements[h, levels, x]` for one parameter.
The multivariable form is `FindSymmetryEnhancements[h, levels, {x,y,...}]`.
Both require polynomial
constraint entries in distinct real parameter symbols; all remaining
coefficients must be exact numbers. The parameters must not index levels
or moments. `"Spins" -> {}` has the continuous-search meaning.
`"MaxBranches" -> 256` bounds the multiparameter elimination before
grouping. A singleton list uses the scalar algorithm.

The result gives `GenericDimension` and `Enhancements`. The scalar form
adds `Parameter` and records `Value`, `Dimension` at each exceptional
point. The several-variable form adds `Parameters` and records `Condition`,
`Dimension` for disjoint exceptional regions. No entry means the generic
dimension, not necessarily a constant basis. Substitute into `h` and
classify again. A failed real-root isolation, undecided domain or excessive
branch count stops the computation. A determinant suffices for candidate
points in one variable; branching can be exponential for several.

## Operator spaces

The two word searches use ordered nonempty `Words` of axis indices,
`Coefficients` in the Hermitian Majorana-word basis, `Operators` in
SNEG form, `Dimension`, `Degrees`, `Parities`, `Levels` and `Modes`.
The arrays after `Words` describing solutions use corresponding row
indices. Rows have rightmost pivot one, not unit trace norm. Degree
`d` is a nonnegative integer (clipped at $2M$) or `All`.
`"Parity" -> 1` means even, `-1` odd and `All` both. The cutoff bounds
inputs only. A failed word-count check occurs before kernel construction.

### FindConservedOperators

`FindConservedOperators[h, levels, d]` defaults to `d=4`,
`"Parity" -> 1`, `"MaxWords" -> 1024`, `"ReduceProducts" -> False`.
It returns traceless Hermitian integrals. With product reduction the
additional `RemainderIndices` select `Remainder` from `Operators`, degree
by degree modulo the algebra of `h` and all lower-degree solutions.
The internal count then reaches $4^M-1$ words for a nonempty search even
when the requested output has only one parity. Without reduction the count
is the sum of $\binom{2M}{k}$ over selected degrees. The default cap allows
five complex modes for the full range. An empty trial set returns no
integrals, not the identity.

### FindEigenoperators

`FindEigenoperators[h, levels, d]` defaults to `d=2`,
`"Parity" -> All`, `"MaxWords" -> 1024`, `"Frequency" -> All`.
`Frequencies` gives $\omega$ in $`[H,O]=\omega O`$ in operator order;
coefficients can be complex. Specify an exact real scalar, including
zero, for a single linear solve. `All` closes the trial space against
leakage and diagonalizes the restriction. An invalid frequency or
unverifiable exact eigensystem fails. A fixed frequency is usually
cheaper than the full eigensystem, especially with several parameters.
For a linear field normalize its coefficient row to Euclidean norm one
to obtain a unit anticommutator with its adjoint.

### CommutantDimensions

`CommutantDimensions[h, levels]` has `"MaxModes" -> 8`. Exact algebraic
matrix entries are required. The result gives `Dimension`, `EvenDimension`
(with the identity removed), `OddDimension`, `DistinctEnergies` and
`ParityPaired`. The last is true only for identical even and odd energy
multisets. This builds parity matrices and factors characteristic
polynomials, not operator vectors. Failure to represent the entries as
algebraic numbers or exceeding the mode limit prevents the count.

## Discrete transformations

### FindDiscreteSymmetries

`FindDiscreteSymmetries[h, levels]` accepts `"MaxNodes" -> 100000`
for the pruned permutation tree. It returns `Levels`, `Modes`, `Order`
and `Generators`. Each generator or enumerated element has `Permutation`
on the $2M$ axes, `Signs`, `Antiunitary` (Boolean), `ParitySign`
($+1$ or $-1$), and replacement `Rules` for annihilators and creators.
The order counts field actions including conjugation. The search covers
mode permutations, holes and fourth-root phases. There can be
$2^M M!$ unsigned pair-preserving axis permutations. Hitting the node
limit is a failure, not a smaller group.

### DiscreteSymmetryElements

`DiscreteSymmetryElements[group]` expands the generator representation
into a list of the above actions including the identity. The sole option
`"MaxOrder" -> 4096` is checked against `group["Order"]` before
enumeration. Memory scales with the whole group. For large orders use
the generators directly when sufficient.

### SymmetryAction

`SymmetryAction[op, action]` returns an expanded SNEG expression. It
conjugates scalar coefficients first for an antiunitary and then applies
the field rules without reversing factors. No options. Use an action
in the same field convention; this substitution does not validate
membership or fill in missing level maps. Cost is that of substituting
and reordering the polynomial.

### ManyBodySymmetry

`ManyBodySymmetry[group, action]` has `"MaxModes" -> 8`. It checks group
membership and mode order. It retains the action fields and adds `Levels`,
`Modes`, `FockStates`, the sparse `Matrix` $U$, `Phase`, `Square`,
`SquareByParity` and `KramersParities`. A bare lift has positive
transformed-vacuum amplitude. An antiunitary acts as $U$ on **conjugated**
coefficients. The square is a full matrix; a nonscalar parity restriction
gives `Missing["NotScalar"]`. The Kramers list covers only entire
parity sectors preserved by an antiunitary squaring to $-1$. There is
one matrix entry per state; the number of states still grows as $2^M$.

### SymmetryProduct

`SymmetryProduct[a,b]` applies `b` first. The lifts must have identical
modes and Fock order. No options. It returns a lift with its actual
composition phase relative to the canonical lift. The extra
`CommutationByParity` gives the scalar in $`AB=\zeta_p BA`$ on each
input parity or `Missing["NotScalar"]`. The first operand conjugates the
second matrix when antilinear. Composition uses sparse Fock matrices.
Calling the field action alone loses the lift phase.

### DiscreteSymmetryBasis

`DiscreteSymmetryBasis[lift]` or `DiscreteSymmetryBasis[{a,b,...}]`
requires a nonempty list of mutually commuting parity-preserving
unitary lifts in one basis. It checks matrix commutation, not just
field commutation. No options. The result has `Levels`, `FockStates`,
`Blocks`; each block contains `Parity`, the list of simultaneous
eigenvalues `Weight` in input order, and ket rows `Vectors`. Exact
eigenspaces must be resolvable. The accumulated row arrays are dense.
For an antiunitary consider its unitary square.

## State spaces and matrix elements

### SymmetryAdaptedBasis

`SymmetryAdaptedBasis[r]` uses `"MaxModes" -> 8` and a classified
fermionic `FindSymmetries` result with exact numerical Cartan
coefficients. It returns `Levels`, `FockStates`, `Blocks` as above, with
`Weight` now listing the Cartan eigenvalues in `CartanGenerators` order.
The whole basis has $4^M$ coefficients. An unresolved eigenbasis or
incompatible classification fails. No energy diagonalization is implied.

### IrrepDecomposition

`IrrepDecomposition[r]` has the same inputs and `"MaxModes" -> 8`.
The output is a **list**, one record per highest weight and parity:
`Parity`, `HighestWeight`, `DynkinLabels`, `Dimension`, `Multiplicity`
and `States` (SNEG `vc` combinations, one highest state per copy).
The dimension is per copy; labels follow `SimpleRoots` and omit central
charges. The routine builds the weight basis and raising kernels.
Inconsistent numerical labels or a failed total dimension check abort
the calculation.

### SelectionRules

`SelectionRules[basis, op]` accepts a Cartan or discrete basis and a
SNEG operator on its modes, or a lift in the same occupation basis.
No options. Each nonzero block has one-based `Bra` and `Ket` indices
into `Blocks` and the corresponding rectangular `Matrix`. Empty output
means no nonzero blocks. For an antiunitary, multiply by conjugated
ket coordinates. A mode or basis mismatch fails. It projects all
block pairs and can approach a dense basis transform. These are actual
matrix elements, not a list of all transitions allowed by representation
theory.

### MultipletBasis

`MultipletBasis[r]` requires a classified fermionic algebra composed
only of Abelian and rank-one SU(2) factors. Options: `"MaxModes" -> 8`,
`"LadderPhases" -> Automatic`, `"Hamiltonian" -> None`. Supply one exact
unit-modulus phase per simple root. Automatic makes the first nonzero
raising element positive in the low-bit-first scan. An optional invariant
Hamiltonian needs exact algebraic matrix elements.

The result has `Levels`, `FockStates`, `Jz`, `JPlus`, `Center`,
`Multiplets`. A multiplet includes `Parity`, `HighestWeight`,
`DynkinLabels`, `Dimension`, `Multiplicity`, `Spins`, `Charges`,
`Projections`, `Vectors` and, with the Hamiltonian, `Energies`.
`Vectors[[p,a]]` is the row for projection tuple `p`, copy `a`.
`Energies[[a]]` is common to all projections. A wrong phase, unsupported
factor, failed ladder, orthogonality or energy check aborts the basis.
The full vectors are retained; only the energy diagonalizations are
reduced to copy spaces.

### ReducedMatrixElements

`ReducedMatrixElements[basis, op]` takes a `MultipletBasis` or `NRGSeed`
and an exact SNEG operator on the same modes. No options. For each
nonzero tensor piece it returns `Bra`, `Ket` indices into `Multiplets`,
`Ranks`, `Component` and `Matrix`. The last has shape bra multiplicity
by ket multiplicity. Multiply it by one ket–operator–bra Clebsch–Gordan
coefficient per factor and sum all pieces; no extra dimension factor
enters. A sum of tensors is resolved by orthogonal projection over the
complete projection spaces. Inexact operators or incompatible bases
fail. Cost grows with the number of copy pairs and allowed ranks.

## Operator multiplets

### OperatorMultiplets

`OperatorMultiplets[r, support, d]` defaults to `d=2`, `"Parity" -> All`,
`"MaxWords" -> 1024`, `"Subalgebra" -> False`. It requires a classified
fermionic `FindSymmetries` result with numerical Cartan generators and
distinct `support` levels from `r["Levels"]`. The space consists of the
ordered Hermitian words on the support axes with Majorana degrees
$1,\ldots,d$ (`All` for every degree) of the selected parity; the identity
is excluded. A generator $G$ acts by $`O\mapsto[G,O]`$.

The result has `Levels`, `Modes`, `Support`, the `LieAlgebra`, `Generators`
and `CartanGenerators` actually used, `Words` in order of degree and then
of index set, and `Multiplets`. A multiplet collects all copies with the
same parity and highest weight, also across degrees. It has `Parity`,
`HighestWeight` (eigenvalues of $`[C_i,\cdot]`$ in `CartanGenerators`
order), `DynkinLabels`, `Dimension`, `Multiplicity`, `Degrees` (one per
copy), `Weights` (one per component, highest first), `Coefficients` and
`Operators`. `Coefficients[[p,a]]` is the row of component `p` of copy `a`
over `Words`, and `Operators[[p,a]]` the SNEG operator. All rows together
form a unitary matrix. A row of degree $k$ has
$`2^{-M}\mathop{\mathrm{Tr}}(E^\dagger E)=2^{-k}`$. The generators have
identical matrices on the components of every copy. The phases follow
from the construction, not from a Condon–Shortley convention.

A generator with a plane joining a support axis to another level gives
a message naming those levels and `$Failed`. With `"Subalgebra" -> True`
the generators without such planes are classified again and used. An
unclassified or local-moment result, unknown or repeated levels, an
invalid degree or parity, more than `"MaxWords"` words, a non-numerical
Cartan action or a failed exact check also fail. For each degree $k$ the
Cartan matrices have size $`\binom{2m}{k}`$ for $m$ support modes. Each
component needs one generator path and each copy an exact check of
$`(\dim)^2`$ matrix elements per generator. All 255 words of two spinful
orbitals under $`\mathfrak{so}(7)`$ take of order 10 s.

### CorrelatorSignature

`CorrelatorSignature[m, A, B]` takes an `OperatorMultiplets` result and
exact SNEG operators that are combinations of its `Words` and the
identity; the identity component is dropped. It returns an association
from multiplet indices to matrices
$`S_{ab}=\sum_p\alpha_{pa}\beta_{pb}^*`$ on the copy indices, where
$`\alpha_{pa}`$ and $`\beta_{pa}`$ are the component coordinates of $A$
and $`B^\dagger`$. Only nonzero matrices are listed.
`CorrelatorSignature[m, A]` uses $`B=A^\dagger`$. No options. Odd and
non-Hermitian operators are allowed. Inexact coefficients, other modes
or words outside the space give `$Failed`. Equal signatures imply equal
$`\langle\langle A;B\rangle\rangle`$ in every invariant ensemble; see
the [derivation](../Algorithms/README.md#schurs-lemma-for-correlators).

## Wilson-chain interface

See the [NRG guide](../NRG/README.md) for all 12 types, boundary slots,
scaling, file examples and correlator conventions.

### NRGSymmetry

`NRGSymmetry[h, levels, ends]` needs spin-half levels and one distinct
terminal level from the cluster per channel (one to eight channels).
`"Chain" -> "Normal"` also accepts `"ParticleHoleSymmetric"` and
`"Superconducting"`. `"Polarized" -> False` controls spin-dependent
diagonal chain coefficients. `"Spins" -> {}` allows moments for matching.
`"SymmetryType" -> Automatic` selects the first compatible type or
accepts an explicit compatible type. Invalid combinations fail.

The result contains `Levels`, `Modes`, `Spins`, `Hamiltonian`, `Channels`,
`Chain`, `Polarized`, `SeedSymmetries` (`Charge`, `SpinSU2`, `SpinZ`,
`SpinZ4`), `CompatibleTypes`, `SymmetryType`, `QuantumNumbers`,
`IsospinSigns`, `Jz`, `JPlus`, `Center`. It tests physical rotations in
the given frame and solves a restricted isospin kernel where relevant,
without building the Fock basis.

### NRGSeed

`NRGSeed[match]` takes a pure fermion match with exact algebraic matrix
elements. `"MaxModes" -> 8` bounds the full Fock construction. The
returned `SymmetryType`, `QuantumNumbers`, `Channels`, `Chain`,
`Polarized` and `IsospinSigns` describe the chosen subgroup. The basis
fields are those of `MultipletBasis` with energies; the multiplet key
`Invar` replaces `HighestWeight` and uses solver label order. `FBlocks`
is a nested list by channel, slot, then nonzero reduced block. The
ordinary energy and basis checks apply. No tail diagonalization is done.

### ExportNRGData

`ExportNRGData[file, seed, tables]` writes a version-9 ASCII file,
replacing the specified path on successful export. Its result is the
filename returned by `Export`, or `$Failed` on error. Use a string path
in a writable directory. `tables` is an association with `Xi` required,
`Zeta` and `Delta` optional; each has 1–999 columns. Omission means
zero. The row counts and allowed coefficients follow the seed's channel,
polarization and pairing conventions.

`"Lambda" -> 2`, `"z" -> 1`, `"Discretization" -> "Z"` (or `"C"`,
`"Y"`) and `"BandRescale" -> 1` must match the solver. Require
$`\Lambda\gt 1`$, $`0\lt z\le1`$ and positive bandwidth scale.
`"Scalars" -> <||>`, `"Doublets" -> <||>` and `"Triplets" -> <||>` take
named operators with distinct ASCII identifiers. Invalid seed shapes,
tables, scaling, tensor ranks, transfers, names or unrepresentable
double-precision values can prevent export. Operator projections use
the exact basis before conversion. The file includes zero blocks for
allowed pairs and can grow quadratically with the number of states.
The call neither creates `param` nor starts the solver.

### ExportNRGModel

`ExportNRGModel[dir, h, levels, ends]` takes a new or empty directory
and a purely fermionic cluster in the `NRGSymmetry` convention. It
writes `model.m`, `param`, operator definitions, a `README.md` and by
default a `validation` directory. The result gives `Directory`,
`SymmetryType`, `CompatibleTypes` (Hamiltonian and bath), `RejectedTypes`
(operator constraints), `Orbitals`, `Operators`, `Requests` and the
Boolean `Validation`. See the [worked export](../NRG/README.md#generating-a-calculation-directory).

- `"Initializer" -> "Both"` writes `customoperators.m` and
  `modeloperators.m`. `"Native"` writes only the latter; `"Legacy"` only
  the former. Native support requires one to four channels, at most
  two impurity orbitals and at most four seed levels. Legacy allows up
  to five channels and five impurity orbitals. Use an NRG build that
  includes the chosen symmetry.
- `"Bath" -> "Flat"` uses `tri=old`, `discretization=Z` and $z=1$.
  `"Lambda" -> 2` and `"BandRescale" -> 1` specify the discretization
  ratio and positive half-bandwidth $D$. `"Pairing" -> 0` accepts one
  numerical amplitude or one per channel for the sites beyond zero.
  The input cluster includes its own pairing and couplings.
- `"Parameters" -> <||>` binds declared real scalar symbols to numeric
  values in `[extra]`. `"HybridizationWidths" -> <||>` instead binds
  amplitude symbols to $`\sqrt{2D\Gamma/\pi}`$ for nonnegative widths.
  Use distinct ASCII alphanumeric symbols starting with a letter.
  Each must occur in the Hamiltonian or an observable. All coefficients
  must be finite at the supplied values, even with validation disabled.
  Their keys acquire `as` and `asGamma` prefixes respectively. Supported
  scalar expressions include arithmetic, integer powers, square roots,
  exponentials, sines, cosines and complex phases.
- `"SymmetryType" -> Automatic` selects the first compatible reduction
  that represents the requested observables. `"Observables" -> Automatic`
  requests local electron, charge, charge fluctuation and longitudinal
  spin responses, plus anomalous propagation for paired systems. For
  an explicitly selected isospin type it omits occupation; for `ISO`
  and `ISO2` it also omits spin. An association maps names to levels,
  pairs of odd spinor components or Hermitian even SNEG polynomials.
  Use the naming rules of `ExportNRGData`. Names acquire the `as` prefix.
  Unsupported tensors, wrong transfers and incompatible pairs fail.
- `"Correlators" -> Automatic` takes autocorrelators of the supplied
  operators. For the automatic anomalous vertex it pairs the electron
  with its hole partner instead. An explicit list of name pairs uses
  the input names; `{}` requests no spectra. An empty operator
  association selects the Hamiltonian alone.
- `"Nmax" -> 40`, `"Keep" -> 1000` and `"Temperature" -> 1/4` control
  the run. Use positive integers for the first two and a positive
  temperature. The star mesh uses the largest of 80, $`2N_{\max}`$ and
  $`\lceil36/\log\Lambda\rceil`$, bounded by 998.
- `"Validation" -> True` adds a separate untruncated `Nmax=1` parameter
  file, a numerical occupation-space reference, its regeneration
  script and a Python validator. `"MaxModes" -> 12` limits the number
  of spin orbitals **after** adding a complete shell. The reference
  uses machine precision and diagonalizes each projection sector
  separately. Set `"Validation" -> False` to export just the calculation.
  The exporter itself does not run either initializer or the solver.
