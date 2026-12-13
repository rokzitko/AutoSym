# AutoSym

AutoSym finds continuous canonical symmetries of finite interacting fermion
Hamiltonians written in [SNEG](https://github.com/rokzitko/sneg). The search
includes pair creation and annihilation, so it can recover a spin or isospin
algebra even after a particle-hole transformation. A separate operator search
finds higher-degree conserved quantities and fermionic zero modes. Both work
directly with operators. The many-body basis, matrix-element routines and
independent spectral count construct the Fock space.

## Getting started

Tested with Wolfram Language 14.0 and SNEG 2.2.2. Make ``Needs["Sneg`"]``
available or load `sneg.m` first with `Get`. From the AutoSym directory,
evaluate the following in a fresh kernel, loading the packages before entering
the model expressions:

```wl
Get["AutoSym.wl"]
Get["Examples/Models.wl"]
```

Alternatively, if the directory containing `AutoSym/` is on `$Path`, load
the main package with ``Needs["AutoSym`"]``. The example constructors are
optional.

```wl
snegfermionoperators[d, f];
snegrealconstants[u, v, x];
levels = {d[], f[]};
h = u/2 isozsq[d[]] + v hop[d[], f[]] + x (number[d[]]-1);

r = FindSymmetries[h, levels];
Lookup[r, {"Dimension", "Rank", "LieAlgebra"}]
(* {4, 2, "u(1) + su(2)"} *)

h0 = h /. x -> 0;
r0 = FindSymmetries[h0, levels];
r0["LieAlgebra"]
(* "su(2) + su(2)" *)
AllTrue[r0["Generators"], ConservedQ[h0, #] &]
(* True *)
ConservedQ[h0, isospinplus[d[]] - isospinplus[f[]]]
(* True *)
```

Here $x=\epsilon_d+U/2$. For generic nonzero $U,V$, the impurity and bath
spins rotate together. At $x=0$ the charge generator belongs to a second
$\mathfrak{su}(2)$; its raising operator creates a pair on the impurity **minus**
a pair on the bath level. `ConservedQ` evaluates the full SNEG commutator and
also accepts non-Hermitian ladder operators.

Use exact numbers, e.g. `1/5` and `Pi/2`, and declare symbolic scalars with
`snegrealconstants` or `snegcomplexconstants`. Products of operators use `nc`
or `pow`. Supply every level, including decoupled levels, in SNEG `makebasis`
order. A template `d[]` denotes both spin projections of a spin-1/2 level;
`r["Modes"]` lists the actual annihilation operators. The Hamiltonian must be
Hermitian, even in fermions and use `EMPTY` ordering. Symbolic results are
generic: rerun the search after imposing special parameter relations.

## Continuous symmetries

For $M$ complex modes, write $a_j=(\gamma_{2j-1}+i\gamma_{2j})/\sqrt{2}$,
with $\{\gamma_a,\gamma_b\}=\delta_{ab}$. The search spans all $M(2M-1)$
Hermitian quadratics modulo constants,

$$
G=\sum_{a<b} g_{ab}\,i\gamma_a\gamma_b,\qquad g_{ab}\in\mathbb R.
$$

The traceless convention gives $i\gamma_{2j-1}\gamma_{2j}=n_j-1/2$.
On an ordered Majorana monomial, $i[i\gamma_a\gamma_b,\cdot]$ replaces
$\gamma_a$ by $\gamma_b$ or $\gamma_b$ by $-\gamma_a$; terms containing
both or neither vanish. AutoSym assembles this sparse linear map and solves
for its kernel. For symbolic phases it can use an exact specialization if
the **entire** specialized kernel also annihilates the original matrix.

`FindSymmetries` returns an association:

| Key | Meaning |
|---|---|
| `"Dimension"`, `"Generators"` | Number of independent conserved generators and their SNEG expressions |
| `"Planes"`, `"Coefficients"` | Ordered axis pairs and one row of coefficients per generator |
| `"StructureConstants"` | $[G_i,G_j]=i\sum_k f_{ij}{}^k G_k$ |
| `"Center"`, `"Rank"`, `"CartanGenerators"` | Central operators and a maximal commuting set (including the center) |
| `"LieAlgebra"`, `"SimpleFactors"` | Compact Lie algebra, factor types, ranks, dimensions and simple-root indices |
| `"CartanMatrix"` | $A_{ij}=2(\alpha_i,\alpha_j)/(\alpha_i,\alpha_i)$ in the returned simple-root order |

`"Classify" -> False` stops after finding the generators. For a non-Abelian
algebra, the root calculation uses 50-digit numerical diagonalization of the
adjoint action and checks root residuals, Cartan integers and dimensions.
`"CartanNormalization"` maps Cartan weights into the orthonormal coordinates
of `"PositiveRoots"` and `"SimpleRoots"`. If identification is inconclusive,
for example because the generator coefficients still contain parameters,
`"LieAlgebra"` is `Missing["Unclassified"]`; the exact kernel and brackets
remain available. The algebra does not specify the global group or central
quotients. In particular orbital $\mathfrak{so}(3)$ is printed as `su(2)`.

Local moments can participate in the continuous search:

```wl
snegspinoperators[{s, 1/2}];
bath = {f[1], f[2]};
hk = KondoZBW[s[], bath, {1, 1}];
FindSymmetries[hk, bath, "Spins" -> {s[]}]["LieAlgebra"]
(* "su(2) + usp(4)" *)
```

Each local moment contributes its three spin generators. Use at most one
Cartesian component per moment in each monomial. The general conserved-operator,
discrete and Fock-space routines require purely fermionic models.

## Conserved operators beyond quadratics

`FindConservedOperators[h, levels, d]` solves $[H,O]=0$ for traceless Hermitian
operators through Majorana degree `d` (default 4). `"Parity" -> 1` selects
even operators, `-1` selects odd ones and `All` includes both. For an ordered
index set $A$ the Hermitian basis element is

$$
B_A=i^{\lfloor |A|/2\rfloor}\prod_{a\in A}\gamma_a.
$$

`"Words"` lists the nonempty index sets. Each row of `"Coefficients"` gives
one of the `"Operators"` in this basis. `"Degrees"` gives its highest degree,
and `"Parities"` its fermion parity. A solution can mix degrees. The cutoff
restricts the trial operators only: **every** term of the commutator must vanish.
With `d = All` and `"Parity" -> All` the search spans the full many-body
commutant modulo the identity.

```wl
ha = AndersonZBW[d[], f[], 3, 1];
charges = FindConservedOperators[ha, levels, All, "Parity" -> All,
  "ReduceProducts" -> True];
Counts[charges["Degrees"]]
(* <|2 -> 6, 4 -> 22, 6 -> 22, 8 -> 1|> *)
charges["Degrees"][[charges["RemainderIndices"]]]
(* {2, 2, 2, 2, 2, 2} *)
CommutantDimensions[ha, levels]
(* <|"Dimension" -> 51, "EvenDimension" -> 51, "OddDimension" -> 0,
     "DistinctEnergies" -> 6, "ParityPaired" -> False|> *)
```

In this cluster, $H$, spin and isospin generate all 51 traceless conserved
operators by sums and products. With `"ReduceProducts" -> True`, `"Remainder"`
gives independent representatives at each degree modulo the unital algebra
generated by $H$ and **all** lower-degree solutions of either parity.
`"RemainderIndices"` indexes the original `"Operators"`. The test uses the
finite-dimensional double commutant theorem: an operator belongs to this
algebra exactly when it commutes with every operator commuting with its
generators. This removes arbitrary polynomials in $H$, even when higher
degrees cancel. For a nondegenerate spectrum every integral is such a
polynomial. The representatives need not form a minimal generating set.

For example, four spinless modes with $H=\sum_j\epsilon_j n_j+N(N-1)$,
$N=\sum_j n_j$, have a resonant pair transfer when
$\epsilon_1+\epsilon_4=\epsilon_2+\epsilon_3$:

```wl
snegspinlessfermionoperators[c];
sites = c /@ Range[4];
occ = number /@ sites;
hr = {1,3,5,7} . occ + pow[Total[occ], 2] - Total[occ];
Table[
  cr = FindConservedOperators[hr + shift Last[occ], sites, "ReduceProducts" -> True];
  cr["Degrees"][[cr["RemainderIndices"]]], {shift, {0, 1/2}}]
(* {{2, 4, 4}, {}} *)
```

At resonance the only doublet is $|1001\rangle, |0110\rangle$. One quadratic
charge distinguishes the two states. The two quartic charges $T+T^\dagger$
and $i(T-T^\dagger)$ connect them, with $T=c_1^\dagger c_4^\dagger c_2 c_3$.
Detuning the fourth mode lifts the degeneracy.

`"MaxWords" -> 1024` bounds the number of trial words. Product reduction
requires all $4^M-1$ nonconstant words even for a low cutoff, limiting it to
five complex modes by default. To count integrals without constructing them,
`CommutantDimensions` uses square-free factorization of the two parity
characteristic polynomials and their product. For multiplicities $m_\pm(E)$
in the two sectors, the traceless dimensions are

$$
D_{\rm even}=\sum_E [m_+(E)^2+m_-(E)^2]-1,\qquad
D_{\rm odd}=2\sum_E m_+(E)m_-(E).
$$

`"ParityPaired"` requires identical multiplicities at **every** energy.
A single shared energy already gives odd conserved operators. This spectral
calculation requires exact algebraic matrix elements and defaults to
`"MaxModes" -> 8`.

## Finding enhanced symmetry

```wl
snegrealconstants[j];
dots = {d[1], d[2]};
bath = {f[1], f[2]};
hh = HundZBW[dots, bath, 3, j, 1];
scan = FindSymmetryEnhancements[hh, Join[dots, bath], j];
scan["GenericDimension"]
(* 9 *)
Sort[Lookup[#, {"Value", "Dimension"}] & /@ scan["Enhancements"]]
(* {{-12, 21}, {0, 12}, {4, 13}} *)
```

The exchange convention is $-J\,\mathbf S_1\cdot\mathbf S_2$. With one real
parameter, a nonzero maximal minor bounds the candidate set; the full
constraint matrix is evaluated at each real root. To vary several
parameters simultaneously, pass a list:

```wl
family = HundZBW[dots, bath, u, j, 1];
plane = FindSymmetryEnhancements[family, Join[dots, bath], {u,j}];
plane["Enhancements"]
```

| Condition | Dimension | Algebra at a representative point |
|---|---:|---|
| Generic | 9 | $\mathfrak{su}(2)^{\oplus 3}$ |
| $J=0$, $U\ne 0$ | 12 | $\mathfrak{su}(2)^{\oplus 4}$ |
| $3J=4U$, $U\ne 0$ | 13 | $\mathfrak{su}(2)\oplus\mathfrak{usp}(4)$ |
| $J=-4U$, $U\ne 0$ | 21 | $\mathfrak{so}(7)$ |
| $U=J=0$ | 64 | $\mathfrak{u}(8)$ |

The multi-parameter search branches on whether a polynomial pivot vanishes
**before** dividing by it. It checks feasibility over the reals and combines
regions with the same dimension. Each entry has a Boolean `"Condition"` and
a `"Dimension"`; the default `"GenericDimension"` applies elsewhere.
Intersections are assigned their own dimension. `"MaxBranches" -> 256`
limits the number of cases before grouping; exceeding it returns `$Failed`.

Both searches require polynomial dependence on the listed real parameters,
with other coefficients fixed to exact numbers. They detect changes in the
**dimension** of the continuous algebra. Equal dimensions can correspond
to different conserved quantities. Classify a point by substituting into the
Hamiltonian before calling `FindSymmetries`.

## Many-body states and selection rules

```wl
b = SymmetryAdaptedBasis[r0];
Sort[Lookup[#, {"Dimension", "Multiplicity"}] & /@ IrrepDecomposition[r0]]
(* {{1, 2}, {3, 1}, {3, 1}, {4, 2}} *)
transitions = SelectionRules[b, d[CR, UP]];
```

The 16 states of the symmetric Anderson cluster comprise two singlets, a
spin triplet, an isospin triplet and two copies of the $(2,2)$ multiplet.
`b["Blocks"]` separates fermion parity and simultaneous Cartan weights.
Each row of `"Vectors"` contains ket coefficients in `b["FockStates"]`
order. Weight spaces can contain several irreps. `SelectionRules` returns
the nonzero operator blocks, with one-based `"Bra"` and `"Ket"` indices and
the corresponding `"Matrix"`. These are matrix elements in the weight
basis, not energy eigenstates.

`IrrepDecomposition` finds highest-weight vectors by nulling the projections
onto positive-root neighbors. It gives SNEG `vc` states, parity, Cartan
weights, Dynkin labels, multiplicities and Weyl dimensions. The sum of
dimensions times multiplicities is checked against $2^M$. Both routines
require numerical Cartan coefficients and default to `"MaxModes" -> 8`;
the full basis has $2^M$ vectors of length $2^M$. Calls restore SNEG's
`BASIS`; use `makebasis[b["Levels"]]` before applying other SNEG operators
to the returned `vc` states.

### Multiplets and reduced matrix elements

For products of $\mathrm{SU}(2)$ and $\mathrm{U}(1)$, `MultipletBasis` builds
all magnetic projections from the highest weights. The optional
`"Hamiltonian" -> H` diagonalizes only the copies of each irrep. For example,
the two Anderson singlets mix through a $2\times2$ matrix with diagonal
entries $U/2,0$ and off-diagonal magnitude $2|V|$:

```wl
ha = AndersonZBW[d[], f[], 3, 1];
mb = MultipletBasis[r0, "Hamiltonian" -> ha];
ms = mb["Multiplets"];
SelectFirst[ms, #["Spins"] == {0,0} &]["Energies"]
(* {(3-Sqrt[73])/4, (3+Sqrt[73])/4} *)
SelectFirst[ms, #["Spins"] == {1/2,1/2} &]["Energies"]
(* {-1/2, 2} *)
creation = ReducedMatrixElements[mb, d[CR,UP]];
{Length[creation], Union[Lookup[creation, "Ranks"]]}
(* {6, {{1/2, 1/2}}} *)
```

In each multiplet, `"Spins"` lists the $j$ values in simple-root order.
Inspect `mb["Jz"]` and `mb["JPlus"]` to identify the physical generators.
`"Charges"` gives eigenvalues in the sign and normalization of `mb["Center"]`.
`"Projections"` lists the tuples of magnetic quantum numbers in descending
order. `ms[[i]]["Vectors"][[p,a]]` gives the ket coefficients for projection
`p` and copy `a` of multiplet `i` in `mb["FockStates"]` order. With an exact algebraic
Hamiltonian, `"Energies"` lists one energy per copy in ascending order.
AutoSym checks every generated ket against the full Hamiltonian, including
the projections omitted from the diagonalization.

`ReducedMatrixElements` returns nonzero blocks with `"Bra"` and `"Ket"`
indexing `ms`, tensor `"Ranks"` $K$, `"Component"` $q$, and a `"Matrix"`
$R^{Kq}$ on the copy indices. With $r$ spin factors the convention is

$$
\langle j_b m_b,\mu|O|j_k m_k,\nu\rangle =
\sum_{K,q} R^{Kq}_{\mu\nu}
\prod_{\ell=1}^{r}
\langle j_{k\ell} m_{k\ell}; K_\ell q_\ell | j_{b\ell} m_{b\ell}\rangle .
$$

The ket couples to the operator to give the bra, with no additional
dimension factor. An irreducible tensor component gives just one $(K,q)$.
For a sum of components the code resolves them by Clebsch–Gordan
orthogonality. For an invariant Hamiltonian the blocks are scalar in all
spin factors and diagonal in the copy indices when using its energy basis.

The ladder phase defaults to a positive first nonzero matrix element, scanning
rows then columns with the first mode counted as the low bit for this scan.
For `{d[], f[]}` this gives $I_+=I_{d,+}-I_{f,+}$. The one-channel convention
in NRG Ljubljana (`nrginit/hamiltonian.m`, `def1ch`) uses the opposite sign.
Multiply just the isospin ladder by $-1$ to obtain its Nambu spinor:

```wl
phases = If[Expand[# - isospinz[d[]] - isospinz[f[]]] === 0, -1, 1] & /@ mb["Jz"];
iso = MultipletBasis[r0, "LadderPhases" -> phases];
spinor = {d[CR,UP], d[CR,DO], -d[AN,DO], d[AN,UP]};
SameQ @@ (Lookup[ReducedMatrixElements[iso, #], "Matrix"] & /@ spinor)
(* True *)
```

`"LadderPhases"` takes one exact unit-modulus factor per simple root.
When comparing reduced matrices from different calculations, also match
the order, phases and possible rotations of degenerate copies.

## NRG Ljubljana symmetries and initial multiplets

`NRGSymmetry[H, levels, ends]` checks physical quantum numbers of the
initial cluster and their continuation along the Wilson chains. Supply
spin-$1/2$ fermion levels and one terminal level per channel in channel
order. Include the terminal levels and their couplings in $H$. For example,
the same symmetric Anderson cluster permits different reductions depending
on the bath:

```wl
initial = AndersonZBW[d[], f[0], 3, 1];
cluster = {d[], f[0]};
ends = {f[0]};
Table[NRGSymmetry[initial, cluster, ends, "Chain" -> chain]["SymmetryType"],
  {chain, {"Normal", "ParticleHoleSymmetric", "Superconducting"}}]
(* {"QS", "ISO", "SPSU2"} *)

match = NRGSymmetry[initial, cluster, ends, "Chain" -> "ParticleHoleSymmetric"];
Lookup[match, {"QuantumNumbers", "IsospinSigns"}]
(* {{"II", "SS"}, {-1, 1}} *)
seed = NRGSeed[match];
Lookup[seed["Multiplets"], "Invar"]
(* {{1,1}, {1,3}, {2,2}, {3,1}} *)
Length[seed["FBlocks"][[1,1]]]
(* 6 *)
```

The assumed continuation has one to eight independent channels, real
nearest-neighbor hoppings and simultaneous addition of all channels.
`"Normal"` (default) allows arbitrary spin-independent on-site energies.
`"ParticleHoleSymmetric"` sets them to zero. `"Superconducting"` allows
on-site singlet pairing as well as normal terms. `"Polarized" -> True`
allows spin-dependent diagonal coefficients, retaining at most axial
spin symmetry. The checks use the supplied spin frame. For example, a
hidden spin SU(2) of a spin-orbit coupled junction need not act as the
physical total spin required by `SPSU2`.

`"SeedSymmetries"` reports the finite-cluster checks for charge, spin,
$S_z$ and $\exp(i\pi S_z)$. `"CompatibleTypes"` lists the applicable
types below in preference order. `"SymmetryType" -> Automatic` selects
the first; requesting an incompatible type returns `$Failed`. The list
covers standard spin and charge reductions. It does not test additional
channel, mirror, orbital or symplectic symmetry.

| Conserved quantities | With spin SU(2) | With $S_z$ | With $2S_z\bmod 4$ | Without spin symmetry |
|---|---|---|---|---|
| Isospin SU(2) | `ISO`, `ISO2` | `ISOSZ` | — | `SU2` |
| Charge | `QS` | `QSZ` | `QSZ4` | `U1` |
| Fermion parity | `SPSU2` | `SPU1` | `SPZ4` | `P` |

For isospin, AutoSym solves for the site signs in
$I_+=\sum_j \eta_j c^\dagger_{j\uparrow}c^\dagger_{j\downarrow}$.
The terminal sites are numbered $n=0$, with $\eta=+1$ for every channel
in `ISO`, `ISOSZ` and `SU2`, and $(+1,-1)$ for the two channels of `ISO2`.
Each real Wilson hopping reverses the sign on the next site. The returned
`"IsospinSigns"` follow `levels` order. Local moments can participate in
the symmetry checks via `"Spins" -> {s[]}`.

`NRGSeed` requires a purely fermionic cluster with exact algebraic matrix
elements and defaults to `"MaxModes" -> 8`. It constructs the selected
subgroup's multiplets even when the finite Hamiltonian has a larger algebra.
`"Invar"` follows `"QuantumNumbers"` order: `Q` is $Q=N-L$ for $L$ levels,
`II` and `SS` are $2I+1$ and $2S+1$, and `SSZ` is $2S_z+1$ (modulo four
for the two `Z4` types). The `P` label follows `nrginit/basis.m`:
$P=-(-1)^Q$. The separate `"Parity"` field is always $(-1)^N$; the two
signs differ for even $L$. `"Energies"` retain the input units and zero
of energy. `ReducedMatrixElements[seed, op]` gives impurity operators in
the same basis.

`seed["FBlocks"][[channel+1, slot+1]]` gives the nonzero reduced blocks
for the zero-based channel and operator numbers in `nrginit/initial.m`.
`U1` and `SU2` have separate up and down creation slots, in that order.
`P` has creation down, creation up, annihilation down, annihilation up.
The other types use one slot: spin projections are distinguished by the
sector labels or related by Clebsch–Gordan coefficients.

### Running the seed in NRG Ljubljana

`ExportNRGData[file, seed, tables]` writes a version-9 `data` file for
[NRG Ljubljana](https://github.com/rokzitko/nrgljubljana). For the `ISO`
seed above, add two sites with hoppings $1/2$ and $1/3$ and measure the
impurity charge fluctuation $(n_d-1)^2$. These are explicit finite-chain
coefficients chosen for a comparison with exact diagonalization. All 256
states fit within the truncation limit.

```wl
run = CreateDirectory[];
ExportNRGData[FileNameJoin[{run, "data"}], seed, <|"Xi" -> {{1/2,1/3}}|>,
  "Scalars" -> <|"Qsq" -> isozsq[d[]]|>];
Export[FileNameJoin[{run, "param"}],
  "[param]\nsymtype=ISO\nLambda=2\nkeep=512\nops=Qsq\n", "Text"];
run
```

Run `nrg` directly in this directory. With a build supporting `ISO` on
`PATH`, the following returns the final shell temperature and
$\langle(n_d-1)^2\rangle$ from `custom`:

```wl
solver = RunProcess[{"nrg"}, ProcessDirectory -> run];
{solver["ExitCode"], FileExistsQ[FileNameJoin[{run, "DONE"}]]}
(* {0, True} *)
Last[Import[FileNameJoin[{run, "custom"}], "Table"]]
(* {0.5100697233, 0.2394489446} *)
```

The seed contains site zero and its couplings. Supply the continuation in
the same energy units as $H$. Column $j=1,\ldots,N_{\max}$ of each matrix
specifies the terms added at step $j$:

| Key | Coefficient and operator in each channel |
|---|---|
| `"Xi"` (required) | Real $\xi_{j-1}$ multiplying $\sum_\sigma(f^\dagger_{j-1,\sigma}f_{j,\sigma}+\mathrm{H.c.})$ |
| `"Zeta"` | Real $\zeta_j$ multiplying $n_j-1$; zero for `"ParticleHoleSymmetric"` |
| `"Delta"` | $\Delta_j f^\dagger_{j,\uparrow} f^\dagger_{j,\downarrow}+\mathrm{H.c.}$, as in `bcs[delta, f[j]]`; requires `"Superconducting"` for nonzero pairing |

Omitted tables are zero. Use one row per channel in `ends` order and
1 to 999 columns. With `"Polarized" -> True`, supply all spin-up rows
followed by all spin-down rows for `"Xi"` and `"Zeta"`; the on-site term
is then $\sum_\sigma\zeta_{j\sigma}(n_{j\sigma}-1/2)$. Singlet `"Delta"`
still has one row per channel. The exporter accepts numerical coefficients,
including complex pairing, and writes double-precision data. Invalid
inputs return `$Failed` before writing the file.

Use the seed's `symtype` and `polarized` in `param`, with `Ninit=0`,
`tri=old`, `substeps=false`, `absolute=false` and
`data_has_rescaled_energies=true`. Match the export options `"Lambda"`,
`"z"`, `"Discretization"` and `"BandRescale"` to `Lambda`, `z`,
`discretization` and `bandrescale` (defaults `2`, `1`, `"Z"` and `1`).
For $D=\texttt{bandrescale}$, the seed excitations are divided by
$\omega_0=D A_\Lambda\Lambda^{3/2-z}$, where
$A_\Lambda=(1-\Lambda^{-1})/\log\Lambda$ for `Z` or `C` and
$A_\Lambda=(1+\Lambda^{-1})/2$ for `Y`. The `e` block stores the
unscaled ground energy. The solver rescales each added Wilson term.

### Impurity spectra and spin response

For the same Anderson chain, choose `QS` and compute the per-spin impurity
spectrum and the local spin susceptibility at $T=1/4$. With all states
retained, the full-density-matrix (FDM) calculation gives the finite
chain's thermal Lehmann sum.

```wl
qs = NRGSeed[NRGSymmetry[initial, cluster, ends, "SymmetryType" -> "QS"]];
specRun = CreateDirectory[];
specFile[name_] := FileNameJoin[{specRun, name}];
ExportNRGData[specFile["data"], qs, <|"Xi" -> {{1/2,1/3}}|>,
  "Doublets" -> <|"A" -> d[]|>, "Triplets" -> <|"S" -> spinz[d[]]|>];
Export[specFile["param"], StringRiffle[{"[param]", "symtype=QS", "Lambda=2",
  "keep=512", "T=0.25", "specd=A-A", "spect=S-S", "fdm=true",
  "savebins=true", "broaden=false", "fdmmats=true", "mats=4", ""}, "\n"], "Text"];
solver = RunProcess[{"nrg"}, ProcessDirectory -> specRun];
{solver["ExitCode"], FileExistsQ[specFile["DONE"]]}
(* {0, True} *)
bins = BinaryReadList[specFile["spec_FDM_dens_A-A.bin"], {"Real64","Real64"}];
sz = Import[specFile["spin_FDMmats_dens_S-S.dat"], "Table"];
{Total[bins[[All,2]]], -sz[[1,2]]}
(* {1., 0.3738226385} *)
```

The binary file contains pairs of energy and **integrated weight** for
`reim=false` (default). The weights sum to
$\langle\{d_\uparrow,d_\uparrow^\dagger\}\rangle=1$. The Matsubara columns
are frequency, real part and imaginary part. Here $\langle S_d^z\rangle=0$,
so $\chi_{\rm loc}=-G_{zz}(i0)$, including degenerate transitions.
The same calculation with `seed` in place of `qs` and `symtype=ISO` in
`param` gives the same spectral weight and susceptibility.

The operator options take associations with distinct names matching
`[A-Za-z][A-Za-z0-9_]*`. Use exact SNEG expressions. For a pair `A-B`
the solver adjoints `A`; the matrix-element product is
$\langle j|A|i\rangle^*\langle j|B|i\rangle$.

- `"Scalars"` (`specs`) takes Hermitian operators invariant under the
  selected symmetry, including `spinz[d[]]` when spin SU(2) is not used.
- `"Doublets"` (`specd`) takes fermionic fields. With an `SS` label,
  `d[]` denotes `d[CR,UP]`; the other spin is related by symmetry.
  With an `SSZ` label, `d[]` supplies both creators in distinct blocks:
  request `specd=A-A-u A-A-d`, including for the `Z4` types. With `U1`,
  `SU2` or `P`, specify the fields separately, e.g.
  `<|"Au" -> d[CR,UP], "Ad" -> d[CR,DO]|>` and `specd=Au-Au Ad-Ad`.
  Explicit fields may be composite. They must raise `Q` by one if present,
  reverse `P` if present, change `SSZ` by $\pm1$ where applicable, and
  have $K=q=1/2$ for each SU(2) factor. For example, in `SPSU2` the pair
  `"A" -> d[CR,UP]`, `"Hole" -> d[AN,DO]` gives the anomalous propagator
  with `specd=A-Hole`.
- `"Triplets"` (`spect`) takes the $q=0$ component of a rank-one spin
  tensor for `ISO`, `ISO2`, `QS` and `SPSU2`. For `ISOSZ`, `QSZ`, `SPU1`,
  `QSZ4` and `SPZ4`, supply the actual transverse operator, e.g.
  `spinx[d[]]` or `spinplus[d[]]`, with $\Delta\mathrm{SSZ}=\pm2$.
  No spherical-component prefactor is applied. The operator must preserve
  `Q` when present and be an isospin singlet when `II` is present.

For `ISO`, `ISO2` and `ISOSZ`, use an `nrg` build that passes
`Tests/NRGSolver.wl`. The solver must include the spin-response trace
factor $(2I+1)(2S_{\rm bra}+1)/3$ for `ISO` and `ISO2`, and $2I+1$ for
`ISOSZ`. These factors depend on the multiplets at each iteration and
do not enter the exported reduced matrix elements.

## Discrete transformations and Andreev qubits

```wl
leads = {f[-1], f[1]};  (* L, R *)
junction = Prepend[leads, d[]];
hp = AndreevPairZBW[d[], leads, 2, 1, 1/5, 1/2, 2/5, Pi];
group = FindDiscreteSymmetries[hp, junction];
group["Order"]
(* 32 *)
ops = DiscreteSymmetryElements[group];
AllTrue[ops, Expand[SymmetryAction[hp, #] - hp] === 0 &]
(* True *)
```

The finite search allows mode permutations, particle-hole exchanges and
phases $\{1,-1,i,-i\}$, with or without complex conjugation. It solves the
sign constraints over $\mathbb F_2$. The order counts actions on operators,
including elements of continuous groups. It is not the number of disconnected
components. Each action includes `"Rules"`, `"Antiunitary"` and `"ParitySign"`
(the sign of the transformed fermion parity). `SymmetryAction` conjugates
scalar coefficients for antiunitaries. The default limits are
`"MaxNodes" -> 100000` for the permutation search and `"MaxOrder" -> 4096`
for enumeration. Exceeding either returns `$Failed`.

In the [pair-qubit gauge](https://doi.org/10.21468/SciPostPhys.20.5.147),
both spin-orbit links point along $R\to d\to L$. At $\lambda=1/2$,
$\nu=1$, $\phi=\pi$, the search includes the unitary action

$$
d^\dagger_\sigma\mapsto d_\sigma,\qquad
f^\dagger_{L\sigma}\mapsto i f_{L\bar\sigma},\qquad
f^\dagger_{R\sigma}\mapsto -i f_{R\bar\sigma}.
$$

The extra spin-dependent sign printed in Eq. (9) makes the square of the
map reverse the hybridization of Eq. (1). `Tests/Andreev.wlt` checks both
forms directly, along with the transformation of charge, spin and the
phase derivative of the Hamiltonian.

In the [spin-qubit gauge](https://arxiv.org/abs/2610.08557), the gaps are
real and the spin axis is $z$. With symmetric contacts, $\nu=1$ and
$W_N=0$, a continuous charge survives at finite $W_S$:

```wl
snegrealconstants[phi, ws];
hs = AndreevSpinZBW[d[], leads, 2, 1, 1, 0, ws, phi];
q = (bcs[d[]] - anhop[f[-1], f[1]])/2;
{FindSymmetries[hs, junction]["Dimension"], ConservedQ[hs, q]}
(* {2, True} *)
```

The two generators can be chosen as $S^z_{\rm tot}$ and $Q$ above.
On the electron operators $\eta$ acts as $\exp[i\pi(Q+S^z_{\rm tot})]$.
The tests also check energy-reflected bath pairs and the gauge equivalence
under $\phi\mapsto\phi+2\pi$.

The two-parameter scan at $\phi=\pi$ resolves an additional **ZBW** symmetry:

```wl
snegrealconstants[wn];
hsPi = AndreevSpinZBW[d[], leads, 2, 1, 1, wn, ws, Pi];
FindSymmetryEnhancements[hsPi, junction, {wn,ws}]["Enhancements"]
```

At $W_N=0$, $W_S=s\Delta$ with $s=\pm1$, define the lead combination
orthogonal to the hybridization and a fermion built from it:

$$
a_\sigma=\frac{e^{i\pi/4}f_{L\sigma}-e^{-i\pi/4}f_{R\sigma}}{\sqrt{2}},
\qquad
\chi_s=\frac{a_\uparrow-s a_\downarrow^\dagger}{\sqrt{2}}.
$$

The pairing and direct tunnelling contributions to $[H,\chi_s]$ cancel.
The dot Hamiltonian commutes with $\chi_s$ at any gate voltage. At $\nu=1$
the conserved occupation $\chi_s^\dagger\chi_s$ supplies a third generator
alongside $Q$ and $S^z_{\rm tot}$. The zero mode itself changes fermion
parity and pairs the even and odd spectra. This argument uses a single
zero-energy orbital in each lead.

The two Hermitian components of the zero mode can be found directly, even
at $\nu=7/6$. For $\Delta=2$:

```wl
Table[
  ht = AndreevSpinZBW[d[], leads, 3, 2, 1, 0, w, Pi, 7/6];
  {w, FindConservedOperators[ht, junction, 1, "Parity" -> -1]["Dimension"],
    CommutantDimensions[ht, junction]["ParityPaired"]}, {w, {1, 2, -2}}]
(* {{1, 0, False}, {2, 2, True}, {-2, 2, True}} *)
```

## Regression models

Run the suite from the AutoSym directory:

```sh
math -noinit -noprompt -script Tests/Run.wl
```

The optional solver test needs a version-9 `nrg` built with `SYM_ALL=ON`.
It uses `nrg` on `PATH` or the absolute path in `NRG_EXECUTABLE`. For all
12 supported types it compares the untruncated, projection-resolved
absolute energies and thermal charge fluctuations with direct SNEG
calculations, including polarized chains, complex pairing and both
isospin sign conventions. It also checks negative-, zero- and
positive-frequency FDM weights and the first four Matsubara values
against direct Lehmann sums, including spin responses in both isospin
gauges, mixed correlators and anomalous propagators.

```sh
math -noinit -noprompt -script Tests/NRGSolver.wl
```

`Examples/Models.wl` supplies the atom, normal and superconducting Anderson
models, Hund, multichannel Kondo, SU(4), three-orbital and two Andreev
junction constructors. Tests also perform an explicit canonical change of
variables. For the [three-orbital models](https://doi.org/10.1103/PhysRevB.94.165140),
the convention is

$$
H_d=\frac{U-3J}{2}(N_d-3)^2+x(N_d-3)-2J\mathbf S^2
    -\frac{\alpha J}{2}\mathbf L^2,\qquad
x=\epsilon_0+\frac52(U-3J).
$$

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

The tests distinguish the 21-dimensional $\mathfrak{so}(7)$ Hund algebra
from the $\mathfrak{usp}(6)$ factor of Dworin–Narath at $U=3J$, $x=0$.
These are symmetries of the supplied finite Hamiltonian. Extending them to
a Wilson chain requires checking its additional terms. The searches do not
detect approximate low-energy emergent symmetries.
