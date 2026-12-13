# From a finite cluster to NRG Ljubljana

Run the blocks in order from the repository root in a fresh kernel.
Evaluate each `Get` before reading the model expressions.

```wl
Get["AutoSym.wl"]
Get["Examples/Models.wl"]
snegfermionoperators[d, f];
snegrealconstants[u, v, x];
```

The first calculation uses only SNEG and AutoSym. Running the exported
files requires the optional solver. See the [interface reference](../Reference/README.md).

## NRG Ljubljana symmetries and initial multiplets

`NRGSymmetry[H, levels, ends]` checks physical quantum numbers of the
initial cluster and their continuation along the Wilson chains. Supply
spin-$`1/2`$ fermion levels and one terminal level per channel in channel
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
$`S_z`$ and $`\exp(i\pi S_z)`$. `"CompatibleTypes"` lists the applicable
types below in preference order. `"SymmetryType" -> Automatic` selects
the first; requesting an incompatible type returns `$Failed`. The list
covers standard spin and charge reductions. It does not test additional
channel, mirror, orbital or symplectic symmetry.

| Conserved quantities | With spin SU(2) | With $`S_z`$ | With $`2S_z\bmod 4`$ | Without spin symmetry |
|---|---|---|---|---|
| Isospin SU(2) | `ISO`, `ISO2` | `ISOSZ` | — | `SU2` |
| Charge | `QS` | `QSZ` | `QSZ4` | `U1` |
| Fermion parity | `SPSU2` | `SPU1` | `SPZ4` | `P` |

For isospin, AutoSym solves for the site signs in
$`I_+=\sum_j \eta_j c^\dagger_{j\uparrow}c^\dagger_{j\downarrow}`$.
The terminal sites are numbered $n=0$, with $\eta=+1$ for every channel
in `ISO`, `ISOSZ` and `SU2`, and $(+1,-1)$ for the two channels of `ISO2`.
Each real Wilson hopping reverses the sign on the next site. The returned
`"IsospinSigns"` follow `levels` order. Local moments can participate in
the symmetry checks via `"Spins" -> {s[]}`.

`NRGSeed` requires a purely fermionic cluster with exact algebraic matrix
elements and defaults to `"MaxModes" -> 8`. It constructs the selected
subgroup's multiplets even when the finite Hamiltonian has a larger algebra.
`"Invar"` follows `"QuantumNumbers"` order: `Q` is $Q=N-L$ for $L$ levels,
`II` and `SS` are $2I+1$ and $2S+1$, and `SSZ` is $`2S_z+1`$ (modulo four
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

## Generating a calculation directory

`ExportNRGModel` writes a local Wolfram Language model for
[NRG Ljubljana](https://github.com/rokzitko/nrgljubljana). It also solves
two small systems independently: the supplied cluster and that cluster
with one more Wilson site per channel. Neither initializer nor the solver
is needed to generate the files.

```wl
calculation = CreateDirectory[];
model = ExportNRGModel[calculation, initial, cluster, ends];
{model["SymmetryType"], model["RejectedTypes"]["ISO"]}
(* {"QS", "operator n_d"} *)
model["Requests"]["spect"]
(* {"asSz_d-asSz_d"} *)
reference = Import[FileNameJoin[
  {calculation, "validation", "expected.json"}], "RawJSON"];
Lookup[reference["shells"], "states"]
(* {16, 64} *)
First[reference["shells"]]["ground"]
(* (3-Sqrt[73])/4 *)
calculation
```

In the printed directory, `model.m` declares `def1ch[1]` and assigns
the sum of three terms to `H`: `H1` (impurity and constant offset),
`Hsite0` (terminal sites) and `Hc` (couplings). In this example
`H1` is $`3(n_d-1)^2/2`$, `Hsite0` vanishes and `Hc` is the hopping of
unit amplitude. `ends` fixes channel order, starting at `f[0]`. The other
levels in input order become `d[]`, `a[]`, etc. The generated `README.md`
records the mapping and any reductions required by the observables.

The standard set measures the occupation, its squared deviation from
half filling, the electron spectrum and the longitudinal spin response
on each impurity. The occupation is not an isospin singlet. For this
reason the exporter selects `QS` even though the Hamiltonian admits
`ISO`. To retain `ISO`, request only the electron and the charge
fluctuation, e.g. `"Observables" -> <|"A" -> d[], "Q" -> isozsq[d[]]|>`.
With `"SymmetryType" -> "ISO"` the automatic set makes this restriction
itself. An explicit incompatible observable fails rather than being
projected onto its invariant part.

The default directory serves both initializers. `nrginit` reads
`customoperators.m` and `nrginit++` reads `modeloperators.m`. A guard
prevents the legacy initializer from registering the operators twice.
The `ops`, `specs`, `specd` and `spect` entries in `param` use the
generated names. Run these commands from the printed directory:

```sh
python3 validation/validate.py
python3 validation/validate.py --initializer nrginit
```

Each command copies the model and operators into a fresh temporary
directory, uses `validation/param` and runs the selected initializer and
`nrg`. The first command defaults to `nrginit++`; only the second
requires Mathematica. Use `--solver` to choose another `nrg` executable.
The validator checks that the two parameter files agree on the model,
bath, temperature and operator requests. Use `--check /path/to/run` to
compare an existing one-shell run with the saved reference.

For the longer calculation run `nrginit++` (or `nrginit`), then `nrg`
in the calculation directory itself. Its default `Nmax=40`, `keep=1000`
and $T=1/4$ are starting values; choose them for the physical scales
and check convergence separately.

### Bath and operator conventions

The cluster fixes the site-zero terms exactly. It does not fix a
continuum density of states. This exporter attaches independent, flat,
spin-degenerate bands of half-width $D$ (`"BandRescale"`) using `Z`
discretization at $z=1$. `"Pairing"` is the coefficient of pair creation,
in physical energy units, **on added sites**. For the convention
`AndersonZBW[..., gap]` with a uniform real gap, pass `"Pairing" -> -gap`.
For two superconducting leads, supply two complex coefficients in
`ends` order. Site zero already contains its own pairing. The tail
may therefore differ from the cluster, including a normal tail attached
to a locally paired impurity.

To specify a continuum hybridization width, use a real amplitude symbol
in the input Hamiltonian. For $`\rho=1/(2D)`$ per spin,
$`\Gamma=\pi\rho |V|^2`$ gives $`V=\sqrt{2D\Gamma/\pi}`$ in this
discretization. Put any sign or phase explicitly in the hopping term.
Here $`\Gamma=1/5`$, $D=3/2$, and the local Zeeman field resolves the
two spin components:

```wl
fieldRun = CreateDirectory[];
fieldH = AndersonZBW[d[], f[0], u, v, x] + spinz[d[]]/4;
field = ExportNRGModel[fieldRun, fieldH, cluster, ends,
  "Parameters" -> <|u -> 3, x -> 1/7|>,
  "HybridizationWidths" -> <|v -> 1/5|>, "BandRescale" -> 3/2];
{field["SymmetryType"], field["Requests"]["specd"]}
(* {"QSZ", {"asA_d-asA_d-u", "asA_d-asA_d-d"}} *)
```

The generated `[extra]` keys are `asu`, `asx` and `asGammav`.
`"Parameters" -> <|v -> 1/5|>` instead fixes the **hopping** at $1/5$.
Symmetry is tested on the symbolic family before specialization; a
parameter set to zero in `[extra]` need not give the largest reduction
at that point. Substitute into the input Hamiltonian before exporting
to test an enhancement. Regenerate the references after any change.

For custom operators, supply an association. A level denotes its
creation spinor. An explicit pair of odd fields gives the up and down
components, including relative phases. For example, to measure a mixed
Green function of a composite fermion and the bare electron use:

```wl
vertices = <|"A" -> d[], "B" -> Table[
  I nc[d[CR,s], number[d[],1-s]-1/2], {s,{UP,DO}}]|>;
mixedRun = CreateDirectory[];
mixed = ExportNRGModel[mixedRun, initial, cluster, ends,
  "Observables" -> vertices, "Correlators" -> {{"B","A"}}];
mixed["Requests"]["specd"]
(* {"asB-asA"} *)
```

The first operator is adjointed. In a paired model the automatic
anomalous vertex has components $`(d_\downarrow,-d_\uparrow)`$ and
appears second. With spin SU(2) the electron spectrum is per spin;
with `SSZ` it is requested separately with `-u` and `-d`; without
either spin label the initializer stores two distinct operators.
For `QS` and `SPSU2`, `spinz[d[]]` uses the spin triplet and `spect`.
With only axial spin symmetry it is a scalar and uses `specs`.

### What the validation checks

The first records are the seed (`Ninit=0`, `calc0=true`) and the
extension through site one (`Nmax=1`). For $L$ seed levels and $k$
channels their dimensions are $`4^L`$ and $`4^{L+k}`$. In the flat-band
convention above the first physical bond is

```math
\xi_0=D\frac{1-\Lambda^{-1}}{\log\Lambda}
\sqrt{\frac{1-\Lambda^{-1}}{1-\Lambda^{-3}}}.
```

`validation/expected.json` uses occupation-basis diagonalization of the
original SNEG polynomials. A creation matrix acts on an empty mode with
sign $`(-1)^{N_\mathrm{earlier}}`$ in the given level order, up before
down. Only commuting projections partition the basis. No reduced
matrix, initializer output or solver coefficient enters the reference.
The check expands each reported multiplet into all its projections.
It compares the Wilson tables, shell scales, state counts, absence of
truncation, absolute energies and excitation gaps, entropy, heat
capacity and scalar averages. Shell averages use $`T_N=\omega_N`$
(`betabar=1`).

Each projection sector stores both `energies` and `gaps` above the
shell ground state. The reference removes the constant term before
diagonalization and restores it in the absolute energies. The validator
reads the gaps in physical units from `annotated.dat` and the absolute
ground energy `E0` from `flow.jsonl`. This avoids subtracting two
rounded total energies. A large constant in the input can still obscure
small splittings in an initializer; the gap comparison detects this.

At the separate `T` in `param` the untruncated final chain gives an
ordinary Gibbs trace. The validator compares the complex Lehmann
weights at negative, zero and positive frequency and the first four
Matsubara values, including the zero-frequency bosonic limit. Transfers
within $`10^{-10}`$ of zero in input units are treated as elastic.
The numerical tolerance is $`10^{-11}\max(1,|x_\mathrm{ref}|)`$.
These checks concern the finite chain, not continuum convergence.
Run `validation/reference.wl` from the AutoSym source directory in a
fresh kernel to generate a new copy. The Python check uses only the
standard library and the selected NRG executables.

## Running a reduced seed directly

`ExportNRGData[file, seed, tables]` writes a version-9 `data` file for
[NRG Ljubljana](https://github.com/rokzitko/nrgljubljana). For the `ISO`
seed above, add two sites with hoppings $1/2$ and $1/3$ and measure the
impurity charge fluctuation $`(n_d-1)^2`$. These are explicit finite-chain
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
$`\langle(n_d-1)^2\rangle`$ from `custom`:

```wl
solver = RunProcess[{"nrg"}, ProcessDirectory -> run];
{solver["ExitCode"], FileExistsQ[FileNameJoin[{run, "DONE"}]]}
(* {0, True} *)
Last[Import[FileNameJoin[{run, "custom"}], "Table"]]
(* {0.5100697233, 0.2394489446} *)
```

The seed contains site zero and its couplings. Supply the continuation in
the same energy units as $H$. Column $`j=1,\ldots,N_{\max}`$ of each matrix
specifies the terms added at step $j$:

| Key | Coefficient and operator in each channel |
|---|---|
| `"Xi"` (required) | Real $`\xi_{j-1}`$ multiplying $`\sum_\sigma(f^\dagger_{j-1,\sigma}f_{j,\sigma}+\mathrm{H.c.})`$ |
| `"Zeta"` | Real $`\zeta_j`$ multiplying $`n_j-1`$; zero for `"ParticleHoleSymmetric"` |
| `"Delta"` | $`\Delta_j f^\dagger_{j,\uparrow} f^\dagger_{j,\downarrow}+\mathrm{H.c.}`$, as in `bcs[delta, f[j]]`; requires `"Superconducting"` for nonzero pairing |

Omitted tables are zero. Use one row per channel in `ends` order and
1 to 999 columns. With `"Polarized" -> True`, supply all spin-up rows
followed by all spin-down rows for `"Xi"` and `"Zeta"`; the on-site term
is then $`\sum_\sigma\zeta_{j\sigma}(n_{j\sigma}-1/2)`$. Singlet `"Delta"`
still has one row per channel. The exporter accepts numerical coefficients,
including complex pairing, and writes double-precision data. Invalid
inputs return `$Failed` before writing the file.

Use the seed's `symtype` and `polarized` in `param`, with `Ninit=0`,
`tri=old`, `substeps=false`, `absolute=false` and
`data_has_rescaled_energies=true`. Match the export options `"Lambda"`,
`"z"`, `"Discretization"` and `"BandRescale"` to `Lambda`, `z`,
`discretization` and `bandrescale` (defaults `2`, `1`, `"Z"` and `1`).
For $D=\texttt{bandrescale}$, the seed excitations are divided by
$`\omega_0=D A_\Lambda\Lambda^{3/2-z}`$, where
$`A_\Lambda=(1-\Lambda^{-1})/\log\Lambda`$ for `Z` or `C` and
$`A_\Lambda=(1+\Lambda^{-1})/2`$ for `Y`. The `e` block stores the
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
$`\langle\{d_\uparrow,d_\uparrow^\dagger\}\rangle=1`$. The Matsubara columns
are frequency, real part and imaginary part. Here $`\langle S_d^z\rangle=0`$,
so $`\chi_{\mathrm{loc}}=-G_{zz}(i0)`$, including degenerate transitions.
The same calculation with `seed` in place of `qs` and `symtype=ISO` in
`param` gives the same spectral weight and susceptibility.

The operator options take associations with distinct names matching
`[A-Za-z][A-Za-z0-9_]*`. Use exact SNEG expressions. For a pair `A-B`
the solver adjoints `A`; the matrix-element product is
$`\langle j|A|i\rangle^*\langle j|B|i\rangle`$.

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

For `ISO`, `ISO2` and `ISOSZ`, use an `nrg` build with the
[spin-response normalization correction](https://github.com/rokzitko/nrgljubljana/commit/ee81516abafa56ad8f4290e6d7cc90f752d7378d)
and verify it with `Tests/NRGSolver.wl`. The solver must include the trace
factor $`(2I+1)(2S_{\mathrm{bra}}+1)/3`$ for `ISO` and `ISO2`, and $2I+1$ for
`ISOSZ`. These factors depend on the multiplets at each iteration and
do not enter the exported reduced matrix elements.
