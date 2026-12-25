# AutoSym

AutoSym finds continuous canonical symmetries of finite interacting fermion
Hamiltonians written in [SNEG](https://github.com/rokzitko/sneg). The search
includes pair creation and annihilation, so it can recover a spin or isospin
algebra even after a particle-hole transformation. A separate operator search
finds higher-degree conserved quantities, fermionic zero modes and exact
finite-energy ladders. Both work directly with operators. The many-body
basis, discrete symmetry lifts, matrix-element routines and independent
spectral count construct the Fock space.

[**PDF manual**](docs/manual/autosym-manual.pdf) · [Documentation](docs/README.md) ·
[Worked examples](Examples/README.md) · [Function reference](docs/Reference/README.md)

## Getting started

Tested with Wolfram Language 14.0 and SNEG 2.2.2. Use the
[SNEG GitHub installation](https://github.com/rokzitko/sneg#installation)
that provides ``Needs["Sneg`"]``. The publisher-qualified paclet uses a
different context. For a one-off session you can instead load `sneg.m`
by absolute path with `Get` first. The command-line studies expect SNEG
to be discoverable without a kernel initialization file.

No compilation is needed. From the AutoSym directory, evaluate the
following in a fresh kernel, loading the packages before entering the
model expressions:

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

Here $`x=\epsilon_d+U/2`$. For generic nonzero $U,V$, the impurity and bath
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

### Interpreting the extra two generators

The list `r0["Generators"]` is a basis, so a familiar operator need not
appear as a single entry. Test its action directly. Here the relative
sign between the two pair creators is essential. The following comparison
uses the original gate $x$, then the symmetric gate, and finally a
decoupled bath:

```wl
plus = isospinplus[d[]] + isospinplus[f[]];
minus = isospinplus[d[]] - isospinplus[f[]];
Table[{ConservedQ[k, plus], ConservedQ[k, minus]},
  {k, {h, h0, h0 /. v -> 0}}]
(* {{False, False}, {False, True}, {True, True}} *)
```

At the symmetric gate the hopping creates the same intersite singlet in
the commutator with either local pair. The difference cancels these
contributions. Its real and imaginary Hermitian parts are the two new
generators; the third component is the centered total charge divided by
two. Disconnecting the bath makes **both** signs work. Omitting that
free orbital from `levels` would instead remove its rotations entirely.

## Where to go next

| Question | Calculation |
|---|---|
| Which rotations survive interactions? | [Majoranas, Lie algebras and global groups](docs/Theory/README.md) |
| At what couplings does a new generator appear? | [Polynomial scans, including the Hund model](docs/Methods/README.md#finding-enhanced-symmetry) |
| Does a dark orbital retain its occupation or just its parity? | [Parallel dots](Examples/ParallelDots/README.md) |
| Can I relate spin and charge response functions? | [Spin–charge interchange](Examples/SpinChargeKondo/README.md) |
| Which levels must cross? | [Unitary and antiunitary symmetries of Andreev qubits](Examples/Andreev/README.md) |
| Is a spectral line protected? | [Linear and cubic eigenoperators](Examples/AssistedHopping/README.md) |
| How do I construct multiplets and operator matrices? | [Selection rules and reduced elements](docs/Methods/README.md#many-body-states-and-selection-rules) |
| Which correlators must coincide by symmetry? | [Charge, pairing, bond and current identities](Examples/Correlators/README.md) |
| Which symmetries extend to a Wilson chain? | [NRG Ljubljana, spectra and susceptibilities](docs/NRG/README.md) |
| How do I turn a cluster into an NRG calculation? | [Generate a model and validate the first shell](docs/NRG/README.md#generating-a-calculation-directory) |
| How do I test a candidate discovery? | [Research workflow](docs/Research/README.md) |
| Can I extract a measurable prediction from an unfamiliar kernel? | [Worked spectral-moment calculation](docs/Laboratory/README.md) |

These are exact tests of the supplied Hamiltonian in specified operator
spaces. A failed search at a fixed degree does not exclude higher-degree
integrals. A cluster symmetry need not extend to a reservoir; conversely,
an emergent low-energy symmetry need not commute with the bare Hamiltonian.
The continuous search also accepts local moments with the restrictions
in the [methods guide](docs/Methods/README.md). AutoSym uses no external
solver for discovery.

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

The [source-level regression suite](Tests/NRGHandoff.wl) generates 18
calculation directories and runs each through both `nrginit++` and
`nrginit`, followed by `nrg`. It uses Python 3 (standard library). Set
`NRGINITPP_EXECUTABLE`, `NRGINIT_EXECUTABLE` and `NRG_EXECUTABLE` to
override the executables on `PATH`. To keep the inputs and independent
references for reuse, set `AUTOSYM_NRG_FIXTURES` to a new directory.

```sh
math -noinit -noprompt -script Tests/NRGHandoff.wl
```

`Examples/Models.wl` supplies the atom, normal and superconducting Anderson
models, Hund, multichannel Kondo, SU(4), three-orbital and two Andreev
junction constructors. Tests also perform an explicit canonical change of
variables. Run `python3 docs/check.py` to reproduce the worked examples
and check the documentation; see [building the manual](docs/manual/README.md).

## License

Copyright (C) 2026 Rok Zitko

AutoSym is distributed under the [GNU General Public License](LICENSE),
version 2 or, at your option, any later version (`GPL-2.0-or-later`).
