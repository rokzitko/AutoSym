# Quantum impurity calculations

All calculations use exact inputs. The ten studies below run independently
from the repository root, for example:

```sh
math -noinit -noprompt -script Examples/ParallelDots/ParallelDots.wl
```

In a fresh notebook kernel set the working directory to the checkout and
evaluate `Get["Examples/Study.wl"]` **in a separate input cell** before pasting
any study's calculation. [Study.wl](Study.wl) loads AutoSym and the model
constructors, declares spinful `d,f`, spinless `c` and real parameters,
and defines `show`, `matrix` (full SNEG occupation matrix) and `unitary`
(select a discovered action by its mode images). Run the files as scripts
for their additional assertions: a failed check exits the kernel with status 1.
The [verification command](../docs/manual/README.md) checks the displayed
inputs and outputs against those scripts.

## Ten studies

| | Model | Diagnostic |
|---:|---|---|
| 1 | [Parallel dots](ParallelDots/README.md) | Mirror parity versus a continuous dark charge |
| 2 | [Spin and charge Kondo impurities](SpinChargeKondo/README.md) | Response identity versus parity pairing |
| 3 | [Triangle with flux](Triangle/README.md) | Anomalous ladder on an odd cycle |
| 4 | [Anisotropic adsorbate](Anisotropy/README.md) | Physical versus auxiliary spin rotations |
| 5 | [Majorana edge](MajoranaEdge/README.md) | Local spin–isospin integral |
| 6 | [Spinless triple dots](TripleDots/README.md) | Conjugate SU(3) multiplets |
| 7 | [Assisted hopping](AssistedHopping/README.md) | Nonlinear duality and cubic fields |
| 8 | [Spin-split superconductor](SpinSplit/README.md) | Total Larmor line and local splitting |
| 9 | [Floating island](Island/README.md) | Blocking in a rotated orbital basis |
| 10 | [Two superconducting islands](TwoIslands/README.md) | Quasiparticle correlations and a protected crossing |

These finite models isolate particular mechanisms from the cited papers.
In particular, one bath level per channel (the zero-bandwidth or ZBW
approximation) has no continuum of electron-hole excitations and does not
by itself reproduce a Kondo scale.

## Original models and regression calculations

[Models.wl](Models.wl) defines the reusable constructors. Brackets below
denote Wolfram Language arguments. Supply templates such as `d[]` and
`f[1]`, real parameters, and equal-length dot and bath lists where indicated.

| Constructor or transformation | Calculation and independent check |
|---|---|
| `HubbardAtom[d,u,x]` (default `x=0`) | [Spin and charge on one level](Foundations/README.md); [tests](../Tests/Continuous.wlt) |
| `AndersonZBW[d,f,u,v,x,gap]` (last two default zero) | [Staggered isospin](../README.md#getting-started), [irreps and matrices](../docs/Methods/README.md), [Lehmann sums](../Tests/NRGSolver.wl), [correlator identities](Correlators/README.md) |
| Complex hopping, pairing and noncollinear fields | [Broken symmetries and a direct Dirac-basis count](../Tests/Continuous.wlt) |
| Partial particle-hole rotation | [Hidden spin](Foundations/README.md) |
| `KondoZBW[s,bath,exchanges]` | [Equivalent and inequivalent channels](Foundations/README.md) |
| `SU4ZBW[dots,bath,u,v,x]` (default `x=0`) | [Four flavors](Foundations/README.md) |
| `HundZBW[dots,bath,u,j,v,{x,y}]` (default `{0,0}`) | [Exceptional lines](../docs/Methods/README.md#finding-enhanced-symmetry); [scans](../Tests/Enhancements.wlt) |
| `ThreeOrbitalZBW[dots,bath,u,j,v,alpha,x]` (default `x=0`) | [Kanamori and Dworin–Narath](Orbitals/README.md) |
| `AndreevPairZBW[d,{l,r},u,gap,v,lambda,tau,phi,nu]` | [Pair-qubit doublets and crossings](Andreev/README.md); default `nu=1` |
| `AndreevSpinZBW[d,{l,r},u,gap,v,wn,ws,phi,nu]` | [Spin-qubit dark fermion](Andreev/README.md#spin-qubit); default `nu=1` |

Additional stress tests: [quartic resonances](../Tests/ConservedOperators.wlt),
[exact energy differences](../Tests/Eigenoperators.wlt), [projective actions](../Tests/Discrete.wlt),
[tensor reconstruction](../Tests/Multiplets.wlt) and [Wilson-chain exports](../Tests/NRGData.wlt).

[Documentation](../docs/README.md) · [Manual](../docs/manual/autosym-manual.pdf)
