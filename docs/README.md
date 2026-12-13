# AutoSym documentation

Start with the [first session](../README.md#getting-started). Use a fresh
Wolfram kernel for each page. The only required package is
[SNEG](https://github.com/rokzitko/sneg); install it on `$Path` so that
``Needs["Sneg`"]`` succeeds with `-noinit` for command-line runs.

**[Discovering Symmetries in Quantum Impurity Models with AutoSym](manual/autosym-manual.pdf)**
is the typeset manual. It includes the derivations, illustrated case
studies, research workflows, bibliography and indexed reference.

| Reading route | Contents |
|---|---|
| [Foundations](Theory/README.md) | Operator conventions, canonical transformations, representations, commutants and dynamics |
| [Calculating with AutoSym](Methods/README.md) | Worked calls, normalized ladders, enhanced symmetry, higher integrals and matrix elements |
| [Algorithms](Algorithms/README.md) | Derivations, rank certificates, numerical checks, completeness and cost |
| [Examples](../Examples/README.md) | Executable investigations, original model catalog and tests |
| [Research workflow](Research/README.md) | Generator identification, counterexamples, continuum extensions and response functions |
| [Discovery session](Laboratory/README.md) | Extract a physical charge from a kernel, derive a spectral moment and test a perturbation |
| [NRG Ljubljana](NRG/README.md) | Generate model files, validate the first shell, export reduced matrices and calculate response functions |
| [Function reference](Reference/README.md) | All public calls, fields, option defaults and failure conditions |
| [Reproduction](manual/README.md) | Checking calculations and building the PDF |

For SNEG details see the [SNEG manual](https://nrgljubljana.ijs.si/sneg/sneg-manual.pdf).
For a related Majorana approach to continuous symmetries see
[He, You and Xu](https://arxiv.org/abs/2603.18285). AutoSym addresses
finite Hamiltonians and operator identities. Claims about a continuum,
a phase diagram or the infrared fixed point require further arguments.
