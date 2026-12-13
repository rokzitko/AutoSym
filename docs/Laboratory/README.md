# A discovery session: the spectral width of a hidden charge

How can one go from a list of generators to a quantitative prediction
without recognizing any of the printed expressions? Return to the
[parallel double dot](../../Examples/ParallelDots/README.md). Suppose
we have measured a particularly slow relaxation of the charge in a
linear combination of the dots. We want an operator confined to the
dots, scalar under spin, protected at a particular interaction strength.
We will extract it from the kernel and calculate a frequency moment
away from the symmetry point.

## What stays on the impurity?

Run the blocks in order in a fresh kernel. The last two modes are on the
contact. First detect the exceptional interaction without guessing a
basis of molecular orbitals.

```wl
Get["AutoSym.wl"]
Get["Examples/Models.wl"]
snegfermionoperators[d, f];
snegrealconstants[w];
levels = {d[1], d[2], f[]};
q[i_] := number[d[i]] - 1;
h = Sum[HubbardAtom[d[i], 4, 2/3] + hop[d[i], f[]], {i,2}] +
  w nc[q[1], q[2]];
scan = FindSymmetryEnhancements[h, levels, w];
Lookup[scan["Enhancements"], "Value"]
(* {4} *)
```

In the six-mode problem the first eight real axes are on the two dots.
A dot-supported generator is a **combination** of rows with every
coefficient touching axes 9 through 12 equal to zero. Do not select
individual rows with this property: elimination might distribute one
local generator over several nonlocal rows.

```wl
localRows[r_] := Module[{cols, rows = r["Coefficients"]},
  cols = Flatten[Position[r["Planes"], {a_, b_} /; b > 8, {1}]];
  NullSpace[Transpose[rows[[All, cols]]]]
];
res = FindSymmetries[h /. w -> 4, levels];
near = FindSymmetries[h /. w -> 3, levels];
broken = FindSymmetries[(h /. w -> 4) + q[1]/7, levels];
{#["Dimension"], Length[localRows[#]], Length[#["Center"]]} & /@
  {near, res, broken}
(* {{4, 0, 1}, {8, 4, 2}, {4, 0, 1}} *)
```

The local kernel gains four dimensions while the **center** gains only
one. This is compatible with a charge and a spin on the dark orbital.
It is not a proof of that identification. For instance, an isolated
spin and an unrelated charge on another mode would give the same count.

## Fix the charge without naming an orbital

The center consists of generators commuting with the entire algebra;
in particular they are spin scalars. Both central generators can contain
a bath contribution. Remove it by nulling the commutator with the bath
annihilator. Here the up annihilator suffices to find a candidate.
Check the entire bath spinor afterwards. Use the empty dot state to
fix the orientation and scale of the charge: a centered spinful
occupation takes the value $-1$ on the vacuum.

```wl
z = res["Center"];
component[g_] := Coefficient[Expand[komutator[g, f[AN, UP]]], f[AN, UP]];
coeff = NullSpace[{component /@ z}];
Length[coeff]
(* 1 *)
raw = Expand[First[coeff] . z];
vac = raw /. _nc -> 0;
charge = Expand[-raw/vac];
{ConservedQ[charge, f[AN, UP]], ConservedQ[charge, f[AN, DO]],
  ConservedQ[h /. w -> 4, charge]}
(* {True, True, True} *)
```

The substitution `_nc -> 0` reads the constant term of an
empty-vacuum-normal-ordered quadratic polynomial. It would be inappropriate
for an unevaluated product or a different normal ordering. To see the
orbital acted on by `charge`, reconstruct its one-body matrix directly
from the commutators with the creators.

```wl
creators = {d[CR,1,UP], d[CR,2,UP]};
one = Table[Coefficient[Expand[komutator[charge, t]], a],
  {a, creators}, {t, creators}];
{one, one . one == one, Tr[one]}
(* {{{1/2, -1/2}, {-1/2, 1/2}}, True, 1} *)
na = (number[d[1]] + number[d[2]] - hop[d[1], d[2]])/2;
Expand[charge - (na - 1)]
(* 0 *)
```

The matrix is a rank-one projector onto $(1,-1)^T/\sqrt2$. It acts in
both spin sectors. We have reconstructed $`Q=N_a-1`$ without assuming
the antisymmetric combination at the beginning of the search. The
last equality verifies every coefficient, not just the up-spin block.
In a superconducting example one would instead extract the action on
the doubled list of creators **and** annihilators.

## A sum rule away from the enhancement

The full charge fails to commute for $W\ne4$. Rather than asking how
fast it decays, first ask a question that can be answered without
solving an open-system relaxation problem. At infinite temperature
define the normalized-trace spectral distribution

```math
S_Q(\omega)=\frac{1}{D}\sum_{k,b}|Q_{bk}|^2
\delta(\omega-E_b+E_k),\qquad D=\dim\mathcal H .
```

For traceless $Q$ its zeroth moment is the variance. Its first moment
vanishes because pairs with opposite energy transfers have equal
weight. Since $`[H,Q]_{bk}=(E_b-E_k)Q_{bk}`$, the second moment is

```math
m_2=D^{-1}\mathop{\mathrm{Tr}}\left([H,Q]^\dagger[H,Q]\right).
```

Compute the commutator **before** restricting to the two-dot space. The
contact has disappeared from the expression, so its trace factors out.
Using `nonebasisvc` below installs the two-dot basis only inside `Block`.

```wl
velocity = Expand[komutator[h, charge]];
FreeQ[velocity, _f]
(* True *)
norm2[op_] := Block[{BASIS}, Module[{states, m},
  states = nonebasisvc[{d[1], d[2]}][[1,2]];
  m = Normal[matrixrepresentationvcsparse[op, states]];
  Factor[Tr[ConjugateTranspose[m] . m]/Length[states]]
]];
m0 = norm2[charge];
m2 = norm2[velocity];
{m0, m2, Factor[m2/m0]}
(* {1/2, (w-4)^2/8, (w-4)^2/4} *)
```

There is a short check. In the bright–dark basis the pair hopping
has magnitude $`|U-W|/2`$. Exactly two dot configurations are connected,
with $`N_a`$ differing by two. The commutator therefore has two entries
of magnitude $`|U-W|`$ among 16 dot states. In the infinite-temperature
ensemble the two dark spin occupations are independent Bernoulli
variables, giving variance $1/2$. Thus for general $U$ the root mean
square frequency is

```math
\omega_{\mathrm{rms}}=\sqrt{m_2/m_0}=\tfrac12|U-W|.
```

This width includes the zero-frequency weight. It is not a fitted
half-width, an inverse lifetime or a statement that the line shape
is Lorentzian. In fact a Lorentzian on an unbounded interval has no
finite second moment. At finite temperature the density matrix no
longer factors into uniform occupation probabilities.

## Test a perturbation with different selection rules

The residual mirror allows $`\Delta N_a=\pm2`$. Detuning just one dot adds
a term proportional to $b^\dagger a+a^\dagger b$ and permits
$`\Delta N_a=\pm1`$ as well. Because these transfers land on disjoint
matrix entries they cannot cancel in the normalized trace norm. A
gate imbalance cannot be used to undo the interaction anisotropy.

```wl
dv = Expand[komutator[q[1], charge]];
{norm2[dv], Simplify[norm2[velocity + dv/7] - m2]}
(* {1/4, 1/196} *)
```

For a perturbation $`\epsilon(n_1-1)`$ one obtains
$`\omega_{\mathrm{rms}}^2=(U-W)^2/4+\epsilon^2/2`$. The numerical
denominators follow from the convention of detuning **one** dot; a
perturbation proportional to $`n_1-n_2`$ with the same coefficient has
twice the imbalance. The derivation survives any finite bath with even
bath terms and hopping only to the bright combination. Both commute with
$Q$ and the bath trace still cancels. An asymmetric second contact
invalidates the `FreeQ` test and requires including the new modes in
the trace. This is a practical stopping rule for the cluster calculation.
