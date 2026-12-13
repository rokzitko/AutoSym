# From an atom to several channels

Run the blocks in order, loading each package in a separate input from the
repository root. These small calculations isolate three distinct reasons
for a large algebra: degenerate local states, a change of fields and
equivalent channels.

```wl
Get["AutoSym.wl"]
Get["Examples/Models.wl"]
snegfermionoperators[d, f];
snegspinoperators[{s, 1/2}];
snegrealconstants[u, x];
```

## What rotates on one orbital?

The convention $`H_d=U(n_d-1)^2/2+x(n_d-1)`$ assigns the energies
$U/2-x,0,0,U/2+x$ in the order empty, up, down, double. Thus $x$ is
$`\epsilon_d+U/2`$; a gate-independent comparison of excitation energies
is insensitive to the additive constant. Spin acts on the two singly
occupied states. The pair creator $`I_+=d^\dagger_\uparrow d^\dagger_\downarrow`$
connects the other two. It is an integral only at $x=0$.

```wl
atom = HubbardAtom[d[], u, x];
Table[FindSymmetries[k, {d[]}]["Dimension"], {k, {atom, atom /. x -> 0}}]
(* {4, 6} *)
Expand[komutator[atom, isospinplus[d[]]] - 2 x isospinplus[d[]]]
(* 0 *)
```

A real hopping to a zero-energy bath orbital preserves the spin sum
and the **difference** of the two pair creators at the symmetric gate.
The [first session](../../README.md#getting-started) checks that bond.
An on-site singlet pair field selects an isospin direction. Gating the
dot generally selects a different direction, leaving only spin.

```wl
levels = {d[], f[]};
ha = AndersonZBW[d[], f[], 3, 1, 1, 2];
{FindSymmetries[ha, levels]["LieAlgebra"],
  ConservedQ[ha, Total[number[levels]]]}
(* {"su(2)", False} *)
```

## Recovering spin in a particle-hole frame

Change just the bath up field to $`f_\uparrow^\dagger\mapsto i f_\uparrow`$
and its adjoint accordingly. This preserves the canonical anticommutators.
The up hopping becomes anomalous. The old charge and spin generators must
be transformed with the Hamiltonian. For example, the up contribution
to the bath number changes from $n$ to $1-n$.

```wl
ph = {f[t_, UP] :> I (1-2 t) f[1-t, UP]};
hidden = Expand[AndersonZBW[d[], f[], 3, 1, 2] /. ph];
{FindSymmetries[hidden, Reverse[levels]]["LieAlgebra"],
  ConservedQ[hidden, Total[number[levels]]],
  ConservedQ[hidden, (spinplus[d[]] + spinplus[f[]]) /. ph]}
(* {"u(1) + su(2)", False, True} *)
```

A search restricted to ordinary densities would miss part of the algebra.
The printed type also cannot tell us whether the original electron spin
is the spin used by a Wilson-chain solver.

## Exchange and channel equivalence

For $K$ spinful bath levels the ZBW exchange model is

```math
H_K=\sum_{\ell=1}^{K}J_\ell\,\mathbf S\cdot\mathbf s_\ell,\qquad
\mathbf s_\ell=\tfrac12 f_\ell^\dagger\boldsymbol{\sigma} f_\ell.
```

Each local pair is a spin singlet. For $K=2$ and unequal nonzero couplings the two
channel isospins and common spin generate three commuting spin algebras.
For equal couplings one can also mix channels, including anomalous
rotations. In a Nambu basis the transformations of the channel indices
preserve the antisymmetric tensor pairing particles and holes, giving
the compact symplectic algebra $\mathfrak{usp}(4)$ of dimension ten.
One explicit new generator suffices to tell which change broke it.

```wl
bath = {f[1], f[2]};
Table[
  hk = KondoZBW[s[], bath, {1, j2}];
  {FindSymmetries[hk, bath, "Spins" -> {s[]}]["LieAlgebra"],
    ConservedQ[hk, hop @@ bath]}, {j2, {1, 2}}]
(* {{"su(2) + usp(4)", True}, {"su(2) + su(2) + su(2)", False}} *)
```

The local moment supplies three rotation generators even though it has no
fermionic occupation label. The generic many-body basis routines are
restricted to purely fermionic input. In particular `s[]` is not a bath
level. The existence of channel symmetry alone does not establish
overscreening; that requires an analysis of the continuum flow.

## Four equivalent flavors

For two dot levels, let $`Q=n_1+n_2-2`$. The SU(4) model has
$`H_d=UQ^2/2+xQ`$ and four equal flavor-diagonal hoppings to matching
bath modes. Simultaneous rotations of dots and bath leave the scalar
contraction $`\sum_a d_a^\dagger f_a`$ invariant. The traceless rotations
give 15 generators, plus total charge. In the two-electron atomic sector
the allowed pairs are antisymmetric, giving $\binom42=6$ states.

```wl
dots = {d[1], d[2]};
hf = SU4ZBW[dots, bath, 3, 1, 1];
flavor = hop @@ dots + hop @@ bath;
{FindSymmetries[hf, Join[dots, bath]]["LieAlgebra"],
  ConservedQ[hf, flavor], ConservedQ[hf + number[d[2]], flavor]}
(* {"u(1) + su(4)", True, False} *)
```

Compare this result with the [three-flavor case](../TripleDots/README.md)
and [Hund coupling](../../docs/Methods/README.md#finding-enhanced-symmetry).
For a calculation with unequal hoppings, try compensating a level shift
by tuning the gate. Degeneracy of two local energies will not in general
restore the missing *joint* rotation of impurity and bath.
