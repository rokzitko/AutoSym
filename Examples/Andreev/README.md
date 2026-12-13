# Andreev qubits

Run the blocks in order from the repository root in a fresh kernel.
Evaluate each `Get` before reading the model expressions.

```wl
Get["AutoSym.wl"]
Get["Examples/Models.wl"]
snegfermionoperators[d, f];
snegrealconstants[u, v, x];
```

The calculations use the two distinct gauges defined in
[Models.wl](../Models.wl). See [the tests](../../Tests/Andreev.wlt) for
the complete crossing and dispersive-bath calculations.

## Two junction conventions

Each cluster has three spinful levels: an interacting dot and a left
and right lead orbital. Write $`c_d=d`$, $`c_L=f_L`$, $`c_R=f_R`$ as spinor
columns, $`P_j^\dagger=f_{j\uparrow}^\dagger f_{j\downarrow}^\dagger`$,
and $`T_{ij}(A)=c_i^\dagger A c_j+\mathrm{H.c.}`$ with the spin identity
implicit for a scalar $A$. Both models use $`H_d=U(n_d-\nu)^2/2`$;
the centered gate is $x=U(1-\nu)$ up to an additive constant in the
Hamiltonian. Use radians and positive gap magnitude $\Delta$.

The pair-qubit model puts the phases on the gaps:

```math
\begin{aligned}
H_p={}&H_d-\Delta(e^{-i\phi/2}P_L^\dagger+
e^{i\phi/2}P_R^\dagger+\mathrm{H.c.})
\\ &+T_{Ld}(A)+T_{dR}(A)+T_{LR}(\tau V),
\\ A={}&V[(1-\lambda)\mathbf1+i\lambda\sigma_x].
\end{aligned}
```

The orientation of the spin-orbit matrices matters. Reversing just one
bond without taking its adjoint changes the spin rotation accumulated
around the loop. The parameter $V$ multiplies the indicated linear
combination; the norm on one link varies with $\lambda$.

In the spin-qubit calculation the gaps are real and a spin-dependent
phase appears on the bypass:

```math
\begin{aligned}
H_s={}&H_d-\Delta(P_L^\dagger+P_R^\dagger+\mathrm{H.c.})
\\ &+T_{Ld}(V e^{-i\phi/4}/\sqrt2)
+T_{Rd}(V e^{i\phi/4}/\sqrt2)
\\ &+T_{LR}\!\left(e^{-i\phi/2}(W_N\mathbf1+iW_S\sigma_z)\right).
\end{aligned}
```

Here $V$ is the total contact amplitude in quadrature. The two
parameterizations do not describe the same junction at equal numerical
values of $V$. When comparing field transformations, specify the spin
frame and how the phases of the electron operators have been chosen.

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
phases $`\{1,-1,i,-i\}`$, with or without complex conjugation. It solves the
sign constraints over $`\mathbb F_2`$. The order counts actions on operators,
including elements of continuous groups. It is not the number of disconnected
components. Each action includes `"Rules"`, `"Antiunitary"` and `"ParitySign"`
(the sign of the transformed fermion parity). `SymmetryAction` conjugates
scalar coefficients for antiunitaries. The default limits are
`"MaxNodes" -> 100000` for the permutation search and `"MaxOrder" -> 4096`
for enumeration. Exceeding either returns `$Failed`.

In the [pair-qubit gauge](https://doi.org/10.21468/SciPostPhys.20.5.147),
both spin-orbit links point along $R\to d\to L$. At $\lambda=1/2$,
$\nu=1$, $\phi=\pi$, the search includes the unitary action

```math
d^\dagger_\sigma\mapsto d_\sigma,\qquad
f^\dagger_{L\sigma}\mapsto i f_{L\bar\sigma},\qquad
f^\dagger_{R\sigma}\mapsto -i f_{R\bar\sigma}.
```

Call this transformation $X$. The extra spin-dependent sign printed in
Eq. (9) makes the square of the
map reverse the hybridization of Eq. (1). `Tests/Andreev.wlt` checks both
forms directly, along with the transformation of charge, spin and the
phase derivative of the Hamiltonian.

### Many-body lifts and symmetry-enforced doublets

`ManyBodySymmetry[group, action]` gives the exact Fock-space representation
of a generator or enumerated element, for at most `"MaxModes" -> 8` modes
by default. Write the symmetry as $U K^a$, with $a=1$ for an antiunitary
and $K$ complex conjugation in `"FockStates"` order. `"Matrix"` is the
sparse matrix $U$. The transformed vacuum has coefficient $+1$ on the
occupation state filled precisely on the particle-hole exchanged modes.
This fixes a phase convention, including the signs from permuting fermions.

`product = SymmetryProduct[left, right]` applies `right` first and returns
another lift. Its `"Phase"` is relative to the vacuum convention. On input
parity $p$, `product["CommutationByParity"][p]` gives $`\zeta_p`$ in
$`AB=\zeta_p BA`$, or
`Missing["NotScalar"]` if there is no such phase. Phases of unitary squares
and commutation phases involving antiunitaries can depend on the lift
convention. An antiunitary square $`U U^*`$ is phase independent.

To find Kramers symmetries without specifying a transformation, lift the
16 antiunitary actions of the pair qubit and count them by the parities
on which they square to $-1$:

```wl
antiLifts = ManyBodySymmetry[group, #] & /@ Select[ops, #["Antiunitary"] &];
Sort[Tally[Sort /@ Lookup[antiLifts, "KramersParities"]]]
(* {{{}, 10}, {{-1}, 2}, {{1}, 2}, {{-1, 1}, 2}} *)
```

One of the two acting this way in both parities combines $X$ with the
antiunitary lead exchange $MK$:

```wl
lift[rules_, anti_] := ManyBodySymmetry[group, SelectFirst[ops,
  #["Antiunitary"] === anti && (group["Modes"] /. #["Rules"]) ===
    (group["Modes"] /. rules) &]];
xx = lift[{d[t_,a_] :> d[1-t,a],
           f[t_,l_,a_] :> -I l (1-2 t) f[1-t,l,1-a]}, False];
mk = lift[{f[t_,l_,a_] :> f[t,-l,a]}, True];
theta = SymmetryProduct[mk, xx];
{xx["SquareByParity"], Sort[theta["KramersParities"]]}
(* {<|1 -> -1, -1 -> -1|>, {-1, 1}} *)
bx = DiscreteSymmetryBasis[xx];
Lookup[bx["Blocks"], {"Parity", "Weight"}]
(* {{1, {I}}, {1, {-I}}, {-1, {I}}, {-1, {-I}}} *)
Lookup[SelectionRules[bx, number[d[]]-1], {"Bra", "Ket"}]
(* {{1, 2}, {2, 1}, {3, 4}, {4, 3}} *)
```

Although $X$ squares to the identity on fields, its lift in this convention
squares to $-1$. The antiunitary $(MK)X$ enforces doublets **within each
parity**. `CommutantDimensions[hp, junction]` gives 32 distinct energies and no
opposite-parity coincidences. `"KramersParities"` lists only entire
parity sectors on which a parity-preserving antiunitary squares to $-1$.
Inspect `"Square"` for more general actions. A symmetry with
`"ParitySign" -> -1` instead maps the two parity spectra onto each other.
When the square is not scalar, `DiscreteSymmetryBasis[SymmetryProduct[a,a]]`
resolves its eigenvalues for a lift `a`.

`DiscreteSymmetryBasis` accepts one lift or a list of commuting,
parity-preserving unitary lifts; `"Weight"` lists their simultaneous
eigenvalues. Charge relative to half filling, dot $`S_x`$ and $`\partial_\phi H`$
connect opposite $X$ labels at fixed parity. `SelectionRules[bx, theta]`
also gives the partner blocks; for an antiunitary these matrices multiply
**conjugated** ket coefficients.

### Which doublets cross as the phase varies?

Let $R$ exchange the leads and reverse the sign of all down-spin fields.
The product $Y=XR$ commutes with $H(\phi)$ at every phase, while $X$
maps $\phi$ to $2\pi-\phi$ and exchanges the two $Y$ sectors:

```wl
mirror = lift[{d[t_,a_] :> (2 a-1) d[t,a],
               f[t_,l_,a_] :> (2 a-1) f[t,-l,a]}, False];
yy = SymmetryProduct[xx, mirror];
{yy["SquareByParity"], SymmetryProduct[xx, yy]["CommutationByParity"]}
(* {<|1 -> 1, -1 -> 1|>, <|1 -> -1, -1 -> -1|>} *)
by = DiscreteSymmetryBasis[yy];
```

The two branches of each doublet therefore have opposite slopes at
$\phi=\pi$ and cannot hybridize while $Y$ is conserved. To distinguish
a linear crossing from a zero slope, `Tests/Andreev.wlt` computes the
characteristic polynomial $P(E,\phi)$ of each parity and $Y$ block.
At $\pi$ each block has 16 simple roots. A root is stationary precisely
when it is also a root of $`\partial_\phi P`$. For the parameters above,
the polynomial gcd has degree one in each block. This gives **15 linear
crossings per parity**. The remaining doublet in each parity is independent
of phase, at $E=1$ (even) and $E=0$ (odd) in the model's energy convention.

The polynomial test avoids differentiating arbitrarily ordered eigenvalues
of a degenerate matrix. A simple root of a single $Y$ sector satisfies

```math
\frac{d E}{d\phi}=-\frac{\partial_\phi P(E,\phi)}{\partial_E P(E,\phi)}.
```

The coprimality of $P$ with $`\partial_E P`$ is essential. Further,
the vanishing of the first derivative alone does not establish a flat
branch. The tests take each candidate eigenvector at $\pi$ and verify
its energy equation for the complete symbolic phase-dependent block.
A common eigenvector at all phases is sufficient here. In another
model a flat energy could have a rotating eigenvector.

The opposite $Y$ labels exclude level repulsion along the symmetric
path. For the linear pairs the phase derivative distinguishes the two
states even though the energies agree at $\pi$. A perturbation that
breaks $Y$ can open a gap only if the corresponding off-diagonal matrix
element is nonzero and the other protecting symmetries allow it.

### Spin qubit

In the [spin-qubit gauge](https://arxiv.org/abs/2610.08557), the gaps are
real and the spin axis is $z$. With symmetric contacts, $\nu=1$ and
$`W_N=0`$, a continuous charge survives at finite $`W_S`$:

```wl
snegrealconstants[phi, ws];
hs = AndreevSpinZBW[d[], leads, 2, 1, 1, 0, ws, phi];
q = (bcs[d[]] - anhop[f[-1], f[1]])/2;
{FindSymmetries[hs, junction]["Dimension"], ConservedQ[hs, q]}
(* {2, True} *)
```

The two generators can be chosen as $`S^z_{\mathrm{tot}}`$ and $Q$ above.
Here `anhop` creates and annihilates an interlead singlet with the
creation term
$`f_{L\uparrow}^\dagger f_{R\downarrow}^\dagger-f_{L\downarrow}^\dagger f_{R\uparrow}^\dagger`$.
Define $\eta$ on
annihilators by $`d_\sigma\mapsto-d_{\bar\sigma}^\dagger`$ and
$`f_{j\sigma}\mapsto f_{\bar j\bar\sigma}^\dagger`$, with $\bar j$ the other
lead. On electron fields it acts by conjugation with
$`\exp[i\pi(Q+S^z_{\mathrm{tot}})]`$. The transformation negates the
centered dot charge and the total spin raising operator, but leaves the
phase derivative and total spin projection invariant at $`W_N=0,\nu=1`$.
The tests also check energy-reflected bath pairs and the gauge equivalence
under $\phi\mapsto\phi+2\pi$.

The two-parameter scan at $\phi=\pi$ resolves an additional **ZBW** symmetry:

```wl
snegrealconstants[wn];
hsPi = AndreevSpinZBW[d[], leads, 2, 1, 1, wn, ws, Pi];
FindSymmetryEnhancements[hsPi, junction, {wn,ws}]["Enhancements"]
```

For this slice ($U=2$, $V=\Delta=1$) the generic dimension is one.
On the $`W_N`$ axis away from the origin it is four. On the $`W_S`$ axis
away from the origin it is two, **except at $`W_S=\pm1`$**, where it is
three. At the origin it is six. The [rank tests](../../Tests/Enhancements.wlt)
compare the entire real loci, including the intersection. Scanning
only the lines of vanishing bypass components could easily miss the two
isolated resonances without exact root isolation.

At $`W_N=0`$, $`W_S=s\Delta`$ with $s=\pm1$, define the lead combination
orthogonal to the hybridization and a fermion built from it:

```math
a_\sigma=\frac{e^{i\pi/4}f_{L\sigma}-e^{-i\pi/4}f_{R\sigma}}{\sqrt{2}},
\qquad
\chi_s=\frac{a_\uparrow-s a_\downarrow^\dagger}{\sqrt{2}}.
```

The pairing and direct tunnelling contributions to $`[H,\chi_s]`$ cancel.
The dot Hamiltonian commutes with $`\chi_s`$ at any gate voltage. At $\nu=1$
the conserved occupation $`\chi_s^\dagger\chi_s`$ supplies a third generator
alongside $Q$ and $`S^z_{\mathrm{tot}}`$. The zero mode itself changes fermion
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

The same ZBW mode extends to finite energy. For $`0\lt \phi\lt 2\pi`$, replace
$\pi$ by $\phi$ in $`a_\sigma`$ above. With $`W_N=0`$ and $s=\pm1$,

```math
W_S=s\Delta\sin(\phi/2)
\quad\Longrightarrow\quad
[H,\chi_s]=-s\Delta\cos(\phi/2)\chi_s.
```

The field has no dot component and is orthogonal to the hybridization.
The result holds for arbitrary dot interaction, detuning and hybridization.
For example, the search recovers the dispersion symbolically for $s=1$:

```wl
snegrealconstants[gap];
hs = AndreevSpinZBW[d[], leads, u, gap, v, 0, gap Sin[phi/2], phi, 1+x];
fields = FindEigenoperators[hs, junction, 1];
{Sort[fields["Frequencies"]], FreeQ[fields["Operators"], _d]}
(* {{-gap Cos[phi/2], gap Cos[phi/2]}, True} *)
```

To derive the tuning, let $`b_\sigma`$ be the bright orbital obtained by
changing the minus sign in $`a_\sigma`$ to a plus sign. In this basis
the pairing contains an intrachannel term proportional to $\cos(\phi/2)$
and an interchannel term proportional to $i\sin(\phi/2)$. The bypass
also mixes the channels. Their contributions to the commutator are

```math
\begin{aligned}
{}[H_s,\chi_s]={}&-s\Delta\cos(\phi/2)\chi_s
\\ &+\frac{i}{\sqrt2}\left[s\Delta\sin(\phi/2)-W_S\right]
(b_\uparrow+s b_\downarrow^\dagger),
\end{aligned}
```

for $`W_N=0`$. Thus one matrix element cancels; no constraint on the
interacting dot is needed. The following check keeps the parameters
free until after constructing the residual.

```wl
channel[a_, sign_] := (Exp[I phi/4] f[AN,-1,a] +
  sign Exp[-I phi/4] f[AN,1,a])/Sqrt[2];
full = AndreevSpinZBW[d[], leads, u, gap, v, 0, ws, phi, 1+x];
Table[
  chi = (channel[UP,-1] - s conj[channel[DO,-1]])/Sqrt[2];
  leak = (channel[UP,1] + s conj[channel[DO,1]])/Sqrt[2];
  Simplify[ExpToTrig[Expand[komutator[full, chi] +
    s gap Cos[phi/2] chi - I (s gap Sin[phi/2] - ws) leak]]],
  {s, {-1,1}}]
(* {0, 0} *)
```

### A dispersive check

At $\phi=\pi/3$ and $\Delta=2$ the ZBW frequencies are $\pm\sqrt{3}$
for $`|W_S|=1`$. With two equal-weight levels at $\epsilon=\pm1$ in each
lead, the same frequencies occur at $`|W_S|=2`$. `Tests/Andreev.wlt` checks
both signs, the full SNEG commutator and fermionic normalization. At
$`W_S=1`$ the dispersive cluster has no linear eigenoperator for generic
dot parameters.

In this discretization replace each $`f_{j\sigma}`$ in the tunneling
terms by $`(f_{j,+,\sigma}+f_{j,-,\sigma})/\sqrt2`$. Keep a gap on
each level separately and include its signed energy. This gives
an amplitude $V/2$ on the dot bonds and a factor $1/2$ on each
direct bond. With ten complex modes the full Fock space exceeds the
default state-space cap, while degree one has just twenty columns.

```wl
signs = {-1,1};
grid = Prepend[Flatten[Table[f[l,k], {l,signs}, {k,signs}]], d[]];
disp = HubbardAtom[d[],u,x] +
  Sum[k (number[f[l,k]]-1) - 2 bcs[f[l,k]] +
    genhop[v Exp[I l Pi/12]/2, f[l,k], d[]], {k,signs}, {l,signs}] +
  Sum[matrixhop[I ws Exp[-I Pi/6] PauliZ/2, f[-1,k], f[1,p]],
    {k,signs}, {p,signs}];
Table[
  rr = FindEigenoperators[Expand[ExpToTrig[disp /. ws -> w]], grid, 1];
  Sort[rr["Frequencies"]], {w, {1,2,-2}}]
(* {{}, {-Sqrt[3],Sqrt[3]}, {-Sqrt[3],Sqrt[3]}} *)
```

In the tuned dispersive cluster let $`s=\mathop{\mathrm{sgn}}W_S`$ and choose
the normalized field with $`[S^z_{\mathrm{tot}},\chi_s]=-\chi_s/2`$. Then
$`[H,\chi_s]=-s\sqrt{3}\,\chi_s`$. Its anticommutator spectral function
is a unit-weight line at $s\sqrt{3}$, since
$`\{\chi_s(t),\chi_s^\dagger\}=\exp(-i s\sqrt{3}\,t)`$. A dot field commutes
with $`\chi_s^\dagger\chi_s`$, so it cannot connect states differing only
in the occupation of this mode.
