# Larmor precession and a local Knight shift

In a [spin-split superconducting host](https://doi.org/10.1103/PhysRevB.95.085115),
the field acting on the dot need not equal the field acting on the
quasiparticles. A uniform precession frequency and a renormalized
[local doublet splitting](https://doi.org/10.21468/SciPostPhys.15.2.070)
are consistent with each other.

## A solvable subgap doublet

Use the symmetric Anderson cluster

```math
H_0=\tfrac U2(n_d-1)^2+V\sum_\sigma(d_\sigma^\dagger f_\sigma+\mathrm{H.c.})
-\Delta(f_\uparrow^\dagger f_\downarrow^\dagger+\mathrm{H.c.}),
```

with $U=4$, $\Delta=2$, $V=5/6$. The Zeeman convention is
$`H=H_0+h S^z_{\mathrm{tot}}+x S_d^z`$. Thus $`h_f=h`$ and $`h_d=h+x`$ in
energy units. Set $h=1/3$ for the eigenoperator calculation. Separately
diagonalize the **zero-field** $`S^z_{\mathrm{tot}}=1/2`$ block to obtain the
weak-field splitting.

<!-- calculation -->

Run [`SpinSplit.wl`](SpinSplit.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/SpinSplit/SpinSplit.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = {d[], f[]};
h0 = AndersonZBW[d[], f[], 4, 5/6, 0, 2];
sz = spinz[d[]] + spinz[f[]];
raise = spinplus[d[]] + spinplus[f[]];
h = h0 + sz/3 + x spinz[d[]];
counts = Table[FindEigenoperators[h /. x -> a, levels, 2,
  "Parity" -> 1, "Frequency" -> 1/3]["Dimension"], {a, {0, 1/7}}];
show["Larmor ladders: uniform, unequal", counts];
ids = Flatten[Position[Diagonal[matrix[sz, levels]], 1/2]];
block[op_] := matrix[op, levels][[ids, ids]];
{es, vs} = Eigensystem[block[h0]];
ket = Normalize[vs[[First[Ordering[es]]]]];
weights = Simplify[2 ket . block[spinz[#]] . ket & /@ levels];
show["Lowest doublet energy", Min[es]];
show["Dot and host splitting fractions", weights];
```

```text
Larmor ladders: uniform, unequal: {1, 0}
Lowest doublet energy: -13/6
Dot and host splitting fractions: {25/26, 1/26}
```

<!-- end calculation -->

## Which probe sees the protected line?

Spin-independent hopping and singlet pairing imply

```math
[H,S^+_{\mathrm{tot}}]=hS^+_{\mathrm{tot}}+xS^+_d.
```

For $x=0$ a uniform transverse probe excites only steps of energy $h$
when it has nonzero weight. For $x=1/7$ there is no even quadratic
eigenoperator at that frequency. This last result is a statement at a
specific field and cutoff. The dot spin alone fails to commute with the
hybridization even at $x=0$, so a local probe can see other transitions.

## The slope from a two-state reduction

In the positive-projection block the spin sits either on the dot with
an even bath or on the bath with an even dot. Diagonalizing the even
bath gives energies $\pm\Delta$; the two dot-even states both have
energy $U/2$. The hopping between the two pairs of states is $V$ times
a unitary matrix, so one may rotate the degenerate dot-even pair.
The lower block then has diagonal entries $-\Delta,U/2$ and off-diagonal
magnitude $V$. With $a=U/2+\Delta$, the dot fraction is

```math
Z_d=2\langle S_d^z\rangle_+=
\tfrac12\left(1+\frac{a}{\sqrt{a^2+4V^2}}\right)=\frac{25}{26}.
```

The script checks the doublet energy against the full spectrum. To first
order in the fields, the signed splitting $`E_+-E_-`$ is
$`Z_d h_d+(1-Z_d)h_f`$. The host carries the missing $1/26$ of the spin.
A uniform field gives exactly $h$ until a change of the level being
tracked. A dot-only field gives a reduced slope. Neither fraction is a
universal continuum Knight shift.

**Extension.** Replace the bath by a two-contact Josephson junction.
Compute both slopes as functions of phase from the zero-field eigenvectors,
checking their sum before interpreting any phase dependence.
