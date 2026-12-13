# Parallel dots: what is dark?

Two nominally identical dots tunnel to the same contact. The one-particle
hybridization matrix has rank one. Does the resulting dark orbital have a
sharp occupation in an interacting eigenstate? This extension of the
[parallel-dot Anderson model](https://doi.org/10.1103/PhysRevB.74.045312)
lets the interdot repulsion compete with the on-site interaction.

## A continuous charge or a reflection?

Write $`q_i=n_i-1`$, $`b_\sigma=(d_{1\sigma}+d_{2\sigma})/\sqrt2`$ and
$`a_\sigma=(d_{1\sigma}-d_{2\sigma})/\sqrt2`$. For a single zero-energy contact $f$,

```math
H=\sum_{i=1}^2\left(\frac U2 q_i^2+\delta q_i\right)+Wq_1q_2
+\sqrt2 V\sum_\sigma(b_\sigma^\dagger f_\sigma+\mathrm{H.c.}).
```

Take $U=4$, $\delta=2/3$, $V=1$ in a common energy unit. The nonzero
gate avoids an additional particle-hole symmetry. Scan the **quadratic**
algebra versus $W$ and test a **quartic** observable independently.

<!-- calculation -->

Run [`ParallelDots.wl`](ParallelDots.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/ParallelDots/ParallelDots.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = {d[1], d[2], f[]};
q[i_] := number[d[i]] - 1;
h = Sum[HubbardAtom[d[i], 4, 2/3] + hop[d[i], f[]], {i, 2}] +
  w nc[q[1], q[2]];
odd = (number[d[1]] + number[d[2]] - hop[d[1], d[2]])/2;
mirror = 1 - 4 odd + 2 pow[odd, 2];
scan = FindSymmetryEnhancements[h, levels, w];
show["Generic dimension", scan["GenericDimension"]];
show["Enhanced {W, dim}", Lookup[#, {"Value", "Dimension"}] & /@
  scan["Enhancements"]];
tests = Table[{ConservedQ[k, odd], ConservedQ[k, mirror]},
  {k, {h, h /. w -> 4, h + hop[d[2], f[]]}}];
show["{occupation, parity}", tests];
```

```text
Generic dimension: 4
Enhanced {W, dim}: {{4, 8}}
{occupation, parity}: {{False, True}, {True, True}, {False, False}}
```

<!-- end calculation -->

## Reading the result

In the script `odd` denotes $`N_a`$, whose possible values are 0, 1 and 2.
Interpolation on these three integers gives
$`P_a=(-1)^{N_a}=1-4N_a+2N_a^2`$. The reflection interchanges the dots,
so every term contains an even number of dark fields. In contrast,
the interaction can move a *pair* between orbitals:

```math
\begin{aligned}
\frac U2(q_1^2+q_2^2)+Wq_1q_2
&=\frac{U+W}{4}(N_a+N_b-2)^2+\frac{U-W}{4}X^2,
\\ X&=\sum_\sigma(b_\sigma^\dagger a_\sigma+a_\sigma^\dagger b_\sigma).
\end{aligned}
```

The pair-transfer amplitude between $a$ and $b$ has magnitude $`|U-W|/2`$.
At $W=U$, spin and charge rotate separately on $a$ and on $b,f$:
$4+4$ generators. Density coupling still shifts addition energies, so
$a$ is not free. Doubling the second hopping breaks the original mirror.

**Spectroscopy.** A symmetric contact field $`b_\sigma`$ has zero matrix
elements between opposite $`P_a`$ sectors; an antisymmetric field has zero
matrix elements within a sector. At $W=U$ the former must also preserve
$`N_a`$. Thus a forbidden single-electron transition does not by itself
prove that a pair cannot tunnel.

**Check and extension.** The script verifies the swap on all 64 Fock states
and factors the commutator in $W-U$. A bath coupled only to $b$ preserves
the mirror. For proportional contacts rotate to the new null vector at
$W=U$; two independent contacts need not have a null vector.

The [discovery session](../../docs/Laboratory/README.md) extracts the
charge from the kernel and computes its spectral width away from $W=U$.
