# A local integral at a Majorana contact

An edge can hybridize with only one real component of each dot field.
In the [Majorana impurity model](https://doi.org/10.1103/PhysRevB.84.195310)
the uncoupled components survive interactions in a different form. We
retain one Majorana per spin at the contact, encoded by one spinless
complex level. This avoids adding artificial spectator Majoranas.

## The contact Hamiltonian

Write $`d_\sigma=(a_\sigma+i b_\sigma)/\sqrt2`$ and
$`c=(\xi_\uparrow+i\xi_\downarrow)/\sqrt2`$, with each real field squaring
to $1/2$. Set the coefficient of the ordered link to unity:

```math
H=\frac U2(n_d-1)^2+x(n_d-1)+i\sum_\sigma \xi_\sigma b_\sigma.
```

Compare the noninteracting symmetric point, $U=3,x=0$ and $U=3,x=1$.
Search first for **odd** degree-one integrals. Then test the simplest
even product of the two dark quadratures.

<!-- calculation -->

Run [`MajoranaEdge.wl`](MajoranaEdge.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/MajoranaEdge/MajoranaEdge.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
levels = {d[], c[]};
realPart[a_] := (a + conj[a])/Sqrt[2];
imagPart[a_] := (a - conj[a])/(I Sqrt[2]);
edge = {realPart[c[AN]], imagPart[c[AN]]};
dot = {d[AN, UP], d[AN, DO]};
dark = realPart /@ dot;
link = I Total[MapThread[nc, {edge, imagPart /@ dot}]];
h = HubbardAtom[d[], u, x] + link;
charge = I nc[dark[[2]], dark[[1]]];
show["Spin plus isospin", Expand[charge - spiny[d[]] -
  isospiny[d[]]] === 0];
cases = {link, h /. {u -> 3, x -> 0}, h /. {u -> 3, x -> 1}};
counts = Table[{FindConservedOperators[k, levels, 1,
  "Parity" -> -1]["Dimension"], ConservedQ[k, charge]}, {k, cases}];
show["{linear zero modes, conserved bilinear}", counts];
```

```text
Spin plus isospin: True
{linear zero modes, conserved bilinear}: {{2, True}, {0, True}, {0, False}}
```

<!-- end calculation -->

## Why the product survives

Each $`a_\sigma`$ anticommutes with both factors of each link and hence
commutes with the link. At symmetry the interaction, up to $U/4$, is
$`U a_\uparrow a_\downarrow b_\uparrow b_\downarrow`$. It anticommutes
with either $`a_\sigma`$ alone, but commutes with their product. In the
conventions of SNEG,

```math
Q=i a_\downarrow a_\uparrow=S_d^y+I_d^y,\qquad
Q^2=\tfrac14,\qquad
I^y=(I^+-I^-)/(2i).
```

The coefficient is fixed by the Majorana normalization. Neither dot spin
alone nor a single decoupled fermion accounts for this binary label at
nonzero $U$. A detuning rotates isospin about $z$ and destroys $Q$.
The script tests the identity by expanding in Dirac fields, checks its
square and compares fields along $y$ and $z$.

## What can be measured?

In an invariant ensemble the connected autocorrelation of $Q$ is constant,
$1/4-\langle Q\rangle^2$. With Fourier transform $`\int dt\,e^{i\omega t}`$
it contributes that variance times $2\pi\delta(\omega)$. This is an elastic
correlation; the retarded commutator of $Q$ with itself vanishes. Spin
spectroscopy measures only one term in $Q$. An elastic component of the
combined operator does not establish a unit-weight zero-energy electron pole.

**Extension.** Any even edge Hamiltonian commutes with this dot operator.
The proof therefore extends to a dispersive edge if every contact still
uses only $`b_\sigma`$. With complex amplitudes, first rotate the dot
quadratures and check whether all contact vectors for a given spin are
collinear in that plane. Coupling to the second real direction invalidates
the proof.
