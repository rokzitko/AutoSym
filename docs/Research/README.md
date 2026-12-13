# From a symmetry calculation to a prediction

The starting point is a comparison that an observable can decide. A
degeneracy, a missing spectral line and a matrix element insensitive
to a gate can all be useful clues, but they call for different tests.
Here is a workflow using the [example collection](../../Examples/README.md)
as a set of small experiments.

## Start with a generic Hamiltonian

### Write down the claim before choosing the cutoff

Suppose a line in a superconducting junction remains sharp as the dot
gate is varied. Three hypotheses make different predictions:

1. A decoupled **linear** Bogoliubov field has a frequency independent
   of the dot interaction. It pairs many-body energies, changes parity
   and has support only on bath modes.
2. A conserved **even** charge separates levels which otherwise could
   hybridize. Crossing branches need not have constant energy difference.
3. A matrix element vanishes in one low-energy doublet. No operator
   identity throughout the spectrum is necessary.

For the first hypothesis search odd degree one at the observed signed
frequency and at its negative. For the second look for generators and
discrete sectors, then block the perturbation. For the third compute
energy eigenvectors and project the actual probe. A generic full-word
search on a two-level truncation is an expensive way to decide the
first question and a poor way to decide the third.

### A reproducible baseline

Choose the smallest cluster that has all the interfering paths. A single
lead orbital can test a local bond sign, but cannot distinguish two
independent couplings to the same reservoir. A loop needs all of its
links. A question about screening-channel exchange needs at least one
terminal mode per channel.

Use nonzero rational parameters without imposed equalities for a first
count. Repeat with an inequivalent exact point and then with symbols for
the couplings in the proposed identity. Two matching counts are a
diagnostic, not a generic-rank proof. Record the energy origin,
mode order, contact directions and which coefficients were constrained
to be equal. An unlisted decoupled level and an explicitly free level
are different problems.

At baseline record the dimension, rank, center and a few familiar
commutators. Spin-independent normal hopping should preserve number and
total spin. A singlet source should break number but not spin. A local
transverse Zeeman field need not preserve laboratory $`S_z`$. A failed
control is more informative than a surprising classification. Resolve
it before scanning gates.

### A control for a complex bond

For two half-filled Hubbard orbitals connected by
$`t d_\sigma^\dagger f_\sigma+\mathrm{H.c.}`$, summed over spin, start
with $`t\gt 0`$. The staggered pair $`I_d^+-I_f^+`$ commutes with the bond.
Now replace $t$ by $`|t|e^{i\theta}`$. If this is the only link, the
phase can be removed by rephasing the fields. The dimension must
therefore stay fixed, although the old pair will generally fail.
For a candidate $`I_d^++z I_f^+`$ the mixed singlet coefficient is
$`t^*+zt`$. The new generator has $z=-e^{-2i\theta}$. In particular,
purely imaginary hopping needs a **sum**, not a difference.

This makes a useful test of two conventions at once. If the dimension
falls, inspect how the Hermitian conjugate of the hopping was entered.
If the dimension is unchanged but the proposed generator fails, check
which end of the bond carries the creator in the term proportional to
$t$. Reversing the link conjugates $z$. Use $t=1+i$ to distinguish the
two orientations; a purely imaginary hopping has real $z$ and will
miss this error. On a loop one must also test the
[flux constraint](../../Examples/Triangle/README.md#closing-the-loop).

## Identify generators in a physical basis

### Solve for an action rather than reading a long expression

The kernel basis is chosen for elimination. A printed sum of imaginary
currents, pair fields and charges can mix a familiar spin with a
less familiar orbital symmetry. Form $`G=\sum_i c_i G_i`$ with real
coefficients. The equations

```math
i[G,a_j]=\sum_k (A_{jk}a_k+B_{jk}a_k^\dagger)
```

are linear in $`c_i`$. Prescribe only the entries that have a physical
meaning. To seek a purely bath generator, set the rows on the dot
and their adjoints to zero. To seek a charge, impose $B=0$ and zero
off-diagonal $A$. To identify the correct spin projection, prescribe
the infinitesimal rotations of the dot spinor and let the bath rows be
determined by the Hamiltonian. Free coefficients describe a residual
ambiguity, often an independent bath symmetry.

In plane coordinates there is an efficient equivalent test. If the rows
of $V$ are `Coefficients`, choose a set $J$ of columns whose planes
touch a forbidden axis. The allowed combinations solve
$`(V_{:,J})^T c=0`$. Reconstruct $c^T G$ and check its commutator
directly. A diagonal number operator normally has a scalar offset;
subtract that offset before a traceless span comparison.

### Normalize by the representation

For a candidate number operator, verify that a field of physical charge
one has the desired commutator. For spin, test both $`[J_z,J_+]=J_+`$
and $`[J_+,J_-]=2J_z`$; the first fixes the axis scale, the second the
ladder magnitude. Neither fixes the ladder phase. Compare a specified
matrix element with a known phase to export a Nambu tensor. The
[multiplet example](../Methods/README.md#multiplets-and-reduced-matrix-elements)
does this for the staggered isospin.

To check a finite rotation generated by $G$, diagonalize its action on
the fields or exponentiate the $2M$-axis real matrix. A proposed
quarter turn may differ by fermion parity. Compare field images first,
then the lifted matrices if the phases on kets matter. Equality of
abstract Lie types cannot settle this comparison.

### Case: equal dimensions, different actions

At $3J=4U$ in the two-orbital Hund cluster, consider a joint orbital
transfer on the dots and bath. The gates $`x_1 n_1+x_2 n_2`$ contribute
a factor $`x_1-x_2`$ to its commutator. The corresponding interorbital
pair creator sees $`x_1+x_2`$. Equal and opposite detunings thus select
different generators from the enlarged algebra. At $U=3,J=4,V=1$ the
quadratic dimension is seven for both $(1,1)$ and $(1,-1)$, falling
to five for $(1,2)$. The [explicit tests](../../Tests/Orbitals.wlt)
verify which transformation survives. A dimension plot alone discards
that information.

The whole detuning plane illustrates how to read a rank condition.
For the same $U,J,V$ the generic algebra has five generators: total spin
and two independent channel charges. Away from the origin its dimension
increases to seven on

```math
x_1 x_2(x_1-x_2)(x_1+x_2)=0 .
```

On an axis the undetuned channel regains its staggered pair and adjoint.
On the two diagonals the new operators instead transfer an electron
or create an interorbital pair. At the origin all four pairs of
Hermitian generators coexist, giving $5+4\times2=13$. The
[two-parameter check](../../Tests/Enhancements.wlt) tests the real
locus and the intersection separately. In a device with independent
gates, varying both gates together keeps the ordinary transfer
symmetry, whereas changing their difference at fixed zero sum keeps
the anomalous one.

## Search for unexpected parameter relations

### From a point to a manifold

The exchange in the [Hund scan](../Methods/README.md#finding-enhanced-symmetry)
is $`-J\mathbf S_1\cdot\mathbf S_2`$. At $U=3$ the exceptional negative
exchange is $-12$. This is a point on a slice, not yet a relation
$J=-4U$. Vary $U$ independently, retain the hybridization, and compute
the joint rank regions. Classify a representative of every line and
their intersection. In particular at the origin the Hamiltonian becomes
quadratic and the common one-particle energies create extra rotations.
Extrapolating the line algebra to the intersection would miss them.

To understand a candidate relation, substitute it into the original
commutator and group by independent local operators. A newly conserved
sum may work because a hopping commutator cancels a pairing commutator,
or because two sites have become equivalent. These mechanisms respond
differently to changing the bath dispersion. A rescaling convention can
also hide the real condition: if $V$ denotes a total hybridization in
quadrature, individual equal-contact amplitudes are $V/\sqrt2$.

### First-order obstruction

Put $`H(t)=H_0+tH_1`$ and seek $`G(t)=G_0+tG_1+O(t^2)`$. The first two tests
are

```math
[H_0,G_0]=0,\qquad [H_0,G_1]=-[H_1,G_0].
```

The right-hand side must lie in the range of the original constraint
map in the chosen ansatz. A nonzero $`[H_1,G_0]`$ rules out the *fixed*
generator, but only failure of this linear solve obstructs a smooth
continuation through $`G_0`$ at first order. Success proves no higher-order
statement. For an eigenoperator replace the left map by
$`\mathcal L_0-\omega_0`$ and add $`\omega_1 O_0`$ to the right-hand side.
In a degenerate space the leading combination must be determined as
part of the solve.

This distinction explains the unequal-contact example. A null orbital
can rotate away from the original antisymmetric combination as the
contact vector turns. At an orbital-invariant interaction the rotated
charge survives even though the old one fails.

## Predict spectra and response functions

### Resolved intensities

Let $`p_k=e^{-\beta E_k}/Z`$, $`\Delta_{bk}=E_b-E_k`$ and
$`A_{bk}=\langle b|A|k\rangle`$. For a probe that acts on the ket,
the unsymmetrized transition density in a convention with unit-integral
delta functions is

```math
S_{AB}(\omega)=\sum_{bk}p_k A_{bk}^*B_{bk}
\delta(\omega-\Delta_{bk}).
```

Its integral is $\langle A^\dagger B\rangle$. The anticommutator
spectrum replaces $`p_k`$ by $`p_k+p_b`$; the commutator uses $`p_k-p_b`$.
A normalized electron has anticommutator weight one **per spin**.
A degenerate transition has vanishing commutator weight but can
contribute to a static isothermal susceptibility. With the convention
of the solver guide the zero-frequency connected response of Hermitian
$A$ is

```math
\begin{aligned}
\chi_A={}&\sum_{\Delta_{bk}\ne0}
\frac{p_k-p_b}{\Delta_{bk}}|A_{bk}|^2
\\ &+\beta\sum_{\Delta_{bk}=0}p_k|A_{bk}|^2-\beta\langle A\rangle^2 .
\end{aligned}
```

The limit follows from $`p_b=p_ke^{-\beta\Delta_{bk}}`$. Omitting the
second term would predict zero susceptibility for a free conserved
spin. For an unpolarized spin half it gives $\beta/4$.

### Degenerate perturbation theory

At a crossing with projector $\Pi$, the first-order slopes for a
parameter $g$ are the eigenvalues of $`\Pi\partial_g H\Pi`$ on its range.
Diagonal expectation values in arbitrary degenerate vectors can all be
zero while the actual slopes are nonzero. A unitary symmetry valid along
the entire path can remove the unwanted off-diagonal matrix elements.
A symmetry valid only at the crossing can relate opposite slopes without
preventing an avoided crossing away from it.

For two branches choose the local matrix

```math
H_{\mathrm{eff}}=E_0\mathbf1+v(g-g_0)\sigma_z+\delta\sigma_x .
```

A conserved $`\sigma_z`$ forbids $\delta$; a symmetry-breaking perturbation
opens a minimum gap $`2|\delta|`$. At $\delta=0$, a probe proportional to
$`\sigma_z`$ distinguishes the states but cannot drive the transition.
The [two-island example](../../Examples/TwoIslands/README.md) fixes
both coefficients from a projected exchange model. In a Josephson device
the equilibrium current of a branch has the factor $2e/\hbar$ times
its energy derivative with respect to the gauge-invariant phase, for
the corresponding positive current orientation. Restore $\hbar$ here
when converting to amperes.

### A response equality needs an ensemble

If a unitary symmetry takes $A$ into $B$, it also takes the preparation
$\rho$ into $U\rho U^\dagger$. Only when the preparation is invariant
can the two correlation functions be compared in the same ensemble.
The [spin–charge example](../../Examples/SpinChargeKondo/README.md)
gives a case in which fixed parity invalidates that inference. For an
antiunitary, complex conjugation and reversal of time must also be
accounted for; applying the unitary substitution rule to a complex
cross spectrum generally gives the wrong sign of its imaginary part.

## Extend a cluster into a reservoir

### A bondwise proof

Suppose $`G_C`$ is a cluster symmetry and $`H'=H_C+H_B+H_T`$ attaches
a bath. Seek $`G'=G_C+G_B`$ with $`[H_B,G_B]=0`$ and
$`[H_T,G_C+G_B]=0`$. This ansatz suffices for many physical symmetries.
Its failure leaves open a generator mixing the cluster and bath.
For a normal link $d^\dagger T f+\mathrm{H.c.}$ and number-preserving
Hermitian single-particle generators $`g_d,g_f`$, the last condition is

```math
g_d T=Tg_f .
```

Taking the adjoint implies $`[g_d,TT^\dagger]=0`$. Thus distinct singular
values of the contact matrix obstruct joint rotations mixing those
directions. Equal singular values permit a candidate rotation, which
must still commute with the separate Hamiltonians. For a common spin
rotation this test holds on every spin-independent link and by induction
on the full chain.

For a pair generator the link condition becomes
$`t_{ij}z_j+t_{ij}^*z_i=0`$. Real nonzero bonds force sign alternation.
For a chain with on-site energies $`\epsilon_i(n_i-1)`$ a pair on site
$i$ acquires frequency $`2\epsilon_i`$. A zero-frequency isospin therefore
requires vanishing $`\epsilon_i`$ on its support unless further
commutators cancel it. A phase-fixed singlet source instead preserves
physical spin. This is the reason to specify a chain class in
`NRGSymmetry`.

### A dispersive bath as a falsification test

Resolve each ZBW level into a reflected pair $\epsilon,-\epsilon$.
For equal contact weights, divide each old contact amplitude by
$\sqrt2$ to preserve the norm. A direct contact-to-contact matrix
element is distributed over **both** legs; with two modes per leg its
entries have a factor $1/2$. Merely duplicating the old hoppings changes
the model.

In the spin-qubit calculation at $\phi=\pi/3,\Delta=2$ the ZBW linear
mode occurs at $`|W_S|=1`$. The reflected pair with $\epsilon=1$ requires
$`|W_S|=2`$ for the tested solution at the same frequency. At the original
coupling even the degree-one search fails. Tracking just the energy
would obscure the changed interference condition. Two finite clusters
do not establish the continuum condition.

For a proposed linear bath field with components $`u_{k\sigma},v_{k\sigma}`$,
check three separate statements: the bath eigenvalue equation, vanishing
hybridization into each interacting dot field, and a finite norm
$`\sum_{k\sigma}(|u_{k\sigma}|^2+|v_{k\sigma}|^2)`$. In the continuum
replace the sum by the actual spectral measure. A formal singular
solution inside a continuum need not be a normalizable bound state.

### A normalization test that changes the conclusion

For a noninteracting example take a single level of energy $`\epsilon_d`$
with hopping $`t_k d^\dagger f_k+\mathrm{H.c.}`$ to orbitals of energy
$`\epsilon_k`$. For a creator $`u d^\dagger+\sum_k v_k f_k^\dagger`$
at energy $E$ outside the bath spectrum, elimination gives

```math
v_k=\frac{t_k^*u}{E-\epsilon_k},\qquad
E-\epsilon_d=\sum_k\frac{|t_k|^2}{E-\epsilon_k}.
```

It is the **second** power of the energy denominator that enters the
normalization. In the continuum set
$`J(\epsilon)=\sum_k |t_k|^2\delta(\epsilon-\epsilon_k)`$. Then

```math
|u|^2=\left[1+\int d\epsilon\,
\frac{J(\epsilon)}{(E-\epsilon)^2}\right]^{-1}.
```

Suppose a candidate energy approaches the lower band edge $`E_c`$ from
below, with $`J(E_c+s)\propto s^r`$ for small $`s\gt 0`$. For $`r\gt 0`$ the near-edge contribution to
the energy equation is finite. For $`0\lt r\le1`$ the normalization integral
still diverges. A finite cluster can therefore have a sequence of
well-defined eigenvalues approaching the edge with dot weight tending
to zero. This argument assumes a nonzero dot component and an ordinary
linear one-particle Hamiltonian. For an interacting dark mode whose dot
amplitude is identically zero, return to the uneliminated equations;
dividing by $u$ would discard the desired solution.

## Verify or reject a proposed identity

### Two independent routes

Take the candidate from a small exact calculation. Rewrite it in familiar
fields with a stated normalization. Compute the full SNEG commutator,
including all terms above the trial degree. Next construct the occupation
matrix directly, respecting the level order, and check a different
consequence. For example:

- For a ladder verify the signed energy differences of all its nonzero
  blocks, then its anticommutator or total spectral weight.
- For a discrete operation check the transformed vacuum, two-particle
  exchange sign, parity action and square. For an antiunitary compare
  $`UH^*U^\dagger`$ to $H$ using at least one complex hopping.
- For an enhanced algebra compare ranks on the manifold, just off it
  and at intersections. Pick a generator that should fail and calculate
  which independent term in its commutator reappears.
- For a reduced element reconstruct the ordinary matrix with Clebsch–Gordan
  coefficients. Compare after rotating the copies back to the same
  occupation basis. A mismatch within a degenerate subspace can be a
  unitary change of coordinates rather than a physical discrepancy.

### Negative controls with known answers

An unpaired bath mode can fake a fermionic zero mode. Couple it weakly
using an exact nonzero rational. A degeneracy that survives only the
disconnected limit is not evidence for an interacting strong zero mode.
An auxiliary representation can add genuine but unphysical symmetries:
the [spin-one example](../../Examples/Anisotropy/README.md) retains
only operators preserving the physical projector and acting nontrivially
there. The same issue arises for constrained fermion descriptions of
localized spins.

When checking a degenerate eigenvalue numerically compare projectors
or traces over the complete eigenspace. The quantity
$`\mathop{\mathrm{Tr}}(\Pi_b O\Pi_k O^\dagger)`$ is a sum of nonnegative
squared amplitudes independent of both basis choices. A single entry
from an arbitrarily chosen eigenvector is not. For a claimed exact zero
use a symbolic proof or exact algebraic test, reserving numerical
thresholds for matching and convergence.

### What to report

Specify the Hamiltonian and gauge, parameter domain, transformation,
operator equation, ensemble and predicted observable with units. State
whether the proof covers all modes, a parity or charge block, an effective
low-energy projection or a particular finite truncation. Give the
symmetry-breaking term and one independent diagnostic. Literature on
the same mechanism may use a different hopping sign or Nambu convention;
transform both the Hamiltonian and the probe before comparing conclusions.

For example, the following is a testable statement of the
[spin-split calculation](../../Examples/SpinSplit/README.md). In the
one-bath-level Anderson model with $U=4$, $\Delta=2$, $V=5/6$ and a
centered gate, the lowest spin doublet has signed splitting

```math
E_+-E_-=\frac{25}{26}h_d+\frac{1}{26}h_f+O(h^2),
\qquad h=\max(|h_d|,|h_f|).
```

The labels are total spin projections $\pm1/2$ and the Zeeman term is
$`+h_d S_d^z+h_f S_f^z`$. The fractions follow from a zero-field
eigenvector. The independent check is a uniform-field ladder, which
requires the two slopes to sum to unity. This last identity alone
cannot determine either fraction; resolving the local response used
the eigenstate, not just its spin label. Replacing the bath by a
continuum is a new calculation even if the uniform-field check still
passes.

## Budget a larger calculation

### Count before constructing

For $M=6$, degree two has 66 planes and the even search through degree
four has $66+495=561$ words. The full commutant search would have 4095
words. At $M=8$ the quadratic search still has only 120 planes, but
the even search through degree four has 1940 words and a full basis
has 65,536 coefficients. At $M=12$ one dense Fock matrix has
$4096^2$ entries, or 256 MiB at 16 bytes per complex number before
overhead; exact coefficients and multiple matrices can cost far more.

Choose the least expensive test that can decide the hypothesis:

1. Given the operator, test the commutator directly. Given only a field
   action, find the quadratic kernel without classification.
2. For a finite-frequency mode, fix the parity and frequency if justified.
   Search the lowest plausible degree and report it on failure.
3. For an enhancement, eliminate one coupling or use a physical slice
   before launching a multivariable search. A slice establishes only
   its own exceptional points.
4. For a finite degeneracy count, compare the cost of characteristic
   polynomials with the full word basis. Use product reduction only
   where explicit representatives are needed.
5. To continue a large problem iteratively, construct a small seed
   with one terminal site per channel. Match the physical subgroup
   before building any complete multiplets.

### A useful stopping criterion

Stop increasing the degree once an analytically verified operator gives
the intended prediction. Increase it further only to answer a separate
completeness question. A bound on the number of input words is not a
memory or runtime guarantee. Record the actual mode count, number of
independent parameters, word cutoff, parity, specified frequency and
whether classification or product reduction was requested. These
quantities often explain a cost difference better than the number of
sites alone.
