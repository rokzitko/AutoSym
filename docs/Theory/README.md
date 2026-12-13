# Physical and mathematical foundations

The [calculation guide](../Methods/README.md) gives executable inputs.
Here energies and frequencies have the same units, $`\hbar=k_B=1`$.
All Hilbert spaces in the algorithms are finite. A bath extension is a
separate physical argument.

## What is the symmetry of a finite impurity?

### Three questions about the same spectrum

Consider a doublet at energy $E$ in an interacting nanostructure. One
possible explanation is spin rotation. Another is an antiunitary
operation whose square is negative. A third is that two unrelated levels
have crossed. The distinctions become experimental if one asks what
perturbation splits the doublet or whether a particular drive couples its
members.

For any orthonormal pair of degenerate eigenstates one can manufacture
the conserved operator $`|1\rangle\langle2|+|2\rangle\langle1|`$. Usually
this expression requires knowledge of the solution of the entire
many-body problem. It also makes no prediction about how to transform
the fields on the next bath site. A spin rotation does both jobs
differently: it is specified by its action on the elementary fields and
can be tested on a bond without knowing the spectrum.

It is therefore useful to pose three distinct inverse problems:

1. Which **linear canonical changes of fields** leave $H$ invariant?
   Their infinitesimal generators are quadratic. Their explicit action
   can be useful even on clusters too large to diagonalize.
2. Which **operators of specified complexity** commute with $H$ or raise
   its energy by a fixed amount? Degree, support and parity matter.
3. What is the **full degeneracy structure** of this particular finite
   spectrum? Energy multiplicities bound what any search for conserved
   operators can return.

The dimensions of the three answers need not be close. For instance, for
the symmetric two-level Anderson example there are six canonical
generators but 51 traceless Hermitian integrals. The discrepancy is
informative only after asking how many integrals are products.

### Parameters and scope

For a family $H(g)$ a generator may commute for every $g$, only on a
special locus, or only after it too has been changed with $g$. If
$`H=H_0+g H_1`$ and the same $G$ is to work on an interval, the two
coefficients of $`[H,G]`$ must vanish separately. This inference is invalid
for $G(g)$. Conversely, an accidental level coincidence can increase
the many-body commutant without changing the linear canonical group.

Exact microscopic symmetries constrain every energy scale. A Kondo fixed
point can acquire a larger symmetry when irrelevant couplings scale to
zero. Identifying that enhancement requires information about the flow.
In finite volume, equal low levels alone do not identify their
transformation law.

### A crossing with no new quadratic generator

Take the isolated Hubbard orbital
$`H=\epsilon_d(n_\uparrow+n_\downarrow)+U n_\uparrow n_\downarrow`$,
with $`U\gt 0`$ and $`n_\sigma=d_\sigma^\dagger d_\sigma`$. The energies of
the empty, singly occupied and doubly occupied configurations are
$`0,\epsilon_d,2\epsilon_d+U`$. At $`\epsilon_d=0`$ the empty state and both
spin states coincide. A number-conserving rotation cannot connect
them, and a quadratic pair term can only mix the empty and doubly
occupied states, which still differ in energy by $U$. The continuous
canonical generators remain total charge and the three spin components.

The operator connecting two of the degenerate states is easy to write:

```math
X_\uparrow=d_\uparrow^\dagger(1-n_\downarrow),\qquad
[H,X_\uparrow]=\epsilon_d X_\uparrow .
```

It adds an electron only to an empty site. At the crossing it is an
odd conserved operator containing a cubic term. The ordinary creator
also adds an electron to the down-spin state and is not conserved.
This is the distinction between a zero-energy transition and an
independent zero-energy fermion: the two parity sectors here have
different multiplicities at zero energy. The
[operator search](../Methods/README.md#conserved-operators-beyond-quadratics)
can use degree three and odd parity to find the Hermitian parts of $`X_\uparrow`$.

## Fields, phases and canonical transformations

### Levels, modes and Fock order

A level is a template for an orbital, for instance $`f_2`$. With spin
one-half it contributes two modes. A mode is one annihilator $`a_j`$ with
$j=1,\ldots,M$, satisfying

```math
\{a_i,a_j^\dagger\}=\delta_{ij},\qquad \{a_i,a_j\}=0 .
```

Let $`|n_1\ldots n_M\rangle=(a_1^\dagger)^{n_1}\cdots(a_M^\dagger)^{n_M}|0\rangle`$.
Acting at mode $j$ contributes the sign
$`(-1)^{\sum_{k\lt j} n_k}`$. The occupation tuple and its position in a
list of states are different pieces of information. Read both the
returned modes and the ordered occupation vectors when comparing against
an independent matrix implementation.

For an even Hamiltonian, $`P=(-1)^{\sum n_j}`$ commutes with $H$, including
in the presence of a singlet pair field. Operator parity is defined by
$`P O P=p_O O`$; it predicts $`p_{\mathrm{bra}}=p_O p_{\mathrm{ket}}`$.
This grading persists when charge is lost. A transformation interchanging
particles and holes on one mode reverses the parity of states, even though
it maps even operators to even operators.

### Hopping, pairing and gauge

The sign convention for a bond is
$`t_{ij}a_i^\dagger a_j+t_{ij}^*a_j^\dagger a_i`$. Under the active map
$`a_i\mapsto e^{i\theta_i}a_i`$, the coefficient acquires
$`e^{i(\theta_j-\theta_i)}`$. The product around a directed loop is
unchanged. A pair creation term on site $i$ instead gains
$`e^{-2i\theta_i}`$. It is inconsistent to move a superconducting phase
from one contact to another by transforming only the normal bonds.

A general linear map $a'=Ua+Va^\dagger$ treats both $a$ and the list
of creators as columns of length $M$. The canonical constraints are

```math
UU^\dagger+VV^\dagger=\mathbf1,\qquad UV^T+VU^T=0 .
```

The second equation follows from $`\{a'_i,a'_j\}=0`$ and has a transpose,
not an adjoint. A quadratic generator with anomalous terms can generate
such a rotation. Restricting to $V=0$ from the outset would remove the
charge SU(2) of a half-filled Anderson model.

### Spin and charge on a single level

Define $`S^+=d_\uparrow^\dagger d_\downarrow`$,
$`S^z=(n_\uparrow-n_\downarrow)/2`$, $`I^+=d_\uparrow^\dagger d_\downarrow^\dagger`$
and $I^z=(n-1)/2$. Lowering operators are the adjoints. Empty and full
states are spin singlets; singly occupied states are isospin singlets.
Each algebra has $`[J^+,J^-]=2J^z`$ and the two commute. Two useful
normalization checks are

```math
\mathbf S^2+\mathbf I^2=\tfrac34\mathbf1,\qquad
(2S^z)^2+(2I^z)^2=\mathbf1.
```

The centered Hubbard energy $U(n-1)^2/2+x(n-1)$ differs from
$`\epsilon_d n+U n_\uparrow n_\downarrow`$ by $U/2-x$, with
$`\epsilon_d=x-U/2`$. When differentiating an **absolute** energy with
respect to a gate, retain this offset. The derivative of the centered
form measures $n-1$.

## Real fields and the operator basis

### Normalization by the anticommutator

Set $`\gamma_{2j-1}=(a_j+a_j^\dagger)/\sqrt2`$ and
$`\gamma_{2j}=(a_j-a_j^\dagger)/(i\sqrt2)`$. These Hermitian operators
satisfy $`\{\gamma_a,\gamma_b\}=\delta_{ab}`$. In particular
$`\gamma_a^2=1/2`$. A real linear transformation preserves the algebra
exactly when its $2M$ by $2M$ matrix is orthogonal. Its identity
component is $\mathrm{SO}(2M)$. The Lie algebra consists of antisymmetric
matrices, hence one independent plane for each $`a\lt b`$.

Take $`G_{ab}=i\gamma_a\gamma_b`$ and act by
$`O\mapsto e^{i\theta G_{ab}}Oe^{-i\theta G_{ab}}`$. Differentiation gives

```math
i[G_{ab},\gamma_c]=\delta_{ac}\gamma_b-\delta_{bc}\gamma_a .
```

For $a=2j-1,b=2j$ the generator is $`n_j-1/2`$. Exponentiation through
$2\pi$ restores both axes but gives $-1$ on the state space. Thus the
field rotation and its action on a ket already differ for a single mode.
The lift of the connected rotation group is described by the spin double
cover. Scalar phases disappear when acting by conjugation.

### Ordered words

For $`A=\{a_1\lt \cdots\lt a_k\}`$ let
$`B_A=i^{\lfloor k/2\rfloor}\gamma_{a_1}\cdots\gamma_{a_k}`$ and
$`B_\varnothing=\mathbf1`$. Reversal of the word costs
$(-1)^{k(k-1)/2}$; complex conjugation of the prefactor compensates it.
These $2^{2M}$ Hermitian words are orthogonal with respect to the
normalized trace:

```math
2^{-M}\mathop{\mathrm{Tr}}(B_A B_B)=2^{-|A|}\delta_{AB}.
```

To see this, cancel coincident axes. Every nonempty residual word has
zero trace: for an even word conjugate by a contained axis, and for an
odd word by an absent one, normalizing the axis to square to one.
The number of words equals the dimension of all matrices on the
$2^M$-dimensional Fock space. In comparing norms across different degrees,
the factor $`2^{-|A|}`$ therefore matters.

The degree is the size of the surviving ordered index set, not simply
the number of field symbols typed into an input. For example
$`n_\uparrow n_\downarrow`$ has constant, quadratic and quartic pieces.
The centered interaction $`U(n_\uparrow-1/2)(n_\downarrow-1/2)`$ is a
pure four-axis term. Orthogonal field transformations preserve each
degree, which is why the continuous constraints from different degrees
can be imposed simultaneously without cancellations between them.

## Lie algebras and what their labels mean

### From commutators to rotations

The conserved Hermitian generators form a real vector space closed under
$`-i[G,H']`$ for any two members $G,H'$. Closure follows from the Jacobi
identity with the physical Hamiltonian. For a basis $`G_i`$ write
$`[G_i,G_j]=i\sum_k f_{ij}{}^kG_k`$. A basis change alters all the
coefficients but leaves the algebra unchanged. The **center** consists
of generators commuting with every generator. Commuting with the
Hamiltonian alone is a weaker condition.

The representation by real skew matrices has a positive invariant metric,
$-\mathop{\mathrm{tr}}(XY)/2$. In this compact setting the algebra splits
into its Abelian center and simple ideals. A **Cartan subalgebra** is a
maximal commuting subalgebra. Its dimension is the rank and includes the
center. For spin SU(2), any chosen spin axis suffices. Physical charges
can be arbitrary linear combinations of the axes actually returned.

### Weights, roots and the two representations

Choose Cartan operators $`C_i`$, $i=1,\ldots,r$. A simultaneous eigenket
has weight $\lambda$ if $`C_i|\lambda\rangle=\lambda_i|\lambda\rangle`$.
On the algebra itself the same commuting operators act by commutators.
A complex generator $`E_\alpha`$ with
$`[C_i,E_\alpha]=\alpha_i E_\alpha`$ defines a root if $\alpha\ne0$.
It moves a weight by $\alpha$ whenever the resulting vector is nonzero.
Roots belong to the adjoint representation; the weights of the Fock
representation normally form a different set.

A generic direction in Cartan space distinguishes positive roots by
the sign of their projection. A positive root is simple if it is not
a sum of two positive roots. With a common invariant metric use the
row-coroot convention

```math
A_{ij}=\frac{2(\alpha_i,\alpha_j)}{(\alpha_i,\alpha_i)},\qquad
m_i=\frac{2(\alpha_i,\lambda)}{(\alpha_i,\alpha_i)} .
```

The $`m_i`$ for a highest weight are nonnegative integers, the Dynkin
labels. For SU(2) there is one label $2j$ and one positive root. For
SU(3) the fundamental and its complex conjugate exchange the two labels.
Charges along the center require separate specification. The full highest
weight carries this information, the Dynkin labels alone do not.

### Global identifications

A Lie algebra determines infinitesimal rotations. It cannot distinguish
SU(2) from SO(3). To decide the faithful group examine which central
elements act trivially on the objects of interest. For example, on one
spinful site the states transform as $(2,1)\oplus(1,2)$ under spin and
isospin. The pair of negative identities acts as $-1$ on every ket, and
trivially on all operators. For $L$ such sites the common sign on kets
is $(-1)^L$. A group acting on rays, fields or state vectors can therefore
have a different kernel. Discrete components require further tests.

On the electron fields the faithful connected group in this example is

```math
\frac{\mathrm{SU}(2)_{\mathrm{spin}}\times\mathrm{SU}(2)_{\mathrm{iso}}}
{\{(1,1),(-1,-1)\}}\simeq\mathrm{SO}(4).
```

A rotation by $2\pi$ in **just one** factor negates each electron field.
This operation is visible to an odd probe and invisible on the algebra
of even observables. The quotient to take therefore depends on which
operators the experiment can access.

The [spinless triple dot](../../Examples/TripleDots/README.md) gives
another example. A number rotation and a flavor rotation act on the
one-electron space as $e^{i\theta}U$ with $U\in\mathrm{SU}(3)$.
The action is trivial if $U=e^{-i\theta}\mathbf1$; taking its determinant
forces $3\theta=0$ modulo $2\pi$. Thus the faithful group on the fields is
$`[\mathrm{U}(1)\times\mathrm{SU}(3)]/\mathbb Z_3=\mathrm{U}(3)`$.
On two-electron states the central flavor phase is squared, as required
for the conjugate representation. The same cancellation works in every
particle sector when the number generator is $N$. Shifting $N$ by a
constant changes a common phase on kets, but not the field action.

## Discrete symmetry and antiunitarity

### A field map and its lift

The search considers permutations of complex modes, possible exchanges
with their adjoints, and fourth-root rephasings. This is a finite
subgroup of linear canonical maps. A generic orbital mixing through a
nontrivial angle is outside it. A member can also belong to a continuous
group, so its order cannot count disconnected components of the full
symmetry group.

Choose occupation vectors real. Complex conjugation $K$ in this basis
preserves the matrices of bare annihilators and sends $i$ to $-i$.
An antiunitary has form $\Theta=UK$. Invariance requires
$`UH^*U^\dagger=H`$. This differs from a transposition or reversal
of operator order. On a spinful orbital physical time reversal also
rotates spin; $K$ alone need not represent it.

For two lifts $`A=U_AK^a`$ and $`B=U_BK^b`$, the matrix of $AB$ is
$`U_A U_B`$ for $a=0$ and $`U_A U_B^*`$ for $a=1$. The conjugation bit
adds modulo two. In particular

```math
(e^{i\theta}UK)^2=UU^*,\qquad
(e^{i\theta}U)^2=e^{2i\theta}U^2 .
```

The antiunitary square is independent of phase. Two commuting field
actions can have lifts that anticommute. This is a projective
representation: multiplication agrees up to a phase. A phase depending
on the input parity must be read in the appropriate sector.

### Which degeneracy follows?

If $\Theta$ preserves a sector and $\Theta^2=-1$ there, any eigenstate
and its image have the same energy and are orthogonal. Indeed,
$`\langle\Theta u|\Theta v\rangle=\langle v|u\rangle`$ with
$u=\psi,v=\Theta\psi$ gives a number equal to its negative. This is the
Kramers argument. If the operation instead flips parity, the equal-energy
partner is automatically in a different sector, irrespective of the
square. If the square is nonscalar, resolve it before applying either
argument to a smaller invariant space.

For a unitary $X$, let $XOX^{-1}=\xi O$ and $`X|k\rangle=x_k|k\rangle`$.
Then $O$ requires $`x_b=\xi x_k`$. Complex labels such as $\pm i$ are
legitimate. For an antiunitary that commutes with $X$ the transformed
ket has label $`x_k^*`$ instead. This simple conjugation can exchange
sectors even without a minus sign in the commutation law.

## Conserved quantities and the commutant

### What degeneracy buys

Write $`H=\sum_E E\Pi_E`$, $`m_E=\mathop{\mathrm{rank}}\Pi_E`$. Sandwiching
the equation $`[H,O]=0`$ between spectral projectors gives
$`(E-E')\Pi_E O\Pi_{E'}=0`$. Each equal-energy block is unrestricted.
The **commutant** is the direct sum of matrix algebras on these blocks.
Its complex dimension, equivalently the real dimension of its Hermitian
part, is $`\sum_E m_E^2`$. Subtract one for the global identity.

For a nondegenerate spectrum each projector is explicitly

```math
\Pi_E=\prod_{E'\ne E}\frac{H-E'\mathbf1}{E-E'} .
```

Every integral is then a polynomial in $H$. This mathematical fact
does not make particle number useless. Its simple local expression may
persist across system sizes while the interpolating polynomial changes
completely. It does mean that a large raw count on a small cluster is
poor evidence for integrability.

### Odd charges and strong pairing

An odd conserved operator is a map between even and odd eigenspaces of
the same energy. One shared level suffices. A Hermitian odd integral
with square proportional to the identity and nonzero is stronger: after
normalization it is an invertible map both ways, so all multiplicities
agree. Conversely, equal multiplicities allow a unitary identification
of the sectors at every energy and an odd Hermitian involution formed
from those identifications. Nothing in that construction guarantees
locality or low degree.

Keep three tests separate: a crossing of opposite-parity ground states,
pairing throughout the spectrum, and existence of a short fermionic
zero mode. The last implies the second if the canonical anticommutator
holds; the first generally implies neither. In an open system coupling to
an additional orbital can lift the pairing even if the old ground-state
crossing can be restored by retuning a gate.

## Dynamics as an operator eigenvalue problem

### Energy differences rather than energies

On the complex space of operators define $`\mathcal L O=[H,O]`$.
For the trace inner product, cyclicity gives
$(A,\mathcal L B)=(\mathcal L A,B)$. Matrix units
$`|b\rangle\langle k|`$ have real eigenvalues $`E_b-E_k`$. A solution at
frequency $\omega$ combines transitions with exactly the same signed
energy difference. In the Heisenberg picture $O(t)=e^{i\omega t}O$.
An electron annihilator of energy $\epsilon$ has **negative**
commutator frequency $-\epsilon$.

The adjoint reverses the frequency. Because $\mathcal L$ is a derivation,
products and commutators have the sum of the frequencies when nonzero.
For a linear field $a$ with nonzero frequency, $a^2$ is a scalar by the
canonical algebra but would carry twice the frequency. It must vanish.
Normalize $`\{a,a^\dagger\}=1`$; then $`n_a=a^\dagger a`$ is conserved.
For nonlinear fields the anticommutator can itself be a nontrivial
integral, and this reasoning no longer normalizes it by a scalar.

### Spectral consequences and limits

Define $`G^R_{aa^\dagger}(t)=-i\theta(t)\langle\{a(t),a^\dagger\}\rangle`$
and use Fourier factor $e^{i\omega t}$. For a canonical field with
$`[H,a]=-\epsilon a`$, the spectral function
$-\mathop{\mathrm{Im}}G^R/\pi$ is $\delta(\omega-\epsilon)$.
A different probe $d$ need not see that line. If $`[d,n_a]=0`$, then
matrix elements changing $`n_a`$ are exactly zero. Energy differences
alone predict possible positions, not intensities.

For a pair ladder $`[H,\eta^\pm]=\pm\Omega\eta^\pm`$ and
$`[\eta^+,\eta^-]=2\eta^z`$, a nonzero step increases or decreases
the energy by $\Omega$. If $`[H,\eta^z]=0`$ then
$H-\Omega\eta^z$ commutes with the full triplet. This rewriting
distinguishes an ordinary symmetry of the shifted Hamiltonian from a
dynamical symmetry of the original one. The field or chemical potential
removed in making the shift must be restored when predicting spectra.
