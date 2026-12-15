# Methods and their limits

The [calculation guide](../Methods/README.md) shows complete sessions;
the [reference](../Reference/README.md) lists the output records. In
these algorithms $M$ counts complex modes, $n=2M$ real axes and $D=2^M$
occupation states. Cost estimates count scalar operations. Arithmetic
with rational functions or algebraic numbers can dominate these counts.

## Building an operator problem

### Input is part of the calculation

Choose a gauge, a level order and a common energy unit. A bath with
pairing and complex tunneling is a good test of all three. For a bond
from $f$ to $d$, `genhop[t,d[],f[]]` uses $t d^\dagger f$ and its
adjoint summed over spin. `bcs[delta,f[]]` accepts the complex coefficient
of pair creation; `bcs[f[],phi]` instead uses the phase $e^{i\phi}$.
`matrixhop[t,d[],f[]]` uses a spin matrix with row on $d$ and column
on $f$. In particular two spin-orbit links written with opposite
orientations require adjoint matrices to describe the same directed path.

SNEG normally orders an operator product formed with `nc`; ordinary
`Times` treats factors as commuting. For example `pow[number[d[]],2]`
has the one-body contribution $`n_d`$ as well as twice the double
occupancy. Computing the wrong product can give a Hermitian polynomial
with a perfectly plausible symmetry group. Check the four local
energies before interpreting a large calculation.

SNEG must recognize the scalars that can move through a product.
Declare parameters before constructing the Hamiltonian. `1/10` is
exact, `0.1` is not. Rationalizing a measured decimal does not establish
an exact equality of physical parameters. Use symbols for uncertain
couplings and give a separate estimate of the splitting caused by their
uncertainty.

### From SNEG to a coefficient table

The parser expands each mode into two real axes, normal orders, and
collects the coefficient of each ordered Hermitian word. A term with
$k$ fermion axes is even, so its ordered coefficient is divided by
$i^{k/2}$. Coefficients must be provably real. Terms with identical
index sets are summed before zero tests; the identity drops out of
commutators. This last step is not made when computing absolute energies.
If there are $T$ input products of at most $q$ fields, naive substitution
creates at most $T2^q$ terms before combining like terms, assuming the
products were already expanded in Dirac fields. The number of distinct
words may be much smaller.

Each local moment contributes a separate Cartesian triple. Different
moments commute with the fermions and with one another. Restricting to
one component per moment in each monomial lets the infinitesimal rotation
act on a vector index. Products of two components of a single general
spin can contain a quadrupole, whose identities depend on the spin
representation. Such products are outside this parser. A fermionic
embedding requires an explicit physical-sector check.

### A hand calculation of the coefficient table

Take a spinful level in up, down order and use $`B_{12}=i\gamma_1\gamma_2`$,
$`B_{34}=i\gamma_3\gamma_4`$. The two number operators are $`1/2+B_{12}`$
and $`1/2+B_{34}`$. Since the two planes are disjoint,
$`B_{12}B_{34}=B_{1234}`$. It follows that

```math
\epsilon_d n+U n_\uparrow n_\downarrow
=\epsilon_d+U/4+(\epsilon_d+U/2)(B_{12}+B_{34})+U B_{1234}.
```

The four-axis term is a volume form. Every rotation in four real
dimensions with determinant one preserves it. Only the two-axis term
can impose a continuous constraint. Its stabilizer preserves the complex
structure defined by the two equally oriented planes and is U(2).
At $`\epsilon_d=-U/2`$ that term vanishes, and all six planes survive.
This explains why the interacting atom can have the same continuous
canonical group as a zero Hamiltonian but a different many-body
commutant.

The distinction is measurable on the four states. When $U\ne0$ at the
symmetric gate the two doublets give $2^2+2^2-1=7$ traceless integrals.
The extra integral beyond the six planes can be taken as the quartic
word, itself a function of $H$. At $`U=\epsilon_d=0`$ the count jumps
to $4^2-1=15$, including odd operators connecting the two doublets.
A search for changes in the quadratic dimension will not distinguish
these two spectra.

## The continuous constraint matrix

### One column is one plane

Write $`H=\sum_A h_A B_A`$ and $`G=\sum_{a\lt b}g_{ab}G_{ab}`$.
Define $`C_{B,ab}`$ to be the coefficient of $`B_B`$ in $`i[G_{ab},H]`$.
For each occupied axis $a$ of a word of length $k$, choose an absent
axis $b$ in the same allowed block. Replace $a$ by $b$ and sort. The
entry is $`h_A`$ times the sign of this permutation and a sign for
orienting the generator plane. If both axes occur, their two contraction
terms cancel. If neither occurs, there is no contribution.

As a concrete column, take $`H=i\epsilon\gamma_1\gamma_2`$ and
$`G=i\gamma_2\gamma_3`$. Only the second axis moves, hence
$`i[G,H]=i\epsilon\gamma_1\gamma_3`$. Rotating the first two axes leaves
the same Hamiltonian invariant. In a many-term problem different input
words can contribute to one output word through **different** columns.
Null vectors encode the cancellations between those rotations.

For $s$ local moments the column count is
$P=n(n-1)/2+3s$. A purely fermionic word contributes $k(n-k)$ entries.
With $R$ distinct output rows, a dense elimination bound is
$O(RP\min(R,P))$. Sparsity often improves this; filling during elimination
can also remove that advantage. At fixed interaction degree the number
of potential rows is polynomial in $M$. No $D$-dimensional states are
required.

### Exactly what is certified

An independent basis of $\ker C$ spans every infinitesimal linear
canonical symmetry with the specified additional spin rotations. Constants
are absent because the planes are traceless. This is the stabilizer
calculation also underlying the Majorana approach of
[He, You and Xu](https://arxiv.org/abs/2603.18285). It does not impose
spatial locality, so rotations can exchange an impurity and bath orbital.
It does not search arbitrary nonlinear maps of fields.

For certain trigonometric inputs a regular specialization $`C_*`$ can
greatly simplify the calculation. A minor nonzero at that point is
generically nonzero, giving
$`\dim\ker C_{\mathrm{generic}}\leq\dim\ker C_*`$. If **every** independent
specialized vector annihilates the original symbolic matrix, the opposite
bound follows as well. If the check fails, the symbolic system must be
solved. A generator that turns continuously with the superconducting
phase is one reason the check can fail. The final vectors are tested
against the original constraints.

## Identifying the compact Lie algebra

### Exact brackets and centralizers

Embed each coefficient row in a skew matrix with the listed upper
triangle. Commuting these matrices realizes the same brackets as
$`-i[G_i,G_j]`$. If $V$ is the $d$ by $P$ matrix of independent rows,
choose $d$ independent columns. Restricting to those coordinates and
multiplying by the inverse square submatrix determines the linear
combination for each bracket. This uses closure of the stabilizer.
One can check the result directly with `komutator` in the original fields.

Write $`(F_i)_{jk}=f_{ij}{}^k`$. Then $`c_iG_i`$ is central precisely when
$`\sum_i c_i F_i=0`$. To find a Cartan subalgebra, begin with available
commuting diagonal charges and intersect their centralizers inside the
conserved algebra. If the residual subalgebra is non-Abelian, choose a
noncentral element in it and take its centralizer there. The dimension
strictly decreases at each such step. Once the residual space commutes
with itself, any additional commuting element would already have
survived all the intersections.

### Working in a nonorthogonal basis

The plane metric in generator coordinates is $VV^T$, not generally
the identity. Orthogonalize with that metric both in the full algebra
and in the Cartan subspace. The commutator actions of Hermitian Cartan
generators then become commuting Hermitian matrices in the adjoint
representation. Diagonalize a regular real combination, and obtain the
root coordinates from all the individual actions on its eigenvectors.
The numerical transformation stored as `CartanNormalization` acts on
**column vectors** of Cartan eigenvalues.

The implementation tries up to four directions with square roots of primes,
at 50-digit precision. It checks Hermiticity, the rank-dimensional zero
space, separation of the positive spectrum and joint eigenvector residuals.
Positive roots not resolvable into sums of two positives are simple.
Cartan entries must be close to integers with the appropriate signs,
and component dimensions must sum correctly. The root tests use an
absolute threshold $10^{-15}$. These checks discriminate, for instance,
the rank-three dimension-21 types $`B_3`$ and $`C_3`$ by root lengths.

The brackets require $d^3$ stored coefficients. Dense diagonalization
of a single adjoint combination is cubic in $d$; testing all pairs of
positive roots for each candidate simple root can also be costly.
An unresolved classification is reported separately from the exact
kernel. Specialize symbolic coefficients, inspect conditioning, and
match physical rotations before assigning the global symmetry group.

### Reading a root calculation by hand

For a single spin factor take the ordered basis $`S_x,S_y,S_z`$ and choose
$`S_z`$ as Cartan generator. The adjoint action sends $`S_x`$ to $`iS_y`$,
$`S_y`$ to $`-iS_x`$ and $`S_z`$ to zero. On the first two coordinates it is

```math
\begin{pmatrix}0&-i\\ i&0\end{pmatrix}.
```

Its positive eigenvector $(1,i)^T$ is the raising operator, not a spinor
state. The two nonzero eigenvalues are $\pm1$ in this normalization,
even for a Fock space containing only spin zero and spin half. In the
spin-half representation the weights are $\pm1/2$ and the positive root
connects them. The highest Dynkin label is therefore
$2(1/2)\cdot1/1^2=1$.

If elimination returns $`2S_z`$ instead, the raw weights become $\pm1$
and the root is 2. Comparing the rescaled weights to the old root would
give the wrong highest vectors. Applying the same metric transformation
to both preserves the answer. This is especially important in a direct
sum where the Cartan vectors can mix the spin and charge axes. A central
charge has no nonzero adjoint eigenvalue even when it distinguishes
several multiplets.

## Finding parameter manifolds

### Why a single determinant is useful

Let $C(x)$ be rectangular with generic rank $r$. Pick $r$ pivot columns,
then $r$ independent rows of those columns, and take their determinant
$p(x)$. It is a nonzero polynomial. Every enhancement forces all
$r$-minors to vanish and in particular $p(x)=0$. The converse fails:
another minor may still be nonzero. Isolate real roots, remove duplicates,
and recompute the full rank at each. A constant nonzero minor rules out
enhancements on the entire real line.

For example $C(x)=(x,1)^T$ has a pivot that can vanish at zero but never
loses rank. For $\mathop{\mathrm{diag}}(x,x-1)$ either root increases
the nullity. Substituting these parameters into a *generic basis*
would miss both. If the maximum entry degree is $p$, the certificate has
degree at most $rp$. Root isolation rather than matrix assembly can
dominate the cost.

### More than one parameter

Represent rows as equations linear in the unknown generator coefficients.
For a pivot $`p(\mathbf g)y_i+r=0`$, first ask whether $p=0$ and $p\ne0$
are each feasible in the current real domain. On the nonzero branch,
eliminate $`y_i=-r/p`$ and clear denominators known to be nonzero. On the
zero branch keep the equation $r=0$. Dropping it would introduce spurious
free directions. Continue until counting free coefficients suffices.

For $C=\mathop{\mathrm{diag}}(x,y)$ there are two rank-one half-axis pairs
excluding the origin and a separate rank-zero intersection. For the
single entry $x^2+y^2$ the only real zero is the origin. Treating every
polynomial factor as if it defined a real hypersurface gives the wrong
answer. The algorithm uses real feasibility and groups regions of equal
dimension. Branches may grow exponentially in the number of ambiguous
pivots. The limit applies before merging. An exhausted limit gives no
partial classification.

Rational families can sometimes be cleared by multiplying all of $H$
by a common nonzero denominator. Record and enforce the excluded set:
a zero of that denominator can produce a fictitious zero Hamiltonian.
Scaling also rescales any nonzero eigenoperator frequency. For periodic
phases a tangent half-angle coordinate omits one point of the circle;
test the omitted phase separately.

## Higher-degree integrals

### Clifford products without state vectors

Let $A,B$ be ordered sets with overlap $k$, and let $s$ count pairs
$a\in A,b\in B$ for which $`a\gt b`$. Sorting and contracting gives

```math
B_A B_B=(-1)^s2^{-k} i^{k-(|A|\bmod2)(|B|\bmod2)}
B_{A\triangle B}.
```

The output index is the symmetric difference. For Hermitian words the
reverse product is the adjoint, so only imaginary coefficients contribute
to $`-i[B_A,B_B]`$. A bit mask represents the set; intersection, exclusive
or and prefix parities implement the three required counts. Since $H$
is even, the output parity is the trial parity. An even interaction of
degree $q$ and an input of degree $k'$ can produce degree $q+k'-2$
at one shared axis. For a quartic interaction this exceeds the input
degree by two.

For a cutoff $d$ there are
$`W=\sum_{k\in\mathcal K}\binom{2M}{k}`$ columns, with $\mathcal K$
the selected positive degrees through $\min(d,2M)$. Assembly tests one
product per Hamiltonian word and trial word. The full range has
$4^M-1$ columns. A rightmost-pivot reduction, with words in ascending
degree, gives a basis adapted to the filtration: keeping all rows up to
a specified highest degree gives the corresponding solution space.
An arbitrary numerical eigenbasis need not have this property.

### Removing functions and products

At degree $k$ let $\mathcal A$ be the unital complex star algebra
generated by $H$ and **all** conserved Hermitian solutions of degree
below $k$. The finite-dimensional double commutant theorem gives
$\mathcal A=(\mathcal A')'$. To see why, decompose the space into
irreducible modules for $\mathcal A$, grouping equivalent copies:

```math
\mathcal H=\bigoplus_\lambda V_\lambda\otimes W_\lambda .
```

The algebra acts as the full matrix algebra on each $`V_\lambda`$ times
the identity on $`W_\lambda`$. Its commutant acts on $`W_\lambda`$ instead.
Taking the commutant a second time restores the first algebra.

Start with all integrals of $H$. Intersect with the centralizers of
the lower-degree generators to get $\mathcal A'$, omitting the irrelevant
identity. In the new degree test which linear combinations commute with
this whole space. Eliminate those combinations and retain complementary
pivot representatives. Both parities are necessary internally: a product
of two lower odd integrals can be even. Generating only products whose
individual degrees add up to $k$ would miss cancellations in longer
products. The price is a full-word calculation even for a small requested
cutoff. The result is a vector-space complement, not a unique set of
primitive charges.

### Counting without constructing integrals

Construct the exact two parity matrices and characteristic polynomials
$`p_\pm`$. For a square-free decomposition $`\prod_j f_j(E)^j`$ with pairwise
coprime square-free $`f_j`$, the distinct energy count is
$`\sum_j\deg f_j`$, while $`\sum_j j^2\deg f_j`$ counts commuting Hermitian
matrix elements including the identity. Apply the latter count separately
and to $`p_+p_-`$. The difference gives the odd dimension. Equality of the
monic polynomials tests complete parity pairing. This avoids numerical
thresholds on energy spacings but still builds matrices with dimension
of order $D$; exact characteristic polynomials may be expensive long
before the operator search becomes impractical.

## Discrete maps and their state matrices

### Reducing signs to binary equations

A permitted permutation $\pi$ of real axes maps each adjacent Dirac
pair to another adjacent pair, with either orientation. Before testing
signs there are at most $2^M M!$ such permutations. Incidence counts of
axes and pairs in the nonzero words must be preserved. Testing these
invariants on a partial assignment prunes many branches; a sparse or
zero Hamiltonian can have little distinguishing information.

For a surviving permutation let $`s_a\in\{0,1\}`$ indicate a sign reversal
and $b$ indicate complex conjugation. A nonzero word of length $2k$ can
map only to a coefficient of the same absolute value. Compare its
coefficient, including the sign of sorting $\pi(A)$, with the target.
Let $`r_A=0`$ for equality and 1 for opposite signs. The remaining test is

```math
\sum_{a\in A}s_a+kb=r_A\pmod2 .
```

The extra term comes from conjugating $i^k$. The binary coefficient
matrix is common to all candidates. Its homogeneous kernel generates
the sign freedom. Each feasible new permutation needs one particular
lift. The action on signed axes and on $\pm i$ gives a faithful finite
permutation representation, avoiding enumeration until explicitly
requested. The parity sign includes the conjugation of the coefficient
in $`P=(-2i)^M\prod_a\gamma_a`$.

### Restoring fermionic signs

For the state lift, the transformed vacuum must be annihilated by all
transformed annihilators. Fill precisely the output modes where these
are creators. Give this single occupation vector coefficient $+1$.
Apply the transformed occupied creators from right to left to produce
each column. The result has one nonzero entry per column and row.
For two swapped modes the two-particle state changes sign even if
neither individual mode carries a phase.

Building a lift requires $D$ columns; storing its sparse monomial matrix
is linear in $D$. Simultaneous eigenvectors of commuting unitary lifts
can become dense. An antiunitary is not diagonalized as if it were the
matrix $U$; use its square or compute its blocks between unitary sectors.
Check the matrix identity with $H$ conjugated when appropriate.

## Weights, highest states and tensor operators

### Resolving degeneracies

Begin with both parity blocks. Within each, diagonalize one Cartan matrix
at a time, carrying forward a complete orthonormal basis of each degenerate
eigenspace. The vectors in a block are stored as **rows of ket
coefficients**. If $B$ and $K$ are the respective row arrays, the
matrix of an operator $O$ is $`B^* O K^T`$. For $`UK_{\mathrm{conj}}`$ replace
the right array by its conjugate. Confusing the transpose with an adjoint
can go undetected in entirely real examples.

For a weight $\lambda$, collect all same-parity spaces of weights
$\lambda+\alpha$ with $\alpha$ positive. Stack the generator maps to
these spaces and find their common kernel on the original weight space.
All possible raising operations annihilate exactly the highest vectors.
Each independent vector gives one copy, not a new weight. With
$\rho$ half the sum of positive roots, the Weyl dimension formula is

```math
\dim V_\lambda=\prod_{\alpha\gt 0}
\frac{(\lambda+\rho,\alpha)}{(\rho,\alpha)}.
```

For SU(2) this gives $2j+1$. For SU(3) it gives
$`(m_1+1)(m_2+1)(m_1+m_2+2)/2`$.
Weights are matched in the common numerical coordinates at tolerance
$10^{-12}$; labels and dimensions must pass integrality checks.
The sum of dimensions times multiplicities must be $D$.

### A consistent ladder within every copy

For each simple SU(2) factor reconstruct an exact Cartan operator $`J_z`$
from the numerical integer coroot labels $2m$ on the weight spaces.
On the algebra, $`\mathop{\mathrm{ad}}_{J_z}`$ has eigenvalues $0,\pm1$.
The projector onto $+1$ is $`(\mathop{\mathrm{ad}}_{J_z}^2+\mathop{\mathrm{ad}}_{J_z})/2`$.
Apply it to a noncommuting generator,
fix the ladder phase and normalize to $`[J_+,J_-]=2J_z`$.
Act on the highest states with

```math
|j,m-1;\mu\rangle=
\frac{J_-|j,m;\mu\rangle}{\sqrt{(j+m)(j-m+1)}}.
```

If $H$ is invariant, Schur's lemma makes it the identity on the
representation times a matrix on the copy index $\mu$. Diagonalize
that matrix **once**, on the highest states, and use the same ladder
on the rotated copies. Diagonalizing independently at each $m$ would
leave unrelated phases and rotations, spoiling reduced matrix elements.
The assembled rows are checked for orthonormality and, if requested,
for their energy throughout each multiplet.

### Inverting the tensor expansion

For fixed spins $`j_k,j_b`$ write
$`C^{Kq}_{m_bm_k}=\langle j_km_k;Kq|j_bm_b\rangle`$. These matrices span the maps from
ket to bra. Their squared trace norm is $`(2j_b+1)/(2K+1)`$: the sum over
all $`q,m_k,m_b`$ is $`2j_b+1`$ by normalization, and rotation symmetry
shares that sum equally among the $2K+1$ components. Thus for one
factor the reduced coefficient is

```math
R^{Kq}_{\mu\nu}=\frac{2K+1}{2j_b+1}
\sum_{m_b,m_k}(C^{Kq}_{m_bm_k})^*
O_{m_b\mu,m_k\nu}.
```

For several factors use a product of the prefactors and coefficients.
For a scalar $K=0$ between equal spins this simply averages the diagonal
magnetic blocks. Without spin factors there are empty rank and component
tuples. These routines retain complete vectors, requiring $O(D^2)$
storage and up to cubic work for dense basis changes; repeated tensor
projections add a factor set by the allowed ranks and components.

## Operator multiplets and invariant correlators

### Commutators on a word space

A quadratic generator maps each word of degree $k$ to words of the same
degree. In the word basis `wordMatrix` gives the coefficients of
$`-i[G,O]`$, so $i$ times its square block represents
$`\mathop{\mathrm{ad}}_G=[G,\cdot]`$. All words of one degree have the
same trace norm. Hence $`\mathop{\mathrm{ad}}_G`$ is Hermitian for the
Euclidean product of coefficients, and the weight spaces of the Cartan
generators are orthogonal. They are resolved exactly as for states. An
operator of weight $\mu$, $`[C_i,O]=\mu_iO`$, shifts state weights by
$\mu$, so operator and state weights share the root coordinates.

Let $S$ be the support axes. Suppose a generator has $`g_{ab}\ne0`$ with
$a\in S$ and $b\notin S$. For a word $W$ on $S$ containing $a$,
$`[G,B_W]`$ then contains the word with $a$ replaced by $b$. Distinct
replacements give distinct words, so this term cannot cancel. The words
on $S$ of any nonzero degree are therefore invariant exactly when no
generator has such a plane. The generators without these planes form
the stabilizer subalgebra. Its rows are the null space of the mixing
columns of the coefficient matrix.

### Aligning repeated copies

Highest vectors of equal parity and weight generate equivalent irreps,
also at different degrees. Let $`v_1`$ be the reference highest vector and
$`v_a`$ that of copy $a$, both normalized. The unique intertwiner with
$`\varphi_a(v_1)=v_a`$ satisfies $`\varphi_a(Pv_1)=Pv_a`$ for every product
$P$ of generators. By Schur's lemma $`\varphi_a^\dagger\varphi_a`$ is a
scalar, equal to one by the normalization. Breadth-first search from
$`v_1`$ keeps the products that enlarge the span until the Weyl dimension
is reached.

The intertwiner commutes with the Cartan generators and hence with the
weight projectors. At each weight select independent projected products
of the reference copy and Gram–Schmidt them into $`E_{p1}`$. Applying
the same coefficients to the projected products of copy $a$ gives
$`E_{pa}=\varphi_a(E_{p1})`$, an orthonormal basis with the same
generator matrices. The calculation uses $`v_a/s_a`$, where $`s_a`$ is
the first nonzero coefficient. This usually removes normalization radicals;
the factor $`s_a/s_1`$ is restored at the end. Orthonormality of every
copy and equality of all generator matrices are checked exactly.

### Schur's lemma for correlators

Let $`H'`$ and $\rho$ commute with every generator. The connected group
then acts by $`O\mapsto UOU^\dagger`$ and leaves invariant
$`F(X,Y)=\langle\langle X;Y^\dagger\rangle\rangle`$. This holds for every
correlator built from $\rho$, the propagators $`e^{\mp iH't}`$ or
$`e^{-\tau H'}`$ and the two operators; $F$ is linear in $X$ and antilinear
in $Y$. On the components of two copies it is an invariant sesquilinear
form. It therefore vanishes between inequivalent irreps and equals
$`\delta_{pq}M_{ab}`$ between aligned equivalent ones. Expanding $A$ and
$`B^\dagger`$ gives

```math
\langle\langle A;B\rangle\rangle=F(A,B^\dagger)
=\sum_\lambda\sum_{a,b}M^\lambda_{ab}\sum_p\alpha^\lambda_{pa}\bigl(\beta^\lambda_{pb}\bigr)^* .
```

An even Hamiltonian conserves fermion parity, and the multiplets are
separated by parity. This also removes correlators between even and odd
operators. The signature determines a correlator up to the matrices
$`M^\lambda`$; it does not exclude further identities from discrete or
accidental symmetries. Weight spaces, highest vectors and products are
exact. For an irrep of dimension $n$ the search applies each generator
to at most $n$ vectors, and the alignment check compares $`n^2`$ matrix
elements per generator and copy.

## Searching for exact frequencies

### Leakage out of a trial space

Order the output rows of $`-i[H,\cdot]`$ so that the trial words appear
first. Write its matrix on trial coefficients as $\binom{A}{C}$. At a
known real $\omega$ solve the single rectangular problem

```math
\begin{pmatrix}iA-\omega\mathbf1\\ iC\end{pmatrix}v=0 .
```

Even when $A$ has an attractive spectrum, an eigenvector with $Cv\ne0$
is not an eigenoperator. For example, on a spinless interacting dimer
with $`U n_1 n_2`$ the commutator with $`c_1^\dagger`$ contains
$`U c_1^\dagger n_2`$. Discarding the cubic Majorana part replaces
$`n_2`$ by $1/2$ and invents a single line at the average of two addition
energies. The actual creators contain $`1-n_2`$ or $`n_2`$.

### Discovering all frequencies at a cutoff

Set $`V_0=\ker C`$ and $`V_{r+1}=\{v\in V_r:Av\in V_r\}`$. Every admissible
eigenvector belongs to $`V_0`$ and by induction to every subsequent space.
Whenever the inclusion is strict, dimension falls. In at most $W$
strict steps the invariant space stabilizes, possibly at zero. Its
restriction contains all and only the candidates that never leak out.
Within it the commutator is Hermitian in the word trace metric, so it
has a complete eigenbasis over the complex numbers.

In practice a row-reduced basis $R$ for $`V_r`$ provides coordinates by
its pivot columns. Read the tentative action $`A_r`$ from the corresponding
rows of $AR^T$ and null the residual $`AR^T-R^T A_r`$. This avoids
constructing a complement. Finally diagonalize $`iA_r`$, resolve each
frequency space by degree, and verify the full equations. The dense
eigensystem can be cubic in the surviving dimension even before the
cost of exact root representations. A fixed frequency bypasses this
step. At full degree with both parities, the spectrum must contain the
$D^2$ ordered differences of energies with one zero removed.
