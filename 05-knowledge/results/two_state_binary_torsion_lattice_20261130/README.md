# The two-state quadratic as a binary matrix, an integral lattice, and a torsion group

**PROVED:** exact binary realization, the no-reciprocity endpoint
of the mixed Moore law, transfer Smith formulas, and the local
two-root lattice classification in the stated squarefree case.
**CONDITIONAL:** applications to an actual degree-57 Moore graph.
**FINITE-EXACT:** small examples in the replay. The ordinary
Hamilton path count is not a spectral invariant.

Inherit the [two-state cycle transfer](../moore_cycle_dictionary_57_61_63_20261130/README.md),
the [integral Moore critical group analysis](../moore57_switching_flags_20261124/LOCAL-SMITH.md),
the [Paley quadratic trades](../paley_automata_orientation_trades_20261129/README.md),
and the [tournament degree-polynomial bridge](../degree_polynomial_tournament_f1_bridge_20261127/README.md).
The useful levels are: a local stencil, its rational modes, how
the modes glue over the integers, and which original vertex
basis made the stencil a combinatorial object.

## 1. A weighted transfer occurs exactly in a binary superclass

A loopless binary matrix describes four possible states for an
unordered pair: no arrow, either direction, or both. A tournament
is the subclass with exactly one arrow, i.e.
$A+A^{\mathsf T}=J-I$ over the **integers**. The matrices in the
superclass are binary, but their squares here are ordinary
integer matrix squares counting walks, not Boolean OR products.

For $z\ge1$, take a first block of two vertices with a reciprocal
edge between them, and a second block of $z$ independent vertices.
Both first-block vertices point to all of the second block;
every second-block vertex points back to the first of the two.
On vectors constant on each block, the adjacency is exactly
$$
T_z=\begin{pmatrix}1&z\\1&0\end{pmatrix}.
$$
Thus the hard-core transfer is an actual quotient of a binary
matrix, not a binary matrix itself when $z>1$.
With loopless equitable row sums these block sizes are optimal:
a vertex needs one internal neighbor in the first block and
$z$ distinct neighbors in the second. The mixed-pair superclass
matters. In a tournament the second block has internal
outdegree zero everywhere, hence size at most one. If it has
size one and $z=1$, all first-block vertices point to it, so
it cannot point back to one. Thus no tournament implements
this quotient, even without the minimal order requirement.

There is a separate literal interpolation in the binary space:
$$
A^2+A=(c-1)I+J.
$$
A loopless binary solution has $c$ reciprocal neighbors at every
vertex (read the diagonal). Since $A$ commutes with the right
side, $AJ=JA$, so all in- and outdegrees are a common $k$.
Row sums give $n=k^2+k-c+1$. On the zero-sum space the polynomial
is $X^2+X-(c-1)$. This is the
[mixed Moore equation](https://vbn.aau.dk/files/166247351/R_2013_13.pdf):
within this law, $c=k$ is the symmetric graph end, and $c=0$
prohibits all reciprocal pairs but still allows missing pairs.
At $c=0$ the quadratic is $X^2+X+1$, so its two nonconstant
roots have equal multiplicities. Trace zero gives
$k=(n-1)/2$, hence $k(k-1)=0$. The only solutions are the
singleton and the directed triangle. More generally a nonsquare
$4c-3$ forces $c=k(k-1)\le k$, leaving only those examples
and the undirected pentagon. At $c=1$ there is an infinite
mixed family: take states $(i,j)$ with $i\ne j$ on $k+1$ symbols,
and arcs $(i,j)\to(j,l)$ with $l\ne j$. For any ordered pair
of states, exactly one of a direct step and a two-step route
works; the two-step middle is forced to be $(j,r)$ for
destination $(r,s)$. This is the familiar diameter-two Kautz
line digraph. In particular an integer law at the directed
endpoint is far more restrictive than its reduction mod 2:
the [Paley automata](../paley_automata_orientation_trades_20261129/README.md)
have analogous quadratics on the binary even-word space, and
an orthogonal change of basis there can change the ordinary
Hamilton count.

## 2. The two rational modes need not split over the integers

For $z=t(t+1)$, the transfer has roots $a=t+1$, $b=-t$ and
gap $\Delta=a-b=2t+1$. Since $e_1,T_ze_1$ are an integral
basis, every integral matrix commuting with $T_z$ is in
$\mathbb Z[T_z]$. In eigenvalue coordinates this order is
$$
\{(u,v)\in\mathbb Z^2:u\equiv v\bmod\Delta\}.
$$
Indeed evaluation of a linear polynomial at $a,b$ gives
exactly these pairs. Thus the rational split algebra is
$\mathbb Q\times\mathbb Q$, but its integral lattice has an
index-$\Delta$ identifying condition. Individual projectors
divide by $\Delta$. Independent sign changes are allowed in
the diagonal split lattice; in the transfer lattice, when
$\Delta>2$ the only units are the two simultaneous signs.
This is a precise version of losing one sign symmetry
by retaining the integer gluing rather than the rational modes.

The weight sequence $2,6,56$ has gaps $3,5,15$. For the
negated transfer these give the nonprincipal Moore eigenpairs
$(1,-2),(2,-3),(7,-8)$. This is why reduction at 3 or 5
can collapse two modes rather than just erase a coefficient.

## 3. A lattice cokernel reads the glue as torsion

For any integer polynomial $f$, set
$u=(f(a)-f(b))/(a-b)$. Then
$$
f(T_z)=f(b)I+u(T_z-bI).
$$
The gcd of the four entries is exactly $g=\gcd(f(b),u)$:
one off-diagonal entry is $u$ and the diagonals recover
$f(b)$ up to multiples of $u$. The determinant is
$f(a)f(b)$. If $g\ne0$ the Smith diagonal is therefore
$(g,|f(a)f(b)|/g)$, allowing zero as a free coordinate.
If $g=0$ the whole matrix is zero.

The same integer Smith operations produce different torsion
readouts in different geometries. For a Smith factor $m>0$:
the integral cokernel gives $C_m$, the monomial torus kernel
gives $\mu_m$, and the same matrix on a product of elliptic
curves gives $E[m]$.
A zero factor gives a free coordinate in the lattice or a
whole factor of the relevant group in the kernel.
These are identities over the base field as group schemes,
since unimodular changes are group automorphisms in either
case. Over an algebraically closed field in characteristic
prime to $m$, $E[m]$ has two independent cyclic directions
of order $m$, whereas $\mu_m$ has one. Rational torsion
requires Galois-fixed points, and characteristic-$p$ factors
can be nonreduced, so degree alone does not count points.
Compare the [previous elliptic and toric degree argument](../degree_polynomial_tournament_f1_bridge_20261127/README.md).

Two exact consequences:

* At weight 2, the marked odd ring's count is $2^m-1$ for odd
  $m$. The lattice periodic equation $T_2^m-I$ has cyclic
  cokernel of order $2(2^m-1)$ for odd $m$ (the first
  Smith factor is 1). For even $m$ its cokernel is
  $\mathbb Z\times C_{(2^m-1)/3}$. The fixed $-1$ mode
  becomes free; the 3 is the index of the integral mode glue.
  Thus **period 3 gives marked count 7 and
  torsion order 14, whereas 6 steps give torsion order
  $21=63/3$ and one free direction**. The even ring's
  marked count itself is 65, not 63 or 21.
* At weight 56, $T_{56}^2-I=T_{56}+55I$, so its cokernel is
  **cyclic of order $63\cdot48=3024$**. The two rational
  mode factors are $8^2-1=63$ and $7^2-1=48$; they are
  not separate cyclic factors over the integers because their
  shared prime 3 glues them. A diagonal matrix of the same
  rational eigenvalues would instead give $C_{63}\times C_{48}$.
  The shifts $T_{56}^2-3I,T_{56}^2-7I$ similarly give cyclic
  orders $61\cdot46$ and $57\cdot42$. The $63,61,57$
  factors are exact spectral shifts by $1,3,7$ of the
  expanding square $8^2$; only shift 1 is a periodic-point
  condition. These are transfer torsions, not Smith forms of
  a missing graph or values of its Hamilton readout.

For the odd-weight-2 claim, $u=(2^m+1)/3$ is odd and $f(b)=-2$,
so the gcd is one. For even $m$, $f(b)=0$ and $u=(2^m-1)/3$.
This is a genuine reason that an exact eigenvalue product
can still underdetermine the group's shape.

## 4. A local normal form for any two-root lattice, including Moore

Let a free $\mathbb Z_p$-lattice $L$ carry $A$ with polynomial
$(X-r)(X-s)$, distinct integral roots, and $v_p(r-s)=1$.
Let $L_r,L_s$ be the integral eigenlattices of rational ranks
$a,b$. Then $A$ is a direct sum over $\mathbb Z_p$ of pure
one-mode blocks and $g$ glued two-mode blocks
$$
\begin{pmatrix}r&1\\0&s\end{pmatrix},
\qquad 0\le g\le\min(a,b).
$$
Here $g$ is exactly the rank of $A-rI$ after reduction mod $p$,
or the dimension of $L/(L_r+L_s)$ over $\mathbb F_p$.
If the gap is a unit the lattice instead splits completely.

**Proof.** The rational projectors imply
$pL\subset L_r\oplus L_s$. Under multiplication by $p$ the
quotient maps into $(L_r/pL_r)\oplus(L_s/pL_s)$ with each
coordinate projection injective: if one component of $px$
is divisible by $p$ in its eigenlattice, subtract the
corresponding integral vector from $x$; what remains is in
the other eigenlattice. Thus the image is the graph of
an isomorphism between two $g$-spaces. Choose bases so it
is spanned by the equal coordinate pairs. On a paired
summand a basis is $e,(e+f)/p$, with $e,f$ the corresponding
eigenvectors. The off-diagonal entry is $(r-s)/p$, a unit,
and can be rescaled to one. Unpaired spaces give the pure
blocks. Reduction proves the rank assertion.

Consequently the Smith factors of **every** polynomial in
$A$ are obtained from the pure eigenvalues and these little
transfer blocks. On a collided prime a glued block reads
$f(r)I+f'(r)N$ mod $p$, where $N^2=0$ has rank one.
The value alone misses the derivative. For the degree-57
modes the glued block modulo 3 has multiplicative period 3,
versus 1 after splitting; modulo 5 it has period 20,
versus 4 after splitting. In either case the repeated root
has scalar order prime to $p$; $(I+N)^m=I+mN$ supplies
the extra factor of $p$. This is the two-state counterpart
of a residue lift where the first derivative must survive.

For a hypothetical degree-57 adjacency, apply this first
to the sum-zero lattice. Its eigenspace dimensions are
1729 and 1520 by trace zero. At 3, if $g_3$ is the glue rank,
the 3-primary cokernel of $A-I$ on that lattice has shape
$$
(C_3)^{1729-g_3}\times(C_9)^{1520-g_3}\times(C_{27})^{g_3}.
$$
The pure factors use $7-1=6$ and $-8-1=-9$; the glued
block joins their valuations 1 and 2. At 5 the corresponding
shift $A-2I$ gives $(C_5)^{3249-2g_5}\times(C_{25})^{g_5}$.
These formulas do not evaluate the unknown glue ranks.

On the **full** binary vertex lattice there is also a
different collision with the constant mode. Modulo 2 or 13,
the two nonprincipal modes do not collide with each other,
but one coincides with degree 57. The identity
$(A-7I)(A+8I)=J$, with $(A-57I)J=0$, forces a
unique size-two Jordan block at that colliding eigenvalue:
$J$ has rank one and no larger block is possible.
At 5 all three eigenvalues coalesce at 2 and
$(A-2I)^2=J$, $(A-2I)^3=0$, giving exactly one size-three
block. If $e_0$ is the mod-5 Laplacian rank, the remaining
number of size-two blocks is $e_0-2$, and the centered
glue rank is $g_5=e_0-1$. Indeed the sum-zero subspace is
$\ker J=\ker (A-2I)^2$ in the reduction; restriction truncates
the single size-three block by one. This is consistent
with the [5-primary critical group calculation](../moore57_switching_flags_20261124/LOCAL-SMITH.md)
but computes a different centered shift. The ordinary
tournament path count still sees the marked coordinate
axes, not just these modules.

Run python3 replay.py for the binary lift, the Smith
readouts, the mixed line-digraph equation and the
modular periods.
