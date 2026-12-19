# The two-mark determinant obstruction for regular tournament clocks

The [single-mark theorem](https://github.com/eliottcassidy2000/math/blob/8b5be86e998def43ac05f564dfc962158253f39b/research/erdos-regular-tournament-corner-clocks-rank-one-smith-gap.md) gives equal absolute determinants for the forward Gram and directed-return clocks. With two marks the rank-one local interlacing survives, but equal determinant does not. The smallest regular tournament where determinant equality can fail for two distinct marks has seven vertices.

## General lattice formula

Let A be the adjacency matrix of a regular tournament on n=2k+1
vertices. Let B have columns A^i e_v for every marked v and
0≤i<n, and C have columns (A^T)^i e_v in the same indexing.
These columns generate the full forward and backward integral
modules by Cayley–Hamilton. Call those lattices L and L'.
Let W be the common rational span, let 1 be the all-ones vector,
and write
```
D=L+Z1=L'+Z1,   L∩Q1 = d Z1,   L'∩Q1 = d' Z1.
```
All three claims of existence and equality follow directly.
The rational span contains 1 by applying the projector onto
the k-eigenspace to any named vector, since A+A^T=J−I makes
every orthogonal eigenvalue have real part −1/2. For a marked v,
```
(A^T)^i e_v=(-I−A)^i e_v+[k^i−(-k−1)^i]/n ·1 .
```
The coefficients of the constant correction are integral, and
reversing the argument works in both directions.

Choose integral bases B_0,C_0 of L,L'. The corresponding
nondegenerate clocks G_0=B_0^T B_0 and H_0=C_0^T B_0 satisfy
```
|det H_0|/det G_0 = covol(L')/covol(L) = d'/d.
```
The first equality is the product formula for the determinant
of the pairing on W, and [D:L]=d, [D:L']=d' give the second.
The clocks on the original redundant generating lists have
these same nonzero Smith factors: the surjection from the
generator module onto each free lattice splits over Z, giving
bases followed by zero columns. This avoids choosing a
nonprimitive subset of powers as a lattice basis.

Also H=C^TB differs from U^T G by one rank-one matrix, with
G=B^TB and U the unimodular binomial base change acting on the
powers at each marked vertex. The same all-ones column serves
every mark, so the valuation-count interlacing remains true
with no factor for the number of marks
([rank-one argument](https://github.com/eliottcassidy2000/math/blob/8b5be86e998def43ac05f564dfc962158253f39b/research/erdos-regular-tournament-corner-clocks-rank-one-smith-gap.md)).
All primes where differences are possible divide gcd(d,d') or
at least one of d,d'; more simply they divide d d', because the
local lattices coincide whenever both equal D locally. In
particular candidate primes are confined to the gcd of the
single-mark constants m_v from the one-mark theorem, since
both d and d' divide each m_v.

## A seven-vertex witness with two marked vertices

Use vertices 0,…,6 and order the out-neighbors as follows:
```
0: 1,2,3
1: 2,3,4
2: 3,5,6
3: 4,5,6
4: 0,2,5
5: 0,1,6
6: 0,1,4
```
Mark vertices 0 and 4. Order the generators first by mark,
then by exponent 0,…,6, and index them from zero.
Forward seven-column minors on generator indices
(0,1,2,3,7,8,9) and (1,2,3,5,6,7,13) have absolute
determinants 2 and 9. Hence L=Z^7. For the backward module,
the first of these two index sets gives a minor of determinant
2 in absolute value, and every generator is orthogonal mod 2
to the indicator of {1,3,6}. Thus L' is exactly that
index-two parity sublattice. Its all-ones multiple must be
even, so d=1 and d'=2. The forward Smith list is seven ones;
the backward/forward pairing has six ones and one factor 2.
In particular even the determinant already separates them.

This is minimal for two marks. Orders 3 and 5 have a unique
regular tournament up to isomorphism, the cyclic orientation
(the five-vertex case is forced after naming the two
out-neighbors and the two in-neighbors of one vertex). In a
cyclic orientation v→v+{1,…,(n−1)/2}, the reversal
v↦a+b−v exchanges the marked pair {a,b}. This is an integral
isometry carrying L to L', so their covolumes agree.
Order 1 has no two distinct marks.

The obstruction is a change of the *constant intersection
step*, not a failure of the one-dimensional interlacing law.
It applies to corner-walk reads, not to graph distances or
unrestricted Hamilton path counts.
