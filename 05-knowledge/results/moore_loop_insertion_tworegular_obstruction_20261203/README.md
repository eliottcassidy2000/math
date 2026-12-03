# Loop insertion and what a two-regular Moore decomposition forces

This builds on [the squarefree path-kernel insertion](../isp_open_path_kernel_wilson_growth_20261203/README.md)
and [the earlier equitable pentagon and affine-link grammar](../moore_recursive_tournament_encodings_20261130/README.md).
The Moore parameters are from
[Hoffman–Singleton](https://doi.org/10.1147/RD.45.0497).
All degree-57 graph constraints below are conditional.

## 1. Two coefficient systems for the insertion

For a directed path on n vertices, its forward adjacency is
one cyclic nilpotent chain: a Jordan shift. Put back just the
arc from last to first and one gets a directed n-cycle, with
A^n=I instead of A^n=0 and det(I-zA)=1-z^n. In squarefree
vertex variables the closure monomial is x_1 ... x_n. Hence
a single boundary return distinguishes nilpotency from a
cycle; odd lengths have no special nilpotent exception.
An undirected odd cycle is different: its degree is two and
diameter (n-1)/2; the Moore diameter-two member is C5.

For an undirected Moore graph with adjacency A, delete
vertex v; write B for the remaining matrix and b for v's
neighbor indicator. Now set all variables equal to an
ordinary variable z, not squarefree. The determinant ratio
is 1-z^2 b^T(I-zB)^(-1)b. It counts walks, and thus is
not a literal replacement for squarefree path enumeration.

Put D=1+z-(d-1)z^2. Since A^2+A=(d-1)I+J and AJ=dJ,
multiplication by I-zA gives the explicit resolvent

    (I-zA)^(-1) = ((1+z)I+zA)/D + z^2 J/((1-dz)D).

Its v diagonal is the reciprocal of the insertion ratio.
Solving gives the same scalar at every root:

    b^T(I-zB)^(-1)b = d(1-(d-1)z)/(1-(d-1)z-(d-1)z^2).

The z^0,z^1,z^2,z^3 coefficients are
d,0,d(d-1),d(d-1)^2. The z^3 coefficient is the rooted
length-five term after restoring the two boundary edges.
A closed length-five walk in this loopless triangle-free
graph cannot repeat a vertex (a split walk would require
a shorter odd cycle). Thus every vertex is in exactly
d(d-1)^2/2 pentagons. For longer lengths the walk and simple
cycle counts must not be conflated.

## 2. A no-go for the two-sided cycle recipe (no equitability needed)

Assume d>=3 and divide the Moore vertices into two parts,
each inducing a 2-regular graph (allow arbitrary cycle
lengths and arbitrary uneven placement of cross contacts).
Every vertex has d-2 cross contacts, so the parts have
equal size n/2. A pair on opposite sides is joined by
one cross edge or by a unique two-step route with one
cross edge and one internal edge. Each cross edge accounts
for exactly five opposite-side pairs: itself, two by
prepending an internal edge at one endpoint, and two
by appending one at the other. All these pairs are distinct
globally by the Moore uniqueness rules. Therefore

    (n/2)^2 = 5(d-2)n/2, so d^2+1=10(d-2).

Its only roots are d=3,7. Petersen and Hoffman–Singleton
realize the recipe via two pentagons and two banks of five
pentagons, respectively. No degree-57 graph can have this
form even if cycles of other lengths are allowed.

**How far a bisection would have to depart.** In degree 57,
put x=+1,-1 on any equal bisection of the hypothetical
3250 vertices. On the zero-sum space A has eigenvalues
7,-8, so ||(A+8I)x||²=15<x,(A+8I)x>. The vector on
the left has odd integer entries, so its squared norm is
at least 3250. If e is the total number of edges internal
to the parts, x^T A x=4e-57*3250, hence
15(4e-49*3250)>=3250. The two sides have the same internal
edge count by regularity, so e is even; e>=39868. A
two-regular skeleton inside both sides contributes only
3250, leaving at least 36618 additional internal edges.
This bound does not require the cuts or their cycles
to be equitable.

## 3. A different composition: all-five blocks with nonbipartite quotient

The earlier affine criterion gives a feasible parameter
set (650,55,0,5) for an equitable pentagon partition,
with every linking map affine on Z/5 with slope +/-2,
interchanging edges and diagonals. Its existence is still
unknown. Here are further exact structural consequences.

Adjacent blocks induce a Petersen graph: they have the
two complementary pentagon charts and their perfect match.
This would identify 17875 induced Petersens indexed by
quotient edges, if such a packing exists. In a quotient
square the two intermediate paths have equal slopes and
different intercepts (otherwise they collide). The loop
holonomy is therefore a nonzero translation of Z/5.
Following the square five times yields one 20-cycle,
not a square. For an odd simple quotient cycle of length L,
the composite slope is +/-2; such an affine map has
one fixed slot and one four-cycle. The lift splits into
one L-cycle and one 4L-cycle. This uses actual matched
vertices; quotient cycle counts alone do not suffice.
In the Hoffman–Singleton quotient K_{5,5} all 100 quotient
squares carry nonzero translations, checked directly.

There is an exact matrix counterpart. Restrict to the
space of vectors summing to zero inside every pentagon.
Write A=D+M there with D the internal pentagon adjacency
and M all cross matchings. On that subspace D^2+D=I.
Each cross matching interchanges the pentagon edges with
diagonals, giving DM+MD=-M. The Moore identity now
reduces to M²=(d-2)I. In Fourier coordinates the two real
two-dimensional records for frequencies +/-1 and +/-2
are exchanged by every link. In the direct sum across
the cells the cross matrix therefore has an off-diagonal
block L with L L^T=(d-2)I. For 650 blocks this would be a
1300-by-1300 real block with L L^T=55I and with local
blocks restricted to rotations/reflections from the
five-symbol affine rule. This is a construction target and
a necessary condition under the packing hypothesis, not
a claim that a packing or any Moore graph of degree 57
exists.

Replay: node check.js verifies the Moore identities,
the vertex-deletion recurrence, child-link slopes and
the relevant quotient-square transports on C5, Petersen
and Hoffman–Singleton.
