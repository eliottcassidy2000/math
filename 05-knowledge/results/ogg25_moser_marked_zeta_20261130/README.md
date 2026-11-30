# Six contacts are not the same invariant: Ogg primes, Moser grids, and marked zeta

The common question is which **incidence** survives an aggregate reading.
This note extends the prior [Ogg prime-support audit](../session32_square_monster_20261023/graph-audit/PRIME_SUPPORT_ADDENDUM.md),
[two-grid Moser theorem](../e6_e7_hadwiger_moser_sheets_20261130/),
and [six-vertex zeta pair](../six_site_zeta_farey_joint_marks_20261130/).
None of these equalities of small counts identifies their mechanisms.

## 1. The three prime blocks have meanings before they have sizes

The fifteen [Ogg primes](https://celebratio.org/Ogg_AP/article/1157/) split as
~~~
A (6) = {2,3,5,7,11,13},
B (5) = {17,19,23,31,47},
C (4) = {29,41,59,71}.
~~~
These are the successive prime-support differences for Fi22, the Baby
Monster, and the Monster, as recorded with ATLAS sources in the
[earlier order audit](../session32_square_monster_20261023/FISCHER_SUPPORT_SHELLS.md).
The ordered support filtration is a different label assignment from
the [E7/Mazur 5+6+4](../mazur_two_sectors_e7_genus2_20261130/) geometry.
There is no canonical bijection of primes with torsion groups in this
argument.

In the actual square-sum graph on the Ogg primes, the old edge audit
gives a tree. **Exactly six edges leave the first six primes**: four
to B and two to C. There is one B–C edge. Thus the 6+5+4 labels carry
a concrete cut, but its six edges are six tree edges, not six unit
color conflicts. Removing these six leaves seven components.

Grow from those fifteen to the first twenty-five prime **values**.
This is not the earlier [square-sum rail on prime ranks](../first25_spread_target_returns_20261116/QUINTILES.md).
There are three new isolated primes 37,43,67. Four other new leaves
or branches are not needed to see the cycle structure. After peeling
all degree-zero or degree-one vertices, only three vertices have
degree above two: 3,23,47. The paths between them in the 2-core are
~~~
3–23:  3,13,23
3–47:  3,97,47   and   3,61,83,17,47
23–47: 23,2,47   and   23,41,59,5,11,53,47.
~~~
Thus suppressing degree-two vertices produces a triangle with two
doubled sides. Its simple cycles are the two parallel-path pairs
and four ways around the triangle. Their lengths upstairs are
**6,6,8,8,10,12**. The cycle-space dimension is three, not six.
The numbers follow exactly from the five retained routes and their
lengths; no guess about a cycle spectrum from prime cardinalities
is required.

In fact every square-sum graph on prime values is bipartite:
two odd primes summing to a square must be opposite modulo four,
since an even square is zero mod four. If a prime is adjacent
to 2, it must be 7 mod 8, since an odd square is 1 mod 8.
Thus 2 can be placed on the 1-mod-4 side. In particular the
extension to 25 cannot be a higher-color planar witness merely
by increasing its number of cycles.

## 2. The six actual Moser bridges give a different 25-point object

In the [two-grid theorem](../e6_e7_hadwiger_moser_sheets_20261130/)
the two triangular lattices sharing zero at angle cos θ=5/6 have
exactly the six bridges x—ρx for |x|²=3, between nonzero points.
Keep in each grid the origin, the six unit neighbors, and the six
norm-three points. This is **1+2(6+6)=25 distinct points**, with
24 internal edges per grid and 6 interface edges, hence 54 edges.
Each grid patch has the center spokes, a unit hexagon, and two
unit edges from each outer tip to the adjacent inner neighbors.
It has no further unit edge. The cross-edge theorem rules out
any further cross edge.

Each outer tip makes a diamond K4 minus an edge with the origin
and the two common inner neighbors. Those neighbors are the
only unit intermediates shared by origin and tip in the plane
(the two circle intersections). Thus all 25 points are forced
if one wants to retain *all six* spindle certificates at once
in this chosen common-origin layout. Any one interface edge
already makes 3-coloring impossible: the two diamonds force
its ends to have the color of the origin. With no interface
edges the same patches are 3-colorable. This explains why
the cut on the Ogg tree and the bridges on the Moser layout
both count six but have radically different effects:
the latter connect terminals that are already constrained
by their own parts. There is no claim the Ogg cut is
geometrically realized by the Moser layout.

## 3. Strong tournament gluing preserves a hidden two-port difference

The two six-vertex masks 73 and 8233 have the same
[Mizuno–Sato zeta](https://doi.org/10.1016/S0024-3795(01)00318-4),
so the same primitive directed closed-walk counts at every length.
This is not equality of simple-cycle or cycle-pack statistics.
The unsigned packing changes by one pair of disjoint triangles,
and the signed determinant cancels it against one six-cycle.
Their Hamilton path counts are 13 and 17. Marking ports 0 and 2
by y,z and assigning u to other vertices gives the earlier
marked difference
~~~
                      Δ=-u(y−u)(z−u).
~~~
Neither variable alone sees the chosen difference.

Here is an exact extension to **every order ≥8**, with strong
hosts and the same two hidden ports. For an adjacency matrix A and
diagonal weights X=diag(x_i), let D_A(x)=det(I−XA). Write
φ(t)=−t/(1+t). From Aᵀ=J−I−A, transposition and the determinant
lemma give
~~~
D_A(x)(1+W_A(x)) = ∏_i(1+x_i) D_A(φ(x)),
W_A(x)=1ᵀ(I−XA)^−1X1.
~~~
This is a rational-function identity, or a formal identity
near zero. Add two outer sites a,b with a→b→T→a and
weights g,h, respectively. Schur complementation gives
~~~
D_gate = (1+gh)D_A(x) − gh ∏_i(1+x_i)D_A(φ(x)).
~~~
Appending r ordinal singletons before this gate leaves the old
D_A unchanged and adds (1+u)^r in the product. Substituting
the displayed six-site difference now yields the exact new
two-port signal
~~~
           −u(y−u)(z−u) [1+gh+gh(1+u)^(r+1)].
~~~
Thus the pair remains univariate-zeta equivalent for all r
and agrees on either tied-marker face y=u or z=u even if
the two outer sites have their own independent variables.
It does not say the full single-deletion deck is equal.

For ordinary Hamilton counts, the gate takes H(T)+F₂(T),
where F₂ counts ordered complementary pairs of paths, allowing
an empty path. A Hamilton path through the gate either keeps a,b
consecutive, splitting the core into the two paths, or puts b
first and a last, with a single core path between them. Ordered
joins multiply H and F₂; a singleton contributes 1 and 2
respectively. The six-site F₂ values are 208 and 224, verified
by exact subset enumeration. Therefore at order r+8 the
strong gated pair differs by **4+16·2^r** Hamilton paths, with
the same primitive-cycle zeta and the same two single-marker
faces. This is a local-to-global extension of the specific 13/17
example, not the separate unmarked one-arc cospectral construction.

The three examples put different content into the word
“contact”: the Ogg cut counts edges, the Moser bridge carries
a forced-color equation, and the tournament's two-port term
carries a joint incidence that disappears under either scalar
forgetting. Their overlaps, signs, and constraints must be kept
separate before any transfer theorem can apply.

Replay: [check.py](check.py), [receipt](receipt.txt).
