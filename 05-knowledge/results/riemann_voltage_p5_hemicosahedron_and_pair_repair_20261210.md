# The p=5 voltage signs give the hemi-icosahedron

The odd-prime sign obstruction in two-direction voltage
planes has an exact geometric carrier at 5. Its six
projective directions are the vertices of the
hemi-icosahedron; its positive triple signs are exactly
the ten triangular faces. Mark one direction and its
link is the degree-two Moore pentagon. The dual surface
has the degree-three Moore Petersen graph as its
skeleton. On the same p=5 pair-sector trees, the exact
coefficientwise repair cost is **25/9** with arbitrary
line orientations, versus **3** if signs are constrained
to be constant over each direction. For the **full p=5
plane**, including the pencil sector, the sharp cost is
**14/5** instead.

## 1. Obtain the pair signs from whole affine lines

Let p≡1 mod 4 be prime. In each projective
direction u choose a nonzero generator. A line is
oriented by its increasing parameter modulo p; changing
its basepoint by a cyclic shift does not change its
orientation sign because p is odd. Its block in the
switch-tree determinant is the wedge of its p−1 edge
columns. This is even degree, so reordering line blocks
does not change the sign. As in the [ternary voltage
determinant and orientation setup](https://github.com/eliottcassidy2000/math/commit/cbfd67e528a0c0260473651eea1010450cfe865b),
we retain whole lines. References to signs below refer
to this signed minor, not signs of the Hamilton cycles
viewed without the voltage model.

For a fixed pair of distinct directions u,v, its
two-direction spanning trees consist of all p lines
in one class and one transversal in the other.
Indeed if both direction classes have an omitted line,
their intersection point is isolated in that sector.
There are 2p such trees. In the standard coordinate
directions each family has constant sign by translation,
and swapping the coordinates preserves that sign
because p≡1 mod 4. A linear map with columns u,v
sends the reference family to this pair. Its permutation
sign on p² points is `χ(det(u,v))`: elementary
shears permute via odd-order cycles, and scaling one
axis has the quadratic sign of its multiplier, repeated
over p fibers. Thus, after one global sign convention,
both families for (u,v) have coefficient
`S_uv=χ(det(u,v))`. Changing an individual generator
switches its row and column. The resulting bordered
matrix is the classical
[Paley conference matrix](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/28A22B5B4DBB2C7DA9DF99DD89013A7A/S0008414X00054997a.pdf/orthogonal-matrices-with-zero-diagonal.pdf#page=2).

## 2. Recover the geometric faces, and the three-to-five bridge

A sign-switch invariant on three directions is
`S_uv S_vw S_wu`. At p=5, take representatives
`∞=(0,1)` and `x=(1,x)` for `x∈F₅`.
All five signs incident to ∞ are positive; among the
finite points, positive means difference ±1, so the
positive link at infinity is a literal C5. Negative
signs are its ±2 pentagram on the same five labels.
In particular the earlier [marked Moore and Hodge
chart](riemann_three_to_five_moore_platonic_hodge_frames_20261210.md)
and this voltage sign chart use the same projective
carrier after choosing the marked point, not just the
same cardinality.

For a direct geometric proof, double each direction
to vertices `(u,ε)` for ε=±1, and join
`(u,ε)` to `(v,ε S_uv)`. Above ∞ there are
two caps, each joined to its ring of five vertices
of the same sign. Each ring uses steps ±1; between
rings there are the staggered steps ±2, connecting
each top vertex to two consecutive bottom vertices.
This is the ordinary two-ring icosahedron. Filling
its triangles gives an antipodal quotient with six
vertices and ten triangular faces. The triangles
downstairs are exactly those with positive triple
product, since only those close upstairs. Its dual
is the hemi-dodecahedron, and its graph is Petersen.
Thus the same data present the degree-two C5 link
and the degree-three dual Moore graph. The flat
triangle, square and hexagon flags are the
zero-angle-excess comparison; the spherical carrier
here is the positive-excess {3,5}, not another plane
tiling. This identifies the phase obstruction in
the geometry, not every arrow in the arithmetic
shtuka test.

There is no set of four directions on which all
these signs can be made coherent, even allowing a
common minus sign. Send one marked direction to
∞ by projectivity: this can only switch the signed
matrix and possibly multiply all signs by −1.
Coherence then asks that the other three directions
form a clique or an independent triple in C5; neither
exists. This is the exact 3-versus-4 threshold for
the five-field comparison. More generally, in the
same chart the maximum coherent set is one plus the
clique number of the Paley graph: normalize one point
to ∞, and use its nonsquare dilation to exchange
clique and independent-set conditions.

## 3. The pair-sector repair as a six-direction optimization

Fix arbitrary real signs ±1 on individual lines;
allow a finite real linear combination of the resulting
signed counts. Repair **coefficientwise on the union
of the two-direction sectors** means that the sum of
the signed coefficients, with these linear-combination
weights, is 1 on each of those trees.

For each direction u let P_u be the product and B_u
the sum of all p individual line signs. On the sector
of u,v the aggregate signed coefficient is
`S_uv(P_u B_v+P_v B_u)`, so on the whole union
it is `Pᵀ S B`. For each u the quantity
`Q_u=P_u B_u` lies between `−(p−2)` and p,
and both endpoints are attainable for either P_u.
Indeed use zero or one reversal, then optionally
reverse all p signs; the latter flips P_u but not Q_u.
For a fixed vector P, set `d_u=P_u(SP)_u`. Maximizing
the absolute aggregate over signs gives exactly
```
(p−1) Σ_u |d_u| + |Σ_u d_u|.
```
This yields, for every p≡1 mod 4, an exact finite
optimization of the pair-sector repair. If `M_p` is
the maximum above over P, the repair cost is
`2p·binom(p+1,2)/M_p`. The lower bound follows
by testing unit weights on that union. For attainment,
take a signing that maximizes the positive aggregate
(allow an overall minus sign), and average its
coefficient vector over affine maps of square determinant.
Those maps are transitive on the individual trees in
these sectors: they may send either ordered pair of
directions to any other, adjusting a generator scaling
to make the determinant a square, and translations
move the transversal. Changing orientations absorbs
the induced generator changes under each affine map.
The averaged coefficient is therefore `M_p` divided
by the sector cardinality, on **each** tree. Scale it
to one, proving sharpness, not just a bound for flat
weights.

At p=5 fix P_∞=1. Name the finite negative entries
as an unmarked subset of the pentagon. Rotation and
reflection reduce the cases to this table:
```
negative set type            Σ|d_u|     |Σ d_u|
empty or full                   10          10
one point or its complement     12           6
adjacent pair or complement     10          10
nonadjacent pair or complement  12           6
```
It follows that `M_5=max(4·10+10,4·12+6)=54`.
For instance P negative just at 0 gives
`d=(-1,-1,3,3,-1,3)` in order 0,1,2,3,4,∞;
take Q=5 on its positive entries and Q=−3 on the others.
There are 150 trees, hence the sharp cost 150/54=25/9.
If signs are constant within directions, Q_u=5 for
all u, so the aggregate maximum is 50 and the
cost instead is 150/50=3. These same exact costs
tensor over saturated affine-plane fibers with
quotient switches fixed, because the determinant
expands as an overall sign times the product of the
fiber coefficients. No full-plane unsigned Pfaffian
formula is asserted.

## 4. Exact full-plane cost: 14/5

The [concurrent general analysis](https://github.com/eliottcassidy2000/math/commit/f4d05a9be21338a5a236e906b28649faa9d8bfd4)
independently obtains the pair-coherence classification and
the Paley variational maximum 54 at p=5. The next facet
determines the full-plane cost at this prime, and not just
its parallel-sector lower bound.

The two allowed tree types exhaust the plane. If a tree
uses two parallel lines, two different transversals would
give two distinct incidence paths between those two line
vertices, a cycle. Therefore it must be the p parallel
lines and one transversal. With no parallel pair, any
three nonconcurrent lines form an incidence cycle, so the
p+1 lines must be a whole pencil. At p=5 there are
therefore 150 parallel-tree terms and 25 pencil terms.

Let T and Z be the signed sums on these two orbits for a
single signing. In the representatives of §2 every pencil
has positive base coefficient. Translation has even sign,
so it suffices to check the origin. With row index x+5y
for the finite points, omitting 0, the pencil columns
at 0 give the nonzero points in order t=0,…,4,
each with i=1,…,4, via (i,it); then add the four
points (0,i). The order has exactly 100 inversions,
so the pencil sign is +1. In particular the all-positive
line assignment has (T,Z)=(50,25).

The table in §3 implies that T is always 2 modulo 4:
each Q is 1 modulo 4 and `Σ d_u∈{−10,−6,6,10}`.
Thus either |T|≤50 or |T|=54. In the latter case,
to attain the maximum a signing must have three
directions constant and three with a single minority
line. In detail, at T=54 the d-vector consists of
three +3 and three −1 entries (up to relabeling);
its maximizing Q is 5 on the former and −3 on the
latter. For T=−54 reverse the aggregate signs and
make the analogous choices. The pencil coefficient is
therefore a constant sign times `(−1)^r`, where r
counts how many of the three minority lines pass
through the pencil point. The lines have distinct
directions, so inclusion–exclusion on the 25 points
gives sum
```
25 − 2·15 + 4·3 − 8·1_(concurrent) = 7 or −1.
```
Hence |Z|≤7 at |T|=54, and a signing attaining
(T,Z)=(54,7) is available: use the example P from §3,
with the three minority lines chosen nonconcurrent.
Its majority-sign product is +1, since three
directions have Q=−3 and the product of the P signs
is −1.

Now every signing obeys `|9T+2Z|≤500`.
For |T|≤50 use the trivial |Z|≤25, and for |T|=54
use |Z|≤7. The all-positive target has functional
value 1400. Thus every coefficientwise repair has
cost at least 1400/500=14/5. To achieve it, average
each of the two displayed extremal signings over the
square-determinant affine group as in §3, which is
transitive separately on the parallel trees and pencils.
Give the averaged (54,7) vector coefficient 5/2 and
the averaged (50,25) vector coefficient 3/10:
their totals are exactly (150,25), hence the coefficient
on every tree is one. The sum of the two positive
weights is 14/5. In independent saturated plane
fibers with fixed quotient switches, the same
functional and construction tensor to cost (14/5)^k.
