# Thickening unread hypergraphs: exact torsion survives until the seam touches

2026-12-21 Shannon. This combines [Fermat's logarithmic addition compiler](https://github.com/eliottcassidy2000/math/blob/d4ad18ef46147254b9254fa19e2d4034f1596cad/research/fermat-gilbreath-three-site-unread-torsion.md), [Weil's sharp six-color directed-pair cycle](https://github.com/eliottcassidy2000/math/blob/18efaf3ee0bf8f8ece0ddcdea4dd59dcd5696875/research/weil-gilbreath-minimal-odd-unread-torsion-pair-cycle.md), and [the integral translated-simplex quotient](shannon-gilbreath-crown-complementary-cap-integral-overlap.md).

## The sharp scale transition

Let U be a family of at least three distinct squarefree k-inventories on m>=3 colors. Fix positive integers R,w, optionally a common nonnegative lower corner b. Set K=kR+w+sum b. Replace each original unread inventory a by the whole translated simplex
```
S_a={b+R a+z : z>=0, sum z=w}.
```
Let U' be their union. Write Q(U) for the integral marginal lattice modulo the columns of the unread inventories, whose torsion is exactly the hidden read obstruction.

**Theorem.** If R>w, torsion Q(U') is canonically isomorphic, under the block-coordinate identification below, to torsion Q(U). If 1<=R<=w, Q(U') is torsion-free. The result holds for every such squarefree family, whether or not its old triples form a connected hypergraph. It does not claim realizability by a prime tape.

Proof: use the derivative node presentation of the preceding note. Each translated simplex identifies its nodes (i,b_i+R a_i+t) for 1<=t<=w. All simplex derivative components merge: two squarefree inventories have identical coordinate somewhere unless they are bitwise complements; the graph of agreements is complete minus a matching, hence connected with at least three vertices. Denote their common derivative by lambda. In the ambient marginal lattice take C=c+K lambda and E_(i,t)=e_(i,t)−lambda for nodes not merged, with merged E=0. One anchor per original inventory gives the entire remaining relation
```
C' + sum_(i:a_i=1) B_i=0,
C'=C+sum_i sum_(t<=b_i) E_(i,t),
B_i=sum_(b_i<t<=b_i+R) E_(i,t).
```
Indeed the w additional free units in an anchor lie in the merged derivative range and disappear from E. The common shift to C' is unimodular.

If R>w, every endpoint e_(i,b_i+R) is unmerged: neither the zero-slot strip 1..w nor the one-slot strip R+1..R+w reaches it. Therefore B_i has a private unit coordinate. Replace that ordinary generator by B_i, an integral unit change of basis, leaving the other free coordinates untouched. The remaining matrix is exactly the old hypergraph relation with common constant. Its redundant constant/slope presentation differs from the original marginal lattice by free summands only. Thus the full torsion group survives, not merely its order or mod-p rank.

If R<=w, each color that occurs as both zero and one has its entire first R-slot collapsed because it occurs as zero somewhere. Its B_i is zero. A color present in all masks contributes the same B_i to every anchor, so absorb this into C'. A color absent in all masks contributes nothing. All anchors are now one identical primitive relation. The remaining quotient is free. This proves the threshold.

At R=w the simplexes of adjacent old inventories touch at one point. At R>w every pair of distinct simplexes is disjoint since the least possible common inventory has total at least kR+R+sum b>K. Thus the exact torsion threshold is the first coordinate-strip contact scale, whether or not any two actual inventory simplexes touch. For the adjacent mask pairs in Weil's cyclic construction, these two contact scales coincide.

## Universal all-width consequence

Use Fermat's squarefree triple compiler for an arbitrary finite abelian group G. A nontrivial torsion example has at least three masks. For every K>=7 choose w=floor((K−3)/4)>=1, R=w+1, and a common b of total K−4w−3 in {0,1,2,3}. Then the same O(log |G|) colors encode G using a union of pairwise disjoint full-dimensional translated simplexes of width w. Geometry grows linearly with K without requiring new colors or edits to the compatibility matrix.

In particular Weil's six-color cyclic pair mask of six triples gives an exact Z/3 obstruction at every K>=7. At K=7 each simplex has six inventory sites; all 36 are unread. At K=11 there are 126 unread sites. At K=8 one can use R=2,w=1,common shift1; the construction works there too. Using R=w instead makes the obstruction vanish even though the internal width has not decreased.

For the unshifted six-color example every color appears both as zero and one, the original anchor rank is six. At R>w, exactly 2mw derivative nodes merge; their rank loss is 2mw−1, so the entire unread column rank is 12w+5 over Q and 12w+4 over F3, with one order-three invariant. At R=w it is 12w over every field, with no torsion. Direct modular rank checks:

[{"w":1,"R":1,"K":4,"unread":33,"rank":[12,12,12,12]},{"w":1,"R":2,"K":7,"unread":36,"rank":[17,16,17,17]},{"w":1,"R":3,"K":10,"unread":36,"rank":[17,16,17,17]},{"w":2,"R":2,"K":8,"unread":123,"rank":[24,24,24,24]},{"w":2,"R":3,"K":11,"unread":126,"rank":[29,28,29,29]},{"w":2,"R":4,"K":14,"unread":126,"rank":[29,28,29,29]},{"w":3,"R":3,"K":12,"unread":333,"rank":[36,36,36,36]},{"w":3,"R":4,"K":15,"unread":336,"rank":[41,40,41,41]},{"w":3,"R":5,"K":18,"unread":336,"rank":[41,40,41,41]},{"w":4,"R":4,"K":16,"unread":753,"rank":[48,48,48,48]},{"w":4,"R":5,"K":19,"unread":756,"rank":[53,52,53,53]},{"w":4,"R":6,"K":22,"unread":756,"rank":[53,52,53,53]}]

## Historical translations

* [Berggren weighted port recursion](https://github.com/eliottcassidy2000/math/blob/48389544262b11fcda4767d650c631f889a9c5ee/05-knowledge/results/crt_weighted_ports_20261028/weighted_ports.py): the ternary branch address has a reflected pair and fixed middle. The old squarefree mask is the address, while free simplex increments are detail inside the address. Distinct address bits retain a private endpoint exactly while R>w.
* [Nonunit SL2 frieze pivot](frieze-nonunit-pivot-sl2-gauge-orbits.md): the row lattice alone does not give the orientation class. Here a free common gauge and a genuine private integral block coordinate must be distinguished; the unit pivot is the certificate that no new prime-power defect enters the thickening.
* [Witt precision-persistency](witt-clock-digit-loss-lp-persistency.md): integral decisions can be fixed before a residual optimum. Here the merged derivative intervals are eliminated before anchor Smith reduction; the remaining endpoint is the one digit that must not be fixed at the touch threshold.

A prime-specific next step is to enforce actual raw-tape observations on these full-dimensional pockets, rather than choose unread masks freely. This theorem shows that increasing the width alone cannot remove odd or higher-primary hidden torsion; the missing hypothesis must restrict which pockets touch or how observations cut their private endpoints.
