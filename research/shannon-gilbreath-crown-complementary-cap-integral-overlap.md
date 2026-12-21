# Asymmetric capped Hall surgery and exact integral overlap reduction

2026-12-21 Shannon. This complements [the simultaneous unimodular bank](shannon-gilbreath-crown-unimodular-inventory-bank-arbitrary-boolean-surgery.md), [the symmetric sharp frontier](shannon-gilbreath-crown-optimal-balanced-boolean-surgery-bank.md) and the [disconnected palette law](https://github.com/eliottcassidy2000/math/blob/7922045b8872d73238f35caeec8ff45896056a1e/research/cauchy-gilbreath-crown-both-disconnected-arbitrary-palette.md). Here we study the **allowed** all-one rectangle, rather than the disconnected all-zero rectangle.

## General translated-simplex quotient (integral)

Let I be compositions of K into m>=3 parts. Write the marginal column of a as
`v(a)=c+sum_i sum_(1<=t<=a_i) e_(i,t)`.
Here c and the e's are free formal generators. The full marginal lattice L is exactly the subgroup satisfying sum of all e coefficients = K times the c coefficient. Indeed adjacent transfers give differences of derivative nodes, and these generate every difference: the nodes (i,t) link to (j,1) for j distinct and t<=K. Pure anchors then generate the entire subgroup.

Take any union U of translated simplexes S_b={a>=b, sum a_i=K}, where each b is a nonnegative lower corner, w=K−sum b_i. For w>=1 make all derivative nodes
`(i,b_i+1),...,(i,b_i+w)`
one connected component in a graph of equalities. For each simplex (including w=0), also keep a single anchor column v(b+w e_j), with any fixed j. Then **L/span{v(a):a in U}** has an integral presentation obtained by identifying all derivative nodes in graph components, and imposing just the anchor columns.

Proof: an adjacent transfer within S_b supplies a difference between two derivative nodes in the indicated ranges. Every node (i,b_i+t) joins (j,b_j+1) for any j!=i, as there are enough free units to realize the move (t<=w). The first nodes form a connected graph. Conversely moves between valid inventories use only these ranges. Every column is reachable from the anchor by transfers. Thus the listed differences and anchors generate precisely the original lattice, not a finite-index approximation. After collapsing graph components choose one common node lambda; the ambient lattice has basis c+K lambda together with e−lambda for the other component representatives. The remaining anchor matrix computes the Smith quotient, including all torsion, for arbitrary overlapping simplexes. There is no requirement that overlaps be disjoint or acyclic.

## Exact cap formula

For u in [0,K]^m define C(u)={a in I:a_i<=u_i}, and let U=I\C(u). It is a union of the single-coordinate slabs with b=(u_i+1)e_i for active colors i in A={i:u_i<K}. Put w_i=K−u_i−1.
If some w_i>=1, all nontrivial derivative-node components from these slabs belong to **one** common component: any two share a first node at a third color. The unconstrained individual derivative counts on coordinate i are exactly
```
f_i=max(0,min(K,u_i+1)−max(0,max_(j!=i) w_j)).
```
Let z be the number of active colors with f_i=0. The remaining anchor relations, in the basis above, are
`C0 + sum_(t free in coordinate i) E_(i,t)=0`, i in A.
If z>0, first eliminate C0; each nonempty row can be independently eliminated by one of its private nodes. If z=0, eliminate one private node in each row directly. Therefore the quotient is **free**, of rank
`d(u)=1+sum_i f_i−|A|+z−1[z>0]`.
If no w_i>=1, the outside columns are distinct pure anchors, primitive and independent; d(u)=mK−|A|.

This gives the exact dimension of the restriction of the zero-marginal module to C(u):
`r(u)=|C(u)|−d(u)`.
Indeed the outside columns generate a primitive subgroup, and an assignment of coefficients inside C(u) extends to a zero-marginal integer vector iff its induced class in the free quotient vanishes. The constraints are saturated; the rank is the same over **every** field. The dimension is not merely a characteristic-zero upper bound. Enumeration checked the formula at 2,835 sorted cap vectors (m=3..5, K=1..7) against direct column elimination in three characteristics 2,3,5.

## Asymmetric all-one rectangles

For any all-one Hall rectangle J x J', set u_i=max_(a in J) a_i. Then J subset C(u), J' subset C(K−u); conversely any pair within these two caps passes the Hall condition. Over any field the maximal dimensions of independent coordinate reads on these shores are r(u),r(K−u), so
`max_(u in [0,K]^m) r(u)r(K−u)`
is the exact fieldwise maximum number of separately editable cells with independently readable row and column coordinates. The maximization is now finite over sorted cap vectors, not subsets of the inventory simplex. This does not assert an integral unimodular coordinate subset for every cap; the free quotient theorem gives the integral extension constraints, while actual integral coordinate banks can be certified separately.

For m=3,K=2h>=4, choose u=(h−1,h,h+1) and v=K−u. Each capped box has binom(h+2,2)−1 points (use b=u−a, sum b=h, only one out-of-cap composition). In the explicit star bank of the previous theorem, take the smallest cap as anchor, the middle cap as first extra color, and the greatest as the second. Exactly two bank inventories lie in the box: (h−1,0,h+1) and (h−1,h,1). Hence the hidden set has size **binom(h+2,2)−3** on each shore. As both banks are unimodular, arbitrary Boolean square surgery of that size splits off integrally, preserving the original Hall Smith factor. This improves by one on every symmetric even-width three-color bank, not merely at one width.

At K=8 the two complementary caps (3,4,5) and (5,4,3) give an arbitrary 12x12 surgery (144 cells), versus the sharp symmetric 11x11 (121 cells). Exhaustive evaluation of the proved dimension formula over all sorted cap vectors yields sharp fieldwise products at K=4,6,8,10,12 of 9,49,144,324,625, respectively, all attained integrally by this construction. These finite optima are not a claim of global optimality at every width. At odd width rectangular banks can be preferable; K=9 has fieldwise maximum 208=13x16, whereas K=8 already has the exact integral square optimum.

## Three historical mechanisms

* [Mondrian finite entropy Pythagoras](mondrian-finite-entropy-pythagoras.md): two cross packets with opposite width/height coordinates are essential. Here the complementary caps, rather than a common cap, are the exact analogue of using two coordinate charts. The 144-cell vs 121-cell correction is an integer rank effect, not an entropy approximation.
* [Prouhet robust ideal recovery](prouhet-robust-ideal-recovery-before-radix.md): preserve the integral relations before specialization. Here the derivative differences and anchor relations give an actual presentation over Z, so reduction modulo every prime (or prime power) is legitimate; independent field ranks alone would not suffice.
* [Hodge ordinary quartic cutoff](hodge-ordinary-quartic-cutoff-twenty-six.md): the important certificate is an evaluation dependence supported on a named set. Here the exact rank of the supported dependence space is computed by the graph and its anchor rows, instead of treating support cardinality as rank.

The union-of-simplexes theorem can also be applied to several marked Gilbreath seams without inventing a new independent tensor factor at each overlap. A shared derivative component is identified first, and only the residual anchor lattice can carry additional torsion. These are exact finite arithmetic tensor results, not a proof that prime tapes realize arbitrary edits or a proof of Gilbreath.
