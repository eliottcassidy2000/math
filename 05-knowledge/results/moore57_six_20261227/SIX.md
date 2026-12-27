# All six pair projections on one set of 2,968 rows

**PROVED by construction, with a FINITE-EXACT certificate.** There is a partial degree-57 Moore matching system containing all **218 matchings incident with four branches**. The six pair projections use the same exterior quadruples. All available direct and two-step routes are distinct. The six Latin boards can simultaneously have row group $A_{56}$, with exterior incidence rank 221 modulo 71, the maximum possible.

**REFUTED for this construction.** Those six alternating groups and the common rows do not suffice for a Moore completion. The [joint supply inequalities](SUPPLY.md) exclude the displayed construction and restrict the full family of switches on disjoint pairs of its original classes. Existence with other rows or other resolutions remains **OPEN**.

## One permutation checks all the projections

Use branches $0,1,2,3$ and 53 further branches. Their slot set $G=\mathrm{AGL}_1(\mathbb F_8)$ consists of the 56 maps $z\mapsto az+b$, $a\ne0$. Multiplication is composition $gh=g\circ h$. Encode field elements by binary coefficients in $1,w,w^2$ for $w^3=w+1$, and encode $(a,b)$ by $8a+b$ on these integer codes. Thus the identity is 8. Squaring the two coefficients gives a group automorphism $\phi$ of order three.

The three matchings from 0 to the other selected branches are identities. The remaining three, on $12,23,31$, are right multiplications by translations with offsets $3,5,7$ respectively. These form a squaring orbit and a binary basis. Write $g_{ij}$ for the group element of a directed matching. Here $g_{ij}=g_{ji}$.

In the [four-vertex trijection](../trijection_four_nodes_three_edges_20261020.md), the edges omitted by a star form a triangle. Here the star fixes slot labels by transport and the complementary triangle retains the three independent permutations. A path also fixes labels, with a complementary path. A triangle and isolated vertex cannot fix labels on all branches. Thus the incidence split transfers, while the orientation count has no role. Squaring cycles both triples of edges at once.

For $i\to j$ the three internal routes use
$$
 g_{ij},\qquad g_{ik}g_{kj}\quad(k\in\{0,1,2,3\}\setminus\{i,j\}).
$$
On $01$ these are $8,11,15$, and on $12$ they are $11,8,10$. Put $X=G\setminus\{8,11,15\}$ and $Y=G\setminus\{8,11,10\}$. Choose a permutation $\pi$ of $X$ with $\pi^3=1$ such that
$$
                         x\longmapsto x^{-1}\phi(\pi x)
$$
maps $X$ bijectively to $Y$. The following cycle notation uses **zero-based indices into the sorted list** $X$.

```
(18 9 17)(6 8 19)(16 45 52)(1 23 31)(49 29 7)(20 35 33)
(22 43 48)(39 14 42)(40 37 15)(10 41 44)(21 3 27)(24 28 46)
(25 0 50)(11 32 2)(26 34 12)(30 4 47)(36 51 13)(38)(5)
```

This was found by swapping entries in cycles of this shape to reduce the number of missed targets in $Y$. Only the literal certificate enters the proof.

For the exterior class indexed by $x\in X$ put
$$
 z(x)=(1_G,x,\phi(\pi x),\phi^2(\pi^2x)).
$$
For every $h\in G$ use the **single row** $(h z_0,h z_1,h z_2,h z_3)$ as the four neighbors of exterior leaf $(x,h)$. Each coordinate is a bijection in $h$. From $i$ to $j$ via this class the route is right multiplication by $z_i^{-1}z_j$. The star differences run through $X,\phi X,\phi^2 X$, as required. The triangle differences run through $Y,\phi Y,\phi^2Y$ by the certificate and $\pi^3=1$. Reversal inverts the route.

A collision between any available short routes would be a triangle or quadrilateral in the specified graph. Every such cycle on leaves would have at least two selected vertices on distinct branches, since exterior leaves have no assigned edges between them and all assigned links between branches are matchings. Short routes between those selected vertices would repeat. The checker also tests all 1,596 branch pairs directly. Six have 56 routes and 1,590 have four. The latter still need 52 more routes apiece.

## Making all six boards nonlinear

Following the [three-star trades](../moore57_quadratic_tensors_20261125/THREE-STARS.md), keep every quadruple fixed. For two classes $z,z'$ interchange the two quadruples at every $h$ in a subset $L$ of slots. This preserves all four bijections exactly when
$$
 L z_i = L z'_i\quad(0\le i<4).
$$
Equivalently $L$ is a union of left cosets of $K=\langle z_i(z'_i)^{-1}:0\le i<4\rangle$. Among the 1,378 class pairs there are 12 with $|K|=7$, three with $|K|=8$ and 1,363 with $K=G$.

For each of the following nine disjoint pairs take $L=K$ of order seven, using the same indices as before.

```
(1 19) (2 9) (4 11) (6 23) (7 40) (8 31) (15 29) (18 32) (37 49)
```

This changes 126 quadruple locations. Each board retains 38 distinct right multiplications, more than half of $G$, hence they generate the entire regular group. Nonidentity elements have orders 2 or 7, giving either 28 transpositions or eight seven-cycles. Thus all the original routes are even. In each changed class precisely seven inputs on a given board change. On those inputs the route switches to a different right multiplication. Comparing with the original gives a single seven-cycle, since a nonidentity right multiplication preserving seven points as a set has order seven.

Here is why adjoining such a cycle produces the entire alternating group. Its support is a coset of an order-seven subgroup. Conjugating by the regular right actions supplies all right translates of that set. **These form a partition**, so a single altered class alone need not suffice. On board $ij$ the changed inputs have the form $K z_i$ for each switch, a right coset of $K$. The first two switches have distinct $K$ on every board. The order-seven subgroups are the stabilizers of the eight field points. Indeed a generator has a unique fixed point. Two distinct stabilizers intersect trivially and together generate $G$, since dilations of the same nontrivial ratio at different centers give a translation by composition with the inverse, and conjugation gives all translations.

Thus the two families of cosets together form a connected hypergraph, and intersecting supports from different families share exactly one letter. Two seven-cycles meeting at just one letter have commutator a three-cycle on the intersection and its two successors. Their powers allow either successor to be any other letter of the corresponding support. The resulting triples form a connected hypergraph, generating the alternating group by the connected triple argument in the three-star proof. All six boards contain the identity route, so normalizing by another base route leaves their group unchanged.

## Exact replay

Run `python3 -B check_six.py`. The [constructor](check_six.py) provides `chart()` and `chart(example())`, returning 436 directed permutations. The [recorded output](check_six.out) includes the route, trade and incidence checks. Elimination on the common rows modulo 71 reaches 221 pivots. Three independent branch constants of total zero give the matching upper bound. The kernel is unchanged by any regrouping of those quadruples. The 1,378 exterior-to-exterior matchings are still absent, and **the displayed grouping provably cannot acquire them**.
