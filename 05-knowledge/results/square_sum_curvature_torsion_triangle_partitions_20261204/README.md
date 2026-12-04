# The 13–15 square-sum handoff and the first two-cycle tournament interaction

This extends the [square-sum packet note](../square_sum_cube_defect_packets_20261204/README.md) and the [6+5+4 torsion split](../central_polygonal_square_star_two_pell_clocks_20261204/README.md). The three comparisons below use different invariants: cycle rank, signature, and a partition count.

## 1. Exactly what vertices 13, 14, and 15 do

On [1,12] the square-sum graph has the three paths 2–7–9, 11–5–4–12, and 8–1–3–6–10. For every new label n≤12 there is at most one earlier positive label y with n+y square (check 4,9,16), and the next three labels each have two.

| inserted label | older contacts | result |
|---:|---|---|
| 13 | 3,12 | joins two components, leaves a forest with two components |
| 14 | 2,11 | joins the last pair of components, leaves a connected tree |
| 15 | 1,10 | connects within a component, closing the five-cycle 1–3–6–10–15–1 |

The first two degree-two insertions decrease the component count, the third increases the cycle rank. Euler characteristic decreases in every insertion, from 3 through 2,1,0. Connectivity and cycle rank tell those two kinds of Euler change apart.

At 14 the only leaves are 8,9,10, so there is no spanning path. At 15 only 8 and 9 are leaves. The two tails meet the five-cycle at 1 and 3. A spanning path must use both tails and remove one pentagon edge incident to both attachment sites, so it removes exactly 1–3. Thus the unique chain up to reversal is

    8,1,15,10,6,3,13,12,4,5,11,14,2,7,9.

This proves the first nontrivial case at 15 without enumeration (earlier orders 2..13 are disconnected). The occurrence is recorded in [A090461](https://oeis.org/A090461).

Following an edge of square sum s² is the reflection x→s²−x on the line. The product of the five reflections for 1–3–6–10–15–1 is x→2−x, since 16−25+16−9+4=2. The pentagon closes at its fixed point 1. A closed even cycle instead gives a translation with zero displacement. The five-cycle is not merely the next degree-two insertion: it is the first time an odd sequence of contacts has a closing center in this filtration.

## 2. Three actual curvature charts nested inside Q_13

Root at 3 and take two arms 3–1–8 and 3–6–10. Grow a third arm by using prefixes of 3–13–12–4. The three induced trees have arm lengths (2,2,1), (2,2,2), (2,2,3), measured in edges from the root. For B their adjacency let K=2I−B. On a path arm of length l the corresponding Cartan block is positive definite, and its inverse entry next to the root is l/(l+1), by the linear recurrence for the path determinants. The scalar Schur complement at the root is Σ 1/(l+1)−1. It is 1/6, 0, −1/12 respectively. Thus the actual subgraphs give a positive definite (spherical), positive semidefinite of corank one (Euclidean/affine), and Lorentzian (hyperbolic-signature) form, respectively. The first two diagrams are E6 and affine E6. This is a signature test, not an assertion that a square-sum graph itself comes with a metric of that curvature. The same sign is the angle excess of the model triangles (π/3,π/3,π/(l+1)).

Before 13 every component is a path, hence its Cartan form is positive definite. At 13 the full board is already indefinite by the nested Lorentzian chart, although the same board contains the affine chart too. At 15 the new pentagon itself is another affine chart (affine A4), since its Cartan matrix is its Laplacian. The full board retains the earlier indefinite subchart. Local flatness need not make the whole board flat.

## 3. A tournament contact window of sizes 4,5,6

Give a path window of h vertices the forward transitive directions except that the endpoint arc closes the path backwards. Every directed cycle uses that arc. A Hamiltonian path either never uses it (one path), or distributes the h−2 interior vertices in increasing order before or after that arc (2^(h−2) paths). The induced window has H=5,9,17 for h=4,5,6. At h=5 it models the Q_15 pentagon on the ordered run 1,15,10,6,3 with closing 3→1; the forward completion has nine paths, whereas the undirected square-sum board has just its one spanning chain up to reversal. This reflection-symmetric chord is a single-arc change, not the metagraph operation complementing every free chord.

A different, exact size-six threshold is disjoint odd cycles. On four and five vertices there cannot be two; on six vertices they are exactly partitions into two directed triangles. If O counts directed odd cycles and D counts these unordered partitions, the path count is H=1+2O+4D by the [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569). The D-term is a genuine joint correction absent below six.

## 4. A closure law at size six: nonzero D is 1,2,4, never 3

Fix one partition into directed triangles A=(a_0,a_1,a_2) and B=(b_0,b_1,b_2), both cyclically ordered. All other partitions are indexed by the singleton pair (a_i,b_j), with one triangle containing a_i and the other two B vertices. In the 3×3 cross matrix X_ij=[a_i→b_j], that alternative works iff, with cyclic indices,

    X_(i,j+1)=1, X_(i,j+2)=0, X_(i+1,j)=0, X_(i+2,j)=1.

Each row allows at most one such cell by its required 1-to-0 cyclic transition, and each column at most one by its 0-to-1 transition. If (0,0) is one valid cell, a second must be (1,1) or (2,2): (1,2) and (2,1) conflict with the four fixed entries. Either allowed choice forces the third diagonal cell. Rotating the indices first puts any given cell at (0,0). Thus there are zero, one, or three other partitions, proving the claimed alternative.

At D=4, rotate indices so the valid cells are the three diagonal ones. Now the groups {a_i,b_i} dominate {a_(i+1),b_(i+1)} cyclically, and the only unconstrained arcs are the internal directions inside each pair. This class is uniquely the cyclic triangle with each vertex replaced by a transitive pair. It has exactly 45 paths: any path uses 3,4,5 or 6 runs of the cyclic group labels. For a given start there are 1,2,4,8 choices, respectively, since every separated doubleton contributes two orders for its vertices, and consecutive doubletons have forced order. Total 3(1+2+4+8)=45. The partially split triangle with group sizes (2,1,1) has 5 paths; stepping to sizes (2,2,1) gives 11 by the same run count. This gives a second size-4/5/6 family, distinct from the single-return 5,9,17. Only the full split can have two disjoint directed cycles.

Exact labelled counts follow without enumeration. There are ten unordered bipartitions of six labels into two triples, with four choices of orientations for a given pair of cyclic triples. In the cross matrix for a fixed partition and orientations, each of nine cells is valid in 32 fillings. The three all-valid shifted diagonals account for 3·8=24 matrices with three valid cells. Hence 9·32−3·24=216 have one valid cell and 512−216−24=272 have none. Double-counting the chosen partition gives labelled counts 10880,4320,240 for D=1,2,4 respectively, and the complementary count 17328 for D=0.

## 5. The rational torsion partition is a fixed-set measurement

By [Mazur](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=2), the five odd cyclic, six even cyclic, and four noncyclic rational torsion groups are exactly the strata with 1,2,4 points fixed by inversion g→−g. The fixed set is G[2], an elementary abelian group of the corresponding order. The six-vertex tournament law lands on the same sizes for a different structural reason: a single valid cross entry, or two entries closing an aligned triple. On the nonempty set of partitions there is in each case a canonical regular elementary abelian action: trivial on one, exchange on two, and the double transpositions plus identity on four. This gives a precise comparison of small symmetry types, not a correspondence between individual tournaments and elliptic curves. The curvature charts, likewise, measure signature rather than the order of a fixed group.
