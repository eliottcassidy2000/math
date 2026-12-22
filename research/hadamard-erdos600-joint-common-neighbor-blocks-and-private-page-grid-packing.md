# Erdős #600: near-perfect joint-common-neighbor blocks and disjoint private-page grids

22 December 2026. [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean) asks for divergence of the adjacent-cap extremal edge-count gap. Extend [Heraclitus's near-perfect HIGH pair-codegree packing](https://github.com/eliottcassidy2000/math/commit/1215bda69960bd58fea56c87eb571ced96c165a8). The improvement is to full joint common neighborhoods, not just pairwise ones, plus the complete physical page register. This is a necessary structural sector, not the desired unrestricted gap theorem.

Let G have n vertices, minimum degree δ>0, every edge in 1..b triangles. For an extremizer at fixed b with bounded adjacent-cap gap, Heraclitus's private-page retirement gives δ≫_bΔ, and [the explicit near-quadratic progression graphs](https://github.com/eliottcassidy2000/math/commit/950d4805a2f710988492fc885eb9902655358016) give δ/n≥exp(−C_b sqrt(log n)) for all large n on that sequence.

## Exact joint block packing

For any subset Y of y vertices, let d_Y(v)=|N(v)∩Y|. For an integer s with y≥2sn/δ,
```
Σ_(A⊂Y, |A|=s) |∩_(a∈A) N(a)|
 = Σ_v binom(d_Y(v),s)
 ≥ n binom(floor(δ y/n),s).
```
The equality counts a common-neighbor incidence twice; the inequality is discrete convexity of binom(x,s), since the sum of d_Y(v) is at least δy. Dividing by binom(y,s) and bounding its product of falling-factorial ratios gives some physical s-set A with
```
|C(A)| = |∩N(a)| ≥ n(δ/(2n))^s.
```
Set T=ceil(n(δ/(2n))^s) and Y0=ceil(2sn/δ). Greedily remove each such A. This partitions all but <Y0 vertices into disjoint s-sets with a common neighbor set of cardinality ≥T. If s>b and T>b, both A and C(A) are independent in the original G: an edge on either shore would have at least the opposite shore size pages, violating the cap. Also the sets are disjoint since no self loops. This conclusion is about the whole marked intersection.

On a bounded-gap extremizer sequence:
* s=floor(c sqrt(log n)) gives T≥n^(1−C_b c−o(1)) and leftover exp(O_b(sqrt(log n))). For any ε>0 choose c sufficiently small to get T≥n^(1−ε), improving the Ramsey-packing leftover as well as upgrading pairwise intersections.
* s=floor((log n)^(1/4)) gives T=n^(1−o(1)) and the same subpolynomial leftover.

This argument makes no assumption about independence of the neighborhoods or constant codegree. It works verbatim to find a block in any sufficiently large unused vertex set while computing neighborhoods in the ambient graph.

## Literal page array and private-register capacity

For complete bipartite A×B with s,t>b, both sides independent, every edge has at least one page outside A∪B. If a page vertex z touches both shores, it has at most b neighbors in each: the edge from z to one left vertex has a triangle for every right neighbor, and conversely. Thus z covers at most b² cells. The total page bank P has
```
st/b² ≤ |P| ≤ b st.
```
Moreover the cells incident to a named page vertex are exactly a Cartesian rectangle, with each side at most b. So the full page collector is a rectangle incidence decomposition of the st grid with every cell covered between 1 and b times. It is not an arbitrary scalar page count.

At cap one, these rectangles are singleton cells, each cell has one distinct page vertex p_ij, and its neighbors on the two shores are exactly i,j. The page incidence matrix has rows indexed by st cells and columns A∪B with ones at i,j. Negate the B columns to obtain the integral oriented incidence of K_s,t. Therefore the matrix has rank s+t−1 over every field, all nonzero Smith factors 1, and the exact integral kernel consists of the constant-on-shore opposite signs before negation. No graph assumption beyond cap one. Two page labels in the same row or column cannot be adjacent because that would give a second page to their edge to the shared shore vertex. Thus the graph on P is a subgraph of the complement of the rook graph; each row and each column is literally independent. This supplies a rectangular analogue of the marked tournament tiling model, not a theorem identifying arbitrary tournament graphs with these arrays.

## Disjoint complete page-grid packing and protected sites

We can choose not merely independent blocks with common neighbors, but many **vertex-disjoint complete page-grid bundles**. Let Q be any prescribed set of used or protected sites, q=|Q|. Apply the first theorem with Y=V\Q if |Y|≥Y0. It gives A of size s>b disjoint from Q, C(A) of size ≥T. For every z∈Q which is a page for some edge a-c with a∈A,c∈C(A), the preceding argument gives |N(z)∩C(A)|≤b. Indeed z-a is an old edge and every neighbor of z in C(A) is adjacent to a. Thus at most b candidate right labels per z must be forbidden for page reasons. Also exclude C(A)∩Q itself. If T−(b+1)q≥t>b, select t remaining right labels. ALL their pages, not merely a chosen representative, avoid Q; the resulting vertex bundle A∪B∪P is disjoint from Q.

Greedily enlarge Q by whole bundles, starting from ∅. Put M=min(n−Y0,(T−t)/(b+1)). Whenever |Q|<M the next bundle exists; each adds at most s+t+b st sites. Hence at least floor(M/(s+t+b st)) disjoint complete page-grid bundles are guaranteed (indeed the count rounds up when M>0). On a bounded-gap extremizer sequence with s=t=floor((log n)^(1/4)), this gives n^(1−o(1)) disjoint bundles, each a **growing** fully triangulated rectangle with its entire page register present. The total occupied sites are sublinear or linear depending on the actual geometry, and we do not claim that arbitrary page-grid rewiring is cap-safe. For fixed s,t>b the same result gives n^(1−o(1)) disjoint constant-size physical fixtures.

Thus any fixed-size positive same-order repair whose validity uses only the known grid/page structure and an absolute bound on outside conflict could be applied on an unbounded family. Merely adding a missing internal pair is not such a repair: it may already have large ambient codegree. The needed next argument must handle that outside page ledger rather than assuming the isolated rectangle is the whole host.

## Three distinct archival mechanics

* [May fixed Hamiltonian spine and staircase strip model](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94): the fixed marked frame reveals the actual cells and strip coordinates. The page register above has explicit row and column labels, which disappear from crude triangle counts.
* [May interleaved staircase binary grid](https://github.com/eliottcassidy2000/math/commit/1038f495ca33ed0db1723e4d891c3cbbc130fd): the complete bipartite crossing shores and within-pair data form distinct registers. Here the crossing matrix is fixed and every cell carries its own private third coordinate.
* [Odd-cycle replacement clique neighborhood law](https://github.com/eliottcassidy2000/math/commit/5345e533ad728fec2f324e48bec07b439aa0d326): a compatible clique is tied to one literal core slot, not an abstract pairwise compatibility count. Our upgrade from pairwise high codegrees to a genuine joint common set is the analogous distinction with a different graph mechanism.

The general adjacent-cap conjecture remains open. The packing result gives stronger necessary structure conditional on bounded gap; it is not itself a construction that improves every such extremizer.
