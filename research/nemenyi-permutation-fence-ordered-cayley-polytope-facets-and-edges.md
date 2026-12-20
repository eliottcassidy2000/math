# The ordered-Cayley repair ledger is a simple polytope

On the full permutation chart with $n\ge3$ labels, color each swap by its unordered pair of row labels. Let $P_n$ be the convex hull of the color-count vectors of spanning trees, and set $m=\binom n2$. Starting from the [ordered-Cayley vertex description](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md), the polytope has dimension $m-1$ and is **simple**. There are exactly **$m-1$ neighbors per vertex** and **$B_n-2+m$ facets**, where $B_n$ is the Bell number. At four labels the counts are 96 vertices, degree 5, 240 polytope edges, and 19 facets. The 19 include the six nonnegativity facets.

## Edges: reorder or replace

Write the vertex as an ordered tree, and at its $i$th merge let $A_i,B_i$ be the two pre-merge label components. The following operations are exactly its neighbors:

1. Interchange any two consecutive accepted merges.
2. Replace the $i$th selected pair by any other pair between $A_i$ and $B_i$, leaving its position and the later named pairs unchanged.

To prove necessity, expose a polytope edge by a generic weight in the relative interior of its normal cone. Every wall of the greedy priority chambers is a weight tie for a pair of colors. Since the cone of an edge has codimension one, the exposing weight lies on exactly one such hyperplane, and the two endpoints differ by swapping that adjacent tied pair in a total priority list. One verifies the cases at the prefix partition. If one swap already lies within a component it stays inactive, so there is no change. If they join the same two components, only the first counts, giving a replacement. Otherwise both join components in either order and their order is reversed, with no change to the partition after the two merges. To see sufficiency, in case 1 put the ordered accepted pairs first and tie only the requested consecutive two. In case 2 put the alternate pair immediately after the selected pair, tie just those two, and keep the rest in accepted order. The supporting face is the segment between the two resulting ledgers: a small generic perturbation can only choose one of the two adjacent priority chambers. Distinct resulting ordered trees give distinct ledgers.

Every unordered label pair lies in $A_i\times B_i$ for exactly one merge, namely the first merge after which its names are in the same component. So the degree is
$$
(n-2)+\sum_{i=1}^{n-1}(|A_i||B_i|-1)=m-1.
$$
For any distinct colors $e,f$, giving them the two highest priorities and then interchanging them produces an edge parallel to $\mathbf e_e-\mathbf e_f$. Both merge in either order, and the first increment is strictly greater than the second; thus the edge is nonzero. These directions span the sum-zero hyperplane. Since all ledgers sum to $n!-1$, the dimension is exactly $m-1$, and the degree computation proves simplicity.

## Facets: partitions and individual zeros

For a set $F$ of pairs, the cumulative color rank is
$$
\rho(F)=n!-\frac{n!}{\prod_{C}|C|!},
$$
with $C$ ranging over the label components of $F$. The projected spanning-tree polytope is given by $x_e\ge0$, the total-sum equation, and $x(F)\le\rho(F)$; this follows by greedy on descending weights, since every such prefix bound is attained simultaneously. The closure of $F$ consists of all pairs inside its components. Thus the nonnegative coordinates and the inequalities for closed sets already imply every other inequality.

For a nonempty proper closed set $F$, the equality face $x(F)=\rho(F)$ has dimension $m-2$. Put all colors of $F$ before all remaining colors. On either side of this ordering, take any two distinct colors in that group first and swap their order. Their gains change: each is initially active within that group's stage and so cuts the current component count at least in half, while the later gain is strictly smaller than half the starting count or is zero. Hence the equality face contains directions $\mathbf e_e-\mathbf e_f$ spanning the sum-zero spaces independently on both groups. For the outside group, closedness is what makes every color initially active, even if two colors connect the same two components. The two sum equations give the matching upper bound. So each such inequality is a facet, one for every partition other than the all-singleton and all-in-one partitions. Likewise $x_e=0$ is a facet: process all other colors before $e$, noting that deleting a single pair leaves the complete label graph connected for $n\ge3$. Reordering any two of those other colors first gives all directions on their sum-zero hyperplane. These facets are distinct. The two types could only have matching normals if a closed set or its complement were a singleton pair. A singleton closed set has a positive upper bound, not a zero lower bound; the complement of a singleton pair is not closed. This proves the count.

A frozen rectangle can break full-chart laws even on isomorphic transposed carriers; [the parity readout example](https://github.com/eliottcassidy2000/math/blob/9685d8df421714ba4d21a85cd1364121b5cf8b4c/research/nemenyi-gilbreath-forbidden-rectangle-parity-transpose-and-sharp-leak.md) uses a different statistic. No simple-polytope claim is made for those restricted charts, and none of these ledger counts proves a prime run.
