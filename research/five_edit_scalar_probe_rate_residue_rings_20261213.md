# Five edited rows: the sharp scalar probe rate

In the [named scalar seam model](https://github.com/eliottcassidy2000/math/blob/4d7bb3ca37e5825e401243c6d110aef0b9460330/research/shannon_four_edit_scalar_probe_rate_residue_rings_20261213.md), the sharp leading rate for detecting any nonempty support of at most five edits is
$$
\frac{d+1}{2}-\frac{1}{2(d^2+d+1)} .
$$
This holds over every Z/mZ and at fixed quotient dimension d≥2. At d=3 the rate is 51/26. Exact on multiples of one finite packet, plus bounded additive overhead on sufficiently large balanced boards. The lower bound also covers deterministic adaptive detection by examining the zero transcript.

## New local exclusion

Reuse the four-edit proof's L,A,B,C types: degree-d basis stars L; degree-(d+1) stars A with one L neighbor, B with no L neighbor; and higher-degree vertices C. Reduce to any residue characteristic p dividing m, since an invisible F_p edit lifts by multiplication by m/p. At any A star the unique relation among incident responses has nonzero coefficient on its low arm, else a singleton response there can be canceled by a basis star.

**No B has two A neighbors.** Every edge from B to A has nonzero coefficient in B's unique response relation: otherwise a singleton response at B on that edge is canceled at A, which in turn can absorb its remaining response at its L neighbor. This would give an invisible edit of at most three rows. If two such edges exist, use a nonzero response at B supported on them (both have nonzero coefficients, so both responses can be nonzero). Cancel at the two A stars, using their low arms, then cancel at their low neighbors. This uses at most five rows, even when the two low neighbors coincide. Other observed edges have response zero at both ends.

Let l,a,b,c denote the type sizes, N their sum, ℓ incidences from L to C, D_C total degree at C, and E=D_C−(d+1)c. The prior local exclusions give a=d·l−ℓ, independence of A, and ℓ≤(d+1)E. Now d·a≤b+D_C−ℓ because each B has at most one A neighbor. Hence N≥(d²+d+1)l−(d−1)ℓ−(D_C−c). Since D_C−c≤(d+1)E, this is at least (d²+d+1)(l−E). Total degree is (d+1)N−l+E, giving the claimed lower bound.

## Construction

Use the d+1 labels e_1,…,e_d,Σe_i, whose relation has all unit coefficients over the ring. Take d+1 types L_j, each omitting label j. Attach each present label i to a distinct type A_(j,i), using label i. Give each of the d remaining ports at every A its own B type with the corresponding label. This gives d A types and d² B types per L. Complete the B ports by doubling the template: for every label match all still-vacant B ports in copy one to the corresponding vacant ports in copy two. This is bipartite by reversing the bipartition across copies, and all B have one A neighbor. Use the cited cyclic-sheet lift with distinct powers-of-five shifts and the prescribed color shift for each edge. It creates a simple bipartite board with no four-cycles and preserves all labels. A nonzero invisible edit activates some responses by full local rank. For support on at most five rows, the active-response graph is a forest by girth at least six. Its leaves must be low stars, since one response at a full circuit is impossible even over the ring. But distinct low stars have distance at least five: a path starts and ends L–A, no A–A edge exists, and no B meets two A. The packet therefore detects five edits, with fraction 1/(d²+d+1) low vertices. A complete-graph bank on bounded leftover equal color populations handles remainders; borrow one packet if needed to ensure enough available nonzero responses (any nonzero form is nonzero on at least half the colors).
