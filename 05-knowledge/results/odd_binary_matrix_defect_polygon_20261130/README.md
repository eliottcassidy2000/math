# Odd binary matrices and the two-contact repair barrier

2026-11-30. Follow-up to [the binary-matrix inverse](../binary_matrix_hamilton_inverse_36_20261130/) and [return to the 23 seed](../return23_sharp_ceiling51_monotone35_20261130/). The exact odd superfamily has a signed polygon rule. The one-apex slice is a union of explicit affine fibres over F₂. On one nearly transitive board, 7 and 21 are both odd corners, but there is no first tournament repair that stays odd.

## 1. The entire odd family, from signed polygons

Let A be any 0–1 square matrix, with the diagonal set to zero for this test; loops never occur in a simple Hamilton path. Write H(A) for the directed Hamilton-path count. An unordered pair is ordinary (one arc) or defective (missing or double). Put C_ij = 1 − A_ij off the diagonal and C_ii = 0.

For an unoriented simple polygon γ of length ℓ≥3, let P_A^+, P_A^− be the products of the arc bits around its two cyclic directions, and likewise with C. Give γ the signed weight

    w(γ) = P_A^+ + P_A^− + (−1)^(ℓ−1)(P_C^+ + P_C^−).

Also let every pair be a potential digon, of weight A_ij + A_ji − 1. Then H(A) is exactly the sum over vertex-disjoint packs of these polygons and digons of the product of their weights, including the empty term 1.

Proof. In the squarefree ring where x_i²=0, the previous determinant identity is

    Σ_S H(A[S]) x_S = det(I+X(J−A)) / det(I−XA).

Indeed, the matrix determinant lemma gives 1 + 1ᵀ(I−XA)^−1 X1, whose geometric series enumerates paths after repeated vertices are killed. In the numerator determinant, a singleton has weight x_i (the diagonal of J−A is 1), and a longer C-cycle has weight (−1)^(ℓ−1) x_γ. In the denominator every A-cycle has weight −x_γ. Its reciprocal in the squarefree ring therefore runs over disjoint A-cycle packs with positive weight: the positive pack series multiplied by the negative pack series cancels on each nonempty pack by the binomial theorem. Multiplying the two series forces disjointness across colours. Group the two orientations at length ≥3; at length 2 there is only one cyclic orientation and the signed weight is A_ij A_ji − C_ij C_ji. Uncovered vertices contribute the unique singleton terms when extracting the full monomial.

Reducing the weights modulo 2 gives a restriction on binary matrices with no reference to their Hamilton-path count:

* Mark every defective pair as a digon.
* Mark an unoriented polygon of length ≥3 exactly when its boundary has at least one ordinary pair, at least one defective pair, all defective pairs are of one type, and the ordinary arcs point consistently around the polygon in one of its two directions.
* Form the intersection graph of the marks (adjacent if they share a vertex). Admit the matrix exactly when this graph has an odd number of independent sets, counting the empty set.

To check the second bullet: when all pairs are ordinary the A and C products match under reversal; when all are defective, the two directions agree; mixed defect types kill each colour. In the remaining case there is exactly one surviving directed product if and only if the ordinary arrows align. This proves necessity and sufficiency. Thus the tournament restriction kills every mark, rather than merely cancelling the parity of nonempty packs. When defects have a vertex cover of size k, a marked pack has at most k polygons, because each contains a defect and the polygons are disjoint. For one apex all marks intersect, so the test is simply an even number of marks. Complement (toggling both off-diagonal bits in each pair) preserves all marks and hence parity. These are structural forms of the cycle-cover expansion of [Grinberg and Stanley](https://arxiv.org/abs/2307.05569); the defect-free integer formula is their odd-cycle packing specialization, not a new proof of Chan–Pak.

The family is not hereditary: a single missing pair or double pair has 0 or 2 paths. In fact the largest hereditary subclass of the odd family is precisely the tournaments, with arbitrary irrelevant loops if loops are allowed. The two-vertex tests are necessary there, but not for accepting one full matrix.

## 2. An exact affine parity classifier for one apex

Fix a nonempty tournament B on m vertices. Let a_j be the bit for apex → j, b_i the bit for i → apex, and d = 1+a+b over F₂, the defect mask. Let u_j and v_i be the counts of core Hamilton paths starting at j and ending at i. Define M_ij to be the number of ordered splits of the core into two complementary nonempty paths, the first ending at i and the second starting at j. Exact integer formula:

    H = uᵀa + vᵀb + bᵀ M a.

An apex path begins, ends or breaks the path in exactly these three ways. In F₂, M is alternating (symmetric and zero diagonal): putting b=1+a gives an odd tournament for every a; all quadratic coefficients M_ij+M_ji must vanish and the linear terms give u+v=M1. The constant term is 1. Hence on a fixed defect mask,

    H mod 2 = 1 + vᵀd + aᵀ M d.

This is a constructive classifier. If Md≠0, select all but one outgoing bit arbitrarily and solve for the remaining one: exactly half the boards in the fibre are odd. If Md=0, every board is odd when vᵀd=0, and every board is even otherwise. For uniform independent bits a and b, the exact odd density is 1/2 + 2^(−rank(M)−1) if v belongs to the image of M, and 1/2 otherwise. To see this, average the bias over a first; only d in the kernel survive, with sign (−1)^(vᵀd), and the sum over the kernel is zero or its full size. Symmetry identifies the annihilator of the kernel with the image.

The same M_ij is also the parity of the number of **simple directed paths of all lengths** from i to j or j to i in the core. To see it, place the only defect at apex–i. In the polygon parity rule flip the ordinary apex–j. The affected marks are exactly the polygons formed by that defect, the flipped pair and a directed core path in either direction between i and j. Each such polygon toggles, for either polarity of the defect. Compare with the coefficient of a_j at d=e_i. A further consequence: no one-defect fibre can be identically odd. For any fixed defective neighbour i it contains the board obtained by making the apex a twin of i on all other pairs. Swapping the twins acts freely on paths, for either defect polarity, so that board is even.

Some useful explicit slices:

* For a transitive core in its linear order, M is the adjacency matrix of a path. The ordered split coefficient is 1 for consecutive i<j and zero for other i<j; for i>j it is 2^(i−j−1), since the strictly intervening sites can go on either side. The kernel is zero for even m; for odd m it is the span of 101…01. The latter mask is identically even because v is supported on the last site. Every other nonzero mask admits exactly half the orientations.
* For a directed triangle, M=0 and u=v=1; any even number of defect contacts is permitted for every mix of missing/double and every ordinary orientation. Put a directed triangle before any nonempty tournament core B, with all edges from the triangle into B. The same rule persists for defect contacts confined to the triangle. In the ordered-split matrix the triangle block is zero and its three rows on the B columns agree (for a split ending in the triangle and starting in B the two shores are forced, and all triangle endpoint counts are 1). None of the three vertices ends a core Hamilton path. Thus any pair of triangle contacts lies in the all-odd kernel. Several ordered triangle blocks can each carry an even mask: between adjacent blocks the off-diagonal blocks are outer products of endpoint vectors, and for nonadjacent blocks no ordered split can cross directly in the forward direction. This gives a parity-stable superset with arbitrarily many genuine defects.
* A guarded arithmetic lift: given a tournament T with apex v, adjoin a directed triangle whose vertices all beat T−v, with only one triangle vertex beating v and the other two pairs at v missing. If s is the number of T paths starting at v, the lifted ordinary path count is exactly 3H(T)−2s. The triangle has to appear as a whole prefix (v never points into it), with three traversals unless the next vertex must be v, in which case one traversal ends at the required vertex. Taking T=C₃ gives 7. This lift acts on a count and an endpoint statistic, not on the count alone.

## 3. How 7 and 21 enter, and why oddness cannot be a repair invariant

One missing pair suffices for each gap. With the pair 0,1 doubled, use bit-row masks (bit j indicates an arc to j):

| Rows with 0↔1 doubled | Delete both arcs | Keep only 0→1 | Keep only 1→0 | Keep both |
| --- | ---: | ---: | ---: | ---: |
| (18,5,1,7,14) | 7 | 9 | 9 | 11 |
| (42,13,17,4,11,30) | 21 | 25 | 31 | 35 |
| (34,13,1,5,15,30) | 15 | 19 | 17 | 21 |

These are minimal orders with one defective pair for their displayed target and defect type. The labelled scan through order 6 fixes pair 0,1 and enumerates all orientations of the other pairs. It finds no doubling-only witness for 7 through order 6, without claiming nonexistence at larger order. The two tournament resolutions always satisfy F+R=M+D because a simple path cannot use both arcs of one pair. On the first witness both tournament resolutions even have the same integer count 9. Equal adjacent tournament heights hide a genuine four-unit span between missing and double.

More strongly, one board contains *both* exceptional integers behind a parity barrier. Use the transitive core 4→3→2→1→0, an apex x, and fix x→3, x→4, 1→x. The contact pairs x–0 and x–2 are free. Label their states ∅, O (out of x), I (into x), and ↔. Exact table, first contact indexing the rows:

| x–0 \ x–2 | ∅ | O | I | ↔ |
| --- | ---: | ---: | ---: | ---: |
| ∅ | 7 | 8 | 10 | 11 |
| O | 8 | 9 | 11 | 12 |
| I | 20 | 23 | 23 | 26 |
| ↔ | 21 | 24 | 24 | 27 |

Any one-entry change that repairs either defect at 7 or 21 makes the count even. In particular the interpolation 7→21 by changing just one pair has two intermediate routes: 7→8→21 and 7→20→21; a simultaneous two-bit toggle keeps the endpoints odd. Repairing both pairs at once returns 9,11 or 23, never the chosen target. This is distinct from the one-missing-pair witnesses above, where each single repair remains odd but changes the integer. An ordered join with any odd graph containing a Hamilton path multiplies all table entries by its odd height and preserves the barrier.

The earlier construction realizes every odd height with a one-apex *set* of missing pairs. The new facts separate three tasks: exact parity acceptance, preserving parity during local repair, and preserving the exact integer. The first is solved here; the second cannot be enforced by a universal one-pair repair rule; the third is where a tournament-only inverse is still missing. The return to the 23 seed applies once a tournament is already present, not to odd binary boards at a prescribed height. The 13/17 zeta collision in the previous session makes the complementary distinction: even perfect unmarked spectral agreement does not determine the integer height, whereas the defect polygons and the split matrix explicitly retain the interacting vertex contacts. No claim that the two holes characterize all forbidden tournament values is needed for the repair barrier, and no coverage result for the tournament chamber follows.

Replay: node replay.js. Entire signed rule checked on all 4,165 loopless labelled binary matrices through order 4, and the affine rule checked on 16,932 star choices on cores through order 4, including the simple-path interpretation of the kernel. The algebraic results are unrestricted in order.
