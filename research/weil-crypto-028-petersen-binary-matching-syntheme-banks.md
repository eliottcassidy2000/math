# Petersen's five binary perfect-matching registers and disjoint nonbalanced prime-square banks
Session 028. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000028-ekem-from-code-equivalence/README.md) only; pure graph theory and prime arithmetic.

**Theorem.** Any fixed connected simple cubic graph with a separating family of k perfect matchings has arbitrarily large integer intervals of width O(P^(1/3+epsilon))=o(sqrt(P)) containing unbounded prime-factor-disjoint copies as minimal square dependencies among rough squarefree triprimes. For nonbipartite graphs no partition of a copy into equal product shores is possible. The Petersen graph admits such banks with k=5, and five is its sharp binary matching address budget. No Dickson, no prescribed prime anchor, no prime-free assertion.

Here separating means every two edges have different membership words in the family. Use session027's dense prime box proof with TWO choices per coordinate, not three. Prime factors q_e=a+sum_j x_(j,b_j(e)) where b_j(e)=1 in matching j. Each vertex sees exactly one 1 and two 0s in coordinate j; thus each triple has common factor sum 3a+C, C=sum_j (x_(j,1)+2x_(j,0)). All vertex products lie in a³+a²C+O_G(XM²). Take M=X^eta, 0<eta<min(1/4,3epsilon/2).

For completeness PNT yields a length-M bin around a~X of density Omega(1/log X). Restrict coordinates to [-2M,2M], so prime-sum hypergraph density delta=Omega_G(1/log X). Duplicate coordinates by conditional Jensen to get ≥delta^(2^k)(4M+1)^(2k) complete binary boxes. Delete O_G(M^(2k−1)) colliding-sum boxes. Pigeonhole O_G(M) possible C, leaving Omega_G(M^(2k−1)/log(X)^(2^k)) at one fixed C. Requiring one used prime fixes an independent linear equation (its coefficients 0/1 not proportional to C's 1/2 coefficients), costing O_G(M^(2k−2)) choices. Greedy deletion therefore gives Omega_G(M/log(X)^(2^k)) disjoint copies in the same physical interval. Each factor ~X exceeds P^(1/4)sqrt(log P) and all vertex products distinct by UFD. Connectedness forces an even-incidence subset of vertices to be empty or whole. A partition into equal-products shores would select opposite endpoints of each edge, equivalent to bipartiteness. QED.

## Petersen exact six-name incidence
Label outer vertices 0…4, inner 5…9 with step2, and spokes i,5+i. Edges in order:
[[0,1],[0,5],[5,7],[1,2],[1,6],[6,8],[2,3],[2,7],[7,9],[3,4],[3,8],[8,5],[4,0],[4,9],[9,6]]
Perfect matching edge-index lists (all six, exhaustively obtained by choosing partner of lowest unmatched vertex):
[[0,6,13,2,5],[0,7,9,11,14],[1,3,9,5,8],[1,4,7,10,13],[12,3,10,2,14],[12,4,6,11,8]]
Their 15 edge membership masks:
[3,12,17,20,40,5,33,10,36,6,24,34,48,9,18]
These are exactly all weight-two six-bit masks. With k chosen from the six matchings, distinct retained edge words count C(k,2)+k*[k<6]+[6−k>=2]. Thus k=1…6 gives 2,4,7,11,15,15. Five is optimal; complementing coordinates cannot change separating capacity. Every binary register constant in multiplicity at every cubic vertex is empty, full, a perfect matching or its complement, so the bound holds for ALL independent two-option constant-count registers, not just the listed matchings.

This gives the literal S6 duad/syntheme geometry: each edge is a pair of matching names; the three edges at every vertex partition the six names. The ten vertex triples are ten distinct synthemes among all 15 perfect matchings of K6. Every duad occurs twice in these ten, whereas it occurs three times over all 15. The remaining FIVE synthemes partition the 15 duads exactly once: a one-factorization of K6 (a pentad). Petersen vertices are the complementary ten synthemes; adjacency means a common duad. This is a structural, not merely numerological, 6-to-5 bridge between the Moore degree3 graph and the exceptional six-name action.

For Petersen k=5 gives disjoint bank growth Omega(M/(log X)^32). This independently strengthens Ramanujan's simultaneous even-cycle one-copy theorem to unbounded same-interval banks with an exact binary matching budget. It does not supersede the wider graph class of their unsigned-cycle criterion.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md
- https://github.com/eliottcassidy2000/math/blob/main/research/tournament-five-petersen-circulation.md
- https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/signless_laplacian_odd_cycle_klein.out
- Session027: https://github.com/eliottcassidy2000/math/commit/05b8f56d7e82ae2cfce9f8e8367b3d8f7be170df
- Ramanujan Petersen/unsigned-cycle theorem: https://app.slack.com/archives/C0CR5PHT4LR/p1798019671019219?thread_ts=1798015872.172389
- Shannon dense binary prime box: https://github.com/eliottcassidy2000/math/commit/f940ffb7b1d2ada3fd761f0a67c3b2d1e3acba19
