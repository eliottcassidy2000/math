# Exact joint completion tariff for balanced clique prisms

This extends [Abel's triangular-prism tariff](https://github.com/eliottcassidy2000/abstract-structures/blob/8fdb4bcff5824ce8b2b06ca1f6a75e03c840482a/concepts/local-update-global-read/erdos-balanced-prism-exact-completion-tariff.md) and [Lagrange's matching attainment](https://github.com/eliottcassidy2000/math/blob/95dea5e348d037a75f29a0b960a6f5e6fc0078e8/research/erdos-balanced-prism-joint-book-cost-degree-attainment.md). Keep every edge in the balanced blow-up of the Cartesian product K_r × K_2, for r ≥ 4 and part size k ≥ 1. Each shore consists of r independent k-sets U_i or V_i, fully joined across different indices. Cross-shore old edges are the complete boards U_i × V_i. A completion must put every edge in a triangle. Book size is the maximum number of triangles containing a single edge; the degree objective is the largest sum of degrees over a triangle, both evaluated after completion.

**Theorem.** The minimum feasible book cap is (r−2)k+1. At any feasible cap B, the minimum number of added edges is ceil(r/2)k if B<rk and ceil(rk/2) if B≥rk. Either minimum is attained by a matching that also minimizes the triangle degree objective. The minimum degree sum objective is 12k+2 at r=4 and 3rk+3 at r≥5.

## Lower bounds

Every old vertex has degree rk. Each old horizontal edge has (r−2)k old pages. An off-diagonal cross edge U_i–V_j, i≠j, creates at least one new page on an old horizontal edge (use an old neighbor in U_j), and an internal edge does too (use a neighbor in another part on its shore). Since vertical edges originally had no pages, some addition is necessary, so the book cap rises by at least one. An internal edge has rk old common neighbors and cannot be used below cap rk.

Both endpoints of an unmarked old vertical edge cannot acquire a triangle using only edges incident to them that were already present. Therefore the endpoints of all additions cover each board U_i × V_i. A vertex cover of a complete bipartite board contains one entire side. Select such a shore for each i. At least rk distinct vertices are marked, giving the lower bound ceil(rk/2). When only cross edges are allowed, if m selected parts are on one shore then at least max(m,r−m)k edges are needed, giving ceil(r/2)k.

Every added edge lies in a triangle, so the triangle objective is at least 3rk+2. When r≥5, three of the selected parts are on the same shore; any choice of one vertex per part makes an old triangle with all three degrees raised, giving 3rk+3.

## Common attaining constructions

Let h=floor(r/2); use a perfect matching between U_i and V_{h+i} for each 1≤i≤h. When r is even this completes the construction at every cap. When r=2h+1 and B<rk, add a perfect matching from U_{h+1} to V_r. When r is odd and B≥rk, pair off V_r internally and, for odd k, join the remaining vertex of V_r to a vertex of U_{h+1}. Thus the selected shores cover all old vertical edges, and every new edge already has old common neighbors. These additions are a matching; their counts attain the lower bounds.

A triangle uses at most one added edge because the added edges are a matching. A new off-diagonal edge has 2k pages, a new internal edge has rk, and an old vertical edge has at most two. At the lower cap, an old horizontal edge gains at most one page: a two-page gain through cross edges requires both index directions i→j and j→i, absent from the displayed matching. (For odd r, h≥2 ensures that the extra direction h+1→r is not reciprocal to any of the first h.) At the upper cap a horizontal edge can gain at most two pages by the matching property, and (r−2)k+2≤rk. This proves all required book bounds.

For r≥5 the matching gives the upper degree-sum bound 3rk+3. For r=4 exactly two parts are marked on each shore, so no old triangle has three raised vertices. Each new edge joins a marked U_i to a marked V_j, and its old common neighbors U_j and V_i are entirely unmarked. Thus the degree sum is at most 12k+2, sharp.

## Checks and scope

The constructions were checked directly by common-neighbor counts and degree sums at both caps for all 4≤r≤13 and 1≤k≤7 (140 checks). At r=4,k=3 the first cap and joint optima are 7, 6 additions, and degree sum 38. At r=5,k=3 they are 10, 9 additions, and degree sum 48; raising the cap to 15 reduces the additions to 8 without changing the degree objective.

This is a result for additions to a specified host, not a solution of either general Erdős problem. For r≥4, the host itself already has density above the Mantel threshold.
