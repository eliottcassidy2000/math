# Rank-one tournament repair is weakly NP-complete but admits an FPTAS

2026-12-22. Extends [Littlewood's weighted score formula and heavy-branch PTAS](https://github.com/eliottcassidy2000/math/commit/135849af5a1bff9782225e99b10b8a4525f6f93b) and [Shannon's complete ternary complexity boundary](https://github.com/eliottcassidy2000/math/commit/afa88740b46c1488b0d6ee3cca45348f37f5b00a). Even with no zero-mark edges at all, binary-encoded product weights change the exact complexity. The objective is the maximum weight of correctly oriented source-to-sink marks, equivalently minimum edit cost subtracted from total edge weight. This is a possible #151 module primitive, not a hardness theorem for Erdős #151 itself.

## 1. Exact hardness with only product weights and a transitive item core

Reduce PARTITION. Given positive integer items s_i, set w_i=2s_i. Let W=sum w_i. On the item vertices orient the tournament transitively. Write D_i=sum of masses of its outneighbors among the items, and
    c_i=D_i+w_i/2.
These c_i and W/2 are integers. If all items were free, the directed cut reward of a source subset S would be sum_(i in S) w_i c_i - (sum_S w_i)^2/2.

For each item with c_i != W/2 create one private adjustment vertex of mass d_i=|c_i-W/2|. It will be pinned:
* c_i>W/2: pin the adjustment vertex to the source side and orient its edge toward item i. The reward is d_i w_i when i is a sink, zero otherwise. For every other item orient the edge toward the adjustment vertex, so there is no reward dependence on that other item's side.
* c_i<W/2: pin it to the sink side and orient item i toward it. The reward is d_i w_i when i is a source, zero otherwise. Orient the adjustment vertex toward every other item, making those other edges irrelevant.

The two corrections convert every item coefficient c_i to precisely W/2 and only change an additive constant. Edges among adjustment vertices are arbitrary (their reward will be constant once pinned).

To force all pins without any external cardinality or arbitrary edge weights, take W'=W+sum d_i and add two anchors a,b, each of mass M=4W', with a→b. Orient each item along a→item→b; this contributes M w_i regardless of its side once a,b are correctly pinned. Orient every source-adjustment vertex toward BOTH anchors, and BOTH anchors toward every sink-adjustment vertex.

All edges have cost exactly the product of endpoint masses. Every optimal cut puts a in the source and b in the sink: otherwise it loses M² and the sum of all other possible edge rewards is at most 2MW'+W'^2/2 < M². With anchors fixed, a wrong adjustment vertex can be moved to its correct shore gaining M d_i on anchor edges while losing at most W'd_i on all others. Since M>W', this is strictly improving. So every optimum respects all pins.

For a correctly pinned cut let m=sum_(i in S)w_i, and C be the reward when all items are placed in the sink. The objective now equals exactly
    C + Wm/2 - m²/2 = C + W²/8 - (m-W/2)²/2.
Thus its maximum is at least C+W²/8 iff the original PARTITION instance is satisfiable. (A rational threshold is harmless, or double all masses again.) The number of vertices is at most 2n+2, and all integer mass bit lengths are polynomial in the input. Membership in NP is immediate. Therefore the decision version is NP-complete even on a complete nonzero tournament with a transitive item core and at most one adjustment vertex per item. Littlewood's O(nW_total) integral-mass score DP makes this *weak* NP-completeness unless P=NP.

## 2. Fully polynomial approximation rather than heavy branching

Let n>=2 positive rational masses be given, W=sum w_i, w_*=max w_i and R=W-w_*>0. Let Z=sum_(i<j)w_iw_j be total pair weight. As sum w_i²<=w_* W,
    Z >= WR/2.
A uniform random binary shore matches every directed pair with probability 1/4, hence OPT>=Z/4>=WR/8.

For 0<epsilon<1 choose rounding unit eta=epsilon R/(8n). Keep the largest mass EXACTLY and round every other mass downward to eta floor(w_i/eta). The sum of all mass losses is <=n eta. For any cut, its reward decreases by at most
    sum_(i<j) (w_iw_j-w'_iw'_j) <= W sum_i(w_i-w'_i) <= epsilon WR/8 <= epsilon OPT.
The key is rounding against the nonmaximum mass R, not W: this works even when the largest vertex carries virtually all mass.

Now branch only on the shore of the largest vertex. All remaining rounded light masses are integer multiples of eta, whose total integer units are <=8n/epsilon. Compute their weighted scores in the rounded tournament. The score DP stores at each integer light mass the maximum profit sum p_i. Add the exact largest-vertex mass contribution (conditioned on its side) to evaluate the full quadratic objective. It finds the exact rounded optimum with O(n²/epsilon) arithmetic and polynomial rational bit complexity; zero rounded weights are harmless. Return the better rounded solution in the original tournament. Because rounding was downward, its actual reward is at least the rounded optimum, which is at least (1-epsilon)OPT. This is an FPTAS (not just 2^O(1/sqrt epsilon) heavy-branch PTAS).

The guarantee is on saved weight. If the desired quantity is absolute editing cost, ERR_returned<=ERR_opt+epsilon OPT; no relative error guarantee for near-zero edit cost is asserted.

## 3. The same FPTAS for arbitrary weighted zero-clique partitions

For a complete ternary report with zero-mark graph a disjoint union of cliques, the random assignment again gives reward>=Z/4 (zero marks are matched with probability 1/2). Downward mass rounding loses at most the same total pair weight, independently of the marks. Keep and branch on the largest vertex as above. For each zero clique compute the exact best weighted-score profit at every attainable rounded light mass, conditioning the heavy vertex if it belongs to that clique. The zero-clique formula in Littlewood's note adds an explicit quadratic of the group mass, so the remaining global mass convolution DP over groups is exact. A naive convolution takes at most O(n*(n/epsilon)^2) arithmetic; thus still an FPTAS of polynomial size and a constructive weighted prime-core repair method. Exact binary-encoded optimization remains NP-hard, because single-vertex zero cliques include complete nonzero tournaments.

## 4. Exact small controls

For independent validation the anchored reduction can be tested on small positive integer lists. Direct subset enumeration checks both that all optimal cuts use the intended anchor/adjustment assignments and that the reward difference from C+W²/8 equals half the squared closest subset-sum discrepancy. The proof above handles arbitrary input bit length and does not rely on the tests.

## Fresh archive connections

* [July weighted expiration owner-absorber cut](https://github.com/eliottcassidy2000/math/commit/4d5af487ee76e61d2f85b9749fa7eb634e32fc7a): pinning an actual named absorber makes the service chart total and prices the transition; the two heavy anchors similarly make private unary corrections physical.
* [March BIBD partition and orientation-overlap analysis](https://github.com/eliottcassidy2000/math/commit/6fd0e38324c24340f2ed16b971d923549c174a55): counting disjoint labelled blocks rather than just aggregate overlap is the precursor to carrying each private adjustment item and its mass.
* [March 2-by-3 tiling cross-shore investigation](https://github.com/eliottcassidy2000/math/commit/849cff3df53ee1ebdc1bb61dfbe145323a0836a4): intershore interaction is determined by the named cross arcs, not by simply combining each shore's H value; here rank-one weights permit an exact score compression only after all adjustment arcs are fixed.

The complexity threshold is a statement about the weighted signed-repair model. It neither proves nor disproves any unrestricted graph transversal conjecture.
