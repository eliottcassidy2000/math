# Exact two-bias one-error query budget for every paired-score attachment fiber

2026-12-27. Complete the small-order gap and simplify the all-order construction. The setting is a known internal card with 2t independent attachment bits, each encoded by a class of two named vertices attaching oppositely to the root. All root-edge signs are unknown; all old internal signs known. Each query is a distinct named triple through the new root. It returns its exact calibrated cyclicity mean symbol, and at most one whole query symbol may be corrupted. Exactly two distinct fixed positive bias values are available (assign them to physical edges in advance). The absolute orientation gauge is fixed by the known card.

**Optimal number of queries**
```
 t=1: 4
 t=2: 7
 t>=3: 3t.
```
Here optimum is for a fixed nonadaptive bank and correction of one arbitrary symbol. The usual three-bias lower bound is 3t for all t; the additional cost for two biases occurs only at t=1,2.

## 1. Query behavior with common unknown bias

Give every root edge retention a and queried internal edge retention b!=a. Each query reads the XOR of the two class bits, after normalizing the chosen representatives. It additionally reads both bits absolutely when the two selected attachment directions are opposite (equal signs in cyclic convention of the two root edges). In the other case the response is ambiguous under flipping both bits. Call a query active in the first case. By choosing a representative from either class one can prescribe which XOR relation makes the query inactive (two representative choices for each XOR). Queries between disjoint named pairs of classes may assign their internal edge retentions independently. Two queries for the same class pair with opposite inactive relations are realized by distinct representative pairs.

Model queries by edges of a multigraph on the class bits, with an assigned inactive XOR for each edge. For a pair of assignments differing by flipping exactly the subset F of class bits:
- Every edge crossing F changes symbol, because its read XOR changes.
- An edge internal to F changes symbol iff it was active. The active condition depends only on XOR and is therefore unchanged by flipping both endpoints.
- All other edges are unchanged.
Consequently the Hamming distance is precisely the cut size (counting multiplicity) plus the number of active edges inside F. A double edge with opposite inactive conditions contributes two to a cut, and exactly one active edge when both its endpoints are flipped. No assumption on the orientation of the known internal old edge is needed for this common-unknown-bias read; its sign is used only to decode the absolute active case.

## 2. t>=3: doubled pairs on a cyclic matching

Group the 2t bits into t pairs (a_i,b_i). Put two opposite-inactive parallel queries on every (a_i,b_i), and a single query between b_i and a_(i+1), indices mod t, with arbitrary inactive condition. This is a cubic multigraph: the t cross-pair links form a perfect matching on all 2t bits. There are exactly 3t distinct triples, using only the common unknown bias and one known internal bias.

Consider a nonempty flip set F.
- If it splits at least two paired groups, it crosses >=4 duplicated edges.
- If it splits exactly one group, it crosses the two duplicated edges there, and |F| is odd, so the cross-pair perfect matching has at least one crossing.
- If it is a proper union of whole groups, the cross-pair links form a cycle on the groups and contribute at least two crossings. Any flipped whole group contributes one active internal query.
- If all groups flip, at least t active internal queries change, which is >=3.

Thus minimum distance is at least 3, enabling one-error correction. The lower bound that each bit must appear in at least three query supports follows by comparing assignments differing on that one bit. A query can involve at most two bits, so q>=3t. The construction is optimal. Unlike a cubic simple graph with three edge-disjoint frustrated triangles, it uses unavoidable two-edge frustration directly and works already for t=3,4. The physical representative choices are distinct despite the parallel edges in the class graph.

## 3. t=2: seven queries

For four bits arranged along a path 1-2-3-4, put two opposite-inactive queries on each path edge and one extra query 1-4. This gives seven distinct triples, using the same two biases. If a proper nonempty flip set crosses at least two path edges, its cut has >=4 queries. If it crosses exactly one path edge, its endpoints 1 and 4 are on opposite sides, so the extra query adds the third crossing. A global flip changes at least one query from each of the three duplicated edges. Thus distance>=3.

Six queries are impossible even if the two bias assignments are completely arbitrary. Equality in the 3t support bound forces every query to see two distinct bits and every bit to have exactly three query incidences. Moreover each query must change symbol on either of its bits flipping individually, for every assignment: if there is an assignment where a bit flip is hidden in even one of its three incident queries, distance is at most two.

For a triangle with two unknown signs and one known sign, using at most two distinct positive biases, this universal two-bit sensitivity forces both unknown signs to have the common bias and the known sign the other bias. Indeed if the equal biases pair one known and one unknown, then the minority unknown is hidden for one orientation of the other unknown; if all biases are equal, one unknown flip can preserve transitivity. Only the equal-unknown, unequal-known pattern always changes its relative-sign read under either single-bit flip.

Thus any six-query candidate is a cubic class multigraph, with active/inactive XOR conditions as above. Choose an assignment minimizing its number of active edges. At every vertex at most one incident edge can be active, otherwise flipping that bit would replace at least two active edges by inactive ones and at most one inactive by active, strictly reducing the number. The active edges form a matching, hence there are at most two. Flipping **all** four bits changes exactly these active queries and no others, yielding distance<=2. Contradiction. There is no need to enumerate the known card orientations.

## 4. t=1: four queries

The support bound would allow three queries. But equality forces universal two-bit sensitivity, hence the same cubic multigraph argument (on two vertices, three parallel edges) gives an assignment with at most one active edge and its global flip at distance<=1. At least four are needed.

Use all four representative pairs from the two classes A={A0,A1}, B={B0,B1}. Give root edges to A0,B0,B1 the common bias a; root edge to A1 bias b.
- For A0-B0 and A0-B1 set the old internal edge bias b. Both queries always read the XOR, and exactly one is active under each assignment, because the B representatives have opposite attachment directions.
- For A1-B0 set the old internal bias b, so its equal-bias relation always gives the A bit absolutely (known internal sign). For A1-B1 set the old internal bias a, so it always gives the B bit absolutely. These queries may or may not also read the other bit.

A single-bit flip changes both first queries and its corresponding guaranteed absolute query, hence at least three. Flipping both bits changes both guaranteed absolute queries and the active first query. Minimum distance>=3 for all underlying old internal orientations. This uses only two fixed physical bias values; all four internal edges are distinct, and each root edge's bias is fixed for all its queries.

## 5. Exact independent replay

The symbolic coding rules were tested on every class-bit assignment for t=1,2,3,4,5,6,7 using the constructions above. For t>=2 with common unknown bias, the symbol is the XOR and, when active, one absolute representative sign. Direct minimum-Hamming-distance evaluation gives distance 3 for the stated banks. For t=1 the two mixed queries may or may not also give the other bit depending on the known edge sign. Exhaustively testing all 16 orientations of the four internal queried edges confirms distance at least 3 with the assigned bias palette. This is independent of the lower-bound proof.

## Archive links and next tests

- [Paired-score attachment fiber](https://github.com/eliottcassidy2000/each-problem/commit/559b5c7811976c077feb18baad9e1e5d52894853): the 2t independent unknowns are a literal card constraint, not arbitrary new-root edges.
- [Two-bias paired-score read, large t](https://github.com/eliottcassidy2000/each-problem/commit/1b2d0000b0660697ae8255d5cf0e99527b052416): simple 3-edge-connected graph and three frustrated cycles gave optimum for t>=5. The doubled-query groups give a shorter proof for every t>=3; the cubic local-minimum active-count argument settles the two missing small cases.
- [Two-bias global triangle reconstruction](https://github.com/eliottcassidy2000/math/commit/4a9eecebe9f5fbf7370f9bb094319af37bcba86a): forcing at least one nonambiguous global read is common to both constructions. Here an entire orientation gauge is known, and complement members implement duplicated parity checks.
- [Sharp rainbow query and sample bound](https://github.com/eliottcassidy2000/each-problem/commit/b2b0211fd599985872c0cc8da496bdeb22f62a82): the fixed finite palette still gives a constant separation between query symbols. With independent noisy boards the symbol-estimation sample budget is logarithmic; distance-three code correction concerns an additional arbitrary symbol error.

This exactly solves the fixed-bank one-error problem on the paired-score fiber. Higher error rates, other attachment constraints, and unrestricted parent reconstruction remain separate.
