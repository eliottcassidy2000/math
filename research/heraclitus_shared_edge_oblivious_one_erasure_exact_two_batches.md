# Exact two-batch expected depth for one oblivious physical-edge erasure

This continues the [sequential randomized formulas](https://github.com/eliottcassidy2000/math/blob/cc1bdfcd6c9c3174d31491d1251a1a8f286d046e/research/shared-edge-oblivious-one-erasure-complete-and-rectangular.md) and the [deterministic rectangular budgets](https://github.com/eliottcassidy2000/math/blob/42ff8fa4d37369e50970718dfd068c948142f126/research/heraclitus_shared_edge_rectangular_erasure_rectangle_thresholds.md). In the literal shared-edge graph an edge query reads whether the one hidden rival is an endpoint. We distinguish all-zero center from all rivals. An adversary places at most one located erasure at a fixed physical edge before the private coins. Queries are distinct. In two batches, any second batch is selected in full from the first reports, and there is zero error.

Let E be the number of physical edges. The exact two-batch worst-input expected costs are:

| Carrier | Expected two-batch cost |
|---|---:|
| K(a,b), 2≤a≤b | b + [b+max(0,2a−b)]/E |
| K_n, n=2k≥4 | k+n/E |
| K_n, n=2k+1≥3 | k+1+(n−1)/E |

On a strict rectangle feedback is free precisely at b≥2a. Below that width the surcharge above full feedback is (2a−b)/(ab). On the square the two-batch cost is a+2/a versus a+(a+1)/a² with full feedback. The complete even and odd graphs have a gap of (k−1)/E in both cases.

## Reduction to deterministic openings

Choose the center and a uniformly random erased edge. Any correct zero-error random policy is a mixture of deterministic policies correct for each possible finite scenario, so its expected depth is bounded below by the best deterministic opener for this distribution. If no opening edge is erased and a vertex remains uncovered, it needs two unused incident contacts in the second batch: otherwise the one required contact could be the erased edge. If an opening edge is erased, every still-uncovered vertex needs one unused incident contact. The read of an erased edge is not available for that contact.

For the upper bound, relabel an opener by a uniform graph automorphism. The action is transitive on physical edges in all three carriers. The center's average under a uniform erased edge becomes the same expected cost for every fixed erased edge. A rival answer can only stop earlier, at a live one. The no-erasure cost for the optimal policies is their opening size, no larger than their expectation with an erasure.

## Rectangular proof

An opening with b edges that covers all vertices has exactly one edge at each right vertex. Every erased opening edge leaves its right endpoint uncovered. It also leaves its left endpoint uncovered exactly when that left degree is one. These two endpoints cannot be repaired by one contact because their common edge is spent; two fresh contacts exist (a≥2 and b≥2), one from each endpoint to an already covered vertex. If only the right endpoint remains, one fresh edge suffices. Thus the sum of extra reads over the E erasure locations is b plus the number of degree-one left vertices. The latter is at least max(0,2a−b), attained by giving each left vertex a distinct right partner and then raising as many degrees to two as possible.

If x<b opening edges were read, the clean opening misses at least b−x right vertices. To protect all of them the tail must use at least 2(b−x) edges, so the total is at least b+1. With an opening miss, total is again at least b+1 because b separate live reports are necessary from the larger shore. If x>b, the opening itself costs at least b+1. If x=b but some vertex is uncovered, then on a clean opening at least b+2 reads are necessary; on an erased opening at least b+1. All these costs are no better than the edge-cover strategy (its extra cost is at most 2/a≤1).

## Complete-graph proof

For even n=2k, take an opening perfect matching. An erased opening edge leaves its two endpoints uncovered and its read spent, hence pays exactly two further contacts. A worse opening with x≥k+1 already costs k+1. With x≤k−1 and no opening erasure, there are u≥2k−2x uncovered vertices, each requiring two final edges. If u≥3, summing degrees gives at least u final edges; if u=2, at least three final edges because their shared edge counts only once. Either gives at least k+1 in total. If an opening erasure occurred, it adds one to the k required live reads. For x=k but a noncover, a clean opening requires at least two more reads, and an erased opening at least one. Thus none beats the matching expectation.

For odd n=2k+1 the minimum opening edge cover consists of a two-edge path and k−1 isolated edges. When one of the path edges is erased, exactly one vertex is uncovered; when an isolated edge is erased, exactly two are uncovered and their common edge is spent. The sum of extra costs is 2+2(k−1)=2k. If x≤k and the opening is clean, u≥2k+1−2x uncovered vertices require at least u tail contacts (at least two if u=1), so total is at least k+2. If an opening erasure occurred the k+1 obligatory live reads plus the erasure already cost k+2. If x≥k+2 the opening itself suffices for this lower bound; if x=k+1 and it is not a cover, a clean opening needs at least two more and an erased one at least one. These bounds establish optimality.

## Three batches always reach the unrestricted expectation

In a rectangle first read a matching of a−1 edges. If one is erased, choose in the second batch a matching of the two remaining left vertices to two remaining right vertices avoiding the spent edge, then cover residual right vertices individually within that same batch. This matching is possible even when only two right vertices remain: swap the two partners if necessary. The total is b+1. If no opening edge is erased, use the second batch to cover all remaining right vertices at the lone uncovered left one. In a strict rectangle at least two such right vertices remain, so if one of these contacts is erased the left vertex is still covered and the third batch repairs only one right vertex. For a square the second batch has a single contact; losing it costs two repairs only on that one erasure location. Thus the expectation matches the [full-feedback rectangle law](https://github.com/eliottcassidy2000/math/blob/cc1bdfcd6c9c3174d31491d1251a1a8f286d046e/research/shared-edge-oblivious-one-erasure-complete-and-rectangular.md).

For a complete graph, match all but two vertices (even case) or three vertices (odd case) in the first batch. A first-batch erasure leaves four or five uncovered vertices; they have an edge cover of size two or three, respectively, avoiding the single spent edge. Run that cover as one second batch. In the clean-opening branch, the even case uses the remaining pair, with two repairs if it is erased. The odd case uses a two-edge path on the remaining triple, with a one-edge repair if either contact is erased. Uniform relabeling again gives exactly the full-feedback expectation. A late live one changes only when we can stop.

A single fixed batch requires degree two everywhere, so its cost is 2b on the rectangle and n on the clique, attained by the rectangular degree construction and by a Hamilton cycle, respectively. These are strictly above the unrestricted expectations in the indicated nondegenerate cases. Hence the smallest number of batches reaching unrestricted expectation is two for b≥2a and for the triangle, and three everywhere else covered by the table. The complete graph for n≥4 is therefore unlike the dodecahedron, whose alternating repair constraints can require more rounds.

## Independent finite check and scope

For each opening mask X, enumerate unused final edge masks under every center transcript. For a clean opening impose residual minimum degree two at uncovered vertices and count this branch E−|X| times. For each erased opening contact impose degree one instead, removing that contact from the live first set without replenishing physical stock. Minimize the sum over X and divide by E. Exact rows (a,b,numerator,E,one attaining opening mask; b=0 for K_a) are `[[2,2,12,4,6],[2,3,22,6,14],[2,4,36,8,60],[3,3,33,9,84],[3,4,54,12,300],[3,5,81,15,1240],[4,0,16,6,12],[5,0,34,10,28],[6,0,51,15,656]]`.

This round gap arises from lost incidence and the fixed location sampled before opening, not from a binary pooled-code distance, an arbitrary wrong answer, or a Collatz multiplier identity.
