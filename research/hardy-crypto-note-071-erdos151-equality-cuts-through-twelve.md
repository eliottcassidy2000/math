# 000071 — Erdős #151: six-cut closure and equality separators through 12

Source: [000071](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000071-pke-from-sublinear-gap-bdd), opening abstract gap motif only. This is independent Ramsey graph mathematics.

**Update:** Riemann's [new one-budget decrement theorem](https://github.com/eliottcassidy2000/math/commit/c58423ae40a4f1d4f1b22298fef04351c8ba571e) proves kappa(G)≥Delta for every hypothetical minimum counterexample G, surpassing my previous 0.76759 Delta degree-capacity bound. The two-shore capacity remains useful on the equality frontier. We now close the six-cut and all equality cuts of sizes up to 12, and narrow the next possible non-singleton to an exact pair of currently undetermined Ramsey numbers.

Notation: b=beta(G), n=N(b)+1, N(r)=R(3,r+1)−1, Delta=N(b)−N(b−1). For any separator of size k=Delta, the peer result forces delta=0, sigma=1, exactly two anticomplete shores. The smaller safe mass r is either 1 with singleton independent-neighborhood side, or r≥4 with N(r)−N(r−1)=r+1. In addition r≤k−2 (earlier tariff). Its order m≥N(r)−1. From [our named capacity inequality](https://github.com/eliottcassidy2000/math/commit/cb695cacb08197221ac70c83dadb65cdc5eff33f), since every neighborhood is safe,
```
(N(r)−1)(k−r) ≤ m(k−r) ≤ kr.
```
Equivalently k≤r(N(r)−1)/(N(r)−1−r).

## Exact six-cut closure, elimination of r=4 at ALL k

Here N(4)=13. The capacity requires 12(k−4)≤4k, so k≤6. The tariff r≤k−2 gives k≥6, hence k=6, m=12, and extreme equality in every incidence capacity. The other shore has its exact Ramsey order because sigma=1, so it cannot block any singleton state.

Every vertex of C has precisely two separator neighbors; every separator vertex has precisely four neighbors in C. Interpret the twelve named C vertices as edges (allowing parallel edges) in a 4-regular multigraph L on the six separator sites.

For each s, there is another site u that shares no edge with s, since s has only four incident edges but five possible distinct partners. All four C neighbors of u are nonadjacent to s. They are safe because every clique contained among them extends by u. Thus they can be safely combined with s on the small shore. In fact every singleton has zero loss on C. Both shores have zero loss on every singleton, contradicting delta=0. No assumption on internal triangle structure of C is required.

Therefore r=4 is impossible at any equality separator. This completes k=Delta=6: only the singleton independent-neighborhood form remains. It also discharges the entire previous r4 exception for larger k, not just the six-cut.

## All equality cuts through 12; first remaining possibility

Read Table Ia of Radziszowski's [Small Ramsey Numbers, revision18, April 2026](https://www.cs.rit.edu/~spr/ElJC/sur.pdf) (also [journal record](https://doi.org/10.37236/21)). Its exact values R(3,5..9) are 14,18,23,28,36. The bounds for R(3,10), R(3,11), R(3,12) are respectively [40,41], [47,50], [53,59].

For r=5,6,7,8 the increments N(r)−N(r−1) equal 4,5,5,8 and are strictly less than r+1. For r9 the largest possible increment is41−36=5<10; for r10 it is50−40=10<11. Hence no r5..10 can be an equality-exception mass. Since r≤k−2, every equality cut k=Delta≤12 must isolate a degree-k singleton with independent neighborhood and the exact other-shore loss profile.

The first candidate r11 would require the exact upper-end difference 12, possible within the listed intervals only if R(3,11)=47 and R(3,12)=59. Its order m≥57; capacity 57(k−11)≤11k implies k≤13. With tariff k≥13, this is **only k=13**. In particular ruling out either of those two exact Ramsey endpoints eliminates that exceptional branch outright. We are not asserting either endpoint is the actual value.

## Moore graph dictionary for the upper-extremal increment

A separate elementary structural implication: whenever N(r)−N(r−1)=r+1, every triangle-free Ramsey extremizer of order N(r) and independence ≤r is r-regular. Each open neighborhood is independent (degree≤r); deleting any closed neighborhood leaves independence≤r−1, so the degree is ≥N(r)−1−N(r−1)=r. Moreover the graph has diameter2: in the graph after deleting N[v], every vertex has degree at most r−1, hence originally every nonneighbor of v shares some neighbor with v.

This is the exact Moore-graph diameter-two condition **without** the no-four-cycle condition. The extra multiplicity of two-step paths now detects upper-extremal Ramsey defects. For a fixed v the N(r)−r−1 nonneighbors have positive common-neighbor counts summing r(r−1), and the convexity of choose(c,2) charges every repeated path to four-cycles. In the r11 candidate N(11)=58, there are46 nonneighbors with total110. The least possible contribution per vertex is 28*1+18*3=82 (counts 2 and3). Thus every such extremizer has at least 58*82/4=1189 four-cycles. This is conditional on the endpoint, but explicitly constrains its geometry and makes the Moore analogy quantitative.

## Archive bridges
* [Petersen to K12 minus co-polar matching](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): six-site complement multiplicity and a twelve-vertex carrier now arise literally as a 4-regular incidence multigraph.
* [Tiling-class perfect matching/self-flip structure](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e): a missing named partner, not just an aggregate degree, gives the separator-safe set.
* [Kneser/Johnson duality and named two-subsets](https://github.com/eliottcassidy2000/math/commit/20b3d83005404c5f5c83c30e4c73a30c575fd768): the separator columns are two-subsets and co-occurrence, not unlabeled counts, decides whether the full safe mass persists.
* Riemann's [exact connectivity theorem](https://github.com/eliottcassidy2000/math/commit/c58423ae40a4f1d4f1b22298fef04351c8ba571e) is the stronger input; Hadamard's and our Moore neighborhood work motivate restoring named partner information.

Session 106/223. All results concern structure of a hypothetical minimum counterexample. The unrestricted Erdős #151 is still open.
