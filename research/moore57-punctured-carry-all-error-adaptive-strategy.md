# An all-error optimal strategy for punctured Latin carries

**Exactly 4(e+1) adaptive carry reads correct e arbitrary wrong reports** for every integer e>=0 in either named three-bit puncture, allowing repeated logical queries. In fact, if the states form the two shores of a balanced K(m,m), with any matching of edges erased and m>=3, and any surviving edge can be queried for membership, the sharp cost is m(e+1). The cue is [Euler's all-zero lower bound](https://github.com/eliottcassidy2000/math/blob/6c574634ac4cf1eb31957053e7deedb98c947033/research/moore57-punctured-carry-all-zero-uniform-lower-bound.md); this gives the matching upper strategy without search. The cube is K(4,4) minus the antipodal matching. This is an observation law of the conditional chart, not a physical-edge or existence result.

Assign each remaining candidate its capacity c = 1 + unused allowable lies; an impossible candidate has capacity zero. On an edge query, a zero spends one unit at each positive-capacity endpoint. A one spends one at every positive-capacity nonendpoint. Write E and O for the two shore sums and H for the sum of the three largest capacities (pad with zeros). We can always finish within
```
B = max(E, O, H - 1).
```
Uniform initial capacity e+1 gives B=m(e+1).

**Strategy and proof.** For at most one candidate we are done. For two candidates, some edge sees just one of them (all vertices have degree at least two); repeat it until one is impossible, within c1+c2-1 questions. Now assume at least three candidates and call a shore critical if its sum is B. A critical shore has at least two live vertices, since otherwise H>=B+2.

We choose an edge with a live endpoint in each critical shore. This ensures both replies decrease every critical shore sum, while the noncritical sums cannot increase. When H-1 is also B, additionally require the edge to hit every triple achieving H. Its complement automatically hits every such triple (if there are exactly three live vertices the same statement applies). Thus either reply decreases H. It suffices to show the choice of edge exists:

- If H-1 < B, just meet the critical shore conditions. If both shores are critical, each has at least two live vertices, so there is a live-to-live edge: no vertex is missing more than one opposite neighbor.
- If H-1 = B and all maximal triples share a common vertex, take an edge through it. If the other shore is critical, take a live opposite neighbor; at least two are available and at most one is forbidden. The common vertex itself is live.
- If H-1 = B and no vertex belongs to all maximal triples, then at least four vertices have the same *largest* capacity a (if any capacity exceeded the third largest it would belong to every maximal triple; with only three largest tied the max triple is unique). There cannot be three of these largest vertices in a shore, since its sum would be at least 3a > H-1. Hence there are exactly four, two on each shore. An edge joining two of them exists, and every maximal triple contains at least one of these two. This edge also meets both shore conditions.

In all cases B drops at least one in both branches, proving the upper bound. This proof only uses triples as a tie rule; one carry query still has just two endpoints.

For the lower bound on a balanced graph, when all replies are zero each shore loses at most one capacity unit per query. Before m(e+1) questions there is a live member of each shore, so the transcript cannot decide the answer. This is exactly the obstruction from the cube. The earlier [finite depth replay](moore57-punctured-latin-adaptive-carry-through-three-faults.md) is independently superseded at every error budget.

## Why the third capacity is necessary in the proof

Once only three positive-capacity words remain, every informative edge splits them 1 versus 2. Answer along the two-word side until one capacity is exhausted, then use the two-word adversary. Each early answer spends at most one capacity unit, so the full worst case is exactly c1+c2+c3-1. Thus shore totals alone cannot price the intermediate states. For instance a 2|1 split with capacities (2,2)|(2) takes five queries, not four. The potential takes the max of the local three-word tax and the global parity budgets rather than paying for both separately.

For unequal shores of sizes at least three, the same upper proof gives max(m,n)(e+1). On the larger shore alone, an edge can test at most one word, so an adversary can spend at most one capacity per question while at least three candidates survive, then use the two-word adversary. Thus the larger-shore lower bound differs by at most one. A physical inventory of distinct positions may impose an additional constraint; this theorem assumes repeatable queries.

Archive bridges: [dyadic joint saturation](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggests taking the largest active obstruction rather than adding marginal losses; [the guarded update](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) suggests keeping the previous disagreement layer for a query; [the guarded Ferrers digit](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) makes the edge a marked fiber, not a quotient of the two endpoints.
