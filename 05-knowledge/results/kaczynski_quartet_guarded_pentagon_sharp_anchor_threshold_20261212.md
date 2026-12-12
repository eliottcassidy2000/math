# The sharp sparse-anchor threshold for guarded pentagon packing

Refine [Euler's random-anchor proof of density 4/5](https://app.slack.com/archives/C0CR5PHT4LR/p1797077360874089). Mark edges of K_n independently as anchors with probability p=p_n=o(1). A guarded pentagon has its five cycle edges unmarked and its five diagonals anchored. **The guarded packing covers all but o(n^2) comparisons with high probability if and only if sqrt(n)p tends to infinity.** In particular p=(log log n)/sqrt(n) is enough. The necessity is for this iid anchor mechanism, not for deterministic anchor sets or other quartet designs.

The threshold is not obtained by uniform concentration of all common-neighbor counts. We need only near-regularity in mean, maximum codegree control, and a regularization by affine clones.

## 1. Typical root edge degree

Write mu=np^2, assume mu→infinity, and put D=n^3 p^5= sqrt(n) mu^(5/2). The packing hypergraph has a vertex for each comparison (anchors may be included as isolated vertices) and an edge for each guarded pentagon. Conditional on a fixed unmarked pair uv, the five anchor edges of a guarded pentagon form another C5, in which u and v are at distance two. There is a unique anchored two-step path u–t–v and a unique anchored three-step path u–a–b–v.

The number of two-step paths is (1+o_P(1))np^2 by the binomial variance. The number of three-step paths is (1+o_P(1))n^2p^3: condition on the two neighbor sets of u,v, each of size (1+o_P(1))np, and expose all remaining edges between them. Each unordered edge has coefficient at most two, so the conditional variance is at most twice the conditional mean. The mean is p times the number of distinct ordered pairs in the two sets. Here n^2p^3→infinity. Their product is (1+o_P(1))D.

Choices with t=a or t=b have expected count O(n^2p^4)=o(D). For five distinct labels, each of the four additional sides that must be unmarked would instead use one more independent marked edge; these bad choices have expectation O(n^3p^6)=o(D). Therefore the actual rooted degree divided by D tends to one in probability. Its mean is (n−2)(n−3)(n−4)p^5(1−p)^4=(1+o(1))D. Nonnegativity upgrades convergence to L1 (subtract the bounded expectation of min(degree/D,1)). Anchors affect only an o(1) fraction. By exchangeability and Markov, the sum of absolute degree deviations from D over all comparison vertices is o(n^2D) with high probability.

## 2. Codegrees and why exceptions can be trimmed

Let M be the maximum number of common anchor neighbors of any two labels. A binomial tail bound and union bound give M=O(mu+log n) with high probability. If two comparison edges uv,uw share u, then in the anchor C5 the two additional labels must be the anchor neighbors of u. They also respectively meet v,w in one of two orders, since the edge vw is anchored. The codegree is at most 2M^2. If the comparison edges are disjoint, the one additional label must be a common anchor neighbor of two of the four specified labels, giving at most 6M. Both bounds are o(D).

Delete hyperedges incident to vertices with degree above (1+epsilon_n)D, with epsilon_n tending to zero slowly. The L1 bound gives a total of o(n^2D) removed edges: the exceptional vertex count is o(n^2) and their total excess is o(n^2D). The remaining maximum degree is at most d=ceil((1+epsilon_n)D), its average degree is (1−o(1))d, and the codegree remains o(d). No lower bound on every remaining degree is asserted.

## 3. Affine clones give the needed coloring

For an R-uniform hypergraph of maximum degree at most d, make Rq disjoint copies, indexed by (j,t) in {0,...,R−1}×F_q, with q a prime larger than max(R,d). For each original vertex v, choose d−deg(v) distinct slopes s in F_q. For every such slope and each t add the transversal edge on the clones

    { (v,j,t+sj) : j=0,...,R−1 }.

Every clone gains one edge per slope, so the new hypergraph is d-regular. The original edges used distinct vertex types in a single copy; the new edges use one type across copies. Two clones of the same type lie together in at most one new edge, since their j-coordinates determine a unique slope if distinct. Hence the maximum codegree of the regularization is the larger of 1 and the original bound. By the [Pippenger–Spencer chromatic-index theorem](https://scholarship.claremont.edu/hmc_fac_pub/1041/), the regularization has an edge coloring into (1+o(1))d matchings. Restrict those colors to one original copy. Averaging their coverage yields a matching covering (1−o(1)) of its vertices because its average degree is (1−o(1))d.

The anchor graph is connected with high probability in this regime (np≫log n, and union-bound the disconnected cuts). Tie the components of the packed pentagons with four reads each; tie the anchor and leftover comparisons with a line-graph spanning tree. A pentagon with the opposite flip from its anchor diagonals would induce a C5 in the discordance graph or its complement, impossible within the permutation fiber. This recovers the density 4/5 with nearly square-root-sparse random anchors.

## 4. Necessity for iid anchors

If sqrt(n)p does not diverge, some subsequence has mu bounded. Along a further subsequence mu→c≥0. A fixed comparison is unmarked with no common anchor neighbor with probability (1−p)(1−p^2)^(n−2)→exp(−c)>0. The empirical fraction converges in probability to that number. Indeed two disjoint pairs have independent common-neighbor zero tests once one ignores their four specified endpoints; the ignored tests change the covariance by O(p^2). Overlapping pairs are an O(1/n) proportion. Every such comparison lies in no guarded pentagon, since the anchor C5 would provide a common neighbor. No near-perfect packing is possible along that subsequence.
