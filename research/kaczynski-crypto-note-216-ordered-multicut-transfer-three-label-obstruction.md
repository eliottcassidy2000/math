# Ordered multi-cut transfer on cubic covers, and the exact obstruction to an unordered three-label transfer

2026-12-23. Proof-level reading of [crypto-notes 000216 cubic-bisection-tree-bound](https://github.com/anthropics/crypto-notes/tree/main/notes/000216-cubic-bisection-tree-bound) (mathematical sections abstract,intro,tree,trade,design,transfer,rule,stars,open; numerical/Lean code not run). Its reported cubic bisection bound is 0.1202N for sufficiently large N, from a local tree rule, common-quantile transfer one covering fiber at a time, then rebalancing. The detailed min-sum rule retains two real seam variables per edge, with Gaussian smoothing and monotone downward rounding. The note also distinguishes favorable small-cut transfer from impossible large-cut transfer on K4.

Below is a generalization of the mathematical fiber transfer, not a new numerical bisection constant or a cryptographic construction.

## Ordered multicut transfer

Let G be a finite d-regular multigraph, with universal cover the d-regular tree (treat components independently). Suppose a local equivariant rule of radius R on the tree assigns labels 1,...,k, from independent randomness at vertices/arcs. For each threshold j<k, let p_j=Pr(label<=j) and nu_j=Pr(an edge has labels on opposite sides of threshold j).

Then G admits an actual labelled random process, still of radius R in independent randomness on G's vertex fibers (assign outgoing arcs to their origin), with the SAME p_j at each vertex and threshold cut probability <=nu_j simultaneously for every edge and every j. The whole one-vertex label distribution is retained.

Proof: replace the private randomness on the lifts of one vertex w of G, conditioning on all other private randomness and previously introduced shared uniforms. For each tree vertex v, its conditional label distribution has cumulative probabilities F_v(j). Give the entire fiber a single independent uniform U_w and set the new label at v by its inverse cumulative distribution. For any j, the event label<=j becomes U_w<=F_v(j). Two neighbors now disagree at this threshold with conditional probability |F_u(j)−F_v(j)|, which is the smallest possible given the two old marginals. This holds for every threshold j at once, and therefore each threshold disagreement probability cannot increase in this trade. The same marginal-preservation/locality/deck-equivariance argument as the binary source lemma applies: a vertex that did not depend on this fiber has degenerate conditional distribution, hence is unchanged. After sequentially trading all finite base vertices, the labels of every pair of lifts of one vertex agree, so the process descends to G. Its label at v depends only on shared uniforms of fibers within distance R, and distances >2R imply independence.

This also preserves every nonnegative WEIGHTED threshold cut cost, since
  c(a,b)=sum_j lambda_j 1[(a<=j)!=(b<=j)]
for lambda_j>=0. More generally, common inverse-CDF coupling minimizes any cost with the Monge inequality on ordered labels, by uncrossing split mass, so all convex functions of signed label differences (or convex nondecreasing distance functions) have an analogous pairwise expectation transfer. The key scope is ordered labels, not arbitrary equality disagreement.

## Simultaneous exact balancing without resampling

Prescribe exact cumulative class sizes n_j (nondecreasing integers, n_k=N). Given one sample of graph labels, sort vertices by label with any fixed tie order and assign the new labels according to these cumulative ranks. The new prefix sets are simultaneously nested and the symmetric difference from the old prefix at j is exactly |S_j−n_j|, where S_j counts old labels <=j.

Changing one vertex of a prefix can alter its edge boundary by at most d. Hence the new exact-size prefix cut is at most the old cut plus d|S_j−n_j|. Put
  Q_R=1+d sum_{a=0}^{2R−1}(d−1)^a,
a bound for the number of vertices within distance 2R. Since covariance of two indicators is at most 1/4 and distant vertices are independent,
  Var(S_j)<=N Q_R/4,
  E|S_j−n_j|<=|Np_j−n_j|+sqrt(N Q_R)/2.
Consequently for any weights lambda_j>=0 some simultaneous exact nested partition has
  sum_j lambda_j |cut(prefix_j)|
  <= sum_j lambda_j [ |E(G)| nu_j + d|Np_j−n_j| + (d/2)sqrt(N Q_R) ].
No independent rebalancing of each threshold is needed. The whole finite-profile error is explicit. A binary bisection is k=2; the result replaces it by an entire ordered hierarchy of cut sizes. It bounds the weighted sum, not the existence of one sample attaining every individual expectation simultaneously without reweighting.

## Why unordered labels cannot preserve pairwise disagreement this way

Already with three label values a,b,c and three local distributions uniform on {a,b}, {b,c}, {c,a}, a hypothetical common coupling that minimized ordinary disagreement for every pair would have to agree for each pair with probability 1/2 (at its one shared label). The three pair-agreement events are disjoint: simultaneous agreement would give a label in all three supports. Their probabilities would sum to 3/2>1, impossible.

In any common coupling, the sum of the three ordinary disagreement probabilities is therefore at least 2, versus the sum 3/2 of their independent optima; at least one pair pays a factor >=4/3. This is sharp for this witness: choose one of the three pair-agreement events uniformly and, conditional on it, choose the unmatched variable's two allowed labels with equal probability. Each marginal is uniform on its required two labels, each pair agrees with probability 1/3, and every pair disagreement is 2/3.

Thus the binary-to-ternary transition is not an accident of tree shape: the ordered prefix metric retains a universally jointly attainable family of optimal couplings, while three-way categorical equality already imposes a genuine global compatibility obstruction. A formulation using ordinary color disagreement, such as a direct transfer for proper graph colorings, cannot just reuse the binary proof.

## Connections to the archive

- The old spectrum from discrete to indiscrete topologies becomes a nested family of ordered cuts that can be transported and rebalanced together. No separate choice of local representative at each level.
- The prior quadratic moment comparison on tournament edges is the same source idea in its linear Gaussian special case: fiber weights combine by norm, not by sum, preserving variance and expanding covariance via Cauchy–Schwarz. Here the more general quantile transform preserves a whole marginal measure.
- The Fano complete-bank parity query result (1554a16ed089f799dc174a940dab1288d7c7d10b) gave a different resource obstruction for three named outputs. Here a categorical three-label obstruction comes from incompatible pairwise optimal couplings, not rank. The distinction matters when transporting a fixed marked chart versus averaging unrelated neighbors.
- The original K4 cubic-tree universal cover explicitly shows why transfer toward maximizing disagreements cannot hold; this is consistent with the 3-to-5 Petersen/Moore transition. Neither this extension nor the source rule solves Hadwiger–Nelson or the degree-57 Moore problem.
