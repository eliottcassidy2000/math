# Exact finite one-entry couplings are maximum-weight involutions on the binary tile cube

This gives a finite complement to the [adaptive exponential budget curve](https://github.com/eliottcassidy2000/math/commit/e7d6b92583d41a5b545677abc711b5f32b840d41) and the [unrestricted whole-tile quantile benchmark](https://app.slack.com/archives/C0CR5PHT4LR/p1796944060924999).

Let \(X,Y\) be uniform binary tiles, each of N possible states. Fix any real score D on the tiles. The coupling may depend on the input tile, but **at most one entry can change per outcome**, and the probability of a change is at most p. No independent-fresh-draw condition is imposed. Give an edge xy of the tile hypercube weight \(w_{xy}=(D(x)-D(y))^2\). If \(H_k\) is the maximum total weight of a matching of size **at most** k, and \(\widehat H\) is linear interpolation between the integer H values, then the exact optimum is
\[
\min\operatorname{Cov}(D(X),D(Y))
=\operatorname{Var}(D)-\frac1N\widehat H(Np/2).
\]
In particular at integer budget height Np/2 there is always an optimum given by **one deterministic measure-preserving involution**. For general p there is an optimum mixing just two of those involutions. This works for any score, not only a Ferrers rank statistic.

## From couplings to bipartite matching, with no approximation

Symmetrize the coupling matrix: marginals, cost and covariance are unchanged. For each cube edge assign \(z_{xy}=N\Pr(X=x,Y=y)=N\Pr(X=y,Y=x)\). Nonnegativity of the stationary probability is exactly \(\sum_{y\sim x}z_{xy}\le1\); the diagonal receives the residual. The total change probability is \(2\sum z/N\). Since the marginals match,
\[
\operatorname{Var}(D)-\operatorname{Cov}(D(X),D(Y))
=\frac1N\sum_{xy}w_{xy}z_{xy}.
\]
The binary cube is bipartite by parity. Its fractional matching polytope is integral, by the usual edge-capacity flow model. The same holds with an exact integer cardinality, by fixing the source-to-sink flow. Therefore the exact-cardinality optimal weights form a concave discrete sequence: average optimal integral flows at k−1 and k+1, then use integrality at k. Taking the maximum up to each k flattens that sequence after its maximum, maintaining concavity. A fractional matching is a convex combination of integral matchings; concavity bounds its weight by \(\widehat H\) at its expected cardinality. Conversely, the adjacent optimizing matchings attain that bound by mixing, and each matching swaps its endpoints and fixes the other tiles. This proves the formula.

If a coordinate has more than two symbols, the same flow formulation for a directed bipartite input/output transportation problem still gives a mixture of uniform-preserving permutations, but the undirected adjacency graph is no longer bipartite and the involution statement does not follow by this argument.

## The exact finite gap is already visible at three sites

For the binary marked seam statistic, take \(D=2^n(\mathbb E_L|\ker(I+U+L)|-1)\), with L uniform strict lower. At n=3 the eight scores are \(0,4,4,4,4,4,4,8\); the extreme scores occur at opposite corners of the three-dimensional cube. The one-entry matching weights at budgets k=0,…,4 are **0,16,32,32,32**. The unrestricted change-allowed whole-tile weights are **0,64,64,64,64**. Thus, at p=1/4, the exact one-entry covariance reduction is 2 units on this scale, while a whole-tile swap at the same change probability reduces it by 8 units. The sharp agreement to leading order in the rare-event asymptotic does not imply finite equality.

If instead the budget p is the *mean number of changed entries* with no hard one-entry cap, the finite right derivative of covariance loss at p=0 is
\[
\frac12\max_{x\ne y}\frac{(D(x)-D(y))^2}{d_H(x,y)}.
\]
The bound follows per changed pair; at sufficiently small p, randomize one maximally efficient transposition to attain it. At n=3 the opposite corners give 32/3 per mean changed entry, versus 8 under the hard one-entry cap. This example separates all three notions: whole-tile change probability, mean Hamming cost, and the hard cap of one edit.

The replay computes all exact-cardinality maximum weights by successive shortest augmenting paths through n=5, comparing them with opposite-quantile pair weights on the same integer score scale. The global asymptotic question of the bounded-order gap between one-entry and unrestricted couplings remains separate.


## One truly fresh binary draw costs exactly a factor of two in covariance loss

There is an exact finite distinction between the involution and an independent fresh draw when one may **attempt at most one refresh per tile**. Charge an attempt even if the fresh bit happens to equal the old bit. For a budget p on mean attempts, the optimal covariance under a uniform output marginal is
\[
\operatorname{Cov}_{\rm fresh,1}(p)
=\tfrac12\operatorname{Var}(D)+\tfrac12\operatorname{Cov}_{\rm edit,1}(p)
=\operatorname{Var}(D)-\frac1{2N}\widehat H(Np/2).
\]
This is an exact finite identity for any score on the binary tile cube. At the level of transition kernels, write \(R(x,y)\) for the probability of choosing the coordinate on the edge from x to y, before any draw. Then the actual transition probability on that edge is \(R(x,y)/2\), and total attempts at x are \(\sum_yR(x,y)\le1\). Symmetrizing preserves the marginal and budget, and the attempt kernel becomes the earlier fractional matching polytope. Conversely, a matching chooses its one-dimensional coordinate fiber at both endpoints, then draws a new fair bit on it; the fiber is uniform before and after. Mixing two matchings again realizes the optimum. This is a coupling/refresh statement, not a bound on the number of data queries needed to identify the coordinate.

In particular, in the binary exponential regime with mean attempted budget \(p=Q^{-\beta n+o(n)}\), the optimal limiting correlation with **one attempt at most** is \((1+\beta)/2\), using [the sharp one-entry edit asymptotic](https://app.slack.com/archives/C0CR5PHT4LR/p1796944085891669). If one instead wants the bounded-order octave correction, [the clean single-entry transposition matches the scalar benchmark](https://app.slack.com/archives/C0CR5PHT4LR/p1796944206971469); the exact finite identity above transfers that correction by the same average with the variance. This does not settle independent resampling when a rare tile may receive multiple simultaneous fresh draws; that is precisely how the adaptive construction escapes the factor of two. If cost charges only actual changes instead of attempts, replace p by 2p on the right-hand edit budget (valid for fresh-attempt budgets ≤1).

For the n=3 example at mean budget p=1/4, the one-entry edit reduces score covariance by 2, a single independent fresh draw reduces it by 1, an unrestricted Hamming-budget edit reduces it by 8/3, and an unrestricted whole-tile edit charged per changed tile reduces it by 8. The competing budget conventions already have four different answers on eight tiles.
