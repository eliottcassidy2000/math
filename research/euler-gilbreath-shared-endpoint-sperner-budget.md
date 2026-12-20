# The two outer sites share one sharp Gilbreath cap budget

Let a depth-n absolute-difference cone have base in [0,M], endpoints x_L,x_R and apex X. Write q(x)=min(x,M−x), N=n−1 and B=binom(N,floor(N/2)). Then

**q(x_L)+q(x_R) ≤ B(M−X).**

This is sharp, not the factor 2B from applying the separate [site bounds](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) twice. The [Newton example](https://github.com/eliottcassidy2000/math/blob/8bb218b3c4b21f9297601d13d68c4ef773ff0ff5/research/shannon-gilbreath-near-cap-binomial-instability.md) has endpoint distances 0,M/2 and deficit M/(2B). At depth one the claim is just q(x)+q(y)≤(M−x)+y for x≥y. The argument below is for n≥2.

## Shared permutation proof

Use the nonnegative per-loss coefficients of the [reverse Sperner ledger](https://github.com/eliottcassidy2000/math/blob/2ea807ad92387b0bc89624bccbc026c3aae1d915/research/gilbreath-real-cap-sharp-sperner-stability.md). At a reverse prefix, e and s count the right-side expansions E and stays S. On the left they exchange roles. Before a specified loss r is injected, an S contributes binom(N−s−1,e−1) to the right. An E contributes binom(N−e−1,s−1) to the left. At loss r<n itself, an E injects binom(N−s,e) on the right, or an S injects binom(N−e,s) on the left. There is no subsequent contribution of this loss. Invalid binomials are zero.

Use one uniform permutation matrix on N labels and grow an e-row, s-column upper-left rectangle. An S adds one column. Its normalized right coefficient, divided by binom(N,e), is the probability that the first e rows avoid the first s columns but hit the next column. This is precisely the probability of a first point entering at this step. Symmetrically, an E adds one row and its left coefficient divided by binom(N,s) is the probability of the first hit by that row. All these first hits are disjoint in the same probability space. At the terminal injection, the normalized coefficient on the appropriate side is the probability the rectangle is still empty. Thus the sum of unnormalized coefficients is at most B. At the final marked deficit there is no terminal injection; the probabilities of its first hits still sum to at most one. A step would leave the N-label square only if it attempts to add a row after N rows or a column after N columns; its first-hit coefficient is zero in either case. If the final mark is an endpoint, its own coefficient is 1, and the opposite endpoint has coefficient zero for that loss because one move type never occurred. This handles the endpoint represented by the mark, rather than a side list.

The marked losses telescope to M−X, proving the joint bound. The same B works for two sites on opposite sides of the final mark by monotonicity of each side's outer-boundary ledger. This concerns synthetic capped real cones; there is no prime-2 wall claim.

## Exact early stopping for both endpoints

The probability argument bounds the unread portion by B times the probability that the current rectangle is empty. An exact grid recursion is stronger. Let V(e,s) be the best additional coefficient for a single not-yet-injected loss, starting at a prefix state e+s≤N. Take the maximum of
```
binom(N−s,e)                          inject on the next E
binom(N−e,s)                          inject on the next S
binom(N−e−1,s−1) + V(e+1,s)          continue through E
binom(N−s−1,e−1) + V(e,s+1)          continue through S
```
and omit the continuation terms at e+s=N. These are the exhaustive options of the ledger. The last-step final-deficit case cannot beat injection: when e+s=N, each terminal injection coefficient is 1, and the only remaining step can contribute at most 1 to the final deficit. If that step leaves the mark at an endpoint, its direct credit is likewise 1 and does not combine with a first hit. A single grid precomputation then allows constant work per observed turn. Accumulate the left and right first-hit coefficients from the observed prefix. The best future loss is this accumulated sum plus V(e,s); the best past loss is tracked separately by its terminal injection value. This is exact for the ledger, not an assertion of prescribed real-cone realizability. Direct suffix-sum replay of both sides agreed on all 2,035 prefixes at depths 2–10.

This is an instance of the [marked root observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) and [first-hit boundary](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) idea: the two ledgers must use the same named comparison before the labels are forgotten. The earlier [one-side prefix formula](https://github.com/eliottcassidy2000/math/blob/45eba659bb08a6676649bc023cbb9d6441604527/research/euler-gilbreath-sharp-early-turn-prefix-budget.md) does not encode this overlap.
