# Asymmetric broadcast: every clean run can be collapsed before tilting

Fix a positive homogeneous binary broadcast channel K with p=P(1|0), q=P(0|1), lambda=1-p-q in (0,1). Read distinct named leaves at depth n, possibly adaptively. Fix a feasible history and its designated next leaf. Mark a proper interior vertex of its root-to-leaf path exactly when an earlier read lies in a side subtree at that vertex. Ignore a mark at the root, since root-conditioned likelihood comparisons cancel its factor. Let the b marked depths cut the path into lengths L_1,...,L_b and final length L_0.

**Conditional leaf TV between the two root values is at most**
```
lambda^L_0 times product over i=1,...,b of rho(K^L_i).
```
Here rho(A) is the maximal binary total-variation contraction under a positive column tilt and row normalization, as in [Euler's one-edge analysis](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md). In particular, with pi=p/(p+q), C=1/(4pi(1-pi)),
```
TV <= lambda^n C^b.
```
One can also take the minimum of this and the earlier lambda*rho(K)^(n-1).

**Proof.** A fixed feasible adaptive history puts constraints only on the named earlier leaf labels. On the path of the next leaf, the evidence law factors into one likelihood per marked vertex. Across a run with no interior marks, sum out the intermediate path states *first*. This gives K^L followed by a single positive tilt at the lower endpoint, incorporating all evidence at and below that endpoint. The final run has no evidence at or below it and its transition is exactly K^L_0. Multiplication of binary TV contractions gives the displayed product. For K^L, put t=lambda^L and h=pi(1-pi). Its off-diagonal product is h(1-t)^2 and its diagonal product is t+h(1-t)^2. Taking the difference of the two square roots over their sum gives
```
rho(K^L)/lambda^L = 1/(sqrt(t+h(1-t)^2)+sqrt(h)(1-t))^2 <= 1/(4h).
```
The inequality follows by squaring sqrt(t+h(1-t)^2) >= sqrt(h)(1+t), equivalent to t(1-4h)>=0. Distinct marks require distinct prior leaves: each off-path witness has one and only one first divergence from the next leaf's path. In particular b<=m-1 before read m.

**Consequences.** If p=q the factor C is one and this reduces to the known symmetric estimate. Otherwise suppose a history raises the next-read TV from lambda^n to c times rho(K)^n, with fixed c>0. It must have at least
```
[n log(rho(K)/lambda) + log(c)] / log(C)
```
distinct marked levels, and at least that many prior reads in the corresponding side subtrees. In particular, for a policy of o(n) reads the one-read exponent stays lambda even on its best history. With arbitrary m the same Bernoulli KL step as [Paley's bound](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md) bounds the total information by a constant times the expected sum over the actual histories of the squares of the run-product bound. This does not determine the asymmetric sampling exponent: witness placement is necessary, and neither their labels nor the required likelihood ratios are guaranteed.
