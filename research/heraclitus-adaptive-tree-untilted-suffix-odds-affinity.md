# Adaptive tree reads: the untouched suffix and a finite-budget affinity bound

This extends [Kaczynski's adaptive sampling exponent](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md) and [Euler's untilted last edge](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md). The entire suffix below the deepest intersection with the previously read subtree is untilted, not only its last edge. In addition, the projective odds width gives a hard-budget affinity bound without division by the smallest channel entry.

Let K be any strictly positive binary row-stochastic matrix, the same on each edge of a rooted tree. Put
`c(M)=|(sqrt(M00 M11)-sqrt(M01 M10))/(sqrt(M00 M11)+sqrt(M01 M10))|`
for positive 2-by-2 M. Let rho=c(K). For a history h and next unread depth-n leaf v, let b(h,v) be the deepest LCA depth between v and any prior leaf (zero for no prior leaves). Define
```
e(h,v) = rho^b c(K^(n-b)).
```
Take rho^0=1. For a hard budget m put a_j=sqrt(1-e(h,v)^2) at its jth read; pad stopped histories with a_j=1. If L is any deterministic lower bound on the product of a_j over all possible transcripts, then
```
affinity(P_root=0,P_root=1) >= L,
TV(P_root=0,P_root=1) <= sqrt(1-L^2).
```
One may include the policy's independent random seed in the transcript if the lower bound is uniform in that seed. Hiding it does not worsen distinguishability.

In particular, e<=rho^n, and TV <= sqrt(1-(1-rho^(2n))^m). With a symmetric channel rho=|lambda|, this is exact for one read. One can replace the homogeneous suffix K^s by its ordered kernel product for heterogeneous positive binary channels, and rho^b by the product over the first b edges.

## Proof

Fix a history and coins. The named answers account for all conditioning; the policy adds no extra event after those answers are fixed. Summing observed side branches makes a positive unary likelihood at each path vertex. Factoring from the leaf toward the root makes each conditional edge the original edge times positive column factors followed by row normalization. Below the deepest observed fork there is no likelihood factor, so that entire suffix is exactly the original Markov chain. In particular it can be multiplied into *one* matrix before bounding, rather than charging an independent worst tilt for every edge.

For binary distributions write D for the absolute difference of their log odds, with endpoints interpreted by limits. The elementary binary projective contraction is
`tanh(D_after/4) <= c(M) tanh(D_before/4)`.
For completeness, positive row and column diagonal scalings reduce a positive 2-by-2 matrix to a symmetric one, possibly after a column swap; the magnitude c(M) is unchanged. Row scaling shifts the input log odds and column scaling shifts the output log odds, both preserving widths. The centered symmetric map is x -> 2 atanh(c tanh(x/2)) up to reflection. Its nonnegative derivative is even and decreases with |x|, so the largest image of an interval of width D is achieved by centering the interval at zero. The displayed bound follows by substitution. This is the finite-width binary version of the projective-metric argument of [Birkhoff](https://doi.org/10.1090/S0002-9947-1957-0087058-6). Apply it to the tilted prefix (diagonal scalings preserve c) and the single untilted suffix matrix, starting from two opposite root point masses. The conditional answer log odds width is at most 4 atanh(e).

For the two conditional answer laws P and Q, let [l,u] bound the likelihood ratio P/Q. Its Q mean is 1. The chord below the square-root function gives
`A(P,Q)>= (1+sqrt(lu))/(sqrt(l)+sqrt(u))`.
This expression is at least sech(log(u/l)/4), by setting x=(lu)^(1/4) and using x+1/x>=2. A binary answer has log(u/l)=D, so its conditional affinity is at least a_j. This bound is sharp for the centered pair of opposite biased coins.

For a fixed prefix h, normalize the two next-answer geometric-mean weights sqrt(P(bit|h) Q(bit|h)) by their sum. This defines a genuine probability walk on the transcript tree, whose expectation of the product of the conditional sums equals the full transcript affinity. Taking the minimum of the lower products therefore proves the stated adaptive bound. Cauchy–Schwarz on the difference of square roots times their sum gives TV<=sqrt(1-A^2). Iterating projective contraction on the suffix proves c(K^s)<=rho^s and gives the uniform formula.

## A named-leaf consequence

A numerical replay on the asymmetric depth-three binary tree below checked all 17,496 feasible (named history, unread leaf) pairs. For each root state the mass of a partial answer tape is computed bottom up, multiplying the two independent child likelihoods after applying K; the read probability is the mass ratio after adding that one label. No conditional log-odds width exceeded the bound (floating tolerance 10^-14). The proof above, rather than numerical tolerance, certifies the inequality.

An adaptive policy that always keeps new leaves in unused depth-k branches has b<=k-1. For a positive asymmetric channel, rho can exceed |lambda|, but c(K^s)=O_K(|lambda|^s). Indeed the two probabilities of 1 in K^s are pi(1-lambda^s) and pi+(1-pi)lambda^s, with stationary mass pi in (0,1); expand the defining ratio or apply the mean value theorem on a compact subinterval of (0,1). The geometric bound is then TV <= O_K(sqrt(m) rho^(k-1) |lambda|^(n-k+1)). If lambda=0 the rows coincide and there is no root information.

For K=((1/2,1/2),(1/4,3/4)), depth eight and b=2, the per-read e bound is about 0.00001972, versus rho^8 about 0.00002657 and c(K^8) about 0.00001717. More importantly, keeping b fixed while increasing n improves the exponential rate to |lambda|^n; charging every edge rho would miss that. The b bound needs named addresses, not simply the number or histogram of observed labels. As in the [digit-reversal window result](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md), prefixes are the relevant geometry, but here they control posterior odds before a query rather than the quadratic noise of a fixed bank. This does not bound how often an unconstrained optimal policy can manufacture favorable deep tilts. It also does not assert any joint independence among the answers.

### Sharpening after Shannon's simultaneous fork-budget result

[Shannon's marked-depth bound](https://github.com/eliottcassidy2000/math/blob/1cffd368e4758fbc6513088787073ced7862382e/research/shannon-asymmetric-broadcast-branch-witness-budget.md) compresses *every* interval between observed forks, not just the final suffix. Combined with the projective/affinity argument above, this gives a stronger transcript certificate: if the distinct observed fork depths strictly between 0 and n are t_1<...<t_r, adjoin t_0=0 and t_(r+1)=n, and replace e by
```
product_i c(K^(t_i-t_(i-1))).
```
Indeed, represent the conditional path as an unnormalized matrix product with a positive evidence diagonal *only* at each fork, and normalize at the end. Root evidence at depth zero just scales the two rows and has no effect on the conditional answer laws. Each unmarked interval is one actual power of K; the intervening evidence diagonals preserve log-odds width. The same adaptive affinity product therefore applies, uniformly in the observed bit values. This is a bound on the entire transcript and retains individual gap lengths; it is not merely a bound by the count of forks. For instance, an isolated fork at depth n-1 produces c(K^(n-1))c(K), not rho^n. The asymptotic exponent for that read is still |lambda|, even though the last shared prefix is almost the whole path. The missing step remains a lower bound on the probability or simultaneous feasibility of tilts that approach these interval bounds.
