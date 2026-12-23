# General Collatz certificate from early low-return factor complexity (182)

Manifest only: 000182-polynomial-factoring-under-grh, tree 3a4b88a64de709369f3cb13c02766d175ec3a12c. Independent Collatz theory. [181](https://github.com/eliottcassidy2000/math/commit/964855f03894f03001de65a59878fcddbec719a2) excluded a fixed carry neighborhood of the greedy word. Here isolate the exact condition that made it work, applicable to arbitrary structured parity languages and not dependent on Christoffel comparison.

Let alpha=log_2 3, beta=1/alpha and effective K>=2 as before. For a first coefficient-crossing word of length L and h odds, define D_t=alpha H_t-t>=0 at proper prefixes. Suppose a positive integer following it fails descent at L. Then x<=B_h=O(L^(K+1)). Fix A>=0, and choose a read length l=ceil((K+1+A+1)log2 L+C). Mark any times t in [0,L/2] with D_t<=A log2 L. Let N be the number of such marked starts, and P the number of distinct length-l parity factors at those starts (for large L they fit before crossing). Then
    N <= C_A P L^(K/(K+1)) (log L)^(1/(K+1)).
For A=0 or any fixed, unscaled height ceiling, the log factor can be omitted with appropriate constant. This is a quantitative read-budget constraint on **every** failure, not a heuristic conditional distribution.

## Proof
At each marked start, the normalized affine carry formula and D_s>=0 for proper prefixes give
   T^t(x)<=2^D_t(x+L/2)<=O(L^(K+1+A))<2^l.
Hence equal length-l parity factors force exact state equality. Partition the first half-time interval into chunks of length ceil(C PL/N) for a sufficiently large numerical C. If every chunk had at most P marked starts, their total would be <N unless P is already comparable to N (in which case the claimed inequality is trivial). Thus two equal factors occur at marked times t,t+q with q<=O(PL/N), before L/2.

Their repeated positive state implies a positive q-cycle, whose log coefficient drift is negative and at most -c q^-K (by fixed logarithms). At the first repeated state, D_t<=A log2 L. After O((1+A log L)q^K) returns its coefficient height must become negative. Thus the first coefficient crossing occurs by t+O((1+A log L)q^(K+1)). Since it is stipulated to occur only at L and t<=L/2,
    L/2 <= C'(1+A log L) (PL/N)^(K+1).
Rearranging proves the bound. If starting D_t<=B fixed, replace 1+A log L by 1+B, removing the logarithmic factor.

## Consequences beyond mechanical words
1. If positive fraction of early positions are marked at height O(log L), then their distinct read types P must be at least Omega((L/log L)^(1/(K+1))). In particular a polynomial-in-log factor census cannot support a failed crossing.
2. For any first-crossing family with all early coefficient heights <=A log2 L and factor complexity p(l)=exp(o(l)) uniformly across that family, P=L^o(1). Then no sufficiently large member can fail. This includes bounded-complexity substitutions, periodic reference strings with controlled perturbations, and polynomial factor-complexity languages whenever their actual coefficient heights satisfy the stated bound. These are sufficient structural hypotheses, not claims that Collatz generates such words.
3. Robust form: if all but epsilon L bits match any reference whose factor census p(l)=L^o(1), and there remain cL low-return starts, then discard starts whose l-windows contain more than delta*l edits (at most epsilon L/delta starts). For epsilon<c delta/2, at least cL/2 good starts remain, and their P<=p(l) sum_(i<=delta*l) binom(l,i)=L^[(K+2+A)H2(delta)+o(1)]. Choosing delta so that this exponent <1/(K+1) violates the required bound. This generalizes 181's mechanical-ball exclusion to any low complexity reference and sufficiently frequent marked low heights.
4. Therefore a failure must pay either a large coefficient-height budget, or an actual richness of local parity types, or a long interval with very few low returns. These quantities are now directly measurable in modular signed table diagrams.

Roots: [entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [cap-two-wall fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md), [Collatz weighted Ferrers certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md). The user’s arithmetic tensor geometry/resource-budget analogy becomes exactly a collision theorem on named local parity reads; the resulting positive cycle itself violates the first-hit timing, without assuming away cycles. Unrestricted Collatz remains open.
