# Fixed digit histograms mix through exp(c k/log k) by counting Fourier carry codes

The [fixed-histogram CRT argument](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md) uses adjacent 0↔1 swaps and gives relative uniformity up to exp(c√k) by bounding every nontrivial Fourier mode separately. The same swaps extend this to **exp(c k/log k)** once the *number* of slowly contracting modes is counted.

Fix b≥2, δ>0, a fixed suffix of any length, and an upper histogram on k positions with at least δk copies of both 0 and 1. As before choose uniformly among all permutations, allowing leading zero or removing a fixed leading position. Let m be coprime to b, g=gcd(m,b−1), M=m/g, and suppose M>1. Within the one forced coset mod g, for each residue modulo m the relative error compared with uniform is at most
```
(1 + B exp(−c floor((k−1)/L)))^(L−1) − 1,
L = ceil(log_b M)+2.
```
Here B,c>0 depend only on b,δ, and the estimate is useful when at least one complete block fits. In particular for m≤exp(c₀ k/log(k+2)) and c₀ small enough, the relative error is O_A(k^(−A)) for any fixed A>0 by taking c₀ small in terms of A. Outside the forced coset the mass is exactly zero.

## Proof

Work in the effective cyclic group of order M, by subtracting a fixed digit-sum residue and dividing by g. For a nontrivial character h, the adjacent swap phase at position i is
```
η_i = h ((b−1)/g) b^(i+suffix_length) / M mod 1.
```
The multiplier (b−1)/g is a unit modulo M. Call a phase bad if its distance from zero is at least ε=1/(2(b+1)). Among all the bad positions select disjoint adjacent pairs using one of the two parities and retain at most floor(δk/4) pairs. This leaves a constant multiple of the number of bad positions (for all k sufficiently large). As in the earlier reversible-swap argument, revealing each selected unordered pair leaves conditional probability bounded below in terms of δ for the pair to contain {0,1}; swapping such a pair contracts by at most cos(πε). Consequently the character magnitude is at most exp(−c₁ times the number of bad positions).

Use R=floor((k−1)/L) disjoint phase blocks of length L. Let r_j count bad phases in block j. By generalized Hölder, summing the character bound is at most
```
∏_j (Σ_(h≠0) exp(−c₁ R r_j(h)))^(1/R).
```
The block sums are identical: shifting the starting position permutes h by a power of b.

In a block take x_i in [−1/2,1/2) representing η_i. Its carry code records the integers a_i=b x_i−x_(i+1) for i=0,…,L−2. If both adjacent phases are good, a_i=0. Thus if a code has u nonzero symbols then r_j≥u/2. Each code determines x_0 up to an interval of length b^(−(L−1))<1/M, by expressing x_0 as a weighted sum of the a_i and the scaled terminal x_(L−1). Since x_0 lies on the 1/M lattice and is in bijection with h, there is at most one mode per code. The all-zero code belongs only to the trivial mode. There is a fixed number B of possible nonzero symbols. Therefore the block sum is at most (1+B exp(−c₁R/2))^(L−1)−1, proving the claimed relative Fourier error. The latter bound is O(L exp(−c₁R/2)) once that expression is small.

The proof keeps the *entire* upper digit histogram and the exact marked carry suffix. Thus it also enlarges the joint integer-carrier range for the twin wheel and two named radix roots. It does not estimate the prime-weighted pool, or establish the Hardy–Littlewood deficit bound. The archive bridge is to [marked Collatz carry seams](https://github.com/eliottcassidy2000/math/blob/8cb41a92cecd3243291b2d35c063eb4d7dc0f391/04-computation/experiments/fibonacci_two_copies_collatz_20260926_audit.py): the integer carry, not just a marginal digit count, certifies whether two phase reports can represent the same marked address.

## A genuine obstruction at every fixed power scale

Fix any positive integer t, put k=tL and m=b^L−1, and take the exact histogram with floor(k/3) ones and all other digits zero. Its relative densities meet the hypothesis for any fixed δ<1/3 once k is large. Nonetheless the first Fourier coefficient tends to a nonzero limit:
```
E exp(2πiN/m) → [ ∏_(j≥1)(2/3 + (1/3)exp(2πi/b^j)) ]^t.
```
Indeed b^L≡1 modulo m, and the phase weights in every block, in decreasing order, are b^(L−j)/(b^L−1). For any fixed J, the indicators of ones at the first J such addresses in each block converge jointly to independent Bernoulli(1/3) by the falling-factorial hypergeometric formula. The remaining total phase weight is O_b(t b^(−J)), uniformly in L. Let J tend to infinity; the infinite product is nonzero because the deviations from 1 are summable and no factor vanishes. A prescribed suffix merely rotates the phase labels (complete blocks each contain every phase once) and contributes a scalar phase, preserving the limiting magnitude.

The uniform law on the digit-sum coset has zero first Fourier coefficient once m>g, so the true distribution stays bounded away from it in total variation. Since m is of scale (b^k)^(1/t) for arbitrarily large fixed t, a modulus range of any fixed positive power is impossible **uniformly over all relatively prime moduli and all these dense histograms**. Repunit moduli need not be products of two prime powers, and this fixed biased histogram need not resemble the most frequent full-base histogram. The obstruction does not preclude a restricted power-modulus result for prime radices or a statement averaged over histograms.

## Total variation tends to one already at the sharp k/log k scale

The [resonant-orbit argument](https://github.com/eliottcassidy2000/math/blob/13f619c772f75e22d21c4127271648546246b512/research/hardy-littlewood-histogram-crt-nearly-exponential-range-sharp.md) proves chi-square divergence. The same family actually separates the laws in **total variation tending to one**. Let t=floor(c log L), for sufficiently small fixed c>0, and keep the biased histogram from above. For the L cyclic characters Z_j=exp(2πi b^j N/m), all means are the same by cyclic symmetry; write the common mean as μ_L. Choose a unit phase u so Re(u μ_L)=|μ_L| and define the real test T=Σ_j Re(u Z_j). Under uniform on the forced coset, its mean is zero and variance at most L, by orthogonality of the L distinct effective nontrivial characters (apply the second moment to their complex sum).

Under the histogram law, take J=ceil(4 log_b L). Each Z_j can be truncated to a test depending only on the tJ digit labels in the J largest phase positions of each rotated cycle; its uniform pointwise error is O_b(t b^(−J)). A single truncated mean can be compared with independent Bernoulli draws of density floor(k/3)/k at error O((tJ)^2/k). The independent product has magnitude ≥exp(−C_b t), since for these densities the factors stay uniformly away from zero and the sum of squared phase distances per block is bounded. It follows that |μ_L|≥(1/2)exp(−C_b t) for c small.

Two rotated tests with disjoint J-windows depend on disjoint sets of digit labels. Compare their joint sample to independent samples by coupling draws without replacement to draws with replacement from the k labelled positions; the probability of any repeat in at most 2tJ draws is O((tJ)^2/k). Their true covariance is therefore O((tJ)^2/k + t b^(−J)). For any one rotation only O(J) other rotations overlap, with covariance at most a constant each. Thus
```
Var_hist(T) = O_b(L J + L²[(tJ)^2/k + t b^(−J)])
            = O_b(L log³ L).
```
The histogram mean is L|μ_L|. For c small its square grows faster than L log³ L. Chebyshev shows that the event T≥L|μ_L|/2 has probability tending to 1 under the exact histogram and to 0 under uniform. This proves the total-variation claim already when log m is comparable to k/log k, with a sufficiently large constant. It still concerns a biased exact histogram and repunit moduli rather than the prime-weighted pool.
