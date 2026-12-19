# Conditioning is essential: two unguarded holes retain complex roots forever

[Cauchy's high wheel](https://github.com/eliottcassidy2000/math/blob/9160022dba546bdd846ed59cb0ddb16c4dd32030/research/cauchy-gilbreath-high-wheel-poisson-binomial.md) has an exact Poisson-binomial count after fixing the low-wheel state. [Euler's first-order tie](https://github.com/eliottcassidy2000/math/blob/3b0cb05e5f2b2a7bd725345dc4d99744a495d34c/research/euler-wheel-first-order-tie-248.md) gives a minimal obstruction to dropping that conditioning. Mark 0 and put holes at offsets 2 and 8. At **every finite cutoff B≥3**, the number of unguarded holes in a uniform mark-safe CRT phase is **not** Poisson-binomial.

At 2 the two holes both survive, since the only safe start residue is odd. At 3 either both survive or both are guarded with equal probability: their residues coincide. A prime p≥5 sees all three offsets as distinct, since the differences are 2, 8 and 6; among p−1 safe start residues each hole has one killing residue and the two killing residues differ. Let s=s_B be either marginal survival probability and t=t_B the joint survival probability. CRT gives the exact ratio
```
t/s² = 2 ∏_(5≤p≤B)(1 − 1/(p−2)²).
```
Even replacing the prime-indexed product by all integers n≥3 gives a positive uniform margin: the product over n≥3 of (1−1/n²) is 2/3, by telescoping. Thus t/s²≥4/3 for every finite B. The pgf is
```
P_B(z) = 1 + 2s(z−1) + t(z−1)².
```
Its discriminant is 4(s²−t)<0. A sum of independent Bernoulli variables would factor into real-rooted linear factors. Equivalently the count has variance strictly greater than the largest variance of a sum of two independent Bernoulli variables with the same mean. These facts persist no matter how many high primes are appended.

After conditioning at 3 on the common survival bit, the count is, separately, either constant zero or Poisson-binomial with two factors. The full law is their mixture. Thus the high wheel's negative pair interaction is genuine, but does not erase the low wheel's common shock. For the comparison holes 2 and 4, the same marginals hold but the joint probability is zero from 3 onward; the unconditioned count there is a single Bernoulli. This separates both the count-factorization property and the complete-fence probability without changing either singleton probability. It concerns CRT phase laws only, not occurrence on consecutive primes.

A general sufficient test follows from the same telescoping: if at some integer cutoff B₀ the ratio t/s₁s₂ exceeds 1/(1−1/(B₀−a)) and all marks and the two holes have distinct residues at every subsequent prime, where a is the number of marks and B₀>a+1, then the subsequent covariance stays positive. Indeed the new factors are 1−1/(p−a−1)², whose product is bounded below by the product over every integer index n≥B₀−a. This quantifies the amount of initial common shock a collision-free tail cannot erase.
