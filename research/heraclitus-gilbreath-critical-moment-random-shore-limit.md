# Randomizing the shore size restores a limit at the critical moment

In the [thin-shore matching model](https://github.com/eliottcassidy2000/math/blob/b041c95604d4063f144a395f9bfd43d34206cae5/research/nemenyi-gilbreath-thin-shore-critical-second-moment.md), H is the gcd of the cycle lengths of a uniform derangement on n names. Write M(n)=E[H²; H<n] for the second moment with the long-cycle contribution omitted, not conditionally renormalized. It can have very different subsequential values. If instead n is drawn uniformly from {2,...,X}, M(n) converges in distribution and in every fixed positive moment as X→∞. Its limiting mean is exactly **1+e**, its essential infimum is 1, and its support is unbounded above.

This is a distribution **of the moment across sizes**, not of the original torsion across matching masks. The equality with the [untrimmed fixed-size limiting first moment](https://github.com/eliottcassidy2000/abstract-structures/blob/5b1a69cdd710cbf5daf701e2e5e0af4f1157fce2/concepts/marked-path-jet-comparison/gilbreath-thin-shore-torsion-moments.md) involves different contributions: it comes from a harmonic sum here, not from the single long cycle.

## Explicit limiting random variable

Let V_p, for primes p, be independent nonnegative integers with P(V_p≥j)=p^(−j), j≥0. Let `k|V` mean V_p≥v_p(k) at each prime. Set a(k)=H_{k−1}/k, using H_j for the ordinary harmonic number in this formula only. Then the limit is
```
Y = 1 + e Σ_{k≥2} a(k) 1[k|V] Π_{p:V_p>v_p(k)} (1−p^(−2)).
```
Both product and series are well defined: each product converges absolutely, and the series is nonnegative with finite mean. To justify convergence from the deterministic divisor formula of the linked proof, first take finitely many k and finitely many p. All required predicates are on n modulo fixed prime powers, so the Chinese remainder theorem gives the independent geometric laws in the limit. Truncating the products to primes p≤B changes each by at most Σ_{p>B}p^(−2). For any fixed r≥1, the L^r norm of the remaining k-tail, for n uniform on 1,...,X or for V, is at most
```
Σ_{k>D} a(k) k^(−1/r),
```
by Minkowski and P(k|n)≤1/k. This converges to zero. The n=1 convention can be arbitrary and has no effect. The absolute o(1) in the deterministic theorem also tends to zero in these norms under uniform sampling. Truncation and the uniform bound in any larger L^r give convergence of all fixed positive moments as well as weak convergence.

## Mean and variation

Conditioning on k|V, the geometric variables V_p−v_p(k) have the original independent laws. Thus the conditional mean of the product is Π_p(1−p^(−3))=1/ζ(3). Consequently
```
E[Y] = 1 + (e/ζ(3)) Σ_{k≥2} H_{k−1}/k² = 1+e.
```
For the last sum, Σ H_{k−1}x^k/k=log²(1−x)/2. Integrate with dx/x from 0 to 1 and substitute y=1−x; expansion of 1/(1−y) gives ζ(3) by positive-term integration.

For an exact variance formula put `l=lcm(k,j)`, `A=l/k`, `B=l/j`, and `g_p=1−p^(−2)`. The expectation of the product of the k and j summands (without a(k),a(j)) is
```
(1/l) Π_{p|AB} g_p(1−p^(−3)) · Π_{p∤AB}(1−2p^(−3)+p^(−5)).
```
Indeed A,B are coprime; conditioned on l|V, for p|AB one of the two factors always contains g_p, and for p∤AB the random factor g_p is applied to both products with probability 1/p. Multiply by a(k)a(j), sum for k,j≥2, subtract 1 and multiply by e² to get Var(Y). Convergence follows also from the tail bound at r=2. A divisor-sieve check of the asymptotic expression for M(n) through X=300000 gives empirical mean 3.71796757 and variance 5.0802850; these are finite cutoff data, not error-certified approximations to the limiting variance.

Condition on no prime p≤B dividing V. Terms with k≤B then vanish and the conditional expected excess is at most e Σ_{k>B} a(k)/k, since all remaining usable k are coprime to those primes. This event has positive probability for each B, so the essential infimum is 1. In the other direction, require lcm(1,...,B)|V, also an event of positive probability. Then the terms k≤B all appear and their products are at least 1/ζ(2), giving a lower bound growing as a positive constant times (log B)². This proves unbounded support despite finite moments of every order.

No prime-tape distribution is asserted: the independent prime valuations describe a uniformly selected integer *shore size*.
