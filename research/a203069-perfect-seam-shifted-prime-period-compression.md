# A shifted-prime period compresses the perfect A203069 seam

In the [perfect odd-composite seam construction](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f), the period in the low-bit exponent h need not be bounded as a product of O(K) orders. Those orders divide shifted primes, so their prime factors can be pooled. For every fixed rank r there are arbitrarily large dyadic widths q at which a perfect parity-crossing XOR kernel has positional bandwidth
```
O_r(q * log log Y / (Y log Y)),   Y=log log q.
```
This is an unconditional subsequence bound. It does not assert the rate at all widths, improve the least-prime lower bound, or alter the exact 64-row minimum.

## Common period of shifted primes

For X large write Λ(X)=lcm{p−1 : p≤X prime}. We prove
```
log Λ(X) ≪ X log log X / log X.
```
Taking the LCM of every integer at most X would already give log Λ≪X, as in the [concurrent Chebyshev-period note](https://github.com/eliottcassidy2000/abstract-structures/blob/cc25e16c780b9eb5441f62b3d5b7f7a077405be2/matrix-tournament/a203069-perfect-seam-chebyshev-period.md); the shifted-prime sieve gives the additional saving.

Put Z=X/log X. Prime factors ell≤Z counted once contribute at most the Chebyshev sum O(Z), and their additional prime-power multiplicities contribute O(sqrt(X) log X): only ell≤sqrt(X) can occur with multiplicity two, and each contributes at most log X. If ell>Z divides p−1, then p=a ell+1 with a≤log X and ell appears only to the first power. [Luca–Pomerance, Lemma 3.1](https://math.dartmouth.edu/~carlp/rangeoflambda13.pdf#page=7), the two-linear-form upper sieve, bounds the number of possible ell for each a by O(X/(phi(a) log²X)), uniformly in this range. Also Σ_{a≤U}1/phi(a)≪log(2U): expand a/phi(a)=Σ_{d|a} μ²(d)/phi(d), then sum 1/a, using convergence of Σ_d μ²(d)/(d phi(d)). Multiplying the number of possible large ell by log X gives O(X log log X/log X). This uses only upper sieve estimates, not simultaneous prime occurrence.

## Build the narrower seam

Keep r−1 distinct positive bit positions i fixed below a fixed h₀, choosing h₀ so the finitely many base offsets are positive and greater than one. For any K=2^k, take one odd prime divisor of each base value
```
(2t+1) 2^h₀ + 1 + Σ_i δ_i 2^i,   0≤t<K, δ_i∈{−1,0,1}.
```
All these primes are at most X=C_r K (with C_r fixed after choosing the bit positions and h₀). If h≡h₀ mod Λ(X), each retained prime still divides its corresponding expression at h. For h large the divisors are proper. At width q=K2^h, the kernel spanned by 2^h−1 and the r−1 singleton bit masks has exactly those expressions for its odd repair sums: the high free bits give the term 2^(h+1)t, while each toggled low mask replaces one 2^i by a free ±2^i correction. Hence all its relevant sums are composite.

The natural bandwidth is at most 2^h−1, and restricting to the A203069 order adds at most 16 by the [bounded displacement comparison](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f). Choose h with this congruence in [E,E+Λ(X)], where E=ceil(exp(C K log log K/log K)) and C is large enough that Λ(X)≤E. Then Y=log log q is of order K log log K/log K, or K of order Y log Y/log log Y. The bandwidth fraction is at most 1/K+16/q, giving the claimed bound. 

The bridge to Carmichael's function is literal: Λ(X) is the exponent of the unit group for the squarefree primorial up to X. Here it synchronizes a fixed base 2 simultaneously at the primes used as compositeness certificates. It does not say anything about the number of preimages of a totient.
