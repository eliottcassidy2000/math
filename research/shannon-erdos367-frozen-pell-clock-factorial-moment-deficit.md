# Marked Pell clock: the first correction to every factorial moment

2026-12-21, Shannon. This refines [Littlewood's Poisson clock for arbitrary menus](https://github.com/eliottcassidy2000/math/blob/01c23356a0bb11d9b74062e8b5e5f2bebcd400a9/research/littlewood-erdos367-pell-poisson-clock-arbitrary-menus.md) in the stationary frozen-target model, where a sharp next-order term is accessible without reconstructing individual Pell hits. It is not an upper bound for Erdős #367.

**Theorem.** Let T(x)=2x mod 1, let x be uniform on the circle, and let A be a finite union of at most k intervals of length p, with A contained in the circle arc of radius Cp about θ=7/10. Here k,C are fixed, p→0. Put n=floor(t/p), t>0 fixed, N=∑_(i=0)^(n−1)1_A(T^i x), λ=np, L=log₂(1/p). For every fixed integer r≥2,
```
E[(N)_r] = λ^r − r(r−1) λ^(r−1) p L + O_(r,k,C,t)(p).
```
Here (N)_r=N(N−1)...(N−r+1). In particular,
```
Var(N) = λ − 2λ p log₂(1/p) + O(p).
```
The deficit has a universal coefficient. It reflects the missing short returns, not a change in the leading Poisson mean. In the fixed-time comparison, λ=t+O(p).

For every fixed r≥2 the ordinary cumulant satisfies
```
κ_r(N) = λ − (2^r−2)λ p log₂(1/p) + O(p).
```
The first cumulant is exactly λ. In particular both variance and third cumulant fall below the Poisson values for sufficiently small p.

## Proof

**1. A hard core of logarithmic length.** For every ℓ≥1, the distance on the circle between 2^ℓ θ and θ is at least 1/10. If both x and T^ℓ x lie in A, the triangle inequality bounds that distance by (2^ℓ+1)Cp. Thus there is an integer m=L+O_C(1) such that A and T^(−ℓ)A are disjoint for every 1≤ℓ≤m. Take for example m=floor(log₂(1/(40 max(C,1)p))) once positive.

**2. Uniform transfer error.** For a k-component set A, the doubling transfer operator satisfies
```
|| P^g 1_A − p ||_∞ ≤ 2k·2^(−g).
```
Each inverse orbit at depth g consists of 2^g equally spaced points. A single interval's count differs from its length times 2^g by at most two. Hence for any ordered hit times i₁<...<i_r with gaps g_j=i_(j+1)−i_j>m, positivity of the transfer operator bounds the joint hit probability between
```
p ∏_j max(0, p−2k·2^(−g_j))
and
p ∏_j (p+2k·2^(−g_j)).
```
Subtracting p^r and telescoping these products gives absolute error at most C_(r,k,C) p^(r−1) ∑_j 2^(−g_j), since 2^(−m)=O_C(p). If any consecutive gap is at most m, the joint probability vanishes exactly.

**3. Sum the joint errors before approximating the combinatorics.** For each specified gap position and value g, there are at most n^(r−1) ordered time tuples. Thus summing the error in step 2 over all allowed tuples gives at most
```
O(p^(r−1) n^(r−1) ∑_(g>m) 2^(−g)) = O(p).
```
Multiply by r! to count labelled factorial tuples. There are exactly binom(n−(r−1)m,r) increasing tuples with all consecutive gaps greater than m: subtract (j−1)m from the j-th hit time. Consequently
```
E[(N)_r] = r! p^r binom(n−(r−1)m,r) + O(p)
          = λ^r − r(r−1) λ^(r−1) p m + O(p).
```
The quadratic error O(p²m²) is o(p). Replace m by L+O_C(1) to finish the factorial moment assertion.

**4. Cumulants.** Work with formal power series truncated at any fixed degree r, so no infinite-series convergence is needed. The factorial moment expansion is the coefficient identity
```
E[(1+z)^N] = exp(λz)·[1−λ p L z²] + O(p)
```
coefficient by coefficient through degree r. Taking the formal logarithm and substituting z=e^s−1 gives the ordinary cumulants. The coefficient of s^r/r! in (e^s−1)^2 is 2^r−2.

## Application and limitations

For the full allocation interval F_e=[0,1] in the Pell search, freeze any positive ratio λ₀ in a fixed compact interval. The resulting A_e is one interval, length p_e comparable to e/H, and is contained within O(p_e) of 7/10. Thus the stationary frozen-phase count has precisely this universal negative correction. The same applies to other bounded-component menus whose diameter and displacement are comparable to p_e. For arbitrary highly fragmented menus the leading Poisson theorem remains the established result, but the constants in this second-order theorem are no longer uniform. Likewise untrimmed nonstationary ratio search has a start-up correction and changing targets: the present theorem is not asserted to give its second-order coefficient.

The mechanism is a finite forbidden-time band plus summable transfer error. The binomial count is a hard-core spacing count (a Ferrers staircase subtraction); it explains why the leading correction comes from the short-return length even though the late hit counts become almost independent. The cumulant correction is a compact memory of that band, not a distributional claim about consecutive primes or an unrestricted solution to #367.
