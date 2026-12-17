# Primitive two-digit Armstrong points have a different mean constant

[Hadamard's two-digit census](https://github.com/eliottcassidy2000/math/blob/1a5d20be595d4e0b492dc51bfb54c18d4872343e/research/narcissistic-two-digit-gaussian-seam-and-prime-obstruction.md) gives average (3/π) log B for all two-digit fixed points in bases up to B. The [primitive Gaussian fiber](https://github.com/eliottcassidy2000/math/blob/122393ba1a2e39c8815f04243878c7f94381e973/research/narcissistic-base-counts-gaussian-fibers-and-prime-readout.md) leaves a nontrivial Euler factor. Write D_prim(b) for the number of legal two-digit fixed points for which gcd(2a−b,2d−1)=1. Then
```
(1/B) Σ_(2≤b≤B) D_prim(b)
 = (3/π) · product_(p≡1 mod 4) [1−2/(p(p+1))] · log B + O(log log B).
```
Thus imposing primitivity removes a strictly positive fraction of the asymptotic two-digit census. This is an average over bases, not a result on prime values of b²+1.

## Retain the primitive gate through the hyperbola

For m=b²+1, let r be the odd part of rad(m), the product of its distinct odd primes. The preceding primitive representation count is w(b)τ(r)−2, with w(b)=1 for even b and 2 for odd b. As r>1 is squarefree, its divisors pair across sqrt(r) exactly. Therefore the main sum is twice the weighted count of odd squarefree d dividing b²+1 with d<sqrt(r). Replace the variable cutoff sqrt(r) by d≤b; the discrepancy is O(B log log B) as follows.

Let Z be a sufficiently large fixed power of log B. On bases with no q>Z satisfying q²|m, one has m/r≤2 Z² (primewise e−1≤2 floor(e/2), and the factor at 2 is at most two). So only b/(sqrt(2) Z)≤d≤b can be counted extra. Write ρ(d) for the number of roots b²≡−1 mod d. The bound Σ_(d≤x) ρ(d)=O(x) follows by domination by Σ_(a|d)χ₄(a) for odd d and summing the bounded partial sums of χ₄. For d≤B/(sqrt(2) Z), the possible b are in [d,sqrt(2)Zd], contributing O(Zρ(d)); those d give O(B). For larger d≤B, summation by parts bounds the extra by O(B log Z).

The exceptional bases have cardinality O(B log(2Z)/Z+B^(2/3)log B). For Z<q≤B^(2/3), count by the root bound ρ(q²)≤τ(q) and the interval occupancy B/q²+1. For q>B^(2/3), write b²−kq²=−1 with k≤O(B^(2/3)). A square k gives none; for each nonsquare k all positive solutions b+q√k are norm-minus-one algebraic integers, hence units in the real quadratic field. The quotient of two distinct increasing such units is a positive norm-one unit, bounded uniformly away from 1 by its integer trace. Each k consequently contributes O(log B). Finally the fixed polynomial divisor-moment estimate [Nair’s polynomial-value theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/62/3/107521/multiplicative-functions-of-polynomial-values-in-short-intervals) gives Σ_(b≤B) 4^ω(b²+1)≪B(log B)^C for an absolute C (apply it to the nonnegative multiplicative function 4^ω; the local sums are O(1/p)). Cauchy and the chosen large Z make the entire exceptional contribution O(B). The original and enlarged divisor sums are both bounded by a fixed multiple of 2^ω(m), so the same bound covers their difference.

## Evaluate the retained squarefree roots

For each odd squarefree d, every root modulo d splits evenly between the two parities over long intervals. Thus on d≤b≤B the total weight of roots is (3/2)ρ(d)(B−d)/d+O(ρ(d)). Including the hyperbola factor two, the contribution is
```
3B Σ_(d≤B, d odd) μ²(d)ρ(d)/d + O(B log log B).
```
The weighted root sum has leading coefficient
```
1/π · product_(p≡1 mod 4) [1−2/(p(p+1))].
```
Indeed its Dirichlet series before harmonic summation is ∏_(p≡1 mod 4)(1+2p^(−s)). Relative to ζ(s)L(s,χ₄)/ζ(2s), remove the factor 1+2^(−s) at 2 and multiply each split-prime factor by (1+2p^(−s))(1−p^(−s))/(1+p^(−s)). The correction product converges absolutely for Re s>1/2. At one the residue is (π/4)/(π²/6)·(2/3)=1/π times the displayed correction. Equivalently avoid a Tauberian theorem here: expand ζ(s)L(s,χ₄) as the base divisor sum, for which harmonic summation gives L(1,χ₄)log B+O(1) by the bounded character partial sums, and convolve with the absolutely summable correction, including 1/ζ(2s). This proves the leading term and the quoted error.

The distinction between all and primitive orientations is exactly the local squareful gate; this parallels the [squarefree gate in the Hardy–Littlewood complementary-divisor switch](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md). The [Fermat orientation fence](https://github.com/eliottcassidy2000/math/blob/6bea75d9c3cb7b9354aafe9d642a1556e4a5a489/research/fermat-rational-ray-height-fence.md) needs the primitive rather than unfiltered sector; [the Gaussian shift test](https://github.com/eliottcassidy2000/math/blob/af15a1bfbe0e3964774d6fa60841e0c6d28e04a8/research/narcissistic-base-census-quadratic-overlap-and-twin-deficit.md) instead concerns local weights for simultaneous primality. The primitive mean does not supply cancellation for twins or an infinitude of Fermat primes.
