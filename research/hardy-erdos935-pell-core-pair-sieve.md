# A logarithmic saving on the sparse outliers in Erdős #935(iii)

For fixed k≥2 and fixed η>0, let E(X) count n≤X with B₂(∏_{i<k}(n+i)) at least η times the block product. Unconditionally,
```
E(X) ≪_(k,η) X^(2/5)/(log(2X))^(1/5).
```
This improves [Parmenides's Pell-core estimate](https://github.com/eliottcassidy2000/each-problem/blob/58d339d0a51e7896a5e3b5f052f7dc7159f14107/erdos-935/powerful-block-sharp-comparison-and-thin-exceptions.md) by dyadic localization and a local sieve on the *pair of core labels*. This still allows sparse outliers and is not the pointwise limit.

## Pell localization

For an exceptional window, write n+i=q_i b_i³ a_i² with b_i squarefree, q_i containing the primes of valuation exactly one, and b_i containing those of odd valuation at least three. Each q_i≤(1/η)∏_{p<k}p: any prime p≥k with valuation one at the site occurs only once in the full product. Use offsets zero and one. On X≤n≤2X, if either b_i>B, summing √((2X+1)/(q_i b_i³)) over b_i>B and the bounded q_i gives O_(k,η)(√(X/B)). Otherwise fix q_0,q_1 and 1≤b_0,b_1≤B. Any solution has D y²−A x²=1 with A=q_0 b_0³, D=q_1 b_1³. Distinct positive solutions have u=√D y+√A x values separated in ratio by at least 2+√3, by the integral norm-one quotient in the cited Pell proof; if AD is a square a nontrivial quotient is impossible. On this dyadic interval u=√(n+1)+√n varies by a factor at most √2. There is therefore **at most one start per pair of core labels** in the interval.

## Exactly p forbidden pairs modulo p

At odd primes p∤q_0q_1, if p divides b_0, then q_1 b_1 must be a nonzero square modulo p. If p divides b_1, then −q_0 b_0 must be a nonzero square modulo p. These follow by reducing the Pell equation and removing the square b_i². Each axis has (p+1)/2 forbidden pairs, with the origin counted twice; exactly p out of p² pairs are forbidden. Thus the small-core pair budget is O_(k,η)(B²/log(2B)), proved below. This is a two-dimensional residue sieve of dimension one, not an independence model for actual starts.

For completeness, put z=B^(1/10) and use squarefree d≤z with primes not dividing 2q_0q_1. The intersection of forbidden residue classes at primes dividing d contains exactly d classes mod d, by CRT. In the square [1,B]² their total is B²/d+O(B+d). Let G=∑_{d≤z} μ(d)²/φ(d) over this prime bank; G≫_(q_0,q_1)log(2z) by positive density of squarefree integers coprime to the fixed excluded product and partial summation. Choose
```
u_l = μ(l)/(φ(l)G)
λ_d = d ∑_{d|l, l≤z} μ(l/d)u_l
```
on the same squarefree bank. Then λ_1=1 and |λ_d|≤d by summing absolute values of u_l. For a surviving pair the divisor-weight sum is 1. Expanding its square over all pairs uses the intersection counts at [d,e] (the lcm). The main term is B²∑ λ_dλ_e/[d,e] = B²∑ φ(l)u_l² = B²/G, using ∑_{l|gcd(d,e)}φ(l)=gcd(d,e) and finite Möbius inversion. The absolute remainder is O(z⁴(B+z²)), which is smaller. Ignoring the squarefree constraint on the actual b_i only enlarges the upper bound.

Choose B=X^(1/5)(log(2X))^(2/5) to balance √(X/B) with B²/log(2B). A sum over dyadic intervals gives the same bound up to X. This concerns only fixed-fraction exceptions to #935(iii). It does not bound the last exception or settle the common upper exponent in #367 and #935(i). The [exact conversion and Lean source audit](./hardy-erdos-367-935-exact-short-prime-correction.md) is separate.