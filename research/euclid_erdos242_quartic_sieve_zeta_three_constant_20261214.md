# The coprime ratio sieve has a ζ(3) constant

The [variable cutoff quartic sieve](https://github.com/eliottcassidy2000/abstract-structures/commit/bcf6aaebc3332139987bafaa570863eb33b5ca47) uses 1/φ(m)≥1/m in its last harmonic sum. Keeping the exact weight gives the larger localized exponent threshold

    η < [3/(14 ζ(3))] ∫_0^A min(u/2,1)^2 du

for the exceptional bound O_(A,η)(X exp(−η (log log X)^4)) in the smallest-first-denominator window 0<4x−p≤(log X)^A. In particular for 0<A≤2 the threshold is A³/(56 ζ(3)), instead of A³/(48 ζ(2)). All inputs below refer to the same two-coprime-divisor witness; no independent trials are postulated. This is not an improved unrestricted exceptional bound or an all-prime result.

Write L=log log X, M=(log X)^A, S=log X/L². In the usual CRT cells modulo B=4 lcm(1,…,⌊S⌋), label the coprime pair s,t≤S. Use residuals m≡−r (mod 4st) with H≤m≤M, H=2 max(s,t)² (rounding or absolute endpoint constants do not matter). This makes s,t divisors of the row x=(p+m)/4. The [reduced-ratio argument](https://github.com/eliottcassidy2000/math/commit/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed) makes the activated q classes distinct inside each such row. For any large q the rows forbid distinct p-classes, so the two summation orders retain their interpretation.

## Exact progression mass

Set c_ℓ=1+1/(ℓ(ℓ−1)) for odd ℓ and c₂=1. Write C₀=(1/4)∏_{ℓ odd} c_ℓ, and a(d)=∏_{ℓ|d} c_ℓ^−1. Since the cell is coprime, the weighted progression sum is uniformly

    Σ_{H≤m≤M; m≡−r mod 4st} 1/φ(m)
      = [C₀ a(st)/(st)] log(M/H) + O(log(2M)/H)

for H≤M. To see it, expand 1/φ(m)=m^−1 Σ_{d|m} μ(d)²/φ(d); only (d,4st)=1 can appear. The harmonic sum over m/d in its one congruence class is (1/(4st))log(M/H)+O(d/H), by partial summation of the progression discrepancy O(1). The summed errors are O(log(2M)/H) because Σ_{d≤M}1/φ(d)=O(log(2M)), itself following from the same convolution. Completing the coefficient to its Euler product costs O(log M/(st√M)), or smaller using φ(d)≫√d. This tail is harmless after summing over pairs; it can be kept separately if H is comparable with M. The main exclusion of primes dividing st gives exactly a(st). Summing the progression errors over s,t costs O(L²) since Σ_{s,t≤S} max(s,t)^−2=O(log S).

## Two-dimensional harmonic weight

Put F(s,t)=1_{(s,t)=1} a(st). In the two-variable Dirichlet series, divide by the two zeta factors; at a prime, with local variables x,y, the remaining polynomial is

    (1−x)(1−y)[1+a(ℓ)(x/(1−x)+y/(1−y))]
      = 1 + (a(ℓ)−1)(x+y) + (1−2a(ℓ))xy.

The resulting convolution coefficient G(d,e) satisfies Σ|G(d,e)|/(de)<∞ since a(ℓ)−1=O(ℓ^−2). Thus the double harmonic sum Σ_{s,t≤Y}F(s,t)/(st) is asymptotic to K(log Y)², with K obtained from these polynomials at x=y=1/ℓ. This follows by inserting the two usual harmonic sums H(Y/d),H(Y/e), and using dominated convergence after division by (log Y)².

At each odd ℓ the multiplication with the progression factor simplifies to

    c_ℓ (1−1/ℓ)[1+(2/c_ℓ−1)/ℓ] = 1−1/ℓ³.

At 2 the corresponding factor is 1−1/4 and the initial modulus 4 remains. Hence C₀K=(1/4)(3/4)∏_{ℓ odd}(1−1/ℓ³)=3/(14ζ(3)). The same local factor occurs in the [minimal-square-root witness](https://github.com/eliottcassidy2000/math/commit/f8a547520f3a2b8295823a2cf207e10f3888453a), but its one-dimensional footprint summatory function has half the leading harmonic coefficient.

To sum log(M/H) use its integral representation: up to O(L²), integrate the harmonic weight of s,t≤min(S,exp(v/2)) for v from 0 to log M. Normalize v=uL and divide by L³. Dominated convergence (the unweighted double harmonic sum is O(L²)) gives C₀K∫_0^A min(1,u/2)²du. This applies uniformly across all coprime p-cells. As in the baseline, large auxiliary primes multiply this harmonic mass by (1−ε+o(1))L using uniform Siegel–Walfisz, and upper Bonferroni truncated at O(L⁴) with q≤exp(log X/L⁶) controls the CRT errors. Taking ε small gives every strict coefficient stated above. The calculation gives the leading sieve expectation within this witness bank, not necessarily the optimal exponent for the true exceptional set.
