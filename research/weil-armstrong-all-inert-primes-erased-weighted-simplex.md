# Erasing all inert prime factors gives an intermediate Armstrong simplex

Count **marked** two-digit Armstrong incidences (n,b) of value n≤X, with leading digit a and units digit c. Keep only represented values with no prime divisor p≡3 mod4, equivalently with no square factor at any inert prime. Put R=√X. The count is
     
    C / Γ(5/2) · R (log R)^(3/2) · (1+o(1)),
    C²=(9π/32) ∏_(p≡1 mod4)(1−p^(−2))² ∏_(p≡3 mod4)(1−p^(−2)).

The coefficient of R(log R)^(3/2) is about 0.619456. In this subcensus, √n/R is asymptotically uniform and independent of the radix exponent β=log b/log X. The latter has density **3√(2(1−β))** on [1/2,1]. In particular the limiting upper-radix share for β≥1−η is (2η)^(3/2), as opposed to 4η² in the [full valuation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/393853f8f594724998123901d57e86b899be1943/abstract-concepts/armstrong-two-digit-crt-valuation-simplex.md) and 2η on the [primitive carry face](https://github.com/eliottcassidy2000/math/blob/2cf44411449af958cff90f788c4e32eb4f07a43b/research/riemann-armstrong-carry-wheel-product-law.md).

This goes beyond the [fixed prime-power mixture](https://github.com/eliottcassidy2000/math/blob/80d702c3ad997693b5acfe155a04360745af68af/research/hardy-armstrong-full-census-prime-power-valuation-law.md) without interchanging its limits. At an inert prime, p|a²+c² iff p|gcd(a,c). Thus erasing all inert primes at once is an **exact gcd restriction**, not a growing-wheel approximation.

## Weighted harmonic measure on the allowed gcds

Let S consist of integers with prime divisors only 2 or p≡1 mod4. Write g=gcd(a,c), v=a/g. At real s>0 the positive Dirichlet series for the harmonic face weights is
     
    F(s)=Σ_(g∈S) φ(g) g^(−2−s)
        =∏_(p allowed) (1−p^(−2−s))/(1−p^(−1−s)).
     
Squaring it and comparing with ζ(1+s)L(1+s,χ_4), the split factors leave a square of the numerator, inert factors leave 1−p^(−2−2s), and 2 leaves (1−2^(−2−s))²/(1−2^(−1−s)). These corrections converge absolutely and continuously at s=0. Since L(1,χ_4)=π/4 and sζ(1+s)→1, F(s)~C s^(−1/2).

The consequence needed is convergence of
     
    (1/(C√log R)) Σ_(g∈S) [φ(g)/g²] δ_(log g/log R)
     
to density u^(−1/2)/√π on bounded intervals of u≥0. To see this directly, multiply both measures by exp(−u), push to z=exp(−u)∈[0,1], and use polynomial approximation. Their j-th moments converge to (j+1)^(−1/2) by the preceding Dirichlet-series limit; that is the j-th moment of the proposed tilted limiting measure. Untilt on any compact u interval. Also Σ_(g∈S,g≤R)1/g=O(√log R), by the same argument with the unit numerators omitted.

## From the moving face to the limiting triangle

For g≤R^(1−ε), use the [uniform moving-face asymptotic](https://github.com/eliottcassidy2000/math/blob/0a5034f8e9ce9f1c8f01443f0d9fa987ede90c86/research/weil-armstrong-moving-gcd-face-fixed-wheel-limit.md) with wheel 1. This gives mass R[φ(g)/g²]log(R/g) and conditionally uniform radius and log v/log(R/g), with uniform relative error for every fixed continuity rectangle in these latter coordinates. With u=log g/log R, w=log v/log R, the unnormalized limiting density divided by C R(log R)^(3/2) is u^(−1/2)/√π on
     
    0≤u≤1, 0≤w≤1−u, 0≤radius≤1.
     
One way to verify the passage is first to keep w/(1−u) as the coordinate of the uniform face law; then the factor (1−u) in its mass cancels the change of variables to w. The remaining g>R^(1−ε) have at most O(R(1+log(R/g))/g) incidences per g by counting c in its residue class modulo gv. The harmonic bound above shows they contribute at most O(ε R(log R)^(3/2)+R√log R). Letting ε→0 finishes the transfer, including the singular edge u=0, which has no atom.

The triangle integral is 4/(3√π)=1/Γ(5/2), proving the count. For S=u+w, the normalized density is (3/2)√S, from integrating (3/4)u^(−1/2) over 0≤u≤S. Finally β=1−S/2 in the limit: b=(n−c)/(gv) and on radial ranges bounded away from zero this expression gives that log relation with error O(1/log R).

## Finite splits and replay

Excluding 4 as a divisor additionally just makes g odd, multiplying the constant by 2/3 without changing the shape. If in addition one excludes p² at finitely many specified split primes, the same reasoning yields a factor p/(p+1) to remove p from g and a factor 1−2(p−1)/p³ on the remaining carry chart, independently across that fixed set. The chart proof uses CRT modulo the fixed product of the p², which does not require a squarefree modulus for a specified residue test. This recovers the fixed split factors without claiming that the infinite split wheel is permissible.

For R=1,000; 10,000; 100,000; 1,000,000, the exact counts are respectively 13,554; 201,464; 2,747,595; 35,477,042. The subcounts √n≤R/2 are 5,870; 90,457; 1,259,831; 16,500,088. A direct replay takes each allowed g and v≤R/g with gcd(g,v)=1, finds the least positive t₀ solving vt≡−1 mod g (take t₀=1 for g=1), and counts t=t₀+g j up to floor((floor√(R²−(gv)²)−1)/v). The ratios to the main term at these four R are approximately 1.205, 1.164, 1.135 and 1.115; the slow finite approach is not evidence of a new main term.

Archive parallels: the [ternary Pascal chart](https://github.com/eliottcassidy2000/math/blob/213abb58b3d710bbc6766e0fc6f3518c33cc74aa/05-knowledge/results/category_trinomial_baer.out) separates local coordinates from the global carrier; [Goldbach–Zeckendorf](https://github.com/eliottcassidy2000/math/blob/fb7b1886d04a683b5015ecc77a1ba45655cc3a4e/07-reflections/goldbach-polygonal-zeckendorf-s501.md) distinguishes counted representations from distinct integers; the [signed Golay geometry](https://github.com/eliottcassidy2000/math/blob/bc5e61e3a88cd74dc31bbd0a6bbf906ac12b666e/05-knowledge/results/golden_signed_relation_geometry_20261019.md) motivates tracking which local branch was excluded before projection. This theorem is about marked incidences after an exact algebraic filter; it implies neither a global squarefree asymptotic nor actual prime or twin cancellation.
