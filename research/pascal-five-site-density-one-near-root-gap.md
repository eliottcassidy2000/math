# A square sieve gives a near-square-root carry gap on density-one bases

The [effective logarithmic pointwise gap](https://github.com/eliottcassidy2000/math/blob/2dc90de911f1b7c4e4d4d68a0e1d702cda1f69ec/research/euler-pascal-central-edge-effective-log-gap.md) holds in every odd base. A different estimate is much stronger for almost every base. For fixed ε∈(0,1/2), the number of odd bases q∈[X,2X] that admit a **central-2 non-reflected** five-site tie with Δ≤X^(1/2−ε) is

    O_ε(X^(1−ε) log X).

More generally the central exceptional count at threshold M, for 1≤M≤X^(1/2−ε), is O_ε((M+1) sqrt(X) log X). All seven irrational profiles and the rational profile are included in this count. Endpoint ties can be excluded unconditionally at every threshold X^(1/3−ε) by their [cubic-root pointwise gap](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md). Consequently on density-one odd bases **all** non-reflected five-site ties have Δ>X^(1/3−ε) at the indicated scale, while the central ones have a near-square-root gap on density-one bases. Base density is over integers, not over primes or apex values.

## Mark the curve first, then sieve the base coordinate

The [genus-one slice proof](https://github.com/eliottcassidy2000/math/blob/b20bfbb05aedf32d0e58ec57d9f09ba8089b68d5/research/pascal-central-edge-elliptic-slices-and-unbounded-gap.md) gives the exact implication y²=F_(H,T)(q), with H in {14,16,…,28}, R=3T−H>0 and a squarefree integral quartic for every such integer T. The [quantitative profiles](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) bound T=O(M+1) uniformly here because negative gaps are bounded and M=o(sqrt X). The [discrete subroot comparison](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md) confines H to that finite set for large X uniformly for M≤X^(1/2−ε). Thus there are only O(M+1) curves, each with coefficient height X^O(1). Keep this named offset before applying residue tests: pooling square values from unrelated curves before taking characters would lose the shared geometry.

Fix a slice F. Choose primes in [sqrt X,2 sqrt X] not dividing 2, its leading coefficient, or its nonzero discriminant. The leading coefficient is one of eight constants, and the discriminant is a fixed polynomial in T, of degree at most 21 by the exact certificate; hence these exclusions cost only O(1) primes at this scale. There are K≫sqrt X/log X primes remaining. For any q with F(q) a nonzero integer square, at most O(1) of these primes divide F(q) because |F(q)|≤X^O(1), and all the other quadratic characters equal 1. Consequently

    number of q yielding a nonzero square
        ≪ K⁻² ∑_(q∈[X,2X]) | ∑_(p in the bank) χ_p(F(q)) |².

There are also at most four zeros. The diagonal contribution is O(X/K). For p≠ell, the summand χ_p(F(q))χ_ell(F(q)) is periodic mod p ell. Its complete additive Fourier coefficients have magnitude O(sqrt(p ell)): CRT factors them into the two one-variable complete sums. For the zero additive frequency use the ordinary Weil bound; for nonzero frequency at either prime use the [mixed one-variable estimate](https://web.math.princeton.edu/~nmk/charsum15.pdf) with a linear additive phase and squarefree quartic. Thus the geometric progression estimate for an interval gives

    | ∑_(q∈[X,2X]) χ_p(F(q))χ_ell(F(q)) |
        ≪ (X/(p ell)+log(p ell)) sqrt(p ell)
        ≪ sqrt X log X.

For clarity, in Fourier inversion the term at 0 has interval weight X/(p ell), and the normalized ℓ¹ weight of the other coefficients is O(log(p ell)) by pairing opposite frequencies. All bounds are uniform in the integral coefficients once the reductions are squarefree. This is the one-variable [polynomial square-sieve mechanism](https://arxiv.org/abs/1811.10560) applied to the exact carry comparison curve.

After division by K² the off-diagonal terms cost O(sqrt X log X), and so does the diagonal. Sum over the O(M+1) marked curves. This proves the central estimate and, with the separate endpoint bound, the all-word density-one consequence. The argument counts exceptional integer bases only; it gives no pointwise power lower bound on every irrational slice and asserts nothing about prime gaps.
