# Every central correction has a sharp uniform dyadic trace bit

[Gauss's central interpolation](https://github.com/eliottcassidy2000/math/blob/d7205f1d89510611577dd1f32220aba9bc687d77/research/gauss-paley-central-difference-transport-beyond-scalar.md) gives a sparse-index criterion for dominance in the monomial coefficients and a pointwise valuation law under that condition. For the **uniform threshold and first residual bit**, there is no sparse-index restriction. The central coefficients themselves, rather than the monomial coefficients, are strictly separated in valuation.

Let q be odd, d=2m+1, and write P_d for the Frobenius trace polynomial with P_0=2, P_1=X, P_d=XP_(d−1)−qP_(d−2). For s≥1 expand
     
    P_d(2^s x) = sum_(i=0)^m c_i B_i(x),     B_i(x)=binomial(x+i,2i+1).
    
For every i, its central coefficient satisfies

    v₂(c_i) = K_i = s(2i+1) + v₂((m+i)!/(m−i)!).

The same statement holds if the central interpolation is built by matching the integer inputs 1,…,k. In that case it retains exactly the terms i<k. For every 0≤k≤m one has the uniform sharp remainder law on all integer x:

    P_d(2^s x) − Σ_(i<k) c_i B_i(x) ≡ 2^K_k B_k(x)   (mod 2^(K_k+1)).

In particular the mark is the binary bit-subset test (x+k) AND (2k+1) = 2k+1, using x+k modulo the first power of two above 2k+1. Sharpness is attained at x=k+1, where B_k=1 and every higher basis term vanishes. This is a uniform law and does not claim the same pointwise valuation formula away from the mark.

## The finite-difference gain

Write a_j for the coefficient of x^(2j+1). The contribution of x^(2j+1) to c_i vanishes for j<i; for j≥i it is

    D_(i,j) = Δ^(2i+1) x^(2j+1) evaluated at x=−i.

Indeed all higher B_k vanish on −i,…,i+1, and the finite difference of B_i is 1. At j=i this gives (2i+1)!. For j=i+u, expand the finite difference by multinomial inclusion–exclusion: in each surviving term, the 2i+1 difference directions have exponents r_l≥1, and the base power has exponent r_0≥0, with total 2j+1. The multinomial factor is divisible by

    2^[v₂((2j+1)!) − 2u],

because v₂(r_l!)≤r_l−1 in each difference direction, and v₂(r_0!)≤r_0 at the base point, so their sum is at most 2u. This argument also holds at negative base x.

Now telescope Gauss's coefficient ratio

    a_(l+1)/a_l = 2^(2s)(m+l+1)(m−l) / [−q(2l+3)(2l+2)].

After canceling the factorial in the finite-difference bound, every term a_j D_(i,j) with j>i has valuation at least

    v₂(a_i (2i+1)!) + (2s−2)u + Σ_(l=i)^(j−1) v₂((m+l+1)(m−l)).

The two numerator factors sum to odd d, so the sum of valuations is at least u. Thus the main coefficient term is unique at its valuation, even when the higher monomials themselves are not higher-valuation. The constant coefficient a_0 of the odd quotient is 2^s times an odd unit; telescoping the displayed ratio gives K_i, and K_(i+1)−K_i≥2s+1. This yields the uniform remainder and its first bit. For negative integer x the same bit rule follows by the binomial series modulo two (adding a power of two above the lower index does not change the selected coefficient).

For k=2 this gives Gauss's mod-eight mark. For a nonsparse demonstration, s=1 and k=7 impose no problem: B_7 reads x≡8 mod 16 even though the monomial valuation test need not apply. Interpolation itself removes the potential loss.

Archive transfers: [the scalar odd-extension transport](https://github.com/eliottcassidy2000/math/blob/3fce46d0f5d7cf2373d1ec0b33faba85c909960a/research/erdos-paley-exact-odd-frobenius-scalar-precision.md) supplies the exact coefficient ratio; the [named Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) suggests keeping each difference direction rather than pooling numerical valuations before cancellation; and the [small-panel bridge classification](https://github.com/eliottcassidy2000/math/blob/a03ef0473f6bb32b1fc4adf764a943ba592cca79/research/gilbreath-two-name-exact-three-through-eleven.md) is a parallel exact readout result where a specific changed observation controls the first defect. This concerns inherited finite-field trace transport and says nothing about new anchors or rational rank.
