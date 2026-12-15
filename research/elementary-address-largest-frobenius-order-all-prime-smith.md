# Exact Smith factors for elementary address clocks at every prime

The [Boolean Smith gap](https://github.com/eliottcassidy2000/math/blob/d1c7bc3dd39cd2900d576e46e2fc27f6dd0aff6f/research/elementary-abelian-frobenius-largest-order-and-boolean-smith-gap.md) treats p=2. The same maximal order M for V=(Z/p)^r has an explicit Smith diagonal for *all* p.

Choose named generators g_i and put x_i=[g_i]−1. For a∈{0,…,p−1}^r, the x^a are a Z_p-basis of the group ring by the integral triangular binomial transform in each variable. Put e_0=0 and, for a≠0,

    e_a = floor((|a|−1)/(p−1)),  |a|=a_1+⋯+a_r.

Then the Smith factors of Z_p[V]⊂M are exactly p^(e_a), with a in that grid, including unit factors. In particular the multiplicity at positive exponent j is the sum of coefficients of (1+z+⋯+z^(p−1))^r in degrees j(p−1)+1 through (j+1)(p−1).

## Marked saturation by the degree filtration

Write π=ζ_p−1. View the coefficient field of the nontrivial characters as situated in one K. At the character λ∈F_p^r, x_i evaluates to ζ_p^(λ_i)−1=πλ_i mod π². Thus y_a=p^(−e_a)x^a has trivial coordinate zero and nontrivial valuation at least |a|−(p−1)e_a≥1. It lies in M. The valuation remainders for a≠0 are all in [1,p−1].

To show these scaled columns are independent modulo pM, suppose a Z_p-combination of the nontrivial y_a has at least one unit coefficient. Among the unit-coefficient terms take the lowest remainder j, which is less than p. Terms with p-divisible coefficients have valuation at least p and cannot affect its π^j digit. At this first digit the combination gives a nonzero linear combination of the functions λ↦λ^a over the full F_p^r, because the monomial functions with each exponent below p are linearly independent by repeated one-variable interpolation. The leading coefficient of p/π^(p−1) is a fixed unit, so the normalizations do not introduce any zero coefficients. All these nonconstant monomials vanish at λ=0, so the nonzero first digit occurs at a nontrivial character. Galois conjugate character values have the same valuation, and hence it occurs in at least one of the named projective-line factors. A vector in pM with trivial coordinate zero instead has every nontrivial valuation ≥p. This is a contradiction. Adding the trivial unit column gives a basis modulo p and hence a Z_p-basis of M. The original basis then gives the stated diagonal.

For p=3,r=2 this gives three factors of 3 and six units. For p=3,r=3 the exponent counts are ten units, thirteen copies of 3 and four copies of 9. These integers record the difference between the monomial support and its valuation, even when the support itself is visible in the common arithmetic frame.
