# A split-ramification test for the odd Fermat line over CM fields

**Partial result.** For a CM field K with real subfield K⁺, any solution t^n+(1−t)^n=1 at odd n≥3 other than 0, 1 or the primitive-sixth-root points requires a rational prime ℓ≥3 dividing n and a place v above ℓ which is split over K⁺, with e=v(ℓ)≥ℓ−1. If e<ℓ(ℓ−1), necessarily ℓ−1 divides e and K_v contains a primitive ℓ-th root of unity. In particular **no quadratic field has another nontrivial collinear point at any odd exponent**. This does not concern off-line points or even exponents.

This complements [the prime-exponent CM result](https://github.com/eliottcassidy2000/each-problem/blob/37c575abfe905d2ef8e8345b85fc12e79a776b7d/generalized-fermat/collinear-cm-and-abelian-fields.md). Prime exponents already give global units. Composite exponents need not, so the argument uses a norm and the [uniform local valuation bound](https://github.com/eliottcassidy2000/math/blob/d3159a83c58f6ea68773cf82b71c948b8fb3e351/research/lagrange_fermat_line_all_exponents_finite_valuation_support_20261212.md). It uses neither irreducibility nor factor-invariance at composite exponents.

## One symmetry choice makes the norm strictly large

For odd n, t↦1−t and t↦1/t preserve the collinear equation. By [Karapetyan–Hambardzumyan, Theorem 1.5](https://arxiv.org/pdf/2510.00020) (equivalently the negative real quotient roots of [Tzermias, §2](https://doi.org/10.4153/CMB-2007-030-7)), every nonexceptional root can be moved by these rational maps to a root s on Re s=1/2 with |s|>1. In the quotient description the six-element orbit meets the vertical rays at s and 1−s; the other four transforms are not on the vertical line. Indeed for s=1/2+i y, |s|>1, reciprocation sends the real part to 1/(2|s|²)<1/2, and composing with 1−s gives the complementary real parts. This applies to the other two reciprocal transforms as well.

Now s+bar(s)=1, an equality in K. On a CM field each embedding commutes with conjugation, so every conjugate of s still lies on the vertical line. Neither 0,1 nor a primitive-sixth-root value can be a conjugate of a nonexceptional s. The root locus therefore gives |σ(s)|>1 at every embedding, hence |N_(K/Q)(s)|>1.

Some finite place v must then satisfy v(s)>0, by the ideal norm formula for a principal fractional ideal. Since s+bar(s)=1, v(bar(s))=0. A place fixed by CM conjugation cannot have those two different valuations, so v and its conjugate are distinct and v splits in K/K⁺. The local valuation bound forces e≥ℓ−1; also ℓ divides n, because otherwise the linear term uniquely gives v((1−s)^n−1)=v(s), contradicting n v(s). Since n is odd, ℓ is odd.

For a real number field embedding there is no nontrivial point in the first place: for real s, the sum of the two odd powers is strictly below one on (0,1) and above one outside [0,1]. For an imaginary quadratic field, e≤2 leaves only ℓ=3 as a possibility with e=2, but a ramified prime in a quadratic field cannot split over Q. More generally the split condition gives 2(ℓ−1)≤[K:Q].

## The local root-of-unity refinement

Let d=v(s)>0 and u=1−s. Extend v to an algebraic closure of the completion, keeping v(ℓ)=e. The equation implies

    nd = v(u^n−1) = Σ_(ζ^n=1) v(u−ζ).

If n has a prime-to-ℓ factor, some summand is zero: take a nonidentity root of unity of prime-to-ℓ order, which reduces to something different from 1. If n=ℓ^a with a≥2 and e<ℓ(ℓ−1), some summand is strictly below d: a primitive root of order ℓ^a has v(ζ−1)=e/(ℓ^{a−1}(ℓ−1))<1≤d. The remaining possibility n=ℓ is excluded at a positive-depth place by prime-exponent monicity: (T^ℓ+(1−T)^ℓ−1)/ℓ is monic integral and, because inversion preserves the equation, the root and its inverse are integral.

There must therefore be a root ζ with v(u−ζ)>d. The ultrametric inequality gives v(1−ζ)=d; hence it has nontrivial ℓ-power order. Under e<ℓ(ℓ−1) its order can only be ℓ, and d=e/(ℓ−1) is an integer. Any two distinct primitive ℓ-th roots are at valuation d from one another. Every automorphism of the algebraic closure over K_v fixes u and preserves v, so the unique primitive ℓ-th root at valuation greater than d from u is fixed by them all. Thus it belongs to K_v.

The test is a necessary restriction, not an existence test. It rules out every odd composite exponent too in a CM field with no split place satisfying the stated ramification and local root-of-unity conditions.
