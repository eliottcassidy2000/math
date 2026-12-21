# The scalar clock's uniform second-order cycle correction

Extend the [uniform first-order permutation law](https://github.com/eliottcassidy2000/math/blob/b8bb742fefe8d9b9a9207261f4f866fe2fbcb214/research/projective-uniform-cycle-law-tournament-burnside-correction.md). Let z mark dimension and x_d a part of size d, and let F=exp(Σ x_d z^d/d) be the marked permutation law. For all m≥1, the normalized scalar-clock type law is the degree-m part of

    F [1 + z²(x₁²−x₂)/(2q)
        + q⁻² ( z³(x₁³−x₃)/3
                 + z⁴(x₁⁴−2x₁²x₂+3x₂²−2x₄)/8
                 + z x₁ − 1 )],

up to O(q⁻³) in coefficient l¹, with an absolute constant independent of m. The −1 normalization term is not applied to m=0, where the law is exactly one. As a check all correction terms after extracting any m≥1 have total mass zero.

For the uniform monic-polynomial layer, expand the log ratio against F. Besides the first-order two-cycle split, only four terms appear at order q⁻²: the irreducible deficits −x₃z³/3 and −x₄z⁴/4, and the repeat terms x₁³z³/3 and x₂²z⁴/4. All later terms sum to O(q⁻³) in coefficient l¹: for d≥5 the Möbius deficits are bounded by d⁻¹Σ_(i≤d/2) q^(i−d), and for repeats with d(k−1)≥3 the geometric tails give O(q⁻³). Exponentiating adds half the square of the first-order term. This gives the two displayed homogeneous terms of sizes three and four.

The genuinely new matrix-layer correction begins here, not at first order. In the exact product of polynomial layers, the layer at z/q² contributes 1+q⁻² z x₁+O_l¹(q⁻⁴), and still farther layers together change that by O_l¹(q⁻⁴). The per-dimension total mass is ∏_(i=1..m)(1−q⁻²ⁱ)⁻¹ = 1+q⁻²+O(q⁻⁴) uniformly for m≥1. Dividing gives z x₁−1. Every convolution bound is uniform in m because each fixed-degree component of F has nonnegative coefficients summing to one.

## Tournament Burnside read

Let B_n(u) be the odd-cycle tournament Burnside polynomial, and let B_n(u,v) also weight each term by v to the number of 3-cycles. One can leave the second-order read particularly simply as a sum of marked operations. For m≥4 it equals, in addition to the constant A000568(m) and first-order B_(m−2)(4)/q:

    (1/q²) [ (8 B_(m−3)(8) − 2 B_(m−3)(2,4))/3
             + 8 B_(m−4)(16) + B_(m−1)(2) − A000568(m) ].

Precisely, the second expression in the numerator is 2·Σ_(λ odd, |λ|=m−3) [2^o(λ)·2^k(λ)·4^m₃(λ)/z_λ]. Appending one 3-cycle adds 1+k+2m₃ free arc bits; appending three singletons instead adds 3+3k. The size-four term contributes only the four-singleton mark because all the other marks contain an even cycle; four singletons add 6+4k bits. The matrix-layer correction is a single appended fixed point minus the original count. This weighted consequence has O_m(q⁻³) error for fixed m only; the uniform unweighted law does not bound an exponentially large observable uniformly in m.
