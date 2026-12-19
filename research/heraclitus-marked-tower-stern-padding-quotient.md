# The exact Stern quotient between the two tower padding catalogs

The concurrent [dyadic-band census](https://github.com/eliottcassidy2000/math/blob/e15fb9173ac8de3ac82a03d46f7ab2436fd574a7/research/hardy-marked-tower-one-tag-height-gaps-and-census.md) and [logarithmic asymptotic](https://github.com/eliottcassidy2000/math/blob/b46244a7a694ffab3a64a6fb1d1fd16f60d3f73c/research/weil-marked-tower-binary-ternary-stretched-exponential-ratio.md) compare binary and ternary starts at the same total leaf size. Strip off the seed expense and compare **padding at equal residual weights**. There is an exact Stern-sequence relation even though the two original catalogs have many ordered arity types of the same weights.

Let F₂ and F₃ be the two ordinary padding series. Both omit the empty type. The binary seed additionally uses up exactly the all-2 types of weights 2^j, j≥1; the ternary seed uses up precisely the types (2,…,2,3) of weights 3·2^j, j≥0. All other colors cancel in the quotient. Thus

    F₃(z) / F₂(z)
      = (1−z³) ∏_(j≥1) (1+z^(2^j)+z^(2^(j+1)))
      = (1−z³) Σ_(m≥0) Stern(m+1) z^(2m).

Grouping copies gives the identity without any asymptotics. For j≥1, replace a copy of the ternary-ended type of weight 3·2^j by three copies of the binary type of weight 2^j; the leftover multiplicity of the smaller type is 0, 1 or 2 and is recoverable by division by three. The unused j=0 ternary type has weight 3, accounting for 1−z³. The remainders are exactly the hyperbinary representations of m (powers of two each used at most twice); splitting off the least digit gives the Stern recurrence. If P_i(n)=[z^n]F_i(z), this proves the positive identity

    Σ_(j≥0) P₃(n−3j) = Σ_(m≥0) Stern(m+1) P₂(n−2m),

where negative indices vanish.

## Same fugacity has a nonconstant dyadic phase

[Littlewood’s concurrent exact-count result](https://github.com/eliottcassidy2000/math/blob/a5c734a27028ed75d18b2cd15876e900f09437e9/research/littlewood-marked-tower-equal-padding-dyadic-oscillation.md) goes further on saddle-point coefficients. The new contribution here is the exact Stern coefficient identity and its reversible count trade; the periodic calculation records how that same quotient also appears in the analytic comparison.

Let a=log₂3, f(x)=1+e^(−x)+e^(−2x), and H(t)=∏_(j≥0) f(2^j t). For t=2^(−n)τ, 1≤τ<2, define

    P(τ) = τ^a H(τ) ∏_(j≥1) f(2^(−j)τ)/3.

It is positive, continuous, and invariant under τ↦2τ on its natural multiplicative extension. Iterating H(t)=f(t)H(2t) and bounding the omitted factors by f(x)/3=1+O(x) gives, uniformly in this phase,

    F₃(e^(−t)) / F₂(e^(−t)) = t^(1−a) [P(τ)+O(t)].

Here the constant 3·2^(−a)=1 comes from the isolated factor (1−e^(−3t)) and evaluating H at 2t.

The phase is genuinely nonconstant, not just an upper and lower envelope. Write u=log τ and h(x)=x(d/dx)log f(x). Differentiating log P(e^u) gives a plus the log-periodization Σ_{j∈ℤ} h(e^u2^j). The series converges locally uniformly with derivatives because h(x)=O(x) near zero and decays exponentially at infinity. Its nonzero Fourier coefficient at frequency 2πm/log2 is, putting s=−2πim/log2,

    [Γ(1+s) ζ(1+s)(3^(−s)−1)]/log 2.

Indeed f(x)=(1−e^(−3x))/(1−e^(−x)) gives h(x)=3x/(e^(3x)−1)−x/(e^x−1). The Mellin transform of this difference is Γ(1+s)ζ(1+s)(3^(−s)−1), first by the geometric series for Re s>0 and then by holomorphic continuation to Re s>−1, with the removable value at zero. Unfolding one log period gives the formula. For m≠0 it is nonzero: gamma has no zeros, [the classical ζ zero-free line](https://dlmf.nist.gov/25.10.i) gives nonvanishing at 1+s, and 3^(−s)=1 would imply a rational log₂3. This proves actual dyadic variation at equal fugacity. It does not assert a coefficient or saddle-point asymptotic for the quotient.

This link is about the marked arity catalogs. It neither classifies arbitrary group towers nor follows merely from the occurrence of the numbers two and three.
