# Sparse integer power samples: the exact stability exponent at zero

This resolves the zero-boundary exponent for integer samples in [Littlewood's sparse power reconstruction](https://github.com/eliottcassidy2000/math/commit/5e55a914cc9e8014a97e8e67b95531dc0306743a). Fix k parts in [0,1], h exact proper cuts, and equal totals. Set q=k−h≥2. Let the q−1 measured powers be distinct integers

    2 ≤ s₁ < … < s_(q−1) = S.

If their power-sum errors are at most ε, and Δ is the maximum sorted coordinate error, then

    Δ ≤ C(k,s₁,…,S) ε^(1/S).

This exponent is optimal for every fixed cut pattern on [0,1] when the common total may vary across pairs (it is equal within each pair). In particular, even if just the largest sampled power is nonconsecutive, that largest power controls the uniform exponent on the whole interval. Away from zero the exponent improves to 1/q, as in the cited result.

## Normalize the sign probe by its own coefficients

The [signed block primitive](https://github.com/eliottcassidy2000/math/commit/ca7253029b208a94ecef4cb01dfa41b990807899) F has L≤q−2 sign changes. Put one positive zero z_j in each sign-transition gap, strictly between 0 and 1, and use the first L+1 measured moment kernels, with integer exponents a_i=s_(i+1)−2 for i=0,…,L. The probe is the evaluation determinant at z₁,…,z_L,t divided by the Vandermonde of just the z nodes. Its sign agrees with F after one overall choice: the full determinant divided by the full Vandermonde is a Schur polynomial positive at positive arguments. We use the classical bialternant and semistandard tableau formulas (e.g. [Grinberg’s notes on symmetric polynomials](https://www.cip.ifi.lmu.de/~grinberg/algebra/umn2019.pdf)).

At zero the Schur factor alone may vanish. Instead bound it relative to the norm of the probe's coefficients:

- Let λ correspond to the full exponent list in reverse order after subtracting (L,L−1,…,0); thus λ₁=a_L−L. Let ν=(λ₂,…,λ_(L+1)). The coefficient of t^a_i, up to sign, is the Schur polynomial S_(μ_i)(z) obtained by deleting exponent a_i; ν is the shape obtained by deleting the largest exponent.
- Each μ_i contains ν cellwise, since the reordered surviving exponent list is coordinatewise at least the list of the L smallest exponents. Restricting a semistandard tableau of μ_i to ν multiplies its weight by the inverse of a product of variables in [0,1]. Counting possible extensions gives S_(μ_i)(z) ≤ C_i S_ν(z), with C_i depending only on the exponent list (e.g. use max(1,L) to the number of extra cells).
- The full Schur polynomial S_λ(z,t) contains t^λ₁ S_ν(z) with nonnegative remainder: λ/ν is a horizontal strip and may be filled with the last alphabet symbol t. For no z nodes use the single monomial t^a₀ directly.

After division by the absolute coefficient sum the probe therefore has absolute value at least

    c · t^(a_L−L) · ∏_j |t−z_j|,

and its integral against F is bounded above by a constant times ε via two integrations by parts.

As in the [peak estimate](https://github.com/eliottcassidy2000/math/commit/e77932d64b4f4f3b2a5bc9d0e0cb42917d56b535), on an interval of length Δ/(4k), F has absolute value ≥Δ/4 and the distance to every sign-transition zero is ≥Δ/(8k). Also t≥Δ/(8k): F vanishes at zero, its peak absolute value is at least Δ/2, and it is k-Lipschitz. Multiplying these estimates gives ε≥c' Δ^(a_L+2)=c' Δ^s_(L+1)≥c' Δ^S. There is no lower bound on part spacing or on the smallest positive part.

## Sharpness at every fixed cut pattern

At a strictly positive distinct sorted list, the Jacobian of the h proper cut sums, total and all q−1 sampled powers is square and nonsingular. In a putative linear relation, a function of the form constant + Σ c_j s_j x^(s_j−1) is constant on each of the h+1 rank blocks. Rolle gives at least q−1 positive zeros of its derivative inside the blocks. But a nonzero sum of at most q−1 distinct monomials has at most q−2 positive zeros, by the log-coordinate exponential-sum Rolle argument. Thus all its nonconstant coefficients vanish; the last block then forces the constant to vanish, and all cut coefficients vanish too.

The inverse function theorem now gives two distinct positive lists with exact agreement on cuts, total, and all samples except the largest, which differs. Scale both lists toward zero by δ, without translating. Their displacement is proportional to δ and their only sampled moment discrepancy is proportional to δ^S. They stay strictly ordered and have the same total within every pair. This proves the optimal exponent. The argument is for sparse **integer** samples on the closed interval; it makes no corresponding sharp endpoint claim for arbitrary real exponents.
