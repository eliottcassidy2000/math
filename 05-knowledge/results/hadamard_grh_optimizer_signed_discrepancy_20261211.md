# Optimal GRH window: bounded signed discrepancy at every interval

The [moving-center inversion](https://github.com/eliottcassidy2000/math/blob/1b0baa414a298614deb2f0c574780ba70ce7bddd/05-knowledge/results/ramanujan_grh_moving_center_log_residual_mellin_inverse_20261211.md) sees the absolute spectral envelope. The unconstrained, real-even extremal problem also gives a signed restriction with a different source: first variation at the continuum optimizer. This is not a statement about signs of the sampled arithmetic zero contributions.

Normalize the physical support to [-1/2,1/2] and use the angular-frequency Fourier convention. Let F be the transform of a real even signed density of mass 1 and finite J(F)=∫_0^∞ y|F(y)|dy. Let F_* minimize J with these constraints, and put σ=sgn F_*; real zeros are isolated and can be ignored in integrals. (Existence is in the [signed budget note](grh_adaptive_signed_uniform_two_term_budget_20261210.md).)

## The dual sign is flat throughout the physical interior

For any real even Schwartz test B with transform supported in (-1/2,1/2), B−B(0)F_* is an admissible variation. Since F_*(0)=1, analyticity makes F_* nonzero almost everywhere, and the difference quotients are dominated by the integrable weighted magnitude of the variation. Vanishing of the first variation gives

    ∫_R |y|σ(y)B(y)dy = 2J_* B(0).

The same holds for non-even and complex tests by parity and linearity. Thus the Fourier transform of the signed weight |y|σ(y) is *constant as a distribution across the entire open passband*, not just at zero. In particular, for every Schwartz kernel K whose Fourier transform is compactly supported there,

    (|.|σ)*K(Y) = 2J_* K(Y).

The identity also holds with K replaced by z^j K(z) for any j; differentiating its Fourier transform does not enlarge its support. There is no assertion at the endpoints of the physical support.

## Removing the weight costs nothing at large heights

For any such K and any positive integer m,

    (σ*K)(Y) = O_(K,m)((1+|Y|)^(-m)).

For Y large positive, write z=Y−y and split at |z|=Y/2. In the inner range |Y−z|=Y−z and finite division gives the exact remainder:
    
    (Y−z) Y^(-1) Σ_(j=0)^(m−1) (z/Y)^j = 1−(z/Y)^m.

Multiply by σ(Y−z)K(z) and integrate. The remainder costs at most Y^(-m)∫|z|^m|K(z)|dz. Outside that range, all truncated-polynomial errors are negligible by Schwartz decay. Every term of the reconstructed weighted convolution is exactly 2J_* Y^(-j−1) Y^j K(Y), hence rapidly decreasing. Negative Y follows by reflecting the kernel. In the language of the metagraph, dividing the signed relay does not discard the phase: you transport the successive moment channels before dividing.

Take such a K with integral one. On every real interval I, uniformly and not just on average,

    |∫_I σ| ≤ ||σ*K||_1 + 2∫_R |zK(z)|dz.

Indeed the first term bounds the signed average on the blurred interval and the second bounds the L1 difference between the interval and its blurred copy (use a reflected kernel if necessary). Thus on **every** sufficiently long interval the positive and negative sets occupy half the length up to an absolute additive constant, and every interval longer than that same constant contains a sign-changing zero. No asymptotic about zero spacings is needed. The argument applies to any real-even optimizer, and the proof supplies a family of higher-order phase-balance identities, not just a single tail average.

## Exact cost of switching a sign and using the moving-center measurement

For any other admissible real-even F, take F−F_* itself as a variation; it has finite weighted norm and value zero at the origin. The same differentiation gives ∫_0^∞ yσ(y)F(y)dy=J_* and therefore

    J(F)−J_* = 2∫_{F(y)σ(y)<0, y>0} y|F(y)|dy.

The wrong-sign spectral mass is exactly the optimization loss, not just a lower bound. An exact moving-center residual for F_* recovers y|F_*| by the cited Mellin inversion. This determines F_* even though the inverse itself reads an absolute envelope: the recovered values of F_*^2 on the positive real axis determine its entire square, and F_*(0)=1 fixes the entire square-root sign. This is exact recovery, not a stable division estimate at zeros. The bounded discrepancy is a new necessary constraint on the continuum extremal geometry; none of these statements yields cancellation for Dirichlet zeros.
