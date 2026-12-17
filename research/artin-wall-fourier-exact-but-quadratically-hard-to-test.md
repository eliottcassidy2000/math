# The wall-profile Fourier inverse can require quadratically many samples

The [exact Fourier reader](https://github.com/eliottcassidy2000/math/blob/5366f463ff8799e5304b8370fc01fc82a4423b17/research/artin-wall-profile-fourier-spectral-and-regular-variation-decoder.md) identifies the Gaussian variance from the law of a symmetrized rounding error. On finite observations this inverse is not uniformly stable, even for finite strip profiles. There is a two-profile family where the Gaussian variances differ by a fixed constant, but a nontrivial test requires order m² independent draws when one profile has m short strips.

Normalize a symmetrized draw by sqrt(2) to have variance one. Put X=(U²−1/3)/(2/sqrt(45)) with U uniform on [0,1], and let W=(X−X')/sqrt(2). Choose τ=1/1000. Compare the standard normal law P with Q_m, the law of

    sqrt(1−τ) G + sqrt(τ/m) (W_1+⋯+W_m).

These are permissible profiles: zero retained weights versus m equal surviving weights, with Gaussian shares 1 and 1−τ. All displayed summands are independent. An estimator of the Gaussian share to error less than τ/2 with success probability bounded away from one half on the successful side would give a test of this pair.

## Lower bound by smoothed replacement

Let g be the standard Gaussian density and g_s the centered Gaussian density of variance s²=1−τ. Write ||v||_*²=∫v(x)²/g(x) dx. There is a constant C, independent of m, such that

    ||g_s^(4)(·−y)||_* ≤ C exp(3 y²).

Indeed differentiating a Gaussian gives a fixed degree-four polynomial times g_s. In the squared weighted integral use (x−y)²≥3x²/4−3y², so the Gaussian part is bounded by exp(−x²/4+3y²/s²); absorb the remaining polynomial in y into exp(6y²) before taking the square root.

Replace the m scaled W's by independent normals of variance τ/m, one at a time. In a single replacement write S for the sum of the other scaled summands. The two removed terms v have the same first three moments (both centered, variance τ/m, symmetric). Taylor-expand g_s(·−S−v) in v through degree three; these terms cancel after expectation. By the integral remainder and the displayed norm bound, the difference is at most

    C E[exp(6S²)] × Σ_(two v laws) E[|v|⁴ exp(6v²)] = O(m^(−2))

in ||·||_*. Here W is bounded by 3 and centered, so Hoeffding's inequality and the Gaussian moment-generating function give S a subgaussian variance proxy at most 9τ. In particular E exp(6S²) is uniformly bounded (12·9τ<1). The scaled bounded or Gaussian step has the stated fourth-moment bound directly. Sum the m replacements to get χ²(Q_m||P)=O(m^(−2)). For n independent draws, the chi-square divergence is (1+χ²(Q_m||P))^n−1. If n=o(m²) it tends to zero, and so does total variation. With a sufficiently small constant multiple of m² the same bound keeps the error bounded away from zero.

## Matching read for this pair

Directly from E[U^(2k)]=1/(2k+1), X has fourth cumulant −6/7 and W has fourth cumulant −3/7. Thus at any fixed nonzero frequency t (for instance t=1),

    log E_Q cos(tY) = −t²/2 + κ₄(W) τ² t⁴ /(24m) + O(m^(−2)).

The centered normal has the first term only. The two means differ by a nonzero constant times 1/m; averaging bounded cos(tY) separates them with fixed small error in O(m²) independent draws (Hoeffding). This is a sharp order for the specified two-profile population experiment, not an estimator for arbitrary profiles with an unknown number of strips. In particular no fixed uniform sample budget works across the unrestricted family, despite exact Fourier identifiability.

The mechanism differs from the [exact finite cumulant budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cc00c07fc1e56d20cd1c3a4a84d1f90e08645400/research/artin-wall-finite-cumulants-sharp-profile-budget.md): knowing one expectation exactly and estimating it to error of order 1/m are different observations. This experiment is on the scalar wall-profile limit, not a theorem about jointly growing arithmetic parameters.
