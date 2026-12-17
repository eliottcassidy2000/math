# Keep the two endpoints together: a stronger inverse-discrepancy wedge

[Hadamard's trilinear wedge](https://github.com/eliottcassidy2000/math/blob/4448aaba07a188756e1fb46193388025a982fad5/research/hardy-littlewood-inverse-discrepancy-trilinear-wedge.md) applies a Fourier sawtooth approximation to the two ends of the very same marked interval. Their *signed difference* supplies a gain even for the first nonzero Fourier frequencies. The hard product cutoff is retained.

## Consequences

For fixed positive epsilon, comparable divisor boxes are negligible **unconditionally for ab ≤ X^(28/27−epsilon)**, improving the 32/31 exponent. With the [Dirichlet-GRH thin-shore estimate](https://github.com/eliottcassidy2000/math/blob/188ae399d082f1ea714e0ff162d9076e9eff38cf/research/hardy-littlewood-deficit-modular-inverse-discrepancy.md), the entire product range **ab ≤ X^(39/38−epsilon)** is negligible with no aspect restriction, improving [45/44](https://github.com/eliottcassidy2000/math/blob/f8780ef641e680b1eb7478b032309adf1041b418/research/hardy-littlewood-inverse-full-product-cutoff-under-grh.md). The associated remaining quotient exponents are 26/27 (comparable) and 37/38 (general, conditional), with a fixed epsilon loss. None of these statements controls the residual beyond the cutoff.

## The signed endpoints before absolute values

In a dyadic box put P=AB and L=max(A,B), and let R=max(1,P/X). For a Fourier block |h|~J the raw sawtooth coefficients have norm O(J^(−1/2)). In each term keep the common inverse phase and take the difference between the other two phases. For X≤t≤2X,

    e(ht/(2ab))−e(hX/(2ab))
     = πi h (t−X)/(ab) · ∫_0^1 e(h(X+s(t−X))/(2ab)) ds.

For J≤R and P≥X this gains O(J/R) at the level of the coefficient and its scaled derivatives in h,a,b. More formally, separate h into the coefficient bank, 1/(ab) into the two divisor banks, and bound the remaining phase by the same three-variable prefix partial summation as Hadamard. The factor JX/P is explicit and no new derivative loss is incurred. For J>R, or P<X, use the two endpoints separately. Thus the signed bank's effective norm is

    O(J^(−1/2) min(1,J/R))

with the same prefix cost. Use a Vaaler degree H=ceil(R X^κ) with κ a sufficiently small fixed positive constant depending on power slack. The two approximation errors do not have this signed cancellation, but their positive Fejer majorants have coefficients O(1/H), hence block norm O(sqrt(J)/H). The constant error O(P/H) is O(X^(1−κ)); all prefix partial summation costs are O(X^(3κ) log^O(1) X) as in the original wedge. Keep both hard product prefixes by the same Perron separation at a half-integer. The normalized phase and imaginary powers only change the weights within the permitted coefficient banks.

## Revised scales

The [corrected Dong–Robles–Zeindler trilinear theorem](https://arxiv.org/html/2601.00292v3#Thmtheorem1) gave the scale sqrt(P) L^(15/16+epsilon) J^(−1/8) for the original sawtooth bank. After pairing, J^(−1/8) min(1,J/R) is at most R^(−1/8). The Fejer blocks cost the same scale with J^(7/8)/H≤H^(−1/8)≤R^(−1/8). Thus the new scale, ignoring fixed power slack, is

    sqrt(P) L^(15/16) R^(−1/8).

For a nonnegligible product box below the claimed threshold the theorem's numerator condition is met: P≥X implies from this improved scale and L≥sqrt(P) that P≤X^(28/27) and R≤P^(1/28)≤L^(1/14), leaving room for H≤L^(1/10); for P<X use R=1. On comparable boxes the cost above is X^(1/8) P^(27/32) for P≥X, giving 28/27.

The [Bettin–Chandee trilinear estimate](https://arxiv.org/abs/1502.00769), in the same bank, now gives the sum of scales

    P^(17/20) L^(1/4) R^(−3/20)  +  P^(7/8) L^(1/8).

Indeed its J^(−3/20) term gains R^(−3/20) for both the signed and Fejer banks, while its other term is insensitive to the gain. After discarding the GRH thin shores, L≪P X^(−1/2+δ) for arbitrarily small fixed δ. For P≥X the first scale becomes P^(19/20) X^(1/40+δ/4), the second P X^(−1/16+δ/8). Both save a power for P≤X^(39/38−epsilon) when δ,κ are small enough. Below X the original scale with R=1 already saves. Uniformity in X≤t≤2X and in the hard product prefixes restores the quadratic log weight by the original partial summations.

## Archive routes

- [Terminal Gilbreath phase ratio](https://github.com/eliottcassidy2000/math/blob/e9a3d1983a12929c8782bf46614345267a4abff3/research/gilbreath-phase-mean-inverse-log-cancellation.md): the first correction disappears only if the signed neighboring terms are kept together. Here the inverse phase is shared exactly by the two endpoints.
- [Mixed work/count Mellin transform](https://github.com/eliottcassidy2000/math/blob/e9a3d1983a12929c8782bf46614345267a4abff3/05-knowledge/results/hamilton_shallow_wrap_mixed_mellin_beta_bias_20261210.md): two singular transform terms can have a removable singularity in their difference. The present cancellation is the elementary finite Fourier analogue, with the Fejer majorant separately priced.
- [Marked first-half-wave tournament probe](https://github.com/eliottcassidy2000/math/blob/e9a3d1983a12929c8782bf46614345267a4abff3/05-knowledge/results/tournament_first_half_wave_golden_prime_cost_20261208.md): signed contrasts select a genuine registered Fourier contribution, unlike averaging the labels. Here the contrast suppresses low frequencies while preserving the hard arithmetic window.

This improves a proved cutoff on the open Hardy–Littlewood sum; it is not a proof of the missing cancellation.

## If unshifted Möbius has a larger distribution level

Combine the paired bounds with [Euler's progressions-level reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/b1864134a39ccb8aa3fba4951360427602b32420/research/twin-inverse-product-cutoff-from-mobius-distribution-level.md). If unshifted Möbius has level θ in the maximal progression sense used there, omit A below L^θ up to fixed log factors. On the remaining boxes L≤P^(1/(1+θ)) up to logs. The two paired cost scales therefore remove, with fixed power slack, all products through the larger of

    14(1+θ)/(21+6θ)   and   17(1+θ)/(19+14θ)

as exponents of X, whenever that larger exponent exceeds one. The second Bettin–Chandee term imposes the weaker bound 8(1+θ)/(8+7θ). At θ arbitrarily close to one, the limits of the two exponents are 28/27 and 34/33, and the larger is 28/27. The crossover occurs at θ=91/94. The lower threshold θ>2/3 for any full-product gain is unchanged: at P≈X the effect of the endpoint damping has not yet grown. This concerns unshifted Möbius distribution with a product cutoff, not [Murty–Vatwani's shifted-Möbius hypothesis](https://doi.org/10.1016/j.jnt.2017.05.011), which retains the actual prime shift and can give a twin-prime theorem with its companion assumptions.
