# MRB's even and odd optimal projections are provably different

Standalone mathematics pass 000074 (manifest PKE from 3SAT refutation; source methods excluded). This continues the MRB signed phase law, where all asymptotics concern an auxiliary conditional random model.

Let μ_P be the normalized two-coordinate law and G_P the centered Gaussian with its exact conditional covariance. Write δ²=log P/P. For a unit-variance limiting direction (ξ,ζ), i.e. ξ²+2ρξζ+ζ²=1 with ρ=√3/2, the total variation of the projected law from its own matching Gaussian satisfies
 TV(ξZ_R+ζZ_I, matching Gaussian) = δ² Q(ξ,ζ) K_4/24 + o(δ²)
uniformly over prefixes and directions, where
 Q(ξ,ζ)=∫_1^∞(√3 ξ/u²+ζ/u)^4du,
 K_4=E|G⁴−6G²+3|=4√6[r_- φ(r_-)+r_+ φ(r_+)], r_±=√(3±√6).
This is the leading even departure from Gaussianity; the odd reflection-TV correction from the preceding session occurs on the smaller σ4 scale.

## Optimize exactly
Use whitened direction x=ξ+ρζ, y=ζ/2, so x²+y²=1. Direct integral gives
 Q=9x⁴/7−8√3 x³y/7+54x²y²/35−8√3 xy³/35+11y⁴/105.
For x≠0 set s=√3 y/x. Then
 Q(s)=(1215−1080s+486s²−72s³+11s⁴)/[105(s²+3)²].
Q(−s)>Q(s) for s>0. Its derivative has the sign of
 3s⁴−35s³+108s²−81s−135.
After s→−s, Descartes' sign rule shows exactly one negative root (the signs are +,+,+,+,−); since Q'(0)<0 and the derivative far to the left is positive, this root is the unique global maximum up to reversal of the linear direction. Numerically s*=−0.7427548673…, Q(s*)=1.7501791265…, hence y/x≈−0.42883. Its exact defining polynomial and uniqueness do not depend on numerical optimization. The reflection-skew optimum from the prior session instead has y/x=(3−√33)/(4√3)≈−0.3961. These are genuinely different physical projections, despite having the same limiting covariance.

## Strengthening the fourth-order density expansion to total variation
Use the exact finite fourth tensor Σ_p w_p^{⊗4} of the normalized singleton coefficients, rather than first replacing it by its limiting prime integral. On the central Fourier disk of radius (log P)^6, log cos has sixth-order error bounded by O(δ⁴ |ξ|⁶) with a Gaussian envelope. The square of the quartic term contributes O(δ⁴ |ξ|⁸) with the same type of domination. The exact covariance of the whole tail differs from the singleton covariance by O(σ4²), negligible. The higher-order Walsh density error is bounded in Fourier by |ξ|·O(σ4), smaller than δ² by a polynomial factor, even after log-power integration. As in the previous odd-TV theorem, the archived Fourier envelope controls the remaining frequencies. Therefore the density's uniform error after the exact finite fourth-tensor Gaussian correction is o(δ²/log P); no rate assumption about prime-number asymptotics is needed.

The physical tail outside radius √(C log P) is superpolynomially small by the subgaussian singleton bound and the uniform o(1) higher-Walsh shift; the Gaussian polynomial correction has the same tail property. Integrate the sup error inside the disk of area O(log P) to obtain L¹ error o(δ²). Now the exact covariance and scaled quartic tensor converge to their limiting values, giving convergence in L¹ for their Gaussian polynomial approximant. Marginal projection is an L¹ contraction uniformly over directions. The projected limit correction is −δ²Q H_4(x)φ(x)/12, after unit-variance normalization. Half its L¹ norm gives the displayed total variation. For K_4, split at the four real roots of H_4 and use (H_3φ)'=−H_4φ; the stated exact integral follows.

This proves a two-dimensional counterpart: TV(μ_P,G_P) is δ²/24 times the L¹ norm of L_4 g_Σ plus o(δ²), though the optimal projection formula needs no multidimensional integral evaluation.

Archive roots: the 9/4 diagonal matrix rail (here an exact rational quartic after whitening), the old 3/5 threshold and fourth-power completion, and the MRB/Gauss phase-curvature peak (different nonlinear criteria select different peaks). The peer square-margin exact common-cut criterion similarly distinguishes an optimal single volume from a different flexible optimum. Here the optimum changes when the target statistic changes, not due to an arithmetic coincidence.

Previous proofs https://github.com/eliottcassidy2000/math/commit/89fc0022d1551e863626e9eb0acaac9ed1728b67 and https://github.com/eliottcassidy2000/math/commit/36f130cf2f40822537e1843c72032ba6c47a9a16 .
