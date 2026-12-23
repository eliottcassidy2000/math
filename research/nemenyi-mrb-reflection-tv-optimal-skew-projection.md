# MRB reflection asymmetry has exact TV scale and an optimal real direction

Standalone pure mathematics pass 000073 (manifest DNF-learning PKE; source methods excluded). A mathematical statistic of the earlier signed radical model, not a security method or a claim concerning the original untwisted constant.

For the conditional standardized two-coordinate MRB tail Z_P, write μ_P for its law, μ_P^− for reflected law of −Z_P. In the signed normalization of previous proofs,
 TV(μ_P,μ_P^−) = |β_P| σ4 K+o(σ4),
uniform over all prefixes, where
 K=E|G³−3G−√3(G²−1)H|, G,H independent standard normals.
The constant is a strictly positive finite explicitly Gaussian integral. This compares reflection within a known, centered conditional distribution; it does NOT compare uncentered distributions with different prefixes.

For observing one linear direction ξZ_R+ζZ_I with limiting variance one, its reflected TV is
 |β_P| σ4 |ξ| (ξ+ρζ)² K_1+o(σ4),
 ρ=√3/2, K_1=E|G³−3G|=2φ(0)+8φ(√3),
where φ is the standard normal density. The best direction achieves
 M K_1,  M=max_{x²+y²=1}|x²(x−√3 y)|
          =(1−√3 t*)/(1+(t*)²)^(3/2),
 t*=(3−√33)/(4√3).
The full-vector constant K is at least this value by data processing. The imaginary-only and real-orthogonal reads have zero on this leading skew scale even though they have nonzero even variation.

## L¹ strengthening of the odd-density correction
Let S be the exact singleton vector with covariance V_P and let C_P=Σ_p r_p w_p, where r_p are the normalized real weights in L_R and w_p the exact singleton coefficient vectors. Then uniformly in prefix V_P→Σ and C_P→(1,ρ). The exact tangent identity from the previous proof shows that the odd density admits the following *finite-parameter* approximant:
 −β_Pσ4 ∂_R[( (C_Pᵀ V_P^−1 x)^2−C_Pᵀ V_P^−1 C_P )g_(V_P)(x)].
Here the Wick subtraction is essential, since the observed singleton weights are not precisely the limiting Gaussian weights.

On the central disk |ξ|≤(log P)^6, expand the exact tangent sums, keeping V_P,C_P (so no unknown rate of Gaussian covariance convergence enters). With δ²=log P/P, max_p||w_p||=O(δ), Σ r_p²=1, the first tangent sum differs from ξ·C_P by O(δ²|ξ|³), by Cauchy–Schwarz and the maximum weight; the diagonal second sum is O(δ²|ξ|²). The cosine product differs from exp(−ξᵀV_P ξ/2) by O(δ²|ξ|⁴) times a Gaussian envelope. Combining these estimates gives a weighted Fourier L¹ error O(σ4 δ²) from the singleton tangent approximation. The nonlinear Taylor error and higher-Walsh remainder are σ4 times a polynomially decaying quantity, even after the central disk's log-power volume (by the explicit coefficient-error bounds). Outside the disk the previous uniform Fourier envelope is superpolynomially small. Therefore the odd density differs from its finite-parameter approximant in sup norm by o(σ4/log P).

For the physical tail outside radius R=√(C log P), the singleton vector is subgaussian uniformly in prefixes (Hoeffding's bound with bounded total squared coefficients), while the normalized higher Walsh remainder is deterministically o(1). Thus both μ and its reflection have total tail O(P^−K0) for arbitrary fixed K0 by choosing C large. The Gaussian polynomial approximant has the same property. On the disk of radius R, integrate the sup error over area O(log P); the result is o(σ4). This establishes L¹ convergence of the scaled odd density to the limiting derivative, since the finite-parameter Gaussian polynomial converges in L¹. Taking absolute values and integrating gives the first TV formula; differentiation of the bivariate Gaussian and whitening its second coordinate gives the polynomial defining K.

## Optimal one-dimensional direction
The same L¹ expansion passes to any one-dimensional marginal by total variation contraction (uniform over unit directions). For the Gaussian projection S=ξG_R+ζG_I with variance one, conditional expectation gives
 E[G_R²−1 | S]=(ξ+ρζ)²(S²−1).
Pushing forward the signed ∂_R derivative contributes ξ times the corresponding one-dimensional derivative, so the absolute coefficient is exactly |ξ|(ξ+ρζ)². The Hermite L¹ integral is 2φ(0)+8φ(√3) by splitting at 0 and ±√3 and integrating the derivative of (x²−1)φ(x).

Put x=ξ+ρζ and y=ζ/2, so ξ=x−√3 y and x²+y²=1. The maximization becomes the expression stated above. If x=0 it vanishes. Otherwise t=y/x and differentiate (1−√3 t)/(1+t²)^(3/2); its two nonzero stationary candidates satisfy 2√3 t²−3t−√3=0. The negative root gives the larger absolute value (alternatively for t≥0 change to −t, increasing |1−√3t|, and optimize on the negative half-line). This proves the optimal projection formula without a numeric search.

Three archive roots: the Pythagorean anisotropic covariance with hidden half-axis, the MRB smooth-TV long-prime window (here the exact reflection asymmetry is much smaller), and the 3→5 phase-selector split (a single read discards the orthogonal Hermite residue). Fermat's Pollock trace repairs likewise distinguish an optimal aggregate read from the whole marked geometry.

Preceding odd-density result https://github.com/eliottcassidy2000/math/commit/53027fd8c962b7aa13d7dcdf44cffa7229d9c565 .
