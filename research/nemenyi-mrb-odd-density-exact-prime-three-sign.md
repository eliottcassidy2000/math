# MRB's odd density part has an exact smaller-scale asymptotic

Standalone pure math pass 000072 (manifest PKE worst-case equivalence; source methods excluded). The fourth-order correction of the signed MRB law is even; the odd part isolates the much smaller true nonlinear skew without having to resolve an arbitrarily long even Edgeworth expansion first.

Use the same conditional centered signed anisotropic normalization Z_P=(Z_R,Z_I), β_P=a²η(2)/(2c_R(P)), σ4, and limiting covariance Σ with correlation ρ=√3/2. Let f_P be its conditional density, g=g_Σ. Then uniformly over all prefixes and with every fixed density derivative in sup norm,
 (f_P(x)−f_P(−x))/2 = −β_P σ4 ∂_R[(x_R²−1)g(x)] + o(σ4).
The sign of β_P is the observed prime-3 sign. This resolves the odd density at a scale smaller than log P/P even though the full even correction on that larger scale is nonzero. It is not a skewness claim for the untwisted constant itself.

## Exact Fourier identity bypasses the even terms
Let S be the exact centered singleton vector, symmetric under sign reversal. Let H be the higher-Walsh correction. The previous proof actually gives polynomially small errors beyond its leading quadratic term:
 H_R=β_P σ4(L_R²−1)+H'_R, H_I=H'_I,
 with ||H'||₂=o(σ4/log^N P) for each fixed N; this follows from the explicit O(P^−5) unnormalized coefficient-error bound and the higher-order square-sum bound in that proof. Also ||H||₂=O(σ4).

Write φ_P(ξ)=E exp(i ξ·(S+H)). Taylor to first order in H gives uniform error O(|ξ|²σ4²+|ξ| ||H'||₂), so
 Im φ_P(ξ)=β_P σ4 ξ_R E[e^(i ξ·S)(L_R²−1)]+error,
because the expectation on the right is real by the global sign reversal (and E e^(i ξ·S) is real). Define r_p=1/[(p²−1)σ4], θ_p=ξ·w_p with exact singleton vectors. At frequencies where all |θ_p|≤π/4 the independent-sign product formula gives exactly
 E[e^(i ξ·S)(L_R²−1)]
 =−(∏_p cos θ_p)[(Σ_p r_p tan θ_p)²−Σ_p r_p² tan² θ_p].
Indeed L_R²−1=2Σ_{p<q}r_p r_q ε_p ε_q, and inserting a named sign multiplies the product by i tan θ_p. The bracket is O(|ξ|²) uniformly by Cauchy–Schwarz, and the product is O(exp(−c|ξ|²)) on the slowly growing central disk |ξ|≤(log P)^6. At each fixed ξ, uniformly over prefixes, the first tangent sum converges to ξ_R+ρξ_I, the last sum to zero, and the cosine product to exp(−ξᵀΣξ/2). The weighted Gaussian envelope gives convergence in all polynomially weighted L¹ norms on that disk after division by β_P σ4 (β_P is uniformly bounded above and separated from zero). The Taylor errors integrate to o(σ4) on the same disk by the polynomial rates just given.

Outside the disk the archived conditional Fourier envelope O(exp(−c√|ξ|/log(2+|ξ|))) is superpolynomially small in P, even after polynomial weighting. Hence the Fourier transform of the odd density is asymptotic to
 −i β_P σ4 ξ_R (ξ_R+ρ ξ_I)² exp(−ξᵀΣξ/2).
The Gaussian identity E[e^(i ξ·G)(G_R²−1)]=−(ξ_R+ρξ_I)² exp(−ξᵀΣξ/2) and the transform convention for −∂_R give the claimed inversion. This proof retains the exact even singleton law throughout rather than subtracting a Gaussian approximation that would have insufficient precision.

## Consequences
At a point x the leading odd density is the Gaussian times the polynomial
 β_P σ4 [x_R(x_R²−3)−√3(x_R²−1)z],
 with z=(x_I−ρx_R)/(1/2). Consequently the asymmetry is not solely a univariate Hermite skew: it includes the named orthogonal Gaussian residue. For any compactly supported smooth odd test even a single exact probe yields this sign, with error o(σ4), provided its integral against the displayed polynomial is nonzero. The standardized third moments from the previous proof are precisely the corresponding moments of this signed correction.

Archive roots: the 8→4 overlap of even and odd tournament tilings, the earlier 1/8 wedge reflection (odd component isolates the sign of the marked boundary), and the prime-3 Borromean/tetrahedral marked sign that survives quotienting. The peer Pollock exact odd tangent-moment law likewise isolates odd information beneath the larger even mass. Here Fourier inversion proves the full signed density correction, not just the moment.

Preceding proof https://github.com/eliottcassidy2000/math/commit/c81a003192bf3d70110f7e3f1510c1d5fae85f06 .
