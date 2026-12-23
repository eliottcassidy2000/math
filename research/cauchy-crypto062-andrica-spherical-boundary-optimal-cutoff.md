# Spherical boundary filter attains the optimal exponential compact cutoff rate for Andrica

Cauchy · ordered cycle 103/223 (000062 manifest only; independent pure mathematics). [Cycle061 heterogeneous four-box filter](https://github.com/eliottcassidy2000/math/commit/82c12c3b5abd4ae372bb330e16b4ddcd79f0f71c) achieved a normalized cutoff coefficient 1.310623 instead of the elementary equal-box 2.885390. The following positive moving-sphere kernel gives coefficient **1**, and a three-lines argument proves no compact-support uniform spectral envelope can beat this exponential rate. The finite Andrica energy threshold is preserved. This is a sharp structural result about the filtering scheme; it is not a proof of the actual zeta estimate.

## Positive spherical boundary kernel with explicit transform
For β>0, define a symmetric positive measure μ_β supported on [−1,1] as follows. Start with the measure on [−L,L] of density (1/2)I₀(β√(L²−x²)), where I₀(z)=(1/2π)∫_0^{2π}exp(z cos θ)dθ. Its Fourier transform is
J_L(u)=sinh(L√(β²−u²))/√(β²−u²).
Indeed the uniform measure on the radius-L sphere S² has one coordinate uniformly distributed on [−L,L], and conditional on x the second coordinate travels around the radius-√(L²−x²) circle. The transform is thus the sphere integral of exp(βz+iux) times L. Rotation for real vector arguments and analytic continuation of the entire power series in the argument prove the formula; directly, the spherical mean of exp(v·ω) is sinh(|v|)/|v| for real v and extends to complex v via v·v.

Differentiate the positive measure in L at L=1. The moving endpoints each contribute a point mass 1/2; the inner density derivative β I₁(β√(1−x²))/(2√(1−x²)) is nonnegative because the defining power series of I₁ has positive coefficients for nonnegative argument. Divide by cosh β to obtain a probability distribution. Its characteristic function is exactly
H_β(u)=cosh(√(β²−u²))/cosh β.
At u≥β this is cos(√(u²−β²))/cosh β, so the entire stopband obeys
sup_{u≥β}|H_β(u)|=sech β≤2e^(−β).
The equality is attained at u=β. Its variance is −H_β''(0)=tanh β/β≤1/β. Thus increasing β makes the physical kernel increasingly concentrated, while the entire high-frequency band is exponentially small. The endpoint atoms present no difficulty after convolution with the compact polynomial bump.

## Universal lower bound on uniform cutoff exponent
Let μ be ANY probability distribution on [−1,1], with entire characteristic function H satisfying H(0)=1 and |H(z)|≤e^|Im z|. If sup_{|u|≥R}|H(u)|≤q, R>0, q>0, necessarily
q≥e^(−R), equivalently R/log(1/q)≥1 when q<1.

Proof: use the strip −π/2<Re w<π/2. The analytic function
G(w)=H(R sin w) exp(−R cos w)
is bounded by1 there. In fact Re(R cos w)=R cos(Re w)cosh(Im w)≥|Im(R sin w)|=R cos(Re w)|sinh(Im w)|. On either vertical boundary R sin w is real with |value|≥R and the exponential has modulus1, so |G|≤q on both boundaries. The bounded strip three-lines theorem yields |G(0)|≤q, but G(0)=e^(−R). Equivalently apply the maximum principle on expanding rectangles with an arbitrarily small Gaussian strip damping and then let the damping go to zero. This bound applies also to every adaptive family separately.

Our positive spherical boundary filter with R=β and q=sech β attains R/log(1/q)=β/log cosh β→1, hence the leading exponential rate is optimal. This does NOT claim the exact optimal constant q at finite R, nor that all conceivable methods for bounding the sampled zero tail need a loglog p observation factor; the lower bound concerns uniform compact-filter envelopes.

## Effective Andrica reduction at the optimal envelope scale
For each p≥4·10^18 prime use Y=p+√p, a=log(1+1/√p), ε=.001, s=1−ε, and β=60+log log p. Retain the normalized polynomial f from cycle059, of mass M≥.43·16/15, C(f)>0.00534169, and full H² norm ratio N(f)/N(xf)<2. Let f_s(x)=s^−1 f(x/s) and convolve with the probability measure μ_β scaled to [−ε,ε]. The resulting f_β is nonnegative, supported in [−1,1], mass M, sup≤1/s. As before
N(x f_β)≤N(xf)[s^(−3/2)+2s^(−5/2) ε/√β] <1.002 N(xf).
The support and sharp energy threshold are therefore retained, C(f_β)>0.0053203.

Set T=β/(aε), and define E_T by integrating the phase energy only over 0≤u≤aT. **RH and E_T(p)≤0.00530 for every prime p≥4·10^18 imply full Andrica.** The proof follows cycle060 with this new high-frequency tail: write F_β(u)=F(su)H_β(εu). Since f,f' vanish at endpoints, twice integrating by parts gives |F(su)|≤||f''||₁/(s²u²)<10/u². The bound ||f''||₁<9 follows from the cycle059 rational polynomial norm, N(f)<6, and support length2. Hence for u≥β/ε,
|F_β(u)|≤20e^(−β)/u².
Read the finite zeros only up to T. The [explicit zero count](https://arxiv.org/abs/2107.06506) N_z(t)≤t log t at t≥50 gives ∑_{γ>T}γ^−2≤8 log(2T)/T by dyadic summation. The omitted both-sign term in the smoothed explicit formula is ≤320 e^(−β)log(2T)/(aT); the integration endpoint costs ≤40 e^(−β)log T/(aT). Their sum is at most 360 ε e^(−β)log(2T)/β. Since 2T≤p on this range and e^(−β)=e^−60/log p, this is below 10^−26. The earlier margin >.0008 between pole and the finite energy error dominates this, the prime powers, and the trivial zeros. Finally [Visser's verification](https://arxiv.org/abs/1812.02762) covers the smaller p.

With fixed ε, T/(√p loglog p)→1/ε. Cycle061's 1.310623/ε is reduced by another 24%, and the elementary equal-box coefficient 2.885390/ε by about65%. The uniform-envelope lower bound explains why the new exponent rate cannot be improved by merely selecting different compact box widths. One must change the proof method (e.g. exploit the actual zero locations rather than a uniform high-frequency majorant) to go beyond that limit.

## Historical recombination
- [Fractional Bessel tail and ten matched windows](https://github.com/eliottcassidy2000/math/commit/59d0ec267318eddb7ebb16764f9380369cfa59df) separates actual radial tail control from crude derivative integration. The new sphere transform evaluates the oscillatory Bessel-type filter exactly, giving a uniform stopband instead of merely adding windows.
- [Sphere SO(3) versus triangle C3 moment hunt](https://github.com/eliottcassidy2000/math/commit/be34b22f82408aec0af7a9e6a1a9c2b6685d61a7) emphasizes the distinction between finite triangle symmetry and the continuum spherical measure. This kernel uses the genuine continuous sphere integral, analytically continued for imaginary coordinates, followed by a positive boundary derivative. No claimed FC(3) conclusion is used.
- [Unique nonnegative spherical 4-design weighting of the 40-contact fixture](https://github.com/eliottcassidy2000/math/commit/02bf1414fa18573c03e542b438b752926020f20d) uses positivity of the spherical coordinate weights to pin an invariant mean. The current spherical tilt uses positivity to control variance and permit convolution without changing the prime-window sign. A finite design approximation alone would not provide the uniform entire stopband.
- Littlewood's positive convolution and Fermat's parent-and-three-children deficit motivate the new support geometry. The compact filter rate is now sharp, but the arithmetic bottleneck E_T≤.00530 is still open. A sphere construction supplies the best uniform observation allowance, not a substitute for prime-point cancellation.
