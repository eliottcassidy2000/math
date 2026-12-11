# An exact log-periodic tail inside the continuum window class

The [moving-center inverse](https://github.com/eliottcassidy2000/math/blob/1b0baa414a298614deb2f0c574780ba70ce7bddd/05-knowledge/results/ramanujan_grh_moving_center_log_residual_mellin_inverse_20261211.md) gives that the subtracted residual area converges precisely when S times the integrated tail converges. An abstract decreasing tail is not sufficient to decide whether failure is possible inside the Paley–Wiener window class. Here it is possible even when the physical density and the Fourier profile are both nonnegative. The construction does not give an optimizer.

Take angular frequencies and let W be any bounded positive real periodic function on R, bounded below away from zero. Define

    F(y) = C ∫_0^1 t² W(log t) sinc⁴(ty/8) dt,

where sinc(u)=sin(u)/u and C makes F(0)=1. Each summand is the transform of the convolution of four centered uniform probability densities on [-t/8,t/8]. Thus F is the transform of a nonnegative probability density on [-1/2,1/2]; this density is continuous since the density at each scale is bounded by 4/t and the mixing weight is O(t²). Also F is real even, nonnegative on R and entire by compact physical support. It has finite J and log-weighted J by the estimates below.

Substitute u=ty/8 (y>0). With s=log(y/8),

    y³ F(y) = 8³ C V(s) + O(1/y),
    V(s) = ∫_0^∞ u² sinc⁴(u) W(log u−s) du.

The O(1/y) is uniform: the omitted tail of the u-integral is bounded by ∫_(y/8)^∞u^(-2)du. Therefore the actual integrated tail obeys

    S ∫_S^∞ y |F(y)| dy = 8³ C U(log(S/8)) + O(1/S),
    U(s) = ∫_0^∞ e^(−v) V(s+v) dv.

No Fourier mode of W is lost in this operation. To see this, the spatial mixture reads each mode e^(iξ log t) by reflection s↦−s and multiplication by

    I(ξ) = ∫_0^∞ u^(−2+iξ) sin⁴(u) du
         = [4·2^(1−iξ) − 4^(1−iξ)] A(1−iξ)/8,
    A(z) = ∫_0^∞ (1−cos u)u^(−1−z)du
         = π/[2 Γ(1+z) sin(πz/2)]  (0<Re z<2).

The trigonometric expansion is sin⁴u = [4(1−cos 2u)−(1−cos 4u)]/8. For A, insert the Laplace integral for u^(−1−z) and do the u-integral: it is 1/[t(1+t²)]. The remaining beta integral gives the formula. The two complex terms in the bracket have magnitudes 8 and 4, so I(ξ) never vanishes for real ξ. In particular I(0)=π/4. The last exponential integration supplies the further nonzero factor 1/(1+iξ) on the reflected frequency.

Hence U is nonconstant for every nonconstant periodic W (under equality almost everywhere). For example W(s)=1+(1/2)cos s makes the resulting continuum window have finite weighted cost and an honest sinusoidal integrated-tail defect at infinity. The absolute area then fails to converge, by the preceding Tauberian equivalence. More explicitly, its asymptotic oscillation is multiplied by the nonzero response of the positive log kernel at the same frequency. These are not abstract adversarial envelopes: they are generated as positive mixtures with the same compact physical width as the optimization.

A variant separates another necessary condition. Shrink the sinc scales into a support of radius a<1/2 and multiply F by cos(b y), with 0<b and a+b≤1/2. The physical density stays nonnegative (the two translates get weight 1/2), and the Fourier sign has bounded discrepancy on all intervals since F is strictly positive on R. The weighted tail still has nonconstant U, up to multiplication by 2/π. Indeed |cos(by)|−2/π has a bounded primitive; integrate it against y^(-2)V(log(y/8)) for the single-mode example, where both V and V′ are bounded. The oscillatory integral is O(S^(-2)) before multiplying by S. Thus even all-interval sign balance, compact support, and positivity of the density do not imply the tail limit. To use optimality one needs more than these consequences, such as the [full passband first variation](https://github.com/eliottcassidy2000/math/commit/e8bcb03fa4646e358527d24272265e9b12ea922b).
