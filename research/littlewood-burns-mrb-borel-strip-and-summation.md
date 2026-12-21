# The divergent Burns jet is Borel summable to the actual MRB family

Gauss's [sharp Gevrey calculation](https://github.com/eliottcassidy2000/math/blob/63e2e87a8adb95855085ffb96f47d7dca8e5ccf3/research/gauss-burns-mrb-gevrey-two-pi-borel-radius.md) locates the first singularities of the Borel transform at ±iπ. This does not preclude summation along the positive axis. In fact the Borel transform extends to the entire strip |Im ξ|<π, and its ordinary positive-axis Laplace sum is exactly Burns's C(a), for every real a>0.

The source inputs are [Burns's word-complexity family](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM), his [odd Abel–Plana kernel](https://www.academia.edu/175280204/A_Convergent_Greedy_Residue_with_Geometry_Ramanujan_and_Michele_Nardellis_Version), and [Erdős's right-smooth endpoint](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md). This concerns the analytic deformation, not rationality of C(1).

## One cube edge

Put z=2+it, b=1/z and x=z−1. Define
    U(z,ξ) = Σ_(k≥1) binom(b,k)(xξ)^k/k! .
At each z this is entire in ξ. Its derivative is bx times the confluent hypergeometric series with parameters (1−b,2) at −xξ. Equivalently, by expanding the exponential and integrating the beta integrals term by term,
    ∂ξ U(z,ξ) =
      bx/[Γ(1−b)Γ(1+b)] · ∫₀¹ exp(−x ξ s) s^(−b)(1−s)^b ds.           (1)
This also works at 2−it. Here Re b lies in [0,1/2], the gamma prefactor is uniformly bounded, |bx|≤1, and the modulus of the power density is at most s^(−1/2). On any compact subset of |Im ξ|<π, both U and its derivative have bounds O_K(exp(|t| sup_K|Im ξ|)), using the segment from 0 to ξ. For nonnegative real ξ the bounds improve to |∂ξ U|=O(1), |U|=O(ξ), uniformly on both vertical rays, since Re x=1. For t≤1, the difference of U at the two rays is O(t ξ(1+ξ)) on that positive axis: differentiate (1) with respect to z in a fixed neighborhood of the short segment, keeping Re x>0. Derivatives of the powers insert only integrable logarithms, and the exponential derivative costs at most another factor ξ. The same difference is O_K(t) on each compact ξ-set.

## Fold before reconstruction

Define on the strip
    B(ξ) = ½U(2,ξ) + (i/2) ∫₀∞ [U(2+it,ξ)−U(2−it,ξ)]/sinh(πt) dt.  (2)
The bounds above prove local normal convergence and holomorphy. Its kth ξ derivative at zero is C^(k)(0+)/k!: the derivative inside (2) is the kth parameter derivative of the original edge, divided by k!. Alternating Abel–Plana starting at the even index 2 gives the same expression for C^(k)(a) at a>0. Passing to the right endpoint is justified by the polynomial vertical bound on the differentiated edge, uniform for 0≤a≤1, and right smoothness. In detail, the factor (1+a(z−1))^(1/z−k) is uniformly bounded for k≥1 because its base has real part at least one, and the remaining factors grow polynomially in |t|; the difference of the two vertical terms vanishes to first order near t=0 uniformly in a. Thus (2) is the analytic continuation of the Borel transform Σ C^(k)(0+) ξ^k/(k!)².

## Positive-axis Borel sum

For each z on the two rays,
    ∫₀∞ e^(−u) U(z,au) du = (1+a(z−1))^(1/z)−1.                    (3)
For a fixed z this is the elementary Borel–Laplace identity for the binomial series: termwise integration proves it first for |a(z−1)|<1. Both sides are analytic as functions of w=a(z−1) on Re w>0, by (1) and the exponential bounds there; hence it holds throughout that half-plane. In particular every real a>0 is allowed.

Interchange (2) with the Laplace integral against e^(−u). This is absolutely justified: the t≥1 part is dominated by O(au)e^(−πt), and the canceled t≤1 part by O(au(1+au)), before the factor e^(−u). Applying (3), the result is alternating Abel–Plana for the original deformation. Therefore
    C(a) = ∫₀∞ e^(−u) B(au) du,     a>0.

The half/odd fold thus preserves the positive Borel direction even though the ordinary Taylor germ does not exist. The exact strip is consistent with the nearest-pole singularities found by Gauss. It does not assert a larger maximal continuation domain, nor identify a modular value of the constant.
