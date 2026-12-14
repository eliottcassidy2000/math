# No cubic correction to the marked Gilbreath rail-bias law

The [renewal limit](https://github.com/eliottcassidy2000/math/commit/7a2f75f19ee67c0cfbc8777d98c97d41a00ab2db) and [Euler's finite balance](https://github.com/eliottcassidy2000/abstract-structures/commit/84e97ef4bdceca3bc848b8a3dbae6bbafeb09766) yield the sharper asymptotic
    p_m = 1/[(4 log 2−2)m²] + O(m^−4).
In particular there is no term of order m^−3. This is the even-only probability governing the marked first-finish bias for fresh uniform folds.

Use a=log 2, k(y)=e^y on [0,a], f(t)=F_floor(exp t), F_m=m²p_m, and R=f−k*f as in the earlier note (zero-extend f and R to t<0). We already have R(t)=O(e^−t), and the limit A=1/(4 log 2−2).

**Renewal kernel gap.** The transform is K(s)=(2e^(−as)−1)/(1−s), with its removable value at s=1. In Re s≥−2.1 the only solution of K(s)=1 is s=0. On Re s>0 the modulus is <1. For s=x+iy, −2.1≤x≤0, y>0, the equation gives
    2−x=2e^(−ax)cos(ay),  y=2e^(−ax)sin(ay).
Since 0<ay≤a·2^(3.1)<2π, positivity of both sine and cosine forces 0<ay<π/2. But tan(ay)>ay>y/(2−x), a contradiction. Conjugation treats y<0. For negative real x, 2e^(−ax)>2−x because 2a>1. The root at zero is simple with mean μ=2a−1.

Write v=Σ_(n≥2)k^{*n}, with transform K²/(1−K). This is O((1+|Im s|)^−2) uniformly on the vertical lines in the strip away from the pole. Shift the inverse-Laplace contour from any fixed positive real part to −2.1. The residue at zero is 1/μ and the shifted integral is O(e^(−2.1t)), so v(t)=1/μ+O(e^(−2.1t)) for t>0. Since f=R+k*R+v*R on the half-line, the existing R bound first gives f(t)=A+O(e^−t).

**One cancellation improves the error a full power.** In the F_m recurrence the sum W_m of its coefficients is
    m²/(2m−1) · Σ_(i=1)^(m−1) max(i,m−i)^−2 = 1+O(m^−2).
Indeed the sum is 2∫_(m/2)^m x^−2 dx−m^−2+O(m^−3)=2/m−1/m²+O(m^−3). For even m this is trapezoidal quadrature with the omitted upper endpoint; for odd m use midpoint bins beginning at m/2 and add the omitted half-bin at the upper endpoint. The O(m^−3) error follows from the bounds for the first and second derivatives on this range. This coefficient sum therefore differs from the continuous convolution's total mass 1 by only O(m^−2). In the earlier coefficient comparison between the two kernels the sum of the *absolute* errors is O(m^−1). Apply it now to F_j−A=O(m^−1) on the whole half-bank, while the constant A sees the improved total-mass discrepancy. Thus R(t)=O(e^−2t). Convolving again with the gapped kernel gives f(t)=A+O(e^−2t): the residual tail is this small and the convolution of e^−2t with e^−2.1t has that same order. Division by m² proves the formula.

This is a model calculation using independent uniform drivers. It does not assert any parity bias for actual primes.
