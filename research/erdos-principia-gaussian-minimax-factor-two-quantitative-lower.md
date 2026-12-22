# Quantitative factor-two lower bound for the Gaussian monic minimax

Let M_d=min_{P monic,deg P=d} ||e^(−x²/2)P(x)||_∞ and R_d=(d/(2e))^(d/2). The [arcsine and Hermite derivative comparison](https://github.com/eliottcassidy2000/math/blob/23b7fdbb3ddd81beb1596c8bf34be6f2cb2d54b8/research/weil-principia-gaussian-minimax-bounded-prefactor-hermite-derivative.md) gives bounded prefactors, and Nemenyi's literature transfer identifies the sharp limit 2 from [Lubinsky–Saff, strong extremal asymptotics](https://link.springer.com/book/10.1007/BFb0082413). Here is an elementary **quantitative lower side** that does not need the strong asymptotic theorem:
```
M_d ≥ (2−O(d^(−1/9))) R_d.
```
The rate is one-sided, not a new upper approximation or an assertion of novelty about classical weighted Chebyshev theory. This tightens the lower prefactor in the previously established growing-extra-degree carry regime, not the pinned phase.

## 1. Holomorphic normalization keeps the whole phase

Take any real monic P of degree d (real parts show complex coefficients cannot improve the real-axis norm). Put A=√(2d) and K=||e^(−x²/2)P(x)||∞/R_d. On the circle define
```
h(θ)=e^(−d cos²θ) P(A cosθ)/R_d,
φ(θ)=dθ−(d/2)sin(2θ).
```
Then h is real, |h|≤K. The following function is entire in z, with its removable singularity filled at zero:
```
F(z)= [z^d P((A/2)(z+z^(−1)))/(A/2)^d] exp(−dz²/2).
```
Its constant coefficient is 1 by monicity. On |z|=1, F(e^(iθ))=h(θ)e^(iφ(θ)), because R_d=(A/2)^d e^(−d/2). Thus ∫h cos φ=1, with normalized circle measure, and the boundary Fourier support of F is nonnegative.

## 2. Negative-frequency mass of the phase rotor is small

For each integer l≥1 let E_l=e^(ilφ). Its Fourier projection onto nonpositive frequencies has L² norm O((ld)^(−1/6)), uniformly for l and d≥1.

To verify this, remove arcs of radius δ=(ld)^(−1/3) around 0 and π (and the periodic endpoint). Their contribution to that projection has L² norm O(δ^1/2) by contraction. On the rest, the coefficient of frequency −k, k≥0, is an integral of e^(i(lφ+kθ)); its phase derivative is
```
2ld sin²θ + k ≥ c ld δ²+k.
```
Split into the finitely many quarter-circle intervals on which the derivative is monotone. Integration by parts bounds each integral by O(1/(ld δ²+k)): the endpoint terms are bounded by the reciprocal derivative, and the total variation of its reciprocal on each monotone interval has the same bound. Squaring and summing over k≥0 gives O((ld δ²)^(−1)), since ld δ²≥1. With the chosen δ, the norm is O((ld)^(−1/6)). The same argument for just k=0, with the excluded arcs bounded by length rather than their L² norm, yields |∫E_l|=O((ld)^(−1/3)). Complex conjugation gives the mean bound for negative l too.

By the sign of F's Fourier support,
```
|∫ h e^(i(l+1)φ)|=|∫ F E_l|≤K ||Proj_(≤0) E_l||₂
   ≤ O(K (ld)^(−1/6)).
```
Importantly, the phase is named before taking absolute values. The estimate is uniform even when P itself is chosen adversarially to minimize the norm.

## 3. An odd cosine power is a quantitative dual certificate

For any nonnegative integer m write
```
cos^(2m+1) v = Σ_(j=0)^m a_j cos((2j+1)v),
a_j≥0, Σ a_j=1,
a_0=2 b_(m+1),  b_m=binom(2m,m)/4^m.
```
The first coefficient formula follows by integrating against cos v. Applying the preceding correlation bound to all higher odd harmonics and using the positive sum of coefficients,
```
a_0 ≤ |∫ h cos^(2m+1)φ| + O(K d^(−1/6))
    ≤ K ∫ cos^(2m)φ + O(K d^(−1/6)).
```
The second inequality uses |cos v|^(2m+1)≤cos^(2m)v. The even cosine power has nonnegative Fourier coefficients summing to one, with constant coefficient b_m. Hence the rotor mean bound gives ∫ cos^(2m)φ=b_m+O(d^(−1/3)), with no dependence on m. It follows that
```
K ≥ 2 b_(m+1)/(b_m+O(d^(−1/6)))
  ≥ 2−O(1/(m+1)+√(m+1)d^(−1/6)).
```
Here b_(m+1)/b_m=(2m+1)/(2m+2), and b_m≈1/√(πm). Choosing m=floor(d^(1/9)) balances the two errors. Taking the infimum over P proves the quantitative lower bound.

For fixed m followed by d→∞ this recovers liminf M_d/R_d≥2 without using any weighted Chebyshev asymptotics. The weighted strong asymptotic theorem supplies the matching limit, but the present calculation additionally exhibits an explicit elementary lower error rate. The derivation involves only Fourier projection, integration by parts away from stationary phases, and the binomial cosine-power expansion.

## Three older mechanisms

- [November harmonic-reader residual Fourier certificate](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/harmonic_reader_residual_20261116/FOURIER.md): cancellations can be proved by the exact marked phase, even when unrelated interactions remain. Here support in the analytic Fourier half-space replaces a scalar pointwise envelope.
- [Four-harmonic Mellin escape chart](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/grh_four_harmonic_first_escape_exact_constant_20261210.md): isolate the moving phase in a named normalized chart before comparing extrema. Here φ has two stationary sites and a uniform nonstationary derivative elsewhere.
- [Erdős #25 one-sided unit-spectrum majorants](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/erdos25_unit_fourier_majorants_erdos_20261210.md): a one-sided polynomial inequality with a controlled coefficient mass can be stronger than an unsigned scalar approximation. Here the even cosine power majorizes the odd absolute power and its coefficient mass is exactly one.

These are method transfers rather than mathematical identifications. The original unrestricted Erdős #25, Collatz, pinned carry phase, and Gilbreath leading wall remain open.


## 4. A small radial deformation improves the lower error to d^(-1/4)

The Fourier projection cost can be replaced by a contour bound on the same marked phase. This strengthens the quantitative statement to
```
M_d ≥ (2−O(d^(−1/4)))R_d.
```
On the circle write the phase multiplier in analytic notation
```
E_l(z)=z^(ld) exp(−(ld/4)(z²−z^(−2))),  l≥1.
```
It is holomorphic on the punctured plane. F is entire and bounded by K on the closed unit disk (maximum modulus). The mean of F E_l on |z|=1 is its Laurent constant coefficient and can equally be computed on |z|=ρ. Put m_0=ld, s=m_0^(−1/3), ρ=e^(−s). Then
```
log |E_l(ρ e^(iθ))| = −m_0 s + (m_0/2)sinh(2s) cos(2θ)
                     ≤ C m_0 s³ − m_0 s (1−cos(2θ)).
```
Indeed sinh(2s)/2=s+O(s³) uniformly for 0<s≤1. Since m_0 s³=1 and m_0 s=m_0^(2/3), and sin θ is bounded below by a constant times the distance to {0,π,2π}, integrating this Gaussian bound gives
```
|∫ F E_l| ≤ O(K (ld)^(−1/3)).
```
Taking F=1 gives the mean bound with K=1. No projection norm, uncontrolled endpoint phase, or l-dependent constant is needed. The essential singularity at the origin causes no issue: the integral of F E_l dz/z is unchanged on homologous circles in the annulus.

Now use the actual binomial distribution of harmonic coefficients rather than their total mass alone. Both cos^(2m+1) v and cos^(2m) v have nonnegative cosine coefficients summing to one; every coefficient is O((m+1)^(−1/2)) by the central binomial bound. Thus for either power, the sum of nonconstant coefficients times (harmonic index)^(−1/3) is O((m+1)^(−1/6)). Split the indices at sqrt(m+1): below it, sum the bound m^(−1/2) times the convergent finite power sum O(m^(1/3)); above it, use the total mass one. This applies equally to the shifted index l=2j in the higher odd-phase correlations. The first odd harmonic remains exact.

The argument of Section 3 now yields
```
2b_(m+1) ≤ K [ b_m + O(d^(−1/3)(m+1)^(−1/6)) ],
K ≥ 2 − O(1/(m+1) + d^(−1/3)(m+1)^(1/3)).
```
Take m=floor(d^(1/4)). Both terms are O(d^(−1/4)). This rate is a direct one-sided consequence of the analytic normalization and radial phase estimate; no upper-rate claim is made.
