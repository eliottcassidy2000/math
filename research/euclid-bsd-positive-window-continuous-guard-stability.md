# Continuous positive-window guard: unique triangle and sharp stability exponent

[Riemann's finite Fejér guard](https://github.com/eliottcassidy2000/math/blob/79ca2a9c2df68ced7221ab8b960ecad848dfe8e3/research/riemann-bsd-moving-band-positive-guard-fejer-budget.md) keeps n separated translates and minimizes the weight on the short-prime triangle. If instead arbitrary continuous even windows of radius L are allowed, the exact minimal central height for prescribed positive area A and a nonnegative Fourier transform is A/L. The unique minimizer is the full triangle (A/L)(1−|x|/L)_+. This is the interval case of the [Turán extremal problem](https://arxiv.org/abs/math/0312218). Here is an elementary marked Fourier proof that also gives quantitative rigidity, with optimal square-root exponent.

Rescale L=1, h(0)=1, and let F(ξ)=∫h(x)e^(−iξx) dx ≥0. Assume h is real, continuous, even, supported on [−1,1]. Since h is positive definite, |h|≤1. On 0≤x≤1 set
```
 P(x) = h(x)+h(x−1)
 Q(x) = x h(x)+(x−1) h(x−1)
 h(x) = Q(x)+(1−x)P(x).
```
The Fourier coefficients of P and Q are F(2πj) and iF'(2πj), respectively. At x=0 the Fejér means of P converge to 1. All coefficients are nonnegative, so monotone convergence of the coefficient weights gives Σ_j F(2πj)=1. Thus write ε=1−∫h≥0; the offzero sample mass is exactly ε and |P−1|≤2ε.

Because |F''|≤∫x²|h|≤2/3 and F≥0, the global bound |F'(ξ)|²≤(4/3)F(ξ) follows by moving from ξ by −F'(ξ)/(2/3) and using the upper quadratic bound. Evenness gives F'(0)=0. Parseval for Q then gives
```
 ||h(x)−(1−x)||_{L²(0,1)}
      ≤ sqrt(4ε/3)+2ε/sqrt(3).
```
In particular equality at maximal mass forces both P=1 and Q=0: periodizing values alone is not the uniqueness proof. Keeping the marked first moment supplies the second equation. This is the same design principle as the atlas's marked-pencil and clock-versus-cokernel entries, not a proof of any global BSD statement.

The exponent 1/2 cannot be improved. Let g_δ(t)=1+δ cos(2πt) on [0,1], zero elsewhere, and h_δ=(g_δ * reverse(g_δ))/(1+δ²/2). Then h_δ is admissible, ε=δ²/(2+δ²), and on [0,1] its displacement from the triangle is −δ sin(2πx)/π + O(δ²) uniformly. The norm divided by sqrt(ε) tends to 1/π.

For an explicit comparison at fixed prime-power reach L=(2n−1)T and area T², the separated Fejér menu has central value T/n. The unrestricted triangle costs T/(2n−1), but fills the gaps between bands. Thus widening the class improves the height constant, not the possibility of deleting the central band altogether. A central height is not the same object as the signed weighted sum of the small prime-power traces, and this bound does not prove the elliptic RH or the rank conjecture.

## Exact leading stability coefficient: 1/pi

The upper bound above has the optimal exponent. The optimal leading coefficient in L²(0,1) is also the one in the cosine example:
```
 lim_{ε→0} sup_{deficit ε} ||h−(1−x)||_{L²(0,1)} / sqrt(ε) = 1/pi.
```
In fact the norm is at most sqrt(ε(1−ε))/pi + (1+1/sqrt(3))ε.

First take h to be the autocorrelation of g supported on [0,1], with ||g||₂=1. Rotate g by a constant phase and write g=√(1−ε)·1+√ε·u, where ∫u=0 and ||u||₂=1. The real part of the cross term on [0,1] is U(1−x)−U(x), where U(x)=∫₀ˣ Re(u(t))dt. Let V=(U(x)−U(1−x))/2. It vanishes at 0, 1/2, 1, and ||V'||₂≤||u||₂=1. The interval Poincaré inequality on each half gives ||2V||₂≤1/pi. The correlation of u is bounded by 1, while ||1−x||₂=1/√3. Expanding the autocorrelation proves the displayed upper bound for real even h.

No continuous spectral factorization assumption is needed. Sample h at j/N, where the nonzero samples are supported at |j|≤N−1. The sample sequence is positive definite, hence its finite Fourier series is nonnegative (it is the pointwise limit of the nonnegative Fejér averages of its Toeplitz forms). By scalar [Fejér–Riesz factorization](https://arxiv.org/abs/0903.3639), its series is |Σ₀^{N−1} q_j exp(ijθ)|². Put g_N(t)=√N q_j on [j/N,(j+1)/N). Its correlation equals h(j/N) at the grid points and is exactly linear between them, so it is the piecewise-linear interpolation of h and converges uniformly. The deficits converge too. Applying the autocorrelation bound to these interpolants gives the sharp leading estimate for every continuous window. This is why the first infinitesimal displacement is the cosine mode on the factor interval, rather than an arbitrary perturbation of triangle coefficients.
