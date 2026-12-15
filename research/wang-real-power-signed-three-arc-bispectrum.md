# A signed third-order arc read survives every dyadic endpoint phase

[Hongliang Wang's preprint](https://arxiv.org/abs/2612.20263v1) uses second moments of real-power exponential sums. Squared Fourier magnitudes cannot distinguish reflection, regardless of the precision of the energy bound. The [four-point homometric obstruction](https://github.com/eliottcassidy2000/math/blob/315199a1cd1e21b100708b7c92c1828132b7a26a/research/wang-second-moments-homometric-tournament-obstruction_20261215.md) shows that this loss can change directed triangle counts. For the **actual dyadic one-summand real-power cloud**, there is a particular signed three-arc coefficient that is nonzero to leading order uniformly in the drifting endpoint phase.

## A signed arc read

Use e(t)=exp(2πit). For a circle probability measure μ write F_h=∫e(hx)dμ(x). Let A(t) be its mass in the centered arc of length ℓ around t, minus ℓ. The Fourier coefficient ∫A(t)e(ht)dt for h≠0 is m_h F_h, where m_h=sin(πhℓ)/(πh) is real. The shared-location three-arc correlation
```
C(u,v) = ∫ A(t) A(t+u) A(t+v) dt
```
has (1,1) coefficient m₁²m₂ F₁² conjugate(F₂), using the same plus-sign Fourier convention in u and v. Indeed the two shifted integrals contribute the two first coefficients and leave the (−2)-coefficient in t. This is translation invariant, but reflection takes its complex conjugate. In particular the imaginary part changes sign while all second-moment reads are unchanged. Take ℓ=1/3, giving positive m₁,m₂.

## An exact noncancellation inequality

Put μ_N=N⁻¹ sum from n=N to 2N−1 of the point masses at α n^θ, with α>0 and 0<θ<1/2. Write x=αN^θ, y=α(2N)^θ, and ρ=2^(1−θ)>1. For each fixed nonzero h,
```
N^θ F_h = [ρ e(hy) − e(hx)]/(2π i h αθ) + o(1).
```
For this fixed-frequency assertion no second-moment estimate is needed. The error between the normalized sum and its integral is O_h(N^(θ−1)) by integrating the derivative over each mesh interval. One integration by parts produces the displayed endpoints; a second integration by parts on the residual gives O_h(N^(−2θ)) in the normalized integral, using f'(t)=αθ t^(θ−1), f''(t)=O(t^(θ−2)) on [N,2N]. Both errors become o(1) after multiplying by N^θ.

Set z=e(y−x), and let t=2π(y−x). Translation cancels the absolute phase. The scaled product N^(3θ)F₁² conjugate(F₂) is
```
−i (ρz−1)^2 (ρ z^(−2)−1) / [2(2παθ)^3] + o(1).
```
The real part of the polynomial factor is
```
(ρ−1)[ρ²+ρ+1 − ρ(cos(2t)+2cos(t))]
  ≥ (ρ−1)^3.
```
Thus the imaginary part is strictly negative for all sufficiently large N, bounded away from zero in scaled units by a constant independent of the phase. The leading lower bound on its magnitude is (ρ−1)^3/[2(2παθ)^3], multiplied by m₁²m₂ for the arc read. The bound on the limiting expression is sharp at t=0. Reflecting the cloud changes the sign at the same scale. This uses one marked pair of frequencies, not a claim that all oriented arcs or triangle signs can be recovered from one scalar.

For independent convolutions the unwindowed coefficient is simply the corresponding power of F₁² conjugate(F₂); it stays nonzero to the corresponding order, but its imaginary part need not keep the same sign. The uniformly signed assertion here is for one summand. It is complementary to Wang's energy estimates and says nothing about replacing n by consecutive prime endpoints or signed frequencies by the actual absolute-fold paths in Gilbreath.
