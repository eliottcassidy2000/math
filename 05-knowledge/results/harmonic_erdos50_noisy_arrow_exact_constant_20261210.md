# Exact polynomial-precision arrow constant from the projected noise box

December 10, 2026. [Euler's finite-precision comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796895142532289) shows that polynomial observation noise replaces the exact-view arrow scale by an error of order (ε/d)^θ. Its leading constant is a finite integral, and for two views it is explicit.

Fix n≥2 labeled views at t_j=d s_j with 0=s_0<s_1<...<s_(n−1)=S. Observe each stationary Dickman height with independent uniform noise on [−ε,ε], and test the forward vs reversed fixed clock with equal priors. Take ε=d^A with fixed A>1. Write
    cθ = θ E[(1+X)^(-θ)],
where X is the stationary Dickman height. Then the wrong-arrow probability is asymptotic to K(ε/d)^θ, with
    K = (cθ/2) ∫_0^∞ w^(θ−1) ∫_(R^(n−1)) min(h(z+w s), h(z−w s)) dz dw,
    h(z)=2^(-n) (2 − range(0,z₁,…,z_(n−1)))_+,
where s=(s₁,…,s_(n−1)). Here h is the distribution density of independent uniform noise after reading only the differences relative to the first coordinate. The constant is positive, finite, and unchanged if the normalized view times depend on d and tend to the specified vector.

## The limit of the no-jump observation experiment

The stationary representation X=B(1+X') with B a Beta(θ,1) multiplier gives the exact near-zero density cθ x^(θ−1) for 0<x<1. The probability of no arrivals over the full clock is e^(−θd S), independently of the initial height, and tends to one. The high-height overlap of explanations with an arrival is exponentially small compared with (ε/d)^θ, as in Euler's bound. More explicitly, at any edge with a positive jump in at least one explanation, add its transition inequality with the other orientation's nonnegative-increment inequality. Since each latent height is within ε of the reported one, both compatible latent heights there are at least c/d. One may first discard such high latent heights in both laws, at total cost exp(−c' log(1/d)/d). After this discard, only no-jump parts from both explanations can overlap. Thus computing their overlap suffices for the relative asymptotic.

Let y_j be the observed heights and rescale as
    w=d y_0/ε,   z_j=(y_j−y_0)/ε.
In the no-jump model y_j=a_j x+ε U_j, with U_j uniform in [−1,1], where a_j=e^(−d s_j) forward and a_j=e^(−d(S−s_j)) backward. Set v=(y_0−a_0 x)/ε. The joint density of (w,z) from this subprobability, apart from the common no-arrival factor, is
    (ε/d)/(2^n a_0) ∫_(-1)^1 f((ε/d)(w−dv)/a_0)
      product_(j≥1) 1_{ |z_j+(w/d)(1−a_j/a_0)+(a_j/a_0)v|≤1 } dv,
where f vanishes at negative arguments. After dividing by (ε/d)^θ, for w>0 it tends to cθ w^(θ−1) h(z+w s) forward and cθ w^(θ−1) h(z−w s) backward. The formula for h follows by intersecting the n allowable intervals for v.

Both no-jump boxes can overlap only for bounded w and z: compare the last observed coordinate to the first, using the two opposite deterministic slopes. On w≥δ>0 the scaled densities are uniformly bounded on their common compact support and converge almost everywhere, since the boundary indicator hyperplanes have measure zero. Near w≤δ the scaled mass of each model is O((δ+d)^θ) by its baseline height condition and the exact near-zero law. Let d↓0 and then δ↓0 to pass the integral of the minimum to the limit. Divide by two for the equal-prior Bayes error.

For n=2, h(z)=(2−|z|)_+/4 and the inner overlap at shift u=wS is (1−u/2)_+². Evaluating its beta integral yields
    K = cθ (2/S)^θ / [θ(θ+1)(θ+2)].
Thus the precision loss is controlled by the low-height experiment on the projected observation box. Diophantine geometry can still improve the exact-view test, but in the polynomial-noise regime it cannot alter this exponent.
