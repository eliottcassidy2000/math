# Best isotropic calibration leaves the arcsine variance

Start from [Gauss's log-squared threshold](https://github.com/eliottcassidy2000/math/blob/a089e76dddf6f360c4239cf074c46178eef945d2/research/gauss-mrb-exact-gaussian-threshold-log-squared.md), [Riemann's exact Gaussian TV profile and prime quadratic test](https://github.com/eliottcassidy2000/math/blob/414e3d30e320d2e7af83413c4ec747d3081976b2/research/riemann-mrb-gaussian-tv-profile-and-prime-quadratic-test.md), and the [archive's distinction between collective and separate frames](https://github.com/eliottcassidy2000/abstract-structures/blob/9911108bc8b22488402b5dacb0be0f53f43f7d2f/concepts/information/mrb-arithmetic-two-frames-and-vertical-support.md). The object is the linear Legendre prime-sign bank, not the original nonlinear MRB twist.

Let Z have covariance S, put L=log P, and let r/L²→lambda>0. The earlier trace and transport estimates give
```
||S−I||op → 0,
tr(S−I)/sqrt(r) → −2 log(2) sqrt(lambda),
tr((S−I)²) → lambda(4 log²(2)+π²/3),
W₂(Law Z,N(0,S)) → 0.
```
If the isotropic variance is 1+b/L+o(1/L) for a finite real b, the exact Gaussian-surrogate TV limit is
```
2 Φ( sqrt(lambda[(b+2 log 2)²+π²/3]/8) )−1.
```
This is also a lower bound for the unsmoothed actual bank, and after adding a sufficiently slowly vanishing common isotropic Gaussian read-noise, it is the **exact actual-bank profile**. Consequently the best scalar calibration has b=−2 log 2 and leaves the nonzero profile 2Φ(π sqrt(lambda/24))−1. Setting the variance to tr(S)/r is equivalent to this choice. The radius mean then agrees exactly, but covariance-weighted directions still separate.

## Scalar removal and the optimal Gaussian comparison

Divide vectors by the square root of the reference variance. The covariance error becomes D_b=(S−(1+b/L+o(1/L))I)/(1+b/L+o(1/L)). Its operator norm vanishes. Expanding tr(D_b²) with the stated trace estimates gives V_b=lambda[(b+2log 2)²+π²/3]. Apply the Gaussian likelihood-ratio computation and the same coupled quadratic witness to D_b in place of D. This proves both the surrogate profile and the unsmoothed lower bound.

No scalar outside the critical scale can improve the optimum. For the Gaussian laws and for the actual bank, the Euclidean radius under the reference Gaussian fluctuates on bounded scale around sqrt(r) times the reference standard deviation. The actual radius fluctuates on bounded scale around sqrt(tr S): for its Gaussian surrogate the variance of the squared norm is 2tr(S²)=O(r), and W₂ proximity transfers the radius by its Lipschitz bound. If |b| tends to infinity (i.e. L times the variance deviation is unbounded along a subsequence), the radius centers separate by an unbounded number of their fluctuation scales; if the reference variance itself diverges, divide by its standard deviation first. The radius then distinguishes with TV tending to one along that subsequence. This also handles optimization over varying scalar calibrations: extract convergent bounded b along any better-performing subsequence.

## Vanishing observation noise gives the missing upper bound, only for the noisy experiment

Let e_P=W₂(Law Z,N(0,S)). Take any positive tau_P→0 with e_P/tau_P→0, for example tau_P=sqrt(e_P)+1/L, and add independent N(0,tau_P² I) noise to both the bank and the reference. Under any coupling of X,Y, the TV distance between their noise-convolutions is at most E||X−Y||/(sqrt(2π) tau_P): conditional on the pair, the exact shifted-Gaussian TV is 2Φ(||X−Y||/(2tau_P))−1, and its derivative is bounded by the displayed constant. Averaging and using W₂ gives o(1) independent of dimension. The noisy surrogate and reference now have the same covariance comparison but with both variances incremented by tau_P². Their relative error is merely divided by a factor tending to one, so V_b and the limiting profile are unchanged.

Thus in the noisy experiment a scalar correction removes the mean log weight but not its arcsine variance π²/3. This is not a TV upper bound without the added noise.
