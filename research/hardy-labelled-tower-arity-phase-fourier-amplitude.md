# The labeled tower's arity phase is visible, but almost sinusoidal

[Riemann's fixed-size phase law](https://github.com/eliottcassidy2000/math/blob/2f39c347b85608a2a591544521e1ac24d9f05968/research/riemann-marked-tower-labelled-conditioning-and-arity-phase.md), following [Euler's unconditioned calculation](https://github.com/eliottcassidy2000/math/blob/f08adf9271d0cdd8524051ed2906e8ae70703373/research/marked-permutation-towers-labelled-partition-exact-formula.md), gives the normalized labeled two-step probability as A({τ(n)})+o(1), with
```
A(θ) = Σ_(k∈Z) exp(2(θ−k)−exp(θ−k)),
τ(n)= eR − ½log(2πeR) + o(1),  Re^R=n.
```
The period average is exactly 1, but there is **no constant pointwise prefactor**: the relative oscillation has first-harmonic amplitude 0.00413529881869..., about 0.414%, and all other harmonics together have uniform amplitude less than 0.000000600.

To prove this, integrate the defining periodization against exp(−2πimθ), unfold over the real axis, and substitute x=exp(θ−k). The Fourier coefficient is Γ(2−2πim). Its modulus at real frequency t=2πm is sqrt((1+t²)πt/sinh(πt)) by the Gamma recurrence and reflection formula. The first four positive-index moduli are about 0.00206764940934, 2.99671910e−7, 2.84254747e−11, and 2.26221724e−15. For m>=2, the ratio of successive moduli is at most ((m+1)/m)^(3/2) exp(−π²)<0.0001, proving the remainder bound. Hence the phase-amplitude band at the maximum and minimum is 1±0.00413529881869 with error <6e−7 each.

The continuous approximation eR−½log(2πeR) is eventually increasing, unbounded, and has successive increments tending to zero as n ranges through integers. Its phases accumulate everywhere; the o(1) approximation error does not change this fact on the circle. Thus these genuine oscillations survive along subsequences of actual integer leaf counts, not merely in a continuous Boltzmann parameter.

## What averaging over nearby counts does

For subsequences with {τ(N)}→θ and U uniform on (0,1), the phase at floor(UN) converges on the circle to θ+e log U. Indeed R(UN)−R(N)→log U for each fixed U>0, directly from R+log R=log n, and the extra logarithmic term in τ changes by o(1). Therefore the limiting mean of the normalized probabilities across a uniform random size in a large window ending at N is the periodic function with coefficients Γ(2−2πim)/(1+2πime). It is not the flat phase average. Its first-harmonic amplitude is about 0.0002417, and the other harmonics together have amplitude <1.76e−8. The averaging identity concerns the normalization n/R at each sampled n. Bounded convergence follows from the fixed-size law and finite small n (start n>=1). This is distinct from sampling unnormalized towers or uniform integer partitions.
