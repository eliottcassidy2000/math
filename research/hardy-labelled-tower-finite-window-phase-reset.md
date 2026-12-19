# Exact phase reset in finite multiplicative windows

[Weil's size-selection law](https://github.com/eliottcassidy2000/math/blob/a5b275530f9955b5c1b4763b4b2b6f0a886bc7da/research/weil-marked-tower-random-size-phase-gamma-law.md) sends the random leaf count across its entire range. The phase cancels on much shorter, explicit windows, with a necessary and sufficient condition.

Draw n uniformly from the integers in [cN,N], for fixed 0<c<1, then draw a uniform labeled set partition at n. Let H be its marked tower height, R solve Re^R=N, τ(n) be the decreasing crossing of R(n)^a/Γ(a+1)=1, and assume {τ(N)}→θ along a subsequence. Write T=log(1/c), u=log(N/n), and A for [Riemann's periodization](https://github.com/eliottcassidy2000/math/blob/2f39c347b85608a2a591544521e1ac24d9f05968/research/riemann-marked-tower-labelled-conditioning-and-arity-phase.md). Then
```
P(H=2) ~ (R/((1−c)N)) ∫_0^T A(θ−eu) du.
```
The window constant is independent of θ **if and only if eT is a positive integer**. The narrowest reset window therefore retains n≥e^(−1/e)N, about 69.22% of N. In particular this is not the normalized-by-size average, which has an exponential rather than uniform weight in log-size.

Proof: uniformly for n/N∈[c,1], R(n)/R→1 and τ(n)−τ(N)=e log(n/N)+o(1), by the implicit equation and the crossing asymptotic. Use the fixed-n law and Riemann-sum integration; the factor 1/n changes dn to uniform logarithmic measure. The Fourier multiplier for the m-th harmonic, after dividing the integral by T, is (1−exp(−2πimeT))/(2πimeT). The first harmonic Γ(2−2πi) does not vanish, so eT integer is necessary; it makes all nonconstant coefficients vanish, proving sufficiency.

There is also a joint conditional limit. Given H=2, let V be the first arity minus τ(n). Its joint measure with u has density in u and discrete fibers in V:
```
Z^(-1) du · Σ_(j∈Z) g(j−{θ−eu}) δ_(j−{θ−eu})(dV),
g(v)=exp(−2v−exp(−v)),
Z=∫_0^T A(θ−eu) du.
```
This follows from the fixed-size lattice law, its uniformly negligible arity tails, and Riemann sums in u. On a reset window eT=k∈N, every phase is swept k times. Integrating gives the full density g(v), hence V=−log G in law for G∼Gamma(2,1), despite using only a fixed multiplicative window. The integer lap floor(u e) is uniform on 0,...,k−1 and independent of the arity offset; position within the lap is not independent. For eT not an integer, the density of V is proportional to g(v) times a nonconstant phase-visit count (the count of u in [0,T] solving θ−eu=−v mod 1). The average uniform-in-log measure is an intermediate integration measure, not the conditional phase density: the latter is A(phase) on a reset window.
