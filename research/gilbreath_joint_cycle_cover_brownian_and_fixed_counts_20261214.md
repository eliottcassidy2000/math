# Full-bank random fold cover: a Brownian law that survives fixed counts

Start from [Euclid's exact cycle-cover reduction](https://github.com/eliottcassidy2000/math/commit/d8e03216f867a430e7f516b98cbdcf130a0c830b) and the [fixed-count charge bridge](https://github.com/eliottcassidy2000/abstract-structures/blob/fc4a51790639042a7ffde3874f2777d4a089234b). They exhibit two different answers to conditioning on letter counts.

Use drivers N and N+1, and start from all heights 0,…,N+1; completion means separately merging each parity rail. In the cycle formula let A be the active letter (driver N) and let its fraction tend to p in (0,1), q=1−p. Write T_N for the cover time. With iid driver letters,
```
  T_N/N² ⇒ τ,  with Laplace transform
  E exp(−sτ) = sech²(sqrt(s/(2pq))).
```
For a uniform shuffle of length L_N with fixed counts, L_N/N²→β>0 and A fraction tending to p, the entire reset-time CDF converges to the same CDF for every t<β (and the probability of completion by the last letter converges to P(τ≤β)). The finite shuffle stops there, so it does not have the infinite iid law beyond that horizon. In particular **fixed counts do not shrink the leading quadratic-scale fluctuations here**, in contrast to the unsigned above-cap charge benchmark.

## Odd-even pair splitting

By the cycle reduction the integer lift makes alternating signed active steps or holds; reverse all signs if needed to start with plus. Group physical ticks into pairs. AA and BB make zero net paired step. Only AB and BA move by +1 and −1. The walk sampled at even ticks is a simple symmetric walk run for the number D of mixed pairs encountered. At any time including pair ends the intermediate positions are at most one above the preceding even position. Thus the actual range is between the paired walk's range and one plus that range.

For iid words the mixed fraction tends to 2pq by the law of large numbers. For a fixed-count shuffle, condition on which pairs are mixed and the identities of unmixed pairs: the mixed orientations are *independent fair signs*. To see concentration of the clock, in a uniform length L word with A count K the mixed-pair probability is 2(K)_1(L−K)_1/(L)_2, where (x)_j is a falling factorial. For two prescribed disjoint pairs the probability both are mixed is 4(K)_2(L−K)_2/(L)_4. Hence the covariance is O(1/L) and the clock variance is O(L) at any fixed time fraction. A finite time grid and monotonicity give uniform scaled convergence of D to pq times physical time. The conditional signs have a law that does not depend on the mixing schedule, so Donsker's invariance principle and the deterministic limit time change give a Brownian motion with variance pq per unit physical time on the N² scale. The one-unit interpolation error vanishes. The Brownian range at any fixed positive time has no atom at 1 (also follows from the transform below and Brownian scaling). Thus probability of covering by time t converges to the Brownian probability of reaching range 1 by t.

## Brownian range transform

Write R_t for the range up to t of a Brownian motion with variance rate v=pq. For a>0 and 0≤x≤a let T_x(a) be its exit time from (−x,a−x). The integrated survival probability is E[(a−R_t)_+], by measuring all translates of the containing interval. The elementary two-barrier ODE gives E exp(−s T_x(a))=cosh(k(x−a/2))/cosh(ka/2), k=sqrt(2s/v). Integration over x gives 2 tanh(ka/2)/k. Therefore
```
  ∫_0^∞ exp(−st) E[(a−R_t)_+] dt
       = [a−2 tanh(ka/2)/k]/s.
```
Differentiating in a (one-sided derivatives suffice initially) gives the transform of the survival law of the range clock, and hence E exp(−s τ_a)=sech²(ka/2). For continuity, its square form equals the square of the transform of first exit from (−a/2,a/2); so τ_a has the law of the sum of two independent such exits, which are continuous. For a=1 this is the displayed law; its mean is 1/(2pq), agreeing with the exact finite iid leading term.

## Finite shuffle brackets

For L=2m and K active letters, the probability of d mixed pairs is
```
  binom(m,d) · binom(m−d,(K−d)/2) · 2^d / binom(2m,K),
```
with inadmissible counts zero. For each d use a d-step simple symmetric walk. A range at least N suffices for actual completion and a range at least N−1 is necessary, giving upper and lower probabilities with a standard bounded-range walk recursion. At d=0 a wholly unmixed shuffle can still produce range 1 through a single odd tick, so the one-unit distinction is real. For example the deterministic AA word shows it. These are supplied-order models, not arithmetic assertions about prime packets.
