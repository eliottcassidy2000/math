# Exact tensor factorization of the symmetric rectangular resonance defect

[Hadamard's cancellation through second moments](https://github.com/eliottcassidy2000/math/blob/cabab7e0d11f57a2e4631d77afa8435ecaab6140/research/hadamard-erdos-rational-resonances-vanishing-moments.md) sees a quartic term after symmetrizing the detuning. In fact the entire even defect is the **product of two centered second differences**, not merely asymptotic to one. This gives sign tests at arbitrary resolution.

Write C(e) for the limiting spread-three frequency minus 1/2 at detuning e, with coprime base slopes p,q. Let Delta_h F(x)=F(x+h)-2F(x)+F(x-h). For every even test F,
```
sum_e C(e) F(e) = -(Delta_p Delta_q F)(0)/(24 p q).
```
Indeed the symmetrized signed mass, times 12pq, has weight -2 at 0, -1 at |p-q|, +2 at each of p,q, and -1 at p+q. Expand the product of the two difference stencils, counting coincidences. This holds also at p=q=1, where the coincident masses give the near-square table. The nine signed terms are the two-shore product read before identifying opposite detunings.

## Three exact sign consequences

1. The real Fourier multiplier is exactly
```
sum_e C(e) cos(e theta) = -(1-cos(p theta))(1-cos(q theta))/(6pq).
```
It is nonpositive; its zero set is exactly p theta or q theta in 2 pi Z. Thus a nonnegative mixture of cosine tests can only move the limiting symmetric density below its generic value. The symmetric fourth-moment coefficient follows by taking the second order of each factor, but no small-frequency approximation is needed.

2. For smooth even F with F''''>=0 on [-(p+q),p+q], the averaged defect is nonpositive. Indeed each Delta_h is integration of the second derivative against the triangular weight (h-|x|)_+, so the product is the convolution of two nonnegative triangular weights applied to the fourth derivative. This applies at finite p,q and any spatial scaling of the test.

3. More generally let F(e)=f(e²) for **any convex f**, without a smoothness assumption. The defect equals 1/(12pq) times the difference of sums of f on
```
(p²,p²,q²,q²)    versus    (0,0,(p-q)²,(p+q)²).
```
The second vector majorizes the first: they have equal sum, and each sum of the largest j entries of the second is at least that of the first, for j=1,2,3. Hence the defect is nonpositive, strictly negative for strictly convex f. Concave f reverses the sign. This includes all even powers above two, Gaussian weights and many nonsmooth thresholds. It also shows why a symmetric detuning profile can cancel constants and quadratic tests but cannot cancel a strictly convex test of squared detuning.

These are exact identities for the limiting detuning measure in the rectangular omission host. They do not estimate the finite-board error or settle an unrestricted Erdős problem.
