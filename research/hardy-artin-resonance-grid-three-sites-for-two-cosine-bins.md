# Two cosine bins can need three occupied resonance sites

**Exact discrete scalar observation model.** Fix any positive bin width h and envelope parameter u in the [resonant Stieltjes dictionary](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5d38dec2487d605f1d1b325507ca27abb7b5e3bf/research/artin-uniform-bin-resonant-stieltjes-exact-grid-recovery.md). For two bins, three independent equal-variance cosine reads, and the highest marked cosine moment as the target, there are infinitely many frequency cutoffs Ω=2πN/h at which **every discrete optimum uses three distinct frequencies**. In fact the failing cutoffs include a set of positive lower density in N. This contrasts with [Nemenyi's exact continuous result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b87218bfba8123db55a7242d6f295b3c966f2cdf/research/artin-exact-stieltjes-continuous-saturation-before-limit.md), which uses two occupied sites at every cutoff. No arithmetic phase assembly, shared-noise model, or Lean change is asserted.

## An exact rational check in the limiting model

Write x=(Ω/ω)². The available nodes are (N/j)², j≥N. In the limit the regressors are (x,x²) and the target is the second coefficient. With two distinct sites x<y and multiplicities k,l, variance is
```
V = [1/(k x²) + 1/(l y²)]/(y−x)².
```
It strictly decreases as y increases and thus any two-site optimum has y=1. Allocation (2,1) strictly beats (1,2) at fixed x, since x<1. Its variance is unimodal: the derivative has the sign of 2x³+2x−1, with unique zero a≈0.423853799. At N=14 only j=21,22 need comparison, since these bracket a. With the endpoint read included, exact variances for the two repeated-site choices are 9153/800 and 94888321/8297856. The split with one read at each of j=21 and j=22 gives 957428415009/83738966704, strictly below both.

## The gain is quadratic, and persists before the limit

For three limiting regressors at a pair of inner sites x₁,x₂ and endpoint 1, put g(x)=x²(1−x)². The variance is
```
(1+x₁²+x₂²)/(g(x₁)+g(x₂)+x₁²x₂²(x₁−x₂)²).
```
At (a,a), both first derivatives are zero by symmetry and stationarity of the repeated-site design. In coordinates m=(x₁+x₂)/2−a and d=(x₁−x₂)/2, the quadratic change is C m² + K d² with C>0. Comparing (a+t,a+t) and (a+t,a−t), both numerators equal 1+2a²+2t²; the split denominator has the extra 4a⁴t² at quadratic order. Thus
```
C−K = (1+2a²)·4a⁴ / (2g(a))² > 0.
```
This is the crucial distinction: rounding both replicas together and splitting them across the grid incur different curvature. Close to a half-grid phase, splitting strictly improves the cost.

For the exact model apply the moment-basis change of the continuous source. After dropping an overall variance scale independent of design, the regressors are (x Q₀(x),x Q₁(x)), target e₂, with convergence to (x,x²) in C³([0,1]) at rate O(ε), ε=(h/(2πN))². This follows from the finite geometric remainder and finite moments; for three derivatives use the same argument with the third derivative of the rational remainder. The exact repeated-site minimum near a, denoted a_N, is unique there and a_N=a+O(N⁻²) by strict positive second derivative. The local variance and its first three derivatives converge, since the information matrix near (a,a,1) stays invertible. Consequently the two curvature coefficients at a_N converge to C and K, and the Taylor error is uniformly O((|m|+|d|)³).

For large N any best **two-site** grid design must have allocation (2,1), x near a and y near 1. Indeed the limiting continuous two-site minimizer is unique by the elementary formula above, and its cost is approached by rounding its first site. Along any candidate convergent subsequence, lower semicontinuity follows from the identity V(M)=sup_v (2 e₂ᵀv−vᵀMv). A degenerate limiting design has only one nonzero row direction, never spanning e₂, and hence infinite limiting cost. This forces convergence to the unique minimizer. The strict negative derivative in y persists on its neighborhood, so the exact two-site grid optimum places its upper site at 1. The exact repeated-site cost is strictly convex near a_N, hence its best grid choice is one of the two bracketing sites.

Let α=1/√a. This is irrational: a is irrational by the rational-root test applied to 2a³+2a−1. The irrational rotation {αN} visits every fixed interval around 1/2 with positive density. Replacing αN by N/√a_N changes the phase by O(1/N), and the map j↦(N/j)² has locally a nonzero derivative of order 1/N. For phases tending to or near 1/2, the two neighboring sites therefore have approximately opposite offsets of half a local step. At exactly the midpoint in this rescaled comparison the split has cost increment K/4 times the step squared and either repeated choice has C/4. By continuity of these quadratic comparisons, the strict splitting advantage holds uniformly for phases in some fixed closed interval around 1/2, for all sufficiently large N. Thus the endpoint plus the two bracketing frequencies beats every two-site design for a positive-density set of exact cutoffs.

Existence of a grid optimum follows by compactifying the nodes with 0 and the same lower-semicontinuity formula. On these cutoffs an optimum cannot have a zero-signal read at 0: it would have only two positive distinct sites and could be emulated or improved by assigning that read to one of them. So all three are actual, distinct resonances.

**Structural transfer.** The reading atlas distinguishes rate/precision from physical placement. Here the lost information is a rank contribution quadratic in the separation of two rounded interior addresses, invisible once those addresses are collapsed into an integer quota at one node. Exact identifiability from two frequencies is intact; exact minimum variance is the property that fails to saturate.
