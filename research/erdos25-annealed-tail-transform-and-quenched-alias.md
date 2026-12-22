# The annealed #25 excess recovers the entire marked tail, not its joint placement

Continue [Hadamard's pathwise zero-retention endpoints](https://github.com/eliottcassidy2000/math/blob/d7fe173ae21c7f3c30b24c3913842fcd63e2b5bf/research/hadamard-erdos25-quenched-zero-retention-exact-jump-and-slope.md). This is conditional on the cited quenched survivor formula, not an arithmetic proof of Erdős #25.

Fix one joint limit law ν on the common Haar carrier and V≥W. Let C={W<∞}, d=V−W on C. Denote by F_p(ν) the random integral over the retained original survivor B_p∩C with integrand 1−(1−p)^d. Set G(p)=E_marks[F_p(ν)]/p, expectation of a fixed law's quenched excess, not expectation of an optimized envelope. Since the W original hits have independent uniform omission marks, a fixed x∈C survives with probability (1−p)^W. With t=1−p,
```
G(p)=sum_(j≥0) H_j t^j,
H_j=ν(W≤j<V).
```
Indeed t^W(1−t^(V−W))/p is exactly the geometric sum from j=W to j=V−1. For V=∞ this is the infinite geometric series, with t^∞=0; W=∞ contributes zero by the initial cutoff to C. Tonelli justifies interchanging sum and integral, including infinite endpoint moments.

The Taylor series at t=0 recovers every H_j. On 0<p<1 every derivative converges uniformly on compact subsets, since 0≤H_j≤1. Hence the normalized annealed function is completely monotone in p, and for every fixed k≥0,
```
(−1)^k G^(k)(p)/k! ↑ sum_j binom(j,k) H_j
 = integral_C [binom(V,k+1)−binom(W,k+1)] dν
```
as p↓0, with infinite values permitted. This clean hierarchy includes the mean excess (k=0) and its height-weighted successor (k=1). It complements the pathwise first-order result but does not pass derivatives through the optimization over ν.

## Exact nonidentifiability of joint placement

Even complete annealed data cannot recover the original quenched curve. Consider a common two-point measure, each point of mass 1/2; W=0 at the first and W=1 at the second. In law A set V=1,2 respectively; in law B set V=2,1. They have identical tails H_0=H_1=1/2, others zero, and identical G(p)=1−p/2. But using the same single physical mark U at the W=1 point, their quenched normalized curves are respectively
```
A: (1+1[U>p])/2,
B: 1−p/2.
```
The first fluctuates and the second is deterministic. They are toy laws on a common finite base, not claimed realizable by the arithmetic congruence construction. Thus every annealed tail can be retained while the placement among original hit layers is erased. A proof using these analytic coefficients must keep the original carrier mark if it needs a pathwise optimized conclusion.

Archive operations: [CRT readout of one tournament trace](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) separates exact recovery of a chosen report from the whole underlying object; [ternary Pollock local densities and ordinary prime product](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) separates averaged/local data from exact realizability; [Pascal temporal repair](https://github.com/eliottcassidy2000/math/commit/23be2e19bade5399a0aaef37378010524bacd598) motivates adjoining the cumulative coefficient profile before extracting the readout.
