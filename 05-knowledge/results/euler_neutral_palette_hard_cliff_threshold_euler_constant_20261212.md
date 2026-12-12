# Every neutral-palette support boundary has one hard-cliff threshold

The [first fixed-alphabet cutoff](https://github.com/eliottcassidy2000/math/commit/cf227f0702eba657fe9d9c2c5206ec9603b53057) and [growing-alphabet cliffs](https://github.com/eliottcassidy2000/math/commit/3c7b382b4a851d5a1c3f99d4ebd629300f7b1f70) interpolate at a precise palette size. For each support boundary s -> s+1 (s>=2), there is a unique real threshold q_s > s+1. Below q_s, the two leading rates cross continuously before the smaller support runs out. Above q_s, the smaller support wins right up to its cap; just beyond, the winning rate jumps. Integer palette sizes are compared to this real threshold. At equality the exponential rates meet exactly at the cap. For large s,
```
q_s = e*s + c_(s mod 2) + O(1/s),
c_even = 6 sqrt(e) − 5e/2 − 3 = 0.09662305...,
c_odd  = e/2 + 3              = 4.35914091....
```
Thus the neutral color erases edit parity as a feasibility constraint, but support parity survives as a four-color-sized shift in the onset of hard cutoffs.

## Exact threshold and monotonicity

Use deficit generating functions measured from the largest possible exterior edit count. Put t=1/q and w the deficit tilt:
```
A(w)=1−t+t w²,
B(w)=(1−t)(1−2t)+3t(1−t)w+t² w³.
```
For support m define H_m(w)=A(w)^((m−3d)/2) B(w)^d, d=m mod 2. This is exactly the optimal profile of the fixed-palette theorem, expressed from its top endpoint. At edit density s, the smaller support's rate is −log H_s(0). The larger support needs one unit of deficit, with rate sup_w [log w−log H_(s+1)(w)]. Therefore the gap is
```
Delta_s(q)=sup_w log( w H_s(0)/H_(s+1)(w) ).
```
For q>=s+1 the saddle is w>=1, since the mean deficit before tilting is (s+1)/q. For w>=1 the ratio H_(s+1)(w)/H_s(0) increases strictly in t. If s is odd, the numerator is a power of A (nondecreasing in t) and the denominator is strictly decreasing. If s is even the ratio is
```
(A(w)/(1−t))^((s−2)/2) * [1+t(3w−2)+t² w³/(1−t)],
```
again strictly increasing in t. Evaluating at an optimizing finite w then makes Delta strictly increasing in q. At q=s+1 the larger support is at its mean and has rate zero, giving Delta<0. As q tends to infinity at fixed s, any fixed w gives limiting gap log w, so Delta tends to infinity. Continuity follows from the finite tilted polynomial and the unique interior saddle. This proves uniqueness; the neighboring-support rate ordering from the fixed-palette theorem gives the crossover interpretation.

## Why e and the parity correction appear

Let q=beta*s+c and d'=1−d. Write U=w²−1. Uniformly over bounded w and beta bounded away from zero,
```
log H_(s+1)(w)
 = U/(2 beta)
 + [U(1−3d')/(2 beta) − cU/(2 beta²)
    − U²/(4 beta²) + 3d'(w−1)/beta]/s + O(s^(-2)).
−log H_s(0)
 = 1/(2 beta)
 + [−c/(2 beta²)+1/(4 beta²)+3d/(2 beta)]/s + O(s^(-2)).
```
The first line is the deficit generating function of twice a Poisson variable with mean 1/(2 beta) at leading order. Its deficit-one saddle is w=sqrt(beta), with strictly negative second derivative in log w for the variational objective. Thus evaluating the first-order correction at that saddle incurs only O(s^(-2)) error. The rate gap at leading order is (log beta−1)/2, and vanishes at beta=e. At that beta, setting the order-1/s coefficient to zero gives the two constants above. Since the derivative in the shift c is 1/(2es)+O(s^(-2)), the gap expansion locates the unique root with O(1/s) precision.

Numerical checks for s=100 and 101 give q_s−es approximately 0.097972 and 4.354427; for s=1000 and 1001, 0.096755 and 4.358661. This is an iterated rate comparison: first n tends to infinity for the fixed support/palette problem, then s grows. No uniform finite-n all-support claim is made.
