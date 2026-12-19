# Which phase gives the heavier far tail: prefix or adjacent XOR?

[Hilbert's small-tail crossing](https://github.com/eliottcassidy2000/math/blob/b966fd452968f54c264ddc9c5cbbe561f4604bbf/research/gilbreath-biased-clusters-stochastic-extrema-and-crossing-tails.md) distinguishes phases +1 and −1 at a few hot cells. Here is the exact large-count comparison. Let p be the geometric termination probability of a cluster, q=1−p, b the conditional hot bias, c=1−b, and r=1−2b. Write U_+ and U_- for the exponential tail bases of the cluster mark count under prefix and adjacent XOR, respectively; a smaller base means a heavier tail. Then
```
U_+ = (1−q c)/(q(c−q r)),
U_- = sqrt(1+p/(q²bc)).
```
The same bases govern the exponential tails of the phase's compound Poisson total, at every fixed positive intensity.

* For b<1/2, prefix XOR always has the heavier far tail, even in cases where adjacent XOR wins at small counts.
* For b>1/2 there is exactly one crossover p_*(b) in (0,1). Prefix wins below it, adjacent wins above. At b=3/4, p_*≈0.4514162296.
* At b=1/2 they agree, as predicted by invertibility preserving the fair distribution.

## Exact bases

Take cluster length geometric on {0,1,...}; the alternative convention {1,2,...} changes only the zero mass and the overall positive coefficient. The generating function is p e0 (I−q M(u))^(-1) 1 for the matrices in the cited crossing proof. For prefix XOR the denominator is 1−q c−q(c−q r)u, and the numerator is p(1−q r u). At the positive pole its numerator does not vanish, since c−q r−r(1−q c)=b(1−q r)>0. For adjacent XOR the denominator is p+q²bc(1−u²), and the numerator is p(1−q b+q b u). Both parity subsequences have positive coefficients and the same exponential base. Thus each cluster tail has logarithmic decay rate log U. For a compound Poisson count, the event of exactly one cluster gives the matching lower tail; the moment generating function is finite for 1≤u<U and supplies the upper tail.

## Exact crossover criterion

The sign of U_-−U_+ is the sign of
```
F(q) = (c−q r)² − bc(1−q r)(1−q²r).
```
This follows by substituting U_+ in the adjacent denominator: its sign is that of pF(q)/(c−q r)². If r>0 then 1−q²r≤2(c−q r) by r(1−q)²≥0, and 1−qr=(c−qr)+b≤2(c−qr). Hence F(q)>0 since 4bc<1. If r<0, write d=−r>0. Then
```
F'(q)/d = 2(c+dq) −bc(1+2q+3d q²).
```
This is a concave quadratic with positive endpoints c(2−b) and 2b(1−3bc); it is therefore positive throughout [0,1]. Since F(0)=cr<0 and F(1)=b²r²>0, there is a unique interior root q_*, giving p_*=1−q_*. For example, at p=3/5 and b=3/4 the bases are U_+=5 and U_-=sqrt(21), so adjacent XOR wins in the far tail. No comparison is claimed here to *all* 2-adic phases.

[Exact versus partial readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates far-tail exponents from small-count comparisons; [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) keeps one phase through a whole cluster; [parameter versus alias](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) distinguishes equal exponential bases at the crossover from equal distributions. No prime-gap claim is made.
