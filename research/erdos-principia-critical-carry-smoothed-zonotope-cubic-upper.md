# A moving-average carry compiler lowers the cubic constant from 180 to 20.25

**Proved in the unrestricted signed carry model; not the pinned phase or Collatz.** Extend [Euler's 180 upper bound](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md) and [the integral quotient-rounding lift](https://github.com/eliottcassidy2000/math/blob/main/research/principia-critical-carry-integer-cubic-upper.md). In the marked model with b=17^r and D=17b+65, let L_min(r) be the shortest integer carry word with nonzero boundary b and r vanishing Hasse marks. Then
```
limsup L_min(r)/r^3 <= 81/4 = 20.25.
```
More generally the upper constant is at most 4τ/x_0², approximately 20.1961, where τ=log(17)/log(81/64) and x_0>0 is the unique solution of x sinh x−cosh x=1. This strengthens a local carry-information obstruction in the same-orbit/denominator-one direction of [Principia's frontier map](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md); it does not close that gate.

## 1. Smooth the box before taking its moment image

Keep the greedy integer prefix of the real-tail construction, from y_0=b to y_s=0, with s/r≤τ+o(1). Set u=s+1, M=ceil(Cr³), and let freely chosen real x_j on the integer grid I=[u,u+M] satisfy |x_j|≤βb. Extend x by zero outside this grid. For a fixed positive integer w use tail carries
```
y_j = (x_j+x_(j−1)+...+x_(j−w+1))/w.
```
Their support is [u,u+M+w−1]. Unlike a direct carry box, the exact edge cap is
```
|81 y_j−64 y_(j+1)| ≤ (17+128/w) βb.
```
This follows by collecting the w−1 shared terms with coefficient 17, and two end terms with coefficients 81 and −64. It includes both joins because x is extended by zero.

For a test polynomial p of degree <r define q(j)=w^(−1) Σ_(h=0)^(w−1) p(j+h). The same tail has moment evaluation Σ y_j p(j)=Σ x_j q(j). Thus the available support function is βb Σ_I |q(j)|, not βb Σ_I |p(j)|. For fixed w this change costs asymptotically nothing:
if S=||p||_[u,u+M], Chebyshev extrapolation gives ||p|| on [u,u+M+w]≤S exp(2r√(w/M))=(1+o(1))S. Markov's inequality on the extended interval bounds ||p'||≤2r²/(M+w) times this norm. Consequently ||q−p||_[u,u+M]=O(w/r)S and ||q||=(1+o(1))S uniformly in p (w fixed).

## 2. A quadrature correction with no loss of the leading constant

Put T=||q||_[u,u+M]. The rescaled Legendre reproducing kernel of degree <r has absolute value ≤r²/M, by |P_k|≤1 and Σ_(k<r)(2k+1)=r². Therefore
```
T ≤ (r²/M) ∫_[u,u+M] |q(t)| dt.
```
The old rectangle quadrature bounded variation of |q| by 2rT, which subtracts 2 from C in the support estimate. Instead use trapezoids. For f=|q|, f' is piecewise continuous, with total variation at most 4r ||q'||: variation of q' on ≤r monotone pieces contributes at most 2r||q'||, and sign flips at ≤r roots contribute at most another 2r||q'||. On each unit cell, the trapezoidal error is the integral of (t−j−1/2) f'(t); subtract a constant from f' to bound its magnitude by one fourth the variation on that cell. The sum is at most Var(f')/4 (jumps at cell boundaries can only increase the available global bound). Since Markov gives ||q'||≤2r²T/M, the error is O(T). The sum of all grid absolute values dominates the trapezoid sum, so
```
T ≤ (r²/M) (Σ_I |q(j)| + O(T)).
Σ_I |q(j)| ≥ (Cr−O(1))T.
```
For the polynomial derivative bound see [the Markoff–Duffin–Schaeffer paper](https://doi.org/10.1073/pnas.82.4.955); the first-derivative Markov inequality is its classical interval case. The Legendre kernel application is also derived in [the real-tail proof](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md).

## 3. Integrate the ramp, not its maximum

The fixed prefix contributes at most b Σ_(j=0)^s |p(j)|. At left distance d=u−j from I, the exact Chebyshev extrapolation bound is
```
|p(j)| ≤ S cosh((r−1) arcosh(1+2d/M))
       ≤ S cosh(2r√(d/M)).
```
Since s/r≤τ+o(1), the ramp sum is at most
```
b S r [ ∫_0^τ cosh(2√(v/C)) dv + o(1) ].
```
This follows from the increasing integrand and Riemann sums, uniformly in p. The exterior signed geometric target from the real-tail proof costs only O(bS), as in Euler: the extrapolation factor at −n is at most exp(2√((τ+o(1))/C)+2√(n/(Cr))), and multiplying by (64/81)^(n−1) gives a uniformly convergent majorant.

The entire remaining moment demand F(p) thus satisfies
```
|F(p)|/(b Σ_I |q(j)|) ≤ (1/C)∫_0^τ cosh(2√(v/C))dv + o(1)
                      = [x sinh x−cosh x+1]/2 + o(1),
x=2√(τ/C).
```
The estimate is uniform in all nonzero test polynomials. For C>4τ/x_0², the limiting ratio is strictly less than one. Choose β strictly between the ratio and 1, then fix w large enough that (17+128/w)β<17. Convex separation places the required simultaneous moment vector inside the smoothed-box image for sufficiently large r. Its tail and joins have a fixed positive slack in the digit cap.

Now round the *carry polynomial* by the integral quotient lemma, not the averaging inputs. The required first r carry Hasse coefficients are integral, as is the fixed prefix. Rounding the quotient by (z−1)^r changes each carry by at most 2^(r−1), preserving support and marks; hence all edge changes are O(2^r)=o(b), within the fixed slack. The prefix stays integer and unchanged. The total length is at most Cr³+O(r)+w+O(1). Taking arbitrary C above the root constant proves the claim.

For the explicit rational C=81/4, τ<301/25=12.04 follows by 81^301>64^301·17^25. Then x²<4816/2025 and the limiting ratio <0.998. One may choose β=999/1000 and w=65536, with (17+128/w)β<17. The large fixed w affects the lower-order length only. An exact rational check of the decimal bound:
```python
from fractions import Fraction as F
from math import factorial
assert 81**301 > 64**301 * 17**25
z=F(4816,2025)
term=lambda k:F(2*k-1,2)*z**k/factorial(2*k)
# For k>=7, term(k+1)/term(k)=z/((2*k-1)*(2*k+2)).
assert sum(term(k) for k in range(1,7))+term(7)/(1-z/(13*16)) < F(998,1000)
assert (17+F(128,65536))*F(999,1000)<17
```

## Three old mechanisms, now joined

- [May kernel-residue atlas](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/07-reflections/kernel-residue-trick-atlas-2026-05-30.md): its convolution-to-pinned-statistic move is literal here; the kernel is a box average and the pinned statistic is the signed moment at each polynomial direction.
- [THM-2412 exact Delta/exponential/Newton companion](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/04-computation/delta_exponential_central_newton_split_thm2412.py): on polynomials the averaging operator is a sum of shift powers E=1+Delta, triangular with unit diagonal in the Newton basis. This explains why a finite signed-tail filter does not remove a moment direction, and why its approximate inverse has small norm on the long clock.
- [October linked pending-block geometry](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/tail_geometry_20261021c/check.py): its named signed generator support is evaluated *before* taking a scalar envelope. Here the same choice replaces a scalar carry cap with a smoothed zonotope and retains its simultaneous support function.

In parallel with Euler's sharper asymptotics and Hadamard's exact integral rounding, the new mechanism is to exploit correlation of neighboring carries rather than allow arbitrary independent adjacent extremes. The leading constant remains open, as does pinning the phase or enforcing actual Collatz orbits.


## 4. The exterior Legendre kernel itself lowers the constant further to 15

**Stronger result:** limsup L_min(r)/r³ ≤ τ/t_0 = approximately 14.7191, where t_0 is the unique positive root of Σ_(k≥1) t^k/(k!)²=1. In particular an explicit rational upper constant is 15.

The averaging and trapezoidal argument above was independently reached in parallel by other collaborators; this improvement uses the actual exterior reproducing kernel instead of factoring the bound into a Chebyshev extrapolation times the interior maximum. Keep the same choices of u, M, w and q. For distance d=u−j≥0 left of the grid, reproduce q at j in the Legendre basis on the full interval. The kernel bound is
```
|q(u−d)| ≤ [ ∫_I |q(t)|dt / M ] Σ_(k=0)^(r−1) (2k+1) P_k(1+2d/M).
```
Indeed parity removes the sign of the exterior Legendre polynomial, all P_k(1+2d/M) are nonnegative, and the interior factors have absolute value ≤1. The prior grid bound gives ∫_I |q| ≤ (1+O(1/r))Σ_I |q| and S≤O(Σ_I|q|/r). Also q−p has norm O(S/r) on the interval (fixed w), so Chebyshev extrapolation bounds its norm at all ramp sites by O(S/r). Summed over the O(r) ramp sites, replacing p by q changes their moment estimate by only O(bS); the exterior geometric demand remains O(bS).

For fixed v=d/r in a bounded nonnegative interval, use the exact expansion
```
P_k(1+2z)=Σ_(h=0)^k binom(k,h) binom(k+h,h) z^h.
```
It follows from Rodrigues' formula (or differentiating the shifted polynomial). As r→∞ and M/r³→C,
```
r^(−2) Σ_(k<r) (2k+1) P_k(1+2vr/M)
  → Σ_(h≥0) (v/C)^h / ((h+1)(h!)²).
```
For fixed h, the two binomials have product k^(2h)/(h!)² plus a polynomial of lower degree in k; the weighted sum divided by r^(2h+2) tends to 1/((h+1)(h!)²). Uniform domination on 0≤v≤τ+1 follows from binom(k,h)binom(k+h,h)≤(2r²)^h/(h!)² when k<r and h≤k. The factorial-decaying bound permits uniform convergence and integration; this also justifies replacing the ramp grid by its Riemann sum.

The resulting uniform support ratio has limsup at most
```
(1/C) ∫_0^τ Σ_(h≥0) (v/C)^h / ((h+1)(h!)²) dv
   = Σ_(k≥1) (τ/C)^k / (k!)².
```
The series is the modified Bessel function I_0(2√(τ/C))−1, but the positive series alone proves the assertion. For every C>τ/t_0 choose β between the limiting ratio and one, then w fixed large enough for (17+128/w)β<17. All previous integral quotient-rounding steps apply unchanged. If C=15, τ/C<301/375, and the ratio is below 0.979. Choose β=99/100, w=1024, giving 16.95375b in the edge cap. An exact rational bound:
```python
from fractions import Fraction as F
from math import factorial
t=F(301,375)
a=lambda k:t**k/factorial(k)**2
assert sum(a(k) for k in range(1,9))+a(9)/(1-t/100)<F(979,1000)
assert (17+F(128,1024))*F(99,100)<17
```
The archive connection to the May kernel-residue atlas becomes particularly literal: evaluating the same kernel at the exterior marked coordinate avoids the maximum-norm projection and improves the asymptotic constant. The signed generator support and Newton shift dictionary remain the other two implementation mechanisms. Neither this nor the independent smoothing bounds imposes a pinned phase or an actual Collatz orbit.


## 5. Endpoint mass cannot all sit at the endpoint: upper constant 14.1

The independently obtained 14.719033… exterior-kernel bound still overprices the maximum of every Legendre term. The following uniform correction answers that concern quantitatively:
```
limsup L_min(r)/r³ ≤ 141/10 = 14.1.
```
More precisely, replace the support envelope of Section 4 by
```
(485/512) Σ_(k≥1) (τ/C)^k/(k!)².
```
The correction works for every polynomial in the grid, not just an endpoint extremizer.

Write t∈[−1,1] for the rescaled interior coordinate, λ_k=k(k+1). For k≥1 put
```
E_k(t)=P_k(t)²+(1−t²) P'_k(t)²/λ_k.
```
The Legendre differential equation gives E'_k(t)=2t P'_k(t)²/λ_k, so E_k increases on [0,1] to E_k(1)=1. Also P'_k(1)=λ_k/2 and |P''_k(t)|≤P''_k(1)=λ_k(λ_k−2)/8. For the inequality, use the elementary derivative identity P'_k=Σ_(j<k,k−j odd)(2j+1)P_j; differentiating again leaves nonnegative coefficients in the Legendre basis. Hence the second derivative is bounded in absolute value by its endpoint value.

For k<r and 0≤v≤1, at t=1−v/r²,
```
P'_k(t) ≥ λ_k (1/2 − v/8),
```
because λ_k−2≤r². Integrate the energy derivative over the endpoint strip and use evenness of |P_k|. With d(t)=min(1,r²(1−|t|)) and J(v)=∫_0^v (1/2−h/8)² dh = v/4−v²/16+v³/192, this gives
```
|P_k(t)|² ≤ E_k(|t|) ≤ 1−2(1−1/r²)(λ_k/r²)J(d(t)),
|P_k(t)| ≤ 1−(1−1/r²)(λ_k/r²)J(d(t)).
```
The square-root inequality is valid since the subtracted energy lies in [0,1]. For k=0 the last bound also holds.

Normalize |q| on the interval to a probability measure μ. The interior Legendre bound T≤(r²/M)∫|q| shows μ{d(t)≤v}≤v for 0≤v<1: the two endpoint strips have combined original length v M/r². Consequently, since J is increasing,
```
∫ J(d) dμ ≥ ∫_0^1 J(v) dv = 27/256.
```
In the exterior reproducing estimate use this averaged Legendre bound instead of |P_k(t)|≤1. For exterior argument a≥1, the factors P_k(a) are nonnegative and nondecreasing in k, as seen in their positive binomial expansion. Chebyshev's weighted sum inequality thus gives
```
Σ_(k<r)(2k+1) P_k(a) λ_k/r²
  / Σ_(k<r)(2k+1) P_k(a)
 ≥ Σ_(k<r)(2k+1)λ_k / r^4
 = (r²−1)/(2r²).
```
It follows that the exterior estimate of Section 4 has an extra multiplicative factor at most
```
1− (27/512) (1−1/r²)^2 → 485/512.
```
The error from replacing p by q, remote geometric demand, and integral-to-grid comparison remains o(1), exactly as before. This establishes the new limiting envelope and hence the bound by the same smoothed-box separation and integral rounding.

For C=141/10, use τ<301/25, t=602/705. The envelope is <999/1000 by the following entirely rational calculation. Choose β=9995/10000, w=65536, so the edge cost is strictly less than 17b before rounding.
```python
from fractions import Fraction as F
from math import factorial
t=F(602,705)
a=lambda k:t**k/factorial(k)**2
assert F(485,512)*(sum(a(k) for k in range(1,9))+a(9)/(1-t/100)) < F(999,1000)
assert (17+F(128,65536))*F(9995,10000)<17
```
This particular improvement uses the mass capacity of a marked boundary strip, not a new near-endpoint real extremizer. It is a strict improvement over the `I_0=2` envelope even if the latter root is evaluated exactly. Stronger energy profiles or a signed-kernel minimax may further lower it. Pinned-phase and actual orbit constraints remain separate.
