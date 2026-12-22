# Retaining the sign in the Chebyshev kernel gives a cubic upper constant of 9

This sharpens [Shannon's Chebyshev-U bound 9.47291](https://github.com/eliottcassidy2000/math/blob/28cd3b9fce5c6fffbae1fcffd9ad95639ee6bfea/research/shannon-principia-critical-carry-chebyshev-u-cubic-upper.md). Keep the same smoothed amplitude box and integer Hasse-quotient rounding. The only change is to compute the whole ramp functional before taking the absolute value of the signed sine kernel. The unrestricted signed model satisfies limsup L_min(r)/r³≤9. This is not a pinned-phase result.

Put τ=ln(17)/ln(81/64), and M~Cr³. In the fixed greedy ramp of [the original construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md), write d_j=b−y_j, b=17^r. While the next carry is positive and not clamped, (81/64)d_j+1/64≤d_(j+1)≤(81/64)d_j+65/64. It follows that the first zero is at s=τr+O(1) (the lower bound uses d_(s−1)≥b/2 for large r, since y_s=0 implies 81y_(s−1)≤D). The lower recurrence also gives d_j≤b(64/81)^(s−1−j) for j<s. Thus replacing every ramp height by b changes the functional by O(b S) where S is the tail's polynomial supremum; bounded-distance Chebyshev extrapolation applies to the ramp. That is lower order. The near-identity effect of smoothing's adjoint and the exterior geometric demand are likewise lower order by Shannon's argument.

Use Shannon's basis, with the left end represented by x=cos θ at θ=0. For each ramp site at distance d the **signed** kernel, relative to the unweighted interior integral, is
```
(4/(πM)) Σ_(k=1)^r U_(k−1)(1+2d/M) sin(kθ).
```
Sum over the ramp first. The coefficients in this sum are positive nondecreasing in k. If rθ stays bounded with rθ→z, the summed kernel tends to
```
(4/π) ∫_0^1 W_a(t) sin(zt) dt,
W_a(t)=(cosh(2t√a)−1)/(2t),   a=τ/C.
```
Indeed U_(k−1)(1+2d/M)/r tends to sinh(2t√u)/(2√u) for k/r→t and d/(Cr)→u, uniformly over the two compact grids. Integrating in u from 0 to a gives W_a. Along any sequence with rθ→∞, summation by parts against the geometric sum bounds the finite kernel by O(1/[r sin(θ/2)]), which tends to zero (the last monotone coefficient is O(1/r)). Hence the limiting supremum is the supremum over real z≥0 of the absolute displayed integral times 4/π.

**Rational check at C=9.** Here 1.336<a<1.338, by elementary log series bounds. On this range W_a(1)<2.06 and |∂_a W_a(t)|<2.3 for 0≤t≤1 (positive power series, largest at t=1). For z≥6, integration by parts, W_a(0)=0, and monotonicity give |∫ W_a sin|≤2W_a(1)/z. For z∈[0,6], fix a_0=1.338 temporarily. Expand W to k=12 and sine through power 37. The integral of the product at mesh points i/100 has absolute value <743/1000, checked exactly below. The series remainders contribute <1/10000 by the Taylor bounds on [0,6] and consecutive-term ratios for cosh. Moving to the nearest grid point costs at most .005·2.06 and changing a by at most .002 costs .002·2.3. Multiplying all bounds by 4/π gives a normalized supremum <.97.
```python
from math import factorial as f
D=1000**12*100**37*f(24)*f(37)*f(61)
g=[]
for l in range(19):
    x=0
    for k in range(1,13):
        den=1000**k*100**(2*l+1)*f(2*k)*f(2*l+1)*(2*k+2*l+1)
        assert D%den==0
        x+=(D//den)*2**(2*k-1)*1338**k
    g.append(x)
for i in range(601):
    assert 1000*abs(sum((-1)**l*g[l]*i**(2*l+1) for l in range(19)))<743*D
```
The smoothing width can be fixed large enough to permit amplitudes above .97b with strict digit slack. The real convex support check and exact integer rounding therefore apply as before. The gain comes from cancellation between Chebyshev modes, not from a claim that only a few moment tests matter.
