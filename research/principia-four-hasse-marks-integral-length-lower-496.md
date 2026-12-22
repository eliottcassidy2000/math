# Four Hasse marks force at least 496 digits at moment 709,961

This follows the [three-mark construction](https://github.com/eliottcassidy2000/math/blob/f23708f8c290037ed28a0fed025adec862f23df8/research/principia-three-hasse-marks-exact-length-242.md) and uses [the sharp moment formula](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md). The length 496 is a lower bound, not an integer witness or a result about pinned trajectories.

At the critical moment the digit cap is D=1,419,922. The terminal carry is a nonzero multiple of 17^4 and |b| ≤ floor(D/17) < 2·17^4, so by negating if needed b=83,521. Reverse the carry list to y_0=b, y_L=0, e_j=81y_j−64y_(j+1), with weights w_j=(64/81)^j/81. The weighted sum equals b. Reversal preserves the four zero moments because a polynomial of degree at most three remains of that degree after reflection. Zero padding on the y_L side preserves them and b, so it suffices to exclude L=495.

Subtract a cubic interpolant to w at indices (47,171,323,447). The residual r has the same weighted sum as w, by the moments. On the prefix j<47, the coefficient of y_j (1≤j<47) is 81r_j−64r_(j−1)≤0, and the coefficient of y_47 is −64r_46≤0. Insert the integer lower envelope into this part; use D·Σ|r_j| for the rest. This gives a bound in [83520.954587,83520.954588), below b.

```python
from fractions import Fraction as F
from math import prod
L,D,b=495,1419922,83521
V=(47,171,323,447)
w=[F(64,81)**j/81 for j in range(L)]
r=[w[j]-sum(w[k]*prod(F(j-t,k-t) for t in V if t!=k)
            for k in V) for j in range(L)]
assert r[46]>0 and all(81*r[j]<=64*r[j-1] for j in range(1,47))
g=b
U=0
for j in range(47):
    h=max(-(D//17),-((D-81*g)//64))
    U+=r[j]*(81*g-64*h)
    g=h
U+=D*sum(abs(t) for t in r[47:])
assert F(83520954587,10**6)<=U<F(83520954588,10**6)<b
```

The interpolation nodes were suggested by rounding the four shifted roots of Chebyshev U_4 to the length grid, then checking nearby integer sites. The proof checks the actual rational signs and sum; it does not assume those nodes optimize the discrete bound. The three-mark square-spacing exchange extends formally to the signed pattern (−1,3,−3,1) at (i,i+s,i+2s,i+3s). It preserves carry moments of order 0,1,2 and changes the carry moment of order three in the binomial basis by s³. Only the edges incident to the four actual sites need a legality check. For the digit marks the corresponding third-order change is 17s³ because the lower carry moments are fixed. There is no claim that enough of these exchanges can be made at length 496.
