# The fair-word near-balance log phase really oscillates

The [fair-word phase formula](https://github.com/eliottcassidy2000/math/blob/d5da740afa9a08631b55159c63699750188674e6/research/shannon-erdos-dyadic-near-balance-exact-log-phase.md) leaves a stationary CDF. Contrary to the possibility of an exact pure power law, a 17-letter integer certificate proves that H(c)/c^β is nonconstant, β=log(2)/log(3/2). This complements [Euclid's carry-weighted result](https://github.com/eliottcassidy2000/abstract-structures/blob/15f7f51d87d052ad95601bc8ad9040bd35bb3617/abstract-concepts/erdos-carry-near-balance-nonconstant-log-phase.md); his concentration argument for the carry law does not give this fair-word comparison. [Weil's independent contraction proof](https://github.com/eliottcassidy2000/math/blob/f280399c6af12280fa7f48a2532957fd306dd0ea/research/weil-erdos-near-balance-log-phase-nonconstant.md) proves fair-word oscillation qualitatively via a repeating cylinder; the certificate below instead separates two specified phases.

Write X=u/(v) immediately after a forced B at a stationary time. The fair-word phase identity is
```
H(c)=(1/2) E[2^(−ceil(log_(3/2)(X/c)))].
```
Condition on the 17 fair letters before the forced switch, which give 2^17 equiprobable cylinders. On each cylinder, the ratio after the forced switch has the form v/[4(u+w)] for the row before the switch. Its minimum and maximum over possible incoming rows are bounded by its values on the three basis rows at the beginning of the cylinder: a nonnegative input produces a nonnegative combination, so the ratio is bracketed by the extremal vertex ratios. An identically zero image is dropped, and a positive numerator over zero is infinity. Intersect the resulting interval with the invariant universal interval [1/10,3/2]. Evaluating the decreasing integrand on the two endpoints produces rigorous bounds without sampling the stationary measure, approximating logarithms, or assuming continuity.

The resulting lower and upper bounds for H, in units of 2^(-23), are
```
phase 9/8:   [26129744,27421344]
phase 11/8:  [32649056,34548736].
```
In particular 34548736/26129744 < (11/9)^(3/2), as verified by the integer inequality 34548736² · 9³ < 26129744² · 11³. Since β>3/2 (4>27/8), H(11/8)/(11/8)^β is strictly smaller than H(9/8)/(9/8)^β.

## Exact replay (Python, arbitrary precision integers)

```python
from fractions import Fraction as Q
from itertools import product

def A(u, v, w):
    return 4*u, 6*v, v

def B(u, v, w):
    return v, 4*(u+w), 4*u

def endpoint_power(x, c):
    for e in range(-12, 6):
        if x <= c * Q(3, 2)**e:
            return 1 << (5-e)
    raise AssertionError

total = [[0,0],[0,0]]
for word in product((A,B), repeat=17):
    images = [(1,0,0),(0,1,0),(0,0,1)]
    for M in word:
        images = [M(*x) for x in images]
    finite = [Q(v,4*(u+w)) for u,v,w in images if u+w]
    infinity = any(v and not u+w for u,v,w in images)
    lo = max(Q(1,10), min(finite,default=Q(3,2)))
    hi = Q(3,2) if infinity else min(Q(3,2),max(finite))
    assert lo <= hi
    for i,c in enumerate((Q(9,8),Q(11,8))):
        total[i][0] += endpoint_power(hi,c)
        total[i][1] += endpoint_power(lo,c)
assert total == [[26129744,27421344],[32649056,34548736]]
assert total[1][1]**2*9**3 < total[0][0]**2*11**3
```
The factor 2^(-23) includes the outer half, the 17 fair choices and the denominator 2^5. Only the reference seam model is involved.

Three archive perspectives: [finite witness banks](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) suggest a certificate that does not require an exact continuous law; [two-row seam hardness](https://github.com/eliottcassidy2000/math/blob/d16f2f0c97567668572ef6fc54f545d434eddb1d/research/moonshine-wired-polarization-treewidth-two-subset-sum.md) distinguishes coupled constraints from separate scalar reads; and [Ferrers secondary phase](https://github.com/eliottcassidy2000/abstract-structures/blob/f83a0b0d15db75bb992ac70298ab88e035f8758e/abstract-concepts/shannon-ferrers-secondary-phase-balance.md) gives an earlier example of an exponent leaving a nonconstant log-phase correction.
