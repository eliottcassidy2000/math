# An exact scale-sensitive instability of the Gilbreath (3,1) retraction

The [ratio-rigidity example](https://github.com/eliottcassidy2000/math/commit/2998ef20a7c8487049ff56dc477269f01de14e67) exhibits leakage with slope 1 at depth four. There is no comparably small uniform sensitivity at larger depths. At depth 128 the following binary mask, with its first bit on the left, has an exact right leakage slope **57,236,296,652** at output address 50 (zero-based), with nominal output zero:
```text
01111110111100001101000100110000000101011011101101011101110001001100111101111111100011011011011001010101000000111101111010101001
```
Take the two amplitudes to be 3+ε and 1. For every 0<ε<1/116803783785 that output is **exactly** 57236296652 ε. In particular ε=1/(2·116803783785), an error less than 4.3·10^−12 at input, creates a spurious output greater than 0.24. Approaching from below gives the different exact slope 28,016,639,336 in |ε| at the same address. This is an explicit finite witness, not a proven asymptotic growth rate for the worst mask.

The [complete fixed-mask classification](https://github.com/eliottcassidy2000/math/blob/a07766c9fb62abfcc80f0fbc5407f2340a56ef4c/research/gilbreath-all-weighted-masks-classification-pinned-max.md) is exact and not contradicted. It is the implementation of a binary noncommuting mask **near** the special amplitude ratio that is ill-conditioned. The mark is the common named address and the branch is one-sided; a derivative across the crease would identify different tangent directions.

## Certificate

Use affine pairs (a,b) for a+b ε. Taking absolute value for ε>0 picks the lexicographic sign of (a,b). If the signs of a and b conflict, the selected branch is valid up to |a/b|; taking the minimum over all operations certifies the complete replay on an open interval. For the left derivative use initial amplitude 3−ε. No finite-difference rounding is used.

```python
from fractions import Fraction
w="01111110111100001101000100110000000101011011101101011101110001001100111101111111100011011011011001010101000000111101111010101001"
assert len(w)==128
def replay(direction):
    x=[(3*int(c),direction*int(c)) for c in w]+[(int(c),0) for c in w]
    limit=None
    for i in range(len(w)):
        y=[]
        for (u,v),(U,V) in zip(x,x[1:]):
            a,b=U-u,V-v
            if a*b<0:
                q=Fraction(abs(a),abs(b))
                limit=q if limit is None else min(limit,q)
            if (a,b)<(0,0):
                a,b=-a,-b
            y.append((a,b))
        x=y
    return x[50],limit
assert replay(1)==((0,57236296652),Fraction(1,116803783785))
assert replay(-1)==((0,28016639336),Fraction(1,58163221451))
```
Related mechanisms: [the exact Farey bank](https://github.com/eliottcassidy2000/math/commit/e54ddf85f2786a12e3a00a5013b6760bfe1a6038) tracks ratios at sign changes; [the dyadic Pascal retraction](https://github.com/eliottcassidy2000/math/blob/68f722d8f72865c09da8369b1906584f1a838f9e/research/gilbreath-exact-dyadic-mask-pascal-retraction-all-depths.md) controls only the exact pinned ratio; [the Petersen Gram readout](https://github.com/eliottcassidy2000/math/commit/96c60d085866b1db207845330cad2efa7532dd3f) is another setting where exact rational recovery and metric conditioning must be distinguished.
