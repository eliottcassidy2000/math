# An endpoint bound certifies any quartic block table below ten carries

Fix all named site residues modulo an odd M, a starting site, and the eight-gap moments of degrees 0 through 4 on each block. In half-gap units write a_i = r_i + M k_i with 1 ≤ r_i ≤ M fixed and k_i ≥ 0. The total carry count is determined by the endpoint. Under the uniform promise that it is at most nine, the half-gap tape is uniquely determined, with no fifth-moment label needed. The promise is sharp at ten, even with cap 6M and arbitrary fixed residues. This concerns arbitrary common coarse moment data, not the actual moment table of a prime tape; on the true least-representative history no carries occur.

If two tapes collide, a changed block has difference vector w in units M. Its generating polynomial is divisible over Z by (1-X)^5 (vanishing ordinary moments is equivalent to vanishing falling factorial moments at 1). The polynomial has degree at most seven, so it equals (1-X)^5(a+bX+cX^2). The minimum positive coefficient mass of a nonzero such vector is 10. To verify the lower bound, mass at most 9 would bound each coefficient in absolute value by 9, hence |a|,|c|≤9 from the two endpoints and |b|≤54 from coefficient 1. Exhaust this integer box by the short replay below. The witness (1,-3,1,5,-5,-1,3,-1), from (1-X)^5(1+X)^2, has positive and negative mass ten. Its entries are odd, so it also changes the parity history. Taking the two carry arrays to be its positive and negative parts, with identical tapes elsewhere, gives a collision at total carry count ten and cap 6M. Each tape has total distance 20M in site coordinates beyond the endpoint obtained from the least representatives.

```python
from itertools import product
P = [1,-5,10,-10,5,-1]
def coeff(j):
    return P[j] if 0 <= j < len(P) else 0
for a,b,c in product(range(-9,10), range(-54,55), range(-9,10)):
    if a or b or c:
        w = [a*coeff(i)+b*coeff(i-1)+c*coeff(i-2) for i in range(8)]
        assert sum(max(0,x) for x in w) >= 10
```

The endpoint proof does not test compositeness in the gaps, and certifying gap values from named site residues is not certifying that the names are consecutive primes.