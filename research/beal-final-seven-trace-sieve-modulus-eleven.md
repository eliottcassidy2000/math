# Eleven is the first single modulus for the final seven-trace test

In the [public Beal preprint, §2.4](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=8), the last trace branch has p=7, |d|=243 and two candidates t=−83,43. The paper rules out both modulo 13. One can instead use modulus **11**, the smallest single modulus for this final polynomial test. This changes neither the earlier height bound nor the arithmetic branch reduction.

Writing z=a² and v=(z+3·243²)/4, the equation being tested is
```
t^7 = B(a) = z^3 - 5 z^2 v + 6 z v^2 - v^3 .
```
Modulo 11 this polynomial is 2z³+3z²−z−3. For z in the six square residues (0,1,3,4,5,9) its outputs in order are (8,1,9,4,9,6). Meanwhile (−83)^7≡3 and 43^7≡10, neither in that image. The smaller moduli 2,…,10 all retain at least −83: use a=5 at 5 and 10, and a=1 otherwise. These witnesses are odd, prime to 3, and their v is prime to 6·729·83, so they also respect the unit conditions on this branch. This does not claim minimality among all possible prior branch arguments, only among single-modulus replays of this last displayed test.

The two roles of 11 are different. The preprint's p≥11 range is a *size split on the exponent* in an earlier argument. Here 11 is a *test modulus for the distinct p=7 branch*. The nearby numeral does not identify the two steps.

```python
from math import gcd

def B(a):
    z = a*a
    v = (z+3*243**2)//4
    return z**3-5*z*z*v+6*z*v*v-v**3

d = 243
zs = sorted({a*a % 11 for a in range(11)})
assert zs == [0,1,3,4,5,9]
assert [(2*z**3+3*z*z-z-3)%11 for z in zs] == [8,1,9,4,9,6]
assert [pow(t,7,11) for t in [-83,43]] == [3,10]
for m in range(2,11):
    a=5 if m in {5,10} else 1
    v=(a*a+3*d*d)//4
    assert a%2 and a%3 and gcd(v,6*729*83)==1
    assert (B(a)-(-83)**7)%m==0
```
