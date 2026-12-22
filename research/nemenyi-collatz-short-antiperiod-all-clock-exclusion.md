# All-clock exclusion for short antiperiodic Collatz repairs

Let p,q be positive integers with q≥6 and D=2^p−3^q>0. Then

    D > 2^q + 1.

Consequently, in a coprime Christoffel clock with z^q=1/2, if the repaired carry has g=gcd(D,carry) and z^m=−1 mod g for some 1≤m≤q, it cannot close an ordinary positive 3x+1 cycle. In fact g divides 2^m−(−1)^q, so g≤2^q+1<D. This uses Riemann's [size approach](https://github.com/eliottcassidy2000/math/blob/e2e555b70a3b620305fe3ed6edfc8657fa646561/research/riemann-principia-collatz-short-antiperiod-denominator-escape.md), with the finite range closed below.

## Clock size certificate

If p≥2q the claim is immediate from 4^q−3^q>2^q+1 for q≥6. Otherwise apply the two-rational specialization of [Matveev](https://doi.org/10.1070/IM2000v064n06ABEH000314); for the explicit constant see [Languasco et al., Theorem 2.1](https://pure.mpg.de/rest/items/item_3607286_6/component/file_3699621/content#page=4). With rational bases 2,3, logarithmic parameters 1,2, and exponent bound 2q, the bound is

    log(D/3^q) > −10^10 (1+log(2q)).

For q≥10^13 this implies D>2^q+1: q log(3/2)−10^10(1+log(2q))>log 2 at the threshold and is increasing thereafter (use log(3/2)>0.4 and log(2·10^13)<31).

For 100≤q≤10^13, use the single reduced approximant

    A/B = 83130157078217 / 52449289519716,
    |A/B−log(3)/log(2)| < 1/B².

Since q<B/2, |p−q log(3)/log(2)|>1/(2B), by comparing to p−qA/B. Positivity of D and exp(u)−1≥u give D>3^q/(4B). The exact integer inequality 3^100>8B·2^100 suffices for this whole interval.

For 6≤q<100 it suffices to check p just above q log(3)/log(2). The following literal integer code proves the approximation, its coprimality, the pivot, and the last small interval.

```python
from math import gcd
S = 10**65
A, B = 83130157078217, 52449289519716
def log_lo(d):
    return sum((2*S)//((2*k+1)*d**(2*k+1)) for k in range(150))
L2, L3 = log_lo(3), log_lo(2)
# The 150-term series is 2 atanh(1/d); rounding loses <150 units,
# and the positive tail loses <1 more unit for d>=2.
assert gcd(A,B) == 1
assert B*(abs(A*L2-B*L3)+151*(A+B)) < L2
assert 2*10**13 < B
assert 3**100 > 8*B*2**100
for q in range(6,100):
    t = 3**q
    assert 2**t.bit_length() - t > 2**q + 1
```

## Application to bands

In the [Christoffel repair polynomial](https://github.com/eliottcassidy2000/math/blob/3621f1f1c7f93123f624424098b023804839d28c/research/erdos-principia-collatz-christoffel-antiperiodic-repair-obstruction.md) take

    P(Z) = Σ_(j=0)^(2r) (−1)^j Z^(Lj),  L≥1, r≥2 even,
    K=Lr, s=p−q, and 2K<min(s,q−s).

The coefficient-prefix sums of P−Z^K are 0 or +1 strictly below K, zero at K, and 0 or −1 strictly above K. These are exactly the permitted raising and lowering slots; the stated separation gives legal disjoint adjacent swaps, as in the cited repair construction. Here P divides Z^m+1 with m=L(2r+1)≤5K/2<5q/8. Thus the exclusion holds for every such band spacing, including L≡2 mod4 and odd q. This does not exclude general Christoffel repairs or other cycles.
