# Nine wraparound ports, two smooth exceptions: the hard companion floor classification

[Companion collision floor and no-wrap formula](https://github.com/eliottcassidy2000/math/commit/b7874fa7e354b5eb3e50f30e6f565e68eb9a0e40) gives three everywhere, while the [11→23 calculation](https://github.com/eliottcassidy2000/math/commit/a015341bbbe8df32dfeb2ba47ca5c867034bceef) shows that small-modulus aliases can raise it. Here is the full list of raised floors for prime pairs d≡3 mod 4, r=2d+1, with P>r prime on P≡1 mod 840 and P≡−1 mod dr.

* Floor **4** at r=47,719.
* Floor **6** at r=23,167,503,5879,29399.
* At every other such port the lower bound is **3**, attained under Dickson. At r=359 and 839 it is attained unconditionally by exceptional smooth denominators, although the eventual floor there is 6.

The seven raised floors are attained unconditionally by explicit primes below. This is about the companion row, not about a least successful residual or full Erdős–Straus.

## Finite classification proof

Let K be the product of the primes dividing gcd(105,r+1), B=2dK, X=(P+r)/4, and U=X/B. Mark the distinct prime factors of B separately. The centered ratios
```
P^x · ∏_{p|B} p^{e_p} · U^z,    x,e_p,z∈{−1,0,1}
```
are all available in the actual divisor box, even if U shares factors with B: the absolute total exponent never exceeds its valuation in PX. If two tuples have the same rational value, x is equal by the P valuation. A difference with z equal forces all other exponents equal. A difference with z unequal forces U to be supported on B and v_p(U)≤2 for each p. Thus **outside U|B²** the displayed box embeds. Its residue count depends only on the fixed U≡−1/(4B) mod r, not its other factors. Call the resulting count C after dividing by two for inversion.

If r>16K²+1, C=3 by the bounded signed rational calculation in the linked no-wrap proof. Only r≤176401 can fail that inequality. The replay gives 49 pairs in the tighter finite range r≤16K²+1; 40 still give C=3 and nine give C>3. For those nine, enumerate all U|B², apply the exact prime/congruence filters, and count with the actual exponent box. Only two compatible primes beat C.

| r | C | prime-cofactor witness P | cofactor U |
|---:|---:|---:|---:|
| 23 | 6 | 383041 | 1451 |
| 47 | 4 | 12844441 | 23269 |
| 167 | 6 | 1525292161 | 109387 |
| 359 | 6 | 2645111281 | 123143 |
| 503 | 6 | 5069562961 | 120223 |
| 719 | 4 | 9137999641 | 212117 |
| 839 | 6 | 18604252801 | 52859 |
| 5879 | 6 | 391908237841 | 158747 |
| 29399 | 6 | 25047461093761 | 2028601 |

The two exceptional prime inputs are P=128521 at r=359 with X=2²·3²·5·179 and P=703081 at r=839 with X=2²·3·5·7·419; each has exactly three representations. The three rejected congruent inputs with a count below C are 27721, 34556761 and 864271801, all composite. The primes in the witness table give C exactly since their cofactor U is a prime outside B. For ports with C=3, the admissible two-form CRT argument in the linked proof with the same forced part B gives attainment under Dickson even when these ports are below the no-wrap bound.

## Replay (Python 3.8+, no dependencies)

```python
from itertools import product
from math import isqrt, prod

def prime(p):
    return p >= 2 and (p == 2 or (p%2 and all(p%q for q in range(3,isqrt(p)+1,2))))

def count(r, bases, widths):
    powers = [[pow(a,e,r) for e in range(-w,w+1)] for a,w in zip(bases,widths)]
    hits = sum(prod(v)%r == r-1 for v in product(*powers))
    assert hits%2 == 0
    return hits//2

checked, raised, exceptions, composites = 0, {}, [], []
for d in range(11,88201,4):
    r = 2*d+1
    Q = [q for q in (3,5,7) if (r+1)%q == 0]
    if r > 16*prod(Q)**2+1 or not prime(d) or not prime(r):
        continue
    checked += 1
    L = [2,d,*Q]
    B = prod(L)
    T = -pow(4*B,-1,r)%r
    C = count(r,[r-1,*L,T],[1]*(len(L)+2))
    if C == 3:
        continue
    raised[r] = C
    for E in product((1,2,3),repeat=len(L)):
        X = prod(a**e for a,e in zip(L,E))
        P = 4*X-r
        if P <= r or P%840 != 1 or P%(d*r) != d*r-1:
            continue
        W = count(r,[r-1,*L],[1,*E])
        if W < C:
            (exceptions if prime(P) else composites).append((r,P,W))
assert checked == 49
assert raised == {23:6,47:4,167:6,359:6,503:6,719:4,839:6,5879:6,29399:6}
assert exceptions == [(359,128521,3),(839,703081,3)]
assert composites == [(167,27721,3),(5879,34556761,3),(29399,864271801,3)]
for r,P,T in [(23,383041,1451),(47,12844441,23269),
              (167,1525292161,109387),(359,2645111281,123143),
              (503,5069562961,120223),(719,9137999641,212117),
              (839,18604252801,52859),(5879,391908237841,158747),
              (29399,25047461093761,2028601)]:
    d = (r-1)//2
    L = [2,d,*[q for q in (3,5,7) if (r+1)%q == 0]]
    assert P%840 == 1 and P%(d*r) == d*r-1
    assert P+r == 4*prod(L)*T and T not in L and prime(P) and prime(T)
    assert count(r,[P,*L,T],[1]*(len(L)+2)) == raised[r]
```
