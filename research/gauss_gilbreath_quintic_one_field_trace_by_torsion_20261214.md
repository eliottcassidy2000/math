# One extension-field wheel, and just one residue digit, recover the signed quintic trace

The residue-ring readings of [Riemann](https://github.com/eliottcassidy2000/math/commit/28a42ad0aa71beb68dfb0d27e7bfdc60d597bf66), [Ramanujan](https://github.com/eliottcassidy2000/math/commit/5c9285aa4e2328873380d88a5910595d82818dfd) and [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/commit/68dfe352a17e88f94d44d9130f7fca4e52a8c85f) are distinct from this finite-field result. The previous [two-field decoder](https://github.com/eliottcassidy2000/math/commit/cd07650a2fa5cded4b0a2be15a6e549b803f220e) used both W(p) and W(p²). Use the rational 3-torsion and trace recurrences to choose **one** extension instead.

Let W(q) count values missed by x⁴(x+1) on F_q, and put
```
U(q)=30W(q)−11q+4+24[q≡1 mod 5].
```
Then U(q)=a_q+15[a_q even] for E: Y²=X³+25X²+200X+400. The point (0,20) has order three: the tangent slope is 5 and duplication gives (0,−20). It stays nonzero for p>5, so a=a_p satisfies a≡p+1 mod 3.

* **If p≡1 mod 3:** use W(p²) alone. The quantity V=U(p²)+2p is a²+15[a even]. If V≡1 mod 4 then a is odd and a²=V; if V≡3 mod 4 then a is even and a²=V−15. Exactly one of the two signs satisfies a≡2 mod 3.
* **If p≡2 mod 3:** use W(p³) alone. Since a₃=a³−3pa is always even, a₃=U(p³)−15. On the admissible integers a≡0 mod 3 the cubic is injective. Indeed equality at a≠b would imply a²+ab+b²=3p, with left side divisible by nine and right side not. Hasse's interval gives a finite search.

**Compressed wheel.** For p>16 the Hasse interval lies in (−p/2,p/2). In the first case only W(p²) mod 2p is needed: it gives V mod 4 for the parity test (30 times a multiple of 2p vanishes mod 4) and V mod p. The latter, after the parity correction, gives a² mod p. Its two square roots have centered lifts ±a, of which one has the required class mod 3. In the second case W(p³) mod p suffices: recover a³ mod p and invert cubing, a permutation of F_p since p≡2 mod 3. Centering gives the unique Hasse lift. In particular the input is not an exact high-precision integer even though the field has p² or p³ sites.

There is a degree-one shortcut when p≡5 or 7 mod 8. The critical simple-root cubic v³+5v−10 has discriminant −2·40², so Frobenius is a transposition in those classes and fixes exactly one root. Thus a is even and U(p)−15=a. For p>16 only W(p) mod p is necessary by the same centering.

These are field-count readouts, not claims of reduced enumeration time relative to the prime-square residue-ring decoder. No consecutive-prime theorem follows.

## Exact recurrence replay

The following treats all Hasse-admissible integral traces, not just traces observed for this curve, except that the degree-one shortcut additionally imposes its even-trace branch. The main wheel formula was independently tested over 1,226 prime fields and 11 quadratic extensions in the source proof.

```python
from math import isqrt
def center(a,p):
    a %= p
    return a if 2*a < p else a-p
def data(p,n,a):
    q = p**n
    t = (a, a*a-2*p, a*a*a-3*p*a)[n-1]
    return t+15*(t%2==0), q
for p in range(7,2000):
    if any(p%d==0 for d in range(2,isqrt(p)+1)): continue
    B=isqrt(4*p)
    n=2 if p%3==1 else 3
    A=[a for a in range(-B,B+1) if (a-p-1)%3==0]
    assert len({data(p,n,a)[0] for a in A})==len(A)
    for a in A:
        u,q=data(p,n,a)
        if n==2:
            v=u+2*p
            assert v%4 in (1,3)
            a2=v-15*(v%4==3)
            assert a2==a*a
            if p>16:
                roots={center(x,p) for x in range(p) if x*x%p==a2%p}
                assert {x for x in roots if (x-p-1)%3==0}=={a}
        elif p>16:
            inv3=pow(3,-1,p-1)
            assert center(pow((u-15)%p,inv3,p),p)==a
```

A direct affine change of model and the conductor-50 identification for E are discussed in [Hadamard's note](https://github.com/eliottcassidy2000/math/commit/4385212b30b9a864cd44cb051e417a72addc934e); the transposition quotient is also given by [Braden and Disney-Hogg](https://arxiv.org/abs/2208.13692).
