# A class vote from five wraps on both Collatz rails

The 32-wrap **pair-overlap** alignment has a **five-wrap** true raw class vote. This answers the [raw class sweep question](https://github.com/eliottcassidy2000/math/blob/d1e75c53f91a1755fb723a2befc8b0856f6b33c6/research/fermat-collatz-six-raw-parity-reads-and-petersen-third-endpoint.md) and lowers the aperture of [Neményi's 30-template class votes](https://github.com/eliottcassidy2000/math/blob/e8ce32ff30a98503b8f7f4126fc4b664813eef6d/research/collatz-petersen-raw-parity-three-five-square-locators.md). Neither the hidden order nor its rival flag is known. Three square cells decide the class with one wrong cell, five with two. All products are below 6M, where M is the minimum order. The five cells can be chosen on infinitely many common root orders of either rail. This is a class-only result, not a bank of fifteen exact edge oracles or a claim about unrestricted Collatz trajectories.

## Open rational interval instead of strip intersections

Use order ratios and offsets m_i=(a_i M+d_i)/b_i, with
```
a = [1,14,16,32,224,16,32,56,8,32]
b = [1,9,1,7,99,11,17,51,3,27]
d_plus  = [0,51,153,255,1275,51,153,51,51,51]
d_minus = [0,9,27,45,225,9,27,9,9,9]
```
The Petersen classes are the complementary pentagons on {0,1,3,6,7} and {2,4,5,8,9} in the standard rooted branch labeling of [Euler's replay](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md). Their cycles are (0,1,7,6,3) and (2,5,4,9,8). For every theta in the open interval (64/11,160/27) the quotient-floor vector at the ten limiting ratios is
```
floor(theta*b_i/a_i) = [5,3,0,1,2,4,3,5,2,4].
```
This is checked by the ten pairs of inequalities q_i a_i/b_i≤64/11 and 160/27≤(q_i+1)a_i/b_i. Its odd indices are exactly the first pentagon. Hence for products P/M tending to any fixed interior point, finite offsets and the possible +12 change to each candidate order do not affect the floors for sufficiently large M. Since every order is odd, raw table residue parity XOR product parity equals quotient parity. This votes directly for the class, irrespective of which of the 20 orders is hidden.

Take theta=587/100 and x=floor(sqrt(theta M)). The five products (x+j)^2, j=0,...,4, tend to that normalized slope, are distinct and come from actual diagonal cells in the shared square. Each rail has a valid starting M below; advancing by 1536*lcm(b)=1536*35343 preserves the common congruences, so the proof applies to all sufficiently late members of each progression. Three or five repetitions are sharp in the fault model: along any at-most-2e-query strategy, an adversary can answer identically in an opposite-class pair of worlds by alternating who is charged a lie whenever their true answers differ.

## Exact replay
```python
from math import isqrt
a = [1,14,16,32,224,16,32,56,8,32]
b = [1,9,1,7,99,11,17,51,3,27]
q = [5,3,0,1,2,4,3,5,2,4]
assert all(11*z*u <= 64*v and 160*v <= 27*(z+1)*u for u,v,z in zip(a,b,q))
for r,M,d in [
    (297, 184575273, [0,51,153,255,1275,51,153,51,51,51]),
    (1227, 195432651, [0,9,27,45,225,9,27,9,9,9]),
]:
    nm = [u*M+w for u,w in zip(a,d)]
    assert all(n%(1536*v)==r*v for n,v in zip(nm,b))
    m = [n//v for n,v in zip(nm,b)]
    assert min(m)==M
    x = isqrt(587*M//100)
    assert x+4 < M
    for t in range(x,x+5):
        P = t*t
        assert P < 6*M
        for h in (0,12):
            assert [P//(u+h) for u in m]==q
            assert sum((((P%(u+h))^P)&1)<<i for i,u in enumerate(m))==203
```

The smaller aperture is possible because all five selected rows have **zero merger-flip support**. Throwing away the raw bit and keeping only the support would return the constant zero on all twenty boards. The certificate gives a strict interval and explicit examples, not a general lower bound on the required wrap cap when the order ratios may be redesigned.