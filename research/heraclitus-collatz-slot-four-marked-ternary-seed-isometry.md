# In the slot-four Pell bank, the marked normalized seed still has a free ternary register

There is a direct counterpart to the [landing-13 double-square isometry](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md) for the marked carrier of the [length-82 slot-four scan](https://github.com/eliottcassidy2000/math/blob/b87b6d3064b51c6da32fc72f9993c0b5709adc6e/research/heraclitus_collatz_third_square_join_exclusion_82_whole_initial_ascent.md). It applies **before** imposing the later prime vetoes for a particular proposed third join. It does not produce that join.

Use `X_e+Y_e√6=(1+√6)(5+2√6)^e`, and `B_e=(8·3^20 Y_e²+92064214136)/14755320499`. The [linked verifier](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) pins e to one of four classes modulo P−1 with P=14755320499, and one of four classes modulo 2^17, with shared parity. Each resulting marked exponent progression e=e₀+Lj has v₃(L)=1: P−1=2·3·1523·1614721, so L=lcm(P−1,2^17)=967004684156928. Each eligible e₀ is 1 or 4 mod 6. On every such progression, Y_e²≡4 mod 9 and both X_e and Y_e are units modulo 3.

For the normalized square and seed,
`Z_j=(Y_(e₀+Lj)²−4)/9`,
`B_j=B_(e₀+Lj)`,
the exact laws are

    v₃(Z_j−Z_i) = v₃(j−i),
    v₃(B_j−B_i) = 22+v₃(j−i)       (i≠j).

In particular Z occupies each residue mod 3^b exactly once in any 3^b consecutive marked indices. The actual seed B−5 has the same difference valuation as B. Its first 22 ternary digits are pinned, and every further ternary seed digit is free until other linked conditions are applied. The same holds after additionally fixing e mod 7, or any compatible extra exponent congruence whose combined stride has 3-adic valuation one. In contrast, multiplying the marked stride by 3 freezes the next digit.

## Proof

Write U=5+2√6. Direct expansion gives U^6=470449+192060√6, whose √6 coefficient has valuation 2. In any power (a+b√6)^m of a norm-one element with a≡1 mod 3 and 3|b, a positive exponent prime to 3 leaves v₃(b) unchanged by binomial expansion. Cubing gives the coefficient 3b(a²+2b²), exactly one extra factor of 3. Consequently for U^(6m) the √6 coefficient has valuation 2+v₃(m). Also a²−6b²=1 and a+1 is a unit, giving v₃(a−1)=1+2v₃(b).

Apply this to the positive difference in indices L(j−i), interchanging i,j if needed. The difference in Y is b X_(e₀+Li)+(a−1) Y_(e₀+Li). Its first summand has exact valuation 2+v₃(j−i), and its second has strictly higher valuation. The two Y coordinates have the same nonzero reduction mod 3, so squaring leaves the difference valuation unchanged. Divide by 9 for Z, or multiply by 8·3^20/P for B. Equalities of valuations give distinct reductions for any complete block of 3^b consecutive j; counting proves surjectivity without a limiting argument.

For a streaming intersection, keep the ternary seed address together with the exponent-track owner and its 3-adic stride valuation. A single marked track can realize each deeper address in this situation; a downstream filter whose period contributes another factor of 3 can remove this freedom. The isometry cannot be multiplied independently into the linked phase veto.

## Direct replay of the first four normalized digits

```python
from math import lcm
P=14755320499
L=lcm(P-1,2**17)
E=[4920977179,13043710528,5666050279,12298637428]
Q=[23573,64920,89109,130456]
assert L==967004684156928 and L%3==0 and L%9!=0
def mul(a,b,m):
    x,y=a;u,v=b
    return ((x*u+6*y*v)%m,(x*v+y*u)%m)
def power(a,k,m):
    z=(1,0)
    while k:
        if k&1:z=mul(z,a,m)
        a=mul(a,a,m); k//=2
    return z
assert power((5,2),6,10**9)==(470449,192060)
M=3**6
S=power((5,2),L,M)
for e in E:
    assert e%6 in (1,4)
    for q in Q:
        if (e-q)%2:continue
        h=(q-e)//2*pow((P-1)//2,-1,2**16)%2**16
        e0=e+(P-1)*h
        z=mul((1,1),power((5,2),e0,M),M)
        N=set()
        for j in range(81):
            y2=z[1]**2%M
            assert z[0]%3 and z[1]%3 and (y2-4)%9==0
            N.add((y2-4)//9)
            z=mul(z,S,M)
        assert N==set(range(81))
```
