# Exactly how many quotient digits a sevenfold circle seam needs

Continue [Hardy's prime/sevenfold modular-table crossing](hardy-chorded-circle-wedge-prime-sevenfold-seam.md). Let p≥53 be prime, M=7p, and R the nearest integer to M/4, so M=4R±1. Work with 0<y<x<R and chord layer S=x+y>R. Read S, the oriented product residue xy mod M, and the quotient floor(xy/M) modulo m. We want to decide membership in the closed circle x²+y²≤R².

**Theorem.** The set of positive quotient gaps among pairs with identical S and product residue but opposite membership is exactly {1,…,T}, where
```
T = floor((R−2−floor(sqrt(2R−1))−p)/7).
```
Thus quotient modulus m works **iff m>T**. The exact number of low binary quotient bits is floor(log₂T)+1. This is a worst-case statement over the page, not a claim that a Collatz orbit visits the ambiguous points.

## Proof

With v=x−y>0, the product is (S²−v²)/4 and circle membership is S²+v²≤2R². Distinct points on the same layer have v of the same parity. Write their v values as w−h,w+h with positive integers w>h. The product difference is wh, so common product residue requires 7p|wh. Since w+h<R<2p, h cannot be divisible by p (it would make w+h>2p). Hence w=p and h=7t. Their quotient gap is exactly t.

Set v=p+7t for the outer point. The largest possible integer layer with the required parity is S_max=2R−2−v, from x≤R−1. For that point to lie outside, even at S_max, the inequality is
```
S_max²+v² = 2(R−1)²+2(R−1−v)² > 2R².
```
All allowable v satisfy v<R−1, so this is equivalent to R−1−v>sqrt(2R−1), or v≤R−2−floor(sqrt(2R−1)). This proves t≤T.

Conversely take any t=1,…,T. Let S be the least integer congruent to v mod 2 strictly greater than sqrt(2R²−v²). Such an S≤S_max exists by the previous strict inequality. Since v<R, it has S>R>v and both coordinates are valid. Subtracting the squared other gap changes v² by 28pt. Rounding S up adds at most 4sqrt(2)R+4 to S² relative to the exact boundary. For p≥53 and R≤(7p+1)/4 this is strictly smaller than 28p. Thus the smaller-gap point is inside and the greater-gap point outside. Because the quotient difference is exactly t, every modulus m≤T misses the pair at t=m, whereas for m>T no opposite-membership quotient difference can vanish modulo m.

At Hardy's 5789 page, p=827 and R=1447 give T=80, so *seven* low bits are necessary and sufficient. The t=64 collision is (990,611) inside and (1438,163) outside, both at layer 1601 and residue 2834, with quotients 104 and 40. The example with gap one and this gap-64 example answer different questions: whether a carry matters, and how much of the carry one needs.

```python
from math import isqrt
for p in [53,59,61,101,127,251,827,1009,3001]:
    M=7*p
    R=(M+2)//4
    T=(R-2-isqrt(2*R-1)-p)//7
    for t in range(1,T+1):
        v=p+7*t
        S=isqrt(2*R*R-v*v)+1
        S+=(S-v)%2
        (a,b),(c,d)=[((S+w)//2,(S-w)//2) for w in [p-7*t,v]]
        assert 0<b<a<R and 0<d<c<R and S>R
        assert a*a+b*b<=R*R<c*c+d*d
        assert a*b-c*d==M*t
    assert (2*R-2-(p+7*(T+1)))**2+(p+7*(T+1))**2<=2*R*R
```

This addresses the required read precision in the Hardy page model, not a Collatz descent bound. Archive motifs: the [carry-absorbing reflection](https://github.com/eliottcassidy2000/abstract-structures/commit/14c4f9eac0d507e93914026d8ea3bcf9390f8338) marks quotient versus residue; [the Mondrian bit-14 witnesses](https://github.com/eliottcassidy2000/math/commit/a0edc3b1396961574d14bcd313baf45853d350b9) mark the first usable digit; [squared Pisano phases](https://github.com/eliottcassidy2000/math/commit/c24e79c13f2c3ab1569ddc34b491e8c531d72725) and [aliquot twenty](https://github.com/eliottcassidy2000/math/commit/ca437c4534f8c8ecb974e0e140a98f924a15b9d4) supply separate examples of a finite modular register that retains only what its modulus permits.
