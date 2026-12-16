# The septic's short gap three forces an octic width of at least 2^21

In the [first septic witness](https://github.com/eliottcassidy2000/math/blob/27f0365c40dbfd4ca03dc03eddac4b4c0b0786cc/research/gilbreath-four-missing-blocks-exact-septic-onset-8192.md), the missing blocks have gap parameters (x,z)=(3,16). The [global finite octic filter](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md) leaves open the physical mechanism at greater widths. For **any** minimum-sign row with missing blocks of shape {a,a+3,a+z,a+z+3}, octic cancellation requires
$$
2^{13}\mid z,\qquad P\ge 2^{21}.
$$
The argument holds simultaneously at all translations and dyadic widths P≥128. It does not exclude other short gaps x.

## Retain the first impossible mark

Write P=8b with b=16n, a=2h+e, e∈{0,1}. The previous Taylor ledger forces 4|3z, so 4|z. Let r be the number of reversed full pairs and S,Q,U,V their index sums of degrees 1,2,3,4. These are obtained in order from the first through fifth centered signed moments, and must be integers. An additional necessary condition is V−Q≡0 mod12 (j⁴−j² is divisible by 12 for every integer j).

For z≥8 the four blocked pair slots are distinct, with four lone positives. Say the lone signs alternate if the two plus indices have bit mask 5 or 10 in their increasing order. Write z=2^k(2t+1), 2≤k≤12. For k=2 use 2t+3 instead, to reserve z=4 for its own check. The following table gives an expression that is always an **odd integer**. Any such expression violates integrality of its displayed index sum, or the last congruence:

| Lone pattern and parity | k | Odd integer |
|---|---:|---|
| Alternating, e=0 | every | 2S |
| Remaining patterns, including alternating at e=1 | 2 | 8Q |
| Remaining patterns, including alternating at e=1 | 3 | 4Q |
| Alternating, e=1 | 4 | 128V |
| Nonalternating | 4 | 2Q |
| Alternating, e=1 | 5–12 | 2Q |
| Nonalternating, e=0 | 5 | 2U |
| Nonalternating, e=1 | 5 | 64V |
| Nonalternating | 6–10 | 2^(11−k)V |
| Nonalternating | 11 | V−Q |
| Nonalternating | 12 | (V−Q)/2 |

In the special case z=4, the two middle missing blocks can occupy the same pair slot. Use the actual lone list instead; the alternating even-a patterns give 2S odd, and all others give 8Q odd. Thus every valuation below 13 is excluded. The [known first-moment support inequality](https://github.com/eliottcassidy2000/math/blob/009af09e60d685188226ca40b6fae756ec68b446/research/gilbreath-four-missing-sextic-two-moment-cap-2048.md) gives 8xz≤b+2z, hence b≥22z≥180224. Multiplying by 8 and rounding up to a dyadic width gives the claimed P≥2^21. This is a necessary floor, not a construction there.

## Finite Newton certificate in three variables

Here the key is that the required moment sums are rational polynomials in (h,n,t) of total degree ≤5 at each fixed (e,k,lone pattern). The imposed z is affine in t, the blocked pair indices are affine in h,t, and the baseline uses sums of powers through four. The missing-block sixth moment has degree five rather than six in z because x=3 is fixed and its signed leading terms cancel. The correction terms in the triangular moment equations have degrees at most the corresponding moment degrees plus one. Therefore the expressions in the table are rational polynomials of total degree at most five. A polynomial is identically odd-integer-valued on nonnegative integer triples if its first Newton simplex of degree five consists entirely of odd integers: the constant Newton coefficient is then odd, while every nonconstant coefficient (a finite difference) is even. Testing only that simplex is exact for all translations and digit depths, not a sampled congruence search.

```python
from fractions import Fraction as F
from itertools import combinations

def moments(h,n,e,z,mask):
    a=2*h+e; b=16*n; x=3; q=-2*a-x-z
    Z=[a,a+x,a+z,a+x+z]
    E={i//2 for i in Z}
    L=[i^1 for i in Z if i^1 not in Z]
    c=lambda i:2*i+q
    ell=lambda k:sum((1 if mask>>j&1 else -1)*c(i)**k
                     for j,i in enumerate(L))
    A=lambda k:sum(s*c(i)**k for s,i in zip((1,-1,-1,1),Z))
    n0=b-len(E)
    s=b*(b-1)//2-sum(E)
    w=b*(b-1)*(2*b-1)//6-sum(i*i for i in E)
    u=(b*(b-1)//2)**2-sum(i**3 for i in E)
    v=(b-1)*b*(2*b-1)*(3*b*b-3*b-1)//30-sum(i**4 for i in E)
    d2=4*q+4; d3=6*q*q+12*q+8
    d4=8*q**3+24*q*q+32*q+16; e4=96*q*q+192*q+128
    g0=10*q**4+40*q**3+80*q*q+80*q+32
    g1=160*q**3+480*q*q+640*q+320
    g2=960*q*q+1920*q+1280; g3=2560*(q+1)
    r=F(2*n0+ell(1)-16*x*z,4)
    S=(16*s+d2*n0+ell(2)-2*d2*r)/32
    Q=(96*w+48*(q+1)*s+d3*n0+ell(3)-A(4)-2*x*z
       -2*d3*r-96*(q+1)*S)/192
    U=(512*u+384*(q+1)*w+e4*s+d4*n0+ell(4)
       -768*(q+1)*Q-2*e4*S-2*d4*r)/1024
    V=(2560*v+g3*u+g2*w+g1*s+g0*n0+ell(5)
       -F(8*A(6)+5*A(4)-2*x*z,12)-2*(g3*U+g2*Q+g1*S+g0*r))/5120
    return S,Q,U,V

def odd(y):
    y=F(y)
    assert y.denominator==1 and y.numerator%2==1

masks=(3,5,6,9,10,12)
for k in range(2,13):
    for e in (0,1):
        for m in masks:
            alt=m in (5,10)
            for h in range(6):
                for n in range(6-h):
                    for t in range(6-h-n):
                        z=2**k*(2*t+(3 if k==2 else 1))
                        S,Q,U,V=moments(h,n,e,z,m)
                        if alt and e==0: y=2*S
                        elif k==2: y=8*Q
                        elif k==3: y=4*Q
                        elif k==4: y=128*V if alt else 2*Q
                        elif alt: y=2*Q
                        elif k==5: y=64*V if e else 2*U
                        elif k<=10: y=2**(11-k)*V
                        else: y=(V-Q)/2**(k-11)
                        odd(y)
for e in (0,1):
    for m in (masks if e==0 else (1,2)):
        for h in range(6):
            for n in range(6-h):
                S,Q,U,V=moments(h,n,e,4,m)
                odd(2*S if e==0 and m in (5,10) else 8*Q)
```

Polynomial evaluations at n=0 are formal values only, as in Euler's degree-four certificate. At each physical width the missing blocks and their partners must be within the actual board. This is an all-width restriction for a marked short-gap shape of frozen probes, not for arbitrary prime gaps.

**Archive transfers.** The [tournament coefficient hierarchy](https://github.com/eliottcassidy2000/math/commit/ab7e67a885bc5f3d401aac3452418c2935a16511) uses Newton identities to distinguish which moments can change a new coefficient; here the triangular ledger singles out the first index sum that fails integrality. The [Pollock affine decoder](https://github.com/eliottcassidy2000/math/commit/77765dbeff3fb3fdcb01c1ea318f46572011315b) finds exact period multipliers only after retaining a marked hidden sign, just as the lone-sign mask matters at low valuation here. The [42-cut integer-coordinate audit](https://github.com/eliottcassidy2000/math/commit/4b68a50214ee6b4d0f3d66e246b86db860ae0e59) keeps parity after rational coordinate changes; here every lost power of two is exposed by testing the rational moment numerator before allowing a putative integer lift.
