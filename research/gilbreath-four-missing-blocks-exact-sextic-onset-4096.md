# Four missing blocks: the exact sextic onset is width 4096

[Euler's two-moment cap](https://github.com/eliottcassidy2000/math/blob/009af09e60d685188226ca40b6fae756ec68b446/research/gilbreath-four-missing-sextic-two-moment-cap-2048.md) rules out width 2048 and all smaller dyadic widths. At width **4096** the two required moments can be attained by one sum-preserving exchange from a maximally concentrated interval of pair indices. Every larger dyadic width inherits the result by neutral full-pair fillers. This determines the exact sextic onset in the four-missing-block minimum-sign frozen probe sector.

## The marked width-4096 row

Index the 1024 four-source blocks by 0,…,1023 and their 512 pairs by j with block positions (2j,2j+1). The four missing-singleton blocks are
$$
Z=\{236,240,244,248\},
$$
with signs +,−,−,+ in increasing order. The four positive lone partners 237,241,245,249 have signs +,+,−,−. All other complete positive pairs start with orientation (−,+), giving contribution +1 to the signed first moment of block indices. Reverse exactly the complete pairs in
$$
T=\bigl([354,472]\cap\mathbb Z\setminus\{354,407,414\}\bigr)\ \cup\ \{284,484\}.
$$
None of these meets the blocked pair indices 118,120,122,124. The signs are exactly eligible under the [minimum-price stencil law](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md). There are 118 reversed pairs and the single-edit rank is 1020.

## Why the two-moment repair works

For this choice of missing and lone signs, the exact sextic equations force the reversed pair indices to have
$$
|T|=118,\qquad \sum_{j\in T}j=48740,\qquad \sum_{j\in T}j^2=20290682.
$$
To verify independently, center at 242. For the missing signs define A'_k=Σ_Z a_i(i−242)^k; for the positive signs define B'_k=Σ_O s_i(i−242)^k. The complete-pair baseline has 508 complete pairs, while the lone signed first moment is −16. Thus reversing 118 pairs gives B_1=508−236−16=256=4A'_2. In a complete pair the centered coordinate c=2j+1/2−242 gives second and third signatures 2c and 3c²+1/4. The exact requirements B'_2=0 and B'_3=2A'_4+B_1/32 reduce, with these signatures, to the stated sums. Alternatively the direct monomial replay below bypasses these reductions.

The nearest concentrated frame is T_0=[354,472] without 407. It has 118 entries, sum 48740, and squared sum 20272482. Its shape comes from the general fixed-sum minimum of the square sum: after sorting r distinct integer indices and subtracting (0,1,…,r−1), the remaining nondecreasing coordinates should differ by at most one. If they differ by at least two, transferring one step from the first of the largest entries to the last of the smallest preserves order and reduces squared sum. Here the resulting single internal omission is 407. The desired square excess is 18200. Move the two named entries 354 and 414 outward by 70 at each end. They become 284 and 484, conserving their sum and increasing squared sum by
$$
2\cdot70(414-354+70)=18200.
$$
All endpoints are legal and distinct. This is one two-coordinate exchange, not a subset search.

## Direct replay and all larger dyadic widths

```python
P=4096
zeros={236:1,240:-1,244:-1,248:1}
lone={237:1,241:1,245:-1,249:-1}
T=(set(range(354,473))-{354,407,414})|{284,484}
assert (len(T),sum(T),sum(j*j for j in T))==(118,48740,20290682)
f=[]
for i in range(P//4):
    if i in zeros:
        f.extend(zeros[i]*t for t in [1,-1,-1,1])
    else:
        s=lone.get(i,(1 if i%2 else -1)*(-1 if i//2 in T else 1))
        f.extend(s*t for t in [1,-3,3,-1])
m=[sum(v*j**k for j,v in enumerate(f)) for k in range(8)]
assert m==[0,0,0,0,0,0,0,678896617512960]
```

The row kills the sextic and does not itself kill the septic. For extension, append full positive pairs in blocks of eight with the Thue–Morse orientation pattern. Their probe polynomial has the fixed zero factor of order four, plus the Prouhet zero of order three from the eight pair signs. Thus they preserve every moment through degree six; every dyadic extension adds a multiple of eight full pairs. Euler's exclusion and the explicit construction leave no gap in the onset.

**Archive draws.** [Parity-layer quadrature](https://github.com/eliottcassidy2000/math/commit/5dc4e18c86620a2f12e448f6cb369eb34dd17d14) keeps the exact discrete support behind moment constraints; here the two moments acquire a literal support via an extremal packed row and a signed exchange. The [quadratic anti-invariant gate](https://github.com/eliottcassidy2000/math/commit/c91aaf7cd5b220d3d013a723de58e28a111d3732) distinguishes the quantities conserved on a sheet switch from those that detect it; our outward exchange conserves the first moment and reads only the quadratic excess. The [Ramanujan-sum flat-extension census](https://github.com/eliottcassidy2000/math/commit/f99e93604aff22a132e9c601e5f45189c1c65eae) separates a low-moment ledger from the actual locations of support; the replay here verifies the locations, not just moment feasibility by an inequality.

This does not settle degree seven or any statement about an actual consecutive-prime apex.


## The next degree: width 4096 cannot kill a septic

A septic additionally requires B'_4=0. Indeed centered A'_5=0 and the Taylor coefficient of degree 5 in tanh(t/2)Σ s_i exp(4(i−μ)t) is a nonzero multiple of B'_4 once B'_2=B_0=0. Use Euler's finite two-moment filter at width 4096, adding the distinct-index bounds r(r−1)/2≤S≤r(2b−r−1)/2. Exactly 1166 candidates survive; all have (x,z)=(4,8). For each candidate put q=−2a−x−z and T_3=Σ_{flipped j} j³. The complete fourth-moment constraint forces
$$
1024T_3 = F_4+L_4-768(q+1)Q
  -2(96q^2+192q+128)S-2(8q^3+24q^2+32q+16)r ,
$$
where F_4 is the full positive baseline in doubled centered coordinates and L_4 the lone contribution. This is the binomial expansion of (4j+q+2)^4−(4j+q)^4. The right side is 256 modulo 1024 in 583 cases and 768 modulo 1024 in the other 583. None can come from an integer T_3. This is an exact finite upper bound and proves that the maximum degree annihilated in this sector at width 4096 is **six**.

```python
from collections import Counter
from itertools import combinations
b=512; residues=Counter()
for x in range(1,12):
    for z in range(x+1,b+1):
        if x*z%4 or 8*x*z>b+2*z: continue
        for a in range(2*b-x-z):
            Z=[a,a+x,a+z,a+x+z]; q=-2*a-x-z
            c=lambda i:2*i+q
            E={i//2 for i in Z}
            lone=[(2*j+1 if 2*j in Z else 2*j) for j in E
                  if (2*j in Z)!=(2*j+1 in Z)]
            n=b-len(E)
            sf=b*(b-1)//2-sum(E)
            qf=b*(b-1)*(2*b-1)//6-sum(j*j for j in E)
            tf=(b*(b-1)//2)**2-sum(j**3 for j in E)
            d2=4*q+4; d3=6*q*q+12*q+8
            F2=16*sf+d2*n
            F3=96*qf+48*(q+1)*sf+d3*n
            d4=8*q**3+24*q*q+32*q+16
            e4=96*q*q+192*q+128
            F4=512*tf+384*(q+1)*qf+e4*sf+d4*n
            goal3=sum(s*c(i)**4 for s,i in zip((1,-1,-1,1),Z))+2*x*z
            for plus in combinations(lone,len(lone)//2):
                L=lambda k:sum((1 if i in plus else -1)*c(i)**k for i in lone)
                r,rem=divmod(2*n+L(1)-16*x*z,4)
                if rem or not 0<=r<=n: continue
                S,rem=divmod(F2+L(2)-2*d2*r,32)
                if rem or not r*(r-1)//2<=S<=r*(2*b-r-1)//2: continue
                Q,rem=divmod(F3+L(3)-goal3-2*d3*r-96*(q+1)*S,192)
                if rem or Q<S or (Q-S)%2 or Q*r<S*S or Q>(b-1)*S: continue
                if r==0 and Q: continue
                assert (x,z)==(4,8)
                residues[(F4+L(4)-768*(q+1)*Q-2*e4*S-2*d4*r)%1024]+=1
assert residues=={256:583,768:583}
```

The x loop is exhaustive: if x≥12 then (8x−2)(x+1) exceeds 512. The z loop is exhaustive since (8x−2)z≤512 and x≥1. All tests are exact integer tests.
