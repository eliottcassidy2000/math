# F6 antiperiodic cube: first phase degree and first joint CRT support
2026-12-22. Extends Shannon's F5 base-four escape (degree 640, no joint primary support) and the eight-coordinate unit-norm criterion to the next composite Fermat rung F6. Factorization verified by multiplication and trial division of both factors:
```
F6=2^64+1=P*Q, P=274177, Q=67280421310721.
```
For base B, Q_total=B^n+1, a compatible phase set is a translate of an n-bit cube. As in Shannon's support-packing theorem, independent primary images form a product by CRT; two varying primary images must use disjoint digit supports. Proof: the signed digits of a difference are unique modulo Q_total by the antipodal block and base B>=4. Thus the signed difference along one CRT coordinate is unchanged when varying the other; any digit on which both independent coordinates vary would produce three bit values. Conversely disjoint supports yield the full simultaneous lift.

## Base 16: one primary only
Here n=16. Direct enumeration of all 65,536 binary words gives the residue fiber histograms:
- mod P: size : number = 1:42816, 2:8448, 3:1728, 4:160.
- mod Q: all 65536 are singletons.

Consequently no nonconstant P-primary phase can exist in this base; Q-primary images have size at most four and such images exist. Every nonconstant polynomial over F_Q with at most four image values has degree >=ceil((Q-1)/3)=22426807103574, by the Vandermonde moment or minimum-value-set bound. The image-four fibers split into only two affine equivalence types, of multiplicities 32 and 128, neither a parallelogram. This is a lower bound only, not the exact first degree.

## Base 4: both primary charts can vary and the first phase degree is exact
Here n=32. A signed P-primary residue has numerator kQ for 1<=k<=91392 on the positive side (the max signed word is (4^32-1)/3). Compute its unique signed base-four representation or reject it via one digit at a time: 0/1 consume that digit, 3 consumes -1 and carries +1, 2 rejects. Include opposite signs.
- Exactly 128 nonzero P-primary differences survive. 64 of support weight 17, 64 of weight 20. Each class is one full signed rotation orbit under multiplication by 4 mod P (order 64), represented by k=67 and k=1089 respectively.
- The Cayley difference graph on these 128 neighbors of zero has no compatible pair among distinct neighbors. The strongest possible P-primary image therefore has just two points. For a nonconstant polynomial with two values over F_P, degree >=P-1; affine normalization to 0/1 and the sum over F_P prove this. All anchored two-value functions occur at d=P-1 by interpolation. The exact number of anchored nonconstant phases at that degree is 128*(2^274176-1).
- All binary words' residues mod P can be counted by a 274177-state subset-sum DP, multiplying by (1+X^(4^i)) in Z[X]/(X^P-1) for i=0..31. Largest fiber size is exactly 17,274, at 64 residues. Thus any nonconstant Q-primary polynomial phase has degree >=ceil((Q-1)/17273)=3,895,120,785, much larger than 274176. In particular the first degree in the full F6 cube is **274176**, with the exact count above.
- Unlike F5, the two prime sectors can actually vary together. Fix P-primary difference k=67 (weight17): its complement has 15 free digits. The maximum binary mod-P fiber on those digits is exactly four, reached at eight residues. For k=1089 (weight20), the complement has 12 free digits and max fiber two, at eight residues. By rotations these are the only cases. Thus a joint image using both primary factors can have exactly 8 points (P image2 times Q image4); no larger joint image is possible. These finite sets become polynomial phases at the appropriate full interpolation degrees. This is a genuine distinction between the fifth and sixth *Fermat-number indices*, not a proof about number of Fermat primes.

## Replay in exact integer arithmetic
```python
from math import comb,isqrt
P,Q=274177,67280421310721
assert P*Q==2**64+1
assert all(n%d for n in (P,Q) for d in range(2,isqrt(n)+1))
def words(B,n):
    W=[0]
    for i in range(n):W += [x+B**i for x in W]
    return W
def histogram(W,p):
    from collections import Counter
    return Counter(Counter(x%p for x in W).values())
assert histogram(words(16,16),P)=={1:42816,2:8448,3:1728,4:160}
assert histogram(words(16,16),Q)=={1:65536}
def signed(x):
    A=[]
    for i in range(32):
        v=x%4
        if v==2:return None
        if v==3:v=-1
        A.append(v)
        x=(x-v)//4
    return A if x==0 else None
S={}
for k in range(1,(2**64//3)//Q+1):
    a=signed(k*Q)
    if a is not None:S[k]=a;S[P-k]=[-x for x in a]
assert len(S)==128
assert all((a-b)%P not in S for a in S for b in S if a!=b)
for k,h,w in [(67,4,17),(1089,2,20)]:
    orbit=set();x=k
    while x not in orbit:orbit.add(x);x=4*x%P
    assert len(orbit)==64
    assert orbit=={k for k,a in S.items() if sum(x!=0 for x in a)==w}
    W=[0]
    for i,v in enumerate(S[k]):
        if v==0:W += [x+4**i for x in W]
    hist=histogram(W,P)
    assert max(hist)==h and hist[h]==8
dp=[0]*P;dp[0]=1
for i in range(32):
    s=pow(4,i,P)
    dp=[a+dp[(j-s)%P] for j,a in enumerate(dp)]
assert max(dp)==17274 and dp.count(17274)==64
```
The exact DP and difference tests were independently executed in JS; all integer counts stay below 2^53. The q-prime modulus is below 2^53, and word coordinates used BigInt. Archive splices: [641 aliquot clock](https://github.com/eliottcassidy2000/math/commit/63142ef74c75260e34b7692abaa0f969096572c2), [negacyclic Gaussian completion ranks](https://github.com/eliottcassidy2000/math/commit/71741fefa6680cd6665e3cbbfadc52237cbbbc34), [F=U+S floor-staircase switches](https://github.com/eliottcassidy2000/math/commit/db2050da6143cc3b73acea3112169e0425a1d015). The support, not arithmetic factorization alone, controls the first CRT mixing. No claim of a global Fermat-prime cutoff or pi-specific approximation.
