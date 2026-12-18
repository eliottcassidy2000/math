# An exact global maximum for the six-mark split-Witt forest surrogate

For six distinct ordered rational marks on P¹, let a_p be the total reduced-tree depth of 2|4 edges and b_p the total depth of 3|3 edges. In the [normalized split-Witt comparison](https://github.com/eliottcassidy2000/math/blob/83e8d0d23d3a3e9aeafce7fd9994f8dafe110a14/research/frobenius-witt-graphic-forest-factor-uniform-euler-upper.md), the forest–exponential **surrogate**, without the comparison constants for the actual Haar integral, is

    W = ∏_p (1+b_p) p^(−(a_p+3b_p)/5).

Indeed two different 3|3 splits of six names cannot occur in one tree, and any complementary descriptions of its single edge contribute parallel segments in the projected lattice. Its factor is exactly 1+b_p. This finite calculation proves that the global rational maximum of W is

$$
(32/135)^{1/5}=0.749830742\ldots .
$$

One attaining configuration is (∞,0,1,1/2,2,4/5). Its depth pairs (a_p,b_p) are (2,1) at 2, (0,1) at 3, (1,0) at 5, and (0,0) elsewhere. The local unrestricted maxima cannot all be attained by one rational configuration.

## Local cuts imply a finite exact search

We may restrict to configurations at least as good as (∞,0,1,1/2,2,−1), whose exact fifth power is 4/27.

* At 2 every reduced internal vertex has degree at most three, by the residue projective line; with six leaves there are exactly three internal edges after suppression. Without a triple split, a_2≥3. With one, a_2≥2 and b_2≥1. The local factor is at most 1, because (b+1)2^(-3b/5) decreases for integer b≥1, and b=1,a=2 gives 1.
* At 3 the local factor is at most 2·3^(-3/5), using the same ratio test. At p≥5 all factors are at most 1. If any such p is charged, the maximum possible fifth power is max(1/p,32/p³), by testing a single pair or one triple of depth one and using monotonicity thereafter.
* The product of fifth powers at p≥5 must therefore be at least 1/8. A prime p≥11 cannot be charged. Both 5 and 7 cannot be charged together, since (32/125)(1/7)<1/8. At 5 or 7 the inequality directly leaves one pair of depth one, or at 5 only one triple of depth one: b≥2 is already too costly, as are two pair-depth units or a pair added to a triple.
* At 2 the local fifth power must be ≥1/8, forcing b_2≤4: starting at five even the bound with a=2 is too small and decreases thereafter. It follows that 2^(a_2+3b_2)≤8(1+b_2)^5≤25000, so a_2+b_2≤14. At 3 the local fifth power must be ≥4/27, forcing b_3≤2, and 3^(a_3+3b_3)≤(27/4)·3^5, so a_3+b_3≤6.

Normalize three of the named marks to ∞,0,1. Every other normalized rational coordinate has primitive three legs; each prime valuation among those legs is at most a_p+b_p, because it reads the internal quartet path cut two against two. Thus its legs lie in the finite set 2^i 3^j q^k with i≤14,j≤6,k≤1 and q=5 or 7. Every positive ordered triangle of those legs is a coprime sum a+b=c, and its six anharmonic ratios exhaust the possible coordinates. Check the pair determinants between the remaining three coordinates, then recover exact projective congruence clades and compare fifth powers as rational numbers.

## Integer replay

The following search verified 2,470 pair-compatible triples for q=5 and 564 for q=7. Among these 70 and 10 respectively meet the baseline. There are 60 unordered triples of normalized nonanchors attaining the maximum, counted with the three anchor names fixed and before quotienting by changes of anchors.

~~~python
from itertools import combinations
from fractions import Fraction
from math import gcd

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]

def depths(V,p):
    groups=[V]
    a=b=0
    q=p
    while groups:
        nxt=[]
        for G in groups:
            pieces=[]
            for v in G:
                T=next((T for T in pieces if det(v,T[0])%q==0),None)
                if T is None:
                    pieces.append([v])
                else:
                    T.append(v)
            for T in pieces:
                if len(T)>1: nxt.append(T)
                a += len(T) in (2,4)
                b += len(T)==3
        groups=nxt
        q*=p
    return a,b

best=Fraction(4,27)
winners=0
for q,expected in [(5,(75,2470,70)),(7,(63,564,10))]:
    P=(2,3,q)
    A={2**i*3**j*q**k for i in range(15) for j in range(7) for k in range(2)}
    V=set()
    for a in A:
        for b in A:
            c=a+b
            if a<=b and c in A and gcd(a,b)==1:
                V.update([(a,c),(b,c),(c,a),(c,b),(-a,b),(-b,a)])
    def allowed(n):
        n=abs(n)
        if n==0: return False
        for p in P:
            while n%p==0: n//=p
        return n==1
    compatible=qualifying=0
    for T in combinations(sorted(V),3):
        if not all(allowed(det(v,w)) for v,w in combinations(T,2)): continue
        compatible+=1
        bank=[(1,0),(0,1),(1,1),*T]
        F=Fraction(1)
        for p in P:
            a,b=depths(bank,p)
            F *= Fraction((1+b)**5,p**(a+3*b))
        qualifying += F>=Fraction(4,27)
        if F>best: best,winners=F,0
        if F==best: winners+=1
    assert (len(V),compatible,qualifying)==expected
assert (best,winners)==(Fraction(32,135),60)
~~~

This applies the [local marginal depth tariff](https://github.com/eliottcassidy2000/math/blob/57edffbb76d95c733f0d20f3d87abca7ef32053e/research/heraclitus-witt-boundary-forest-marginal-depth-tariff.md) with simultaneous residue-branching and rational-prime compatibility. It optimizes the globally realizable **forest proxy only**. The exact split-Witt residual product, and a fortiori cross-prime gluing, are not optimized here.


## Equality orbit and the six-name hexagon

All 60 normalized maximizers come from **one** unlabeled rational projective configuration. Independently of the [normalization check](https://github.com/eliottcassidy2000/abstract-structures/blob/07e044c05ccf8036e2aea48a8bb911a4b48d03a9/abstract-concepts/witt-six-mark-maximizers-single-projective-orbit.md), take the representative X=(∞,0,1/2,4/5,1,2) in its real cyclic order. Every real projectivity preserves or reverses that order. The cross-ratios on consecutive four-point blocks, using [a,c][b,d]/([a,d][b,c]), are (8/5,4/3,2,6/5,2,4/3). No nonidentity rotation preserves this sequence, since 8/5 occurs once. Therefore there is at most one reflection; it is realized by x↦(4x−2)/(5x−4), which swaps (∞,4/5), (0,1/2), and (1,2). Normalizing an ordered choice of three points to ∞,0,1 produces 6·5·4/2=60 distinct normalized six-point sets. All are maximizers, so the exact search's count exhausts equality.

For fully named banks this is the orbit S₆/C₂, of size 360. Forgetting all but the unoriented real cyclic order gives the quotient S₆/C₂→S₆/D₆, where D₆ has order 12. Each of the 60 labeled hexagons occurs with exactly six maximizing named configurations above it. This supplies a literal map to the [optimal fixed one-erasure quartet banks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7746bc7426f919c47a013fda1ecc3fa6827f7d72/research/split-witt-six-mark-clean-erasure-optimal-bank-orbits.md): keep the six quartets complementary to the cycle edges. Alternatively those same edges may be omitted to give the hexagon type of [nine-report one-error bank](https://github.com/eliottcassidy2000/math/blob/f14f525ba9e549e282ebfd7e2a24ce20d2651173/research/heraclitus-signed-quartet-code-second-distance.md#without-enumeration-why-there-are-exactly-430-optimal-nine-quartet-banks). The normalized 60 charts and the 60 labeled hexagons are different quotients: the map here is from the 360 fully labeled maximizing banks, and does not identify the two optimization problems.
