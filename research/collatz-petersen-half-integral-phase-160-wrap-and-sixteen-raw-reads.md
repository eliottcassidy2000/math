# A half-integral phase puts the literal Petersen bank at 160 wraps

On infinitely many banks of actual distance-12 Collatz mergers, **one square with wrap cap 160 on either rail** supplies all 15 pure Petersen edge supports and their 15 paired calibrations. The same square decodes the hidden member of all 20 candidate orders with one wrong raw parity report using **16 cells**: use the 15 uncalibrated support cells and only one calibration. Sixteen is sharp with those 15 cells pinned. No claim is made about the optimal cap, shorter unconstrained banks, or universal Collatz descent.

This continues the [consecutive shifted-coefficient construction](https://github.com/eliottcassidy2000/math/blob/bc7d9954334c481c8c6b32352e86b7bac9bdc353/research/collatz-petersen-three-hundred-wrap-shifted-multiple-bank.md) and the [LCM factorization at 304/305 wraps](https://github.com/eliottcassidy2000/math/blob/a8e4b400c4284cd3a87c3b4e60d12d5e1e195d68/research/collatz-petersen-lcm-balanced-square-304-305.md). The half-integral shared phase gives a different class of coefficient chart; the raw code calculation uses the information that per-edge calibration would discard.

## Pay for a half-phase by a vertex cover

Put N=UV. On the plus rail use N≡1843 (mod 3072), and on the minus rail use N≡1229 (mod 3072). For each coefficient a define d(a) as the least residue of aN−2r (mod 3072), with r=297 or 1227 respectively, and take lower and upper orders (aN−d(a))/2 and (aN−d(a))/2+12. These lower orders are r mod 1536, the established merger progressions. On the specified labels, 0<d<24 on both rails; the two d profiles sum pointwise to 24. Thus aN/2 lies strictly between its two orders for every label. The coefficient chart is

    outer cycle: [12,27,22,92,32]
    inner star: [62,42,52,17,37].

The outer edges are (i,i+1), inner edges (5+i,5+i+2), and spokes (i,5+i) with indices within each pentagon taken modulo 5. The four odd coefficients form an independent set. This is why every edge can pay for the denominator 2: its LCM L is even. Each edge uses P=(L/2)UV. At an endpoint a the quotients of P in its lower and upper orders are eventually L/a and L/a−1, respectively. At all other coefficients a, a does not divide L by the explicit certificate below, so the two quotients are eventually equal to floor(L/a). All order moduli are odd; XOR of product parity and residue parity reads quotient parity exactly.

The cover condition is structural, not particular to these numbers. For an LCM cell with denominator q, for each prime power p^s exactly dividing q where N is prime to p, the vertices divisible by p^s have to cover every queried edge. Conversely the covers suffice for divisibility of the product, though not for strip purity or fitting the crop. A five-cycle needs three marked vertices. The Petersen closure needs six, since its two disjoint pentagons each need three, and our chart meets six exactly. The icosahedral graph needs nine: in an independent set containing a given vertex, one may have its antipode or at most two vertices of the opposite pentagon, which gives independence number three. These are arithmetic cover costs, distinct from the distances 2, 3 and 5 of the corresponding cut codes.

## One square, two observation layers

Write L/2=kl with k≤26 and l≤37 as below. Use
```
U=3072*37*T+j,  V=3072*26*T+1,
j=1843 (plus) or 1229 (minus).
```
The edge cell is (kU,lV). Its calibration is (k(U−1),l(V+1)). The calibrated product moves up by kl(U−V−1), which tends to infinity but is o(N). It exits both endpoint strips to their upper sides, preserving the original smaller-order floor at each endpoint and every floor off the edge. All distinct edges have distinct L, for if two L matched then some third coefficient would divide one of them. Within each edge the calibration product is strictly larger. Hence all 30 query products are distinct for large T.

The full square radius R can be taken as max(26U,37(V+1)); R² divided by the smallest order tends to 2·26·37/12=160⅓, strictly below 161. The cap holds for *every* product in that square, not only the selected cells.

For the 20 candidate orders, form the raw 15-bit words using one edge product per edge. Quotient parity, rather than differential support, includes a baseline which is the same in the two reflected rail charts. The only pair at distance <3 is the lower order at vertex 1 (coefficient 27) versus the upper order at vertex 8 (coefficient 17), and their distance is exactly two. The calibration for the first inner-star edge (5,7) separates them. Appending that cell raises the minimum Hamming distance to three, enough to correct one bad product. The distance-two pair rules out a 15-cell answer with this prefix; the claim is not a lower bound across arbitrary prefixes.

## Exact replay

```python
a = [12,27,22,92,32,62,42,52,17,37]
f = [(18,3),(26,31),(6,31),(11,27),(21,17),(21,9),(23,22),(26,37),
     (26,11),(23,16),(17,31),(23,34),(24,2),(21,37),(16,37)]
E = [edge for i in range(5) for edge in
     [(i,(i+1)%5),(5+i,5+(i+2)%5),(i,i+5)]]
from math import lcm
for (x,y),(k,l) in zip(E,f):
    assert 2*k*l == lcm(a[x],a[y])
    assert all((2*k*l)%b for i,b in enumerate(a) if i not in (x,y))
for r,j in [(297,1843),(1227,1229)]:
    T=1000
    U,V=3072*37*T+j,3072*26*T+1
    d=[(b*j-2*r)%3072 for b in a]
    assert all(0<x<24 for x in d)
    m=[(b*U*V-c)//2 for b,c in zip(a,d)]
    assert all(x%1536==r for x in m)
    cells=[(k*U,l*V) for k,l in f]
    cal=[(k*(U-1),l*(V+1)) for k,l in f]
    R=max(z for xy in cells+cal for z in xy)
    assert R*R < 161*min(m) and R<min(m)
    assert len({x*y for x,y in cells+cal})==30
    for (x,y),(u,v),(s,t) in zip(E,cells,cal):
        for i,b in enumerate(m):
            assert u*v//b == s*t//b == s*t//(b+12)
            assert u*v//b-u*v//(b+12) == int(i in (x,y))
    def word(b,C):
        return sum(((x*y//b)%2)<<i for i,(x,y) in enumerate(C))
    orders=m+[b+12 for b in m]
    w=[word(b,cells) for b in orders]
    bad=[(i,z) for i in range(20) for z in range(i+1,20)
         if (w[i]^w[z]).bit_count()<3]
    assert bad==[(1,18)] and (w[1]^w[18]).bit_count()==2
    w=[word(b,cells+[cal[1]]) for b in orders]
    assert min((w[i]^w[z]).bit_count() for i in range(20)
               for z in range(i+1,20))==3
```

An exact replay at one T accompanies the symbolic large-T argument: the limiting quotients and the one-sided endpoint corrections do not depend on T once it is large. For an incident vertex the raw change is one bit; the proof does not identify the arithmetic chart with a geometrical Platonic embedding.

Archive transfer: [rooted fourth traces](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) distinguish observation geometry from postprocessing; [residue-tree Smith carries](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) prompted tracking the valuation of each named denominator separately; [the two rails at 65](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7) prompted imposing a cover on both pentagons, rather than charging for the matching alone.
