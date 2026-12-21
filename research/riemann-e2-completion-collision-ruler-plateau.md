# All collision plateaus of the e=2 stopping-time clock

Fix p≥5 and e=2. For T≥2 let C(T) be the first complete rung. This is the companion to the [split ternary collision law](https://github.com/eliottcassidy2000/math/blob/ba2a2117e3e7505b00b3e81f2c3499a7e1ea83f0/research/euclid-split-ternary-terminal-fingerprint-and-timing-collisions.md); here collision multiplicities are unbounded.

The [exact residue clock](https://github.com/eliottcassidy2000/math/blob/d0c3b0db56c820e3532e690514a79b78ca545915/research/riemann-e2-perfect-rotation-first-complete-rung.md) can be expressed as a running maximum of the shifted ruler sequence:
```
C(T)−3 = max_(1≤m≤T) (m+v₂(m)).
```
Indeed for each j≥0 the latest multiple of 2^j not exceeding T contributes 2^j floor(T/2^j)+j, and maximizing over j is the same as maximizing m+j over j≤v₂(m). Thus a new completed-rung value occurs exactly at a strict record n of n+v₂(n). No odd n>1 is a record, since (n−1)+v₂(n−1)≥n.

For any such record n≥2 put s=v₂(n). The number of seed heights on its plateau is exactly
```
λ(s) = min { i≥1 : i+v₂(i)>s } .
```
This count is independent of the odd part of n. Indeed a new record first appears at n+i once i+v₂(n+i)>s. For 1≤i<2^s, the valuations of n+i and i agree. If s≥2 then λ(s)≤s+1<2^s except the harmless equality case s=2 still has s+1=3<4. For s=1, at i=1 the values tie, and at i=2 the value strictly increases irrespective of the higher valuation; the formula again gives two. This yields, at s=1,…,8, plateau lengths 2,2,4,4,4,6,6,8. A direct test compared the plateau formula against the running maximum for all complete plateaus through 2^16.

In particular every s≥1 actually occurs at the record n=2^s: any earlier m has m≤2^s−1 and valuation <s. Hence the first complete rung 2^s+s+3 is shared by λ(s) consecutive starting heights. The bounds s−floor(log₂(s+1))+1≤λ(s)≤s+1 show unbounded collisions, with multiplicities asymptotic to s, in contrast to the split ternary clock's late multiplicities at most two. Endpoints still distinguish all those heights: the final affine bank acts on exactly T leaf blocks, and its largest normal p-subgroup has rank 2T after removing J.
