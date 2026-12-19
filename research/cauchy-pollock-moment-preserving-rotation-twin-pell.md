# Three-axis moves between actual octahedral twin representations

The norm-only examples at [62](https://github.com/eliottcassidy2000/math/blob/37ac00a29e31fb5d7503247c7c120849fe78c8ea/research/erdos-pollock-axial-shell-disconnects-all-denominators.md) and [75's FCC shell](https://github.com/eliottcassidy2000/abstract-structures/blob/30fbea7e19c8a1c881daee076741cf827600013e/concepts/pollock-local-vs-global/root-75-shell-all-planar-moves-frozen.md) motivate retaining the signed cubic moment as well as the Pythagorean norm. This time the endpoints are both representations of the **same** target. The first such twin in the nonzero, symmetric-anchor, joint-moment chart is at m=448; requiring both triples to have even offsets, a deeper sublattice of the common FCC/BCC chart, moves the first to m=1024. Each twin extends to an infinite Pell family.

## Exact invariant and rotation

Set O(n)=(2n³+n)/3. Fix anchors m−s,m,m+s, and take four more indices m+d, where d ranges over x+y+z, x−y−z, −x+y−z, −x−y+z. In these coordinates the common lattice in the doubled-coordinate convention is x,y,z all integral and the extra all-even restriction here means x,y,z themselves even. Set Q=x²+y²+z² and P=xyz. The shift sums for the quartet are 0, 4Q, 24P in orders 1,2,3. The seven octahedra sum to 5m³ if and only if
```
m³ − (12(Q+s²)+7)m − 48P = 0.
```
Retaining Q and P separately is stronger than retaining the sum at one m. If P≠0, any plane turn on the joint level leaves one named nonzero coordinate unchanged; the remaining pair now has fixed sum of squares and fixed product, determining its unordered absolute values. No sequence of such moves changes absolute type. Conversely for distinct equal-norm vectors u,v with v≠−u, the rational proper half-turn R=2wwᵀ/(wᵀw)−I, w=u+v, sends u to v. When the products agree this is a single move between representations; only the endpoints are claimed to stay on the joint level, not the intervening continuous arc.

| m,s | signed triples u / v | Q,P | two packets |
|---|---|---|---|
| 448,9 | (−4,−91,−93) / (−7,−39,−124) | 16946,−33852 | (260,439,448,450,454,457,628) / (278,370,439,448,457,540,604) |
| 1024,3 | (56,148,234) / (74,104,252) | 79796,1939392 | (698,882,1021,1024,1027,1054,1462) / (742,802,1021,1024,1027,1098,1454) |

The first example is in the integer shift chart. At the second, both vectors are all-even, so the comparison works even on the even-offset sublattice common to the rhombic-dodecahedral and truncated-octahedral parity models. The half-turn remains exactly the same matrix throughout each Pell family.

## Infinite continuation

Scale m,u,v by k. The seed equation cancels the homogeneous terms, leaving 12s²−(12s₀²+7)k²=−7. Let D=12(12s₀²+7); start at (12s₀,1) and multiply 12s+k√D by a+b√D repeatedly, with
```
s₀=9: (a,b)=(2049651193943,18910281374)
s₀=3: (a,b)=(6761,182)
```
Here a²−Db²=1 and 12|D, so 12s stays divisible by 12. Both coordinates grow and s/k lies in [s₀,sqrt(s₀²+7/12)), inside [9,10) or [3,4). Neither of these radius intervals contains an absolute flexible offset at its corresponding seed (for s₀=9 none is 9; for s₀=3 all are >3). Positivity and distinctness therefore survive at every step, and scaling preserves evenness in the second family.

## Exact minimum (within the joint-moment chart)

Use sorted positive magnitudes x<y<z; a repeated magnitude would repeat a quartet index. Put the overall sign on all three coordinates to choose the sign of P, modulo the symmetries of the quartet. For the positive sign Q < m²/12. For the negative sign positivity forces x+y+z < m, and (x+y+z)Q≥9xyz by AM–GM, so the displayed equation gives Q < 3m²/20. These two bounds cover the complete finite search. With signed product zero this proof and census do not claim minimality. Here "twin" means equal Q and P with the same anchors, not all ways of obtaining two representations. In particular the known first single common-lattice packet is much earlier.

```python
from math import isqrt
def check(M,step):
    groups={}
    for z in range(3*step,isqrt(3*M*M//20)+1,step):
        for y in range(2*step,z,step):
            for x in range(step,y,step):
                Q=x*x+y*y+z*z
                if 20*Q>3*M*M: break
                groups.setdefault((Q,x*y*z),[]).append((x,y,z))
    out=[]
    for (Q,P),types in groups.items():
        if len(types)<2: continue
        for m in range(1,M+1):
            if 48*P%m: continue
            for sign in (-1,1):
                a=m*m-7-sign*48*P//m-12*Q
                if a<=0 or a%12: continue
                s=isqrt(a//12)
                if 12*s*s!=a: continue
                packets=[]
                for x,y,z in types:
                    ds=(x+y+z,x-y-z,-x+y-z,-x-y+z)
                    I=sorted([m-s,m,m+s]+[m+sign*d for d in ds])
                    if I[0]>0 and len(set(I))==7:
                        assert sum((2*i**3+i)//3 for i in I)==5*m**3
                        packets.append(I)
                if len(packets)>=2: out.append((m,s,sign))
    return sorted(out)
assert check(448,1)==[(448,9,-1)]
assert check(1024,2)==[(1024,3,1)]
```

Archive connections: the [Berggren/Platonic/Petersen Gram chart](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) puts the two-axis turn on a rational circle; the [six-point parity barrier](https://github.com/eliottcassidy2000/math/blob/2ac41f5914c74c3a8af56c9ad792c182bbdddcc9/research/cauchy-pollock-solid-parity-six-point-barrier.md) explains why the tetrahedral sample retains P rather than just Q; and the [older exact moment-nullcone template](../01-canon/theorems/THM-1750-the-moment-nullcone-template.md) motivates keeping the higher moment separately. The [moving symmetric anchor families](https://github.com/eliottcassidy2000/math/blob/265e85458db55e002544b79c007d3bbe855b3c78/research/pollock-octahedral-mobile-symmetric-triple-common-first-128.md) address a different minimum, for one packet.

This supplies infinite paired witnesses and a precise obstruction for norm-preserving axial methods. It does not prove Pollock's conjectures or exclude chains that change Q and compensate by changing P.
