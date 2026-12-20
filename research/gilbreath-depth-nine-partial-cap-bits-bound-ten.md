# Depth-nine balanced endpoint bound 10 from partially known cap bits

[Euler's five-row rebate](https://github.com/eliottcassidy2000/math/blob/09d8af0a1f580547ddca687581c8780f6b624aa3/research/euler-gilbreath-depth-nine-five-row-cap-rebate.md) reduces the depth-nine balanced endpoint factor to 16. It is not necessary to round a whole row at once. Tracking only the cap bits that are forced by a named child and the position-specific stability constants gives the stronger real-cone bound
```
min(dist(x_0,{0,M}), dist(x_9,{0,M})) ≤ 10 (M−apex).
```
The factor 10 is exact for the partially marked upper ledger, not asserted sharp for real cones.

## One-sided bit transport

Write δ=M−apex and q(x)=dist(x,{0,M}). Round to bit 1 exactly when x>M/2. If δ≥M/12, the displayed bound is immediate (each deviation is at most M/2≤6δ). Assume δ<M/12. On any reverse row of size j+1, the [site-specific theorem](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) gives q_i≤K(j,i)δ where K(j,i) is the central coefficient on max(i,j−i)−1 labels; set K(0,0)=1.

For an outward reconstruction, let z be the old child, y its inward parent, and x the outward parent, so z=|x−y|. The new mark and sibling always have known bits 1 and 0. At an exterior update:
- If the old child's bit is 1, its parents must have opposite bits: same-half numbers cannot differ by more than M/2. Thus q_x=q_z−q_y. If y is marked, subtract its exact telescoping deficit. Otherwise drop the nonnegative q_y and keep the upper bound q_z. If the bit of y is known, the bit of x is its opposite.
- If the old child's bit is 0 and the three constants for the involved sites have sum at most 12, opposite parent bits would force q_x+q_y+q_z=M, contradicting δ<M/12. Hence x has the same bit as y if the latter is known.
- In all other cases keep the ordinary additive upper bound q_x≤q_y+q_z and leave x's bit unknown unless the preceding rules determine it.

The second rule is deliberately local: the longer exterior path can retain some oriented updates after other sites in the same row have lost their bits. The first rule does not require a smallness threshold at all. For a fixed word, the selected rules depend only on directions, site positions and certified bits, not on the measured losses. Therefore upper bounds at the two endpoints remain linear in the loss vector, even though intermediate coefficients need not all be nonnegative. Their within-path hull can be evaluated exactly as in the [one-path bound](https://github.com/eliottcassidy2000/math/blob/23823ecb602905e9f97f686bbd23c799624c92a2/research/gilbreath-depth-nine-balanced-endpoint-path-and-cap-rebate.md).

## Integer replay

```python
from itertools import product
from fractions import Fraction as F
from math import comb
def K(n,i):
    if n==0: return 1
    N=max(i,n-i)-1
    return comb(N,N//2)
def coeff(w,r):
    a=[0]; bits=[1]; p=0
    for k,step in enumerate(w):
        m=p+step; sibling=2*p+1-m
        b=[0]*(k+2); bt=[-1]*(k+2)
        b[m]=int(r>k); b[sibling]=int(r==k)
        bt[m]=1; bt[sibling]=0
        sides=([(i,i+1,i) for i in range(p-1,-1,-1)] +
               [(i,i-1,i-1) for i in range(p+2,k+2)])
        for i,j,h in sides:
            b[i]=a[h]+b[j]
            if bits[h]==1:
                b[i]=a[h]-(b[m] if j==m else 0)
                if bt[j]>=0: bt[i]=1-bt[j]
            elif bits[h]==0 and bt[j]>=0 and (
                    K(k+1,i)+K(k+1,j)+K(k,h)<=12):
                bt[i]=bt[j]
        a,bits,p=b,bt,m
    return a[0],a[-1]
def read(w):
    P=[coeff(w,r) for r in range(10)]
    ans=max(F(min(x,y)) for x,y in P)
    for x,y in P:
        for z,v in P:
            if (x-y)*(z-v)<0:
                ans=max(ans,F(x*(v-z)+z*(x-y),x-y-z+v))
    return ans
out={(0,)+w:read((0,)+w) for w in product((0,1),repeat=8)}
assert max(out.values())==10
assert {''.join(map(str,w)) for w,v in out.items() if v==10} == {
    '000111100','000111101','000111110','000111111'}
```

Archive transfers: the [named-site sharp bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) supplies unequal rounding thresholds; the [measured-loss ledger](https://github.com/eliottcassidy2000/math/blob/47e46a9837ed52d6d01879ce0db9bd03b39a9097/research/gilbreath-real-cap-weighted-online-site-test.md) preserves the exact marked subtraction; the [atlas's across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes exact oriented information from a row-wide summary. Synthetic real cones only, not a prime-wall result.
