# Five early rows lower the depth-nine balanced endpoint bound to 16

For any real depth-nine adjacent absolute-difference cone with base in [0,M], apex X and deficit δ=M−X, the nearer-extreme distances at its two endpoints satisfy
```
min(dL,dR) ≤ 16 δ.
```
This improves the [128/7 bound](https://github.com/eliottcassidy2000/math/blob/23823ecb602905e9f97f686bbd23c799624c92a2/research/gilbreath-depth-nine-balanced-endpoint-path-and-cap-rebate.md). The constant 16 is exact for the five-row rebate ledger below; real-cone sharpness is not asserted.

If δ≥M/24 then each endpoint distance is at most M/2≤12δ, so assume δ<M/24. On each of the first five reverse rows, the [sharp truncated-cone bound](https://github.com/eliottcassidy2000/math/blob/2ea807ad92387b0bc89624bccbc026c3aae1d915/research/gilbreath-real-cap-sharp-sperner-stability.md) places every entry within 6δ of its nearest extreme. Thus all parental pairs have summed deviation <M/2, and rounding these rows to {0,1} commutes exactly with adjacent difference (XOR).

Reverse each row from the larger parent (bit 1) and its sibling (bit 0), recovering the other bits outward by XOR. Keep the ordinary cap-distance ledger, except at the first outward step from the *marked* parent when its old child had bit 1. Then the new outward parent has bit 0, and its true deviation equals the child's deviation **minus** the marked parent's deficit, not plus. The latter deficit is an exact sum of the remaining losses. Propagate the tightened bound by the ordinary outward sums, and repeat on all five early rows, regardless of the turn prefix. There is no subtraction of an upper bound: the marked deficit subtracted is known exactly from the loss vector. Inductively this is a linear majorant on both endpoints for every actual cone.

On each fixed path, the two endpoint bounds, divided by δ>0, lie in the convex hull of the ten corresponding coefficient pairs. The maximum of min(left,right) is attained at a hull vertex or at an edge crossing the diagonal; checking all pair segments is exact for the hull. The exhaustive rational replay follows. The same replay with four rows gives 17; with zero rows it recovers 134/7. The δ=0 case follows from the exact cap rigidity.

```python
from fractions import Fraction as F
from itertools import product
def coeff(w,r,J):
    a=[0]; bits=[1]; p=0
    for k,step in enumerate(w):
        m=p+step; side=2*p+1-m
        b=[0]*(k+2); bt=[0]*(k+2)
        b[m]=int(r>k); b[side]=int(r==k); bt[m]=1
        for i in range(p-1,-1,-1):
            bt[i]=bt[i+1]^bits[i]
            b[i]=b[i+1]+a[i]
            if k<J and i+1==m and bits[i]: b[i]-=2*b[m]
        for i in range(p+2,k+2):
            bt[i]=bt[i-1]^bits[i-1]
            b[i]=b[i-1]+a[i-1]
            if k<J and i-1==m and bits[i-1]: b[i]-=2*b[m]
        a,bits,p=b,bt,m
    return a[0],a[-1]
def bound(J):
    h=F(0)
    for t in product(range(2),repeat=8):
        a=[coeff((0,)+t,r,J) for r in range(10)]
        for x,y in a:
            h=max(h,min(x,y))
            for z,v in a:
                if (x-y)*(z-v)<0:
                    h=max(h,F(x*(v-z)+z*(x-y),x-y-z+v))
    return h
assert [bound(j) for j in (0,4,5)]==[F(134,7),17,16]
```

The transferable step is the [rooted comparison/Rule 90 receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md): one binary bit is useful only because it is still attached to the particular integer or real comparison it orients. Here it converts addition of costs into subtraction at that edge. Synthetic capped cones only; this does not resolve the prime-2 wall.
