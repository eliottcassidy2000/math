# The relative null map is not the third matching: a cyclic bordered control

The [degree calculation](https://github.com/eliottcassidy2000/math/blob/cacbcd8fa3273e5556c62f05176aa6dca9723a99/research/cauchy-tower-rank-six-seven-probe-null-permutation-degrees.md) studies the two genuine null partners k,l from the parameter leg and the **relative** permutation l∘k⁻¹. It does not identify the latter with the third genuine matching. This distinction is necessary even for a passing bank, and even in a cyclic chart. Here is an exact rank-three control for the rank-six search.

Use binary coordinates encoded as integers 0,…,7. Encode a 3×3 matrix by its three row masks, low row first. Take B(1)=160, B(2)=68, B(4)=15, extend linearly, and let T(v,x,y)=y·B(v)x. The seven nonzero slices all have rank two. The null and border data, including the zero entries, are
```
k = [0,1,2,3,6,5,4,7]
l = [0,1,2,3,4,7,6,5]
r = [0,1,7,6,2,3,5,4]
c = [0,1,3,2,6,7,5,4]
```
Here r and c are linear, with r(v)·k(v)=l(v)·c(v)=1 off zero. These certify both seam states of the bordered corner. Nevertheless T(6,k(7),l(7))=T(6,7,5)=1. Thus the genuine partner of k(7) on the third leg is not l(7).

In fact the same tensor is cyclic in the chart (v,x,y)=(v,Ux',Vy') for the two linear maps below. In these coordinates the forward partner on all three edges is the same permutation f. The relative partner is f⁻², not f. For example f has cycles (1 4 7 3 6 5)(2). Thus an argument comparing its first and second powers cannot relabel the second power as another edge of the triangle. This control makes no rank-six existence claim.

## When can the relative map be substituted?

For any binary bank of dimension n≥2 with all nonzero slices of rank n−1 and bijective k,l, the coefficient of t in det(B(v)+tB(w)) is l(v)·B(w)k(v). Therefore the relative map is genuine exactly when every first derivative of the **formal homogeneous determinant** vanishes at every binary point. This is stronger than the requirement that the determinant itself vanish at all binary points. The latter holds in the example while the derivative at (v,w)=(7,6) is 1. A rank-six salvage of the degree argument needs this extra condition or another proof of the same identification. Without it, the degree-five versus degree-at-most-four test constrains relative paths, not individual legs.

## Replay

```python
from itertools import product
k=[0,1,2,3,6,5,4,7]
l=[0,1,2,3,4,7,6,5]
r=[0,1,7,6,2,3,5,4]
c=[0,1,3,2,6,7,5,4]
U=[0,5,2,7,1,4,3,6]
V=[0,4,2,6,5,1,7,3]
B=[0,160,68,228,15,175,75,235]
def dot(a,b): return (a&b).bit_count()%2
def mv(m,x): return sum(dot((m>>(3*i))&7,x)<<i for i in range(3))
def T(v,x,y): return dot(y,mv(B[v],x))
assert all(q[x^y]==q[x]^q[y] for q in (B,r,c,U,V) for x,y in product(range(8),repeat=2))
assert len(set(U))==len(set(V))==8
for v in range(1,8):
    assert [x for x in range(1,8) if mv(B[v],x)==0]==[k[v]]
    assert [y for y in range(1,8) if not any(T(v,x,y) for x in range(8))]==[l[v]]
    assert dot(r[v],k[v])==dot(l[v],c[v])==1
assert T(6,k[7],l[7])==1
assert all(T(a,U[b],V[c])==T(b,U[c],V[a]) for a,b,c in product(range(8),repeat=3))
assert [U.index(x) for x in k]==[0,4,2,6,7,1,5,3]
```
