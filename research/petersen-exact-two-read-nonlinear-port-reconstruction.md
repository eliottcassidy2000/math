# Exactly two physical reads recover the Petersen port

This closes the nonlinear gap in [the preceding read-budget note](./petersen-marked-port-coordinate-read-lower-bound.md). For integer or rational circulations avoiding the marked star, after the six matching energies, the two individual edge-square reports x1² and x2² recover the full marked circulation up to global sign. In particular they recover the K3,3 exit energy. One read is impossible even adaptively. Of the 66 pairs of nonzero coordinate forms, precisely 48 suffice; the other 18 fail already on four unit six-cycles.

## The reduction argument

With flow parameter z=(a,b,c,t), encode the quadratic data as linear measurements of zz^T. The difference of two candidates is rational symmetric of rank at most two. If it is nonzero, scale it to an integral primitive symmetric matrix. It is still in the kernel and retains rank at most two, so its reduction mod 3 is a nonzero kernel element of rank at most two. Thus a single finite-field projective rank test certifies an injective read bank up to sign over Q. It is important to primitive-normalize the matrix, not the two candidate flows separately.

For the named x1,x2 bank, in packed upper-triangle order 00,01,02,03,11,12,13,22,23,33, a kernel basis mod 3 is
`(0,2,0,1,0,2,2,1,0,0)`, `(0,0,2,1,0,0,1,0,1,0)`.
The four lines (u,u+v,u+2v,v) have ranks (3,4,3,4). The same test certifies 48 banks; for the remaining banks, the four explicit flows in the preceding note give genuine collisions with different port energy.

## Exact replay (Sage)

```python
from itertools import combinations
ms = [[1,3,6,7,10],[2,4,7,8,11],[0,3,8,9,12],
      [1,4,5,9,13],[0,2,5,6,14],[10,11,12,13,14]]
def forms(z):
    a,b,c,t=z
    x=[0,a,b,c,0]
    s=[x[(i-1)%5]-x[i] for i in range(5)]
    y=[t,0,0,0,0]
    for i in [2,4,1,3]:
        y[i]=y[(i-2)%5]+s[i]
    return x+y+s
coords=[(i,j) for i in range(4) for j in range(i,4)]
v=list(map(forms,identity_matrix(ZZ,4).rows()))
W=[vector(GF(3),[(1 if i==j else 2)*v[i][e]*v[j][e]
                 for i,j in coords]) for e in range(15)]
M=[sum(W[e] for e in m) for m in ms]
def mat(z):
    A=matrix(GF(3),4,4)
    for (i,j),x in zip(coords,z):
        A[i,j]=A[j,i]=x
    return A
f=[forms(z) for z in [(-1,-1,-1,0),(0,-1,0,0),(-1,0,0,1),(0,0,-1,1)]]
w=[[s*s for s in a] for a in f]
assert all(tuple(sum(a[e] for e in m) for m in ms)==(2,)*6 for a in w)
P=[a[5]+a[11]+a[14] for a in w]
good=bad=0
for i,j in combinations([i for i,row in enumerate(W) if row],2):
    K=matrix(GF(3),M+[W[i],W[j]]).right_kernel()
    if all(mat(z).rank()>=3 for z in K if z):
        assert K.dimension()==2
        good+=1
    else:
        assert K.dimension()==3
        assert any((a[i],a[j])==(b[i],b[j]) and P[k]!=P[l]
                   for (k,a),(l,b) in combinations(enumerate(w),2))
        bad+=1
assert (good,bad)==(48,18)
```

## What transfers

The pair of physical reports cannot recover port energy *linearly*, as the preceding note proves. It works because the full data live on the quadratic rank-one locus, not on the vector space of all squared-edge registers. The one-prime certificate tests the rank-two difference variety. This is a concrete use of the old marked-port geometry, the Gram-matrix readout, and the distinction between a folded report and a physical read. It does not concern real/arbitrary extensions, where reduction of a primitive rational contrast is unavailable, or claims of the integral-drawing preprint.
