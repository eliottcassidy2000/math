# The six-plus-one field probe family stops at rank four

The non-field rank-four witness in [the uniform probe budget](erdos-automorphism-tower-uniform-displacement-probe-budget.md) and [Littlewood's structured witness](./littlewood-tower-seven-uniform-probes-bank-rank-four.md) both attain seven probes. The latter cannot be extended to any five-dimensional bank by changing the bank subspace, the trace-one coefficient, or the rank-one seam. This is an exact census of that family, not an unrestricted lower bound.

Let K=F_64, and let d have absolute trace 1. For nonzero v consider the invertible map on K⊕F₂
```
M_d(v)(a,b) = (va+v^32 b, Tr(d v^32 a)).
```
For a nonzero seam output w=(u,e) the inverse image is
```
h = u/v
b = e + Tr(d v^32 h)
a = h + v^31 b.
```
The scalar identity used here is Tr(d v^63)=1. For any nonzero binary row functional ell the rank-one seam is w ell. Adding it keeps M_d(v) invertible iff ell(a,b)=0: a nonzero kernel vector can only be M_d(v)^(-1)w, so testing just that vector suffices. Thus a five-dimensional bank works iff some hyperplane of the six-bit register avoids the bad addresses for some (d,w,ell).

Encode K in binary coefficients modulo t^6+t+1. The exhaustive result is **zero** viable hyperplanes across all 32 trace-one d, all 127 nonzero w and all 127 nonzero ell. This represents 32,516,064 exact hyperplane-and-seam tests. Rank six is excluded by restriction. The rank-four example is a positive control for the same inverse test. The general rank-five and rank-six budgets remain seven or eight; a successful seven-probe design must go outside both this trace border and the square F_128 multiplication bank.

## Replay

```python
def mul(a,b):
    out=0
    while b:
        if b&1: out^=a
        b>>=1
        a<<=1
        if a&64: a^=67
    return out
M=[[mul(a,b) for b in range(64)] for a in range(64)]
inv=[0]+[M[a].index(1) for a in range(1,64)]
def power32(a):
    for _ in range(5): a=M[a][a]
    return a
def trace(a):
    t=a
    for _ in range(5):
        a=M[a][a]
        t^=a
    return t
F=list(map(power32,range(64)))
T=list(map(trace,range(64)))
H=[sum(1<<v for v in range(1,64) if not ((p&v).bit_count()&1))
   for p in range(1,64)]
def inverse_output(d,w,v):
    h=M[w&63][inv[v]]
    b=(w>>6)^T[M[M[d][F[v]]][h]]
    return (h^M[F[v]][inv[v]] if b else h) | (b<<6)

# Published rank-four control: V=span(1,2,4,24), w=2, ell=17.
for v in set(i^j for i in range(8) for j in (0,24))-{0}:
    assert (17 & inverse_output(32,2,v)).bit_count()%2==0

checks=0
for d in range(64):
    if T[d]!=1: continue
    for w in range(1,128):
        vals=[inverse_output(d,w,v) for v in range(1,64)]
        for ell in range(1,128):
            bad=sum(1<<v for v,y in enumerate(vals,1)
                    if (ell&y).bit_count()&1)
            assert all(bad&h for h in H)
            checks+=len(H)
assert checks==32*127*127*63
```
