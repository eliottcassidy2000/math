# Exact first odd-moment aliases with three and four colors

December 10, 2026. Extending [the square-root recoloring bound](chan_pak_square_root_color_cycle_ledger_20261210.md) and [Gauss's missing-jet sharpening](https://github.com/eliottcassidy2000/math/commit/461390f023a89a4028d753ef6ffc69cb91231108), the first degrees with rational kernel under the specialization of the odd power sums \(p_3,p_5,\ldots\) to \(m\) colors are:

| Colors | First alias degree | Kernel dimension there |
|---:|---:|---:|
| 1 | 9 | 1 |
| 2 | 18 | 2 |
| 3 | 29 | 1 |
| 4 | 43 | 2 |

The last two rows are new here. Thus three colors recover the complete length ledger through order 28, and four colors through order 42. At the first ambiguous orders the same kernels yield genuine mixtures of indistinguishable tournaments via the one-backward-arc span construction in the earlier note. This is not evidence that some pair of individual boards aliases there; that is a separate realization problem.

## Exact certificate

A column for a partition \(\lambda\) of \(d\) into odd parts at least 3 represents the expansion of \(\prod_{j\in\lambda}\sum_{i=1}^m x_i^j\). Bucket monomials by sorted exponent tuple, adding their coefficients inside each orbit. This merely multiplies each ordinary symmetric coefficient coordinate by the size of its orbit, and the expansion update adds \(j\) to each of the \(m\) slots, then sorts. The bucketed columns are integral.

Gauss's universal bound covers degrees below 24 for three colors and below 33 for four. In the following certificate, nonzero modular rank minors give rational lower bounds at every unaccounted degree. At the last degree, the listed integer relations vanish by direct integer expansion, and inspecting their last nonzero positions gives independence. So the modular rank is exact at the boundary as well.

```python
from collections import defaultdict
from functools import cache

P=1_000_003
def parts(n,k=3):
    if n==0:
        yield ()
    for j in range(k,n+1,2):
        for a in parts(n-j,j):
            yield (j,)+a

@cache
def expand(m,a):
    if not a:
        return {(0,)*m:1}
    v=defaultdict(int)
    for row,c in expand(m,a[:-1]).items():
        for j in range(m):
            s=list(row)
            s[j]+=a[-1]
            v[tuple(sorted(s))]+=c
    return dict(v)

def columns(m,d):
    return [expand(m,a) for a in parts(d)]

def rank(cols):
    B={}
    for v in cols:
        v={k:c%P for k,c in v.items() if c%P}
        while v:
            k=min(v)
            c=v[k]
            if k not in B:
                inv=pow(c,-1,P)
                B[k]={i:u*inv%P for i,u in v.items()}
                break
            for i,u in B[k].items():
                z=(v.get(i,0)-c*u)%P
                if z: v[i]=z
                else: v.pop(i,None)
    return len(B)

REL = {
  3: [[0,1,-4,-2,10,5,-5,-20,0,5,30,-30,10,5,0,0,-10,0,0,30,-35,39,-30,5,0,-30,30,-16,30,-3,0,-30,15,0]],
  4: [[0,0,-110,550,550,-1650,-1650,-1650,3850,8250,2750,1224,-2874,-1540,-19250,-6972,6972,7371,-7770,-1911,23898,-25095,11151,17136,8358,-1596,-25893,9366,-9555,19950,0,-23240,-1995,13965,92610,-112560,77070,-80640,-26880,15680,20895,5985,-3990,0,9296,5985,-89670,77700,55300,41790,-55020,-15960,-41790,7980,0,23940,-21945,3990,0,80619,-89565,159150,-282030,143430,-4788,29925,10710,-77700,11970,0,53760,-7980,0,11970,3990,-213192,158340,-300150,385560,-83790,-1995,26775,-2160,197190,-188370,83790,-70770,-92505,28056,197694,-161280,0,1197,-28224,35910,-5985,-23940,-3290,142128,-3990,-179235,201990,-143325,-233100,83790,0,84600,-47880,358470,-53928,-37800,-280812,0,197190,0,-35910,105,-26271,35910,-1960,41790,-179235,0,16310,82635,0,0,0,53865,35910,-85815,-4788,4788,6104,0,41895,0,-83790,-83580,-23940,5922,53865,47670,67095,35910,-38381,119490,-17955,0,0,-1176,-107730,5040,-83580,0,34160,0,0,-213192,24192,35010,134190,3591,-11970,17955,28875,0,-11620,0,213192,125685,-57357,-241920,-61509,-152355,-155910,263634,116445,216360,-188055,-232470,170100,0,0],[0,0,-2,10,10,-30,-30,-30,70,150,50,36,-66,-28,-350,-168,168,189,-210,-21,462,-525,189,504,42,-84,-567,294,-105,294,0,-560,-105,735,1890,-2940,1470,-1260,-420,560,105,315,-210,0,224,315,-2730,2100,2380,210,-2100,-840,-210,420,0,1260,-1155,210,0,861,-735,2550,-6090,3570,-252,1575,-630,-2100,630,0,840,-420,0,630,210,-2268,3360,-8550,11340,-4410,-105,-1575,2160,4410,-6930,4410,-2730,105,84,2646,-2520,0,63,-1008,1890,-315,-1260,490,1512,-210,-3465,3810,-1575,-6300,4410,0,3600,-2520,6930,-4032,0,-5628,0,4410,0,-1890,1995,-189,1890,-1960,210,-3465,0,1190,1365,0,0,0,567,1890,-2385,-252,252,56,0,2205,0,-4410,-420,-1260,-882,2835,-1470,4725,1890,-959,2310,-945,0,0,336,-5670,1260,-420,0,140,0,0,-2268,-5292,9090,-1890,189,-630,945,525,0,-280,0,2268,6615,-4383,-3780,-651,-3045,-5790,8106,1155,4140,-945,-5670,0,2268,0]]
}
for m,start,end,dim in ((3,24,29,1),(4,33,43,2)):
    for d in range(start,end):
        v=columns(m,d)
        assert rank(v)==len(v), (m,d)
    v=columns(m,end)
    assert rank(v)==len(v)-dim, (m,end)
    last=[]
    for a in REL[m]:
        assert len(a)==len(v)
        s=defaultdict(int)
        for z,c in zip(a,v):
            for row,h in c.items():
                s[row]+=z*h
        assert not any(s.values())
        last.append(max(i for i,z in enumerate(a) if z))
    assert len(set(last))==len(last)==dim
```
