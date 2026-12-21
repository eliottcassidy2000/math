# Five skew pair probes read all 20 cyclic orientation bits

The [coordinate-pair result](rank-six-cyclic-stable-three-form-null-cycle-and-orientation-filter.md) needs six pairs to read the residual alternating 3-form. With arbitrary linear combinations of coordinates, **five suffice and are optimal**. One exact witness, encoding vectors by their six-bit masks, is
```
(v,w) = (16,5), (60,31), (53,34), (15,3), (14,40).
```
The subspaces v∧w∧V have dimension four each; for this witness their sum is direct and equals Λ³V. Thus the evaluation map from the 20 orientation coefficients to the five four-bit restrictions is an isomorphism. Four probes give at most 16 independent bits, proving optimality. The six-pair requirement in the previous note is still sharp if all pairs must come from the same coordinate basis.

Exact verifier, using all six coordinate evaluations per pair before removing dependencies:
```python
from itertools import combinations,permutations
pairs=[(16,5),(60,31),(53,34),(15,3),(14,40)]
coords=list(combinations(range(6),3))
def coeff(v,w,z,I):
    return sum((v>>i&1)*(w>>j&1)*(z>>k&1)
               for i,j,k in permutations(I))%2
basis={}
prefix=[]
for v,w in pairs:
    for j in range(6):
        row=sum(coeff(v,w,1<<j,I)<<i for i,I in enumerate(coords))
        while row:
            k=row.bit_length()-1
            if k not in basis:
                basis[k]=row
                break
            row^=basis[k]
    prefix.append(len(basis))
assert prefix==[4,8,12,16,20]
```

In a cyclic tensor search with alternating part and marked quadratic diagonal fixed, these five proposed directed edges, if they pass their two scalar compatibility checks apiece, specify a **unique** residual orientation. This does not establish those edges are jointly valid for any candidate, nor that the resulting form passes any of the other null/rank/border checks. The point is that reconstruction is strictly cheaper with skew comparison planes than with coordinate pairs. This is about a 20-dimensional exterior register, not a rank-six seven-probe witness.
