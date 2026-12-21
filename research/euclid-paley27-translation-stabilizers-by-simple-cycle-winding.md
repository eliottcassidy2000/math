# Paley(27) simple-cycle winding and translation stabilizers together

Combine the [winding census](https://github.com/eliottcassidy2000/math/blob/a8b44a3fa90ec900c99df4ed879e3373297faf0a/research/littlewood-paley27-minority-torus-simple-cycles-by-winding.md) with the [translation census](https://github.com/eliottcassidy2000/math/blob/a0fb52b194d74317cdd920598c834bb6b5b2a1b2/research/shannon-paley27-minority-ternary-cube-hamiltonian-translation-orbits.md). For the directed ternary cubical torus inside Paley(27), winding modulo three determines the **only possible** nontrivial translation line, but it does not determine whether it actually stabilizes a cycle.

A simple directed cycle's translation stabilizer injects into its rotational symmetry group, hence is trivial or an order-three line. In the latter case its step word is three copies of a block, and the block sum modulo three equals the winding vector modulo three. It is nonzero and spans that line. This proves, in particular, that all 324 cycles of Hamiltonian winding (3,3,3) have trivial translation stabilizer. The converse fails more strongly: all 648 cycles of winding (4,4,1) have nonzero all-ones winding residue but *none* is sheet-invariant. At winding (6,2,1), every one of the 54 cycles is translation-invariant.

| Sorted Hamiltonian winding | All cycles | Nontrivial translation stabilizer |
|---|---:|---:|
| 3,3,3 | 324 | 0 |
| 4,3,2 | 8532 | 270 |
| 4,4,1 | 648 | 0 |
| 5,2,2 | 1188 | 54 |
| 5,3,1 | 756 | 108 |
| 6,2,1 | 54 | 54 |

The 54 sheet-invariant Hamiltonian cycles all have winding (5,2,2); the other three nonzero entries come from the three difference lines. In a p-ary directed cubical torus (p prime), the block-sum argument generalizes verbatim with p repeats and winding modulo p.

## Exhaust a nine-vertex quotient, not the large torus

A cycle fixed by a line projects to a simple cycle in the nine-vertex quotient with edge flavors retained. Its lift is connected iff its flavored step counts do not all vanish modulo three. Such a quotient cycle has exactly one connected unrooted lift. A fixed-root quotient count times 9 divided by its length therefore gives the unrooted number. There are thirteen lines, and no nontrivial double counting. This yields the following full list of nonzero fixed counts by winding (omitted types have zero):
```json
{"1,0,0":27,"4,3,1":54,"3,2,2":108,"1,1,0":27,"3,1,1":54,"2,1,0":54,"5,3,1":108,"4,3,2":270,"3,2,1":378,"6,2,1":54,"4,1,1":27,"5,2,2":54,"2,2,2":18,"1,1,1":18,"4,2,1":324,"2,1,1":81,"5,2,1":162,"2,2,1":162}
```

Exact replay in Python:
```python
from itertools import product
from collections import Counter
V=list(product(range(3),repeat=3))
O=V[0]
steps=((1,0,0),(0,1,0),(0,0,1))
def add(a,b): return tuple((x+y)%3 for x,y in zip(a,b))
def mul(a,s): return tuple(x*s%3 for x in a)
tot=Counter()
for v in V[1:]:
    if v>mul(v,2): continue
    def rep(a): return min(add(a,mul(v,s)) for s in range(3))
    raw=Counter()
    def dfs(x,used,w):
        for j,step in enumerate(steps):
            y=rep(add(x,step))
            w1=tuple(w[i]+(i==j) for i in range(3))
            if y==O:
                if any(i%3 for i in w1):
                    raw[tuple(sorted(w1,reverse=True))]+=1
            elif y not in used:
                dfs(y,used|{y},w1)
    dfs(O,{O},O)
    for w,count in raw.items():
        assert (9*count)%sum(w)==0
        tot[w]+=9*count//sum(w)
assert {w:n for w,n in tot.items() if sum(w)==9}=={
    (4,3,2):270,(5,2,2):54,(5,3,1):108,(6,2,1):54}
```

These are graph symmetries and integral torus winding, not an ambient-isotopy classification.