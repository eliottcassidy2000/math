# Fano one-face repair is eight literal 3+1 stars, with exact read budgets

23 Dec 2026. Extends [Euler's 32-selector repair of the Fano omission obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1798027035235859) from a count to the individual repair geometry and arbitrary pinned-edge rule. The [complete seven-site obstruction dictionary](https://github.com/eliottcassidy2000/math/commit/789db24c631f4470e0d7abad211a14095490f550) identified this obstruction as one of the genuine incidence-twelve minimal types.

Use Fano lines 012,034,056,135,146,236,245, and delete the allowed face 013 as well. On vertices 0,...,6, let Q={0,1,3,6} (the complement of the Fano line L={2,4,5}). Each of the four sites Q can serve as a named apex. Number the 21 pairs lexicographically from bit zero; bit1 means red.

## 1. Exact geometry

All selectors form **eight disjoint four-vertex stars in the graph of legal one-edge flips**. There are four roots with L red, and their color complements:

|apex|root mask (L red)|mutable spokes to L|
|---|---:|---|
|0|1356005|02,04,05|
|1|865415|12,14,15|
|3|422541|23,34,35|
|6|408880|26,46,56|

Each root plus the three states obtained by flipping precisely one of the listed spokes constitutes one star. All other edges stay fixed. No two stars have a single-edge adjacency. Thus the 32 selectors are 4 possible apexes times 2 global colors times 4 local states, and the local four-state register is not a 2-cube, but a literal parent with three children. The affine span of the 32 Boolean vectors even has dimension sixteen, not five; a raw count of 32 does not imply a five-dimensional Boolean linear structure.

The four roots can also be read as a 4x3 cross board. In L-red root the apex row is all blue; each other row is one red among the three columns, using each column once. A legal local child adds one red in the apex row. The internal Q coloring depends on whether the apex is in the deleted basis {0,1,3} or its Fano sum 6:
- apex 6: Q edges red exactly the star at 6, basis triangle blue;
- apex a in {0,1,3}: basis triangle all red, edge a6 red, other two edges to 6 blue.
The explicit root masks also record which column belongs to each other row. Color complement exchanges the two global copies. Stabilizer symmetry of the deleted basis in GL(3,2) transports the dictionary to every non-Fano deleted face.

## 2. Exact arbitrary pin criterion and compulsory reads

For any set of frozen pair colors, test each of the eight root masks. It is extendible from that star iff every frozen bit outside its three mutable positions matches the root, and at most ONE of its frozen mutable bits disagrees. The pinned system is feasible iff at least one of these eight tests succeeds. This is a complete named-register decoder; no rank statistic can replace it.

To recover the entire unknown selector using raw nonadaptive edge queries, all twelve cross-board bits Q x L are necessary: every one is a legal single-edge flip between two selectors, so omitting it leaves those two identical. These twelve bits suffice: their 32 projected words are all distinct. Therefore exact fixed read budget is TWELVE, despite just 32 outputs.

For adaptive raw reads the optimal worst-case budget is SIX; the optimal mean under the uniform law on 32 selectors is 162/32=81/16=5.0625. The mean optimum is attained by a tree of worst depth six, and no depth-five tree exists. Compute the exact recurrence on subsets S of the 32 named selectors and remaining depth h:
    F(S,h)=min_j [ |S|+F(S_{j,0},h-1)+F(S_{j,1},h-1) ],
omitting trivial splits, F(singleton,h)=0, F(non-singleton,0)=infinity. F=Infinity at the full set,h=5, and F=162 at h=6 and again for h=21. Since a raw coordinate is never useful twice along a branch and there are 21 positions, h=21 is unrestricted. The constant 162 counts total query incidences over the 32 leaves, so its normalized value is the exact expected count.

## 3. Replay

```python
from itertools import combinations
from functools import lru_cache
V=range(7); E=list(combinations(V,2)); ei={e:i for i,e in enumerate(E)}
O={tuple(map(int,t)) for t in '012 034 056 135 146 236 245 013'.split()}
T=[sum(1<<ei[e] for e in combinations(t,2)) for t in combinations(V,3) if t not in O]
S=[x for x in range(1<<21) if all(x&m not in (0,m) for m in T)]
roots=[(1356005,0),(865415,1),(422541,3),(408880,6)]
bank=set(); Q={0,1,3,6}; L={2,4,5}
for x,u in roots:
    for y in (x,x^((1<<21)-1)):
        bank.add(y)
        bank.update(y^(1<<ei[tuple(sorted((u,v)))]) for v in L)
assert len(S)==len(bank)==32 and set(S)==bank
assert sum((a^b).bit_count()==1 for i,a in enumerate(S) for b in S[:i])==24
# the listed stars already use 24 edges, so no inter-star adjacency
b=[]
for a in S:
    v=a^S[0]
    for w in b: v=min(v,v^w)
    if v: b.append(v); b.sort(reverse=True)
assert len(b)==16
cross=[i for i,e in enumerate(E) if set(e)&Q and set(e)&L]
assert len({sum((x>>j&1)<<i for i,j in enumerate(cross)) for x in S})==32
M=[sum((x>>j&1)<<i for i,x in enumerate(S)) for j in range(21)]
INF=10**9
@lru_cache(None)
def F(s,h):
    n=s.bit_count()
    if n<=1:return 0
    if h==0 or n>1<<h:return INF
    z=INF
    for m in M:
        b=s&m;a=s^b
        if a and b:z=min(z,n+F(a,h-1)+F(b,h-1))
    return min(INF,z)
U=(1<<32)-1
assert F(U,5)==INF and F(U,6)==F(U,21)==162
```

## Historical dictionary
- [64-tiling weighted Sudoku shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): one 4x3 board now carries an exact opposite-shore address and all twelve entries are indispensable for fixed decoding.
- [27/125 affine incidence ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): the Fano sum vertex differs from the three bases; the three children make a named tetrahedral count rather than a putative equivalence of Platonic graphs.
- [Adversarial prefix deletion and read budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adversarial-prefix-deletion-saturates-extra-read-budgets.md): compulsory leaves give the exact raw-query bottleneck, and adaptation exploits the star hierarchy.

This is an exact local repair and pin dictionary, not a full selector theorem on larger palettes.
