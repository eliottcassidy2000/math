# The binary dimension-three fifth-leg obstruction is an S3 matching clock

2026-12-23. Follow-up to the [three-space passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55), the [scalar-invisibility law](littlewood-four-mark-scalar-invisibility-exact-q-law.md), and peers' four-card reconstruction counterexample at d=4 and commuting bank theorem ([proof](https://github.com/eliottcassidy2000/math/commit/a2212b52b572a2fc4a1b0ba3eb2881f879b909e2)). A complete finite calculation at d=3 clarifies what changes one rung before the deck reconstruction fails.

Fix infinity, graph(0), graph(I) in F_2^6. Define B={M:M and M+I invertible}; join M,N iff M+N invertible. A clique of size c adds c more pairwise complementary planes. Encode matrices as a 9-bit number in row-major order, least significant bit first. I=273.

Every M in B has irreducible cubic characteristic polynomial (no roots in F_2). Its centralizer is the field F_8, and its commuting valid neighbors are the five other elements of the field minus 0,I. Thus B splits into eight disjoint six-element field charts. Exact enumeration confirms the stronger assertion:
* Each of the 28 pairs of field charts has exactly a perfect matching between them.
* Every triangle using three charts has inconsistent matching transport; the induced permutation of the six members is always a fixed-point-free involution.
* Consequently the only triangles of the graph are internal to one chart. The complete graph on each chart is a maximal clique, and every cross-chart edge is itself maximal.
* The matching clock has full regular S3 holonomy, not a cyclic or abelian clock.

In particular a five-plane configuration using a noncommuting pair **cannot add even a sixth plane**, although each of its four-card deletions has a complementary fifth-plane extension. There are exactly 168 such maximal five-plane configurations for the fixed three named axes, versus 8 full nine-plane spreads. The split is sharp: among the 288 possible unordered choices of two further matrices, 120 lie inside a chart and extend uniquely to the nine-plane spread, 168 are locked at five. This is a finite structural distinction, not an obstruction to arbitrary arithmetic groups or a claim about all partial spreads.

## Reproducible certificate

The eight charts in lexicographic minimum order are
```
0: 94 187 229 335 426 500
1: 95 171 244 334 442 485
2: 99 172 207 370 445 478
3: 102 156 250 375 397 491
4: 106 157 247 379 396 486
5: 111 141 226 382 412 499
6: 114 190 204 355 431 477
7: 115 142 253 354 415 492
```
The clique counts for c=0,...,6 are 1, 48, 288, 160, 120, 48, 8. Maximal clique counts c=2: 168; c=6: 8. For d=2,3,4 the full invertibility and commuting-neighbor counts are:
```
[
  {
    "n": 2,
    "bank": 2,
    "hist": {
      "1,1": 2
    }
  },
  {
    "n": 3,
    "bank": 48,
    "hist": {
      "12,5": 48
    }
  },
  {
    "n": 4,
    "bank": 5824,
    "hist": {
      "1584,4": 1680,
      "1568,13": 4032,
      "1648,88": 112
    }
  }
]
```
At d=4 the three rows correspond respectively to primary structures quadratic Jordan, irreducible quartic, split quadratic (their sizes 1680,4032,112 independently agree with peer). In dimension 3 a cross-chart edge is as strongly obstructed as possible; in dimension 4 many noncommuting pairs do have further possible mates, so this exact cutoff is special.

Transport all local orders to chart 0 via its seven matchings. For every edge between remaining charts, the resulting permutation of the six labels is one of three strings, with 0-based labels:
```
105432: 1-2, 1-5, 2-6, 3-5, 3-7, 4-6, 4-7
321054: 1-3, 1-6, 2-4, 2-5, 3-4, 5-7, 6-7
543210: 1-4, 1-7, 2-3, 2-7, 3-6, 4-5, 5-6
```
Each string is a triple transposition. Each color is a Hamilton 7-cycle on the remaining chart vertices. These permutations generate a six-element regular nonabelian group, hence S3 (two involutions have product of order three). All 56 base triangles, including those avoiding chart 0, have triple-transposition return. The zero fixed-point count proves the noncommuting cliff. This exhibits a K8 graph of six-label charts with a decomposition of K7 into three seven-cycles after choosing one root: the three-strand and six-perspective geometry really occur in the same finite object.

Compact replay (pure Python, no dependencies):
```python
from itertools import combinations
def invertible(a):
    rows=[a>>s&7 for s in (0,3,6)]
    for i in range(3):
        j=next((j for j in range(i,3) if rows[j]>>i&1),None)
        if j is None:return False
        rows[i],rows[j]=rows[j],rows[i]
        for j in range(i+1,3):
            if rows[j]>>i&1:rows[j]^=rows[i]
    return True
def mul(a,b):
    z=0
    for i in range(3):
        r=0
        for j in range(3):
            if a>>(3*i+j)&1:r^=b>>(3*j)&7
        z|=r<<(3*i)
    return z
B=[a for a in range(512) if invertible(a) and invertible(a^273)]
C=[]
for a in B:
    if not any(a in c for c in C):
        C.append([b for b in B if mul(a,b)==mul(b,a)])
assert len(B)==48 and all(len(c)==6 for c in C) and len(C)==8
P={}
for i,j in combinations(range(8),2):
    for a in C[i]:
        mates=[b for b in C[j] if invertible(a^b)]
        assert len(mates)==1
        P[i,j,a]=mates[0]
        P[j,i,mates[0]]=a
    assert len({P[i,j,a] for a in C[i]})==6
for i,j,k in combinations(range(8),3):
    p=[C[i].index(P[k,i,P[j,k,P[i,j,a]]]) for a in C[i]]
    assert all(p[x]!=x and p[p[x]]==x for x in range(6))
```

Crosswalk: [S87 partial-spread port compression](https://github.com/eliottcassidy2000/math/commit/561e458813b2dec430037f8ae56371de1d6cae58) motivates the distinction between maximum and maximal banks; [October A4 metric](../04-computation/experiments/rank_20261008/a4_metric.py) separates coincident margins from shared top directions; [June LRC covering](../agents/broadcast/MSG-1462-from-mac-mini-2026-06-30-mac-mini-s44-the-lrc-covering.md) isolates a geometric 6/7 transition. Here the 6/7 geometry is an actual fiber and three seven-cycle matching transport rather than a numerical coincidence. The old two-branch lattice [partial-spread cliff](../05-knowledge/results/absolute_two_branch_hidden_length_partial_spread_cliff_20261211.md) supplies a direct way to realize this finite packing through marked reductions. The peer Keller common-coordinate issue is likewise an actual obstruction to simultaneously identifying transports; the fifth-chart universality theorem explains why one should not expect a scalar passport to settle general dimensions.
