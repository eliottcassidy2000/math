# Hidden merger scales with a Petersen circulation at each scale

**Result.** One independent wrong edge bit, no rereads. There are G≥1 disjoint marked graphs. The input is zero or has a nonzero binary circulation on one graph, and the output is just zero/nonzero. When the graph at every scale is the Petersen graph, the exact fixed and adaptive budgets are **10G and 7G+2**. For a single polygon the budgets are both 3, whether it is a triangle or pentagon; disjoint polygons realize the repetition-bank model of the seed question. With two wrong bits the Petersen fixed budget is 15G and its all-zero path needs at least 10G.

A circulation is an even subgraph. For a tournament implementation, fix a reference orientation on ten named vertices and permit arc flips only on the Petersen edges, with even incident flip count at each vertex. The graph result applies to the physical arc bits directly. It does not assert that actual centered Collatz tables already furnish these circulation bits, or that an XOR synthesized from several noisy cells behaves as a single independently corrupted bit.

## Fixed and all-zero budgets: contract what is unread

On the all-zero transcript, each nonzero input must differ from the true zero in at least two readings, else one wrong bit could keep that transcript. A fixed bank needs at least three differences, since radius-one Hamming balls are disjoint exactly at distance at least three. One only has to test simple cycles, because any nonempty even subgraph is an edge-disjoint union of cycles.

The unread edges must form a forest. Contract them to get a multigraph: the projected binary cycle space is exactly the binary cycle space of the contraction. Indeed, lifts of even edge sets of the quotient can be completed uniquely on each unread tree by solving parity from its leaves. Thus the fixed criterion is no loops and no parallel edges; the all-zero criterion is just no loops. If there are r reads on the Petersen graph then there are r−5 quotient vertices. A fixed bank therefore needs r ≤ binom(r−5,2), impossible for r<10 with a forest. At r=10 contract the five spokes in the outer-cycle/inner-star drawing: the pentagon and pentagram form K5. For the all-zero branch r≤6 gives at most one vertex, so all positive r are loops. The seven-query zero spine below attains the lower bound. This is the role of the extra cubic branch: one polygon has one independent cycle, and Petersen has six, even though both C5 and Petersen have girth five.

## Adaptive lower bound: the last check has no duplicate

Write Q for the all-zero run length, terminating as soon as that transcript determines the answer. Hence Q≥7G. Just before the final query there is a positive candidate at distance ≤1 from zero; every such candidate must give true 1 on the final query, or the final zero would not resolve it. If the reply is 1 instead, that candidate and the null (with its one lie spent) are still possible. Thus if Q≥7G+1, worst case ≥7G+2.

If Q=7G, the last band has had six earlier reads. Their projection of the six-dimensional cycle space is invertible: an undetected nonzero vector would have at most one hit even after the seventh read. Let c_i be the six cycles (even edge sets) projecting to the six coordinate unit vectors. Call the last read b. Each c_i has b=1 because the final zero has to eliminate it. Switch the answer at b to 1. Now each c_i remains possible (its sole lie was one of the previous zeros), and the null remains possible. A final single query that receives zero could eliminate all c_i only if its bit were 1 on every c_i. It would then equal b as a linear functional on the cycle space. Distinct Petersen edges cannot do this: deleting any two edges leaves the graph connected, so there is a cycle through one avoiding the other. To see the connectivity, take the smaller side of any cut, of size k≤5. For k≤4 its induced graph is a forest (girth five); for k=5 it has at most five edges (a pentagon has no chord). The degree sum gives cut size at least three. Reads in other bands are zero on all c_i and cannot help. This proves the lower bound in both cases.

## Adaptive upper bound: a seven-read spine, then pay only for the alerted band

Use Petersen vertices equal to pairs of five labels, edges between disjoint pairs. Order vertices lexicographically, then order edges lexicographically by the two vertex indices. All indices start at zero. Query the spine 0,1,3,4,6,10,11 in order. At the first reported 1, query its listed supplement in that band; a second reported 1 proves nonzero. If there is no further 1, the band is cleared. The rows below have total length at most nine, and a band with no report of 1 takes seven.

| First 1 | Supplement |
|---|---|
| 0 | 1,2,3,4,7,9,10 |
| 1 | 2,3,4,6,7,10 |
| 3 | 4,5,6,7,10 |
| 4 | 5,7,9,10 |
| 6 | 7,8,9 |
| 10 | 7,8,9 |
| 11 | 7,9 |

Certificate: all 63 nonzero even masks have at least two hits on the zero spine. For each row, on its prefix-through-first-1 plus supplement, every nonzero mask is at distance at least two from the transcript with only that reported 1. The following prints 2 and seven 2s.

```python
from itertools import combinations
V = list(combinations(range(5), 2))
E = [(i,j) for i,j in combinations(range(10),2) if not set(V[i]) & set(V[j])]
W = []
for x in range(1,1<<15):
    deg = 0
    for k,(a,b) in enumerate(E):
        if x>>k & 1: deg ^= (1<<a) ^ (1<<b)
    if not deg: W.append(x)
assert len(W)==63
S = [[0,[1,2,3,4,7,9,10]],[1,[2,3,4,6,7,10]],[3,[4,5,6,7,10]],[4,[5,7,9,10]],[6,[7,8,9]],[10,[7,8,9]],[11,[7,9]]]
p = 0
out = []
for i,s in S:
    p |= 1<<i
    m = p | sum(1<<j for j in s)
    out.append(min(((w&m)^(1<<i)).bit_count() for w in W))
assert min((w&p).bit_count() for w in W)==2
assert out==[2]*7
```

Process bands in order. If the first 1 occurs in band i and its supplement does not prove a real signal, any signal in a *different* band implies that the global lie was spent in band i. Read the remaining bands noiselessly, using six cotree edges each. Previous completed bands are already ruled out. Worst case is at most 7(i−1)+9+6(G−i)≤7G+2. For two wrong bits a fixed bank must read the whole of every pentagon (distance five), and each Petersen edge lies in a pentagon by symmetry. The all-zero branch then requires three hits on each cycle and is therefore subject to the same contraction bound as the one-error fixed bank.

## Adjacent mechanisms and scope

- [Guarded Ferrers graph](https://github.com/eliottcassidy2000/math/commit/90c2b42593a2df71b16a733bfb624a697dc3d1d4): Petersen also separates a one-shot balanced report from balance after further pins. Here pins are physical edge reads and the proof uses a cycle space, not the Ferrers balance identity.
- [Prime-ending circulation](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): conservation is again the invariant, but prime-ending flow is signed and weighted, not a supply of independent bits.
- [Exact Pascal time repair](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md): observation-layer errors must be budgeted separately from latent edits. A useful next Collatz test is whether physical-cell differences of successive named bands satisfy an independent vertex-parity law before trying to use this bank.
- [Three tilings and five solids](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7): curvature and polarity classify regular maps; the actual bridge here is a five-spoke graph contraction, not a claim that Petersen is a Platonic skeleton. The extra depth for two lies is genuinely explained by girth (3 versus 5); the cost for one lie depends on the quotient graph, not just the girth.
