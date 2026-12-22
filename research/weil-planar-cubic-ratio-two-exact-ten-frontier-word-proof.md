# The ratio-two cubic crossover has exactly ten internal vertices

2026-12-22. This closes the 8-versus-10 gap left by [our shore-tree argument](https://github.com/eliottcassidy2000/math/blob/e1bb8b37e3e476ba59a94923b08a91e3e99bd24d/research/weil-planar-weighted-crossover-two-state-exact-size-three-state-gap.md), Cauchy and Erdős. It is a finite exact proof using a complete, reversible word rewriting grammar, with no lower cutoff on internal dyadic weights. Lower bound is for planar subcubic acyclic graphs with four alternating ports and existence of all three nonzero lifts. The ten-vertex upper bound is the familiar two-switch dyadic construction, also parsimonious.

## Why the word grammar covers *every* planar gadget

Choose a lift of each of H-only, L-only, both. Label each used edge by the nonempty mask of those three states in which it is active. Delete all other edges and suppress internal degree-two vertices, whose two edge weights must agree. All remaining vertices have degree three; every retained edge is on some directed path from an input to an output, by acyclicity and positive conservation. Add a source outside the disk joining the two consecutive input ports and a sink outside the opposite shore joining the two consecutive output ports. This is a plane acyclic st-graph with source and sink on the outer face (if necessary subdivide parallel arcs as temporary degree-two sites). The embedding-preserving upward-drawing theorem of Di Battista–Tamassia, [Algorithms for plane representations of acyclic digraphs](https://doi.org/10.1016/0304-3975(88)90123-5), gives an upward representation respecting the chosen embedding. See also Hutton–Lubiw's [single-source upward-planarity proof, Theorem 2.1 and discussion](https://www.eecg.toronto.edu/~mdhutton/papers/siamjc96.pdf). Consequently a horizontal sweep lists the strands in order. A split/merge acts on one strand or two *adjacent* strands, the artificial source and sink only mark start/end, and degree-two port vertices are identity operations. The order of the two inputs is opposite to the order of the corresponding outputs because the four labels alternate cyclically in the disk. No extra hypothesis of initially monotone layout is needed.

At a split with weight w, input mask M, two nonempty output masks A,B of weights u,v, positivity forces M=A union B. If A and B intersect, then w=u+v, and neither A nor B can have an exclusive state, because w would equal only u or only v. Thus A=B=M. Otherwise A,B are disjoint and each output weight is w. For arbitrary positive weights the first case could split into unequal weights, so to cover all weights one must additionally use conservation of the three global totals: without a dyadic hypothesis this case permits arbitrary u+v=w. **Accordingly the exhaustive theorem below is for pure dyadic weights only.** The preceding reduction to pure dyadic weights must not be assumed for a generic positive weight choice. For dyadic weights u+v=w forces u=v=w/2. Merges are precisely inverse operations. Thus the complete reversible grammar in the dyadic model is

    (k,M) -> (k-1,M),(k-1,M)
    (k,M) -> (k,A),(k,B)  where A and B are nonempty disjoint and A union B=M.

The exponent k is relative to V, and may be negative without restriction. A sweep of r cubic vertices gives exactly r steps. Encode H-only,L-only,both by bits 1,2,4. Start ((1,5),(0,6)); target its reversal. Arbitrarily small dyadic internal scales are permitted because a split can decrement any exponent; no artificial weight cutoff is used.

## Replay

The exact breadth-first shells around either endpoint, at radii 0..5, have sizes 1,6,29,141,706,3569. The two radius-four balls are disjoint, so no path of length <=8 exists. The two radius-five balls meet, and their minimum summed distance is 10. Every step changes word length by one, hence a path between two length-two words has even length. This proves the exact lower bound ten. The explicit shortest path from the first replay is

    1:5,0:6
    0:5,0:5,0:6
    0:4,0:1,0:5,0:6
    0:4,0:1,0:4,0:1,0:6
    0:4,0:5,0:1,0:6
    0:4,0:5,0:7
    0:4,0:5,0:2,0:5
    0:4,0:7,0:5
    0:4,0:2,0:5,0:5
    0:4,0:2,1:5
    0:6,1:5

A word gives the ordered strands of a strip; every local rewrite draws a single cubic vertex. Because U != V, the boundary weighted-sum forces named outputs, so the explicit path also provides a full crossover. A separate known construction gives parsimonious lifts.

```python
def neighbors(t):
    for i,(k,m) in enumerate(t):
        yield t[:i]+((k-1,m),(k-1,m))+t[i+1:]
        for a in range(1,8):
            if a!=m and a&m==a:
                yield t[:i]+((k,a),(k,m^a))+t[i+1:]
        if i+1<len(t):
            l,n=t[i+1]
            if k==l:
                if m==n:
                    yield t[:i]+((k+1,m),)+t[i+2:]
                if not (m&n):
                    yield t[:i]+((k,m|n),)+t[i+2:]

def ball(root,r):
    d={root:0}; q={root}; sizes=[1]
    for j in range(1,r+1):
        q={v for s in q for v in neighbors(s) if v not in d}
        d.update((v,j) for v in q)
        sizes.append(len(q))
    return d,sizes
s=((1,5),(0,6)); t=s[::-1]
a,ac=ball(s,5); b,bc=ball(t,5)
assert ac==bc==[1,6,29,141,706,3569]
assert min(a[v]+b[v] for v in a.keys()&b.keys())==10
```

## Three archive splices

- [October uniform Collatz rewrite collisions THM-4555](https://github.com/eliottcassidy2000/math/commit/674d847518e5d2b54be1b993230cbf80b618df6d): certify a switch by its entire word action, rather than enumerate a bounded set of physical integers; here the grammar is exact at all dyadic exponents.
- [Gilbreath disjoint-mask lower certificate](https://github.com/eliottcassidy2000/math/commit/32770910b132026d50a8862422681da1e62552a3): preserve the actual named obligations as a set of bits, allowing disjoint mask splitting but never anonymous overlap.
- [May fixed-HP staircase strip dictionary](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94): a fixed ordered boundary exposes recursive structure lost by the unmarked model; here an ordered sweep converts planar geometry into adjacent word rewrites.

This proves the exact dyadic ratio-two minimum among all planar subcubic DAG gadgets. It does not settle arbitrary real-weight optimization, actual tournament J realization, or Erdős #151.
