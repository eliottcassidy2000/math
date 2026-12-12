# Universal Boolean chain-rule-safe maps on small cyclic clocks

**Proved.** On a finite Boolean cube, an inner map F obeys the single-flip Boolean chain rule against every outer Boolean map iff each single-bit input change changes at most one output bit. Thus the problem is classifying equivariant maps that send cube edges to edges or points. This follows [Shannon's chain-rule atlas](shannon_rule30_boolean_chain_rule_circuit_atlas_20261212.md) and [Euler's group boundary and two-input classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797043602988359).

In the cyclic regular action on n sites the exact number of such maps through n=6 is:

| n | opposite-corner maps | equal-corner maps | total |
|---|---:|---:|---:|
| 2 | 4 | 6 | 10 |
| 3 | 6 | 14 | 20 |
| 4 | 8 | 82 | 90 |
| 5 | 10 | 1,012 | 1,022 |
| 6 | 12 | 47,834 | 47,846 |

The n=3 maps are completely explicit: two constants, six shifts or complemented shifts, and twelve genuine three-input maps. The twelve choose either the singleton-input layer or the doubleton-input layer, send the active layer to its single 1 or its single hole with any cyclic offset, and send all other layers to zero. An optional output complement doubles six choices. This includes the one-hot mechanism, but also the dual hole layer.

## Proof

If d is a single input flip and F changes at exactly one output coordinate (or none), the chain rule is its definition. If at least two output coordinates j,k change, the outer map y_j y_k has a chain defect 1. This also applies to finite translation-equivariant outer rules: use the quadratic probe on those two positions at the marked output.

For any finite group acting regularly on its sites, equivariance sends the all-zero and all-one corners to constant configurations. If the two images differ, complement the output if needed to fix both corners. For every input x the edge contraction then gives wt(F(x))≤wt(x) by distance from zero, and wt(F(x))≥wt(x) by distance from one. Along an increasing input edge its rank increases by one, so the images are inclusions. The singletons map equivariantly to singletons, giving a permutation of the sites (a commuting right translation under the regular action). Monotonicity and weight then force the same permutation on every subset. This proves that the opposite-corner branch consists of shifts and complements, even beyond cyclic clocks.

If n=3 and the two images coincide, complement to make both images zero. Every output has weight at most min(wt(x),3−wt(x))≤1. By equivariance, the singleton layer is either entirely zero or consists of its own singletons at a constant offset; the doubleton layer is similarly zero or sends each pair to a shifted hole. If both layers are active, a singleton is adjacent to two different doubletons. Their images are two distinct singletons, and edges between weight-one images require equality: impossible. Therefore at most one layer is active, giving one constant plus six equal-corner maps before the optional complement.

## Exhaustive extension to n=6

The replay below is an orbit enumeration, not a search for examples. An orbit representative x may only be sent to y fixed by the stabilizer of x. Once assigned, equivariance fills every rotated input. Every cube edge is checked when both endpoint orbits acquire images. This visits every candidate map once (normalizing F(0)=0 and then multiplying by two for output complement).
```python
def census(n):
    N = 1 << n
    def rot(s,r):
        return ((s << r) | (s >> (n-r))) & (N-1)
    reps = sorted({min(rot(x,r) for r in range(n)) for x in range(N)})
    orb, phase = [], []
    for x in range(N):
        a = min(rot(x,r) for r in range(n))
        orb.append(reps.index(a))
        phase.append(next(r for r in range(n) if rot(a,r)==x))
    edges = [[] for _ in reps]
    for x in range(N):
        for j in range(n):
            if x>>j&1:
                continue
            z=x^(1<<j)
            i,k=orb[x],orb[z]
            edges[max(i,k)].append((i,phase[x],k,phase[z]))
    allowed=[[y for y in range(N)
              if all(rot(x,r)!=x or rot(y,r)==y for r in range(n))]
             for x in reps]
    a=[0]*len(reps)
    equal=opposite=0
    def dfs(j):
        nonlocal equal,opposite
        if j==len(reps):
            if a[-1]: opposite+=1
            else: equal+=1
            return
        for y in allowed[j]:
            a[j]=y
            if all((rot(a[i],r)^rot(a[k],s)).bit_count()<=1
                   for i,r,k,s in edges[j]):
                dfs(j+1)
    dfs(1)
    return 2*opposite, 2*equal
assert [census(n) for n in range(2,7)] == [(4,6),(6,14),(8,82),(10,1012),(12,47834)]
```

Equal-corner maps face a different width restriction: the output is in a Hamming ball of radius floor(n/2) about their common image. Already n=4 permits outputs of weight two in the normalized family, so the singleton/hole classification is special to three sites.
