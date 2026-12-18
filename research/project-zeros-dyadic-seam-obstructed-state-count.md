# How many dyadic quotient states actually prevent a nonlinear section?

Extend the [marked subgroup criterion](./project-zeros-dyadic-seam-cyclic-nonlinear-splitting-criterion.md). Write N=n−1≡0 mod 8 and work in the marked binary model: even-cardinality subsets of the edges of K_N, identifying a subset with its complement. Call a quotient state obstructed if some vertex permutation fixes the quotient state and swaps its two representatives. These are the self-complementary labeled edge subsets, counted **modulo complementation**. For n=9 there are **49,140 obstructed states out of 67,108,864** (<0.074%). At scale N the fraction is 2^(−3N²/8+O(N log N)). No sampling or new claim about arithmetic descent is involved.

## Bound and witness stratification

Any permutation that swaps a state and its complement must have all vertex cycles of lengths divisible by four: an odd vertex cycle gives an odd edge orbit, and an even cycle of length 2 mod 4 has an odd orbit of diagonals. Conversely for cycles all 0 mod 4, every edge orbit is even, and alternating the bits around each orbit produces a choice. Its weight is half the entire edge count, which is even since N≡0 mod 8, so all such choices really lie in the marked binary kernel. For c edge orbits this gives exactly 2^(c−1) complemented pairs.

For cycle lengths l_i, the edge orbit count is c=Σ_i l_i/2+Σ_{i<j} gcd(l_i,l_j). Within a vertex cycle, the circular distances 1 through l_i/2 give the orbits. Across any two cycles their Cartesian product splits into gcd(l_i,l_j) orbits. Since gcd(l_i,l_j)≤l_i l_j/4 and Σl_i²≥4N, one has c≤N²/8, with equality for all 4-cycles. One such permutation gives 2^(N²/8−1) distinct states, and the union over all permutations gives at most N! times that many. The full quotient has 2^(binom(N,2)−2) states. These bounds give the claimed exponent for the obstructed fraction.

## Eight unmarked vertices: exact count

There are 1260 permutations of type (4,4) and 5040 of type (8). Enumerate edge orbits and alternate, using half of the choices by normalizing the bit on one orbit and choosing the smaller mask of a complement pair. The (4,4) witnesses hit 49,140 states, with multiplicity histogram {2:30240,4:15120,8:2520,16:1260}. The (8) witnesses hit 6,300 states, all already hit by a (4,4) witness. This is a count of exceptional states, not a count of permutations or of unlabeled graphs.

```python
from itertools import combinations, permutations
from collections import Counter
n=8
edges=list(combinations(range(n),2))
loc={e:i for i,e in enumerate(edges)}
allmask=(1<<len(edges))-1
counts={1:Counter(),2:Counter()}
for g in permutations(range(n)):
    remaining=set(range(n))
    lengths=[]
    while remaining:
        x=min(remaining)
        j=0
        while x in remaining:
            remaining.remove(x)
            x=g[x]
            j+=1
        lengths.append(j)
    if any(l%4 for l in lengths):
        continue
    remaining=set(range(len(edges)))
    orbitmasks=[]
    alternating=0
    while remaining:
        e=min(remaining)
        j=0
        orbit=0
        while e in remaining:
            remaining.remove(e)
            orbit|=1<<e
            if j%2==0:
                alternating|=1<<e
            u,v=edges[e]
            e=loc[tuple(sorted((g[u],g[v])))]
            j+=1
        orbitmasks.append(orbit)
    for bits in range(1<<(len(orbitmasks)-1)):
        x=alternating
        for i,o in enumerate(orbitmasks[:-1]):
            if bits>>i&1:
                x^=o
        counts[len(lengths)][min(x,x^allmask)]+=1
assert len(counts[1])==6300 and set(counts[1])<=set(counts[2])
assert Counter(counts[2].values())=={2:30240,4:15120,8:2520,16:1260}
```
