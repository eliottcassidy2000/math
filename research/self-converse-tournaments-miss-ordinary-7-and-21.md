# No self-converse tournament has 7 or 21 ordinary Hamilton paths

The reflected counts 7 and 21 can occur on the even selector, but **neither is the ordinary Hamilton-path count of any self-converse tournament**, at any order. No odd-order self-converse tournament has ordinary count 5 either; even-order examples with count 5 begin at order four and pad by source/sink pairs. This is a restriction on the self-converse carrier, not on general tournaments.

## The squarefree count reduces to one strong component

A tournament's strong components are totally ordered; the Hamilton count is the product of their Hamilton counts. An anti-automorphism reverses the component order and makes each matched pair of components converse-isomorphic. Their two Hamilton counts are equal. For a squarefree count h>1, all contribution is therefore from the unique central component, which must itself be self-converse and has the same order parity as the original board. In particular 5, 7, and 21 all reduce to self-converse strong cores.

## No strong core of order at least nine can have a count below 25

A strong tournament is vertex-pancyclic, with this short proof. A vertex belongs to a triangle: otherwise its nonempty outshore could not reach its nonempty inshore. From a directed cycle of size k through the vertex, insert an outside point if its cycle contacts are mixed. If no point has mixed contacts, strong connectivity forces some edge from the outside shore dominated by the cycle to the outside shore dominating the cycle. Take such two outside vertices and a contiguous path on k−1 cycle vertices that retains the desired vertex. Close the path through the two outside vertices to obtain a (k+1)-cycle.

In particular a strong board of size n≥3 has at least n−2 triangles: use an induced strong (n−1)-subtournament for n≥4 and a triangle containing the omitted vertex. On n≥9, there are at least seven triangles, two 5-cycles, two 7-cycles, and one 9-cycle (the middle two bounds follow from vertex-pancyclicity and incidence counting). The positive odd-cycle packing formula of [Grinberg–Stanley](https://arxiv.org/abs/2307.05569) contributes one for the empty packing and two for each individual directed odd cycle. Thus H≥25 and none of the targets can occur there.

## Exhaustive gauge-normalized replay through order eight

All tournament anti-involutions have at most one fixed vertex, and every self-converse tournament has one by Cauchy's theorem in the extension of its odd-order automorphism group. Label the pairs consecutively and gauge each within-pair arrow from its even to its odd index. Only the remaining orientation orbits are enumerated. Across orders 1 through 8 this is 4,696 boards. Counts at targets were:
```
n       1 2 3 4  5  6   7    8
boards  1 1 2 4 16 64 512 4096
H=5     0 0 0 2  0  6   0   24
H=7     0 0 0 0  0  0   0    0
H=21    0 0 0 0  0  0   0    0
```
Reproducible Python:
```python
from itertools import product

def check(n):
    mate = [j ^ 1 if j < n - n % 2 else j for j in range(n)]
    base = [0] * n
    orbits = []
    for i in range(n):
        for j in range(i + 1, n):
            x, y = mate[j], mate[i]
            key = tuple(sorted((x, y)))
            if (i, j) == key:
                base[i] |= 1 << j
            elif (i, j) < key:
                orbits.append((i, j, x, y))
    tally = {5: 0, 7: 0, 21: 0}
    for bits in product((0, 1), repeat=len(orbits)):
        arcs = base.copy()
        for (i, j, x, y), b in zip(orbits, bits):
            if b:
                i, j, x, y = j, i, y, x
            arcs[i] |= 1 << j
            arcs[x] |= 1 << y
        dp = [[0] * n for _ in range(1 << n)]
        for i in range(n):
            dp[1 << i][i] = 1
        for S in range(1, (1 << n) - 1):
            for i, z in enumerate(dp[S]):
                if z:
                    nxt = arcs[i] & ~S
                    while nxt:
                        low = nxt & -nxt
                        dp[S | low][low.bit_length() - 1] += z
                        nxt ^= low
        h = sum(dp[-1])
        if h in tally:
            tally[h] += 1
    return 1 << len(orbits), tally

for n in range(1, 9):
    print(n, check(n))
```
The squarefree reduction and the strong-core bound are what turn this small replay into an all-order statement. It does not rely on extrapolating the smaller nested-selector spectrum.
