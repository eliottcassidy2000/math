# Exact repair filtration for the 61 minimum span-200 fences

Starting with the [complete CRT census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), let d be the number of prime residues on which two starting classes disagree. The connected components at every change in the maximum allowed repair size are:
```
2:  1,1,3,4,10,18,24
3:  1,1,7,10,18,24
4:  1,1,7,24,28
6:  1,1,7,52
8:  1,1,59
10: 1,60
13: 61
```
No changes occur in the omitted radii. Thus the minimum total reconfiguration cost of a spanning tree is 152 prime-residue changes. Kruskal spends 54 edges of size two and one edge each of sizes 3,4,6,8,10,13. This is a tree cost, not a Hamilton walk cost.

The final isolated CRT start is `313172852388639040298610617`. It has exactly six nearest neighbors, all at distance 13, and **all six change the same set of primes**:
```
7,11,13,17,19,23,37,47,53,59,61,67,71.
```
The six possible target classes agree with the isolated one at the other seven primes. Hence the cheapest way to attach the isolated fence is not just fixed in size; its entire named set of edits is forced. This is a concrete instance of the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): a coarse radius says when the final merge happens, but the named cut says which registers must actually move.

## Replay

Use the linked census arrays A (residue vectors), D (Hamming distances), P (primes), and X (CRT starts). For r=2,…,13, sort `components(r).map(c=>c.length)`. The difference between consecutive component counts is the number of radius-r edges in any Kruskal tree; the sum of radius times that difference is 152. For the singleton index u at r=12, scan all j with D[u][j]===13, and for each return `P.filter((p,k)=>A[u][k]!==A[j][k])`. There are six outputs and the prime lists coincide. The r=2 neighborhood of the original fence has exact distance profile 1,5,8,4 in its own two-edit graph. None of this verifies the eleven protected forms as prime at any of the CRT starts.