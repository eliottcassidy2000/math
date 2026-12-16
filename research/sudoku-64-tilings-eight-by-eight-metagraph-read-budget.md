# The Sudoku column fiber as a size-five tournament tiling

The [Sudoku shadow calculation](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) gives four possibilities per residue: all three distinct, or a triple of one of the three symbols. The [paired Hamilton-spine convention](https://github.com/eliottcassidy2000/math/blob/d73bdc1eb898bdd1d58268a2f3a7ad9aa0aeb431/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md) gives six chord bits. Use the three ordered pairs
`(13,14), (15,24), (35,25)`. Within each residue put the clean case at 00 and choose one common ordering of the three quotient digits to label 01, 10, 11. This is a marked dictionary, not an assertion that Sudoku symbol changes are single physical arc flips.

## The old two-triangle square and the new 8 by 8 square

Freeze the directed path 1→2→3→4→5. Running across the first chord of each pair gives a row word u in {0,1}³, and across the second gives a column word v. The 64 cells therefore are the 64 individual marked tilings. A binary function on their addresses is an 8 by 8 binary matrix. This differs from the old 4 by 4 *two-tiling* matrix: its two strict triangles store two such addresses, with 4096 address pairs at a fixed diagonal. An arbitrary function of the 64 cells need not come from a tournament matrix identity. Reversal of the spine followed by converse swaps the first and third coordinate on both u and v and fixes the middle coordinate. That is exactly a swap of the corresponding Sudoku residue factors under the chosen code.

The mod-27 quadratic repair per residue is exactly the OR of its two bits, after dividing the clean-vs-defective difference by 9 and normalizing over F3. Thus the full defect support is u OR v; 0 is the single clean cell. The entrywise containment mask (u OR v) ≤ m is a rank-one outer product of two identical subset indicators. This gives an exact subset-sum method for obtaining defect-support buckets from any 8 by 8 class-indicator matrix: count squares [0,m] × [0,m], then apply Boolean Möbius inversion. This concerns one column; the nine physical band marks of the board are a different system.

## What survives the ten-node merge

The ten converse-merged tournament buckets have respectively `1,2,4,4,4,4,1,2,4,2` distinct defect supports, in the canonical-key order used by the replay below (insertion order as masks run 0 to 63). Thus two node-aware binary reads suffice and are necessary for the support, but zero extra bits suffice for validity alone: 00,00,00 is precisely the transitive bucket. No factor interpretation based on a partition of the six chord bits into three pairs, and any choice of the clean anchor, lowers the worst support multiplicity below four (15 partitions × 64 anchors). The displayed partition attains four while preserving reflection, and it requires no adjustment to the all-forward anchor.

A single parity bank independent of metagraph node needs **five** binary reports, not two. The nonzero directions safe to omit are exactly `1,2,16,22,32,41` in the raw mask order 13,14,15,24,25,35 (least significant first). A direction is safe if every same-bucket pair differing by that direction has equal defect support. The XOR of any two different members of the safe list lies outside the list. Hence a linear kernel of dimension at least two is impossible. Dropping raw mask bit 1 or 32 (among the six safe single directions) gives five reads. Parities are of the named tiling bits, not physical modular Sudoku moment reports.

## Exact replay (Python 3)

```python
from itertools import permutations, combinations

V = range(1, 6)
E = list(combinations(V, 2))
C = [(a,b) for a,b in E if b-a > 1]
P = list(permutations(V))
I = dict(zip(C, range(6)))
def arc(x,a,b):
    if a>b:
        return 1-arc(x,b,a)
    return 1 if b-a==1 else 1-((x>>I[a,b])&1)
def key(x):
    return min(sum((arc(x,p[a-1],p[b-1])^c)<<k
                   for k,(a,b) in enumerate(E))
               for p in P for c in (0,1))
K = [key(x) for x in range(64)]
assert sorted(K.count(k) for k in set(K)) == [1,1,2,3,5,9,9,10,11,13]
def pairings(q):
    if not q:
        yield ()
    else:
        for j in range(1,len(q)):
            for rest in pairings(q[1:j]+q[j+1:]):
                yield ((q[0],q[j]),)+rest
def support(x,m):
    return sum(bool(x & ((1<<i)|(1<<j)))<<k
               for k,(i,j) in enumerate(m))
def buckets(m,a):
    return {k:{support(x^a,m) for x in range(64) if K[x]==k}
            for k in dict.fromkeys(K)}
m = ((0,1),(2,3),(5,4))
B = buckets(m,0)
assert list(map(len,B.values())) == [1,2,4,4,4,4,1,2,4,2]
assert min(max(map(len,buckets(g,a).values()))
           for g in pairings(tuple(range(6))) for a in range(64)) == 4
D = {x^y for x,y in combinations(range(64),2)
     if K[x]==K[y] and support(x,m)!=support(y,m)}
S = set(range(1,64))-D
assert S == {1,2,16,22,32,41}
assert all(a^b not in S for a,b in combinations(S,2))
```
