# The 1440 erasure graph splits into a triangle product and a cube

**Proved and finite exact.** Extend [the ternary checksum](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md) and [the optimal mean prefix length 13/8](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md). On the exact six-coordinate phase witness, the confusion graph is the disjoint union
```
(P4 □ Q3 □ K3) ⊔ Q5.
```
Here P4 is a four-vertex path, Qj is the j-dimensional binary cube, and □ is Cartesian graph product. There are exactly **275,318,564,220 optimal checksum partitions up to renaming symbols**, for uniform switch words and one announced erasure with variable binary prefix storage. Of those only 4,201,092 have sizes (48,48,32); the same mean also permits other distributions, as long as a class has size 48. Neither count includes choices of the actual binary encoding of symbols.

## Exact graph factorization

Bits 1 and 5 partition each fiber into three triangle vertices (both bits clear, just 5 set, or both set) and an isolated vertex (just 1 set). All five remaining bits give ordinary cube edges on their labels, except bit 4 on triangle vertices, where its edge occurs iff bit 0 is set. The isolated vertices retain every bit-4 edge. The exact replay below checks this assertion on the original menu rather than inferring it from edge counts. Thus the triangle base is Q3 on bits 2,3,6 times a path on the pairs of bits (0,4), in order (0,0),(1,0),(1,1),(0,1). The two sectors have no connecting edge.

For H=P4 □ Q3, a three-coloring of H □ K3 must give each triangle all three colors. Between neighboring triangles, their color permutations must differ in all three positions, hence by a cyclic permutation of the three colors. Since H is connected, every triangle has the same permutation parity. Fixing parity, the cyclic offset is an ordinary proper three-coloring of H. The triangle product therefore has twice the number of labeled three-colorings of H and contributes 32 occurrences of each color.

On Q5 the maximum independent size is 16; an independent set of size 16 must be an entire bipartition shore. To prove this, count the five edges at each chosen vertex. They exhaust the 80 edges, leaving no edges in its complement. Connectedness gives the unique bipartition up to reversal. Hence attaining the known prefix cost 13/8 requires at least one full shore monochromatic and the other shore arbitrary in the remaining two colors.

Indeed a code with no one-bit codeword costs at least two bits; with one such codeword the expected length is at least 2−pmax, so equality 13/8 requires a class size exactly 48, and all other nonempty classes to have length two. Kraft's inequality then allows at most two other classes, and the triangle forces exactly three. Conversely a coloring with a 48 class attains 13/8. With the 32-per-color triangle base, that means a full shore in Q5. The labeled cube colorings of this kind number 6(2^16−2)+6=393,210: choose a shore and color, assign the other shore two colors nonconstantly, then add the six two-shore monochromatic cases once. For each triangle coloring the choice is independent.

## Transfer replay

The four Q3 slices of H have 114 proper labeled three-colorings each. Two consecutive slices are compatible iff their colors differ at every corresponding vertex. Multiply the compatibility matrix three times into the all-ones vector and sum to get 2,100,546 possibilities. Therefore the labeled optimum count is 2·2,100,546·393,210=1,651,911,385,320. Divide by 3! since all three colors appear. For the special class-size vector (48,48,32), only the six two-shore cube choices work, yielding 2·2,100,546 partitions after division.

```python
from itertools import product
# Exact six-coordinate source menu, same order and switches.
P=(13,19,23,29,31,41,43)
D=((2,6,10),(5,6,9,12),(16,19),(15,18),(4,7),(2,5,30),(11,14,30,36,39))
M=[]
for w in range(128):
    T={1155*j for j in range(8)}|{8661}
    H=[]
    for j in range(7):
        a=1155*j+576
        b=a+3
        x,y=(b,a) if w>>j&1 else (a,b)
        H.append(x); T.add(y)
    M.append([q[1:] for q in product(*D) if
              all(all(t%p!=r for t in T) for p,r in zip(P,q)) and
              all(any(h%p==r for p,r in zip(P,q)) for h in H)])
E={(a,b) for a in range(128) for b in range(a+1,128)
   if any(sum(x!=y for x,y in zip(q,r))==1 for q in M[a] for r in M[b])}
G=set()
for a in range(128):
    for b in range(a+1,128):
        u,v=a&34,b&34
        d=a^b
        if d in (1,4,8,64): G.add((a,b))
        if d==16 and (u==2 or a&1): G.add((a,b))
        if (a&~34)==(b&~34) and u!=2 and v!=2: G.add((a,b))
assert E==G
C=[x for x in product(range(3),repeat=8)
   if all(x[i]!=x[i^j] for i in range(8) for j in (1,2,4))]
assert len(C)==114
G=[[i for i,b in enumerate(C) if all(u!=v for u,v in zip(a,b))]
   for a in C]
z=[1]*len(C)
for _ in range(3):
    z=[sum(z[i] for i in row) for row in G]
assert sum(z)==2100546
assert 2*sum(z)*(2**16-1)==275318564220
```

The separation between the ternary triangle and binary cube is a concrete tournament/metagraph-scale dictionary: the masked pair creates a K3 component, but the unnoticed singleton freedoms survive in a separate Cartesian factor. It is not a universal Gilbreath certificate. For the proposed prime-gap family, the guard and primality requirements remain distinct.
