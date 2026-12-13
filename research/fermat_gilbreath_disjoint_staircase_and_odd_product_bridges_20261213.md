# Two staircases: a disjoint-cover obstruction and the odd-product bridge law

The owner's sketch asks whether orange cells can be covered by disjoint full-input triangles without touching the outer boundary. Here is an exact test on the infinite object, finite obstructions on the actual primes, and a separate color that tracks an identifiable lost bit. The [existing slope and turn audit](https://github.com/eliottcassidy2000/math/commit/5a134146f325553c2c150c6b02e45236ee1e2a34) is about orange cells themselves, not whether the union of cones can be enlarged to a disjoint cover.

## 1. One layer of disjoint full-input tiles is already impossible

Write a cell as (x,t) and identify it with its closed input interval [x,x+t] on the normalized top gap row. A full-input tile with base [a,b] contains precisely the intervals contained in [a,b], even if the tile's apex is not orange. Two tiles intersect exactly when their bases intersect. For a slope s>0 the tile lies in x≥s t iff a≥s(b−a), the test at its apex. For boundary avoidance use strict inequality.

Connect orange input intervals when they share an index. Every such edge forces both intervals into the same tile if tiles are disjoint. For each component take the union interval [L,R]; the component hulls are pairwise disjoint because each connected union of intervals is itself an interval. Thus the unique smallest candidate cover in one layer consists of these hulls. It is feasible iff every hull is finite and passes the apex test. This characterization applies to the infinite array, not just cropping a picture. Any failed hull has a finite obstruction: take an overlap chain from its leftmost interval far enough to the right. No later arithmetic or later crop can undo that chain.

The marked cells (21,7) and (24,8) give intervals [21,28] and [24,32]. Their own apices obey the weak triple boundary. Together they force [21,32], whose apex (21,11) violates it. In fact the first weak triple-boundary conflict already appears in the first 30 half-gaps (odd primes from 3 through 131), from [21,28] and [22,29]. The strict unit version first fails on 171 half-gaps (through 1031); even the weak unit version fails on 172 (through 1033). A short overlapping chain for the latter is
```
[85,89], [88,93], [93,95], [95,97], [96,109], [109,115],
[113,119], [118,129], [129,135], [135,146], [144,154],
[154,161], [160,168], [168,171].
```
All its cells satisfy the unit bound individually. The forced apex (85,86) does not. This refutes the stronger *cover format*, not Gilbreath or the cellwise wedge.

For k distinct geometric layers, put disjointness within each layer, but keep the overlaps as explicit interfaces across layers. For positive slope, every fixed orange interval has finitely many candidate enclosing tiles: there are finitely many left endpoints 0≤a≤x, and b≤a+a/s. Assign one tile and layer to each orange cell, with equal tiles allowed and distinct intersecting tiles forbidden in the same layer. The resulting finite-branching tree has an infinite branch exactly when every finite input prefix admits such an assignment. Even this relaxation needs arithmetic: in the abstract family consisting of intervals [a,a+floor(a/s)], no two can lie in one admissible tile, because their two right endpoints strictly increase while the earlier left endpoint bounds the farthest possible reach. All intervals with a between j and j+floor(j/s) meet the last point of the first interval in that block. Arbitrarily many layers are required despite every interval itself obeying the weak slope. This is an abstract interval family, not asserted to be a prime height pattern.

## 2. A color with an exact horizon: diagonal squares and odd-product bridges

Start with the [signed one-eighth multiplication wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md): centered absolute representatives sort to a table address, but reflection has a separate sign. In the [marked Collatz table](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/collatz_odd_table_weighted_inverse_20261130/README.md) the halving exponent is separate from the doubling-orbit row. Keep the analogous distinction here, not an identification of the two maps.

For an odd prime p store a top diagonal color q_i=g_i² mod p. On nonzero sites q_i determines g_i up to a sign. A product color J_ij=g_i g_j mod p fixes the relative sign of two nonzero endpoints and costs one bit once their q values are known. The wedge supplies its magnitude/pair of signed residues. At a gate,
```
|a−b|² = a²+b²−2ab.
```
The sign of the real comparison is not needed for that square, but it is needed when propagating integer linear forms to later rows. Store the entire comparison tape as a separate mark, choosing either orientation at equality. With those marks fixed, each output is a linear combination of its input interval. Its two endpoint coefficients are always ±1 because each endpoint reaches the cell along just one outer path.

**Horizon law.** Given the comparison tape, the squares at the top and the neighboring products, the least number of extra independent bits needed to determine *all* cell squares through depth D is exactly the number of consecutive nonzero top-site pairs with distances in [2,D]. For infinite tapes this means a minimal bridge set and its corresponding finite-window lower bounds.

Sufficiency: record the product of consecutive nonzeros whenever their distance is at most D (nearest neighbors are already recorded). In any cone of depth at most D, the nonzero top entries form a consecutive segment of this nonzero list. The products along that segment recover their signs up to a common flip, which does not change the square of the output linear form.

Necessity: put the two endpoints of a consecutive nonzero pair at the ends of its own cone. All other input residues in that cone are zero. Its apex square determines their product, since the cross coefficient is ±2 and hence a unit. These required relative signs, on edges of a path, are mutually independent once the nearest products are given. Thus moving to a different bank of binary reports cannot beat the bit count. This necessity is not merely an artifact of inconsistent comparison signs: for any residue tape r_i in [0,p−1], the integer tape g_i=p·3^i+r_i has the same strictly increasing comparison direction at every depth. In the signed forward-difference chart the background adjacent difference at depth t is p·2^(t+1)3^i, which dominates the perturbation bound (p−1)·2^(t+1). It therefore realizes every sign assignment with the same comparison tape. This lift does not represent consecutive primes.

**Actual lost bit.** The consecutive prime blocks (137,139,149,151) and (401,409,419,421) give half-gaps (1,5,1) and (4,5,1). Modulo 5 their top squares, nearest products, and first comparison signs agree. At depth two their apices are 0 and 3 (binary versus orange). The missing endpoint product is 1 in the first block and 4 in the second. So a zero in an odd residue table really can break a prime-array interface.

For squarefree odd modulus the law applies one prime factor at a time. A single composite square color cannot replace this split: inputs 3,5 modulo 15 have a sum and difference with equal squares but different signed residue classes. Do not infer integer height from modular squares without a height/separation bound.

The [closed knight tour probe proof](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) has precisely the same flip ambiguity: one independent flip on each connected component of retained edge probes. Here zeros delete the incident products, and the long bridge replaces a cut in the tour. These are arithmetic interfaces between separate tiles, not permission for their interiors to overlap in one geometric layer.

## 3. Square-sum ports are a separate, testable register

In the graph on [1,N] with adjacent distinct labels summing to a square, sizes 15,16,17 have a literal extension chain. At 15 the path is
```
8,1,15,10,6,3,13,12,4,5,11,14,2,7,9.
```
Appending 16 at 9 gives the edge of sum 25; prepending 17 at 8 gives another. The resulting order-17 path cannot be enlarged to order 23 just by keeping an unbroken spine: in the best order-23 path only 11 of its 16 old edges survive. Here the label 23 has exactly two ports, 2 and 13 (sums 25 and 36). At order 21 or 24 there is no Hamilton path; 18 is forced as a starting end at all three sizes. The pairs (21,7),(24,8) in the sketch are depth addresses, not edges of these graphs. In particular 21+7=28 and 24+8=32 are not squares. This separates the shared *port bookkeeping* from a numerical identity.

## Exact small replay

```python
from math import isqrt
def prime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
P=[i for i in range(3,1034,2) if prime(i)]
G=[(b-a)//2 for a,b in zip(P,P[1:])]
def cut(a): return [abs(x-y) for x,y in zip(a,a[1:])]
def colored(a):
    Y=[]; t=0
    while a:
        Y.extend((i,i+t) for i,v in enumerate(a) if v>=2)
        a=cut(a); t+=1
    return sorted(Y)
def hulls(Y):
    H=[]
    for a,b in Y:
        if H and a<=H[-1][1]: H[-1]=(H[-1][0],max(b,H[-1][1]))
        else: H.append((a,b))
    return H
def fail(n,s,strict):
    return any(a<s*(b-a)+strict for a,b in hulls(colored(G[:n])))
assert [next(n for n in range(1,len(G)+1) if fail(n,s,t))
        for s,t in [(3,0),(3,1),(1,0),(1,1)]]==[30,29,172,171]
assert (21,28) in colored(G) and (24,32) in colored(G)
assert cut(cut([1,5,1]))==[0] and cut(cut([4,5,1]))==[3]
base=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9]
R=[17]+base+[16]
def link(i,j): return i!=j and isqrt(i+j)**2==i+j
old={tuple(sorted(e)) for e in zip(R,R[1:])}
for n,answer in [(21,[]),(23,[11,11,11]),(24,[])]:
    nbr={i:[j for j in range(1,n+1) if link(i,j)] for i in range(1,n+1)}
    assert nbr[18]==[7]
    def paths(A,U):
        if not U:
            yield A; return
        for v in nbr[A[-1]]:
            if v in U: yield from paths(A+[v],U-{v})
    scores=[sum(tuple(sorted(e)) in old for e in zip(a,a[1:]))
            for a in paths([18],set(nbr)-{18})]
    assert sorted(scores)==answer, (n,scores)
```

The geometric next question is to price a layer cover with named, possibly long interfaces. The arithmetic question is to control which bridges carry which signs on growing *consecutive* prime windows. Neither follows from binary closure, the fixed odd residue statistics, or short Hamiltonian paths.
