# A planned missing coordinate versus an unexpected erasure

**Status: exact finite certificate for the published 1440-menu witness.** Read five of the six original phase coordinates with one announced erasure among those five. A separately stored, trusted checksum is produced before a planned omitted prime is chosen from a known menu. The decoder knows the omission and the erasure. The alphabet costs are:

| Allowed planned omission | Minimum checksum symbols |
|---|---:|
| One or two primes from {23,29,31,41} | 6 |
| Three or four primes from {23,29,31,41} | 8 |
| A single fixed prime 19 or 43 | 8 |

Thus a checksum prepared for either of two preferred omissions can still be ternary-plus-binary; adding any third costs eight symbols. No one-bit or two-bit checksum works on any five-prime choice. This is different from one erasure on six phase coordinates (three symbols), or the previously classified two erasures at unrestricted coordinates (eleven symbols). A trusted checksum is essential to this model: we do not let its own stored symbol disappear.

## Union before coloring

With omitted prime d, two words collide exactly when some pair of successful vectors differ in at most one of the other five positions. The relevant graph for a menu is the union of the graphs for its omissions. A coloring avoids all collisions even though the decoder still knows which omission was chosen. Optimizing each member separately does not certify this union. Every admissible triple here has clique number at least six; the lower bound eight instead comes from the complete seven-color test below.

The [six-coordinate source](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md) gives the 152 successful vectors from the independent menus. The [one-erasure prefix proof](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) gives the original triangle-plus-matching decomposition. Here are independently checkable clique and coloring receipts (coordinates are positions in the prime tuple, zero-indexed). For triples, fix distinct colors on one six-clique, and use all consistent existing colors plus one unused color. This is exhaustive up to renaming; neither a timeout nor a solver's UNSAT claim is needed.

```python
from itertools import product, combinations
P=(13,19,23,29,31,41,43)
D=((2,6,10),(5,6,9,12),(16,19),(15,18),(4,7),(2,5,30),(11,14,30,36,39))
Q=list(product(*D))
M=[]
for w in range(128):
    T={1155*j for j in range(8)}|{8661}
    H=[]
    for j in range(7):
        a=1155*j+576
        x,y=(a+3,a) if (w>>j)&1 else (a,a+3)
        H.append(x); T.add(y)
    M.append([q for q in Q if
              all(all(t%p!=r for t in T) for p,r in zip(P,q)) and
              all(any(h%p==r for p,r in zip(P,q)) for h in H)])
assert sorted(map(len,M))==[1]*104+[2]*24
E=[set() for d in P]
for a,b in combinations(range(128),2):
    for q,r in product(M[a],M[b]):
        J={i for i in range(1,7) if q[i]!=r[i]}
        for d in range(1,7):
            if len(J-{d})<=1:
                E[d].add((a,b))
def union(ds):
    return set.union(*(E[d] for d in ds))
def clique(U,C):
    return all(tuple(sorted(e)) in U for e in combinations(C,2))
def witness(ds,C,W):
    U=union(ds)
    assert len(W)==128 and len(set(W))==len(C) and clique(U,C)
    assert all(W[a]!=W[b] for a,b in U)
def has_color(U,C,k):
    assert clique(U,C)
    N=[[] for _ in range(128)]
    for a,b in U:
        N[a].append(b); N[b].append(a)
    W=[-1]*128
    for j,a in enumerate(C): W[a]=j
    def dfs(left,m):
        if not left: return True
        best=None
        for a in left:
            used={W[b] for b in N[a] if W[b]>=0}
            if len(used)==k: return False
            key=(len(used),len(N[a]),-a)
            if best is None or key>best[0]: best=(key,a,used)
        _,a,used=best
        for j in range(min(k,m+1)):
            if j in used: continue
            W[a]=j
            if dfs(left-{a},max(m,j+1)): return True
        W[a]=-1
        return False
    return dfs(set(range(128))-set(C),len(C))

witness([2,3],[127,125,123,121,93,89],"30012123123203100310123221233001430452152551344034402551521543040310123221233001300121231232031034402551521543044304521525513440")
witness([2,4],[127,125,119,117,93,85],"10010110322323320110100123323223410414405325355214404104355253252332322301101001322323321001011035525325144041045325355241041440")
witness([3,4],[127,125,123,121,93,89],"20013123021013320210133220013123420453152440355124403551420453151332021031232001312320011332021035512440531542045315420435512440")
witness([2,5],[127,125,119,117,93,85],"21013023543212103023210112100332321051240543430551243450430515423023210112100432210130230332121051243250430515433450512415424305")
witness([3,5],[127,125,123,121,93,89],"12015423303221103032211012010323312005435214430552144305345025413032211012010423120103233032211052144305315025433450254152144305")
witness([4,5],[127,125,93,63,61,29],"21013023302321013023210121013023321051245124321051243450345051245432121012105432121003320332121005434305430505434305154215424305")
witness([1],[111,109,77,127,125,93,95,79],"30365125415430361247033605361247512424303250512423051742172323054154300650376442053612472345051632505124613220511723233504163723")
witness([6],[127,125,111,109,93,77,95,79],"10160130013010160127135213520127425324352435425334652647264734650130101510150130135201270127135224354356435624352647325432542647")
assert not has_color(union([2,3,4]),[127,125,123,121,93,89],7)
assert not has_color(union([2,3,5]),[127,125,123,121,93,89],7)
assert not has_color(union([2,4,5]),[127,125,119,117,93,85],7)
assert not has_color(union([3,4,5]),[127,125,123,121,93,89],7)
W="02013723643515674342607551167204451360543127720612065427673403155154461673702042276715300623345127601372064554313051764345722160"
assert len(W)==128 and len(set(W))==8
assert all(W[a]!=W[b] for a,b in union([2,3,4,5]))
```

## Interpretation

The [pants gluing register](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/pants_boundary_holonomy_20261011b.md) suggests the distinction: the decoder has the named seam, but the encoder must commit before the seam is selected. The [Ferrers routed observer](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) instead changes which strip is consulted once a mark is known. This certificate prices the difference between those orders of operation. The union graph also gives a tournament-like obstruction: pairwise compatibility of preferred omission choices does not extend to triple compatibility. None of the numbers proves that any synthetic switch shape occurs in consecutive primes.
