# The first full-wheel 42-edge rainbow guard cycle has span 1103

The balanced-palette lower bound of 1103 from the [30–38 extension](https://github.com/eliottcassidy2000/math/blob/ba586847dc18738e22babdd6ad8a8f5ee274d80b/research/gilbreath-full-wheel-rainbow-cycle-spans-30-34-38.md) is attained at 42 edges. A placement read as a cyclic list of odd-slot coordinates is

```
0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,
96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,
48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091
```

All 42 consecutive absolute differences, including the last back to zero, are distinct primes in (1103/2,1103]. Each named pair is the entire residue class of its first endpoint modulo its own length within the window (any three sites in that class would span at least twice that length). This allows other collisions in *other* residue classes; it is not an induced-graph or globally unique-difference claim. The first missing residues in order for primes 3,5,7,11,13,17,19,23,29,31,37,41 are 1, 2, 1, 9, 3, 4, 7, 8, 22, 4, 1, 1. Larger primes miss a residue by cardinality. In particular 23 has only one available missing class, namely 8, so the small-wheel witness alone does not certify this chart.

## Two independent checks

The p=3 wheel forces one shore per residue class: edges cross the midpoint and only two residue classes are occupied; across every edge its endpoints have different residue since the large guard prime is not 3. Parity likewise fixes one parity on each shore. Thus all lengths lie in one reduced class mod 6, and the alternating sets have equal sums. If a configuration had span <1103, its own maximum length would be prime <1103 and all lengths would still exceed half that maximum. The exhaustive subset-sum test below rejects all of them without checking sharps by numerical optimization.

For placement, normalize an edge deficit to (1103−q)/6. Anchor the maximum edge at (0,1103), choose a balanced split with 0 on the first shore of deficits, and traverse with x'=b−y, y'=a−x. Retain only distinct nonnegative x and y and chosen missing residues mod 5,7,11 during the search. The last step must close, and the finished vertex word is tested at all primes ≤42. Search order is not part of the proof.

```python
from itertools import combinations
from math import isqrt

M,N=1103,42
V=(0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091)
P=[p for p in range(2,M+1) if all(p%d for d in range(2,isqrt(p)+1))]
assert len(V)==len(set(V))==N and min(V)==0 and max(V)==M
D=[abs(x-y) for x,y in zip(V,V[1:]+V[:1])]
assert len(set(D))==N and all(q in P and 2*q>M for q in D)
assert all(len({x%p for x in V})<p for p in P if 3<=p<=N)
assert set(range(23))-{x%23 for x in V} == {8}

def balanced(U):
    s=sum(U)
    if (s-N*(U[0]%6))%12: return False
    dp=[1]+[0]*(N//2)
    for i,q in enumerate(U):
        for j in range(min(i+1,N//2),0,-1):
            dp[j]|=dp[j-1]<<q
    return bool((dp[-1]>>(s//2))&1)

def at(H):
    return any(balanced(U) for r in (1,5)
               for U in combinations([q for q in P if 2*q>H>=q and q%6==r],N))
assert not any(at(H) for H in P if H<M)
assert at(M)
```

## Archive cross-checks

- [Common cuboid dissection](https://github.com/eliottcassidy2000/math/commit/4faf962d77b22751d14e3ad549287dec8270bf9d): equal quantities are a first filter; the pieces must fit on the same marked geometry.
- [Pell reflection readout](https://github.com/eliottcassidy2000/math/commit/ed2bca288b2be22e970054c29a30d5e37f955153): a modular order test can lose the phase; here one feasible small-wheel mask does not prove full-wheel compatibility.
- [Petersen calibration runs](https://github.com/eliottcassidy2000/math/commit/11031d95c95e9caeeb3c2359a41b25ef66a298ac): the order of an otherwise identical collection can matter; balanced prime halves retain the sum but lose the partial-sum path.

This is a sharp modular guard span, not a consecutive-prime witness or a proof of Gilbreath.
