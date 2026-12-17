# Petersen relative pentagons: a sharp full repair in 15 short paths

**Theorem.** Given trusted *differences* of all Petersen pentagon perimeters, the full hidden phase over Q/Z (and uniformly over all additive coefficient groups) can be repaired under one arbitrary error using twelve two-edge paths and three three-edge paths. Fifteen supplemental reads and 33 traversed edges are both optimal among banks of these lengths. No single flag is read. The theorem includes all five relative color directions, not only a common offset plus a half-cut.

## Why the doubled flag colors are the right first step

Use the [integral Petersen perimeter classification](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md). With an edge colored by the symbol omitted by its two duads, the pentagon lattice has primitive saturation S (five equal color totals) and S/L≅(C₂)^5. Thus twice the difference of any two flags of the same color belongs to L. Its total coefficient on all flags is zero; every pentagon row has total five, so its pentagon coefficients must sum to zero. It therefore belongs to the *relative* lattice. Any assignment invisible to relative perimeters has doubled flag values constant on each color, say d_i. This argument does not divide by two.

Suppose a difference is visible on at most two supplemental paths; delete those paths. Among the remaining two-edge paths the graph of color pairs includes K5 minus at most two edges. It is connected and has an odd cycle. Their doubled zero readings give d_i+d_j=0, forcing all the d_i equal to one element d with 2d=0. Crucially this does **not** force d=0 over Q/Z yet. A surviving three-edge path has doubled reading 3d=d, so it does. The original assignment is now binary. All its pentagon sums are equal. If the common bit is zero, the assignment is a cut; if one, subtract the all-one flag assignment (pentagons have odd length), leaving a cut. This is exactly the residual sector described by the [signed-offset screen](https://github.com/eliottcassidy2000/abstract-structures/blob/42f10ad50f3def37035f23c50acee7a5fa3009bf/concepts/exact-vs-noisy-traces/nonbipartite-perimeter-offset-frustration-screen.md). With the certified endpoint and signed distances below, neither a nonzero cut nor a half-offset plus cut can be visible on at most two paths.

## Realization and exact certificate

Number two-subsets of {0,1,2,3,4} lexicographically, starting at 0, and join disjoint duads in the actual graph. Begin with the earlier [two-edge Petersen bank](https://github.com/eliottcassidy2000/math/blob/160dbd9a972a170bd91265fa9a580f3dc66b4ac9/research/ramanujan-open-path-repair-projective-plane-and-petersen.md). Replace routes 1, 5 and 13 (zero-based) by the three-edge alternatives below; their endpoints are unchanged. All ten color pairs remain in the even-length bank. The endpoint cycle plus its opposite chords is still cubic and has minimum cut 3: a cut of size at most two would leave a proper circular interval without any crossed opposite chord, which is impossible. The odd-length marks have signed cut distance 3. This last check is a tiny full census on 512 vertex classes; the witness and replay follow.

```python
from itertools import combinations
V = list(map(set, combinations(range(5), 2)))
P = [[0,9,4],[4,3,5,8],[8,5,1],[1,6,2],[2,4,3],[3,4,2,6],[6,1,9],[9,0,7],[7,3,5],[5,8,0],[0,7,3],[4,2,6],[8,0,9],[1,5,3,7],[2,8,5]]
assert len({tuple(sorted((p[0], p[-1]))) for p in P}) == 15
def colors(p):
    assert len(set(p)) == len(p)
    ans = []
    for a, b in zip(p,p[1:]):
        assert not (V[a] & V[b])
        ans.append(next(iter(set(range(5)) - (V[a] | V[b]))))
    return tuple(sorted(ans))
assert set(map(colors, (p for p in P if len(p) == 3))) == set(combinations(range(5),2))
def cut(s,p):
    return ((s >> p[0]) ^ (s >> p[-1])) & 1
assert min(sum(cut(s,p) for p in P) for s in range(1,512)) == 3
assert min(sum(cut(s,p) ^ ((len(p)-1)&1) for p in P) for s in range(512)) == 3
```

Every singleton binary cut needs at least three incident supplemental endpoints, so at least 15 paths are required. The pure half-offset is itself a valid nonzero relative phase (all pentagon sums equal to it), and it changes only odd path reports. At least three length-three paths are necessary; thus traversing at least 2·15+3=33 edges is unavoidable. The construction meets both bounds. For trusted absolute *sums* the pure half-offset was not invisible; that is why an all-length-two universal bank worked before. For exact real values the binary lower bound is not imposed, which is a different model.

The same data show precisely where the prime analogy stops: doubling and then calibrating the named color incidence is a finite compatibility statement; it does not create the missing rooted Liouville cancellation.
