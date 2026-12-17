# The 37-clock's clean bag gauges are exactly the best one-switch gauges

Extend the [quadrilateral sheet calibration](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md). A calibration slip means swapping the two sheet names at one quotient vertex, not permuting the quotient vertices or flipping one independent reported sign.

Count signed location collisions after an adversary may switch zero or one vertex. The exact minimax across all nominal gauges is **26 with cyclic color order and 43 without**. In both cases the unique minimizers modulo global sheet reversal are **70844 and 105457**, the two Frobenius-square fixed gauges.

| Nominal gauge(s) | Color report | Collision counts across 18 one-vertex switches | Max after exactly two switches |
|---|---|---|---:|
| 70844, 105457 | Cyclic | nine at 24, nine at 26 | 64 |
| 70844, 105457 | Bag | nine at 25, nine at 43 | 90 |
| Other six perfect cyclic gauges | Cyclic | three each at 15,22,25,26,34,36 | 69 |

Thus every single switch spoils every previously perfect calibration. Keeping cyclic order lowers the best worst-case number of collisions, but does not change which frames are optimal.

### Unknown-switch decoding is impossible even without the minimax calculation

Each same-color quadrilateral candidate at a known nominal frame has five possible signed words under at most one unknown vertex slip: its native word and the four words flipping the two incident signs at one cycle vertex. The four colors are distinct on every two-candidate fiber. Those five words all have the same parity. Hence candidates of the same lift type each occupy five of the same eight words, and their possibilities intersect in at least two words, for **every** choice of nominal gauge. Opposite cycle parity remains immune. This simple volume argument is independent of the number of collisions produced by a single common physical miscalibration.

### Replay

Use the canonical color-fiber construction in the linked calibration note. Let L be the list of four pairs (m,y) per same-lift color fiber, where current collisions occur iff parity(m & g)=y in all four equations. This is the note's printed data after its size line (252 rows cyclic or 342 unordered). Since the sum of each endpoint mask is even, fix vertex 18 to bit zero. Switching vertex 18 then toggles all seventeen remaining bits. The following pass computes the new quantities:

```python
from collections import Counter
from itertools import combinations
def check(L, mode):
    N=1<<17
    H=[sum(all((g&m).bit_count()%2==y for m,y in row) for row in L)
       for g in range(N)]
    step=[1<<i for i in range(17)]+[N-1]
    W=[max([H[g]]+[H[g^s] for s in step]) for g in range(N)]
    assert min(W)==(26,43)[mode]
    assert [g for g,w in enumerate(W) if w==min(W)]==[70844,105457]
    for g,z in enumerate(H):
        if z: continue
        best=g in (70844,105457)
        expected=({24:9,26:9} if mode==0 else {25:9,43:9}) if best else {
            x:3 for x in (15,22,25,26,34,36)}
        assert Counter(H[g^s] for s in step)==expected
        W2=[H[g^a^b] for a,b in combinations(step,2)]
        assert min(W2)>0
        assert max(W2)==((64,90)[mode] if best else 69)
```

The [rooted K₄ trace code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) motivates separating errors supported on cuts from the parity invariant. The [binary precision profiles](https://github.com/eliottcassidy2000/absolute-shtuka/blob/73b88c9f8a428089445bb20c036b734c8c7e0c2d/sources/project03-binary-five-read-sharp-heterogeneous-precision.md) and [marked support recovery](https://github.com/eliottcassidy2000/math/blob/2cdd5c12c4a3ae197c72744e195b34c15edc4879/research/gilbreath-period37-projective-system-exact-automorphism-group.md) are separate examples where the physically chosen read matters. This is about the auxiliary period-37 clock, not about the actual prime-2 boundary.
