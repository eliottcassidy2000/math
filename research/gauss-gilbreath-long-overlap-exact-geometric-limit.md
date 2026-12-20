# Long aligned overlaps: the exact mixture limit and a deterministic separation

[Neményi's distance-layer bound](https://github.com/eliottcassidy2000/math/blob/f8042be6d24b6d350f45526b1876589c3ff65c81/research/nemenyi-gilbreath-zero-entrance-distance-boundary-limit.md) gives limiting TV ≥(1−e^(−τ))/2 at q=e^(−τ/L). A directed reachability cut doubles that bound and gives the exact limit. This works for every marked entrance, not only all zeros.

Fix the block alphabet size A≥2. An aligned shared vertex has L blocks, one transition appends one block, and the edge window has L+1 blocks. Let U be the uniform edge law; let P be a discounted mixture of walks sharing the same marked entrance a. For any 1≤K≤L, the first L−K+1 edges, considered across *all* walks from a, are supported on a set of U-mass at most
```
Σ_(j=0)^(L−K) A^(−(L−j)) ≤ A^(−K)/(1−1/A).
```
At time j≤L−K the first L−j blocks of the edge are still the prescribed suffix of the entrance. The early geometric mass is 1−q^(L−K+1), so this proves the lower bound obtained by subtracting the displayed U-mass. For the upper bound, choose each newly appended block independently and uniformly. At every time j≥L the edge is exactly uniform, hence TV(P,U)≤1−q^L. Taking K=⌊√L⌋ yields
```
inf_mixtures TV(P,U) → 1−e^(−τ)    when q=e^(−τ/L), τ>0 fixed.
```

A *single tape* is much farther away on this scale. Its first L² edges use at most L² distinct words, whose U-mass is at most L²/A^(L+1), while they carry mass ≥1−q^(L²). Thus the infimum over single tapes tends to 1. The gap between single tapes and mixtures therefore stays asymptotically e^(−τ), despite q→1. The fixed-graph near-flat attainment theorem is not uniform as overlap width grows.

This compares the directed reachable set, the unmarked uniform target, and the actual single-tape support. The single-tape lower bound applies to any prime tape within this representation; the realizing mixture uses arbitrary appended blocks and is not an assertion about primes.
