# The 64-state composite seam in the raw cubic carpet

Complementary to [Kaczynski's all-depth fused K2,3 contraction](https://github.com/eliottcassidy2000/math/commit/f6ecb532f70719fdedd7d2a9e10ca496fe09b9f1) and [even-shore transfer](https://github.com/eliottcassidy2000/math/commit/6b15da3db572774769ef2f2007fede23cfd14c6d). Here the alternative quotient groups physical labels by their coprime component, producing exactly 2^d states where d is the {2,3}-smooth part of the resonance depth. In particular d=6 is literally the 64-state binary seam, not merely an equal numeral.

At R=3k, write k=d m, d=2^a3^b, gcd(m,6)=1. Use the mask metagraph with k vertices representing bins j mod k, one edge per ell∈Z/k from 3ell to 2ell (mod k). The edge variable is the physical chirality bit at position 3ell; all bits not divisible by3 are local leaves. At node j compute the integer local weight W=32 rho from the binomial theorem:
```
active pairs 0: W=32 (any middle)
active pairs 1: W=32 or28 (middle absent or present)
active pairs 2: W=30 or24 (middle absent or present).
```
The distinct raw-moment count is 2^-2k times the full sum-product contraction of these weights over all k shared bits and 2k local leaves. This follows directly from the previous exact per-pattern ratio, since 2^(3k)/32^k=2^-2k.

**CRT layers.** Reduce the physical node labels modulo m. Every layer has d vertices. Every edge from layer t goes to the unique successor 2·3^(-1)t mod m. Exactly d distinct edges connect each consecutive pair of layers: their ell labels have fixed residue modulo m. Hence the interlayer boundary is a named element of {0,1}^d. In a layer, with incoming and outgoing d-bit configurations fixed, sum its local leaf bits, multiply its d local tensors, and obtain a transfer entry. There is no hidden mixing between different cycles of the layer permutation. Reading each cycle by the trace of the product of its 2^d by 2^d matrices gives the **exact all-depth count** after dividing by 2^(2k). For fixed smooth part d, complexity O(m d 4^d + m 8^d) elementary arithmetic operations, with huge integer costs separate. A one-layer cycle needs only diagonal entries, i.e. O(d 2^d), since all edge labels must coincide at the seam. One can take the better of this bound, the parity-stripped functional graph algorithm, and Kaczynski's iterated 6-fusion (especially when d is large and unbalanced).

## Verified examples

For d=6, the physical boundary has exactly 6 binary variables, hence 64 states, the same combinatorial state capacity as the six arcs of a 4-vertex tournament and the user's 64-tiling size-five shadow. This is an identification of binary index sets, not a canonical equality of the underlying transition graphs.

Exact integer direct construction and matrix contraction:
```
k=6, R=18, d=6, m=1:
63191384064
k=12, R=36, d=12, m=1 (4096-state single cycle):
3919540948427184537600
k=30, R=90, d=6, m=5:
935291819284683909048209258162882104255427662382628864
k=42, R=126, d=6, m=7:
3597043944770930551427283652698966678794168837740024516596990748489873883136
```
k6 and k30 independently match the even-shore compiler, providing a cross-check of the physical edge ordering (incoming ell labels and outgoing ell labels are globally indexed, not randomly identified).

Roots:
- [64 tiling and weighted Sudoku shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): the 2^6 bank here is the six physically retained interlayer bits.
- [Cubic Schur kernel tiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-character-schur-kernel-tiles.md): composite block vs scalar factor, here CRT components separate cycle traces exactly.
- [27/125 affine lift and octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): distinction between capacity and actual topology.
- [Shannon's prime-support conductor metagraph](https://github.com/eliottcassidy2000/math/commit/9a626c167120771e79887644a143903bca84dd7b): coprime parts may be split only after retaining genuine shared-conductor register; here the smooth part stays inside the boundary.

This produces a rigorous CRT contraction on every resonant depth with an explicit seam width. The smallest seam width possible over all contractions, and a transfer recurrence in growing smooth d, remain open; full A000568 is not claimed.
