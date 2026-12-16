# Exact digit budget for uniform marked folds

Fix depth n≥2. The comparisons are given, but the interval menu must work for every strict comparison sector. Each interval is read at a chosen binary precision, and its price is the number of bits read. The goal is the apex modulo 2^h. **For h≥2 the optimal total cost is**
```
(h−2)(n+1) + n + 2^(popcount(n+1)−1).
```
For h=1 it is just the last term. This is a noiseless readout theorem for arbitrary positive integer tapes, not a height bound on the primes.

## The three connectivity levels nest

Let G_j have an edge for every interval read at precision at least j bits. The total cost is ∑_(j=1)^h |E(G_j)|. For each j the target charges must sum to zero on every component of G_j, modulo 2^(h−j+1). Necessity: shift one component of prefix values by 2^(j−1); this is invisible to all readings. Sufficiency: for two indistinguishable candidate prefix vectors, reduce their difference modulo two. It is constant on the G_1 components. Subtract the corresponding component lifts (which leave all readings unchanged) and divide by two. Repeat on G_2 and the remaining higher graphs. This expresses the ambiguity as the sum of shifts just tested. The anchored prefix is zero; total charge sum zero handles its component. Fixed residue witnesses can be placed inside any given strict positive sector by the [large dilation argument](https://github.com/eliottcassidy2000/math/blob/117112e27118d781f8784a16b3bf500821904f71/research/gilbreath-uniform-marked-mod-four-all-depths-extreme-basis.md).

Apply the [all-depth uniform classification](https://github.com/eliottcassidy2000/math/blob/117112e27118d781f8784a16b3bf500821904f71/research/gilbreath-uniform-marked-mod-four-all-depths-extreme-basis.md) at each level:
- At j≤h−2, every comparison sector together requires full connectivity, costing at least n+1 edges.
- At j=h−1, each parity class must be internally connected, costing at least n edges.
- At j=h, the single Lucas charge word is (1+X)^(n+1). It has L=2^popcount(n+1) nonzero sites. Each component must carry an even number of charged sites, so at least L/2 edges are needed.

The nontrivial part is attaining the three lower bounds *simultaneously*. If n+1 is even, every nonzero Lucas charge lies on an even address. If n+1 is odd, exactly half lie in each parity class, and both halves are even because the odd integer n+1≥3 has at least two set bits. Thus pair charged endpoints wholly within each parity class to make G_h, with exactly L/2 disjoint edges. Extend that matching to a spanning tree in each parity class, making G_(h−1). Add one cross-parity edge to make a spanning tree for every lower level. Reading each edge at the last level where it is present realizes the displayed price.

This differs from simply charging every interval at full precision. For example, at depth 64 and modulus eight the exact cost is 65+64+2=131 bits: 65 low-digit reports, of which 64 get a second digit and just two get a third. It is a single menu across all comparison sectors, not an adaptive menu chosen after reading the comparison signs.
