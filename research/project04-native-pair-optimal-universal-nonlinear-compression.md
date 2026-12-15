# Exact alphabet cost of universal nonlinear pair-histogram compression

The [additive scalar theorem](https://github.com/eliottcassidy2000/math/blob/c807739dfa7facc1881682584e0efb847237afa2/research/project04-native-pair-modular-sums-and-cleanup-pairing.md) preserves worst-case fault distance over an odd modulus. The same alphabet bound is optimal even for **arbitrary deterministic common nonlinear compressors** on pairs. The guarantee here is universal over all singleton/pair banks, not for a single specially chosen graph. Singleton labels are kept injective.

Let A be a depth alphabet of size m≥2. A symmetric table F(a,b) is a universal distance-preserving compressor if and only if both conditions hold:
1. Each row is injective.
2. The collision graph on ordered changes (a,a') with a≠a' is bipartite: join (a,a') and (b,b') whenever F(a,b)=F(a',b'), including possible loops.

**Sufficiency.** Compare two profiles. A singleton detects precisely its changed label. Give unchanged names ternary sign zero and changed names the sign of the bipartition class of their ordered change. By row injectivity an equal pair report cannot have just one changed endpoint. If both changed, an equality is a collision-graph edge, giving opposite signs. Thus every differing ternary sum witnesses a differing compressed report. By the full-histogram signed-distance characterization, the compressed bank has distance at least the full bank's, and as its quotient it cannot have more.

**Necessity.** A row collision makes the bank consisting of one pair and a singleton at the fixed endpoint noninjective, though its histograms recover both names. A loop in the collision graph amounts to F(a,a)=F(a',a'); use all-a versus all-a' profiles on a triangle. Otherwise an odd collision cycle supplies a cyclic list of ordered changes; use them successively as the profiles on an odd cycle of names. All compressed reports agree. Full histograms on that cycle are injective: equality would propagate a nonzero change as swaps of the same two distinct labels, impossible around an odd cycle. So a loop or any odd cycle violates the universal guarantee.

## Sharp alphabet and a small test suite

At least m pair symbols are required by row injectivity. If exactly m are used, each row is a permutation of them. The table is symmetric; hence for each symbol, the number of off-diagonal occurrences is even. Its total number of occurrences is m. If m is even, every symbol therefore occurs an even number of times on the diagonal. But the loop test requires all m diagonal entries different, contradiction. If m is odd, addition modulo m attains m. If m is even, addition modulo m+1 on any m of its labels attains m+1, by the bipartite sign test or the earlier additive proof. The universal minimum is therefore the least odd integer ≥m, without a linearity or group assumption.

The row/diagonal parity obstruction already has a tiny witness suite: the edge with a singleton tests cancellation of a lone change, and the three-cycle tests duplicate diagonal symbols. The full collision graph, rather than just these two tests, is needed to certify a general larger compressor. This concerns recoding already available normalized histogram reports, not acquiring arithmetic slopes more cheaply.
