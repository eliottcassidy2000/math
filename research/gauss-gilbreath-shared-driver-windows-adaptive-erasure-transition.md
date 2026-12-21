# The exact adaptive-erasure transition for sliding driver bands

This extends the [one-endpoint fault budget](gauss-gilbreath-dyadic-chord-sharp-fault-budgets.md), [Erdős's joint zero criterion](https://github.com/eliottcassidy2000/math/blob/7d5b09618c11608c4c325650ab9bf49143a04c48/research/erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md), and [Neményi's finite post-reset band](https://github.com/eliottcassidy2000/math/blob/c363b7776cdc6862edfc5d6bbae2954f2c865f83/research/nemenyi-gilbreath-no-fixed-binary-reset-consecutive-prime-tuple-obstruction.md). Work with arbitrary binary ending words and distinct physical comparisons of two named labels. These are worst-case read budgets, not prime distribution estimates.

Take h=2^m≥4, the first L entries (1≤L≤h) of the driver band starting at depth h, on K≥1 consecutive endpoints. Put s=L+K, the number of distinct lag chords q_i+q_(i+h) in the union. Let n be the number of active labels, c the number of components of the graph of those chords, and b=n−c. Then
```
n = 2s and c=s if s≤h;
n = h+s and c=h if s≥h.
```
In particular b=s throughout. The exact query budgets for reporting the joint band, or merely deciding whether the joint band is all zero, are
```
noiseless:                         s
one announced erasure, fixed:     n
one wrong answer, fixed:          ceil(3n/2)
one announced erasure, adaptive:  s+2 when s<2h; s+1 when s≥2h.
```
Thus on the length-256 band, the joint reports for 256 consecutive endpoints cost 512 reads noiselessly and just 513 with one adaptive erasure, rather than handling each endpoint separately. For 255 endpoints the corresponding budgets are 511 and 513: the additional endpoint costs **nothing** in the fault-tolerant optimum. This does not say the reports are nonzero or the reset recurs.

## Proof

At each endpoint the L reports are an invertible binary Pascal transform of the L adjacent differences in its window of L+1 ordered lag chords. The K intervals of adjacent differences overlap or abut with no holes. Their union gives all s−1 adjacent differences on one consecutive list of s chords. Recovery and testing silence therefore use the same comparison graph as for the one-endpoint theorem: each query component indicator either crosses no chord or crosses all chords. With s≥3, every active label is incident with at most two chords, so every active singleton cut is bad. The fixed budgets follow from degree two or three and the cycle constructions in the one-endpoint note. At s=2 the two disjoint chords give exactly the four-label case of that note.

The chord graph has edges i--(i+h), 0≤i<s. If s≤h they form s disjoint pairs. Otherwise each of the h residue classes is a path with at least two vertices. Any minimum noiseless bank, except for the two-pair tie at s=2, must connect each chord component by a tree: crossing all chords allows only a two-color, two-component partition of active labels, which is strictly more expensive than the chord partition. This proves b=s.

Here is the distinction with feedback. If any chord component is a pair, every minimum bank has to query that exact pair (except s=2, covered directly in the one-endpoint note). Such a pair exists precisely when s<2h. A hypothetical s+1 strategy must stop in s on the all-zero no-fault branch: if it needs its (s+1)st read, that last read can erase. Now erase a mandatory pair read on that branch. The remaining s successful queries cannot be an optimum forest omitting that read. Conversely s+2 attempts always suffice by building the ordinary forest, and replacing an erased uv by the two comparisons uw and vw through a different chord component.

If s≥2h, every path has at least three vertices. After one erasure, the complete set of usable within-component comparisons is a complete graph minus at most one edge in each component. It stays connected. At every step, choose an untried within-component edge joining two current successful components. This maintains a forest and needs exactly s successes and at most one erased attempt. The s+1 lower bound follows by erasing the first query, since that conveys no ending information.

The named index condition s≥2h is a Ferrers cutoff: the last lag-residue column attains its third mark. Pairwise fault budgets built independently at each endpoint cannot see that new spare route. The [binary tournament gluing](four-vertex-tournament-xor-rule90-overlap.md) is used only for the local linearity; the [marked arithmetic tensor concordance](braid-transport-arithmetic-tensor-geometry-archive-concordance.md) accounts for retaining endpoint names, and [the older interval pooling](gilbreath-staggered-overlap-minimal-interval-pooling.md) supplies the interpretation of a physical comparison as one read. For actual prime prefixes this reduces certification cost given reset and cap. The prime-side task remains to handle silent windows without assuming a fixed reset.

## Lagrange's one-earlier band, and arbitrary fixed faults

[Lagrange's shifted band](https://github.com/eliottcassidy2000/math/blob/3a1e3c814675dd348144d007bb6da397d1124c82/research/lagrange-gilbreath-one-dyadic-chord-million-gap-spectrum.md) starts at h−1 and keeps h reports. This is equivalent to reading the actual lag chords rather than their adjacent differences. Indeed e_(h−1), by binary Lucas and telescoping, is the first chord q_0+q_h; the next h−1 reports are a triangular transform of the first h−1 adjacent chord differences. Across K endpoints this gives every one of s=h+K−1 chords. A query component must cross no seam, with no opposite-color option. The same budgets apply with this new s: h noiseless reads instead of h+1 on one window, and the adaptive transition now occurs at K=h+1 rather than K=h. On a single shifted band it costs h+2 adaptive attempts against one erasure, or 2h fixed. The finite cap/reset and the integer height are unaffected by the address shift.

[Euler's general fixed fault bound](https://github.com/eliottcassidy2000/math/blob/0d27bcf47c6f42498bf0ffced4fa7bd4fc9065f1/research/euler-gilbreath-dyadic-chord-many-fixed-erasures.md) immediately extends to both sliding targets: for r=2t+e+1 in [2,n−1], the exact fixed cost is ceil(nr/2) for t wrong answers and e announced erasures, and there is no such bank for r≥n. The singleton cuts are bad and a minimum-size r-connected graph suffices; the adaptive jump is a separate property of the chord paths.

## When any number of adaptive erasures costs only its information floor

For h≥4 and s≥3 in the ordinary band, or for any of the shifted bands above, the exact information floor s+e for e≥1 announced erasures is attainable **if and only if** s≥(e+1)h. Below that threshold the optimum is strictly larger, provided a robust bank exists at all. The statement concerns attaining the floor, not computing every subthreshold optimum.

In general let B be the unique partition into components of a minimum comparison bank, here the chord paths. With q vertices in a component, the usable within-component graph after up to e distinct erasures remains connected whenever q−1>e: a cut of the complete graph has size at least q−1. The forest strategy therefore consumes exactly s successes, reaching the floor s+e if all component sizes are at least e+2.

Conversely choose a vertex v in a component of size q≤e+1. Erase every query that touches v and has its other endpoint in that component; there are at most q−1≤e. Give zero on other queries, until either the bank includes a successful cross-component edge or it has s successes. At that moment, unless it already used all e erasures, spend the remainder on the next attempted queries before permitting another success. This padding is legitimate: a bank with at most s successes cannot certify while it contains a cross-component edge, by uniqueness of a minimum bank, and during the preceding no-cross phase it cannot certify because v is isolated within its component. After padding, at most s total successes are affordable; a successful cross-component edge is forbidden in a minimum bank, and if there was none at the padding point the s successes already collected do not certify. Thus no floor strategy exists. For the chord graph, the smallest size is two when s<h and 1+floor(s/h) when s≥h, giving the stated threshold.

The case of exactly two disjoint chords in the ordinary (unshifted) problem has nonunique optimal partitions and was excluded; its exact one-erasure cost remains four.
