# The complete two-row lane distance staircase

Extend the [two-lie lane threshold](https://github.com/eliottcassidy2000/math/blob/cf2b021ffde928047ca2d1f60a9f1189e5d0f066/research/euler-gilbreath-two-row-two-lie-exact-lane-length.md). For phase period h≥6 and a base lane of length L=kh+s, k≥1 and 0≤s<h, read all physical cells in the base and next row. On the even phase fibre the exact minimum Hamming distance is
```
s=0:        4k−1
1≤s≤h−2:  4k
s=h−1:     4k+2.
```
These are distinct physical reports; a repeated phase or phase pair at another cell contributes again. The bound concerns the parity model, not the existence of a full larger fibre on consecutive primes.

## Cut proof

A difference supported on an even phase set S has weight equal to the sum of singleton multiplicities on S plus the adjacent check multiplicities across its cyclic cut. At s=0 all singleton multiplicities are k and only the wrap edge has multiplicity k−1; all other edges have multiplicity k. An adjacent pair with one cut edge at the wrap attains 4k−1, and any pair crosses at least two edges. Differences of size at least four already pay 4k in singletons.

For 1≤s≤h−2 every phase and edge has multiplicity at least k. Any size-two difference pays at least 4k; a larger one pays at least that in singletons. The final two phases, together, have exactly k singleton copies each and cut exactly two edges of multiplicity k. Thus the distance stays constant over this entire range.

For s=h−1, singleton multiplicity is k+1 except at the last phase, where it is k. Adjacent checks starting at the last two phases have multiplicity k; all others have k+1. A pair avoiding the last phase pays at least 2k+2 in singletons and 2k in checks. A pair through the last phase pays 2k+1 in singletons; a neighboring pair cuts a high and a low edge, while a nonneighboring pair cuts four edges. The pair of last and first phases attains 4k+2. Any size-four or larger difference pays at least 4k+3 in singletons alone.

## Exact fault criterion, including feedback impossibility

The whole palette is sufficient for t lies and e erasures precisely when the displayed distance exceeds 2t+e. Necessity does not assume a fixed order: for a pair of candidate tapes at distance ≤2t+e, mark at most e of their differing reports erased and split the remaining differences into two lists of size at most t, answering according to one candidate on each list. Every adaptive transcript then remains compatible with both. This presumes independently faultable reports, no physical rereads, and the usual known-erasure marker.

Thus on the actual h=8, L=15 parity model the complete two-row palette tolerates two lies plus one erasure, but cannot tolerate three lies. At L=16 its distance becomes seven. This is a full-palette feasibility threshold; it does not say how many reads an optimal adaptive decision tree requires.
