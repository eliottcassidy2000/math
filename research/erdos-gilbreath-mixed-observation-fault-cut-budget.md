# Exact chord budget to diagnose mixed Gilbreath source faults

[Lagrange's mixed signed scan](lagrange-gilbreath-mixed-gap-ending-two-fault-carry.md) gives the worst downstream loss without identifying the two wrong source reports. A different measurement model can recover the entire source tape. The difference is that the ending labels and the pairwise comparisons are independently reported, and we use their consistency. This is an abstract observation model, not a claim that the extra measurements are free or that the underlying primes change.

Let c_0,…,c_(n−1) be the binary mod-4 ending labels of consecutive odd primes. The observed adjacent gap parity reports are the path edges, with true value c_i+c_(i+1). Allow extra distinct chord observations of c_i+c_j. These may be read as the parity of the total half-gap between the two named primes. Assume at most one wrong ending-label report and at most e wrong edge reports across the entire bank, e≥1.

**Exact bound.** For n≥2e+2 the smallest bank recovering all ending labels and all true edge values uses
```
ceil(n(2e+1)/2) − (n−1)
```
extra chords. In particular one wrong report of each type costs 1+ceil(n/2) extra chords. For n≤2e+1 no graph of distinct comparisons works. No probability or prime distribution assumption enters.

## Proof

For an observed vertex vector y form the edge syndrome: observed comparison XOR the comparison predicted by y. It equals the incident star of the corrupted vertex (or the empty set) XOR the set of corrupted comparisons. Thus each plausible wrong vertex v is tested by the exact Hamming distance of the syndrome from its star; the no-wrong-vertex candidate is tested against the empty set. After finding the vertex, the corrected label vector and all true edge values follow. The test can be implemented in linear time in the number of reads by accumulating the number of syndrome edges incident to each vertex.

The noise balls of two possible vertex-corrections are disjoint exactly when their stars, allowing the empty star, have symmetric difference of size greater than 2e. Each individual star must therefore have size at least 2e+1. Conversely, with that degree bound a pair of vertices has star difference at least 2(2e+1)−2=4e>2e, since a simple graph lets them share at most one edge. So the minimum-degree condition is necessary and sufficient. In particular the original path cannot diagnose a wrong first ending plus a wrong first gap: the two faults cancel in the syndrome.

To achieve the degree bound with the fewest edges while keeping the whole path, arrange the vertices on a cycle in path order and take all cycle distances 1 through e. The degree is 2e. For even n add the antipodal matching. For n=2m+1 odd add the m+1 edges (i,i+m), i=0,…,m, using vertex labels 0,…,2m. These cover every vertex, repeat only vertex m, and have cycle distance m>e. The resulting number of edges is exactly ceil(n(2e+1)/2); the degree sum proves optimality. The bank retains the original path. Unlike an edge-only comparison reader, the absolute ending labels also let this decoder distinguish the two globally complemented tapes.

## Transfer to the driver test

After recovery, the corrected adjacent gap parity tape feeds the exact Pascal transform, so the certificate has the clean driver's count, not a uniform two-fault loss subtracted at each endpoint. That statement helps only when extra chord reports are independently available under the specified budget. It does not buy an entering-height cap, a binary reset or actual prime adjacency. Where independent comparisons are expensive, Lagrange's no-chord loss scan answers the distinct question of how long to observe before the count itself becomes fault tolerant.

## Direct no-chord comparison: sharp 202-position cutoff on 8,192 half-gaps

For comparison, I also scanned the Lagrange error ball without buying any extra chords. On the 8,192-half-gap prefix from prime 3 through 84,053, direct integer differences give cap 36 and first binary row 64. The two-cap test therefore needs 35 reported ones at depths at least 64. Across the fixed tail j≥400 (zero-based endpoint), the exact minimum fixed signature length is **202** if there may be at most one wrong half-gap parity and at most one wrong prime-ending bit.

The tight endpoint is j=6,567, whose appended gap ends at 65,761. A wrong gap report at backward offset 138 and a wrong ending report at offset 180 leave 34 paying ones with 201 driver positions and 35 with 202. Independently sieving by trial division and directly replaying the parity array with raw offsets 138,179,180 flipped reproduces both counts; 179 and 180 are the two adjacent gaps touched by the ending. This is an exact minimum for the specified count test on that tail, not for all conceivable finite height certificates.

Replay the full scan by taking the integer differences once for the cap/reset and binary XOR rows for the driver table. At endpoint j observe a vector of length K, with row r at column j−1−r. On the containing binary cube put weight 2e_r−1 at r in [64,K) and zero elsewhere; obtain Z by a signed superset transform. For u=0,…,K−1 and v=0,…,K, evaluate Lagrange's exact mixed loss from Z, including the separate v=0 rule and the one-fault and zero-fault cases. The count is the unperturbed count minus the maximum loss. The extra endpoint v=K is legal and touches only offset K−1 within the observed prefix. The cube size can be taken as the least power of two strictly greater than K to include that endpoint. Monotonicity in K follows by considering every fault on the fixed underlying tape: each count can only increase as another driver is included. The final scan of every endpoint j≥400 at K=202 gives minimum 35. Both the computational test and its optimality are conditional on the verified finite cap/reset, unlike a renewal theorem.
