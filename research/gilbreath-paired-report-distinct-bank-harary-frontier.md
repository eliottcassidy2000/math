# Exact fixed cost for distinct paired guard reports

Take the [paired-check model](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md) with k≥1 actual verdict boundaries. Allow each pair of these named boundary cuts at most once, and each singleton at most once. Interior nonboundary cuts are outside this alphabet. Faults corrupt reports, not the underlying shared labels.

Let D=2e+s+1 for e lies and s erasures. The exact optimum is (k+1)D/2 for odd k and 1≤D≤k; kD/2 for even k and 1≤D<k; k(k+1)/2 for even k and D=k. For D>k no bank works.

**Proof.** A bank is a simple graph on the real boundaries and an exterior dummy for singleton reads. The response Hamming distance between two bands is the edge-cut size for their intervening consecutive interval of real vertices. Opposite verdicts make that interval odd. Every real singleton therefore has degree at least D. For odd k the full real interval is also odd, so the dummy must have degree at least D. These are the first two lower bounds. Maximum real degree is k; at D=k every real vertex must use every edge, forcing all pairs and all singletons.

For odd k build a [Harary minimum-edge graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) of vertex connectivity D on k+1 vertices; for even k and D<k use one on only the k real vertices. Its edge connectivity is at least D, guarding every nontrivial cut, which is more than required. The degenerate D=1 cases may instead simply use a perfect matching on the even vertex set: every queried subset is odd and hence crosses at least one matching edge. At saturation D=k the forced complete graph on k+1 vertices suffices. The distance criterion is exact since D is one more than the total number of differing bits correctable by two candidate lie budgets and common erasures.

At mod 192, the four real cuts need six distinct reports for one lie (K4). A single added erasure forces ten (K5 including the dummy and thus all four singleton reports). Two lies alone are impossible in this restricted distinct alphabet. This is a local guard theorem, not the prime-wall bound.
