# The reflected-digit family is an exact noisy subcube-query experiment

Use the [independent physical phase bits](hadamard_crt_independent_phase_bits_sharp_raw_probe_lower_20261212.md). On those 2^r banks, every raw triple count is either constant or a known positive constant times a **subcube membership test** on the r phase bits. Indeed each factor is fixed or forces one of its two orientations, and the outputs multiply. Conversely every subcube is testable: for each specified digit choose displacements (1,3) or (2,3) in its own radix place according to the required orientation, and use (0,0) on free digits and on C. The resulting count is nonzero precisely on that subcube. There is no need to restrict the allowed raw integer responses to only singleton bits.

## Exact fixed-bank cost

For k arbitrary lies and s flagged erasures, the minimum nonadaptive number of raw probes for this family is
```
                      r(2k+s+1).
```
A query fixing j≥1 coordinates distinguishes exactly j·2^(r−j) hypercube edges: each member of its subcube has j neighbors outside, with no double count. This is ≤2^(r−1), since j≤2^(j−1). A constant probe distinguishes none. The r-dimensional cube has r·2^(r−1) edges, and to correct k lies plus s erasures each must be separated by at least 2k+s+1 probes (otherwise the common-response intervals intersect after erasing s differences). Double-counting edge separations proves the lower bound. Repeating each single phase probe 2k+s+1 times attains it, even for arbitrary erroneous integer reports.

## One adaptive lie costs only logarithmic overhead

With one lie and no erasures, r+1+ceil(log₂(r+1)) probes suffice. First read the r coordinates once, producing tentative x, and ask whether the whole word equals x (a singleton subcube). If yes, x is correct: a wrong earlier coordinate and a false validation would need two lies. If no, the lie is spent and the actual state is either x or one of its r Hamming neighbors. Each remaining group test can ask that any chosen subset of coordinates agree with x; in this star of possibilities that excludes exactly the neighbors flipping one of those coordinates. Hence binary search resolves the final r+1 candidates in ceil(log₂(r+1)) honest queries.

For comparison, any adaptive strategy of worst depth q satisfies 2^q≥2^r(q+1), by counting each state's truthful transcript and each possible single flipped response position. Each query has at most two possible truthful outputs; restrict the adversary to a compatible binary flip (or one fixed false symbol for a constant query), pad all transcripts to the worst depth, and apply disjointness. Thus the adaptive overhead is logarithmic, while the fixed bank pays exactly 3r. This is for the constructed physical family, not for arbitrary banks that happen to share its first row.
