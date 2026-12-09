# Exact robustness budget for binary pairwise probes

Following [Gauss's local coding reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860043564979?thread_ts=1796855245.499679), constrain each binary probe to read at most two of the r live top components. For r≥1 and required distance D, the exact minimum number of probes is
- r if D=1;
- ceil(D(r+1)/2) if D≥2.

Here D=t+1 for t erasures and D=2t+1 for t adversarial errors. Distinct probes may give the same linear reading, as allowed in the original robustness model. At r=0 no probes are needed.

## Pair comparisons are cuts

Introduce a reference vertex 0 with known ambiguity bit zero, in addition to the r live bits. A one-bit probe is represented by an edge to 0; a two-bit probe is represented by an edge between its two components because over F₂ it reads their sum. Repeated readings are parallel edges. For a nonzero ambiguity vector mark the subset U of live components with bit 1. The Hamming weight of the output is exactly the number of edges crossing U. Conversely every nontrivial cut has a unique side not containing 0, so the code distance is the edge connectivity of the multigraph. This is an exact finite equivalence, not an analogy.

## Sharp edge counts

Set n=r+1. At D=1 a tree is optimal. At D≥2 minimum degree at least D gives the lower bound ceil(nD/2). For D=2k, take k copies of a cycle around all n vertices (for n=2 use the cycle of two parallel edges); every cut crosses each cycle at least twice. For D=2k+1≥3, take k copies of the cycle and add an antipodal edge cover:
- For even n, add the antipodal perfect matching.
- For odd n=2m+1, start from the antipodal matching on 2m+2 cyclically ordered vertices, delete vertex 0, and reconnect its former mate m+1 to vertex 1. The surviving n vertices have an edge cover of size m+1, and every cover edge has circular distance at least m.

Any cut already crossing the base cycle at least four times has ≥4k≥2k+1 edges. The cuts crossing it twice are cyclic intervals; take the smaller side. It contains at most floor(n/2) vertices and cannot contain both ends of any antipodal cover edge, so one of those edges crosses. This reaches the bound for all n, including the two-vertex parallel-edge case. The construction lifts to integer probes by reading one representative branch per component, as the order-two ambiguity test in Gauss's reduction is sufficient.

Example: three live binary bits and two erasures require six pairwise readings, exactly the six edges of K₄ with a marked reference vertex. No three-component readings are needed, but testing bits singly costs nine.
