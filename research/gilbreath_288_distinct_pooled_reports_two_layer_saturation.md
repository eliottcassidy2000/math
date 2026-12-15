# Exact distinct pooled-report saturation with two fault layers

Use the [two-layer mod-192 model](https://github.com/eliottcassidy2000/math/blob/e08a44fec64781a8c25059e01e05802931dd5e6b/research/gilbreath_288_two_layer_persistent_label_and_report_faults.md): a stored physical label can be persistently wrong, and a pooled report can separately be flipped or erased. Keep the maximal distinguishable promise, for 0≤e≤59 persistent label faults. Put d=2e+1, n=4d, and D=2f+s+1 for f report lies and s report erasures. **Require every report address to be distinct** (one per physical pair and one per singleton), but allow stored labels to occur in multiple reports. Let A≥n denote the total number of available physical labels, including the n mandatory ones.

There is a fixed certificate exactly when D≤A. The least number of physical labels and the least number of reports are achieved simultaneously:
```
physical labels = max(n,D),
reports = nD/2                         (1 ≤ D ≤ n−1),
          nD − n(n−1)/2               (n ≤ D ≤ A).
```
If singletons are forbidden, replace A by A−1 in the feasibility condition and use max(n,D+1) physical labels; the report count stays the same.

## Lower bound: only the core has a mandatory degree

The n-core consists of the four disjoint d-label blocks separating the nearest opposite-verdict placements. For each core label a, there exists a good/bad pair of stored arrays which differ only at a: split the other 2e labels on its boundary block into two e-sized sets and flip those in the two worlds respectively. Therefore any adequate bank must acquire a, and its report-graph degree must be at least D. Use a fixed zero dummy vertex for singleton reports. The bound on physical labels follows from distinctness. Summing core degrees gives nD incidences. A report can count twice only if its two labels are core labels. There are at most binom(n,2) such distinct reports, giving the second lower bound nD−binom(n,2), alongside the first nD/2.

## Upper bound and where the kink comes from

In every comparison of opposite verdicts, the honest core difference consists of either one full boundary block or three full blocks. Its numbers of zeros and ones are each at least d. At most 2e=d−1 physical flips in the *difference* leave the core nonconstant. Thus for D≥2 any simple graph on the core with edge connectivity D suffices whenever it exists. For 2≤D≤n−1, take the [Harary graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) on n vertices: for even n it has nD/2 edges and edge connectivity D. For D=1 use the disjoint matching pairing the first two and last two boundary blocks. An opposite pair differs honestly on all d matched edges of at least one of those pairings; 2e flips cannot kill all d.

For D≥n, take the complete graph on the n-core and attach h=D−(n−1) helpers, each adjacent to *every* core label. One can use the fixed zero dummy as one helper, so just D physical labels are needed. The other helpers may have **arbitrary** difference bits and need no fault-free assumption. If a corrected comparison splits the core into k and n−k, k(n−k) core edges differ and every helper contributes at least min(k,n−k). The total is at least n−1+h=D, with equality at a singleton split and each helper on the large side. The number of distinct edges is exactly binom(n,2)+nh. Without the dummy use h real helpers instead.

At e=0 this includes the familiar transition from six reports at D=3 to ten at D=4. With e=1 it recovers eighteen distinct reports at D=3; the complete-core kink is now at D=12, where it takes **78** reports rather than the unrestricted-repeat cost 72. This theorem is about the two noise layers on the finite guard; it does not measure first-stage reacquisition, prove a prime cap, or permit repeating a pooled report implicitly.
