# The Petersen edge-only core satisfies the sharp pentagon bound

The [first odd-K₅ obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796972479820959) identifies Petersen as the only triangle-free core on at most ten vertices with an odd K₅ minor. It nonetheless satisfies the [edge-only extremal inequality](kaczynski_erdos23_edge_only_core_support_cut_stationarity_20261211.md):
  C(Petersen)=1/25.
Together with exact odd-circuit packing on cores without an odd K₅ minor, this rules out every triangle-free edge-only counterexample on at most ten vertices. It does not settle the remaining biconnected cores of at most 21 edges and at least 11 vertices.

First, for any exactly packed core of odd girth at least five, let τ be the optimum paid bill for squared edge weights x_e² and normalize Σx_e=1. A fractional packing of mass τ gives inclusion probabilities p_e over odd circuits. Then x_e≥√(τ p_e), so Σx_e≥√τ Σ√p_e≥√τ Σp_e≥5√τ. Thus τ≤1/25. Every proper positive support in Petersen is such a core by the ten-vertex characterization and [signed-cover integrality](fermat_erdos23_odd_minor_free_subdivision_transfer_20261211.md). A shortest pentagon itself attains the bound by uniform x on its five edges and zero elsewhere.

For a contradiction suppose the maximum τ on Petersen is >1/25; it must use all 15 edges. At a maximizer the [cut stationarity reduction](kaczynski_erdos23_edge_only_core_support_cut_stationarity_20261211.md) gives x_e≥τ on all positively weighted edges, so every edge weight is at least c=1/25. Put H=max x_e. View Petersen as KG(5,2): vertices are the 2-subsets of a five-element set, and edges join disjoint pairs. For each label j cut the four vertices containing j against the rest. A given edge has its endpoints on the same side exactly when j is the unique label outside their union. Thus across the five cuts every edge is paid exactly once. Discard the unique cut paying one heaviest edge. Averaging the remaining four cuts gives
 τ ≤ (1/4)Σ_(e other than the chosen heaviest) x_e².
For each such edge c≤x_e≤H, so x_e²≤(H+c)x_e−cH by the chord inequality. The remaining 14 weights sum to 1−H. Therefore
 Σ_(e other) x_e² ≤ (H+c)(1−H)−14cH
                  = −H²+(1−15c)H+c
                  ≤ c+(1−15c)²/4 = 2/25.
The four-cut average thus gives τ≤1/50, a contradiction. Notice the exclusion of the heaviest edge matters; averaging all five cuts does not give this budget with the same chord estimate.

More generally, if a finite simple core has n_e positive edges at an interior global maximum, every edge has monochromatic probability ≤q under some test distribution of cuts, and the maximum exceeds c, the same conditioning on a heaviest edge gives the necessary inequality
 C ≤ q/(1−q) · [c+(1−n_e c)²/4].
The right side assumes the nonnegative stationarity floor x_e≥c; if n_e c>1, that floor is already impossible. This turns a small bank of cut witnesses into a certificate excluding full-support counterexamples.
