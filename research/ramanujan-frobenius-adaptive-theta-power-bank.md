# A theta bank localizes one wrong power report faster than a Hamilton cycle

In the [additive K_(m,m) report model](https://github.com/eliottcassidy2000/math/blob/3ddf6aafda9fefc56cfe4f2293015ddc2cfef08e/research/erh-frobenius-semidir-power-bank-exact-rank-and-fault-distance.md), query edge differences of vertex potentials and allow one arbitrary wrong report, with no physical rereads. The [Hamilton-cycle start](https://github.com/eliottcassidy2000/math/blob/5e9705dad4b3a0831e0ccff1d8bde740bdf9969f/research/erh-frobenius-additive-power-bank-adaptive-cycle-one-error.md) is not always the best fixed first stage.

For m≥4, let L be the smallest odd integer at least (2m+1)/3. An optimally balanced **theta start** gives the exact worst-case count, within this fixed first stage,

    2m+1 + ceil(log₂ L).

At m=8 this is 20 reports, versus 21 for the Hamilton start. At m=10 it is 24 versus 25. It is not a global adaptive-optimality theorem.

## Construction and decoding

Put the theta endpoints s,t on opposite shores. Use three internally disjoint odd paths, each of length at least 3, with lengths summing to 2m+1 and differing by at most two. Their interior counts on each shore are equal. Including the endpoints uses exactly m vertices on each shore, so the theta is a spanning subgraph of the complete bipartite bank. Its longest path has length L.

Sign all reports longitudinally from s to t. The three path sums are equal when there is no fault. Otherwise exactly one of the three sums is different: it identifies the whole faulty path and the signed error δ, while the other paths and all later queries are correct. Every edge on the identified path is a viable faulty slot; correcting it by δ makes all cycles consistent and defines a distinct candidate potential, up to common translation. For a fixed reported error transcript supported on the longest path there are exactly L candidates.

For a cut after edge j in the bad path, take the vertex v at that cut, between its endpoints. On one of the other paths, choose an internal vertex u of the opposite color (both internal colors are available because those paths have length at least 3). The chord uv has not been queried in the theta and measures a potential difference. Its candidate predictions split exactly by whether the faulty slot lies before or after the cut: gauge at s and use the known-good subpath s→u to calibrate u. Both directions of every feasible prefix split are therefore available, with no alternation restriction and no rereading. Median search uses ceil(log₂ L) tests. Each available query is binary on the candidate set: only the potentials of vertices on the bad path can vary, and each varies by the same δ times a threshold indicator in the slot index. The difference of two nested threshold indicators has two values. Thus binary decision-tree depth gives the matching lower bound once the theta is fixed.

The contrast with a single cycle is that in the theta, a good path supplies *both colors of calibrated off-path vertices*. The original cycle lacks this and pays an odd first split.

## A lower bound for a general fixed connected and bridgeless first stage

If a fixed stage on N vertices chooses N+s edges, s≥1, and its graph is connected and bridgeless, its longest degree-two chain has length at least ceil((N+s)/(3s)). Indeed the degree excess sum is 2s, so at most 2s vertices have degree ≥3. Suppress degree-two vertices; the resulting multigraph has at most 3s edges, one per chain (loops are allowed). Choosing a transcript with one wrong report in the longest chain makes each slot in it viable. For a loop chain the endpoints are the same vertex; for a nonloop chain bridgelessness supplies a path outside the chain between its endpoints. Gauging on the exterior and correcting a candidate slot gives potentials differing only on one chain, by a threshold with common jump. So later queries are again binary on that family. Every such fixed first stage requires at least

    N+s + ceil(log₂ ceil((N+s)/(3s)))

in the worst case. For one extra edge, the only spanning bridgeless cores are two loops at one vertex, a theta, or two cycles with a bridge (excluded). Two loops each have even length, and cannot sum to the odd edge count 2m+1 in the balanced bipartite bank. Thus the theta is optimal among connected bridgeless stages of that size. At N=16 the lower bound over all s≥1 is 20: s=1 and s=2 both give 20, s=3 gives 21, and s≥4 are no better (for s=4,5,6 the bound is at least 21, and s≥7 already exceeds 20). Together with the Hamilton result, the theta improves the balanced 8×8 bank to an exact 20 **among strategies choosing a fixed connected bridgeless first stage**.

The [frozen-guard connectivity split](https://github.com/eliottcassidy2000/math/blob/a8d814c8c3963a76fc5a32040e2247cc851b86ac/research/ramanujan-gilbreath-fixed-vertex-rainbow-three-edge-trades.md) suggests preserving both the chain ledger and the cut information; the two observables have different purposes here as well. No claim concerns the unknown optimum with an arbitrary adaptive start or finite estimates of analytic coefficients.
