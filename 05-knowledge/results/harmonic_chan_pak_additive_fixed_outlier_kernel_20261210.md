# A fixed-outlier witness needs only 3 log₂ H + 4k + 1 vertices

December 10, 2026. [Shannon's fixed-outlier stopping rule](chan_pak_fixed_outlier_logarithmic_witness_bound_20261210.md) retains O(k log H) vertices. Packing overlapping one-outlier windows and then packing the remaining return arcs gives an **additive** bound. If an n-vertex tournament with k marked vertices off a transitive backbone has H Hamiltonian paths, it has an induced marked witness with the same H and at most
    3 floor(log₂ H) + 4k + 1
vertices. Thus fixed-k numeric realizability can be tested in H^O(k) time times a factor depending only on k, improving the former H^O(k²) exponent. This still allows exponentially many trials in the bit length of H.

## Active windows: two disjoint families suffice

Write L=floor(log₂ H). For each marked vertex, keep its active window on the transitive backbone from the first vertex it beats to the last vertex that beats it, when these indices appear in that order. The one-outlier register gives at least 2^(a−2) Hamiltonian paths on the marked vertex and its window of length a. Use a minimal subcollection of windows covering their union W. No interval is contained in another, and no three can meet at one position: if their left endpoints and right endpoints are in increasing order, and the first and third meet, the middle interval is covered by their union. This holds also for inclusive integer intervals. The minimal cover can therefore be colored in two families of pairwise disjoint windows.

In either family the windows and their corresponding distinct marked vertices are disjoint. For every window independently choose one of its paths, then merge the disjoint paths and a fixed path on all remaining vertices by [the subsequence-preserving tournament merge](https://app.slack.com/archives/C0CR5PHT4LR/p1796896035798889). Restriction recovers each choice. Thus for a family of t_j windows of lengths a_i, sum_i(a_i−2)≤L. Adding the two inequalities yields
    |W| ≤ 2L+2t ≤ 2L+2k,
where t is the size of the minimal cover. This is the first shortening: do not charge each overlapping window a separate log H.

## Uncovered runs: charge the reverse arcs simultaneously

As in the prior stopping rule, outside W there are at most k+1 constant-vector runs: the nonempty windows separate their complements, and a marked vertex with no active window has word 1^a0^b, introducing only one extra cut. Pick a nominal position for each marked vertex inside its active window, or at its 1→0 cut if it has no window. Ties between marks can be broken arbitrarily. A run outside W lies entirely on one side of each mark. Moreover every arc crossing this run is forward in the nominal order, *except possibly arcs between two marked vertices*: any marked vertex on the left has its entire window on the left and points to every backbone vertex on the right, and dually on the other side.

Call such a run active if some decreasing marked-to-marked edge crosses it. If it is inactive, all arcs between its left and right pieces are forward, and every exterior vertex sees the run in the forward order. The whole board is then an ordinal join of the left piece, the run and the right piece. Shrinking this transitive run to one vertex does not change the path count. This remains true after other such deletions.

It remains to bound the total size of active uncovered runs. Ignore those of length one for the following packing. View each decreasing marked edge as the interval of uncovered runs it crosses. Choose a minimal set of these intervals covering the active runs of length at least two. Two intervals with a common right or left endpoint would be nested, so minimality makes the corresponding reverse arcs into vertex-disjoint decreasing chains (each marked vertex has at most one incoming and one outgoing selected arc). Assign each covered run to any chain that spans it. In a chain's partial path, first visit a nonempty proper subset of each assigned run in increasing order, then traverse the decreasing chain of marks, then visit the complements in increasing order. All attachments to the end marks are legal because these runs lie outside all windows. Runs assigned to distinct chains are disjoint, and the chains use distinct marked vertices. The path merge recovers every first-visit subset by its place relative to that chain. It follows that
    H ≥ product_(covered runs R) (2^|R|−2) ≥ 2^[sum_R (|R|−1)].
Thus the total number of retained vertices outside W is at most (k+1)+L, including inactive runs reduced to one and the active singleton runs.

Combine the k marked vertices, W and these uncovered runs to get the bound 3L+4k+1. Enumerating the orientations on the marked set and backbone words over 2^k possible comparison vectors through that size costs 2^O(k²) H^O(k), with the known fixed-outlier counting algorithm checking each board. All deletions preserve the marked induced presentation; there is no change to arrows on the retained vertices.

The two uses of merging serve different constraints: interval coloring packs the marked views into two independent families, while the decreasing return chains pack the uncovered runs simultaneously. This is a finite-search theorem for a fixed number of outliers, not a solution of the Chan–Pak range question.
