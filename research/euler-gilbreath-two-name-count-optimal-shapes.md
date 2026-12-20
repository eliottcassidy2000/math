# Exact counts of optimal two-name panel shapes

Use the [complete classification](https://github.com/eliottcassidy2000/math/blob/2c43cd50128df527bc521488f0149a59bce2e1e6/research/hadamard-gilbreath-two-name-all-optimal-unread-graphs.md) for n≥19. Keep the omitted singleton as a distinguished root and count other names up to relabeling. Set N=n−5. Let T be the maximum leaf count at either root-star center allowed by the bridge bound.

The unordered pair of leaf counts at the other two triangle vertices lies in {0,1,2}; the counts of such pairs for total s=0,1,2,3,4 are m=(1,1,2,1,1). With this decoration fixed, the larger of the two root-star leaf counts ranges from ceil((N−s)/2) to T. Hence the number of optimal shapes is sum_s m_s (T−ceil((N−s)/2)+1). At n≥19 all the lower endpoints are at most T and all the upper endpoints at most N−s, by the [undecorated imbalance bound](https://github.com/eliottcassidy2000/math/blob/838a7dcf3f809df41160e445eec1b1f185d49d85/research/euler-gilbreath-two-name-optimal-star-imbalance.md).

If n is odd, N=2h and T=h+1, giving **17** shapes throughout 0<p<1. If n is even, N=2h+1 and T=h+1 normally, giving **13** shapes; T=h+2 exactly when pn≤2+2p+p², giving **19** shapes, including equality. The transition adds one shape for each of the six nonroot decorations.

The count is for rooted unlabeled synthetic panel graphs, not a count of prime blocks.
