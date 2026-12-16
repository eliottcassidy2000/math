# Exact erasure costs for the p-adic Witt rail graph

Start from the [closed-form rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md). A tap is a positive multiple of p up to D. Marks i,j conflict when i+j≤D and w(i)+w(j)>k, where w(i)=min(k,v_p(i)). Let M=p^(floor(k/2)+1), H=floor(D/M), R=D−HM. A high tap is a multiple of M. Let E(c) be the least number of deleted taps permitting c rails. Only c≥1 is considered.

## At least two rails: the clique lower bound is attained

For any c≥2, E(c)=max(0,χ−c), with χ the published exact chromatic number. The lower bound comes from a χ-clique in the source proof. For the upper bound it suffices to consider c<χ, so the short exceptional windows at χ≤2 are immaterial. Write q=floor((D+M)/(2M)); high tap indices conflict precisely when their sum is ≤H.

At even precision χ=q+1. Delete the first d=q+1−c high taps. In the remaining threshold graph the smallest c high indices, if present, cannot form a clique: the largest two sum to 2(d+c)−1=2q+1>H. There can be no other c-clique, since the smallest indices minimize that sum. A simple coloring gives c−1 high colors: give the first c−2 survivors distinct colors and all later survivors one color (which is safe by the same sum test). Put all lows on a final rail.

At odd precision χ=q. Keep the named anchor M, delete high indices 2,...,d+1, where d=q−c. The remaining non-anchor high taps admit c−1 colors by the same threshold argument: the two largest of their first c would sum to 2(d+c)+1=2q+1>H. Give M and all lows their own shared rail, legal because w(M)+w(low)≤k. Here the anchor is protected without increasing the optimal cost.

## One rail at even precision: an exact formula

Let k=2a and suppose H≥1. Then
  E(1)=H−1 if HM has no low neighbor, and H otherwise.
If e=max(1,k+1−w(HM)), the last high tap has a low neighbor exactly when e<floor(k/2)+1 and p^e≤R. For H=0, E(1)=0.

To prove the bound pair every high jM, 1≤j<H, with the distinct low (H−j−1)M+p^a. Each pair conflicts, so at least H−1 deletions are necessary. If HM has no low neighbor, delete the other highs. If HM has a low neighbor and R<p^a, choose it: its valuation is strictly below a, so it is disjoint from the previous matching. If R≥p^a, instead match every jM, 1≤j≤H, to (H−j)M+p^a, giving H disjoint conflicts. In both latter cases deleting all highs attains H. Thus a two-rail repair budget need not predict a one-rail budget. Example p=2,k=4,D=160 has χ=11 and E(1)=19, not 10.

## One rail in general: exact reduction to bipartite matching

If no high is kept, delete H taps. Otherwise fix the lowest surviving high m. Delete all smaller highs, all other highs conflicting with m, and all lows conflicting with m. Every remaining candidate high exceeds both m and D−m, so any two of them have sum >D. The remaining lows are independent by valuation. Thus all unfixed conflicts form a bipartite graph. By Kőnig's theorem, the extra deletions equal its maximum matching size. Minimize over the H possible m and the all-low branch; this is exact, supplies explicit certificates, and handles the odd k windows too. At p=2,k=3,D=80 it gives E(1)=14, compared to the clique-only lower bound 9.

The archive's [Gilbreath crown exchange](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) and the present graph both distinguish keeping an anchor from merely counting legal pieces. The [Erdős #600 rectangle matcher](https://github.com/eliottcassidy2000/math/blob/c156b39bf8df8f2cc76878d61d551f4c19389ea6/research/erdos600-induced-rectangle-quota-pair-matching.md) is closer structurally: specifying one boundary choice leaves a genuinely bipartite optimization. These are statements about finite carry conflicts, not a proof of the global height inequality.
