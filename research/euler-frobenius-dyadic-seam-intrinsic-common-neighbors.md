# Common-neighbor counts recover the deleted dyadic seam without a clock

For the repaired full-rank dyadic chart of dimension n=2r≥4, let Q={x:q(x)=1} for a high form and S its actual directions after deleting valuation r. Form the undirected support graph on V, with x,y adjacent when x+y∈S. For distinct vertices x,y write h=x+y. Their exact common-neighbor count is:
    2^(n−2)+2^(r−1)  if val(h)=r;
    2^(n−2)−2^(r−1)  if val(h)=r−1;
    2^(n−2)           otherwise.
This is independent of the chosen high form and the orientation. In particular each support-graph isomorphism intrinsically preserves the partition into cosets of t^rV, the finer partition into cosets of t^(r+1)V, and the coarser partition into cosets of t^(r−1)V. No translation or clock is assumed given to the isomorphism.

Use the [high lane profile](https://github.com/eliottcassidy2000/math/blob/a31020ef2901fc41c0ec1c6ec5a45210eedbdc1a/research/euler-frobenius-all-even-rank-profile-dyadic-capacity.md). Put b=t^r, K=t^(r+1)V and C=b+K (the deleted lane), of size c=2^(r−1). The number in question is (1_S*1_S)(h) on the binary additive group. For h≠0, (1_Q*1_Q)(h)=2^(n−2)+c. Indeed write 1_Q=(1−(-1)^q)/2; the sum of (-1)^q is −2^r by the high size count; the autocorrelation of (-1)^q at h≠0 vanishes since B(h,·) is a nonzero linear form.

The mixed term (1_Q*1_C)(h) is the number of positives in h+b+K. If h is outside K^perp=t^(r−1)V, the linear variation on K is nonzero, so the count is c/2. On t^(r−1)V the value is constant, namely q(h+b). This is 1 for valuation r−1, because q(h)=B(h,b)=1, and 0 for valuation r, where q(h)=1 and B(h,b)=0. It is 1 on K. The equality K^perp=t^(r−1)V follows from the adjoint triangularity of B and dimension. Finally (1_C*1_C)(h)=c at h∈K and zero otherwise. Substitute into (1_Q−1_C)*(1_Q−1_C) to get the three values.

For intrinsic recovery, take the graph of positive-deviation pairs (those with more common neighbors than 2^(n−2)). Its components are complete bipartite graphs on the two K-cosets in each L=t^rV coset, because the differences are exactly L minus K. The components and their bipartitions recover the two partitions. The graph of negative-deviation pairs similarly recovers the t^(r−1)V cosets as its components. This supplies a constraint on arbitrary support-graph isomorphisms, beyond the affine normalizer census, but does not assert that every graph isomorphism is affine. At n=8 the three counts are 56,64,72; at n=16 they are 16256,16384,16512.
