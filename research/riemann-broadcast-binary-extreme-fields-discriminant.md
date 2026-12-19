# Binary broadcast: the full-boundary tilt envelope has a quadratic test

Sharpen the side-field ceiling in [Erdős's two-edge compatibility bound](erdos-tree-broadcast-saturated-fork-two-edge-bound.md). Consider a positive binary channel with rows (a,p),(q,b), a=1−p, b=1−q, lambda=1−p−q>0. For any fixed adaptive history of reads at generation h below a vertex, its likelihood ratio R for state 1 versus 0 lies between the ratios from the two fully observed constant boundaries of depth h. This includes all feasible partial observations: start the likelihood ratio for a leaf at 0, infinity, or 1 (unobserved), propagate it through (q+bR)/(a+pR), and multiply contributions of children. The propagation is increasing since lambda>0. The choices made by the policy add no information once the transcript is fixed.

Thus start R_0^-=0 and R_0^+=infinity and iterate
```
R_(h+1)^± = [(q+bR_h^±)/(a+pR_h^±)]².
```
The lower iterates increase, the upper iterates decrease, and their limits are the smallest and largest positive fixed points. Both extrema at every depth are attained by full constant boundary observations. The monotonicity proof also extends to a single fork: with one side branch on the binary tree and h edges from the fork to the observed generation, its exact extremes are (q+bR_(h−1)^±)/(a+pR_(h−1)^±), which can replace the depth-free interval in the two-edge bound.

Put s=sqrt(R)>0. The fixed point polynomial factors as
```
p s³ − b s² + a s − q = (s−1)(p s² − lambda s + q).
```
Therefore when lambda²<4pq the two boundary limits both equal 1. When lambda²≥4pq include the positive roots (lambda±sqrt(lambda²−4pq))/(2p), as well as 1, and take the square of their minimum and maximum for the exact limiting envelope. In the strict-inequality uniqueness regime lambda<1/2 since 2sqrt(pq)≤1−lambda. The map's derivative at 1 is 2lambda<1, so the extrema approach 1 geometrically, with constants depending only on the channel.

In that regime even an arbitrarily long read history produces a uniform next-leaf conditional TV bound O_K(lambda^n): the tilt into a path vertex at remaining depth h≥1 is at most the full depth-h envelope and differs from 1 by O_K(t^h) for some t<1. The normalized edge's contraction is lambda+O_K(t^h); the product over h is bounded by a constant times lambda^n because the relative corrections are summable. The final unread edge is untilted. In particular for Erdős's example p=1/4000, q=99/100, lambda²<4pq, so its unlimited-history upper exponent can drop all the way to lambda. This is a statement about per-read influence and the exact extremal fields, not a new nonreconstruction regime (the proof uses 2lambda<1).

For outside the strict-inequality regime, the same recursion still gives exact finite envelopes; individual depth envelopes do not by themselves prove all desired tilts can be jointly achieved along one intended path.
