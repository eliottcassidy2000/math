# Even dense branching marks cannot buy early tilts with subexponentially many reads

Consider a fixed strictly positive binary broadcast channel K with correlation lambda=1−p−q in (0,1), and its maximal column-tilted Dobrushin coefficient rho in [lambda,1), as in [Euler's asymmetric bound](euler-broadcast-asymmetric-adaptive-contraction.md). Complement [Shannon's placement bound](shannon-asymmetric-broadcast-branch-witness-budget.md): conditioning on m earlier depth-n labels cannot produce order-one tilts until the unread leaf's remaining depth is O(log m).

For a vertex at depth j<n, let L_j be the log likelihood ratio of observed labels below that vertex, conditional on its state; use zero for an empty subtree. At the parent of any observed leaf the contribution of that leaf has absolute value at most C_K, the largest absolute log ratio of the two entries in a column of K. For a finite child message x, propagation across an edge sends it to
```
f(x)=log[(K(1,0)+K(1,1)exp(x))/(K(0,0)+K(0,1)exp(x))].
```
This function has f(0)=0 and its derivative is the difference of the two column-tilted probabilities of state 1. Hence |f(x)|≤rho |x|. Independent descendant subtrees add log messages given the vertex. Inducting from depth n−1 gives |L_j|≤C_K m rho^(n−j−1). This is uniform over feasible adaptive transcripts: once the history is fixed, the next chosen location and the previous locations add no further constraints beyond the observed labels and the policy's independent random seed.

The edge entering a vertex on the next leaf's path is tilted by the evidence below that vertex. Its binary TV contraction is at most rho, and is at most lambda+O_K(|L_j|) by smoothness near zero. Put
```
ell=min(n, 1+ceil(log(max(1,m)*max(2,n)^2)/log(1/rho))).
```
On the first n−ell edges, the likelihood ratio bound is O_K(n^−2), so their contraction product is O_K(lambda^(n−ell)); the remaining ell edges cost at most rho^ell. Thus the next read's conditional TV is at most
```
[min of rho^n and O_K(lambda^(n−ell)rho^ell)].
```
For m=exp(o(n)) this is exp(n log(lambda)+o(n)), uniformly over transcripts. In particular even polynomially many prior leaves, densely distributed across depths, cannot improve the single-read exponent. More generally if p≠q and a history attains rho^n exp(−o(n)), this bound forces ell≥n−o(n), so m≥rho^(−n+o(n)). This is an exponential necessary history size for approaching the one-edge upper exponent, not a sufficient strategy or the full asymmetric adaptive sampling exponent.
