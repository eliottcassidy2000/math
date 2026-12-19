# Digit reversal is optimal at every deterministic leaf budget

This strengthens the [power-of-d cut extremizers](euler-same-leaf-budget-opposite-reconstruction.md). For the full depth-n d-ary tree with stationary binary broadcast eigenvalue 0<λ<1, **every consecutive k-window in base-d digit-reversal order is an optimum named set of k leaves for the linear root estimate**, now for every integer k, not just powers of d. Windows may wrap. This assertion is about choosing the leaf set; the linear weights on it still have to be optimized and need not be uniform.

Use the resistance model from the earlier proof: an edge at depth j has r_j=(1−λ²)λ^(−2j)>0. The squared linear correlation is 1/(1+R) where R is effective resistance from the root to the selected leaves wired together. This follows by expanding the estimate in orthogonal edge innovations and minimizing the resulting unit-flow energy.

Let C_j(k) denote the maximum conductance of a descendant subtree rooted at depth j with k selected leaves. For a child conductor of value c the parent sees f(c)=c/(1+r_(j+1)c), because the edge is in series. This holds also for no read (c=0) and a read at that child (c=∞). Branches are in parallel. At j=n−1, C_j(k)=k/r_n for 0≤k≤d.

Inductively assume C_(j+1) is increasing and discretely concave: its successive increments are nonincreasing. Then B(k)=f(C_(j+1)(k)) also has nonincreasing increments, since f is increasing and concave. With k_i leaves under child i, the parent conductance is at most Σ B(k_i), attained by optimal choices independently in each child. If two k_i differ by at least two, moving one read from the larger to the smaller cannot lower that sum, by comparison of increments. For k=dq+s with 0≤s<d, this gives
```
C_j(k)=(d−s)B(q)+sB(q+1).
```
At full capacity omit the term with zero multiplier. Successive increments of C_j repeat each increment of B exactly d times; the induction closes. In fact for height at least two, B has strictly decreasing increments by strict concavity of f and positivity of child increments, so child counts differing by at least two are strictly suboptimal. Recurse at every visited node. Thus the optimum leaf sets are exactly those with child occupancies balanced to within one at each node.

In digit-reversal order, root labels from the first j levels specify residue classes of the display index modulo d^j. Within any one such class, the next labels alternate cyclically through all children. This remains true across a wrap since the full period is d^n. Every window therefore achieves the required local balance at every vertex, not just equal aggregate sizes at the root.

## Why this is different from the covariance omission bank

Former test: select individual leaves, and infer one unknown root state given the hierarchy. The conserved resource is unit flow, and the quadratic cost is minimized by evenly splitting it wherever possible. The two-level obstruction in the [covariance-bank follow-up](tree-covariance-d-ary-two-level-locality.md) instead selects *pairs* of leaves to infer the unknown hierarchy: a balanced leaf list is not a certificate for the named comparison bank. These are different quotients of the same marked tree, with different adjacency information.
