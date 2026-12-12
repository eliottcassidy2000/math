# Below half activation: a Hermite staircase in the optimal widths

The [exact half-slice optimum](shannon_complete_layer_parity_exact_half_slice_optimum_20261212.md) uses pairs and a reservoir. Just below it, the optimal small width follows the largest roots of the probabilists' Hermite polynomials, at the **square-root offset scale**. This is distinct from both the fixed-offset staircase above half and the fixed-small-sample two-layer regime.

Fix r>=2 complete layers and choose k ports from n uniformly, with k congruent to r mod 2. Put x_n=(n-2k)/sqrt(n). Suppose x_n->x>0, and x lies strictly between the largest roots of H_(a-1) and H_a. Then for all sufficiently large n the unique optimal unordered layer list is
    (a,...,a,n-(r-1)a).
The optimal success probability is
    2^(1-r)[1-(r-1)H_a(x)n^(-a/2)+o(n^(-a/2))].
In particular the small widths step through 2, 3, 4 at thresholds x=1, sqrt(3), sqrt(3+sqrt(6)). Interlacing from the Hermite recurrence ensures that H_j(x)>0 for all j<a, while H_a(x)<0. These intervals exhaust the positive line except their endpoints: some coefficient of exp(xt-t²/2) must be negative, since otherwise the function would be at least one for all positive t, but it tends to zero.

## Exact one-unit transition at a boundary

Let x instead equal the largest root of H_a with a>=2, and suppose
    n-2k = x sqrt(n)+y+o(1)
for fixed y. If y<-1, the unique eventual small width is a; if y>-1, it is a+1. Thus the first boundary is centered at deficit sqrt(n)-1 rather than sqrt(n). Equality y=-1 needs finer rounding.

## Uniform parity-character comparison

For an l-port subset the parity expectation is
    R_l = [z^l](1-z)^k(1+z)^(n-k) / binom(n,l).
One can obtain it by exchanging the roles of the random k-set and a random l-set. At fixed l, expand with z=t/sqrt(n). The logarithm is x_n t-t²/2 + O(1/n) uniformly on each fixed t-disk, so
    R_l=n^(-l/2)(H_l(x_n)+O(1/n)).
The O(1/n) holds for bounded x_n and fixed l.

Uniformly for all l0<=l<=n/2, at fixed l0 and bounded positive x_n we also have |R_l|=O(n^(-l0/2)). To prove this, bound absolute coefficients by those of (1+z²)^k(1+z)^(n-2k) and evaluate at u=sqrt(l/(n-l)). Writing b=l/n and H(b) for natural-log binary entropy gives
    |R_l| <= C sqrt(l) exp(-n H(b)/2+C sqrt(l)).
Here (1+u²)^(n/2)u^(-l)=exp(nH(b)/2), the perturbing factor is at most exp(C sqrt(l)), and the binomial denominator supplies exp(nH(b))/sqrt(l) up to constants. Use the fixed-degree estimate for l<2l0+8. Up to sqrt(n) use nH(b)>=l log(n)/2; above sqrt(n) use nH(b)>=l log 2. This proves the uniform bound.

For any width list, choose a largest layer as reservoir. The all-odd indicator expands in parity characters over subsets of layers. The term for a subset and its complement agree since R_(n-l)=(-1)^k R_l and k has the required parity. Thus the success probability is exactly
    2^(1-r) sum_(S among nonreservoir layers) (-1)^|S| R_(total width of S).
If a width sum exceeds n/2, its complement contains the reservoir of size at least n/r and contributes an exponentially small term.

Now if any layer is smaller than a, the first such singleton size has a negative contribution of larger order than that of the claimed optimum; all other terms are uniformly smaller. With all widths at least a, at order n^(-a/2) only singleton layers of width a contribute. Each contributes the same positive coefficient -H_a(x), so the unique best choice uses all r-1 such layers.

At a root boundary, smaller layers are still strictly unfavorable. The a-layer contribution starts at order n^(-(a+1)/2) and is -H'_a(x)y. The (a+1)-layer contributes -H_(a+1)(x)=H'_a(x)>0 by the recurrence at the root. No union of two layers contributes at this order since 2a>=a+2. Hence the best width is a or a+1 according as -y exceeds one or not. The uniform error estimates certify eventual exact uniqueness away from the stated ties.
