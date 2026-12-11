# The bidegree of toric Tor has an exact slot model and Gaussian limit

The [continued-fraction involution](./kaczynski_habiro_toric_tor_exact_involution_20261211.md) describes ungraded lengths. For the weight-one partner, [Shannon's terminal staircase](https://github.com/eliottcassidy2000/math/commit/99ee59ef1608a46ec50f27ef2d8af2d85aca9ed5) says that each terminal gap yields a shifted residue field. The missing shift information along the path is captured by a uniform walk on distinct marked slots. This gives explicit drift, covariance, and a proof that the Gaussian is genuinely two-dimensional outside the scalar and A-type families.

## An exact lift of the recurrent transition

Expand the row C into an ordered list of e slots. A slot of type j carries (h,t)=(i_j,t_j) from the continued-fraction chain. Write (h_u,t_u) for slot u in {1,...,e}, sorted by type (descending h, ascending t). Both coordinate sums are d, by telescoping the two continued-fraction recurrences with the end corrections in C.

A recurrent core state whose type is that of slot r uses the greedy list C-e_type(r). Realize one step by deleting slot r, then choosing one of the K=e-1 other slots s uniformly. That next slot is the new state. Its edge carries the bidegree shift

    L(r,s) = ( sum_{u>=s, u!=r} h_u , sum_{u<=s, u!=r} t_u ),  r!=s.

This is the coordinatewise lcm from the two consecutive generators. In the backwards greedy walk, the current generator starts at horizontal coordinate d-h_r; the previously consumed gaps subtract their horizontal coordinates and add their vertical coordinates. The lcm takes the horizontal coordinate before consuming s and the vertical coordinate after consuming it. The formula follows. Changing the marked slot r within the same type gives the same multiset of typed exits and shift labels: it still deletes exactly one identical consecutive slot and renumbers the remaining copies. Thus this is a lift of the actual bigraded syzygy recurrence, not a modification of its weights.

In stationarity the ordered pair (r,s) is uniform over distinct slots. Counting which slots occur in each sum gives the exact mean edge shift mu:

    mu_x = sum_u ((e-2)u+1) h_u / [e(e-1)],
    mu_y = sum_u ((e-2)(e+1-u)+1) t_u / [e(e-1)].

For example, for fixed u the first sum includes its h_u when s<=u and r!=u: there are e-1 choices of r for s=u and e-2 for each s<u.

## Covariance and its exact rank

Let W(r,s)=L(r,s)-mu, V=E[W W^T] for a uniform distinct pair, and let g_in(s)=E[W(r,s)|s], g_out(r)=E[W(r,s)|r]. Set M=e^(-1) sum_s g_in(s) g_out(s)^T. On mean-zero functions the slot transition is multiplication by -1/K. Conditioning the two edges on their facing slots therefore gives the exact lag-t cross covariance (-1/K)^(t-1) M for t>=1. For K>1 the covariance per step is

    Sigma = V + [K/(K+1)] (M+M^T).

The edge-sum central limit theorem follows directly from the finite-state martingale decomposition. For an edge from r to s, replace W by W+u(s)-u(r), where u=K g_out/(K+1); this martingale difference has conditional mean zero. The correction telescopes and is bounded, and the stationary chain is ergodic. The conditional quadratic variations converge to their stationary average; increments are bounded. This yields the Gaussian limit from any starting slot, with the covariance above. It also shows that a linear direction has zero variance exactly when its centered edge function is a coboundary: the associated martingale difference must be zero on every positive-probability edge.

The rank criterion is particularly simple. For r<s<t the difference of the forward and reverse three-cycle sums is (h_s,-t_s). The first and last slot vectors are differences of two-cycle sums: compare the pairs (1,3) and (2,3) for the first slot, and (1,e-1) and (1,e) for the last, with orientations summed in each pair. Thus all slot vectors (h_u,-t_u) are obtained from differences of equal-length closed paths. Any coboundary direction must annihilate every one of them. If at least two types occur, two such vectors are independent since h strictly decreases and t strictly increases along types. This happens in every nonscalar non-A quotient: the HJ chain then has at least two indices, and both ends occur. Hence Sigma has rank two. For the scalar quotient all slots have h=t=1, the sum of the two shift coordinates is identically e, and the closed-path difference is nonzero; the rank is one. The A-type case K=1 is a deterministic alternating chain with no square-root fluctuations.

## Passing from paths to the Tor group

Choose a bidegree of Tor_n(M_a,M_1) with probability proportional to its dimension. The initial marked transition is selected uniformly among the r_a gaps, each subsequent step among its K labeled exits, and the terminal factor among its K shifted residue-field summands. This is the exact labeled recurrence and has total multiplicity r_a K^n. The first and last choices shift the bidegree by O(1) for a fixed quotient. If the core starts in a zero-run, the transient exit time has a geometric tail: each transient row has exactly one outgoing transient choice, the reflected label, and its other K-1 exits are recurrent. Thus all initial transients also make an O_P(1) contribution and do not affect centering or the Gaussian. Consequently (bidegree - n mu)/sqrt(n) tends to the stated Gaussian. The finite lower-order corrections for other partners do not enter the weight-one proof.

This is a statement about the toric model, not about analytic Habiro geometry.
