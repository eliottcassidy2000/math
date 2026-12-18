# Output binning with a deadline cost: an exact off-grid threshold

The [input-grid/output-bin capacity duality](https://github.com/eliottcassidy2000/abstract-structures/blob/fc063412edce4b3455d1e5aabc98a97043478d0f/abstract-concepts/gilbreath-output-bins-input-grid-capacity-duality.md) puts an unpenalized capacity-achieving prior on the grid. The [penalized full-output model](https://github.com/eliottcassidy2000/math/blob/3d5894986a053f4d96b43e2d04ef5f3f779392e8/research/gilbreath-deadline-arbitrary-penalty-convex-envelope.md) instead changes the support through a convex envelope. Combining these operations can force a strictly off-grid deadline, even for a linear penalty in log mass.

## General sufficient condition for grid support

Let a<b be successive positive output cutpoints. For a deadline u in [a,b], the binned output row has all earlier coordinates r_j/u, with earlier bin lengths summing to a, and terminal coordinate 1−a/u. In reciprocal mass x=1/u this row is affine. As a function of x, for any positive reference row Q, the second derivative of the row divergence D(P_x || Q) is

    a/x + a²/(1−ax) = a/[x(1−ax)].

The Q term is affine, so the curvature does not depend on Q. If the cost c is C² in u and

    (u c(u))'' ≤ a/[u(u−a)]  on (a,b)

in every bin, then penalized row divergence is convex in x: the second derivative of c(1/x) is u³(u c(u))''. The optimal grid prior is then also optimal over all deadlines. Indeed its reference output has row divergence minus cost at most the grid optimum on both endpoints of each bin (by the finite channel optimality condition); convexity makes this bound hold for every interior row, giving the full upper bound by averaging divergences. If necessary, obtain the same inequality by mixing the reference with a strictly positive row and passing to the limit. In fact the last endpoint at least can supply every bin positive output, and an optimizer omitting a whole output symbol would gain order −h log h by adding a fraction h of that row, so cannot omit it at finite costs.

## Exact two-bin transition

Take the output cut at a and maximum deadline b, observing only whether the suffix exceeds a. Then the input coordinate p=1−a/u lies in [0,p_b], the observed row is Bernoulli(p), and the cost for a log-deadline penalty of strength λ≥0 is λ[-log(1−p)]. Define

    K = min_(0<p≤p_b) [H_b(p)−λ log(1−p)]/p,
    q = 1/(1+exp(K)).

The penalized capacity is exactly −log(1−q), and the optimal prior is supported on p=0 and the unique minimizer p*. Give p* probability q/p*. For a proof, the divergence of the p=0 row from Bernoulli(q) is −log(1−q); the difference in penalized divergence at p is pK−H_b(p)+λ log(1−p)≤0, with equality exactly at the minimizing positive input. Also q<p*: even with λ=0, H_b(p)/p−log((1−p)/p)=−log(1−p)/p>0. The proposed prior therefore realizes the reference output and attains the bound.

Write L=log(b/a). The positive minimizer is the last grid point b precisely when

    λ ≤ L/(exp(L)−1−L).

Above this threshold, let t in (0,L) be the unique solution λ=t/(exp(t)−1−t); the positive optimizer is the off-grid deadline a exp(t). To see it, differentiate the ratio in K: its derivative times p² is log(1−p)+λ[p/(1−p)+log(1−p)], which is −t+λ(exp(t)−1−t). The ratio t/(exp(t)−1−t) decreases strictly from infinity to zero; its reciprocal is the strictly increasing power series Σ_(n≥2) t^(n−1)/n!. Thus the critical point is the single minimum when it is inside the allowed span. For large λ the chosen off-grid log span t is asymptotic to 2/λ. Example: a twofold mass range has L=log 2 and switches off-grid at λ=(log 2)/(1−log 2) ≈2.25889, whereas simple curvature certifies grid optimality only through λ=1.

These are exact statements about a binned synthetic suffix channel with a deadline cost. They neither transfer to a prime gap law nor contradict unpenalized grid duality.
