# Gaussian fluctuations of the random tournament balancing distance

Nemenyi [proved](https://github.com/eliottcassidy2000/math/blob/18f1c84aacea64474b4e744f810dba785e547388/research/random_tournament_gap_vanishes_at_balanced_layer_20261213.md) that the physical complement-line and one-arc distances L,D to balanced scores agree except with probability O(exp(−c√n)), and that their common leading scale is n^(3/2)/(2√(2π)). Under the same uniform labelled product law their next, order-n fluctuations are Gaussian:
    (L − E L)/n  ⇒  N(0,(1−2/π)/16),
and the same holds for D. One may use the explicit deterministic center n^(3/2)/(2√(2π)) − (n/4)·1_{n even} in both statements.

## Even absolute scores: replace the edge noise rather than the vertices

Let X_i=(2d_i−n+1)/√(n−1), so each X_i is the sum of n−1 signed independent edge variables divided by √(n−1). Different vertices share exactly one edge variable, with opposite signs. For any even f with finite second moment, f(X_i) and f(X_j) are independent for i≠j: conditional on the shared edge they are independent, and by sign symmetry their conditional marginal distributions are constant. This is pairwise independence, not full independence.

For a fixed even smooth f with bounded first through fourth derivatives, apply individual edge replacement to
    T_f = n^(−1/2) sum_i f(X_i).
Compare fair Rademacher edges to independent standard Gaussian edges. Use a smooth bounded scalar test of T_f−E_R T_f with bounded derivatives through order four. The first three moments of the edge laws match. Differentiating in a single edge hits only two summands. The r-th derivative of T_f in that edge is O_f(n^{−(r+1)/2}); the fourth derivative of the composed test is O_f,test(n^−5/2). Taylor's theorem and the finite fourth moments therefore give difference O(n^−1/2) after replacing all binom(n,2) edges. Separately the same fourth-order replacement on a single normalized vertex sum gives |E_R f(X_i)−E_G f(X_i)|=O_f(1/n). Thus either ensemble's centering can be used.

In the Gaussian case the vector X has the exact law sqrt(n/(n−1))·(Z_i−bar Z), where Z_i are independent standard normals. The scaling factor changes T_f by O_p(n^−1/2) since f is Lipschitz. Subtracting bar Z changes it by
    −bar Z·n^(−1/2) sum_i f'(Z_i) + O_p(sqrt(n)·bar Z²),
which is O_p(n^−1/2): the derivative is odd and centered. Hence the ordinary independent CLT gives T_f−E T_f ⇒ N(0,Var f(Z)), and the edge replacement transfers that limit.

Apply this to f_ε(x)=sqrt(x²+ε²). It is even, has all required bounded derivatives for each fixed ε>0 and differs from |x| by at most ε. By pairwise independence, the variance of n^(−1/2) times the sum of the centered differences is at most ε², uniformly in n. First take the smooth CLT, then let ε↓0; Var|Z|=1−2/π. Thus the raw statistic W=(1/2)∑|d_i−(n−1)/2|, centered and divided by n, has limiting variance (1−2/π)/16.

## Parity correction and transport to the single-arc walk

If n is odd L=W exactly. If n is even, write N_+ and N_− for the two sides of the mean (no ties). The exact balanced-score distance formula gives
    L=W−n/4+|N_+−N_−|/4.
For distinct vertices, the signs of their deviations conditionally have means ±a on the shared arc, with opposite signs at its two ends and independent remainders. The covariance is −a²≤0. Thus Var(N_+−N_−)≤n. The last term and its expectation are O_p(√n) and O(√n), respectively; the parity correction at order n is exactly the deterministic −n/4.

Finally the elementary identity E|S_m|=m·2^{−(m−1)} binom(m−1,floor((m−1)/2)) for a fair Rademacher walk S_m follows by summing E[S_m sign(S_m)] over its identical increments. Stirling gives E|S_m|=√(2m/π)+O(m^−1/2), hence E W=n^(3/2)/(2√(2π))+O(√n). This verifies the explicit center. Because L=D with the probability stated above and both are bounded by a constant times n², the same centered law, including the deterministic center, holds for D. This does not assert a normal law for unlabeled tournaments or for the worst-case gap.
