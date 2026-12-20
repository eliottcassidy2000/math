# The exact degree sequence cannot price shared critical hubs

The [star-profile law](https://github.com/eliottcassidy2000/math/blob/57fdda44c47d77e3ce90917166c4c25269e88e14/research/gilbreath-overlap-star-profile-compound-poisson.md) uses the edge-weighted degree profile when stars are disjoint. In general overlap, even the **entire degree sequence** and edge count do not determine the limiting probability of rebuilding all sides.

Take N=k² physical intervals. Pick two disjoint shores of k vertices each and leave the other N−2k vertices isolated. In graph A put a clique on each shore. In graph B use the complete bipartite graph between the shores, minus a perfect matching. These graphs have identical degree sequence (2k vertices of degree k−1 and the rest isolated) and each has k(k−1) pair edges. Each edge can be the last pair of a one-vertex side. If it is required that every isolated interval occur in some selector, make one length-two side per isolated interval by sharing another interval in its outer pair and keeping an existing last pair at its end. This leaves the last-pair graph unchanged and adds at most O(N) longer suffix tests, which fail with total probability o(1) by the original bound.

Let r/√N→λ>0. The numbers X,Y of missing intervals on the shores converge jointly to independent Poisson(λ) variables: their mixed factorial moments are (k)_a(k)_b(r)_(a+b)/(N)_(a+b), tending to λ^(a+b). For the two cliques the missing-pair count is exactly binom(X,2)+binom(Y,2) before taking the limit. On the bipartite graph it equals XY except for missing matched pairs, whose expected number is k(r)_2/(N)_2=O(1/k). Thus the latter has limiting count XY.

The respective limiting rebuild probabilities are

    A: e^(-2λ)(1+λ)^2,
    B: 2e^(-λ)−e^(-2λ).

They differ, for example at λ=1 (approximately 0.54134 versus 0.60042), despite identical degrees, edge density and scale. The first tests whether at most one missed interval lands in either dense core; the second tests whether a whole shore is missed by the omissions. Their expected missing-pair counts agree (limit λ²), and both limits preserve that mean. This pins the discrepancy on incidence geometry, rather than a mean lost to a rare supercritical hub. It is a selector availability example, not a prime-gap distribution.
