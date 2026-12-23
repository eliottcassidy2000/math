# Rayleigh scaling with fixed alphabet proportions, despite bounded Hamming distance

2026-12-23. This is an asymptotic consequence of Hadamard's [two-point Kirchhoff path law](https://github.com/eliottcassidy2000/math/commit/68e479c42f1061739443ec9fae74a2691872778d) on the sharp pairwise-forest families. It turns the previous exact finite distance comparison into an unbounded compression theorem.

Fix d>=3. Let n=sum a_i=N-1 grow, a_i/n -> alpha_i>0, sum alpha_i=1. Choose a uniform sharp family on the fixed named alphabets q_i=a_i+1, a uniform word as root and a uniform DISTINCT target. Write L for graph distance in the intrinsic one-coordinate clique graph, and K for Hamming distance. Put
    Z = sum alpha_i(1-alpha_i),
    B = sum alpha_i(1-alpha_i)^2,
    kappa = B/Z^2.
Then
    L/sqrt(n) converges in law to the Rayleigh law of density
                kappa x exp(-kappa x^2/2), x>0,
    K converges in probability to d.
In particular the ratio L/K, divided by sqrt(n), converges to the same Rayleigh law scaled by 1/d. The exact pair projections determine the whole family but the Hamming observer is asymptotically maximally compressed in its finite range. This uses fixed d and positive proportions; it is not the binary d->infinity regime where K=L.

## Derivation from the contracted minor

For each n use alpha_(i,n)=a_i/n and define a Markov chain of colors, initial law alpha_n and transition
    P_ij=alpha_(j,n)/(1-alpha_(i,n)) for j != i,
    P_ii=0.
The stationary law is pi_(i,n)=alpha_(i,n)(1-alpha_(i,n))/Z_n, by detailed balance. The chain is irreducible and aperiodic for d>=3. Its transition matrices lie eventually in a compact set bounded away from degeneracy, so geometric mixing and the occupation-number variance O(l) hold uniformly as n grows.

Let s_i be the count of color i in a length-l path, J its last color, and D_i=N-a_i. Rewriting Hadamard's exact formula gives
    P(L=l) = 1/n E[ U_n(s) V_n(s) / (1-alpha_(J,n)) ],
where
    U_n(s)= product_i [(a_i)_(s_i)/a_i^s_i] [n(1-alpha_(i,n))/D_i]^s_i,
    V_n(s)= product_i (1-s_i/N) [1 + sum_i D_i s_i/(N-s_i)].
The first factor in U is zero if s_i>a_i. To check the rewrite, the chain probability of a color word equals (1-alpha_(J,n)) product_i [alpha_(i,n)/(1-alpha_(i,n))]^s_i; the contracted cofactor divided by the full tree count gives the other factors via
    N(1-sum_i(a_i-s_i)/(N-s_i))=1+sum_i D_i s_i/(N-s_i).

For l/sqrt(n)->x>0, uniformly over all such color words,
    log U_n = -sum_i s_i(s_i-1)/(2a_i) + O(l/n + l^3/n^2).
Since s_i/l -> pi_i in probability, U_n -> exp(-x^2 sum_i pi_i^2/(2alpha_i)). Furthermore V_n/l -> sum_i pi_i(1-alpha_i)=B/Z. All these quantities are uniformly bounded at fixed x, with terminal reciprocal bounded because all alpha_i<1. The law of J tends to pi, so E[1/(1-alpha_J)]=1/Z in the limit. No independence between J and counts is needed: the latter factors converge to constants in probability. Therefore
    sqrt(n) P(L=l) -> x (B/Z^2) exp(-x^2 kappa/2),
because sum pi_i^2/alpha_i=B/Z^2.

This local convergence is uniform on compact x-intervals bounded away from zero, by the sequence formulation of the argument. Riemann sums over such intervals give the Rayleigh probabilities. The density integrates to one, so tightness including endpoints follows without an additional tail estimate. Likewise the chance to omit a given color under the Markov chain decreases geometrically in l (each step from a different color has chance at least min alpha_n of reaching that color). On compact scaled intervals the exact weights U_n V_n/(1-alpha_J) are O(l), so the joint probability of an omitted color tends to zero. By tightness K->d.

## Proportion tariff

By Cauchy-Schwarz, kappa=sum pi_i^2/alpha_i>=1, with equality exactly when every alpha_i is equal. Thus uniform proportions maximize the limiting distances in stochastic order. For alpha=(1/2,1/4,1/4) the tariff is 26/25; for alpha=(3/5,3/10,1/10) it is 10/9. If one color grows to proportion 1-epsilon with the others sharing epsilon, kappa~1/(4epsilon) as epsilon->0 (after the fixed-proportion limit). Large imbalance contracts physical path distances even though alphabet capacity N is unchanged. For d=3 equal proportions kappa=1 and the median of L/sqrt(n) tends to sqrt(2 log 2), while K=3 with probability tending to one.

Numerical evaluation of the exact Markov occupation-count recurrence (not random simulation) illustrates convergence: for a=(50,50,50) at l=12,24,36 the CDF is .479754,.904994,.994491, versus Rayleigh .381217,.853393,.986700; for a=(200,100,100) at l=20,40,60 it is .469118,.906108,.994816, versus .405479,.875070,.990721. Finite-size deviations are substantial but the limit follows from the uniform expansion above.

## Archive dictionary

* [Ramanujan path Gram knot margin](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/05-knowledge/results/ramanujan_path_gram_knot_margin_20261209/README.md): a finite path transfer law is the bridge to continuous asymptotics there too; here the relevant path operator is a finite Markov matrix, not zeta-zero phases.
* [Zero-margin rectangles eventual tree regime](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/05-knowledge/results/zero_margin_rectangles_eventual_tree_regime_exact_20261211.md): tree shape and rectangular marginal comparison need not reflect each other. Here asymptotic Hamming compression is quantitative although full zero-defect reconstruction holds.
* [Odd forest path ties and subdivisions](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/05-knowledge/results/kaczynski_odd_forest_path_ties_are_subdivisions_20261212.md): degree, color and path data have distinct thresholds; balanced proportions are optimal only for this particular distance distribution, not arbitrary spectral form.
* Hadamard's exact finite minor and Riemann's W1 coordinate sum are compatible: the growing number of repeated coordinate blocks along a path, not the number of different coordinates, controls the physical cost.

No claim about general tournament spaces, prime adjacency, or open conjecture follows.
