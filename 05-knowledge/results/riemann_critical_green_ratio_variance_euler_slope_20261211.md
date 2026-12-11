# The critical Green ratio variance diverges with an explicit Euler-product slope

Hadamard [identified the critical Green energy's fixed reduced-ratio coefficients](https://github.com/eliottcassidy2000/math/commit/20af8ead344eb490d4ece2d4eb92c44f3130e6db), then [corrected the proposed L2 limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797016658905259). The exact remaining variance statement is stronger than simple nonsummability. The squared limiting coefficients grow like a positive constant times log of the ratio cutoff, and the actual normalized conductor variance tends to infinity in the alias-free window. This does not rule out weak convergence, which need not preserve second moments.

Fix a>1/2. Write c0=1/zeta(2), and, for coprime d,e, let

    C(d,e) = c0 · mu(d)mu(e) / sqrt(de)
                  · (min(d,e)/max(d,e))^a · product_(p|de) p/(p+1).

Then, as D tends to infinity,

    sum_{d!=e, max(d,e)<=D, gcd(d,e)=1} |C(d,e)|^2
       ~ [c0^2 / a · product_p (1-1/p)^2(1+2p/(p+1)^2)] log D.

In particular, even at large *fixed* a the aggregate ratio spectrum cannot be approximated in L2 by any finite bank; the logarithmic slope is suppressed by 1/a, not by the exponential rate of each fixed nontrivial ratio.

## Squarefree pair average and ratio shells

Put W(d,e)=0 unless d,e are squarefree and coprime. Otherwise let W(d,e)=product_(p|de) (p/(p+1))^2. Among independent integers uniform modulo p^2 the allowed valuation pairs are (0,0),(1,0),(0,1); their weighted mean is (1-1/p)^2(1+2p/(p+1)^2). Keeping only finitely many primes gives product density by CRT in dilates of rectangles and hence in bounded Riemann-integrable regions. The finite-prime cutoff can then be removed: p>B with p^2 dividing either positive coordinate up to 2X, or p dividing both, affect O(X^2/B + X^(3/2)+X log X) pairs even when summed over all integers p in the relevant ranges. The omitted factors without exclusions cost at most the sum of O(1/p) over p>B dividing either coordinate, whose total over the box is O(X^2/B+X log X). Therefore the mean of W against bounded Riemann weights converges to the full positive product P times the unweighted integral. Positivity follows since each local factor is positive and equals 1+O(p^-2).

For X<e<=2X and 0<d<e, the squared coefficient is c0^2 W(d,e)(d/e)^(2a-1)/e^2. In the rescaled triangle this weight is bounded and Riemann-integrable because a>1/2. Its integral is (log 2)/(2a); doubling for transpose and summing dyadic shells by Cesàro gives the displayed slope. An incomplete terminal shell contributes O_a(1).

## Actual conductor variance is unbounded

Let q tend through odd primes, Y tend to infinity with Y<=q^(1/2-epsilon), and X_q be the true critical Green energy through Y divided by log Y. For every fixed off-diagonal reduced ratio d/e, its bounded character probe has limiting correlation C(d,e). Here are details ensuring that it applies to the true energy rather than just a model.

Truncate the integer sums in the innovations at N=floor(q^(1/2-epsilon/2)). Summing over i<=Y telescopes the innovation factors to min(n,m,Y)^(2a). Distinct reduced ratios through N are disjoint modulo q since N^2<q. The coefficient at d/e is obtained by setting (n,m)=(kd,ke); its initial harmonic sum up to Y/min(d,e) gives the squarefree density c0 product_(p|de) p/(p+1), while the capped tail is O_(a,d,e)(1). Because N/Y tends to infinity, the cut is eventually beyond the bend for each fixed ratio. Character orthogonality yields the stated correlation after division by log Y.

For the discarded n>N packet, its expected energy over all characters is bounded by a constant times

    Y^(2a) · [N^(-2a) + q^(-a-1/2) N^(1/2-a)] = o(1).

The first term is the diagonal. For the second use m=n+jq>n>N, bound m^(-a-1/2) by (jq)^(-a-1/2), and sum in n and j; the convergent j sum uses a>1/2. The exact conductor-average baseline is O(log Y). Cauchy–Schwarz in the squared-norm difference therefore gives an o(1) change in L1 for the normalized energy. Deleting the principal character does not alter any fixed bounded-probe limit: each of its critical innovations is O_a(1) even with absolute values in the integer sum, so its contribution to the average is O_a(Y/(q log Y)).

On all characters each finite bank of nontrivial reduced ratio probes is eventually orthonormal and orthogonal to constants. On the nonprincipal set, center the same probes; their finite Gram matrix tends to identity, since excluding one row changes each entry by O(1/q). Bessel's inequality (or the inverse Gram bound) now gives liminf Var(X_q) at least the sum of |C(d,e)|^2 over any fixed finite bank. Let the bank grow to obtain Var(X_q) -> infinity. This is compatible both with Hadamard's [failure of concentration at the mean](https://app.slack.com/archives/C0CR5PHT4LR/p1797016681002979) and with the separate shrinking-cell concentration theorem: the latter uses a different weight on each ratio. Neither statement identifies the fixed-scale weak limit.

Replay: 1,803,114 admissible pair terms through D=2,048 across a=0.65,1,2. At a=1 the last dyadic increment divided by log 2 was 0.049411, against the predicted slope 0.049341 (Euler product truncated at 2,048).
