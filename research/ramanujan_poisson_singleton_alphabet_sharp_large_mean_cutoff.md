# The higher-occupancy Poisson alphabet cutoff is 3λ, not just finite

The [pilot singleton theorem](https://github.com/eliottcassidy2000/math/blob/ba7d78118c19c54bdb10aaa538cae54727021adc/research/pilot-poisson-all-alphabets-factorial-quantization-gap.md) resolves 0<λ≤1 and gives eventual optimality at every fixed λ. Here the mean λ can itself grow. Let k=b−1 for a b-symbol report. There is a real threshold n_*(λ) such that, for all sufficiently large λ and k≥11λ/4, the partition into singleton counts 0,…,k−1 and one upper tail is optimal exactly when k≥n_*(λ). It is uniquely optimal for k>n_*(λ). The threshold satisfies
```
n_*(λ) = 3λ − 2 + 1/λ + O(λ^−2).
```
In particular the least alphabet size beyond which the rule is always optimal is 1+ceil(n_*(λ)), even though the mass lost at the first unresolved count can be very small. This is a population quantization theorem for Poisson occupancy, not a higher-density urn TV theorem.

## Price a skipped boundary by an adjacent-pair merge

Write p_j=Pr(X=j), L_k for the squared loss of pooling counts k,k+1,…, and D_j=p_j p_(j+1)/(p_j+p_(j+1)). A finite interval cell has loss at least the sum of D_j over all its internal adjacent boundaries. To see this, let μ be its centroid. For each adjacent pair lying entirely on one side of μ, charge its D_j to the farther endpoint: the squared displacement to μ is at least one there and the endpoint weight is at least D_j. Each farther endpoint is used at most once. The pair straddling μ, if present, can charge both of its endpoints jointly, since their minimum possible combined loss is D_j. Neither was charged as a farther endpoint; if μ is itself an endpoint, assign it to either side of the straddling pair. This proof is also a weighted interval inequality, independent of the Poisson law.

Let an alternative interval partition have its final tail starting at l≥k. Its k finite cells merge l−k boundaries j_1<…<j_(l−k), with j_i≤k+i−2. The comparison against the singleton rule is then
```
  alternative loss − L_k ≥ Σ_i [D_(j_i) − (L_(k+i−1)−L_(k+i))].
```
Thus a sufficient condition is min_(j≤n−1)D_j≥L_n−L_(n+1) for all n≥k. The immediate merge of k−1,k while splitting off that tail step shows that D_(k−1)≥L_k−L_(k+1) is necessary. Interval optimality follows by assigning to nearest conditional centroids and recentering.

For the Poisson pmf, D_(j+1)/D_j=λ(j+1+λ)/((j+1)(j+2+λ)), so the D_j are unimodal and the prefix minimum is at j=0 or j=n−1. For n≥11λ/4 and large λ, the first endpoint never obstructs: D_0/p_0=λ/(1+λ)→1, while p_n/p_0=λ^n/n!≤(eλ/n)^n decays uniformly exponentially, and (L_n−L_(n+1))/p_n is bounded by the geometric ratio bound below. This proves that only the near-tail endpoint can matter.

## The single local comparison is monotone

For real n in the tail set r_l=λ^l/[(n+1)…(n+l)], Q=Σ_(l≥1) r_l, and A=Σ_(l≥1) l r_l. The between-centroid loss identity gives, at integer n,
```
 (L_n−L_(n+1))/p_n = A²/[Q(1+Q)] = Q/(1+Q) · (A/Q)²,
 D_(n−1)/p_n = 1/(1+λ/n).
```
Both expressions on the right extend to real n>0. In the first, Q decreases strictly with n. The conditional mean A/Q also decreases: for two different n, the ratios of the r_l decrease with l when n increases, giving likelihood-ratio ordering. The second expression increases. Thus once the last local comparison is won, all later comparisons are won too, and the necessary condition is sufficient throughout the stated region. Both signs occur there for large λ, by the expansion below. Strictness above the root gives the unique interval optimum. Uniqueness among all partitions follows because the singleton centroids and the tail centroid have no integer midpoint ties: the last centroid lies strictly between k and k+1 by comparison with a geometric excess of ratio at most λ/(k+1)<1/2.

For every sufficiently large **fixed** alphabet, this is also a single global transition as λ varies, with no re-entry of the singleton regime. Both Q and A/Q increase strictly in λ at fixed n, by the same likelihood-ratio ordering in the opposite direction, whereas 1/(1+λ/n) decreases. Once the local test fails, it is always a witness against singleton optimality at larger λ, even outside the region where the sufficient condition was applied. Below the crossing, n≥11λ/4; the D_0 estimate is uniform for λ≥1 and all sufficiently large n since D_0/p_0≥1/2 and p_n/p_0≤(4e/11)^n. The fixed-pilot theorem handles λ≤1. Thus with b fixed the exact threshold is the unique local equality and is λ_b=(b+1)/3−1/b+O(b^−2). This agrees with the independently obtained [local crossing and post-transition competitor](https://github.com/eliottcassidy2000/math/blob/89553af3d93b19a1ebf6d4cb0c6ae615788705b0/research/poisson-growing-mean-singleton-pilot-transition.md). The additional conclusion here is global no re-entry, via the boundary-sum tariff and monotonicity.

## The bounded-width transition

For n=3λ+a with bounded a, the normalized difference of the two quantities is
```
 (L_n−L_(n+1)−D_(n−1))/p_n = −27(a+2)/(16n)+O(n^−2).
```
For the second term evaluate at n₀=3λ−2, h=1/n₀. Expand
```
 r_l = 3^(−l) [1 + h A_l + h² B_l + O(h³ poly(l))],
 A_l = 2l − l(l+1)/2,
 B_l = A_l²/2 − 2l + l(l+1)(2l+1)/12.
```
Powers of l are summable against a geometric majorant; for example truncate at l≤n^(1/4) for the Taylor expansion and bound the rest geometrically. Summing gives Q=1/2+3h/8+3h²/32+O(h³) and A=3/4+3h/16+165h²/64+O(h³). Consequently A²/[Q(1+Q)] is 3/4−3h/8+21h²/4+O(h³); subtract 1/(1+λ/n₀)=3/4−3h/8+3h²/16+O(h³), leaving 81h²/16+O(h³). More generally at n=n₀+B/n₀ for bounded B, the second-order coefficient changes by −27B/16 (from the first-order formula or by expanding r_l directly). The sign crosses at B=3+O(1/n₀), giving n_*=3λ−2+3/n₀+O(n₀^−2).

The first-order formula also follows from r_l≈t^l[1−l(l+1)/(2n)] with t=λ/n. The limiting difference is t/(1−t)²−1/(1+t), with derivative 81/16 at t=1/3; the O(1/n) term at that t is −27/(8n). As a numerical control, direct evaluation of the positive series gives n_*≈28.088373 at λ=10, 298.009855 at λ=100, and 2998.000999 at λ=1000.

The distinction from the [feedback budget](https://github.com/eliottcassidy2000/math/blob/8929a1a5739e5561cd8660f2aed2589c759ff296/research/ramanujan_adaptive_port_pooling_reinforcement_tariff.md) is exact: this prices a static scalar quantizer, not a sequence of projections reacting to earlier reports. The [boundary-cost transport method](https://github.com/eliottcassidy2000/math/blob/9adaa6b7600b5e8833e26b2fba81ca56e2eeade7/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md) is a structural parallel: replace globally many overlapping constraints by certified contributions at their boundaries. It does not transfer occupancy probabilities to prime slabs.
