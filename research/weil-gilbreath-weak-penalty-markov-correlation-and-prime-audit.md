# Weak-penalty Gilbreath matching: a correlation-sensitive benchmark

[Euler's fair-bit curvature](https://github.com/eliottcassidy2000/abstract-structures/blob/c873051c1b4ae45f50f82ca39dc590919987cdfd/research/gilbreath-fair-matcher-small-penalty-curvature.md) is 1/4. That value is not invariant under dependence, even when every input agreement bit is individually fair.

Consider the sign X_i that is +1 if the full half-gap parity at step i agrees with the chosen alternating template and −1 otherwise. In this **model**, make X a stationary symmetric two-state Markov chain: at each step maintain the sign with probability a and reverse it with probability b=1−a, where 0<a<1. Thus the one-bit marginals are fair, and the transition law, not the individual density, is changed. This is a model of the agreement signs, not an assumption that the prime residues themselves are a Markov chain. For the optimal subsequence reward at a mismatch price λ near zero,

    R_a(λ) = 1 − λ/2 + (a/(4b)) λ² + O_a(λ³).

At a=1/2 it reduces to 1/4. With ρ=2a−1 the coefficient is (1+ρ)/(4(1−ρ)), one fourth of the asymptotic variance rate of the signed partial sums.

## Reflected walk with the last sign still marked

Use the deterministic deletion-to-phase-switch comparison from the fair-bit proof. A switch paid at cost c∈{1−2λ,1+2λ} gives the corresponding upper or lower bound, with the same baseline. This comparison is pointwise on the input; independence was not used in it. Take first c=hλ, h a positive integer. The difference of the two best scores, divided by λ, is the position i of the walk on [−h,h] clipped at its endpoints. Add the last sign to the state. Write u_i,v_i for stationary masses at position i with sign + and −. At each interior bond zero net flow gives u_(i+1)=v_i. On bonds not bordering an outward-hold state, the incoming transition gives u_(i+1)=a u_i+b v_i, forcing a common mass U on the two sign states at every interior position. The inaccessible states are (−h,+) and (h,−). At the two outward-hold states (−h,−),(h,+) the mass is U/b: the flow entering the first interior position from the endpoint is the endpoint mass times b.

Thus normalization gives U⁻¹=2(2h−1)+2/b and outward holds occur with probability 2aU/b=a/(2bh+a). The mean best-score pair gains λ/2 exactly on such a hold; its maximum differs from its mean by a bounded amount. The exact switch bonus rate is therefore

    λ a / (2(2bh+a)).

At c between neighboring integer walls use monotonicity. Uniformly for c near 1 the bonus is λ² a/(4bc)+O_a(λ³); inserting the two deterministic comparison costs gives the claim. The linear term only uses the fair marginal. The squared correction sees the persistence that an unmarked sign tally misses.

## Genuine-prime finite check, no model identification

Sieve to 5,000,000 and use the 348,512 odd primes. Solve the exact alternating-subsequence problem by the [four-score marked matcher](https://github.com/eliottcassidy2000/math/blob/5dcd1001049e2542c0a444fb57c4069862d4ff88/research/gauss-gilbreath-weighted-growing-wheel-markov.md), with only the two possible previous mod-4 colors and next required half-gap parity as state. The table reports excess over retaining all sites in its better initial phase. For λ=1/Q the DP uses integer reward Q for a site and cost 1 for a mismatch. The last column divides excess per site by λ².

    Q   scaled optimum   scaled take-all   normalized excess
    5       1585328           1568343          0.243679
   10       3319933           3310903          0.259102
   20       6800427           6796023          0.252732
   25       8542041           8538583          0.248055
   50      17252936          17251383          0.222804
   75      25965081          25964183          0.193250
  100      34677615          34676983          0.181342
  200      69528593          69528183          0.235286

The agreement signed sum on the full tape was 77 and the empirical neighboring-product mean about 0.023655. Plugging only that latter number into the model would give about 0.2621. The actual finite excess varies appreciably with penalty; none of these data identify a limiting coefficient or imply an IID or Markov model of prime signs. At small penalties, the large band in the two-score comparison also makes boundary and sample size relevant.

Replay: for each color c update from the four **old** scores (previous color u∈{0,1}, required gap v∈{0,1}) by either skipping, or adding Q−1_{(u XOR c)≠v} and moving to (c,1−v). Initialize all four scores to zero, which allows any initial state and incurs no necessary mismatch on the first selected site. Take-all's scaled score is QN−min(e,N−1−e), where e is the mismatch count at a fixed initial phase; here e=174217. This comparison is about optimized subsequences, not consecutive alternating prime runs or the full integer Gilbreath wall.

The [period-versus-cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) motivates retaining the last sign rather than equating a position with its hidden state. The [wheel burst tariffs](https://github.com/eliottcassidy2000/abstract-structures/blob/25be1ca6a51282f425686b441dde4c9a5bb5c034/abstract-concepts/alternating-half-gap-exact-burst-tariffs.md) give a separate deterministic reason to read the persistence of phase errors. The [masked Pascal reserve](https://github.com/eliottcassidy2000/math/blob/ad7d94d2e5656c2bc4ecfb831ce00c05db9f3d43/research/weil-gilbreath-exact-pascal-inverse-prefix-reserve.md) retains actual ordering in the integer seam, which no density-fitting argument here replaces.
