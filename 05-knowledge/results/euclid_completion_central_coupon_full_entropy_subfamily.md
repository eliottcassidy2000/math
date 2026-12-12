# A full-entropy subfamily at the central coupon crossover

In the twisted completion cube at
```
v_m=V_r/2^m ∼ κ/m²,    κ>0,
```
there are deterministic subfamilies of K_m=2^(m−o(m)) full twisted classes with the exact **fixed-size** coupon window. At n=floor((log K_m+x)/(2m v_m)) independent uniform roots, the number of uncovered subfamily classes tends to Poisson(e^(−x)). With a Poisson bank of the same (unrounded) mean, the limit is mixed Poisson with intensity exp(−x−σZ), Z standard Gaussian and σ²=2κ log 2. This extends the [near-exponential subfamily](https://github.com/eliottcassidy2000/math/commit/b9c6f0a41e448836e72378b98d285052e36301b8) and the [small-rate exponential construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797059083536949). The subfamily still has vanishing fraction of all classes; there is no full-cube claim.

## Packing without making all tuples generic

Set δ_m=10 log log m/log m and take K_0=floor(exp(m(log 2−2H(δ_m)))) random words, with H binary entropy in natural logs. Delete every word with bad internal non-antipodal normalized correlation (greater in magnitude than u_0=log m/sqrt(m)). For a uniformly random word that cost is o(1) in probability: each signed cyclic correlation at a nonidentity/noncomplement shift has mean zero and changing a bit changes at most two terms. Bounded differences and a union bound handle all shifts. Also delete both endpoints of any pair of words whose signed orbits have centers at distance <δ_m m. The expected fraction lost here is at most K_0·O(m²) exp(−m(log 2−H(δ_m)))=o(1), by Hamming-ball volume for independent centers. This ensures full distinct classes with any cross absolute correlation at most 1−2δ_m (both orientations of each center are present).

For an independent pair of random words, the probability any cross correlation exceeds u is at most O(m²) exp(−mu²/2). By Markov, the retained deterministic family can simultaneously have size (1−o(1))K_0, fraction o(1) of pairs exceeding u_0, and fraction at most exp(−m/(5log²m)) exceeding 1/log m. Deleting o(K_0) words does not materially increase either fraction. The same bounds with only a constant factor hold for the fractions of fixed-length distinct tuples that contain such a pair. This procedure uses a bound on the fraction of conflicting vertices rather than requiring no conflict in the original random sample.

## High overlaps are sparse inside an orbit pair

Fix a unit sign center x and an orbit all of whose internal non-antipodal correlations are ≤u_0 in magnitude. Among its antipodal pairs, take one orientation y_i at each absolute correlation ≥τ, oriented to be positive. Then
```
(qτ)² ≤ ||Σ_i y_i||² ≤ q + q(q−1)u_0
```
for q such pairs. At any fixed τ>0 this bounds q by a constant as m grows. Hence only O_τ(m) center pairs in two retained orbits have correlation larger than τ, not O(m²). This allows δ_m to tend slowly to zero while still paying for even the most correlated allowed tuples.

## Three tuple estimates

Write A=m−2r. Binomial moderate deviations at v_m∼κ/m² give A²/m=4log m−log log m+O(1). For correlations up to u_0, the two-cap probability is uniformly (1+o(1))v_m²; for correlations up to 1/log m it is O(v_m²). For clarity, split the two sign scores into the independent agreement and disagreement sums, of lengths (1+ρ)m/2 and (1−ρ)m/2. Stirling's local Gaussian approximation is multiplicative 1+o(1) on O(sqrt(m log m)) windows, with tail outside sufficiently enlarged windows negligible compared to v_m². In standardized variables the mesh O(m^(−1/2)) is negligible compared with the tail scale (log m)^(−1/2); comparing each cell and shifting the cap threshold by one mesh unit costs 1+o(1). The bivariate Gaussian density on these windows differs from its independent counterpart by a factor exp(O(|ρ|log m)), giving both assertions. For larger positive bounds ρ use the simpler Chernoff bound exp(−A²/(m(1+ρ))) for the sum of the two scores. It holds also as an upper bound when the actual correlation is negative. An antipodal pair of caps is disjoint.

For a fixed t-tuple with all correlations up to u_0 except its antipodal pairs, every triple intersection probability is m^(−6+o(1)) by Chernoff on the sum of its three scores (variance at most (3+o(1))m). Thus, writing s=2tm, its union fraction is
```
U = s v_m − C(s,2) v_m² + o(m^(−2)).
```
The O(m) antipodal pairs affect only the error. Consequently −log(1−U)=s v_m+o(m^(−2)): fixed-size sampling returns the pair-overlap term. Its joint miss probability is K_m^(−t)e^(−tx)(1+o(1)).

For a nongeneric tuple with maximal correlation ≤1/log m, the two-cap O(v_m²) and Bonferroni bound its miss by O_t(K_m^(−t)). Its fraction is o(1).

For a tuple exceeding 1/log m, first charge the at most O(m²) pairs with correlation ≤τ=1/4. At n=Θ(m²), their total possible upward correction to the log miss is O(m^(4−4/(1+τ)+o(1)))=m^(4/5+o(1)). The O(m) higher-correlation pairs have maximal correlation 1−2δ_m. Their correction is bounded by
```
O(m³ exp(−A²/[2m(1−δ_m)])) = o(m/log² m).
```
Indeed the exponent of m after multiplying by m³ is 1−2δ_m/(1−δ_m), and the remaining logarithmic factor from A²/m is at most O(log m). Thus each such tuple contributes at most K_m^(−t) exp(o(m/log²m)), paid for by its exp(−m/(5log²m)) fraction. All these counts are for the deterministic family chosen above.

The fixed-bank factorial moments converge to those of Poisson(e^(−x)), and the Poisson law is moment-determinate. In the Poisson bank, conditional on its realized sample size, the fixed window applies. The random effective x is 2m v_m times that count minus log K_m, with limiting variance 2κ log 2 by the ordinary Poisson CLT. Monotonicity of the uncovered-count cdf in bank size upgrades fixed-x convergence to compact-uniform convergence and yields the stated mixed limit. This avoids trying to identify a lognormal mixture by its factorial moments.
