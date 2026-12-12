# The tolerant divisor coupon law reaches m/(log m)^2

The [fixed square-root-radius theorem](https://github.com/eliottcassidy2000/math/commit/1162636a53a25ae81ffd3eaf64e6e829ca966b82) and the [orbit-by-orbit close-shift argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797058082560589) can be combined with a short-bank trimming step. This gives the same **relative** divisor coverage law, for fixed x at every length, for
```
1 ≤ r,    ε=r/m→0,    ε (log m)^2 / log(1/ε) → 0.
```
In particular r≤m/(log m)^2 works (r=0 is the original exact-hit law). It is a sufficient range, not a sharp radius threshold. Use the previous notation: V_r is the Hamming-ball volume, T the signed shift with T^m=−I, and N_d the count of primitive classes of half-period d (m/d odd). At Poisson mean Λ=2^(m−1)(log N_m+x)/(mV_r), the coverage probability is
```
(1+o(1)) exp(−e^(−x)) ∏_(d proper|m, m/d odd) (1−2^(−d))^N_d.
```
The fixed-size bank has the same relative asymptotic.

## 1. A large-distance bound with a growing cutoff

Write q=r/(m−r+1)≤2ε for all large m. For a uniform point of B_r(x), the chance of lying at least s shells inside its ball is at most 2q^s for small ε (successive binomial ratios). If it is not that deep, to land also in B_r(y) for centers at distance j≥8s requires at least 3j/8 of the j differing coordinates to be flipped. Conditional on the shell, the support is uniform and has size ≤r. A specified k-set is contained with probability at most ε^k, hence the latter event has probability at most 2^j ε^(3j/8). For small ε this is at most (2ε)^s uniformly for j≥8s. Consequently the intersection ratio is O((2ε)^s), uniformly also for growing s. The bound O(ε) for any two distinct centers comes from the ordinary first-shell/first-moment estimate.

Choose s=ceil(3 log m/log(1/ε)) and J=8s. For any orbit, all shifts at distances >J together have total intersection ratio o(1). At most M near shifts (including identity) contribute O(Mε). Cauchy–Schwarz therefore bounds the orbit union as a fraction of its disjoint volume from below by 1/(1+C M ε+o(1)).

## 2. Count near-shift exceptions by their own M

For each d>R=m^(1/4) discard classes with a nonidentity shift at distance ≤4r. The estimated probability any discarded class is missed is negligible even relative to the short factor.

If M is bounded by a fixed constant, the volume fraction is 1−o(1). The old count for a shift at distance ≤4r uses at most floor(4rd/m) defects in the length-d primitive block. Even monodromy of a nonidentity near-shift forces a permutation order at least three, so there are at most d/3 cycles; odd monodromy requires a defect on each cycle and thus has o(d) cycles. Specifying the defects and one bit per cycle counts at most 2^(d/3) exp(O(d ε log(1/ε)+log m)) words. This is paid for by the miss exponent (log 2+o(1))d.

For larger M use dyadic buckets M_0≤M<2M_0, with M_0≥8. Near shifts have distinct residues mod d (complementary shifts cannot both be near). Two have circular spacing at most d/M, giving a nonidentity difference with gcd at most d/M_0 and physical distance at most 2J. Thus the count in that bucket is at most 2^(d/M_0) exp(O(J log m)), including the possible shifts, choices of defects and one bit per cycle. The log miss probability is at most −(log 2+o(1))d/(1+2C M_0 ε+o(1)). For large m the latter magnitude is at least twice (log 2)d/M_0. After paying for the orbit choices the available exponent is Ω(d/(1+M_0 ε))=Ω(min(d,1/ε)). This dominates J log m and log m uniformly for d≥R by the displayed radius condition; summing over bucket and divisor counts is harmless.

All remaining classes at d>R have exactly disjoint internal balls. For R<d<m their summed miss bound per period is O(m^(d/m)/d), as in the original proof. Log convexity bounds the term over [R,m/3] by its endpoint maximum O(1/R+m^(−2/3)). The divisor count is m^o(1), so intermediate failures are polynomially negligible.

## 3. Trim short intersections instead of demanding zero overlap

The small cutoff rR/m=o(1) is unnecessary. Keep R=m^(1/4). Distinct words of admissible periods d,e≤R have physical distance at least m/lcm(d,e)≥m/R²: in the common parity gauge any mismatch repeats over the lcm block. There are at most exp(O(R)) short centers. Using the large-distance intersection estimate with s' proportional to m/R² shows
```
Σ_(pairs of short centers) |ball intersection| / V_r
   ≤ exp(O(R)−Ω((m/R²)log(1/ε))) = exp(−m^Ω(1)).
```
Trim every intersection to make short balls disjoint. At coupon time ΛV_r/2^m=O(1). Thus the probability that the Poisson bank touches any trimmed point is at most the displayed exponentially small bound times O(1). The disjoint balls' relative volumes may also be restored to full V_r by adding independent Poisson increments with the same total bound. Hence the short coverage probability has additive stretched-exponential error compared with independent full-volume balls. This error is negligible relative to the short divisor factor m^(−o(1)). In particular the method keeps all short divisors up to polynomial R even when r is much larger than m/R.

## 4. Unchanged bulk and relative conclusion

Discard full-period good classes within 2r of a short center. There are exp(O(R)+O(m ε log(1/ε)))=exp(o(m)) of them, hence their total missed probability is exponentially small. The remaining good bulk is independent of short coverage under Poissonization. Its overlap graph has exp(o(m)) neighbors per class. Since its within-class center distances are >4r, a ball meets at most one from another good class; pair union overlaps are O(ε) relative. A fixed t-tuple has joint miss probability at most N_m^(−t) exp(O_t(r)), so overlapping tuples (there are N_m^(t−1)exp(o(m))) do not contribute to the factorial moments. Disjoint tuples give the Poisson(e^(−x)) bulk miss law.

As before independent short volumes at the exact center give a relative 1+o(1) match to the product with 2^(−d); changing the exponent over d≤R costs O(τ(m)log m/m) in its logarithm, and omitted longer divisors have negligible reciprocal tail. All discarded-coverage errors above are smaller than the short factor. Finally V_r=exp(o(m)), so ordinary monotone Poisson bracketing transfers the same relative result to fixed size. The proof concerns coverage of twisted classes with random banks; it makes no claim about adaptive rectangles or physical Rule 30 output randomness.
