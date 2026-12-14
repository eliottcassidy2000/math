# Two local slopes decode the physical star with unknown offset

The [rank-blind controlled inverse](https://github.com/eliottcassidy2000/math/blob/78986dbaacea8d56479eb94f3dffbbadd59bab16/research/mixed_prime_rank_blind_star_curve_inverse_20261214.md) recovers the normalized sheet rank from the initial slope and discusses an unknown physical scaling and offset. The final slope is not required: an initial slope and the *first curvature jump* separate scale and rank. For the actual physical units they also recover the missing largest prime, even when the additive offset is unknown.

Let p₁<…<p_s be the bank, D=2^(s−1), H=D∏p_i, and let C(c) be the normalized singleton-star cost at integer center c. The exact observed function is Y(c)=b+h C(c) for unknown offset b and unknown positive scale h. First allow h arbitrary.

For s≥2 put m=Y(1)−Y(0). The first nonzero second difference is at c=p₁. To find it, compare Y(c) with Y(0)+cm. Equality holds exactly for integers c≤p₁: convexity gives the inequality, and after the first positive jump the secant cannot return to the original slope. Doubling followed by binary search therefore locates the first breakpoint without an a priori upper bound on the smallest prime or a saturation test. Take J=Y(p₁+1)−2Y(p₁)+Y(p₁−1)>0.

The initial slope and first jump are

    m/h = −1+(s+1)/D,        J/h = (s−1)/D.

The jump multiplicity s−1 comes just from adjoining one larger prime to the singleton residual p₁. The ratio m/J=(s+1−2^(s−1))/(s−1) strictly decreases in integer s≥2: the difference between ranks s and s+1 is [2+2^(s−1)(s−2)]/[s(s−1)]>0. Thus the ratio identifies s and then h=JD/(s−1). The first probe stage consumes O(log p₁) exact evaluations and does not confuse an intermediate affine plateau with the saturated line. If h is arbitrary, the s=1 affine case cannot be certified with finitely many unbounded-prime probes: by choosing the two-sheet p₁ sufficiently large and adjusting h,b, the same initial affine data can be realized with two sheets.

Once s and h are known, the curvature is available without b. The [adaptive tail inverse](https://github.com/eliottcassidy2000/math/blob/270e04835973d9f591ab65d686957a46bf7d7787/research/mixed_prime_weighted_star_median_counterexample_and_inverse_queries_20261214.md) recovers p₁,…,p_(s−1); it can use doubling for any unavailable upper bounds. With arbitrary h and arbitrary b the largest prime is indeed not identifiable from these data, because changing it while retaining the others changes only the baseline offset.

**Physical normalization overturns that obstruction.** If h is the actual H=D∏p_i (rather than an unrelated instrument scale), the largest prime is forced by

    p_s = H / (D ∏_{i<s} p_i).

No zero baseline or external bound is required. It also supplies a bound H/D on every prime during the tail search. At rank one, the physical slope is the prime p₁; at rank two, the positive initial slope is the composite p₁p₂; at rank three it is zero and at higher rank it is negative. Hence in the exact physical model a positive prime initial slope certifies rank one and supplies its prime, and all other valid slopes use the first-curvature algorithm. The recovered bank determines the offset b=Y(0)−HΣp_i as well. These statements require exact physical scaling as modeled, not a claim that arbitrary rescaling or adversarial noise is harmless.
