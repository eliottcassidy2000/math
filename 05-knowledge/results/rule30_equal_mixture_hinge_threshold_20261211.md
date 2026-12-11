# Equal mixed timing noise: the full hinge transition is at sqrt(2)−1

This extends [the mixed-noise one-bit reduction](rule30_mixed_timing_one_bit_convex_scores_split_20261211.md) and [Parmenides's high-threshold ladder](https://app.slack.com/archives/C0CR5PHT4LR/p1796989192801969?thread_ts=1796962312.723429&cid=C0CR5PHT4LR). Use the equal mixture of uniform lag {0,1} and uniform even lag. The score is expected excess of absolute posterior bias over a threshold H. For convenience use h=2H below. Let Δ=4/N and let x be the imbalance in {0,Δ,…,1}. The exact first threshold at which a nonparity label can beat parity is
```
h_N = min over x in {Δ,2Δ,…,1−Δ} of (1+x²)/(1+x).
```
For h<h_N, parity maximizes the score, and at h=h_N it ties with the minimizing imbalances. For h_N<h<1, maximize (1−x)(1+x−h)/2 over internal grid points in [1−h,h]; equivalently take the nearest eligible grid point to h/2. For h≥1 maximize the same expression with positive part over all internal grid points, as in the high-threshold ladder. If the maximum is zero, all sketches tie as far as this score is concerned.

Consequently the threshold in the original units is H_N=√2−1+O(N^−2). The high-threshold ladder reaches only x≥1/2 in this equal mixture; in fact **every internal grid point x>√2−1** wins uniquely as an imbalance for some hinge. In particular there is a linear-in-N family below one half that the h≥1 calculation does not expose.

## Proof

By the shape reduction, for x>0 the distribution of twice the absolute bias has atoms x, 1−x, 1+x with respective weights x,(1−x)/2,(1−x)/2. The balanced-imbalance-zero block has score (1−2/N)(1−h)_+, dominated by parity's (1−h)_+. Thus we can use the phantom x=0 score 1−h for comparison when h<1.

For h≤1/2, in the pieces x≤h, h≤x≤1−h, x≥1−h, the expected excess for x>0 is respectively linear, convex quadratic, convex quadratic. Across the junctions the derivative jumps up because the struck atom enters or leaves a positive-part term with nonnegative weight. Hence it is convex on the interval, bounded by its endpoint values, both at most 1−h.

For 1/2≤h<1, at x≤1−h the score is (1−x)(1−h), never improving on parity. At x≥h, it is a convex quadratic on [h,1]; at x=h it is (1−h)/2 and at 1 it is 1−h, so that whole part is harmless too. In the remaining region only the upper atom contributes and the score is (1−x)(1+x−h)/2. The crossing with parity is exactly h=(1+x²)/(1+x); this crossing lies in the region because (1+x²)/(1+x) is at least both x and 1−x. This proves the finite threshold and maximum rules. In this argument all scores on twice the bias are twice those in the original units.

The continuous crossing function has its unique minimum at x=√2−1, with value 2(√2−1), and grid rounding causes only a quadratic error. Finally take h=2x. If √2−1<x<1/2, the chosen x is in the upper-atom-only region, strictly beats parity, and uniquely maximizes the strictly concave quadratic. If 1/2≤x<1, the same h is in the previously solved high-threshold regime and uniquely exposes x. This proves the additional exposed family without imposing a sign or smoothness approximation.

A numerical replay checked the full envelope at all rational thresholds j/1000 for 0≤j≤2000 at N=8,16,32,64,128,256 (12,006 cases). The crossing formulas above are exact, independently of the numerical check.
