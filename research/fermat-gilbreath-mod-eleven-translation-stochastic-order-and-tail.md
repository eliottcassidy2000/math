# The mod-eleven scale correction: stochastic order and tail sensitivity

[Weil's factorization of the correction law](https://github.com/eliottcassidy2000/math/commit/ae3f8b15529d8b4d1775b08ef60720a089ee9461) reduces the full wheel to 255255 classes, then multiplies the reduced translation by an independent factor with values 1,19,23,437 and weights 396,22,18,1 over 437. Looking at CDFs rather than means gives a sharper distinction between the three slopes.

Let M_j be the full minimum translation conditional on slope j. The exact reduced histograms give **first-order stochastic dominance** of slope 200 over slope 352: for every t, Pr(M_200<=t)<=Pr(M_352<=t). This already holds for their reduced histograms and hence survives the same independent positive multiplier. Both comparisons involving the middle slope fail stochastic ordering in either direction, even after taking the full wheel. In particular:
- At t=3, there are 177408 slope-216 values at or below t out of 36119798, but none from slope 200. At t=105 there are 5976928 / 36119798 versus 221760 / 1062347, reversing that comparison.
- At t=3, slope 352 has CDF 534600 / 74364290, larger than the CDF of slope 216. At t=108359394 the latter is already 1, but exactly two slope-352 values remain above t.

The certificate compares cumulative counts by cross-multiplication at the union of occupied support points. Full histograms are obtained by adding 396, 22, 18, and 1 copies of each reduced count at its four scaled arguments. The first-order comparison therefore tests exact integer counts, not rounded means.

The two high wheels are active on only 41/437 of scale residues, but their exact share of the entire first moment is 1269/1665=141/185, the same in each slope class. This is because the unflagged multiplier contributes 396 to the weighted mean numerator, while the full numerator is 1665. Their tail share is even bigger at translation threshold 100000:

|Slope|All translations at least 100000|Of these, one or both high wheels active|
|---:|---:|---:|
|352|167780|153524|
|216|231476|211676|
|200|7155|6759|

The median translations are (147,405,420), while the 99th percentiles are (26520,62073,77805), in slope order (352,216,200). Quantiles use the first integer where the normalized cumulative count reaches the specified fraction. These are scale-condition distributions of a local wheel correction, not densities of actual prime packets.

Replay recipe: use the reduced histograms in Weil's linked code, sweep the sorted distinct keys while keeping a cumulative tally in each class, compare the products by BigInt, and for the tail table keep counts from factors greater than one separately.
