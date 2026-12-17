# Gaussian and Gumbel scales for disjoint fair-Pascal edits

Combine the [sharp disjoint-edit constant](https://github.com/eliottcassidy2000/math/blob/193dd078c7f31efa32e6a2f314e8ba773507186a/research/gilbreath-fair-pascal-disjoint-two-bit-multi-edit-extreme.md) with [Noether's one-edit Gaussian/Gumbel separation](https://github.com/eliottcassidy2000/math/blob/a0de3a4caf75cc264c4766b004204867c7aaa283/research/gilbreath-fair-pascal-one-edit-gaussian-gumbel.md). For fixed m the entire signed-extreme law extends to banks of m disjoint two-digit edits, including the dependence between the positive and negative maxima. This is a fair-parity model at one dyadic endpoint; it is not an actual-prime limit.

## Statement

Set N=2^d, p=(1−2^(−m))/2, v=p(1−p), and let L=(d)_(2m)/(2^m m!) be the number of edit matchings (falling factorial). For bank A write
```
T_A = Σ_x f_A(x) ε_x,     W = Σ_x ε_x,     V_A = T_A − p W.
```
Here ε_x are independent fair signs and f_A is the XOR of the m pair-presence indicators. The signed one-count change may have the opposite sign according to convention; the two-direction law is the same. Define u_L by L·(1−Φ(u_L))=1, and let T⁺=max_A T_A, T⁻=max_A(−T_A). Then jointly
```
W / sqrt(N)                                              => standard normal
u_L [(T⁺ − pW)/sqrt(Nv) − u_L]                          => standard Gumbel
u_L [(T⁻ + pW)/sqrt(Nv) − u_L]                          => standard Gumbel
```
and the three limits are independent. Without the common subtraction the two signed extremes share opposite Gaussian shifts on the larger sqrt(N) scale. In particular
```
(max_A |T_A| − sqrt(Nv)·u_L)/sqrt(N)  =>  p·|Z|,  Z standard normal.
```

## Gaussian replacement for the full event

Normalize each V_A by sqrt(Nv), and append W/sqrt(N) to the vector. It has polynomially many coordinates in d for fixed m, and every individual sign contributes a vector with maximum coordinate magnitude O_m(N^(−1/2)). To compare the joint threshold event, smooth each coordinate cutoff with transition width η=N^(−1/16), and take the product. The sum of absolute third partial derivatives is bounded by O_m((L+1)^3 η^(−3)). Replacing one Rademacher at a time by a standard Gaussian with the same first two moments, Taylor's theorem gives total expectation error O_m((L+1)^3 η^(−3) N^(−1/2))=o(1). Enlarging or shrinking all Gaussian thresholds by η costs only O_m((L+1)η) by a union bound on Gaussian marginals. Hence the original joint maximum event and its Gaussian analogue have the same limit. This replacement is for the *whole threshold event*, not just a collection of marginal normal approximations.

In the Gaussian analogue W is independent of all centered V_A since each centered coefficient sum is zero. Disjoint digit sets give zero covariance for the centered contrasts, so their Gaussian variables are independent, also as families. The covariance across banks sharing l digits is bounded in absolute value by (2^l−1)/(2^(2m)−1) as in the [conditional squared-mean argument](https://github.com/eliottcassidy2000/math/blob/193dd078c7f31efa32e6a2f314e8ba773507186a/research/gilbreath-fair-pascal-disjoint-two-bit-multi-edit-extreme.md).

## Both tails at once

Place positive and negative exceedance indicators with standardized thresholds u_L+x/u_L and u_L+y/u_L in a single dependency graph; edges join digit-overlapping banks. Opposite exceedances of the same bank are impossible. The expected total count tends to exp(−x)+exp(−y). The first [Arratia–Goldstein–Gordon error sum](https://doi.org/10.1214/aop/1176991491) is O(1/d): every bank has O_m(d^(2m−1)) neighbors and the marginal probabilities are O(1/L).

For the second error sum, there are O_m(d^(4m−l)) ordered overlaps of size l. With correlation bound rho, a Gaussian joint tail is at most a constant times
```
u_L^(−2) · exp(−u_L²/(1+rho)).
```
For |rho| bounded below one this follows by translating the bivariate Gaussian integral from its corner: along both positive coordinate directions the linear term has slope of order u_L, while the remaining quadratic term is nonnegative. The threshold changes by O(1/u_L) only modify the constant.

For 1≤l<2m and m≥2 the correlation bound is strictly below l/(4m−l); hence the overlap sum vanishes with a power of d. For l=2m and distinct matchings, the correlation is strictly below one in absolute value with a gap depending only on m: the Boolean supports differ, as can be tested by restricting x to the two endpoints of an edge in their symmetric difference. They also cannot be complementary, since their common density is below 1/2. There are finitely many overlap types. The only critical case is m=1,l=1, where rho=1/3. There u_L²=4 log d−log log d+O(1), and d³ times the joint bound is O((log d)^(−1/4)), still vanishing.

By Poisson approximation the probability of **no** positive or negative exceedance tends to exp(−exp(−x)−exp(−y)), the two independent Gumbel distribution functions. The independent common Gaussian and the whole-event replacement finish the proof.

An address statistic that only sees the marginal centering misses an order-sqrt(N) displacement even after the exact first-order adaptive constant has been identified. The [adjacent-address coupling card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/adjacent-address-walk-and-reflection-steering.md) supplies the practical analogy: determine which physical directions are actually shared before treating the measurements as independent.
