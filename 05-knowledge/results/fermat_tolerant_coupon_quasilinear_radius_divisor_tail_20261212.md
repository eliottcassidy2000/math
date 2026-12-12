# The tolerant completion coupon law at a quasi-linear radius

**Proved.** The full relative divisor coupon law holds at every clock length for
```
r ≤ m / exp(100 log log m · log log log m)
```
for all sufficiently large m. This exceeds every fixed sublinear power of m. At Poisson mean Λ=2^(m−1)(log N_m+x)/(m V_r), with fixed x and V_r the radius-r Hamming ball volume, the covering probability is
```
(1+o(1)) exp(−e^(−x)) ∏_(d proper|m, m/d odd) (1−2^(−d))^N_d.
```
Here N_d counts primitive twisted classes of half-period d. The same is true for fixed-size sampling. This uses [Euler's adaptive count of near shifts](https://app.slack.com/archives/C0CR5PHT4LR/p1797058082560589), which gives every fixed sublinear power, and extends the earlier [relative divisor argument](https://github.com/eliottcassidy2000/math/commit/bde391ee38b2aba10cd89540b2b35cde133fa5f5). The new issue is that the cutoff separating short from intermediate periods can no longer be a fixed power of m.

## 1. A growing close-distance cutoff

Set T=log log m, Y=exp(100 T log T), and D₀=√Y. For r≥1 take a=ceil(3 log m/log Y) and J=4a. Uniformly for centers farther than J, their ball intersection relative to V_r is at most 2(Cr/m)^a with an absolute C. Indeed the inner shells at depth a cost at most (2r/m)^a by binomial ratios. On the other shells a point in both balls must hit at least a quarter of the j disagreement coordinates and at least a such coordinates, since j>4a. The hypergeometric union bound for hitting a designated subset of ceil(j/4) of those coordinates is at most
```
binom(j,ceil(j/4)) (r/(m−r))^ceil(j/4) ≤ (Cr/m)^a .
```
An impossible prescribed subset contributes zero. Here m(Cr/m)^a=o(1). All distinct centers still obey O(r/m) overlap by the first-shell Markov estimate (the outer sphere must hit at least j/2 of the disagreements). Therefore, for a type-d orbit with L lifts at distance ≤J from a center, including itself, Cauchy–Schwarz gives volume at least 2dV_r/(1+C₁ Lr/m+o(1)) for an absolute C₁. Twisted shifts act transitively on the lifts, so L does not depend on the chosen center.

If L≥8, two of the L fractional shifts modulo d are at circular spacing ≤1/L. The parameters modulo d are distinct: complementary lifts cannot both be close when J≪m. Their nonzero difference has gcd with d at most d/L and physical discrepancy ≤2J. In a dyadic L-band [L₀,2L₀) the census of words is bounded by exp(O(J log m))·2^(d/L₀), by specifying one shift, the disagreement positions, and one bit per permutation cycle. Multiplying by the coupon miss probability costs, in the exponent, at least (log 2+o(1))d/(1+2C₁L₀r/m+o(1)). Its main factor exceeds twice (log 2)d/L₀ uniformly for L₀≥8 as r/m→0. There is an exponential remainder exp(−Ω(min(d,m/r))). Any nonzero discrepancy requires d≥m/(2J), and J log m=o(Y); the remainder beats the census prefactor uniformly across bands and periods.

If L<8, the lower volume fraction is 1−o(1). The words with any nonidentity shift within 4r have count 2^(d/3) exp(o(d)). For sign-compatible (even monodromy) shifts the reduced order is odd and at least three; for odd monodromy each cycle forces a block mismatch, so gcd≤4rd/m. Disagreements are counted on the primitive block, at most 4rd/m positions by repetition, giving entropy O(d(r/m)log(m/r))=o(d), plus polynomial factors. Such a shift requires d≥m/(4r)≥Y/4, so these polynomial costs are negligible. Hence all wider-near exceptional orbits can be discarded with vanishing total miss probability. The remaining orbits have disjoint internal balls and center separations >4r.

## 2. The divisor tail is small at a subpolynomial cutoff

Short lifts d,d'≤D₀ are mutually separated by at least m/max(d,d'), by the row-versus-column comparison on each gcd residue after removing the common dyadic twist. This exceeds 4r, so all short balls are disjoint. For genuinely intermediate clean orbits, summing their miss probabilities reduces to Σ_(D₀<d≤m/3, d|m) O(m^(d/m)/d). For d≥m/(log m)², log convexity in d bounds each term by O((log m)²/m+m^(−2/3)), which is negligible after summing over m^o(1) divisors. At smaller d the numerator is bounded, so it remains to bound Σ_(d>D₀,d|m)1/d.

An elementary Rankin bound gives that tail as o(1), uniformly in m. With σ=1/T, it is bounded by
```
D₀^(−σ) ∏_(p|m)(1−p^(−1+σ))^(−1) = O(T^(−50+22)).
```
To see the exponent, for p≤(log m)² we have p^σ≤e², and the sum of the squared local terms is bounded. For X=(log m)², Σ_(p≤X)1/p≤e log ζ(1+1/log X)≤e log log X+O(1), directly from the Euler product and the integral bound for ζ. Thus their contribution to the log of the product is at most e³ log T+O(1). Larger primes contribute o(1), since there are at most log m/log 2 of them and each term is at most (log m)^(−2+2/T). Finally D₀^(−σ)=T^−50. Unconditional intermediate failure probability is therefore o(1). For the *relative* probability, use positive association: all coverage conditions increase with each independent Poisson word count. The short-and-bulk success probability changes by at most a factor 1−o(1) when the intermediate and excluded exceptional coverage requirements are imposed. This does not divide an additive error by the potentially small short factor.

## 3. Good bulk and short product

Full good orbits that can meet the short neighborhood number exp(o(m)): D₀=m^o(1) and log V_(2r)=O(r log(em/r))=o(m). Their total miss probability is negligible, and the retained good bulk is exactly independent of the short occupancy. The overlap dependency degree of the full good bulk is exp(o(m)). Between two good orbits each ball meets at most one of the other's balls with relative overlap O(r/m); hence a fixed q-tuple has joint miss probability at most N_m^(−q) exp(O_q(r)). Tuples with an overlapping pair are negligible in the factorial moments, and disjoint tuples give the Poisson(e^(−x)) bulk miss limit.

The short product uses exactly 2dV_r opportunities per length-d class. Replacing the actual miss factor by 2^−d has summed relative log error o(1), since d≤D₀=m^o(1) and the normalized coupon exponent differs from m log 2 by O(log m). The omitted larger factors change the product by 1+o(1) by the uniform reciprocal-divisor tail above. Poisson-to-fixed-size bracketing works since log V_r=o(m), and the number of draws has exponentially smaller fluctuation than the coupon window. Radius zero is the exact-hit case.

The bound is a sufficient quasi-linear radius, not a theorem for r comparable to m or for arbitrary r=o(m). Nor is this full-coverage theorem a frozen-bank statement about arbitrary selected rectangles. The decisive new control is the uniform reciprocal-divisor tail, not an assumption that the short correction stays bounded away from zero.
