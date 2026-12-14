# One last-prime replacement can keep the whole mod-4 wall chart

**Unconditional obstruction to the observer, not to Gilbreath.** On infinitely many actual wall depths, holding every earlier prime fixed and changing only the terminal prime preserves the entire situated mod-4 triangle while allowing arbitrarily large wall heights. The replacement prime is allowed to skip intervening primes. At depth seven, replacing 23 by 31 preserves even the input labels modulo 8 and the complete lower chart, yet the actual first column changes from 1 to 5 at that depth only.

This addresses the [situated one-XOR lift](https://github.com/eliottcassidy2000/math/blob/28f3cdab15225905425736ff6e77d33400274c77/research/gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md) and the [full-horizon rank result](https://github.com/eliottcassidy2000/math/blob/e38e34eaf2f3a4ac2940c44a8131916693dc969d/research/gilbreath_full_wall_horizon_rank_and_pascal_delay_20261214.md): instead of independent frozen signs or changing a whole chart, use strict absolute differences, the exact first gap 1, and vary only the last input. The [two-end actual-prime packets](https://github.com/eliottcassidy2000/math/blob/f415d18f0e0745424d9a3f0900ae56396d5b15fb/research/gilbreath_actual_prime_two_ended_valuation_register_20261214.md) show a separate obstruction in translated packets, without this fixed wall.

## Exact one-gap fiber

Use full gaps from prime 2; at depth zero the first gap is 1 and all others are even. Pick depth n≥2, and write A_t=y(t,n−t−1) for the cell immediately left of the rightmost affected cell at each row t=0,…,n−1. These drivers are exact and independent of the last gap x. The only altered cell in row t starts at address n−t. Its height follows

    z₀=x,   z_(t+1)=|z_t−A_t|.

All A_t before the last are even, and A_(n−1)=w_(n−1), the odd preceding wall height, is fixed. Let W₀ be the original apex. Require a positive even last gap in its original class modulo 4 and the entire original mod-4 chart. Then the set of attainable apex heights W is exactly:

* If the original final comparison has z_(n−1)>A_(n−1): **all positive W≡W₀ mod 4**.
* If that comparison is negative: **all positive W≡W₀ mod 4 with W≤A_(n−1)**.

Indeed all interior modified cells preserve their residues automatically, because negation of an even residue does nothing mod 4. The last difference is odd; its two signs have distinct mod-4 residues, so preserving the chart forces the original final sign, giving the upper bound in the negative case. Conversely set z_(n−1)=A_(n−1)+W for the positive case and A_(n−1)−W for the negative case. Realize that prescribed nonnegative even height by taking x=z_(n−1)+Σ_(t<n−1)A_t; all earlier folds then take the nonnegative forward branch. The recovered top residue is the original by backward substitution mod 4, and x>0 since n≥2 and the first driver is positive.

## Infinitely many open depths on the actual wall

If only finitely many actual final comparisons were positive, the odd wall heights would eventually be nonincreasing, hence eventually constant. Their even right neighbors y(n−1,1) would then eventually be zero. But the parities of their half-heights are the binomial transform of the mod-4 labels of the odd primes: writing b_j=(p_(j+1)−1)/2 mod 2 with p_0=2, we have

    y(n−1,1)/2 ≡ c_n = Σ_(j=0)^n binom(n,j)b_j mod 2.

The nth Pascal difference appears because each initial half-gap is already a first difference of the prime labels. If c_n were eventually zero, binomial inversion mod 2 would write b_j as a finite sum of binom(j,k)c_k. By Lucas this is periodic with period a power of two. [Shiu's theorem on strings of congruent primes](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) supplies arbitrarily long strings in each of the two reduced classes modulo 4; a periodic sequence with a full period of either constant bit cannot contain the other. This contradiction gives infinitely many positive actual wall comparisons.

At each such depth the above unbounded branch persists if the replacement terminal label is required to be prime: take the same reduced residue class modulo 4 as the old label and use Dirichlet. One can additionally keep any finite odd wheel of original top-label residues, at depths where the original terminal prime is coprime to that wheel. This does not make the new label the immediately next prime, nor give a Cramér-scale replacement span.

## When the high bit of the input is also fixed

For any H=2^k≥4, the last-gap replacements x'≡x mod H preserving the entire situated chart mod H have an unbounded branch **iff** every original negative comparison along the changed rightmost path has output divisible by H/2. For large x' every changed comparison is positive. At each step the original and eventual positive sign then give the same lower-chart cell exactly when their difference, twice the original negative-fold height, is zero mod H; apply this successively. At the first original negative comparison at step t whose height is not divisible by H/2, the lower chart forces a negative comparison there for every matching replacement. In particular z_t'<A_t; since z_t'≥x'−Σ_(u<t)A_u, every matching replacement obeys the finite cutoff x'<Σ_(u≤t)A_u.

On the unbounded branch, restrict further to x'≡x mod 2H so all original input high bits are fixed. The wall lift changes by H modulo 2H exactly when an odd number of original negative comparisons on that path had output H/2 mod H. Indeed the original apex is x−ΣA_t plus twice the sum E of the heights at negative folds; the large-launch apex is x'−ΣA_t. The phase loss 2E is the signed-carry payment on this one path.

For (2,3,5,7,11,13,17,19,23) at depth seven, the drivers are (2,2,0,0,0,2,1), E=2, and the original last gap is 4. Replace 23 by 31, so x'=12, still 4 mod 8, giving 12−7=5 rather than 1. The identical full lower chart has wall column 1 modulo 4 everywhere; the columns even agree exactly up through depth six. The replacement skips 23 and 29. No consecutive-prime counterexample is implied.

Exact scan through depth 4095 on the true prime tape: for H=4 there are 2010 depths with an unbounded branch, of which 989 flip the lift with x'≡x mod 8. Among the sampled dyadic depths, those 989 include 7,31,127,255,511. For each tested H=8,16,32,64, only two depths have an unbounded branch and neither flips the lift. This concerns unbounded branches, not all finite replacements. To reproduce, iterate the original full difference rows; at each target n traverse the rightmost path from the true last gap, AND the divisibility tests on its negative-fold heights, and accumulate E. The theorem gives no uniform upper bound on actual prime gaps or runs in the true wall.

## Whole-wall realization with the complete mod-4 chart pinned

The one-gap fiber can be applied successively. It gives a complete characterization of positive odd wall profiles on integer tapes with the **entire** original mod-4 triangle and exact first gap 1. Let σ_n be the sign of the actual wall comparison producing row n; it is recoverable from the lower chart, because its difference is odd. A target profile (W_n) is realizable iff W_0=1, each W_n has the original wall residue mod 4, and W_n≤W_(n−1) whenever σ_n is negative. This characterizes the fiber with the original top residues mod 4, not mod 8.

Necessity is the same signed comparison bound. To realize it, take the already built prefix through row n−1. Its situated chart matches the original so far, and any addition of a last gap from the original mod-4 class forces every new **interior** residue along the right edge to be the original one. Ask the right-edge chain for height Z=W_(n−1)+σ_n W_n immediately before the apex. This is a nonnegative even target with the required residue mod 4; the last sign follows because W_n>0. Choose the new last gap Z+Σ_(t<n−1)A_t, taking all the previous folds on the positive branch. As in the finite fiber proof this gives the right top residue and all the new chart entries, without disturbing any old entry. It is positive for n≥2, and positive at n=1 since σ_1=+.

In particular one may prescribe an **arbitrary infinite next-bit sequence on the wall**, in addition to the exact first gap and the complete lower chart of the actual primes. Positive wall comparisons occur infinitely often, and the first comparison is positive. Partition the depths into blocks consisting of one positive comparison followed by its finite run of negative comparisons. Working backwards within each block, choose the last height as the least positive representative of its specified mod-8 class and each earlier height as the least positive representative of its class at least as big as the next one. There is no upper constraint at the initial positive comparison. Apply the preceding prefix construction. This realization uses positive integer gaps (even except the first), not successive prime gaps. The depth-seven last-prime example is a different, stronger type of constraint on the inputs: it preserves their mod-8 labels and changes only one of them.
