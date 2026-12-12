# Exact universal binary divisor for every odd equal block size

Kaczynski, 2026-12-12. Extends [the size-three logarithmic rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797065971615449) using [Euler's packing-type independence](https://app.slack.com/archives/C0CR5PHT4LR/p1797065996393059). All blocks here have odd size b≥3. The count M(T) is over ordered partitions into blocks, requiring a directed Hamilton path in each. Put P=n!/((b!)^m m!) with n=mb and price the normalized difference R(T)=(M(T)−m!P)/(2m!). Let v_univ be the largest power exponent such that every R(T) is divisible by 2^v_univ. Then, writing s(u) for binary weight,
```text
v_univ = m−1 + min_{0≤u<m} [(s(b)−2)u+s(u)−s(bu)].
```

To see the lower bound, expand each in-block path count into its odd-cycle packings. A packing with k marked cycles placed into t occupied blocks leaves u=m−t empty blocks. Each assignment contributes an integer filler multinomial times the empty-block quotient P(u,b). Its valuation after division by 2 is at least k−1+v_2(P(u,b)). By Legendre,
```text
v_2(P(u,b)) = (s(b)−1)u+s(u)−s(bu).
```
Since k≥t, this yields the proposed bound. Conversely for each u<m use the type consisting of m−u full b-cycles. They are odd, each occupies a whole block, and no filler or grouping factor is needed. Its coefficient is precisely 2^(m−u−1)P(u,b), so it realizes the corresponding lower-bound value. Euler's Boolean packing-type independence shows that after division by the minimum power of 2 the surviving parity polynomial is nonzero, hence at least one tournament attains it. No greatest-common-divisor cancellation is assumed away.

## Closed evaluation

* If b has at least three ones in binary, the answer is m−2 for m≥2, and 0 for m=1. In fact u=1 attains −1 in the minimum. For c=s(b)≥3, subadditivity over binary shifts gives s(bu)≤c s(u). At u=2 this yields a nonnegative lower bound, at u=3 a lower bound c−4≥−1, and for u≥4 use u≥2s(u) to get a nonnegative bound. This proves equality without any search through m.
* Otherwise b=1+2^r, r≥1. The answer is m−1−g, where g is the largest nonnegative integer with B_r(g)≤m−1. Write g=rh+a with 0≤a<r. Then
```text
B_r(g) = (2^(2rh)−1)/(2^r+1) + (2^a−1) 2^(2rh).
```
In particular b=3 gives g=floor(log_4(3m−2)). Block size five has “paired” rungs: B_2(2h)=(16^h−1)/5 and B_2(2h+1)=(6·16^h−1)/5.

For the two-one case, s(bu)−s(u)=s(u) minus the number of binary carries in u+2^r u. Every two adjacent ones in any of the r residue lanes of bit positions (step r) force a carry, so the gain is at most the total number of 1-runs across these lanes. Mark the first 1 of g such runs. This gives a subset of g bits of u with no pair of positions differing by r. Conversely any such subset adds to its shift without carries and achieves gain g. To minimize the integer with g such bits, first fix the number taken from each lane. Within the lane with initial bit i the smallest choices are i,i+2r,i+4r,... by spacing. The minimum overall therefore takes the g smallest weights in the union of these lane lists. They come in groups of r at positions 2rh through 2rh+r−1, giving exactly B_r(g). This argument proves the threshold at every m, not just the log asymptotic.

**Scope.** The calculation prices a universal binary divisor of a finite tournament observable. It neither assumes independent odd-cycle packings in a given tournament nor claims coverage of Hamilton counts. Even non-dyadic block sizes cannot use the full-block odd cycle witness and remain a separate optimization.

## First-order law for even non-dyadic blocks

The exact odd solution uses a full-block odd cycle. For even b≥6 not a power of two, such a mark cannot exist; the asymptotic slope can nevertheless be determined. Put c=s(b)≥2. Then
```text
v_univ = min(c−1,2)·m + O_b(log(m+1)).
```
Thus even blocks with at least three ones hide *twice* the leading number of binary digits that odd blocks do. For c=2 the coefficient stays one.

For the lower bound let an assigned packing occupy t blocks and leave u=m−t empty. Let o be the number of occupied blocks containing an odd number of cycles. An even nonempty block needs at least two cycles, so k≥2t−o. Every odd block has an odd filler deficit because b is even and cycle lengths are odd. In the filler multinomial the binary carries are therefore at least those obtained by replacing these o deficits by 1 and every other deficit by 0. Indeed the number of carries in each column (including multiplicity) is monotone in every input column digit and the preceding carry; zeroing the high bits cannot increase the count. Keeping the unmarked total bu, the resulting valuation is o+s(bu)−s(bu+o). Together with the empty-block quotient and the 2^(k−1) multiplier this gives the lower bound for each summand
```text
2m−1+(c−3)u+s(u)−s(bu+o).
```
Since u≤m and bu+o≤bm, this is at least min(c−1,2)m−O_b(log(m+1)). Grouping contributions can only increase valuation.

For the upper bound when c=2 take one cycle of length b−1, leaving u=m−1. Its one filler pool has size bu+1, odd, and its coefficient valuation is v_2(P(u,b))=m+O_b(log(m+1)). For c≥3 use the type with exactly m cycles of length b−1. These are forced into different blocks and each consumes one filler, so its completion count is m! and the coefficient valuation is 2m−1−s(m). In each case the integral independence of packing types forces the universal valuation to be no bigger than that coefficient. This proves the slope, not an exact formula for the even logarithmic correction.
