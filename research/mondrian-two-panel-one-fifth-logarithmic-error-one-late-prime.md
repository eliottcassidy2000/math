# Two-panel Mondrian squares: N/5 + O(log N) using one late prime

[Euler's all-count construction](https://github.com/eliottcassidy2000/math/blob/7d1fc09ee5bbab6610dbc49c770eece9bcce7674/research/mondrian-two-panel-one-fifth-all-counts.md) leaves an o(N) error in the sharp exponent of 2 in the side, because the inner junction is built around a prime q near 2N/5. One can replace that prime entirely by a real spacing law for a single extra cut. With the [same lower bound](https://github.com/eliottcassidy2000/math/blob/fd2b23a4a3dd2aba980d795a3117204e7cb869a6/research/mondrian-two-panel-dyadic-clearing-cost.md),

    d_N = N/5 + O(log N)

at every sufficiently large integer N in the two-panel full-cut grammar. Only one prime, far from the balancing point, is used to certify the actual construction. This is a dyadic statement, not an upper bound on the odd part of the least side.

## The extra inner cut does not need a prime

Take an even a≥24. Run identical vertical-first strip spines on the two panels, to a and a+1 tiles; horizontally join them. The second arm has one extra vertical cut, so in normalized coordinates its inherited width bank is the first bank multiplied by c=a/(a+1), plus a strip of width 1/(a+1).

For the first arm, before normalizing the widths at its end, write W_j for the raw width at even count j. The vertical strip width is V_j=W_j/j and its succeeding horizontal strip has width H_j=W_j(j+1)/j. Adjacent widths in the two ordered strip banks satisfy

    V_(j+2)/V_j = (j+1)/(j+2),
    H_j/H_(j+2) = (j+2)/(j+3).

For comparisons occurring within the a-arm, both adjacent ratios are strictly less than c. So no two widths in a single strip bank can have ratio c. Cross-bank comparisons with the native tiles also cannot have ratio c: all vertical widths are at most 1/24, the least native width is 1/21, and c times the least horizontal width is at least (24/25)(25/24)=1 while every native width is less than 1. The common normalization does not affect ratios.

The only possible equal widths between the two arms are consequently native pairs with widths x<y and a=x/(y−x). The [24 original integer widths](https://github.com/eliottcassidy2000/math/blob/2ed8ba1af416883384c00f5a7983ae5ae952598a/research/mondrian-24-two-copy-obstruction-and-single-strip-square-repair.md) give exactly four even a≥24:

```
 a      native widths (x,y)
 24     1848,1925
 32     1792,1848
 44     1540,1575
 384    1920,1925
```

The extra strip itself is strictly narrower than anything in the a-arm. When a>24 the narrowest width there is the last vertical strip, normalized to 1/(a−1); at a=24 the least native width is 1/21.

## An actual perfect square, not just a low dyadic ledger

Choose a even within 1 of 2N/5 for N≥1000; none of the four exceptions can occur. The horizontal junction has m=2a+1 odd and starts the outer vertical-first spine. Raw widths inherited at this junction lie in [1/(a+1),1], by the same elementary strip and panel bound as in the [prime-count construction](https://github.com/eliottcassidy2000/math/blob/d7d53b8d77e28b95a35cb67b8a592ba4fcedbdc1/research/mondrian-two-24-panels-sharp-one-fifth-dyadic-exponent.md). The new vertical widths start at 1/m and decrease; outer horizontal widths start above 1 and increase. Thus oriented equalities cannot return.

[Nagura's prime interval theorem](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_article/-char/en) supplies a prime P in (m,6m/5), hence in (m,N) with 2P>N. The cut P→P+1 is vertical; entering count P was a horizontal cut and introduced no P-denominator. At P→P+1 all old widths acquire valuation 1 at P and all newly introduced widths are P-units. No later factor contains P. Since P does not divide N, a product of widths equal to 1/N can occur only among the newly introduced strips. Euler's [strict adjacent product bounds](https://github.com/eliottcassidy2000/math/blob/7d1fc09ee5bbab6610dbc49c770eece9bcce7674/research/mondrian-two-panel-one-fifth-all-counts.md) exclude these products, including squares. Thus the complete geometry is valid. Rational origin coordinates clear with the side lengths as usual.

## Exact valuation of this construction

Let F=floor(N/2) and s₂ denote binary digit sum. For large N the maximal inner width valuation is T=a−19−s₂(a), attained by a native width in the longer arm, and the minimal inner valuation is 0. Indeed the two spines start with native valuation range [−8,0]; during either spine all new widths enter with valuation 0 and all vertical scaling changes are nonnegative. The extra vertical cut at a increases the total inner valuation to

    T = sum(v₂(j), j=24,26,...,a) = a−19−s₂(a).

The magnitude of the total outer negative change is

    S = sum(v₂(2j), j=a+1,...,F) = 2(F−a)−s₂(F)+s₂(a).

The earliest new outer strip has valuation −S at the end, and all outer strips have valuations in [−S,0]. Thus for the chosen a and large N (where T≥S) the final width range has extremes −S and T−S. Heights contribute the reflected range shifted by −v₂(N). The clearing exponent is exactly

    max(S, T−S+v₂(N)).

Both terms are N/5+O(log N), without any small-gap prime assumption near the balancing point. Euler's lower bound applies to every graph in the grammar, proving the claim about the minimum.

Integer-rational point checks, with the constructions' own reported dyadic values (not claimed pointwise optimal):

```
N a k d T S
101 40 20 19 19 19
148 60 27 29 37 29
201 80 40 39 59 39
252 100 51 49 78 49
499 200 98 95 178 95
500 200 99 97 178 97
721 288 144 142 267 142
1009 404 200 198 381 198
1024 410 203 208 386 208
1231 492 246 246 467 246
```

Abstract transfers: [the finite observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes an active digit or cut from domain padding (A03), equal costs from genuinely common gluing (A06), and the named child allocation from a coarse size count (C06). In this construction the precise role of the near-central prime was only cross-arm equality; the spacing law supplies that equality test outright while the late prime continues to screen the inverse-width collision.