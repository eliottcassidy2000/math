# The first folded collisions beyond two periods: parity and factorization

The [one-period trade reduction](https://github.com/eliottcassidy2000/math/blob/9e42374a623124d9829cae56b78d83d601c1c52e/research/ramanujan_folded_smith_low_rank_moments_one_period_trade.md) stops at width 2P. Let P≥6 be the full CRT period and assume ambient rank is below box rank. With moments 0 through 3 held fixed, the exact first collision widths are:
```
                        rank 4    rank 5
P odd                   2P+1      2P+1
P even, P+1 composite   2P+2      2P+1
P even, P+1 prime       2P+2      2P+2
```
At P=210 both ranks first collide at width 422. At P=390, the factorization 391=17·23 makes width 781 possible at rank 5, while rank 4 needs 782. This is for all folds without faults.

## Overlap bookkeeping

A signed collision has D=(x^P−1)Q by projection below box rank. Thus Q matches moments 0 through 2 and its equal positive/negative mass T is at least 3 by Newton. Translate its minimum exponent to 0. At quotient widths up to P+1 only pairs (0,P),(1,P+1) can overlap upon taking D. A same-sign pair saves the minimum of the two magnitudes from the initial mass 2T; opposite signs save nothing. The savings for each sign are at most floor(T/2), since the pairs are disjoint and every unit saved uses two units of that sign.

At width(D)≤2P, only the pair (0,P) can overlap. For T≥4 it cannot reduce the mass below 6. For T=3 a same-sign pair at the extremes is impossible: a triple of fixed sum that contains both endpoints of an interval majorizes every other triple of that sum in the interval; equality of square sums forces the same triple. So neither rank 4 nor rank 5 collides through width 2P.

At width 2P+1 the total savings are at most 2·floor(T/2), which excludes T≥5 for rank ≤5. For T=4, saving at least three requires both pairs with opposite signs, one saving two. By reflection and sign reversal take that pair at (0,P), with whole side (0,0,P,P). The other side uses (1,P+1) and two exponents b,c≥1. Equal moments give b+c=P−2 and b²+c²=P²−2P−2. But the largest square sum of two positive integers totaling P−2 is 1+(P−3)², smaller when P≥6. Thus T=3 is necessary.

## Exactly when the overlap fits

For rank 4 both overlaps must save one and must use opposite signs. The two triples are (0,P,a) and (1,P+1,b); equality forces a=(P+3)/2, b=(P−1)/2. This works just for odd P. At even P use displacement 2 instead of 1: (0,P,P/2+3) versus (2,P+2,P/2−1), giving a rank-four witness at width 2P+2.

At rank 5 one overlap suffices. If P is even, the two-overlap case was ruled out. Reflect if needed to put the pair at (0,P), on side (0,P,a). The other side must contain P+1 to avoid the same-extrema majorization obstruction. Write it as (b,c,P+1), with b,c≥1. Equal sums and squares now give
```
a=b+c+1,         P=b+c+bc,         P+1=(b+1)(c+1).
```
Conversely every proper factorization gives a valid disjoint pair of triples. The witness (0,390,39) versus (16,22,391) is one instance. The other-side endpoint is thus not just a parity test: it asks for an actual factorization of P+1.

The transfer is analogous to the [ramified-probe parity effect](https://github.com/eliottcassidy2000/math/blob/b84e34f9f7aa11f6689a685eefe3b41275ac529f/research/marked_smith_ramified_variance_first_narrow_width_20261215.md), but here the translated terms have equal weights rather than A and 1. The examples were checked by multiplying out D and evaluating its four moments directly at P=210,390,385; their (rank,width) pairs are (4,422), (5,781), (4,771). Common padding is allowed. These are numerical folded spectra, not a width estimate for the actual Lean quotient.
