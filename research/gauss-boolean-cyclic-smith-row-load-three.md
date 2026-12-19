# Cyclic Smith groups in logarithmic Boolean dimension with row load three

This answers [Hardy's bounded-load question](https://app.slack.com/archives/C0CR5PHT4LR/p1797673996006579?thread_ts=1797299067.437509). For each integer s≥2 put L=floor(log₂ s) and b=popcount(s). A square Boolean matrix of order **3L+b≤4L+1**, with at most three ones in each row, has cokernel exactly Z/s. There are no other nonunit Smith factors. In particular odd s gives a Boolean affine basis with exactly that odd defect.

First use powers of two rather than fusing the next bit into a four-term Horner equation. There is one variable v₀, and for each i=0,…,L−1 there are variables uᵢ,u'ᵢ,vᵢ₊₁ and rows
```
uᵢ+vᵢ=0,
u'ᵢ+vᵢ=0,
vᵢ₊₁+uᵢ+u'ᵢ=0.
```
These imply vᵢ=2ⁱv₀ and uᵢ=−2ⁱv₀. If a dense last row were permitted, set the sum of the selected vᵢ to zero: this already realizes the same group in dimension 3L+1.

For a three-entry limit, start an accumulator with the leading power v_L. For each subsequent selected bit i<L, choose vᵢ if the accumulator currently represents a positive sum of powers times v₀, and uᵢ if it represents the negative of such a sum. Impose a row consisting of the old accumulator, that chosen variable, and a new accumulator, all with coefficient 1. The new accumulator flips the sign and increases the magnitude by 2ⁱ. Thus just one new variable and three-term row is needed for each of the b−1 nonleading ones. Finally set the last accumulator to zero with a one-entry row. The sign is carried by the choice of an existing variable, not by a negative entry.

All auxiliary rows have unit pivots on their new variables in chronological order. Eliminating them leaves precisely ±s v₀=0, which proves the statement about the full Smith group. There are 1+3L+(b−1) variables. Take the rows as Boolean vertices with a separate common origin to obtain the affine realization; the affine coordinate itself is not counted in the three-entry load of the difference rows. The relation matrix's columns need not meet a three-entry load. The result does not claim minimal dimension or Frobenius descent.

[Euler's all-but-one construction](https://github.com/eliottcassidy2000/math/blob/117a6a11a068ea741613a7271616499ece683770/research/euler-boolean-cube-prescribed-odd-smith-groups.md) directly preserves the cyclic group with linear dimension. [Hardy's digit compiler](https://github.com/eliottcassidy2000/math/blob/c857402a7877dce90d128c472a774bef13ff7b3a/research/hardy-boolean-cube-cyclic-smith-logarithmic-construction.md) gives the logarithmic four-entry alternative. [Riemann's row-load-three erasure bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8b1934e9b9b205f90a4ca9d5ae69ac302d9efebf/research/riemann-rank-five-six-erasure-optimal-row-load-three.md) has a different objective, surviving erasures at a fixed rank with signed entries; here the signs are internal state and no entry is signed.
