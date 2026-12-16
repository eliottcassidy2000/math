# Two forced positive rows multiply the strict minimum-sign gap fence by six

For a strict positive even-gap tape of dyadic width P≥8, at full single rank, zero mixed span and exact minimum sign price, put m=P/2−1. The largest gap is at least 48·2^m−8m²−28m−44. Width 16 requires **5,512**, width 32 **1,570,600**. The leading coefficient is six times [Ramanujan's alternating-row exponential fence](https://github.com/eliottcassidy2000/math/blob/16fbe0f3aa6c87072c8428aa178613d4ef5cd231/research/ramanujan-gilbreath-minimum-sign-exponential-gap-fence.md); width eight still has the stronger wheel bound 272.

Write X_h for row h in half-gap units. The [exact sign-price equality case](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md) forces the first difference row positive (its backward row P−2 is even). For the second, backward row P−3, every visible pair must agree to attain full rank. Both positive costs zero, both negative wastes two signs, and all unmarked signs are positive at the minimum too. This second positivity is the extra full-rank input and does not hold with missing blocks.

Orient as in the exponential fence so a positive sign means the right input is larger. Taking two actual positive sums, with X₀(0),X₁(0)≥1, yields
```
X₀(j)=X₀(0)+j X₁(0)+Σ_{k=0}^{j−2}(j−1−k)X₂(k).
```
The exponential bound applies to the even row X₂ uniformly over all its addresses: X₂(2i)≥3·2^i−2 and X₂(2i+1)≥4·2^i−2. At j=P−1=2m+1, group k=2i,2i+1:
```
X₀(2m+1) ≥ 2m+2+Σ_{i=0}^{m−1} ((14(m−i)−4)·2^i−8(m−i)+2)
          = 24·2^m−4m²−14m−22.
```
Doubling gives the claimed gap. The two resolved upstream rows have to be integrated before the remaining rows are compressed with the pair lower bound. Ties still invalidate the unit floors. This is neither a prime-realization theorem nor an all-rank bound; the older exponential fence now also covers the missing-block ranks, where the second row has mandatory negatives.
