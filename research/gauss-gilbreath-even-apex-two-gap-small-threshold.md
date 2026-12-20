# Binary tail lowers the sufficient two-gap threshold at the even apex

[Weil's even-apex result](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md) counts exactly 1,375,051,397,221 positive final half-gaps in 2,346,261 bands at depth 4,692,520, with the frozen ancestry through 80,420,113. The same formula holds already for every synthetic first half-gap **u ≥ 2,345,741**, rather than the original sufficient threshold 2,345,752. This still is a sufficient threshold; global sharpness not asserted. It matches the sufficient threshold of the [preceding odd row](https://github.com/eliottcassidy2000/math/blob/1e12e23f3ad9324126d80ca6cb81a1867311c99d/research/gauss-gilbreath-two-gap-bands-one-row-below-apex.md).

Use Weil's verified diagonal: B_i≤6 everywhere, B_i≤1 for i≥174, S=sum B_i=2,345,738, and stationary radius R_*=1,172,686. Write S_k=sum_{j<k}B_j. A moving band born at odd k has radius R_k=1+sum_{j≥k+1, j even}B_j, so S_k+R_k≤S+1. The stationary radius is an upper bound for all R_k.

1. **Birth.** With center c_k=u−S_k, we have c_k−R_k≥2. Hence reversing the two folds produces both branches exactly as in Weil's proof. Its interval-condition check B_i≤R+1 is independent of u and unchanged.
2. **Previously moving bands.** For l=k−i≥2 the lower edge stays strictly above the current center c_i if
   `u > (sum_{j=i+1}^k S_j + R_k - S_i)/(l-1)`.
   At l=2 the right side is S_k+B_i+R_k. If i≥174 it is at most S+2. For l≥3 and i≥174, the bound B_i≤(l−2)R_k gives at most S_k+R_k≤S+1, by writing the numerator as sum_{j=i+2}^k S_j+B_i+R_k. If i<174 but l≥8 then the same inequality follows from B_i≤6. Finally, i<174 and l≤7 imply k≤180: even the coarser bound S_k+R_k+B_i≤1080+1,172,686+6<S is enough. These cases exhaust all inherited bands.
3. **Disjointness.** Consecutive moving bands stay disjoint since R_{k-2}=R_k+B_{k-1}; their comparison uses S_{k-1}+S_k+R_{k-2}+R_k=2(S_k+R_k)≤2S+2. The lowest moving band's minimum is 2u−S_1−R_1, greater than R_* by u≥S+3, S_1≤6 and R_1≤R_*. Thus the full count and stationary band persist.

Only tail binarity and a bounded finite collar were used to improve the regime. The result is still for synthetic endpoints and one fixed ancestry.
