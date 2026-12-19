# Integer grid codes: a redundant but stable pair decoder

The [minimal grid bank](https://github.com/eliottcassidy2000/math/blob/9fd44afbf1ef0ed92fa5ad563ac6f972fabe8ad1/research/absolute-shtuka-finite-pair-grid-lexicographic-joint-reconstruction.md) recovers a finite pair table by sequential subtraction. For integer difference codes 0,…,N there is a different decoder using at most 3N width reads. It gives polynomial error amplification without recursively propagating earlier reconstruction errors. It uses the same shared-phase energy statistic R(δ)=E[(rounded difference)²]/δ.

Write p_d for the mass at code d, and recall
```
R(δ)=E[D]+2 Σ_d p_d Σ_(k≥1) (d−kδ)_+.
```
For each integer j in 1,…,N use ε_j=j/(2N) and read at j−ε_j, j, j+ε_j. There are no kink points d/k in the open interval between these widths except j itself. In fact, a kink in the interval requires k≤N/(j−ε_j)≤2N/j, and for a kink different from j the distance |d/k−j| is at least 1/k≥j/(2N). A kink exactly at an endpoint does not contribute to this centered second difference. The baseline and every linear contribution cancel, while at d=kj the centered second difference of (d−kδ)_+ is kε_j. Consequently
```
B_j = [R(j−ε_j)−2R(j)+R(j+ε_j)]/(2ε_j)
    = Σ_(k≤N/j) k p_(kj),
p_j = Σ_(k≤N/j) μ(k) k B_(kj).
```
The inversion follows by grouping the coefficient of p_(nj): it is nΣ_(k|n) μ(k), zero unless n=1. Recover p_0 by known total mass. There is no need to use marginals except if desired to replace p_0 or check the result. When the integer codes come from the lexicographic pair encoding, this is a reconstruction of every pair-table cell.

**Rounding.** If each R read is wrong by at most η in absolute value, then |ΔB_j|≤2η/ε_j=4Nη/j. The displayed finite inverse gives |Δp_j|≤4Nη floor(N/j)/j≤4N²η/j² for j≥1. If total mass is exact, p_0's absolute error is bounded by the sum for j≥1; the total absolute error of the table is consequently ≤8ζ(2)N²η. If raw energies rather than R are measured with uniform error, divide the error at each width by that width first. This is an error bound for the explicit real linear reconstruction, not a positivity guarantee for noisy outputs; projecting onto the probability simplex in L1, if needed, costs at most a factor two.

The read count is more than the dimension-optimal bank but the inverse uses a single divisor sum per cell and a bound polynomial in the code span. This does not prove that the minimal bank is unstable or give higher-order gluing.
