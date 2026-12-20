# In a strong moving wall the side-count cost is quadratic in the defect

The [single-defect law](https://github.com/eliottcassidy2000/math/blob/5f4799991b8657535e8b500e419ec2238560db71/research/hadamard-staircase-strong-moving-wall-single-side-defects.md) gives P(X≠m) when the wall weight is strong. Its bound on defects of size at least two can be sharpened: the first double defect costs **eight** powers of the inverse wall strength, not four.

Take the radius-first location ensemble of 2m points on [−1,1], with density proportional to |Δ(x)|² prod |x_i|^α, and put β=(α+2)/2. Let X count the positive points. Define A_j=prod_(l=0)^(j−1)(l!)², A_0=1. Uniformly over 0≤d≤m in the regime β≫m³ (including fixed m and β→∞),

    P(X=m±d)/P(X=m)
      = [A_(m+d) A_(m−d) / A_m²] · (4β)^(−2d²) · [1+O(m³/β)].

In particular for m≥2 the probability of absolute defect at least two is asymptotic to

    2 m⁴(m²−1)² / (4β)^8,

whereas P(X=m±1)~m²/(16β²). The exponent 2d² comes from the squared same-side Vandermonde, not from adding d independent one-defect costs.

## Uniform proof by changing variables

In the sector with s positive and t negative points, s+t=2m, integrate their magnitudes on [0,1] with the combinatorial prefactor 1/(s!t!). Set each magnitude x=exp(−y/κ), κ=α+1=2β−1; then x^α dx becomes e^(−y)dy/κ exactly. A within-side difference divided by |y_i−y_j|/κ lies between exp(−max(y_i,y_j)/κ) and 1, by the mean-value theorem. Each opposite-side sum divided by 2 lies between exp(−(y_i+y_j)/(2κ)) and 1, by arithmetic–geometric mean. Therefore the sector integral is

    4^(st) κ^(−s²−t²) A_s A_t

times a factor between (1+4m/κ)^(−s²−t²) and 1: the pointwise correction is bounded below by exp(−4m Σy/κ), and the extra exponential in the product Laguerre integral changes only the scale. The Laguerre normalization A_s is 1/s! times the integral of Δ(y)² exp(−Σy) on [0,∞)^s: the moment determinant reduces to the product of squared monic Laguerre norms (j!)², which follow by integration by parts in Rodrigues's formula. Thus the factor is 1+O(m³/β) uniformly over the sectors. Divide by the balanced sector, using st−m²=−d² and s²+t²−2m²=2d²; replacing 2κ by 4β costs a relative O(m²/β). This yields the claimed formula.

For the tail, the factorial ratio at d is a product of d² squared integer factors, each at most 2m; at d=2 its value is m⁴(m²−1)². Hence the sum beyond d=2 is O((m/β)^18) and the mass at balance tends to one. This is a stronger conclusion in a narrower moving-wall regime than the original parity-product bound. It is not a prediction for prime gaps.
