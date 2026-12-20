# The strong-wall defect spectrum already holds above the quadratic scale

The [Laguerre comparison for the quadratic defect exponent](https://github.com/eliottcassidy2000/math/blob/7aecd1a2abe57fee7538630b264cbedd0e6b3488/research/erdos-gilbreath-staircase-strong-wall-quadratic-defect-spectrum.md) extends from β≫m³ to **β≫m²** after absorbing the entire linear tilt into the Laguerre scale. Uniformly in 0≤d≤m, with A_j=∏_(l<j)(l!)²,

    P(X=m±d)/P(X=m)
       = [A_(m+d) A_(m−d)/A_m²] [4(β+m−1)]^(−2d²) (1+o(1)).

For fixed d the shift m−1 can be dropped in this regime; it should be kept for the uniform statement. In particular the first double defect already has the sharp eighth-power cost under β≫m².

Proof. As before let κ=2β−1, put x_i=exp(−y_i/κ) for the magnitudes, and let s,t be the two sector sizes with s+t=2m. A same-side difference in absolute value is

    |y_i−y_j|/κ × exp[−(y_i+y_j)/(2κ)] × sinh(u)/u,

where u=(y_i−y_j)/(2κ); the opposite-side sum is

    2 × exp[−(y_i+y_j)/(2κ)] × cosh(u).

Squaring over all pairs gives the *same linear tilt* in every sector: exp(−(2m−1)Σy_i/κ). Absorb it into the Laguerre rate λ=1+(2m−1)/κ. The sector integral exactly equals
    
    4^(st) [κ+2m−1]^(−s²−t²) A_sA_t E_λ[exp(V)]

where V is the sum over pairs of twice the log of the appropriate sinhc or cosh factor, and E_λ is over the two independent square Laguerre ensembles at rate λ. Each log is nonnegative and at most min(|u|,u²/2); for sinhc use sinh(u)/u≤cosh(u).

Choose T=C(m+log(κ+2)) with sufficiently large absolute C. On max y_i≤T, the accumulated V is O(m²T²/κ²)=o(1), uniform in all sectors. Off this event use exp(V)≤exp[(λ−1)Σy_i] to return to rate one. Its contribution to E_λ exp(V) is at most λ^(s²+t²) P_1(max y_i>T). Rate-one square Laguerre variables are eigenvalues of a square standard complex Gaussian sample covariance (the [complex Wishart density](https://arxiv.org/abs/1401.2572)). For an l×l Gaussian matrix, a 1/4-net of the complex unit sphere has cardinality at most 9^(2l); a pair of nets bounds the operator norm by twice the largest net bilinear form. Each normalized complex Gaussian bilinear form has squared magnitude an exponential variable. A union bound therefore yields P_1(max y_i>T)≤2 exp(O(m)−T/4), uniformly even when one sector is empty. The prefactor λ^(s²+t²)≤exp(O(m³/κ)) is exp(o(m)) in the stated regime, so this omitted contribution is o(1) also for fixed m. Since V≥0, E_λ exp(V)=1+o(1) uniformly.

The quotient of prefactors yields the claimed shifted scale: st−m²=−d², s²+t²−2m²=2d², and 2(κ+2m−1)=4(β+m−1). This is the radius-first side-count model only.
