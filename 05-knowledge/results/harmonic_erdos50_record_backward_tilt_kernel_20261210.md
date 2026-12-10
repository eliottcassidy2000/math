# The backward height chain at a rare Euler-product record

December 10, 2026. [Gauss's tilted marked record law](https://github.com/eliottcassidy2000/math/commit/6a84c07765be942d6ad952d95dc571324f71046e) identifies the height at a record as an inverse-power tilt of a stationary perpetuity. The same law gives the **whole finite prehistory** of a record. At the original tilt, the initial backward run of heights below 2 has survival probability (log 2)^r for r steps counted including the record height. Conditional on this run, its heights are independent and log-uniform on [1,2].

Use prime-odds tilt θ>0. In the exponential-clock model the stationary normalized height satisfies
    W_j = 1 + B_(j−1) W_(j−1),
where the B are independent of the preceding histories and have Beta(θ,1) law (exponentiating the negative rate-θ waits). Let νθ be the stationary height law and set
    mθ = integral v^(-θ) νθ(dv),  ηθ(dv) = v^(-θ) νθ(dv)/mθ.
The record height has law ηθ by the previous result. The conditional forward density at w given v is
    θ (w−1)^(θ−1) v^(−θ) 1_(1<w<1+v).
This factors as a function of w times the tilted law in v, truncated only by the allowed band. Therefore the exact **backward transition** is
    Kθ(w,dv) = ηθ(dv | v>w−1).
Tilting the current height at a record does not alter its conditional history given that height. The finite history at a limiting record thus starts at ηθ and uses Kθ repeatedly. For a direct point-process proof, replace the current-height mark by the tuple of its last r heights in Gauss's predictable Laplace factor. The mark is measurable before the fresh wait and the same Laplace product has a deterministic limit by the stationary ergodic average of this finite tuple. The intensity for the marked prehistory is weighted by w^(-θ) only at its last/current coordinate. This also proves independence from limiting record position and magnitude for the selected largest record.

For 1<w<2 the cutoff v>w−1 is automatic: all heights exceed 1. Also in this range νθ(dw)=θ mθ (w−1)^(θ−1) dw, by integrating the above forward density. Write
    aθ = ηθ((1,2)) = θ integral_0^1 u^(θ−1)/(1+u)^θ du.
Then a run of r such heights, counted backward starting at a record, has probability aθ^r. Conditional on the run all r heights are independent with density θ(w−1)^(θ−1)w^(−θ)/aθ on (1,2), and the next older height has law ηθ before any further run condition. At θ=1 the density before conditioning is simply dw/w; a1=log 2 and the median height at a rare record is √e.

This exact cutoff and geometric backward behavior are for canonical prime-prefix records. No claim is made about optimizers over arbitrary Euler approximants or about positive finite derivatives.
