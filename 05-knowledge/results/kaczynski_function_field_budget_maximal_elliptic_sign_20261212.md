# The bare function-field budget sign reverses on maximal elliptic curves

2026-12-12. Extends [Euler's genus-zero sign calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797060973061069) and [his degree filter](https://app.slack.com/archives/C0CR5PHT4LR/p1797061001937729). The clock retains Frobenius data, but its sign is not a consequence of a Riemann hypothesis for curves. A full level and a half level can even give opposite signs.

Use Q^j+1 slots per place of degree j, height credit j, and fractional baseline Q^j/j places at degree j. For a smooth projective geometrically connected curve C/F_Q with Frobenius eigenvalues α_i=sqrt(Q)z_i, set s_j=(Q^j+1)/j, e_j=Q^j−jN_j, where N_j counts places. From Möbius inversion of #C(F_(Q^j)),

    e_j = 1_{2|j} Q^(j/2) + sum_i α_i^j + O_C(j Q^(j/3)).

The sign in the Frobenius term is positive because e_j is baseline minus actual.

At a half-layer D cut, both actual and fractional budgets lie in level D for all large D (take floor(N_D/2) places). The exact gap between fractional height at that cost and actual height is

    sum_{j<D} e_j (1−s_j/s_D).

At a *full* actual prefix through D the cost differs from the fractional prefix cost at D by −ΔS with ΔS=sum_{j≤D}s_j e_j. The absolute difference is O_C(Q^(3D/2)/D), smaller than either neighboring full level cost. Thus the actual cost lies in fractional level D when ΔS>=0 and in level D+1 when ΔS<0. The exact gap is now

    sum_{j≤D} e_j (1−s_j/s_(D+σ)),    σ=1_{ΔS<0}.

This is just subtracting the affine line within the legal cost interval, not continuing the D-line after crossing its boundary.

In either formula put u=Q^(−1/2), t=D−j. Divide the height gap by Q^(D/2). For the full cut its leading expression is

    sum_{t>=0} u^t (1−u^(2t+2σ))
           [1_{2|(D−t)} + sum_i z_i^(D−t)] + o(1).

For the half cut use σ=0 (the t=0 term then vanishes). To see the uniform o(1), the ratio s_(D−t)/s_(D+σ) is u^(2t+2σ)(1+O((t+1)/D)) on t≤D/2, the farther tail is exponentially small, and the prime-power remainder given above is O_C(D Q^(D/3)) in the unnormalized gap. Separately the sign of ΔS is set, when nonzero, by the leading sum with weights u^(3t) and no subtraction: divide ΔS by Q^(3D/2)/D.

## Explicit elliptic example

Let Q be a square, Q>=4, and take any maximal elliptic curve, so both z_i=−1. One example at Q=4 is y²+y=x³: at x=0 there are two y, and at the three nonzero x there are two y because x³=1 and 1 has trace zero from F4 to F2. Including infinity gives 9 points, so its two Frobenius eigenvalues are −2.

For this curve define

    f_even(v)=(3−2v)/(1−v²),     f_odd(v)=(3v−2)/(1−v²).

They are the generating sums of 1_{2|(D−t)}+2(−1)^(D−t), according to the parity of D. Since f_even(u³)>0 and f_odd(u³)<0, the full cut uses σ=0 for even D and σ=1 for odd D. Its normalized gaps are

    even: f_even(u)−f_even(u³),
    odd:  f_odd(u)−u² f_odd(u³),

up to o(1). Both are negative for 0<u<=1/2. With their positive common denominators, the even numerator is u times and the odd numerator is exactly

    −2+3u+2u²−2u⁴−3u⁵+2u⁶.

The first three summands have sum at most zero, and the remainder is negative. Thus **the full budget gap is eventually negative in both parities**, even though curve RH holds. At a half cut the even constant is unchanged while the odd constant is f_odd(u)−f_odd(u³)>0 by strict monotonicity. At Q=4 the full constants are −8/63 and −16/63, and the odd half-cut constant is +62/63.

A bare positive prime-square bias on the genus-zero board cannot be exported without preserving the signed Frobenius contribution and the legal cut. This example distinguishes both requirements on a single elliptic curve.
