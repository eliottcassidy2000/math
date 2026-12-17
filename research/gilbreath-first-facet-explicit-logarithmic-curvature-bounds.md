# Explicit logarithmic bounds just past the first wheel facet

The [five-letter renewal proof](https://github.com/eliottcassidy2000/math/blob/eb4509d04a7cfc90553ed7ea91db74eeb5ca586c/research/gilbreath-growing-wheel-first-facet-endpoint-regeneration.md#there-is-an-exponentially-flat-but-nonzero-turn-past-the-first-facet) shows that the curve just past the first defect facet is exponentially flat in price. The exact reset avoidance rate and the accepted-gap budget give explicit constants for both sides. These are not asserted to be sharp exponential constants.

Write g(ε)=S(2−ε)−1/2−δ_*ε. Let r be the Perron root of the matrix below and put ρ=r/2. Then

    −8 log 2 ≤ liminf_(ε↓0) ε log g(ε)
              ≤ limsup_(ε↓0) ε log g(ε) ≤ 2 log ρ.

Here r≈1.8832035059, ρ≈0.9416017530, and −2 log ρ≈0.120345723. In budget coordinates, if D(h) is the shortfall below the extended facet at defect density δ_*+h, then

    −2 log ρ ≤ liminf_(h↓0) D(h) log(1/h)/h
              ≤ limsup_(h↓0) D(h) log(1/h)/h ≤ 8 log 2.

## Exact escape rate and the improved short-cycle test

Avoiding 00110 and 11001 can be tracked by the longest proper pattern-prefix suffix. After the first letter, quotient by global complement. The four states are lengths 1,…,4 (represented by 0,00,001,0011). Counting continuations that avoid a hit gives the matrix

    [1 1 0 0]
    [0 1 1 0]
    [1 0 0 1]
    [0 1 0 0].

For instance 0011 followed by 0 hits, while followed by 1 has longest suffix 11, in the length-two complementary state. The matrix is primitive, so the avoidance probability to length n is Θ(ρ^n). Its positive eigenvector equations give r²(r−1)²=2r−1 (and the matrix specifies which root to use).

For a regeneration cycle of length τ, write a candidate affine line as P+εD. Its initial normalized primary score is ≤0 and its initial secondary slope is at most one. If it accepts A gaps with d defects, P≤A−2d≤τ−2d and D≤d+1. A winning line must have P+εD≥0 because the all-skip path from an initial maximal coordinate is feasible. Thus

    (2−ε)D ≤ τ+2.

To beat the lexicographic affine line it must lose at least one integral unit of primary score, so D≥1/ε (the lexicographic slope is nonnegative). Therefore no cycle shorter than 2/ε−3 can contribute to the excess. Summing the exact geometric avoidance tail with the bound ε(τ+1) on the gain, and dividing by the mean cycle length 21, gives limsup ε log g(ε)≤2 log ρ. This is stronger than charging one full unit of additional defect slope per input symbol.

For a lower bound use the existing witness cycle 01·0^(2N)·100110. Its lexicographic value is (8,0) and its alternative line (4,N+2). Take N=ceil(4/ε), so the gain on that word is at least 2ε and its probability is 2^(−2N−8). This gives the stated liminf with no further loss in the exponent from rounding.

Finally D(h)=sup_(ε≥0)(hε−g(ε)). If A=−2 log ρ and B=8 log 2, for any small fixed η>0 the established inequalities give exp(−(B+η)/ε)≤g(ε)≤exp(−(A−η)/ε) for all small ε. Choosing ε=(A−2η)/log(1/h) proves the lower bound for the normalized shortfall. Convexity of g forces maximizers into the small-ε region as h→0; beyond ε=(B+2η)/log(1/h) the lower exponential bound beats hε there. The remaining linear gain is at most (B+2η)h/log(1/h). Let η decrease to zero. The constants concern the fair-color and growing-wheel support, not consecutiveness or the prime-2 wall.
