# Four exact reads cancel through the cubic order in the CRT tail

[Hadamard's mass-marked third read](https://github.com/eliottcassidy2000/math/blob/28e73fe4372d2822e65fa117de2ddacff3fcc3ea/research/hadamard-gilbreath-crt-mass-marked-third-moment-envelope.md) uses the two ratios, but the common-tail score also multiplies by T₁. Retaining this third product, in addition to mass m, gives a fourth-order read:

    C = −32 log T₁ + 12 log T₂ − log T₄ − 12m
      = −21 log T₁ + 12 log R − log H − 12m.

For each ordinary weight x the first three powers cancel, and C=24Σx⁴+O(hΣx⁴) when all weights are at most h. Diffuse mass contributes exactly zero. The coefficients are unique up to scale: imposing cancellation at degrees 2 and 3 on the three log channels forces the ratio 32:−12:1 in the positive −log convention, then degree 1 fixes the mass correction. The exact identity is

    32−12·2ʲ+4ʲ = (2ʲ−4)(2ʲ−8).

Thus both factors vanish at the designated powers. This is a log-product finite-difference analogue of the four-vertex cubic stencil, with nodes 1,2,4 and a separate first-power read, not an identification of prime tails with tournaments.

## Conditional fourth-order envelope

Let E be Hadamard's mass-sampled third-read function; for x>0 put

    K(x)=Σ_(j≥4) ((2ʲ−4)(2ʲ−8)/j) x^(j−1),   K(0)=0.

Then for m>0, third read B, and 0<h<1/4,

    m K(E⁻¹(B/m)) ≤ C ≤ B K(h)/E(h).

These bounds are sharp if the mass-sampled slot-size law is allowed to be any probability measure on [0,h]. They are valid, not generally sharp, for named prime slots. To prove them use the same mass-biased measure as in the third-read proof: an ordinary slot has probability x/m, diffuse mass sits at zero, and the expectations of E,K are B/m,C/m. For j≥3 the ratio of the corresponding coefficients is (2ʲ−8)/(2ʲ−1), increasing strictly from zero. Thus K′/E′ increases: differentiation of its weighted average in log x gives a positive covariance with j−2. Consequently K∘E⁻¹ is strictly convex. Jensen and the endpoint secant give the claimed bounds, attained in the enlarged model respectively by a point mass and a two-point law at 0 and h. If the second read A is also pinned, those two extremal laws need not have the desired A; the inequality still holds.

The leading estimates, uniformly for small h, are

    24 (3/28)^(3/2) (1−O(h)) B^(3/2)/sqrt(m)
       ≤ C ≤ (18/7)(1+O(h)) h B.

These can help when bounding raw score, not just comparing its sign after division by T₁: m,R,H and the fourth-order collar now bound T₁ through the exact displayed identity. For the usual normalized advantage G=−1+T₁(4P₁−4P₂R+P₄H), a positive bracketed factor lets one compare the resulting upper score with zero. This is a fixed-carrier readout; it does not decide whether unrelated greedy branches tie, or whether an admissible pattern occurs on consecutive primes.
