# Exact fault-tolerant Lucas-face mask budget

**PROVED** in the independently marked binary-source model. Extend [Nemenyi's two-color and one-erasure design](https://github.com/eliottcassidy2000/math/blob/58b7f27f1fc30a377a6b3906d3f127fc166144f2/research/gilbreath_mod16_bipartite_sign_certificates_and_two_face_diagnostics_20261214.md#two-diagnostic-colors-detect-every-nontrivial-lucas-face).

Assign each vertex of the dyadic address cube of dimension m a k-bit mask. A face read is the XOR of its vertex masks. To make **every positive-dimensional coordinate face** have read weight at least d, the exact price is **ceil(3d/2)** when m≥2 (d channels at m=1; none at m=0).

Lower bound: take the reads u,v of two opposite parallel edges of any square. The square's read is u+v. Each channel contributes either zero or two to wt(u)+wt(v)+wt(u+v), but all three weights must be ≥d. This works for arbitrary, not just factorized, masks.

Upper bound: use the F4 label f(x)=∏(1+ωx_i) with ω²+ω+1=0; any face of dimension a with b fixed ones reads ω^a(1+ω)^b≠0. On its binary coordinates (s,t) use q copies of (s,t,s+t) when d=2q; append s,t when d=2q+1. All three nonzero words have weight at least d. Linearity gives the same minimum *distance*, so one can identify which of the four F4 symbols was sent. Only a four-word nearest-neighbor decoder is needed.

Thus robust zero-versus-nonzero detection with a common decoder on all faces and an ideal zero reference costs ceil(3(2e+h+1)/2) channels for e adversarial bit errors and h erasures. If a nonzero read had weight at most 2e+h, erase up to h changed coordinates, then split the remaining difference between two ≤e-error patterns to get the same received word for zero and that read. The construction attains the stronger guarantee of distinguishing all four symbols. Two erasures cost five channels, one bit error costs five, and one error plus an erasure costs six.

The extra channels keep odd-prefix suffixes visible modulo 16 in the independently marked model or on an all-odd half-source support. They do not recover the original scalar with no side information, and actual prime tapes need not have the required source parity.

## No dyadic restriction for full Pascal suffixes

With the [period-three F4 marking](https://github.com/eliottcassidy2000/math/blob/ad6a2e4657c8a9018da259815e1c6b1ed7a3c580/research/gilbreath_all_precision_optimal_adaptive_sign_reads_period_three_diagnostics_20261214.md), the same optimum holds for the binary-normalized suffixes at **every gate** of any full depth N≥2 (not just Lucas faces of a dyadic cone). For width k source labels v_0,…,v_N, two consecutive span-one suffixes read u=v_j+v_{j+1} and v=v_{j+1}+v_{j+2}, and the span-two suffix reads u+v because the middle binomial coefficient is even. This is the same lower bound. For the upper bound use v_i=α^i in F4 before coding: a suffix at (a,j) reads α^j(1+α)^(N−a)≠0 and the same binary linear expansion preserves it. At N=1 only one suffix needs protection, so d channels suffice.

In the all-precision signed receiver the guarantee applies to **a single gate's** normalized diagnostic difference: it has at least d affected channels at its leading valuation whenever its signed prefix is visible at the target precision. It is not, without a further argument, an error-correcting code on complete output vectors from arbitrary different sign boards at higher precision.
