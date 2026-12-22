# Critical integer carry: cubic upper constant 15 by a positive averaging jet

December 22, 2026. **Proved for the unrestricted signed carry model**, not the pinned phase or Collatz. We improve the [constant 180](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md) and [the subsequent moving-average/Chebyshev bound 21](https://app.slack.com/archives/C0CR5PHT4LR/p1797903393636909). The latter independently identified the exact digit cancellation. Replacing its endpoint supremum extrapolation by the exterior Legendre reproducing kernel gives

    limsup L_min(r)/r^3 <= 15.

## Model and smoothed carrier

Use the [real-tail construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md): b=17^r, D=17b+65, a=64/81, e_j=81y_j−64y_(j+1), y_0=b and y_L=0. Required moments of carries on polynomials p of degree <r equal the exterior functional −(64b/81) Σ_(n>=1) a^(n−1)p(−n). Keep the greedy integral ramp through its first zero at s, with 0<=y_j<=b and limsup s/r<=tau=log(17)/log(81/64)<12.03.

Set C=15, M=Cr^3, I=[s+1,s+1+M] on the integer grid. Take a free box |v_i|<=0.99b on I, zero outside, and put y_j=(1/h) Σ_(l=0)^(h−1) v_(j−l), h=4096 fixed. Its support is I+[0,h−1], with zero joins. The exact digit bound is

    |81y_j−64y_(j+1)| <= (17+128/h)*0.99b < 17b.

Indeed y_j and y_(j+1) share h−1 terms; the remaining coefficients are 81 and −64. This includes zero-padded joins. In direction p, the support of the box image is 0.99b Σ_(i in I)|q(i)|, q(i)=h^(-1) Σ_(l<h)p(i+l).

Write J=[s+1,s+M+h], W=length(J)=M+h−1, A=integral_J |p| and S=sup_J |p|. Uniformly over p of degree<r, the ordinary Legendre kernel gives S<=r² A/W. Markov on J gives sup|p'|<=2r² S/W=O(S/r). The trapezoid sum for |p| differs from its integral by O(S): its derivative has variation at most 4r sup|p'|=O(S), partitioning at zeros of p and p''. On a unit cell the trapezoid error is bounded by the variation of the derivative there (piecewise derivative, jumps included), by subtracting a linear function. Every shifted grid I+l differs only by O(h) end sites from the full J grid. Averaging the signed evaluations cancels only in windows containing a root of p: at most rh windows, with values at most h sup|p'| there. Consequently

    Σ_(i in I)|q(i)| >= A−O_h(S) = (1−O_h(1/r)) A.

This is uniform even for a polynomial with many roots or a maximum at an endpoint.

## Exterior reproducing kernel instead of endpoint maximum

For x at distance u outside the left of J, reproducing p from J gives

    |p(x)| <= A/W * Σ_(d=0)^(r−1) (2d+1) P_d(1+2u/W),

because |P_d|<=1 on [-1,1] and the exterior polynomial is positive. The finite expansion from Rodrigues is
P_d(1+2v)=Σ_(k=0)^d binom(d,k)binom(d+k,k)v^k.
For u/r in a fixed compact interval, the rescaled kernel converges uniformly:

    (1/r²) Σ_(d<r)(2d+1) P_d(1+2u/W)
        -> Σ_(k>=0) (u/(Cr))^k / (k! (k+1)!),

where the right-hand side is evaluated at the actual scaled u/r. For each fixed k, the sum of (2d+1)binom(d,k)binom(d+k,k) divided by r^(2k+2) tends to 1/((k!)²(k+1)), by its polynomial leading term and Riemann sum. Domination follows from binom(d,k)binom(d+k,k)<=(2r²)^k/(k!)², including k>d as zero. This justifies uniform summation.

Discarding even the advantage of shrinking carries near the ramp end, its support demand divided by bA therefore has limsup at most

    (1/C) integral_0^tau Σ_(k>=0) (v/C)^k/(k!(k+1)!) dv
      = Σ_(k>=1) (tau/C)^k/(k!)²
      < 0.979     (C=15).

The last strict bound uses tau<12.03, so tau/15<401/500. Sum the first five terms and bound the rest by the sixth term divided by 1−(401/500)/49. The exterior geometric demand from −n is still O(bS), by the Chebyshev bound |p(−n)|<=S exp(2r sqrt((s+1+n)/W)), and n-dependent factor bounded by const·exp(lambda n/2), lambda=−log a. Thus it contributes o(bA). The total demand is strictly below the smoothed box support in every direction for sufficiently large r.

Convex separation gives a real tail satisfying every moment simultaneously. Its coefficients need not be rational initially. The required tail Taylor coefficients are integers, so [quotient rounding](https://github.com/eliottcassidy2000/math/blob/main/research/principia-critical-carry-integer-cubic-upper.md) on the full enlarged support makes them integer while preserving all r moments, moving each carry by at most 2^(r−1). The digit perturbation <=145*2^(r−1)=o(b) fits the strict slack in the smoothed box bound. Prefix and end remain fixed. Total length 15r³+O(r)+h, proving the claim.

More generally every C with Σ_(k>=1)(tau/C)^k/(k!)²<1 works: first pick a box radius strictly between that value and 1, then choose fixed h large enough. This is a sufficient upper-bound method, not a matching extremal lower bound.

## Archive transfer, with limits

- [THM-2054, Fejer whole-product decorrelation](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-2054-relative-fejer-whole-product-decorrelation.md): positive averaging controls amplitude while charging losses at boundaries. Here the boundary loss is measured at polynomial sign changes, not Fourier resonances.
- [S128, triadic feedback](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session128_triadic_pisot_feedback_20261031/README.md): separates exact algebraic inverse/resolvent from convergence radius. Here quotient rounding, not smoothing alone, supplies integrality.
- [S268, physical tomography](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session268_composable_tournaments_20261111/SYNTHESIS.md): the named q-response is exactly what uniform substitution consumes; here the jet is exactly what the moment image consumes, without requiring the original carrier to be recovered. Support tests over all polynomial directions share a single feasible carrier.

Next: improve via the sharp asymptotic L1 exterior polynomial extremum, rather than the pointwise reproducing-kernel upper estimate; separately retain pinned phase constraints.
