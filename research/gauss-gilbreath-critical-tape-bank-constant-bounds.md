# Finite constants suffice in the critical tape-count window

In the [finite tape-count problem](https://github.com/eliottcassidy2000/math/blob/7d34ffd0286a7892536fab0e782cf7bf40f4959b/research/gauss-gilbreath-long-overlap-finite-tape-mixture-threshold.md), fix the block alphabet, M=A^(L+1) and q=e^(−τ/L), τ>0. Let K∼cM/L. The exact critical c is open, but the following distinction improves the order-only result:
```
c<τ e^(−τ)                       ⇒ strictly above the unrestricted mixture limit;
c>0 with e^(−τ)(τ/c)/(1−e^(−τ/c))<1 ⇒ attains the unrestricted limit 1−e^(−τ).
```
In particular a sufficiently large **fixed** multiple of M/L suffices. The argument uses periodic Euler phases rather than concentration around a uniform histogram.

For necessity, fix t>0. All tapes' time steps through L−⌊√L⌋ are contained in a common union of entrance cylinders of vanishing uniform mass. Between there and time ⌊(1+t)L⌋, K tapes reach at most K(tL+O(√L)) other window labels. The union carries discounted mass at least 1−e^(−τ(1+t))+o(1). Thus the lower bound is 1−e^(−τ(1+t))−ct+o(1), for every fixed t. Its derivative at t=0 is τe^(−τ)−c, giving a strictly stronger bound when c is below the claimed threshold.

For sufficiency, order the M distinct windows around an Euler cycle. Put K evenly spaced starting phases on its circle; consecutive phase gaps are either B=⌊M/K⌋ or B+1. From the common entrance, tape i appends the L letters of its chosen state, then follows the Euler cycle forever. The first L edges need not be controlled. For any edge in the cycle, its visits from the K phased tails have circular ages spaced at least B, beginning at a nonnegative age, with the schedule repeated every M. Thus the late contribution on that edge is at most
```
q^L (1−q)/[K(1−q^B)].
```
Indeed the ages through all K tapes and all laps, when jointly ordered, have successive gaps ≥B. Multiplying by M, the bound tends to e^(−τ)(τ/c)/(1−e^(−τ/c)). Under the strict inequality the late measure is pointwise at most U, and its mass is q^L; the remaining early measure costs at most 1−q^L in TV. The common-entrance bound gives equality in the limit. This improves the earlier iid-mixture estimate exactly in the regime where sampling variance need not vanish. The construction applies to arbitrary tapes, not prime attainment.
