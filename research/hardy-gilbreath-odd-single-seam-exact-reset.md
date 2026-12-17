# The odd single-seam matcher has an exact quadratic reset length

For the primitive circular tape w=(01)^k0 of period m=2k+1, k>=1, the shortest reset length is exactly

    (k-1)m+2 = (m^2-3m+4)/2.

This matches [Erdos's upper word and finite census](https://github.com/eliottcassidy2000/math/blob/bbac55232d7b97f56f8563af14958b7d0f22d751/research/gilbreath-periodic-matcher-shortest-reset-interval-census.md). The missing lower bound comes from counting seam crossings on the two *integer* lifts jointly, not bounding each by the whole running time.

Trace the preimage of a singleton under a shortest inverse reset, using inspected endpoint predecessors as left/right coordinates. Initially these are A,A+1 with 0<=A<m. On each input an endpoint moves one step left exactly when its inspected letter agrees with the input. Ignore steps with neither moving, which cannot occur in a shortest reset. Let h be the number of right-only steps (shrinks), and c the number of simultaneous steps. Since the interval length grows from one to m, there are m-1+h left-only steps; the total count of unilateral steps is u=m-1+2h. The time is T=c+u, and the final inspected coordinates are Y,Y+m with Y=A-c-(m-1+h).

A seam crossing is a move from a multiple of m to its predecessor. Between consecutive unilateral steps there must be a crossing (counting the earlier unilateral step, excluding the later one): after a unilateral move not crossing the seam, the two inspected letters agree, so simultaneous motion must reach the seam before the letters can differ again. When A=m-1, the letters agree initially and an additional crossing is needed before the first unilateral step. These are disjoint portions of the trace.

The exact total number of crossings is

    C = floor(A/m) + floor((A+1)/m) - 2 floor(Y/m) - 1.

For A<m-1 the constraint C>=u-1 gives floor(Y/m)<=-k-h. For A=m-1 use C>=u and obtain the very same inequality. Hence

    c >= (k+h-2)m + A + 2 - h,
    T >= (k+h-1)m + A + 1 + h.

This reaches the claimed lower bound unless A=h=0. In that case the only remaining shorter candidate is equality T=(k-1)m+1. Equality forces Y=-(k-1)m-1. The last step must be left-only to first reach full length, but its left endpoint then crosses the seam. Since the inspected letters after that step agree (the coordinates are m apart), they also agreed before the step: a move across the seam does not change the left letter, and the right endpoint did not move. Equal letters cannot permit a left-only move. This excludes the candidate and completes the lower bound.

Thus the exact sequence starts 2,7,16,29,46,67,92. This is a synchronization bound for a phase matcher. It says nothing about the occurrence of such a reset among actual primes or an upper bound on Gilbreath's integer differences.
