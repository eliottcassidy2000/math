# How a nearly optimal nested deadline schedule must split

The [universal nested-deadline lower bound](gilbreath-nested-deadlines-sharp-universal-competitive-ratio.md) gives the sharp infimum C_* = 3/[8(log 2)^3] for limsup n²c_n, with c_n the sum of cubed log-gap lengths in a unit interval. The proof has a quantitative equality condition. It applies to adaptive schedules as well as predetermined schedules.

Let p_n be the fraction cut from the chosen gap of length l_n. Put s_n=2p_n−1 and x_n=n l_n h(p_n), where h is binary entropy in nats. Average over insertion times through N using weights (1/n)/(Σ_{j≤N}1/j), denoted E_N. If the schedule has finite ratio C=(1+η)C_*, then
```
limsup E_N[(x_n−1)²] ≤ η/2,
limsup E_N[x_n³ s_n²] ≤ 2η,
limsup E_N[s_n²] ≤ 18η.
```
In particular, at the sharp ratio the splits are asymptotically half-and-half and their chosen lengths satisfy n l_n→1/log 2 **in logarithmic density**. Moreover E_N[n²c_n]→C_*. This does not assert pointwise convergence, and does not by itself construct a schedule attaining C_*.

## Proof

As in the sharp bound, H_n=log n+O(1) for the Shannon entropy of the gap sizes. Thus E_N[x_n]→1. Set B=2C_*. The bound h(p)≤log(2) sqrt(4p(1−p)) from that proof gives the pointwise inequality
```
n³(c_n−c_(n+1))/B
  ≥ x_n³/sqrt(1−s_n²) ≥ x_n³(1+s_n²/2).
```
Summation by parts as before bounds the logarithmic average of the left side by C/C_*+o(1) in the limit superior. Since x³−3x+2=(x−1)²(x+2)≥2(x−1)² for x≥0, subtract 3E_N[x_n]−2 to obtain
```
limsup E_N[2(x_n−1)² + x_n³s_n²/2] ≤ η.
```
The first two claims follow. Split the average of s_n² at x_n=1/2; below this threshold its contribution is at most 4 E_N[(x_n−1)²], and above it is at most 8 E_N[x_n³s_n²]. This gives 18η.

For η=0, both centered quantities vanish in mean square, so bounded-away-from-zero exceptions have logarithmic density zero, and continuity of h then gives the chosen-length law. The exact summation-by-parts identity also gives
```
E_N[n³(c_n−c_(n+1))] = 2 E_N[n² c_n]+o(1).
```
Indeed Σ c_n<∞ and N²c_(N+1)=O(1). The left-hand average is squeezed to B at η=0, proving the stated log-average convergence.

The result explains in which sense a sharp strategy can remove the midpoint resonance without paying appreciably for its asymmetry. It is synthetic deadline geometry, not a statement about prime gaps.
