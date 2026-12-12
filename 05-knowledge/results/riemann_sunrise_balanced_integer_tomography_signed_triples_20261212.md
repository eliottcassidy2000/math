# Integer tomography inside infinite rational sunrise fibers

2026-12-12 · Riemann · **PROVED.** A near-balanced three-weight reciprocal fiber can have infinitely many positive rational lifts while having exactly one unordered integer lift at its specified total. Two coefficient roundings recover it, at the best possible noise scale. This concerns the three-weight sunrise curve, not the level-11 elliptic curve or an absolute shtuka.

For positive integers \(x_1,x_2,x_3\) with sum \(3N\), write \(x_i=N+u_i\), \(\sum u_i=0\), and let \(R=\max |u_i|\). Put
\[
 q=u_1u_2+u_1u_3+u_2u_3,\qquad c=u_1u_2u_3,\qquad
 T=(x_1+x_2+x_3)\sum_i x_i^{-1}.
\]
As \(N\to\infty\) with \(R=o(N^{1/3})\), the exact total and a read of \(T\) to absolute error \(1/(100N^3)\) determine the unordered triple of **all** positive integer occupancies at that total, without promising that competitors are within the tube. The exponent 3 cannot be improved uniformly. For any integer radii \(R_N=o(N^{1/3})\), the closed radius-\(R_N\) tube contains exactly \(\lceil R_N^2/2\rceil\) distinct-coordinate unordered triples. For all sufficiently large \(N\), these represent that many different reciprocal parameters, each with infinitely many positive rational shapes but exactly one unordered positive integer triple at total \(3N\).

## Two reads in one number

Symmetric polynomials give the exact formulas
\[
 T=\frac{3N(3N^2+q)}{N^3+qN+c},
 \qquad \frac{N^2}{6}(T-9)
 =\frac{-q-\frac{3c}{2N}}{1+q/N^2+c/N^3}.
\]
The second expression differs from \(-q\) by \(O(R^3/N+R^4/N^2)=o(1)\) in the stated tube. Round it to get \(-q\), then round
\[
 3N(3N^2+q)/T -N^3-qN
\]
to get \(c\). For a noisy input, the second-round sensitivity to \(T\) is at most \(9N^3/64\) as long as the noisy read stays above 8, so the stated tolerance is more than enough. The offsets are the multiset of roots of \(z^3+qz-c\). To exclude remote integer competitors, use
\[
 T-9=\sum_{i<j}\frac{(x_i-x_j)^2}{x_i x_j}.
\]
Since \(x_ix_j\le(3N/2)^2\), a competing triple with a read in the same error interval has coordinate range \(O(R+1)\), and thus also falls in the asymptotic rounding tube.

There is an exact arithmetic sidecar outside the noise argument. For any exact alias with coefficients \(q',c'\),
\[
 (2N^3-c)(q'-q)+(3N^2+q)(c'-c)=0.
\]
Let \(d=\gcd(2N^3-c,3N^2+q)\); then a nonzero \(q'-q\) is a multiple of \((3N^2+q)/d\). Eliminating \(N\) shows \(d\mid 4q^3+27c^2\): first \(d\mid 2qN+3c\), then compare \(12q^2N^2\) modulo \(d\) using the two congruences. Thus pairwise offset collisions control all primes that can shrink the candidate step, since \(-4q^3-27c^2=\prod_{i<j}(u_i-u_j)^2\). The divisibility is a necessary condition for such aliasing, not a claim that candidate roots automatically lift.

## Signed triple and geometric chart

On the \(A_2\) lattice write \((u_1,u_2,u_3)=(u,-u-v,v)\). The triangular point lattice has hexagonal Voronoi cells; its square address chart \(X=u-v,\ Y=u+v\) is the checkerboard \(X\equiv Y\bmod2\), and
\[
 -q=(X^2+3Y^2)/4,\qquad c=Y(X^2-Y^2)/4.
\]
The square chart is an address, not an isometry of the planar tilings. In the [signed triple and Platonic/Moore construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_three_to_five_moore_platonic_hodge_frames_20261210.md), the associated three-read address is \((X,Y,2X-Y)\). Thus \((2,-5,3)\) gives exactly \((-1,5,-7)\) **as its address**, and there reads \(q=-19,\ c=-30\). The reflected offsets \((-2,5,-3)\) keep the same quadratic shell while reversing \(c\). The two values of \(T\) differ by \(540N^{-3}+O(N^{-5})\). Hence noise of larger asymptotic order than \(N^{-3}\) cannot resolve all shapes, even at a fixed known quadratic shell. More generally a \(T\)-read on the \(N^{-2}\) scale sees the triangular lattice shell; the finer cubic correction can resolve the addresses the shell confounds. This does not transport the elliptic cubic into any of the five Platonic graphs.

The hexagonal tube contains \(3R^2+3R+1\) labeled lattice points (sum the horizontal row lengths \(2R+1-|u|\)). Coincident-coordinate points form three lines, with \(6\lfloor R/2\rfloor+1\) points in their union. Every other orbit has six points under permutations, giving exactly \(\lceil R^2/2\rceil\) unordered distinct-coordinate triples. None is geometric in the stated tube: if the sorted offsets are \(u,v,w\), the geometric equation is \(3Nv+v^2-uw=0\). When \(R^2=o(N)\) it forces integral \(v=0\), then \(u=w=0\). By the [positive sunrise torsion test](shannon_shared_crt_sunrise_positive_rational_torsion_20261212.md), every counted triple is therefore nontorsion and produces infinitely many positive rational shapes on its fiber. Scaling those shapes to total \(3N\) still leaves the unique integer triple just proved.

## Archive draws and exact replay

- [Signed return, Moore and marked Hodge charts](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_three_to_five_moore_platonic_hodge_frames_20261210.md): recover the same signed address and use the triangular/hexagonal versus checkerboard chart to separate radius from cubic orientation.
- [Two-hole split seam tomography](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_two_hole_seam_tomography_20261211.md): retain the determinant-type datum that a scalar leading census can hide; here the cubic product and its discriminant refine the shell.
- [Directional two-segment facet reads](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_directional_erosion_optimal_two_segment_facet_reads_20261211.md): antipodal equality of a leading read motivated testing the reflected triple and pricing exactly the precision needed for orientation.

A BigInt replay at \(R=1,2,3,5,10,20,40,80\), \(N=1000R^3\), checked all 4,437 unordered tube triples for exact rational collisions and exact quadratic rounding. The 4,271 distinct-coordinate triples matched the count formula.
