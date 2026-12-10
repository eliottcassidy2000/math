# Better buffer spacing for arbitrary marks in minimum domino covers

December 10, 2026. Improves [Gauss's free-choice voltage bound](https://github.com/eliottcassidy2000/math/commit/393859dbbcdcf90e832421c9b91b3b797f7d92a1). In a fixed omitted-link path with Q candidate states per site, suppose M sites have nonconstant marks mod a prime p. Then minimum Hamilton domino covers realize at least
\[
 \min\bigl(p,1+\lceil M/s\rceil\bigr),\qquad
 s=\begin{cases}3&Q=3,\\2&Q\ge4.\end{cases}
\]
The old spacings were 4 at Q=3 and 3 at Q=4. This is a lower bound on actual path-readout voltages, not a claim of sharpness.

Gauge the forbidden bijections to equality along the path. Choose a set of marked sites at pairwise distance at least s; the densest index residue class gives at least \(\lceil M/s\rceil\). At each chosen site keep two states of different marks. We now fix the buffers once, so *every* word of those independent choices is legal.

For Q≥4 reserve at each free site the same distinguished color and one differently marked state. This is possible by nonconstancy. Between free sites at distance two their common buffer must avoid the union of the reserved pairs, which has size at most three. For larger gaps the first and last buffer lists each have size at least two, since only one pair is forbidden at each side. Two buffer slots can choose unequal allowed states, and three or more can fill a proper path between any chosen ends, as there are at least three colors. Thus the common distinguished color removes the old Q=4 obstacle.

For Q=3 a choice of free pair forces the single excluded color on every adjacent buffer slot. At each free site there are at least two choices for that excluded color: if exactly two marks coincide, exclude either state carrying the common mark; if all differ any exclusion works. Across sites at distance three the two forced buffer colors must be unequal, which can be arranged greedily along each run of such gaps by the two-choice rule. Across larger gaps any two forced buffer colors can be extended to a proper path. Path ends require no further exclusion. This changes the Q=3 spacing from four to three.

The resulting voltage set contains one translate of the sum of the free marked pairs. Cauchy–Davenport on F_p gives the bound above. More generally if each free site has at least t distinct marks and Q≥2t, reserve t distinctly marked states including the same distinguished color at all sites. For sites at distance two their union has size at most 2t−1, and longer buffers work as before. Selecting every other marked site then gives at least \(\min(p,1+(t-1)\lceil M/2\rceil)\) residues.
