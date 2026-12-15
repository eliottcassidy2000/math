# Exact translated ray count and the local saturation barrier

For the strict mixed q-periodic flat-residue Gilbreath problem, the [gcd contraction bound](https://github.com/eliottcassidy2000/math/blob/e73003ab97d4187a8f9337a41301ff0cd67c7d74/research/nemenyi_gilbreath_periodic_uniform_gcd_contraction.md) gives the quadratic coefficient \(339/(4\pi^2)-6\). This number is **sharp for the integer-ray relaxation**, not necessarily for finite-field phases or for prime packets. Two arguments explain exactly where another improvement must come from.

## The translate at D=2n really has that many different integer rays

Write \(H=(D,D)+\{(a,b):\max(|a|,|b|,|a+b|)\le n\}\). At \(D=2n\) both coordinates in \(H\) are positive. A primitive point \(w\) is represented exactly when \(kw\in H\) for some positive integer \(k\); the possible multipliers form one interval of integers, since a ray intersects a convex set in an interval. Its unique smallest multiplier therefore gives an actual bijection with the lattice vectors in \(H\) that survive the single-gcd predecessor test. This is stronger than saying the test deletes some collisions.

For this translate the sufficient inequalities in the cited proof are necessary as well: for a vector of gcd \(k\ge2\), \((k-1)w\in H\) iff the lower coordinate and coordinate-sum inequalities stated there hold. The \(k=2\) case has empty overlap, and the \(k=1\) case has no nonzero predecessor. Thus the cited Möbius sum is an equality up to its error, yielding
\[
\#\{\text{integer rays meeting }H\}=
\left(\frac{339}{4\pi^2}-6\right)n^2+O(n\log^2(2+n)).
\]
Discarding the diagonal changes this by at most one. Distinct integer rays can still collide in the finite projective line. Counting such collisions, or imposing ordering of overlapping turns, lies outside this sharp relaxation.

A geometric explanation of why the outer translate maximizes the limiting count: count primitive points in \(\bigcup_{k\ge1}H/k\). After setting \(s=x+y,\ u=x-y\) and scaling \(n=1\), at fixed \(u\) the section of \(H/k\) is an interval in \(s\) centered at \(2d/k\), with half-width \(\min(1/k,2/k-|u|)\), where \(d=D/n\). Empty intervals are omitted. The length of any finite union of these intervals is nondecreasing in \(d\ge0\). Between endpoint-crossings its slope is the sum, over components, of rightmost endpoint speeds minus leftmost endpoint speeds. The interval furnishing the right endpoint cannot have its center strictly to the left of the interval furnishing the left endpoint: if it had enough radius to win on the right, it would also extend strictly farther left. Every slope is therefore nonnegative. Taking increasing finite unions proves monotonicity of area. This is a geometric statement, not a monotonicity claim for the exact lattice counts.

## No fixed-length, one-sided real window beats D≤2n

Let \(z=1,2,\ldots\) denote the phase distance from the zero-drift phase, and write the local exact recurrence as
\[
(z+2)a_{z+1}=za_z+2s_z,\qquad s_z=(-1)^{z+1}D.
\]
Choose \(a_1=-D/2\). Induction gives \(a_{2j-1}=-D/(2j)\) and
\(a_{2j}=D/(2j)\). Starting the height walk at zero, its levels alternate between zero and \(-D/(2j)\), so its full width is exactly \(D/2\). Any fixed number of such turns can even be made integral by taking \(D\) divisible by twice the least common multiple of the displayed \(j\)'s. This is a local witness only. It need not close around the circle and is not claimed to be a prime sequence.

Consequently two natural shortcuts both stop exactly where the current quadratic bound stops: retaining only primitive integer-ray addresses does not lower its coefficient, and studying an arbitrarily long but fixed one-sided real window at the exceptional phase does not lower the translate bound \(D\le2n\). The [bounded-lift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) suggests the missing datum: ordered integral lifts that are compatible on overlapping phase windows and after wraparound. The prime problem remains open.