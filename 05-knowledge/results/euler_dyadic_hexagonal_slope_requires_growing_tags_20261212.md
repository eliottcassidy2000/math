# The optimal dyadic hexagonal slope requires growing short tags

[Shannon's two-mark packing law](https://github.com/eliottcassidy2000/math/commit/0e31a96d1dac57bab9971747bd6b1664a37fb645) gives optimal monomial slope \(3k^2\) per square-zero mark at \(P=4k\) and an explicit fixed-tag construction at \(P\equiv2\pmod4\). The distinction is forced. **For every \(P=4k\) with \(k>1\), no fixed pair of integer short tags can attain slope \(3k^2\)**, even with arbitrary (not necessarily periodic or arithmetic-progression) centers and allowing \(o(r)\) overhead. It is the noncyclic geometry of the even hexagon that rules it out.

Use the address triangle \(T=T_{2k-1}\) and Shannon's shadow \(S\) of size \(M=3k^2\), with \(S-S\subseteq T-T=\{(x,y):\|(x,y)\|\le2k-1\}\) for \(\|(x,y)\|=\max(|x|,|y|,|x+y|)\). Fix \(\phi(x,y)=a x+b y\), with \(\phi|_T\) injective as required by any valid read. The one-dimensional monomial problem is to pack disjoint translates of \(\phi(T)\) at distinct centers \(A\) in a finite interval of tags. It packs the same number of disjoint \(\phi(S)\) shadows (after a constant shift if necessary).

## Near-optimal fixed-tag packing would give a periodic exact tiling

Suppose finite packs of r centers fit in intervals of length \(Mr+o(r)\) as r grows. Their disjoint shadows cover \(Mr\) integers, leaving \(o(r)\) uncovered in those intervals. Consequently there are arbitrarily long runs of consecutive *covered* integers. Translate each such run about zero, retain the packing condition for T, and use a diagonal subsequence of the binary center strings. This gives an infinite center set with **exact shadow coverage and no triangle collisions**. Both conditions are finite window constraints, since the two projected shapes are fixed finite sets.

If \(g=\gcd(a,b)>1\), restrict the center set and coverage to a single residue class modulo g and divide by g; the same two constraints hold for the primitive linear projection. Hence it suffices to work with \(\gcd(a,b)=1\). For such a fixed pair the finite window constraints are a finite directed graph on overlapping allowed bit windows. An infinite admissible word visits a recurrent state, so the graph has a cycle. Repeating that cycle gives a **periodic** admissible center set \(A\) of some period L, with \(|A\bmod L|\,M=L\). This periodization step is crucial: a sparse set of defects at large widths may not itself be periodic, but an exact packing at its limiting density must allow a periodic replacement.

## Lift the strip back into the plane

Take \(\Lambda=\phi^{-1}(A)\subset\mathbb Z^2\). Its distinct points have hexagonal norm separation at least \(2k\): if a nonzero difference is in \(T-T\), then either its projection is nonzero and gives a triangle collision at two centers, or its projection is zero and violates injectivity on T. Thus the open hexagons of radius k around \(\Lambda\) are disjoint. Surjectivity of primitive \(\phi\) implies that \(\phi^{-1}(L\mathbb Z)\) is an index-L lattice and \(\Lambda\) consists of \(|A\bmod L|\) of its cosets. As the continuous radius-k hexagon has area \(M\), their periodic packing has density one. Periodicity and local finiteness then force a tiling: any point outside the union of the closed hexagons would have an open neighborhood outside, costing positive density.

This tiling must be edge to edge. In the Euclidean realization of the same affine hexagon as a regular hexagon, a corner cannot meet the interior of a neighboring side: angles 120 and 180 leave a gap of 60, which cannot be filled by such tiles. Therefore across every side the next tile has the unique opposite-side alignment. In the original coordinates the six neighbor translations generate
\[
k\{(x,y)\in\mathbb Z^2:x\equiv y\pmod3\}
=\langle(2k,-k),(-k,2k)\rangle .
\]
Starting at any center, all points of this lattice coset are forced. Its determinant equals the tile area, so it supplies all centers. But \(\Lambda=\phi^{-1}(A)\) is invariant under translation by the primitive kernel vector \((b,-a)\); a coset of the displayed lattice is invariant only under vectors in \(k\mathbb Z^2\). This contradicts primitiveness when \(k>1\).

Therefore every fixed tag pair has a strictly worse asymptotic slope; the bounded-width hexagonal projection must keep changing as the population increases. With k=1 the obstruction disappears, and in the other even-cutoff parity Shannon's cyclic lattice supplies the opposite construction. The two regimes actually distinguish cyclic versus noncyclic projection of the optimal plane packing, not just the numerical sizes of the shadows.
