# Dyadic shape probes: exact triangular area-budget threshold and integral repair

Continue the [rational-placement collision ideal](https://github.com/eliottcassidy2000/math/commit/07a43af5188a80326efd9037cf1126b0a9ab036e) and [Euler's rectangular chart repair](https://github.com/eliottcassidy2000/math/commit/f41c9ca0c3d2ee05071a26d7749bd80fd96b159c). Instead of separately bounding the two widths, bound each **block area** by 2^B. The dyadic exponent chart is then the triangle i,j≥0, i+j≤B. Keep the total retained area and the unweighted row and column width histograms as part of the readout. The inner width is fixed.

## Exact threshold and lattice

For each distinct primitive rational direction (m,n), let
```
B_mn(X,Y) = [2^m X^n − 2^n Y^m] / 2^min(m,n).
G(X,Y) = (X−1)(Y−1) ∏ B_mn(X,Y),
d = 2 + ∑ max(m,n).
```
For signed integer multiplicity differences D(X,Y)=∑d_ij X^i Y^j, the collision condition is exactly D∈G·Z[X,Y]. Indeed area weighting means transforming D to D(2X,2Y) before testing projected sums. Thus the old primitive direction factor becomes B_mn in the unweighted variables. Matching the histograms means D(X,1)=D(1,Y)=0. Each factor is primitive, and the rational kernel proof gives divisibility by their product over Q. Gauss's lemma then gives an *integral* quotient. The hidden lattice has no extra denominator or congruence condition in those quotient coordinates.

As total degree adds under multiplication, deg D=d+deg Q for nonzero D=GQ. Thus the first possible collision under the per-block area ceiling has **largest block area exactly 2^d**. Below that ceiling the bank is injective, while D=G attains the threshold. Split its positive and negative integer coefficients into two valid masks; the matching histograms ensure equal outer dimensions and counts, and the bank ensures equal retained area. This concerns maximum individual area, not minimum total retained area.

The number of hidden integer directions in the triangle is precisely
```
0                        if B<d,
(B−d+1)(B−d+2)/2          if B≥d.
```
It counts the integer coefficients of Q on the smaller triangle, not on a rectangle. One primitive direction with m=1 and n=B−1 (or the reverse) is therefore *already injective on this dyadic area chart*, for B≥2. For B=1 any nondegenerate rational direction suffices. The direction ratio is allowed to depend on the known bound.

## Exact extra-coordinate repair

If B≥d, put r=B−d and mark one degree-d exponent of G that is first in graded lexicographic order, taking 'first' here to mean greatest. Read D's coefficients at that exponent plus every exponent of total degree ≤r. They remain inside the original triangle. Descending graded lex order recovers Q by triangular elimination: at the shifted location of q_α the diagonal coefficient is the nonzero marked coefficient of G, and every off-diagonal term uses an earlier quotient coefficient. This is a repair for an unknown board after choosing one feasible completion of the original data; the differences to that completion are the D coefficients.

Fewer exact singleton multiplicity reads cannot guarantee recovery even adaptively over unrestricted nonnegative multiplicities. For any putative budget below the lattice rank, there are only finitely many possible queried coordinate subsets in the triangle. For each subset of that size choose a nonzero integer kernel vector supported on the triangle that vanishes on that subset, by rational linear algebra and clearing denominators. Choose one common positive reference board large enough to absorb every negative coordinate of this finite list. The adaptive path from this reference picks one of those subsets; its kernel partner gives the same original readouts and responses on every query along the path, but a different shape list.

This specializes to the marked dyadic shape model, not arbitrary integer widths or noisy measurements.
