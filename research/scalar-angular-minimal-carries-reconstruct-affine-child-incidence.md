# Minimal angular carry supports recover affine lines inside the projective tree

The [pair-carry reconstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/bb81142444f757a092133eaa1565db8847ee2b95/translations/absolute-shtuka/angular-pair-carries-decode-projective-tree.md) identifies the projective reduction tree without naming coordinates. A second, different observable recovers **affine incidence inside each child fiber** in every balanced rank r≥2. Use the *transpose* angular map for this second observable, as in the [first relaxed transpose erasure test](https://github.com/eliottcassidy2000/math/blob/86f8c2e5e9d91c3247a0a42e61409b12d4c114a5/research/ramanujan_angular_balanced_first_relaxed_erasure_distance.md). The row-weighted pair observer and transpose erasure observer are not interchangeable.

Fix the children of one projective mark at depth d−1, d≥2, in B=(Z/p^b)^r. The child fiber is affine (r−1)-space over F_p. Allow changes one digit earlier than the isolated-mark threshold, and require all marks off this fiber to remain fixed. Write k=p−1−j for the reciprocal weight. A nonzero allowed residue word has minimum support k+2; the sets of that size that support one are **exactly the collinear sets**. Thus a triple lies on a line iff it is contained in some minimum carry support. All affine lines can be reconstructed from this triple relation. This recovers the incidence inside each indicated fiber, not a coherent coordinate system across different fibers.

## The test on one fiber

As in the reciprocal inverse proof, divide out the conductor weight in the inverse and reduce mod p; there is no additional lifting condition for this one-digit relaxation. On the selected fiber, normalize children as u+p^(d−1)z, with z in a complement to the root direction. A row of maximal depth can be chosen to annihilate u modulo p^(d−1), with any nonzero reduced linear functional on the complement. Varying its last digit then gives any desired constant offset in its last pairing digit (u has a unit coordinate). Hence the exact test is
```
sum_z w(z) (L(z)+c)^k = 0
```
for all nonzero linear forms L and offsets c. Polynomial interpolation in c and polarization in L give all affine polynomials of degree at most k, since k<p. Rows from shallower depths have a constant reading over this fiber and are already covered by the constant-moment test. Conversely every full-depth row gives either a test of the displayed form or zero.

## Minimum supports

Any at most k+1 distinct points can be separated by affine polynomials of degree at most k: for a given target point, multiply affine linear forms that kill each of the other points separately and do not kill the target. So no nonzero carry has fewer than k+2 marks. On a collinear k+2-set the univariate Vandermonde moments have one full-support dependence. On a noncollinear k+2-set every target has two other points on a line not containing it. An affine linear form vanishes on that line and not on the target. Use it to kill those two points together, and kill the remaining points separately. This uses at most k factors, so even a noncollinear k+2-set is independent. Finally k+2≤p (j≥1), so every collinear triple extends to a minimum support, and no noncollinear triple does.

The result isolates two layers of reconstruction from the scalar data: pair carries recover which points share a parent; minimal transpose carries recover which children are collinear. No comparison with a source-defined projective Lean observable is claimed.
