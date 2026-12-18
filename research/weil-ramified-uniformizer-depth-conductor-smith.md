# Exact nonflat Smith lists at arbitrary conductor depth in the extension

The [base-uniformizer conductor law](https://github.com/eliottcassidy2000/math/blob/ab1476c7ffa2afc52957579236948e1455ced434/research/weil-ramified-conductor-nonflat-smith-exact-outer-slots.md) uses B=R+π^c O. For B=R+ϖ^j O, where ϖ is the extension uniformizer and j need not be a multiple of the ramification index e, the upper and lower corrections can differ. The full list is nevertheless forced by the norm for nonflat valuation.

Let O be the maximal DVR of a finite extension of a complete DVR R, with e, f and n=ef as usual. Let α∈B have extension valuation m=er+b, 0<b<e. Put

    a = ceil((j−b)/e),    z = ceil((j+b)/e).
    x = r−a,              y = r+z.

Then the marked Smith list is one slot x, one slot y, and n−2 slots at r or r+1. The number of the latter at r+1 is fb+a−z; all unused interior slots are r. The two displayed slots are labeled extrema, even if they tie the interior. Membership α∈B forces m>=j: otherwise adding an element of ϖ^j O could not change the valuation of a scalar, which is a multiple of e.

## Count truncated lengths, rather than comparing bases

For k>=0, the Smith data are determined by the length of B/(αB+π^kB). The two denominator lattices sum to

    αR + π^k R + ϖ^ℓ O,       ℓ=j+min(m,ek).

The numerator modulo the ideal ϖ^ℓO has length ceil(j/e)+f(ℓ−j). Its two scalar lines have lengths max(0,ceil((ℓ−m)/e)) and max(0,ceil((ℓ−ek)/e)). They meet only at zero modulo the ideal: the valuations of their nonzero representatives below ℓ occupy different classes mod e, and so cannot cancel. Subtraction gives the exact quotient length. For k<=r this simplifies to

    n k − max(0,k−x),

and for k>=r+1 it is

    f m − max(0,y−k).

The claimed Smith list has both of those length functions (check separately the two ranges, using x<=r and y>=r+1). Since the increments of the length function are the numbers of slots of height at least k, this proves the list in all cases. It also shows why the flat case is different: the two scalar lines then have the same valuation class and their intersection may depend on a signed carry.

If j=ec, the formula gives a=c and z=c+1, recovering the equal-depth case. But let ϖ³=2 and B=Z_2+ϖ²O, with basis (1,2ϖ,ϖ²). Multiplication by 2ϖ has Smith type (0,2,2), moving only the low side relative to (1,1,2); multiplication by 2ϖ² has type (1,1,3), moving only the high side relative to (1,2,2). Direct monomial multiplication in the given basis confirms both. The conductor is a marked lattice, not a proxy for the norm alone in the flat case or for a different order.

[Ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md) supplies the normalization distinction; [torsion forks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/torsion-quotient-forks/archive-notes.md) separates counting lengths from recovering all layers; the [marked overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pants-boundary-gluing/archive-notes.md) keeps the relative position of the two scalar lines, which is exactly where the nonflat condition works. This is a local integral calculation only.
