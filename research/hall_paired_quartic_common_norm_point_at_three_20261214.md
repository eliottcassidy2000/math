# The two Hall quartics can lift locally without lifting the same norm point

The [separate local lifting criterion](https://github.com/eliottcassidy2000/math/blob/f89ce205b3a4caa6ff21ca84f6e8b3eaf09f2324/research/hall_ordered_root_quartics_local_splitting_at_three_20261214.md) gives points on C and D over a finite extension K/Q_3 if f is even, 4 divides e, or -3 is square. Here e and f are the ramification index and residue degree. Requiring the two points to map to the **same** point of U²+3V²=-1 is strictly stronger.

**Theorem.** The smooth projective normalization of the fiber product of the two covers of the norm conic has a K-point exactly when

    f is even, or (4 divides e and 3 is a square in K).

This includes points away from infinity and away from the finitely many exceptional parameter values.

## Finite points

The cover maps are (U,V)=(2w,2r²+1) on C and (2s,6k²-1) on D. Their finite matching condition is therefore

    w=s,      r²+1=3k²,      w²=-3r⁴-3r²-1.

For even f, take k=0 and r²=w²=-1. Varying k in a small neighborhood keeps both nonzero square classes fixed, so one can move off exceptional parameters.

Suppose f is odd. An integral r gives w²=-1 in the residue field, which is impossible. Thus r is nonintegral, and r²+1 is a nonzero square: its quotient by r² is in 1+the maximal ideal. The seam r²+1=3k² forces 3 itself to be square. Since -1 is nonsquare when f is odd, this excludes -3 being square. The separate criterion for C now forces 4|e.

Conversely, if f is odd, 4|e and 3 is square, choose the nonintegral finite r from the constructive tie case of the separate criterion (v(r)=-e/4). Then r²+1 is square and so is (r²+1)/3, providing k. The defining equation on D agrees after substitution and the same w works. The variables are nonzero at this witness and the nonzero square conditions persist in a neighborhood.

## Points at infinity and a strict counterexample

A norm-conic point at infinity has U²+3V²=0, and hence requires -3 to be square. Over such a point the maps are ramified at infinity in the respective quartics (the conic coordinate V has a double pole as a function of the quartic coordinate). The normalized fiber product nevertheless has two possible phases of the ratio k/r, whose square is 1/3, by dividing r²+1=3k² by r². Thus for the normalized fiber product a lift at infinity requires both 3 and -3 square, forcing f even. The same necessity follows at any branch using the local unit r/k and evaluating its square. Here *fiber product* means the smooth projective normalization; the singular scheme fiber product can have a rational intersection of branches without a rational branch on the normalization.

In particular K=Q_3(sqrt(-3)) gives points on both separate covers and on the conic, but no common marked lift on the normalization: f=1, e=2, and 3 is nonsquare. The count of separately viable views is not a certificate for their joining. The extra squareclass is exactly the relative phase of the two ramified local parameters.
