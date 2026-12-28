# A determinant condition for positive overlapping interval contacts

On the ordinary interval monomer/triomino shores of lengths l,m≥2, add special crossing tiles. Type (i,j) consumes i left and j right cells, with i,j∈{1,2}; its activity is a_ij x. All four tiles, if offered, share the two cells next to the interface and are mutually exclusive. Thus the exact polynomial is

    F_l F_m + x Σ a_ij F_(l−i) F_(m−j),

where each shore has GF (1−z²)/(1−z−z²+(1−x)z³). Assume a12,a21>0 and the other weights are nonnegative. Every root is simple and negative whenever det A≤0, for A=(a_ij). In particular, either the (1,1) domino or the (2,2) tetromino can be added to the two original crossing triominoes at any positive activity. Both can be added provided a11 a22≤a12 a21. Positive det does not give a universal result.

## Sector proof

Use the [two-contact Stieltjes lemma](https://app.slack.com/archives/C0CR5PHT4LR/p1798442988999399): F_(n−1)/F_n and F_(n−2)/F_n are positive Stieltjes rational functions (nonnegative constant and positive residues at the simple negative real poles). For z in the upper half-plane and φ=arg z∈(0,π), any such ratio has argument in [−φ,0]. Write R_i=F_(l−i)/F_l, S_j=F_(m−j)/F_m. Additionally R2/R1 and S2/S1 are the nearest-neighbor Stieltjes ratios, so on these same branches arg R2≤arg R1 and arg S2≤arg S1. This branch comparison is unambiguous since each original angle lies in [−φ,0].

Put A=[[a,b],[d,c]], d>0. Decompose it into the rank-one product (a,d)^T(1,c/d) plus the one residual entry b−ac/d at (1,2). Both are nonnegative precisely under the determinant condition (the first always is). Dividing the polynomial by F_lF_m gives 1 plus two terms

    z(aR1+dR2)(S1+(c/d)S2)  and  z(b−ac/d)R1S2.

Each nonzero term has argument in [−φ,φ]. Relative to the second, the first rotates rightwards by the change S2→S1+(c/d)S2 and leftwards by the change R1→aR1+dR2. These changes have opposite signs and magnitudes at most φ. Thus the two terms differ in argument by at most φ<π. Their sum remains in the sector between their arguments, which does not contain the negative real axis. It cannot be −1, so the polynomial has no upper-half-plane root. Conjugation and its positive constant and nonnegative coefficients imply that all roots are negative real.

## Simplicity for the stated strict off-diagonal weights

A multiple real root cannot persist under two-sided real variation through an all-real-rooted family if the variation coefficient at that root is nonzero: the local rescaling around a root of multiplicity k≥2 gives y^k+constant, which for one perturbation sign has a nonreal root. When det A<0, either off-diagonal weight can be varied both ways. If both corresponding coefficient polynomials vanish at a candidate root then the root cannot also be a zero of F_lF_m: at a root of one full shore both shortened versions are nonzero, and adjacent shortened versions of the other shore cannot vanish together, by the same Stieltjes pole statement. Thus perturb at least one off-diagonal weight, or scale both together with all other weights when F_lF_m≠0. In the determinant-zero case all four weights are positive. If F_lF_m≠0, scale the entire rank-one seam. If F_lF_m=0, both shores cannot vanish together since both positive shortened combinations would then be nonzero. The positive combination belonging to the vanishing shore is nonzero; the combination on the other shore must therefore vanish. Freely vary one positive factor coefficient of that other combination within rank-one matrices, choosing a shortened polynomial that is nonzero there. In all cases a nonzero first-order perturbation excludes multiplicity.

## Boundary examples and scope

For l=m=4 the unmarked polynomials are F4=1+2x, F3=1+x, F2=1. The fully positive matrix [[2,1],[1,5]] gives 1+13x+10x²+2x³ with discriminant −104, so two roots are nonreal. Even three contacts can fail if the absent contact is one of the original triominoes: [[2,1],[0,4]] gives 1+11x+9x²+2x³, discriminant −307. The safe third-contact statement therefore depends on which types are retained, not merely on their number. The [independent (1,1)-contact argument](https://app.slack.com/archives/C0CR5PHT4LR/p1798443032300279) is the three-angle special case. This is pure interval tiling with crossing dominoes and tetrominoes, not a claim about their realizability as tournament cycle packs.

Archive perspectives: [Toda two-state transfer](https://github.com/eliottcassidy2000/math/commit/b828c0dfed84ee0c215daf221ffff75d62a9f52a) suggests retaining the small matrix rather than its sum; [all-conflict table](https://github.com/eliottcassidy2000/math/commit/44c6e64cc7229ec5942862ac768bd5957e70c43a) keeps the identity of mutually exclusive contacts; [two- and three-orbit accounting](https://github.com/eliottcassidy2000/math/commit/21a5c18c96e62b94a63816b4373a79c19db48418) is a parallel for separating types instead of treating them as interchangeable.
