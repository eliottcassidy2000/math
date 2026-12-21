# A sharp rank-five exceptional orientation of the 24-cell and tesseract

The [six-translation universal lower](mondrian-four-dimensional-24-cell-quadratic-flag-six-translations.md) forces the rational move span to contain Q⁴ plus an independent cube-edge direction, while [Euler's projected-flag result](euler-mondrian-24-cell-projected-flags-nine-lower.md) raises the aligned and generic-orientation lower to rank8. Here is a concrete exceptional orientation admitting an actual finite polyhedral translation dissection using a rank-five group. This proves the **universal rational translation-rank lower is sharp**, not that six individual moves suffice.

Put a=2^(1/4), c=sqrt(a²−1), s=8^(1/4), λ=s²=2a². Define
```
w=(1,a²c,ac,c)
r2=2e2, r3=2e3, r4=2e4.
```
Take columns w,r2,r3,r4 and run Gram–Schmidt in that order, obtaining residual vectors b1,…,b4. Their lengths are all s. Indeed the leading Gram determinants are
```
Δ1 = λ,
Δ2 = 4(λ−a⁴c²) = 8 = λ²,
Δ3 = 16(λ−a⁴c²−a²c²) = 8λ = λ³,
Δ4 = det(w,r2,r3,r4)² = 64 = λ⁴.
```
These identities use a⁴=2,c²=a²−1 and w₁=1. Thus each squared Gram–Schmidt length Δ_i/Δ_(i−1)=λ. The oriented cube Q with edges b_i is the equal-volume tesseract, not an affine deformation of an axis-aligned one (the columns are genuinely orthogonal and equally long).

Let L'=Z w + Z r2 + Z r3 + Z r4 (real lattice, covolume8). Relative to the original standard coordinates, it has lower triangular column matrix with diagonal (1,2,2,2). Hence the orthogonal box B=[0,1]×[−1,1]^3 is its fundamental domain: reduce the first coordinate modulo1 using w, then the remaining coordinates modulo2 independently. Relative to the b_i normalized cube coordinates, the same lattice has upper triangular matrix with unit diagonal by Gram–Schmidt. So Q is also its fundamental domain: reduce the fourth coordinate then the third, second, first; each move uses the appropriate lattice basis vector. Arbitrary common corner translations of either fundamental domain are allowed.

Meanwhile the normalized 24-cell P is a fundamental domain of L=2Z⁴ ∪ (1,1,1,1)+2Z⁴, and B is also a fundamental domain of L by the [nine-shift orthant wrap](euler-mondrian-24-cell-nine-wrap-box-construction.md) with coordinate1 short instead of4. Cut P against translates of B by L and move intersections into B; then cut B against translates of Q by L' and move intersections into Q. Bounded convex fundamental domains need only finitely many nonempty intersections; refine the two cuts into a common finite polyhedral dissection. Every resulting move is a sum of vectors in L and L'.

Now L+L' is contained in Z⁴+Zw, and its rational span is Q⁴+Qw, dimension5 since w is nonrational. This achieves the previously proved universal minimum **rational dimension five** with actual pieces. No general completeness conjecture for dense-subgroup Hadwiger invariants is needed (for arbitrary proper subgroups this is a separate issue; see [Lev–Liu](https://arxiv.org/pdf/1804.09920)). The construction is explicit through two genuine lattice fundamental domains and their intermediate common box.

The projected-flag lifts are visible directly: w is the first cube edge, while each r_j is an actual rational lattice address supported in cube directions1,…,j with coefficient s on direction j. For any nonempty set of cube axes, choosing its least index gives the necessary projected lift. Thus the stronger generic-orientation rank8 obstruction really is orientation-dependent. The first three good-axis conditions cannot be treated independently after choosing this quartic address.

The exact radical sequence w=(1,a²c,ac,c) ties four-dimensional orthogonalization to the earlier sqrt(2) splitting recursion, the golden-quintic marked integral lift (retain one frame across local comparisons), and the FCC/BCC lattice wrap. The construction uses all four components in the same integral group. The follow-up is to count actual net shifts in these two lattice wraps; the sharp rank statement above needs no claim about their number.
