# Rank-three cross-parent angular banks are projective vector fields

[Fermat's ternary rank-three census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3cdce00f4627da857b32c2a8e27b311cb5259948/notes/scalar-angular-global-cancellation-between-parent-fibers.md) gives an eight-dimensional moment code, support eight parents, and exact cost 16 switches. This proof gives the geometry of that code and extends it to **every odd prime** at reciprocal degree one. Work on the order-p² ports in the balanced rank-three row-weighted model, ambient depth b≥2, angular weights j=p−2 and k=1. All statements below concern cancellation of the first denominator digit.

**Theorem.** Every passing bank has zero zeroth moment in each parent. Its first moments, modulo local zero-moment banks, are uniquely

    m_P = A P mod ⟨P⟩  for A in Mat₃(F_p)/F_p I.

The least genuinely cross-parent support is p²−1 parents, or 2(p²−1) marked switches. Every minimum moment field comes from a matrix with one two-dimensional eigenspace and a complementary one-dimensional eigenspace at a different eigenvalue. There are (p²+p+1)p²(p−1) distinct minimum moment words; this is not the number of distinct switch banks realizing them. For p=3 this gives 234 words at support eight. For p=5 it gives minimum 48 switches.

## Reduction on a line

Use the [normalized first denominator read](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3cdce00f4627da857b32c2a8e27b311cb5259948/notes/scalar-angular-global-cancellation-between-parent-fibers.md#setup-and-reduction). Write s_P for the sum of weights in parent P, and m_P for the linear child moment in the marked complement to P. On the line y·P=0 mod p, let c_P(y)=(y·P)/p mod p, using the canonical integer representatives. Full right reads with root y, after varying the lift by pλ, impose
```
Σ_{P on the line} α(P)^(p−2) [m_P·y + s_P(c_P(y)+λ(P))] = 0
```
for all α and λ. The right-row normalization only requires that λ vanish at one chosen coordinate vector on which y is nonzero; its restrictions to the line are therefore all linear forms on the two-dimensional underlying subspace. Left rows realize every reduced α. The powers α^(p−2) span binary homogeneous degree p−2, by reduced-grid uniqueness and invertible multinomial coefficients. Their products with λ span degree p−1. Evaluation of degree p−1 on the p+1 line points has rank p (a nonzero degree p−1 binary form cannot vanish at all of them), and the all-ones word is its annihilator: projective summation of a homogeneous form of degree p−1 is zero, by summing first over the full two-dimensional grid. Therefore s_P is constant on each line, hence is the same s everywhere.

For the remaining test, the annihilator of homogeneous degree p−2 on the p+1 marked points of the line is exactly the two-dimensional space of linear evaluations. Inclusion follows by multiplying to degree p−1 and summing, and equality is dimension since evaluation has rank p−1. Thus for each y the marked values m_P·y+s c_P(y) on that line are the restriction of a linear form.

## Why the common zeroth moment must be zero

If s≠0, scale it to 1. The last linearity test then gives a lift of every line to Z/p² annihilating every incident lifted point P+p m_P: simply subtract p times the linear form on each line. This would lift the entire marked projective incidence plane F_p over Z/p², which is impossible.

Here is an elementary impossibility certificate. Normalize the four points e₁,e₂,e₃,(1,1,1) by an invertible projective change of coordinates over Z/p². They lift to a frame because their reductions form a frame; first map the three axes, then scale their coordinates by units to normalize the fourth point. In the affine chart z=1 this fixes horizontal and vertical infinity, the origin, and (1,1). Intersections force (1,0), (0,1), and the diagonal direction (1,1,0) at infinity. From the point labelled (a,0), draw the diagonal with that direction to the horizontal y=1, then drop along the vertical to y=0. This forces the lift of the label (a+1 mod p,0) to have coordinate a+1 in Z/p² if the current lift has coordinate a. These lines and intersections are unambiguous: the defining equations have independent reductions, hence a unit minor. Iterating from 0 around the p steps would make the origin have x-coordinate p≠0 in Z/p². Contradiction. In particular the augmented-rank jump in the ternary calculation detects actual characteristic, not a choice of representatives.

## Integrate the zero-sum moments

Now each line has P↦m_P·y linear. Equivalently, over the dual numbers F_p[ε]/ε², each lifted point P+εm_P is annihilated by a suitable lift of each originally incident line. These infinitesimal collineations are exactly first-order projective linear changes of coordinates. To see this directly, subtract a global A so that the motions of e₁,e₂,e₃ and (1,1,1) vanish: choose its off-diagonal column entries to match the first three motions, then choose its diagonal entries to match the fourth modulo its scalar line. The rest of the plane is forced fixed by joins and intersections of those four points. Concretely, the same affine step just used constructs the whole x-axis from the frame; swapping x,y constructs the y-axis; grid intersections construct every affine point; directions from the origin construct all infinity points. The operations have a unit minor; now p=0 in the dual numbers, so there is no contradiction. Thus the remaining moments all vanish. A global A always gives compatible line motion (use −yA), and lower right reads vanish when s=0; left rows below the relevant depth are zero and higher ones have an extra p. This suffices for the full first-denominator test, not only a subsystem. Only scalar A fixes every projective point.

## Support and number of extremizers

For nonscalar A, its zero parents are its rational eigenlines. A proper eigenspace has at most dimension two; different eigenspaces form a direct sum. Thus there are at most p+2 eigenlines, and equality occurs exactly for two complementary eigenspaces of dimensions two and one with distinct eigenvalues. Subtracting from p²+p+1 gives p²−1 active parents. Each needs at least two switches because the zeroth moment is zero; plus and minus at two children realize each nonzero vector. For the number of minimum words, choose the plane eigenspace (p²+p+1 choices) then a complementary eigenline (p² choices). Modulo scalar addition the only remaining choice is a nonzero eigenvalue difference (p−1 choices). This proves the count without enumeration.

The comparison is on original marked scalar ports; no Fourier flag change or Lean projective lift is asserted.
