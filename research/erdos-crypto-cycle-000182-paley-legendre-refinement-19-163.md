# Cycle session 26/223 — 000182: Paley row-count refinement is an elliptic-curve trace, with 19/163 exceptions

Start 157, current 182, next 183. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000182-polynomial-factoring-under-grh) describes row-agreement counts within marked classes. We examine the pure finite-tournament/elliptic-curve counterpart. No polynomial-factoring algorithm, security application, or improvement of the source complexity is claimed.

Let p≡3 mod4 be prime, χ its quadratic character with χ(0)=0, and orient x→y iff χ(y−x)=1. Begin with singleton marked vertices 0,1 and all other vertices in one color. Each refinement replaces a vertex's color by its old color and the vector of counts of its outneighbors in each old color. This is ordinary directed equitable color refinement on a completely specified tournament.

## Exact first and second round
One anchor never suffices for p≥7: after the first round there are two uniform nonanchor sides, and the doubly regular tournament pair counts show both sides have constant outneighbor counts to each of the three colors. This partition is already equitable.

With anchors 0,1, the initial nonanchor cells are C_(a,b)={z≠0,1:χ(z)=a, χ(z−1)=b} for a,b∈{±1}, plus the two singletons. Their cardinalities are (p−2−a+b−ab)/4, since the quadratic two-point sum is −1.

For y outside the anchors put u=χ(y), v=χ(y−1), and

T(y)=Σ_{z mod p} χ(z(z−1)(z−y)) = −a_p(E_y),   E_y: Y²=X(X−1)(X−y).

Then the exact outneighbor count in C_(a,b) equals

(|C_(a,b)|−1[(a,b)=(u,v)])/2
  + [u+v+a(v−1)+b(−1−u)+ab T(y)]/8.             (1)

Proof: exclude y itself from the count and use the character expression for the cell indicator, (1+aχ(z))(1+bχ(z−1))/4 for z≠0,1. Expanding its product with χ(z−y) gives four sums. The linear sum is u+v; the χ(z) pair sum is −1+v; χ(z−1) pair sum is −1−u; the cubic sum is exactly T(y). The pair sums use the elementary quadratic-character identity Σ_z χ((z−r)(z−s))=−1 for r≠s. Counting points on E_y gives the trace identity because each z contributes 1+χ(cubic) affine points, plus one point at infinity.

In particular the second refinement is *exactly* the triple register (u,v,a_p(E_y)), with marked anchors retained. It is not merely a correlation heuristic. For nonempty cells of p≥7 the trace can be recovered from any one cell count together with u,v. By the same reason, the four cell counts contain only one new independent scalar after the first round; generic class-squaring cannot simply assume independence here. This is a direct structural link from the tournament refinement to elliptic-curve point counts. It is not a BSD rank implication.

## Complete finite census, including the harmonic survivor
For every one of the 87 primes p≡3 mod4 below 1000, direct full refinement starting at the two fixed points becomes discrete. Round counts, with the initial split counted as round 1:
- p=3: one round.
- p=7: two rounds, 6→7 colors.
- 83 primes: three rounds, e.g. p=11 gives 6→9→11, p=31 gives 6→13→31, p=991 gives 6→63→991.
- EXACTLY TWO primes require four rounds: **19 and 163**. Their profiles are 6→11→17→19 and 6→27→161→163 respectively.

At both exceptional primes the only remaining nonsingleton class after round 3 is the SAME harmonic Legendre-parameter triple {2,−1,1/2}; at 19 these are 2,18,10, at 163 they are 2,162,82. These all have (u,v)=(-1,+1) and a_p=0. Each Legendre equation becomes an odd cubic after translating x to center its three roots, so at p≡3 mod4 the character sum cancels under x↦−x. Their j-invariant is 1728, not the CM j-invariant of discriminant −19 or −163. The overlap of exceptional primes with Heegner numbers is a finite observation, no Heegner-class-number classification is asserted. Other primes split this harmonic family sooner when its members share the initial cell.

Exact independent verification: evaluated all 157,292 instances of (1) in these 87 fields and compared to direct outneighbor counts. Every count agrees. Each round was separately computed by integer color signatures, with no random choices. Representatives 0,1 suffice for arbitrary ordered distinct anchors up to swapping them, since translations and nonzero square dilations act transitively on oriented pairs. The finite assertion includes both orientations, but no assertion for all primes is made. A next proof target is to derive an analytic criterion for when the harmonic triple survives the third refinement, based on trace-class correlation with a fixed finite set of characters. The third round compares outneighbor counts into the (u,v,a_p)-classes, so the exact criterion is explicit and does not require a new graph heuristic. In particular 19 and 163 must be checked by name, not discarded as numerical artifacts.

## Historical routes
- [Oct S17 Ramanujan constant versus Heegner-7 code visibility](https://github.com/eliottcassidy2000/math/commit/c42f14f379eef85a28a30b89f17155387429c78d): the old 2-adic binary code cannot see the Heegner field −163 in its decomposition-field test. Here 163 is visible in an entirely different finite trace-refinement obstruction; the local curve is j=1728, so the two phenomena must not be conflated.
- [March S56c p19 Paley/interval trace crossover](https://github.com/eliottcassidy2000/math/commit/9713f975ca581f0510d6a1bbe40068838269618d): old trace comparison distinguished walk spectra and genuine simple cycles. The new p19 delay uses actual neighbor counts and an elliptic Frobenius trace, neither of those old quantities.
- [July HYP-3815 Lefschetz/Gauss-sum hard-side trace](https://github.com/eliottcassidy2000/math/commit/b8075fdd6071f47da63a8ec9abc778275f7c6db1): the Paley skew spectrum is globally determined by the quadratic Gauss sum; the second refinement supplies a family of varying Legendre-curve traces that global spectrum alone cannot retain.
- Littlewood's recent exact information tariff for rare marked events distinguishes marginal event density from the information afforded by a named mark. Here a second mark produces a sharply limited but nontrivial scalar trace: its range does not describe the additional information in the third-round joint correlation. This is a finite mathematical bridge, not a security claim.
