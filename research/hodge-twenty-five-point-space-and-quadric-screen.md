# A 25-point dependence must be spatial, with no smooth quadric

Continue the [exclusion of planar supports](https://github.com/eliottcassidy2000/math/blob/e996639aef7358b489880d4ae782b88a89737440/research/hodge-twenty-five-point-dependence-cannot-be-planar.md) at the 25-point ordinary quartic threshold. Any support Γ of size 25 spans exactly a P³. In that span it has at most one quadric equation, and if it has one it is an irreducible quadric cone. The cone and the case with no quadric remain open.

## Span and quadratic equations

Γ is CB(7). In its span, a proper hyperplane containing ≥12 points would leave a nonempty CB(6) residual of size ≤13. The short-set bound [recorded in Picoco §1](https://arxiv.org/pdf/2201.01665) puts it on a line. A nonempty CB(6) set on a line needs ≥8 points, but a line can contain at most six quartic points by the ordinary incidence cap. Thus every proper hyperplane of the span has ≤11 points. If the span has dimension ≥4, the Segre bound is already ≤7: use the six-per-line cap, the 11-point cap for every proper subspace, and total 25 in dimension ≥4. This contradicts dependence. The planar case was excluded separately, so the span is P³.

Two coprime quadrics would give a degree-four carrier, already excluded. If there are two independent quadrics and no coprime pair, their linear system has a common linear factor: remove the greatest common divisor and choose a pair generically to avoid all factors of the first. Off the common plane their two residual linear equations put Γ on a line, giving a nonempty CB(6) residual again impossible. There is therefore at most one quadric. A reducible quadric lies in the union of two planes, with at most 22 points by the proper-subspace cap, also impossible.

## Exclude the smooth quadric

Let Q≅P¹×P¹ be a smooth quadric containing Γ. Use a nonzero dependence with all weights nonzero as in the preceding note. The degree-three and degree-four evaluation spaces are orthogonal in rank 25. Since their dimensions are increasing with degree, the degree-three dimension is ≤12. Restriction of cubic forms to Q surjects onto H⁰(O_Q(3,3)), of dimension 16. Thus the linear system of (3,3) equations through Γ has dimension ≥4.

Let its fixed divisor be C of type (a,b), allowing a=b=0. After removing C, the remaining system of type (u,v)=(3−a,3−b) has no fixed curves and still has dimension ≥4. In particular (4−a)(4−b)≥4 with 0≤a,b≤3, forcing a+b≤4. Two general members of the remaining system meet in a zero-dimensional complete intersection Z on Q, possibly empty: choose the second to avoid all the first member's components. This contains Γ′=Γ∖C.

Put m=max(a,b). A section of O_Q(m,m) can contain C and avoid every point of Γ′: multiply its equation by a general section of the globally generated complement O_Q(m−a,m−b). Lift to a form on P³ (for m=0 use the nonzero constant). If Γ′ is nonempty it is therefore CB(e), e=7−m. But the Koszul resolution of Z on Q gives surjectivity of H⁰(O_Q(e,e))→H⁰(O_Z(e,e)). Indeed H¹(O_Q(e−u,e−v))=0 since e≥4 and u,v≤3. Also H²(O_Q(e−2u,e−2v))=0 since e≥2 min(u,v)−1=5−2m, by the cohomology of P¹×P¹. Hence Γ′ has independent degree-e evaluations, incompatible with nonempty CB(e). It follows that Γ⊂C. If C is empty this is impossible, and otherwise its reduced support has degree ≤4, also impossible.

This leaves exactly a spatial dependence either on an irreducible singular quadric or on no quadric. The argument involves only the first ordinary-support threshold, not general singularities of the candidate divisor.
