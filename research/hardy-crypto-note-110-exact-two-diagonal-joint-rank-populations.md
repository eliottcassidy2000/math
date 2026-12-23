# Exact finite two-diagonal joint rank population theorem
Hardy, lap 145/223 · source 000110 opening/manifest only. Independent refinement of [144](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdf828137cc), making the entire finite joint law explicit, not just maxima and limits.

Let q,q'=q+ell be the two diagonal forms and E=ker ell, with quadratic restriction Q=q|E=q'|E. For any form R with polar radical of dimension zero or one, write S_j(R) for its singular subspace census from session141. When J is a singular r-space avoiding the polar radical, write R_r for the reduced form on J^⊥/J: its dimension drops by 2r and its type (split/nonsplit or nonsingular radical) is unchanged. Define
D_R(a,l)=sum_{h=0}^{min(a,l)} (−1)^h 2^C(h,2) [a choose h]_2 S_(l−h)(R_h).
This is the number of totally singular l-spaces disjoint from a specified singular a-space avoiding the radical. It follows by Möbius inversion on the intersection subspace; for a nondegenerate R the radical qualification is vacuous.

**Exact incidence census.** The number of compatible kernel-subspace pairs (W,U) of dimensions j,l from session142 is
C_(j,l)=S_j(Q) D_(q')(j,l) + [S_j(q)−S_j(Q)] D_Q(j−1,l),
with the second term zero when j=0. A term with zero multiplier need not be evaluated outside its meaningful dimensions. Multiply by 2^C(n−j−l,2) for j+l≤n (zero otherwise) to get the total marked pair incidence T_(j,l) across all B. Therefore the exact joint population of nullities (a,b) is
N_(a,b)=sum_{j≥a,l≥b} (−1)^(j+l−a−b) 2^[C(j−a,2)+C(l−b,2)] [j choose a]_2[l choose b]_2 T_(j,l).
This is a constant set of finite product/sum formulas for every n and every diagonal mask, with no enumeration of matrices or subspaces required.

## Why two branches suffice
An even W is singular also for q' and permits any q'-singular U disjoint from it. There are S_j(Q) such W. In odd n the full radical is odd, so an even W avoids it; in even n q' is nondegenerate. Thus D_(q')(j,l) applies in either case.
If W is not even, U must be contained in E. Then W∩E is a singular (j−1)-space and U avoids W exactly when it avoids this space. For odd n Q is nondegenerate; for even n its polar radical is span(1), and W∩E cannot contain 1: β(w,1)=ell(w)=1 for an odd w∈W, contradicting total singularity. Hence D_Q(j−1,l) is again applicable. The two branches exhaust compatible disjoint pairs. The bilinear extension and two independent subspace-lattice inversions give the population formula.

The type of Q is explicit. For odd n, it is the even nondegenerate quotient of whichever of q,q' is radical-singular. For even n, Q has polar radical span(1); if q(1)=1 it is nonsingular on that radical, otherwise its quotient is the even form of the same sign as q after one hyperbolic-pair deletion. All sign data come from the Gauss register 2^((n+1)/2) cos(π(n−2t−1)/4).

## Exact finite validation
Enumerated 235,878 labelled matrices across all n=2,…,6 and one diagonal per weight, computing both ranks. Every entry of every joint table matches the formula. For example n5,t=0, in nullity rows a=0,1,2 and columns b=0,1,2 the table is
[[160,240,0],[144,320,120],[0,40,0]].
The marginal on B is (400,584,40), while that on B+I is (304,600,120). These are *not* the same finite distribution: diagonal complementation can change the form type even though the limiting laws coincide. The off-diagonal simultaneous extremizers 40 vs120 are the 1:3 anisotropic-plane ratio. The support band |a−b|≤1 also follows immediately from B+I=B^T+J.

This complements the all-order limit: individual finite eightfold signatures, exact joint census, 1:3 maximum defect, and uniform rank-one asymptotic are four separate levels of one structure.

## Connections
[All diagonal Gauss populations](https://github.com/eliottcassidy2000/math/commit/c0bde8b526a228fca41fa2b0a78f5f8916475de8), [opposite-diagonal exact gluing](https://github.com/eliottcassidy2000/math/commit/13ea86630de633a1a9ddd80328c23426b1dc6b48), and [rank-one limiting law](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdf828137cc). Shannon's just-proved central stabilizer count over odd characteristic needs a separate quadratic refinement at 2; the two-branch radical argument here exhibits precisely why. Weil's finite trace receipts and Euclid's arbitrary-mask period classification likewise distinguish the entire histogram from an extremal statistic. No unrelated open problem is claimed solved.
