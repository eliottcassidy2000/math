# Fixed-mass boundary stability when the marks leave one unresolved pair

2026-12-12. [Euler's sparse integer result](https://github.com/eliottcassidy2000/math/commit/3f20d5f0b5f3cd65b4444756a43f84be4658535a) gives a sharp zero-boundary exponent when paired lists have equal totals within each pair. At a **single fixed positive total across the whole family**, the location of the unresolved block can change that exponent. We classify the first nontrivial case, allowing noninteger sampled powers too.

Take k sorted weights in [0,1] of fixed total T in (0,k). Mark k−2 proper prefix sums, leaving exactly one unresolved adjacent pair at positions j,j+1. Let ell=k−j−1 be the number of weights above it. Retain one power sum of exponent lambda>0, lambda≠1. For two profiles agreeing on the marked sums, write epsilon for the absolute power-sum discrepancy and Delta for the largest displacement of the sorted weights.

**The best uniform exponent in Delta<=C epsilon^alpha is**
```
alpha = 1/2,       if 0<lambda<=2 or T>ell;
alpha = 1/lambda, if lambda>2 and T<=ell.
```
Constants may depend on the fixed family parameters. The threshold T=ell is on the shrinking-pair side. For the unmarked k=2 problem the total alone always enforces the square-root case. In a normalized family with T=1, a top pair is always protected, whereas a nonterminal pair can shrink to zero. No minimum spacing among parts is assumed.

## Two-part curvature and the upper bounds

Subtract consecutive marked prefix sums. All singleton blocks are exactly known, and the sole double block has a known common sum S. Write its sorted pair as (S/2−w,S/2+w), where w>=0, and set G(w)=(S/2−w)^lambda+(S/2+w)^lambda. The sample discrepancy is |G(w_1)−G(w_2)| and Delta=|w_1−w_2|. The case S=0 is trivial. Since G'(0)=0 and G'' has constant sign, integrating the curvature bound over the allowed interval gives
```
epsilon >= (min |G''|) Delta²/2,
|G''(w)| = lambda|lambda−1|[(S/2−w)^(lambda−2)+(S/2+w)^(lambda−2)].
```
If a summand vanishes at an endpoint for a fractional exponent, apply the calculation in the interior and take a continuous limit. For lambda<=2 the nonzero larger coordinate is at most one, so the curvature has a positive uniform lower bound. For lambda>2 it is at least a constant times (S/2)^(lambda−2); since S/2>=Delta this always gives the 1/lambda estimate.

If T>ell, the upper ell coordinates can hold at most ell mass. The first j+1 coordinates therefore sum to at least T−ell. They sum to at most j(S/2−w)+(S/2+w)<= (j+1)S/2 by ordering. Hence S/2>= (T−ell)/(j+1). This forces the curvature lower bound back to a positive constant and gives the square-root estimate even for a high sampled power.

## Both sharpness constructions preserve the same fixed total

For the square-root lower obstruction, choose any common positive interior sorted profile with a tie in the unresolved pair and strict inequalities elsewhere, of total T. One can start at the all-equal list T/k, then add tiny increasing centered perturbations with only the required tied pair. Replace the pair by symmetric spreads delta and 2delta about its common center, keeping all singletons fixed. The displacement is of order delta, and the sample discrepancy is of order delta² by nonzero curvature at that center. This rules out any exponent larger than 1/2 even using strict lists.

If T<=ell and lambda>2, choose the double block proportions (1,3) and (3/2,5/2), both scaled by delta. Set each lower singleton to an identical small positive multiple of delta in the two profiles, smaller than the smallest double-block entry. The remaining mass goes equally among the ell upper slots in both profiles. This is possible for sufficiently small delta even at T=ell, since the mass allocated to lower parts is subtracted from T. The total is exactly fixed; all block sums agree; the sample discrepancy is a positive constant times delta^lambda by strict convexity. Upper singleton ties can be removed by identical small distinct adjustments preserving their sum. This gives sharpness at the zero boundary under precisely the stated mass condition.

For lambda>1 the [sup-norm convex repair of noisy cuts](https://github.com/eliottcassidy2000/math/commit/66a233f86e72cdb438bc8a7af8e8cd99957b43b5) extends the classification to small ordinary noise with known total: repair to exact cuts in [0,1], charge the sample by the bounded derivative of x^lambda, and apply the exact theorem. No such Lipschitz charge is asserted at zero for lambda<1.

This is a refinement of the finite marked-data dictionary, not a statement about Erdős #600's fixed-cap limits.
