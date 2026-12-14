# The infinite disjoint-cone cover is a cut condition, not a color bound

Use right-end coordinates: the absolute-difference cell (x,t) depends on top sites [x−t,x], and its full input triangle contains (y,s) exactly when [y−s,y] is contained in [x−t,x]. A cone consists of **all** of these cells. Two cones are disjoint when they share no cell (touching along geometric edges of cells is irrelevant). Let marks be any set of cells, e.g. the orange cells after removing the leading-one rail. The result concerns this precise input-cone model, not arbitrary geometric triangles.

## Exact finite or infinite envelope

Associate one closed integer interval to each mark. Join intervals if they share a top site; use connected components under finite chains. The union of a component is an integer interval, possibly unbounded. Each disjoint cone cover must assign the entire component to one cone: a mark's cone contains its entire input interval, so two intersecting projections cannot be assigned to disjoint pieces. If the component has union [L,R], its unique smallest possible cone has apex (R,R−L). For distinct components these smallest cones are disjoint, because they already have disjoint top intervals.

For any region W in which every ancestor of every allowed cell is allowed, existence of a cover by finite, disjoint cones contained in W is therefore equivalent to:

1. Every component has a bounded input interval.
2. Its forced merge apex lies in W.

Necessity of the second condition follows even for a cover using larger cones, since the merge apex is an ancestor of the larger apex. Minimum total number of cells is obtained componentwise by the forced cones, each of area (R−L+1)(R−L+2)/2. In a finite instance this is a sorted interval sweep, not a set-cover optimization. In particular this differs from the prior *overlapping* cover area calculation.

Equivalently declare the cut between k and k+1 sealed if no marked input interval meets both sides. Components are runs joined by unsealed cuts (ignore runs with no marks). For the strict boundary W={x>λt, x>0}, λ≥1, the criterion is exactly R>λ(R−L) and R>0 at each component. A weak inequality uses ≥ instead; require a strict test when the boundary itself may not touch a triangle. In left-end coordinates (i,t) with i=x−t, W={i>ct} gives L>c(R−L), without changing the cut graph.

## A finite-wheel obstruction even when the color dies at depth two

Given any finite wheel of primes, let M≥2 be an even multiple of their product. Start the increasing surrogate prime tape above the wheel primes at a number congruent to 1 modulo M. Set successive gaps to M,3M,M,3M,… . Every entry is 1 modulo M, so each passes every selected wheel. Its first difference of the gap tape is the constant 2M (the first orange-producing row in gap coordinates), and the next difference is identically zero. Thus the high color dies immediately, and sufficiently far to the right each orange mark by itself is strictly inside any fixed linear wedge.

Nevertheless the orange input intervals [x−1,x] overlap consecutively, so on the infinite tape there is an unbounded component. No disjoint finite-cone cover exists, even if the wedge constraint is removed. On finite prefixes, arbitrarily long overlapping orange chains starting at any fixed permissible x eventually make the forced merge apex cross every wedge x>λt with λ>1, though every individual orange mark is inside that wedge. In particular with λ=3 already the three depth-one marks x=4,5,6 require the merge apex (6,3), outside the wedge.

This obstruction applies to any fixed finite set of pointwise wheel tests. The surrogate tape is not a list of consecutive primes: it proves neither that actual prime-gap cut components run to infinity nor that Gilbreath fails. It identifies a different necessary proof obligation: find sealed cuts with sufficiently short intervening marked runs using more than arbitrary finite wheel admissibility or rapid extinction of one color. A first practical test is to measure component right endpoints against the forced inequality before trying to optimize any cover.

## Atlas inputs

[Gilbreath dyadic lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-defect-dyadic-lanes.md) distinguishes a clean cone from an apex that recovers. [The crown spare-page ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/twin-thinning-ternary-product-crown.md) suggests testing support even after a height or count improves: a shared witness cannot be allocated independently. [Frobenius residue-closed states](https://github.com/eliottcassidy2000/abstract-structures/blob/933e8679d3f886acf1307719dd090b717cb6a663/cards/marked-ray-escape/frobenius-residue-closed-two-state-carries.md) suggests searching for the exact local variable that lets a global feasibility test collapse. Here it is whether one cut is crossed, not the color height at the cut. These are method transfers only.
