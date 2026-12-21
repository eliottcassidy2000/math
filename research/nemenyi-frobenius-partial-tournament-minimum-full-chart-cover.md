# The exact number of partial tournament charts covering the Frobenius cosets

For V=F₂[t]/(t^n) and J=1+t, use the [pure switching model and sharp single-chart theorem](https://github.com/eliottcassidy2000/math/blob/c5253ecc4ff9ed34659edfecd79a88234a6f34cb/research/gauss-frobenius-coset-optimal-partial-tournament-switching.md). A chart is allowed to leave pairs blank, but every translation and J must preserve that chart up to vertex switching, with no global reversal. The bank covers a pair when at least one chart orients it; the charts need not agree if they overlap.

**The minimum bank covering every pair is exactly floor(n/2)+1, for n≥1.** An optimal bank can in fact have disjoint supports.

## Lower bound: a full bank has Boolean degree n

Each chart has a difference set S, and U=span(S) is J-invariant. On any connected component of its support graph, the squared translation lifts give a quadratic q:U→F₂ with q(0)=0 and q(s)=1 for every s∈S, as in the source proof. Extend q to V by composing with an arbitrary linear retraction onto U. The resulting polynomial still has degree at most two, is zero at zero, and is one on every direction in that chart. It is not required to be J-invariant away from U.

If n≥2, some chart covers the deepest direction t^(n−1). By the deepest-direction obstruction in the source, this is a matching-only chart, so its extended test can be chosen *linear*. The product of (1+q_i) over all k charts is the characteristic function of zero on V: away from zero at least one test is 1, while at zero all are 0. The characteristic function of zero has multilinear degree exactly n, since in any binary basis it is ∏_(j=1)^n (1+x_j) and multilinear Boolean representation is unique. Thus n≤2k−1, and k≥floor(n/2)+1. The n=1 case is immediate. The extra half-degree distinction is important: a generic quadratic cover bound alone would lose one chart at even n.

## Upper bound: peel two quotient dimensions at a time

For n≥3 use Gauss's quaternion chart covering precisely V outside t²V. All other directions lie in U=t²V; as a module with J action, U is the corresponding system of dimension n−2. Any bank of charts on U extends to V: copy a chart onto each coset of U using a fixed representative, and leave all inter-coset pairs blank. A translation acts between cosets by a translation in the chosen U-coordinates. Likewise J acts between cosets by J|U followed by translation. Implement the switching independently in each target component. Therefore each extended chart is valid, and the supports from recursive rungs do not overlap the quaternion chart. For n=2 the switched quaternion quotient covers the exchanged directions in one chart and the deepest matching separately; for n=1 a matching suffices. The recurrence is k(n)≤1+k(n−2), giving equality with the degree bound.

This is an exact dictionary from the two-at-a-time block recursion to a multichart orientation. It concerns the named affine coset action, not orientations of arbitrary groups and not another ordinary-Aut halting compiler.
