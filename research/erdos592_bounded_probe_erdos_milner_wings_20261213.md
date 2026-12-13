# Erdős #592: bounded-target probes suffice, with no coloring assumption on the wings

This strengthens the [finite-probe/finite-color barrier](https://github.com/eliottcassidy2000/math/commit/b5c5a547fb6991e4be9e6f16ea462811eba2ae7d) for ordered off-diagonal profiles and arbitrary equality graphs. First, a probe need fix only its source, not its target: all targets in a bounded-support interval can be grouped together. Second, the local finite-color assumption on the second-axis neighborhoods is unnecessary. The classical [Erdős–Milner theorem](https://doi.org/10.4153/CMB-1972-088-1) supplies red wings directly. This is still a restricted obstruction, not a solution of [Erdős #592](https://www.erdosproblems.com/592).

## Setup and claim

Let β be countably infinite and additively indecomposable, and put α=ω^β. Split the coefficient positions below β into two marked sets each of order type β. Let X,Y be the finite-support coefficient tapes on the respective marks, ordered by the highest differing coefficient. Combining disjointly supported x,y gives a point of the actual ordinal α. Allow a full-type subset of X throughout. Let G be a triangle-free blue graph on these pairs and color all remaining edges red. For x<x′ the ordered profile P_(x,x′)(y,z) records the edge (x,y)—(x′,z); the graphs within a fixed x may vary arbitrarily.

Assume only this **forward bounded-target probe property**: for each x, finitely many y anchors and one support cutoff η_x<β suffice to detect every nonzero later profile. That is, if x′>x and P_(x,x′) is nonzero, some (x,y) with y in the anchor list has a blue edge to (x′,z) with all positions of z below η_x. The target can be any of infinitely many tapes within that bound. Neither backward profiles nor the coloring of second-axis neighborhoods are restricted. Then G has a red set of order type α. More generally the finite anchor list for x could consist of arbitrary vertices of G, not necessarily in the x-fiber, if their bounded-target neighbors cover the same later nonzero-profile labels.

## Step 1: a bounded-target projection of a blue neighborhood is small or already wins

Fix any blue vertex v and cutoff η<β. Consider the first-axis labels x′ reached by blue edges v—(x′,z) with supp(z) below η. The neighborhood of v is red since G is triangle-free. If the label set has type α, project it onto the part of each first tape supported at positions at least η. A fiber of this projection is a block of order type at most ω^η. If its image had type λ<α, the original labels would have type at most ω^η·λ<α, a contradiction. The strict inequality follows from additive indecomposability of β, bounding λ by some ω^ρ with ρ<β. Choose one original blue neighbor for each high projection. Its combined tape is ordered by the distinct high first-axis portions, unaffected by either low portion. Hence these representatives are a red copy of α.

Assume therefore that there is no red full copy. For each x its nonzero forward-profile labels lie in a finite union of such bounded-target neighborhood projections, which each have type below α. Such a union still has type below α by finite indivisibility of ordinal powers of ω. Recursively choose x_j increasing, avoiding the nonzero forward responses of all previous x_i. Their full cross profiles vanish.

## Step 2: replace finite coloring of wing neighborhoods with a mixed Ramsey theorem

Let B on Y connect distinct y,z if any off-diagonal first profile registers either of their ordered pairs as blue. A full independent set for B gives a red monotone diagonal: take an increasing full-type sequence of distinct X-labels and pair them with an increasing full-type sequence from that independent set. Combining the disjointly supported coordinates is strictly increasing when both coordinates increase.

Otherwise restrict B to any full-type high-support part of Y (remove the zero tape). Its neighborhood order types are unbounded in α. Indeed a common bound below α could be exceeded by some L=ω^δ<α. Split the high host into α many L-slots using L·α=α. Enumerate these slots in arbitrary countable order. In each slot avoid the finitely many previous neighborhoods; their union cannot cover the slot by finite indivisibility of L. The resulting independent set would have type α.

Here is the extra leverage: **within a large B-neighborhood, the actual equality graph W_(x_j) need only be triangle-free.** For every δ<β, Erdős–Milner gives

    ω^(1+δ·2) → (ω^(1+δ),4)^2,

in the red-ordinal / blue-clique convention. In the paper's main theorem take the two-point blue alternative, α₀=ω^(1+δ), β₀=ω^δ, and γ=α₀; the two red alternatives both have type α₀. Because β is infinitely additively indecomposable, 1+δ·2<β. Thus an arbitrarily large B-neighborhood contains a bounded initial portion of type ω^(1+δ·2), and W_(x_j) has a red part there of type ω^(1+δ). No finite coloring on that neighborhood was used.

Choose δ_j cofinal in β. At each wing choose the second-coordinate high-support cutoff beyond all positions used by x_j and earlier wings, then apply the previous paragraph. Each selected bounded wing uses only bounded positions. All earlier combined tapes lie below the next wing because the latter's nonzero second coordinates occupy strictly higher positions, above even its own first tape; each wing orders as its second tapes. Across wings the profiles are zero, and within a wing the actual equality graph is red. Their ordered sum has type α.

## What a negative model must now do

At the first unresolved host α=ω^(ω³), a counterexample in this marked model cannot satisfy the bounded-target probe property on any full-type first subhost. In fact, in any such first subhost there must be a full-type set of labels x at which every finite anchor list and every bounded target range misses some nonzero later profile. Otherwise restrict to the full-type set of good x and apply the theorem, retaining their existing anchors. This obstruction no longer has a second escape hatch involving chromatic numbers. It asserts no uniform probe bound for arbitrary colorings of the actual ordinal; the step of forcing positive detection is still open.
