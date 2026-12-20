# The long-horizon optimum for fully spaced confirmation banks

The [first-horizon packing law](https://github.com/eliottcassidy2000/math/blob/afdbaeef60865fcabc920f47679845501d130457/research/erdos935-first-horizon-band-all-probe-budgets.md) uses several disjoint tight confirmation chains when the horizon has little slack. At the opposite extreme there is an exact calculation for **every** budget k, under the additional condition that all physical probe gaps are at least the confirmation spacing δ. This restriction matters: it does not solve the long-horizon problem for unrestricted banks.

Let r≥2 required hits, k≥r, s=exp(−δ), and m=floor(k/r). Over all horizons the supremum in this class is

    s^(r−1) max_(1≤j≤m) [ j+(k−rj)(1−s) ].

Thus:

* If s≤1−1/r, the one-block δ-grid is optimal, already at horizon (k−1)δ. No horizon extension can improve a fully spaced schedule.
* If s>1−1/r, the optimum in the limit uses m disjoint blocks. They can have any lengths at least r summing to k; each block is internally δ-spaced. The separating gaps tend to infinity. The exact supremum is s^(r−1)[m+(k−rm)(1−s)].

This threshold is the same as the [first disjoint boundary](https://github.com/eliottcassidy2000/math/blob/5d0c59687e286360302d05387cfe792f868e844f/research/erdos935-first-disjoint-boundary-unrestricted-optimum.md), but here it governs all fully spaced budgets.

## A multilinear gap calculation

Write x_i=exp(−gap_i), so 0<x_i≤s for the k−1 physical gaps. Every consecutive r-probe interval is an eligible confirmer, and every other successful span contains one of them. The coefficient is

    U(x) = Σ_(i=1)^(k−r+1) ∏_(j=i)^(i+r−2) x_j
           − Σ_(i=1)^(k−r) ∏_(j=i)^(i+r−1) x_j.

The subtractions are the intersections for adjacent ordered windows: covering a nonadjacent pair covers every intermediate window too. This remains valid when physical gaps are large and the geometric spans of two windows do not overlap, since a single pulse covering both must still cover their hull.

The function U is multi-affine, so its maximum on the closed box [0,s]^(k−1) is attained at a vertex. Each zero separates blocks with no shared pulse contribution in the limit. An internally s-spaced block of length n≥r contributes s^(r−1)[1+(n−r)(1−s)]; blocks shorter than r contribute zero. At a maximizing vertex one can merge any undersized block into a neighboring usable block (replace the gap zero by s), strictly improving its score, until all k probes belong to usable blocks. There is at least one usable block in a maximizing configuration since the full grid is positive. The value with j usable blocks is then exactly the displayed objective, affine in j with slope s^(r−1)[1−r(1−s)]. This settles both regimes and all tie cases in value. Zero gap factors are limits of actual finite separations, so they give a supremum over horizons.

For a finite lower bound in the m-block branch, put equal surplus into the m−1 separating gaps (if m>1). At horizon L≥(k−1)δ each such gap has factor s·exp(−[L−(k−1)δ]/(m−1)). The loss from the infinite-gap vertex is at most (m−1)s^(r−1)exp(−[L−(k−1)δ]/(m−1)): each separator affects at most r−1 individual windows, but one can bound more simply by using only the block-internal windows. Their union loses only the m−1 hull intersections between the final internal window of one block and the first internal window of the next. Each such hull is at least two internal window lengths plus the separating gap, giving the stated (weaker) bound. This is a limiting pulse result, not a conclusion about exceptional prime starts.
