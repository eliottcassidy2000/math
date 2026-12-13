# Erdős #592: any finite profile budget in one symmetric factor is harmless

**Restricted exact theorem on the actual ordinal host.** This strengthens [Erdős's two-off-diagonal-profile theorem](https://github.com/eliottcassidy2000/math/commit/07562b7e362157207305c8bc4d6cc2ccb47c799d) and the [older Boolean tensor barrier](https://github.com/eliottcassidy2000/math/commit/a3322f53e294a88a2f6f538c149b83d38b9be4f6). It does not settle [the unrestricted problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/592.lean), or show an arbitrary coloring admits such a representation.

## Model

Let β be a countable infinite additively indecomposable ordinal (e.g. β=ω³) and α=ω^β. Represent α by finite-support nonnegative integer coefficient tapes on β with largest differing coefficient order. Partition the positions into I,J, each of type β, so the vertices are pairs (x,y) on the two tape factors. The blue-edge indicator is separately symmetric in the first and second coordinate pairs, with the usual exclusion of a self-edge. In the first factor, as the unordered pair {x,x'} varies, assume it has finitely many Boolean response profiles on second pairs, allowing a separate finite family for x=x'. No finiteness, rank or locality is required of the second factor. Then a triangle-free blue graph has an independent (red) subset of order type α.

## Force a zero profile with a rich first-factor graph

First thin first labels to a full-type set X on which the equality profile is one common graph W on second labels. Thin second labels to a full-type set Y on which the vector (P(y,y)) of diagonal values of **all** off-diagonal profiles P is constant. This explicit thinning is needed when the input model does not require a constant diagonal. Finite coloring of α has a class of full type: otherwise the natural sum of finitely many types below ω^β would still be below ω^β. Restrict profiles to the thinned domains; discard unused types and merge identical ones.

Let A be the graph on X read at any one common second label. Its edges are exactly the first pairs whose profile has diagonal value 1; A is triangle-free. If A has an independent set of type α, one second label already yields the result. Suppose it does not. Then every A-neighborhood has type <α. Now let P be a nonzero profile with diagonal value 0. For a fixed x, the first labels connected to x by profile P are A-independent: if x',x'' inside that set were A-adjacent, their profile has value 1 on (y,y) for every y in Y. Pick y,z in Y with P(y,z)=1. The vertices (x',y),(x'',y),(x,z) give a blue triangle. Thus every P-neighborhood also has type <α.

At each x, its A-neighborhood, the neighborhoods of all nonzero zero-diagonal profiles, and x itself are a **finite** union of small-type sets. The remaining set must have type α. Every pair from x into it is identically zero on second pairs. In particular a zero profile must exist; more strongly, each x has a co-small complement to its zero-profile neighborhood (that complement has type <α). Hence there is an increasing infinite first-label sequence (x_j) with all mutual profiles zero: each finite next choice discards only a finite union of small complements and one bounded initial segment. The sequence need not be bounded. This is why it is important to choose later wings after their actual first support is known.

## Diagonal or cofinal ordered wings

Let B be the loopless union of the off-diagonal profiles as graphs on Y. If it has an independent set of type α, use a monotone diagonal with the full first set X. On distinct selected y all profiles are zero, and since the two coordinate lists increase their combined marked tape order increases too: the larger of their two maximal differing positions sees a positive increase. This yields type α.

Otherwise B has neighborhoods of arbitrarily high type on *every* second subhost of type α. To check, if all neighborhood types on such a subhost were < some fixed L=ω^γ<α, with 0<γ<β, partition its order into α successive slots of type L, using L·α=α. Enumerate the countably many slots in any sequence. Previously selected finitely many vertices forbid only a finite union of sets of type <L inside the current slot; hence one can choose an independent representative from each. The ordered union of representatives would have type α, a contradiction. If neighborhood ranks were bounded one can always take such an L because β is a limit.

Let γ_j rise to β. At stage j choose a position bound κ<β covering x_j and all earlier pairs. Each earlier wing will be bounded by a single second tape, so such a bound exists. Remove from Y the second labels supported entirely at positions ≤κ; their order type is <α. The remaining subhost has type α, and each of its labels has a nonzero coefficient strictly above κ. Thus the new pair block lies above all earlier blocks, even if the new labels also have some low coordinates.

In that subhost find a B-neighborhood of type at least ω^{γ_j}. It is a finite union of single-profile neighborhoods, so at least one profile neighborhood has type at least ω^{γ_j} (use natural sum at the power ω^{γ_j}). Such a neighborhood is W-independent: if y,y' are W-adjacent there, twice use the same first-coordinate pair realizing the profile, giving a W,P,P triangle. Take a bounded initial subwing of type ω^{γ_j}. Make this bounded by first taking the B-neighborhood of rank at least ω^{γ_j+1}, choosing a constituent of that larger rank, and truncating. The pairs (x_j,y) in this wing are red by W; across wings they are red by the zero first profiles. By their support separation the wing types add in sequence to α.

## What this eliminates

A counterexample in this symmetric marked two-factor model must have **infinitely many first-factor off-diagonal profiles, or infinitely many equality profiles**; by symmetry the same statement holds when the factors are exchanged. In particular no fixed finite-state profile system on one factor suffices if it also has a finite equality register. A fixed finite Boolean matrix of cross states is ruled out on the whole ordinal host, not just on finite grids. The barriers at infinite profile range are specific: a countable diagonal thinning can lose type α, small-type neighborhoods need not have a small union, and a high neighborhood need not have a high single-profile fiber. No general reduction from arbitrary colorings to bounded-profile charts has been proved.

## Further extension: local finiteness, with the diagonal already fixed

The proof does not actually require the palette to be globally finite after thinning. Suppose there are full-type X,Y on which the first equality graph W is common and **each** profile has a constant diagonal on Y. Allow infinitely many off-diagonal profiles, subject to two incidence conditions:

1. For each x in X only finitely many nonzero profiles occur on pairs (x,x'), x'≠x.
2. For each t in Y only finitely many profiles contribute any edge from t to a different label of Y.

Then the same red set of type α exists. Condition 1 makes the bad-neighborhood union at each first vertex finite; condition 2 makes a chosen high B-neighborhood a finite union of single-profile neighborhoods. Each finite list can depend on its vertex, and the proof of the cofinal wings never needs a shared list or a uniform bound on list lengths. This rules out some globally infinite palettes too. It does not justify the initial diagonal thinning for infinitely many profiles: the fixed diagonal is an explicit hypothesis here.
