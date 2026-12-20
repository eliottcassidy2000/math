# Closure gives a positive formula for exact wheel multiplicity exponents

For a finite family of distinct selected-site masks on one progression, with all masks of size k, call a union U wheel-admissible if its small-prime phase count is positive. Let cl(U) be the set of all masks contained in U, not just the masks used to form it. Define b_j as the minimum cardinality of an admissible union of masks with exactly j members in cl(U); if there is no such union, put b_j=∞. Then, in the uniform nonempty phase experiment of the [exact-multiplicity law](https://github.com/eliottcassidy2000/math/blob/35700cb8c274a0e2a5b44c3dded69f69205384a8/research/euler-gilbreath-mask-multiplicity-law.md),

    Pr(exactly j surviving masks) ≍ (log Y)^(k−b_j)

when b_j<∞, and the count is zero for every sufficiently large wheel otherwise. For several disjoint marked groups, minimize over the groups and add the leading coefficients at ties. Here “admissible” is measured in the actual progression: at a prime where further progressions are prescribed, one must use its allowed phase set rather than replace it by unrestricted residues. Above the finite set of small primes choose the cutoff larger than all union diameters, site counts, and prime factors of the fixed progression step.

More precisely, each distinct admissible closed union U of size b_j contributes its *positive* small-wheel phase count to the leading coefficient, once. The larger-prime factor is common to all these unions and depends only on b_j. There is no need to alternate signs across all generating subsets to compute the first nonzero term. This generalizes the [length-23 exact-seven/eight reversal](https://github.com/eliottcassidy2000/math/blob/cf91e2d555b94398cf6804130466dd338a22ff31/research/gilbreath-length23-mask-multiplicity-nonmonotone-exponents.md).

## Proof

For each sufficiently large finite wheel, a survivor with exactly j names has a unique union U of the surviving masks. All masks contained in U survive automatically, so |cl(U)|=j. Conversely, fix an admissible union U with that closure size. First require every site in U to survive. Excluding a further name A not contained in U removes only phases also surviving U∪A, which has strictly greater cardinality. The CRT/Mertens count for that latter union is O(1/log Y) times the count for U, or zero if the union is inadmissible. A union bound over the finite family therefore shows that all but O(1/log Y) of the phases surviving U have *exactly* its closure. Exact-closure events for distinct unions are disjoint: the surviving name set determines the union. Summing, the minimum cardinality yields the leading exponent and its positive coefficient. If no admissible union has closure size j, no such phase can exist once the fixed wheel cutoff is present.

## An exact subleading term for each closure

For a fixed admissible U, list the distinct sites x outside U for which some mask A satisfies A∖U={x}. Then the first correction to the all-U phase count is minus

    Σ_x count(phases surviving U∪{x}),

with residual O((log Y)^−2) relative to the count for U. Indeed each such new name is exactly the event that the indicated one missing site survives. Two distinct indicated sites require two additional sites, and every omitted name already requires at least two. The same CRT estimate and two-term union bound give the expansion. Counting these new names rather than these *distinct missing sites* can overcharge the first correction, since several names can force the very same next site.

This separates the order needed to force a named closure from the order needed to let it escape into a larger closure. It is a modular counting identity, not an assertion about prime attainment.
