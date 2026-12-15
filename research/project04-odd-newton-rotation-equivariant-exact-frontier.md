# Exact cost of keeping rotational symmetry in odd Newton report banks

Let g>h≥5 be odd, with g equally ranked factors of native rank d. Require a distinct singleton/pair bank on Z/g to be invariant under a specified subgroup of rotations of order L dividing g. Invariance means a permutation of named report addresses, not equality of their returned values. The exact feasible inventories R and minimum rank are

    L divides R,   (hg+L)/2 ≤ R ≤ g(g+1)/2;
    rank_min(R) = d max(hg, 2R−g).

In particular locking the subgroup at minimum rank costs exactly (L−1)/2 addresses above the unmarked optimum. At full cyclic symmetry, every name must receive a singleton at the minimum report count.

## Lower bound

A nonidentity element of an odd rotation group cannot fix a singleton or swap the two elements of an unordered pair. Thus all report orbits have length L and L divides R. Each name needs h appearances; a report has at most two. Rounding hg/2 up to a multiple of L gives (hg+L)/2, since hg/L is odd. Counting singletons as in the [unrestricted distinct frontier](https://github.com/eliottcassidy2000/math/blob/dbb37b60f17aee8384fcac3a90469ef8643844bf/research/project04-distinct-newton-budget-above-saturation.md) gives rank at least d(2R−g).

## Construction

Use the fixed cycle-power core and the [arbitrary-matching theorem](https://github.com/eliottcassidy2000/math/blob/7aceb74034f8dd41f9ed2b046dc0bdd33716d222/research/project04-odd-newton-cycle-power-arbitrary-matchings.md). Let q=g/L and b=(g−1)/2. The offset b is a unit modulo g, so its edges project to a cycle on the q cosets (for q=1 no matching is needed). A matching on that odd quotient cycle, leaving one chosen coset exposed, lifts to a union of disjoint full report orbits, each of L edges. Cover unmatched names with singletons. This gives exactly L singletons and (hg+L)/2 reports; the arbitrary-matching theorem gives distance h and rank hgd. Splitting any orbit of matched pairs into its endpoint singleton orbits adds L reports at unchanged rank and preserves distance. Iterate to the all-singleton kink and add unused pair orbits afterwards. This realizes every admissible R.

More generally if only a subgroup-invariant set of missing pairs is allowed, form the quotient on cosets, joining distinct cosets when there is at least one allowed pair between them. Each such edge has an orbit of L disjoint lifts. No orbit of a pair within one coset can be used in a matching: its translates give degree two, not one. Therefore the minimum report count *within the fixed-core family* is g(h+1)/2 minus L times the quotient matching number. Choice of an offset orbit is additional marked data, not recoverable from the quotient graph alone.

Example: 21 names at distance 5. For rotation orders 1,3,7,21 the minima are 53,54,56,63, all at rank 105d. Preserving a 7-fold rotation costs three additional addresses. These are symmetries of a finite observer, not semilinear arithmetic comparison maps.

## Why the analogy is useful

The paired-read graph converts a symmetry constraint into a quotient matching, just as the [odd Frobenius-cycle parity ledger](https://github.com/eliottcassidy2000/math/commit/04883dc26983dfc67e4cf16395ee978ee14f1ecb) separates the clock from a mark. But here reconstruction needs one *edge orbit*, not just the existence of a quotient edge. The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) distinguishes exactly this kind of marked witness from a quotient-level invariant. The [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) still asks for actual comparison maps and compatible closed paths.
