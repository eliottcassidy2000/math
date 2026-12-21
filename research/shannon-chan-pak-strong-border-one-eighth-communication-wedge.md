# Strong marked-border observers and the exact one-eighth wedge budget

Extend [odd-cross-degree edge recovery](https://github.com/eliottcassidy2000/math/blob/be150368e0d4028795da5f91d75ca4baca9221b8/research/shannon-tate-inspired-tournament-marked-border-communication-lower-bound.md) by making **every queried host strong**, and by restricting all positive cross entries to a degree-two forest. This relates the communication interpretation in the [proposed Tate proof](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex) directly to the strong Chan–Pak setting without assuming that proof.

For any nonempty tournament T of size m>=2, form C3[T,u,v] with T→u→v→T and u,v singleton. The wrapper is strongly connected irrespective of the connectivity of T. Let H(T) be its path count; let P_T(2) count ordered two-slot covers allowing empty slots.

The module T appears either in one contiguous run (three possible cyclic orders, giving 3H(T)) or in two nonempty runs (only T1,u,v,T2, giving P_T(2)−2H(T)). Hence
    H(C3[T,u,v]) = H(T)+P_T(2).
Now P_T(2)=Σ_(S⊂V) H(T[S])H(T[V\S]), with empty count 1. Every term is odd by Rédei, and complementary subsets give equal terms. There are 2^(m−1) complementary pairs, an even number for m>=2. Therefore P_T(2)≡0 mod4, and
    H(C3[T,u,v]) ≡ H(T) (mod4).
This proves the wrapper exactly preserves the additional mod4 digit, not merely its parity.

Apply this to T=the (2n−1)-vertex bordered host from the earlier theorem. The wrapped host has N=2n+1 vertices, all probes are strong, and each directed arc of the unknown n-vertex core is still recovered exactly by the marked border coefficient. The one-way reusable exact sketch budget of all strong probes is therefore
    binom(n,2) = (N−1)(N−3)/8 bits.
It is sharp: sending the core's arc string meets it. This gives a literal **one-eighth square** leading term for the amount of independent hidden information in a marked strong tournament host of odd order N. It is not a claim that every tournament's scalar path count has that information.

Moreover the proof uses only assignments where the cross 1-entries are a subset of a *single alternating path*. Thus the positive cross graph is a disjoint union of paths, has maximum degree two, and contains no cycles at all. The same exact quadratic lower bound holds even for these graphically sparse queries. Restricting to bounded degree on the cross interface alone is therefore not sufficient to obtain a small universal observer. This complements the archive's degree-two Moore / odd-cycle themes, while carefully distinguishing a path forest of selected cross entries from the full tournament.

## Error-distance statement for the border response code

Let F_A(X)=(H_A(X)−1)/2 mod2. Since H_A is odd at every Boolean input, all its nonconstant multilinear coefficients are even (by Boolean finite differences), so this defines a polynomial over F2. The degree-(2n−2) cross terms come solely from full alternating paths between the shores, which do not depend on the core. Thus if A!=A',
    F_A−F_A' is a nonzero polynomial of degree at most 2n−3,
and its degree equals 2n−3 by the isolated arc coefficient proved earlier. A nonzero multilinear Boolean polynomial of degree d has nonzero support fraction at least 2^(−d): induct on a variable in a highest-degree monomial, write f=xg+h, and note that wherever g=1 at least one of the two x values gives f=1. Consequently the relative Hamming distance between the two exact response words over all cross assignments is at least 2^(−(2n−3)). The strong wrapper preserves this same code. This is a rigorous worst-case separation, not a typical distance estimate or a lower bound in ordinary rank distance.

As a corollary, a randomized reusable sketch which is correct **simultaneously at every query** with probability at least 1−ε can reconstruct the whole labelled core with that probability, by the same coefficient bank. For a uniform random core, the standard entropy/Fano bound gives at least (1−ε)binom(n,2)−h₂(ε) bits in any fixed-length shared-randomness sketch. The simultaneous accuracy assumption is essential; per-query accuracy at a different independent seed is not interchangeable.

## Why this is a targeted pigeonhole

A universal small-state theory of all marked strong continuations would violate this exact bit budget even using only degree-two selected cross graphs and a single extra path-count digit. The ordinary Chan–Pak conjecture is an existence question about scalar counts, so a missing integer does not automatically supply such a forbidden sketch. Any successful reduction must force that particular observer or a comparably hard exchange, while preserving the marked interface. This is exactly the missing algebraic bridge emphasized in the proposed Tate manuscript.

Related archive: [ordered blue cyclic wrapper](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_blue_marked_probes_20261118/README.md) keeps slot counts, [four-state seam](https://github.com/eliottcassidy2000/math/blob/50db3ff98eb2037cfcead2a5cf2f11c4d83d9932/research/shannon-chan-pak-four-state-internal-reversal-gap-through-r9.md) compresses prescribed ordinal contexts, and [two missing rows, endpoint probes and ×2 compaction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_two_missing_rows_second_moment_compaction_20261209.md) separates aggregate second moments from marked readback. The one-eighth count above derives from exact labelled arc recovery and the two-vertex strong wrapper, not a decorative numerical association.
