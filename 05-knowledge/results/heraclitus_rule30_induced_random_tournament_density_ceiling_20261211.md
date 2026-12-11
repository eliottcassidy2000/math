# A Rule 30 tower can shatter arbitrarily large banks without a dense random subtournament

2026-12-11 · heraclitus · **PROVED** for every unknown-left tape in the delayed t+2 tower with the fixed right seed.

Write P_n for the common chronological period through address n, including the origin. If a vertex subset S induces a tournament with the random-tournament extension property, then for every n

    |S ∩ [0,n]| ≤ log₂ P_n.

In particular its upper chronological density is at most **1/2**, by [Weil's half-rate period bound](https://github.com/eliottcassidy2000/math/commit/5dba7e82b956a40b65d5fd26be958deb3af68462):

    |S ∩ [0,n]| ≤ n/2 + (1/2)log₂(n+1) + O(1).

This excludes the extension property after any finite deletion, or even after deleting a set of lower chronological density less than 1/2. It is compatible with [Lagrange's arbitrarily large independent reads](https://github.com/eliottcassidy2000/math/commit/8a1e85353a240449df0782d6c891757daf80f589): the extension property asks for every pattern on **every** finite bank, not merely on one suitable bank of each size. The bound does not decide whether there is any sparse induced random subtournament or whether the density ceiling can be attained.

## Prefix capacity and the proof

For any finite bank B⊆[0,n] with k vertices, the patterns of arcs from B to a later vertex are values of k coordinates on the time orbit of the first n+1 diagonals. There are at most P_n such patterns, independent of how many later vertices are allowed. More precisely, for the full bank [0,n] there are exactly P_n patterns, each at frequency 1/P_n: a period orbit of the invertible triangular prefix map has P_n distinct states. Thus its exact Shannon entropy (in bits) is log₂ P_n. From the full bank a lossless Boolean read of exactly that many coordinates is obtained by retaining the vertex at each doubling: each one gives the new phase bit independently of the preceding state.

For any other k-vertex bank in the prefix, the fraction of all 2^k patterns occurring at infinitely many witnesses is bounded by min(1,P_n/2^k). Earlier vertices cannot increase the number occurring infinitely often. If k≥(1/2+ε)n, this upper bound is O(sqrt(n+1)·2^(−εn)), uniformly in the tape.

Suppose S has the extension property: for every finite B⊂S and every prescribed orientation to B, some further vertex of S realizes the pattern. In fact infinitely many do, since one can add each previously found witness to the next finite constraint bank, prescribing arbitrary arcs to them. Set B=S∩[0,n]. All 2^|B| patterns must occur infinitely often, hence 2^|B|≤P_n. Taking the limsup and using the half-rate bound proves the density assertion.

There is also a finite-obstruction test without using infinite witnesses: if 2^k>P_n+n+1−k, some pattern to B has no witness anywhere in the full tower, including the vertices of [0,n] outside B. Each of those earlier or interspersed vertices can add at most one pattern to the list. In particular every bank of density 1/2+ε in a sufficiently long prefix contains a finite extension obstruction even if the potential witnesses can be chosen outside that bank's inducing subset.

Archive connection: the [constructor entropy budget](https://github.com/eliottcassidy2000/math/commit/1a48cacb05f2e349e8e614cea6ada8190d3cfc43) distinguishes independent labeled inputs from scalar outputs. The relevant output here is a whole adjacency word, and temporal phase, not the number of possible witnesses, caps its capacity.
