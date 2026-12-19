# The Rule 126 spare-read plateau is eventually exact at finite depth, even for growing banks

The [fixed-offset plateau](https://github.com/eliottcassidy2000/math/blob/e4d592a61673f061f8d408df7ec06fa1320088a5/research/weil-rule126-spare-read-envelope-exact-plateau.md) classifies limiting minimizers for each fixed number of spare reads. In the **finite-depth local linear envelope** its same bank classification actually holds uniformly for **any** number of available extra reads, including a number growing with the maximum depth N. The threshold below on N is allowed to depend on the fixed outlier budget e and the bounded range of the pole parameter b, not on the size of the bank. Use integer depths k≥1 satisfying k+b≥η>0 for a fixed η.

For offsets i at depth N−i, define the exact local cost of a triple T by

    G_N(T) = sum_{i in T} [(N−i+b)^2/N²] r^i / product_{j≠i}|i−j|.

A bank must contain offset 0 and have m≥2e+4. Its exact minimax radius, in units of ε N² r^(−N), is max over sets of m−2e shared reads of min over their triples of G_N. The dual linear-program proof is unchanged by the finite envelope weights: an extreme dual uses three points, and fewer cannot extract a quadratic leading coefficient.

Write s=2e−2 and T_e={s+2,s+3,s+8}. For sufficiently large N the optimal value is **exactly G_N(T_e)**. Every optimal bank contains one of the six shifted one-spare seeds (with the full prepend prefix), and any allowed superset of such a seed attains the same value.

## Uniform exclusion of remote triples

If j is the largest offset in T, its own term is at least

    [(N−j+b)^2/N²] r^j/j².

For j≤N/2 and large N this is at least r^j/(9j²). For j>N/2 it is at least η² r^(N/2)/N⁴. Therefore, choosing a fixed cutoff R=R(e) large enough, every triple with an offset above R has cost greater than G_N(T_e) for all sufficiently large N, uniformly in b. For the finitely many remaining triples, G_N→G uniformly. The finite cheap-triple hypergraph at threshold G_N(T_e) is thus contained in the limiting hypergraph at threshold G(T_e) (and contains every strictly cheaper limiting edge). It also contains the named edge T_e exactly.

For any bank, the threshold is attained or better exactly when deleting at most 2e arbitrary sites always leaves a cheap triple. If the bank contains no seed, the limiting classification supplies a deletion that kills *all* limiting cheap edges. By containment the same deletion kills the finite cheap edges. This rules out every losing bank at once, no matter how many remote sites it uses.

## A matching upper and lower bound with the same named triple

For a seed, deletion of 2e sites leaves at least four seed reads. In the e=1 certificate every shared four-set has the named triple or a strictly cheaper limiting one. In each prepend step the same assertion holds: an initial consecutive run moved up by one either moves one of the chosen triple's offsets (making its cost strictly higher before pulling back), or keeps the triple unchanged. A fully consecutive four-set has the strictly cheaper {0,1,3}. Thus in every seed, any four-set supplies either the very same active triple T_e or a strictly cheaper limiting triple. There are only finitely many witnesses, so all remain available at the finite threshold. Any superset of the seed also passes.

For the lower bound on these winners, delete offsets 0 through 2e−1. Among all triples with offsets ≥2e, T_e is the unique cheapest at the limiting scale: translating by s reduces this statement to the e=1 rational certificate, where {2,3,8} is the sole affordable triple with smallest offset at least 2. For offsets above the finite range use the remote bound; within it the strict gap persists. The surviving T_e therefore forces the exact finite-depth value asserted.

This is a uniform finite-depth statement for the *linearized adversarial error problem*, not an equality for the nonlinear minimax radius or for actual Rule 126 observations.
