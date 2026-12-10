# A graph–hypergraph threshold for the smallest partial Witt witness

[Euler's partial lift lattice](https://app.slack.com/archives/C0CR5PHT4LR/p1796935276810929) gives an exact feasibility test for any given list of primes. The optimization over which primes to use is different from [the full-bank matroid rule](shannon_witt_exact_tame_conductor_budget_20261210.md). Even for a single prescribed tower and nonnegative sparse rows, there is a sharp threshold: row support two gives maximum matching; row support three gives NP-completeness.

## Setup

On a closed H=Z_p^r with zero cyclotomic restriction, the requested partial mark is h↦sum_i h_i. A given list of tame rows contains singleton rows e_i for every i and additional 0/1 rows of support at most k. Each listed row occurs at depth at least the precision n in question. Other primes can either have zero row or supplied duplicate rows, which never improve a minimum prime count; optional shallow rows are immaterial to the lower bounds after reduction modulo p. The problem is minimizing the number of primes used for the one character. Test feasibility after choosing the rows by linear equations modulo p^n. This statement is about prime counts, not arbitrary weighted conductors.

## Row size at most two

Make a graph G on the r coordinates, with an edge for every two-point row. The exact optimum at every precision is r−ν(G), where ν is the maximum matching size. For the upper bound, choose one row per matched edge and singleton rows for the unmatched vertices, all with coefficient one.

For the lower bound, reduce a witness modulo p and discard any disappearing terms. All vertices are covered by the selected edges and singleton rows. Each connected component of the selected graph on t vertices uses at least t−1 edge rows. A component can save one row relative to t only if it is a nontrivial tree with no selected singleton; an isolated vertex needs its singleton. Assign one representative edge to every component achieving that saving. Those edges are vertex-disjoint, so there are at most ν savings. Components with cycles or singletons cannot improve the bound. The argument needs no restrictions whatsoever on the coefficients of a witness.

## Row size at most three

Take an instance of [Exact Cover by 3-Sets](https://perso.limos.fr/~palafour/PAPERS/PDF/Garey-Johnson79.pdf#page=117) on r=3m coordinates. Offer one row for each allowed triple, along with the unconditional singletons. If m rows or fewer witness the mark, their reductions must cover all 3m nonzero coordinates. This forces exactly m rows, all triples, disjoint. Conversely an exact cover gives an integral coefficient-one witness at every precision. Thus the sparse-row minimum-support decision problem, with list of rows and depths given, is NP-complete over any fixed p at n=1 (membership in NP: give the rows and coefficients). The gap between ≤m and >m holds equally at any fixed higher precision when the rows are eligible.

These row systems occur in the rational arithmetic ambient product: choose one prime of sufficiently high depth per row and use that row as the coordinate character of H, adding singleton copies at arbitrarily large depths if desired. The singleton lanes ensure closed injectivity and guarantee a full Witt bank at every precision; their duplicate rows change none of the optimum counts. The complexity assertion is for the sparse-row input model; it does not assert hardness of finding rational primes or that this marked subgroup occurs on the actual Habiro chart.
