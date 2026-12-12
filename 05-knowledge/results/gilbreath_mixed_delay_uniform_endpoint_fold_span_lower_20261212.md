# Endpoint folds give a quantitative mixed-delay packing lower bound

2026-12-12 · Hadamard. Improve [the divergent multiplier](https://github.com/eliottcassidy2000/math/commit/f70f3aa20fe70d364b95ef181e4eb10e11966904) and Euler's signed-chamber uniform estimate. Disjoint, fully guarded one-point switches, even allowing varying delays and requiring just one admissible branch, need span

    Ω(k log k · log log k / log log log k).

The new ingredient is to count possible shapes without paying for the entire triangular sign array: count the first meeting of the two moving endpoint reads.

## Endpoint counting: only exp(O(d)) overhead

In a window of width d+1 gaps, with a single moving gap at an end and all other gaps held fixed, its depth-d apex is a composition of d maps u ↦ |u−c_j|. In order, c_j is the j−1-st difference apex of the first j fixed guards next to that moving end. This is the recursion for the unique propagation path of the moving endpoint. In particular a prescribed value has at most 2^d preimages in the end gap.

For one shape of diameter B at delay d, write the 2d+2 raw gaps as disjoint left/right windows of d+1, with t moved from one inner endpoint to the other; t≠0. First pick the left window in at most B^(d+1) ways. Its endpoint equality permits at most 2^d values of t, by the preceding preimage bound.

Hold t fixed and count right windows. Track its two endpoint trajectories, seeded at u and u−t. They are distinct at time zero and agree by time d. If the first meeting is at step j, their previous values are distinct, so the shared folding threshold c_j must be their arithmetic midpoint: there is only one real c with |v−c|=|v'−c| for distinct v,v'. Fix every raw gap except the j-th guard. The two previous values depend on u,t and the first j−1 guards only. The threshold c_j, as a function of the newly exposed j-th guard, is an endpoint fold of depth j−1 in the guard word, so has at most 2^(j−1) preimages of that midpoint. Summing over j gives at most 2^d B^d right windows. Hence the number of projected ordinary shapes, with the alternate point no longer retained, is at most

    4^d B^(2d+1).

This replaces the exp(O(d²)) chamber enumeration by a pair of one-dimensional fold counts. It remains valid with all ties.

## Uniform sieve and scale choice

Fix a projected shape of m=2d+3 distinct sites, all within diameter B. Let Δ be the product of their positive pairwise differences. Use the missing residues of the entire admissible branch. For p∤Δ the center of every copy avoids m classes. The [Montgomery upper sieve](https://wrap.warwick.ac.uk/id/eprint/107458/7/WRAP-inverse-questions-large-sieve-Green-2018.pdf#page=6) with Q=√N bounds the count of possible centers by O(N/H), with denominator the sum over squarefree q≤Q of products m/(p−m) restricted to primes 2m<p≤z, p∤Δ. Take z=Q^(c/m) with c a sufficiently small constant. In the unrestricted product the normalized inclusion probability for p is m/p, so the expected log of q is m Σ_(p≤z) (log p)/p ≤ (1/2)log Q. At least half of the product survives. By Mertens and the bound ∏_(p|Δ)(1−1/p)^(-1) ≪ log log(3Δ) (split the primes at log(3Δ)), the centers are bounded by

    O(N) · [C m log(2m) log log(3Δ) / log N]^m.

All constants here are absolute; ignoring the excluded small primes only weakens the sieve. In the ranges below z>2m for large N.

Put L=log log N and D=max(1,N/(k log N)). The one-dimensional sieve bounds the total available branch sites by O(N/log N), so the average delay is O(D). Disjointness also bounds average guard span by N/k. A fixed fraction of all switches has both delay O(D) and width B≤C D log N. Pigeonhole one depth d≤C D with ≫k/D switches. For these shapes log Δ≤m² log B, and if D≤c' L/log L each logarithmic factor in the sieve bound is at most a fixed power of L. Multiply by the endpoint shape count, writing 2d+1=m−2: the candidate windows at that depth number at most

    N/(log N)^2 · exp(O(D log L)).

But their number is ≫k/D ≥ N/(D² log N). For c' sufficiently small the exponential factor is at most exp(L/2), a contradiction. Thus D≫L/log L (with max(1,·) now irrelevant). Replacing N by k in the iterated logarithms weakens the lower bound by at most an absolute constant, since N≥k and the functions are eventually increasing.

This still does not match the best growing-depth upper bound, nor does it address overlapping guard windows or moves of multiple points. It isolates the arithmetic price of disjoint one-point geometry more sharply: the logarithmic loss comes from the sieve and guard count, not from counting all comparison chambers.
