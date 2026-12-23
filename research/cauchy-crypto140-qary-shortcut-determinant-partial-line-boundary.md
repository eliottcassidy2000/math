# 000140 — multialphabet shortcut determinant forces partial-line boundary

Cycle 181/223. Read pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/README.md) and the actual [weighted determinant lemma and proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/tex/determinant.tex). Extend its binary cube argument to every finite alphabet, obtaining a sharper boundary measure than the edge count. This is an independent combinatorial lemma, not a new quantum-query or cryptographic consequence, and no full-source Lean audit.

Let A be a nonempty subset of ∏_{j=1}^m [q_j], q_j≥2, and give coordinate j nonnegative cost a_j. For s∈A assign a set Q(s) of shortcut coordinates and κ(s)≥0. Write a(S)=Σ_{j∈S}a_j. Assume:
1. If S⊂Q(s), a(S)<κ(s), then EVERY word that differs from s precisely on S belongs to A.
2. If u∈A and its agreement set R={j:u_j=s_j} is disjoint from Q(s), then a(R)≥κ(s).

A coordinate line in direction j fixes all other coordinates and lets that symbol vary. Let b_j count those lines meeting A in at least one but fewer than q_j words. Then
```
 Σ_{s∈A} κ(s) ≤ Σ_j a_j b_j.
```
This recovers the source's weighted binary boundary lemma when q_j=2. For general q_j the right side prices one unit per partial line, not per crossing pair; in the Hamming graph, a fiber with ℓ points in A has ℓ(q_j−ℓ) boundary edges, at least q_j−1 for a partial line. Thus the usual edge boundary divided by q_j−1 is an upper bound on this sharper resource.

## Determinant proof

Let K(u,z)=∏_{j:u_j=z_j} t_j, indexed by A, over Q[t_1,...,t_m]. Its determinant P is nonzero: the unique highest-total-degree term comes from the diagonal permutation. Give monomial ∏ t_j^e_j weighted order Σ a_j e_j, extending by minimum to nonzero polynomials. Product orders add (the initial homogeneous forms multiply in a domain); sums cannot decrease below the minimum.

Upper bound: fix j and group columns of K by coordinate lines. In a nonempty line containing ℓ points, subtract a fixed column from the other ℓ−1 columns; each difference has factor t_j−1. If ℓ=q_j, replace the remaining column by the sum of the original q_j columns (an invertible constant change in characteristic zero). Every row's j factors contain exactly one t_j and q_j−1 ones, so this sum has factor t_j+q_j−1. Hence for each j,
```
 (t_j−1)^(|A|−#nonempty_j) · (t_j+q_j−1)^(#full_j)
```
divides P. The distinct linear factors over all directions are coprime, all have nonzero constant terms, and P has degree≤|A| in each t_j. Divide these factors out; the remaining nonzero polynomial has degree≤#nonempty_j−#full_j=b_j in t_j. Therefore ord(P)≤Σ a_j b_j.

Lower bound: let N(z,s) be zero unless the differing coordinates S between z,s lie in Q(s); otherwise put N(z,s)=∏_{j∈S} (−t_j/(q_j−1)). N(0)=I, so ord det N=0. Hence ord det(KN)=ord P. In column s, evaluate first a full product over all replacements on Q(s), including words z outside A. Any omitted word violates condition 1 only at cost≥κ(s); its summand has weighted order at least κ(s), so restoring these terms affects nothing below that order. For u fixed, at j∈Q(s) with u_j=s_j the local sum equals t_j+(q_j−1)(−t_j/(q_j−1))=0. At j∈Q(s) with u_j≠s_j the factor is 1−t_j(t_j+q_j−2)/(q_j−1), of weighted order≥0. Outside Q(s) it is simply t_j for agreement, 1 otherwise. The full product is thus zero if R meets Q(s), and otherwise has weighted order≥a(R)≥κ(s) by condition 2. Every actual entry in column s has order≥κ(s), so every determinant term has order≥Σ κ(s). Combine upper and lower bounds.

The coefficient denominator q_j−1 in this proof is only a rational proof device; the statement is finite combinatorics and does not require a finite field alphabet or characteristic-specific arithmetic.

## Sharpness, and exact replay

Take a rectangular subcube whose coordinates are either freely q_j-valued or fixed to a single value. For every s assign Q(s) the free coordinates and κ(s)=Σ a_j over fixed coordinates. Condition 1 holds, and if R avoids Q(s), it necessarily contains precisely the fixed coordinates. Every fixed direction has |A| partial lines, every free direction has zero. Equality follows.

For exact replay on all nonempty subsets A⊂[3]² and three weight vectors (1,1),(1,2),(2,3): for each s enumerate all four Q and obtain its maximum admissible κ as minimum of the two forbidden-cost menus in assumptions 1 and 2. Sum these maxima and compare to partial-line budget. All 1,533 cases passed; 48 attained equality. This includes sets with two occupied points on one line, where the ordinary binary pairing argument no longer directly applies.

## Archive and peer routes

- [March S116n32 exact Hamilton polynomial in ten tiling bits](https://github.com/eliottcassidy2000/math/commit/7d0a1633a38f18ff8c3e1933cf94fc9ac472fcad): the tournament metagraph's marked coordinates have nonlinear interactions. Instead of treating a q-way structural packet as independent bits, the determinant prices its entire coordinate line once when the chosen threshold set splits it.
- [December depth-weighted private boundary loss](https://github.com/eliottcassidy2000/math/commit/dbdb9556c03252679d3a8bcdb723ddb04261b01b): named physical squares must be charged to actual boundary resources. Here the named q-line resource is exact, with arbitrary costs; collapsing to a raw edge count loses a factor even when the underlying graph is known.
- [Hardy q-ary Hamming-ball line incidence](https://github.com/eliottcassidy2000/math/commit/62ad2dbe40d9d89a9585bbf539dc40be7d490d5f) gives exact occupancy thresholds for affine lines in a Hamming ball; partial lines here quantify an orthogonal global obstruction to many individually cheap shortcut directions.
- Peer [weighted product entry-distance versus exit budget](https://github.com/eliottcassidy2000/math/commit/5cbe8fea99d73d2a6d1bde153a07ba4e340b6803) gives a sharp mean metric inequality by martingale covariance. This determinant result handles point-dependent shortcut menus and counts partial lines rather than average replacement cost. The peer's current all-prime Clifford/Bott frames reinforce the difference between a named multiway coordinate line and a binary quotient of its behavior.

For the user's prime-gap and A000568 program the missing step is to construct an actual threshold set and named multiway moves satisfying both shortcut hypotheses, not merely assign an abstract weight to each unlabeled tournament. No Gilbreath or Chan–Pak proof claimed.
