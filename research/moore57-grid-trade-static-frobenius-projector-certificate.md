# A static boundary gives two exact eigenspace budgets for Moore-57 trades

This transfers the [marked octavic lesson](https://github.com/eliottcassidy2000/absolute-shtuka/blob/db194ac5b7aae60cc13f6b472af9d750a7c14600/sources/octavic-marked-frobenius-versus-companion-collisions-20261216.md) and [Gilbreath's detected versus hidden directions](https://github.com/eliottcassidy2000/math/blob/46f3ba2855321a040c77b9bb361053bab8feb6f5/research/gilbreath-overlap-error-correcting-coefficient-cuts.md): the aggregate count is not enough, but the fixed part of the comparison can certify which modes remain. This gives a conditional obstruction to **two** different completions of a marked edge grid; it does not settle the existence of a first completion.

Let H,H' be two completions on the same 56×56 grid. Let S be any set whose entire adjacency columns are specified and fixed (in particular all cells on any static row or column), and W its complement. Write R,C for the inclusive same-row and same-column matrices and J for the all-ones matrix. In both completions the zero-margin space has eigenspaces 7 and −8 with dimensions 1617 and 1408. Their projectors, extended as zero on all row and column functions, are
```
E+ = [ H+8I − (R+C)/8 − J/64 ] / 15
E− = [−H+7I − (R+C)/7 + J/49 ] / 15.
```
For example, project onto the zero-margin space by I−(R+C)/56+J/56², and apply (H+8I)/15 or (7I−H)/15 there. Substitution gives the stated coefficients. Both static principal minors E±[S,S] are known from the named chart; no dynamic edges are required.

Set `v+=1617−rank E+[S,S]` and `v−=1408−rank E−[S,S]`. These are **exact** dimensions of the hidden eigenspaces of H, not just estimates from the number of static cells. Indeed E±[S,S] is the Gram of the projected static coordinate vectors, and its orthogonal complement in the respective eigenspace consists precisely of vectors vanishing throughout S.

## The hidden projector is the entire real ambiguity

Let U be the span of all row/column functions, the static coordinate vectors e_s, and their H-images for s∈S. The two matrices agree on U: agreement on H e_s follows by applying H²+H=56I+J−R−C to e_s. The same identity shows U is invariant. Its orthogonal complement V is common, consists of zero-margin vectors supported on W, and has the two multiplicities v+,v− above. One way to see the decomposition is to project e_s onto the two eigenvalues: on the zero-margin space each projection is a linear combination of e_s and H e_s after taking out the common row/column functions.

Consequently on V a second completion can only replace the 7-projector P by another orthogonal projector Q of the same rank. Off V it cannot change anything. Conversely every such replacement is a symmetric **real** completion of the polynomial and static constraints, before enforcing the entrywise 0–1 and degree restrictions. In particular if either hidden multiplicity is zero the static chart is rigid without any discrete search.

## A spectral budget for actual replacements

Write D=H−H' and q_v for the number of gained neighbors at v, equal to the number of lost neighbors. Then
```
rank(D) is even,
rank(D) ≤ 2 min(v+,v−),
sum_v q_v ≤ 225 min(v+,v−).
```
On V, D=15(P−Q). The operators P−Q and P+Q−I anticommute, and the latter's square is I−(P−Q)². Thus nonzero eigenvalues strictly between −1 and 1 of P−Q occur in ± pairs. The endpoint eigenvalues ±1 occur equally often by trace zero. Rank is at most twice either projector rank or its complement, and the norm is at most 1. Finally tr D²=2 sum q_v for actual 0–1 matrices with the same row sums. This proves the budget.

There is a direct named-chart test for any proposed trade size from the [79-line budget](https://github.com/eliottcassidy2000/math/blob/4ac0826d972fbdb79f997c29c77bd3adff3c3886/research/moore57-grid-trade-reciprocal-witness-charge-floor-79.md): if at least n cells must change and each needs at least q replacements, neither projector may have fewer than ceil(nq/225) hidden dimensions. Equivalently either static Gram rank exceeding its dimension minus that threshold rules out the profile. This reduction does not supply those ranks for a hypothetical Moore graph; it turns the independent static-star data into the next test rather than announcing another line-count floor.
