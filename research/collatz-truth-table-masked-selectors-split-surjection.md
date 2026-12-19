# Truth-table rigidity and a split, noninvertible Collatz action

Use the independent-column theorem from [Mask.lean](https://github.com/bjoernkjoshanssen/tt-auto/blob/968b04527849fc6e2e3b055f53733b6c06ae7fdb/RequestProject/TT/Mask.lean) and the ambient rigidity theorem described in [TT_RIGIDITY.md](https://github.com/bjoernkjoshanssen/tt-auto/blob/968b04527849fc6e2e3b055f53733b6c06ae7fdb/TT_RIGIDITY.md). The former encodes named subsets. The latter rules out ambient relabelings. Together they distinguish a faithful local action from an ambient automorphism; no proof of Collatz descent follows.

## An exact selector copy

Choose the one packed array G supplied by independent_columns. Number its columns by positive integers, and for any recursive subset S of those integers put D(S)=[M(G,χ_S)] in the truth-table degrees. Then
```
D(S) ≤ D(T)  iff  S ⊆ T,
D(S ∪ T) = D(S) ∨ D(T).
```
If S⊆T, keep exactly the coordinates indexed by S using its computable membership test. Conversely, for i∈S\T the named G_i reduces to D(S) but does not reduce to D(T), by the source theorem. A coordinatewise OR reconstructs M(G,χ_(S∪T)) from the joined two masks; each reverse reduction is computable masking. The induced suborder is a Boolean algebra of recursive selectors. This does not assert that its internal meets are all ambient meets. Finite selectors alone give the free finite-join semilattice on the named columns. All generators here are genuinely different degrees: taking just computable integer orbit transcripts without G would collapse every state to degree zero.

## What the Collatz move is on this copy

Let C(n)=n/2 on even n and (3n+1)/2 on odd n. Direct image S↦C[S] acts as a join-preserving *surjection* of the selector copy. Membership at m needs the bit at 2m and, if m≡2 mod 3, the bit at (2m−1)/3; take their OR. The second preimage exists exactly under that congruence, where it is positive and odd. Thus the presented selector operation has a sharp two-query truth-table implementation, already necessary at m=2, where the two independently variable input positions are 1 and 4. This is an implementation on named selectors, not a uniform degree operation on arbitrary oracle representatives.

The even doubling map S↦2S is a join-preserving right inverse, since C[2S]=S. But 1 and 4 merge, so C[·] is not injective and cannot be the restriction of any ambient order isomorphism. It does not preserve intersections either: the disjoint singletons {1},{4} have identical nonempty images. On the other hand, every permutation of finitely many column labels *does* induce a nontrivial automorphism of this selector Boolean algebra, and the ambient TT rigidity theorem implies that **none** of those nontrivial local symmetries extends to the full degree order. The first is an elementary merger obstruction; the second uses actual TT rigidity.

After n steps D(S) maps to D(C^n[S]); in particular this model keeps the whole orbit of a singleton faithfully, with the usual 1↔2 cycle. Since the generators remain incomparable, the TT order on the named columns gives no strict descent rank. This separates the three situations: degree zero if the background labels are forgotten; an exact split surjection if they are retained; no nontrivial invertible extension to the rigid ambient order. Compare the [computable automorphism-tower height encoding](https://github.com/eliottcassidy2000/math/blob/3680772e69503c3f792da74735be15627a8ece82/research/collatz-first-descent-exact-computable-automorphism-tower-height.md), which uses a different carrier and tests first descent, not whether a local selector symmetry extends.
