# One 29-factor guarantees 1819 exits on all shores of size at least 89

Assume the degree-57 diameter-two Moore graph exists. Take the two 29-factors whose union is the graph from [the complementary-opening proof](https://github.com/eliottcassidy2000/math/blob/9914673bbe3d7b9c680974cbb1e5d992d27bbd5d/research/moore57-complementary-factors-arbitrary-cut-budget.md).

The eigenvalue 7 on the centered upper bound for internal edges gives δ_F(S) ≥ 22s−s²/65 for every shore of size s in either factor. For 89≤s≤1341 the bound exceeds 1818 at both endpoints, hence throughout by concavity. If both factors had cuts of size ≤1818 with shores ≥89, then every shore of their respective cuts would have size at least 1342. In the two-by-two table some opposite cells must each contain at least 671 vertices.

Trim those disjoint cells to equal size m=671. The norm squared of each centered indicator is m−m²/3250. The mixing lower bound between them is therefore 57m²/3250−8(m−m²/3250)=65m²/3250−8m=3636.82. Every cross edge contributes to one of the two offending cuts or both, so there are at most 3636 cross edges. This contradicts the lower bound.

Hence at least one of the two given factors guarantees 1819 exits for every cut with both shores ≥89. On the same factor shores of size 3 through 88 already have more than 56 exits by the original concave bound. Thus this is a strengthening of the conditional expansion guarantee, with no existence claim.
