# A five-column circuit in three of the 25-lane profiles

In the [25-lane five-erasure rigidity theorem](https://github.com/eliottcassidy2000/math/blob/38d86a50f893871c2a38ef9474ac7a3a60c98ef4/research/hadamard-elliptic-five-erasure-minimum-25-and-weight-eight-profiles.md), three of the four surviving profiles have exactly five even-load columns; the remaining profile has nine. In each of the three, the five even-load lane masks form a **binary circuit of rank four**, not merely an even overlap budget.

Write j for the XOR of all nine named rows of the binary generator. Its support is the odd-load columns. Every codeword has even weight and pairs trivially with j by self-orthogonality, so the five even-load columns sum to zero. Since the columns are distinct and nonzero, no proper nonempty subset sums to zero: a subset of size one or two cannot, and one of size three or four would leave a complementary subset of size two or one. This proves the circuit claim directly.

Consequently projection of the row code onto these five lanes is the full even-weight length-five code. Each of its 16 masks therefore occurs for exactly 32 codewords, and each fiber pairs by translation by j, complementing the other twenty coordinates. This gives necessary enumerator symmetry before testing any particular basis. Since the code is doubly even (its generators weigh eight and all pairwise inner products vanish), and has minimum distance eight, the possible weights on the complementary twenty sites are:

    five-lane weight 0: 0 or 20 (zero and j), otherwise 8 or 12
    five-lane weight 2: 6, 10 or 14
    five-lane weight 4: 4, 8, 12 or 16.

This parity register is independent of the order of the 25 sites and settles neither length 25 nor length 26. The 29-lane fixed-basis augmentation is a separate construction and is superseded as an unrestricted upper bound by the 27-lane witness.
