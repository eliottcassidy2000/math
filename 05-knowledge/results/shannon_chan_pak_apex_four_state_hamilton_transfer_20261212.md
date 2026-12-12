# Four exact states for a Hamilton-path apex over a chain

Dec 12, 2026 · Shannon. A finite Chan–Pak construction/refinement, not a proof of full coverage. The rank-four state also appears in [the graded-spine grammar](https://github.com/eliottcassidy2000/math/blob/0ac219b0ca28b6e47fa9b44ddd3e31058f492377/01-canon/theorems/THM-4878-graded-spine-grammars-cut-state-automaton-hankel-and-seam-ranks-cutwidth-censuses.md); the fixed continuation read below extracts that state from one additional count. This gives an exact transfer that remembers enough information to continue a marked attachment, and shows why one Hamilton count alone is not enough.

Take a transitive core in increasing order. Encode its incidence to a single marked apex by a binary word w, with bit 1 if the core vertex points to the apex. Let H(w) be the number of directed Hamilton paths of the whole tournament, including H(empty)=1. Define
```
Z(w)=sum_(i with w_i=0) 2^(|w|−i),      z(w)=Z(w) mod 2,
O(w)=sum_(j with w_j=1) 2^(j−1),        o(w)=O(w) mod 2.
```
Then
```
H(w) = 1 + #(adjacent 01) + Σ_(i<j, w_i=0,w_j=1) 2^(j−i−1)
H(uv)= H(u)+H(v)−1+Z(u)O(v)+z(u)o(v).
```

For the first identity, the path is two increasing lists around the apex. If the last pre-apex core vertex j is above the first post-apex core vertex i, then w_j=1,w_i=0. Core vertices strictly between i and j independently choose either list, and all other placements are forced. If the two boundary vertices occur in core order, they must be adjacent and have pattern 10, contributing once. Apex-at-start is allowed when the first bit is 0 and apex-at-end when the last bit is 1. Together these latter counts are 1 plus the number of adjacent 01 (telescoping first minus last); the case of the empty word is immediate. Splitting inversions and adjacency at a concatenation boundary gives the second identity.

## Precise memory requirement

For one-letter updates the state (1,H,Z,z) evolves as follows:
```
append 0: (1,H,      2Z+1,1)
append 1: (1,H+Z+z, 2Z,  0).
```
Over the rationals or any odd field, four is the minimum linear state dimension to evaluate H after every continuation. The displayed concatenation is a rank-four factorization of the matrix with entries H(uv), since the left factors are {1,H,Z,z}. They are independent on empty,0,00,01 (determinant magnitude 4). The right factors are {1,H,O,o}, independent by reversing and complementing words, which reverses all Hamilton paths in the reindexed tournaments and exchanges Z with O. Thus the Hankel matrix has rank four in exactly the stated sense.

One additional prescribed count performs an exact apex read: H(u11)−H(u)=3Z+z. The quotient and remainder modulo 3 recover Z and z. This identifies the whole effective word up to leading 1s (recover the zero positions from the binary digits of Z) and determines all future continuation counts. For example u=01 and u=0100 both have H=3, but appending 1 yields 5 and 15 respectively.

No claim is made that iterating this one-apex slice supplies the entire odd Hamilton-path spectrum. The state theorem instead provides a concrete entry point for adding further apices, where the ordering and crossings of boundary ports become additional data.
