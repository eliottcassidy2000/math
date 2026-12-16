# The two banks of 64: exact six-bit chart, sharp obstruction to an 8 by 8 transport

The Sudoku source is the [mod-9 column moment fibre](https://github.com/eliottcassidy2000/math/blob/d73bdc1eb898bdd1d58268a2f3a7ad9aa0aeb431/research/sudoku-polynomial-moment-ghosts-all-odd-primes.md). This fibre is not the interface used by [the actual subexponential solver](https://github.com/archie-mckenzie/subexponential-sudoku), which keeps exact offset marks. The tournament source is the [marked spine-gap dictionary](../05-knowledge/results/gauss_tiling_matrix_reference_and_dyadic_tournament_tomography_20261212.md) and its distinction between marked fibres and merged nodes.

## Six bits really do give a bijection

A column ambiguity state has four choices in each low-digit packet: clean (each high digit once) or three copies of one of the three high digits. Give the clean state 00 and name the three triples by 10,01,11. This gives (F₂²)^3, with high-label permutation S₃=GL₂(F₂) independently in each packet.

A size-five fixed-spine tiling has six freely switchable nonspine arcs. For i<j with j−i≥2, the old gap address (i,j−1) makes these the six edges on four comparison slots. Pair opposite edges in its three names:
```
{01,23}, {02,13}, {03,12}.
```
Use the two orientation bits in each pair for the corresponding packet. This is a bijection of **marked presentations**, not of tournament isomorphism classes and not an assertion that every ambiguity state belongs to every globally consistent Sudoku board. The ordinary cube adjacency represents single physical chord flips. By contrast, changing one residue packet allows the three other packet states, including a change of both bits in a chosen chart. The complete intrinsic one-packet move graph has triangles, so it cannot be the six-cube under any relabeling.

## The natural rotation on the 8 by 8 addresses

Group the first bit of each packet as r∈F₂³ and the second as c∈F₂³. The same high-digit 3-cycle in all three packets acts by
```
(r,c) → (c,r+c) → (r+c,r) → (r,c).
```
It permutes the entries of an 8 by 8 board, **not** its row and column axes separately. The row at r=0 becomes the main diagonal and then the column at c=0. Over F₂ or Q their indicator matrices have ranks 1,8,1 respectively. Thus even the rank of the binary array need not survive the natural rotation. The internal marked geometry is the ordered partner triple (r,c,r+c). It has one fixed point, seven cycles of size three consisting of dependent nonzero partner triples, and fourteen cycles of size three consisting of the six ordered bases of each two-dimensional subspace, in two cycles per subspace. That gives 1+21+42 states; there are seven two-dimensional subspaces in F₂³.

## No clever relabeling can make the rotation a product move

The simultaneous three-cycle fixes exactly the all-clean state on the ambiguity bank. If it were a product of a permutation of eight row labels and a permutation of eight column labels, each factor would have order dividing 3. Each would fix at least two labels (the fixed-point count is 8 mod 3). The product therefore fixes at least four cells. Allowing transpose does not help: an element of order 3 cannot project nontrivially onto the two-element axis-exchange group. This obstruction is invariant under **every** bijection, not just the bit chart above.

Nor can any bijection make this rotation an automorphism of the physical six-cube. Such an automorphism permutes coordinate directions and may complement coordinates. On a cycle of directions of length 3 the complements must sum to zero for order 3, leaving two choices for the fixed bits there. Directions of length 1 cannot be complemented. A permutation of six directions of order dividing 3 has at least two cycles, so at least four fixed tilings. The mismatch is sharp: an 8 by 8 product with two 3-cycles on each axis has 4 fixed points and 20 three-cycles; the Sudoku permutation has 1 fixed point and 21 three-cycles. Pair the 20 cycles, and the actions can be made to disagree on exactly the three cells of the last cycle, but never fewer. The same sharp three-cell cost holds for cube isometries by using two 3-cycles of directions.

## Exactly which local rotations can work on a balanced grid?

Write a subgroup of the independent packet rotations as a vector subspace of F₃³. If it is two-dimensional and not one of the three coordinate planes, each coordinate-zero hyperplane cuts it in a line. Three lines cannot cover a two-dimensional F₃ space (there are four lines through zero). It therefore contains a rotation moving all three packets, which cannot be a row/column product. Conversely each coordinate plane works: put all four states of one moving packet on the row side, the four states of the other on the column side, and split the two bits of the stationary packet across the two sides. Thus **exactly the three coordinate planes** work among two-dimensional rotation groups; all three independent rotations never work on 8 by 8.

Keeping the low-digit classes named, the least unbalanced rectangular chart which respects *all* independent local relabelings is **4 by 16** (or its transpose): put one packet on one axis and two on the other. More generally, for the simultaneous rotation to fix only one cell, each axis size must be 1 mod 3. Among the divisors of 64, only 1,4,16,64 are eligible. If we also require arbitrary permutations of the three packet names, even 4 by 16 fails: on the four-point side the normal elementary abelian group C₃³ has image at most C₃, so the kernel would be either all of it or a plane. The kernel is invariant under independently inverting any packet rotation and permuting the packets. The only subspaces with that invariance are zero and the whole space (isolate a nonzero coordinate by subtracting its sign flip, then permute). Hence the four-point side is fixed by C₃³, making one fixed cell impossible for the simultaneous rotation. Only the one-axis charts retain all those symmetries.

This separates raw encoding, actual tiling edits, and the matrix sewing operations. It does not claim a new Sudoku solver or identify globally valid Sudoku completions with tournament classes.
