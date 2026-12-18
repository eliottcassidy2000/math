# Multiple even registers produce a triangular number of octic channels

Extend [Hadamard's exact weighted even-cut lattice](./project-zeros-paley-even-cuts-exact-weighted-smith-lattice.md). Mark one anchor outside disjoint coordinate blocks B_i. Read cuts from subsets excluding the anchor and having even intersection with **each** block. Let |B_i|=u_i+1 with u_i≥4, r blocks, and U=Σu_i. On the complete graph of these named coordinates, including the anchor, the Smith factors of the integer span of the permitted cut rows are exactly

    1^U,  2^binom(U,2),  4^(r U),  8^binom(r+1,2).

In particular the independent mod-eight directions follow 1,3,6,… as the number of parity constraints increases. This is for **all** permitted cuts in this explicit model; a finite row bank must still be shown to generate them. The one-block case recovers the old exact formula.

## The two-block calculation that makes all orders split

Use the unimodular anchored star basis: one star coordinate for each nonanchor sign x_a and one edge coordinate −2 x_a x_b for each nonanchor pair. In every block write the last sign as the parity of the u_i free signs. Apply Boolean Möbius inversion to the whole evaluation table, giving rows indexed by the monomial supports. A column referencing one block is supported only in monomial rows of that block. A cross-edge column between two blocks is supported only in rows meeting exactly both blocks, since both coordinate functions have zero constant term. Thus this integer matrix is a direct sum of internal block matrices and one cross matrix per unordered pair, plus zero rows. There is no hidden triple-block coupling in this weighted pair model.

Within block i the previous one-parity calculation gives 1^(u_i), 2^binom(u_i,2), 4^(u_i), 8^1. For a cross matrix let M_i be the integer coefficient matrix of the coordinate functions alone, indexed by all nonempty monomials in the free signs of the block. Its Smith factors are 1^(u_i),2^1: remove the linear terms of the parity column using the free sign columns, and the remaining coefficients are multiples of 2 with a coefficient of −2 in degree two. The cross-edge array is exactly −2 times the Kronecker product M_i⊗M_j. Tensoring the two unimodular diagonalizations therefore gives 2^(u_i u_j), 4^(u_i+u_j), 8^1, with no further primes. Adding contributions proves the stated multiplicities.

## Puncturing the parity register

Delete one named site in each of any s blocks, and project onto the remaining edge weights. A cut on the survivors extends exactly if the untouched blocks have even parity: in each punctured block the one missing bit is uniquely determined by its surviving bits. Thus each punctured block becomes unconstrained. There are U free signs as before, but only t=r−s constrained blocks. The same proof, treating an unconstrained coordinate as a one-column free block, gives

    1^U,  2^binom(U,2),  4^(t U),  8^binom(t+1,2).

When just one block is punctured its former octic direction and its octic pairing with every still-constrained block disappear. This is a named observation about a projection, not recovering deleted edges from the survivor. No arithmetic Frobenius is supplied by the finite Smith computation.
