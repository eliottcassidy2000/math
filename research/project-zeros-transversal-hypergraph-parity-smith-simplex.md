# The three-register parity test first has a mod-32 direction

The [multi-register weighted cut theorem](https://github.com/eliottcassidy2000/math/blob/2b79c665fb8422e009652f829b5a038a247c91b0/research/project-zeros-multiple-even-block-cut-smith-law.md) has one mod-eight direction per pair of parity blocks. Here is its exact higher-order transversal counterpart. It matters that the observer reports a joint hyperedge, not just more copies of its pairs.

## Model and result

There are r named disjoint blocks B_i, each consisting of u_i free bits and their XOR parity bit, u_i >= 2. For every nonempty transversal A (at most one site per block) of size at most d, put a column in the observation matrix. Its value at a permissible assignment x is the ordinary zero-or-one XOR of the bits in A. Rows range over all permissible assignments; the lattice is their integer span in the named column coordinates. This is literally the cut bank for pair columns and the singleton anchor cuts, restricted to cross-block pairs. It omits internal pairs; their Smith factors are the separate case handled in the linked note.

For every nonempty set S of k <= d blocks, and every J contained in S, there are

    product(u_i : i in S minus J)

Smith factors equal to 2^(k-1+|J|). Take the union over S,J, sorted by exponent. In particular for d=3 there are exactly binomial(r,3) factors 32, one per named triple of blocks. No amount of pair readout generates those third-order directions. After deleting one bit from a block and projecting off its incident hyperedge columns, the block is free; its triples lose their 32 factor, but triples using only untouched blocks keep theirs. This identifies the missing read at the named register, not just in the determinant.

For three even blocks with two free bits each, the 63 transversal columns have Smith factors

    1^6, 2^15, 4^20, 8^15, 16^6, 32^1.

The numbers come from three singleton blocks, three cross-block pairs, and one triple. This is a finite observable model, not a Frobenius or absolute-shtuka construction.

## Proof

The integer expansion of XOR(A) is the sum over its nonempty subsets T of (-2)^(|T|-1) product(x_a : a in T). Recursively subtract the columns of strict subsets, already put in their product form. This is a unitriangular integral change of columns and leaves just (-2)^(|A|-1) product(x_a : a in A). We have included every strict nonempty subset and only use those subsets in the same named sites, so the subtraction is allowed without mixing site labels.

Now apply Boolean Möbius inversion to the rows indexed by the free bit assignments. It is unimodular and returns the integer coefficients in the multilinear basis. Each coordinate function on block i has zero constant term. Thus a product column from S has coefficients only on monomials meeting exactly the blocks in S. The coefficient matrix is the direct sum of independent S matrices plus zero rows.

The single-block matrix M_i, with the u_i free coordinates and their parity read as columns, has Smith diagonal 1^(u_i),2. Indeed subtract the sum of free coordinates from the parity column, leaving coefficients all divisible by two and at least one coefficient -2. The S matrix is (-2)^(k-1) times tensor(M_i : i in S). Tensoring the integral changes of bases gives the stated factors. This also proves why a pair or singleton term cannot conceal a component in the triple matrix: they occupy disjoint row supports after the exact transform. On puncturing, every assignment to the remaining sites extends uniquely inside the deleted parity block, so the single-block diagonal is only 1^(u_i); a factor 32 from a triple needs the 2 direction from all three blocks.

## Relation to the archive

The [odd-refinement/cycle archive](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-blowup-odd-retraction-hypergraph-archive.md) retains whole marked faces when assembling a fine surface. Here the corresponding integral statement is explicit: averaging or tallying all pair incidences keeps only the rows supported on at most two named blocks. A marked triple has one extra binary digit of required precision beyond its mod-16 layer. This is the XOR/tetrahedron connection in an observer model: the three reported sites carry the mixed direction, and the fixed zero is the anchor that turns the one- and two-site XORs into the usual anchored cut notation.
