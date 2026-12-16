# The 64 Sudoku shadows and the 64 marked tilings: an 8×8 product test

**Status:** exact marked dictionary, rank calculations, and a symmetry obstruction. Not an identification of Sudoku edits with tournament arc reversals.

Sources: the [Sudoku polynomial-shadow classification](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md), the [marked tiling cube](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/riemann_64_seam_tilings_tetrahedral_cubic_catalan_dictionary_20261212.md), and the [paired matrix–tiling product dictionary](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md).

## A natural three-block decomposition before choosing coordinates

A mod-9-clean column has three named residue fibers. Each has one flat state (all distinct) and three triples. Identify the flat state with 00 and the triples with the three nonzero vectors of F2². Relabeling the three repeated symbols is exactly GL2(F2), fixing the flat state. The product of the three fibers is thus identified with the marked column 64, but without a distinguished basis on any factor.

In the fixed size-five Hamilton spine the six free arc bits are indexed by the edges of K4 on the four gap labels, mapping i<j to the chord (i,j+1). Group the K4 edges into the three pairs of opposite edges, i.e. the three perfect matchings. Match these three blocks with the residue fibers, choose a reference tiling and two axes in each block. This gives the requested six-bit dictionary. The clean column goes to the reference tiling, and a column's three defect flags record which marked pairs have a nonzero change. Forgetting the fixed spine destroys this data: the usual unmarked tournament count is 12, not 64. Nor does the identification preserve natural physical edit size: in one residue fiber the minimum multiset edit distance is 2 from flat to triple and 3 between distinct triples, whereas the two-bit edit distances are 1 and 2.

## Eight masks, 8×8 binary matrices, and the exact 8→27→64 product law

Put one coordinate of each pair on the row address, the other on the column address, so the index sets are both F2³. For a defect mask d∈{0,1}³ define the binary 8×8 matrix K_d with entry 1 exactly when the corresponding tiling/column has that mask. The explicit formula is a tensor product of three factors:
```
A0 = [1 0; 0 0]        A1 = [0 1; 1 1]
K_d = A_(d1) ⊗ A_(d2) ⊗ A_(d3).
```
The 8 support patterns partition the 64 cells. Mask d has 3^|d| cells and matrix rank 2^|d| both over F2 and over the reals. In particular the all-defect mask is an 8×8 matrix of rank eight.

Ordinary matrix composition is **not** a congruence for the eight-way quotient. A0 A1=E01 selects one of the three defective states while dropping the other two. Tensor with A0 twice to separate two actual cells with the same three defect marks.

More precisely, the dimensions of the spans of all ordered products of length 1, 2, 3 over F2 are **8,27,64**. Locally the length-one span has dimension two. The length-two products give precisely span(E00,E01,E10), since A1²=[1 1;1 0] over F2. At length three the missing E11 appears from E10 A1 and the other three units are still available. Every tensor of independently chosen local words of the same length is a global word in the K_d. This proves the cubed dimensions, and the last span is the whole matrix algebra. Over Q the length-two span is already full, since the bottom-right entry of A1² is 2. These are spans of ordinary arithmetic products, not counts of physically feasible Sudoku merges. Exact replay: rank the eight generators, their 64 products, and their 512 triple products after flattening each matrix to 64 coordinates; GF(2) elimination gives 8,27,64.

There are two different meanings of an 8×8 board here. The old strict-triangle dictionary applied to an arbitrary binary 8×8 board gives two order-nine marked tilings, each with 28 free bits, and eight diagonal bits. Our board has its 64 **cells** addressed by the order-five tilings; its 0/1 occupancy comes from a chosen event on those tiles. One must not substitute order five for order nine in the old decomposition.

## What a different 8×8 cut can and cannot repair

Putting two whole 2-bit blocks on opposite sides and splitting only the third gives maximum mask-matrix rank 2, not 8: the two unsplit blocks supply a row factor and a column factor of rank one. Rank 2 is optimal among all invertible linear 3+3 choices. Indeed each single-defect mask is the three nonzero vectors in its block. If its matrix had rank one, its support would be a rectangle of size three, so some projection would be constant. Linearity and the fact that the three vectors sum to zero force this constant to be zero. The entire block would therefore lie in one side. Two 3-dimensional sides cannot accommodate three distinct 2-dimensional block summands. At least one single-defect mask is non-rectangular.

No linear 3+3 cut is invariant under all four gap permutations acting by permutation of the **six gap-edge coordinates** (this is a coordinate action, not a claim about unmarked tournament automorphisms). In fact the Klein four of double transpositions swaps the two coordinates in exactly two of the three blocks at a time. Its fixed space W has dimension three, with one equal-coordinate vector per block; S4 acts on these three as S3. If two invariant complementary 3-spaces existed, each would have nonzero Klein-four fixed space: the action of a finite 2-group on the eight vectors in each space has an even number of fixed vectors including zero. Since the fixed dimensions sum to three, one is one-dimensional. That line is the all-ones line in W by transitivity. For every double transposition g, the image of g−1 lies in the two affected block directions of W and therefore misses this line except at zero. The whole corresponding 3-space would then be Klein-four fixed, contradiction. Thus selecting a product cut is more data than selecting the three blocks, even if the cut is allowed to be linear rather than a permutation of physical bits.

**Loss ledger.** The marked bijection preserves the three named clean/defective tests and records which triple occurred; pure tiling XOR preserves the Boolean labels but is not a composition of legal Sudoku bands. The mask quotient preserves legality and loses the actual position of the nonzero address. The product test proves that loss observable by ordinary matrix composition, independently of the already known topology of the matrix tensor.
