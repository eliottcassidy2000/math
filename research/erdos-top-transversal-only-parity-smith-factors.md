# Removing all subface reads changes the deepest transversal Smith factor

**PROVED** in the named disjoint parity-block model. Take k≥1 blocks, with u_i≥2 independent bits and their XOR parity in block i. Report *only* the XORs across all k blocks, with one named site from each block. Include no singleton, pair, or intermediate subface reports when their sizes are below k. The observation matrix consists of all these columns and every independent-bit assignment.

Here is its complete Smith list. Give block i u_i labels of weight 0 and one of weight 1. Distinguish one label a_i, of weight δ_i=1 if u_i is even and δ_i=0 if u_i is odd. For each label tuple e across all k blocks, let I={i:e_i≠a_i}. There is one factor 2^b for the tuple, where
```
b = |I|−1 + sum_(i in I) weight(e_i),       if I is nonempty;
b = min_i δ_i,                             if I is empty.
```
In particular, three blocks with two free bits each yield **1^6, 2^13, 4^8** on the 27 top-only columns. The deepest factor is 4, not 32. The [downward-closed bank](https://github.com/eliottcassidy2000/math/blob/8a666241a69015e5ce8fd2da11bbd80605266be5/research/project-zeros-transversal-hypergraph-parity-smith-simplex.md) has a factor 32 because those subface coordinates allow one to isolate the genuine mixed product. The top-only reports retain lower-order information as part of each measurement, changing the integral readout. This is a fixed observer calculation, not an arithmetic Frobenius construction.

## Proof: diagonalize the parity system together with the missing-block functional

Boolean Möbius row inversion identifies each column with its polynomial coefficients. The higher XOR expansion splits the rows by the nonempty set S of blocks actually contributing to a monomial. The S block of rows is 2^(|S|−1) times
```
tensor( M_i for i∈S;  A_i for i∉S ),
```
up to a common sign in that block of rows. Here M_i is the coefficient matrix of the block's coordinate functions, and A_i=(1,…,1) records the fact that every named site gives the same coefficient when that block is absent. The top row block S=all already has full rank and Smith factors powers of two by tensoring the usual 1,…,1,2 diagonal. Thus the quotient for the full row bank has only 2-primary torsion and it is enough to work over Z_(2).

For one block, first replace the parity column by parity minus the sum of the free columns. In suitable integer row coordinates M becomes diag(1,…,1,2), with zero rows discarded, and A becomes (1,…,1,1−u). Indeed the first u rows are the free-bit coefficients, and all higher-degree coefficients in the last column are even with gcd 2. We now put A entirely on the distinguished label without changing the Smith diagonal:
- For u even, 1−u is a unit at 2. Keep the parity column as pivot and subtract a multiple of it from each free column to zero its A value. Each off-diagonal entry introduced in the last row is even and can be cleared using that free column's pivot row. Rescale A locally to be the last coordinate functional.
- For u odd, use the first free column as pivot, subtract that column from the other free columns, and subtract (1−u) copies from the parity column. The latter introduces an even off-diagonal entry in the first row, cleared using the last pivot row with diagonal 2. The free/free off-diagonal entries are cleared by their unit pivot rows. A is now the first coordinate functional.

Apply the same tensor product of these column changes to every S, and the corresponding local row changes separately inside each S. In the resulting matrix each nonzero row has exactly one label tuple e. It occurs for a given S exactly when I⊆S, because omitted blocks force their distinguished label. The row value has exponent |S|−1+Σ_(i∈S) weight(e_i). The row gcd for e is its smallest such exponent. If I≠∅ take S=I; if I is empty choose the least costly singleton. Sorting these independent coordinate ideals gives the list.

For the stated example each block has two nondistinguished free labels. The tuples with |I|=0,1,2,3 have multiplicities 1,6,12,8 and exponents 1,0,1,2, respectively, witnessing the exact difference from the bank that can subtract all named lower faces.
