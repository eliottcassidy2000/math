# Forgetting all second-tile marks leaves a Fibonacci number of rank laws

Fix an n×n upper tournament tile U with unit seam, A=I+U where U is strictly upper triangular, and fill the strictly lower triangle with an independent uniform second tile L over F₂. The observer now forgets every mark on the second tile and reads only the **entire histogram** of rank(A+L), not one chosen probe. There are exactly **F_(n+1)** possible histograms for first tiles of size n (F_1=F_2=1). This classifies the marked-board experiment; it does not change the sampling law to uniform tournament isomorphism classes.

The complete invariant is an integer p and a multiset of n−p positive heights. If the multiset is nonempty and has largest height H, it contains each height 1,…,H and H≤p. Every such multiset is realized. The empty multiset corresponds to p=n. The same classification works over any fixed finite field if the first diagonal is nonzero and the strictly lower entries are uniform.

## Reduce a completion fiber to nested rows

Write F for the space of strictly lower matrices. Multiplying the affine fiber A+F on either side by an invertible lower triangular matrix sends F bijectively to itself and preserves rank. Work modulo F. Pick the first row with a fixed nonzero and its rightmost fixed nonzero column, use this entry as a pivot, and clear the row to its left by adding that column to earlier columns and clear the column downward by adding that row to later rows. These are lower triangular operations on the right and left respectively. Repeat among unused rows and columns, using only entries on or above the original diagonal. At every step previously separated pivots stay separated in the prescribed region: their rows and columns do not participate, and any unspecified entries remain arbitrary in F. Scale pivots to one. The new above-diagonal pattern is a set of p rooks at distinct row and column indices (i,j) with i≤j, and zeros elsewhere.

Each rook can now be separated in a rank calculation for **every** filling. The only free entries in its row occur in columns less than i and the only free entries in its column in rows greater than j. Schur elimination therefore modifies other entries only in the free lower region (rows >j, columns <i). With the deleted entries held fixed, this is a translation of the remaining free entries. Iterating, the rank is p plus the rank of an N×N uniformly filled Ferrers board (N=n−p); any entries previously eliminated do not bias its distribution. Its successive surviving rows have nested free supports of sizes d_1≤⋯≤d_N, where d_i is the number of surviving columns to the left of that row in the original indexing. Since A itself is full rank, a full rank residual filling exists, so d_i≥i.

For computation, start at residual rank zero. On row i, conditional on rank r, keep r with probability Q^(r−d_i) and increment it otherwise, over a field of Q elements. The earlier span lies in the current free support, which proves the transition.

## Which Ferrers data are remembered?

The least rank visible is p, since setting all residual entries to zero attains it. Put h_i=d_i−i+1. If S denotes the random residual rank, append m fully free random columns. The probability that all rows of this enlarged board are independent can be computed in two ways. Given S, the new columns must be injective on the N−S dimensional row-dependency space; alternatively use the successive nested supports of dimensions d_i+m. Thus, as a polynomial identity in X=Q^(−m),
\[
\mathbb E\prod_{j=0}^{N-S-1}(1-Q^jX)
=\prod_{i=1}^N(1-Q^{-h_i}X).
\]
It suffices to obtain the equality for all large integer m, so no interpretation of negative probabilities is needed. Polynomials on the left for different values of S have different degrees and form a basis. The right side remembers exactly the multiset of h_i. Hence equality of whole rank histograms is equivalent to equality of the invariant described above, not just implied by it.

## All possible multisets, and the Fibonacci bijection

At a cut between original vertices, the number of unused columns to the left minus unused rows to the left equals the number of rook intervals crossing the cut. This is a nonnegative walk beginning and ending at zero. If a vertex index is a surviving row, its adjusted height h_i equals the cut height just before that index: indeed d_i counts earlier surviving columns and i−1 counts earlier surviving rows. A rook ending at a vertex without a rook starting there gives a down-step of one and contributes that height. Every observed maximum H must eventually descend through all levels H,…,1, hence each is present. Also H≤p, since there are p rook intervals. No zero height occurs at a surviving row by d_i≥i.

Conversely prescribe any multiset with each level 1,…,H present and p≥H. Start H rook intervals at H successive vertices. Before closing the current height-j interval, insert as many unmatched vertices as the excess multiplicity of height j; then close an active interval and drop one level. Use p−H additional singleton rook intervals. This specifies a legal upper chart with the required height multiset, and it can be implemented by a first upper tile with unit diagonal: partition vertices into groups, one per interval, assigning each inserted unmatched vertex to any then-active group. Fill every upper entry within a group with one, all other off-diagonal entries with zero. The prescribed elimination on each group's ordered vertices puts a rook from its first to its last; operations can be chosen within that group, so interleaving causes no interference.

To encode the invariant as a tiling of a row of n sites, write one domino for each height j=1,…,H. Put m_j−1 single squares immediately before its domino, where m_j is the height's multiplicity. Put p−H trailing squares after the last domino. This has length 2H+Σ(m_j−1)+p−H=n and is reversible. Thus the count is the Fibonacci number F_(n+1). Erasing all probe addresses compresses 2^(n choose 2) first tiles to these classes, yet need not erase rank information down to a single minimum rank: at n=4, height multisets {1,1} and {1,2} both occur for minimum rank two, with different histograms.

## Replay

The companion exact enumeration checks 1,052,741 ordered tile pairs over F₂ through n=5, matches the Ferrers recurrence to direct rank, and gives 1,2,3,5,8 distinct histograms. This is separate from the previous one-chord observer, which uses only a subset of the second tiles.
