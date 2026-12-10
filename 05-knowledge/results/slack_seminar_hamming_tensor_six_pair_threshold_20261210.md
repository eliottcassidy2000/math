# The first nonbox Hamming tensor support can have rank two

For two extended binary Hamming factors, every codeword at the first nonbox weight, 24, is one of two types:

1. The product of a four-point affine plane and a six-label zero-XOR support (in either order).
2. Six labels on each axis, grouped into three pairs with a fixed nonzero XOR on each axis. Match the three row pairs to the three column pairs. The word is one off the three matched $2\times2$ diagonal blocks, and zero on them. It has matrix rank two over $\mathbb F_2$.

In particular the second type already exists for two **three-dimensional** affine label spaces, where there are no six-weight words in either factor. For example use labels $0,1,2,3,4,5$ in each copy of $\mathbb F_2^3$, viewing integers in binary. Use pairs $(0,1),(2,3),(4,5)$ on both axes and erase the six off-diagonal blocks. Each nonempty line has four labels of XOR zero, so line decoding stalls and the whole pattern is genuinely ambiguous. No plane box is contained in it: two rows from different pairs have just two common occupied columns, and any four rows use more than one pair.

**Classification.** Every active line in a codeword has weight at least four. At 24 this allows at most six active rows and six active columns. A projection cannot have size five: on five fixed labels, any nonzero even codeword has weight four, and there is at most one affine plane (two distinct planes cannot share three points). Its fifth label therefore contributes nothing. If a projection has size four, each active opposite line uses its whole plane, giving the first type. Otherwise both projections have six labels and all twelve active lines have weight four.

Let $\gamma$ be the XOR of the six column labels. The pair of zero positions in every row must have XOR $\gamma$, so $\gamma\ne0$. Such candidate pairs are disjoint, and all six labels must belong to them since each column has two zeros. Thus the columns split into three $\gamma$-pairs. The same argument gives three pairs on the row axis. When a row misses a column pair, the two columns in that pair miss the same two rows. This makes the zero set a perfect pairing of the three row pairs with the three column pairs. The resulting word is the three-by-three matrix with zero diagonal and ones elsewhere, expanded in $2\times2$ blocks; its binary rank is two.

**Count.** On an $s$-dimensional affine axis, there are $B_s=(2^s-1)\binom{2^{s-1}}3$ possible six-label pair sets; their direction is uniquely determined by the XOR of all six labels. Thus the number of rank-two words at the threshold is exactly $6B_sB_t$ for axis dimensions $s,t$. For $s=t=3$ this is $6\cdot28^2=4704$, compared with 196 plane boxes at weight 16. Products of this 24-slot pattern with affine planes in further factors also give nonbox ambiguities at $6\cdot4^{j-1}$ without any factor of dimension four.

## Counting slabs and higher-axis weaves

Write $P_s=2^{s-2}{s\brack2}_2$ for the plane count and $W_s$ for the six-label zero-XOR count. The exact formula is
\[
W_s=\frac{2^s\,{s\brack2}_2\,16\,{s-2\brack2}_2}{20},
\]
with the usual zero when $s<4$. Indeed split a six-label zero-XOR set into two unordered triples, in ten ways. Each triple has the same XOR $z$, outside the six-set (otherwise there would be a four-set of XOR zero, leaving a forbidden distinct two-set of XOR zero). Adjoin $z$ to each triple, giving two planes that intersect only at $z$. Conversely such a pair makes a six-word. For fixed $z$ and a fixed direction plane $U$, the other direction plane must avoid $U$; it is a graph of one of 16 maps over a two-plane in the quotient $V/U$. Count unordered plane pairs by dividing by two, then the ten splittings.

With Euler's independent higher-dimensional classification by minimum slices, there are therefore
\[
\sum_i W_{s_i}\prod_{j\ne i}P_{s_j}
+6\sum_{i<j} B_{s_i}B_{s_j}\prod_{k\notin\{i,j\}}P_{s_k}
\]
threshold supports. The axis projections distinguish the cases and identify the participating axes, so this has no overlaps. For three eight-slot axes, this gives $3\cdot 4704\cdot14=197568$ first nonbox ambiguities, versus $14^3=2744$ minimum boxes.
