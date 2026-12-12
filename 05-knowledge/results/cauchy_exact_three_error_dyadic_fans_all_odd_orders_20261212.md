# The exact three-error binary fan count at every odd order

For the same marked cyclic interval frame and binary orientation-digit model as [the exact two-error count](https://github.com/eliottcassidy2000/math/commit/465f53b041c8c9583b244b4c700cf2583088bc59), the optimal number of extra legal fans for **three** arbitrary bad bits is
$$
 R=\lceil\log_2 n\rceil,\qquad n=2m+1\ge3.
$$
Retain all original paired readings and measure each new fan against all original fans. Extra-to-extra reads are unnecessary for the construction and cannot improve the lower bound. This extends the [three-error Singer-order result](https://github.com/eliottcassidy2000/abstract-structures/blob/8f7aaef9814476f4bef70ef6f28fe77d6f6dffd6/concepts/marked-binary-matrix-halves/dyadic-singer-fan-error-correction.md) to all odd orders with a different carrier. It does not claim four-error correction.

## Find a legal final fingerprint in an unused complement pair

Use the complement-pair construction of the two-error note, now with width $R$. There are $2^{R-1}\ge m+1$ pairs. Order the representative hyperplane (even parity on the first three bits) by its four-word cosets of the same two-dimensional subspace $U$ in which each coordinate is a nonzero linear form. Take the first $m$ representatives as $g_0,\ldots,g_{m-1}$, in that order; at $n=3$ simply choose one of the two available pairs. Define $f_s=g_s+(s\bmod2)\mathbf1$, and use $f_s,f_s+\mathbf1$ for the first $2m$ fingerprints. The final word $h$ will use a pair not yet represented.

If $m$ is odd, either last bit is legal in every column. If $m\equiv0\pmod4$, the $g$ table has exactly balanced columns, and again either choice is legal. Choose $h$ from an unused pair in both cases.

If $m\equiv2\pmod4$, the partial coset contains two selected representatives $g,g+\delta$. The unbalanced columns are precisely where $\delta_i=0$. The initial window bit is $a_{0,i}=\delta_i+1$, since full cosets have zero sum and the alternating offset has odd sum. By the window identity of the two-error construction, legality at an unbalanced column is precisely $h_i=g_i$; at a balanced column it is automatic. Choose a nonzero $\eta\in U\setminus\{0,\delta\}$ and set $h=g+\eta+\mathbf1$. When $\delta_i=0$, the coordinate's nonzero linear form on $U$ has kernel $\langle\delta\rangle$, so $\eta_i=1$ and $h_i=g_i$ as required. The representative of the pair containing $h$ is the unused coset word $g+\eta$. Thus all fingerprints are distinct. Sliding parities checked legality and distinctness for all 150 odd orders from 3 through 301.

## Distance seven and the lower bound

For any difference of two old read words, its support is an even-degree graph, by the [binary cycle-space characterization](https://github.com/eliottcassidy2000/math/commit/97e72e95016013773f4757dad168fa446ca7d2cd). Nonzero differences of weight at most six are cycles of lengths three through six, or two triangles whose vertex sets meet in at most one vertex. At a degree-two vertex, the cross-read difference with the new fans is the XOR of the two neighbors' fingerprints. Distinct fingerprints make every such row nonzero.

- On a triangle the cross weight is the sum of all three pairwise Hamming distances. It is at least four, since three distinct words require at least two varying bit positions and each contributes two.
- On a cycle of length four through six every vertex has nonzero cross row, so the new total is at least eight.
- On two triangles at least four degree-two vertices retain nonzero cross rows, which suffices.

Thus the minimum distance is at least seven, giving unique recovery against three wrong bits.

The two-error counting lower bound already gives $R$ except when $n=2^r+1$. At such an order, with only $r$ extra fans the two-error criterion would force every $r$-bit word to occur, one word twice. Take a triangle on that repeated pair and any word at Hamming distance one from their common word. Its old weight is three, its cross weight is two, and its extra-to-extra block vanishes: that block is the alternating product of two equal fingerprint contrasts. The triangle difference is realized by actual regular tournaments. This distance-five witness excludes three-error recovery even if every extra-to-extra reading is supplied. The lower bound matches the deterministic construction.

The budget is therefore exactly the bit-count change between allowing one repeated label and guaranteeing enough distance to correct three errors. An integral or exact-valued observer is a different experiment.
