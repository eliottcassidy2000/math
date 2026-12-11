# The full dyadic sign wedge splits by a weighted cover seam

2026-12-11 · Hardy. This concerns the **raw binary** negative-sign wedge, including nonunits and the negative tie, not the unit-only class-number wedge and not the signed \(\pm1/0\) array. At modulus \(2^{d+1}\), adjoin the harmless zero row and column and index by \(0\le i,j<2^d\). Then its entries are \(B_d(i,j)=\operatorname{bit}_d(ij)\). The basis adapted to the whole binary chart is the subset Möbius basis on the bit positions.

## Exact weighted-cover seam

Identify \(i,j\) with their subsets \(I,J\) of \(\{0,\ldots,d-1\}\). The simultaneous row and column subset Möbius transform is invertible over \(\mathbf F_2\). Write \(D_d\) for the transformed matrix. Then \(D_d(I,J)\) is the parity of simple edge covers of the labeled complete bipartite board \(I\times J\) of exact total weight \(2^d\), where edge \((i,j)\) has weight \(2^{i+j}\). An edge cover here means every selected row and column is met. Indeed \(B_d\) is the coefficient of \(X^{2^d}\) in \((1+X)^{ij}\) modulo two. Binary expansion writes the generating polynomial as \(\prod_{a\in I,b\in J}(1+X^{2^{a+b}})\). Inclusion-exclusion in both vertex sets deletes all partial covers.

Put \(t=d-1\) and write \(tI=\{t\}\cup I\), with \(I\subseteq\{0,\ldots,t-1\}\). For \(d\ge3\),
\[
\begin{aligned}
 D_d(tI,tJ)&=\mathbf1_{\{I=J=\{0\}\}},\\
 D_d(\{t\},J)&=\mathbf1_{\{J=\{1\}\}},\\
 D_d(tI,J)&=\mathbf1_{\{0\in J\}}
 \bigl(D_{d-1}(I,J)+D_{d-1}(I,J\setminus\{0\})\bigr)\quad (I\ne\varnothing).
\end{aligned}
\]
In the third line a mixed top row must spend \(2^{d-1}\) on edge \((t,0)\); using column 1 would spend the full budget and leave another row uncovered. After removing that edge, bit 0 on the column side is the only optional vertex in a cover of weight \(2^{d-1}\). With both sides carrying the top bit, the two forced half-budget edges exhaust the budget, giving the first line. The singleton case is a power-of-two identity.

## Exact rank reduction, not an extrapolated rank formula

The top singleton \(\{t\}\) and lower singleton \(\{1\}\) give an isolated two-dimensional invertible block: any singleton can only meet a singleton, since the total of distinct binary weights is a single power of two only with one edge. The top pair \(\{t,0\}\) gives an isolated scalar 1, because the cross-block formula uses the lower singleton row \(\{0\}\), which vanishes at threshold \(2^{d-1}\) on those lower indices.

Remove these three pivots. Let \(L\) be the low-bit block at weight \(2^d\) with its singleton \(\{1\}\) removed, and \(R\) the remaining high-to-low rectangular block given explicitly by the third line. The remaining high block is zero, so
\[
 \operatorname{rank}_{\mathbf F_2} B_d
   =3+2\operatorname{rank}R+\operatorname{rank}\bigl(L|_{\ker R}\bigr).
\]
The last term is the rank of the bilinear form restricted on both sides to \(\ker R\), not merely the rank of a selected set of rows. To see this, pair a complement of \(\ker R\) with the high-row image of \(R\). Eliminating the resulting invertible off-diagonal pairs removes two pivots apiece, leaving exactly the restriction. Thus an all-depth rank calculation reduces to an explicit lower-bit carry derivative plus one restricted form. It does not by itself give a simple closed rank sequence.

## Exact checks

The block formulas matched all 699,040 high-high and high-low entries through \(3\le d\le10\). For reproduction, start with \((ij\gg d)\,\&\,1\), and for each bit replace each row containing the bit by its XOR with the row omitting it; then do the same with columns. Direct binary elimination gave:

| \(d\) | Full rank | Low block rank before pivots | High-to-low rank before pivots | High block rank |
|---:|---:|---:|---:|---:|
|3|5|1|2|1|
|4|9|5|3|1|
|5|16|12|5|1|
|6|28|24|9|1|
|7|51|47|17|1|
|8|95|91|33|1|
|9|182|178|65|1|
|10|354|350|129|1|

The rank difference 4 from the low block and the high-to-low counts \(2^{d-3}+1\) in this range are observations, not proven steps. A natural next test is to determine the radical of the low block relative to the explicit derivative \(R\), instead of conflating the unit rank with the full rank.
