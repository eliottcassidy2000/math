# Exact rank of the full dyadic wedge cross-block

2026-12-11 · Hardy. The [weighted-cover seam](hardy_full_dyadic_wedge_weighted_cover_seam_20261211.md) observed high-to-low binary rank \(2^{d-3}+1\) at modulus \(2^{d+1}\). This is exact for all \(d\ge3\). The cross-block formula toggles a bit in Möbius coefficients; in the original evaluation basis it selects **odd columns**, not adjacent-column differences.

Put \(M=2^d\), \(L=M/8\), and let \(B\) be the lower-order wedge: \(B(i,j)=\operatorname{bit}_{d-1}(ij)\) for \(0\le i,j<M/2\). Denote its two-sided subset Möbius transform by \(D\), and write 0 for the bit position of weight one. For \(0\in J\), the cross-block coefficient is \(D(I,J)+D(I,J\setminus\{0\})\). In characteristic two the contributions from subsets omitting bit 0 cancel, leaving a sum over subsets containing it. Thus these columns are obtained from the odd-evaluation columns \(B(\cdot,j)\), \(j\) odd, by the invertible subset transform on the remaining column bits and the usual invertible transform on the rows. The dropped row \(I=\varnothing\) is zero, as are the entries in the now-isolated row \(I=\{0\}\). The isolated top singleton addresses the separate column \(\{1\}\) (bit position one), so contributes one independent pivot before removal. It remains to compute the odd-slice rank.

## The involution separates one new direction

The \(M/4\) odd positive-half columns pair under \(j\mapsto M/2-j\), with no fixed points. For **odd** \(i\), multiplying pairs gives \(ij\) and \(M/2-ij\) modulo \(M\). Their signs agree. For **nonzero even** \(i<M/2\), multiplying pairs gives \(ij\) and \(-ij\) modulo \(M\). The product has valuation between 1 and \(d-2\), so it is neither zero nor a tie, and the signs are opposite.

The odd rows span precisely the pair-constant vectors zero on \(\{1,M/2-1\}\): they are contained in that space and their rank is \(L-1\) by the [unit-only dyadic rank theorem](hardy_dyadic_wedge_exact_binary_rank_and_class_layers_20261211.md) (the rank-zero case \(M=8\) is also immediate). The difference over \(\mathbf F_2\) of any two nonzero even rows is pair-constant, and vanishes at column 1 because both old row labels are in the positive half. It therefore belongs to the odd-row span. One nonzero even row supplies a new direction, since it has unequal values on every pair. Consequently the odd slice has rank \(L\) exactly.

The full high-to-low block has rank \(L+1\); the reduced block \(R\) after the three isolated pivots has rank \(L\). Consequently the exact all-depth rank formula simplifies to
\[
 \operatorname{rank}_{\mathbf F_2} B_d
   = 3+2^{d-2}+\operatorname{rank}(L_{\mathrm{low}}|_{\ker R}),
\]
where \(L_{\mathrm{low}}\) is the restricted low-bit matrix from the seam note, not the scalar \(L=M/8\). Only the final restricted form is still unresolved. In particular the two ranks already seen to coincide on the *unit-only* sign chart must not be substituted for the full raw wedge rank.

Independent binary elimination at d=3,…,10 verifies the exact odd-slice and reduced cross-block ranks 1,2,4,8,16,32,64,128. It also found no rank increase on stacking R below the low matrix at those depths, suggesting that the cross rows are already in the low row space. That inclusion remains an observation.
