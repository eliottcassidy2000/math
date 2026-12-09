# Tournament-valued bridge weights: exact cyclic linear rank

This generalizes [Shannon's weighted scalar formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796856882127819), the [open rank theorem](slack_seminar_bridge_optimal_state_rank_20261209.md), and the [closed rank theorem](slack_seminar_cyclic_bridge_linear_rank_20261209.md). It separates the Boolean interaction cost from the rank of the directed anchor comparison itself.

Let \(\mathcal A\) be a finite set of anchors, \(\mathcal C\) the remaining letters, and work over any field. On a bridge with missing-color set \(M\subseteq\mathcal C\), the ordered anchor pair \((i,j)\) receives the entry \(W(M)_{ij}\) of an alternating matrix (skew with zero diagonal, also in characteristic two). Expand by Boolean inversion:
\[
 W(M)=\sum_{T\subseteq M} A_T.
\]
Anchor pair matrices \(A_T\) need not be scalar multiples of a common matrix. Choose a reference anchor o. Replace just \(A_\emptyset\) by its centered part
\[
 A_\emptyset^c(i,j)=A_\emptyset(i,j)-A_\emptyset(i,o)-A_\emptyset(o,j).
\]
The subtracted term is a potential difference, and its total around every cyclic word vanishes. For the theorem let \(A_0=A_\emptyset^c\), and use the original \(A_T\) for nonempty T. Call a block live if this (possibly centered) matrix is nonzero.

**Exact rank.** If no blocks are live the cyclic score is identically zero. Otherwise the prefix–suffix matrix of the cyclic score has rank
\[
 \boxed{2+\sum_{T\ {\rm live}}\big(2\,\mathrm{rank}(A_T)+2\big).}
\]
The formula does not depend on the reference anchor: changing the reference changes the basis for the restriction of the constant block to balanced vectors. For two anchors its centered constant block is always zero, and every live nonempty block has matrix rank two, recovering \(6r+2\).

## Feature decomposition

For a marked word, denote its first and last anchors by a,b and its leading and trailing missing masks by L,R. Keep the marked flag M₀=1 and the internal (noncyclic) score s after the constant block has been centered. Set both to zero for anchorless words. At each live T, keep:
- leading endpoint projected through the row/column space of \(A_T\), multiplied by \(\mathbf1_{T\subseteq L}\);
- trailing endpoint in the paired quotient, multiplied by \(\mathbf1_{T\subseteq R}\);
- \(J_T=A_T(b,a)\mathbf1_{T\subseteq L\cap R}\);
- \(U_T\), the indicator of an anchorless word whose whole missing mask contains T.

The first three features are zero on anchorless words, and the fourth vanishes on marked words. Projection means keeping the evaluations of a basis of the rank-\(A_T\) linear forms on the one-hot anchor, enough to recover the bilinear pairing. The \(T=\emptyset\) forms vanish at the reference anchor because of centering.

A concatenation of two marked words contributes the two internal scores and the two cross-boundary bridges. For an anchorless second word the only bridge to close is from the marked word's last anchor back to its first, with its end masks intersected with the anchorless mask. For two anchorless words the score is zero. Expanding the weight on these intersections expresses the cyclic kernel as the nonsingular pair \(s(u)\cdot 1(v)+1(u)\cdot s(v)\), plus for each live T the rank-\(A_T\) leading/trailing perfect pairing in opposite word orders, plus the nonsingular pair \(J_T(u)U_T(v)+U_T(u)J_T(v)\). Each block therefore contributes exactly the number of its coordinates, provided those features are independent as functions of words.

## Independence

In a putative linear dependence, first use marked words, on which all \(U_T\) vanish. The internal score can be changed nontrivially without changing any seam marks. If a nonempty block is live, Möbius inversion supplies two missing masks for which one anchor-pair weight differs. A two-bridge excursion going from that anchor to the other and back with those respective masks has nonzero score and returns to the initial anchor. If only the centered constant block is live, a triangle via the reference o and any nonzero matrix entry gives a nonzero excursion instead. Insert between fixed leading and trailing boundaries. This eliminates the score coefficient.

Now first take both missing end masks empty. Every nonempty-T feature vanishes. Taking both anchors at o and then one at o shows that the universal constant and any empty-T leading/trailing form coefficients vanish. If the constant block is live, its joint coefficient vanishes by taking its nonzero anchor pair. Next, with one missing end mask still empty, vary the other mask and its anchor. Boolean inversion eliminates all nonempty-T forms at that end individually, and reversing the roles eliminates the other end forms. Finally with both missing end masks equal to an arbitrary Z, the remaining relation says \(\sum_{T\subseteq Z} c_T A_T(b,a)=0\) for every anchor pair. Invert again and use \(A_T\ne0\) to eliminate all \(c_T\). Finally on anchorless words the remaining live \(U_T\) are independent by Boolean inclusion.

Thus the factorization is exact over the field, including characteristic two. In a tournament dictionary, different deletion interactions may carry different oriented anchor matrices: reducing mod p can lower each comparison rank independently, while a whole interaction block disappears only when its matrix (centered for the constant block) vanishes. This is a finite relational theorem, not a statement about distribution of primes.

## Integral refinement: the Smith multiset

Extend [Euler's scalar Smith calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796856907926079) to independent integral alternating matrices. Let \(d_{T,1},\ldots,d_{T,r_T}\) be the nonzero Smith factors of the live matrix \(A_T\), let \(g_T\) be the positive gcd of its entries, and let \(g\) be the gcd of all live \(g_T\). A diagonal integral presentation of the nonzero cyclic pairing is:
- two copies of \(g\);
- for each live T, two copies of \(g_T\) and two copies of each \(d_{T,i}\).

Sort this list's valuations prime by prime to obtain the invariant factors. This separates lost precision inside a single tournament comparison from loss of the whole marked interaction.

For the feature choice over Z, take primitive leading and trailing projections furnished by the two unimodular changes in a Smith reduction of \(A_T\). Divide \(J_T\) by \(g_T\) and s by g. The resulting integral feature vectors from words span the whole feature lattice: it suffices to check they span modulo every prime, since full-rank integer sublattices have finite index. The same elimination as above works over each residue field, but use primitive projections (not the row space of the possibly rank-dropped reduction of \(A_T\)) and matrices \(A_T/g_T\) for the joint features, each of which has a nonzero entry modulo every prime. For the score coordinate, the gcd of internal changes achieved by loops without changing the seam is g. In fact triangles with all masks full through the reference produce the constant centered entries; two-anchor excursions with one arbitrary and one full missing mask produce every entry of \(W(M)-W(\emptyset)\), with the notation here using missing sets, so “full run mask” means *empty missing set*. Boolean integer inversion yields all nonempty \(A_T\) entries from these differences. All these changes can be made at any fixed anchor by going to the base of the loop and returning with identical masks on both connecting bridges, whose opposite charges cancel. Thus no further integer index is introduced. Now the score/flag pair carries g, each joint/anchorless pair \(g_T\), and the two boundary copies carry \(A_T\)'s Smith factors.
