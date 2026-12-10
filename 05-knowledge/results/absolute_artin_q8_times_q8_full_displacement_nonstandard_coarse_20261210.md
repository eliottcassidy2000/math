# A nonstandard coarse chart makes Q₈×Q₈ reach its full displacement budget

December 10, 2026. The [standard coarse chart](absolute_artin_q8_times_q8_split_detector_displacement_ceiling_20261210.md) has exact displacement ceiling six at sharp rank 27, even allowing arbitrary negative lattices. The ceiling is not intrinsic: changing only the *positive* integral lattice attains the central profile \((4,4,8)\) at \((z_1,z_2,z_1z_2)\), with the two negative sectors integrally split. Eight is the absolute upper bound at rank 27, since the saturated elementary fixed sector has rank at least 19.

## A coarse graph with no one-row bottleneck

Let \(G/\Phi=\mathbf F_2^4\), ordered by \(i_1,j_1,i_2,j_2\). Index its nonzero characters by the binary masks \(1,\ldots,15\). Take the rational coarse space with four trivial coordinates \(a=(a_1,\ldots,a_4)\) and one sign coordinate \(x_\chi\) for each character. Define the integral lattice \(E_0\) by
\[
  a\bmod2=\sum_{\chi\ne0} x_\chi u_\chi,\qquad
  \mathrm{aug}(a,x)=\sum_i a_i ,
\]
using the following column masks \(u_\chi\) (low bit is row one):
\[
 (11,2,1,14,4,11,4,11,8,8,8,11,4,4,8).
\]
Each \(u_\chi\) has odd weight and \(\chi\cdot u_\chi=1\). The lattice is stable (sign changes are even), and every proper subgroup has a frame: choose a nonzero character killing its image, take its \(x_\chi=1\) only, and make the integer trivial coordinates match \(u_\chi\) with sum one. The fixed action differences mod 2 land in the discrepancy copy of \(\mathbf F_2^4\), represented by doubled coordinates in the ambient split lattice. The matrix of the four generator differences of a residue is exactly
\[
                         D(x)=\sum_\chi x_\chi u_\chi\chi^{\mathsf T}.
\]
Its trace is the augmentation mod 2, because \(\chi\cdot u_\chi=1\) and all \(u_\chi\) have odd weight. Thus the coarse extension is nonsplit by itself. Unlike the first-nonzero chart, \(D\) is not triangular in the generator order.

## Embed the full two-factor detector

Take one copy of the Hurwitz quaternion lattice for each \(Q_8\) factor, using the other factor trivially; write their sum as \(L\). The common fixed space of each binary detector has basis \(a'=1+i,b'=1+j\), and two representatives of a complementary source space are \(1,h=(1+i+j+ij)/2\). Modulo 2 the maps \(i-1,j-1\) on these sources have columns respectively \((a',b')\) and \((b',a'+b')\); they kill the fixed space.

Send the two detector fixed vectors of each factor to its two coarse discrepancy coordinates **in reverse order**. Then the prescribed coarse action difference matrices for the four source vectors (two for each factor) have zero trace: in each factor the two \(2\times2\) matrices have column masks \((2,1)\) and \((1,3)\). They are in the image of \(D\), certified by the following bitmasks of sign-coordinate selections, with bit \(\chi-1\) for character \(\chi\):
\[
                    (1541,\ 6,\ 21520,\ 10064).
\]
For reproducibility, pack a \(4\times4\) binary matrix column by column into a 16-bit word. For each displayed mask \(b\), XOR the words \(\sum_{j:\chi_j=1}(u_\chi\ll4j)\) over characters with \(b_{\chi-1}=1\), where columns are indexed from zero. The results are \(18,49,18432,50176\), respectively. These are the two desired matrices in the first block and then the second block.

Choose each source lift with those sign coordinates and coarse trivial coordinates of augmentation exactly zero: the parity of that augmentation is the trace, which is zero, and one may then adjust by an even integer. Together with the four discrepancy vectors these lifts give a \(G\)-equivariant injection \(L/2L\to E_0/2E_0\) with augmentation zero. Injectivity on sources modulo discrepancy follows because a nonzero source combination has a nonzero action difference in at least one quaternion factor. Injectivity on the fixed sector holds by construction.

## The full graph reads both centers, while every diagonal charge cancels

Adjoin the halves of the graph pairs for a basis of \(L/2L\) inside \(E_0\oplus L\). The rank remains 27, the augmentation is integral, and every proper subgroup retains its frame inside \(E_0\). The center \(z_1z_2\) is \(-1\) on the entire detector and \(+1\) on \(E_0\); it moves all eight half-directions independently since the graph contains no pure-detector relation. Each \(z_i\) only moves its four directions, giving the profile above and faithfulness on \(\Phi=C\).

Any fixed residual frame must have an unglued representative \((e,l)\), since \(z_1z_2\) reads all the half-directions. Then each coarse action difference must equal the graph image of the corresponding detector difference. On every detector input the sum of the prescribed diagonal entries is zero: the four source matrices were individually traceless and sink differences vanish. Consequently \(\mathrm{aug}(e)\equiv0\), contradicting a frame.

The standard chart's row budget was a real geometric restriction, not a universal lattice bound. At the same rational rank the four diagonal equations can cancel without requiring any extra trivial directions. This is a finite Artin result only.

## All three central involutions can individually attain eight

The same positive parity chart realizes the permuted profile \((8,4,4)\) by using one pure rank-four Hurwitz sector on the first factor and one mixed rank-four square sector. Exchanging factors gives \((4,8,4)\). Together with the pure construction, this shows that **any specified nonidentity central element can attain the absolute maximum eight**, although these are different detector choices.

Here is a replay certificate for the mixed case. In the original generator masks \(i_1,j_1,i_2,j_2\), the isotropic symplectic basis \((a_1,b_1,a_2,b_2)\) for the square detector's central product is \((5,6,11,15)\). Each mask involves both quaternion factors, hence squares to the trivial sign in the quotient; the commutator form pairs \(a_j,b_j\) and no cross axes. Use the parity lattice for the two square coordinates, whose sources are the singleton vertices and sinks the empty and full vertices. Order the total sink basis as (mixed empty, mixed full, pure \(1+i\), pure \(1+j\)). Map them to the coarse discrepancy vectors with masks \((3,4,1,11)\), a binary basis.

For the two mixed sources and then the two pure sources, the untransformed sink-mask columns at the four original generators are
\[
 (2,3,2,3),\quad(3,1,1,2),\quad(4,8,0,0),\quad(8,12,0,0).
\]
The mixed rows follow by expanding the original axes in the stated symplectic basis and applying the translation/sign arrows of the square. Transforming by the displayed sink map yields packed words \(29812,17207,177,171\), all traceless. With the **same** \(u_\chi\) table as above, exact character-selection masks \((6768,26465,1286,1283)\) give these words. This embeds the entire mixed plus pure residue by the same augmentation-zero lift. The first center is negative on both sectors, the second on just the mixed one, and the product on just the pure one. The gluing and nonsplitting proof therefore applies verbatim.
