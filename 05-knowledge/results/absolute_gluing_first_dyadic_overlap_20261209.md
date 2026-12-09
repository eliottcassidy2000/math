# Recover the comparison object from the overlap: a forced dyadic test

**PROVED.** For the elliptic quarter-trace example, the gluing specifies a conductor square, exactly two compatible lattice classes, and a comparison algebra strictly smaller than the intersection of their endomorphism rings. The reductions at *both* lattice classes still miss one mixed direction. The correctly normalized trace pairing recovers it. A universal finite equalizer also computes the least lattice modification needed for any finite family of integral branch maps. These are local statements; transition maps across arithmetic places are not constructed here.

Start with [the quarter traces and tiling matrices](absolute_quarter_traces_tiling_edge_composition_20261209.md). Neighboring mechanisms: [opposite-edge clutch, THM-2756](../../01-canon/theorems/THM-2756-opposite-edge-projectors-parity-cancellation-and-integral-clutch.md), [visible/hidden CM gluing, THM-4241](../../01-canon/theorems/THM-4241-w0-hidden-cm-saturation-and-visible-hidden-index-four-gluing.md), [Paley lattice paths](paley_history_polynomials_20261130/GLUING.md), [the golden cyclotomic conductor return](golden_quintic_ramified_transport_20261209/README.md), [prime hexagon and integral dual](prime_hexagon_duality_square_twin_wheel_20261208.md), and [the mixed Kummer overlap](absolute_shtuka_kummer_torsor_overlap_20261209.md). The structural background is conductor squares ([Stacks, 0E25](https://stacks.math.columbia.edu/tag/0E25)) and the lattice tree for rank-two orders ([Voight, chapter 23](https://jvoight.github.io/quat-book.pdf#page=386)); the calculations below do not require their general classifications.

## 1. The seam determines the actual elliptic lattice

Let \(L=T_2(E)\) for \(E:y^2=x^3-x\) over \(\mathbb F_3\), with \(\pi\) its 3-Frobenius and \(I\) the geometric order-four endomorphism from the previous note. Put \(J=I^{-1}\pi\), so
\[
 I^2=-1,\quad J^2=-3,\quad IJ=-JI,\quad \pi=IJ .
\]
Modulo 2, \(\pi\) is the identity (all of \(E[2]\) is rational) and \(I\) is a nontrivial involution, so \(J\bmod2\) is also nontrivial. Choose \(v\) outside its fixed line mod 2; \(v,Jv\) is a basis of \(L\).

Write \(K=\mathbb Q_2(s)\), \(s^2=-3\), \(O=\mathbb Z_2[(1+s)/2]\), the unramified quadratic integer ring; put \(R=\mathbb Z_2[s]=\mathbb Z_2+2O\). The chosen cyclic vector identifies \(L\) with \(R\) and \(J\) with multiplication by \(s\). Now base change to \(O\), where the two eigencoordinates are evaluation at \(s,-s\). The lattice is exactly
\[
 R\otimes_{\mathbb Z_2}O=
 \{(x,y)\in O^2:x=y\bmod2\}=O\times_{O/2}O.
\]
Indeed evaluation sends \(a+bJ\) to \((a+bs,a-bs)\); its inverse computes \(a=(x+y)/2,b=(x-y)/(2s)\). Thus the diagonal residue is not a guess made after looking at the two eigenlines. It is the entire necessary and sufficient integral interface for those two eigenlines with these marks. Descent uses coefficient conjugation and exchanges the branches; its fixed tuples are \((x,\bar x)\) with \(x\bmod2\in\mathbb F_2\), which give exactly \(R\), not \(O\).

The branch swap is forced up to a marked change of generator. In the \(R\)-frame, anticommutation makes \(I(x)=b\bar x\), where \(b=I(1)\in R^\times\), and \(b\bar b=-1\). Conversely this formula supplies the integral swap. Such units exist: \(b=2\sqrt{-7}+3s\) has norm \(-1\), and \(\sqrt{-7}\in\mathbb Z_2\) since \(-7=1\bmod8\). Any two choices \(b,b'\) have ratio \(q=b'/b\) of norm one. Write \(q=u/\bar u\) with \(u=1+q\) if \(q\ne-1\), and \(u=s\) if \(q=-1\). Rescale by a rational power of 2 to make \(u\in O^\times\); since \(q\equiv1\bmod2O\), the reduction of \(u\) is fixed by conjugation, so \(u\in R^\times\). Multiplication by \(u\) now identifies the two swaps while commuting with \(J\). After base change the action is \((x,y)\mapsto(by,\bar b x)\), and both coefficients reduce to 1. The common residue gluing therefore also enforces integrality of the branch exchange. This is uniqueness up to marked isomorphism, not uniqueness of a basis.

## 2. The overlap forces exactly two lattice vertices, but not every map between them

Classify all \(\mathbb Z_2\)-lattices in the given rational \(K\) stable under \(I,J\), up to \(\mathbb Q_2^\times\) homothety. Normalize so \(OM=O\) by scaling with a rational power of 2. Then \(M\subset O\) contains a unit; multiplying that unit by \(2O\subset R\) gives \(2O\subset M\). If \(M\ne O\), its image in \(O/2\) is a line over \(\mathbb F_2\). The swap \(I\) acts on this quotient by field conjugation, which fixes only the \(\mathbb F_2\) line among the three lines. This leaves precisely \(O\) and \(R\). They are adjacent, \([O:R]=2\). Both carry the same rational operators and all the same rational word traces. At \(R\), \(J\bmod2\) is nontrivial and \(\pi\bmod2\) is the identity. At \(O\), \(J\bmod2\) is scalar and \(\pi\bmod2\) is not the identity, because \(I\) is conjugation there. The actual E[2] comparison selects \(R\) without a choice of coordinates.

Here is a further layer that the two-vertex picture does not capture. In \(\operatorname{End}_{\mathbb Q_2}(K)\) let
\[
 \mathcal A=\mathbb Z_2[1,I,J,IJ]\subset\operatorname{End}_{\mathbb Z_2}(R).
\]
The four displayed elements form a basis: their ordinary trace Gram matrix is diagonal \((2,-2,-6,-6)\), by the anticommutation relations. The ordinary trace pairing on the full matrix lattice is unimodular (matrix units pair with their transposes). Thus the Gram determinant gives index \(4\) for \(\mathcal A\) in \(\operatorname{End}(R)\). Its image mod 2 in \(\operatorname{End}(R/2R)\) is precisely the two-dimensional algebra generated by the nontrivial unipotent \(J\), since \(I=J\) and \(IJ=1\) on that residue. This residue algebra has inverse image of index 4 as well, so
\[
 \mathcal A=\{B\in\operatorname{End}(R):\bar B\in\mathbb F_2[J\bmod2]\}.
\]
The intersection of \(\operatorname{End}(R)\) and \(\operatorname{End}(O)\) only asks that \(\bar B\) stabilize the line \(2O/2R\), of dimension one in \(R/2R\). That is index 2 in \(\operatorname{End}(R)\). In a basis adapted to the line, \(\mathcal A\) imposes one additional equality: the two residue diagonal entries must agree. So the actual comparison algebra is index 2 inside the algebra that merely preserves the lattice edge. The endpoints and the map identifying their graded readings have different jobs.

There is still a mixed direction. **Abstract** reduction \(\mathcal A/2\mathcal A\) is four-dimensional:
\[
 \mathcal A/2\mathcal A=\mathbb F_2[\epsilon,\eta]/(\epsilon^2,\eta^2),
 \qquad \epsilon=J-1,\quad \eta=I-1 .
\]
The map to \(\operatorname{End}(R/2R)\) has kernel \((\epsilon+\eta)\); the map to \(\operatorname{End}(O/2O)\) has kernel \((\epsilon)\). Their intersection is the line \(\mathbb F_2\epsilon\eta\). On either endpoint, the product thus vanishes to first residue order, yet it is nonzero in the abstract special fiber. It is detected at the next dyadic order on the original frame: \(\det((J-1)(I-1))=4\cdot2=8\), while any 2-by-2 matrix divisible by 4 has determinant divisible by 16.

There is a more economical detection **intrinsic to the comparison algebra**. With \(\tau=\tfrac12\operatorname{tr}\), the Gram matrix of \(\tau(AB)\) on \(\mathcal A\) is \(\operatorname{diag}(1,-1,-3,-3)\), a unimodular form over \(\mathbb Z_2\). In particular
\[
 \tau((J-1)(I-1))=1.
\]
Dividing the trace by 2 before reduction is legitimate on this integral algebra; ordinary matrix trace after reduction loses everything here. The single mixed read restores exactly the line the two endpoint images lose. This gives a local model of the earlier rule "read the seam only when the path reuses it": after identifying both endpoints, one mixed quotient direction remains, and the normalized trace detects it.

## 3. General assembly and exact finite repair

Let \(D\) be a DVR with uniformizer \(\varpi\), \(C=D/\varpi^a\), and \(M_+,M_-\) free rank \(r\) over \(D\). A marked seam is an isomorphism \(\theta:\overline M_+\to\overline M_-\) of \(C\)-modules. Its lattice in the two normalized branches is *forced*:
\[
 G_\theta=\{(x,y):\theta(\bar x)=\bar y\}.
\]
Its quotient in \(M_+\oplus M_-\) has \(D\)-length \(ar\). In this free case \(\theta\) lifts to an invertible \(D\)-matrix, so change of branch coordinates identifies \(G_\theta\) with \((D\times_C D)^r\); there is no hidden existence step. A pair of branch maps \(f_+,f_-\) descends from this seam to a seam \(\psi\) exactly when \(\psi\bar f_+=\bar f_-\theta\). Necessity follows by testing every first residue, and sufficiency is substitution. Products commute with this gluing because the shared middle interface is the same map on both routes. A branch exchange also fits: take its map on the two-copy direct sum and ask that it carry the source seam graph to the target seam graph.

If a family of integral branch operators fails this compatibility, there is a canonical repair *inside the given frame*. In the module \(H=\overline M_+\oplus\overline M_-\) let \(W_0=\Gamma_\theta\), and put
\[
 W_{k+1}=W_0\cap\bigcap_f \bar f^{-1}(W_k).
\]
Inductively \(W_k\) consists of the vectors in the seam whose image under every word of length at most \(k\) is still in the seam. This decreasing chain stabilizes by step \(ar\), since \(W_0\) has length \(ar\), a strict step loses at least one, and an equality propagates. The inverse image of \(W_\infty\) is the **largest** sublattice of \(G_\theta\) preserved by all the operators. Its modification length is exactly \(\operatorname{length}(W_0/W_\infty)\); any stable sublattice inside the specified seam pays at least this. For one branchwise operator the cost of imposing just its first compatibility is the length of the image of \(\theta\bar f_+-\bar f_-\theta\). The iteration handles the new mismatches that become visible only after composition. This is a module repair, not an assertion that a repaired lattice remains free of the same rank as a module over the conductor ring.

The length cap is sharp already at \(a=1\). Use the identity seam on two copies of \(k^r\), and one pair \(S,S+e_r e_1^\top\) of integral lifts, where \(S(x_1,\dots,x_r)=(x_2,\dots,x_r,0)\). Step one forces \(x_1=0\); for such vectors the two outputs coincide and are \(Sx\). By induction step \(j\le r\) forces the first \(j\) coordinates to vanish. Thus all tests through length \(r-1\) miss one direction, and the \(r\)-th actually reads it. In contrast, even all separate trace powers can miss a seam: use identity on one branch and a nonidentity unipotent Jordan block on the other. Their characteristic polynomials and power traces agree, but at a place where the block is nontrivial mod \(\varpi\) no invertible residue seam intertwines it with identity.

## 4. What to ask for in the larger construction

Use a seam as *input*, not as an after-the-fact equation between two scalar answers. On this test the order is: common residue identification \(\to\) lattice \(\to\) allowed maps and their compositions \(\to\) normalized trace pairing. Starting from endpoint traces or even the graph of stable lattices does not reverse those arrows. Starting with the seam and the marked operators instead leaves no freedom in the local comparison algebra or the minimum repair. For the larger arithmetic object the missing input is a geometrically specified seam between local coefficient charts, with algebraic composition and its integral pairing. Once one has that, the equalizer supplies an exact target for a height comparison (it determines the length paid, not a bound for obtaining the global maps or their norms). The two-step 9/4 determinant-line read remains the same on both lattices; the seam explains which arithmetic maps and reductions actually produce it.
