# The mod-343 order witness: Collatz packets, Berggren words, and actual Moore returns
2026-12-09. **PROVED:** matching second-layer order defects for two positive Collatz packet orders and two genuine Berggren word orders, with an exact higher-power extension. **FINITE-EXACT with short certificate:** the actual Hoffman–Singleton rooted triangle returns are the fifteen perfect matchings on six leaves and generate \(S_6\); Petersen gives \(C_2\). Neither graph theorem identifies a packet permutation with a Moore automorphism.

Inheritance: [first-order packet obstruction](collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md), [mixed Collatz matchings and Moore incompressibility](collatz_moore_phase_quotient_20261209/README.md), [Moore observers and the literal Berggren ray](moore_packet_voltage_berggren_trefoil_20261209.md), [two Pell clocks and product rectangles](moore_mod49_square_block_trefoil_pell_20261209.md), [unique square-determinant point on the 3:1 rail](trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md), and [ternary Moore covers](nested_bucket_ternary_moore_cover_berggren_20261208.md). The [fixed winding uniqueness](collatz_pell_winding_squareclass_descent_20261209.md) is a different, rational-width test on a different integral rail. The new question is what survives when even the mod-49 readers agree.

## 1. Swapping two positive packet words is first detected mod 343

Use the existing shortcut Collatz packet model at the start of an odd run, \(z=n+1\). For \(s\ge1\), let a packet \((a,b)\) mean \(6\cdot 7^{s-1}a\) odd steps, then \(6\cdot 7^{s-1}b\) even steps. At level \(7^{s+1}\) it is
\[
z\longmapsto z+7^s\big((4a-2b)z+2b\big).
\]
Take \(F=(1,1)\), \(G=(2,5)\). Their reduced first-layer affine fields are \(X(z)=2z+2\) and \(Y(z)=-2z+3\). Their sum gives the previous \(5\cdot7^s\) translation, but the fields do not commute. Write the exact localized affine maps as \(F(z)=az+b,\ G(z)=cz+d\) (here \(a,b,c,d\) are coefficients, not block lengths). Composition is rightmost first. Then
\[
FG(z)-GF(z)=(a-1)d-(c-1)b
          \equiv 3\cdot7^{2s}\pmod {7^{2s+1}}.
\]
Indeed \(2\cdot3-(-2)\cdot2=10\equiv3\bmod7\). This calculation does not require knowledge of either second-layer coefficient; it cancels when subtracting the two orders. For \(s=1\) the two maps mod 343 are \(197z+280\) and \(197z+133\). Both were \(z+35\bmod49\), yet they differ by \(147\bmod343\) for **every** start. Their relative return \(FG(GF)^{-1}\) is a translation fixing every residue mod 49 and cycling the seven last-digit lifts above each of them. This is a comparison of prescribed packet transports, not a claim that both positive parity words can be followed from the same integer.

## 2. The same order defect in the actual ternary tree

Use the Euclid spinor convention of [Pythagorean descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf), with children \(A=(2,-1;1,0), B=(2,1;1,0), C=(1,2;0,1)\). Here \((a,b;c,d)\) lists a two-by-two matrix by rows. The positive \(3:1\) block norm is \(X^2-69h^2=3\), with \(h\) the shorter length. The inherited trefoil-seeded copy of the rail is
\[
v_j=M^jv_0,\quad v_0=(108,13)^T,\quad
M=(7775,64584;936,7775)=(CCCBCAAA)(BCBAAACB)C^4 .
\]
The seed has address \(AAACBCCC\) in time order from \((2,1)\), so \((3,2)\), giving the original \((5,12,13)\) triangle, is its first nonroot ancestor. The spinor triple at the seed is a different primitive triangle. The depth on the periodic ray is \(8+20j\). At \(j=0\) the blocks start at 12 and 51 and end at 63; the fixed \((5,12,13)\) norm-conic winding does not persist along that ray.

Let \(U_s=M^{8\cdot7^{s-1}}\), \(V_s=C^{63\cdot7^{s-1}}\). Both are genuine positive tree words. Their first-layer matrices modulo 7 after stripping \(7^s\) are
\[
K=\begin{pmatrix}0&5\\2&0\end{pmatrix},\quad
L=\begin{pmatrix}0&4\\0&0\end{pmatrix}.
\]
The first follows from \(M^8\bmod49=(1,35;14,1)\), or direct powering; the second uses \(C^m=(1,2m;0,1)\). The exponent 63 instead of 14 keeps \(X\equiv0\bmod3\) at this seed, and both maps preserve \(X\) even and \(h\) odd. Thus the old endpoint formula \(\ell(X,h)=(X+21h-3)/6\) remains an integer **readout** in each order, even off the norm.

The ordered difference factors exactly:
\[
U_sV_s-V_sU_s=(U_s-I)(V_s-I)-(V_s-I)(U_s-I)
 \equiv7^{2s}[K,L]\pmod {7^{2s+1}},
\quad [K,L]=\operatorname{diag}(-8,8).
\]
For \(v\equiv v_0\bmod7\) the difference of endpoint readouts is therefore
\[
\ell(U_sV_s v)-\ell(V_sU_s v)
 \equiv 7^{2s}\frac{-8X+168h}{6}
 \equiv3\cdot7^{2s}\pmod{7^{2s+1}} .
\]
For \(s=1\) the two seed readouts are \(28,224\bmod343\), both \(28\bmod49\). This is exactly the packet order difference of \(147\bmod343\). It is an equality of marked differences, not an equality of geometries or of exact integers. In particular \(V_s\) does not preserve \(X^2-69h^2\), and a word staying entirely in the Pell unit group cannot generate this noncommuting defect: that group is abelian. The free branches of the ternary tree contribute real information absent from the fixed-ratio ray.

## 3. What the Moore observer can see, and what an actual Moore graph does

Fix a low residue \(z_0\bmod7\) and label the next two digits of its 49 lifts \(x,y\) by \(z=z_0+7x+49y\). The **relative** order map from §1 keeps \(x\) fixed and sends \(y\mapsto y+3\). On the earlier rooted Hoffman–Singleton **observer board**, mark the seven gateway positions as \(y=0\) in the seven branches. An active permutation of observer columns fixes the row Gram and moves every marked gateway to \(y=3\). The root's signed row changes in exactly 14 entries, even though both lower layers agree. This is a marked tournament readout, not an automorphism of the underlying Moore graph. Alternatively put the relative shift \(3\) on a cyclic three-step minority matching chart. The reduced marked contacts give seven triangles at zero shift and one actual directed 21-cycle at this shift; the undirected contact cycle is the corresponding degree-two Moore graph. The unmarked tournament need not have changed its total triangle count, as the prior matching theorem shows.

To compare with **actual** higher-degree returns, root Hoffman–Singleton at \(P(0,0)\) in [Hafner's presentation](https://doi.org/10.1023/A:1025136524481): use integer names \(5i+a\) for \(P(i,a)\), \(25+5i+a\) for \(Q(i,a)\). Inside a \(P\) fibre the differences are \(\pm1\), inside a \(Q\) fibre \(\pm2\); the cross-rule is \(P(i,a)\sim Q(j,a+ij)\) over \(\mathbb F_5\). The seven gateways in increasing order are \(1,4,25,30,35,40,45\). Their six leaves each are sorted in increasing order. For ordered distinct branches \(i,j\), \(P_{ij}\) sends each leaf to the unique adjacent one in the other branch. This is the minority matching recovered by the earlier tournament decoder; it is not the complete tournament arrow relation.

Here is the finite certificate: at base branch 0 the images of leaf labels \(0,1,2,3,4,5\) under \(P_{j0}P_{ij}P_{0i}\), with \(1\le i<j\le6\), are

| \(i\backslash j\) | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| 1 | 105432 | 230154 | 354021 | 421503 | 543210 |
| 2 | | 453201 | 240513 | 534120 | 321054 |
| 3 | | | 521430 | 345012 | 104523 |
| 4 | | | | 103254 | 435102 |
| 5 | | | | | 250431 |

For example the base leaf list is \(2,26,31,36,41,46\); loop \(0,1,2,0\) maps it to \(26,2,46,41,36,31\). The table is checked by applying the three edge rules above three times; a compact recipe is to list neighbors of each gateway except 0, sort, and for each image take the unique index in the next list whose vertex is adjacent to the current one.

These are distinct involutions without fixed points, hence exhaust the \((6-1)!!=15\) perfect matchings of six labels. The three with any one common pair multiply to the transposition of that pair: on the other four labels the three double transpositions multiply to the identity. So based loops generate all \(S_6\). In fact two different triangle returns commute exactly when they share a pair (six of the other fourteen returns). If they share none, the union of their two matchings is an alternating six-cycle; their product consists of two three-cycles, and their commutator is its nonidentity square. Hence 60 of the 105 unordered pairs are noncommuting. For instance \(105432\) and \(230154\) give such a pair. In Petersen there are only three branches and two leaves per branch; the unique based triangle return is the transposition (girth five precludes a fixed point), so all returns there lie in \(C_2\). For the pentagon there is one leaf per branch and this same rooted-leaf transport is trivial. Thus the exact rooted hierarchy is \(1,C_2,S_6\), not a scalar clock at every Moore degree. The Collatz/Berggren agreement illustrates a next-layer order witness; genuine Hoffman–Singleton returns have their own nonabelian order witness of order 3, not order 7.

## 4. A size obstruction for carrying the full Pell phase and all higher digits at once

The norm clock at level \(7^{k+1}\) has exact period \(8\cdot7^k\) for \(k\ge1\). Extending the known dimension-three case, its minimum dimension as an affine permutation over \(\mathbb F_7\) is \(7^{k-1}+2\). For the lower bound homogenize an affine map of dimension \(d\) to a matrix of size \(d+1\). An order divisible by 8 requires a semisimple eigenvalue of order divisible by 8, hence an irreducible primary block of degree at least two over \(\mathbb F_7\). The order \(7^k\) requires a Jordan block of size at least \(7^{k-1}+1\). If the two requirements occur in distinct primaries their dimensions add; in the same primary its conjugates force twice the latter size. Either gives \(d+1\ge7^{k-1}+3\). Attainment: take the order-eight plane over \(\mathbb F_{49}\) and a separate affine unipotent of dimension \(7^{k-1}\), obtained by restricting a single homogeneous Jordan block of size \(7^{k-1}+1\) to invariant last coordinate 1. The product of the two maps has the desired order. Thus the \(56\) clock needs dimension 3 but its \(392\)-phase refinement needs dimension 9 if one insists on a single affine \(\mathbb F_7\) board. The mixed-characteristic arithmetic description does not need that affine dimension.
