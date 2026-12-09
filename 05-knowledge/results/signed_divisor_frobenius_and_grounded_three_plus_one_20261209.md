# A signed 3+1 determinant and a constant-field divisor effect

The 3+1 graph can remember a parent and three children, or look the same by Euler characteristic while forgetting how the parent connects. The signed version detects this ambiguity over \(\mathbb Q\) but may still leave integral 2-torsion. The divisor sign reversal has a distinct, computable source: the degree-parity character of a function field is constant-field Frobenius, not a nontrivial geometric quadratic character. This continues the [marked tournament correspondence](tournament_f1_correspondence_surface_20261209.md), [guarded parity register](guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md), [divisor mean and sign distinction](catalan_elliptic_20260921_statistics.md), and [absolute four-point height test](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md). [Replay](../../04-computation/divisor_sign_grounded_three_plus_one_replay_20261209.js).

## 1. One fewer edge does not distinguish a tree from a disconnected cycle

For a simple undirected graph on \(v\) vertices and \(v-1\) edges with \(c\) components, \(\beta_1=c-1\). Hence every missing component bridge is compensated in the Euler count by one extra independent loop. Precisely \(c-1\) edge replacements are necessary and sufficient to turn the graph into a tree if all bridges are available: remove \(c-1\) non-tree edges to leave spanning trees of the components, then attach those \(c-1\) components to each other. A fixed marked root makes the orientations of all parent–child edges canonical after this repair. On four vertices a three-child star and an isolated parent plus a triangle agree in \(v\) and \(e\) but differ in every such transport test.

For signed or unsigned adjacency, keep both endpoints of a binary table entry. Give each undirected contact a sign \(h_e\in\{\pm1\}\), a comparison for transporting one line across that contact. It is a deliberately marked transport, not the antisymmetric orientation of a tournament arrow. Use incidence columns \({\bf e}_u-h_e{\bf e}_v\), and delete the row of the parent \(r\), giving \(B_r\). Over \(\mathbb R\), \(L_r=B_r W B_r^\top\) is positive semidefinite when \(W\) is diagonal with nonnegative entries. No negative weight is inserted into a positive norm.

By Cauchy–Binet, \(\det L_r\) is the sum over spanning configurations with \(v-1\) chosen edges. Nonzero terms have a tree in the component containing \(r\) and a unicyclic component everywhere else. To see this, rows and columns split by component: the rooted component has one fewer row than vertices, and every other component has as many rows as vertices. Their edge counts must equal their row counts, or the determinant vanishes. Leaf elimination then leaves determinant \(\pm1\) in the rooted tree and \(\pm(1-h(C))\) in each remaining cycle, where \(h(C)=\prod_{e\in C}h_e\). Thus every extra component is admitted exactly when its cycle carries negative holonomy, with weight 4 per such component. This is the grounded sign case of the [Forman–Kenyon bundle matrix-tree mechanism](https://arxiv.org/abs/1001.4028).

In the \(3+1\) example, give each triangle edge weight 1 and add a prospective parent bridge of weight \(t\). The positive triangle yields \(\det L_r=3t\); the negative triangle yields \(\det L_r=4+3t\). The three tree terms are common; the difference is the isolated parent with one negative circuit. For a general binary candidate-support matrix, let \(L_0+tL_1\) be the grounded Laplacian pencil. The first power of \(t\) that can have positive determinant coefficient is
\[
 b=\dim\ker L_0
   =\#\{\text{balanced components not containing the parent}\}.
\]
Here “balanced” means all cycle holonomies are \(+1\), so one nonzero parallel section exists on that component. If the proposed edges kill the kernel, the order is **exactly** \(b\), and the leading coefficient is
\[
 \operatorname{pdet}(L_0)\,
 \det\bigl(P_{\ker L_0}L_1|_{\ker L_0}\bigr).
\]
Proof: split orthogonally into the invertible block and its kernel and take a Schur complement; the kernel block begins with \(t\) times the stated restriction, while the feedback term starts in \(t^2\). If some kernel survives both PSDs the polynomial is identically zero. In the unsigned case this recovers the first bridge cost \(c-1\); the coefficient also equals the product of the component tree counts and the tree count of the multigraph of possible bridges between components, by contracting the components in the minimal tree terms. This is a finite determinant budget, not a global height inequality.

## 2. The 64-tiling metagraph supplies an actual counterfeit

Use the old fixed-spine order-five chart and its ten merged nodes, with labels the minimum upper-triangle encoding under relabeling and converse. Put a binary edge between distinct nodes when there is a one-bit flip between their tilings. The nodes \(0,2,8\) form a triangle, with witness flips \(63\leftrightarrow31,\ 63\leftrightarrow47,\ 31\leftrightarrow15\), respectively. Node \(200\) has no edges to those three, and can be the isolated parent. This gives an actual \(3+1\) induced subgraph after discarding self-loops.

On the original cube every one-bit flip changes parity; transporting the sign \(-1\) on every flip is the coboundary of \(x\mapsto(-1)^{|x|}\), so every genuinely closed loop has sign \(+1\). The merged triangle has product \(-1\) only because the two presentations 47 and 15 of node 8 have opposite parity. It cannot lift to a closed length-three walk. Keep the pair (node, bit parity) and there are exactly **16 nonempty states**, all supporting the parity gauge again. This is the minimal refinement for retaining the two named readings, not a claim that 16 states determine all flip probabilities (the earlier full dynamics needed 40).

The integral signature of the counterfeit is particularly simple. For the negative triangle and isolated marked parent, the reduced incidence is square with Smith factors \(1,1,2\), so it is invertible over \(\mathbb Q\) but contributes \(\mathbb Z/2\) to the integral cokernel. The grounded norm determinant is then 4. More generally leaf elimination reduces a unicyclic line-transport complex over an integral ring to the single scalar \(1-h\), with \(h\) the cycle holonomy; this gives an elementary local determinant line model. For \(h=-1\), the finite-adic defect lies exactly at 2. A real positive norm need not detect that it has used a nonunit to eliminate a component. On a general graph one may gauge all spanning-tree transports to 1; each residual chord becomes a row \(1-h_j\). This is the integral distinction between an actual bridge and orientation lost down a quotient.

## 3. Specify the sign, the weight and the cutoff

The reported 28.45% and 65% motivate the comparison. I did not find their exact sampling normalization in the preceding notes. The following controlled model proves the qualitative reversal and shows explicitly how the numerical answers depend on the cutoff; it does not attribute these new constants to the reported experiment.

For a proper split \(N=dm\), take weight \(|d|\), include the unit divisor, require \(m\ne1\), and use the sign \(\epsilon=1-2\mathbf1[d,m\text{ both negative}]\) of the quadratic-reciprocity interchange. This is **only** the interchange factor, not evaluation of a Jacobi symbol at possibly noncoprime operands. Over \(\mathbb Z\) restrict to odd positive inputs and let negativity mean residue 3 modulo 4. Write \(D(X)\) for total weights of splits with \(dm\le X\), \(B(X)\) for the negative part. Summing first over \(d\), the total weights of odd \(d\le Y\) and of \(d\equiv3\bmod4\) are \(Y^2/4+O(Y)\) and \(Y^2/8+O(Y)\). Thus
\[
 D(X)=\tfrac14 X^2 A+O(X\log X),\qquad B(X)=\tfrac18 X^2 B+O(X\log X),
\]
where \(A=\sum_{m\ge3,\ m\ {\rm odd}}m^{-2}=\pi^2/8-1\) and \(B=\sum_{m\equiv3(4)}m^{-2}=(\pi^2/8-L(2,\chi_4))/2\). The negative share is \(B/(2A)=0.339895\ldots<1/2\). In fact the leading signed coefficient is \((A-B)/4>0\), since \(A-B\) sums \(m\equiv1\bmod4,\ m>1\). These are sums of weight, not a claim about signs of individual integers.

Over \(\mathbb F_q[t]\) with \(q\equiv3\bmod4\), take monic \(d,m\) and negativity of \(|f|=q^{\deg f}\) modulo 4, equivalently odd degree. At total degree \(n\), with \(i=\deg d\) the mass is \(q^n q^i\), \(0\le i<n\). Therefore
\[
 D_n=q^n(q^n-1)/(q-1),\qquad
 \frac{B_n}{D_n}=
 \begin{cases}
 q/(q+1),& n\text{ even},\\
 0,& n\text{ odd}.
 \end{cases}
\]
The signed weight on even shells is negative and on odd shells positive. Including every degree through \(N\), the two subsequential negative shares are \(q^3/[(q+1)(q^2+1)]\) for even \(N\), and \(q/[(q+1)(q^2+1)]\) for odd \(N\). At 3 these are **67.5% and 7.5%**, respectively; the single even shell is 75%. Changing the cutoff can change the *sign*, not just a rounding error. All percentages in this section refer to the explicit model.

## 4. The exact Frobenius repair, and a test for the absolute object

The monic degree character \(\chi_{\mathrm{const}}(f)=(-1)^{\deg f}\) is the quadratic **constant-field** character. Its series on the affine line is \((1+qu)^{-1}\). The divisor kernel can be written exactly as
\[
 \frac{1}{1-q^2u}\frac{qu}{1-qu}
 -2\frac{q^2u}{1-q^4u^2}\frac{qu}{1-q^2u^2};
\]
the second term has the additional dominant pole at \(u=-q^{-2}\). This is an explicit alternating degree mode. More generally for a proper curve \(C\), point counts give \(Z_{C_{\mathbb F_{q^2}}/\mathbb F_{q^2}}(u^2)=Z_{C/\mathbb F_q}(u)Z_{C/\mathbb F_q}(-u)\), where the left uses the base change to \(\mathbb F_{q^2}\). It is precisely the sign of a constant-field Frobenius sheet.

Now use the geometric residue character \(\chi_0(f)=\left(\frac{f(0)}{\mathbb F_q}\right)\) on monic polynomials coprime to \(t\), and the same signed-split weight. In each positive degree half the unit constant terms are square and half nonsquare. For every split with both degrees positive the negative fraction is **exactly \(1/4\)**, and the unit divisor contributes no negative weight. Thus the sign is positive on every shell, with \(1/4\) the limiting negative share. The unweighted character series is identically 1, since all positive-degree coefficients cancel. This is the concrete repair: retain the constant-field character separately from the geometrically nontrivial one, which here is the Kummer character of \(y^2=t\) up to the conventional degree twist. Their Frobenius information is not interchangeable. Over \(\mathbb Q\), \(\chi_4\) instead remembers \(\mathbb Q(i)\) with its finite ramification at 2 and its archimedean sign. Even assigning \(-1\) to every rational prime as a formal multiplicative character gives the Liouville series \(\zeta(2s)/\zeta(s)\), a zero rather than a pole at 1; it does not produce a constant-field Frobenius sheet.

For an absolute shtuka this suggests an exact minimum test, not a candidate claimed to exist. Its modification data must distinguish **(i)** the constant Frobenius sheet from a finite or archimedean quadratic character, **(ii)** the oriented pair of legs from the unoriented split weight, and **(iii)** the integral cokernel of transport from its real positive pairing. The signed graph example isolates (iii) in a rank-one scalar \(1-h\); the function-field sign computation isolates (i). Over a function field the comparison object is the actual bundle and Frobenius modification away from the marked legs, as in [Scholze's lecture notes](https://math.bu.edu/people/jsweinst/Math274/ScholzeLectures.pdf) or [the determinant-of-cohomology formulation](https://multimediafluids.uam.elogim.com/core/journals/journal-of-the-institute-of-mathematics-of-jussieu/article/on-the-determinant-of-cohomology-of-the-universal-drinfeld-shtuka/E3832047DF25FD4733DD3778D679A3DC). A finite graph local system and a rational correspondence category alone do not supply a mixed-characteristic base, independent partial Frobenius maps, or the global section/slope estimate. The productive extension is to require the determinant lattice, including its dyadic torsion, to descend along the proposed geometric overlaps *before* applying positivity. This is the guard to test on subsequent absolute constructions.
