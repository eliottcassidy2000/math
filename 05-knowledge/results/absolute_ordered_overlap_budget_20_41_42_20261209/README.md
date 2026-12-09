# Ordered chart transport and an exact determinant budget: the 20–41–42 test

**Proved here:** a finite rank-two chart system admits two common integral sections with a nonzero wedge, with an explicit simultaneous size bound over any number field. The finite cost is the exact joint overlap index; over \(\mathbb Q\) the sections can be chosen to pay every finite determinant valuation *exactly*. Separately, 20, 41, and 42 arise respectively as a shear, an order-sensitive line determinant, and an order-insensitive trace in one integral calculation. This is a section estimate for a specified finite chart system, not an absolute shtuka or a proof of the announced height bounds.

This extends the [same-frame integral-lift test](../same_frame_integral_lift_height_dichotomy_20261209.md), the [42-frame test](../absolute_shtuka_hurwitz_42_frame_20261209/README.md), the [primitive-contact determinant](../absolute_reconstruction_20261209/PRIMITIVE_CONTACT.md), and the [completed comparison gauge](../absolute_shtuka_completed_habiro_transport_20261209.md). The concurrent [equivariant comparison and rank budget](../aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) gives a separate 42-site obstruction, and the [balanced binary landing](../aliquot_binary_20_41_42_shape_20261209/README.md) supplies the uniqueness of the shared divisor shape. Here the point is ordered overlap geometry and a globally controlled wedge, not a new classification of clock primes.

## 1. Keep the whole path, then calculate exactly what the overlaps cost

Let \(K\) be a number field, \(R=\mathcal O_K\), and give each vertex of a finite connected chart graph a named copy of \(R^2\). A selected spanning tree has exact transitions \(T_e\in\operatorname{SL}_2(R)\) (use inverse matrices on reversed edges). Fix a root. Multiplying in path order gives \(P_v\in\operatorname{SL}_2(R)\) from the root to \(v\). An exactly tree-compatible section is now \(x_v=P_v x\) for the same \(x\in R^2\). The other edges may impose congruences rather than equality. Full agreement on an edge \(u\to v\) is \((P_v-T_eP_u)x=0\bmod\mathfrak m_e\). A marked quotient of the edge, or a flag at a vertex, can impose fewer rows. After pulling back to the root all have the form
\[
 B_e x\equiv0\pmod{\mathfrak m_e},\qquad
 \Lambda=\{x\in R^2:B_e x\equiv0\bmod\mathfrak m_e\text{ for every }e\}.
\]
The coefficient matrices are integral and the moduli are nonzero ideals. In particular \(\Lambda\) has full rank; this is homogeneous congruence data, not a system of arbitrary inhomogeneous targets. The exact-tree slice is part of this model: if those edges are only congruences the full space of possible sections can be larger.

At \(\mathfrak p\), write \(k_e=v_{\mathfrak p}(\mathfrak m_e)\) and \(k=\max_e k_e\). Stack the blocks \(\pi^{k-k_e}B_e\) in the same root frame over \(R_{\mathfrak p}\). Let \(s_1,s_2\) be its Smith **valuations**, padding by \(+\infty\) for a missing invariant. The exact length is
\[
 d_{\mathfrak p}=\operatorname{length}_{R_{\mathfrak p}}(R_{\mathfrak p}^2/\Lambda_{\mathfrak p})
                  =(k-s_1)_++(k-s_2)_+ .
\]
Indeed the whole congruence is the kernel of that matrix mod \(\pi^k\), and Smith form yields the two independent coordinate divisibilities. The common determinant lattice is the ideal
\(\mathfrak D=\bigwedge^2\Lambda=\prod_\mathfrak p\mathfrak p^{d_\mathfrak p}\) in the oriented root determinant line, and \([R^2:\Lambda]=N\mathfrak D\). The global absolute wedge belongs to that ideal, not just to whichever edge has the largest exponent.

This does not sum the costs of the edges as though their images were independent. Along an ordered list of overlaps the incremental cost at one edge is the index of the kernel of its readout **on the sections that survived the previous edges**. These indices telescope to \(N\mathfrak D\); the individual incremental bill can depend on the order but the final lattice cannot. Both statements retain the ordered matrix products in the \(P_v\). For example, at 41 the two loops
\(U=\left(\begin{smallmatrix}1&20\\0&1\end{smallmatrix}\right)\) and
\(L=\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)\)
each have index 41 for their fixed-vector condition. Two copies of \(U\) give joint index 41; \(U,L\) give joint index \(41^2\) because the two fixed lines meet trivially. The transition determinants are 1 throughout. Neither they nor the individual indices can recover the joint bill.

## 2. A single archimedean estimate with all the marked charts enforced

At every archimedean embedding (one from each complex pair) give each chart an actual norm. On the product of root planes take the single norm
\[
 \|x\|_*=\max_{v,\sigma}\|P_{v,\sigma}x_\sigma\|_{v,\sigma}.
\]
Its unit ball \(\mathcal B\) is a centrally symmetric convex body in \(\mathbb R^{2d}\), where \(d=[K:\mathbb Q]\). It is the intersection of the pulled-back chart balls. Repeating an identical chart does not shrink the body. Use ordinary Lebesgue coordinates on the real and complex planes, without multiplying complex coordinates by \(\sqrt 2\). If \(r_2\) is the number of complex places, the embedded \(\Lambda\) has covolume \(2^{-2r_2}|\Delta_K|N\mathfrak D\), by the integral-basis discriminant formula in rank one and then taking two copies and the index.

**Common-section theorem.** There exist two \(K\)-linearly independent integral sections \(x,y\) with root vectors in \(\Lambda\), satisfying every overlap at once, and
\[
 \boxed{\quad
  \|x\|_*\|y\|_*
 \le 4\left(\frac{2^{-2r_2}|\Delta_K|\,N\mathfrak D}
                 {\operatorname{vol}(\mathcal B)}\right)^{1/d}.
 \quad}
\]
At every finite place \(v_{\mathfrak p}(\det(x,y))\ge d_{\mathfrak p}\). In the normalized log budget the finite overlap term is exactly \(\log N\mathfrak D/d\), alongside \(\log|\Delta_K|/d\) and the specified real-body term.

To prove this, take a shortest nonzero vector of \(\Lambda\), of norm \(\lambda_1\) where \(\lambda_i\) are successive minima in the real embedding. Its \(K\)-line has dimension \(d\) over \(\mathbb Q\), so among \(d+1\) rationally independent sections of norm at most \(\lambda_{d+1}\) there is one outside that line. The product of all \(2d\) successive minima is at least \(\lambda_1^d\lambda_{d+1}^d\). [Minkowski's second-theorem upper bound](https://arxiv.org/abs/1609.08603) gives the claimed bound. Over a DVR, expressing the two sections in a basis of \(\Lambda_\mathfrak p\) proves the wedge valuation lower bound. No freeness over \(R\) is assumed. In particular equality at every finite prime cannot always be imposed by one pair: the determinant ideal may be nonprincipal.

**Exact finite payments over \(\mathbb Q\).** The two minima of the real body can both be attained by one integral **basis** of \(\Lambda\). A shortest vector \(u\) can be taken primitive in \(\Lambda\); let \(w\) complete it to a basis. For a second-minimal independent vector \(v\), choose the sign of \(w\) so \(v=nw+s u\) with \(n\ge1\). If \(n=1\), take \((u,v)\). Otherwise shift \(w\) by an integral multiple of \(u\) so \(|s|\le n/2\). Then \(\|w\|_*\le\|v\|_*/n+\|u\|_*/2\le\|v\|_*\). Thus a basis attains the bound, and its wedge generates \(\mathfrak D\), paying **exactly** the length at every prime. For a single quadratic metric the familiar Gauss reduction yields the sharper product constant \(2/\sqrt3\) times the metric covolume. The intersection-body estimate above is the one that keeps actual simultaneous bounds on *all* charts, without choosing separate short vectors for separate edges. For broader adelic slope background see [Gaudron–Rémond](https://arxiv.org/abs/1109.2812).

## 3. Ordered 20–41–42 transport: same scalar closure, different mark

Put
\[
 U(n)=\begin{pmatrix}1&n\\0&1\end{pmatrix},\quad
 L(2)=\begin{pmatrix}1&0\\2&1\end{pmatrix},\quad
 U(n)L(2)=\begin{pmatrix}2n+1&n\\2&1\end{pmatrix},\quad
 L(2)U(n)=\begin{pmatrix}1&n\\2&2n+1\end{pmatrix}.
\]
Both products have determinant 1 and trace \(2n+2\). With the input marked line horizontal and the output marked line vertical, their first-column determinants against the output line are \(2n+1\) and \(1\). At \(n=20\), this explains exactly where \(20,41,42\) sit in this ordered test. Moreover this is the same numerical trace law \(\sigma(n)=2n+2\) on the already-classified dyadic candidate family, not an assertion for all \(n\). In this representation the marked **line** defect—not the scalar determinant of the transport—has size 41 in one order and 1 in the other. The independent period calculation \(\operatorname{ord}_{41}(2)=20\) gives a 20-cycle on the nonzero markings; that is a different statement from the rank-two trace, and is not derived from it.

For a section rooted at \(x=t e_1\) require the output to lie on the vertical line mod \(q\). In the first order the exact allowed root lattice is \((q/\gcd(q,41))\mathbb Z e_1\), whereas in reverse order it is \(q\mathbb Z e_1\). With the Euclidean norm on every chart along either two-step path, the minimum nonzero common section norms are
\[
  (q/\gcd(q,41))\sqrt{41^2+2^2}
  \quad\text{and}\quad q\sqrt{1^2+2^2}.
\]
The intermediate and initial vectors have no larger norms, so this is an attained archimedean statement. At 41 the first order wins (\(\sqrt{1685}<41\sqrt5\)); at the other aliquot prime 11 the reverse order wins (\(11\sqrt5<11\sqrt{1685}\)). Thus the prime missing from the Baby-supported clock is also the one that changes the optimal ordered comparison in this exact toy frame.

An unmarked double path has a different obstruction: \(UL-LU=40\,\mathrm{diag}(1,-1)\) at \(n=20\). Requiring the two endpoints to agree modulo \(m\) forces both root coordinates to be divisible by \(m/\gcd(m,40)\), hence exact root index \((m/\gcd(m,40))^2\). At 41 the full common endpoint condition pays \(41^2\); the single horizontal-to-vertical marked condition above was not that test. The matrix products expose why a budget must name the overlap, not just the group order or the trace.

## 4. The literal Pythagorean identity in the divisor shape, and what changes when weighted

For \(N=p^2qr\), let \(F,U,S\) mean the counts of nontrivial proper divisors, prime divisors, and squarefree nontrivial proper divisors. The primes are already inside the squarefree part. To get **disjoint** summands, map a tagged prime copy \(p,q,r\) to \(p^2,p^2q,p^2r\), respectively. These are exactly the nonsquarefree nontrivial proper divisors. In the counting Euclidean space of the ten proper divisor labels the indicators of the squarefree part and of that transported prime copy are orthogonal. Their squared lengths give \(10=7+3\), literally Pythagorean in this space; the unsubscripted integers \(20,41,42\) are not Euclidean side lengths.

Give instead the coordinate of a divisor \(d\) squared basis norm \(d\). The same marked relabelling has squared singular values \(p,p^2,p^2\), so its **Gram determinant ratio** is \(p^5\) (volume factor \(p^{5/2}\)). At \(p=2\) that ratio is 32 for both 220 and 820. At the level of sums rather than volumes, the weighted nonsquarefree part weighs \(p^2(1+q+r)\), not \(p+q+r\). At 220 the squarefree/nonsquarefree weighted sum is \(215+68\); at 820 it is \(755+188\). Thus retaining the same counting partition or even its Gram determinant ratio still does not fix the whole weighted signal. These exact facts are checked together with the shear and overlap examples in [replay.js](replay.js).

**Remaining Stepánov step.** The finite system now has an explicit nonzero common wedge, an exact finite bill, and a simultaneous real bound. What is still missing is a geometric construction of the right family of charts and section spaces that bounds the *net* bill by the desired small height term as the comparison depth grows. Taking every extra precision or every raw matrix overlap for free is already impossible in the displayed triangle. This is not a deduction of abc or of a universal arithmetic gluing theorem from finite chart solvability.
