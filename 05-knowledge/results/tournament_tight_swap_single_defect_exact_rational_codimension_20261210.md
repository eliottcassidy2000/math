# Tight swap boards: the exact rank loss caused by one deficient vertex

The [missing-coordinate census](tournament_random_swap_critical_missing_coordinate_cascade_20261210.md) only counts coordinate obstructions. The [degree-\(r\) determinant](tournament_swap_min_degree_hit_rational_obstruction_and_delay_20261210.md) has an entire independent family below the degree boundary. On the tight one-defect model this family, together with the coordinate obstructions, exhausts the rational rank loss.

Let \(n=2r\). A vertex \(a\) has \(m=r-d\) neighbors, with \(2\le m\le r\). Write \(A=N(a)\) and \(B=V\setminus(A\cup\{a\})\), so \(|B|=r+d-1\). For any graph with this neighborhood at \(a\), its allowed perfect-matching wedges have rational codimension at least
\[
 \binom{r+d-1}{d}+\binom{r+d-1}{d-1}=\binom{r+d}{d}
\]
in the complete swap span. If all edges off \(a\) are allowed, this is equality. Thus at a single deficient center the usual coordinate count (choosing the orientation that avoids \(a\)) sees only \(\binom{r+d-1}{d-1}\) of these modes. For \(d>0\) the exact one-star total is larger by the factor \((r+d)/d\). For \(d=0\) it is one, though there are no missing coordinates.

## Independent determinant and coordinate families

Anchor the root lattice at \(a\), using \(f_i=e_i-e_a\) for \(i\ne a\). Use \(\varepsilon_i\) for its dual basis and \(\eta=\sum_{i\ne a}\varepsilon_i\). For any \(d\)-subset \(T\subset B\), temporarily enlarge the designated neighborhood to \(S=A\cup T\) of size \(r\). The determinant for degree \(r\) still vanishes on the actual allowed wedges, because any allowed partner of \(a\) lies in \(A\subseteq S\). Its linear functional is
\[
 F_T=\bigwedge_{j\in S}(\varepsilon_j-\eta)
       = \varepsilon_S-\eta\wedge\iota_{\mathbf 1}\varepsilon_S
\]
in increasing order, where \(\mathbf 1\) is the sum of the anchored basis vectors. The operator \(I-\eta\wedge\iota_{\mathbf 1}\) is invertible: \((\eta\wedge\iota_{\mathbf1})^2=(2r-1)(\eta\wedge\iota_{\mathbf1})\), so its only possible eigenvalues are \(0,2r-1\). In particular the \(\binom{|B|}{d}\) determinants are linearly independent.

The complementary missing coordinates are \(\varepsilon_U\) for all \(r\)-subsets \(U\subseteq B\). In ambient terms their cut complement contains \(a\) and all of \(A\), so \(a\) has no crossing edge. They are \(\binom{|B|}{r}=\binom{|B|}{d-1}\) distinct anchored coordinates. Every \(F_T\) has \(A\)-degree either \(m\) or \(m-1\), both positive by \(m\ge2\); hence its span is disjoint from this pure-\(B\) family. This proves the lower bound, without assuming extra edges off \(a\).

## No other rational modes for a one-star defect

Now make all edges off \(a\) available. Identify the anchored vector space with coordinates on \(W=A\sqcup B\). For each \(x\in A\) we may pair \(a\) to \(x\), and the other \(2r-2\) labels are complete. The [disjoint-swap span theorem](tournament_disjoint_swap_named_cube_smith_basis_all_arities_20261210.md) over the rationals makes their remaining wedges exactly \(\Lambda^{r-1}\) of the sum-zero hyperplane on \(W\setminus\{x\}\). A dual form \(F\) therefore vanishes on all allowed wedges iff \(\iota_x F\) is divisible in the exterior algebra by the all-ones covector on the remaining labels. Equivalently, for each \(x\in A\),
\[
 \iota_x(\eta\wedge F)=(1-\varepsilon_x\wedge\iota_x)F.
\]
Here \(\iota_x\) is contraction by \(f_x\); the identity follows from \(\iota_x\eta=1\) and \((\eta-\varepsilon_x)\wedge\iota_x F=0\).

Decompose \(F\) by its \(A\)-degree \(k\) (order \(A\) before \(B\)). For a fixed \(B\)-part, the relation says that on each \((k+1)\)-subset of \(A\), the signed facet coefficients of the \(k\)-form are all equal. For \(1\le k\le m-2\) this forces zero: on any \((k+2)\)-subset take the signed double-omission coefficients \(b_{ij}\), using the signs of successive contractions. For fixed \(i\), equality on the remaining \((k+1)\)-set makes \(b_{ij}\) constant in \(j\). But \(b_{ij}=-b_{ji}\); three indices force all constants zero over the rationals. Each \(k\)-set is covered this way. At \(k=m-1\) the same signed equality simply makes the \(A\)-form a scalar multiple of \(\iota_{\mathbf1_A}\mathrm{vol}_A\).

Thus the only possible components are \(F_0\) of pure \(B\)-degree \(r\), \(F_m=\mathrm{vol}_A\wedge H\), and \(F_{m-1}=(\iota_{\mathbf1_A}\mathrm{vol}_A)\wedge J\), with \(H,J\) forms on \(B\) of degrees \(d,d+1\). In the full-\(A\) component of \(\eta\wedge F\), the displayed relation gives
\[
 mJ+(-1)^m\eta_B\wedge H=J.
\]
Consequently \(J\) is determined by \(H\) because \(m-1\ne0\). Even without checking any remaining constraints, the dimension is bounded above by the freedom of \(F_0,H\), which is exactly the lower bound already exhibited. This proves the exact one-star formula.

As a check, integer matching elimination for \(2\le r\le5\), \(2\le m\le r\) gives successive defect rows \(1;\ 4,1;\ 15,5,1;\ 56,21,6,1\), matching the formula. The proof is rational and does not assert the integral Smith indices of a deficient star, or add the ranks of obstructions from distinct deficient centers in a general random board.
