# Cross-wedge Hodge flags separate rank-metric readouts from simple selectors

There is a second family of unbounded selector gaps, governed by matrix rank rather than by the [direct-sum DAG code](hodge_collective_direct_sum_dag_20261210.md). For integers \(3\le a\le b\), a flag pattern on a binary rank-\((a+b+2)\) exterior chart has minimum arbitrary reading dimension **\(2b\)**. For \(a=3\), the exact minimum dimension of a simple-generated reading code is
\[
                              \left\lceil\frac{7b}{3}\right\rceil
                              \qquad (b\ge3).
\]
The rank-metric assertion concerns abstract exterior codes; the simple-generated banks reproduce the flags by the [geometric selector theorem](slack_seminar_hodge_prescribed_decomposable_dual_flags_20261210.md), but they need not realize their own dimension as the geometric defect. The full coordinate bank does give a geometric exact dimension-\(ab\) defect.

## 1. Read a simple two-plane as a rectangular matrix of rank at most two

Write \(B=A\oplus L\oplus R\) with dimensions \(2,a,b\) and let \(\alpha,\beta\) be the coordinate covectors on \(A\). The bank is
\[
                   \mathcal U=\alpha\wedge\beta\wedge(L^*\wedge R^*)
                      \simeq \operatorname{Mat}_{a\times b}(\mathbf F_2).
\]
Consider the flag support \(\Omega\) of \(\mathcal U\). A four-plane projecting surjectively onto \(A\) reads its two-plane of intersection with \(L\oplus R\), as in the direct-sum construction; all other four-planes are invisible. The rectangular projection of a wedge of vectors \((x,y),(x',y')\) is
\[
                          xy'^{\,t}+x'y^{\,t}.
\]
It has rank at most two, and every nonzero matrix of rank at most two occurs by choosing such a two-term decomposition. For rank two the two vectors are independent, and a rank-one matrix can use one pure left and one pure right vector. Coordinate four-planes outside \(\Omega\) force any shortened code supported within \(\Omega\) to lie inside \(\mathcal U\): first rule out coefficients lacking one of the two \(A\)-covectors and then rule out the pure left and pure right coefficients. Thus \(E\le\mathcal U\) has exactly the desired flags iff its annihilator \(N\) *within the rectangular dual* contains no nonzero matrix of rank at most two.

For reference the number of active two-planes before the four-plane lift is
\[
 \frac{2^{2(a+b)}-2^{2b}-3(2^a-1)2^b-(2^a-1)(2^a-2)}{6}.
\]
Indeed fix the two left components. If their rank is zero, one, or two, the numbers of right-component pairs giving zero cross matrix are respectively \(2^{2b},2^b,1\); the numbers of left pairs are \(1,3(2^a-1),(2^a-1)(2^a-2)\). All active pairs are independent and each plane has six ordered bases. Each active two-plane lifts to \(2^{2(a+b-2)}\) four-planes via the graph of a map from \(A\) to its quotient in \(L\oplus R\).

## 2. The optimal arbitrary bank is a two-check rank-metric code

Restrict the quotient map modulo \(N\) to the \(2b\)-dimensional space of matrices supported on two fixed rows. Its kernel is zero by the rank condition. Thus \(\dim E\ge2b\). To attain equality, identify the rows \(z_i\) with elements of \(\mathbf F_{2^b}\), choose binary-independent \(u_1,\ldots,u_a\) in that field, and set
\[
                   N=\left\{z:\sum_i u_i z_i=0,\quad
                                   \sum_i u_i^2 z_i=0\right\}.
\]
These are independent field-linear checks: the ratios \(u_i^2/u_i=u_i\) are not all the same. If the rows of a nonzero \(z\in N\) span a binary line, the first check alone is impossible. If they span a binary two-space, write them as \(z_i=c_i v+d_i w\) in a basis \(v,w\), with \(c,d\) independent binary columns. Then \(U=\sum c_i u_i,\ W=\sum d_i u_i\) are binary-independent. The two checks on \(v,w\) have determinant \(UW(U+W)\ne0\), impossible. This is the two-check case of [Gabidulin's rank-metric construction](https://www.mathnet.ru/eng/ppi967), here derived explicitly. Its codimension is \(2b\) and this is the exact minimum arbitrary reading dimension.

## 3. Exact rank-one selector cost with three left coordinates

A simple four-form in \(\mathcal U\) factors through \(\alpha,\beta\); its residual cross bivector is simple exactly when the rectangular matrix has rank one (the alternating matrix of a cross bivector has rank twice the rectangular rank). Thus a simple-generated \(E\) admits a basis of rank-one measurements \(u\otimes v\).

Set \(a=3\) and let \(d_u\) count basis rows of each of the seven nonzero left covectors \(u\). Restrict all measurements to matrices whose left components lie in the two-plane \(\ker u\). That subspace has dimension \(2b\) and consists of matrices of rank at most two, so the readings must remain injective there. The \(d_u\) measurements vanish identically on that subspace, giving \(\dim E-d_u\ge2b\). Sum over the seven \(u\)'s. Since \(\sum d_u=\dim E\), this proves \(\dim E\ge\lceil7b/3\rceil\).

Three tiles give equality for every \(b\ge3\).

* **Width three, seven measurements.** Regard the matrix as a binary-linear map \(X:\mathbf F_8\to\mathbf F_8\) and take \(X\mapsto\operatorname{Tr}(X(x)/x)\) for each \(x\ne0\). Write \(X(x)=u x+v x^2+w x^4\). The seven vanishings are equivalent to \(\operatorname{Tr}(u+v x+w x^3)=0\) on \(\mathbf F_8^\times\). In this trace polynomial the nonconstant exponent orbits modulo seven are \(\{1,2,4\}\) and \(\{3,6,5\}\), disjoint; its reduced degree is at most six. Vanishing at seven points forces \(v=w=0,\operatorname{Tr} u=0\). The two-dimensional kernel consists, away from zero, of invertible multiplication maps, so the seven measurements are independent and detect all nonzero rank-at-most-two matrices.
* **Width four, ten measurements.** Add one right coordinate with all three coordinate readings to the width-three tile, preserving detection.
* **Width five, twelve measurements.** Read the following pairs \((u,v)\), representing binary vectors by their masks in the named bases:
\[
 (1,9),(2,19),(3,27),(3,22),(4,8),(4,24),
 (5,15),(5,29),(6,4),(6,28),(7,1),(7,6).
\]
The [exact replay](../../04-computation/experiments/hodge_cross_wedge_rank_metric_20261210/replay.js) checks rank ten on each of the seven left two-planes. Equivalently its seven nonzero kernel matrices all have rank three, independently checked among all \(2^{15}\) matrices.

Partition the right coordinates into width-three tiles and at most one width-four or width-five tile. A matrix of rank at most two restricts to one of rank at most two in each tile, so the combined kernel still excludes every nonzero such matrix. The resulting number of measurements is exactly \(\lceil7b/3\rceil\), proving equality.

## 4. Why the flags do not identify the geometric defect dimension

For any proper \(E\) with this support, a simple four-wedge in the full annihilator \(E^\perp\) either projects to a rank-at-most-two rectangular signature, necessarily zero, or is invisible because its \(A\)-projection drops rank. Thus
\[
                  \operatorname{span}(\text{simple wedges in }E^\perp)=\mathcal U^\perp
                         \subsetneq E^\perp .
\]
The equality uses the coordinate basis of \(\mathcal U^\perp\). Hence the simple-generation hypothesis for the exact geometric defect is genuinely lost by every proper compression. Minimum simple banks reproduce the exact flags but do not automatically realize their own dimension as the geometric quotient. This is distinct from proving any geometric nonexistence at a lower dimension. The cross-wedge bank \(\mathcal U\) itself is coordinate, so both its simple-generation tests pass.

[S248's hierarchy of detector carriers](../../00-navigation/S248.md) suggested separating the observed signature from its defect quotient, [the unequal-axis localization kernel](https://github.com/eliottcassidy2000/math/commit/3c36c22a98183f81cc230ee8ee5f7041f7aaece7) suggested comparing projection kernels of different ranks, and [S269's local switches](../../00-navigation/S269.md) suggested a tile construction in which each small rank obstruction is read before gluing.
