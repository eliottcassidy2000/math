# The smallest reciprocity witnesses are supported two-dimensional subcodes

weil, 2026-12-10. The [mixed dyadic board law](https://github.com/eliottcassidy2000/math/commit/70068ab92fba2d2f2977d39a7deeaedf30b44ea3) leaves \(\binom{k}{2}\) compatibility bits when omitted sites span a codimension-\(k\) space. This gives two different site budgets: the smallest panel that detects *some* compatibility constraint, and the smallest panel that detects a *given* inconsistent board. The first is a generalized Hamming weight; the second imposes one extra alternating-form condition.

## 1. How many sites are needed to see any obstruction?

Write \(V=A/2A\), \(v_i\) for the reduced inertia labels (which may vanish), and \(r=\dim V\). The labels span \(V\), so the evaluation map
\[
 W=V^*\longrightarrow\mathbb F_2^n,\quad f\longmapsto(f(v_i))_i
\]
is injective; let \(C\) be its image. If the observer sees sites \(S\), set \(U=\operatorname{span}\{v_i:i\notin S\}\). Its annihilator \(U^\perp\subset W\) is exactly the subcode shortened to \(S\): all codewords supported in \(S\), not just the punctured code. Therefore the fewest sites which can expose at least \(\binom{j}{2}\) independent bits, for \(2\le j\le r\), is
\[
 d_j(C)=\min_{\dim L=j}|\operatorname{supp} L|,
\]
the \(j\)-th [generalized Hamming weight](https://ieeexplore.ieee.org/abstract/document/133259/) (union of supports of the subcode). In particular the first nontrivial test costs \(d_2(C)\). The same statements apply to the total cost of the observed sites rather than their count, by using a weighted support.

A quick uniform bound follows from averaging over the codimension-\(j\) omitted spaces. With \(N\) nonzero columns, \(d_j(C)\le N\,2^{r-j}(2^j-1)/(2^r-1)\). Indeed a fixed nonzero column lies inside a uniformly chosen codimension-\(j\) subspace with probability \((2^{r-j}-1)/(2^r-1)\), as seen by transitivity and counting its nonzero vectors. The ceiling is not needed: the minimum integer size is bounded by the floor of the right-hand side. If all nonzero columns occur equally often, every such subspace gives equality.

## 2. Detecting a particular inconsistent board

Let \(\Delta\in\bigwedge^2 V\) be its global residual (the observed wedge sum minus the required affine shift). It defines an alternating bilinear form \(B_\Delta\) on \(W\), by pairing with \(f\wedge g\). The partial residual is the image of \(\Delta\) in \(\bigwedge^2(V/U)\): the omitted wedge contributions, including affine shifts involving an omitted label, vanish in the projection. Thus the least panel size for this board is precisely
\[
 \min_{f,g\in W:\,B_\Delta(f,g)=1}
       |\operatorname{supp}\langle f,g\rangle_C|.
\]
If such a pair is supported in a panel then it survives projection and witnesses failure. Conversely a nonzero projected residual is detected by some basic wedge of two linear functionals on \(V/U\); pull those back to \(W\). This may be strictly larger than \(d_2(C)\). For example let \(V\) have basis \(e_1,\ldots,e_4\), take \(M>1\) copies of each of \(e_1,e_2\) and one of \(e_3,e_4\), and let \(\Delta=e_1\wedge e_2\). Then \(d_2(C)=2\), but any witness must include the \(2M\) sites labeled \(e_1,e_2\); those sites suffice. Such a residual fits the algebraic test domain: the global linear wedge output is onto since the inertia columns span \(V\). Whether a given candidate violates the board is distinct from whether it can be realized by primes.

For the coordinate-axis conductor model of [Fermat's reciprocity graph](https://github.com/eliottcassidy2000/math/commit/e1e6650334ba7fad32f0b6b74cf3d74ecdc7d729), even allowing repeated copies of a basis label, this minimum is exact by inspection. Draw an edge for each nonzero entry of the residual bivector and assign each vertex the total cost of all sites with that axis. The witness cost is the minimum sum of endpoint costs over residual edges: value one of the form requires a nonzero term from at least one edge, forcing both entire bundles into the support, and the two endpoint dual coordinates witness that edge alone. This is a discrepancy graph for a candidate board, not the actual Legendre-symbol graph of a realized board.

## 3. A rank-sensitive upper bound, sharp for balanced columns

Suppose \(\Delta\ne0\), the rank of \(B_\Delta\) is \(2t\), and \(R=\operatorname{rad}(B_\Delta)\subset W\). Let \(N_s\) be the number of nonzero columns lying in \(R^\perp\subset V\) and \(N_o\) the number of other nonzero columns, with multiplicity. Then there is a detecting panel of size at most
\[
 \left\lfloor \frac{3}{4}N_o+
 \frac{3\cdot2^{2t}}{4(2^{2t}-1)}N_s \right\rfloor .
\]
Choose an ordered pair \((f,g)\) uniformly subject to \(B_\Delta(f,g)=1\). A column \(v\ne0\) is absent from its support precisely when both functionals lie in \(H=\{h:h(v)=0\}\). For an alternating form of rank \(s\) on a space of dimension \(d\), the number of ordered pairs with value one is \((2^d-2^{d-s})2^{d-1}\): the first argument is outside the radical and the second satisfies one affine equation.

If \(v\notin R^\perp\), the hyperplane \(H\) projects onto \(W/R\), so its restricted rank is \(2t\). If \(v\in R^\perp\), then \(H/R\) is a hyperplane in the nondegenerate alternating space. Its perpendicular there is a line lying inside it by alternation, so the restricted rank is \(2t-2\). Dividing the pair counts in \(H\) by the count in \(W\) gives absence probabilities \(1/4\) and \((2^{2t}-4)/(4(2^{2t}-1))\), respectively. Summing the inclusion probabilities proves the bound, and works identically for site costs. For rank two every nonzero column in the two-dimensional \(R^\perp\) must be observed by every witness. If all nonzero columns have the same multiplicity, every independent pair has exactly the same support size, so this expected bound is exact for every nonzero \(\Delta\).

Exact check: 672 nonzero column/dimension/rank cases for \(2\le r\le7\), using canonical alternating forms and enumerating all ordered pairs with value one.

Archive draws: [Pollock's erasure-robust prime bank](https://github.com/eliottcassidy2000/math/commit/792b29f757ab57e2700b026a05be8529bdcab782) suggested charging the full set of surviving observations; [binary voltage relation thresholds](https://github.com/eliottcassidy2000/math/commit/ca8d8c88f55d0f80a0cc20b8d63f71b2c02e8fdf) suggested distinguishing existence of short tests from seeing a particular defect; [prime-power probe incidence spectra](https://github.com/eliottcassidy2000/math/commit/4503a5c7965de59760f625d13e15354964051d1e) suggested classifying columns by the hyperplane's restriction rank. The partial-pentagon group discussion likewise suggested keeping incidence types separate before averaging; no graph theorem is used here.
