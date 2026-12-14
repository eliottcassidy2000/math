# One left-boundary flip per layer generates the complete fold equalizer

**Proved, finite local algebra at every depth.** This computes the common quotient on which all signed linear formulas for a depth-\(n\) absolute-difference fold agree and all coordinate divided Frobenius operations descend. It is not a computation of the algebra of compatible sections on only the actual adjacent faces, a global descent construction, or a proof of Gilbreath.

The inputs are \(x_0,\ldots,x_n\). Write \(D x_i=x_{i+1}-x_i\), \(y_i=D x_i\), \(R=\mathbb Z[x_0,\ldots,x_n]\). Give every interior difference node its own sign, so that a signed rule is \(F_{h,i}=\varepsilon_{h,i}(F_{h-1,i+1}-F_{h-1,i})\). Denote the top linear formula of a sign chart \(C\) by \(L_C\).

**Theorem.** For \(n\ge1\), all differences \(L_C-L_{C'}\) generate exactly \(2\sum_{i=0}^{n-1}\mathbb Z y_i\) as a lattice. The least ideal containing them stable under all \(\delta_p(f)=(f(x^p)-f(x)^p)/p\) is
\[
J=(2y_i,y_i^2:0\le i<n).
\]
The baseline all-positive chart and the \(n\) charts obtained by flipping just the leftmost node of a single row suffice. These \(n\) comparisons are actual facet comparisons, and fewer than \(n\) pair comparisons cannot generate the same divided-stable ideal.

## A real chamber and a unimodular cut basis

Every strict sign assignment is feasible: start from a positive apex, then integrate the prescribed signed differences across the next longer row, adding a common constant making all its entries positive. Repeat to the base. For the baseline and one changed sign, set the output of that node to zero instead, leaving all other values positive by the same construction (choose the constant in the row containing the zero so precisely that node is zero). More explicitly, the other entries in that row in the all-positive downstream chart are strictly increasing when integrated if it is the *leftmost* zero; prescribing zero there makes every other entry positive. If it is the apex, simply start at zero. Other rows can use a strictly positive additive constant. This realizes a relative open piece of the hyperplane, with every other comparison strict; small perturbations to either side realize the two charts.

Modulo two every chart reads \(D^n\); every formula annihilates constant input vectors. This proves the lattice upper bound. At height \(h\), the baseline left node reads \(D^h x_0\). Its coefficient in the top row, treating the nodes of row \(h\) as inputs, is \((-1)^{n-h}\). Flipping only that node therefore changes the top by \(\pm 2D^h x_0\). The \(n\) vectors \(D^h x_0=D^{h-1}y_0\) for \(h=1,\ldots,n\) are triangular with diagonal \(+1\) in \(y_0,\ldots,y_{n-1}\). This is an integral inversion, not division by a Pascal coefficient. In particular it closes the dependent linear-comparison calculation without enumerating the sign charts.

## Divided lift and the mixed survivors

The [integral virtual-multiset theorem](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md) applied to \(2(x_{i+1}-x_i)\) gives \((2y_i,y_i^2)\). The sum of stable ideals is stable: the correction in the divided sum formula for elements from two ideals is a sum of mixed monomials, each already in the sum. Thus the lattice computation gives exactly \(J\). The square is also directly forced by \(\delta_2(2y_i)=2x_i y_i-y_i^2\). As long as the input ideal has zero constant terms, \(\delta_p\) applied to its elements produces no terms of degree one. Iterating the closure therefore cannot manufacture a missing rank in degree one; the \(n\) facet tests are sharp. This is the common-equalizer calculation, not the product versus intersection test for the [separate face-section algebra](https://github.com/eliottcassidy2000/abstract-structures/blob/f050cd7760046a00dff2453944df5999def0c08b/cards/marked-ray-escape/fold-cube-all-face-product-descent.md).

The simultaneous quotient is
\[
\mathbb Z[x_0,y_0,\ldots,y_{n-1}]/(2y_i,y_i^2).
\]
Away from two it is just the constant-input diagonal. At two the squarefree products are independent over \(\mathbb F_2[x_0]\). In particular the diagonal ideal has nilpotence index exactly \(n+1\), not two (except at depth one). The hostile depth-two control is \(y_0y_1\ne0\) even though each \(y_i^2=0\). Quotienting by the square of the whole diagonal ideal would discard a genuine mixed direction. There is no contradiction with [two-weight collision thickness](https://github.com/eliottcassidy2000/abstract-structures/blob/6a5fc8a2f1020d1c4b30b3576a99ea37b29cedc2/cards/marked-ray-escape/fold-overlap-two-weight-collision.md), which compares only two formulas over \(\mathbb Q\).

## Actual prime tapes: why the common quotient is too small

At \(\mathbb F_2\)-valued points, the universal quotient accepts only constant parity windows. The raw formulas all have the same mod-two evaluation on *every* input: what fails on a mixed window is factorization through the divided-stable integral quotient, not the Rule 90 mod-two identity itself. The [actual prime affine-rank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md) supplies mixed windows in the stated power-rank bands, using just the \(1+z\) mask. Hence a uniform arithmetic descent model cannot make *all* charts agree by this quotient without losing actual prime windows, already at depth one. It must keep selected face/order marks. This does not forbid a large integer orange cell or rule out a long odd-modulus plateau. Cf. [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) for why integer-valued traps are a separate obligation.

The older [curried Euler/Zeckendorf seam](../05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) keeps a boundary-dependent response rather than identifying the two boundary states; here the sharp boundary basis quantifies what happens when those distinctions are deliberately erased. The [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) supplies the integral-cut lens: unit triangularity preserves the full odd-place saturation, whereas reduction to a single mod-two Pascal row misses the scale \(2\).
