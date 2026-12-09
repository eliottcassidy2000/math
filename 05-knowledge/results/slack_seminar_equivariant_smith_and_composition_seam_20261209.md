# Equivariant Smith form and the first non-monomial composition seam

This closes the single-arrow part of the [non-monomial phase comparison handoff](shared_math_frontier_20261209.md). For the tame cyclic phase model of [structural_laws_for_ramified_transport](structural_laws_for_ramified_transport_20261209/README.md), every injective equivariant map between free lattices of equal rank has a **phase-marked Smith form**. Thus allowing non-monomial matrices does not enlarge the list of possible Smith exponents for a single link. But even the full marked lists of two links, and their matrix reductions to arbitrarily chosen fixed depth, do not determine the composition list.

## Every link can be diagonalized without forgetting the phases

Let \(C\) have uniformizer \(\eta\) and let \(\tau(\eta)=\epsilon\eta\) be the tame cyclic action of order \(m\). In eigenbases of weights \(a_j,b_i\), the matrix entry \(U_{ij}\) has character \(\epsilon^{a_j-b_i}\). Take a nonzero entry of least \(\eta\)-valuation, say \(U_{i_0j_0}\). Ordinary elimination is allowed integrally since all other entries are divisible by this minimum. It is also *equivariant*. The ratio of an entry in its column to the pivot has character \(\epsilon^{b_{i_0}-b_i}\), exactly the character of the row-adding automorphism between the target phases. The ratio in its row has character \(\epsilon^{a_j-a_{j_0}}\), exactly what the column-adding automorphism requires in the source. Equivariant invertible elementary operations therefore clear the row and column.

Repeat on the remaining submatrix. Each nonzero pivot of valuation \(v\) is \(\eta^v\) times an invariant unit, so it can be scaled by a phase-preserving unit automorphism. The resulting phase-matched diagonal entries have exponents
\[
 v_i=[a_i-b_{\sigma(i)}]_m+m t_i,\qquad t_i\ge0 .
\]
Conversely any such matching and exponents give an actual equivariant map. The marked list (target phase \(b\), exponent \(v>0\)) is intrinsic: in \(\eta^{k-1}\mathrm{coker}(U)/\eta^k\mathrm{coker}(U)\), subtract phase \(k-1\) from the observed characters to count target heads of length at least \(k\). Differences recover exactly the multiplicities by phase and length. Unit matches are the leftover phase-preserving dimensions. Thus at determinant optimum the attainable Smith lists are exactly the optimal monomial ones, including those in the [three-overlap cost collision](slack_seminar_phase_cut_depth_obstruction_20261209.md).

## Composition retains a relative change of basis

Even in rank two with two **distinct** chart weights \(0,1\), let \(L=mN\), choose \(w=1+mj<L\), and use
\[
 F=\operatorname{diag}(\eta^L,1),\qquad
 G=\operatorname{diag}(1,\eta^L),\qquad
 V=I+\eta^w E_{12}.
\]
Take \(m\ge2\). The shear \(V\) is an equivariant unit automorphism, with identity reduction modulo \(\eta^w\). The two chains \((F,G)\) and \((F,GV)\) have the same individual marked Smith lists, determinant costs, phase profiles, and individual matrix readings modulo \(\eta^w\). Yet
\[
 GF=\eta^L I,\qquad
 GVF=\begin{pmatrix}\eta^L&\eta^w\\0&\eta^L\end{pmatrix},
\]
whose Smith lists are respectively \((L,L)\) and \((w,2L-w)\). Both have the same determinant. Taking \(w\) arbitrarily deep and then \(L>w\) rules out any fixed truncation independent of the link lengths. The relative basis alignment, not a new single-arrow invariant, is what has to survive the overlap.

The example does not assert a missing global arithmetic geometry. It proves precisely which data are still missing when composing finite tame comparison charts.
