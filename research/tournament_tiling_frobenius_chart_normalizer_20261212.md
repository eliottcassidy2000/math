# The Frobenius frame group of a marked two-tiling matrix chart

**Proved, finite linear algebra.** Over any field, a left/right invertible change of frame preserves the space of matrices with zero diagonal exactly when both frames are monomial with the same permutation. In the semilinear chart over a finite field, diagonal frame equivalence of monomial transports is measured by one finite-field norm per permutation cycle. This is a local restriction on a proposed chart, not a construction of an absolute shtuka.

## The precise chart and contraction

Use the project's [staircase coordinate model](https://github.com/eliottcassidy2000/math/blob/9f2e2a65a845b4f37398a456efb8c7ad165fa39b/04-computation/lean/TournamentH7/TournamentH7/StaircaseTileModel.lean): a size-\(N\) tile is a gap pair \((h,l)\) with \(0\le l<l+2\le h<N\). Send it to the pair \((h-1,l)\) on \(m=N-1\) ports. The first tiling gives the strict lower triangle; the second gives the strict upper triangle at \((l,h-1)\). This is a bijection from two *framed, independent* tilings to all zero-diagonal binary \(m\times m\) matrices. It is not a map on unmarked tournaments. Over \(\mathbb F_2\) addition is XOR; over the integers a product need not be binary. Over another field the structural results refer to the linear space \(V\) of all strictly off-diagonal matrices, not to the binary alphabet being closed.

The [coefficient tensor in OpenAI's Lean source](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/LinearAlgebra/MatrixMultiplication/Tensor/ComplexMatrixTensor.lean) tests the three shared-index equalities; contraction sums \(X_{ij}Y_{jk}Z_{ki}\). For three strict charts the tensor is its restriction to pairwise distinct \(i,j,k\), not the tensor copying one global tiling label. In exact or border tensor rank over any field,
\[
 \operatorname{rank}_{*}(T_{\mathrm{strict},m})
 \le\operatorname{rank}_{*}(T_{\mathrm{full},m})
 \le\operatorname{rank}_{*}(T_{\mathrm{strict},m})+3m^2-2m.
\]
The first inequality is restriction; for the second add back the \(3m(m-1)+m\) triples where two or three labels coincide, each a simple tensor. Both rank sequences thus have the same large-\(m\) exponent, since the strict tensor has flattening rank \(m(m-1)\) for \(m\ge3\) (every off-diagonal index occurs and its image has disjoint coefficient support). No asserted numerical exponent or arithmetic circuit lower bound from the [OpenAI family 379 catalogue](https://github.com/openai/math/blob/main/lean/docs/379.md) is needed or verified by this argument.

## Exact frame obstruction

Let \(P,R\in\mathrm{GL}_m(K)\). Preservation of \(V\) by \(A\mapsto PAR^{-1}\) is equivalent to
\[
 P_{ia}(R^{-1})_{bi}=0\qquad (a\ne b,\ \text{every } i).
\]
Indeed, check each off-diagonal unit \(E_{ab}\). The \(i\)-th row of \(P\) and \(i\)-th column of \(R^{-1}\) have nonempty support. The displayed condition forces both supports to be singletons, and their positions to be equal. Invertibility makes these positions a permutation of the ports. Conversely any two such monomial frames preserve \(V\). If the chart is taken literally on binary matrices, rather than its linear span, only matched permutation frames act faithfully: in the two-sided monomial description the factors multiplying every strict matrix entry have to equal 1 on the binary alphabet. At \(m\ge3\) this forces one canceling global scalar, by comparing two distinct columns using a third row. At \(m=2\) each off-diagonal scale must still be 1, but the two invisible diagonal scales need not be.

Let \(\sigma\) act on the coefficient field by an automorphism. An arrow \(A\) represents \(v\mapsto A\sigma(v)\); its matrix in changed frames transforms as \(A\mapsto PA\sigma(Q)^{-1}\). The same proof applies with \(R=\sigma(Q)\). In particular two compatible charts that preserve *all* strict inputs cannot have arbitrary \(\mathrm{GL}_m\) transition functions. Their invertible transitions reduce to the monomial group, and for a fixed binary base to permutations. Two composable semilinear arrows contract as \(A\sigma(B)\); under three frame changes this product transforms by \(P\) and \(\sigma^2(S)^{-1}\), because the middle \(Q\) cancels. Crucially, applying \(\sigma\) to the literal binary entries does nothing. Nontrivial coefficient Frobenius requires a genuinely larger coefficient field or added descent data.

## Cycle norms for the residual semilinear transport

The following concerns the **monomial frame group**, which may include a diagonal entry; it does not claim every monomial transport is a strict tiling arrow. Let \(K=\mathbb F_{q^r}\), \(\sigma(x)=x^q\), and write a fixed permutation cycle of a semilinear monomial transport as
\[
 e_{i_j}\longmapsto a_j e_{i_{j+1}},\qquad
 j\pmod\ell,\quad a_j\ne0 .
\]
In this formula arrows act \(\sigma\)-semilinearly on coefficients. For a chosen starting port \(i_0\), \(\ell\) iterates have scalar \(W=a_{\ell-1}\sigma(a_{\ell-2})\cdots\sigma^{\ell-1}(a_0)\). A diagonal frame change \(D\) changes the coefficient \(a_j\) by \(d_{i_{j+1}}/\sigma(d_{i_j})\). Thus \(W\) changes by \(d_{i_0}/\sigma^\ell(d_{i_0})\). Conversely, between two systems on this marked cycle, prescribe \(d_{i_0}\) and solve the successive frame equations around the cycle. There is precisely this one closure equation. Since the map \(d\mapsto d/\sigma^\ell(d)\) has kernel \(K^{\sigma^\ell,\times}\), its image is the norm-one subgroup (inclusion by telescoping, equality by cardinality). Hence the norm of \(W\) to \(\mathbb F_{q^{\gcd(r,\ell)}}\) is a complete invariant on each fixed marked cycle. A cycle rotation applies Frobenius to the resulting norm, so unmarked comparison must also match cycle lengths and take the corresponding Frobenius orbits of these norm tags. This is a specific local gluing coordinate; no Frobenius comparison across places is supplied.

## Why the diagonal needs a sidecar even with a fixed seam

Let \(O,D\) project to off-diagonal and diagonal parts. For the ordinary matrix product the projected operation \(A*B=O(AB)\) obeys
\[
 (A*B)*C-A*(B*C)=O\!\left(A D(BC)-D(AB)C\right).
\]
For example \(A=E_{12},B=E_{21},C=E_{13}\) gives \(0-E_{13}\) in size \(m\ge3\). The lost diagonal needs exactly \(m\) additional bits over \(\mathbb F_2\) in the worst case if a summary must preserve the strict part of every next marked product, given the current strict part. Indeed let \(J\) be a derangement permutation matrix. For every diagonal \(D_0\), \(D_0=(D_0J)J^{-1}\) is a product of two strict matrices, all with strict output zero. Multiplying next by the same \(J\) gives \(D_0J\) in the strict chart and distinguishes every diagonal. Keeping \(D_0\) attains the bound. Over a finite field \(K\), the analogous sharp state count is \(|K|^m\). This differs from a sidecar optimized for one fixed test or from the [unknown seam permutation family](https://github.com/eliottcassidy2000/math/blob/54c88dfc304922829d81c3052e6ab383dc475287/research/lagrange_tournament_tiling_alignment_tensor_polytope_20261212.md).

**Exact finite checks.** In dimension three over \(\mathbb F_2\), tested all \(168^2\) ordered pairs of invertible frames against the six strict units: six pairs preserved the chart, all with matched permutations. Tested the associator identity on all \(64^3\) strict triples; in 187,698 cases the associator was nonzero, and all eight diagonals occurred as products with strict output zero. Enumeration uses row/column parity multiplication on the nine bits of each matrix.

**Boundary.** A monomial local comparison is more restrictive than a general semilinear comparison. The matrix chart does not prove these reductions of the frame group exist across places, that cycle norms agree across those places, or that a global absolute object or height inequality follows.
