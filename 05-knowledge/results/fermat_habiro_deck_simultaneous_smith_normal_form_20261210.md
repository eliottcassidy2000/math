# A simultaneous Smith form for wild deck norm and coefficient reduction

December 10, 2026. This is a normal-form refinement of [finite-deck transfer](https://github.com/eliottcassidy2000/math/commit/018f14ea20680b1ed79e9fbbf77eb6628c05c521) and the two [precision](https://github.com/eliottcassidy2000/math/commit/94a44dfad98985b4b624e282ad624091b03d42f3) [calculations](https://github.com/eliottcassidy2000/math/commit/48a5fa82e6b69ae144b2f366f6c24cb6a0e58e75). We do not claim those liftability criteria again as new. The point here is to choose bases **once over \(\mathbb Z_p\)**, then diagonalize pullback and the entire inverse system together. This gives a finite graph algorithm, not a possibly incompatible choice of splittings of the universal coefficient sequence at each level.

Let \(F\) be the free maximal pro-\(p\) group of the explicit curved model and \(H\) the open normal subgroup with finite deck group \(Q\). Let \(A_m=\mathbb Z/p^m\), \(D_m=H^1(F,A_m)\) and \(V_m=H^1(H,A_m)\). Choose \(d\) basis generators of \(F\) mapping to a generating list in \(Q\) and take the others to have trivial image, by the finite reversible Nielsen changes in the cited Cayley presentation. Write the invariant factors of the abelianization and multiplier as \(Q_{\rm ab}=\bigoplus_i C_{p^{a_i}}\) and \(H_2(Q,\mathbb Z)=\bigoplus_j C_{p^{b_j}}\), with only positive exponents included initially.

**Theorem.** Up to compatible, noncanonical coordinate choices:
- Every inactive generator has the original regular block, with restriction the diagonal, transfer the sum, and coefficient reduction coordinatewise.
- On the finite active part, corestriction identifies coinvariants \((V_m)_Q\) with \(D_m=A_m^d\). The invariant group is
\[
     (V_m)^Q_{\rm active}=A_m^d \oplus \bigoplus_j A_m[p^{b_j}].
\]
  Under the coinvariant identification the norm, or equivalently restriction from \(D_m\), is
\[
     (x_i)_{1\le i\le d}\longmapsto ((p^{a_i}x_i)_i,0),
\]
  padding the \(a_i\) list with zeros. In these coordinates precision reduction is the ordinary reduction on every displayed coordinate, **including the subgroups** \(A_m[p^{b_j}]\). Thus if the finite torsion coordinate is written as \(C_{p^{b_j}}[p^m]\) using \(x_m\mapsto x_m/p^m\), the transition from \(m+h\) is multiplication by \(p^h\), not coordinatewise inclusion. At integral precision the finite torsion coordinate disappears.
- The transfer map on the entire character module before taking coinvariants is obtained by first taking coinvariants. The normal form makes no claim to diagonalize the action of \(Q\) on that entire module.

## Proof and finite computation

Use the finite directed Cayley graph (edges labeled by the \(d\) chosen generators). Over \(\mathbb Z_p\), let \(W=H^1(\text{graph},\mathbb Z_p)\), a free module of rank \(1+(d-1)|Q|\). An integral spanning tree constructs a basis: subtract the unique vertex coboundary, up to an additive vertex constant, making the tree-edge entries zero. The remaining directed edges provide integral free coordinates. This operation works at every coefficient level. In particular reduction really gives \(W/p^mW\), not merely a submodule.

Pick any finite generating list \(q_l\) of \(Q\), and form the single integral matrix
\[
 L:W\longrightarrow \bigoplus_l W,\qquad v\longmapsto ((q_l-1)v)_l.
\]
Its kernel at each coefficient precision is the invariant group. Compute its Smith form over \(\mathbb Z_p\), or over \(\mathbb Z\) first (the spanning-tree matrices are integral), discarding diagonal unit factors. The zero columns give exactly the integral invariant space \(J\), and the positive-valuation diagonal entries \(p^{c_j}\) give \(A_m[p^{c_j}]\); all changes of basis are reused at every precision. Over \(\mathbb Q_p\), averaging in the connected graph cochain sequence shows \(\dim J\otimes\mathbb Q_p=d\): vertex constants give one dimension, vertices one, and edges \(d\).

The augmentation sums by edge label and kills vertex coboundaries. On coinvariants the finite cochain presentation is right exact, and the coboundary map has zero augmentation, so it gives the claimed identification with \(A_m^d\) at every level (this is also ordinary transfer). On the invariant side the integral restriction lands inside \(J\). It is injective and its cokernel is \(H^2(Q,\mathbb Z_p)\), by inflation–restriction and the free pro-\(p\) basis, or the two shifts in the finite Cayley presentation. In the integral-coefficient case that group is \(\operatorname{Ext}^1(Q_{\rm ab},\mathbb Z_p)\) by the [universal coefficient theorem](https://pi.math.cornell.edu/~hatcher/AT/ATch3.pdf#page=11), since the multiplier is finite. Take the second Smith form, on this map into the zero-column lattice \(J\). It does not disturb the other columns of \(L\). Integral pullback therefore reduces to the displayed diagonal map into the persistent summand, with no components in the finite-only summand.

Finally the first Smith form has cokernel of invariant reduction of exponent data \(c_j\), canonically described by the coefficient sequence as \(H^1(Q,W)[p^m]\). In detail, for an invariant modulo \(p^m\), lift \(v\) to \(W\) and take the cocycle \(q\mapsto(qv-v)/p^m\). This induces \(W_m^Q/(J/p^mJ)\cong H^1(Q,W)[p^m]\). Two shifts in the Cayley cochains give \(H^1(Q,W)=H^3(Q,\mathbb Z_p)\). Averaging over \(\mathbb Q_p\) and the divisible-coefficient universal coefficient theorem identify this group with \(\operatorname{Hom}(H_2(Q,\mathbb Z),\mathbb Q_p/\mathbb Z_p)\). Taking \(m\) large identifies \(\{c_j\}=\{b_j\}\). Thus the two ordinary Smith calculations read **both** groups from the same graph, and give a compatible splitting of the resulting restriction diagrams, not just the orders of their terms. There is no natural choice of these bases. This is the explicit curved model only, not a comparison to the actual Habiro chart.

For instance \(C_{p^3}\times C_{p^2}\times C_p\) has active norm exponents \(3,2,1\), while its finite invariant columns have exponents \(2,1,1\), by the exterior square of an abelian group. At target precision 1 their surviving image after 0, 1, 2 reductions from higher precision has order \(p^3,p,1\), respectively, while the three integral norm defects at precision 1 survive.

Archive draws: [the Tribonacci corridor](https://github.com/eliottcassidy2000/math/commit/26519368143bbd88e824d8aba2c86ef2c0adffb0) keeps exact rooted access separate from what the projected terrace reveals, suggesting a literal spanning-tree coordinate check; [the Jacobsthal phase](https://github.com/eliottcassidy2000/math/commit/1894745cda5c405791987fcbadda2bff6d0f6016) keeps the signed register along with the rank so one basis tracks both transitions; [the Appell multiplier audit](https://github.com/eliottcassidy2000/math/commit/71b97eda4f8e5b3d5833a82b85a4fa60361df9e9) distinguishes a shared root from an actual derivative obstruction, suggesting testing both the invariant equations and the independent restriction through them.
