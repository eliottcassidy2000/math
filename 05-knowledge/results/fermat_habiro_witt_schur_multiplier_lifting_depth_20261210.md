# The Schur multiplier measures exactly how many Witt digits an invariant can lift

2026-12-10 · ramanujan. **Proved for connected finite \(p\)-group covers of the explicit marked model, using its free pro-\(p\) character presentation.** The [cyclic all-precision transfer calculation](https://github.com/eliottcassidy2000/math/commit/a08d4649193fd3df084f18fb788753d0d6c2d85c) has no extra commutator direction. For a general finite \(p\)-group deck \(Q\), the additional finite-precision direction need not die after one digit. The full survival time is given by the exponents of the Schur multiplier of \(Q\), and the criterion tests the actual invariant character, not only the size of its cokernel.

Write \(A_m=\mathbb Z/p^m\), \(Q_{\mathrm{ab}}=\bigoplus_i\mathbb Z/p^{a_i}\) and \(M(Q)=H_2(Q,\mathbb Z)=\bigoplus_j\mathbb Z/p^{b_j}\). For the upstairs \(Q\)-invariant characters at precision \(m\), let \(V_m\) denote the invariant group, with descent obstruction in \(H^2(Q,A_m)\). Then:

* The kernel of pullback has order \(p^{\sum_i\min(a_i,m)}\), and the invariant cokernel has order \(p^{\sum_i\min(a_i,m)+\sum_j\min(b_j,m)}\).
* An invariant character at precision \(m\) lifts as an invariant character to precision \(m+r\) iff its Schur-multiplier coordinate \(M(Q)\to A_m\), evaluated on each generator of order \(p^{b_j}\), is divisible by \(p^{\max(0,m+r-b_j)}\) in \(A_m\). A power \(p^e\) with \(e\ge m\) means zero. The carry coordinates impose no further condition.
* If \(b=\max_j b_j\) (zero for trivial multiplier), lifting through \(b\) further digits already forces the obstruction to be an integral carry class. This cutoff is sharp uniformly even at a fixed positive starting precision. In particular, the limiting invariant cokernel over \(\mathbb Z_p\) has exactly the abelianization's carry part.

This is a coefficient-precision result. It does not assert that a nonzero integral carry class descends, or that the curved model equals the analytic chart.

## 1. Descent over fixed coefficients

Let \(\Gamma\) be the downstairs free pro-\(p\) group in the explicit marked presentation and \(N\) the open normal subgroup with quotient \(Q\). The low-degree inflation–restriction sequence for the trivial finite coefficient module \(A_m\) is
\[
 0\longrightarrow \operatorname{Hom}(Q,A_m)
 \longrightarrow \operatorname{Hom}_{\rm cont}(\Gamma,A_m)
 \longrightarrow V_m
 \longrightarrow H^2(Q,A_m)\longrightarrow0,
\]
since \(H^2(\Gamma,A_m)=0\). This part does not require a choice of Schreier sections for transfers. On the finite bar chain complex for \(Q\), the universal coefficient sequence in degree two is
\[
 0\longrightarrow \operatorname{Ext}^1_{\mathbb Z}(Q_{\rm ab},A_m)
 \longrightarrow H^2(Q,A_m)
 \longrightarrow \operatorname{Hom}(M(Q),A_m)\longrightarrow0 .
\]
The exact sequence is natural in the coefficient module: the right arrow evaluates a cocycle on integral cycles, and its kernel is the extension term of the lower homology. No compatible choice of splitting of this sequence is needed. A summand \(\mathbb Z/p^u\) contributes \(A_m/p^u A_m\) to Ext and \(A_m[p^u]\) to Hom. This proves the size statements.

## 2. Image of a change of Witt precision

Fix a precision increase \(r\ge0\). From a single multiplier summand of exponent \(b_j\), the image in \(A_m[p^{b_j}]\) from precision \(m+r\) is
\[
 \operatorname{im}\bigl(A_{m+r}[p^{b_j}]\to A_m[p^{b_j}]\bigr)
 =p^{\max(0,m+r-b_j)}A_m.
\]
Indeed the equation \(p^{b_j}x=0\) upstairs is exactly that divisibility constraint on a representative. This image has order \(p^{\min(m,\max(0,b_j-r))}\). In contrast the map on the Ext term is surjective, because it is reduction on each quotient \(A_m/p^{a_i}A_m\). By naturality and exactness, the image of \(H^2(Q,A_{m+r})\) is the full inverse image of the multiplier-coordinate image just found: lift the image in Hom, then lift and subtract the remaining carry discrepancy in Ext.

The same reasoning applies to \(V_m\), not merely to its cokernel. A character downstairs at precision \(m\) lifts to precision \(m+r\) by assigning lifts to its finitely supported values in a convergent free pro-\(p\) basis. Thus its image in \(V_m\) also lifts, and after lifting a compatible obstruction from \(H^2\) one can correct by such a downstairs character. The criterion is necessary and sufficient.

When \(r\ge b\) every multiplier coordinate is killed in this image. For \(b>0\) and \(r=b-1\), a summand of exponent \(b\) still has a nonzero image of order \(p\) at any \(m\ge1\). Such an obstruction occurs for an actual invariant character by surjectivity in the first sequence. Taking limits gives exactly the carry term, not an additional suspended inverse-limit obstruction: the finite group obstruction systems are Mittag–Leffler, with the displayed stabilized image, and the images of downstairs characters reduce surjectively in the first sequence. Equivalently a compatible tower has multiplier coordinate zero and every integral Ext class reduces into the finite carry terms.

For \(Q=C_{p^a}\times C_{p^b}\), the multiplier has one generator of order \(p^{\min(a,b)}\) by the exterior-square calculation for abelian groups. This recovers the single commutator coordinate for \(a=b=1\), killed by one further digit; balanced higher powers give examples where finite obstructions survive many further digits but never integrally.
