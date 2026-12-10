# Exact one-digit lifting defect for unimodular prime-order toric matchers

Let \(p\) be odd. Fix an order-\(p\) action \(G\) on a \(\mathbf Z_p\)-lattice \(L=T^u\oplus I^v\oplus P_{\mathrm{reg}}^w\) of rank \(g\), with notation as in the [prime-order label census](fermat_prime_order_toric_label_and_matcher_20261210.md). Let \(N:L^\vee\to L\) be a unimodular symmetric monodromy with \(GNG^T=N\). Define
\[
 \mathscr C_r=\{A\bmod p^r: A N A^T=N,\ AG=GA\},\qquad
 H_r=\operatorname{im}(\mathscr C_\infty\longrightarrow \mathscr C_r),
\]
where \(\mathscr C_\infty\) is the exact integral commuting isometry group. These are the possible **diagonal monodromy/descent comparisons**, as opposed to the stabilizer of any one Frobenius unit label. With unimodular inertia every finite symplectic comparison already has zero lower-left block, so this distinction is only the additional unit-label equation.

**Theorem.** At every \(r\ge2\), exactly a fraction \(p^{-uv}\) of \(\mathscr C_r\) lifts one level further, and a lift by one level exists if and only if an integral lift exists. Put
\[
 t=\binom u2+\binom{v+1}2,\qquad c=\frac{\binom g2-t-(p-1)uv}{p},\qquad d=t+c.
\]
Then
\[
 [\mathscr C_r:H_r]=p^{uv},\qquad
 \#\mathscr C_r=\#H_1\,p^{(r-1)d+uv}.
\]
Each extendible element of \(\mathscr C_r\) has \(p^{d+uv}\) lifts in \(\mathscr C_{r+1}\), of which \(p^d\) are themselves integrally liftable. This holds also with regular summands present. It counts comparisons, not distinct arithmetic labels.

## 1. There is only one potentially bad digit

By the previously calculated Smith factors of the adjoint commuting operator, any commuting matrix modulo \(p^r\) has a lift to the exact integral matrix centralizer that agrees modulo \(p^{r-1}\). The lift \(A_0\) of an element of \(\mathscr C_r\) is invertible and \(A_0 N A_0^T=N\bmod p^{r-1}\). Its inverse-square-root correction on the left is integral, agrees with the identity modulo \(p^{r-1}\), and commutes with \(G\), because \(A_0 N A_0^T N^{-1}\) does. This yields an exact commuting isometry. Thus every member of \(\mathscr C_r\) agrees with some integral isometry one digit down, and the image of \(\mathscr C_{r+1}\to\mathscr C_r\) is \(H_r\).

The kernel of \(\mathscr C_r\to\mathscr C_{r-1}\) is the additive group of \((\mathfrak o_N/p)^G\), where \(\mathfrak o_N=\{B:BN+NB^T=0\}\): an element is \(I+p^{r-1}B\) and its defining equations are linear because \(2r-2\ge r\). The integrally liftable part of this kernel is the reduction of \(\mathfrak o_N^G\). For the latter assertion use the Cayley transform with parameter \(p^{r-1}B/2\) for one direction. Conversely, the inverse Cayley transform of an exact lift which is identity modulo \(p^{r-1}\) is an exact commuting skew parameter divisible by \(p^{r-1}\). The argument works also for the reduction \(H_2\to H_1\), whose kernel lies at depth one.

## 2. The alternating square counts the defect

Because \(N\) is unimodular, \(B\mapsto BN\) identifies the skew Lie lattice with \(\bigwedge^2 L\) equivariantly (odd \(p\)). The only new tensor calculation beyond the symmetric census is
\[
 \bigwedge\nolimits^2 I\simeq T\oplus P_{\rm reg}^{(p-3)/2}.
\]
Indeed the unordered pairs of distinct elements of the regular basis have orbits of length \(p\); on their oriented wedge basis the induced signs multiply to plus around each cycle, since \(G^p=1\). Thus \(\bigwedge^2 P_{\rm reg}\) is free over \(\mathbf Z_p[C_p]\) of rank \((p-1)/2\). The augmentation contraction \(x\wedge y\mapsto \varepsilon(x)y-\varepsilon(y)x\) maps onto \(I\) and has kernel \(\bigwedge^2 I\), by any integral abelian splitting of augmentation. A surjection from a regular-free module to \(I=P_{\rm reg}/(\sum G^i)\) can be reduced by free basis operations to the quotient map on a single coordinate: one image must be a unit in this local cyclotomic ring. The kernel in that coordinate is the norm ideal \(T\). This gives the formula.

Using also \(I\otimes I=T\oplus P_{\rm reg}^{p-2}\) and that tensoring by the regular lattice gives free summands, \(\bigwedge^2 L\) decomposes into exactly \(t\) trivial, \(uv\) cyclotomic, and \(c\) regular summands. A cyclotomic summand contributes no rational invariants but one fixed vector modulo \(p\); the trivial and regular summands contribute one each in both settings. Thus the integral invariant lattice has rank \(d\) and the mod-\(p\) invariant space has dimension \(d+uv\).

The index and the counts follow from the last-digit kernel and the preceding reduction statement. Equivalently, the last-digit lift obstruction is the Bockstein quotient
\[
(\mathfrak o_N/p)^G/\bigl(\mathfrak o_N^G/p\bigr)
   \simeq H^1(C_p,\mathfrak o_N)[p]
   \simeq \mathbf F_p^{uv}.
\]
This identifies the obstruction without choosing a projection or a split eigenbasis. The defect lives in alternating cross directions, not automatically in the full arithmetic label; [the truncated two-summand example](fermat_truncated_odd_toric_recovery_sharp_two_cyclotomic_20261210.md) shows that some of these directions can change a label.

## 3. Rank-five check

For the rank-five example at \(p=3\), \(u=1,v=2,w=0\), so \(t=3,c=1,d=4\). Among the \(3^{10}=59{,}049\) alternating matrices modulo three, direct multiplication with the example's displayed \(N,G\) gives exactly \(3^6=729\) commuting last-digit directions. Of these \(3^4=81\) integrate at that same digit. Thus one ninth of finite diagonal comparators continue one level, despite the rational centralizer having a perfectly good integral Lie lattice.

The unimodular assumption matters: with nonunimodular inertia a finite matcher can have a nonzero lower-left symplectic block, and the full count can depend on the Frobenius unit parameter.
