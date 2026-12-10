# Topological type of the suspended finite-cover obstruction

December 10, 2026. Combine [the exact suspended quotient](https://github.com/eliottcassidy2000/math/commit/01069c68bd857cbc4ecb1a7495e98f6766dcad78) with [the Bockstein torsion threshold](https://github.com/eliottcassidy2000/math/commit/dae2c9eff032aa450867f075d91155092d4954b4). The obstruction is not just nonzero or torsion-free: its full separated \(p\)-adic module type can be given explicitly, and \(p\)-completion does not erase it. This concerns the protected ray axis of the explicit model only.

Write \(R=\mathbb Z_p\), \(E_r\) for simultaneous eigenfamilies for the first \(r\) eligible primes, \(F_r=E_r\cap\ker\rho_{r+1}\) for the successive complements, and \(B=c_0(J,R)\) for the blocked-prime base coefficients. Here \(\rho_i\) extends coefficients on the \(q_i\)-free indices by the transfer rate \(\lambda_i\), and \(J\) is the (countable) set of indices free of all tested primes. All norms are coefficient sup norms. Let \(\nu=\liminf_i v_p(\lambda_i)\). Set \(M=\varprojlim{}^1 E_r\) and \(\mathfrak c=2^{\aleph_0}\).

**Classification.** As a topological \(R\)-module:
\[
 M\simeq
 \begin{cases}
 c_0(\mathfrak c,R),&\nu=\infty,\\[2mm]
 c_0(\mathfrak c,R)\ \oplus\ (R/p^\nu)^{(J)},& \nu<\infty .
 \end{cases}
\]
The complement splitting is noncanonical; the torsion register is canonical. In particular \(M\) is separated and complete, contains no nonzero infinitely \(p\)-divisible element, and its torsion-free separated rank is continuum in both cases.

## Normalize the exact image before reducing

Put \(A=(\prod_r F_r)/c_0(F_r)\). Its quotient norm is
\[
 \|[f]\|=\limsup_{r\to\infty}\|f_r\|.
\]
The right side does not change when a norm-null sequence is added, and finite truncation attains the bound in the quotient norm. The product with sup norm is complete (all coordinates are integral and hence bounded), and the norm-null submodule is closed. The quotient is complete. Its integer norm filtration is exactly \(p^m A\): if the norm is at most \(p^{-m}\), all but finitely many coordinates have that bound because the norms are discrete. Discard the initial segment and divide each remaining coordinate by \(p^m\) inside \(F_r\), which is saturated as the kernel of integral linear equations in the ambient coefficient module. The converse is immediate.

The exact suspended calculation gives \(M=A/J_0(B)\), where \(J_0\) is the base contribution, with \(r\)-component of norm exactly \(|\lambda_{r+1}|_p\|b\|\) on \(b\in B\). If \(\lambda_i\to0\), it is zero in \(A\). Otherwise \(\nu<\infty\) and all but finitely many component maps take values in \(p^\nu F_r\). Discard those finitely many exceptions and divide by \(p^\nu\), defining an intrinsic normalized map
\[
 \iota:B\longrightarrow A,\qquad J_0=p^\nu\iota.
\]
This is an isometry: infinitely many tail valuations equal \(\nu\), and the others are no smaller. Therefore its image is closed and saturated. Reduction modulo \(p\) is injective on that normalized copy, since the norm filtration on both sides is exactly the \(p\)-power filtration.

## Lift a basis, with one summand already distinguished

For a complete torsion-free \(R\)-module with this discrete norm filtration, any choice of lifts of a vector-space basis modulo \(p\) gives a topological basis, in the sense of a completed direct sum. To see surjectivity, subtract the finite first digit, divide the remainder by \(p\), and repeat; each \(p\)-adic precision uses only finitely many basis elements. Injectivity follows by reducing the first nonzero digit. If a distinguished closed isometric copy of \(c_0(J,R)\) is present, start from its coordinate basis and complete the images to a basis of the ambient reduction. The resulting splitting preserves that copy.

Here
\[
 A/pA\cong
 \left(\prod_r F_r/pF_r\right)\Big/\left(\bigoplus_r F_r/pF_r\right).
\]
Indeed every finite-support residue family lifts to a norm-null sequence, and a sequence whose residues vanish can be divided pointwise by \(p\). Each \(F_r/pF_r\) is a nonzero countable set: a unit-norm example comes from the seed at \(q_{r+1}\) extended along the first \(r\) rates, and every residue family is finitely supported in a countable index set. The quotient has dimension exactly continuum. The upper bound is by cardinality. For the lower bound, choose one nonzero residue at each stage and a continuum of pairwise almost-disjoint infinite subsets of stages; their indicator families are linearly independent modulo finite support. Removing the countable-dimensional subspace \(B/pB\) in the finite-\(\nu\) case leaves the same dimension.

It follows that \(A\) is a completed free module of rank continuum, and when \(\nu\) is finite it splits as \(\iota(B)\oplus c_0(\mathfrak c,R)\). Quotienting by \(p^\nu\iota(B)\) proves the classification. Reducing \(M\) modulo \(p^m\) leaves the free residue register \((R/p^m)^{(\mathfrak c)}\) in either case, plus the torsion term reduced to exponent \(p^{\min(m,\nu)}\) if applicable. In particular the inverse-tower obstruction remains visible even after completion, unlike the uniquely divisible algebraic pullback-only quotient. This is a comparison of two exact additive model calculations, not identification of the two diagram categories.
