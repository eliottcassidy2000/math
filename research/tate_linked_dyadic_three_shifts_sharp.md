# Dyadic linked calibration needs a third shift, exactly

The [two-shift odd-prime theorem](https://github.com/eliottcassidy2000/math/commit/97d2c8b97882f0645cd9c120bc1633924e62869a) leaves a genuine top-bit ambiguity at 2. In the same fully linked toric observation model, for rank \(g\ge2\), the exact number of **fixed shifted charts in addition to the baseline** is two modulo 2 and three modulo \(2^j\) for every \(j\ge2\).

## Why any two shifts fail at higher precision

Let \(S_1,S_2\) be any symmetric shifts and \(j\ge2\). Put \(A=I+2^{j-1}X\), where \(X\) ranges over \(g\)-by-\(g\) matrices over \(\mathbb F_2\); all these \(A\) are invertible. To preserve \(S_i\) the only condition is
\[
       X\bar S_i+\bar S_i X^{\mathsf T}=0.
\]
It is a symmetric zero-diagonal equation in characteristic two and thus imposes at most \(g(g-1)/2\) linear conditions. Two shifts leave dimension at least \(g\), so a nonscalar \(X\) survives. Such an \(X\) moves some symmetric matrix in the top bit: if it killed every rank-one \(ww^{\mathsf T}\), then \(Xw\) would be proportional to \(w\) for each \(w\ne0\), forcing a scalar. As before, positive lifts of \(M\) and \(AMA^{\mathsf T}\) turn this into distinct monomial charts with identical full paired finite data on the bank. Their first \(j-1\) bits agree, but their last bits need not.

## Three explicit kinds of shift suffice

Take \(I\), a positive symmetric lift \(D\) with irreducible reduction, and \(E=vv^{\mathsf T}+2I\) for any vector \(v\not\equiv0\bmod2\). A symmetric irreducible \(\bar D\) exists as in the odd-prime proof: multiplication by a field generator is self-adjoint for the trace pairing on \(\mathbb F_{2^g}\). That pairing is nonalternating because \(\operatorname{Tr}(x^2)=\operatorname{Tr}(x)\) is not identically zero. It admits an orthonormal basis: splitting unit vectors leaves at worst hyperbolic planes and a unit line, and a unit line plus one hyperbolic plane has orthonormal basis \((1,1,0),(1,0,1),(1,1,1)\) in those coordinates. Add a large even multiple of \(I\) to a symmetric integral lift of the resulting multiplication matrix.

Preserving \(I,D\) makes \(A\) a symmetric involution in the cyclic algebra \(R[D]\) for \(R=\mathbb Z/2^j\), with field reduction. Hence \(A\equiv I\bmod2\). Write \(A=I+2B\) there. For \(j\ge3\), \(B(B+I)\equiv0\bmod 2^{j-2}\). Modulo 2 one of the factors must vanish and the other is invertible, so \(A\equiv\pm I\bmod 2^{j-1}\). For \(j=2\) the same conclusion already holds. Thus two shifts read the first \(j-1\) bits without choosing a pointwise toric label.

Write \(A=\pm I+2^{j-1}C\) with \(\bar C\in\mathbb F_2[\bar D]\) symmetric. Preserving \(E\) is equivalent to \(\bar Cvv^{\mathsf T}=vv^{\mathsf T}\bar C\), hence \(\bar C\) preserves \(\mathbb F_2 v\). In the field multiplication algebra, only scalars preserve any such line. It follows that \(A\) is scalar, and orthogonality makes its square equal to one, so it acts trivially on the entire inertia matrix modulo \(2^j\).

Modulo 2, \(I,D\) alone force \(A=I\) (the field has only one square root of 1). For any single symmetric matrix \(S\) over \(\mathbb F_2\), there is a nonidentity isometry in rank at least two. If \(S\) is degenerate, use a nontrivial shear into its radical, or any invertible map for \(S=0\). If it is nondegenerate, pick a nonzero isotropic vector \(v\) (the norm is linear in characteristic two) and use the transvection \(x\mapsto x+(x^{\mathsf T}Sv)v\). Taking its transpose yields the needed congruence stabilizer. A nonidentity map over \(\mathbb F_2\) moves some rank-one symmetric form, proving the one-shift lower bound modulo 2.

In rank two, take \(D=\begin{pmatrix}2&1\\1&3\end{pmatrix}\), \(E=\operatorname{diag}(3,2)\). Direct enumeration at \(j=1,2,3,4\) gives respectively \(1,4,8,8\) common stabilizers of \(I,D\), falling to \(1,2,4,4\) after \(E\); in the three-shift column all are scalar. This concerns a linked tame chart at coefficient 2 (so the residue characteristic is odd), not independent probes or global heights.
