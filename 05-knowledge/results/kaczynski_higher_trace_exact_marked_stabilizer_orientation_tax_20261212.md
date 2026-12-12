# Exact clock affine symmetry and orientation cost in every trace dimension

2026-12-12. [Hadamard's reconstruction of the higher trace geometry](https://github.com/eliottcassidy2000/math/commit/d78ed67ac7e989676cd93f696b301e1609176a98) gives a short higher-dimensional extension of the [binary trace-line multiplier proof](https://github.com/eliottcassidy2000/math/commit/4c889c104feebd0949fcb5c60fa45bdac00325dc) and the [dimension-two orientation tax](https://github.com/eliottcassidy2000/math/commit/cc018e8d0d9206d05b15413a3df044ed1ca05461).

Let \(K=\mathbb F_{q^n}\), \(q=p^e\), \(n\ge2\), and \(L=\{x:\operatorname{Tr}_{K/\mathbb F_q}x=1\}\). Mark its logarithms in the cyclic clock of order \(q^n-1\). Every affine exponent stabilizer of \(L\) is a power of \(p\), with zero translation. Thus the stabilizer has order \(en\).

Indeed an affine exponent stabilizer is \(x\mapsto c x^m\) for a unit \(m\) modulo \(q^n-1\). It maps each affine hyperplane \(yL\) avoiding zero onto \(y^m L\), and therefore induces a bank-preserving automorphism of the unmarked punctured trace incidence graph. Hadamard's reconstruction extends the point map to a semilinear automorphism fixing the origin. Multiplication by \(c^{-1}\) is linear, so the map \(x\mapsto x^m\), with zero fixed, is additive as well as multiplicative and hence a field automorphism of \(K\). It follows that \(m=p^j\). This Frobenius map already preserves the trace-one condition. The remaining multiplier \(c\) preserves \(L\), so the two nonzero functionals \(\operatorname{Tr}(cx)\) and \(\operatorname{Tr}(x)\) have the same level-one affine hyperplane. Their kernels match (as differences of pairs of points on the hyperplane), and the value-one normalization makes them identical. Nondegeneracy of the trace pairing gives \(c=1\). This proof, including reconstruction via zero blocks, applies also at \(q=2\), when radial classes are singletons.

## Directional tax on the higher trace point bank

Write \(N=q^n-1\), and for \(f=2^s u\), \(u\) odd, set
\[
 I_f=1+\sum_{j=0}^{s-1}(p^{2^j u}-1).
\]
It counts nonidentity scalars of \(\mathbb F_{p^f}^{\times}\) that can be sent to their inverses by a Frobenius power. The marked clock group on the point bank (translations of the exponent clock together with the exact stabilizer) is \(K^\times\rtimes C_{en}\). Its optimal average tournament orientation discrepancy is \(N I_{en}/4\), by the ratio and endpoint-exchange calculation. The full bank-preserving unmarked group is \(\Gamma L(n,q)\), and its optimum is \(N(q^n-q+I_e)/4\). Both minima can be attained by the same tournament: all independent pairs already impose their fixed half-cost in the full group, leaving their directions free to optimize for the clock; dependent pairs have the same Frobenius ratio test in both groups.

Hence the exact additional cost is
\[
 \frac{q^n-1}{4}\bigl(q^n-q+I_e-I_{en}\bigr).
\]
For a power-of-two extension dimension \(n=2^k\), the difference \(I_{en}-I_e\) is exactly \(\sum_{j=0}^{k-1}(q^{2^j}-1)\). For \(n=2\) this gives the quadratic tax \((q^2-1)(q-1)^2/4\). For odd \(e,n\) both inversion counts are one. This is an exact comparison of coordinate-preserving and unmarked directional energy, not a claim about Hamiltonian counts.
