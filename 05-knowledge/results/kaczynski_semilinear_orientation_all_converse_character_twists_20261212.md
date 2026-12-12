# Complete converse-character optimization for semilinear point symmetry

2026-12-12. [Hadamard's determinant exception](https://github.com/eliottcassidy2000/math/commit/3d927b893d94de924d532f958b068c1fcffa0742) is part of a full classification. On the nonzero points of \(\mathbb F_q^n\), \(n\ge2,\ q=p^e\) odd, allow a fixed sign character of \(\Gamma L_n(q)\) to trigger converse. Minimize the average orientation disagreement over all starting tournaments and all sign characters. If \(e\) is even, the Frobenius parity character gives a genuine improvement **in every dimension**, saving exactly \((q^n-1)/2\) disagreements over the untwisted optimum; a determinant twist cannot improve on it. If \(e\) is odd, the only improvement is the known dimension-two case \(q\equiv3\bmod4\).

A sign character is a product of the quadratic determinant character and, if available, Frobenius parity. In fact transvections have odd order and generate the special linear group, forcing the determinant description on the linear factor. The field automorphisms act trivially on the quadratic determinant character. As usual an unordered pair orbit is free of discrepancy exactly when the sign character agrees with the endpoint-permutation sign on its set stabilizer. A mismatch then costs one half per physical edge, whereas a matching stabilizer gives an exactly oriented orbit.

## Independent pairs

If dimension is at least three, a pointwise fixer can realize a nonsquare determinant on a complementary axis, so any nontrivial determinant factor fails. A pure Frobenius parity factor also fails: extend the pair to a basis, and apply an odd Frobenius exponent in that basis while fixing both points. The trivial character fails on a linear endpoint swap. Thus all characters incur half cost here.

In dimension two, a pointwise fixer of the basis pair is Frobenius in that basis, so any nontrivial parity factor fails. Without a parity factor, exchanging the basis vectors introduces determinant \(-1\). Exactly the quadratic determinant factor when \(q\equiv3\bmod4\) matches this sign. This recovers Hadamard's exception.

## Dependent pairs and the parity gain

For a pair \((x,ax)\), every determinant factor fails: a complementary linear direction can be rescaled by a nonsquare while fixing both points. For the untwisted action, the bad nonidentity ratios are those inverted by some Frobenius power. With \(e=2^s u\), \(u\) odd, their number is
\[
 I_e=1+\sum_{j=0}^{s-1}(p^{2^j u}-1).
\]
This is the [norm-one count](https://github.com/eliottcassidy2000/math/commit/cc018e8d0d9206d05b15413a3df044ed1ca05461).

Now let \(s>0\) and use Frobenius parity alone. A ratio of odd Frobenius period is bad, since an odd exponent fixes both points. For an even period \(\ell\), pointwise stabilizers are even, but an exchanger, if it exists, uses an exponent congruent to \(\ell/2\bmod\ell\). Therefore it is bad precisely for invertible ratios of period divisible by four. The odd-period ratios are the nonidentity elements of \(\mathbb F_{p^u}^{\times}\), numbering \(p^u-2\). The invertible ratios with dyadic valuation at least two contribute \(\sum_{j=1}^{s-1}(p^{2^j u}-1)\), by removing the first norm-one layer and the shared \(\pm1\) from the untwisted count. Thus the parity character's bad-ratio count is exactly \(I_e-2\).

Combining both classes gives the optimum, with \(N=q^n-1\):
- \(e\) even: \(N(q^n-q+I_e-2)/4\), using Frobenius parity alone.
- \(e\) odd, \(n=2\), \(q\equiv3\bmod4\): \(N(q-2)/4\), using quadratic determinant alone.
- All other odd-\(e\) cases: \(N(q^n-q+1)/4\), using no twist.

For \(q=9,n=2\), the minimum drops from 1500 to 1460. The saving comes from the dependent norm-one ratios of period two; no independent-pair saving is possible in this case. Each assertion concerns a character chosen once for the whole group, not a converse selected separately for each comparison.
