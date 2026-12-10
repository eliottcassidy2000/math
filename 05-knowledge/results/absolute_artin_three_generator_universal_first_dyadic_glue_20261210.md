# Three generator axes make one-bit Frattini glue universal

December 10, 2026. Extends the [first-dyadic Frattini rank program](https://github.com/eliottcassidy2000/math/commit/fdcd1d6a11c1419c7a86cd0a7e67132989d06305), the [abelian and cyclic-index-two cases](absolute_artin_metacyclic_index_two_first_dyadic_rank_20261210.md), and [one-bit sharing for direct products](https://github.com/eliottcassidy2000/math/commit/e052218fe047f60d9daa6948760feb22659ca00d). This is a theorem for finite integral Artin comparison lattices, not analytic descent on a Gestalt.

Let \(G\) be **any** finite 2-group with Frattini rank \(r\ge3\), and let \(\mu_\Phi(G)\) be the least \(\mathbf Q_2\)-dimension of a representation of \(G\) faithful on \(\Phi(G)\), or zero when \(\Phi=1\). In the test of integral proper-subgroup splitting, residual nonsplitting modulo 2, and residual faithfulness on \(\Phi\), the sharp minimum total rank is
\[
                         \boxed{2^r+r-1+\mu_\Phi(G).}
\]
Only one half-vector is needed, even when the central Frattini involutions have high rank and the minimal rational detector has many components.

The known lower bound is the sum of the saturated fixed-lattice rank \(2^r+r-1\) (the elementary quotient test) and the rational representation cost \(\mu_\Phi(G)\) on its complementary sector. The point is that for \(r\ge3\) one can always attain both in a single integral lattice.

## Four characters make an invisible-to-coboundaries invariant bit

Use the sharp [first-nonzero-block extension](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md) \(E_0\), inflated from \(G/\Phi\). It sits in the coordinate lattice \(B\) with invariant coordinates \(u_j\) and sign coordinates \(x_\chi\); in block \(j\) impose \(u_j\equiv\sum_{\chi\in B_j}x_\chi\bmod2\), and augment by \(\sum_j u_j\). Every coboundary \((g-1)e\bmod2E_0\) lies in the discrepancy space \(V=2B/2E_0\), since sign differences are even in every ambient coordinate.

Choose the four characters
\[
 e_1^*,\quad e_1^*+e_2^*,\quad e_1^*+e_3^*,\quad e_1^*+e_2^*+e_3^*
\]
of the first block. Let \(w\) have those four \(x\)-coordinates equal to 1 and all remaining \(x\)'s and \(u\)'s zero. It is integral in \(E_0\) and augmentation zero. For every \(g\), the sum of the four \(\chi(g)\)'s vanishes modulo 2, so the half of \((g-1)w\) satisfies the block parity constraints: \(w\bmod2E_0\) is invariant. But its image in \(B/2B\) is nonzero, hence \(w\bmod2E_0\notin V\). Thus **no nonzero multiple of this glue bit is a residual coboundary in the coarse lattice**, irrespective of the generator.

This particular way of choosing the bit has an exact threshold. At \(r=2\), first-block invariance tests on the two characters \(e_1^*,e_1^*+e_2^*\) force both coordinates even, and second-block invariance forces its one coordinate even too; then the \(u\)-coordinates are even. Every invariant residue is already in \(V\). The four-character affine plane is specifically what changes at three axes.

## Attach a minimal rational detector

For nontrivial \(\Phi\) choose a minimal rational detector and decompose it as a direct sum of irreducibles \(W_i\); choose stable integral lattices \(L_i\) in them. Every nonzero \(L_i/2L_i\) has a nonzero invariant \(v_i\): for the action of the 2-group on its underlying finite binary set, every non-singleton orbit has even size, and zero is fixed, forcing at least one other fixed vector. Choose integral lifts and write \(L=\bigoplus L_i\), \(v=(v_i)\).

Adjoin only \((w,v)/2\) to \(E_0\oplus L\). This is stable, has augmentation zero on the adjoined vector, and preserves the integral frames from \(E_0\) over all proper subgroups. Let \(z\) be any order-two element of \(Z(G)\cap\Phi(G)\). On each \(W_i\) it acts by one sign, by rational irreducibility. A nonidentity such \(z\) acts by \(-1\) on some summand, since the detector is rationally faithful. Its difference on the half-vector equals the unglued vector with coarse coordinate zero and detector coordinates \(-v_i\) on the negative summands, zero on the others. This is nonzero in the glued reduction: the only added binary relation has coarse coordinate \(w\ne0\). Thus the reduced action detects every central order-two Frattini element. This implies faithfulness on all of \(\Phi\): a nontrivial kernel intersection would be a nonzero normal subgroup of the 2-group, hence would contain a nonidentity central element by the class equation for conjugation on it, and therefore a central involution.

A global fixed vector mod 2 must lie in the unglued coset, because some central involution has nonzero difference on the half-vector and acts trivially modulo 2 on the unglued residues. For an unglued representative \((e,l)\), invariance under any \(g\) says
\[
 ((g-1)e,(g-1)l)\equiv\lambda_g(w,v)\pmod{2(E_0\oplus L)}.
\]
The left coarse coordinate lies in \(V\), while \(w\notin V\), so every \(\lambda_g\) is zero. Therefore a fixed augmentation-one frame would already exist in \(E_0/2E_0\), contrary to construction. If \(\Phi=1\), no detector or glue is needed.

This proof needs no commutativity, no presentation of \(G\), and no assumption that the detector at the optimum already sees the involutions modulo 2. It isolates the third-axis gain as a four-character circuit in the coarse coefficient lattice, independent of the size of the residual detector.
