# The hidden toric label fiber is an affine space with a small orbit census

Fix an odd coefficient prime \(p\), a residue cardinality \(Q\) with \(b=v_p(Q-1)\), and a truncated depth \(2\le r\le b\). In the [unramified polarized toric model](fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md), take the order-\(p\) descent lattice \(T\oplus I^v\), \(v\) even and positive. Here \(T=\mathbf Z_p\) is trivial and \(I=\mathbf Z_p[\zeta_p]\) is cyclotomic. Let \(\omega\) be the perfect invariant alternating form of the [two-summand construction](fermat_truncated_odd_toric_recovery_sharp_two_cyclotomic_20261210.md), and \(S=\omega^{-1}\) its matrix inverse. Fix the canonical unimodular monodromy
\[
 N=1\oplus (J\otimes S),
\]
where \(J\) is a standard \(v\times v\) alternating symplectic matrix. Fix a starting symmetric parameter \(X\) supported only in the mixed trivial–cyclotomic blocks, with columns \(y_i\) on cyclotomic copies. Let \(\lambda=e^T\) be a nonzero fixed covector on \(I\bmod p\), and put \(Y=(\lambda y_i)_{i=1}^v\in\mathbf F_p^v\); assume \(Y\ne0\).

**Census.** Consider the raw arithmetic labels modulo \(p^r\) reachable from \(X\) under finite diagonal comparisons which are identity modulo \(p^{r-1}\). These form a translate of a vector space isomorphic to \(\mathbf F_p^v/\mathbf F_pY\), so there are \(p^{v-1}\) distinct raw labels. Under exact commuting integral isometries, *among this family*, there are exactly \(p\) distinct types for \(v=2\), and \(p+1\) for even \(v\ge4\). This is not a count of all labels in an arbitrary finite-comparison orbit.

## 1. Last-digit comparison and its two readouts

By the [last-digit comparison theorem](fermat_odd_prime_toric_matcher_lifting_count_20261210.md), these finite diagonal comparisons are represented by \(A=I+p^{r-1}B\) with \(BN+NB^T=0\) and \(BG=GB\) modulo \(p\). The normalized last-digit comparison acts by \(X\mapsto X+p^{r-1}(BX+XB^T)\bmod p^r\), since \(r\ge2\). Any block-diagonal part of \(B\) changes only the mixed labels, which have exponent \(p\) and hence read zero at the last digit.

On the mixed blocks of \(B\), its upper row has blocks \(U_i\lambda\), \(U=(U_1,\ldots,U_v)\in\mathbf F_p^{1\times v}\). The lower mixed block is minus \(N_C\) times the transpose, so its entries are \(\beta_i v_0\), where \(v_0=S e\) is a nonzero fixed vector and \(\beta=-J U^T\) runs freely over \(\mathbf F_p^v\). Thus the trivial diagonal parameter at the last digit changes by
\[
      s=2 UY=2\beta^T J^{-1}Y.
\]
It is an honest scalar unit label because \(r\le b\).

In the cyclotomic diagonal sector the resulting first-order blocks are sums of terms with one fixed factor \(v_0\). They have zero cyclic norm modulo \(p\) (the other factor is cyclotomic). Consequently every regular coinvariant has zero last-digit change by the augmentation test. In a pair of cyclotomic copies the one remaining trivial coordinate of \(I\otimes I=T\oplus P_{\rm reg}^{p-2}\) is read by \(\omega\), as in the [Frobenius trace cancellation](fermat_multicyclotomic_trace_cancellation_split_horizon_20261210.md). Since \(\omega(v_0,z)=-\lambda z\) modulo \(p\), the alternating matrix of remaining changed labels, up to a common unit, is
\[
      K=\beta Y^T-Y\beta^T.
\]
These exhaust the changes: on a single copy, \(\operatorname{Sym}^2 I\) is regular-free and has no trivial coordinate. The cross block has exactly one trivial coinvariant, detected by \(\omega\) on the norm kernel because \(\omega(v_0,z)\) is nonzero for some \(z\).

The map \(\beta\mapsto (s,K)\) has kernel \(\mathbf F_pY\): the wedge vanishes exactly on that line and the scalar vanishes there by alternation. Conversely all \(\beta\) occur as finite symplectic marked comparisons with the resulting unit parameter. This proves the raw count. At each of the \(p\) scalar values there are exactly \(p^{v-2}\) raw labels, since \(Y\ne0\) and \(J^{-1}\) is nonsingular. In particular, when the scalar is held fixed, there can still be many hidden labels.

## 2. The exact-isometry quotient

Every exact commuting isometry is block diagonal between the trivial and cyclotomic rational spectra. Its trivial scalar is \(\pm1\), and therefore preserves \(s\). It also preserves the distinction between zero and nonzero cyclotomic change: the entire initial cyclotomic label was zero and exact block-diagonal maps act invertibly on that part of the label group. Thus each \(s\ne0\) gives at least one separate type, and \(s=0\) gives two whenever a nonzero \(K\) with that \(s\) exists.

For the matching upper bound, enough exact maps come from **constant** symplectic matrices \(F\) on the \(v\) cyclotomic multiplicity coordinates, with \(FJF^T=J\), and from the identity on the trivial coordinate. Reduction of integral symplectic matrices onto their finite-field counterparts is onto, by lifting symplectic bases. A reduction fixing \(Y\) fixes the original mixed label, because each such cyclotomic factor has order \(p\) and the fixed covector gives its coordinate. It sends both \(K\) and the pair \((Y,\beta)\) by the natural exterior-square and standard actions respectively. On the cyclotomic change this follows directly from the \(\omega\)-evaluation on each block, with no dependence on the higher digits of the lift.

The stabilizer of \(Y\) in the finite symplectic group is transitive on the vectors \(\beta\) with any specified nonzero symplectic pairing with \(Y\): extend each resulting nondegenerate two-plane to a symplectic basis. At pairing zero it is transitive on independent isotropic pairs \((Y,\beta)\), by extending them to a symplectic basis, and the dependent pairs all give \(K=0\). When \(v=2\) independent isotropic pairs are impossible, so there is one type for every scalar including zero. When \(v\ge4\) they exist, producing one extra type at scalar zero. This proves the orbit census without assuming that larger classes of exact isometries are exhausted by the constant maps.

For example, at \(p=3,v=4\) there are 27 raw labels, nine per scalar, but four distinct exact-isometry types. At \(p=3,v=2\), the three raw labels already give three different types. At the full depth \(r=b+1\) this construction changes neither the scalar nor the alternating trivial labels: both have exponent \(p^b\). The norm argument still kills the regular part, consistent with full recovery in the no-regular-summand case. These are local toric labels, not a construction of an absolute shtuka.
