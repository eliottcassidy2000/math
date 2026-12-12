# Joint probability for both marked wild twin planes to lift

2026-12-12. In [Weil's twelve-vertex mixed chart](https://github.com/eliottcassidy2000/math/commit/18b23158b3b6e6f14d020a614e6b1683307a9351), a prescribed rank-two seed on one of the two free symplectic planes lifts with probability \(1/217\). For the **same fixed** odd representative and the **same** Haar even balanced target, the probability that both complementary free-plane seeds lift is instead
\[
\boxed{\frac{23}{73997}}.
\]
The two tests are not independent. The quotient split condition is shared, and the balance tests use two scalar eigenvalues that share one residue modulo the split depth.

Use Weil's notation \(K=\left(\begin{smallmatrix}aI&B\\B^*&bI\end{smallmatrix}\right)\), \(\delta=b-a\), and \(w\) the Haar balance coupling. The prescribed quotient planes both split precisely when \(v_2(B)>j=v_2(\delta)\), up to the measure-zero coincident scalar case. This event at depth \(j\) has Haar probability \(32^{-j-1}\). On it, let \(U_1,U_2\) denote the two unique orthogonal integral symplectic planes and \(c_1,c_2\) their scalar restrictions. In the Hensel-split normalized operator \(2^{-j}(K-aI)\), their restrictions have different reductions, so \(v_2(c_2-c_1)=j\). The planes and the scalar difference depend only on \(\delta,B\), while \(c_1\) is Haar uniform as the common translation \(a\) varies.

The two plane lifts are graphs of even functionals along the balance vector \(e\). The two restrictions \(w|_{U_i}\), expressed through the symplectic pairing, are independent Haar pairs conditional on \(K\), since \(U_1\oplus U_2\) is an integral direct sum. Thus both graphs lift with conditional probability \(2^{-4}2^{-2(v_2(c_1)+v_2(c_2))}\). They are orthogonal simultaneously: the graphs lie in \(e^\perp\), where adding \(e\) does not change their pairings. Their orthogonal self-adjoint projectors therefore coexist and commute. Either scalar vanishing exactly has Haar measure zero and can be handled by requiring its corresponding coupling to vanish.

For a fixed difference of valuation \(j\), if \(v_2(c_1)=k<j\), both valuations are \(k\), with probability \(2^{-k-1}\). With remaining probability \(2^{-j}\), scale both by \(2^{-j}\): exactly one of the resulting scalars is even, and its valuation \(r\ge1\) has probability \(2^{-r}\), since the difference is odd. Averaging gives the simultaneous balance factor
\[
Q(j)=\frac1{16}\left(\frac12\sum_{k=0}^{j-1}32^{-k}
 +32^{-j}\sum_{r\ge1}2^{-3r}\right)
=\frac1{16}\left(\frac{16}{31}+
 \left(\frac17-\frac{16}{31}\right)32^{-j}\right).
\]
The empty sum is zero at \(j=0\); in particular at that depth the balance factor is \(1/112\), not \((1/7)^2\). The two geometric series for \(\sum_j32^{-j-1}Q(j)\) yield
\[
\frac{1}{31^2}+\frac{2}{1023}\left(\frac17-\frac{16}{31}\right)=\frac{23}{73997}.
\]
If the target also kills the chosen symplectic partner of \(e\), then \(w=0\) and both seeds lift behind the same \(1/31\) quotient test. This is an overlap law in the fixed-representative odd-weight chart; it does not range over varying representative blocks or sign-valued tournaments.

The archival design is the same marked-session transfer: the March seam read keeps the two chosen planes labeled, the June baseline split isolates a common translation from its defect, and the September exact-boundary method uses the integer valuation before averaging. Those are mathematical analogies; there is no deduction here about an absolute shtuka.
