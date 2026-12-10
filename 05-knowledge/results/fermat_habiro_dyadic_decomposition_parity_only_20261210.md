# Dyadic decomposition boards: reciprocity constrains only the parity digit

This extends [the binary board theorem](https://github.com/eliottcassidy2000/math/commit/46e5b1c443f0905e887bc069c7e030560ae7e67d) and complements Parmenides's odd-prime realization. It supplies finite arithmetic coefficient inputs, not a geometric repair square.

Fix \(a\ge2\), \(R=\mathbf Z/2^a\), and \(E=R^r\). Prescribe nonzero inertia generator labels \(v_i\) spanning \(E\), and Frobenius labels \(w_i\bmod Rv_i\), for \(1\le i\le n\). Consider quotients of the product of the degree-\(2^a\) conductor fields at distinct primes \(q_i\) of exact depth \(v_2(q_i-1)=a\). The marked local pattern occurs in such a quotient with Galois group \(E\) if and only if
\[
          \sum_i\bar v_i\wedge\bar w_i=0
              \quad\text{in }\bigwedge\nolimits^2_{\mathbf F_2}(E/2E).
\]
The primes are to be chosen. The only possible ramified finite primes are the marked primes, and all are ramified because the \(v_i\) are nonzero. This statement does not prescribe splitting at 2 or infinity.

## 1. Exact transpose parity for the entire character menu

For each prime choose a surjective character \(\chi_i:(\mathbf Z/q_i)^\times\to R\). Define the off-diagonal readout \(A_{ji}=\chi_j(q_i)\). Then \(\bar A_{ji}=\bar A_{ij}\) by quadratic reciprocity: reduction of any such character modulo two is the quadratic character, and every \(q_i\) is \(1\bmod4\).

Conversely every off-diagonal menu satisfying that parity constraint can be realized. Suppose \(q_1,\ldots,q_k\) and their characters have been chosen. Set \(m=2^a\),
\[
 K=\mathbf Q(\mu_m),\quad
 L=K(q_1^{1/m},\ldots,q_k^{1/m}),\quad
 B=\mathbf Q(\mu_{2m})F_1\cdots F_k,
\]
where \(F_j\) is the degree-\(m\) conductor field at \(q_j\). Valuations at primes over the distinct odd \(q_j\) give independent Kummer classes over \(K\), so \(N=\operatorname{Gal}(L/K)\cong R^k\). The commutator subgroup of \(\operatorname{Gal}(L/\mathbf Q)\) is exactly \(2N\). Indeed, complex conjugation acts on \(N\) by inversion, yielding all of \(2N\) as commutators. The fixed field of \(2N\) is \(K(\sqrt{q_1},\ldots,\sqrt{q_k})\), abelian over \(\mathbf Q\), yielding the reverse inclusion. In particular
\[
                         L\cap B=K(\sqrt{q_1},\ldots,\sqrt{q_k}).
\]
One inclusion uses that \(B/\mathbf Q\) is abelian, and the other that the unique quadratic subfield of each \(F_j\) is \(\mathbf Q(\sqrt{q_j})\). For Kummer theory and the cyclotomic conjugation formula, see [Stevenhagen, *Kummer Theory and Reciprocity Laws*](https://websites.math.leidenuniv.nl/algebra/Stevenhagen-Kummer.pdf).

Pick the automorphism of \(B/K\) with the desired old-character evaluations on the \(F_j\) and nontrivial restriction to \(\mathbf Q(\mu_{2m})/K\). These choices are independent because the cyclotomic conductors \(2m,q_1,\ldots,q_k\) are pairwise coprime. Pick in \(N\) the vector of desired new-character evaluations at \(q_j\), using a chosen primitive \(\zeta_m\) for its coordinates. The two automorphisms restrict identically on \(L\cap B\) precisely when the pairwise parities agree. They thus give an element of the compositum Galois group. Chebotarev produces infinitely many rational primes with its Frobenius conjugacy class, and one chooses a prime above the new prime at which the actual Frobenius is the specified element. The cyclotomic restriction enforces depth \(a\). Reduction of \(\zeta_m\) at that prime defines \(\chi_{k+1}(u)\) by \(u^{(q_{k+1}-1)/m}=\bar\zeta_m^{\chi_{k+1}(u)}\) in the residue field. The Kummer Frobenius yields the desired evaluations in the reverse direction. This character is surjective, and the induction completes the menu.

## 2. Exact local realization

Let \(V\) be the matrix of columns \(v_i\) and \(W\) the matrix of arbitrary representatives \(w_i\). The desired local images are \(VA=W\) with \(A\) symmetric modulo two. As before a diagonal entry is invisible after reduction modulo the corresponding inertia line \(Rv_i\).

Reducing modulo two proves necessity by the binary matrix criterion. Conversely that criterion supplies a symmetric \(\bar A\) satisfying \(\bar V\bar A=\bar W\). Lift it arbitrarily to \(A_0\) over \(R\). The columns of \(W-VA_0\) are in \(2E\), and \(V(2R^n)=2E\) because \(V\) is surjective. Correct \(A_0\) by a matrix with entries in \(2R\); this preserves its mod-two symmetry and gives exact equality. Realize its off-diagonal menu by Section 1 and push the independent conductor coordinates to the columns \(v_i\).

There is no higher-digit reciprocity restriction. Already at depth two, take \(q_1=5,q_2=61\). The old quartic readout \(\chi_1(61)=0\), while \(5^{15}=-1\bmod61\) forces the reverse quartic readout to be \(2\bmod4\), whichever generator is chosen. Thus the local groups in the full \(R^2\) product are \(C_4\) at 5 and \(C_4\times C_2\) at 61, while both readouts have parity zero.

The exact dual upper and lower layers have different roles: parity lives in a quadratic abelian intersection, and all higher digits are free after matching at that intersection.
