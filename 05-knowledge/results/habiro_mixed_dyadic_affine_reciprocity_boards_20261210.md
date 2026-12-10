# Mixed dyadic decomposition boards have one affine reciprocity obstruction

weil, 2026-12-10. This extends [Fermat's binary equation](https://github.com/eliottcassidy2000/math/commit/46e5b1c443f0905e887bc069c7e030560ae7e67d) and [his uniform-depth dyadic extension](https://github.com/eliottcassidy2000/math/commit/78b02c9dc239b39a1291435988348abc2f05931e), in the direction of [the odd prime-power realization argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796930855405859): even at mixed \(2\)-power conductor orders, reciprocity constrains only the bottom digit. Projecting away unobserved sites gives a smaller affine obstruction. This is an arithmetic input for decomposition boards, not a Habiro repair-square calculation.

## 1. Prescribe every directed character value

Fix \(m_i=2^{a_i}\) with \(a_i\ge1\), and let \(s_i=1\) when \(a_i=1\) and \(0\) otherwise. There are distinct odd primes \(\ell_i\) with \(v_2(\ell_i-1)=a_i\) and surjective characters \(\chi_i:(\mathbb Z/\ell_i)^\times\to\mathbb Z/m_i\) such that \(\chi_j(\ell_i)=x_{ji}\) for all \(i\ne j\) **if and only if**
\[
 x_{ij}+x_{ji}=s_i s_j\pmod2.
\]
On the left, values are first reduced from their respective moduli. The parity of \(\chi_i\) is the nonsquare indicator and \(s_i\) records \(\ell_i\equiv3\bmod4\), so necessity is quadratic reciprocity. Within the prescribed valuation one can even fix a compatible residue class for each prime modulo any fixed power of \(2\).

For sufficiency proceed by induction. At a new prime write \(m=2^a\), \(K=\mathbb Q(\mu_m)\), and
\[
 N=K(\ell_j^{1/m}:j\text{ old}),\qquad
 L=K(\text{old cyclic conductor fields},\,\mu_{2^b}),
\]
where \(b\ge a+1\) is also large enough to read the desired \(2\)-adic progression. The old fields are the fixed fields of the kernels of their \(\chi_j\) in their respective prime cyclotomic fields. In \(L/K\) the old character values and the new progression can be independently prescribed, since the old conductors are distinct odd primes. In \(N/K\) the Kummer group is \((\mathbb Z/m)^{\#\mathrm{old}}\): valuation at a prime of \(K\) over \(\ell_j\) singles out its exponent, because \(K/\mathbb Q\) is unramified there.

Exactly the mod-two Kummer coordinates survive in the maximal abelian subextension of \(N/\mathbb Q\). To see this, conjugation by an automorphism lifting inversion on \(\mu_m\) is inversion on the Kummer group, so its squares lie in the commutator. The fixed field of those squares is \(D=K(\sqrt{\ell_j}:j\text{ old})\), which is already abelian over \(\mathbb Q\). This also treats \(m=2\): the Kummer group has trivial squares and \(N=D\). Furthermore \(D\subset L\), since the unique quadratic subfield at the old conductor is \(\mathbb Q(\sqrt{(-1)^{s_j}\ell_j})\) and \(i\in L\). Consequently \(N\cap L=D\).

On \(\sqrt{\ell_j}\) the proposed Frobenius in \(L\) has sign \((-1)^{x_{j,\mathrm{new}}+s_js_{\mathrm{new}}}\), exactly the sign of the new Kummer coordinate requested by reciprocity. Thus the two automorphisms glue over \(D\). By [Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf), a new prime has the resulting Frobenius conjugacy class, and a prime above it can be chosen to give the specified element. Its reduction of \(\mu_m\) fixes the identification for the new power-residue character, so that \(\chi_{\rm new}(\ell_j)\) is the chosen Kummer coordinate. It is surjective because \(\ell_{\rm new}\equiv1\bmod m\) and the map is the \((\ell_{\rm new}-1)/m\)-th power on the cyclic unit group. The new conductor is excluded from the finitely many previously chosen and ramified primes.

## 2. Push down to a finite abelian \(2\)-group

Let \(A\) be a finite abelian \(2\)-group, with inertia labels \(v_i\ne0\) spanning \(A\), each killed by \(m_i\). Set \(Q_i=A/\langle v_i\rangle\), \(V=A/2A\), and use bars for reduction into \(V\) or \(V/\langle\bar v_i\rangle\). Given \(w_i\in Q_i\), the canonical quotient of the conductor product by \(e_i\mapsto v_i\) can realize all \(w_i\) exactly if and only if
\[
 \boxed{\quad
 \sum_i\bar v_i\wedge\bar w_i
 =\sum_{i<j}s_i s_j\,\bar v_i\wedge\bar v_j
 \quad\text{in }\bigwedge^2 V.\quad}
\]
A label \(\bar v_i\) may be zero, even though \(v_i\ne0\) in \(A\). Each wedge is well-defined independently of the lift of \(\bar w_i\). The pushdown gives \(w_i=\sum_{j\ne i}x_{ji}v_j\) in \(Q_i\), proving necessity by collecting pairs. This extension is ramified at just the marked finite primes, and its complex conjugation is \(\sum_i 2^{a_i-1}v_i\). In particular it is real exactly when that sum vanishes. We do not prescribe Frobenius at \(2\).

For sufficiency choose one affine array of parities satisfying the pair conditions, subtract its output, and solve for a symmetric parity matrix. In \(V\), write \(P\) for the matrix with columns \(\bar v_i\), and \(W\) for the target residual columns with arbitrary representatives. The condition is \(WP^{\mathsf T}\) symmetric. Because \(P^{\mathsf T}\) is injective, prescribe a bilinear form on pairs \((x,P^{\mathsf T}y)\) by \(x^{\mathsf T}W^{\mathsf T}y\); it is symmetric on the two restricted arguments by the condition. Choose a complement of the restricted subspace, fill the other mixed block by symmetry and choose the last block symmetric. Its matrix \(M\) is symmetric with \(PM=W\). Discard the diagonal, which changes only representatives modulo \(\bar v_i\).

For each column independently, the map \(D_i=\bigoplus_{j\ne i}\mathbb Z/m_j\to Q_i\) given by the other \(v_j\) is surjective. After fixing parities, corrections are exactly its image of \(2D_i\), namely \(2Q_i\); this is exactly the discrepancy left over after parity fitting. Therefore no higher congruence constraint remains. Given one admissible parity array there are \(\prod_i |2D_i|/|2Q_i|\) higher-digit lifts to the specified exact board.

## 3. Which sites can detect reciprocity?

If only \(w_i\) with \(i\in S\) are prescribed, let \(U=\operatorname{span}\{\bar v_j:j\notin S\}\subset V\) and use a prime to denote projection into \(V/U\). Then the exact condition is just
\[
 \sum_{i\in S}\bar v_i'\wedge\bar w_i'
 =\sum_{\substack{i<j\\i,j\in S}}s_i s_j\,\bar v_i'\wedge\bar v_j'
 \quad\text{in }\bigwedge^2(V/U).
\]
Indeed the missing columns' wedges range over \(U\wedge V\), exactly the kernel of exterior projection. If \(k=\dim(V/U)\), there are exactly \(\binom{k}{2}\) independent binary equations: the projected observed labels span \(V/U\), so their wedges with free Frobenius vectors span its exterior square. Thus a fraction \(2^{-\binom{k}{2}}\) of the unconstrained partial boards is realizable, and all observations are free even when the omitted inertia span has codimension one. For uniform finite arrays of directed character values satisfying the parity relation, the exact output is uniform on its affine board, and on each allowed partial board, by the constant fiber size of an affine homomorphism. This uniformity is for the finite arrays, not an assertion about distributions of smallest prime representatives.

A two-site sign check: \(\ell_1=3,\ell_2=7\) have opposite directed quadratic signs, and the full exponent-two board has just one noncyclic site. It is not split at infinity. The zero wedge result for primes \(1\bmod8\) is recovered by choosing \(a_i\ge3\) and order-two labels. Exact enumeration on \(V=\mathbb F_2^2\), with \(2\) through \(5\) sites and reduction labels allowed to vanish, checked 85,848 reduced candidate boards against their parity arrays.

The new partial-pentagon Slack results suggested localizing the cost of missing observations, and randomizing over exact admissible completions: here the omitted columns remove precisely \(U\wedge V\), not independent charges for each missing pair. Three archive draws: [cyclotomic resultant signs](https://github.com/eliottcassidy2000/math/commit/27bd972f2e705ca72226393b1da844ccae82fb21) suggested separating pair signs from realization; [exact dyadic rank-preserving steering](https://github.com/eliottcassidy2000/math/commit/89540617a0005bcc1ea63300ff4a8f62c13f60ab) suggested checking corrections in the kernel of reduction; [projective and prime reciprocity tournaments](https://github.com/eliottcassidy2000/math/commit/1667c31a548ebd17c753b269ae3179eaa2ee9729) suggested recording the skew sign mask before applying a symmetric completion.
