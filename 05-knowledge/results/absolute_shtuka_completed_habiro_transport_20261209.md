# Absolute-shtuka test: glue all Habiro jets, then classify the mixed weights

**Proved:** for the standard integral Habiro ring and its commuting substitutions \(q\mapsto q^m\), normalized additive transports have one unique integral global potential, not just a collection of local potentials. This classifies upper-triangular rank-two transport **between every pair of nonnegative Tate weights**. Completion does not introduce any additional extension classes in this chart. There is also an integral common gauge theorem for every finite-rank unitriangular transport of equal Tate weight. None of these claims constructs the desired coefficient category over the Gestalt.

The starting point is the [polynomial rank-one/rank-two chart](../absolute_shtuka_first_charts_20261208/README.md), the [primitive-contact comparison lattice](../absolute_reconstruction_20261209/PRIMITIVE_CONTACT.md), and the [same-frame height obstructions](../same_frame_integral_lift_height_dichotomy_20261209.md). This is a different operation from CRT choice of local roots: the global gauge is forced by all compatible finite quotients. Primary references: [Habiro's cyclotomic completion](https://arxiv.org/abs/math/0209324), [Garoufalidis–Scholze–Wheeler–Zagier, number-field Habiro rings with Frobenius-twisted coefficients](https://arxiv.org/abs/2412.04241), and [Scholze's absolute-shtuka discussion](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85). We use the original \(\mathbb Z\)-Habiro ring; a naive analogous ring with coefficients is not asserted to equal the arithmetic rings in the second paper.

## 1. An integral integration operator on the completed base

Put
\[
 \mathcal H=\varprojlim_N A_N,\qquad A_N=\mathbb Z[q]/(P_N),\qquad
 P_N=\prod_{j=1}^N(q^j-1),\quad t=q-1 .
\]
The endomorphisms \(\psi_n(f)(q)=f(q^n)\) on each \(A_N\) and on \(\mathcal H\) form a monoid action: \(P_N(q)\mid P_N(q^n)\). Let \(\varepsilon\) be evaluation at \(q=1\).

**Integration theorem.** If \(D_n\in\mathcal H\) for positive integers \(n\) satisfy
\[
 D_{nm}=D_n+\psi_nD_m,\qquad D_n(1)=0,
\]
there is a unique \(K\in\mathcal H\), \(K(1)=0\), such that \(D_n=(\psi_n-1)K\) for every \(n\). Therefore for arbitrary additive transport the only remaining freedom is the completely additive integer sequence \((D_p(1))_p\). The data could equivalently be given just on primes with their pairwise exchange identities.

Here is a construction. Work in the finite free integral lattice \(V_N=\ker(\varepsilon:A_N\to\mathbb Z)\). For each auxiliary prime \(r\) take \(m=m_0r^A\), where \(m_0=\operatorname{lcm}(1,\ldots,N)\) and \(r^A\ge N\). The polynomial \(P_N\) divides \((q^{m_0}-1)^N\); in characteristic \(r\), \((q^{m_0}-1)^{r^A}=q^m-1\). Thus \(\psi_m\) on \(A_N/rA_N\) is evaluation at 1 followed by inclusion, and \(\psi_m-1\) acts as \(-I\) on \(V_N/rV_N\). It is therefore invertible over \(\mathbb Z_{(r)}\) on \(V_N\) and over \(\mathbb Q\). Solve
\[
 K_N=(\psi_m-1)^{-1}D_m\quad\text{in }V_N\otimes\mathbb Q .
\]
The commuting cocycle identity gives \((\psi_m-1)D_n=(\psi_n-1)D_m\), so that this \(K_N\) solves every equation. Uniqueness over \(\mathbb Q\) shows any auxiliary prime produces the same \(K_N\). Hence \(K_N\) is integral at every \(r\), and therefore belongs to \(V_N\). Uniqueness also gives compatibility in \(N\), so the inverse limit is the desired common gauge parameter. This proof works on the augmentation of the naive completed polynomial ring over a finite free \(\mathbb Z\)-algebra with commuting coefficient endomorphisms: after reducing at \(r\) the substitution still kills the augmentation, even if the coefficient part is not identity. In the twisted coefficient case the constant *family* is retained with its own cocycle law, rather than claimed to be a completely additive integer sequence.

A useful consequence for exact arithmetic: for each finite depth, one rational linear solve on a chosen monoid index gives the uniquely determined common integral frame at that depth. The proof of integrality uses all the prime comparisons, not the size of the rational matrix. It does not give a small norm for that frame.

## 2. Full rank-two classification, including reversed weights

For arbitrary fixed integers \(a,b\ge0\), set
\[
 F_p(q)=\begin{pmatrix}[p]_q^a & u_p(q)\\0 &[p]_q^b\end{pmatrix},
 \quad [p]_q=(q^p-1)/t,\quad u_p\in\mathcal H.
\]
Require \(F_p\psi_p(F_\ell)=F_\ell\psi_\ell(F_p)\) at distinct primes. A common upper unipotent gauge is an element \(v\in\mathcal H\) sending \(u_p\) to \(u_p+[p]_q^a\psi_p(v)-[p]_q^b v\).

* If \(b\ge a\) and \(w=b-a\), then \([p]_q^a\) already divides \(u_p\). Up to a common integral gauge the unique normal form is
\[
 u_p=[p]_q^a(q^p-1)^w c_p,\qquad c_p\in\mathbb Z
\]
with independent \(c_p\) at each prime. The change of basis carrying a chart to its normal form is unique up to adding an integer multiple of \(t^w\).
* If \(b<a\), a unique common integral gauge splits the upper-triangular transport. In particular a reverse-weight extension cannot be rescued by allowing arbitrary completed integral entries.

For example \(a=0,b=2,c_2=1,c_p=0\) at other primes is an explicit nonsplit integral higher-weight example on this test base. The composed transports use \(c_{mn}=c_m+c_n\). Its nontriviality is integral and even holds over the corresponding characteristic-zero formal chart with regular gauges; there is no claim this realizes a specific mixed motive.

### Proof: polar jets enforce one global integral correction

In the fraction ring use the diagonal Tate trivialization to write the additive off-diagonal coordinate
\[
 B_p=\frac{t^a u_p}{(q^p-1)^b}.
\]
It satisfies \(B_p+\psi_p B_\ell=B_\ell+\psi_\ell B_p\), and gauge changes it by \((\psi_p-1)(v/t^{b-a})\). Evaluate in the meromorphic Taylor charts of every cyclotomic point. The only possible poles of \(B_p\) are at \(p\)-th roots. At \(1\) the pole order is at most \(\max(b-a,0)\), whereas at primitive \(p\)-th roots it is at most \(b\). Write \(R_{p,j}(\zeta)\) for the coefficient of \(z^{-j}\) around \(q=\zeta e^z\); the logarithmic coordinate makes \(\psi_p\) multiply \(z\) by \(p\) with no mixing of pole orders.

At a primitive \(p\ell\)-th root \(\xi\) only the two pulled-back terms can have poles. Comparing them gives
\[
 p^j R_{p,j}(\xi^\ell)=\ell^j R_{\ell,j}(\xi^p)=C_j .
\]
CRT makes the two primitive roots range independently; varying the prime pairs makes \(C_j\) universal, and Galois invariance makes it rational. At a primitive \(p\)-th root, the same exchange equation gives \(R_{\ell,j}(1)=C_j(\ell^{-j}-1)\) for any \(\ell\ne p\). Hence \(C_j=0\) if \(j>\max(b-a,0)\). In particular \(u_p\) vanishes to order \(\min(a,b)\) at the primitive \(p\)-th roots.

Here and below vanishing of the required jets implies division in \(\mathcal H\) by the specified monic cyclotomic polynomial product. Indeed take polynomial representatives at sufficiently large \(P_N\), reduce modulo the fixed divisor polynomial, and use the vanished jets to conclude the monic remainder is zero over \(\mathbb Q\), hence over \(\mathbb Z\). After division the differences of representatives are divisible by \(P_N\) divided by that fixed polynomial. These latter products are cofinal for the Habiro topology (each fixed cyclotomic factor keeps reappearing at arbitrarily high multiples). The quotient representatives therefore give an element of \(\mathcal H\). This justifies integral, rather than merely formal meromorphic, division by \([p]_q^{\min(a,b)}\), \(t^j\), and \((q^p-1)^j\) when used.

If \(b\ge a\), divide out \([p]_q^a\), so the remaining off-diagonal is \(\beta_p/(q^p-1)^w\) in the additive coordinates. For \(w>0\), choose \(v_0(t)\in\mathbb Q[t]\) of degree \(<w\) so that \(v_0/t^w\) has the same principal part at \(1\) as \(\sum_{j=1}^w C_j/(\log q)^j\). Then \(B_p-(\psi_p-1)(v_0/t^w)\) is pole-free at every root, by the two identities above. In fact \(v_0\) is integral. At a primitive \(p\)-th root,
\(\beta_p(q)\equiv v_0(q^p-1)\) as Taylor jets through order \(w-1\): the \(v_0(q-1)/t^w\) term is regular there and disappears after multiplying by \((q^p-1)^w\). Now recover the coefficients \(v_{0,i}\) successively. After subtracting the previously proved integral lower terms, its contribution to the \(i\)-th Taylor coefficient at \(\zeta\) is \(p^i\zeta^{-i}v_{0,i}\), an algebraic integer. Thus \(p^iv_{0,i}\in\mathbb Z\) for every prime \(p\), so \(v_{0,i}\in\mathbb Z\). For \(w=0\) simply choose \(v_0=0\). After monic division the remaining pole-free \(B_p\) entries lie in \(\mathcal H\). Subtract their constants at \(1\) and integrate by §1. Its potential gives the additional gauge after multiplication by \(t^w\). Uniqueness follows because invariants in a characteristic-zero Laurent germ under \(q\mapsto q^p\) are constant (use \(z=\log q\)), and the Taylor map on \(\mathcal H\) is injective by Habiro.

If \(b<a\), monic division first removes \([p]^b\); the additive \(B_p\) is then divisible by \(t^{a-b}\) and has constant zero. Integration gives the unique potential \(K(1)=0\). The Taylor truncations \(K\bmod t^{a-b}\) are invariant under all \(\psi_p\), because \(B_p\) vanishes there. In the logarithmic coordinate only the constant weight is invariant over \(\mathbb Q\), so these truncations vanish, and integral monic division gives \(K/t^{a-b}\in\mathcal H\). This is exactly the required gauge.

## 3. More than rank two: unitriangular transports of one common Tate weight

If \(F_p=[p]^a U_p\) with \(U_p\) upper unitriangular of any fixed finite rank over \(\mathcal H\), every compatible \(U_p\) is conjugate by **one** integral upper unitriangular gauge, equal to identity at \(1\), to the constant family \(U_p(1)\); that gauge is unique. Normalize successively by the distance of an entry above the diagonal. Once all lower distances match the constant family, its discrepancy at the next distance is a central additive cocycle in the corresponding quotient of the unitriangular group. It vanishes at 1. Integrate each such entry by §1 and apply that simultaneous gauge; it leaves all previously fixed diagonals alone. The finite induction ends with the asserted normal form. The same argument using zero cocycles proves uniqueness. The constant family is made of commuting matrices by evaluating the original exchange relation at 1. This statement does not classify arbitrary nonsplit filtrations with three or more distinct weights.

## 4. Why the extra completion alone cannot repair the real comparison

A common Habiro gauge need not define a usual complex-analytic chart. The section \(K=\sum_{n\ge1}P_n(q)\) is allowed in \(\mathcal H\), but its Taylor coefficients in \(t=q-1\) are nonnegative and its coefficient of \(t^n\) is at least \(n!\), from the leading product term alone. Its analytic radius is zero; the normalized cocycle \((\psi_p-1)K\) also has radius zero, by coefficientwise comparison with \((p^n-1)[t^n]K\). Thus an algebraic integration theorem on this completed ring does not itself build an archimedean gauge.

There is a sharp useful contrast. If even one pole-free normalized prime entry \(A_p=B_p-(\psi_p-1)(v_0/t^w)-c_p\) is analytic at \(q=1\), the unique normalized additive potential is analytic there too. In the log-coordinate \(z=\log q\) it is the convergent series
\[
 \widetilde K(z)=\sum_{j\ge1}\widetilde A_p(z/p^j).
\]
Indeed \(\widetilde A_p(0)=0\) gives normal convergence in a disc and telescoping supplies \(\widetilde K(pz)-\widetilde K(z)=\widetilde A_p(z)\). Uniqueness of the formal Taylor solution identifies it with the integral potential. The analogous statement in reverse weights follows with no polar part.

On a real chart whose time-\(\log p\) scale is \(z\mapsto pz\), a continuous unipotent transport realizing these prime maps in one common continuous frame can be normalized by that gauge near \(z=0\) when the analytic comparison exists. Its value at the fixed point is now a continuous additive function of time whose prime values are the integers \(c_p\); continuity and the semigroup law force it to be \(s\mapsto\kappa s\). Since \(\log2/\log3\notin\mathbb Q\), the only integer profile with this property is zero. This is a fixed-*point* obstruction, not a claim that a moving-fiber or a punctured archimedean norm flow is impossible. The nonzero completed model above really exists; it does not meet this regular real condition.

**Handoff.** Completion supplies a faithful simultaneous integral frame theorem but not a mixed period with nontrivial real flow in this particular chart. The next candidate must change a genuine ingredient: use Frobenius acting on comparison charts of the base (not a single analytic fixed point), a genuinely twisted coefficient module, or a real boundary condition other than ordinary analytic specialization of this same Tate trivialization. Test it on a named nontrivial Kummer extension from [the framed rank-one packet](../absolute_reconstruction_20261209/KUMMER_FRAME.md). Recover both its marked finite valuation and its real logarithmic period, *without* forgetting the integral realization or asserting an archimedean height bound just from integrability.
