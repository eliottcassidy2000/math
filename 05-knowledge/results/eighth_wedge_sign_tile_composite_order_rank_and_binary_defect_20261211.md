# Composite sign tiles: a prime-order rank rule and an unavoidable binary defect

This follows [Hardy's sign-tile character decomposition](https://github.com/eliottcassidy2000/math/commit/14ade7cc652751e830005bca6329ca5afc9f9538). Let \(G_n\) be the binary tile recording whether the product of two positive lower-half unit representatives has negative centered residue modulo \(n>2\). Delete the zero row and column at 1 to obtain \(G_{n,0}\). The result below separates a rational rank loss from an additional binary one and uses no class-number computation to decide rational invertibility.

* For odd \(n\), \(G_{n,0}\) is rationally nonsingular exactly when, for **every** \(p\mid n\),
\[
 -1\in\langle p\rangle\subset(\mathbb Z/(n/p^{v_p(n)}))^\times .
\]
  At an odd modulus with at least two distinct prime factors, it is **always singular over \(\mathbb F_2\)**, even in the many cases where it is rationally nonsingular. For an odd prime power it is nonsingular over \(\mathbb F_2\) exactly when the relative class number of the associated cyclotomic field is odd.
* The subgroup sum below gives exact rational rank at all moduli, including \(4\mid n\), by integer subgroup orders rather than complex character enumeration.
* The rational full-rank property is unchanged by raising or lowering any positive odd prime exponent. Odd products of arbitrarily many distinct primes can be rationally full rank. Any odd modulus containing two distinct primes \(3\bmod4\) is singular.

The cyclotomic determinant is in the classical Maillet–Demjanenko family. The contribution here is the prime-order and subgroup form of these tests for the actual binary wedge tile, including the uniform mod-two obstruction and a local Smith comparison.

## Rank from quotient groups

Write \(\mathcal P\) for the odd primes dividing \(n\). If \(n\equiv2\pmod4\), first replace \(n\) by \(n/2\); this preserves even the integral Smith form, as shown below. For \(J\subseteq\mathcal P\), put
\[
 n_J=n\prod_{p\in J}p^{-v_p(n)},\qquad
 H_J=\langle p:p\in J\rangle \subset U_J=(\mathbb Z/n_J)^\times.
\]
Use the trivial unit group at \(n_J=1\). For odd \(n\) define
\[
 q_J=\frac{|U_J/H_J|}{2}(1-\mathbf1_{-1\in H_J}).
\]
For \(4\mid n\), define \(\kappa_J=1+n_J/2\) in \(U_J\) and use instead
\[
 q_J=\frac{|U_J/H_J|}{4}
 (1-\mathbf1_{-1\in H_J}-\mathbf1_{\kappa_J\in H_J}+\mathbf1_{-\kappa_J\in H_J}).
\]
Then
\[
 \operatorname{rank}_{\mathbb Q}G_{n,0}=\left(\sum_{J\subseteq\mathcal P}(-1)^{|J|}q_J\right)-1 .
\]

To prove this, let \(S_n=\mathbf1-2G_n\), so \(S_n\sim 1\oplus(-2G_{n,0})\) by integer operations. The eigenvalues up to changing the column convention are the half sums over odd Dirichlet characters, as in Hardy. The primitive odd Bernoulli factor is nonzero by the Dirichlet functional equation and nonvanishing at \(1\). An additional vanishing factor for an odd \(p\mid n\) occurs precisely when the character is induced from the quotient dropping \(p\) entirely, and takes value \(1\) at \(p\). This follows by inclusion-exclusion over excluded primes in the half sum: for odd \(n\), after extracting a prime-to-conductor factor \(d\), the reduced half interval is an odd number of half-periods and contributes the same primitive half sum times \(\chi(d)\); full periods cancel. The same works at \(4\mid n\) after requiring \(\chi(\kappa)=-1\), where multiplication by \(\kappa=1+n/2\) exchanges the two half intervals. This ensures the conductor retains the full 2-part. On dropping odd prime powers, \(\kappa\bmod n_J=\kappa_J\) because \(n/n_J\) is odd. Equivalently use Hardy's weighted-sum Euler-factor identity. For prescribed omissions \(J\), the candidates are characters of \(U_J/H_J\), prescribing sign \(-1\) at either just \(-1\) or both \(-1,\kappa_J\). Character orthogonality gives the two displayed counts, then inclusion-exclusion removes all candidate vanishings.

For an odd \(n\), no single-prime obstruction remains precisely when the corresponding quotient identifies \(-1\) with the identity for each \(p\). The full odd test thus only asks whether \(-1\in\langle p\rangle\) modulo each complementary prime-power product. Equivalently, for fixed \(p\) the numbers \(v_2(\operatorname{ord}_{q^{v_q(n)}}p)\), \(q\ne p\), must all equal a common positive integer (an empty row imposes no restriction). In a cyclic local unit group with order of \(p\) equal to \(2^a b\), \(b\) odd, the exponent that gives \(-1\) has valuation \(a-1\) and is a multiple of \(b\); across components the odd parts can be satisfied by one common multiple. Raising \(v_q(n)\) multiplies a local order by an odd power of \(q\), so the test is exponent-independent. For two primes \(3\bmod4\), both row tests would require reciprocal nonsquare symbols, which contradicts quadratic reciprocity. Conversely one can inductively choose any finite number of primes \(5\bmod8\) that are pairwise nonsquares, by quadratic reciprocity, CRT and Dirichlet's theorem. Every cross-order then has 2-valuation exactly two, giving unbounded numbers of distinct prime factors with full rational rank.

## The binary obstruction and a stronger Smith comparison

Assume \(n\) odd and rationally full rank. Set \(d_p=\operatorname{ord}_{n/p^{v_p(n)}}p\) for each \(p\) with \(n/p^{v_p(n)}>1\). With \(h_n^-\) the relative class number and \(Q_n\) the Hasse unit index, the determinant satisfies
\[
 v_2(\det G_{n,0})=v_2(h_n^-)-v_2(Q_n)
   +\sum_{\substack{p\mid n\\m_p=n/p^{v_p(n)}>1}}\frac{\varphi(m_p)}{d_p}.
\]
Indeed, writing \(m=\varphi(n)/2\), the [relative class number formula in odd primitive Bernoulli values](https://doi.org/10.3792/pjaa.76.99) has product of absolute values \(2^m h_n^-/(Q_n\,2n)\); the roots of unity number \(2n\). The doubling factors in the half-sum identity are 2-adic units. For each \(p\) omitted, rational full rank means \(-1\in\langle p\rangle\) modulo \(m_p\), so the values \(\chi(p)\) run through the roots of \(X^{d_p/2}+1\), each repeated \(\varphi(m_p)/d_p\) times. Hence the product of \(1-\chi(p)\) is exactly \(2^{\varphi(m_p)/d_p}\). Finally \(\det S_n\) has the extra power \(2^{m-1}\) relative to the binary minor. These inputs give the valuation. More generally this is the Euler-factor content of [Kučera's treatment of classical determinants](https://doi.org/10.1017/S0027763000007959).

For odd prime-power \(n\), \(Q_n=1\); otherwise \(Q_n=2\). For a short justification, the class of \(u/\bar u\) in roots of unity modulo squares computes the unit index (the ratio is a root of unity by Kronecker). For prime-power conductor, if the class were nontrivial one could multiply \(u\) by a root of unity to make it purely imaginary. Conjugation acts trivially on the residue field at the totally ramified odd prime, which then contradicts \(u\) being a unit. For odd non-prime-power \(n\), \(1-\zeta_n\) is a unit by \(\Phi_n(1)=1\), and its ratio is \(-\zeta_n\), a nonsquare in the roots of unity. Consequently a rationally full-rank odd \(n\) with \(r\ge2\) distinct primes has determinant divisible by \(2^{r-1}\), even if \(h_n^-\) is odd. If not rationally full rank, binary singularity is automatic. At \(4\mid n,\ n\ge8\), the extra involution already excludes rational full rank: half of the odd characters fail its sign condition.

There is an integral-local explanation for the persistence of elementary divisors. For odd \(n\), put \(C[a,b]=2R_n(ab)-n\), where \(R_n\) gives the ordinary unit residue, and let \(P\) be the signed permutation of columns induced by doubling modulo opposite pairs. Then \(CP-2C=nS_n\), by the ordinary-residue doubling rule. Since \(P-2I\) and \(n\) are invertible over \(\mathbb Z_2\), \(C\) and \(S_n\) have the same 2-adic Smith invariants, including zeros. At \(n=2N\) for odd \(N\), reduction identifies the unit groups and the sign function becomes the negative of the \(N\)-sign translated by \(2^{-1}\): an even representative modulo \(N\) lifts to the upper half of the odd representatives modulo \(2N\). This produces signed permutations over the integers, giving equivalent \(S\)-matrices (and the same binary-minor Smith forms after removing the first unit and the common factor 2).

## Replay and provenance

The subgroup sum matched fraction-free exact ranks at 182 moduli (all \(3\le n\le180\), plus 225, 243, 245, 250). For sample odd moduli, the ranks and determinant 2-valuations are \((3,1)\) at 15, \((4,\infty)\) at 21, \((11,1)\) at 35, \((23,9)\) at 65, and \((59,1)\) at 143. For the subgroup replay enumerate each \(H_J\) starting with 1 and repeatedly multiply by the listed generators, then compare with elimination on entries \(\mathbf1_{ab\bmod n>n/2}\) for \(a,b>1\) lower-half units. These computations use no class-number oracle. The result concerns relative cyclotomic class numbers, not infinitude of real quadratic class number one.

Hardy's eighth-wedge note supplied the half-sum cue. The earlier [mixed-prime Goursat profiles](https://github.com/eliottcassidy2000/math/commit/1e4f40f2d5f9419ed97d1c516d0db0a83c100a38) suggested counting quotient fibers rather than characters one at a time; the [archived Sylvester unit-fraction divisibility discussion](https://github.com/eliottcassidy2000/math/commit/b1beaba755dbad891e2ad28e1a9e372257635a0e) suggested tracking the actual prime-removal orders.

## Explicit binary null vectors, and the complete two-prime 2-part when the class number is odd

Suppose odd \(n\) is rationally full rank, and fix a \(p\mid n\) with \(m_p=n/p^{v_p(n)}>1\). On the opposite-pair unit set modulo \(m_p\), multiplication by \(p\) has cycles of length \(d_p/2\). The indicator of the preimage of **each** such cycle, restricted to the columns of \(G_{n,0}\), is a binary null vector. These \(\varphi(m_p)/d_p\) vectors are independent: their supports are disjoint, and the lift multiplicity \(\varphi(p^{v_p(n)})\ge2\) ensures none disappears on deleting 1.

Here is an integral proof of the null vector. Use the signed-inverse column convention \(\widetilde S\) in which the sign matrix acts by convolution on odd functions, and write \(L\) for pullback of odd functions from the unit quotient \(m_p\). Let \(T\) be translation by \(p\) or its inverse, according to the convolution convention. The half-sum Euler factor gives
\[
 \widetilde S_n L=L\widetilde S_{m_p}(I-T)
\]
on every odd character, hence as an integer operator. For an axis vector \(e\) in one opposite-pair cycle put \(v=\sum_{i=0}^{d_p/2-1}T^ie\). Because \(T^{d_p/2}e=-e\), \((I-T)v=2e\). Thus \(S_n QLv=2L\widetilde S_{m_p}e\), where \(Q\) is the signed-inverse column permutation. The right side is twice a vector with entries \(\pm1\). Using the row at 1 to read \(\sum (QLv)\) in \(S_n=\mathbf1-2G_n\), one obtains \(G_n QLv\equiv0\pmod2\). Modulo 2 the vector \(QLv\) is exactly the pulled-back indicator, with inversion merely permuting the cycles. Deleting the zero column at 1 preserves the kernel assertion.

In particular let \(n=p^a q^b\) be rationally full rank, with distinct odd primes. Write \(b_p=\varphi(m_p)/d_p\) and \(b_q=\varphi(m_q)/d_q\). The two spaces of pulled-back indicators intersect in the constants: all pairs of one \(p\)-cycle label and one \(q\)-cycle label occur by CRT. Restriction after deleting 1 does not introduce a dependency, since each pair occurs \(d_p d_q/2\ge2\) times, and a function in the sum is constant on each label-pair cell. The binary nullity is therefore at least \(b_p+b_q-1\). If \(h_n^-\) is odd, the preceding determinant valuation is exactly \(b_p+b_q-1\). It follows that the binary nullity is **exactly** \(b_p+b_q-1\) and every nonunit 2-primary Smith factor is \(2\); the displayed indicators span the entire binary kernel. This includes prime powers in either of the two CRT components, not just squarefree products.

All 56 displayed orbit indicators at the 20 rationally full-rank odd composite conductors through 201 were tested against the actual binary tiles. The lower nullity bound was attained at 17 two-prime conductors in that range. At 65 the nullity is five, exceeding the indicator bound of three, consistent with the determinant valuation nine. Thus the explicit indicator construction and the class-number contribution need not exhaust the kernel when the relative class number is even.
