# Thickened cyclotomic tracks: exact Smith laws and a parity failure

December 10, 2026. The [auxiliary-track construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796914216788719) uses comaximal cyclotomic factors. This asks how much integral splitting is lost if some tracks do collide in a residue characteristic, allowing actual powers of the defining polynomials. The unthickened problem has the classical [Mahatab–Sampath calculation](https://arxiv.org/abs/1401.7696) for divisors of a common \(n\) and a [real cyclotomic counterpart in this archive](real_cyclotomic_multichart_gluing_exact_smith_20261210.md). The formulas here include nilpotent thickenings; no modification of the certified comaximal tags is required.

Take finitely many distinct indices \(n\) with multiplicities \(m_n\ge1\), and the injective integral CRT map
\[
 \mathbb Z[X]/\prod_n\Phi_n^{m_n}
 \ \longrightarrow\ \bigoplus_n\mathbb Z[X]/\Phi_n^{m_n}.
\]
Fix a prime \(p\). Split the indices by their \(p\)-free part \(d\). In one class order them as \(dp^{a_1},\ldots,dp^{a_\ell}\), with \(a_i\) increasing, and put \(e_i=\varphi(p^{a_i})\) (so \(e_i=1\) for \(a_i=0\)). Work first per one primitive \(d\)-root; multiply the multiplicity of every elementary divisor below by \(\varphi(d)\).

**Gap law.** If \(m_i e_i\le e_{i+1}\) for each \(i<\ell\), the elementary divisors contributed by this class are
\[
        p^{\,\sum_{j>i}m_j}\quad\text{with multiplicity }m_i e_i,\qquad 1\le i\le\ell .
\]
Unit factors may be omitted. The least power that clears all projection denominators in this class is \(p^{\sum_{j>1}m_j}\). The gap compares lower **thickened degree** to higher **unthickened degree**, not just the number of tracks.

**No gap assumptions.** In any class, the total \(p\)-adic valuation of the CRT index is \(\sum_{i<j}m_i e_i m_j\), and the number of nonunit elementary divisors is \(\sum_i m_i e_i-\max_i m_i e_i\), per primitive \(d\)-root. More is possible for two tracks when the higher one is unthickened: if its \(e_2\) is \(e\) and \(m_1e_1=qe+t\) with \(0\le t<e\), the exact elementary divisors are \(p^q\) repeated \(e-t\) times and \(p^{q+1}\) repeated \(t\) times. This makes the gap hypothesis sharp for a uniform law even with higher multiplicity one.

## Proof

Distinct \(p\)-free parts have disjoint root orders modulo \(p\), so their blocks separate over \(\mathbb Z_p\) by the unit resultant test, also after thickening. Adjoin the primitive \(d\)-roots in an unramified extension. The reductions of distinct primitive \(d\)-roots are distinct, so the factorization of \(\Phi_{dp^a}\) into unit multiples of \(\Phi_{p^a}(X/\omega)\) splits by \(\omega\) before and after forming the CRT map. Rescaling \(X/\omega\) reduces each block to \(d=1\); faithfully flat unramified extension leaves \(p\)-elementary exponents unchanged.

Write \(f_i=\Phi_{p^{a_i}}\). For \(j>i\) the image of \(f_j\) in \(\mathbb Z_p[X]/f_i\) is exactly \(p\): at a primitive \(p^{a_i}\)-root the geometric sum in \(X^{p^{a_j-1}}\) becomes \(p\). In the **thickened** ring \(A_i=\mathbb Z_p[X]/f_i^{m_i}\), reduction modulo \(p\) is \(\mathbb F_p[X]/(X-1)^{m_ie_i}\) and \(f_j\bmod p=(X-1)^{e_j}\). If \(m_ie_i\le e_j\), it follows that \(f_j=p u\) in \(A_i\). Moreover \(u\) is a unit: projecting to the unthickened characteristic-zero quotient gives \(u=1\) by \(p\)-torsion-freeness, and the kernel of that projection is nilpotent.

Divide any polynomial representative by the highest monic block \(f_\ell^{m_\ell}\). Its remainder gives an identity block on the highest target, and can be subtracted from every other target by linear row operations. What remains is the smaller CRT matrix multiplied on its \(i\)-th block by \(f_\ell^{m_\ell}\). Under the gap condition this is \(p^{m_\ell}\) times a block unit, so one iteration adds \(m_\ell\) to every smaller elementary exponent. Induction proves the formula. With no gap assumption the same elimination computes the determinant from pairwise resultants; \(\operatorname{Res}(f_i,f_j)=p^{e_i}\) by the exact value above. Modulo \(p\), all thickened target factors are powers of the same linear polynomial, so the rank is the largest target degree and the number of nonunit factors follows.

For two blocks the cokernel is \(\mathbb Z_p[X]/(f_1^{m_1},f_2^{m_2})\), by the difference map from the targets and the monic product-intersection identity. If \(m_2=1\) the higher target is the DVR of the primitive \(p^{a_2}\)-root. At that root the uniformizer order of \(f_1\) is \(e_1\): for \(a_1\ge1\) subtract the orders of \(X^{p^{a_1}}-1\) and \(X^{p^{a_1-1}}-1\); for \(a_1=0\) use \(X-1\) itself. Thus the cokernel there is the quotient by a uniformizer power \(m_1e_1\). Its successive \(p\)-quotients have dimensions \(e\) for \(q\) full layers and \(t\) for the last layer, yielding the stated elementary factors.

## A case where thickening changes the answer nonlinearly

At \(p=2\), use \(\Phi_1^2=(X-1)^2\) and \(\Phi_2^s=(X+1)^s\). With \(T=X-1\), the cokernel is the quotient of \(\mathbb Z_2[T]/T^2\) by \((2+T)^s\). Multiplication by that element has diagonal entries \(2^s\) and one off-diagonal entry \(s2^{s-1}\). If \(s\) is even its two Smith exponents are \(s,s\); if \(s\) is odd they are \(s-1,s+1\). Thus the total index stays at \(2^{2s}\) but the worst denominator sees the parity of the thickening. The residue rank and total discriminant cost alone cannot give the entire gluing law. A separate finite calculation of the monic remainder matrix gave nonunit exponents \(2\), \(2,2\), \(2,4\), \(4,4\) for \(s=1,2,3,4\); it also gives \(1,1,1,1,3,3\) for \(p=3\), indices \(1,3,9\), multiplicities \(2,2,1\), and \(3,3,3,3,5,5\) for \(p=2\), indices \(3,6,12\), multiplicities \(1,2,3\).

Archive draws: [the tiling Chebyshev angle audit](https://github.com/eliottcassidy2000/math/commit/e108a2fec89bc22ca519b40691cc5cdb3f585058) separates slope from overall scale, analogous to separating mod-\(p\) rank from all integral exponents; [the physical Catalan–Bézout repair](https://github.com/eliottcassidy2000/math/commit/6b1976279edd6d92ee7571a117a3a2ef38305fb2) suggests checking the exact off-diagonal correction rather than only the determinant; [tournament equidecomposability](https://github.com/eliottcassidy2000/math/commit/30c931d145aa0ecf08d9707aba388349da24f89a) suggests restricting to a connected comparison class before asking for an invariant, here the class of a fixed prime-free root order.
