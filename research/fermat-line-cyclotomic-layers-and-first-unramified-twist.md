# Local Fermat layers: cyclotomic identification and the first twist

Fix \(n\ge3\), a prime \(p\), \(a=v_p(n)\), and a positive valuation layer \(1\le j\le a-\mathbf1_{n=p^a}\) of \(F_n(T)=T^n+(1-T)^n-1\). Its degree is \(d=p^{j-1}(p-1)\) by the [exact layer calculation](https://github.com/eliottcassidy2000/math/commit/f98bd171d62d971848fec2d66641def6eec7b8a6). Write \(h=n/d-a\), \(K_j=\mathbb Q_p(\zeta_{p^j})\), and \(U_p/\mathbb Q_p\) for the unramified extension of degree \(p\).

* If \(h>1/(p-1)\), this layer generates exactly \(K_j\).
* If \(h=1/(p-1)\), the layer instead generates a noncyclotomic totally ramified degree-\(d\) subfield \(L\) of \(K_jU_p\), containing \(K_{j-1}\). Its fixing group in \(K_jU_p\) is a diagonal cyclic group of order \(p\) whose projections to \(\mathrm{Gal}(K_j/K_{j-1})\) and \(\mathrm{Gal}(U_p/\mathbb Q_p)\) are both isomorphisms. Thus one unramified degree-\(p\) base change identifies the two fields, although they are nonisomorphic over \(\mathbb Q_p\). Their discriminant exponents already agree before base change.
* These statements are local and do not classify layers with \(h<1/(p-1)\). For the first layer \(j=1\), every existing case is strict: \(n>p^a\) or \(a\ge2\) forces \(n>(p-1)a+1\), except for excluded \(n=p\). This recovers the cyclotomic conclusion in [Lagrange's shallow CM test](https://github.com/eliottcassidy2000/math/commit/6240ffa6fa882a2a5ecbcf610066e8a07a321ec0) and applies to all existing layers satisfying the strict inequality regardless of how ramified an ambient field is.

## Computation at a cyclotomic center

Take \(\zeta\) primitive of order \(p^j\) and \(t_0=1-\zeta\). Since \(p^j\mid n\), one has \(F_n(t_0)=t_0^n\) and \(v_p(F'_n(t_0))=a\). Put \(\delta=F_n(t_0)/F'_n(t_0)\), of valuation \(h\), and
\[
P(U)=F_n(t_0+\delta U)/F_n(t_0).
\]
The constant and linear coefficients are both 1. Its coefficient of \(U^k\), \(k\ge2\), has valuation at least \((k-1)h-v_p(k)\), because the Taylor coefficient is an integral multiple of \(\binom nk\), of valuation at least \(a-v_p(k)\).

If the inequality is strict then \(P\bmod\mathfrak m=1+U\), using \(v_p(k)\le(k-1)/(p-1)\). Simple-root Hensel lifting gives a unit root \(U\) over \(K_j\). The resulting \(t\) still has valuation \(1/d\) and hence has degree \(d\), giving the first claim.

At equality, \(j\ge2\). The only nonlinear term which can survive reduction is \(k=p\), since equality in \(v_p(k)\le(k-1)/(p-1)\) for \(k\ge2\) occurs only at \(k=p\). To read its coefficient, take another center \(t_1=1-\zeta\xi\) with \(\xi\) a primitive \(p\)-th root. Then \(v_p(t_1-t_0)=h\) and \(t_1/t_0\equiv1\) modulo the maximal ideal, since \(h>1/d\). Consequently \(U_1=(t_1-t_0)/\delta\) reduces to a nonzero element of \(\mathbb F_p\), and \(P(U_1)=(t_1/t_0)^n\) reduces to 1. The nonlinear coefficient therefore reduces to \(-1\). The reduced equation is \(U^p-U=1\). Its roots are simple and first exist over \(\mathbb F_{p^p}\): iteration of Frobenius gives \(U^{p^r}=U+r\).

By [simple-root Hensel lifting and the residue classification of unramified extensions](https://math.mit.edu/classes/18.785/2017fa/LectureNotes10.pdf), the lifts lie in \(K_jU_p\) and have \(v_p(t-t_0)=h\), but none lies in \(K_j\). Their degree over \(\mathbb Q_p\) is \(d\) by the layer calculation. The fixing subgroup of any lifted \(t\) therefore has order \(p\). It projects isomorphically to the unramified Galois factor because its fixed field \(L\) is totally ramified, and its cyclotomic projection is nontrivial because \(L\ne K_j\). If an automorphism \(\sigma\) fixes \(t\), then \(v_p(\sigma(t_0)-t_0)\ge h\), forcing the exponent of \(\sigma(\zeta)\) to equal 1 modulo \(p^{j-1}\). Thus the other projection is onto \(\mathrm{Gal}(K_j/K_{j-1})\). Both fields are abelian over \(\mathbb Q_p\), so distinct subfields here cannot be isomorphic over the base.

## Explicit dyadic boundary

For \(n=96,p=2,j=5\) one has \(a=5,d=16,h=1\). Put \(\pi=1-\zeta_{32}\) and use \(\delta=2\) instead of the normalized scale. The constant term of \(F_{96}(\pi+2U)/64\) is a unit since \(v_2(\pi^{96})=6\). The linear term is a unit by the derivative, and the quadratic coefficient is a unit since \(\binom{96}{2}/16=285\). All later terms reduce to zero; the exact residue polynomial is \(1+U+U^2\). Thus the two degree-16 fields have discriminant exponent 64 but differ over \(\mathbb Q_2\). The unramified quadratic translation of the residue roots interchanges them within each cyclotomic center cluster. This is an arithmetic instance of retaining a marked return after kinds of local data already agree, comparable in that narrow sense to the [Frobenius coefficient-field ambiguity](https://github.com/eliottcassidy2000/math/commit/fc9f44137984c92870c193830fa1267fcb41019c), not a companion-descent result.

