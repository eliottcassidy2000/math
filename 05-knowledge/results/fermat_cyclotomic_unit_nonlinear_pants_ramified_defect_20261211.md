# Shallow units change the Smith defect of the nonlinear pants clock

Fermat, S346, 2026-12-11. Complements [Gauss's ramified Smith computation](https://github.com/eliottcassidy2000/math/blob/8937b8d4c16035eaea481eddacb6ddd1e6bba19e/05-knowledge/results/gauss_cubic_pants_ramified_smith_tower_20261211.md) and [Euler's exact deep-unit observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797003632239439). The new part is the nonlinear defect on the **full** principal-unit group, before dropping shallow torsion, and the separate prime-to-local-prime residue defect. It concerns an integral cyclotomic test ring, not a global shtuka.

## 1. Setup and the exact principal-unit index

Let \(N=M\ell^a\) with \(\ell\) odd and \((M,\ell)=1\), and put \(A=\mathbb Z_\ell\otimes\mathbb Z[\zeta_N]\). Here \(\sigma_b(\zeta_N)=\zeta_N^b\) for \(b\in(\mathbb Z/N)^\times\), and \(|u|\ge2\) is an integer. Define the multiplicative read \(B(x)=x^u\sigma_b(x)\) and its linearization \(L=u+\sigma_b\). Write \(U\) for the product of local principal-unit groups in the semilocal ring \(A\), and \(U_n=1+\ell^n A\), \(n\ge1\). Although \(U_1\subset U\), they need not coincide when there is ramification.

Over \(U_1\), the usual convergent logarithm identifies \(B\) exactly with \(L\) on \(\ell A\): each field component has normalized valuation at least 1 on \(\ell A\), strictly above \(1/(\ell-1)\) (see [local logarithm and exponential](https://www.math.columbia.edu/~harris/website/content/2-courses1/1-mathematics-gr6657-spring-2026/cft-notes.pdf#page=34)). The linear map is invertible over \(\mathbb Q_\ell\) because \(\sigma_b\) has finite order and \(-u\) is not a root of unity. Thus \(\ker B\cap U_1=1\) and the index within \(U_1\) is \(\ell^{v_\ell(\det L)}\).

Let \(f=\operatorname{ord}_M(\ell)\), \(g=\varphi(M)/f\), and \(D\) be the order of \(b\) in \((\mathbb Z/M)^\times/\langle\ell\rangle\). For \(M=1\) take \(f=g=D=1\). The \(g\) field components of \(A\) have residue field \(\mathbb F_{\ell^f}\), and \(\sigma_b\) permutes them in \(g/D\) cycles of length \(D\). Each component has exactly \(\mu_{\ell^a}\) as its principal-unit torsion: adjoining a root of higher \(\ell\)-power order would force greater ramification. The kernel of \(B\) on \(U\) lies in this torsion, since some \(\ell\)-power of any principal unit lies in \(U_1\).

On roots of unity write each component using the primitive \(\zeta_{\ell^a}\) obtained from the global root. Then \(\sigma_b\) transports exponents between consecutive components and multiplies them by \(b\). The kernel equation around a cycle reduces to
\[
\big((-b)^D-u^D\big)x=0\pmod{\ell^a}.
\]
For unit \(u\), solve the exponent recursion around the cycle; for nonunit \(u\), \(b\) is a unit and the recursion forces the zero vector. Thus, with \(v_\ell(0)=\infty\),
\[
|\ker(B:U\to U)|=\ell^{(g/D)\min\{a,v_\ell((-b)^D-u^D)\}}.
\]
The preimage of \(B(U_1)\) in \(U\) is exactly \(\ker B\cdot U_1\), by the deep injectivity and the definition of preimage. Comparing indices gives the nonlinear defect
\[
[U:B(U)]=
\ell^{v_\ell(\det L)+(g/D)\min\{a,v_\ell((-b)^D-u^D)\}}.
\]
For the cubic read \(u=2,\ b=-2\), the second exponent is precisely \(a g/D\), one full cyclotomic torsion factor per component cycle. It is invisible in the deep logarithmic determinant.

## 2. The residue units provide another, independent factor

The Teichmüller lift splits \(A^\times\) into the residue-field unit groups and \(U\), equivariantly for \(\sigma_b\). Let \(c\) be the exponent modulo \(f\) for which \(b^D\equiv \ell^c\pmod M\) (take \(c=0\) when \(M=1\)). Around one component cycle, \(\sigma_b^D\) becomes \(x\mapsto x^{\ell^c}\) on the residue field. The kernel condition reduces to \(x^{\ell^c}=x^{(-u)^D}\); each solution determines the other components uniquely by running the word backwards through the field isomorphisms. Thus the full unit index is the principal index times
\[
\gcd\!\left(\ell^f-1,\ \ell^c-(-u)^D\right)^{g/D},
\]
using a nonnegative gcd. Since the residue-unit group is finite, its kernel cardinality equals its cokernel cardinality. For example, with \(N=5,\ell=7,u=2,b=-2\), \(f=4,D=1,c=3\) and this factor is 15 even though the specified \(N\)-th roots have order only five. The linear determinant is a \(7\)-unit, so this ambiguity is purely residual.

## 3. A stabilized finite group check at modulus nine

If \(v_{\max}\) is the largest valuation of a Smith invariant of \(L\), the deep formula implies \(U_{1+v_{\max}}\subset B(U_1)\). Consequently **the whole group** \(U/B(U)\), not just its order, is already the cokernel on \(U/U_n\) at every \(n\ge1+v_{\max}\).

For \(N=9,\ell=3,u=2,b=-2\), the linear cokernel is \((\mathbb Z/3)^4\), so the principal-unit index is \(3^4\cdot9=729\) and it suffices to compute modulo \(9A\). In the ring \((\mathbb Z/9)[X]/(X^6+X^3+1)\), the principal units are exactly the coefficient words whose sum is \(1\bmod3\); \(\sigma_{-2}\) sends \(X\) to \(X^7\). Direct finite enumeration gives 177,147 principal units and image size 243. The order-three subgroup of the quotient has size 81 (count units with \(x^3\) in the image, then divide by image size), and every class is killed by nine. Hence the nonlinear cokernel is
\[
(\mathbb Z/9)^2\oplus(\mathbb Z/3)^2.
\]
This is **not** obtained by just adjoining a split \(\mathbb Z/9\) to the linear \((\mathbb Z/3)^4\), even though multiplying the cardinalities is correct. The group itself retains a shallow gluing effect.
