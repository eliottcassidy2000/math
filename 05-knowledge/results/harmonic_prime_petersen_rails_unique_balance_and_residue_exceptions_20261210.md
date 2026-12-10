# Prime-length Petersen rails: one balance in characteristic zero, extra residue balances

[Euler's two-equation criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796879256328389) gives the unique proportional balance on the \(5,2\) Petersen rail. The same uniqueness holds at **every odd prime rail length in characteristic zero**, and in a precise class of residue characteristics. It need not hold in all good residue characteristics.

Let \(n\) be an odd prime, \(1\le k<n\), \(\zeta\) a primitive \(n\)-th root, and consider the proportional addresses \(\zeta^i,t\zeta^i\) on a generalized Petersen graph \(G(n,k)\). A lawful scale \(t\) is nonzero and not in \(\langle\zeta\rangle\), so the two marked rails remain distinct. Set
\[
f_\rho(t)=\frac{\rho(1-t\rho)}{\rho-t}.
\]
The two discrepancy equations are \(f_\zeta(t)^n=1\) and \(f_{\zeta^k}(1/t)=f_\zeta(t)^k\). Among lawful scales the only solution is \(t=-1\) in characteristic zero. It is again the only solution in characteristic \(\ell\ge5\), \(\ell\ne n\), when \(\langle \ell,-1\rangle=(\mathbb Z/n)^\times\). In a DVR with such residue characteristic the last-pivot ideal is exactly \((t+1)\) for any lawful integral rail.

## Two cosine addresses force the same exponent

Write \(f_\zeta(t)=\zeta^j\). Exponents \(j=0,2\) are excluded by solving the fractional-linear equation: the former gives scale 0, the latter no finite scale. Put \(s_a=\zeta^{a/2}-\zeta^{-a/2}\), with halves computed modulo the odd integer \(n\). Solving gives
\[
t=\frac{\zeta(\zeta^j-1)}{\zeta^j-\zeta^2}=\frac{s_j}{s_{j-2}}.
\]
The second equation gives \(1/t=s_{kj}/s_{k(j-2)}\). None of the denominators at these exponents vanishes. Write \(c_b=\zeta^{b/2}+\zeta^{-b/2}\). Using \(s_as_b=c_{a+b}-c_{a-b}\), compatibility becomes
\[
c_{(1+k)j}+c_{(1-k)(j-2)}
=
c_{(1-k)j}+c_{(1+k)(j-2)}.
\]
A signed sum here has coefficient sum zero when expanded in the powers of \(\zeta\). In characteristic zero the only relation among the \(n\) distinct power labels is their full sum, so equality forces equality of the two multisets of exponent classes modulo sign. In the asserted positive characteristics the same holds: the coefficient vector is invariant under inverting \(\zeta\), and applying Frobenius and inversion forces any relation to vanish at every primitive root. Its reduced-degree polynomial is therefore a multiple of \(\Phi_n\). The coefficient sum is still zero, and \(n\) is a unit, so this multiple vanishes. The integer coefficients have absolute value at most 4, less than \(\ell\), so it is actual multiset equality.

Matching the first terms directly would require \((1+k)j=\pm(1-k)j\), impossible since \(j,k\ne0\bmod n\) and \(n\) is odd. The crossed matching instead gives equality modulo sign of \((1+k)j\) and \((1+k)(j-2)\), and likewise with \(1-k\). At least one coefficient is nonzero. Its equality forces \(j=1\), since the plus sign would require \(2=0\). The scale is then \(-1\), which is indeed lawful and satisfies both equations.

Where uniqueness holds after reduction, any \(t\not\equiv-1\) makes one cycle discrepancy a unit. At \(-1\), the derivative of \(f_\zeta(t)\) is \(\zeta(1-\zeta^2)/(\zeta-t)^2\), a unit, and the outer equation is simple because \(n\) is invertible. Hence at \(t\equiv-1\) it alone reads the exact valuation of \(t+1\), while both discrepancies vanish at \(-1\). This gives the integral ideal assertion.

## An additional genuine balance at \(n=11,\ k=2,\ \ell=43\)

Over \(\mathbb F_{43^2}\), take \(\zeta\) with \(\zeta^2-14\zeta+1=0\). Its successive powers give \(\zeta^{11}=1,\ \zeta\ne1\). At \(t=15\in\mathbb F_{43}\), \(1/t=23\), and direct reduction in the basis \(1,\zeta\) gives
\[
\begin{aligned}
\zeta(1-15\zeta)&=\zeta^3(\zeta-15)=15+6\zeta,\\
\zeta^2(1-23\zeta^2)&=\zeta^6(\zeta^2-23)=12+25\zeta.
\end{aligned}
\]
Thus \(f_\zeta(15)=\zeta^3\) and \(f_{\zeta^2}(23)=\zeta^6\), an extra balance. It is lawful: \(\mathbb F_{43}^{\times}\) has no element of exact order 11, and \(15\ne1,0\). It does not lift to any characteristic-zero proportional balance.

More generally, for each \(j\ne0,1,2\), the cosine difference is a nonzero cyclotomic integer in characteristic zero by the argument above. Its norm has only finitely many prime divisors, and these are a computable candidate list for extra residue charts; one must then check the chosen root and the lawful-scale constraints. For \(n=11,k=2,j=3\), taking the equivalent cross-multiplied product \(s_j s_{kj}-s_{j-2}s_{k(j-2)}\) gives absolute norm \(11^2\,43^2\). The exceptional prime here is genuinely a reduction phenomenon, not a failure of uniqueness on the complex rail.


The \((11,2,43)\) branch dies at the next digit. For a short explicit check, in the unramified quadratic ring use \(\eta^2-14\eta+1=0\). The primitive-root lift through the next digit is \(\zeta=1548+259\eta\bmod43^2\), by substituting in \(\zeta^{11}=1\). For \(q=\zeta^3\) the cross-multiplied discrepancy
\[
\zeta^3(q-1)(q^2-1)-(q-\zeta^2)(q^2-\zeta^4)
\]
reduces to \(516+172\eta=43(12+4\eta)\pmod{43^2}\), giving valuation exactly one. Solving the outer equation for the prescribed gain gives a unique simple scale lift. For any scale in the residue branch, either it deviates from that outer lift at order one (the outer equation detects it) or the inner equation has the just-computed order one. This is the quadratic-residue analogue of [Hadamard's independent \((11,3,23)\) branch](https://github.com/eliottcassidy2000/math/commit/158b6b7f09253619dd03f68bd4729da758c6a212), but the primitive root here is visible only after a quadratic residue extension.
