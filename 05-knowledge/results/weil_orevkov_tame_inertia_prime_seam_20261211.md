# The Orevkov prime seam is one tame inertia cycle

At the leading half-width polynomial of the [Adachi–Orevkov discrete boundary](https://hexagonmath.org/pdf/2612.01005v1#page=26), a bad large prime does not destroy the entire leading algebra. It splits it into a squarefree unramified unit chart and **one totally ramified tame block**. This determines an exact discriminant valuation and produces single-cycle elements of the rational Galois group. It concerns the leading parameter only, not the full planar Jacobian conjecture or all later row equations.

Let \(e\equiv2\bmod3\), \(n=3e+1=2m+\delta\), \(b=1/2-m-\delta\), \(c=1/2-4e/3\). The reciprocal polynomial is
\[
 F(z)={}_2F_1(-m,b;c;z),\qquad J(x)=x^m F(1/x).
\]
Suppose \(p>5e\), \(p\equiv1\bmod6\), \(p\le8e-3\). Put \(h=(8e+3-p)/6\). Then:
* \(F\) has \(m-h\) unit roots, distinct after reduction, and \(h\) roots of valuation \(1/h\); for \(J\) the latter have valuation \(-1/h\).
* The \(h\) roots form one irreducible, totally tamely ramified degree-\(h\) factor over \(\mathbb Q_p\) (linear and unramified when \(h=1\)). An inertia generator acts as one \(h\)-cycle and fixes every unit root.
* For the monic rational normalization \(J\), \(v_p(\operatorname{Disc}J)=h+1-2m\). At all other primes \(p>5e\), the discriminant is a unit.

## Map both reductions before reading the Galois action

Let \(a_j=[z^j]F\). The [prime seam calculation](https://github.com/eliottcassidy2000/math/commit/71f8e779a59bf7bef77115a24dfe5aeaf46ded1) gives \(v_p(a_j)=0\) for \(j<h\) and \(-1\) for \(j\ge h\). Put \(A=\overline{pa_h}\ne0\). The integral model \(pF\) reduces to
\[
 A z^h G(z),\qquad
 G(z)={}_2F_1(h-m,b+h;1+h;z)\pmod p .
\]
For this identity the recursion after index \(h\) uses \(c+h-1=0\) modulo \(p\). The denominator factors at every subsequent index are units. The constant of \(G\) is 1, and \(\bar G(1)\ne0\) because \(F(1)=(c-b)_m/(c)_m\) has valuation exactly \(-1\). Its degree is \(m-h<p\). The reduction of \(pF\) still obeys the [Gauss differential equation](https://dlmf.nist.gov/15.10.E1), so a repeated nonzero root away from 1 is impossible by the leading derivative at that root. Thus the \(m-h\) unit roots have squarefree residual polynomial \(G\) and lift uniquely in an unramified extension.

For the other scale choose \(\pi^h=p\). The polynomial \(F(\pi u)\) is integral in that extension and reduces to \(1+A u^h\). It is squarefree since \(h<p\). Enlarge the unramified base until both residual polynomials split and it contains the \(h\)-th roots of unity. The \(h\) unit roots of the second residual polynomial lift to roots \(u_i\); the \(h\) roots of \(F\) are then \(\pi u_i\) on this scale, with distinct leading residual coefficients. Since any such root has valuation \(1/h\), its degree over \(\mathbb Q_p\) is at least \(h\) (its field's ramification index is a multiple of \(h\)); there are only \(h\) roots of this valuation. Inertia fixes the separate unit lifts. On the other root scale \(\pi\mapsto \zeta_h\pi\) multiplies the leading residue by a primitive \(h\)-th root of unity, so it acts transitively as one \(h\)-cycle. The residual factors also describe Frobenius: lift it fixing \(\pi\), and read the \(p\)-th power permutation on the roots of \(G\) and of \(1+A u^h\), respectively.

For \(J\), the \(h\) negative-valuation roots have pair differences of valuation \(-1/h\) by distinct leading residues, and their differences with any unit root have the same valuation. Pairs of distinct unit roots have unit differences. The root product for the discriminant gives \(-2(\binom h2+h(m-h))/h=h+1-2m\). Good primes use the earlier squarefree integral seam calculation.

## Global consequences and finite checks

Every bad \(p\equiv7\bmod12\) has even \(h\), since \(8e+3\equiv7\bmod12\). It gives odd discriminant valuation and hence rules out containment of the rational permutation group in the alternating group. The prime number theorem in this fixed progression places such a prime in \((5e,8e-3]\) for all sufficiently large \(e\). Moreover for **every fixed \(h\ge2\)** infinitely many \(e\equiv2\bmod3\) have a pure \(h\)-cycle: take primes \(p\equiv19-6h\bmod24\) and \(e=(p-3+6h)/8\), retaining large \(p\). These classes are coprime to 24. In particular \(p=8e-9\) prime gives a single transposition; it does not by itself give irreducibility or the full symmetric group.

I checked the shifted Gauss recursion, both endpoints and the derivative gcd across all 3,187 bad-prime pairs with \(2\le e\le302\), \(e\equiv2\bmod3\). All unit polynomials were squarefree, and 1,630 pairs gave an odd discriminant valuation. Examples \((e,p,h,v_p\mathrm{Disc}J)\) are \((5,31,2,-13)\), \((8,43,4,-19)\), and \((14,79,6,-35)\).

Archive draws: [Lagrange's rational short-vector cells](https://github.com/eliottcassidy2000/math/commit/bd9df580b31bd00048f9c7657fdf141aed720eaf) suggested changing chart before ordering roots; [Pollock's dyadic valuation strata](https://github.com/eliottcassidy2000/math/commit/6889f86eafbb17f5b8ef960fec08e75f0a1061c4) suggested rescaling until a unit residual polynomial appears; the [finite-place resultant correction](https://github.com/eliottcassidy2000/math/commit/7dbe3550c3673b22e727d9fe92417594495d46f5) suggested tracking actual root-pair valuations rather than calling every lost monic model singular.
