# Why more jets alone do not make an arithmetic derivative

This tests two candidate "definitions behind the scenes" against the [marked abc triangle](README.md). Neither is offered as the authors' definition.

## Coefficientwise jets are exactly too permissive

At a rational prime \(p\) and for an integer \(x\) of valuation \(e\), ask that a deformation \(x(T)\), with constant term \(x\), lie in \((p,T)^e\) over \(\mathbb Z_p[[T]]\). This is equivalent to \(v_p([T^j]x(T))\ge\max(e-j,0)\) for every \(j\), which follows by considering the generators \(p^{e-j}T^j\) and \(T^e\). These rules are multiplicatively stable: multiplication of two such ideals adds the exponents. If we only demand linear additivity \(a(T)+b(T)=c(T)\) for a primitive triangle, the compatibility equations separate by coefficient. At \(j=1\) one obtains exactly the lattice in the first note; all its points extend to all orders by taking the remaining coefficients zero. Hence looking at more coefficients without a genuinely coupled condition cannot eliminate or produce a smaller first-order slope.

## A single moving prime line is too rigid

Tighten the law locally to \(x(T)=(p+uT)^e U(T)\) with \(u\in\mathbb Z_p\), \(U(0)=x/p^e\) a unit. The possible first coefficients now form the exact ideal
\[
 p^{e-1}\gcd(p,e)\mathbb Z_p,
\]
because the coefficient is \(ep^{e-1}uU(0)+p^eU'(0)\), with \(u\) and \(U'(0)\) free. If the unit is frozen, the exact possible ideal is \(ep^{e-1}\mathbb Z_p\). These statements concern the first-order image of an all-orders local ansatz, and attainability holds by choosing \(U(T)=U(0)+U'(0)T\). A primitive tangent at this bad prime needs valuation \(e-1\) on the exceptional leg: other legs are units, so the determinant is congruent to a unit times minus that leg's reading modulo \(p^e\). Thus the single-line ansatz loses the primitive mode precisely when \(p\mid e\). This recovers the mechanism of the Fermat obstruction over an actual local chart, rather than from selected global integer weights.

A second, global test asks for coprime nonconstant polynomial representatives \(A(T)+B(T)=C(T)\) of an integer triple at \(T=0\), with at least the full multiplicity of the integer primes visible on each corresponding polynomial leg. A lift using exactly one distinct root per supported prime, and no others, would have radical degree \(\omega(abc)\) and maximum degree at least \(\max_{x=a,b,c}\Omega(x)\), where \(\Omega\) counts prime factors with multiplicity. Mason–Stothers gives the necessary inequality
\[
 \max\Omega(x)\le\omega(abc)-1 .
\]
More generally a coprime lift that retains these multiplicities must introduce at least \(\max\Omega(x)-\omega(abc)+1\) additional distinct roots when that quantity is positive. This uses only the Wronskian proof in the first note, counting distinct roots over an algebraic closure; positive count can come from splitting a prime or admitting extra roots. It concerns all such nontrivial polynomial lifts, not just a linear parametrization.

For \(1+2^{2^k}=F_k\), \(k\ge1\), one prime alone demands degree \(2^k\), while \(F_k\) is odd and \(\omega(F_k)\le\log_3 F_k<2^k\). So the one-root-per-prime recipe fails at every such Fermat rung, prime or composite. At least \(2^k-\omega(F_k)\) extra roots are forced. The arithmetical obstruction and the geometric obstruction differ: local saturation asks for a second way of moving a highly divisible leg, while global height needs that flexibility without paying for exponentially many new root slots. Any all-place Stepanov construction intended to bypass this needs a more flexible transport than either ansatz. We have not constructed it.
