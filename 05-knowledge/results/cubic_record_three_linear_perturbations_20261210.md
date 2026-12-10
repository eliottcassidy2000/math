# Three linear perturbations remove the record bonus again

December 10, 2026. Continues the seminar's [two-slot split-prime resurrection](https://app.slack.com/archives/C0CR5PHT4LR/p1796902376082429). The alternating pattern of record powers in the equal-leading-coefficient family, for zero through four perturbed slots, is \(4,0,1,0,2\) (taking the other four local laws from the seminar). The new part is the third perturbation.

Let \(a,b\) be fixed nonzero integers. For the four-term equation with one \(aw^3\) slot and three \(aw^3+bw\) slots, at every \(p\ge5\) with \(p\nmid ab\) the local factor is
\[
                          \sigma_p(N)=1+O(p^{-3/2})
\]
uniformly in the target. Thus its large-prime Euler product is bounded above and bounded away from zero. This is a local theorem, not a result about the exceptional set of this hybrid sum.

## The mixed pair creates a simple pole

Divide by \(a\) in \(\mathbf F_p\), replacing the linear coefficient by \(b/a\); denote the new nonzero coefficient by \(b\) and the rescaled target by \(N\). Reverse the signs of the last two variables (both polynomials are odd). In the first pair of two perturbed slots use sum \(s\), difference \(d\). In the second pair use sum \(t\), difference \(e\), with the pure variable first. After multiplying by four their combined equation is
\[
 s^3+4bs+3sd^2-(t^3+2bt+3te^2-2be)=4N .
\]
For \(s,t\ne0\) complete the square in \(e\). The resulting fiber count is
\[
 p-\chi(st)+p\chi(st)\mathbf1_{\{s^3+4bs=t^3+2bt+4N-b^2/(3t)\}} .
\]
The character terms without the constraint sum to zero. On the constrained curve the cubic in \(s\) has no rational root over \(\overline{\mathbf F_p}(t)\), since the right hand side has a simple pole at \(t=0\), while any pole of \(s^3+4bs\) has order a multiple of three. Being cubic, it is therefore irreducible.

The function \(st\) on its normalization is nonsquare. At \(s=0\), the possible \(t\) are roots of
\[
             H(t)=t^4+2bt^2+4Nt-b^2/3 .
\]
It has at least one simple root over the algebraic closure. Otherwise a monic quartic with no simple root is either a fourth power or a square of a quadratic. The vanishing cubic coefficient in the square case forces \(H=(t^2+b)^2\), impossible since \(b^2\ne-b^2/3\) for these primes; the fourth-power case is included. All roots have \(t\ne0\), and at a simple root \(s\) is a local parameter, giving \(st\) odd order. The quadratic cover for \(\chi(st)\) is consequently geometrically connected. The Weil bound on the normalizations of the fixed-degree base and cover gives an \(O(\sqrt p)\) twisted sum, up to the bounded number of deleted or singular points. The total of the \(s,t\ne0\) fibers is \(p(p-1)^2+O(p^{3/2})\).

## Neither axis restores a first-order term

For \(t=0\), the equation is linear with unit coefficient in \(e\). For all \(s,d\) there is one such \(e\), giving exactly \(p^2\) points, including the origin. For \(s=0,t\ne0\), \(d\) is free and the number of \(e\)'s is \(1+\chi(-12H(t))\). Since \(H\) has a simple root, its character sum is \(O(\sqrt p)\), giving \(p(p-1)+O(p^{3/2})\) points. The three main terms sum to \(p^3\) exactly. Compare the two-perturbed case, where a full collapsed-origin bonus survives; here the mixed pair's linear difference term prevents that collapse.

For prime powers the three perturbed factors have simple stationary roots, giving \(O(p^{j/2})\) complete sums at conductor \(p^j\). The pure factor has exact values \(p,p^2\) at \(j=2,3\) for unit additive numerator and thereafter the usual three-step cubic recurrence, yielding \(O(p^{2j/3})\). Normalizing the product and summing over primitive numerators gives \(O(p^{-2})\) at \(j=2\) and a summable \(O(p^{-5j/6})\) for \(j\ge3\). Therefore the higher conductors cannot alter the first-order statement.
