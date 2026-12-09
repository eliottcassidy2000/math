# A larger unordered collision can be visible over a smaller field

**PROVED finite étale sharp test.** This extends [Euler's reversal sheets](https://app.slack.com/archives/C0CR5PHT4LR/p1796855663172699) for the [marked monomial tower](slack_seminar_monomial_stage_collision_sharp_20261209.md). These are \(\mathbb G_m\) covers, not asserted to be Keller map fibers.

Let \(\ell\) be an odd prime, \(k\ge1\), and suppose \(q\) generates \((\mathbb Z/\ell^{k+1})^\times\). Over \(\mathbb F_q\) compose \(F:x\mapsto x^{\ell^k}\) and \(G:y\mapsto y^\ell\) on \(\mathbb G_m\). For \(2\le s\le\ell\), seek an unordered Frobenius-stable set of \(s\) endpoints in a common final fiber over \(\mathbb F_{q^r}\), with pairwise distinct middle images. Its points need not be individually rational. Then the least extension degree, even allowing the final target to vary, is
\[
r_{\min}(s)=\ell^k\,\frac{\ell-1}{\max\{\gcd(\ell-1,s),\gcd(\ell-1,s-1)\}}.
\]
Target 1 already attains this.

To see it at target 1, label endpoints by their exponents in \(\mathbb Z/\ell^{k+1}\), so that the middle image is the exponent mod \(\ell\). Frobenius acts by \(m=q^r\). A selected nonzero middle label must lift to an orbit of exactly the same size as its middle orbit, since a stable set is a union of full endpoint orbits and contains at most one lift of each selected middle label. A nonzero label has primitive endpoint exponent and hence orbit length \(\operatorname{ord}_{\ell^{k+1}}(m)\); the middle length is \(d=\operatorname{ord}_\ell(m)\). Since \(s\ge2\), at least one selected label is nonzero. Thus \(\ell^k\mid r\), the two orders agree, and the middle set consists of some number of \(d\)-orbits and possibly the zero label. Conversely all these choices lift by taking one orbit representative in each chosen residue class and taking 1 over label zero. Thus \(d\mid s\) or \(d\mid s-1\). If \(r=\ell^k t\), then \(d=(\ell-1)/\gcd(\ell-1,t)\), yielding the stated minimum.

For a general rational target choose one geometric endpoint as origin; the endpoint permutation becomes \(j\mapsto mj+C\) on \(\mathbb Z/\ell^{k+1}\), with its reduction on middle labels. If \(m\not\equiv1\bmod\ell\), translate by its unique affine fixed point to reduce to the preceding proof. If \(m\equiv1\bmod\ell\) and \(C\equiv0\bmod\ell\), all middle labels are fixed, so every selected endpoint is individually fixed. The difference of any two chosen endpoint labels is a unit; subtracting their fixed-point equations forces \(m\equiv1\bmod\ell^{k+1}\). This is exactly the case \(d=1\) of the bound. If \(m\equiv1\bmod\ell\) and \(C\) is a unit, the middle permutation is a full \(\ell\)-cycle and would require \(s=\ell\). But the \(\ell\)-th iterate shifts every endpoint by an amount of valuation precisely one: \(C(1+m+\cdots+m^{\ell-1})+(m^\ell-1)j\), with the first term of valuation one and the second of valuation at least two (also when \(m=1\) identically modulo a higher power). Hence no endpoint can return after one middle cycle. This excludes the other possibility for \(k\ge1\).

At target 1 there is also a count, not just the threshold. If \(\ell^k\nmid r\), there are no such sets of size at least two. Otherwise, for \(d>1\), the number with size \(s\) is
\[
 [z^s](1+z)(1+\ell^k z^d)^{(\ell-1)/d}.
\]
The zero label has one Frobenius-fixed lift; for each nonzero middle orbit choose one of the \(\ell^k\) lifts of a specified member, which uniquely chooses a full endpoint orbit. For \(d=1\) all endpoints are individually fixed and the count is \(\binom{\ell}{s}\ell^{ks}\).

In particular an unordered full \(\ell\)-point transversal is visible at degree \(\ell^k\), while an unordered two-point set first appears at degree \(\ell^k(\ell-1)/2\), and two individually rational endpoints need \(\ell^k(\ell-1)\). For \(\ell=5\), a five-point set needs *half* the extension degree of even an unordered pair. The five-point set can use a Frobenius permutation of order four, which no two-point subconfiguration can carry. Bigger unordered observations do not necessarily come after smaller ones; the missing mark is the permutation of the selected endpoints.
