# Which field-degree spectra can one ghost index realize?

This extends [Shannon's two-root split/unsplit construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796915748890179) using [the exact one-index rational root budget](https://github.com/eliottcassidy2000/math/commit/a935c5ff78b1d36156f5465c50d053a919c2f972). The answer for a fixed root budget is not uniformly universal: there is a sharp obstruction as soon as two distinct small primes enter a principal generator.

Fix characteristic \(p\) and a root budget \(M\ge p\). Let \(K=p\lfloor M/p\rfloor\). There is one missing positive index \(b\), the observed index \(r\) is free, and field degrees are \(a\ge1\) over \(\mathbb F_p\). The split spectrum \(S\) records fields with a witness whose individual roots are rational; \(U_K\) records fields with an unordered rational witness of at most \(M\) roots. For a set \(A\) of positive integers write \(\uparrow A\) for its divisibility-upward closure.

**Joint split and unordered spectra.** Every finitely generated upward set \(S\) is realizable in odd characteristic. In characteristic two exactly those \(S\) omitting 1 are realizable. In all cases \(S\) forces
\[
U_K=\{a:\ ja\in S\text{ for some }1\le j\le K\}.
\]
A single missing index suffices, with \(r=1\) except for the primitive-divisor repairs below.

**Inverse unordered-only spectrum.** Let \(U=\uparrow A\) with \(A\) its finite minimal antichain. It is realizable at this budget precisely when, for every \(s\in A\), there is an integer \(t\le K\) such that \(n=st\) is an allowed clock (\(n>1\) if \(p=2\)), and
\[
n/j\in U \qquad\text{for every divisor }j\mid n\text{ with }j\le K.
\]
In particular the principal spectrum \(U=\uparrow\{s\}\) is realizable **if and only if \(s\) has at most one distinct prime divisor \(\le K\)**. For example, at the first packet size over characteristic three, degree 6 and its multiples alone cannot be the unordered spectrum. At the first packet size over characteristic two, the obstruction is empty, recovering the special universality there.

## Why all clock menus are available

An axis \(q\ne p\) with \(v_q(b)>v_q(r)\) supplies precisely the clock
\[
n_q=\operatorname{ord}_{q^{v_q(r)+1}}(p).
\]
It contributes \(\uparrow\{n_q\}\) to the split spectrum. The one-index rational budget equals \(p\lceil F(a)/p\rceil\), where \(F(a)=\min_q n_q/\gcd(n_q,a)\). This is the stated \(U_K\) rule.

Conversely take the finite minimal generators of \(S\) as a menu. For \(n\ge2\) the [Bang–Zsigmondy theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/770F320F7419E0E8494A7D109AC2D9C9/S1446788715000269a.pdf/primitive_prime_divisors_and_the_mathbfn_th_cyclotomic_polynomial.pdf) gives a prime where \(p\) has exact order \(n\), except for \(p=2,n=6\) or \(n=2\) with \(p+1\) a power of two. Use these primes as factors of \(b\), with \(r=1\) initially. Distinct orders use distinct primes.
* For \(p=2,n=6\), use the factor \(9\) and \(r=3\), giving \(\operatorname{ord}_9(2)=6\). The prime 3 would have order 2, which cannot also be a minimal target generator.
* For odd \(p\) with \(p+1\) a power of two and \(n=2\), use the factor \(4\) and \(r=2\), giving \(\operatorname{ord}_4(p)=2\). No chosen primitive prime of any other order \(>1\) is 2.
* If 1 is required and \(p\) is odd, choose \(b=2,r=1\). For \(p=2\) order 1 is impossible at any supported prime-power axis.
An empty menu is realized by \(b=1\). This suffices for arbitrary spectra because nonminimal clock orders can be deleted from the menu without changing \(S\) or its unordered transform.

## The fixed-budget obstruction

A clock \(n\) contributes exactly \(\uparrow\{n/j:j\mid n,\ j\le K\}\) to \(U_K\), by taking \(n/\gcd(n,a)\le K\). If a clock makes a minimal degree \(s\) of the target \(U\) allowable, it must supply \(s\) itself as one of its generators, not any proper divisor of \(s\). Thus it is \(n=st\) with \(t\le K\), and its other outputs must all lie in \(U\). Conversely, choose one such legal clock for every \(s\in A\), and take their union. If nonminimal clocks are later removed this changes neither split nor unordered spectra. This gives the finite inverse test with only \(K\) candidate clocks per minimal degree.

For a principal spectrum, the test says that every divisor \(j\le K\) of \(st\) must divide \(t\). For any prime \(\ell\le K\) dividing \(s\) this forces \(\ell^{\lfloor \log_\ell K\rfloor}\mid t\): if \(t\) has lower valuation, its next \(\ell\)-power is small and divides \(st\) but not \(t\). If \(s\) has two such primes \(\ell<q\), their required product exceeds \(K\), since the largest \(\ell\)-power \(\le K\) multiplied by \(\ell\) already exceeds \(K\), and the required \(q\)-power is larger than \(\ell\). Conversely, for exactly one such prime choose its maximal small power as \(t\); for none choose \(t=1\). These choices absorb all small divisors, and for \(s=1,p=2\) one can instead choose \(t=2\) to have a legal clock. This proves the sharp criterion.
