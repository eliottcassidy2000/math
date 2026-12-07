# The third circle's exact address sieve has density zero

December 7, 2026, overnight arithmetic wave. This strengthens [the dyadic norm result](MACHIN-239-AND-DYADIC-NORMS.md) and its [two never-norm companion planes](TRACE-NORMS.md). All statements are about the algebraic Pell trace family, not the incidence of CM class invariants.

Let \(\alpha=3+2\sqrt2\), \(\alpha^n=y_n+x_n\sqrt2\), and \(T_n=4x_ny_n\). For the norm \(u^2+2v^2\), the previous note shows that every \(y_n\) is a norm, and \(T_n\) is a norm exactly when \(x_m/2\) is, for \(n=2^a m\) with \(m\) odd. The criterion is even valuation at primes \(p\equiv5,7\bmod8\), called inert below.

## 1. Split the coefficient before applying the character

Write \((1+\sqrt2)^m=A_m+B_m\sqrt2\). For odd \(m\), \(A_m^2-2B_m^2=-1\), \(\gcd(A_m,B_m)=1\), and \(x_m/2=A_m B_m\). Every prime dividing \(A_m\) is \(1,7\bmod8\), since \(2B_m^2=1\bmod p\); every prime dividing \(B_m\) is \(1,5\bmod8\), since \(A_m^2=-1\bmod p\). The factors are odd. Using \((1+\sqrt2)^8\equiv1\bmod8\) in the two-coordinate ring, one gets
\[
\begin{array}{c|rrrr}
m\bmod8&1&3&5&7\\
A_m\bmod8&1&7&1&7\\
B_m\bmod8&1&5&5&1 .
\end{array}
\]
It follows that **\(m\equiv1\bmod8\) is necessary**, not just the product-level condition \(m\equiv1,3\bmod8\). For example \(m\equiv3\bmod8\) has a prime \(7\bmod8\) to odd order in one factor and a prime \(5\bmod8\) to odd order in the other; the scalar product conceals them under the quadratic character. The converse remains false: \(A_{17}=1607521=103\cdot15607\) has odd valuation at 103, which is inert. Both factors are integers greater than 1 and 103 does not divide 15607.

## 2. Exact moving tests, and a prime-index reduction

For any odd prime \(p\), let \(d_p\) be the order of \(\alpha\) mod \(p\) in \(\mathbb F_p[\sqrt2]\), and \(\rho_p=d_p/\gcd(d_p,2)\). The norm-one group has order \(p-(2/p)\): the split case is parametrized by \((z,z^{-1})\); the inert case is the kernel of the field norm. In both cases a scalar of norm one is \(1\) or \(-1\), the unique possible order-two element in that group. Thus \(p\mid x_n\) iff \(\rho_p\mid n\). Put \(c_p=v_p(x_{\rho_p})\), which is positive. For \(n=k\rho_p\),
\[
v_p(x_n)=c_p+v_p(k)=c_p+v_p(n).
\]
Indeed \(p\nmid\rho_p\), and \(\alpha^{\rho_p}\equiv\pm1\bmod p\); change its sign if necessary and apply the binomial valuation proof in [TRACE-NORMS](TRACE-NORMS.md). Negating a unit before exponentiation does not change a radical coordinate's valuation.

Consequently the exact address rule is: for **each inert \(p\) with \(\rho_p\mid n\)**, require \(v_p(n)\equiv c_p\bmod2\). This is equivalent to norm membership because inert primes never divide \(y_n\). It is not a fixed finite residue mask.

If an odd prime index \(\ell\) fails, choose an inert witness \(p\mid x_\ell\) with odd exponent. Its rank is exactly \(\ell\), since \(x_1=2\), so \(\ell\mid p-(2/p)\). The latter integer is even and hence at least \(2\ell\), proving **\(p\ge2\ell-1>\ell\)**. If \(\ell\) is the largest prime divisor of an index \(n\), that prime cannot repair the odd valuation: \(p\nmid n\). Therefore a non-dyadic passing index must have a largest odd prime factor that itself passes. In particular there are no non-dyadic passing indices if and only if every odd prime index fails. By section 1 only prime indices \(1\bmod8\) need be considered in that reduction; no claim that they all fail is made.

## 3. All successful indices nevertheless have natural density zero

For every prime \(\ell\equiv3\bmod4\), section 1 gives failure at \(\ell\). Fix an inert odd-valuation witness \(p_\ell\) as above. A passing index is either not divisible by \(\ell\) or divisible by \(\ell p_\ell\). For any finite set \(F\) of these primes above \(L\), the upper density of passing indices is at most
\[
 \prod_{\ell\in F}(1-1/\ell)+\sum_{\ell\in F}1/(\ell p_\ell)
 \ \le\ \prod_{\ell\in F}(1-1/\ell)+\sum_{k>L}1/[k(2k-1)] .
\]
The avoidance product is exact by CRT; the exception term is just a union bound, with no independence assumed for the witnesses. The reciprocal sum over primes \(3\bmod4\) diverges: as \(s\downarrow1\), subtract the logarithmic Euler product of \(L(s,\chi_4)\) from that of \(\zeta(s)\); all prime-power terms of degree at least two stay bounded, \(L(1,\chi_4)=\pi/4\), and \(\zeta(s)\) diverges. Consequently the product can be made arbitrarily small at fixed \(L\). Then send \(L\) to infinity. This proves density zero.

Since \(T_n=(\alpha^{2n}-\alpha^{-2n})/\sqrt2\), the count of passing trace values up to height \(X\) is \(o(\log X)\), while the dyadic family gives at least \(\log_2\log X+O(1)\) passing values. This height count is for the marked traces, not a bound on the Gauss-circle discrepancy.

The proof structure is reusable: an infinite prime-index supply of bad states, with witnesses whose correction primes are forced larger than their trigger indices, suffices for a zero-density positive locus. It also gives a first-counterexample principle: any non-dyadic exception to the proposed exact norm classification forces a prime exception no larger than itself. It is the quantitative size control on the repair address, not just its existence, that makes either implication work. The analogous tournament statement would need a physical profile law with such a trigger–repair relation; no such law or Chan–Pak implication is asserted here.
