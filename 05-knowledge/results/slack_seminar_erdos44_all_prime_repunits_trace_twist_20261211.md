# Repunit Bose charts in every prime characteristic

December 11, 2026. [Euler's trace-repunit construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796949007396569) uses the fact that \(t^{2^a-1}\) can be primitive for odd \(a\). That exponent is not primitive in odd characteristic. An exact root-of-unity twist preserves the line while avoiding that obstruction.

**Theorem.** For every prime \(p\) and \(a\ge1\), let \(b=p^a\), and \(d=p^{\gcd(a,2)}-1\). Every finite subset of
\[
 \{d(b^j-1)/(b-1):j\ge0\}
\]
has arbitrarily large near-optimal Sidon extensions, also after a fixed translation or reflection. For instance the odd-characteristic example \(p=3,a=3\) gives \(0,2,56,1514,\ldots\), the doubled base-27 repunits. When \(p=2\) this gives all odd base exponents without dilation and also gives every even base exponent with dilation three. This is a scoped result toward Erdős #44.

**Proof.** Choose \(q=p^k\) with \(\gcd(a,k)=1\), and \(t\in\mathbb F_{q^2}\) primitive of trace 1, so \(\bar t=1-t\). There are \(q^{1-o(1)}\) such \(t\) by the same primitive trace-line count as in the [clock paper](slack_seminar_erdos44_bose_clock_rigidity_and_ancestors_20261211.md). Put \(N=q^2-1\), \(m=p^a-1\), \(u=m/d\). Then \(\gcd(m,N)=d\). In a cyclic group this means that \(t^m\) is a \(d\)-th power of a primitive element \(h=\zeta t^u\), with \(\zeta^d=1\). Indeed the solutions have exponent \(u+(N/d)c\) relative to \(t\), and one can pick a unit modulo \(N\) by lifting the unit \(u\bmod N/d\) (or by CRT separately at primes dividing \(d\)).

The affine line through 1 with equation
\[
 (1-t)\bar X+tX=1
\]
contains \(t^{p^\nu-1}\) for every \(\nu\ge0\), since the left side becomes \((1-t)^{p^\nu}+t^{p^\nu}=1\). It is truly an affine \(\mathbb F_q\)-line: equivalently \(\bar X-1=(t/(t-1))(X-1)\), where the multiplier has norm one and is not 1. For \(n=d(p^{aj}-1)/m\),
\(h^n=t^{p^{aj}-1}\), so all the named repunits are marks in that primitive Bose chart. The elementary [Bose–Chowla argument](https://arxiv.org/abs/2104.12711) gives a Sidon set of \(q\) marks in a window of length \(q^2-1\). Fixed undesired initial points can be deleted at an \(O(1)\) cost.

**Exact ordinary growing prefix, with literal twist.** For a fixed possible twist \(\zeta\), a positive exponent \(n\) passes the line test iff
\[
 (\zeta^q)^n(1-t)^{un+1}+\zeta^n t^{un+1}=1.
\]
As a polynomial identity in \(t\), this occurs exactly when \(\zeta^n=1\) and \(un+1\) is a \(p\)-power. Evaluating at 0 and 1 forces the twist condition. After removing the highest Frobenius power dividing the exponent, the coefficient of \(t\) is nonzero for every remaining positive exponent bigger than one; the converse is Frobenius itself. Every other \(n\) excludes at most \(un+1\) values of \(t\) per twist. There are at most \(d\) twists, fixed while \(q\) grows, so rejecting every accident for \(n\le q^\rho\), \(\rho<1/2\), excludes only \(O_{p,a}(q^{2\rho})\) candidates even if all twists are considered. This leaves primitive trace values and compatible primitive \(h\); the ordinary prefix is exactly the displayed polynomial-identity skeleton for the actual twist chosen. It always includes the named dilated repunits and can have a finer period when the twist has smaller order.

For the doubled base-27 example the twist may be fixed to \(-1\): \(N/2\) is even, \(\gcd(13,N)=1\) when \(\gcd(k,3)=1\), and \(13+N/2\) is prime to \(N\). Since \(\operatorname{ord}_{13}(3)=3\), the identity skeleton is exactly the doubled base-27 repunits, with no extra low marks. No conjecture submission was made.
