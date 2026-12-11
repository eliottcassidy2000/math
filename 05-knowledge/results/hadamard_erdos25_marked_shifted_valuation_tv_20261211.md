# Uniform multishift Kubilius coupling for coherent profinite centers

December 11, 2026. The [sharp shifted smooth-part tail](hadamard_erdos25_shifted_sharp_dickman_exponent_20261211.md) concerns one event. Parmenides' [joint Dickman law](https://app.slack.com/archives/C0CR5PHT4LR/p1796947413536799) concerns a weak limit. One can compare the **entire marked prime-power address in total variation** before taking any such limit.

**Theorem.** Fix \(m\ge1\) and \(0<\epsilon<1/2\). Let \(n\) be uniform on any interval of \(H\) consecutive integers, \(\alpha_1,\dots,\alpha_m\in\widehat{\mathbb Z}\) arbitrary coherent centers, and \(y\ge e^4\). Write \(u=\log H/\log y\). The joint law of
\[
 \big(v_p(n-\alpha_i)\big)_{p\le y,\,1\le i\le m}
\]
has total variation distance from the joint Haar law at most
\[
 O_{m,\epsilon}\big(\exp[-(1/2-\epsilon)u\log u]+H^{-c_{m,\epsilon}}\big)
\]
for all sufficiently large \(u\), with a positive \(c_{m,\epsilon}\). In the Haar model primes are independent, but the \(m\) coordinates **at a prime share the same uniform \(p\)-adic point**. Thus the comparison controls arbitrary events retaining shared congruence information and exact higher digits, not only functions of smooth-part sizes. Infinite valuations on the integer side are included in the exceptional tail.

## Each full address has one congruence and a small residue sieve

For a proposed finite address \(e_{i,p}\), put \(d=\prod_{p\le y}p^{\max_i e_{i,p}}\). Divisibility to those depths is either inconsistent, or specifies one class \(n\equiv b\bmod d\). On that chart write \(n=b+dj\). At a prime, marks below the maximum exponent already have their next digit fixed; they either impose no further condition or make the atom empty. Marks attaining the maximum can each forbid one residue of \(j\bmod p\) at the next digit. Thus the atom has a sieve of \(r_p\) distinct forbidden residues at \(p\), \(0\le r_p\le m\). If \(r_p=p\) it is empty. Otherwise its Haar mass \(q_d(e)\) is
\[
 d^{-1}\prod_{p\le y}(1-r_p/p).
\]
The CRT count on the interval has remainder at most one for each combined progression using one choice of forbidden cell at each selected prime. Equivalently, the remainder at squarefree sieve index \(v\) is at most \(r(v)=\prod_{p\mid v}r_p\le m^{\omega(v)}\). This bound is independent of the actual shift digits.

For each \(d\) there are at most \(m^{\omega(d)}\) compatible distinct addresses with that modulus. Indeed at a prime with positive maximum depth, choose one mark attaining the maximum. Its residue fixes all valuations truncated at that depth; the remaining coordinates attaining the maximum are prescribed to have exactly that depth. A prime with zero maximum introduces no choices. This is why the effective modulus is a least common multiple rather than a product over the marks.

## Use the available sieve level separately for each atom

Fix a small \(\xi>0\), and keep \(d\le H^{1-2\xi}\). At this atom choose level \(V=H^{1-\xi}/d\) and \(s=\log V/\log y\ge\xi u\). Use the two-sided [fundamental lemma, Theorem 2.2](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/superscars-for-arithmetic-point-scatters-ii/3CCB969E058792C1803466AE0EF29136#sec2), in dimension at most \(m\), with relative error \(O_m(s^{-s/2})\) and sieve weights bounded by one. The dimension hypothesis follows from \(r_p/p\le m/p\), Mertens' product, and a fixed constant for the primes \(p\le2m\); primes whose forbidden set is complete were already discarded. The empirical mass error of this atom is at most
\[
 O_m\big(q_d(e)s^{-s/2}+H^{-1}V(1+\log V)^{m-1}\big).
\]
For the second term, \(m^{\omega(v)}\le\tau_m(v)\) on squarefree \(v\), and summing the divisor function up to \(V\) gives the displayed \((1+\log V)^{m-1}\) factor. Summing all CRT errors over the kept addresses costs \(O_m(H^{-\xi}(1+\log H)^{2m-1})\), using
\(\sum_{d\le H} m^{\omega(d)}/d\ll_m(1+\log H)^m\).

For the relative error, take
\[
 t=\min\left(\tfrac14,\ \frac{\log(\xi u)}{2\log y}\right).
\]
Then \(s^{-s/2}\le H^{-(1-\xi)t}d^t\). Under Haar the maxima for different primes are independent, and each obeys
\(\Pr(\max_i v_p(x-\alpha_i)\ge a)\le m p^{-a}\).
For a geometric valuation \(G_p\) with tail \(p^{-a}\), the local moment is therefore at most \(1+m(\mathbb E p^{tG_p}-1)\). Summing the Euler-product logarithms as in the preceding shifted-tail estimate gives
\[
 \log\mathbb E_{\rm Haar} d^t=O_m(1+A e^A),\qquad A=t\log y .
\]
Here the geometric expectation has its own normalizing factor \(1-1/p\), so no factor \(\log y\) is lost. Thus the summed relative error is at most \(O_m(H^{-(1-\xi)t}\mathbb E d^t)\). The discarded model mass is at most \(H^{-(1-2\xi)t}\mathbb E d^t\). There is no need to bound the empirical tail separately: since both are probability measures, total variation is at most the absolute error sum on the kept atoms plus the discarded model mass.

If \(t\) is uncapped, \(Ae^A=O_\xi(\sqrt u\log u)\) and the tail's leading exponent is \(-\tfrac12(1-2\xi)u\log(\xi u)\). If it is capped, \(Ae^A\ll_\xi(\log H)/\sqrt u\) so a fixed power-size gain remains. Choose \(\xi\) small relative to \(\epsilon\), absorb the logarithm in the CRT term, and obtain the claimed bound.

This argument retains the cross-mark incidence at every prime; it does not replace joint local states by independent marginal states. It can therefore transfer the three-mark CRT trade, or higher finite address events, with the same uniform quantitative error.
