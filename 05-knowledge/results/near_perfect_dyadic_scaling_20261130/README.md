# The near-perfect marker at 20: exact dyadic scaling and its guard

November 30, 2026. Builds on the [five-divisor overlap](../aliquot_divisor_overlap_20261028/THEORY.md), [divisor boxes](../grid_aliquot_overlap_20261028/PROOFS.md), the [earlier quasiperfect/Chan–Pak session](../session260_quasiperfect_chanpak_20261111/SYNTHESIS.md), and the [square-sum birth coincidence](../aliquot_square_sum_birth_coincidences_20261130/README.md).

## 1. Which plus one?

For \(n>1\), put \(s(n)=\sigma(n)-n\) and \(D(n)=s(n)-n\). The sum of proper divisors **other than 1** is \(s(n)-1\). Thus the requested marker is
\[
 2+4+5+10=21=20+1,\qquad s(20)=22=20+2.
\]
So \(D(20)=2\). For even \(n>2\), \(D(n)=2\) says that the proper divisor 2 can be omitted to leave a sum of \(n\). This is near-perfect with redundant divisor 2 in the sense of [Shevelev](https://arxiv.org/abs/1011.6160). It differs from the literal \(s(n)=n+1\) (quasiperfect) problem, on which see [Hagis and Cohen](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/773348EC71E156E2E460DCC03D55030D/S1446788700018401a.pdf/some-results-concerning-quasiperfect-numbers.pdf).

## 2. Exact scaling within each odd core

Write \(n=2^a m\) with \(m\) odd, and \(M=2^{a+1}-1\). Multiplicativity gives
\[
 D(2^a m)=M s(m)-m=2^{a+1}s(m)-\sigma(m),\qquad
 D(2^{a+1}m)=2D(2^a m)+\sigma(m).
\]
The centered observable \(D(2^a m)+\sigma(m)\) doubles with each step, rather than \(D\) alone. A prescribed excess occurs at most once on each odd core \(m>1\). The core \(m=1\) gives the familiar entire deficiency-one tower, \(D(2^a)=-1\). This is literal scaling on the divisor box, not a conjugacy for the iterated aliquot map; the next iterate can change odd core.

**Prime-core row.** If \(m=q\) is an odd prime then \(s(q)=1\), so the excess-\(j\) condition is exactly \(q=2^{a+1}-1-j\). The parallel \(j=0\) and \(j=2\) rows are the classical Mersenne perfect family and the shifted-power near-perfect family. For \(j=2\), putting \(k=a+1\) gives \(q_k=2^k-3\), \(q_{k+1}=2q_k+3\). One can repeat the formula forever, but every site must pass its own prime test. The first cases are \(20,104,464,1952\); \(650\) is a genuine additional composite-core example, as recorded by [Li, Ma and Zhang](https://publi.math.unideb.hu/paper/1759/download/). Unlike the Mersenne case, the exponent need not be prime: \(k=4\) and \(6\) give \(13\) and \(61\). The first prime \(q_3=5\) also marks an entire later forbidden exponent class: \(k\equiv3\bmod4,\ k>3\) gives composite \(q_k\). Likewise \(k\equiv8\bmod10\) is forbidden by 11, since 2 has order ten modulo 11 and \(2^8\equiv3\). So the recursion comes with repeating holes on the exponent line. Infinitely many primes of the form \(2^k-3\) would give infinitely many excess-two markers; the recursion does not establish that prime supply.

**Why literal plus one behaves differently.** If \(a\ge1\) and \(D(2^a m)=1\), then \(\sigma(m)\) is odd, so \(m\) is a square (pair its divisors). Also \(m\equiv-1\bmod M\). Since \(M\equiv3\bmod4\), it has a prime factor congruent to \(3\bmod4\); \(-1\) is not a square there. Thus there is no even quasiperfect number. For odd quasiperfect \(n\), oddness of \(\sigma(n)\) again forces a square. The general odd existence question is not decided by this argument.

## 3. A valuation barrier to repeating one fixed chart

For \(a\ge1\), the excess-two equation is
\[
 Ms(m)=m+2,\qquad
 \sigma(m)=2^{a+1}s(m)-2,\qquad
 \frac{\sigma(m)}{m}=\frac{2^{a+1}}{M}+\frac{2}{Mm}.
\]
The middle equation gives \(v_2(\sigma(m))=1\), so \(m=p^{4j+1}u^2\) with \((p,u)=1\) and \(p\equiv1\bmod4\). In fact each even-exponent block has odd divisor sum, and an odd-exponent block \(p^e\) has divisor sum \((1+p)\sum_{i=0}^{(e-1)/2}p^{2i}\). Its 2-adic valuation is one exactly if \(p\equiv1\bmod4\) and \((e+1)/2\) is odd. This is analogous to the Euler form for odd perfect numbers, but here it is a property of the **odd core of an even** number.

**Valuation gap lemma.** Fix \(r,h\). The closure, in the real numbers, of the odd abundancy ratios \(\sigma(m)/m\) with \(\omega(m)\le r\) and \(v_2(\sigma(m))\le h\) contains only positive rationals of 2-adic valuation at most \(h\). To prove this, pass to a subsequence with a fixed number of prime factors and write them in increasing order. Along a further subsequence each prime coordinate is constant or tends to infinity. For a constant prime the exponent is constant or tends to infinity. The local factors, respectively, are an exact \(\sigma(p^e)/p^e\), a limiting \(p/(p-1)\), or 1 for an escaping prime. All limiting \(p/(p-1)\) have negative 2-adic valuation. The exact factors together contribute at most \(h\), since this already holds in the entire subsequence and their numerators are the only possible positive contributors in this accounting. The finite product gives the result.

**Consequence.** For every fixed \(a\ge1\) and fixed bound on the number of odd prime factors, only finitely many excess-two markers occur. The limiting target \(2^{a+1}/M\) has valuation \(a+1>1\), so it is separated by a positive real gap from the bounded-support chart. The correction \(2/(Mm)\) cannot keep crossing that gap as \(m\to\infty\). Thus an infinite family must escape to growing dyadic depth or to growing prime support. More generally for prescribed nonzero even excess \(j\) with \(v_2(j)<a+1\), the same argument gives finiteness with \(h=v_2(j)\) and correction \(j/(Mm)\). For genuine odd quasiperfect numbers the valuation-zero version gives finiteness at every fixed prime-support size, not a universal bound on support size. For the odd perfect equation the target valuation one is not excluded by the Euler-form parity condition alone.

The gap is effective in principle: for a cutoff \(B\), interval-enclose any prime \(p>B\) by the factor interval \([1,1+1/B]\), and for \(p\le B\) group exponents above \(B\) in the interval \([\frac p{p-1}(1-p^{-(B+2)}),\frac p{p-1}]\). Give each remaining finite prime and exponent its exact ratio. Drop any product box whose exact factors use more than \(h\) units of 2-adic valuation. The maximum box width tends to zero at fixed \(r\) as \(B\) grows. If boxes met arbitrarily small neighborhoods of the forbidden target for arbitrarily large \(B\), their products would have a subsequence with precisely the three factor limits in the lemma, yielding the same contradiction. Thus increasing \(B\) until the boxes miss the correction interval \(R+[-|j|/(MB),|j|/(MB)]\) gives a computable search bound \(m\le B\). This is a bounded-support method, not a bound uniform in \(r\).

## 4. A complete low-depth slice: why 650 survives

Among \(n=2m\) with at most two odd prime factors, \(650\) is the only excess-two marker. For \(m=1\) the excess is \(-1\). A sole prime-power core \(p^e\) would give \(3s(p^e)=p^e+2\), or \(p^e(4-p)=2p+1\); for \(p\ge5\) the left side is negative and for \(p=3\) it would require \(3^e=7\). For the two-prime case write \(m=p^{2b}q^e\), \(b\ge1\), \(q\equiv e\equiv1\bmod4\). The ratio is \(4/3+2/(3m)\).
* The even-exponent prime cannot be 3: already \(13/9>4/3+2/(3\cdot45)\). Both primes cannot be at least 7, since \((7/6)(11/10)<4/3\). Hence one is 5. If the other is at least 17, even its limiting product \((5/4)(17/16)\) is too small.
* For \(q=5\) the other prime is 7, 11 or 13. If \(e\ge5\), the lower bound \((3906/3125)(183/169)\) exceeds \(4/3+2/(3\cdot245)\). For \(e=1,p=7\) the lower bound \((6/5)(57/49)\) also exceeds it; for \(p\ge11\), the upper bound \((6/5)(11/10)\) is too small.
* For \(p=5\) the special prime must be \(13\). Increasing either exponent from \((2,1)\) makes the product at least the lesser of \((781/625)(14/13)\) and \((31/25)(183/169)\), both above \(4/3+2/(3\cdot325)\). At \((2,1)\), \(3\sigma(5^2\cdot13)=3\cdot31\cdot14=1302=2\cdot650+2\).

For another view of the exceptional branch, if the special exponent is one and \(m=q u^2\) with \((q,u)=1\), then \(B=\sigma(u^2)\), \(L=s(u^2)\) give the exact selector \(q=(MB-2)/(u^2-ML)\). If \(u>1\) then positivity requires \(M<u^2/L<u\), since \(u\) and 1 are both proper divisors of \(u^2\). Thus every fixed square cofactor admits only finitely many dyadic slots, each with at most one candidate \(q\), and the prime guard still applies.

On the square-sum side 20 marks a new circuit bit and happens to have \(s(20)=|E(Q_{20})|\). It does not give a square-sum edge \(20\)–\(22\), and that edge-count equality does not repeat on the near-perfect tower; see the [complete cutoff theorem](../aliquot_square_sum_birth_coincidences_20261130/README.md). The repeatable structure is the affine divisor-box scaling with explicit arithmetic guards.
