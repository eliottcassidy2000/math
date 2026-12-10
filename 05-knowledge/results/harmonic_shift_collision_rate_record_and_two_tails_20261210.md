# The shifted collision rate has a universal upper tail and a logarithmic lower edge

December 10, 2026. The [shifted rough-address law](prime_valuation_shift_averaging_recovers_independent_zeta_law_20261210.md) expresses collision rates by local products. [Euler's maximal pair envelope](https://app.slack.com/archives/C0CR5PHT4LR/p1796873796671119) continues to all tuple sizes. The same normalization also makes the random upper-tail constant exactly 1. These are statements about rate constants in the fixed-shift asymptotic, not a proof of matching rates at prime-detecting precision.

## The absolute collision-rate constant

Fix \(k\ge2\); use offsets \(H=(0,h_1,\ldots,h_{k-1})\) distinct with \(1\le h_i\le T\). Let \(A_p(H)\) be the local density that all translated valuations at \(p\) agree. If \(a=\min_i v_p(h_i)\) and \(\nu\) is the number of distinct residues of the offsets divided by \(p^a\) modulo \(p\), then
\[
 A_p(H)=1-\nu/p^{a+1}.
\]
Valuations of the translation below \(a\) agree automatically; at level \(a\), exclude those \(\nu\) first-digit classes; higher common valuations cannot occur. The absolute rate coefficient is
\[
 B_k(H)=e^{-k\gamma}\prod_p\frac{A_p(H)}{(1-p^{-1})^k},
\]
i.e. the limit of \((\log y)^k\prod_{p\le y}A_p(H)\). If a local factor vanishes we set \(B_k(H)=0\).

As \(T\to\infty\), uniformly random offsets as above give a limiting variable \(\mathcal B_k\) with the same Euler-product formula, using independent uniform offsets in \(\mathbb Z_p^{k-1}\) at different primes. Indeed finite \(p\)-adic trays follow from CRT and the tail over \(p>Y>2k\) is uniformly controlled. For \(p>2k\),
\[
 -C_k/p^2\le \log\frac{A_p}{(1-p^{-1})^k}
 \le C_k/p^2+C_k\mathbf1_{\{\text{some two offsets coincide mod }p\}}/p.
\]
When no pair coincides, \(A_p=1-k/p\); otherwise \(1-k/p\le A_p\le1\). For distinct offset samples the chance of a coincidence at \(p\le T\) is \(O_k(1/p)\), and for \(p>T\) it is zero. The expected absolute log tail is \(O_k(\sum_{p>Y}p^{-2})=o(1)\), and the same estimate in the independent local law ensures almost sure convergence of the absolute log tail. The finitely many possible zero factors do not change weak convergence. This is an equal-valuation product rather than the ordinary singular series, but uses the same finite-CRT plus product-tail mechanism as [Kowalski's Euler-product distribution framework](https://www.impan.pl/shop/en/publication/transaction/download/product/82780#page=1).

## Upper tail: the Mertens normalization cancels exactly

The sharp iterated-log asymptotic is
\[
 \boxed{\quad
 \lim_{x\to\infty}
 \frac{\log\log(1/\Pr(\mathcal B_k>x))}{x^{1/k}}=1 .
 \quad}
\]
It is unchanged if conditioned on the positive-rate sector, which has positive probability independent of \(x\).

For the upper bound on probability, take \(z=\exp((1-\delta)x^{1/k})\), with \(\delta\in(0,1)\) fixed. All factors \(p\le z\), *including* the leading \(e^{-k\gamma}\), are bounded in product by
\[
 e^{-k\gamma}\prod_{p\le z}(1-p^{-1})^{-k}
   =(\log z)^k(1+o(1)) .
\]
Thus the large-prime tail must contribute a fixed positive amount to the logarithm. By independence and the displayed local bound, its positive part has a bounded exponential moment with parameter \(z\): at \(p>z\) the excess over the baseline \(C_k/p^2\) is at most \(C_k/p\) and active with probability \(O_k(1/p)\), so its individual mgf is at most \(1+C'_k z/p^2\). Sum over \(p>z\) to get \(O_k(1)\) in the logarithm. Exponential Markov gives \(\Pr(\mathcal B_k>x)\le C_k e^{-c_{\delta,k}z}\).

For the other bound choose \(z=\exp((1+\delta)x^{1/k})\). Force every nonzero offset to lie in \(p^E\mathbb Z_p\) at every \(p\le z\), for a fixed integer \(E>1\). This event has probability \(\exp(-(k-1)E\sum_{p\le z}\log p)=\exp(-O_{k,E}(z))\). On the event \(A_p\ge1-p^{-E}\) by keeping all translations of valuation below \(E\). The product of these numerator lower bounds is at least \(1/\zeta(E)\). All large-prime factors have product at least \(1-O_k(1/z)\) by the deterministic local lower bound. Thus on the forced event \(\mathcal B_k\ge (1-o(1))(\log z)^k/\zeta(E)>x\) once \(E\) is chosen sufficiently large depending on \(\delta,k\). Send \(\delta\to0\) to finish. Without the leading \(e^{-k\gamma}\) in the definition the constant on the right would be \(e^{-\gamma}\).

The corresponding deterministic record is
\[
 \max_{0<h_i\le T,\ h_i\ \mathrm{distinct}} B_k(H)
       \sim(\log\log T)^k.
\]
For the upper bound take \(z=\log T\). Exceptional large primes divide the nonzero product of pairwise offset differences, of log size \(O_k(\log T)\). There are \(O_k(\log T/\log z)\) such primes above \(z\); their total logarithmic effect is \(O_k(\log T/(z\log z))=o(1)\). For the lower bound take \(h_i=i\,\operatorname{lcm}(1,\ldots,\lfloor(1-\delta)\log T\rfloor)\). For \(p\le (1-\delta)\log T\), every difference is divisible by \(p\), so \(A_p\ge1-k/p^2\), and each fixed prime's depth tends to infinity. Hence the product of these numerators tends to 1 by summability on the prime tail. The larger factors cost \(1+o(1)\), and the prime number theorem for the log lcm makes the offsets fit below \(T\). Thus the random tail reaches the same leading record scale: evaluating \(x\) near \(u(\log\log T)^k\) turns the inverse tail's double logarithm into \(u^{1/k}\log\log T\). This last comparison is about the limiting random law, not a uniform empirical tail assertion at \(x=x(T)\).

## Pair lower edge: an exact inverse logarithm

Condition a random gap to be even, and let \(W=\mathcal B_2/\min_{h\,\mathrm{even}}B_2(h)\). Then
\[
 \boxed{\quad
 \Pr(W\le 1+\varepsilon\mid h\text{ even})
       \sim \frac{e^{-\gamma}}{\log(1/\varepsilon)}
       \qquad(\varepsilon\downarrow0).
 \quad}
\]
Here \(\min B_2=2e^{-2\gamma}\prod_{p>2}(1-1/(p-1)^2)\), attained at \(h=2\). All ratios to the minimum are at least 1 locally. At 2 the event forces \(v_2(h)=1\), of conditional probability \(1/2\). At an odd prime the ratio is 1 if \(p\nmid h\), and the first positive log increment is
\(\log[(1-2/p^2)/(1-2/p)]\sim2/p\). In particular every odd prime below \(1/\varepsilon\) is forbidden for small enough \(\varepsilon\). This bounds the probability above by \(\tfrac12\prod_{2<p\le 1/\varepsilon}(1-p^{-1})\), asymptotic to the stated value by Mertens.

For the lower bound forbid odd prime divisors up to \(Y=\varepsilon^{-1}(\log(1/\varepsilon))^2\) and require \(v_2=1\). The probability of this event has the same asymptotic. Independently, the remaining log tail is nonnegative and has expectation \(O(\sum_{p>Y}p^{-2})=O(1/Y)=o(\varepsilon)\). It lies below \(\log(1+\varepsilon)\) with conditional probability \(1-o(1)\). Thus the low-rate edge is set by avoiding small factors, whereas the distant upper tail is set by jointly forcing multiplicity at almost every small prime. These are opposite uses of the same relational prime data.
