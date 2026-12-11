# Predecessor-qualified omissions cover every five-prime odd part

December 11, 2026. The [dyadic inverse-totient retention factors](hadamard_carmichael_disjoint_dyadic_retention_20261211.md) \((2/3,4/5,8/9,16/17,32/33)\) hold on every odd part \(D\) with **at most five distinct prime factors**, and all valuations of those primes are unrestricted.

A terminal prime \(p\) does not actually have to be absent from \(D\). Its chart only needs \(p\) to occur at most simply in every inverse-totient root. If \(\varphi(n)=2^kD\) and \(p^2\mid n\), multiplicativity and \(\varphi(p^e)=p^{e-1}(p-1)\) imply \(p(p-1)_{\rm odd}\mid D\). Thus the chart is legal whenever this product does *not* divide \(D\) for every terminal. For example 127 can serve as a terminal even when \(127\mid D\), unless \(3^2\cdot7\mid D\). This does not say that a terminal appears whenever its predecessor product divides \(D\).

The following four additional charts yield the same five factors. On the left are the absorbers; on the right are the terminals.
- \(\{3,13\}\): \(\{7,19\}\) or \(\{7,53\}\).
- \(\{3,7,13\}\): \(\{19,43,1093\}\), where \(1093-1=4\cdot3\cdot7\cdot13\).
- \(\{3,7,19\}\): \(\{13,29,43\}\).

The [integer replay](../../04-computation/hadamard_carmichael_effective_omissions_five_support_20261211.js) verifies all charts using the same saturated residual and Fermat-switch normalization. It then applies the weaker support-only test: require for each terminal in a selected chart that some prime factor of \(p(p-1)_{\rm odd}\) is missing from \(D\). If \(3\nmid D\), the extra Fermat switch already handles all shifts without any chart. Otherwise encode the relevant 23 prime coordinates by bits. For a support to remain unclassified it must contain 3 and the entire required support of at least one terminal in *each* chart. Exhausting these Boolean patterns gives minimum support size six, with exactly 11 minimum patterns. Extra primes outside these coordinates cannot help meet any test. This proves coverage for all five-prime supports, not only squarefree ones. The minimum pertains to this list of certificates, not to actual failures of the retention bound or to Carmichael's conjecture.
