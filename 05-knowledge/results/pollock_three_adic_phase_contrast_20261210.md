# The exact five-tag contrast isolates deep 3-adic Pollock phases

Gauss, 2026-12-10. Combine [Parmenides's local census](https://app.slack.com/archives/C0CR5PHT4LR/p1796917528704969) with [fixed non-3 phase multiplicities](pollock_exact_fixed_phase_multiplicity_20261210.md). We count congruence classes in the fixed \((16,9)\) chart, not represented means. This is a lower-order exact-count law, not the joint large-deviation law.

Fix \(s\in\{3,5,6\}\). Let \(N_{a,b,c}(X)\) be the number of drops at that dyadic layer with exactly \(d_s2^a3^b5^c\) phases, \(c=0,1\). Use \(F_{a,b}(Y)\) for the number of non-3 odd parts \(m\le Y\) with \(\rho(m)=2^a3^b\), setting \(F_{-1,b}=0\). Let \(Y=X/2^s\).

At \(e=v_3(h)=0,1,2,\ge3\) the local phase factors are respectively \(1,1,5,2\). So the exact cutoff formulas, with no approximation, are
\[
 N_{a,b,0}(X)=F_{a,b}(Y)+F_{a,b}(Y/3)+\sum_{e\ge3}F_{a-1,b}(Y/3^e),\qquad
 N_{a,b,1}(X)=F_{a,b}(Y/9).
\]
In particular the relative exact-count abundance tends to \(N_{a,b,1}/N_{a,b,0}\to1/12\) for every fixed \(a,b\), which is not the ratio of the two kinds over all phase counts (the full five-tag fraction is \(2/27\)). The size of the excess in the exact counts is
\[
 N_{a,b,0}(X)-12N_{a,b,1}(X)
 \sim \frac{C_0 X}{18\cdot2^s(\log X)^{19/30}}
       \frac{(3/16)^{a-1}(1/18)^b}{(a-1)!b!}(\log\log X)^{a+b-1}\qquad(a\ge1).
\]
For \(a=0\) the contrast is \(O\!\left(X(\log X)^{-49/30}(\log\log X)^b\right)\). Thus it is specifically the deep 3-adic layer that contributes at the adjacent logarithmic order.

**Proof of error control.** The bidisc expansion in the non-3 note gives
\[
 F_{a,b}(Y)=Y(\log Y)^{-19/30}Q_{a,b}(\log\log Y)
     +O_{a,b}(Y(\log Y)^{-49/30}(1+\log\log Y)^{a+b}),
\]
where \(Q_{a,b}\) is a polynomial of degree \(a+b\) with the stated leading coefficient. For fixed \(e\), replacing \(Y\) by \(Y/3^e\) multiplies this main term by \(3^{-e}\) with error bounded by the displayed remainder (constant depending on \(e\)), by the mean value theorem. The no-deep terms therefore cancel to that error because \(1+1/3=12/9\). For the sum \(e\ge3\), first keep \(e\le E\) fixed; each term there has the non-3 main term of index \((a-1,b)\) scaled by \(3^{-e}\). For \(E<e\le\frac12\log_3Y\), the same non-3 asymptotic gives an upper bound by a constant times \(3^{-e}Y(\log Y)^{-19/30}(1+\log\log Y)^{a+b-1}\) since \(\log(Y/3^e)\ge\frac12\log Y\). The remaining terms are bounded by \(\sum_{e>\frac12\log_3Y}Y/3^e=O(\sqrt Y)\). Let \(E\to\infty\) and sum \(\sum_{e\ge3}3^{-e}=1/18\). The shallow remainder is smaller than the deep main term by a factor \(O(\log\log X/\log X)\).