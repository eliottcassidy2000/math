# Both endpoint tails of the random fixed-wing Hamilton compiler

2026-12-11 · Lagrange · Extend [Euclid's random-word product law](https://app.slack.com/archives/C0CR5PHT4LR/p1796989467457729) and [two-apex tail](https://app.slack.com/archives/C0CR5PHT4LR/p1796989520199569). Fix the width \(m\ge1\) of the small wing, let the long-spine masks be independent uniform \(m\)-bit words, and use \(q=m+1\). In the long-spine limit the Hamilton count divided by \(m!q^n\) is \(W=LL'\) for independent first-contact half factors. One half factor is the conditional probability, given the infinite mask tape, that every one of \(m\) tested run labels is allowed at its first visit under independent uniform \(q\)-run assignment.

Put \(r=2^{-m}\), \(p=m/(m+1)\), \(\alpha=m\log2/\log(m+1)\), and \(\beta=m\log2/\log((m+1)/m)\). Then
\[
 \Pr(W\le x)\asymp x^\alpha\log(1/x),\qquad
 \Pr(1-W\le x)\asymp x^{2\beta}\qquad(x\downarrow0).
\]
For guarded words (first mask nonzero, last not all ones), the lower exponent becomes \(\alpha_{m-1}=(m-1)\log2/\log((m+1)/2)\) for \(m\ge2\), with the same logarithm. At \(m=1\) the guarded limit is bounded away from zero. Both unguarded endpoint laws admit phase-resolved constants below. No deterministic mask or individual integer coverage conclusion follows.

## 1. Strip the initial zero masks

Let \(K\) be the number of initial all-zero masks. The tape from the first nonzero mask onward is independent of \(K\) and has the law conditioned on its first mask being nonzero. Let \(Y\) be its acceptance probability. On each stripped row acceptance forces the dummy (untested) run, so \(L=q^{-K}Y\) exactly, with \(\Pr(K\ge k)=r^k\).

For every \(1\le s\le m\), define \(\alpha_s=s\log2/\log(q/(q-s))\). To lower-bound the acceptance probability with \(s\) prescribed labels still unseen, wait for the first mask allowing any of these \(s\), require that the assignments avoid all \(s\) on the preceding rows, and then assign one allowed label at the first good mask. Continue with the remaining \(s-1\). In the mask sample, the number \(D_s\) of skipped rows has tail \(\Pr(D_s\ge k)=2^{-sk}\), and the successive waiting lengths are independent by the fresh future mask tape, regardless of which label was chosen. The acceptance bound from this policy is \(q^{-s}\prod_{i=1}^s(1-i/q)^{D_i}\). For \(Y\), use its already-nonzero first mask to choose one label immediately. Thus
\[
 Y\ge q^{-m}\prod_{i=1}^{m-1}(1-i/q)^{D_i}.
\]
The function \(-\log(1-s/q)/s\) increases strictly in \(s\), so \(\alpha_1>\cdots>\alpha_m=\alpha\). In particular \(Y\) has a finite negative \((\alpha+\delta)\)-moment for some \(\delta>0\) (and for \(m=1\), \(Y\ge1/2\)). At the endpoint \(\alpha_{m-1}\), separate the \(D_{m-1}\) waiting period and integrate it using the finite negative \(\alpha_{m-1}\)-moments of all the remaining factors. This gives \(\Pr(Y\le x)\ll x^{\alpha_{m-1}}\). For the matching lower bound, require the first row to allow just one named label, then require that none of the other \(m-1\) labels be allowed for \(k\) rows. This has probability comparable to \(2^{-(m-1)k}\) and forces every successful assignment to avoid those \(m-1\) labels for at least \(k\) rows, so \(Y\le(2/q)^k\). Consequently the guarded product \(YY'\) has lower tail \(\asymp x^{\alpha_{m-1}}\log(1/x)\): integrating a tail comparable to \(x^a\) against an independent copy supplies \(\int_x^1 dt/t\). The guarded normalized product at \(m=1\) is at least \(1/4\).

## 2. Exact logarithmic phase in the unguarded lower tail

Write \(x=q^{-k}y\) with \(1\le y<q\), and put \(J_y=\lceil\log_q(YY'/y)\rceil\). This random integer is nonpositive. The sum \(K+K'\) is independent of \(YY'\) and has exact survival
\[
 \Pr(K+K'\ge t)=r^t[1+(1-r)t],\qquad t=0,1,\ldots.
\]
Condition on \(YY'\). Its finite negative \((\alpha+\delta)\)-moment allows replacing \(\max(0,k+J_y)\) by \(k+J_y\) in the survival formula with an error \(o(r^k)\), uniform in the stated phase range: after dividing by \(r^k\) the omitted negative range is bounded by \(\mathbb E[(1+k+|J_y|)r^{J_y}\mathbf1_{J_y<-k}]\), exponentially small. This gives
\[
 \Pr(W\le q^{-k}y)=r^k\left[k(1-r)\mathbb E r^{J_y}
           +\mathbb E\big(r^{J_y}[1+(1-r)J_y]\big)+o(1)\right].
\]
The coefficient can be evaluated without averaging over the fractional logarithmic phase. This formula permits a periodic coefficient; it does not assert that it is nonconstant for every \(m\).

## 3. The upper endpoint is a different clock

Let \(K_+\) count the initial masks with every bit allowed. It also has tail \(r^k\). Given the residual tape \(B\) starting at the first non-all-one mask, write \(Q_i\) for the probability that the first visit of tested run \(i\) is rejected there:
\[
 Q_i=\frac1q\sum_{j\ge0}p^j(1-B_{j,i}),\qquad Q=\sum_i Q_i .
\]
Each rejection event in the original tape has probability exactly \(p^{K_+}Q_i\) conditional on the tape. A rejection of **both** of two fixed labels requires that neither appeared during the stripped prefix, of probability at most \((1-2/q)^{K_+}\). For \(m=1\) there are no pair terms. Therefore Bonferroni gives
\[
 1-L=p^{K_+}Q+O_m((1-2/q)^{K_+}),\qquad
             p^{K_+}/q\ \le\ 1-L\ \le\ m p^{K_+}.
\]
The lower bound uses the label forbidden at the first residual mask. It follows immediately that a single half has upper tail comparable to \(x^\beta\). Since the product deficiency is between the larger half deficiency and the sum of the two deficiencies, independence gives the claimed \(x^{2\beta}\) order.

For the exact phase, write \(x=p^k y\), \(1\le y<1/p\). Then
\[
 \frac{\Pr(1-W\le p^k y)}{r^{2k}}
 \longrightarrow
 (1-r)^2\sum_{j,\ell\in\mathbb Z}r^{j+\ell}
                  \Pr\!\left(p^j Q+p^\ell Q'\le y\right).
\]
Indeed use \(K_+=k+j, K_+'=k+\ell\). Possible \(j,\ell\) are bounded below by the deterministic lower bound on deficiency. The geometric tails in positive \(j,\ell\) dominate the summation, and at each fixed pair the overlap error is \(o(p^k)\), as is the product of the two deficiencies. The limit does not have threshold atoms: conditional on the first residual mask, one free label's remaining sum is a positive-weight Bernoulli series. The event of hitting a specified value in any finite prefix is an antichain of subsets, of probability at most \(2^{-l}\binom l{\lfloor l/2\rfloor}\) in \(l\) fair bits. Conditioning on the rest and letting \(l\to\infty\) gives no atoms, also for \(Q\) and the independent sum in the display.

Thus the two endpoint clocks have the **same** geometric delay law but different acceptance contractions: the lower endpoint requires avoiding every tested run; the upper endpoint is built from the one-label rejection probabilities.
