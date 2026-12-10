# The outer-gcd size-bias crossover for zero-work Farey reports

December 10, 2026. The [zero-work all-board law](https://github.com/eliottcassidy2000/math/commit/d3346c4dc0e894fae441ec5eb1da3e128c7dec8a) treats a uniform pair \((q,r)\) and has a logarithmically divergent mean for its scaled gcd. The [exceptional-prime edge law](https://app.slack.com/archives/C0CR5PHT4LR/p1796942579182069) instead weights a **shared** divisor of the two legs after removing a marked large prime. Here the weight is a power of the **outer** gcd \(g=\gcd(q,r)\) itself, with no prime restriction. The transition at exponent one changes the wrap from continuous to atomic.

Put \(q=gb,\ r=ga\) reduced, let \(s\) be the shorter inverse of \(a\bmod b\), and write \(L=\sqrt{X/B}\), \(H=BL\). Assume integer \(1\le B=o(X)\). By the exact decoder, a zero-work address satisfies \(b\ge2\), \(1\le s\le b/2\), \((s,b)=1\), \(Bs<g\le X/b\). Write \(m_b=\varphi(b)/2\) for \(b\ge3\), \(m_2=1\); these are also the counts of shorter reduced wraps at denominator b before the \(Bs<g\) cutoff. The sample at exponent \(w\) weights each allowed address by \(g^w\).

## Critical window

For any fixed real \(\lambda\), let \(w=1+\lambda/\log L\). Then the three variables
\[
 U=\frac{\log b}{\log L},\qquad T=\frac{q}{X},\qquad A=\frac{a}{b}
\]
have asymptotically independent laws. On \([0,1]\), U has density \(e^{-\lambda u}/J(\lambda)\), where \(J(\lambda)=\int_0^1e^{-\lambda u}du\) (with \(J(0)=1\)). The CDF of T is \(t^2\), and A is uniform on \([0,1/2]\). In particular the logarithmic denominator is uniform exactly at \(w=1\), and an exponent approaching one on scale \(1/\log L\) produces a truncated exponential, not an immediate jump to the atomic law. The total (unnormalized) weight is
\[
 Z_w(X,B)=\frac{X^{w+1}}{4\zeta(2)}J(\lambda)\log L
         +O_\lambda(X^{w+1}).
\]

To prove this, truncate to \(b\le L\) and temporarily use \(1\le g\le tX/b\), ignoring the inverse lower cutoff. Both changes have error \(O_\lambda(X^{w+1})\) in the weighted count, also for any subset of retained marks. For \(b>L\) use at most \(X/(Bb)\) inverse addresses and weight \(O((X/b)^{w+1})\) per address. Summing costs \(O(X^{w+1}L^{1-w})=O_\lambda(X^{w+1})\). For \(b\le L\) the extra weight admitted by \(g\le Bs\) is at most \(O(B^{w+1}\sum_{b\le L}b^{w+2})=O(X^{w+1}L^{1-w})\). These estimates are uniform in \(0\le t\le1\).

Now sum g first: the leading term per address is \((tX/b)^{w+1}/(w+1)\); the sum of the power-sum rounding errors costs \(O(X^{w+1})\). Reflecting and inverting addresses bijects them with the shorter reduced \(a/b\). For any interval \(I\subset[0,1/2]\), the number of such \(a/b\in I\) is \(|I|\varphi(b)+O(\tau(b))\), by inclusion-exclusion. The weighted errors from \(\tau(b)\) over \(b\le L\) are bounded, since \(w+1\) stays a fixed distance above 1. Finally
\[
 \sum_{b\le L^u}\frac{\varphi(b)}{b^{w+1}}
    =\frac{\log L}{\zeta(2)}\int_0^u e^{-\lambda v}dv+O_\lambda(1)
\]
uniformly on \(0\le u\le1\): use \(\sum_{b\le Y}\varphi(b)/b^2=(\log Y)/\zeta(2)+O(1)\) and partial summation by \(b^{-\lambda/\log L}\). Thus the joint event \(U\le u,T\le t,A\in I\) has asymptotic probability \(2|I|t^2 \int_0^u e^{-\lambda v}dv/J(\lambda)\). The estimates also give \(O_\lambda(1/\log L)\) error on these boxes. The actual inverse did not need to be equidistributed inside individual partially filled rows: at the critical scale the lost part contributes only \(O(1/\log L)\) of the weight.

## Fixed exponents on either side

For fixed \(0\le w<1\), the all-board volume limit survives reweighting by \((g/H)^w\). Its density on \((b/L,s/L,g/H)=(x,y,z)\) is proportional to \(z^w\) on \(0<y\le x/2,\ y<z<1/x\). The small-b contribution after rescaling is \(O(\delta^{1-w})\) for \(b<\delta L\), by summing \(O(b)(X/b)^{w+1}\). The large-b contribution is \(O(M^{-1-w})\) for \(b>ML\), by summing \(O(X/(Bb))(X/b)^{w+1}\). Thus truncated reweighting legitimately uses the joint volume law. Scaling all coordinates by \(\sqrt t\) gives the CDF \(t^{(3+w)/2}\) for T. The normalizing volume is
\[
 I_w=\int_0^{1/\sqrt2}z^w(1-z^2)\,dz+\frac14\int_{1/\sqrt2}^\infty z^{w-2}\,dz.
\]
Its pole at w=1 has coefficient \(1/4\), matching the critical \(Z_1\sim X^2\log L/(4\zeta(2))\).

For each fixed \(w>1\), the total weight is concentrated on fixed small denominators. The limiting shorter wrap distribution is **atomic**:
\[
 \Pr(A=a/b)\longrightarrow \frac{b^{-w-1}}{\displaystyle\sum_{d\ge2}m_d d^{-w-1}},
\]
one atom for each reduced shorter fraction, including \(1/2\). Independently T now has CDF \(t^{w+1}\). At each fixed address, summing \(g^w\) for \(Bs<g\le tX/b\) gives \(X^{w+1}t^{w+1}/((w+1)b^{w+1})\) asymptotically since \(B=o(X)\). The normalized total at a given b is \(O(b^{-w})\), so dominated convergence covers all denominators. Thus the moment transition really changes the geometry of the wrap, even though the underlying unweighted population has a continuous limiting wrap law.

## Finite check and archive draws

Sum the inverse addresses with prefix powers \(\sum_{g\le k}g^w\). At X=400,000, B=1, the observed probabilities \(U\le1/2\) were 0.2184, 0.4538, 0.7015 for \(\lambda=-2,0,2\), respectively. The limiting values are \(1/(1+e),1/2,e/(1+e)\). At B=17 the analogous probabilities were 0.2029, 0.4369, 0.6872; the direction persists despite the smaller logarithmic scale. These are finite comparisons, not numerical evidence for an unproved approximation theorem.

* [July finite core versus tail audit](https://github.com/eliottcassidy2000/math/commit/16afb024c3705fad22c44616ddab545639a1db95): partition a finite or compact core from the slowly vanishing tail before exchanging limits. Here the subcritical tail bound fails at exponent one and the logarithmic window must be counted separately.
* [CRT stratification of a balanced lattice](https://github.com/eliottcassidy2000/math/commit/f1796f6146cf4327f5d12d8a6708073bc2cafeaa): keep the primitive tag until after counting eligible addresses. Here coprimality contributes a totient and the short wrap is not inferred by summing unmarked denominators.
* [July independent audit of a size-biased tournament census](https://github.com/eliottcassidy2000/math/commit/5c3224375763e44118cd9aa6aafd9b4c6461a873): distinguish representative weights from class counts. The critical law counts a board once per eligible wrap and weights by that wrap’s g; it is not a uniform board law.

The [shared-gcd growing-depth crossover](https://github.com/eliottcassidy2000/math/commit/9f8e8090478d354f05751a767c9181dc7d96b757) optimizes a different random variable, (D=gcd(b,g)), and the [integer first-address edge](https://app.slack.com/archives/C0CR5PHT4LR/p1796942644425309) gives exact extreme reports for D. Neither changes the smooth window for weighting the outer g.

The concurrent [Ferrers moment correction](https://github.com/eliottcassidy2000/math/commit/0cb7d6ea40fd2f637edaad69aeaf70a8ec9aa40c) similarly distinguishes a weak limit from rare events carrying its second moment, but on a discrete geometric ladder. The independent [Pollock two-color extreme allocation](https://github.com/eliottcassidy2000/math/commit/d9a95720f400f6d542a1fef8555a9d7522793dd9) allocates arithmetic rewards across classes; the tilted log-window here comes instead from summing an integer harmonic range. The [Hodge projection sharpness](https://app.slack.com/archives/C0CR5PHT4LR/p1796942602756599) is explicitly sharp only for the tested residue projection method, the same scope distinction as the conditional moment law versus an ordinary sampling law here.
