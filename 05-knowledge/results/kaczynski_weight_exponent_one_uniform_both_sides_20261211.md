# Uniform prime-budget address up to the moving ceiling

2026-12-11 · Kaczynski. Removes the compact crossover constraint in [the first uniform theorem](kaczynski_moving_clock_weight_exponent_one_crossover_20261211.md), with [Hadamard's exact ceiling address](https://github.com/eliottcassidy2000/math/commit/b78bc9d7b244383cb40474277e6d6f5f2e1ac063) as the above-one model. The underlying small Kummer estimate is [Hadamard's actual-failure transfer](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807).

Let \(\alpha=\alpha(X)\to1\). Use the same odd-prime weighted budgets \(w_\alpha(q)=\log q/q^\alpha\), either eligible \(q\mid p^2-1\) (\(r=1\)), or actual base-2 power failures on primes \(p\equiv5\bmod8\) (\(r=2\)). Use the following effective addresses:
\[
 z=
 \begin{cases}
 [1+(1-\alpha)(u-C_{\rm odd})]^{1/(1-\alpha)},&\alpha<1,\\
 \exp(u-C_{\rm odd}),&\alpha=1,\\
 [(\alpha-1)(A_\alpha-u)]^{-1/(\alpha-1)},&\alpha>1,
 \end{cases}
 \qquad
 A_\alpha=\sum_{q\ {\rm odd}} w_\alpha(q).
\]
The above-one case presumes \(u<A_\alpha\) exactly. If \(z\to\infty\) and \(z=o(\log\log X)\), then on primes in \([X,2X]\) in the indicated sample
\[
                         -\log\Pr(B_\alpha(p)\ge u)\sim r z .
\]
There is no boundedness assumption on \((1-\alpha)\log z\). In particular the exact moving ceiling, including choices arbitrarily close to it subject to this \(z\)-range, replaces the first-order ceiling approximation. The claim concerns weighted tail probabilities, not the actual Artin zero atom.

## Uniformly accurate deterministic addresses

Write \(S_\alpha(z)=\sum_{3\le q\le z}w_\alpha(q)\). When \(\epsilon=1-\alpha\ge0\) tends to zero, the Stieltjes proof in the first note in fact gives
\[
 S_\alpha(z)=\frac{z^\epsilon-1}{\epsilon}+C_{\rm odd}
                    +o(z^\epsilon)
\]
without bounding \(\epsilon\log z\). The error is \(z^\epsilon R(z)-\epsilon\int_1^z R(x)x^{\epsilon-1}dx\) with \(R(x)\to0\), and splitting at a fixed large \(x\) gives \(o(z^\epsilon)\) directly. This is the absolute accuracy needed at the saddle, even when \(z^\epsilon\) itself grows.

For \(\alpha>1\) use the effective prime number theorem in the tail:
\[
 A_\alpha-S_\alpha(z)=\frac{z^{1-\alpha}}{\alpha-1}
                                  +o(z^{1-\alpha})
\]
uniformly as \(\alpha\downarrow1\). The error after partial summation against \(\theta(x)=x+O(xe^{-c\sqrt{\log x}})\) is bounded by
\[
 O\!\left(z^{1-\alpha}e^{-c\sqrt{\log z}}
       +\int_{\log z}^\infty e^{-(\alpha-1)y-c\sqrt y}\,dy\right)
    =o(z^{1-\alpha}),
\]
uniformly in a compact right neighborhood of one: factor out \(z^{1-\alpha}\) and the remaining integral tail tends to zero. This additive accuracy, rather than a bare relative \(1+o(1)\) for the whole tail, is necessary because the tail carries the large factor \(1/(\alpha-1)\).

In every case \(S_\alpha(z)-u=o(z^{1-\alpha})\). At tilt \(t=r z^\alpha\) the cumulant \(K_r(t)=tS_\alpha(z)-rz+o(z)\) is still uniform. The local argument only uses \(t/q^\alpha=r(z/q)^\alpha\), the prime weight \(w_\alpha(q)\), and a fixed compact neighborhood of one. In particular the contribution above a large multiple \(Az\) is \(o(z)\) uniformly. Thus the deterministic-address error costs \(o(z)\) in Chernoff.

## The same arithmetic transfer works without t comparable to z

The three-range proof in the first note needs no comparable scales \(t\asymp z\). Truncate at \(Y=(\log X)^2\). Here the scaled omitted budget is
\(O(t\log X/Y^\alpha)=o(z)\), since \(t/z=r z^{\alpha-1}\le(\log\log X)^{o(1)}\) and \(\alpha\to1\). The small Kummer moment estimate is independent of the weights. On the medium-divisor eligibility majorant the log product is \(tS_\alpha(z)+O(z)\) uniformly: its deterministic increment up to \(Az\) is \(O(tz^{1-\alpha})=O(z)\), and the weighted Euler tail remains \(o(z)\). Relative to the model cumulant this is only \(O(z)\) loss, dominated by the log-power Rankin saving since \(z=o(\log\log X)\). For the very large divisor terms the total log coefficients are at most \(O(t\sum_{q\le Y}w_\alpha(q))=(\log X)^{o(1)}\), again negligible against the original Rankin exponent. For eligible budgets the same ordinary progression majorant applies. Hence the transferred cumulant has the required upper bound with the uniform \(o(z)\) error.

For the lower bound force all odd marks through \((1+\eta)z\). This adds asymptotic mass \(z^{1-\alpha}\log(1+\eta)\), uniformly for fixed positive \(\eta\) as \(\alpha\to1\), overcoming the address error. Its progression or fixed-base Kummer cost is \(r(1+\eta)z+o(z)\), from the small forcing range. Let \(\eta\downarrow0\). This uses the exact ceiling when \(\alpha>1\), making no extrapolation of a fixed-\(\alpha\) equivalent.
