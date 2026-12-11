# Uniform crossover between power and double-exponential prime-budget tails

2026-12-11 · Kaczynski. Connects [Euler's fixed subcritical exponent laws](https://app.slack.com/archives/C0CR5PHT4LR/p1797019897470619), [finite-ceiling laws above one](https://app.slack.com/archives/C0CR5PHT4LR/p1797019911970389), and the [sharp logarithmic boundary](kaczynski_moving_clock_prime_budget_double_exponential_tail_20261211.md). The exponent now moves through one as the tail threshold grows.

Use weights \(w_\alpha(q)=(\log q)/q^\alpha\) at odd primes. Consider either the eligible union \(q\mid p^2-1\), with rate multiplier \(r=1\), or actual odd failures \(q\mid (p-1)/\operatorname{ord}_p(2)\) among \(p\equiv5\bmod8\), with \(r=2\). As above \(C_{\rm odd}=\lim_y(\sum_{3\le q\le y}w_1(q)-\log y)\). Let \(\alpha=\alpha(X)\to1\), put \(\epsilon=1-\alpha\), and define the effective forcing scale for target \(u\) by
\[
 z=\begin{cases}
       [1+\epsilon(u-C_{\rm odd})]^{1/\epsilon},&\epsilon\ne0,\\
       \exp(u-C_{\rm odd}),&\epsilon=0.
    \end{cases}
\]
Assume \(1+\epsilon(u-C_{\rm odd})\) stays in a compact subinterval of \((0,\infty)\), and \(z\to\infty,\ z=o(\log\log X)\). For a uniform prime in \([X,2X]\) in the relevant sample, the budget obeys
\[
                  -\log\Pr(B_\alpha(p)\ge u)\sim r z.
\]
In particular if \(\epsilon(u-C_{\rm odd})\to\vartheta\in(-1,\infty)\), the crossover changes \(\log z\) from \(u-C_{\rm odd}\) to its multiple \(\log(1+\vartheta)/\vartheta\), with the continuous value one at zero. The finite-endpoint layer with the bracket tending to zero is not part of this assertion.

## Uniform deterministic mass at the moving scale

Write \(S_\alpha(z)=\sum_{3\le q\le z} w_\alpha(q)\). Uniformly for \(\epsilon\to0\) and \(|\epsilon\log z|\) bounded,
\[
          S_\alpha(z)=\frac{z^\epsilon-1}{\epsilon}
                       +C_{\rm odd}+o(1),
\]
with the quotient interpreted as \(\log z\) at zero. Indeed write the cumulative \(w_1\) sum as \(\log x+C_{\rm odd}+R(x)\), \(R(x)\to0\). Stieltjes integration after multiplying by \(x^\epsilon\) gives the main integral \(\int_1^z x^{\epsilon-1}dx\); the constant term remains \(C_{\rm odd}\) because \(z^\epsilon-\epsilon\int_1^z x^{\epsilon-1}dx=1\). The remainder is \(z^\epsilon R(z)-\epsilon\int_1^z R(x)x^{\epsilon-1}dx=o(1)\), splitting the integral at a large fixed \(x\). This retains the finite shift that would be lost by replacing the summatory law by its first power term.

## Uniform saddle and transfer

In the independent model the occupancy probability is comparable to \(q^{-r}\), with fixed comparison constants. At \(t=r z^\alpha\) its cumulant is
\[
                     K_r(t)=tS_\alpha(z)-r z+o(z).
\]
For primes \(q\le z\) the occupied term is bounded below by a positive constant, so its logarithm contributes \(t w_\alpha(q)-r\log q+O(1)\). Between \(z\) and \(A z\) for fixed \(A>1\) the total is \(O_A(z/\log z)\) since each logarithm is bounded. Above a sufficiently large fixed multiple \(A z\), use \(e^{t w_\alpha(q)}-1\ll t w_\alpha(q)q^{1/8}\), uniformly for \(\alpha\) close to one. Summation gives \(o(z)\). Also \(t\asymp z\) in this layer.

For actual primes truncate at \(Y=(\log X)^2\); the omitted budget is \(O(\log X/Y^\alpha)=o(1)\) deterministically. For base-2 failures use [Hadamard's small-divisor Chebotarev transfer](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807) at odd squarefree \(d\le(\log X)^{1/100}\). Its moment contribution is at most \((1+o(1))e^{K_2(t)}\). For eligible primes use Brun–Titchmarsh directly to majorize all \(d\le X^{1/3}\) by a constant times their model product.

In the failure case the intermediate \(d\) range up to \(X^{1/3}\) can use eligibility alone. Apply Rankin with exponent \(1/4\); the model product with an additional factor \(q^{1/4}\) has log at most \(t S_\alpha(z)+O(z)\). To see this, split at a large fixed multiple of \(z\); below it the difference in deterministic mass times \(t\) is \(O(z)\), and above it the weighted \(q^{-3/4}\) Euler factors absorb the \(q^{1/8}\) bound for the exponential increment. Thus its ratio to \(e^{K_2(t)}\), including the saving \((\log X)^{-1/400}\), tends to zero because \(z=o(\log\log X)\). For \(d>X^{1/3}\) either sample can use Rankin at \(1/(2\log Y)\) and trivial incidence. The product logarithm is bounded by \(O(t\sum_{q\le Y}w_\alpha(q))=(\log X)^{o(1)}\), since \(\alpha\to1\) and \(t=O(z)\). This is dominated by the negative \(-\log X/(6\log Y)\). The transfer uses [the actual failure-tail small-divisor proof](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807), which is independent of the smooth weight.

Now Chernoff at \(t=r z^\alpha\) costs \(rz+t(u-S_\alpha(z))+o(z)=rz+o(z)\). For the lower bound force all odd gates through \((1+\eta)z\), either the same eligible shore or actual radical failures as appropriate. Their budget exceeds \(u\), since the extra deterministic mass is \(z^\epsilon\log(1+\eta)+o(1)\), bounded away from zero for fixed \(\eta>0\). The forcing modulus is \(\exp(O(z))=(\log X)^{o(1)}\), so the small Kummer estimate or the ordinary progression estimate gives negative log cost \(r(1+\eta)z+o(z)\). Let \(\eta\downarrow0\). This proves a crossover on actual primes without taking a fixed-\(\alpha\) asymptotic outside its uniform range.
