# The critical composite depth has a full interval of variance corrections

**Status:** unconditional arithmetic result for the reduced-grid discrepancy. The variance interpretation uses the seminar's [composite-grid expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1796941091601639) extending the [growing-depth horocycle proof](https://github.com/eliottcassidy2000/math/commit/116c9d3757a018f254aa677cfa95e110acc507f9). Throughout, $B$ is a positive integer. This is a correction to the second moment, not a change in the weak Haar limit.

Let $F(x)=1_{\{|x|\le1\}}/(1+|x|)^2$, $\Psi_B(u)=\sum_{r\in\mathbf Z}F((r-u)/B)$, and let $\Delta(q,B)$ be the discrepancy obtained by averaging $\Psi_B(u)-B$ over the reduced grid mod $b/(q,b)$ and weighting by $\varphi(b)/(Bb^2)$, summed over all $b\ge1$. Put
$$
A(q)=\sum_{b\mid q}\frac{\varphi(b)}{b^2},\qquad C=\frac{e^\gamma}{\zeta(2)}.
$$
Then uniformly in $q$,
$$
\Delta(q,B)=\frac{A(q)}{4B}\bigl(1+O(B^{-1})\bigr).
$$
Moreover $\limsup_{q\to\infty} A(q)/\log\log q=C$, and the cluster set is exactly $[0,C]$. In particular, for any fixed $c>0$ and $B=\max(1,\lfloor c\log\log q\rfloor)$ the correction has the full cluster interval $[0,C/(4c)]$.

## Relative error and the sequence-specific criterion

On $(0,1)$ the shifted sum has derivative of size $O(1/B)$: on differentiating it becomes $-1/B$ times a shifted Riemann sum of the bounded-variation derivative on $(-1,1)$, whose integral is zero. Thus the endpoint-continuous periodic version of $\Psi_B$ has total variation $O(1/B)$. Its mean is $B\int F=B$, and the original value at phase zero has the extra endpoint contribution $F(1)=1/4$. A reduced grid contains zero exactly when its denominator is 1. For the continuous version, Möbius inversion gives reduced-grid error $O(\tau(t)/(B\varphi(t)))$ at denominator $t$. Summing with $b=gt$, $g\mid q$, and $\varphi(b)/b^2\le 1/(gt)$ gives $O(\sigma_{-1}(q)/B^2)$, since $\sum_t\tau(t)/(t\varphi(t))<\infty$.

For every prime power $p^a$, one has
$$
A(p^a)=1+\frac1p-\frac1{p^{a+1}}
      =\sigma_{-1}(p^a)\left(1-\frac1p\frac{\sigma_{-1}(p^a)-1}{\sigma_{-1}(p^a)}\right).
$$
The parenthetical factor lies in $[1-1/p^2,1]$. Multiplicativity therefore gives $\sigma_{-1}(q)/\zeta(2)\le A(q)\le\sigma_{-1}(q)$. This absorbs the remainder and shows that, along any sequence $B\to\infty$, the discrepancy is $o(1)$ **if and only if** $B/\sigma_{-1}(q)\to\infty$. Using the composite-grid expansion, the same criterion applies to retaining the prime-board variance constant without correction.

## Sharp maximum and every intermediate limit

Set $x=\log q$. The factors from $p\mid q$, $p>x$, have log-product at most $\sum_{p\mid q,\,p>x}1/p\le1/\log x$, by the bound $\log q/\log x$ on their number. Hence
$$
A(q)\le(1+o(1))\prod_{p\le x}(1+1/p)
     \sim C\log x
$$
by [Mertens' third theorem](https://arxiv.org/abs/math/0504289) and the Euler product at 2.

For $Q_y=\operatorname{lcm}(1,2,\ldots,\lfloor y\rfloor)$, every exponent $a_p=\lfloor\log y/\log p\rfloor$ satisfies $p^{a_p+1}>y$, so the total omitted prime-power terms are at most $\pi(y)/y=o(1)$. Thus $A(Q_y)\sim C\log y$. The prime number theorem gives $\log Q_y\sim y$ (Chebyshev bounds suffice for $\log\log Q_y=\log y+O(1)$). This realizes the upper endpoint.

For $0<\lambda<1$, take $q_y=Q_yP_y$, where $P_y$ is a prime between $\exp(y^{1/\lambda})$ and $2\exp(y^{1/\lambda})$ by Bertrand's postulate. The extra Euler factor is $1+o(1)$, and $\log\log q_y\sim\lambda^{-1}\log y$, so the limit is $\lambda C$. The lower endpoint comes from primes, or from any fixed prime raised to growing powers. These exhaust the possible limits by positivity and the upper bound.

Consequently $B\gg\log\log q$ in the sense $B/\log\log q\to\infty$ is the sharp board-uniform scale for eliminating the correction. In contrast, for any $B(q)\to\infty$ the correction tends to zero in natural density: the uniform mean bound
$$
X^{-1}\sum_{q\le X}A(q)\le\sum_{b\ge1}\frac{\varphi(b)}{b^3}=\frac{\zeta(2)}{\zeta(3)}
$$
and Markov's inequality give this by first fixing a lower bound on $B$ and then letting the bound grow. At subcritical growing depths, taking $q=Q_y$ makes the surcharge diverge, even though the bounded-test Haar limit is unchanged.
