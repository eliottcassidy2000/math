# Which high moments remain for the true disk?

**PROVED reduction.** There is an all-orders result at both ends of the dual range. The unresolved question can be stated as a **mixed moment** that requires exactly the same $r_2$ on the two sides. It cannot be inferred merely from the gap-density statement in [the Fourier calculation](FOURIER.md).

Write $R$ for a large dyadic radius, $X=R^2$, $e(z)=\exp(2\pi iz)$, and $\delta=1-\rho$. Put
$$
 A(x)=1+\sum_{m\le x}r_2(m),\qquad P(x)=A(x)-\pi x,\qquad
 F(t)=t^{-1/2}P(t^2)\quad(t>0)
$$
and set $F=0$ for $t\le0$. Choose a smooth nonincreasing $\chi$ on the positive axis, one through 1, zero from 2 onward. Put $\phi(v)=\chi(v)-\chi(2v)$ and let $\Phi$ be the Schwartz function with $\widehat\Phi(s)=\phi(s^2)$ for $s>0$, zero elsewhere. We use $\widehat f(s)=\int f(x)e(-sx)\,dx$. For dyadic $1\le M\le R$ put
$$
\begin{aligned}
 S_M(t)&=\sum_m \phi(m/M)\,r_2(m)m^{-3/4} e(t\sqrt m),\\
 D_M(t)&=2\pi e(3/8)\int_{\mathbb R}\sqrt M\,\Phi(\sqrt M(t-u)) F(u)\,du .
\end{aligned}
$$
The second quantity uses the actual physical disk, with all its jumps, at radii within a rapidly decreasing weight of width $M^{-1/2}$. The first is supported on frequencies from squared norms between $M/2$ and $2M$.

Take a fixed smooth nonnegative $w$, supported in $(1/2,3)$, at least one on $[3/4,9/4]$. For fixed integer $q\ge2$ define
$$
 H_q(R,M)=\frac1R\int w(t/R)\,|S_M(t)D_M(t)|^q\,dt .
$$
Fix any $0<\delta_0<\delta$, for example $\delta_0=0.999\delta$. The following statements are equivalent.

1. Hardy's bound $P(x)\ll_\epsilon x^{1/4+\epsilon}$ holds for every $\epsilon>0$.
2. For an unbounded subsequence of the [angular denominators](../cassidy_tournament_20261229/ANGLE.md#the-boundary-at-2000), the estimate
$$
         H_q(R,M)\ll_q R^{2\delta}M^{-1/2}                         \tag{1}
$$
holds uniformly over dyadic $R,M$ with
$$
          R^{\,4\delta_0/(q-1)}< M < R^{\,1-2\delta_0/(q-1)} .           \tag{2}
$$
There is no condition in (2) at either endpoint. The bound in (1) outside (2) is **proved for every fixed integer $q\ge2$**. This includes order 160 for $q=80$. The endpoints move with $q$.

## Two exact arithmetic inputs

For $t\in[R/2,3R]$ we have
$$
  D_M(t)=S_M(t)+O_\epsilon(R^{-1/2+\epsilon}),\qquad
  |S_M(t)|\ll_\epsilon R^\epsilon
              \min(M^{1/4},(R/M)^{1/2}).                           \tag{3}
$$
For the first assertion insert the [truncated Hardy–Voronoi formula (1.15)](https://arxiv.org/pdf/math/0411537#page=5) with cutoff $\lfloor R^2\rfloor$ in the convolution for $u\in[R/4,4R]$. Its normalized remainder is $O_\epsilon(R^{-1/2+\epsilon})$. The raw main oscillation in $F$ is $\pi^{-1}$ times the sum with cosine phase $2\pi u\sqrt m-3\pi/4$. Beyond this interval the rapid decay of $\Phi$ beats both the polynomial bound on the finite sum and the elementary estimates $F(u)=O(u^{1/2})$ at infinity and $O(u^{-1/2})$ near zero. Extending the finite trigonometric polynomial to the full real line and taking the Fourier multiplier selects exactly the positive frequencies with weight $\phi$. Endpoint corrections from half-weight conventions fit the remainder.

The first size estimate for $S_M$ follows by summing absolute values. For the second, first bound the **real** cosine sum on this band by subtracting truncated formulas with comparable cutoffs $\asymp M$ and applying partial summation. The resulting bound on $[R/4,4R]$ is $O_\epsilon(R^\epsilon (R/M)^{1/2})$. Small bounded $M$ are immediate. To extract the complex sum from the real part, convolve with a Schwartz kernel whose multiplier equals one on $[1/\sqrt2,\sqrt2]$ and vanishes outside $(1/2,2)$, scaled in frequency by $\sqrt M$. The kernel has a uniform $L^1$ norm and the cost outside the interval is rapidly decreasing by the trivial band bound. Multiplication by the fixed factor $2e(3/8)$ recovers the positive-frequency sum. This use of the physical phase is essential.

Also
$$
      \frac1R\int w(t/R)|S_M(t)|^2\,dt\ll_\epsilon R^\epsilon M^{-1/2}.
                                                                    \tag{4}
$$
Indeed the spacing is $\gg M^{-1/2}$, so the absolute Fourier row sum after scaling by $R$ is $O(1)$ by rapid decay and $R\ge M$. The squared coefficients sum to $O_\epsilon(M^{-1/2+\epsilon})$.

## Proof at all orders and both ends

By (3), $|S_M D_M|^q$ is bounded above by a constant times $|S_M|^{2q}+O_\epsilon(R^{-q+\epsilon})$, and the reverse bound with the same error follows by separating $|S_M|$ at twice the error in (3). Thus the mixed estimate and the pure band estimate are equivalent for the true disk. Using (4) for two factors and (3) for the rest gives
$$
 H_q(R,M)\ll_{q,\epsilon}
  \frac{R^\epsilon}{\sqrt M}\min(M^{(q-1)/2},(R/M)^{q-1})
       +R^{-q+\epsilon}.                                           \tag{5}
$$
Off (2) the minimum is at most $R^{2\delta_0}$. Take $\epsilon<2(\delta-\delta_0)$ to obtain the fixed allowance including both endpoints.

If Hardy holds, $F(u)\ll_\epsilon R^\epsilon$ on the comparable interval. Then convolution in (3) bounds $S_M$ by a subpower uniformly in $M$. Equation (4) now gives (1) on **all** bands for each fixed $q$.

Conversely assume (1) on the indicated middle range with the stated choice of $\delta_0$. It holds throughout by (5). Fix a smooth compactly supported multiplier equal to one through the frequency range of $S_M$, which is contained in $[0,2\sqrt M]$, again by scaling a fixed function. Its inverse transform reproduces $S_M$. Hölder's inequality against the absolute kernel, with its bounded integral and supremum $O(\sqrt M)$, gives for $R\le t\le2R$
$$
 |S_M(t)|^{2q}\ll_q
 \sqrt M\int w(u/R)|S_M(u)|^{2q}\,du+O_q(R^{-2})
      \ll_q R^{1+2\delta}.
$$
For the tail outside $[3R/4,9R/4]$ use rapid decay and the trivial band bound. Summing dyadic $M$ telescopes to the multiplier $\chi(m/R)$ on positive integer $m$. The real part with the disk phase recovers $F(t)$ with error $O_\epsilon(R^\epsilon)$ by averaging truncated formulas with cutoffs between $R$ and $2R$. It follows that
$$
                 F(t)\ll_{q,\epsilon}
                  R^{(1+2\delta)/(2q)}\log R+R^\epsilon .
$$
Choosing a single sufficiently large available $q$ for each required loss proves Hardy. No uniformity in $q$ is needed.

**What this removes.** In the regime $M\asymp R$ the actual smoothed band has all fixed moments bounded by $O_{q,\epsilon}(R^{-1/2+\epsilon})$. For high orders this is far stronger than integrating the uniform error of the local gap law absolutely. The open estimate concerns intermediate bands, and [the integer comparison](INTEGER.md) shows why it matters which physical count is paired with a given spectrum.
