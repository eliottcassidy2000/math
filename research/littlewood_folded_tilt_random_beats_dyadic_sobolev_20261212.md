# Exact low-mode cutoff is not optimal for Sobolev smoothing

The [dyadic tilt schedule](https://github.com/eliottcassidy2000/math/blob/6a7f411a27220210cc65b7d028ee38c3a247d572/research/folded_tilt_dyadic_schedule_optimal_exact_spectral_cutoff.md) kills as many initial cosine modes as any $r$ folded shifts can kill exactly. But for every $0<s<1/2$, it is **not** optimal for the norm from $H^s$ to $L^2$. There are single infinite schedules whose prefixes beat dyadic smoothing by an exponential factor at almost every choice of independent uniform tilts. This is a distinction between exact zero and small weighted residual, not a better exact cutoff.

Let $t_1,t_2,\dots$ be independent uniform angles in $[0,1]$, and $\Pi$ project onto constants. The [cosine-mode norm](https://github.com/eliottcassidy2000/math/blob/87a7b4f838c8a66d09edb06f5076004d00710831/research/littlewood_folded_tilt_transport_sobolev_mixing_20261212.md) after $r$ shifts is
\[
 M_r=\left\|\prod_{i=1}^r K_{t_i}-\Pi\right\|_{H^s\to L^2}
 =\sup_{j\ge1}(1+j^2)^{-s/2}\prod_{i=1}^r|\cos(\pi jt_i)|.
\]
For $p>0$ set $A_p=\int_0^1|\cos(\pi t)|^p\,dt$. For any positive integer $j$ the same integral holds with $jt$ in place of $t$, since the absolute cosine has period one. Thus independence across stages, with no independence across modes required, gives
\[
 \mathbb E M_r^p
 \le A_p^r\sum_{j\ge1}(1+j^2)^{-sp/2}
\]
whenever $sp>1$. Taking a $p$-th root already proves existence of a length-$r$ schedule with that bound. More strongly, for each fixed $\rho>A_p^{1/p}$, Markov's inequality makes $\Pr[M_r>\rho^r]$ summable in $r$; Borel–Cantelli gives a single infinite schedule, almost surely, whose norm is eventually at most $\rho^r$.

The dyadic schedule has exact norm $(1+2^{2r})^{-s/2}$, as $j=2^r$ is its first surviving mode and has magnitude one. For $s<1/2$, the value $p_0=1/s>2$ satisfies $A_{p_0}<A_2=1/2$, so $A_{p_0}^{1/p_0}<2^{-s}$. By continuity choose $p>p_0$ close enough that this strict inequality persists, and then choose $\rho$ between $A_p^{1/p}$ and $2^{-s}$. This yields the claimed exponential improvement.

For a concrete case, $s=1/3,p=4$ gives $A_4=3/8$. The rate base in the expectation bound is $(3/8)^{1/4}\approx0.78254$, versus dyadic $2^{-1/3}\approx0.79370$. The best possible Sobolev-norm schedule, and in particular the regime $s\ge1/2$, is not decided here.
