# Two-batch Rule 30 recovery with unequal hidden slip rates

This extends the [exact equal-noise two-anchor bridge](https://github.com/eliottcassidy2000/math/commit/ed034791a7f73c896df6e7546ac3cb35c73061b1) and [Euclid's symmetric interpolation](https://github.com/eliottcassidy2000/math/commit/1c95bf2b14c19cfc3f022a55aa78b76aaee632a4). Use the same stationary binary memory-two source near the nominal 110 cycle. Conditional on predecessor pairs $01,11,10$, take their respective deviation probabilities to be $h_+\delta,h_-\delta,r\delta$ with fixed positive rates. From $00$ follow the nominal exit with probability $1-O(\delta)$, with a fixed positive deviation rate there as well. Observe the whole adjacent-OR mask, then make two batches of literal queries. First let width tend to infinity, then let $\delta\downarrow0$.

Let $K_t$ be the kernel at time $t$ started at $0$ on $\mathbb Z/3$, with jumps $+1,-1$ at rates $h_+/3,h_-/3$ respectively. Let $T,S$ be independent exponentials of rate $r/3$. The exact limiting optimum is
$$
\mathcal C=
\frac23-\frac23\,
\mathbb E_{T,S}\sum_{b\in\mathbb Z/3}
\left[\max_{i\in\mathbb Z/3}K_T(i)K_S(b-i)-\frac12K_{T+S}(b)\right]_+ .
$$
The unequal case is not equivalent to replacing both hidden rates by their average: the phase kernel includes a genuine rotation, retained by the two-anchor bridge.

## Conditional phase bridge and packing

In the three non-anchor states $01,11,10$, the killed one-step transition matrix cycles at zero noise. The error after $01$ advances phase by one, the error after $11$ retards it by one, and the error after $10$ kills the segment. In blocks of three steps the first-order matrix on the phase labels is $I+\delta[h_+(R-I)+h_-(R^{-1}-I)-rI]+O(\delta^2)$, where $R$ shifts the phase. Thus at scaled time $t$ the killed transition in the frame rotating with the nominal cycle is $e^{-rt/3}K_t+o(1)$, uniformly on compact time intervals.

Condition on the two consecutive $00$ anchors straddling the sampled site. They reveal the pair state and so separate this segment from the rest of the mask by the Markov property. The stationary $00$ mass is $r\delta/3+O(\delta^2)$; a new anchor is entered from $10$ with probability $r\delta$. The three residue classes of segment length select the three relative endpoint phases $b$. Splitting the two killed matrix powers at the sampled site and taking the Riemann sum over each residue class gives the joint law
$$
(r/3)^2e^{-r(t+s)/3}\,K_{t+s}(b)\,dt\,ds.
$$
For example one can use the exact weight $\pi_{00}(1-O(\delta))r\delta(P_\delta^{k+l-2})_{01,10}$ for nearest anchors at distances $k,l$ away from the sampling site, with the finitely many tiny distances left to the boundary. The residue class condition has density $1/3$ in the Riemann sum. The conditional phase probabilities are proportional to $K_t(i)K_s(b-i)$. Uniform convergence away from $t+s=0$ on compact intervals suffices; tails are uniformly tight since every block of three steps has a chance $\gg\delta$ to hit an anchor.

The first batch may be taken independent in the free path as in the previous exact packing proof. The term subtracting two zero queries that infer the same site contributes only $O(\delta)$ in average density: two hidden zeros at distance two require a deviation. Forced boundary sites also have density $O(\delta)$. On a mesoscopic block the posterior zero weights are periodic of length three to small error, with weights $p_i$ summing to one. If $x_i$ is the chosen fraction in residue class $i$, independence gives $x_i+x_{i+1}\le1+o(1)$; the extreme feasible points, ignoring $o(1)$, are the zero vector, the three singleton unit vectors and $(1/2,1/2,1/2)$. Thus the gain per site is $\max(1/3,2\max_i p_i/3)$, achieved by either the checkerboard or the most likely residue. This both upper- and lower-bounds the optimum. To combine blocks, discard one site at each block boundary for the constructive side and drop the constraints across block boundaries for the lower bound. Their effect is $O(1/\text{block length})$; use lengths tending to infinity with $\delta$ times length tending to zero. On compact age sets away from zero the posterior varies uniformly slowly on this scale; discard the small-age and large-age tails and then remove the cutoffs. Averaging the gain over the endpoint law cancels its normalizing $K_{t+s}(b)$ and proves the formula.

## Two explicit regimes

Put $a=(h_++h_-)/2$, $b_0=(h_+-h_-)/(2\sqrt3)$. The two nonconstant Fourier modes of $K_t$ are $e^{(-a\pm ib_0)t}$.

For fixed hidden rates and **rare reveals**, as $r\downarrow0$,
$$
\mathcal C=\frac23-\frac{4r}{9}\int_0^\infty(\max_iK_t(i)-1/2)_+\,dt+O_{h_+,h_-}(r^2).
$$
To see this, replace the kernel at the farther anchor by the uniform kernel. The gain error is bounded by a constant times $e^{-a\max(t,s)}$, whose expectation for the two independent ages is $O(r^2)$. The near-anchor term has the same first-order integral as the sum of the two one-anchor terms, since their overlap lies in a bounded region and likewise costs $O(r^2)$. On the positive range the maximum is at $i=0$: no phase can exceed $1/2$ past $t=(\log4)/a$, and before then $|b_0t|\le\log4/\sqrt3<\pi/3$. Therefore the integrand is $(4e^{-at}\cos(b_0t)-1)_+/6$. At fixed hidden total intensity, an imbalance strictly *decreases* the first-order savings. The cutoff is the unique first solution of $e^{-at}\cos(b_0t)=1/4$.

For **frequent reveals**, as $r\to\infty$ with the same fixed hidden rates,
$$
\mathcal C=\frac13+\frac{h_++h_-}{3r}+O_{h_+,h_-}(r^{-2}).
$$
Write $\lambda=(h_++h_-)/3$. At small $t+s$, the agreeing phase term inside the sum is $1/2-\lambda(t+s)/2+O((t+s)^2)$. For each other endpoint phase, the two leading possibilities put the single jump on one side or the other, giving its rate times $|t-s|/2+O((t+s)^2)$; the positive part preserves this expansion. Hence the sum is $1/2-\lambda\min(t,s)+O((t+s)^2)$. Since the mean minimum is $3/(2r)$, the displayed cost follows.

For equal hidden rates, taking both to be 1 gives Euclid's crossover with reveal parameter $\rho=r$. Writing $u=e^{-T},v=e^{-S}$ in that case gives an independent pair with distribution $\Pr(u\le z)=z^{r/3}$. The entire gain over the $2/3$ baseline is
$$
\frac1{27}\mathbb E\left[(4u+4v+2uv-1)_++2(4\max(u,v)-2\min(u,v)-uv-1)_+\right].
$$
Midpoint quadrature at $r=1$ gives the known $0.57219368\ldots$ cost. The formulas describe this stochastic low-noise source and not a deterministic Rule 30 orbit.
