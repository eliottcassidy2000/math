# Extreme overdue area selects an almost product law on prime receipts

The fixed-conductor $Z^{3/2}$ bound measures one arithmetic clock. Here the question is different: across the actual limiting prime-conductor ensemble, what distribution of the receipt signs creates an unusually large bill most efficiently in relative entropy? The answer approaches an explicit independent tilt at each prime, even though the bill uses the positive part of an entire path.

Keep the notation of the [horizontal sign theorem](INFORMATION.md). First take the limiting law over admissible prime conductors at fixed $q,Z$, so all active signs are independent and fair. Put $V=Z\log Z/\varphi(q)$ and
$$
 X_Z(u)=(B(Zu)-\mu_d(Zu))/\sqrt V,\quad
 A_Z=\int_1^2 (X_Z(u))_+\,du,\quad S_Z=\int_1^2 X_Z(u)\,du .
$$
The normalized *signed* area is exactly $S_Z=\sum_p c_p\varepsilon_p$, with $c_p=V^{-1/2}\int_1^2w_p(Zu)\,du$ for the full odd-power receipt weights. Set $\delta_Z=\max_p c_p=O_q(\sqrt{\log Z/Z})$ and $\sigma_Z^2=\sum_p c_p^2\to4/3$. The variance limit integrates $\min(s,t)$ over the unit square $[1,2]^2$. Use the finite-$Z$ variance when requesting a relative approximation to a small probability.

**PROVED.** If $x\to\infty$ and $x=o(\delta_Z^{-1/2})$, then
$$
       \Pr(A_Z>x)\sim\overline\Phi(x/\sigma_Z).
$$
In fact conditioning the complete sign vector on $A_Z>x$ or on $S_Z>x$ gives laws within $\exp(-(1/8-o(1))x^2)$ in total variation. For the original comparison to $Zu/\varphi(q)$ in place of the base clock $B(Zu)$, the same Gaussian tail equivalence holds at least for $x=o(\sqrt{\log Z})$, using the cited critical-line input **only** for this change of center.

**PROVED.** Give a sign word weight proportional to $e^{\lambda A_Z}$. If $\lambda\to\infty$ and $\lambda\delta_Z\to0$, this nonlinear selection gives the same law, up to exponentially small error, as choosing the individual signs independently with
$$
          \Pr_\lambda(\varepsilon_p=+1)
             ={1+\tanh(\lambda c_p)\over2}.
$$
More precisely for each $c<1/6$ the relative entropies in **both** directions and total variation are $O_c(e^{-c\lambda^2})$. Exponential weighting is the unique maximizer of expected overdue area at its own relative-entropy budget, by the Gibbs variational identity. In this regime the selected conductor words have asymptotically vanishing multi-information, since the sum of marginal entropies minus joint entropy is the minimum relative entropy to any product law. An early first-power receipt has tilt proportional to its full log-weight. Inside the band its first-power tilt is multiplied by $2-p/Z$. Thus the late bill itself supplies the per-prime information allocation.

## Why a path that crosses zero has a smaller tail

For any real path on $[1,2]$ which is negative somewhere, its positive area is at most its range there. With first prime powers only, that range $R_Z$ depends solely on the independent increments *inside* the band. Its expectation is $O_q(1)$ by the $L^2$ maximal inequality. Flipping a sign at such a prime changes the range by at most $2\log p/\sqrt V$, since the range is the maximum of signed interval sums. Write $v_Z=V^{-1}\sum_{Z<p\le2Z,\ p\equiv1(q)}(\log p)^2\to1$. Bounded differences then gives
$$
 \Pr(R_Z>ER_Z+r)\le e^{-r^2/(2v_Z)},\qquad
 E e^{\lambda R_Z}\le e^{\lambda ER_Z+\lambda^2v_Z/2}.
$$
Higher odd powers perturb the entire path uniformly by $e_Z=O_q(Z^{1/3}\log Z/\sqrt V)=o(1)$, so the full range is at most $R_Z+2e_Z$. Thus whenever $A_Z>S_Z$, $A_Z\le R_Z+2e_Z$. The signed area has the larger variance limit $4/3$ because it retains the shared initial debt.

For the signed tail, the log moment function is $K(\lambda)=\sum_p\log\cosh(\lambda c_p)$. Tilting to the unique mean $K'(\lambda)=x$ gives $\lambda=x/\sigma_Z^2+O(\delta_Z^2 x^3)$, $K''(\lambda)=\sigma_Z^2+O(\delta_Z^2x^2)$ and $K(\lambda)-\lambda x=-x^2/(2\sigma_Z^2)+O(\delta_Z^2x^4)$. In the tilted product the standardized sum has Berry–Esseen error $O_q(\delta_Z)$: the total third absolute moment is bounded by a constant times $\delta_Z$ and its variance is bounded below. Integration against $e^{-\lambda(s-x)}\mathbf1_{s>x}$ has absolute normal-approximation error $O(\delta_Z)$ by bounded variation, whereas the normal integral is asymptotic to $1/(\lambda\sqrt{2\pi K''(\lambda)})$. This proves the relative signed-tail formula in the stated range, including for lattice sums. The exceptional positive-area probability is at most $e^{-(1/2-o(1))x^2}$, compared with $e^{-(3/8+o(1))x^2}$ for the signed area. Nesting of the two exceedance events gives exactly the asserted conditional variation estimate.

For the change of center, the discrepancy of the untwisted progression prime-power sum from $t/\varphi(q)$ has integrated absolute value $O_q(Z^{3/2})$ by the same fixed-frequency Gram argument as for the [fixed-clock bound](SPECTRAL-AREA.md). Removing the even powers costs $O_q(\sqrt Z)$ pointwise by the Chebyshev estimate for prime bases and the higher even powers. The normalized positive area thus changes by $O_q(1/\sqrt{\log Z})$ deterministically. Multiplying this error by $x$ gives $o(1)$ in the smaller stated range, preserving the Gaussian-tail ratio.

## Relative entropy and a rank-one limiting path

Let $P_A,P_S$ denote the two tilts, and $Z_A,Z_S$ their normalizing constants. The product sign law displayed above is exactly $P_S$. For $\lambda\delta_Z=o(1)$,
$$
 \log Z_S=\tfrac12(4/3+o(1))\lambda^2,qquad
 0\le Z_A-Z_S\le E e^{\lambda(R_Z+2e_Z)}
                         \le e^{(1/2+o(1))\lambda^2}.
$$
This gives the variation and $D(P_S\Vert P_A)$ estimates directly, since the positive-area likelihood majorizes the signed likelihood before normalization. For the reverse direction bound $D(P_A\Vert P_S)$ by $\lambda E[e^{\lambda A_Z}(A_Z-S_Z)]/Z_A$. Apply Hölder with any fixed exponent $1+\eta>1$ to the range exponential on the exceptional event. The remaining fixed moment of $A_Z-S_Z$ is bounded uniformly by the bounded-differences estimates for the initial first-power prefix and its within-band range. The resulting exponent is at most $((1+\eta)/2-2/3+o(1))\lambda^2$. Choosing $\eta$ sufficiently small proves the stated rate. The variational identity is $D(\nu\Vert P_A)=D(\nu\Vert U_Z)-\lambda E_\nu A_Z+\log Z_A$.

The limiting Brownian experiment gives the most likely whole path explicitly. Let $B$ be standard Brownian motion from time zero, $S=\int_1^2B_tdt$, $A=\int_1^2(B_t)_+dt$, and
$$
 m(t)=\mathrm{Cov}(B_t,S)=
 \begin{cases}t,&0\le t\le1,\\2t-t^2/2-1/2,&1\le t\le2.\end{cases}
$$
Under $A>x$, the centered path $B_t-3xm(t)/4$ and overshoot $x(A-x)$ converge jointly to $B_t-3m(t)S/4$ and an independent exponential variable of rate $3/4$. Indeed the range of Brownian increments on $[1,2]$ has bounded mean and subgaussian variance proxy one by Gaussian concentration for the supremum of increments. The previous exceptional-event argument applies. Under $S>x$ the claim follows from exact Gaussian regression and the one-dimensional normal tail. The two conditional laws of the whole path differ exponentially little, so the same statement holds for positive area. The normalization is for a finite interval away from zero. A signed integral with variance no larger than the within-band range proxy would require a different argument.

Finally, the maximum Brownian expected bill attainable at entropy budget $I$ relative to Brownian law is
$$
   \sqrt{8I/3}+O_c(e^{-c I})\qquad (I\to\infty, c<1/4).
$$
The lower bound uses the signed tilt, which shifts the path by $\lambda m$ and spends exactly $\lambda^2(4/3)/2=I$. The upper bound uses $E_\nu A\le(I+\log Ee^{\lambda A})/\lambda$ at that same $\lambda$. This is an information-theoretic cost for the conductor ensemble and its Brownian limit. The separate fixed-conductor result controls the actual arithmetic bill on every dyadic band.

## Exact exponential penalty for paying off the debt somewhere in the band

**PROVED.** Let $a>0$, $L>0$ be fixed and average the path over $[a,a+L]$, dividing its integral by $L$. Write $A,S$ for the positive and signed averages. Set $v=a+L/3$ and $v_0=L/3$. For Brownian motion,
$$
 \lim_{x\to\infty}x^{-2}\log\Pr(A>x\ge S)=-1/(2v_0),\qquad
 \lim_{\lambda\to\infty}\lambda^{-2}
 \log{E e^{\lambda A}-E e^{\lambda S}\over E e^{\lambda S}}=-a/2 .
$$
The same two limits hold for the horizontal prime experiment with $x\to\infty$, $x\delta_Z\to0$ or, respectively, $\lambda\to\infty$, $\lambda\delta_Z\to0$, using the full prime weights on this fixed interval. Consequently on $[1,2]$ the **exact** logarithmic rate for variation between the two hard-threshold conditional laws is $-9/8$ times $x^2$. Both relative entropy bounds for the two soft tilts improve to every $c<1/2$, and the Brownian entropy-budget formula improves to every $c<3/4$. At the level of logarithms the cost of crossing zero depends on the length of the measured band, while the advantage of maintaining the backlog equals the elapsed time before it began.

For a path $f$ starting at zero with square-integrable derivative, use the Cameron–Martin squared norm $\|f\|^2=\int |f'|^2$. The signed average has representing vector $m(t)=L^{-1}\int_a^{a+L}\min(t,u)du$ of squared norm $v$. The unconstrained maximum of $A(f)$ on the unit ball is $\sqrt v$, since $A(f)$ is the supremum of the signed integral with measurable weights $0\le w\le1$ and the covariance kernel $\min(t,u)$ is nonnegative.

If $f(\tau)\le0$ at a band time $\tau$, orthogonal projection onto paths vanishing at $\tau$ increases $f$ pointwise and decreases its norm. The new representing covariance is
$$
 K_\tau(t,u)=\min(t,u)-\min(t,\tau)\min(u,\tau)/\tau\ \ge0 .
$$
Consequently the largest attainable positive average for fixed $\tau$ and unit norm is $\sqrt{v-m(\tau)^2/\tau}$, by integrating this kernel at full weight. The maximizing path is nonnegative and vanishes at $\tau$. For $a\le\tau\le a+L$, $m(\tau)=\tau-(\tau-a)^2/(2L)$. The derivative of $m^2/\tau$ has the sign of $a/L+(1-2a/L)y-3y^2/2$ at $y=(\tau-a)/L$, and so changes from positive to negative exactly once. Its smaller endpoint value is $a$ (the other is $a+L^2/(4(a+L))$). Hence the maximum constrained variance is precisely $v_0$, attained at $\tau=a$.

The minimum action $\|f\|^2/2$ to have $A(f)\ge1$ and a zero crossing is therefore $1/(2v_0)$. The same infimum holds for the open event $A(f)>1>S(f)$. Take the normalized pinned maximizing path, subtract $\epsilon\min(t,a)/a$, and rescale between the reciprocals of its positive and signed averages. It now dips below zero on a genuine interval, giving strict inequalities, and its action tends to the minimizing action. Brownian path large deviations give the first formula. Maximizing $A(f)-\|f\|^2/2$ over paths crossing zero gives $v_0/2$ by scaling. The open paths approximating this optimum have $A(f)>S(f)$ by a strictly positive amount, so they also give the lower bound for the *difference* of exponential integrals. Dividing by the unrestricted signed integral gives $(v_0-v)/2=-a/2$. Linear growth of the path averages and Gaussian maximal tails permit Laplace truncation. For reverse entropy insert the factor $\lambda(A-S)$ as above and use a fixed Hölder exponent arbitrarily close to one on the constrained exponential. [Brownian path large deviations](https://www.mathematik.hu-berlin.de/~fiebig/paper_Imkeller/large_deviations.pdf#page=30)

For completeness, the prime paths divided by $x$ have this same path large-deviation principle with speed $x^2$ throughout $1\ll x\ll1/\delta_Z$ (one may use $O_q(\sqrt{\log Z/Z})$ for the maximum first-power jump). On each fixed time partition, expanding the log coshes of independent first-power increments at $x$ times each bounded test vector gives the quadratic log moment limit with the ordinary interval lengths as variances. Exponential tilting gives the matching lower bound on open neighborhoods of every vector of increments, since their tilted variances divided by $x^2$ go to zero. The exponential martingale maximal inequality on a mesh interval bounds the probability that its oscillation exceeds $\epsilon x$ by $4\exp(-c\epsilon^2 x^2/\text{mesh variance})$. The variance clocks converge uniformly to time, so the logarithmic cost of replacing the paths by their mesh interpolants tends to infinity as the mesh shrinks. Odd powers above the first perturb the scaled paths by $o(1)$ deterministically, and first-power jumps vanish after scaling. This gives the Cameron–Martin action by mesh approximation. Global exponential maximal bounds justify the same Laplace truncation as in the Brownian case. The signed quadratic variance limit gives $\log\Pr(A>x)/x^2\to-1/(2v)$, and nested conditioning subtracts the two logarithmic exponents.
