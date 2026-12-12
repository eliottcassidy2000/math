# Deep negative prime heights have a non-Gaussian first-passage clock

Use the stationary live-prime limit with c=1/b, conditioned on Z(0)<=x as x tends to minus infinity. Put s=exp(-x/c-gamma) as in the [negative-tail saddle](https://github.com/eliottcassidy2000/math/commit/82bfa55509df59caebe3319f3116b3c958d5cc32). At fixed future times the centered recovery noise is Gaussian of scale sqrt(c/s). But the initial undershoot is only of order 1/s, so threshold recovery takes place on a smaller, different clock.

**Fast path limit.** On each fixed compact time interval, in J1,
\[
 s[Z(t/s)-x]\ \Longrightarrow\ -E+L_t,
\]
where E is rate-one exponential, independent of the spectrally negative Levy process L. Its mean drift is c, its downward Levy intensity is c exp(-v) dv/v^2 for v>0, and its positive Laplace exponent is
\[
 \kappa(a)=c(1+a)\log(1+a),\qquad a\ge0.
\]
Thus the first-passage clock has downward jumps even though the later fixed-window recovery admits a Brownian approximation.

## From tilted weights to a compensated death process

Under the exponential tilt used in the saddle, the rescaled initial weights v=sw form a Poisson process of intensity cs exp(-v)dv/v^2. The conditional rare-event law boosts any tilted exception by at most O(sqrt(s)). Consequently, using Chebyshev for each fixed truncated test, the empirical measure (1/s) sum delta_v converges under the rare-event law away from v=0 to c exp(-v)dv/v^2. The same conclusion applies to the integrable tests v*1_(v>epsilon) and v^2*1_(v<=epsilon), since their squares are integrable against this tilted density.

The death time xi of each particle is still independent Exp(1), and its new time is s xi. For v>epsilon these marked rare events therefore give a Poisson random measure on time and v of intensity c dt exp(-v)dv/v^2. One can condition on the initial weights and multiply the independent one-particle Laplace functionals: the linear term is the empirical measure divided by s, while the quadratic term is O_P(1/s) since there are O_P(s) particles above epsilon. The conditional limit is deterministic, so is independent of any limiting initial observable, including E=s(x-Z(0)).

In the fast martingale sum the particles above epsilon contribute
\[
 (e^{t/s}-1)\sum_{v>\epsilon} v
       -e^{t/s}\sum_{v>\epsilon:\,s\xi\le t}v.
\]
By the empirical and marked limits this converges to the compensated negative Poisson sum on v>epsilon. The omitted v<=epsilon sum is a martingale whose maximum through U has conditional second moment bounded by O_U((1/s)sum_{v<=epsilon} v^2), which tends to O_U(epsilon); apply Doob and then let epsilon decrease. Compensated Poisson small jumps obey the same bound in the limit. Distinct finite death times and the uniform small-jump bound give J1 convergence. The deterministic drift term of the original recovery rescales to ct.

Finally the compensated Levy formula gives
\[
 \kappa(a)=ca+c\int_0^\infty
       (e^{-av}-1+av)e^{-v}\frac{dv}{v^2}.
\]
The derivative of the integral is log(1+a), giving the stated exponent.

## The first return across the old threshold

Let tau_x be the first future time Z reaches or exceeds x under the rare-event conditioning. Then s*tau_x converges to the first passage of L above its independent level E. Indeed at each fixed time t the running supremum is a continuous functional for J1, and the independent continuous E removes equality ambiguities. The limiting hitting time has transform
\[
 \mathbb E e^{-q\tau}=\frac{1}{1+\Phi(q)},\qquad
     c(1+\Phi(q))\log(1+\Phi(q))=q.
\]
For a deterministic level h>0, stop the exponential martingale exp(Phi(q)L_t-qt) at its upward first passage. There is no positive jump and hence no overshoot; before passage it is bounded by exp(Phi(q)h), and on nonpassage at time t it decays by exp(-qt). This gives exp(-Phi(q)h) for q>0; then let q decrease to zero and mix over the Exp(1) level E. In particular the limiting mean is b and variance is 2b^2; this is not an assertion of moment convergence for the prelimit hitting times.

All thresholds and times concern the limiting random-bank process, not a simultaneous growing-threshold theorem for the original integer cutoff.
