# Nearby collision rates share one random tail budget

December 10, 2026. [Shannon's nearby-gap record envelope](harmonic_shift_rate_joint_support_and_record_budget_20261210.md) and [Euler's arbitrary allocation of the record](https://app.slack.com/archives/C0CR5PHT4LR/p1796873899845849) have a random counterpart. Both the joint upper tail and the size of small boxes at the Pareto-minimal corners have sharp constants. The random law is the independent-prime limit of a uniformly sampled even gap, not a fixed-shift prime-tuple approximation.

Fix distinct even offsets \(c_1,\ldots,c_s\), sample \(h\) from the limiting \(p\)-adic law of uniform positive even integers, and let \(\mathcal R_i\) be the limiting nearby rates in the normalization
\[
 R(h)=\prod_p L_p(v_p(h)),\qquad
 L_p(a)=\frac{1-2/p^{a+1}}{(1-1/p)^2}.
\]
The prime 2 is sampled on even inputs. Let \(E\) consist of 2, the primes at most \(s\), and all prime divisors of nonzero \(c_i-c_j\). At an ordinary prime \(p\notin E\) at most one coordinate can be boosted above its baseline \(L_p(0)\).

## Upper orthants: a product, not a sum

Use \(M_p=\max_{h\in\mathbb Z_p}\prod_i L_p(v_p(h+c_i))\) (even \(h\) at 2) and set
\[
 B=e^{2\gamma}\prod_p(1-p^{-1})^2 M_p .
\]
This is the exact product-record constant from the nearby-gap theorem. Then, along **every** sequence with all \(x_i\to\infty\), no fixed proportions required,
\[
 \boxed{\qquad
 \log\log\frac1{\Pr(\mathcal R_i>x_i\ \forall i)}
   \ \sim\ \sqrt{\frac{\prod_i x_i}{B}}.
 \qquad}
\]
For equal thresholds \(x\), the exponent is \(x^{s/2}/\sqrt B\), not the independent-law scale proportional to \(x^{1/2}\).

Put \(G=\sqrt{\prod_i x_i/B}\). For the upper bound on probability take \(z=\exp((1-\delta)G)\). The product of the local factors through \(z\) is at most \(\prod_{p\le z}M_p\sim B(\log z)^2\). Thus reaching the stated product requires a fixed positive extra log contribution from \(p>z\). At each of these primes the positive excess is \(O_s(1/p)\) and present with probability at most \(s/p\); the different primes are independent. The exponential moment at parameter \(z\) is bounded uniformly by \(\exp(C_s z\sum_{p>z}p^{-2})=O_s(1)\). Markov bounds the all-coordinate probability by \(O_s(e^{-c_{\delta,s} z})\).

For the lower bound take \(z=\exp((1+\delta)G)\). At the finitely many exceptional primes impose fixed residue cylinders that get the product of their local maxima arbitrarily closely from below. These simultaneously give definite lower bounds for each coordinate, chosen so their product is arbitrarily close to the exceptional maximum: continuity gives simultaneous bounds in a sufficiently small cylinder around each maximizing input. At every ordinary \(p\le z\) assign the root residue of one coordinate by requiring \(p^F\mid h+c_i\), with \(F\ge1\) fixed and large. All other coordinates remain at baseline. Relative to all ordinary baseline factors extended over every prime, this adds a log weight
\[
 w_{p,F}=\log(L_p(F)/L_p(0))
\]
to the assigned coordinate. For any assignment the resulting product of lower bounds is asymptotic to \(B_F(\log z)^2\) with \(B_F\) arbitrarily close to \(B\): the loss at ordinary primes is a summable factor \(\prod_{p\notin E}(1-2/p^{F+1})\), tending to 1 as \(F\to\infty\). The tail at unforced ordinary primes can only raise the baseline bounds.

Choose the exceptional precision and \(F\) so that this overall log budget exceeds \(\sum_i\log x_i\) by a fixed positive margin. The individual required increments after subtracting the fixed baseline logs all tend to infinity. Assign the finitely many largest weights first (for example to coordinate 1), then greedily fill each of the first \(s-1\) quotas strictly above threshold, with overshoot at most the maximum remaining weight and a fixed arbitrarily small extra margin. The large weights can be truncated so the total overshoot is less than the product surplus; the last coordinate then also clears its quota. This is valid even when one quota grows much more slowly than the others. The probability of the CRT event is a fixed positive factor times \(\prod_{p\le z,\ p\notin E}p^{-F}=\exp(-O_F(z))\). This proves the lower probability bound and sending \(\delta\to0\) finishes. It extends the [single-rate tail argument](harmonic_shift_collision_rate_record_and_two_tails_20261210.md), where the competition constraint is absent.

## Lower orthants: the exact mass at a Pareto corner

Set \(S_i=\log(\mathcal R_i/R(2))\). Write \(S=V_E+U\) as the sum of the exceptional log-increment vector and the independent ordinary vector. Let \(v\) be any componentwise minimal possible sum of exceptional local increments (a Pareto-minimal corner of the support described in the nearby-gap theorem). Define \(m_v=\Pr(V_E=v)>0\), and let
\[
 C_E=e^{-s\gamma}
       \prod_{p\in E}(1-p^{-1})^{-s}
       \prod_{p\notin E}\frac{1-s/p}{(1-p^{-1})^s}.
\]
Then
\[
 \boxed{\qquad
 \Pr(S_i\le v_i+\varepsilon\ \forall i)
       \sim \frac{m_v C_E}{(\log(1/\varepsilon))^s}.
 \qquad}
\]
In this event all coordinates are also at least \(v_i\) once \(\varepsilon\) is small enough. To see this, every local exceptional state dominates one of the finitely many minimal local states; sum these to get a finite list of candidate lower corners. For small enough \(\varepsilon\), the only element of that list componentwise at most \(v+\varepsilon\mathbf1\) is \(v\), by Pareto minimality. Once a tuple of local minima adding to \(v\) is selected, any strictly greater exceptional coordinate costs a fixed positive amount: each local increment is strictly increasing in the valuation and every minimal valuation is finite. The gap from each such valuation to its successor has a positive minimum among these finitely many states. Hence \(V_E=v\) on the event, proving the factor \(m_v\); each chosen minimum is realized on a positive-measure cylinder.

It remains to make each ordinary coordinate at most \(\varepsilon\). A nonzero boost at \(p\) is at least \(w_{p,1}\sim2/p\), so all ordinary \(p\le1/\varepsilon\) must avoid their \(s\) root classes. Conversely avoid every ordinary \(p\le \varepsilon^{-1}(\log(1/\varepsilon))^2\); the remaining total log increment has expectation \(O(\sum_{p>Y}p^{-2})=o(\varepsilon)\), independently. The probabilities of these two avoidance events are both asymptotic to \(C_E/(\log(1/\varepsilon))^s\) by Mertens, since each ordinary avoidance probability is exactly \(1-s/p\). This proves the corner asymptotic.

For \(c=(0,2)\) the corners in log units are \((0,\log(3/2))\) and its swap. Each has exceptional mass \(1/4\) under the random even input (one exact residue class mod 8). Here \(E=\{2\}\), so the corner constant simplifies to \(C_2e^{-2\gamma}\), with \(C_2=\prod_{p>2}(1-1/(p-1)^2)\). Thus both a joint upper event and a joint near-minimum event retain information about the neighboring shifts, but in different places: the upper scale uses the product record \(B\), while the lower mass uses the exceptional corner and the number of ordinary roots excluded.
