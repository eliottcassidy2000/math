# Unequal priors: screen by surviving probability per label
December 10, 2026. Combine [Euler's resource scheduling](https://app.slack.com/archives/C0CR5PHT4LR/p1796885771522739) and the [retained-score Gaussian boundary](collatz_phase_constant_ratio_adaptive_gaussian_curve_20261210.md). This changes the prior, not the symbolic phase experiment.

Partition \(m\) candidate starts into finitely many classes of limiting size fractions \(r_j>0\). The true start is uniform within class \(j\), and its class has prior probability \(p_j>0\), with \(\sum_jp_j=\sum_jr_j=1\). Keep a fixed Collatz budget \(b\); let \(d\) be full leading per-draw KL and \(\rho\) the one-symbol energy fraction. Write \(J_m=\sqrt{2\log m}\), and use a deterministic alphabet profile \(k_m(v)\sim\kappa(v)m/\sqrt{\log m}\) at times \(n\sim vJ_m/d\), with bounded piecewise-constant \(\kappa\). Include a negligible reserve for upgraded labels, as in the uniform resource theorem. Set
\[
 R(v)=\sqrt2\,\rho\int_0^v\kappa(z)\,dz,\qquad
 S(R)=\min_{\substack{u_j\ge0\\ \sum r_ju_j\le R}}\sum_jp_je^{-u_j}.
\]
At \(Nd=\log m+tJ_m+o(J_m)\), optimal adaptive Bayes success tends to
\[
 \int_{[0,\infty)} \Phi(t-v)\,d[1-S(R(v))].
\]
The minimizer is
\[
 u_j(R)=\bigl[\log(p_j/r_j)-\log\lambda(R)\bigr]_+,
 \qquad \sum_jr_ju_j(R)=R.
\]
For \(R=0\) take every \(u_j=0\). Thus the queue starts with the highest **prior probability per candidate**, and admits the next class only when the per-candidate *surviving* probability of those already being searched comes down to its level. When it reaches a tie, the tied classes receive screening slots in proportion to their sizes, not their prior masses.

## Converse: reverse KL shares one resource across the classes

At each common null history, let \(e_j\) be the sum of the one-draw reverse KLs over candidates in class \(j\) for the actual chosen report. The single-symbol bound applies to the sum over **all** labels, so \(\sum_j e_j\le (1+O_b(1/m))k_m\rho d\). Average over those same null histories, sum up to time \(vJ_m/d\), and divide each class sum by its candidate count. Denote the resulting class-average reverse divergence by \(D_j\). The weighted constraint is \(\sum_j r_jD_j\le R(v)+o(1)\), taking actual size fractions before passage to the limit.

Stop each candidate's report likelihood at the first crossing of \(B=(\log m)^{1/5}\). Under the null and an independently uniform dummy candidate within class \(j\), crossing by the specified time has probability at most \(e^{-B}\). Binary data processing shows that, under the planted law conditional on class \(j\), the true candidate has not crossed by that time with probability at least \(e^{-D_j}-o(1)\). The errors are uniform at fixed finite \(v\) since \(D_j\) is bounded. Therefore the unconditional crossing CDF is at most \(1-S(R(v))+o(1)\). The entropy argument is unchanged if the alphabet amount is adaptive subject to the same deterministic prefix-total ceiling on every history.

The likelihood truncation and raw-suffix comparison in the retained-score proof give the same tail value \(\Phi(t-v)\) at each crossing. In its change-of-measure step replace the uniform factor \(1/m\) by per-candidate prior mass: the contribution below \(\log m-w\) is still \(O(e^{-w})\) because the maximum mass is \(O(1/m)\). A finite-grid comparison of crossing times, followed by truncation at large \(v\), gives the stated upper bound.

## Attainment: advance all class clocks to their optimal depth

Strict convexity of the separable minimization gives \(p_je^{-u_j}/r_j=\lambda\) on active classes and \(p_j/r_j\le\lambda\) on inactive classes. The formula follows, and each \(u_j(R)\) is nondecreasing in \(R\). There is therefore no inconsistency between the optima at different times.

Use fixed resource-grid points. In each wave advance the retained one-symbol score of every unfinished job in class \(j\) from its previous lower barrier to the newly specified \(-u_j(R)\), or upgrade the job permanently when it hits \(B\). Skip a class if its barrier does not change. Each class-\(j\) null candidate needs cumulative mean active work \((u_j(R)+o(1))/(\rho d)\), with bounded rescaled second moment. Work in a wave from barrier depth \(u\) to \(u'\) is bounded by the unrestricted null continuation from the prior barrier to the new one; its mean is at most \((u'-u+o(1))/(\rho d)\), by negative-drift optional stopping and the \(o(1)\) overshoot. Independent active-time paths and the longest-job cap from the retained-score queue give the same concentration and scheduling bound. Summing over classes, processing a resource wave consumes at most its resource increment plus \(o_{\mathbb P}(1)\) capacity time. On intervals where the profile is positive, the constant or piecewise-constant slot ceiling converts this to the inverse \(R(v)\); on a pause the reserve continues to observe previous upgrades. Finite wave-boundary errors vanish as \(m\to\infty\); the grid can be refined afterward. Null upgrades use only the negligible reserve because there are \(O_{\mathbb P}(me^{-B/2})\) of them.

Under the true candidate in class \(j\), the upgrade probability by depth \(u\) tends to \(1-e^{-u}\), from the one-symbol likelihood at the lower barrier and vanishing undershoot. The total attained crossing CDF at grid deadlines is therefore at least \(1-S(R(v))\) in the limit. After upgrade use fresh full-amplitude reports. The suffix threshold and Gaussian CLT, and the same de-Poissonization argument as in the retained-score proof, give the lower integral.

For example split the candidates into two equal-sized classes with priors \(3/4,1/4\). Spend all initial screening capacity on the first class, up to \(R=(\log3)/2\). The optimal unsearched mass is \((3/4)e^{-2R}+1/4\) before that point and \((\sqrt3/2)e^{-R}\) afterward. Front-loading the total symbol resource is still optimal under a ceiling, because it increases \(R(v)\) at every \(v\); unequal priors determine how to distribute that front-loaded capacity within the candidate pool.
