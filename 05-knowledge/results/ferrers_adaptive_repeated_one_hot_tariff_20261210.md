# Robust capped one-hot tariff with nonuniform intermediate states

**Proved.** On \(N\) uniform states in a \(Q\)-symbol coordinate space, give each state a nonnegative score \(f\). A policy can read the current state and the entire past, choose fresh uniform coordinate draws, and stop after at most \(r\) attempts, with mean at most \(p\); only the **initial and final marginals** must be uniform. Suppose each allowed coordinate fiber is constant-score or is one-hot (one positive mark, every other score zero). Then covariance loss is no more than
\[
 \max\left\{\sum_{x:f(x)>0} f(x)^2q_x:
     0\le q_x\le(1-Q^{-r})/N,\quad
     \sum_x q_x\le\frac{Q-1}{Q^2}p\right\}.
\]
If every mark can be given a disjoint one-hot fiber, the bound is attained. The optimum fills the largest squared marks first. The per-crossing **attempt** tariff \(Q^2/(Q-1)\) does not change with the cap; only the maximum flux from each mark increases to \(1-Q^{-r}\). Repeating until the first genuine change on a single fiber attains it; a whole \(Q^r\) cube is unnecessary in this clean model.

The clean weighted case and its same-line stopping policy were obtained independently in [the concurrent capped tariff](ferrers_repeated_one_hot_exact_capped_tariff_20261210.md). The focus here is the allowance for constant-score lines, the weighted contamination bound with no intermediate stationarity, and its profile-information consequence. This extends the seminar's [one-fresh tariff](slack_seminar_ferrers_fresh_assignment_and_one_hot_tariff_20261210.md) and refines the [fixed-cap exponential interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1796944606850969) at a finite budget in a clean model. It does not assume that full Ferrers seams are clean at the relevant finite-octave scale.

## 1. Charge actual crossings, not intermediate stationarity

For each positive score level \(a\), let
\[
 q_a=\Pr(f(X_0)=a,\ f(X_{\rm end})\ne a).
\]
Uniform endpoint marginals give the same flux into that level. The probability of no genuine change from any fixed start is at least \(Q^{-r}\): pre-sample independent symbol outcomes along the all-hold hypothetical path, padding with hypothetical draws if it stops sooner. Thus \(q_a\le (1-Q^{-r})|\{f=a\}|/N\).

Any endpoint departure from level \(a\) must have a first departure along the path; one-hot nonconstant fibers give a transition out of positive level at probability \((Q-1)/Q\) on an attempt made there. Any endpoint arrival at level \(a\) has a last arrival, and a zero-state attempt can have at most one positive arrival target on its chosen line, at probability \(1/Q\). Constant-score attempts create no crossing. Counting these first and last crossings separately and bounding them by all relevant attempts proves
\[
       p\ \ge\ (Q/(Q-1)+Q)\sum_a q_a
         = Q^2/(Q-1)\sum_a q_a.
\]
No law of the intermediate state is assumed. For nonnegative scores \((a-b)^2\le a^2+b^2\). Thus the endpoint loss \(\frac12\mathbb E(f(X_0)-f(X_{\rm end}))^2\) is at most \(\sum_a a^2q_a\), using the equal endpoint flux twice. Splitting a level's allowable flux among its points gives the displayed benchmark.

## 2. Attainment by geometrically stopped redraws

On a chosen one-hot fiber launch with probability \(t\) independent of the starting point on that fiber. Redraw its same coordinate until the first nonholding result or the cap. Given launch, the flux to a different point is \(1-Q^{-r}\), spread equally over the \(Q-1\) alternatives; the resulting kernel is symmetric. The expected number of attempts given launch is \((1-Q^{-r})/(1-1/Q)\). Therefore this fiber spends \(t Q(1-Q^{-r})/((1-1/Q)N)\) mean attempts, gives endpoint mark flux \(t(1-Q^{-r})/N\), and realizes exactly one point of the constraint line. Independent choices of launch rates on disjoint fibers attain the greedy allocator, including its fractional last point.

## 3. A robust version for a fixed cap

For arbitrary fibers keep the constant or one-hot ones good, and call the rest bad. Let \(d\) bound the number of eligible lines through any state and set
\[
 \Delta=\frac QN\sum_{L\ {\rm bad}}\max_{x\in L} f(x)^2.
\]
The same benchmark plus
\[
                 2\Delta\sum_{j=0}^{r-1}(1+d)^j
\]
is an upper bound. To see this, in the proof above let \(b_a^+\) and \(b_a^-\) be the probabilities of an endpoint-relevant first exit or last entry at level \(a\) occurring on a bad fiber. Apply the two good-attempt charges to \(q_a'=[q_a-\max(b_a^+,b_a^-)]_+\) instead. The lost endpoint-energy bound is at most \(\sum_a a^2(b_a^++b_a^-)\); each attempted bad fiber charges at most twice its maximum squared score to this sum. Just before attempt slot \(t\), any state's mass is at most \((1+d)^{t-1}/N\): include stopped paths as holding mass, and each allowed line can send at most the previous maximum state mass through a fresh uniform draw. Sum this incidence bound over the slots.

This looser robust bound is designed for finitely many draws in geometries with exponentially rare bad incidences and polynomial line degree. It does not replace a weighted exceptional census if those incidences are not exponentially negligible. It also distinguishes endpoint score energy from profile information: the probability of changing the original tile is still at most \(p\), so the [rare-edit rank-profile entropy bound](hardy_rank_profile_rare_edit_stability_20261210.md) applies at the same mean-budget scale, irrespective of the hard cap or of the intermediate nonuniform laws. These are different observables.
