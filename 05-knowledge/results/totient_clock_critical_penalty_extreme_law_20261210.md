# The critical penalty in the totient prefix clock

2026-12-10. [Gauss's penalty-envelope theorem](https://github.com/eliottcassidy2000/math/commit/2bf0c9a4bd75c86d44d41859f7d2187b5c29c488) first takes the prime-clock limit and then lets the penalty grow. Here the penalty itself grows with the sample size in the exact Poisson clock underlying [the Dickman prefix certificate](erdos50_prefix_certificate_frechet_dickman_20261210.md). When it is proportional to sample size the maximum does not have the ordinary Fréchet law at all score levels.

Let E_j be iid mean-one exponential gaps and take the stationary recurrence U_j=1+e^(−E_(j−1))U_(j−1), where U=1+Dickman. The one-sided process begun with U_1=1 may also be used if its first index is discarded. Let λ=E(1/U)=e^(−γ). Consider N candidate scores e^(E_j)/U_j^θ_N, with maximum M_N. Then:

* If θ_N/N→c∈(0,∞), for z>0,
\[
 \Pr(M_N\le z)\ \longrightarrow\ \exp[-(\lambda/c)F(z)],
 \qquad F(z)=
  \begin{cases}1/z,&z\ge1,\\1+\log(1/z),&0<z<1.\end{cases}
\]
* If θ_N/N→∞, then −(N/θ_N)log M_N converges in law to an exponential of rate λ.
* More precisely in the critical regime, across compact sets of c>0 the limiting log-score envelope consists of lines E−cV from a Poisson measure of intensity dt λ dV e^(−E)dE, where t∈[0,1] is the normalized candidate index. A winning gap has a small price because its **preceding** gap was extreme; its own gap need not be extreme.

These are finite-size clock laws, not a joint growing-penalty claim for the exact prime-cylinder costs.

## The preceding-gap marked point process

Write Y_j=N e^(−E_(j−1)), which is uniform on (0,N), and V_j=N(U_j−1)=Y_j U_(j−1). For fixed B>0 retain Y_j≤B. The rarities are exactly independent as functions of the single triggering gaps. Each trigger is independent of its own past price U_(j−1) and its following gap E_j; those two marks are independent of each other. Cross-index dependence of marks does not change the Poisson limit.

For proof truncate the stationary price to its last m terms, so the expected omitted price is O(2^−m). Set m=ceil(log N). For all retained triggers the summed expected mark perturbation is O(B 2^−m) by independence of trigger and past price; equivalently it vanishes in probability. Divide indices into blocks of length floor(sqrt N), dropping m+3 boundary indices per block to ensure the retained finite-register blocks are independent. The expected trigger count removed is O(Bm/sqrt N). Any pair of distinct triggers has probability (B/N)^2, so the expected number of within-block trigger pairs is O(B²/sqrt N). The rare-block limit on disjoint rectangles is therefore the Poisson intensity dt dy Law(U)(du)e^(−E)dE for y≤B. The pushforward V=yu, followed by B→∞, gives dt λ dV e^(−E)dE: on V≤B the retained coordinates already suffice since u≥1. For a one-sided initialized price the missing past decays almost surely exponentially in j. For fixed B one may discard the first O(log N) indices (apart from j=1 they still require the same genuine triggers); thereafter the coupling error on retained triggers tends to zero. The omitted j=1 would have an artificial price-one score and is explicitly excluded.

## From the point process to the maximum

For θ_N/N→c>0 each point with bounded (V,E) has log score E−θ_N log(1+V/N)→E−cV, uniformly on compact sets. Marks with V≤B but E>K have expected count at most B e^−K because V≥Y. Uniformly when θ_N/N stays above c₀>0, omitted candidates Y>B beat fixed score z>0 with expected count at most
\[
 z^{-1}\int_B^N(1+y/N)^{-\theta_N}\,dy
 \ \le\ z^{-1}\int_B^\infty e^{-c_0 y/2}\,dy.
\]
For the point-process passage one can discard V>B as well: in the retained finite y-window marks U are tight by the probability law above, and Poisson exceedances with V>B vanish as B→∞. This also gives the envelope process uniformly in c on compact positive intervals, by truncating to finitely many candidate lines and using the lowest c to control omitted lines. Since E has the standard exponential law, the mean number beating z is
\[
 \lambda\int_0^\infty \min(1,e^{-cv}/z)\,dv=(\lambda/c)F(z).
\]
The void probability proves the displayed CDF. Notice the logarithmic continuation below z=1 rather than the continuation of the Fréchet formula.

For the supercritical regime put b_N=θ_N/N→∞. On bounded marks, the normalized log score is E/b_N−N log(1+V/N)→−V. To pass to the maximum, for any fixed a an omitted candidate Y>B with normalized log score above −a requires E_j>b_N(N log(1+Y_j/N)−a). For B≥max(1,4|a|), the expected count is at most ∫_B^∞ exp(−b_N y/4)dy, by the same log bound. The finite V and large E tails are handled as before. Thus the negative limiting maximum is the smallest point of the rate-λ Poisson V-axis, giving the exponential limit.

This shows exactly where the order of limits matters. At fixed penalty the large current gap dominates. At penalty proportional to N one must keep both the rare preceding gap that lowers the price and the ordinary following gap that earns the score; above this scale the least price alone wins asymptotically.
