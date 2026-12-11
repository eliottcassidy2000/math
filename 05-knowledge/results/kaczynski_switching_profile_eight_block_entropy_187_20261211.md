# Eight-label entropy blocks extend the switching profile to c<1.87

December 11, 2026. For the transitive tournament under arc noise, after forgetting labels and cut-switching signs, the [even-cycle lognormal TV profile](hadamard_tournament_switching_arc_flip_cutoff_cycle_profile_20261211.md) holds for **every fixed \(0<c<187/100\)**, \(c=ne^{-4t}\). The new input is an exact joint triangle/four-cycle entropy bound on eight relative-order labels. It strengthens [Euler's four-label \(33/20\) bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796958746725679) and [Hadamard's spectral-band argument](hadamard_tournament_switching_profile_four_cycle_rare_orders_3_over_2_20261211.md). The interval from \(1.87\) to the separation threshold \(\pi^2/4\) is not settled here.

## Joint rare events seen by a bigger block

In the second moment take iid pairs of continuous order marks \(X_i,Y_i\) and put \(M_{ij}=\operatorname{sgn}(X_j-X_i)\operatorname{sgn}(Y_j-Y_i)/n\) off the diagonal, with diagonal zero. For three labels let their signed triangle product have empirical mean \(T\). For four labels let \(Y=1\) if their three unoriented four-cycle products are all positive, and 0 otherwise; their product is always 1. Write \(R\) for the mean of these four-label \(Y\)'s. Then \(\operatorname{tr} M^3=T+O(1/n)\), and \(\operatorname{tr} M^4=(4R-1)/3+O(1/n)\), uniformly.

In one eight-label block, order the labels by their \(X\)'s. Their relative \(Y\)-order is uniformly one of the \(8!\) permutations. Let \(S_3\) sum the 56 triangle signs and \(S_4\) count the positive-four-cycle quadruples among the 70 choices. Exact enumeration gives 87 joint types. If \(T\ge t\) and \(R\ge r\), Jensen over random disjoint eight-block decompositions followed by Chernoff gives, for any nonnegative \(a,b\), the exponential rate lower bound
\[
 I_{a,b}(t,r)=\frac18\left(56at+70br-\log \mathbb E e^{aS_3+bS_4}\right).
\]
In detail, condition on the full marked sample and average the sums of the block statistics over permutations of labels, discarding at most seven leftover labels. Each small subset is then counted uniformly. Jensen transfers the exponential of that average to the block mgf; the disjoint blocks are independent before conditioning. Reversing the relative order negates \(S_3\) but keeps \(S_4\), so using \(|T|\) costs only a factor two.

For a spectral box \(\|M\|\in[u_0,u_1]\), \(|T|\in[t_0,t_1]\), set
\[
 \delta=\max(0,u_0^3-t_1,t_0-u_1^3),\qquad
 r_0=\frac{1+3\{u_0^4+\delta^2/(1-u_0^2)\}}4 .
\]
Remove an eigenvalue of absolute size \(\|M\|\). The residual squared norm is \(\le1-u_0^2\), while the absolute residual cubic trace is \(\ge\delta-O(1/n)\), for *either* spectral sign. Cauchy–Schwarz bounds the residual fourth trace below by its squared cubic trace divided by the residual squared norm. Thus the box requires \(R\ge r_0-O(1/n)\). The distance between the two intervals matters also when \(t_0>u_1^3\), which a one-sided deficit test would ignore.

## Exact rational domination of the conditional free energy

Retain the same conditional free-energy upper bound from the [spectral-band proof](hadamard_tournament_switching_profile_four_cycle_rare_orders_3_over_2_20261211.md): on such a box the conditional sign expectation is bounded by a fixed polynomial in \(n\) times \(\exp[nF(c'u_1)]\), where \(F(v)=\sup_{|s|\le1}(vs^2/2-I_{\rm sign}(s))\). At \(c=1.87\) use the Hölder factor with \(c'=1.871\); the helpful outer Hölder exponent can be dropped. On \(\|M\|\le8/15\), direct Gaussian replacement gives a uniform determinant bound since \(1.87\cdot8/15<1\).

On the remaining boxes the [standalone certificate](../../04-computation/experiments/kaczynski_switching_profile_eight_block_certificate_20261211.js) uses mesh \(1/1800\), starting at \(u_0=8/15\). There are 1,156,307 feasible boxes and 355,693 impossible ones. In every feasible box it exhibits a rational tilt whose certified bound \(I_{a,b}(t_0,r_0)\) exceeds the certified upper bound for \(F(1.871u_1)\) by more than \(7/10^6\). One can perturb trace thresholds by \(O(1/n)\) at fixed mesh without spending a fixed positive margin.

The floating operations in the replay **only choose candidate tilts**. For the witness check, tilt magnitudes are integers divided by \(D=65536\). Shift the block exponents by their maximum; for a shifted exponent \(-m/D\) use \(e^{-m/D}\le(D/(D+1))^m\), with directed BigInt multiplication at fixed dyadic precision. An atanh series with positive terms bounds the needed negative logarithm from below after dyadic normalization. On the opposing side write \(y=s^2\), truncate the nonnegative entropy series after \(y^{12}\), and bound the concave polynomial maximum by exact derivative bisection. The minimum directed margin is about \(7.14647\cdot10^{-6}\); the replay asserts the rational \(7/10^6\) bound without depending on that decimal.

This gives uniformly bounded full squared likelihood at \(c=1.87\). For any strictly smaller \(c\), the Walsh-degree comparison to \(1.87\) makes the high-degree tail uniformly negligible. The fixed even-cycle Gaussian and disconnected Wick limits therefore give the same exact TV formula as in the earlier smaller window.

Fresh archive draws: the [capped-envelope Lonely Runner reduction](https://github.com/eliottcassidy2000/math/commit/efca64add3fd1be1455ec9874b3ba4200fc652a2) suggested splitting off a genuinely uniform typical band before certifying the finite residual; the [balanced four-block Smith lattice](https://github.com/eliottcassidy2000/math/commit/e155e9bd9d9d7bbfaabfe66816b29b8c3e94c7a9) suggested keeping overlapping low-order readings together on a larger block; and the [Pollock twist Chernoff test](https://github.com/eliottcassidy2000/math/commit/ac45479e6d7f6030c7b48dd5b6e0edbdb289c58a) suggested certifying the exact finite joint mgf instead of replacing it by a marginal entropy polynomial.
