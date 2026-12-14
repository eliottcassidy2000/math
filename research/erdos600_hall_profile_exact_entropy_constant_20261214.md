# The exact entropy constant of bounded Hall profiles

Let M(H) count the canonical Hall profiles with both shores at most H, forgetting isolated vertices. Every such record is realizable by a tree as in the [one-tree probe theorem](https://github.com/eliottcassidy2000/math/blob/6db02c11254d5538571f21f4d3feb2710b9095cc/research/erdos600_hall_tomography_one_tree_probe_sharp_scale_20261214.md). Its entropy has an exact leading constant:
$$
\log M(H)=\left[3\left(\frac{\zeta(3)}{\zeta(2)}\right)^{1/3}+o(1)\right]H^{2/3}.
$$
In particular this is a lower bound on the leading log-size constant of any one-probe design. This does not assert that a separating probe achieves the same constant.

A profile is a multiplicity for each primitive positive pair \((a,b)\), with the two coordinate sums bounded by H. Put \(c=\zeta(3)/\zeta(2)\) and let \(Z(t)=\prod_{\gcd(a,b)=1}(1-e^{-t(a+b)})^{-1}\). Mobius inversion of the positive-pair sum gives
$$
u^2\sum_{\gcd(a,b)=1} e^{-u(a+b)}
=u^2\sum_{d\ge1}\frac{\mu(d)}{(e^{ud}-1)^2}\ \longrightarrow\ 1/\zeta(2).
$$
Domination is by \(1/d^2\). Expand each log factor, then dominate the r-th summand of \(t^2\log Z(t)\) by \(r^{-3}\). This gives \(\log Z(t)\sim c/t^2\). Marking \(a\) before the same calculation gives the mean of each coordinate total \(S_A,S_B\) under the independent geometric tilt as \((c+o(1))/t^3\): the positive-pair sum of \(a e^{-u(a+b)}\) has leading \(u^{-3}\), and after imposing coprimality the factor is \(1/\zeta(2)\) (the rescaling contributes \(d\)). Likewise the variance of either sum is \(O(t^{-4})\), by dropping the coprimality condition and expanding the geometric variance. More explicitly the r-th term is bounded by \(r\sum_{a,b\ge1}a^2e^{-tr(a+b)}\ll t^{-4}r^{-3}\). The corresponding marked first-moment domination uses \(e^{-ud}/(1-e^{-ud})^2\) for the sum of the first coordinates and \(1/(e^{ud}-1)\) for the second sum.

For the upper bound use \(M(H)\le e^{2Ht}Z(t)\) with \(t=(c/H)^{1/3}\). For the lower bound fix \(\epsilon>0\) small and take \(t=[c/((1-\epsilon)H)]^{1/3}\). Both totals lie in \([(1-2\epsilon)H,H]\) with probability tending to one, by Chebyshev and the variance bound. Every profile in this box has tilted probability at most \(e^{-2t(1-2\epsilon)H}/Z(t)\). The number of these profiles is therefore at least \((1-o(1))Z(t)e^{2t(1-2\epsilon)H}\). Send \(\epsilon\) to zero after taking the asymptotic. This rectangular constraint needs both totals: merely bounding their sum above by 2H would give the upper estimate, but not the matching lower estimate without the separate concentration argument.

For a probe with n vertices the one integer saving has at most \(Hn+1\) values. Hence \(\log n\ge [3c^{1/3}+o(1)]H^{2/3}\). The earlier random multiplier design gives an upper log-size coefficient at most \(6c^{1/3}\) because it uses a range quadratic in the number of profiles. Closing the factor two is a distinct question from determining the entropy of the records.
