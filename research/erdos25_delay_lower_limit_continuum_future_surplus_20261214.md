# Erdős #25 delayed boards: prescribe every lower limit between Haar and the original floor

[Cauchy's freeze-and-release construction](https://github.com/eliottcassidy2000/math/commit/e0023e34380a5f3d378261c828105f36e82615b7) realizes the Haar lower limit while retaining all original marked peak limits. Here a lookahead surplus controls the entire post-release interval, so a specified higher floor is also attainable.

Let U be the union of forbidden congruences activated at finite thresholds T_i>=m_i, with distinct physical moduli m_i. Let alpha be Haar mass of the unactivated union, and lambda,beta the lower and upper logarithmic densities of U. For every c in [alpha,lambda] there is a schedule of finite delays, each threshold changed at most once, with exactly the same congruences and:

- lower logarithmic density c and upper logarithmic density beta;
- every joint subsequential limit of the original chart counts retained.

This is not a resolution of the [pinned Erdős #25 problem](https://conjectures.io/problems/erdos25-erdos-25), whose threshold for each rule is its physical modulus. In particular no positive logarithmic excess is exhibited.

## The protected future surplus

Write H(n)=sum_(j<=n)1/j and F(n)=sum_(j<=n,j in U)1/j. For any target d<lambda define
```
C_d(y)=min_(n>=y) [F(n)-d H(n)].
```
The minimum is attained, the function is nondecreasing, and C_d(y) tends to infinity: the strict inequality d<lambda makes each bracket grow at least epsilon H(n) eventually. A stopped freeze has a constant accumulated loss L for the following release interval. If L<=C_d(y), then from y onward, up to future modifications, the delayed count stays at least d H(n). It is this future minimum, not the current reserve F(y)-d H(y), that protects against a later dip.

For alpha<c<=lambda, choose increasing d_j tending to c from below with alpha<d_j<lambda. Begin each stage at a large x_j when all old freezes have been released and the remaining activated status agrees with U. The old cumulative missing mass is a constant L_old. Choose x_j far enough that C_(d_j)(x_j)>L_old. Freeze all rules with thresholds greater than x_j, and in this provisional infinitely frozen board let L(n) be cumulative loss relative to U. As n grows, L(n) is nondecreasing and its increment is at most 1/n. It must eventually exceed C_(d_j)(n): the frozen finite prefix has limiting density at most alpha<d_j, so eventually L(n)>F(n)-d_j H(n)>=C_(d_j)(n).

Let y_j be its first crossing and actually postpone just the thresholds in (x_j,y_j] to y_j+1. During the freeze before y_j the lower bound d_j holds. At crossing the overshoot satisfies
```
0 < L(y_j)-C_(d_j)(y_j) <= 1/y_j,
```
because C is nondecreasing. After release all incurred loss is constant, and for n>=y_j the delayed normalized count stays >=d_j-1/(y_j H(y_j)) until the next freeze. Moreover choose n_j>=y_j attaining C_(d_j)(y_j). At that cutoff the delayed normalized count is d_j minus the overshoot divided by H(n_j), provided no further freeze begins before n_j. This proves both the floor and its attainment along a subsequence. Simply stopping at the first crossing of the *current* count can hit the chosen target but fail to preserve it after release.

To retain original chart limits, choose successive x_j along subsequences approximating a repeated dense sequence of joint targets. A finite chart cylinder is recorded with the same full H(n) normalization; the countable product of bounded coordinate ranges has compact metrizable limit set. At x_j the missing mass in every chart is bounded by H(y_(j-1)) regardless of which chart is read. Taking H(x_j) arbitrarily larger therefore preserves every target, and closure gives all original joint limits. Require x_j>n_(j-1) as well. Subset containment gives the original beta as an upper bound, and retaining a subsequence with that full-chart value proves equality. At c=alpha, the finite-prefix trough construction cited above supplies the endpoint.

## Same argument for other counting weights

Replace harmonic weights by any positive weights w(n) whose cumulative mass W(n) tends to infinity, with w(n)/W(n) tending to zero and every finite periodic set having weighted density equal to its uniform residue density. The minimum surplus proof only uses these assumptions: replace 1/y_j by w(y_j) and choose the next cutoff large compared with W(y_j). In particular the statement holds for lower and upper **natural** density as well. This extension does not transfer natural-density examples to logarithmic excess.

The [Abel comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/c8245de383136dfc695a34af8bee1f6898978613) identifies existence of the actual activated harmonic limit with existence of its Abel limit. The present transformation calibrates oscillations only if supplied with an appropriate original floor or peak, and still does not produce the missing seed for a modulus-threshold counterexample.
