# A moving barrier improves the same-orbit Collatz occupancy logarithm

Let \(T_\epsilon(n)=n/2\) for even \(n\), \((3n+\epsilon)/2\) for odd \(n\), with \(\epsilon=\pm1\). If \(S\) is forward invariant and \(T_\epsilon\) is injective on \(S\), write \(F(X)\) for the supremum over intervals of length \(X\) of \(\#(S\cap I)\). In particular \(S\) may be a nonrepeating orbit or one primitive cycle. Put \(a=\log_3 2,\ \theta=H_2(a)\).

**Theorem.** Uniformly in the rail, \(S\), and the position of the interval,
\[
F(X)\ll X^\theta\,\frac{(1+\log\log(3X))^2}{(\log(2X))^{3/2}}.
\]
This sharpens the logarithm in the [same-orbit recursion](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md), not its power. The proof uses [Euler's translated odd-count cohorts](https://github.com/eliottcassidy2000/math/blob/312a5856d354c3bd77788f5c2a62d84fe15d25cd/research/collatz-uniform-short-interval-occupancy-moving-mark.md) and the [marked signed product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md).

## Charge contracting prefixes at their first crossing

Take \(k=\lfloor\log_2 X\rfloor\). A word has \(o_t\) odd steps and surplus \(W_t=o_t-at\) through time \(t\). Set a barrier
\[
b_t=-D-B\log_3(k-t+1)\quad(1\le t\le k)
\]
with \(B\theta>1\) and \(D\) a large fixed constant. Split failing addresses by their first time \(t\) with \(W_t<b_t\), and their exact count \(o_t\). Index the counts at each \(t\) by depth \(j\ge0\) below the largest integer satisfying the failure condition.

This cohort maps under \(T_\epsilon^t\) into one translated interval of length at most
\[
X\,3^{-D-j}(k-t+1)^{-B}+C X^\gamma,\qquad \gamma=\log_2(3/2)<1.
\]
The first term is the linear slope times the length of the input interval; the carry term follows from the uniform additive bound \((3/2)^t\) and rounding. Injectivity applies inside each cohort; there is no assertion that different stopping times have distinct images. Charge different cohorts separately.

Write \(\phi(X)\) for the claimed majorant. Choose \(\eta\in(\gamma,1)\). The at most \(O(k^2)\) cohorts whose linear term is at most \(X^\eta\) charge at most the induction constant times \(O(k^2\phi(2X^\eta))=o(\phi(X))\) times that constant. On the others the carry is absorbed by doubling their linear lengths. The logarithmic factors in \(\phi\) have a bounded ratio because these lengths are between \(X^\eta\) and \(X\). Thus the ratio of the remaining charge to the induction constant times \(\phi(X)\) is at most
\[
C_\eta 3^{-D\theta}\sum_{j\ge0}3^{-j\theta}\sum_{r\ge1}r^{-B\theta}.
\]
Both sums converge; choose \(D\) to make this ratio less than \(1/2\). All charged intervals are strictly shorter for sufficiently large \(X\). Below that threshold increase the induction constant.

## Charge the survivors by a two-ended ballot estimate

All surviving prefixes satisfy \(W_t\ge-H\), where \(H=D+B\log_3(k+1)\), and \(W_k\ge-D\). Tilt to independent Bernoulli-\(a\) bits, so the surplus walk has centered bounded increments. For each feasible endpoint \(w\ge-D\), the probability of staying above \(-H\) and ending at \(w\) is
\[
O\!\left(\frac{(H+1)(H+w+1)}{k^{3/2}}\right).
\]
To see it, cut into three blocks of nearly equal lengths. The first block must survive above \(-H\), while the walk made of the negatives of the reversed last-block increments must survive above \(-(H+w)\). They are independent. For each choice of these two blocks, the middle block hits its required sum with probability at most \(C/\sqrt{k}\) by the binomial maximum.

For completeness, the one-block bound for a centered bounded walk with positive variance is \(C(h+1)/\sqrt{\ell}\) for surviving \(\ell\) steps above \(-h\). It is trivial when \(h\ge\sqrt{\ell}\); otherwise stop on exiting \([-h,\sqrt{\ell}]\). The centered martingale stopped at exit bounds the probability of exiting above by \(O((h+1)/\sqrt{\ell})\). At exit the bounded overshoot and zero mean bound the second moment by \(O((h+1)\sqrt{\ell})\), hence the stopped quadratic martingale bounds the expected exit time by the same order. Markov gives the corresponding bound for no exit by \(\ell\). For rigor in stopping, exit has a geometric tail for each finite interval (a sufficiently long run of upward steps exits with a fixed positive probability), so the stopped moments pass by domination.

To convert probability to raw words at endpoint \(w\), multiply by
\[
2^{k\theta}\bigl((1-a)/a\bigr)^w.
\]
Since \(a>1/2\), this geometrically weights the permitted endpoint values \(w\ge-D\) spaced by one. Summing gives \(O(2^{k\theta}(1+\log k)^2/k^{3/2})\) survivors. A word corresponds to one residue mod \(2^k\), so at most a bounded number of starts per interval realize it. Absorb this final charge and close the induction.

## Consequence for a hypothetical escaping orbit

The signed product gives \(x_j\asymp A_j\), \(A_j=3^{o_j}/2^j\), with constants depending on the starting orbit. At the critical power \(1/\theta\), the multiplier exceeds \(j^{1/\theta}(\log j)^u\) on a density-one set for every \(u<3/(2\theta)\), rather than \(u<1/(2\theta)\). At the critical reciprocal exponent the *unweighted* series \(\sum_j A_j^{-\theta}\) now converges: dyadic height shells cost \(O((1+\log r)^2/r^{3/2})\), summably. This is a necessary condition for escape, not a contradiction with it.

## Sharpening: a two-sided logarithmic barrier removes both log-log factors

Concurrently [Neményi](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md) independently obtained the bound above. To remove the two log-log losses, use instead
\[
b_t=-D-B\log_3(1+\min(t,k-t)).
\]
The contraction charges are unchanged except that each radius now occurs at most twice, so the summed bound only acquires a factor at most two. At the ends, the actual barrier is logarithmic in distance from that end, not the common maximum \(H\). This distinction saves a logarithm at each end:
\[
\boxed{F(X)\ll X^\theta/(\log(2X))^{3/2}.}
\]

**Uniform logarithmic-boundary lemma.** For either walk with increments \(Z=\mathrm{Bernoulli}(a)-a\) or \(-Z\), and any \(h\ge0\), the probability of staying above \(-h-c\log(t+1)\) through time \(\ell\) is \(O_c((h+1)/\sqrt{\ell})\). Here is a proof for exactly the estimate used. Let \(\tau\) be the first strict fall below this boundary. The flat-barrier estimate above gives the preliminary bound
\[
\Pr(\tau>r)\ll (h+1+c\log(r+1))/\sqrt r .
\]
At a finite hit, \(-S_\tau\le h+c\log(\tau+1)+1\) since the jumps are bounded by one and the barrier is decreasing. The preliminary bound gives \(\mathbb E[\log(1+\min(\tau,m))]\ll_c h+1\) by the summation of successive log differences against \(\Pr(\tau>r)\). Optional stopping at \(\tau\wedge m\) therefore gives \(0\le\mathbb E[S_m;\tau>m]\ll_c h+1\). Set \(m=\lfloor\ell/2\rfloor\). Conditional on survival to \(m\), replace the actual remaining boundary by the lower constant \(-h-c\log(\ell+1)\); another use of the flat estimate bounds survival through \(\ell\) by
\[
\frac{C}{\sqrt\ell}\left\{\mathbb E[S_m;\tau>m]+(h+1+c\log(\ell+1))\Pr(\tau>m)\right\}.
\]
The \(h+1\) term can be bounded using probability at most one. The extra \(\log(\ell+1)\Pr(\tau>m)\) is \(O_c(h+1)\) by the preliminary bound, since \(\log^2(\ell+1)/\sqrt\ell\) is bounded. This proves the lemma. This proof is elementary; the general moving-boundary framework is studied by [Denisov, Sakhanenko and Wachtel](https://arxiv.org/abs/1801.04136).

Apply the lemma with \(h=D\) on the first third of the tilted path, and to its negatively reversed last third with \(h=D+w\) at endpoint \(w\). The middle still supplies \(O(k^{-1/2})\), giving \(O((1+D)(1+D+w)/k^{3/2})\) per feasible endpoint before the geometric tilt. Summation and the same interval induction prove the boxed result. At \(j^{1/\theta}(\log j)^{3/(2\theta)}\) the bound gives only an \(O(j)\) exception count, so the earlier density-one assertion remains strict at that terminal log exponent. The improvement does give the uniform tail \(\sum_{x_j\ge Y}x_j^{-\theta}\ll(\log(2Y))^{-1/2}\). It does not exclude escape.

## Transfer: persistent Fibonacci seam gets the full logarithmic saving too

[Ramanujan's mod-3 persistent blocks](https://github.com/eliottcassidy2000/math/blob/312024453a59e239b2c867f51d0d05c1ca28d3e8/research/ramanujan_collatz_persistent_table_orbit_entropy_0629.md) have shortcut words tiled by \(1\) and \(00\). On any finite or infinite nonrepeating tiled stretch (with a named tile phase), the same interval theorem improves to
\[
F_{\rm tile}(X)\ll X^{\theta_*}/(\log(2X))^{3/2},\qquad
a_*=\log_6 4,\quad \theta_*=\frac{H_2(a_*)}{2-a_*}=0.6291274359\ldots.
\]
This is new relative to the square-root-log denominator for this persistent class. In particular on an eventually persistent escaping orbit the critical unweighted sum is now \(\sum_j A_j^{-\theta_*}<\infty\).

Use **tile time**, not shortcut time, to implement the two-ended barrier. A run of \(r\) tiles, \(o\) of type 1, has shortcut length \(2r-o\) and multiplier \(6^o/4^r\). Use \(r=\lfloor \log_2 X/(2-a_*)\rfloor\), and surplus \(W_t=o_t-a_*t\) at tile times. For fixed \(t,o_t\) the shortcut time \(2t-o_t\) is fixed, so the injectivity argument for each arrival cohort is unchanged. The slope is \(6^{W_t}\); therefore use \(\log_6\) in the barrier. The additive carry is at most \(C(3/2)^{2r}\ll X^{0.954033}\), still a fixed sublinear power. Terminal points lacking \(r\) more complete tiles contribute at most \(O(\log X)\) heights to any interval; neither a finite stretch nor the stopping strategy is assumed to close outside that stretch.

The tilted walk in tile time now has independent Bernoulli-\(a_*\) indicators. For endpoint \(w=o-a_*r\), a word occupies a single residue modulo \(2^{2r-o}\). It can therefore have \(O(1+2^w)\) representatives in the length-\(X\) interval. Multiplying this into the tilt costs at most a constant times a geometric weight of ratio \(2(1-a_*)/a_*=0.58496\ldots<1\) for \(w\ge0\); negative \(w\) is bounded below by \(-D\). The two logarithmic-boundary survival factors and the middle point mass again give \(r^{-3/2}\). Count aligned states first. A state inside a \(00\) tile maps injectively by one halving into an aligned state in an interval of half the length, so it changes only the constant; the same is true of a truncated incomplete tile at the boundary, costing at most \(O(1)\). Dyadic summation proves critical reciprocal convergence. The theorem requires a persistent tiled tail for the improved power; it does not show that every hypothetical escape has one.
