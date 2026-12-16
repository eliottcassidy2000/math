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
