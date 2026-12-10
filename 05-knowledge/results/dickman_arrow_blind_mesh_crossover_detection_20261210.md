# Locate large continued-fraction crossovers from the arrow-error curve alone

2026-12-10. [Shannon's adjacent-scale theorem](dickman_two_gap_arrow_exact_irrationality_exponent_oscillations_20261210.md) reads a large denominator jump once its crossover radius has been identified; [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796895155344189) removed the external denominator input at that radius. Here a fixed logarithmic mesh locates the crossover itself, without knowing the convergents or the radius in advance. The inputs are evaluations of the exact Bayes error, not samples of the Dickman path.

Fix an irrational ratio \(\alpha>0\) and two marked gaps \(d,\alpha d\). Let \(e(d)\) be the wrong-order probability and
\[
 B(s)=\log\log(1/e(e^{-s}))-s-\log s.
\]
For a sufficiently large fixed integer \(H\), flag an integer \(n\) if
\[
                      B(n)\le n/4,\qquad B(n+H)\ge n/2.
\]
For all large \(n\) a flag identifies one genuine convergent \(p/q\) with very large next denominator \(q'\). Its true crossover \(s_0=-\log|\alpha-p/q|\) is within a fixed distance of \(n\), and
\[
 \log q=B(n-H)+O_\alpha(1),\qquad
 \log q'=B(n+2H)+O_\alpha(1).
\]
Conversely every sufficiently large crossover with \(\log q\le s_0/5\) is flagged. Multiple flags for the same crossover can be merged within a constant-width cluster, and different large convergents cannot occupy the same cluster. Thus no rational denominator or crossover radius is a separate observation. This is a detection result for the large continued-fraction jumps; without a separate criterion for which jumps are canonical Euler prefixes it does not identify the unfiltered scan with the canonical Poisson process.

## The mesh argument

Use the least rational denominator in a tolerance window, \(D(\delta)=\min\{q\ge1:|\alpha-p/q|\le\delta\}\), and the two constants \(0<c\le C\) from Shannon's packet comparison. That comparison implies, for all large \(s\),
\[
  \log D(Ce^{-s})-O(1)\ \le B(s)\le\ \log D(ce^{-s})+O(1).
\]
The extra logarithm in each underlying log-error bound is \(\log(s+\log D)\); subtracting \(\log s\) changes it by \(O(1)\) because nearest-integer approximation gives \(D(ce^{-s})=O(e^s)\). In particular no continuity or monotonicity of \(B\) is assumed.

At a flag, choose \(p/q\) of smallest denominator within \(C e^{-n}\); it is reduced and \(\log q\le n/4+O(1)\). By the fine flag and the upper sandwich, \(D(ce^{-(n+H)})\ge\exp(n/2-O(1))\). Therefore \(\eta=|\alpha-p/q|\) must satisfy
\[
              ce^{-(n+H)}<\eta\le Ce^{-n}.
\]
Since \(q^2\eta\to0\), Legendre's criterion makes \(p/q\) a convergent. Its next denominator satisfies \(\eta\asymp1/(qq')\), and \(q'/q\) is exponentially large in \(n\).

Take \(H>\log(2C/c)+3\). At \(s=n-H\) both sandwich tolerances include \(p/q\), and no different rational of denominator at most \(q\) can be within even the larger tolerance: its distance from \(p/q\) would be \(O_H(e^{-n})\), much smaller than \(1/q^2\). Both denominator budgets are therefore exactly \(q\). At \(s=n+2H\) even the larger tolerance is less than \(\eta/2\), so the old convergent is excluded. By spacing a different rational in this window has denominator at least \(1/(2q\eta)\gg q'\), while the next convergent itself is inside even the smaller tolerance for large \(n\): its error is \(O(\eta q/q')\) and these window sizes are fixed multiples of \(\eta\). Thus both budgets have log equal to \(\log q'+O(1)\).

Conversely choose a mesh point \(n\) just before \(s_0+\log c\), for example take its integer floor minus one. At \(n\) both tolerances include \(p/q\), with no smaller denominator by the same spacing. At \(n+H\) the old convergent is excluded and the budgets have log \(\log q'+O(1)\). When \(\log q\le s_0/5\), the relation \(s_0=\log q+\log q'+O(1)\) guarantees both flag inequalities with slack. Finally, every flag is within a fixed distance of its own \(s_0\). If flags near each other identified different rationals, the two denominators would each be at most \(\exp(n/4+O_H(1))\) while their mutual distance would be \(O_H(e^{-n})\), contradicting the rational spacing lower bound. This proves deduplication on the fixed mesh.

At the recovered pair of samples the quotient \((B(n+2H)-B(n-H))/B(n-H)\) reads \(\log(q'/q)/\log q\) with vanishing relative error on large jumps. In particular the canonical totient jumps from Shannon's theorem meet the flag threshold eventually at any extreme-record normalization. Locating those jumps in the full scan is distinct from proving every detected jump is such a canonical record.
