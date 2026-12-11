# Full fair-clock learning has a \(6^d\), not \(8^d\), inverse upper bound

The seminar's \(4^d/\varepsilon^2\) statistical obstruction is
for pairwise testing. For learning an *arbitrary* distribution
on the \(2^d\) terminal-guarded right input words from iid
left observations, there is a simple full-distribution
upper bound \(O(6^d/\varepsilon^2)\) at constant confidence.
The naive square-condition-number times alphabet-size bound
is \(O(8^d/\varepsilon^2)\). The gap to the pairwise lower bound
is not settled.

Let \(P\) be the fair channel and \(R=P^{-1}\) written as in
the [local inverse](https://github.com/eliottcassidy2000/math/commit/c5f949fa3f2af219a0d1d9b87a421ad78d5e5873).
For a right column \(v\), let \(z(v)\) count its zeros.
The nonzero inverse entries in that column have absolute
value \(2^{z(v)}\); admissibility means that at every
position with \(v_t=0\) the observed bit equals \(v_{t+1}\).
For a left sample from output law \(q\), let \(\pi_v\) be
that admissibility probability. The key bound, using
that \(q\) is an actual channel output, is
\[
             \sum_v 2^{z(v)}\pi_v\le2^d .
\]

**Proof of the sharper row-weight expectation.** By
linearity it suffices to condition on a fixed right word
\(a\). Read candidate \(v\) from right to left, carrying
total weights \(X,Y\) ending in a current right zero or one.
A candidate \(v_t=1\) imposes no condition, so its new weight
is always \(Y'=X+Y\). If \(a_t=0\), the fair emission pays
\(1/2\) for a candidate zero, exactly canceling its factor
two; hence \(X'=X+Y\). If \(a_t=1\), the observed bit is
\(1-a_{t+1}\). A candidate zero must match that next bit,
so \(X'=2Y\) when \(a_{t+1}=0\), and \(X'=2X\) when
\(a_{t+1}=1\).
The common terminal guard gives \(X'=0\) on the very
first forced-emission step, if that step occurs immediately.
Thereafter \(X\le Y\) always: a free preceding emission
made \(X=Y\), and at a forced one the indicated updates
do not exceed \(X+Y\). In the case \(2Y\), the next
actual bit was zero and had indeed made \(X=Y\).
Thus the total weight at most doubles per site; it
doubles exactly on the all-zero retained right word.
This proves the bound after averaging over \(a\).

**Learning risk.** From \(N\) samples take empirical left
frequencies \(\widehat q\) and the unbiased inverse
\(\widehat qR\). Summing marginal standard deviations gives
expected \(\ell_1\) error at most
\[
 \frac1{\sqrt N}\sum_v 2^{z(v)}\sqrt{\pi_v}
 \le \sqrt{\frac{(\sum_v2^{z(v)})
                   (\sum_v2^{z(v)}\pi_v)}{N}}
 \le \sqrt{\frac{6^d}{N}} .
\]
The middle step is weighted Cauchy–Schwarz and
\(\sum_v2^{z(v)}=3^d\). The inverse preserves total mass.
Zeroing negative entries and renormalizing the positives
cannot increase \(\ell_1\) error to any true probability
law: removing negative mass \(b\) removes exactly \(b\)
from that distance, and the renormalization moves the
positive part by exactly \(b\) in \(\ell_1\).
The expected TV risk is consequently at most
\(\frac12\sqrt{6^d/N}\), and Markov gives the claimed
constant-confidence sample bound. No geometry of a
particular inverse row pair is assumed.
