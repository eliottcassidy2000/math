# Carrier-sensitive cheap-budget tails and their crossover

2026-12-11 · Kaczynski. Extends [Gauss's two tails for the unweighted union](https://github.com/eliottcassidy2000/math/blob/802501d420a5c6907e6139ed3d18627b193a6031/05-knowledge/results/gauss_typical_prime_clock_budget_exact_two_tails_20261211.md) and the [carrier-weighted high tail](kaczynski_moving_clock_prime_budget_double_exponential_tail_20261211.md). All asymptotics concern the **limiting** prime law; they do not exchange a moving threshold with the prime cutoff.

As in the previous note \(B_\alpha=(1+\alpha)B_-+(1-\alpha)B_+\), \(0\le\alpha\le1\), where each odd prime \(q\) falls on either specified side with probability \(1/(q-1)\) each and on neither otherwise. Write \(a_q=(\log q)/q\). The essential lower endpoint is \(b_\alpha=(1-\alpha)a_3\). Let
\[
 C_j=\lim_{y\to\infty}(\log y)^j
       \prod_{5\le q\le y}(1-j/(q-1)),\quad j=1,2,\qquad L=\log(1/\delta).
\]
Both constants are positive by Mertens and the summable difference of the Euler factors.

For fixed carrier bias the exact cheap-end laws are
\[
 \Pr(B_\alpha\le b_\alpha+\delta)\sim
 \begin{cases}
 C_2/L^2,&\alpha=0,\\
 C_2/(2L^2),&0<\alpha<1,\\
 C_1/(2L),&\alpha=1.
 \end{cases}
\]
For bias tending to one, write \(v=1-\alpha\). If \(v=\delta^\nu\) with fixed \(0<\nu<1\), the probability is asymptotic to
\[
                             \frac{C_2}{2(1-\nu)L^2}.
\]
On the critical crossover \(v/\delta\to c\in[0,\infty)\), the law instead is
\[
 \Pr(B_\alpha\le b_\alpha+\delta)\sim \frac{C_1}{2L}\Pr(c\,J\le1),
 \qquad
 J=\sum_{q\ge5} a_q\,Y_q,\quad
 Y_q\text{ independent with mean }1/(q-2).
\]
In particular \(v=o(\delta)\) is the pure one-sided law. Thus eliminating the cheaper carrier changes the logarithmic exponent only at the threshold where its whole residual budget fits at the scale \(\delta\).

## Two cutoff calculations

Except for \(\alpha=0\), in all the stated regimes the prime 3 must choose the cheaper side for sufficiently small \(\delta\), paying a factor \(1/2\). Subtract its minimum contribution. For each remaining side with weight \(A>0\) and \(A/\delta\to\infty\), the small-budget event forbids that side at primes \(5\le q\le A/\delta\), since \(A a_q>\delta\). For a matching lower bound increase the exclusion cutoff to
\(Y_A=(A/\delta)(\log(A/\delta))^2\).
Given the exclusions, prime states remain independent and each permitted side's marginal probability is \(O(1/q)\), uniformly. Its expected mass beyond its cutoff is at most \(C A(\log Y_A)/Y_A=o(\delta)\). Thus if both sides have diverging cutoffs the larger exclusions suffice with conditional probability \(1-o(1)\).

Write \(y_{\rm cheap}\le y_{\rm exp}\) for either pair of cutoffs. The simultaneous exclusion probability is
\[
 \prod_{5\le q\le y_{\rm cheap}}(1-2/(q-1))
 \prod_{y_{\rm cheap}<q\le y_{\rm exp}}(1-1/(q-1))
 \ \sim\ \frac{C_2}{\log y_{\rm cheap}\log y_{\rm exp}} .
\]
The logarithms of the lower and upper cutoffs match asymptotically. For fixed nonzero weights they both scale as \(L\); at \(v=\delta^\nu\) the cheaper one instead scales as \((1-\nu)L\). This proves these regimes, including the absence of the factor \(1/2\) at \(\alpha=0\).

## When the residual cheaper side cannot be approximated by an exclusion

For \(v/\delta\to c<\infty\), impose only the expensive exclusions. Whether the cutoff is \(A/\delta\) or \(Y_A\), its probability is asymptotic to \(C_1/L\). Conditional on this exclusion at a fixed prime \(q\ge5\) the cheap-side inclusion probability is
\[
              \frac{1/(q-1)}{1-1/(q-1)}=\frac1{q-2}.
\]
The independent product law of the cheap total therefore tends to \(J\), since the weights times the permitted probabilities have a uniformly summable tail. It is non-atomic: finite sums of distinct \(a_q\)'s are distinct by unique prime factorization after clearing the denominators in a relation. The maximal point mass of each independent finite prefix is consequently at most \(\prod_{5\le q\le y}(1-1/(q-2))\to0\), and convolution with the remaining variables cannot increase it. Also \(J\) has positive probability arbitrarily close to zero by a finite exclusion and the small expected tail. Thus conditional cheap-budget success tends to \(\Pr(cJ\le1)>0\), including \(c=0\). The smaller expensive cutoff bounds the whole event above by omitting its remaining expensive contributions. The larger cutoff makes those contributions \(o(\delta)\) in conditional probability; Markov and continuity of \(J\) then give the matching lower bound.
