# Exact record scale for canonical Euler approximants in Erdős #50

The fast-Euler-approximation seminar construction explains why the log-totient law has full measure on points approximable faster than every fixed source power. Its Hausdorff-dimension-zero phenomenon also has [prior general results](https://arxiv.org/abs/2603.11196). The canonical prefixes have a sharper almost-sure **record scale**, given by a logarithmic clock with independent exponential increments.

In the Bernoulli prime model, let \(p_1<p_2<\cdots\) be the selected primes (each \(p\) chosen independently with probability \(1/p\)). Write \(a_p=-\log(1-1/p)\),
\[
       Q_i=\prod_{j\le i}p_j,\qquad R_i=\sum_{j>i}a_{p_j}>0,\qquad
       U_i=\frac{\log(1/R_i)}{\log Q_i}.
\]
Thus \(R_i\) is the one-sided error when the log-totient point is approximated by its own selected-prime prefix. Almost surely,
\[
          \limsup_{i\to\infty}
            \frac{\log U_i-\log i}{\log\log i}=1 .
\]
Equivalently, for each \(\epsilon>0\), infinitely many canonical prefixes achieve \(R_i\le Q_i^{-i(\log i)^{1-\epsilon}}\), but eventually none achieve \(R_i\le Q_i^{-i(\log i)^{1+\epsilon}}\). Since \(\log\log Q_i\sim i\), the same exponent threshold can be expressed as \((\log\log Q_i)(\log\log\log Q_i)^{1\pm\epsilon}\), with arbitrary slack in \(\epsilon\). The upper statement concerns **only these canonical prefixes**, not all squarefree Euler approximants to the point.

## Turn prime gaps into a renewal clock

Use the cumulative hazard
\[
     A(x)=\sum_{p\le x}a_p=\log\log x+\gamma+o(1)
\]
by Mertens. Given \(p_i\), sample an independent \(E_i\sim\operatorname{Exp}(1)\); let \(p_{i+1}\) be the first larger prime with \(A(p_{i+1})-A(p_i)\ge E_i\). This exactly samples the next selected prime, since the probability that a finite stretch contains no selected prime is the product of \(1-1/p\) there. Thus the hazard increment equals \(E_i\) plus an overshoot in \([0,a_{p_{i+1}}]\). The overshoots sum to a finite number almost surely: the expectation of the sum of \(a_p\) over selected primes is \(\sum_p a_p/p<\infty\). The strong law therefore gives \(\log\log p_i\sim i\), while the single-gap identity is
\[
     \log\log p_{i+1}-\log\log p_i=E_i+o(1)
\]
almost surely, even at unusually large gaps.

## Control both parts of the approximation ratio

Put \(D_i=\log Q_i/\log p_i\ge1\). Mertens and the overshoot direction give a deterministic constant \(C\) such that
\[
   D_i \le C\Big(1+\sum_{j<i}\exp[-(E_j+\cdots+E_{i-1})]\Big).
\]
Indeed \(A(p_i)-A(p_j)\ge\sum_{k=j}^{i-1}E_k\) and \(A-\log\log\) is globally bounded for \(p\ge2\). Extending the exponentials independently to negative indices, the right-hand bracket is dominated by a stationary ergodic process of mean \(\sum_{h\ge0}(1/2)^h=2\). Consequently \(D_i\) is bounded by a fixed constant on a random set of indices of positive lower density. These indices can be chosen using only the past exponentials (and the independent negative-index extension), before \(E_i\) is drawn. The upper bound \(D_i\ge1\) in the denominator sense is already enough for the upper record bound.

For the tail compare with its first term. On each unit interval in \(\log\log p\), the number of selected primes has uniformly bounded exponential moment, again by Mertens. Chernoff and Borel–Cantelli bound the number in the interval indexed by \(j\) by \(O(\log(j+2))\) eventually. If \(p_{i+1}\) is in that interval, its own interval contributes \(O(\log(j+2))/p_{i+1}\); the later intervals have doubly exponentially decreasing prime reciprocals and obey the same bound in total. Since \(j\sim i\),
\[
      p_{i+1}^{-1}\le R_i\ll \log(i+2)/p_{i+1}.
\]
It follows that \(\log\log(1/R_i)=\log\log p_{i+1}+o(1)\). In particular
\[
                          \log U_i=E_i-\log D_i+o(1).
\]

## The record comparison

Above \(\log i+(1+\epsilon)\log\log i\), the exponential tail probabilities sum, so the upper bound follows from \(D_i\ge1\). On the positive-density predictable subsequence where \(D_i\) is bounded, the conditional probabilities that \(E_i>\log i+(1-\epsilon/2)\log\log i\) are \(1/[i(\log i)^{1-\epsilon/2}]\). Their sum diverges on any positive lower density subsequence (partial summation), hence conditional Borel–Cantelli gives infinitely many such indices. The bounded height penalty is absorbed in the \(\epsilon/2\) slack. Finally the same unit-interval count bound gives \(D_i=O(\log(i+2))\) eventually by summing the earlier intervals with geometric weights in \(\log p\), so \(\log\log Q_i=\log\log p_i+\log D_i\sim i\).

The record mechanism is therefore not just an exceptionally sparse block. The next selected prime waits by an exponential hazard, while the accumulated radical stays moderate at a positive density of opportunities. This controls the law's typical canonical addresses and makes no exclusion of a finite positive derivative at an exceptional point.
